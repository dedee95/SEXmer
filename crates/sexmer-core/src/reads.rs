//! Native pure-Rust rolling 2-bit exact canonical k-mer read extractor (`SEXmer reads`).
//!
//! High-throughput low-RAM pipeline replacing Java `bbduk.sh`:
//! - Concurrent `.gz` reader threads (R1 and R2 decompressed simultaneously!) streaming reusable
//!   flat FASTQ slabs over bounded channels so peak RAM stays ~25–35 MiB regardless of input size.
//! - L1-cache 1-bit Bloom pre-filter before exact `FxHashSet` lookup eliminates >99% of hash
//!   table probes on non-matching WGS reads with zero false negatives.
//! - Rolling 2-bit reverse-complement canonicalizer + Rayon batch matching + deterministic order.

use crate::kmer::{encode_canonical_u128, kmer_mask_u128, kmer_mask_u64, BASE_TO_2BIT};
use crate::log::{build_thread_pool, fmt_commas, Logger};
use crate::seqio::{create_gzip_writer, detect_paired_end, FastxReader, SeqRecord};
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

const BATCH_RECORDS: usize = 8192;
const CHANNEL_DEPTH: usize = 4;

#[derive(Clone, Debug)]
pub struct ReadsConfig {
    pub markers: PathBuf,
    pub reads: Vec<PathBuf>,
    pub prefix: String,
    pub outdir: PathBuf,
    pub k: Option<usize>,
    pub min_hits: usize,
    pub threads: usize,
}

#[derive(Clone, Debug)]
pub struct ReadsResult {
    pub paired: bool,
    pub output_files: Vec<PathBuf>,
    pub total_reads_or_pairs: u64,
    pub matched_reads_or_pairs: u64,
}

/// Compact L1/L2-cache Bloom bitset (power-of-two bits) for instant negative rejection.
struct FastBloom {
    words: Vec<u64>,
    mask: usize,
}

impl FastBloom {
    fn new(n_keys: usize) -> Self {
        // ~64 bits per marker (min 65,536 bits = 8 KB L1-resident; max 4M bits = 512 KB L2-resident)
        let target_bits = (n_keys.saturating_mul(64))
            .next_power_of_two()
            .clamp(65_536, 4_194_304);
        Self {
            words: vec![0u64; target_bits >> 6],
            mask: target_bits - 1,
        }
    }

    #[inline(always)]
    fn hash_u64(v: u64) -> usize {
        let x = v.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        (x ^ (x >> 32)) as usize
    }

    #[inline(always)]
    fn insert_u64(&mut self, v: u64) {
        let h = Self::hash_u64(v) & self.mask;
        self.words[h >> 6] |= 1u64 << (h & 63);
    }

    #[inline(always)]
    fn may_contain_u64(&self, v: u64) -> bool {
        let h = Self::hash_u64(v) & self.mask;
        (self.words[h >> 6] & (1u64 << (h & 63))) != 0
    }

    #[inline(always)]
    fn fold_u128(v: u128) -> u64 {
        (v as u64) ^ ((v >> 64) as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)
    }

    #[inline(always)]
    fn insert_u128(&mut self, v: u128) {
        self.insert_u64(Self::fold_u128(v));
    }

    #[inline(always)]
    fn may_contain_u128(&self, v: u128) -> bool {
        self.may_contain_u64(Self::fold_u128(v))
    }
}

enum MarkerIndex {
    U64 {
        bloom: FastBloom,
        set: FxHashSet<u64>,
    },
    U128 {
        bloom: FastBloom,
        set: FxHashSet<u128>,
    },
}

impl MarkerIndex {
    fn len(&self) -> usize {
        match self {
            MarkerIndex::U64 { set, .. } => set.len(),
            MarkerIndex::U128 { set, .. } => set.len(),
        }
    }

    #[inline]
    fn has_min_hits(&self, seq: &[u8], k: usize, min_hits: usize) -> bool {
        if seq.len() < k || min_hits == 0 {
            return min_hits == 0;
        }
        let mut hits = 0usize;
        let rc_shift = 2 * (k - 1);
        match self {
            MarkerIndex::U64 { bloom, set } => {
                let mask = kmer_mask_u64(k);
                let mut fwd = 0u64;
                let mut rc = 0u64;
                let mut run = 0usize;
                for &b in seq {
                    let v = BASE_TO_2BIT[b as usize];
                    if v == 0xFF {
                        fwd = 0;
                        rc = 0;
                        run = 0;
                        continue;
                    }
                    fwd = ((fwd << 2) | v as u64) & mask;
                    rc = (rc >> 2) | (((3 - v) as u64) << rc_shift);
                    run += 1;
                    if run >= k {
                        let c = fwd.min(rc);
                        if bloom.may_contain_u64(c) && set.contains(&c) {
                            hits += 1;
                            if hits >= min_hits {
                                return true;
                            }
                        }
                    }
                }
            }
            MarkerIndex::U128 { bloom, set } => {
                let mask = kmer_mask_u128(k);
                let mut fwd = 0u128;
                let mut rc = 0u128;
                let mut run = 0usize;
                for &b in seq {
                    let v = BASE_TO_2BIT[b as usize];
                    if v == 0xFF {
                        fwd = 0;
                        rc = 0;
                        run = 0;
                        continue;
                    }
                    fwd = ((fwd << 2) | v as u128) & mask;
                    rc = (rc >> 2) | (((3 - v) as u128) << rc_shift);
                    run += 1;
                    if run >= k {
                        let c = fwd.min(rc);
                        if bloom.may_contain_u128(c) && set.contains(&c) {
                            hits += 1;
                            if hits >= min_hits {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        false
    }
}

/// Reusable contiguous batch of sequence records (only 3 flat byte buffers + index table!).
struct RecordSlab {
    headers: Vec<u8>,
    seqs: Vec<u8>,
    quals: Vec<u8>,
    /// `(h_end, s_end, q_end)` per record
    ends: Vec<(usize, usize, usize)>,
}

impl RecordSlab {
    fn new() -> Self {
        Self {
            headers: Vec::with_capacity(BATCH_RECORDS * 48),
            seqs: Vec::with_capacity(BATCH_RECORDS * 160),
            quals: Vec::with_capacity(BATCH_RECORDS * 160),
            ends: Vec::with_capacity(BATCH_RECORDS),
        }
    }

    fn clear(&mut self) {
        self.headers.clear();
        self.seqs.clear();
        self.quals.clear();
        self.ends.clear();
    }

    #[inline]
    fn len(&self) -> usize {
        self.ends.len()
    }

    #[inline]
    fn seq_at(&self, i: usize) -> &[u8] {
        let s0 = if i == 0 { 0 } else { self.ends[i - 1].1 };
        &self.seqs[s0..self.ends[i].1]
    }

    #[inline]
    fn write_record<W: Write>(&self, i: usize, w: &mut W) -> std::io::Result<()> {
        let (h0, s0, q0) = if i == 0 {
            (0, 0, 0)
        } else {
            self.ends[i - 1]
        };
        let (h1, s1, q1) = self.ends[i];
        let hdr = &self.headers[h0..h1];
        let seq = &self.seqs[s0..s1];
        let qual = &self.quals[q0..q1];
        if !qual.is_empty() {
            if !hdr.starts_with(b"@") {
                w.write_all(b"@")?;
            }
            w.write_all(hdr)?;
            w.write_all(b"\n")?;
            w.write_all(seq)?;
            w.write_all(b"\n+\n")?;
            w.write_all(qual)?;
            w.write_all(b"\n")
        } else {
            if !hdr.starts_with(b">") {
                w.write_all(b">")?;
            }
            w.write_all(hdr)?;
            w.write_all(b"\n")?;
            w.write_all(seq)?;
            w.write_all(b"\n")
        }
    }

    /// Fill up to `BATCH_RECORDS` records from `reader` into this flat slab.
    fn fill_from(&mut self, reader: &mut FastxReader, tmp: &mut SeqRecord) -> Result<usize, String> {
        self.clear();
        for _ in 0..BATCH_RECORDS {
            if !reader.next_record(tmp).map_err(|e| e.to_string())? {
                break;
            }
            self.headers.extend_from_slice(&tmp.header);
            self.seqs.extend_from_slice(&tmp.seq);
            self.quals.extend_from_slice(&tmp.qual);
            self.ends
                .push((self.headers.len(), self.seqs.len(), self.quals.len()));
        }
        Ok(self.ends.len())
    }
}

fn spawn_slab_reader<'scope>(
    scope: &'scope std::thread::Scope<'scope, '_>,
    path: &'scope Path,
) -> (
    mpsc::Receiver<Result<RecordSlab, String>>,
    mpsc::SyncSender<RecordSlab>,
) {
    let (data_tx, data_rx) = mpsc::sync_channel::<Result<RecordSlab, String>>(CHANNEL_DEPTH);
    let (free_tx, free_rx) = mpsc::sync_channel::<RecordSlab>(CHANNEL_DEPTH + 2);
    for _ in 0..(CHANNEL_DEPTH + 2) {
        let _ = free_tx.send(RecordSlab::new());
    }
    scope.spawn(move || {
        let mut reader = match FastxReader::open(path) {
            Ok(r) => r,
            Err(e) => {
                let _ = data_tx.send(Err(format!("Failed opening '{}': {}", path.display(), e)));
                return;
            }
        };
        let mut tmp = SeqRecord::default();
        while let Ok(mut slab) = free_rx.recv() {
            match slab.fill_from(&mut reader, &mut tmp) {
                Ok(0) => break,
                Ok(_) => {
                    if data_tx.send(Ok(slab)).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    let _ = data_tx.send(Err(e));
                    break;
                }
            }
        }
    });
    (data_rx, free_tx)
}

fn load_exact_marker_index(
    path: &Path,
    expected_k: Option<usize>,
) -> Result<(MarkerIndex, usize, usize), String> {
    let mut reader = FastxReader::open(path)
        .map_err(|e| format!("Failed opening marker FASTA '{}': {}", path.display(), e))?;
    let mut rec = SeqRecord::default();
    let mut detected_k = expected_k.unwrap_or(0);
    let mut raw_count = 0usize;
    let mut raw_codes: Vec<u128> = Vec::new();

    while reader
        .next_record(&mut rec)
        .map_err(|e| format!("Failed reading marker FASTA '{}': {}", path.display(), e))?
    {
        if rec.seq.is_empty() {
            continue;
        }
        if detected_k == 0 {
            detected_k = rec.seq.len();
            if detected_k == 0 || detected_k > 63 {
                return Err(format!(
                    "Auto-detected marker k-mer length {} is out of valid range 1..=63 in '{}'",
                    detected_k,
                    path.display()
                ));
            }
        }
        if rec.seq.len() != detected_k {
            return Err(format!(
                "Marker length mismatch in '{}': expected {}, found {} in '{}'",
                path.display(),
                detected_k,
                rec.seq.len(),
                String::from_utf8_lossy(rec.id())
            ));
        }
        let code = encode_canonical_u128(&rec.seq).ok_or_else(|| {
            format!(
                "Marker contains non-ACGT base in '{}', record '{}'",
                path.display(),
                String::from_utf8_lossy(rec.id())
            )
        })?;
        raw_codes.push(code);
        raw_count += 1;
    }

    if raw_count == 0 {
        return Err(format!("Marker FASTA contains no sequences: {}", path.display()));
    }

    let index = if detected_k <= 32 {
        let mut set = FxHashSet::with_capacity_and_hasher(raw_codes.len(), Default::default());
        let mut bloom = FastBloom::new(raw_codes.len());
        for c in raw_codes {
            let v = c as u64;
            set.insert(v);
            bloom.insert_u64(v);
        }
        MarkerIndex::U64 { bloom, set }
    } else {
        let mut set = FxHashSet::with_capacity_and_hasher(raw_codes.len(), Default::default());
        let mut bloom = FastBloom::new(raw_codes.len());
        for c in raw_codes {
            set.insert(c);
            bloom.insert_u128(c);
        }
        MarkerIndex::U128 { bloom, set }
    };

    Ok((index, detected_k, raw_count))
}

pub fn run_reads(cfg: &ReadsConfig, logger: &Logger) -> Result<ReadsResult, String> {
    if !cfg.markers.exists() {
        return Err(format!("Marker FASTA not found: {}", cfg.markers.display()));
    }
    if cfg.reads.is_empty() || cfg.reads.len() > 2 {
        return Err(format!(
            "SEXmer reads accepts 1 single/long-read file or 2 paired-end files (got {})",
            cfg.reads.len()
        ));
    }
    for p in &cfg.reads {
        if !p.exists() {
            return Err(format!("Input read file not found: {}", p.display()));
        }
    }
    if cfg.min_hits == 0 {
        return Err("--min-hits must be >= 1".to_string());
    }

    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("Failed creating output dir '{}': {}", cfg.outdir.display(), e))?;

    let (index, k, raw_markers) = load_exact_marker_index(&cfg.markers, cfg.k)?;
    logger.info(&format!(
        "SEXmer reads started | k={} | min_hits={} | markers={} (unique={}) | threads={}",
        k,
        cfg.min_hits,
        fmt_commas(raw_markers as u64),
        fmt_commas(index.len() as u64),
        cfg.threads
    ));

    let pool = build_thread_pool(cfg.threads)?;

    if cfg.reads.len() == 2 {
        let (fn_pair, hd_pair, same, sampled) = detect_paired_end(&cfg.reads[0], &cfg.reads[1])
            .map_err(|e| format!("Failed inspecting read pair: {}", e))?;
        if !fn_pair && !hd_pair {
            return Err(format!(
                "Two read files were provided but did not look paired-end (filename_match={}, header_match={}/{}). Provide one file for unpaired/long reads.",
                fn_pair, same, sampled
            ));
        }
        logger.info(&format!(
            "Read mode: paired-end | filename_match={} | header_agreement={}/{}",
            fn_pair, same, sampled
        ));

        let out1 = cfg.outdir.join(format!("{}.sexmer_1.fq.gz", cfg.prefix));
        let out2 = cfg.outdir.join(format!("{}.sexmer_2.fq.gz", cfg.prefix));

        let mut w1 = create_gzip_writer(&out1).map_err(|e| e.to_string())?;
        let mut w2 = create_gzip_writer(&out2).map_err(|e| e.to_string())?;

        let mut total_pairs = 0u64;
        let mut matched_pairs = 0u64;
        let mut warned_uneven = false;

        let loop_res: Result<(), String> = std::thread::scope(|scope| {
            let (rx1, free1) = spawn_slab_reader(scope, &cfg.reads[0]);
            let (rx2, free2) = spawn_slab_reader(scope, &cfg.reads[1]);

            loop {
                let s1_opt = rx1.recv().ok();
                let s2_opt = rx2.recv().ok();
                match (s1_opt, s2_opt) {
                    (Some(r1), Some(r2)) => {
                        let s1 = r1?;
                        let s2 = r2?;
                        let n = s1.len().min(s2.len());
                        if s1.len() != s2.len() && !warned_uneven {
                            warned_uneven = true;
                            logger.warn("Paired-end FASTQ files have unequal record counts; stopping at shorter EOF");
                        }
                        if n == 0 {
                            break;
                        }
                        total_pairs += n as u64;

                        let keep: Vec<bool> = pool.install(|| {
                            (0..n)
                                .into_par_iter()
                                .map(|i| {
                                    index.has_min_hits(s1.seq_at(i), k, cfg.min_hits)
                                        || index.has_min_hits(s2.seq_at(i), k, cfg.min_hits)
                                })
                                .collect()
                        });

                        for (i, kflag) in keep.into_iter().enumerate() {
                            if kflag {
                                s1.write_record(i, &mut w1).map_err(|e| e.to_string())?;
                                s2.write_record(i, &mut w2).map_err(|e| e.to_string())?;
                                matched_pairs += 1;
                            }
                        }

                        let _ = free1.send(s1);
                        let _ = free2.send(s2);
                    }
                    (None, None) => break,
                    (Some(r1), None) => {
                        let _ = r1?;
                        if !warned_uneven {
                            logger.warn("Paired-end FASTQ files have unequal record counts; stopping at shorter EOF");
                        }
                        break;
                    }
                    (None, Some(r2)) => {
                        let _ = r2?;
                        if !warned_uneven {
                            logger.warn("Paired-end FASTQ files have unequal record counts; stopping at shorter EOF");
                        }
                        break;
                    }
                }
            }
            drop(rx1);
            drop(rx2);
            drop(free1);
            drop(free2);
            Ok(())
        });
        loop_res?;

        w1.flush().map_err(|e| e.to_string())?;
        w2.flush().map_err(|e| e.to_string())?;
        w1.into_inner()
            .map_err(|e| e.into_error().to_string())?
            .finish()
            .map_err(|e| e.to_string())?;
        w2.into_inner()
            .map_err(|e| e.into_error().to_string())?
            .finish()
            .map_err(|e| e.to_string())?;

        logger.output(&format!("R1 reads written to: {}", out1.display()));
        logger.output(&format!("R2 reads written to: {}", out2.display()));
        logger.info(&format!(
            "SEXmer reads complete | mode=paired-end | pairs={} | retained={} | elapsed={:.1} s",
            fmt_commas(total_pairs),
            fmt_commas(matched_pairs),
            logger.elapsed_secs()
        ));

        Ok(ReadsResult {
            paired: true,
            output_files: vec![out1, out2],
            total_reads_or_pairs: total_pairs,
            matched_reads_or_pairs: matched_pairs,
        })
    } else {
        logger.info("Read mode: single/long-read");
        let out = cfg.outdir.join(format!("{}.sexmer.fq.gz", cfg.prefix));
        let mut w = create_gzip_writer(&out).map_err(|e| e.to_string())?;

        let mut total_reads = 0u64;
        let mut matched_reads = 0u64;

        let loop_res: Result<(), String> = std::thread::scope(|scope| {
            let (rx, free) = spawn_slab_reader(scope, &cfg.reads[0]);
            while let Ok(res) = rx.recv() {
                let slab = res?;
                let n = slab.len();
                if n == 0 {
                    break;
                }
                total_reads += n as u64;

                let keep: Vec<bool> = pool.install(|| {
                    (0..n)
                        .into_par_iter()
                        .map(|i| index.has_min_hits(slab.seq_at(i), k, cfg.min_hits))
                        .collect()
                });

                for (i, kflag) in keep.into_iter().enumerate() {
                    if kflag {
                        slab.write_record(i, &mut w).map_err(|e| e.to_string())?;
                        matched_reads += 1;
                    }
                }
                let _ = free.send(slab);
            }
            drop(rx);
            drop(free);
            Ok(())
        });
        loop_res?;

        w.flush().map_err(|e| e.to_string())?;
        w.into_inner()
            .map_err(|e| e.into_error().to_string())?
            .finish()
            .map_err(|e| e.to_string())?;

        logger.output(&format!("Reads written to: {}", out.display()));
        logger.info(&format!(
            "SEXmer reads complete | mode=single/long-read | reads={} | retained={} | elapsed={:.1} s",
            fmt_commas(total_reads),
            fmt_commas(matched_reads),
            logger.elapsed_secs()
        ));

        Ok(ReadsResult {
            paired: false,
            output_files: vec![out],
            total_reads_or_pairs: total_reads,
            matched_reads_or_pairs: matched_reads,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    #[test]
    fn test_rolling_marker_hits_and_paired_determinism() {
        let dir = std::env::temp_dir().join(format!("sexmer_reads_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // 3 consecutive 7-mers from "ACGTACGTAC": ACGTACG, CGTACGT, GTACGTA
        let markers = dir.join("markers.fa");
        fs::write(&markers, ">m1\nACGTACG\n>m2\nCGTACGT\n>m3\nGTACGTA\n").unwrap();

        let r1 = dir.join("sample_1.fq");
        let r2 = dir.join("sample_2.fq");
        fs::write(
            &r1,
            "@read1/1\nACGTACGTAC\n+\nIIIIIIIIII\n\
             @read2/1\nACGTNNCGTA\n+\nIIIIIIIIII\n\
             @read3/1\nACGTACGTTT\n+\nIIIIIIIIII\n",
        )
        .unwrap();
        fs::write(
            &r2,
            "@read1/2\nTTTTTTTTTT\n+\nIIIIIIIIII\n\
             @read2/2\nTTACGTACGT\n+\nIIIIIIIIII\n\
             @read3/2\nGGGGGGGGGG\n+\nIIIIIIIIII\n",
        )
        .unwrap();

        let logger = Logger::new_stderr_only();
        let out1 = dir.join("t1");
        let out4 = dir.join("t4");
        let res1 = run_reads(
            &ReadsConfig {
                markers: markers.clone(),
                reads: vec![r1.clone(), r2.clone()],
                prefix: "p".into(),
                outdir: out1.clone(),
                k: None,
                min_hits: 3,
                threads: 1,
            },
            &logger,
        )
        .unwrap();
        let res4 = run_reads(
            &ReadsConfig {
                markers,
                reads: vec![r1, r2],
                prefix: "p".into(),
                outdir: out4.clone(),
                k: None,
                min_hits: 3,
                threads: 4,
            },
            &logger,
        )
        .unwrap();

        assert_eq!(res1.total_reads_or_pairs, 3);
        assert_eq!(res1.matched_reads_or_pairs, 2);
        assert_eq!(res4.matched_reads_or_pairs, 2);

        let mut b1 = Vec::new();
        let mut b4 = Vec::new();
        fs::File::open(&res1.output_files[0])
            .unwrap()
            .read_to_end(&mut b1)
            .unwrap();
        fs::File::open(&res4.output_files[0])
            .unwrap()
            .read_to_end(&mut b4)
            .unwrap();
        assert_eq!(b1, b4);

        let _ = fs::remove_dir_all(&dir);
    }
}
