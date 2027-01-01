//! Genome-wide sex-specific k-mer mapper and pure-Rust `minimap2-pure-rs` read validation (`SEXmer map`).
//!
//! - K-mer mode: streaming rolling 2-bit scanner across chromosomes with Rayon parallelism,
//!   0-based half-open sliding windows, and valid-ACGT site normalization (`hits_per_10kb`).
//! - Read validation mode: 100% pure-Rust `minimap2-pure-rs` with streaming multi-part index
//!   (`IdxReader`, 2 Gb batch size) supporting short (`sr`), HiFi (`hifi`), and ONT (`ont`) reads
//!   natively with zero SAM temp files, zero 500 Mb chromosome chunking, and zero 6 kb read splitting!

use crate::kmer::{encode_dna_u128, kmer_mask_u128, kmer_mask_u64, revcomp_u128, BASE_TO_2BIT};
use crate::log::{build_thread_pool, fmt_commas, Logger};
use crate::seqio::{detect_paired_end, FastxReader, SeqRecord};
use minimap2::flags::{CigarOp, MapFlags};
use minimap2::index::reader::IdxReader;
use minimap2::map::{map_frag_queries, map_query};
use minimap2::prelude::*;
use minimap2::types::Cigar;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const SMALL_BATCH_BASES: usize = 32 * 1024 * 1024;
const CHROM_PARALLEL_THRESHOLD: usize = 8 * 1024 * 1024;
const MM2_INDEX_BATCH_BASES: u64 = 700_000_000;
const MM2_STREAM_BATCH_BASES: usize = 700_000_000;
/// Maximum single sequence length passed directly to minimap2 (safely below `i32::MAX` = 2.147 Gb).
/// Chromosomes longer than this (e.g. 3-4 Gb chromosomes in Zamia integrifolia) are transparently
/// split into overlapping chunks during read alignment and translated back to 64-bit coordinates.
const MM2_MAX_CHROM_LEN: usize = 1_500_000_000;
const MM2_CHUNK_LEN: usize = 750_000_000;
const MM2_CHUNK_OVERLAP: usize = 100_000;

/// Detect BGZF (blocked gzip, RFC 1952 FEXTRA + 'BC' subfield) which requires `MultiGzDecoder`.
fn is_bgzf_file(path: &Path) -> std::io::Result<bool> {
    use std::io::Read;
    let mut f = File::open(path)?;
    let mut hdr = [0u8; 16];
    let n = f.read(&mut hdr)?;
    Ok(n >= 14
        && hdr[0] == 0x1f
        && hdr[1] == 0x8b
        && hdr[2] == 0x08
        && (hdr[3] & 0x04) != 0
        && hdr[12] == b'B'
        && hdr[13] == b'C')
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MapPreset {
    Auto,
    Sr,
    Hifi,
    Ont,
}

impl MapPreset {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(MapPreset::Auto),
            "sr" | "short" => Ok(MapPreset::Sr),
            "hifi" | "map-hifi" | "pacbio" | "ccs" => Ok(MapPreset::Hifi),
            "ont" | "map-ont" | "long" | "nanopore" => Ok(MapPreset::Ont),
            _ => Err(format!(
                "Invalid preset '{}': expected one of auto, sr, hifi, ont",
                s
            )),
        }
    }

    pub fn mm2_name(&self) -> &'static str {
        match self {
            MapPreset::Auto | MapPreset::Sr => "sr",
            MapPreset::Hifi => "map-hifi",
            MapPreset::Ont => "map-ont",
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            MapPreset::Auto => "auto",
            MapPreset::Sr => "sr",
            MapPreset::Hifi => "hifi",
            MapPreset::Ont => "ont",
        }
    }
}

/// Automatically detect sequencing technology (`sr`, `hifi`, or `ont`) by inspecting up to
/// 1,000 reads for median read length, Phred+33 quality scores (when FASTQ), and `/ccs` headers.
fn detect_read_preset(read_files: &[PathBuf]) -> Result<(MapPreset, usize, Option<f64>), String> {
    const MAX_SAMPLE_READS: usize = 1000;
    const MAX_QUAL_BASES_PER_READ: usize = 20_000;

    let mut lengths: Vec<usize> = Vec::with_capacity(MAX_SAMPLE_READS);
    let mut qual_sum = 0u64;
    let mut qual_bases = 0u64;
    let mut ccs_hits = 0usize;

    let mut reader = FastxReader::open(&read_files[0])
        .map_err(|e| format!("Failed opening reads '{}' for preset detection: {}", read_files[0].display(), e))?;
    let mut rec = SeqRecord::default();

    while lengths.len() < MAX_SAMPLE_READS
        && reader
            .next_record(&mut rec)
            .map_err(|e| format!("Failed reading '{}' for preset detection: {}", read_files[0].display(), e))?
    {
        if rec.seq.is_empty() {
            continue;
        }
        lengths.push(rec.seq.len());
        if !rec.qual.is_empty() {
            let take = rec.qual.len().min(MAX_QUAL_BASES_PER_READ);
            for &q in &rec.qual[..take] {
                qual_sum += q.saturating_sub(33) as u64;
            }
            qual_bases += take as u64;
        }
        if rec.id().windows(4).any(|w| w == b"/ccs") {
            ccs_hits += 1;
        }
    }

    if lengths.is_empty() {
        return Ok((MapPreset::Sr, 0, None));
    }

    lengths.sort_unstable();
    let median_len = lengths[lengths.len() / 2];
    let mean_q = if qual_bases > 0 {
        Some(qual_sum as f64 / qual_bases as f64)
    } else {
        None
    };

    let detected = if median_len <= 600 {
        MapPreset::Sr
    } else if let Some(q) = mean_q {
        // High-accuracy long reads (PacBio HiFi / ONT Q20+ R10.4.1 SUP) use map-hifi;
        // noisier long reads (<Q20) use map-ont for high sensitivity.
        if q >= 20.0 {
            MapPreset::Hifi
        } else {
            MapPreset::Ont
        }
    } else if ccs_hits * 2 >= lengths.len() {
        MapPreset::Hifi
    } else {
        MapPreset::Ont
    };

    Ok((detected, median_len, mean_q))
}

#[derive(Clone, Debug)]
pub struct MapConfig {
    pub genome: PathBuf,
    pub markers: PathBuf,
    pub prefix: String,
    pub outdir: PathBuf,
    pub k: Option<usize>,
    pub window: usize,
    pub step: usize,
    pub reads: Vec<PathBuf>,
    pub preset: MapPreset,
    pub threads: usize,
}

#[derive(Clone, Debug)]
pub struct WindowPoint {
    pub chr_idx: u32,
    pub start: u64,
    pub end: u64,
    pub value: f32,
}

#[derive(Clone, Debug)]
pub struct ManhattanData {
    pub chroms: Vec<(String, usize)>, // (name, length)
    pub points: Vec<WindowPoint>,
    pub y_label: String,
}

#[derive(Clone, Debug)]
pub struct CandidateSdr {
    pub chr: String,
    pub start: u64,
    pub end: u64,
    pub length_bp: u64,
    pub peak_value: f64,
    pub fold_over_baseline: f64,
    pub n_windows: usize,
    pub source: &'static str,
}

#[derive(Clone, Debug)]
pub struct MapResult {
    pub kmer_tsv_path: PathBuf,
    pub kmer_manhattan: ManhattanData,
    pub reads_tsv_path: Option<PathBuf>,
    pub reads_manhattan: Option<ManhattanData>,
    pub sdr_tsv_path: Option<PathBuf>,
    pub candidate_sdrs: Vec<CandidateSdr>,
}

enum MarkerSet {
    U64(FxHashSet<u64>),
    U128(FxHashSet<u128>),
}

impl MarkerSet {
    fn len(&self) -> usize {
        match self {
            MarkerSet::U64(s) => s.len(),
            MarkerSet::U128(s) => s.len(),
        }
    }
}

fn load_map_markers(
    path: &Path,
    expected_k: Option<usize>,
) -> Result<(MarkerSet, usize, usize), String> {
    let mut reader = FastxReader::open(path)
        .map_err(|e| format!("Failed opening marker FASTA '{}': {}", path.display(), e))?;
    let mut rec = SeqRecord::default();
    let mut k = expected_k.unwrap_or(0);
    let mut raw_count = 0usize;
    let mut fwd_and_rc: Vec<u128> = Vec::new();

    while reader
        .next_record(&mut rec)
        .map_err(|e| format!("Failed reading marker FASTA '{}': {}", path.display(), e))?
    {
        if rec.seq.is_empty() {
            continue;
        }
        if k == 0 {
            k = rec.seq.len();
            if k == 0 || k > 63 {
                return Err(format!(
                    "Auto-detected k={} out of valid range 1..=63 in '{}'",
                    k,
                    path.display()
                ));
            }
        }
        if rec.seq.len() != k {
            return Err(format!(
                "Marker length mismatch in '{}': expected {}, got {} in '{}'",
                path.display(),
                k,
                rec.seq.len(),
                String::from_utf8_lossy(rec.id())
            ));
        }
        let code = encode_dna_u128(&rec.seq).ok_or_else(|| {
            format!(
                "Marker contains non-ACGT base in '{}', record '{}'",
                path.display(),
                String::from_utf8_lossy(rec.id())
            )
        })?;
        let rc = revcomp_u128(code, k);
        fwd_and_rc.push(code);
        fwd_and_rc.push(rc);
        raw_count += 1;
    }
    if raw_count == 0 {
        return Err(format!("No markers found in '{}'", path.display()));
    }

    let set = if k <= 32 {
        let mut s = FxHashSet::with_capacity_and_hasher(fwd_and_rc.len(), Default::default());
        for c in fwd_and_rc {
            s.insert(c as u64);
        }
        MarkerSet::U64(s)
    } else {
        let mut s = FxHashSet::with_capacity_and_hasher(fwd_and_rc.len(), Default::default());
        for c in fwd_and_rc {
            s.insert(c);
        }
        MarkerSet::U128(s)
    };
    Ok((set, k, raw_count))
}

struct ChromScanResult {
    chrom: String,
    seq_len: usize,
    valid_kmers: u64,
    skipped_non_acgt: u64,
    total_hits: u64,
    windows: Vec<(usize, usize, u32, f64)>,
}

fn count_valid_sites(
    q_start: usize,
    q_end: usize,
    intervals: &[(usize, usize)],
    hint: &mut usize,
) -> usize {
    if q_end < q_start {
        return 0;
    }
    let n = intervals.len();
    let mut i = *hint;
    while i < n && intervals[i].1 < q_start {
        i += 1;
    }
    *hint = i;
    let mut total = 0usize;
    while i < n && intervals[i].0 <= q_end {
        let (a, b) = intervals[i];
        let left = q_start.max(a);
        let right = q_end.min(b);
        if right >= left {
            total += right - left + 1;
        }
        i += 1;
    }
    total
}

/// Scan a single chromosome using intra-chromosome Rayon chunking when large (>16 Mb)
/// so giant plant chromosomes (e.g., 1 Gb Cycas) still saturate all CPU cores!
fn scan_chrom_2bit(
    chrom: String,
    seq: &[u8],
    markers: &MarkerSet,
    k: usize,
    window: usize,
    step: usize,
    allow_inner_par: bool,
) -> ChromScanResult {
    let seq_len = seq.len();
    if seq_len < k {
        return ChromScanResult {
            chrom,
            seq_len,
            valid_kmers: 0,
            skipped_non_acgt: 0,
            total_hits: 0,
            windows: Vec::new(),
        };
    }

    let nwin = (seq_len - k) / step + 1;
    let span = window - k;
    let nwin_last = nwin - 1;

    // Scan slice `[chunk_start .. chunk_end)` emitting k-mers starting in `[chunk_start .. emit_end)`
    let scan_chunk = |chunk_start: usize, emit_end: usize| -> (u64, Vec<usize>, Vec<(usize, usize)>) {
        let slice_end = (emit_end + k - 1).min(seq_len);
        let slice = &seq[chunk_start..slice_end];
        let mut valid_kmers = 0u64;
        let mut hit_positions: Vec<usize> = Vec::new();
        let mut valid_intervals: Vec<(usize, usize)> = Vec::new();

        macro_rules! scan_loop {
            ($set:expr, $ty:ty, $mask:expr) => {{
                let mut code: $ty = 0;
                let mut run = 0usize;
                let mut run_start = chunk_start;
                for (local_pos, &b) in slice.iter().enumerate() {
                    let gpos = chunk_start + local_pos;
                    let v = BASE_TO_2BIT[b as usize];
                    if v == 0xFF {
                        if run >= k {
                            let iv_end = (gpos - k).min(emit_end.saturating_sub(1));
                            if run_start <= iv_end {
                                valid_intervals.push((run_start, iv_end));
                            }
                        }
                        code = 0;
                        run = 0;
                        run_start = gpos + 1;
                        continue;
                    }
                    if run == 0 {
                        run_start = gpos;
                    }
                    code = ((code << 2) | (v as $ty)) & $mask;
                    run += 1;
                    if run < k {
                        continue;
                    }
                    let kmer_start = gpos + 1 - k;
                    if kmer_start >= emit_end {
                        break;
                    }
                    valid_kmers += 1;
                    if $set.contains(&code) {
                        hit_positions.push(kmer_start);
                    }
                }
                if run >= k {
                    let iv_end = (slice_end - k).min(emit_end.saturating_sub(1));
                    if run_start <= iv_end {
                        valid_intervals.push((run_start, iv_end));
                    }
                }
            }};
        }

        match markers {
            MarkerSet::U64(set) => {
                let mask = kmer_mask_u64(k);
                scan_loop!(set, u64, mask);
            }
            MarkerSet::U128(set) => {
                let mask = kmer_mask_u128(k);
                scan_loop!(set, u128, mask);
            }
        }
        (valid_kmers, hit_positions, valid_intervals)
    };

    let kmer_limit = seq_len - k + 1;
    let n_threads = rayon::current_num_threads().max(1);
    let mut counts = vec![0u32; nwin];
    let mut valid_kmers = 0u64;
    let mut total_hits = 0u64;
    let mut valid_intervals: Vec<(usize, usize)> = Vec::new();

    type ChunkScanOut = (u64, Vec<usize>, Vec<(usize, usize)>);
    if allow_inner_par && n_threads > 1 && seq_len >= CHROM_PARALLEL_THRESHOLD {
        let chunk_sz = kmer_limit.div_ceil(n_threads);
        let ranges: Vec<(usize, usize)> = (0..n_threads)
            .filter_map(|t| {
                let s = t * chunk_sz;
                let e = ((t + 1) * chunk_sz).min(kmer_limit);
                if s < e { Some((s, e)) } else { None }
            })
            .collect();
        let parts: Vec<ChunkScanOut> = ranges
            .into_par_iter()
            .map(|(s, e)| scan_chunk(s, e))
            .collect();

        for (vk, hits, ivs) in parts {
            valid_kmers += vk;
            total_hits += hits.len() as u64;
            for kmer_start in hits {
                let i_min = if kmer_start <= span {
                    0
                } else {
                    (kmer_start - span).div_ceil(step)
                };
                let i_max = (kmer_start / step).min(nwin_last);
                for (offset, slot) in counts[i_min..=i_max].iter_mut().enumerate() {
                    let idx = i_min + offset;
                    let start = idx * step;
                    let end = (start + window).min(seq_len);
                    if kmer_start + k <= end {
                        *slot += 1;
                    }
                }
            }
            for (a, b) in ivs {
                if let Some(last) = valid_intervals.last_mut() {
                    if last.1 + 1 == a {
                        last.1 = b;
                        continue;
                    }
                }
                valid_intervals.push((a, b));
            }
        }
    } else {
        let (vk, hits, ivs) = scan_chunk(0, kmer_limit);
        valid_kmers = vk;
        total_hits = hits.len() as u64;
        valid_intervals = ivs;
        for kmer_start in hits {
            let i_min = if kmer_start <= span {
                0
            } else {
                (kmer_start - span).div_ceil(step)
            };
            let i_max = (kmer_start / step).min(nwin_last);
            for (offset, slot) in counts[i_min..=i_max].iter_mut().enumerate() {
                let idx = i_min + offset;
                let start = idx * step;
                let end = (start + window).min(seq_len);
                if kmer_start + k <= end {
                    *slot += 1;
                }
            }
        }
    }

    let total_possible = kmer_limit as u64;
    let skipped_non_acgt = total_possible.saturating_sub(valid_kmers);

    let mut windows = Vec::with_capacity(nwin);
    let mut hint = 0usize;
    for (idx, &hits) in counts.iter().enumerate() {
        let start = idx * step;
        let end = (start + window).min(seq_len);
        let valid_sites = count_valid_sites(start, end - k, &valid_intervals, &mut hint);
        let density = if valid_sites > 0 {
            (hits as f64 / valid_sites as f64) * 10_000.0
        } else {
            0.0
        };
        windows.push((start, end, hits, density));
    }

    ChromScanResult {
        chrom,
        seq_len,
        valid_kmers,
        skipped_non_acgt,
        total_hits,
        windows,
    }
}

/// Compact aligned reference interval storage: avoids per-read `Vec` heap allocations for the
/// common single-block case while preserving exact multi-block CIGAR coordinates for gapped/spliced reads.
#[derive(Clone, Debug)]
enum HitSpans {
    Single(usize, usize),
    Multi(Vec<(usize, usize)>),
}

/// Extract aligned reference intervals `[start, end)` from a minimap2 `AlignReg`, shifted by `offset`.
fn reg_aligned_spans(reg: &AlignReg, offset: usize) -> Option<HitSpans> {
    let rs = reg.rs.max(0) as usize;
    let re = reg.re.max(0) as usize;
    if re <= rs {
        return None;
    }
    if let Some(ref extra) = reg.extra {
        if !extra.cigar.is_empty() {
            let mut first: Option<(usize, usize)> = None;
            let mut multi: Option<Vec<(usize, usize)>> = None;
            let mut ref_pos = rs;
            for &cval in &extra.cigar.0 {
                let (op, len) = Cigar::decode(cval);
                let l = len as usize;
                match op {
                    CigarOp::Match | CigarOp::EqMatch | CigarOp::XMismatch => {
                        if l > 0 {
                            let s = offset + ref_pos;
                            let e = s + l;
                            if let Some(ref mut v) = multi {
                                if let Some(last) = v.last_mut() {
                                    if last.1 == s {
                                        last.1 = e;
                                    } else {
                                        v.push((s, e));
                                    }
                                }
                            } else if let Some((fs, fe)) = first {
                                if fe == s {
                                    first = Some((fs, e));
                                } else {
                                    multi = Some(vec![(fs, fe), (s, e)]);
                                }
                            } else {
                                first = Some((s, e));
                            }
                            ref_pos += l;
                        }
                    }
                    CigarOp::Del | CigarOp::NSkip => {
                        ref_pos += l;
                    }
                    _ => {}
                }
            }
            if let Some(v) = multi {
                return Some(HitSpans::Multi(v));
            }
            if let Some((s, e)) = first {
                return Some(HitSpans::Single(s, e));
            }
        }
    }
    Some(HitSpans::Single(offset + rs, offset + re))
}

struct CoveragePrefix {
    points: Vec<usize>,
    prefix: Vec<u64>,
    coverage: Vec<i64>,
}

impl CoveragePrefix {
    fn from_events(mut events: Vec<(usize, i32)>, chrom_len: usize) -> Self {
        if chrom_len == 0 {
            return Self {
                points: vec![0],
                prefix: vec![0],
                coverage: Vec::new(),
            };
        }
        if events.is_empty() {
            return Self {
                points: vec![0, chrom_len],
                prefix: vec![0, 0],
                coverage: vec![0],
            };
        }
        events.sort_unstable_by_key(|&(pos, _)| pos);
        let mut points = vec![0usize];
        let mut prefix = vec![0u64];
        let mut coverage = Vec::new();
        let mut cov = 0i64;
        let mut prev = 0usize;
        let mut i = 0usize;
        let n = events.len();

        while i < n {
            let pos = events[i].0.min(chrom_len);
            if pos > prev {
                coverage.push(cov);
                let add = (cov.max(0) as u64) * ((pos - prev) as u64);
                prefix.push(*prefix.last().unwrap() + add);
                points.push(pos);
                prev = pos;
            }
            let mut delta = 0i64;
            while i < n && events[i].0.min(chrom_len) == pos {
                delta += events[i].1 as i64;
                i += 1;
            }
            cov += delta;
            if prev >= chrom_len {
                break;
            }
        }
        if chrom_len > prev {
            coverage.push(cov);
            let add = (cov.max(0) as u64) * ((chrom_len - prev) as u64);
            prefix.push(*prefix.last().unwrap() + add);
            points.push(chrom_len);
        }
        Self {
            points,
            prefix,
            coverage,
        }
    }

    fn integral(&self, x: usize) -> u64 {
        if self.points.is_empty() || x <= self.points[0] {
            return 0;
        }
        let last = *self.points.last().unwrap();
        if x >= last {
            return *self.prefix.last().unwrap();
        }
        let idx = self.points.partition_point(|&p| p <= x).saturating_sub(1);
        if idx >= self.coverage.len() {
            return *self.prefix.last().unwrap();
        }
        let cov = self.coverage[idx].max(0) as u64;
        self.prefix[idx] + cov * ((x - self.points[idx]) as u64)
    }
}

/// Pure-Rust `minimap2-pure-rs` read validation using streaming multi-part index (`IdxReader`)
/// with automatic overlapping chunking for giant chromosomes (>1.5 Gb, e.g. 3-4 Gb cycad chromosomes).
#[allow(clippy::too_many_arguments)]
fn run_read_validation(
    genome_path: &Path,
    chroms: &[(String, usize)],
    read_files: &[PathBuf],
    preset_kind: MapPreset,
    window: usize,
    step: usize,
    out_tsv: &Path,
    pool: &rayon::ThreadPool,
    logger: &Logger,
) -> Result<ManhattanData, String> {
    run_read_validation_with_limits(
        genome_path,
        chroms,
        read_files,
        preset_kind,
        window,
        step,
        out_tsv,
        pool,
        logger,
        MM2_MAX_CHROM_LEN,
        MM2_CHUNK_LEN,
        MM2_CHUNK_OVERLAP,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_read_validation_with_limits(
    genome_path: &Path,
    chroms: &[(String, usize)],
    read_files: &[PathBuf],
    preset_kind: MapPreset,
    window: usize,
    step: usize,
    out_tsv: &Path,
    pool: &rayon::ThreadPool,
    logger: &Logger,
    max_chrom_len: usize,
    chunk_len: usize,
    chunk_overlap: usize,
) -> Result<ManhattanData, String> {
    let effective_preset = if preset_kind == MapPreset::Auto {
        let (det, med_len, mean_q) = detect_read_preset(read_files)?;
        let q_str = match mean_q {
            Some(q) => format!("{:.1}", q),
            None => "NA (FASTA)".to_string(),
        };
        logger.info(&format!(
            "Auto-detected read preset: {} (median_len={} bp, mean_Q={})",
            det.as_str(),
            fmt_commas(med_len as u64),
            q_str
        ));
        det
    } else {
        preset_kind
    };

    logger.info(&format!(
        "Read validation started | engine=minimap2-pure-rs | preset={} | files={}",
        effective_preset.as_str(),
        read_files.len()
    ));

    // Load extracted sex-specific reads (usually compact: a few thousand to a few hundred thousand reads)
    let is_paired = if effective_preset == MapPreset::Sr && read_files.len() == 2 {
        let (fn_m, hd_m, _, _) = detect_paired_end(&read_files[0], &read_files[1])
            .map_err(|e| format!("Failed checking read pair: {}", e))?;
        fn_m || hd_m
    } else {
        false
    };

    enum QuerySet {
        Paired(Vec<(String, Vec<u8>, Vec<u8>)>),
        Single(Vec<(String, Vec<u8>)>),
    }

    let queries = if is_paired {
        logger.info("Read validation mode: paired-end");
        let mut r1 = FastxReader::open(&read_files[0]).map_err(|e| e.to_string())?;
        let mut r2 = FastxReader::open(&read_files[1]).map_err(|e| e.to_string())?;
        let mut rec1 = SeqRecord::default();
        let mut rec2 = SeqRecord::default();
        let mut pairs = Vec::new();
        while r1.next_record(&mut rec1).map_err(|e| e.to_string())?
            && r2.next_record(&mut rec2).map_err(|e| e.to_string())?
        {
            let qn = String::from_utf8_lossy(rec1.id()).to_string();
            pairs.push((qn, rec1.seq.clone(), rec2.seq.clone()));
        }
        QuerySet::Paired(pairs)
    } else {
        logger.info("Read validation mode: single/long-read");
        let mut singles = Vec::new();
        for rf in read_files {
            let mut r = FastxReader::open(rf).map_err(|e| e.to_string())?;
            let mut rec = SeqRecord::default();
            while r.next_record(&mut rec).map_err(|e| e.to_string())? {
                let qn = String::from_utf8_lossy(rec.id()).to_string();
                singles.push((qn, rec.seq.clone()));
            }
        }
        QuerySet::Single(singles)
    };

    let n_slots = match &queries {
        QuerySet::Paired(v) => v.len() * 2,
        QuerySet::Single(v) => v.len(),
    };
    logger.info(&format!(
        "Loaded {} query sequence(s) for pure-Rust minimap2 alignment",
        fmt_commas(n_slots as u64)
    ));

    // Guard against empty extracted read files (emit zero-depth windows without indexing the genome)
    if n_slots == 0 {
        logger.warn("No reads found in input read file(s); writing zero-depth read windows");
        let mut w = BufWriter::with_capacity(
            512 * 1024,
            File::create(out_tsv).map_err(|e| e.to_string())?,
        );
        writeln!(w, "chr\tstart\tend\tdepth").map_err(|e| e.to_string())?;
        let mut points = Vec::new();
        for (chr_idx, (chrom, chr_len)) in chroms.iter().enumerate() {
            let mut start = 0usize;
            while start < *chr_len {
                let end = (start + window).min(*chr_len);
                writeln!(w, "{}\t{}\t{}\t0.000000", chrom, start, end)
                    .map_err(|e| e.to_string())?;
                points.push(WindowPoint {
                    chr_idx: chr_idx as u32,
                    start: start as u64,
                    end: end as u64,
                    value: 0.0,
                });
                start += step;
            }
        }
        w.flush().map_err(|e| e.to_string())?;
        return Ok(ManhattanData {
            chroms: chroms.to_vec(),
            points,
            y_label: "Reads depth".into(),
        });
    }

    let (io, base_mo) = preset(effective_preset.mm2_name()).map_err(|e| {
        format!(
            "Failed setting minimap2 preset '{}': {}",
            effective_preset.mm2_name(),
            e
        )
    })?;

    let chrom_name_to_idx: FxHashMap<&str, usize> = chroms
        .iter()
        .enumerate()
        .map(|(i, (name, _))| (name.as_str(), i))
        .collect();

    // Best primary alignment per query slot across all index parts: (score, chrom_idx, spans)
    type AlnHit = (i32, usize, HitSpans);
    type SlotHit = (usize, i32, usize, HitSpans);
    let mut best_hits: Vec<Option<AlnHit>> = vec![None; n_slots];

    let align_index_part = |mi: &MmIdx,
                            part_num: usize,
                            rid_to_origin: &[Option<(usize, usize)>],
                            best_hits: &mut [Option<AlnHit>]| {
        logger.info(&format!(
            "Aligning against minimap2 index part {} ({} target sequence(s))...",
            part_num,
            mi.seqs.len()
        ));

        let mut mo = base_mo.clone();
        mo.flag |= MapFlags::CIGAR;
        if is_paired {
            mo.flag |= MapFlags::SR | MapFlags::FRAG_MODE | MapFlags::WEAK_PAIRING;
        }
        mapopt_update(&mut mo, mi);

        let part_hits: Vec<SlotHit> = pool.install(|| match &queries {
            QuerySet::Paired(pairs) => pairs
                .par_iter()
                .enumerate()
                .flat_map_iter(|(pair_idx, (qn, s1, s2))| {
                    let results = map_frag_queries(mi, &mo, qn, &[s1.as_slice(), s2.as_slice()]);
                    let mut out = Vec::with_capacity(2);
                    for (mate_i, mres) in results.into_iter().enumerate() {
                        if let Some(reg) = mres
                            .regs
                            .iter()
                            .find(|r| r.parent == r.id && r.rid >= 0)
                            .or_else(|| mres.regs.first())
                        {
                            if let Some(Some((gidx, offset))) = rid_to_origin.get(reg.rid as usize)
                            {
                                if let Some(spans) = reg_aligned_spans(reg, *offset) {
                                    out.push((pair_idx * 2 + mate_i, reg.score, *gidx, spans));
                                }
                            }
                        }
                    }
                    out
                })
                .collect(),
            QuerySet::Single(singles) => singles
                .par_iter()
                .enumerate()
                .filter_map(|(idx, (qn, seq))| {
                    let mres = map_query(mi, &mo, qn, seq);
                    let reg = mres
                        .regs
                        .iter()
                        .find(|r| r.parent == r.id && r.rid >= 0)
                        .or_else(|| mres.regs.first())?;
                    let (gidx, offset) = (*rid_to_origin.get(reg.rid as usize)?)?;
                    let spans = reg_aligned_spans(reg, offset)?;
                    Some((idx, reg.score, gidx, spans))
                })
                .collect(),
        });

        for (slot, score, gidx, spans) in part_hits {
            let replace = match &best_hits[slot] {
                None => true,
                Some((prev_score, _, _)) => score > *prev_score,
            };
            if replace {
                best_hits[slot] = Some((score, gidx, spans));
            }
        }
    };

    let run_chunked_stream = |best_hits: &mut [Option<AlnHit>]| -> Result<(), String> {
        let is_hpc = io.flag.contains(IdxFlags::HPC);
        let mut reader = FastxReader::open(genome_path)
            .map_err(|e| format!("Failed opening genome '{}': {}", genome_path.display(), e))?;
        let mut rec = SeqRecord::default();
        let mut batch_names: Vec<String> = Vec::new();
        let mut batch_seqs: Vec<Vec<u8>> = Vec::new();
        let mut batch_origins: Vec<Option<(usize, usize)>> = Vec::new();
        let mut batch_bases = 0usize;
        let mut part_num = 0usize;

        let flush_batch = |batch_names: &mut Vec<String>,
                           batch_seqs: &mut Vec<Vec<u8>>,
                           batch_origins: &mut Vec<Option<(usize, usize)>>,
                           part_num: &mut usize,
                           best_hits: &mut [Option<AlnHit>]|
         -> Result<(), String> {
            if batch_seqs.is_empty() {
                return Ok(());
            }
            let seq_refs: Vec<&[u8]> = batch_seqs.iter().map(|s| s.as_slice()).collect();
            let name_refs: Vec<&str> = batch_names.iter().map(|s| s.as_str()).collect();
            if let Some(mi) = MmIdx::build_from_str(
                io.w as i32,
                io.k as i32,
                is_hpc,
                io.bucket_bits as i32,
                &seq_refs,
                Some(&name_refs),
            ) {
                *part_num += 1;
                align_index_part(&mi, *part_num, batch_origins, best_hits);
            }
            batch_names.clear();
            batch_seqs.clear();
            batch_origins.clear();
            Ok(())
        };

        let chunk_step = chunk_len.saturating_sub(chunk_overlap).max(1);

        while reader
            .next_record(&mut rec)
            .map_err(|e| format!("Failed reading genome '{}': {}", genome_path.display(), e))?
        {
            if rec.seq.is_empty() {
                continue;
            }
            let name = String::from_utf8_lossy(rec.id()).to_string();
            let gidx = chrom_name_to_idx.get(name.as_str()).copied();
            let len = rec.seq.len();

            if len > max_chrom_len {
                // Flush pending normal contigs before indexing overlapping chunks of a giant (>1.5 Gb) chromosome
                flush_batch(
                    &mut batch_names,
                    &mut batch_seqs,
                    &mut batch_origins,
                    &mut part_num,
                    best_hits,
                )?;
                batch_bases = 0;

                let mut cstart = 0usize;
                let mut cidx = 0usize;
                while cstart < len {
                    let cend = (cstart + chunk_len).min(len);
                    cidx += 1;
                    let cname = format!("{}__chunk{}", name, cidx);
                    let slice_ref = [&rec.seq[cstart..cend]];
                    let name_ref = [cname.as_str()];
                    let origin = [gidx.map(|g| (g, cstart))];
                    if let Some(mi) = MmIdx::build_from_str(
                        io.w as i32,
                        io.k as i32,
                        is_hpc,
                        io.bucket_bits as i32,
                        &slice_ref,
                        Some(&name_ref),
                    ) {
                        part_num += 1;
                        align_index_part(&mi, part_num, &origin, best_hits);
                    }
                    if cend >= len {
                        break;
                    }
                    cstart += chunk_step;
                }
            } else {
                if batch_bases > 0 && batch_bases + len > MM2_STREAM_BATCH_BASES {
                    flush_batch(
                        &mut batch_names,
                        &mut batch_seqs,
                        &mut batch_origins,
                        &mut part_num,
                        best_hits,
                    )?;
                    batch_bases = 0;
                }
                batch_names.push(name);
                batch_seqs.push(rec.seq.clone());
                batch_origins.push(gidx.map(|g| (g, 0)));
                batch_bases += len;
            }
        }
        flush_batch(
            &mut batch_names,
            &mut batch_seqs,
            &mut batch_origins,
            &mut part_num,
            best_hits,
        )?;
        Ok(())
    };

    let expected_total_bases: u64 = chroms.iter().map(|(_, l)| *l as u64).sum();
    let max_seen_len = chroms.iter().map(|(_, l)| *l).max().unwrap_or(0);
    let has_giant_chrom = max_seen_len > max_chrom_len;
    let bgzf = is_bgzf_file(genome_path).unwrap_or(false);

    if has_giant_chrom {
        logger.info(&format!(
            "Giant chromosome detected (max={} bp > {} bp limit); streaming with overlapping {} bp chunks ({} bp overlap) to avoid 32-bit coordinate overflow",
            fmt_commas(max_seen_len as u64),
            fmt_commas(max_chrom_len as u64),
            fmt_commas(chunk_len as u64),
            fmt_commas(chunk_overlap as u64),
        ));
        run_chunked_stream(&mut best_hits)?;
    } else if bgzf {
        logger.info("BGZF-compressed genome detected; streaming via MultiGzDecoder indexer");
        run_chunked_stream(&mut best_hits)?;
    } else {
        let genome_str = genome_path.to_string_lossy();
        let mut idx_reader = IdxReader::open(
            &genome_str,
            false,
            io.w as i32,
            io.k as i32,
            io.bucket_bits,
            io.flag,
            io.mini_batch_size,
            MM2_INDEX_BATCH_BASES,
        )
        .map_err(|e| {
            format!(
                "Failed opening genome for minimap2 index '{}': {}",
                genome_path.display(),
                e
            )
        })?;

        let mut part_num = 0usize;
        let mut indexed_seqs = 0usize;
        let mut indexed_bases = 0u64;
        while let Some(mi) = idx_reader
            .read_next()
            .map_err(|e| format!("Failed building minimap2 index part: {}", e))?
        {
            part_num += 1;
            indexed_seqs += mi.seqs.len();
            indexed_bases += mi.seqs.iter().map(|s| s.len as u64).sum::<u64>();
            let rid_to_origin: Vec<Option<(usize, usize)>> = mi
                .seqs
                .iter()
                .map(|s| chrom_name_to_idx.get(s.name.as_str()).map(|&g| (g, 0usize)))
                .collect();
            align_index_part(&mi, part_num, &rid_to_origin, &mut best_hits);
            // `mi` drops here before building next index part, keeping peak RAM bounded!
        }

        // Guard against non-BGZF multi-member `.fa.gz` (e.g. concatenated gzip streams),
        // where minimap2-pure-rs's single-member GzDecoder stops after the first member.
        if indexed_seqs < chroms.len() || indexed_bases < expected_total_bases {
            logger.info(&format!(
                "Multi-member gzip genome detected ({}/{} sequences indexed by single-stream reader); re-aligning via full MultiGzDecoder stream",
                indexed_seqs,
                chroms.len()
            ));
            best_hits.fill(None);
            run_chunked_stream(&mut best_hits)?;
        }
    }

    // Build sweep-line coverage events per chromosome
    let mut events_by_chr: Vec<Vec<(usize, i32)>> = vec![Vec::new(); chroms.len()];
    let mut aligned_count = 0u64;
    for hit in best_hits.into_iter().flatten() {
        let (_score, gidx, spans) = hit;
        let chr_len = chroms[gidx].1;
        let evs = &mut events_by_chr[gidx];
        let mut added = false;
        let mut push_span = |b_start: usize, b_end: usize| {
            let s = b_start.min(chr_len);
            let e = b_end.min(chr_len);
            if e > s {
                evs.push((s, 1));
                evs.push((e, -1));
                added = true;
            }
        };
        match spans {
            HitSpans::Single(s, e) => push_span(s, e),
            HitSpans::Multi(v) => {
                for (s, e) in v {
                    push_span(s, e);
                }
            }
        }
        if added {
            aligned_count += 1;
        }
    }

    // Write reads.windows.tsv & collect ManhattanData
    let mut w = BufWriter::with_capacity(512 * 1024, File::create(out_tsv).map_err(|e| e.to_string())?);
    writeln!(w, "chr\tstart\tend\tdepth").map_err(|e| e.to_string())?;

    let mut points = Vec::new();
    for (chr_idx, (chrom, chr_len)) in chroms.iter().enumerate() {
        let cov = CoveragePrefix::from_events(std::mem::take(&mut events_by_chr[chr_idx]), *chr_len);
        let mut start = 0usize;
        while start < *chr_len {
            let end = (start + window).min(*chr_len);
            let denom = end - start;
            let bases = cov.integral(end) - cov.integral(start);
            let depth = if denom > 0 {
                bases as f64 / denom as f64
            } else {
                0.0
            };
            writeln!(w, "{}\t{}\t{}\t{:.6}", chrom, start, end, depth)
                .map_err(|e| e.to_string())?;
            points.push(WindowPoint {
                chr_idx: chr_idx as u32,
                start: start as u64,
                end: end as u64,
                value: depth as f32,
            });
            start += step;
        }
    }
    w.flush().map_err(|e| e.to_string())?;

    logger.output(&format!("Read window table written to: {}", out_tsv.display()));
    logger.info(&format!(
        "Read validation complete | aligned_reads={}/{} | windows={}",
        fmt_commas(aligned_count),
        fmt_commas(n_slots as u64),
        fmt_commas(points.len() as u64)
    ));

    Ok(ManhattanData {
        chroms: chroms.to_vec(),
        points,
        y_label: "Reads depth".into(),
    })
}

/// Detect candidate SDR interval(s) when a statistically specific peak rises clearly above
/// genome-wide background. Returns an empty vector on flat/unspecific/noisy profiles so no
/// misleading SDR file is emitted.
pub fn detect_candidate_sdrs(
    data: &ManhattanData,
    window: usize,
    source: &'static str,
) -> Vec<CandidateSdr> {
    if data.points.len() < 10 || data.chroms.is_empty() {
        return Vec::new();
    }

    let mut sorted: Vec<f64> = data
        .points
        .iter()
        .map(|p| (p.value as f64).max(0.0))
        .filter(|v| v.is_finite())
        .collect();
    if sorted.len() < 10 {
        return Vec::new();
    }
    sorted.sort_unstable_by(|a, b| a.total_cmp(b));

    let n = sorted.len();
    let global_max = *sorted.last().unwrap();
    let min_abs = if source == "reads" { 0.05 } else { 10.0 };
    if global_max < min_abs {
        return Vec::new();
    }

    let median = sorted[n / 2];
    let p95_idx = ((n - 1) * 95) / 100;
    let p95 = sorted[p95_idx];

    // Trimmed background mean & SD across the lower 95% of windows (robust to both sparse zeros
    // and broad pericentromeric SDRs covering 1-4% of the genome).
    let bg = &sorted[..=p95_idx];
    let bg_n = bg.len() as f64;
    let bg_mean = bg.iter().sum::<f64>() / bg_n;
    let bg_var = bg
        .iter()
        .map(|&v| {
            let d = v - bg_mean;
            d * d
        })
        .sum::<f64>()
        / bg_n;
    let bg_sd = bg_var.sqrt();
    let baseline = bg_mean.max(median);

    let peak_floor = (bg_mean + 10.0 * bg_sd)
        .max(baseline * 5.0)
        .max(p95 * 3.0)
        .max(min_abs);
    if global_max < peak_floor {
        return Vec::new();
    }

    // Chromosomal specificity check: reject uniform genome-wide noise across >=3 chromosomes
    let mut chr_max = vec![0.0f64; data.chroms.len()];
    let mut chr_has_pts = vec![false; data.chroms.len()];
    for pt in &data.points {
        let ci = pt.chr_idx as usize;
        if ci < chr_max.len() {
            let v = (pt.value as f64).max(0.0);
            if v > chr_max[ci] {
                chr_max[ci] = v;
            }
            chr_has_pts[ci] = true;
        }
    }
    let mut active_chr_maxes: Vec<f64> = chr_max
        .iter()
        .zip(chr_has_pts.iter())
        .filter_map(|(&m, &has)| if has { Some(m) } else { None })
        .collect();
    if active_chr_maxes.len() >= 3 {
        active_chr_maxes.sort_unstable_by(|a, b| a.total_cmp(b));
        let med_chr_max = active_chr_maxes[active_chr_maxes.len() / 2];
        if med_chr_max > 0.0 && global_max < 3.0 * med_chr_max {
            return Vec::new();
        }
    }

    let win_thresh = (bg_mean + 8.0 * bg_sd)
        .max(baseline * 5.0)
        .max(p95 * 3.0)
        .max(global_max * 0.12)
        .max(min_abs);
    let interval_peak_min = (global_max * 0.20).max(peak_floor);
    let merge_gap = (window as u64).saturating_mul(5);
    let fold_denom = baseline.max(if source == "reads" { 0.005 } else { 0.5 });

    let mut by_chr: Vec<Vec<&WindowPoint>> = vec![Vec::new(); data.chroms.len()];
    for pt in &data.points {
        if (pt.value as f64) >= win_thresh {
            let ci = pt.chr_idx as usize;
            if ci < by_chr.len() {
                by_chr[ci].push(pt);
            }
        }
    }

    let mut candidates = Vec::new();
    for (ci, mut pts) in by_chr.into_iter().enumerate() {
        if pts.is_empty() {
            continue;
        }
        pts.sort_unstable_by_key(|p| p.start);

        let mut cur_start = pts[0].start;
        let mut cur_end = pts[0].end;
        let mut cur_peak = pts[0].value as f64;
        let mut cur_cnt = 1usize;

        let mut flush = |s: u64, e: u64, pk: f64, cnt: usize| {
            if pk >= interval_peak_min {
                candidates.push(CandidateSdr {
                    chr: data.chroms[ci].0.clone(),
                    start: s,
                    end: e,
                    length_bp: e.saturating_sub(s),
                    peak_value: pk,
                    fold_over_baseline: pk / fold_denom,
                    n_windows: cnt,
                    source,
                });
            }
        };

        for pt in pts.into_iter().skip(1) {
            if pt.start <= cur_end.saturating_add(merge_gap) {
                cur_end = cur_end.max(pt.end);
                cur_peak = cur_peak.max(pt.value as f64);
                cur_cnt += 1;
            } else {
                flush(cur_start, cur_end, cur_peak, cur_cnt);
                cur_start = pt.start;
                cur_end = pt.end;
                cur_peak = pt.value as f64;
                cur_cnt = 1;
            }
        }
        flush(cur_start, cur_end, cur_peak, cur_cnt);
    }

    candidates.sort_unstable_by(|a, b| {
        b.peak_value
            .total_cmp(&a.peak_value)
            .then_with(|| b.n_windows.cmp(&a.n_windows))
    });
    candidates
}

fn write_candidate_sdrs(path: &Path, sdrs: &[CandidateSdr]) -> Result<(), String> {
    let mut w = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
    writeln!(
        w,
        "chr\tstart\tend\tlength_bp\tpeak_value\tfold_over_baseline\tn_windows\tsource"
    )
    .map_err(|e| e.to_string())?;
    for s in sdrs {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.6}\t{:.2}\t{}\t{}",
            s.chr,
            s.start,
            s.end,
            s.length_bp,
            s.peak_value,
            s.fold_over_baseline,
            s.n_windows,
            s.source
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn run_map(cfg: &MapConfig, logger: &Logger) -> Result<MapResult, String> {
    if !cfg.genome.exists() {
        return Err(format!("Genome FASTA not found: {}", cfg.genome.display()));
    }
    if !cfg.markers.exists() {
        return Err(format!("Marker FASTA not found: {}", cfg.markers.display()));
    }
    for rf in &cfg.reads {
        if !rf.exists() {
            return Err(format!("Read file not found: {}", rf.display()));
        }
    }
    if cfg.window == 0 || cfg.step == 0 {
        return Err("--window and --step must be positive integers".to_string());
    }

    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("Failed creating output dir '{}': {}", cfg.outdir.display(), e))?;

    let (markers, k, raw_marker_cnt) = load_map_markers(&cfg.markers, cfg.k)?;
    if cfg.window < k {
        return Err(format!(
            "--window ({}) must be >= k-mer size ({})",
            cfg.window, k
        ));
    }

    logger.info(&format!(
        "SEXmer map started | k={} | window={} | step={} | markers={} (indexed={}) | threads={}",
        k,
        cfg.window,
        cfg.step,
        fmt_commas(raw_marker_cnt as u64),
        fmt_commas(markers.len() as u64),
        cfg.threads
    ));

    let pool = build_thread_pool(cfg.threads)?;

    let kmer_tsv_path = cfg.outdir.join(format!("{}.kmer.windows.tsv", cfg.prefix));
    let mut tsv_w = BufWriter::with_capacity(
        512 * 1024,
        File::create(&kmer_tsv_path).map_err(|e| e.to_string())?,
    );
    writeln!(tsv_w, "chr\tstart\tend\thits\thits_per_10kb").map_err(|e| e.to_string())?;

    let mut reader = FastxReader::open(&cfg.genome)
        .map_err(|e| format!("Failed opening genome '{}': {}", cfg.genome.display(), e))?;
    let mut rec = SeqRecord::default();

    let mut chroms: Vec<(String, usize)> = Vec::new();
    let mut kmer_points: Vec<WindowPoint> = Vec::new();
    let mut total_bases = 0u64;
    let mut total_valid_kmers = 0u64;
    let mut total_skipped = 0u64;
    let mut total_hits = 0u64;

    // Stream genome with minimal peak RAM:
    // - Large chromosomes (>= 8 Mb) are scanned in-place via intra-chromosome Rayon chunking,
    //   reusing `rec.seq`'s single heap allocation across all chromosomes (zero per-chr reallocation).
    // - Small contigs (< 8 Mb) are batched up to 32 Mb and scanned in parallel across contigs.
    let mut small_batch: Vec<(String, Vec<u8>)> = Vec::new();
    let mut small_bases = 0usize;

    let mut emit_chrom = |res: ChromScanResult| -> Result<(), String> {
        let chr_idx = chroms.len();
        chroms.push((res.chrom.clone(), res.seq_len));
        total_bases += res.seq_len as u64;
        total_valid_kmers += res.valid_kmers;
        total_skipped += res.skipped_non_acgt;
        total_hits += res.total_hits;
        for (start, end, hits, density) in res.windows {
            writeln!(tsv_w, "{}\t{}\t{}\t{}\t{:.6}", res.chrom, start, end, hits, density)
                .map_err(|e| e.to_string())?;
            kmer_points.push(WindowPoint {
                chr_idx: chr_idx as u32,
                start: start as u64,
                end: end as u64,
                value: hits as f32,
            });
        }
        Ok(())
    };

    loop {
        let got = reader
            .next_record(&mut rec)
            .map_err(|e| format!("Failed reading genome '{}': {}", cfg.genome.display(), e))?;
        if !got {
            if !small_batch.is_empty() {
                let results: Vec<ChromScanResult> = pool.install(|| {
                    small_batch
                        .par_iter()
                        .map(|(name, seq)| {
                            scan_chrom_2bit(name.clone(), seq, &markers, k, cfg.window, cfg.step, false)
                        })
                        .collect()
                });
                for res in results {
                    emit_chrom(res)?;
                }
                small_batch.clear();
            }
            break;
        }

        let name = String::from_utf8_lossy(rec.id()).to_string();
        if rec.seq.len() >= CHROM_PARALLEL_THRESHOLD {
            // Flush any preceding small contigs first to preserve exact FASTA chromosome order.
            if !small_batch.is_empty() {
                let results: Vec<ChromScanResult> = pool.install(|| {
                    small_batch
                        .par_iter()
                        .map(|(n, s)| {
                            scan_chrom_2bit(n.clone(), s, &markers, k, cfg.window, cfg.step, false)
                        })
                        .collect()
                });
                for res in results {
                    emit_chrom(res)?;
                }
                small_batch.clear();
                small_bases = 0;
            }
            // Scan large chromosome directly in-place using all threads; `rec.seq` buffer is reused!
            let res = pool.install(|| {
                scan_chrom_2bit(name, &rec.seq, &markers, k, cfg.window, cfg.step, true)
            });
            emit_chrom(res)?;
        } else {
            small_bases += rec.seq.len();
            small_batch.push((name, rec.seq.clone()));
            if small_bases >= SMALL_BATCH_BASES {
                let results: Vec<ChromScanResult> = pool.install(|| {
                    small_batch
                        .par_iter()
                        .map(|(n, s)| {
                            scan_chrom_2bit(n.clone(), s, &markers, k, cfg.window, cfg.step, false)
                        })
                        .collect()
                });
                for res in results {
                    emit_chrom(res)?;
                }
                small_batch.clear();
                small_bases = 0;
            }
        }
    }
    tsv_w.flush().map_err(|e| e.to_string())?;

    if chroms.is_empty() {
        return Err(format!("Genome FASTA contains no sequences: {}", cfg.genome.display()));
    }

    logger.output(&format!(
        "K-mer window table written to: {}",
        kmer_tsv_path.display()
    ));
    logger.info(&format!(
        "K-mer mapping complete | chroms={} | bases={} | valid_kmers={} | skipped_N={} | hits={} | windows={}",
        fmt_commas(chroms.len() as u64),
        fmt_commas(total_bases),
        fmt_commas(total_valid_kmers),
        fmt_commas(total_skipped),
        fmt_commas(total_hits),
        fmt_commas(kmer_points.len() as u64)
    ));

    let kmer_manhattan = ManhattanData {
        chroms: chroms.clone(),
        points: kmer_points,
        y_label: "Kmer hits".into(),
    };

    let (reads_tsv_path, reads_manhattan) = if !cfg.reads.is_empty() {
        let r_tsv = cfg.outdir.join(format!("{}.reads.windows.tsv", cfg.prefix));
        let r_man = run_read_validation(
            &cfg.genome,
            &chroms,
            &cfg.reads,
            cfg.preset,
            cfg.window,
            cfg.step,
            &r_tsv,
            &pool,
            logger,
        )?;
        (Some(r_tsv), Some(r_man))
    } else {
        (None, None)
    };

    // Auto-locate candidate SDR coordinates when a clear peak rises above background
    let use_reads_for_sdr = reads_manhattan
        .as_ref()
        .map(|rm| rm.points.iter().any(|p| p.value > 0.0))
        .unwrap_or(false);
    let candidate_sdrs = if use_reads_for_sdr {
        detect_candidate_sdrs(reads_manhattan.as_ref().unwrap(), cfg.window, "reads")
    } else {
        detect_candidate_sdrs(&kmer_manhattan, cfg.window, "kmer")
    };

    let sdr_tsv_path = if !candidate_sdrs.is_empty() {
        let path = cfg.outdir.join(format!("{}.sdr.tsv", cfg.prefix));
        write_candidate_sdrs(&path, &candidate_sdrs)?;
        logger.output(&format!(
            "Candidate SDR coordinates written to: {}",
            path.display()
        ));
        for (idx, s) in candidate_sdrs.iter().take(5).enumerate() {
            logger.info(&format!(
                "Candidate SDR #{}: {}:{}-{} ({:.2} Mb, peak={:.3}, {:.1}x baseline, windows={}, source={})",
                idx + 1,
                s.chr,
                fmt_commas(s.start),
                fmt_commas(s.end),
                s.length_bp as f64 / 1e6,
                s.peak_value,
                s.fold_over_baseline,
                s.n_windows,
                s.source
            ));
        }
        Some(path)
    } else {
        logger.info(
            "No specific candidate SDR peak passed background threshold; skipping .sdr.tsv",
        );
        None
    };

    logger.info(&format!(
        "SEXmer map complete | elapsed={:.1} s",
        logger.elapsed_secs()
    ));

    Ok(MapResult {
        kmer_tsv_path,
        kmer_manhattan,
        reads_tsv_path,
        reads_manhattan,
        sdr_tsv_path,
        candidate_sdrs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;

    #[test]
    fn test_map_plain_gz_and_multimember_gz_parity() {
        let dir = std::env::temp_dir().join(format!("sexmer_map_gz_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // Build two pseudo-random 2,000 bp chromosomes
        let mut rng = 0x1234_5678_9abc_def0u64;
        let bases = *b"ACGT";
        let mut gen_seq = |len: usize| -> Vec<u8> {
            let mut s = Vec::with_capacity(len);
            for _ in 0..len {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                s.push(bases[((rng >> 62) & 3) as usize]);
            }
            s
        };
        let chr1 = gen_seq(2000);
        let chr2 = gen_seq(2000);

        let fa1 = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
        let fa2 = format!(">chr2\n{}\n", std::str::from_utf8(&chr2).unwrap());

        let plain_path = dir.join("genome.fa");
        fs::write(&plain_path, format!("{}{}", fa1, fa2)).unwrap();

        let gz_path = dir.join("genome.fa.gz");
        {
            let mut enc = GzEncoder::new(File::create(&gz_path).unwrap(), Compression::fast());
            enc.write_all(fa1.as_bytes()).unwrap();
            enc.write_all(fa2.as_bytes()).unwrap();
            enc.finish().unwrap();
        }

        // Multi-member gzip (simulates BGZF / concatenated .fa.gz where GzDecoder stops after chr1!)
        let multigz_path = dir.join("genome.multi.fa.gz");
        {
            let mut f = File::create(&multigz_path).unwrap();
            let mut e1 = GzEncoder::new(Vec::new(), Compression::fast());
            e1.write_all(fa1.as_bytes()).unwrap();
            f.write_all(&e1.finish().unwrap()).unwrap();
            let mut e2 = GzEncoder::new(Vec::new(), Compression::fast());
            e2.write_all(fa2.as_bytes()).unwrap();
            f.write_all(&e2.finish().unwrap()).unwrap();
        }

        let markers = dir.join("FSK.fa");
        fs::write(
            &markers,
            format!(
                ">m1\n{}\n>m2\n{}\n",
                std::str::from_utf8(&chr1[100..121]).unwrap(),
                std::str::from_utf8(&chr2[500..521]).unwrap(),
            ),
        )
        .unwrap();

        let reads = dir.join("reads.fa");
        fs::write(
            &reads,
            format!(
                ">r1\n{}\n>r2\n{}\n",
                std::str::from_utf8(&chr1[80..230]).unwrap(),
                std::str::from_utf8(&chr2[480..630]).unwrap(),
            ),
        )
        .unwrap();

        let logger = Logger::new_stderr_only();
        let mut kmer_tsvs = Vec::new();
        let mut read_tsvs = Vec::new();
        for (tag, gpath) in [
            ("plain", &plain_path),
            ("gz", &gz_path),
            ("multigz", &multigz_path),
        ] {
            let res = run_map(
                &MapConfig {
                    genome: gpath.clone(),
                    markers: markers.clone(),
                    prefix: tag.into(),
                    outdir: dir.clone(),
                    k: None,
                    window: 500,
                    step: 250,
                    reads: vec![reads.clone()],
                    preset: MapPreset::Auto,
                    threads: 2,
                },
                &logger,
            )
            .unwrap();
            kmer_tsvs.push(fs::read_to_string(&res.kmer_tsv_path).unwrap());
            read_tsvs.push(fs::read_to_string(res.reads_tsv_path.unwrap()).unwrap());
        }

        assert_eq!(kmer_tsvs[0], kmer_tsvs[1], "plain vs .fa.gz k-mer mismatch");
        assert_eq!(kmer_tsvs[0], kmer_tsvs[2], "plain vs multi-member .fa.gz k-mer mismatch");
        assert_eq!(read_tsvs[0], read_tsvs[1], "plain vs .fa.gz reads mismatch");
        assert_eq!(
            read_tsvs[0], read_tsvs[2],
            "plain vs multi-member .fa.gz reads mismatch (chr2 would be missing if single-member GzDecoder was used!)"
        );
        assert!(read_tsvs[2].contains("chr2\t250\t750\t0.3"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_auto_preset_detection() {
        let dir = std::env::temp_dir().join(format!("sexmer_preset_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // 1. Short Illumina read (150 bp, Q35) -> Sr
        let sr_fq = dir.join("sr.fq");
        fs::write(&sr_fq, format!("@r1\n{}\n+\n{}\n", "A".repeat(150), "D".repeat(150))).unwrap();
        assert_eq!(detect_read_preset(&[sr_fq]).unwrap().0, MapPreset::Sr);

        // 2. PacBio HiFi / ONT Q20+ long read (10 kb, Q30 = '?') -> Hifi
        let hifi_fq = dir.join("hifi.fq");
        fs::write(&hifi_fq, format!("@m64001/1/ccs\n{}\n+\n{}\n", "C".repeat(10_000), "?".repeat(10_000))).unwrap();
        assert_eq!(detect_read_preset(&[hifi_fq]).unwrap().0, MapPreset::Hifi);

        // 3. Noisy ONT long read (10 kb, Q12 = '-') -> Ont
        let ont_fq = dir.join("ont.fq");
        fs::write(&ont_fq, format!("@ont1\n{}\n+\n{}\n", "G".repeat(10_000), "-".repeat(10_000))).unwrap();
        assert_eq!(detect_read_preset(&[ont_fq]).unwrap().0, MapPreset::Ont);

        // 4. Long-read FASTA with /ccs header -> Hifi
        let ccs_fa = dir.join("ccs.fa");
        fs::write(&ccs_fa, format!(">m64001/1/ccs\n{}\n", "T".repeat(8_000))).unwrap();
        assert_eq!(detect_read_preset(&[ccs_fa]).unwrap().0, MapPreset::Hifi);

        // 5. Generic long-read FASTA -> Ont (safe high-sensitivity default)
        let long_fa = dir.join("long.fa");
        fs::write(&long_fa, format!(">read1\n{}\n", "A".repeat(8_000))).unwrap();
        assert_eq!(detect_read_preset(&[long_fa]).unwrap().0, MapPreset::Ont);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_giant_chrom_chunked_alignment_parity() {
        let dir = std::env::temp_dir().join(format!("sexmer_chunk_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let mut rng = 0xfeed_face_cafe_beefu64;
        let bases = *b"ACGT";
        let mut chr1 = Vec::with_capacity(4000);
        for _ in 0..4000 {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            chr1.push(bases[((rng >> 62) & 3) as usize]);
        }

        let genome = dir.join("giant.fa");
        fs::write(&genome, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();

        // Three 150 bp reads: chunk 1 interior, spanning chunk boundary (950..1100), and chunk 3 tail
        let reads = dir.join("reads.fa");
        fs::write(
            &reads,
            format!(
                ">r1\n{}\n>r_boundary\n{}\n>r_tail\n{}\n",
                std::str::from_utf8(&chr1[200..350]).unwrap(),
                std::str::from_utf8(&chr1[950..1100]).unwrap(),
                std::str::from_utf8(&chr1[3400..3550]).unwrap(),
            ),
        )
        .unwrap();

        let pool = build_thread_pool(2).unwrap();
        let logger = Logger::new_stderr_only();
        let chroms = vec![("chr1".to_string(), chr1.len())];

        let tsv_whole = dir.join("whole.tsv");
        run_read_validation_with_limits(
            &genome,
            &chroms,
            std::slice::from_ref(&reads),
            MapPreset::Sr,
            500,
            250,
            &tsv_whole,
            &pool,
            &logger,
            10_000,
            10_000,
            200,
        )
        .unwrap();

        // Force overlapping chunking (max=1500, chunk=1000, overlap=300) so r_boundary spans 1000!
        let tsv_chunked = dir.join("chunked.tsv");
        run_read_validation_with_limits(
            &genome,
            &chroms,
            &[reads],
            MapPreset::Sr,
            500,
            250,
            &tsv_chunked,
            &pool,
            &logger,
            1_500,
            1_000,
            300,
        )
        .unwrap();

        assert_eq!(
            fs::read_to_string(&tsv_whole).unwrap(),
            fs::read_to_string(&tsv_chunked).unwrap(),
            "chunked giant-chromosome read coverage must match unchunked exactly"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_detect_candidate_sdrs_specific_vs_noisy() {
        let chroms: Vec<(String, usize)> = (1..=6)
            .map(|i| (format!("chr{}", i), 10_000_000))
            .collect();

        // Case 1: Clear SDR peak on chr2 (3-5 Mb) against flat baseline (~0.01)
        let mut pts_clean = Vec::new();
        for ci in 0..6u32 {
            for w in 0..40u64 {
                let s = w * 250_000;
                let e = s + 1_000_000;
                let val = if ci == 1 && (12..=18).contains(&w) {
                    0.80
                } else {
                    0.01 + ((w % 3) as f32) * 0.005
                };
                pts_clean.push(WindowPoint {
                    chr_idx: ci,
                    start: s,
                    end: e,
                    value: val,
                });
            }
        }
        let man_clean = ManhattanData {
            chroms: chroms.clone(),
            points: pts_clean,
            y_label: "Reads depth".into(),
        };
        let sdrs = detect_candidate_sdrs(&man_clean, 1_000_000, "reads");
        assert_eq!(sdrs.len(), 1, "expected 1 specific SDR on chr2, got {:?}", sdrs);
        assert_eq!(sdrs[0].chr, "chr2");
        assert_eq!(sdrs[0].start, 3_000_000);
        assert_eq!(sdrs[0].end, 5_500_000);

        // Case 2: Dispersed / unspecific noise across all 6 chromosomes (no dominant SDR)
        let mut pts_noisy = Vec::new();
        for ci in 0..6u32 {
            for w in 0..40u64 {
                let s = w * 250_000;
                let e = s + 1_000_000;
                let val = if w == 10 { 25.0 + ci as f32 } else { 2.0 };
                pts_noisy.push(WindowPoint {
                    chr_idx: ci,
                    start: s,
                    end: e,
                    value: val,
                });
            }
        }
        let man_noisy = ManhattanData {
            chroms,
            points: pts_noisy,
            y_label: "Kmer hits".into(),
        };
        let noisy_sdrs = detect_candidate_sdrs(&man_noisy, 1_000_000, "kmer");
        assert!(
            noisy_sdrs.is_empty(),
            "dispersed noise across all chromosomes should not emit an SDR, got {:?}",
            noisy_sdrs
        );
    }
}
