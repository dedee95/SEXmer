//! Clean-room KMC3-style signature-partitioned disk-binned super-k-mer counter (`SEXmer count`).
//!
//! High-performance pure-Rust architecture:
//! - Stage 1: Parallel `.gz` decompression with zero-copy SWAR FASTQ sequence extraction
//!   (`append_next_seq`), slab recycling, and L2-cache `SIG8_LUT` KMC3-style low-complexity-
//!   penalized canonical minimizers into 512 disk bins.
//! - Stage 2: Dynamic atomic work-stealing (biggest-first), fast direct-slice super-k-mer
//!   expansion, zero-scratch in-place American Flag MSD radix sort + L1-cache `sort_unstable`,
//!   reusable per-thread key buffers, and 64-way prefix-indexed varint sorted bins.
//! - Stage 3: Lock-free `pread` (`FileExt::read_at`) parallel 64-partition L1-cache Loser Tree
//!   merge across all `-t` cores directly into bit-exact globally sorted `<prefix>.kmers.skd`.

use crate::kmer::{kmer_mask_u128, kmer_mask_u64, revcomp_u64, TriggerFilter, BASE_TO_2BIT};
use crate::log::{fmt_commas, Logger};
use crate::seqio::FastxReader;
use crate::skd::{
    SkdHeader, SkdPartEntry, SkdPartIndex, SkdWriter, SKD_FLAG_PARTITIONS, SKD_HEADER_LEN,
    SKD_NO_PREV_KMER,
};
use std::cmp::Reverse;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{mpsc, Arc, Condvar, Mutex, OnceLock};

#[cfg(unix)]
use std::os::unix::fs::FileExt;

const NUM_BINS: usize = 512;
const BIN_MASK: usize = NUM_BINS - 1;
const NUM_CONTAINERS: usize = 32;
const BINS_PER_CONTAINER: usize = NUM_BINS / NUM_CONTAINERS; // 16 logical bins per file
const WORKER_BIN_FLUSH_BYTES: usize = 64 * 1024;
const SLAB_TARGET_BYTES: usize = 1024 * 1024; // 1 MiB sequence slabs per channel message
const MAX_SUPER_LEN: usize = 255;
const MAX_MERGE_PARTS: usize = 64;
const PREAD_BUF_BYTES: usize = 8192;

#[derive(Clone, Debug)]
pub struct CountConfig {
    pub reads: Vec<PathBuf>,
    pub prefix: String,
    pub outdir: PathBuf,
    pub tmpdir: PathBuf,
    pub k: usize,
    pub min_count: u32,
    pub trigger: Option<String>,
    pub mem_bytes: usize,
    pub threads: usize,
}

#[derive(Clone, Debug)]
pub struct CountResult {
    pub output_path: PathBuf,
    pub header: SkdHeader,
    pub total_reads: u64,
    pub total_bases: u64,
}

/// Fast canonical-invariant signature mixer (breaks lexicographical bias so bins are well balanced).
#[inline(always)]
fn mix_sig(canon_m: u64) -> u64 {
    let mut x = canon_m ^ 0x5555_5555_5555_5555u64;
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Precomputed 256 KB lookup table mapping any forward 8-mer (0..65536) directly to its
/// canonical-invariant KMC3-style signature rank (`u32`).
///
/// Low-complexity 8-mers (`AA...`, `ACA...`, and mono/di-nucleotide repeats such as
/// `AAAAAAAA`, `ATATATAT`, `ACACACAC`, `CGCGCGCG`) receive bit 31 (`0x8000_0000`) so they
/// are only chosen when a k-mer contains no higher-complexity 8-mer — preventing poly-A/AT
/// repeats from skewing bin sizes.
fn sig8_lut() -> &'static [u32; 65_536] {
    static LUT: OnceLock<Box<[u32; 65_536]>> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut arr = vec![0u32; 65_536].into_boxed_slice();
        for (fwd, slot) in arr.iter_mut().enumerate() {
            let f = fwd as u64;
            let rc = revcomp_u64(f, 8);
            let cm = if f <= rc { f } else { rc };
            let top2 = cm >> 12; // first 2 bases of canonical 8-mer
            let top3 = cm >> 10; // first 3 bases
            let periodic_2bp = (cm & 0xF) * 0x1111 == cm;
            let is_low = top2 == 0 || top3 == 4 || periodic_2bp;
            let h = (mix_sig(cm) as u32) & 0x7FFF_FFFF;
            *slot = if is_low { h | 0x8000_0000 } else { h };
        }
        arr.try_into().unwrap()
    })
}

/// Memory budget guard ensuring parallel Stage-2 bin sorting stays within `--mem`.
struct MemSemaphore {
    state: Mutex<usize>,
    cvar: Condvar,
    limit: usize,
}

impl MemSemaphore {
    fn new(limit: usize) -> Self {
        Self {
            state: Mutex::new(0),
            cvar: Condvar::new(),
            limit: limit.max(64 * 1024 * 1024),
        }
    }

    fn acquire(&self, bytes: usize) -> MemGuard<'_> {
        let req = bytes.min(self.limit);
        let mut used = self.state.lock().unwrap();
        while *used > 0 && (*used + req > self.limit) {
            used = self.cvar.wait(used).unwrap();
        }
        *used += req;
        MemGuard {
            sem: self,
            bytes: req,
        }
    }
}

struct MemGuard<'a> {
    sem: &'a MemSemaphore,
    bytes: usize,
}

impl Drop for MemGuard<'_> {
    fn drop(&mut self) {
        let mut used = self.sem.state.lock().unwrap();
        *used = used.saturating_sub(self.bytes);
        self.sem.cvar.notify_all();
    }
}

struct TempDirGuard(PathBuf);
impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Reusable packed flat sequence slab passed from reader threads to persistent worker threads.
struct SeqSlab {
    data: Vec<u8>,
    ends: Vec<usize>,
}

impl SeqSlab {
    fn with_capacity(bytes: usize) -> Self {
        Self {
            data: Vec::with_capacity(bytes),
            ends: Vec::with_capacity(8192),
        }
    }

    #[inline]
    fn clear(&mut self) {
        self.data.clear();
        self.ends.clear();
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }
}

/// Multiplexed raw bin container holding 16 logical bins in 1 physical file (keeps open FDs <= 32).
struct RawContainer {
    writer: BufWriter<File>,
    offset: u64,
    chunks: [Vec<(u64, u32)>; BINS_PER_CONTAINER],
}

impl RawContainer {
    fn create(path: &Path) -> Result<Self, String> {
        let f = File::create(path)
            .map_err(|e| format!("Failed to create temp bin container '{}': {}", path.display(), e))?;
        Ok(Self {
            writer: BufWriter::with_capacity(256 * 1024, f),
            offset: 0,
            chunks: std::array::from_fn(|_| Vec::new()),
        })
    }
}

/// Multiplexed sorted bin container holding up to 16 sorted logical bins in 1 physical file.
struct SortedContainer {
    writer: BufWriter<File>,
    offset: u64,
}

impl SortedContainer {
    fn create(path: &Path) -> Result<Self, String> {
        let f = File::create(path)
            .map_err(|e| format!("Failed to create sorted container '{}': {}", path.display(), e))?;
        Ok(Self {
            writer: BufWriter::with_capacity(256 * 1024, f),
            offset: 0,
        })
    }
}

/// Sequential `Read` adapter over a logical bin's chunk list inside a shared container `File`.
struct ChunkedBinReader<'a> {
    #[cfg(unix)]
    file: Arc<File>,
    #[cfg(not(unix))]
    file: File,
    chunks: &'a [(u64, u32)],
    chunk_idx: usize,
    in_chunk_pos: u32,
}

impl<'a> ChunkedBinReader<'a> {
    fn new(file: Arc<File>, _path: &Path, chunks: &'a [(u64, u32)]) -> io::Result<Self> {
        #[cfg(not(unix))]
        let f = File::open(_path)?;
        Ok(Self {
            #[cfg(unix)]
            file,
            #[cfg(not(unix))]
            file: f,
            chunks,
            chunk_idx: 0,
            in_chunk_pos: 0,
        })
    }
}

impl Read for ChunkedBinReader<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while self.chunk_idx < self.chunks.len() {
            let (off, len) = self.chunks[self.chunk_idx];
            if self.in_chunk_pos >= len {
                self.chunk_idx += 1;
                self.in_chunk_pos = 0;
                continue;
            }
            let rem = (len - self.in_chunk_pos) as usize;
            let to_read = buf.len().min(rem);
            let file_off = off + self.in_chunk_pos as u64;
            #[cfg(unix)]
            let n = self.file.read_at(&mut buf[..to_read], file_off)?;
            #[cfg(not(unix))]
            let n = {
                self.file.seek(SeekFrom::Start(file_off))?;
                self.file.read(&mut buf[..to_read])?
            };
            if n == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Unexpected EOF reading multiplexed temp bin container",
                ));
            }
            self.in_chunk_pos += n as u32;
            return Ok(n);
        }
        Ok(0)
    }
}

/// Per-bin prefix-partition index allowing lock-free parallel Stage-3 merging across 32 container files.
struct SortedBinMeta {
    group_idx: usize,
    offsets: [u64; MAX_MERGE_PARTS],
    counts: [u64; MAX_MERGE_PARTS],
}

fn merge_partition_params(k: usize, trigger_len: usize) -> (usize, usize, usize) {
    let rem_bases = k.saturating_sub(trigger_len);
    if rem_bases >= 3 {
        (64, 2 * rem_bases - 6, 63)
    } else if rem_bases == 2 {
        (16, 2 * rem_bases - 4, 15)
    } else {
        (1, 0, 0)
    }
}

/// Run `SEXmer count` and produce `<outdir>/<prefix>.kmers.skd`.
pub fn run_count(cfg: &CountConfig, logger: &Logger) -> Result<CountResult, String> {
    if cfg.k == 0 || cfg.k > 63 {
        return Err(format!("K-mer size must be between 1 and 63, got {}", cfg.k));
    }
    if cfg.min_count == 0 {
        return Err("Minimum k-mer count must be >= 1".to_string());
    }
    if cfg.reads.is_empty() {
        return Err("At least one input read file is required".to_string());
    }
    for p in &cfg.reads {
        if !p.exists() {
            return Err(format!("Input read file not found: {}", p.display()));
        }
    }

    let trigger_filter = match &cfg.trigger {
        Some(t) if !t.trim().is_empty() => Some(TriggerFilter::new(t, cfg.k)?),
        _ => None,
    };

    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("Failed to create output directory '{}': {}", cfg.outdir.display(), e))?;
    fs::create_dir_all(&cfg.tmpdir)
        .map_err(|e| format!("Failed to create temporary directory '{}': {}", cfg.tmpdir.display(), e))?;

    let out_path = cfg.outdir.join(format!("{}.kmers.skd", cfg.prefix));
    let trigger_label = trigger_filter
        .as_ref()
        .map(|t| t.seq.as_str())
        .unwrap_or("off");
    let trigger_len = trigger_filter.as_ref().map(|t| t.len).unwrap_or(0);

    logger.info(&format!(
        "SEXmer count started | k={} | min_kmer={} | trigger={} | mem={} MiB | threads={}",
        cfg.k,
        cfg.min_count,
        trigger_label,
        cfg.mem_bytes / (1024 * 1024),
        cfg.threads
    ));

    if cfg.k <= 8 {
        return run_count_tiny_k(cfg, trigger_filter.as_ref(), &out_path, logger);
    }

    let work_dir = cfg.tmpdir.join(format!(
        ".sexmer_count_tmp_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_millis())
            .unwrap_or(0)
    ));
    fs::create_dir_all(&work_dir)
        .map_err(|e| format!("Failed to create temp work directory '{}': {}", work_dir.display(), e))?;
    let _guard = TempDirGuard(work_dir.clone());

    let use_u64 = cfg.k <= 32;
    let direct_trigger_mode = trigger_filter.is_some();

    // Ensure SIG8 LUT is initialized once before spawning workers
    if !direct_trigger_mode && cfg.k >= 10 {
        let _ = sig8_lut();
    }

    // Create 32 multiplexed container files holding all 512 logical bins (keeps peak open FDs <= 70,
    // working cleanly under macOS's default `ulimit -n = 256` and avoiding 1,000+ HPC temp files!)
    let mut raw_paths = Vec::with_capacity(NUM_CONTAINERS);
    let mut raw_containers = Vec::with_capacity(NUM_CONTAINERS);
    for g in 0..NUM_CONTAINERS {
        let p = work_dir.join(format!("raw_grp_{:02}.bin", g));
        raw_containers.push(Mutex::new(RawContainer::create(&p)?));
        raw_paths.push(p);
    }
    let bin_bytes: Vec<AtomicU64> = (0..NUM_BINS).map(|_| AtomicU64::new(0)).collect();
    let bin_kmers: Vec<AtomicU64> = (0..NUM_BINS).map(|_| AtomicU64::new(0)).collect();

    // STAGE 1: Parallel decompression + persistent worker pool super-k-mer extraction
    logger.info(&format!(
        "Stage 1/3: Partitioning reads into {} logical bins across {} container files ({} input file(s))...",
        NUM_BINS,
        NUM_CONTAINERS,
        cfg.reads.len()
    ));

    let total_reads = AtomicU64::new(0);
    let total_bases = AtomicU64::new(0);

    stage1_partition_parallel(
        &cfg.reads,
        cfg.k,
        use_u64,
        trigger_filter.as_ref(),
        cfg.threads.max(1),
        &raw_containers,
        &bin_bytes,
        &bin_kmers,
        &total_reads,
        &total_bases,
    )?;

    // Flush all 32 raw containers and extract the 512 per-bin chunk directories
    let mut bin_chunks: Vec<Vec<(u64, u32)>> = vec![Vec::new(); NUM_BINS];
    for (g, mtx) in raw_containers.into_iter().enumerate() {
        let mut c = mtx.into_inner().unwrap();
        c.writer
            .flush()
            .map_err(|e| format!("Failed to flush temp container {}: {}", g, e))?;
        for (sub, ch) in c.chunks.into_iter().enumerate() {
            bin_chunks[g * BINS_PER_CONTAINER + sub] = ch;
        }
    }

    let n_reads = total_reads.load(Ordering::Relaxed);
    let n_bases = total_bases.load(Ordering::Relaxed);
    let total_tmp_bytes: u64 = bin_bytes.iter().map(|a| a.load(Ordering::Relaxed)).sum();
    logger.info(&format!(
        "Stage 1/3 complete | reads={} | bases={} | temp_bins={:.1} MiB",
        fmt_commas(n_reads),
        fmt_commas(n_bases),
        total_tmp_bytes as f64 / (1024.0 * 1024.0)
    ));

    // STAGE 2: Dynamic atomic work-stealing (biggest-first), direct 256-bucket expansion + L2-cache 9-bit LSD sort
    let mut non_empty_bins: Vec<(usize, u64)> = (0..NUM_BINS)
        .filter_map(|b| {
            let nk = bin_kmers[b].load(Ordering::Relaxed);
            if nk > 0 { Some((b, nk)) } else { None }
        })
        .collect();
    non_empty_bins.sort_unstable_by_key(|a| Reverse(a.1));

    let total_bins_to_sort = non_empty_bins.len() as u64;
    logger.info(&format!(
        "Stage 2/3: Radix-sorting {} non-empty bin(s) (min_kmer={})...",
        total_bins_to_sort, cfg.min_count
    ));

    // Open only non-empty raw containers (<= 32 FDs) and track remaining bins per group for live cleanup
    let raw_group_remaining: Vec<AtomicUsize> =
        (0..NUM_CONTAINERS).map(|_| AtomicUsize::new(0)).collect();
    for &(b, _) in &non_empty_bins {
        raw_group_remaining[b / BINS_PER_CONTAINER].fetch_add(1, Ordering::Relaxed);
    }
    let mut raw_files: Vec<Mutex<Option<Arc<File>>>> = Vec::with_capacity(NUM_CONTAINERS);
    for (g, rp) in raw_paths.iter().enumerate() {
        if raw_group_remaining[g].load(Ordering::Relaxed) > 0 {
            let f = File::open(rp)
                .map_err(|e| format!("Failed opening temp container '{}': {}", rp.display(), e))?;
            raw_files.push(Mutex::new(Some(Arc::new(f))));
        } else {
            let _ = fs::remove_file(rp);
            raw_files.push(Mutex::new(None));
        }
    }

    // Create 32 sorted container files (<= 32 FDs total)
    let mut sorted_paths = Vec::with_capacity(NUM_CONTAINERS);
    let mut sorted_containers = Vec::with_capacity(NUM_CONTAINERS);
    for g in 0..NUM_CONTAINERS {
        let p = work_dir.join(format!("sorted_grp_{:02}.var", g));
        sorted_containers.push(Mutex::new(SortedContainer::create(&p)?));
        sorted_paths.push(p);
    }

    let (num_parts, part_shift, part_mask) = merge_partition_params(cfg.k, trigger_len);
    let top_shift = (2 * cfg.k.saturating_sub(trigger_len)).saturating_sub(8);
    let sem = MemSemaphore::new(cfg.mem_bytes);
    let sorted_metas: Mutex<Vec<Option<SortedBinMeta>>> =
        Mutex::new((0..NUM_BINS).map(|_| None).collect());
    let next_idx = AtomicUsize::new(0);
    let done_bins = AtomicUsize::new(0);
    let pb = Mutex::new(logger.progress("Sorting bins", total_bins_to_sort));
    let first_err: Mutex<Option<String>> = Mutex::new(None);

    let n_sort_threads = cfg.threads.max(1).min(non_empty_bins.len().max(1));
    std::thread::scope(|s| {
        for _ in 0..n_sort_threads {
            let next_ref = &next_idx;
            let done_ref = &done_bins;
            let pb_ref = &pb;
            let sem_ref = &sem;
            let metas_ref = &sorted_metas;
            let err_ref = &first_err;
            let bins_ref = &non_empty_bins;
            let chunks_ref = &bin_chunks;
            let raw_files_ref = &raw_files;
            let raw_paths_ref = &raw_paths;
            let raw_rem_ref = &raw_group_remaining;
            let sorted_cont_ref = &sorted_containers;
            let work_ref = &work_dir;

            s.spawn(move || {
                let mut buckets_u64: Vec<Vec<u64>> = if use_u64 {
                    (0..256).map(|_| Vec::new()).collect()
                } else {
                    Vec::new()
                };
                let mut buckets_u128: Vec<Vec<u128>> = if !use_u64 {
                    (0..256).map(|_| Vec::new()).collect()
                } else {
                    Vec::new()
                };
                let mut scratch_u64: Vec<u64> = Vec::new();
                let mut scratch_u128: Vec<u128> = Vec::new();
                let mut pw_buf: Vec<u8> = Vec::with_capacity(4 * 1024 * 1024);

                let key_size = if use_u64 { 8usize } else { 16usize };
                let sub_bin_threshold = (cfg.mem_bytes * 3) / 4;
                let can_subpartition = cfg.k.saturating_sub(trigger_len) >= 2;
                let max_bucket_cap = (1024 * 1024) / key_size;

                loop {
                    if err_ref.lock().unwrap().is_some() {
                        return;
                    }
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= bins_ref.len() {
                        break;
                    }
                    let (bin_id, exact_kmers) = bins_ref[idx];
                    let grp = bin_id / BINS_PER_CONTAINER;
                    let raw_arc = {
                        let guard = raw_files_ref[grp].lock().unwrap();
                        guard.as_ref().expect("raw container open").clone()
                    };

                    let est_mem = (exact_kmers as usize)
                        .saturating_mul(key_size)
                        .saturating_mul(13)
                        / 10;
                    let est_mem = est_mem.max(16 * 1024 * 1024);

                    let res = if est_mem > sub_bin_threshold && can_subpartition {
                        for b in &mut buckets_u64 {
                            *b = Vec::new();
                        }
                        for b in &mut buckets_u128 {
                            *b = Vec::new();
                        }
                        let _g = sem_ref.acquire(cfg.mem_bytes / 2);
                        sort_large_bin_subpartitioned(
                            raw_arc.clone(),
                            &raw_paths_ref[grp],
                            &chunks_ref[bin_id],
                            work_ref,
                            bin_id,
                            cfg.k,
                            trigger_len,
                            cfg.min_count,
                            use_u64,
                            direct_trigger_mode,
                            part_shift,
                            part_mask,
                            &mut pw_buf,
                        )
                    } else {
                        let _g = sem_ref.acquire(est_mem);
                        sort_single_bin_bucketed(
                            raw_arc.clone(),
                            &raw_paths_ref[grp],
                            &chunks_ref[bin_id],
                            cfg.k,
                            cfg.min_count,
                            use_u64,
                            direct_trigger_mode,
                            top_shift,
                            part_shift,
                            part_mask,
                            max_bucket_cap,
                            &mut buckets_u64,
                            &mut buckets_u128,
                            &mut scratch_u64,
                            &mut scratch_u128,
                            &mut pw_buf,
                        )
                    };

                    // Drop our Arc handle; if last bin in this raw container, close & delete immediately!
                    drop(raw_arc);
                    if raw_rem_ref[grp].fetch_sub(1, Ordering::AcqRel) == 1 {
                        let mut guard = raw_files_ref[grp].lock().unwrap();
                        *guard = None;
                        drop(guard);
                        let _ = fs::remove_file(&raw_paths_ref[grp]);
                    }

                    match res {
                        Ok((written, mut offsets, counts)) => {
                            if written > 0 {
                                let write_res: Result<u64, String> = {
                                    let mut sc = sorted_cont_ref[grp].lock().unwrap();
                                    let base_off = sc.offset;
                                    match sc.writer.write_all(&pw_buf) {
                                        Ok(()) => {
                                            sc.offset += pw_buf.len() as u64;
                                            Ok(base_off)
                                        }
                                        Err(e) => Err(format!(
                                            "Failed writing sorted container {}: {}",
                                            grp, e
                                        )),
                                    }
                                };
                                match write_res {
                                    Ok(base_off) => {
                                        for p in 0..MAX_MERGE_PARTS {
                                            if counts[p] > 0 {
                                                offsets[p] += base_off;
                                            }
                                        }
                                        let mut g = metas_ref.lock().unwrap();
                                        g[bin_id] = Some(SortedBinMeta {
                                            group_idx: grp,
                                            offsets,
                                            counts,
                                        });
                                    }
                                    Err(e) => {
                                        let mut g = err_ref.lock().unwrap();
                                        if g.is_none() {
                                            *g = Some(e);
                                        }
                                        return;
                                    }
                                }
                            }
                            pw_buf.clear();
                            if pw_buf.capacity() > 32 * 1024 * 1024 {
                                pw_buf = Vec::with_capacity(4 * 1024 * 1024);
                            }
                            let d = done_ref.fetch_add(1, Ordering::Relaxed) + 1;
                            if let Ok(mut p) = pb_ref.try_lock() {
                                p.update(d as u64);
                            }
                        }
                        Err(e) => {
                            let mut g = err_ref.lock().unwrap();
                            if g.is_none() {
                                *g = Some(e);
                            }
                            return;
                        }
                    }
                }
            });
        }
    });

    // Drop any leftover raw files and flush/close all 32 sorted containers
    drop(raw_files);
    for rp in &raw_paths {
        let _ = fs::remove_file(rp);
    }
    for (g, mtx) in sorted_containers.into_iter().enumerate() {
        let mut sc = mtx.into_inner().unwrap();
        sc.writer
            .flush()
            .map_err(|e| format!("Failed flushing sorted container {}: {}", g, e))?;
    }

    if let Some(err) = first_err.into_inner().unwrap() {
        return Err(err);
    }
    pb.into_inner().unwrap().finish(total_bins_to_sort);

    // STAGE 3: Parallel 64-partition Loser Tree merge directly into `<prefix>.kmers.skd`
    let active_metas: Vec<SortedBinMeta> = sorted_metas
        .into_inner()
        .unwrap()
        .into_iter()
        .flatten()
        .collect();

    logger.info(&format!(
        "Stage 3/3: Merging {} sorted bin(s) ({} partitions) into {}...",
        active_metas.len(),
        num_parts,
        out_path.display()
    ));

    let trigger_str = trigger_filter
        .as_ref()
        .map(|t| t.seq.as_str())
        .unwrap_or("");
    let header = merge_sorted_bins_parallel_to_skd(
        &active_metas,
        &sorted_paths,
        &work_dir,
        &out_path,
        cfg.k,
        cfg.min_count,
        trigger_str,
        use_u64,
        num_parts,
        part_shift,
        part_mask,
        cfg.threads.max(1),
    )
    .map_err(|e| format!("Failed writing SKD output '{}': {}", out_path.display(), e))?;

    logger.output(&format!("K-mer database written to: {}", out_path.display()));
    logger.info(&format!(
        "SEXmer count complete | unique_kmers={} | total_count={} | median_depth={} | elapsed={:.1} s",
        fmt_commas(header.num_kmers),
        fmt_commas(header.total_count),
        header.median_count,
        logger.elapsed_secs()
    ));

    Ok(CountResult {
        output_path: out_path,
        header,
        total_reads: n_reads,
        total_bases: n_bases,
    })
}

/// Multi-threaded Stage 1: concurrent reader threads (1 per input file, capped at `threads/2`)
/// extract sequences zero-copy (`append_next_seq`) into recycled 1 MiB slabs consumed by
/// persistent worker threads.
#[allow(clippy::too_many_arguments)]
fn stage1_partition_parallel(
    reads: &[PathBuf],
    k: usize,
    use_u64: bool,
    trigger: Option<&TriggerFilter>,
    threads: usize,
    writers: &[Mutex<RawContainer>],
    bin_bytes: &[AtomicU64],
    bin_kmers: &[AtomicU64],
    total_reads: &AtomicU64,
    total_bases: &AtomicU64,
) -> Result<(), String> {
    if threads == 1 {
        let mut wb = WorkerBins::new();
        let mut seq_buf = Vec::with_capacity(4096);
        for path in reads {
            let mut reader = FastxReader::open(path)
                .map_err(|e| format!("Failed to open '{}': {}", path.display(), e))?;
            let mut r_cnt = 0u64;
            let mut b_cnt = 0u64;
            loop {
                seq_buf.clear();
                match reader
                    .append_next_seq(&mut seq_buf)
                    .map_err(|e| format!("Failed reading '{}': {}", path.display(), e))?
                {
                    Some(slen) => {
                        r_cnt += 1;
                        b_cnt += slen as u64;
                        wb.process_sequence(
                            &seq_buf,
                            k,
                            use_u64,
                            trigger,
                            writers,
                            bin_bytes,
                            bin_kmers,
                        )?;
                    }
                    None => break,
                }
            }
            total_reads.fetch_add(r_cnt, Ordering::Relaxed);
            total_bases.fetch_add(b_cnt, Ordering::Relaxed);
        }
        wb.flush_all(writers, bin_bytes, bin_kmers)?;
        return Ok(());
    }

    let n_readers = reads.len().min((threads / 2).max(1));
    let n_workers = threads.saturating_sub(n_readers).max(1);
    let pool_slabs = n_workers * 3 + n_readers;
    let (data_tx, data_rx) = mpsc::sync_channel::<SeqSlab>(pool_slabs);
    let (free_tx, free_rx) = mpsc::sync_channel::<SeqSlab>(pool_slabs);
    for _ in 0..pool_slabs {
        let _ = free_tx.send(SeqSlab::with_capacity(SLAB_TARGET_BYTES + 4096));
    }

    let data_rx = Mutex::new(data_rx);
    let free_rx = Mutex::new(free_rx);
    let next_file = AtomicUsize::new(0);
    let first_err: Mutex<Option<String>> = Mutex::new(None);

    let set_err = |msg: String| {
        let mut g = first_err.lock().unwrap();
        if g.is_none() {
            *g = Some(msg);
        }
    };

    std::thread::scope(|s| {
        for _ in 0..n_readers {
            let tx_c = data_tx.clone();
            let free_rx_ref = &free_rx;
            let next_file_ref = &next_file;
            let set_err_ref = &set_err;
            s.spawn(move || {
                loop {
                    let fidx = next_file_ref.fetch_add(1, Ordering::Relaxed);
                    if fidx >= reads.len() {
                        break;
                    }
                    let path = &reads[fidx];
                    let mut reader = match FastxReader::open(path) {
                        Ok(r) => r,
                        Err(e) => {
                            set_err_ref(format!("Failed to open '{}': {}", path.display(), e));
                            return;
                        }
                    };
                    let mut r_cnt = 0u64;
                    let mut b_cnt = 0u64;
                    let mut slab = match free_rx_ref.lock().unwrap().recv() {
                        Ok(mut sl) => {
                            sl.clear();
                            sl
                        }
                        Err(_) => SeqSlab::with_capacity(SLAB_TARGET_BYTES + 4096),
                    };

                    loop {
                        match reader.append_next_seq(&mut slab.data) {
                            Ok(Some(slen)) => {
                                r_cnt += 1;
                                b_cnt += slen as u64;
                                slab.ends.push(slab.data.len());
                                if slab.data.len() >= SLAB_TARGET_BYTES {
                                    if tx_c.send(slab).is_err() {
                                        return;
                                    }
                                    slab = match free_rx_ref.lock().unwrap().recv() {
                                        Ok(mut sl) => {
                                            sl.clear();
                                            sl
                                        }
                                        Err(_) => return,
                                    };
                                }
                            }
                            Ok(None) => break,
                            Err(e) => {
                                set_err_ref(format!("Failed reading '{}': {}", path.display(), e));
                                return;
                            }
                        }
                    }
                    if !slab.is_empty() && tx_c.send(slab).is_err() {
                        return;
                    }
                    total_reads.fetch_add(r_cnt, Ordering::Relaxed);
                    total_bases.fetch_add(b_cnt, Ordering::Relaxed);
                }
            });
        }
        drop(data_tx);

        for _ in 0..n_workers {
            let rx_ref = &data_rx;
            let free_tx_c = free_tx.clone();
            let set_err_ref = &set_err;
            s.spawn(move || {
                let mut wb = WorkerBins::new();
                loop {
                    let slab = {
                        let guard = rx_ref.lock().unwrap();
                        guard.recv()
                    };
                    let slab = match slab {
                        Ok(sl) => sl,
                        Err(_) => break,
                    };
                    let mut start = 0usize;
                    for &end in &slab.ends {
                        if let Err(e) = wb.process_sequence(
                            &slab.data[start..end],
                            k,
                            use_u64,
                            trigger,
                            writers,
                            bin_bytes,
                            bin_kmers,
                        ) {
                            set_err_ref(e);
                            return;
                        }
                        start = end;
                    }
                    let _ = free_tx_c.send(slab);
                }
                if let Err(e) = wb.flush_all(writers, bin_bytes, bin_kmers) {
                    set_err_ref(e);
                }
            });
        }
        drop(free_tx);
    });

    if let Some(err) = first_err.into_inner().unwrap() {
        return Err(err);
    }
    Ok(())
}

fn run_count_tiny_k(
    cfg: &CountConfig,
    trigger: Option<&TriggerFilter>,
    out_path: &Path,
    logger: &Logger,
) -> Result<CountResult, String> {
    let table_len = 1usize << (2 * cfg.k);
    let mut counts = vec![0u32; table_len];
    let mask = kmer_mask_u64(cfg.k);
    let rc_shift = 2 * (cfg.k - 1);
    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut seq = Vec::with_capacity(4096);

    for path in &cfg.reads {
        let mut reader = FastxReader::open(path)
            .map_err(|e| format!("Failed to open '{}': {}", path.display(), e))?;
        loop {
            seq.clear();
            let Some(slen) = reader
                .append_next_seq(&mut seq)
                .map_err(|e| format!("Failed reading '{}': {}", path.display(), e))?
            else {
                break;
            };
            total_reads += 1;
            total_bases += slen as u64;
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut run = 0usize;
            for &b in &seq {
                let v = BASE_TO_2BIT[b as usize];
                if v == 0xFF {
                    fwd = 0;
                    rc = 0;
                    run = 0;
                    continue;
                }
                let v64 = v as u64;
                fwd = ((fwd << 2) | v64) & mask;
                rc = (rc >> 2) | ((3 - v64) << rc_shift);
                run += 1;
                if run >= cfg.k {
                    let canon = if fwd <= rc { fwd } else { rc };
                    counts[canon as usize] = counts[canon as usize].saturating_add(1);
                }
            }
        }
    }

    let trig_str = trigger.map(|t| t.seq.as_str()).unwrap_or("");
    let mut writer = SkdWriter::create(out_path, cfg.k, cfg.min_count, trig_str)
        .map_err(|e| format!("Failed creating '{}': {}", out_path.display(), e))?;
    for (kmer, &cnt) in counts.iter().enumerate() {
        if cnt >= cfg.min_count {
            if let Some(tf) = trigger {
                if !tf.matches_u64(kmer as u64) {
                    continue;
                }
            }
            writer
                .write_kmer(kmer as u128, cnt)
                .map_err(|e| format!("Write error: {}", e))?;
        }
    }
    let header = writer
        .finish()
        .map_err(|e| format!("Finish error: {}", e))?;
    logger.output(&format!("K-mer database written to: {}", out_path.display()));
    logger.info(&format!(
        "SEXmer count complete | unique_kmers={} | total_count={} | median_depth={} | elapsed={:.1} s",
        fmt_commas(header.num_kmers),
        fmt_commas(header.total_count),
        header.median_count,
        logger.elapsed_secs()
    ));
    Ok(CountResult {
        output_path: out_path.to_path_buf(),
        header,
        total_reads,
        total_bases,
    })
}

struct WorkerBins {
    bufs: Vec<Vec<u8>>,
    kmers: [u64; NUM_BINS],
}

impl WorkerBins {
    fn new() -> Self {
        Self {
            bufs: (0..NUM_BINS)
                .map(|_| Vec::with_capacity(WORKER_BIN_FLUSH_BYTES))
                .collect(),
            kmers: [0u64; NUM_BINS],
        }
    }

    fn flush_bin(
        &mut self,
        b: usize,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        let buf = &mut self.bufs[b];
        if buf.is_empty() {
            return Ok(());
        }
        let len = buf.len() as u64;
        let grp = b / BINS_PER_CONTAINER;
        let sub = b % BINS_PER_CONTAINER;
        {
            let mut c = writers[grp].lock().unwrap();
            let off = c.offset;
            c.writer
                .write_all(buf)
                .map_err(|e| format!("Failed writing to temp container {} (bin {}): {}", grp, b, e))?;
            c.offset += len;
            c.chunks[sub].push((off, len as u32));
        }
        bin_bytes[b].fetch_add(len, Ordering::Relaxed);
        bin_kmers[b].fetch_add(self.kmers[b], Ordering::Relaxed);
        self.kmers[b] = 0;
        buf.clear();
        Ok(())
    }

    fn flush_all(
        &mut self,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        for b in 0..NUM_BINS {
            self.flush_bin(b, writers, bin_bytes, bin_kmers)?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn process_sequence(
        &mut self,
        seq: &[u8],
        k: usize,
        use_u64: bool,
        trigger: Option<&TriggerFilter>,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        if seq.len() < k {
            return Ok(());
        }
        if let Some(tf) = trigger {
            self.process_seq_triggered(seq, k, use_u64, tf, writers, bin_bytes, bin_kmers)
        } else if k >= 10 {
            self.process_seq_superkmers_m8(seq, k, writers, bin_bytes, bin_kmers)
        } else {
            self.process_seq_superkmers_m5(seq, k, writers, bin_bytes, bin_kmers)
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn process_seq_triggered(
        &mut self,
        seq: &[u8],
        k: usize,
        use_u64: bool,
        tf: &TriggerFilter,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        let rc_shift = 2 * (k - 1);
        if use_u64 {
            let mask = kmer_mask_u64(k);
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut run = 0usize;
            for &base in seq {
                let v = BASE_TO_2BIT[base as usize];
                if v == 0xFF {
                    fwd = 0;
                    rc = 0;
                    run = 0;
                    continue;
                }
                let v64 = v as u64;
                fwd = ((fwd << 2) | v64) & mask;
                rc = (rc >> 2) | ((3 - v64) << rc_shift);
                run += 1;
                if run >= k {
                    let canon = if fwd <= rc { fwd } else { rc };
                    if tf.matches_u64(canon) {
                        let b = (mix_sig(canon) as usize) & BIN_MASK;
                        self.bufs[b].extend_from_slice(&canon.to_le_bytes());
                        self.kmers[b] += 1;
                        if self.bufs[b].len() >= WORKER_BIN_FLUSH_BYTES {
                            self.flush_bin(b, writers, bin_bytes, bin_kmers)?;
                        }
                    }
                }
            }
        } else {
            let mask = kmer_mask_u128(k);
            let mut fwd = 0u128;
            let mut rc = 0u128;
            let mut run = 0usize;
            for &base in seq {
                let v = BASE_TO_2BIT[base as usize];
                if v == 0xFF {
                    fwd = 0;
                    rc = 0;
                    run = 0;
                    continue;
                }
                let v128 = v as u128;
                fwd = ((fwd << 2) | v128) & mask;
                rc = (rc >> 2) | ((3 - v128) << rc_shift);
                run += 1;
                if run >= k {
                    let canon = if fwd <= rc { fwd } else { rc };
                    if tf.matches_u128(canon) {
                        let b =
                            (mix_sig((canon as u64) ^ ((canon >> 64) as u64)) as usize) & BIN_MASK;
                        self.bufs[b].extend_from_slice(&canon.to_le_bytes());
                        self.kmers[b] += 1;
                        if self.bufs[b].len() >= WORKER_BIN_FLUSH_BYTES {
                            self.flush_bin(b, writers, bin_bytes, bin_kmers)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Ultra-fast LUT-based `m = 8` super-k-mer extractor (`k = 10..=63`) with fixed stack ring buffer.
    fn process_seq_superkmers_m8(
        &mut self,
        seq: &[u8],
        k: usize,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        const M: usize = 8;
        let lut = sig8_lut();
        let w = k - M + 1; // 3..=56 (always < 64)

        let n = seq.len();
        let mut i = 0usize;
        let mut q_pos = [0usize; 64];
        let mut q_sig = [0u32; 64];

        while i < n {
            while i < n && BASE_TO_2BIT[seq[i] as usize] == 0xFF {
                i += 1;
            }
            let run_start = i;
            while i < n && BASE_TO_2BIT[seq[i] as usize] != 0xFF {
                i += 1;
            }
            let run = &seq[run_start..i];
            if run.len() < k {
                continue;
            }

            let mut m_fwd = 0u32;
            let mut head = 0usize;
            let mut tail = 0usize;
            let mut cur_bin: usize = usize::MAX;
            let mut super_start: usize = 0;

            for (pos, &b) in run.iter().enumerate() {
                let v = BASE_TO_2BIT[b as usize] as u32;
                m_fwd = ((m_fwd << 2) | v) & 0xFFFF;
                if pos + 1 < M {
                    continue;
                }
                let j = pos + 1 - M;
                let s = lut[m_fwd as usize];

                while head != tail {
                    let back = (tail.wrapping_sub(1)) & 63;
                    if q_sig[back] >= s {
                        tail = back;
                    } else {
                        break;
                    }
                }
                q_pos[tail] = j;
                q_sig[tail] = s;
                tail = (tail + 1) & 63;

                if j + 1 >= w {
                    let kmer_start = j + 1 - w;
                    while q_pos[head] < kmer_start {
                        head = (head + 1) & 63;
                    }
                    let bin = (q_sig[head] as usize) & BIN_MASK;

                    if cur_bin == usize::MAX {
                        cur_bin = bin;
                        super_start = kmer_start;
                    } else if bin != cur_bin || (kmer_start + k - super_start) > MAX_SUPER_LEN {
                        let super_end = (kmer_start - 1) + k;
                        let sk = &run[super_start..super_end];
                        pack_superkmer(sk, &mut self.bufs[cur_bin]);
                        self.kmers[cur_bin] += (sk.len() - k + 1) as u64;
                        if self.bufs[cur_bin].len() >= WORKER_BIN_FLUSH_BYTES {
                            self.flush_bin(cur_bin, writers, bin_bytes, bin_kmers)?;
                        }
                        cur_bin = bin;
                        super_start = kmer_start;
                    }
                }
            }

            if cur_bin != usize::MAX {
                let sk = &run[super_start..run.len()];
                pack_superkmer(sk, &mut self.bufs[cur_bin]);
                self.kmers[cur_bin] += (sk.len() - k + 1) as u64;
                if self.bufs[cur_bin].len() >= WORKER_BIN_FLUSH_BYTES {
                    self.flush_bin(cur_bin, writers, bin_bytes, bin_kmers)?;
                }
            }
        }
        Ok(())
    }

    /// Fallback `m = 5` super-k-mer extractor for `k = 9`.
    fn process_seq_superkmers_m5(
        &mut self,
        seq: &[u8],
        k: usize,
        writers: &[Mutex<RawContainer>],
        bin_bytes: &[AtomicU64],
        bin_kmers: &[AtomicU64],
    ) -> Result<(), String> {
        const M: usize = 5;
        let m_mask = kmer_mask_u64(M);
        let m_rc_shift = 2 * (M - 1);
        let w = k - M + 1;

        let n = seq.len();
        let mut i = 0usize;
        let mut q_pos = [0usize; 64];
        let mut q_sig = [0u32; 64];

        while i < n {
            while i < n && BASE_TO_2BIT[seq[i] as usize] == 0xFF {
                i += 1;
            }
            let run_start = i;
            while i < n && BASE_TO_2BIT[seq[i] as usize] != 0xFF {
                i += 1;
            }
            let run = &seq[run_start..i];
            if run.len() < k {
                continue;
            }

            let mut m_fwd = 0u64;
            let mut m_rc = 0u64;
            let mut head = 0usize;
            let mut tail = 0usize;
            let mut cur_bin: usize = usize::MAX;
            let mut super_start: usize = 0;

            for (pos, &b) in run.iter().enumerate() {
                let v = BASE_TO_2BIT[b as usize] as u64;
                m_fwd = ((m_fwd << 2) | v) & m_mask;
                m_rc = (m_rc >> 2) | ((3 - v) << m_rc_shift);
                if pos + 1 < M {
                    continue;
                }
                let j = pos + 1 - M;
                let cm = if m_fwd <= m_rc { m_fwd } else { m_rc };
                let s = mix_sig(cm) as u32;

                while head != tail {
                    let back = (tail.wrapping_sub(1)) & 63;
                    if q_sig[back] >= s {
                        tail = back;
                    } else {
                        break;
                    }
                }
                q_pos[tail] = j;
                q_sig[tail] = s;
                tail = (tail + 1) & 63;

                if j + 1 >= w {
                    let kmer_start = j + 1 - w;
                    while q_pos[head] < kmer_start {
                        head = (head + 1) & 63;
                    }
                    let bin = (q_sig[head] as usize) & BIN_MASK;

                    if cur_bin == usize::MAX {
                        cur_bin = bin;
                        super_start = kmer_start;
                    } else if bin != cur_bin || (kmer_start + k - super_start) > MAX_SUPER_LEN {
                        let super_end = (kmer_start - 1) + k;
                        let sk = &run[super_start..super_end];
                        pack_superkmer(sk, &mut self.bufs[cur_bin]);
                        self.kmers[cur_bin] += (sk.len() - k + 1) as u64;
                        if self.bufs[cur_bin].len() >= WORKER_BIN_FLUSH_BYTES {
                            self.flush_bin(cur_bin, writers, bin_bytes, bin_kmers)?;
                        }
                        cur_bin = bin;
                        super_start = kmer_start;
                    }
                }
            }

            if cur_bin != usize::MAX {
                let sk = &run[super_start..run.len()];
                pack_superkmer(sk, &mut self.bufs[cur_bin]);
                self.kmers[cur_bin] += (sk.len() - k + 1) as u64;
                if self.bufs[cur_bin].len() >= WORKER_BIN_FLUSH_BYTES {
                    self.flush_bin(cur_bin, writers, bin_bytes, bin_kmers)?;
                }
            }
        }
        Ok(())
    }
}

#[inline(always)]
fn pack_superkmer(seq: &[u8], out: &mut Vec<u8>) {
    debug_assert!(!seq.is_empty() && seq.len() <= MAX_SUPER_LEN);
    out.push(seq.len() as u8);
    let (chunks, rem) = seq.as_chunks::<4>();
    for c in chunks {
        let b = BASE_TO_2BIT[c[0] as usize]
            | (BASE_TO_2BIT[c[1] as usize] << 2)
            | (BASE_TO_2BIT[c[2] as usize] << 4)
            | (BASE_TO_2BIT[c[3] as usize] << 6);
        out.push(b);
    }
    if !rem.is_empty() {
        let mut b = 0u8;
        for (idx, &ch) in rem.iter().enumerate() {
            b |= BASE_TO_2BIT[ch as usize] << (2 * idx);
        }
        out.push(b);
    }
}

/// Fast direct-slice expansion of raw super-k-mer or trigger stream into `u64` canonical k-mers.
fn expand_raw_reader_u64<R: Read, F: FnMut(u64)>(
    reader: R,
    label: &str,
    k: usize,
    direct_trigger_mode: bool,
    mut emit: F,
) -> Result<(), String> {
    let mut r = BufReader::with_capacity(256 * 1024, reader);

    if direct_trigger_mode {
        loop {
            let buf = r
                .fill_buf()
                .map_err(|e| format!("Read error in '{}': {}", label, e))?;
            if buf.is_empty() {
                break;
            }
            if buf.len() >= 8 {
                let (chunks, _) = buf.as_chunks::<8>();
                for c in chunks {
                    emit(u64::from_le_bytes(*c));
                }
                let consumed = chunks.len() * 8;
                r.consume(consumed);
            } else {
                let mut tmp = [0u8; 8];
                match r.read_exact(&mut tmp) {
                    Ok(()) => emit(u64::from_le_bytes(tmp)),
                    Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                    Err(e) => return Err(format!("Read error in '{}': {}", label, e)),
                }
            }
        }
        return Ok(());
    }

    let mask = kmer_mask_u64(k);
    let rc_shift = 2 * (k - 1);
    let mut len_buf = [0u8; 1];
    let mut packed = [0u8; 64];

    #[inline(always)]
    fn decode_super_u64<F: FnMut(u64)>(
        bytes: &[u8],
        len: usize,
        k: usize,
        mask: u64,
        rc_shift: usize,
        emit: &mut F,
    ) {
        let mut fwd = 0u64;
        let mut rc = 0u64;
        for pos in 0..len {
            let v = ((bytes[pos >> 2] >> (2 * (pos & 3))) & 3) as u64;
            fwd = ((fwd << 2) | v) & mask;
            rc = (rc >> 2) | ((3 - v) << rc_shift);
            if pos + 1 >= k {
                emit(if fwd <= rc { fwd } else { rc });
            }
        }
    }

    loop {
        let consumed = {
            let buf = r
                .fill_buf()
                .map_err(|e| format!("Read error in '{}': {}", label, e))?;
            if buf.is_empty() {
                break;
            }
            let mut off = 0usize;
            while off < buf.len() {
                let len = buf[off] as usize;
                let n_bytes = len.div_ceil(4);
                if off + 1 + n_bytes > buf.len() {
                    break;
                }
                decode_super_u64(&buf[off + 1..off + 1 + n_bytes], len, k, mask, rc_shift, &mut emit);
                off += 1 + n_bytes;
            }
            off
        };
        if consumed > 0 {
            r.consume(consumed);
        } else {
            match r.read_exact(&mut len_buf) {
                Ok(()) => {}
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(format!("Read error in '{}': {}", label, e)),
            }
            let len = len_buf[0] as usize;
            let n_bytes = len.div_ceil(4);
            r.read_exact(&mut packed[..n_bytes])
                .map_err(|e| format!("Corrupt super-k-mer in '{}': {}", label, e))?;
            decode_super_u64(&packed[..n_bytes], len, k, mask, rc_shift, &mut emit);
        }
    }
    Ok(())
}

/// Fast direct-slice expansion of raw super-k-mer or trigger stream into `u128` canonical k-mers.
fn expand_raw_reader_u128<R: Read, F: FnMut(u128)>(
    reader: R,
    label: &str,
    k: usize,
    direct_trigger_mode: bool,
    mut emit: F,
) -> Result<(), String> {
    let mut r = BufReader::with_capacity(256 * 1024, reader);

    if direct_trigger_mode {
        loop {
            let buf = r
                .fill_buf()
                .map_err(|e| format!("Read error in '{}': {}", label, e))?;
            if buf.is_empty() {
                break;
            }
            if buf.len() >= 16 {
                let (chunks, _) = buf.as_chunks::<16>();
                for c in chunks {
                    emit(u128::from_le_bytes(*c));
                }
                let consumed = chunks.len() * 16;
                r.consume(consumed);
            } else {
                let mut tmp = [0u8; 16];
                match r.read_exact(&mut tmp) {
                    Ok(()) => emit(u128::from_le_bytes(tmp)),
                    Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                    Err(e) => return Err(format!("Read error in '{}': {}", label, e)),
                }
            }
        }
        return Ok(());
    }

    let mask = kmer_mask_u128(k);
    let rc_shift = 2 * (k - 1);
    let mut len_buf = [0u8; 1];
    let mut packed = [0u8; 64];

    #[inline(always)]
    fn decode_super_u128<F: FnMut(u128)>(
        bytes: &[u8],
        len: usize,
        k: usize,
        mask: u128,
        rc_shift: usize,
        emit: &mut F,
    ) {
        let mut fwd = 0u128;
        let mut rc = 0u128;
        for pos in 0..len {
            let v = ((bytes[pos >> 2] >> (2 * (pos & 3))) & 3) as u128;
            fwd = ((fwd << 2) | v) & mask;
            rc = (rc >> 2) | ((3 - v) << rc_shift);
            if pos + 1 >= k {
                emit(if fwd <= rc { fwd } else { rc });
            }
        }
    }

    loop {
        let consumed = {
            let buf = r
                .fill_buf()
                .map_err(|e| format!("Read error in '{}': {}", label, e))?;
            if buf.is_empty() {
                break;
            }
            let mut off = 0usize;
            while off < buf.len() {
                let len = buf[off] as usize;
                let n_bytes = len.div_ceil(4);
                if off + 1 + n_bytes > buf.len() {
                    break;
                }
                decode_super_u128(&buf[off + 1..off + 1 + n_bytes], len, k, mask, rc_shift, &mut emit);
                off += 1 + n_bytes;
            }
            off
        };
        if consumed > 0 {
            r.consume(consumed);
        } else {
            match r.read_exact(&mut len_buf) {
                Ok(()) => {}
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(format!("Read error in '{}': {}", label, e)),
            }
            let len = len_buf[0] as usize;
            let n_bytes = len.div_ceil(4);
            r.read_exact(&mut packed[..n_bytes])
                .map_err(|e| format!("Corrupt super-k-mer in '{}': {}", label, e))?;
            decode_super_u128(&packed[..n_bytes], len, k, mask, rc_shift, &mut emit);
        }
    }
    Ok(())
}

/// Zero-scratch in-place American Flag MSD radix sort + L1-cache `sort_unstable` (`u64`).
/// Cuts Stage-2 memory usage in half (no duplicate `scratch` Vec) and runs 2-3x faster via L1/L2 locality.
pub fn radix_sort_u64(data: &mut [u64], k: usize) {
    let top_shift = (2 * k).saturating_sub(8);
    american_flag_u64(data, top_shift);
}

fn american_flag_u64(data: &mut [u64], bit_shift: usize) {
    let n = data.len();
    if n <= 2048 {
        data.sort_unstable();
        return;
    }

    let mut counts = [0usize; 256];
    for &v in data.iter() {
        counts[((v >> bit_shift) & 0xFF) as usize] += 1;
    }

    if counts.contains(&n) {
        if bit_shift >= 8 {
            american_flag_u64(data, bit_shift - 8);
        } else if bit_shift > 0 {
            data.sort_unstable();
        }
        return;
    }

    let mut starts = [0usize; 256];
    let mut next = [0usize; 256];
    let mut ends = [0usize; 256];
    let mut acc = 0usize;
    for b in 0..256 {
        starts[b] = acc;
        next[b] = acc;
        acc += counts[b];
        ends[b] = acc;
    }

    for b in 0..256 {
        while next[b] < ends[b] {
            let idx = next[b];
            let mut val = data[idx];
            let mut target = ((val >> bit_shift) & 0xFF) as usize;
            if target == b {
                next[b] += 1;
                continue;
            }
            loop {
                let dst = next[target];
                next[target] += 1;
                std::mem::swap(&mut val, &mut data[dst]);
                target = ((val >> bit_shift) & 0xFF) as usize;
                if target == b {
                    data[idx] = val;
                    next[b] += 1;
                    break;
                }
            }
        }
    }

    if bit_shift > 0 {
        let next_shift = bit_shift.saturating_sub(8);
        for b in 0..256 {
            let s = starts[b];
            let e = ends[b];
            if e - s > 1 {
                if bit_shift <= 8 || (e - s) <= 2048 {
                    data[s..e].sort_unstable();
                } else {
                    american_flag_u64(&mut data[s..e], next_shift);
                }
            }
        }
    }
}

/// Zero-scratch in-place American Flag MSD radix sort + L1-cache `sort_unstable` (`u128`).
pub fn radix_sort_u128(data: &mut [u128], k: usize) {
    let top_shift = (2 * k).saturating_sub(8);
    american_flag_u128(data, top_shift);
}

fn american_flag_u128(data: &mut [u128], bit_shift: usize) {
    let n = data.len();
    if n <= 2048 {
        data.sort_unstable();
        return;
    }

    let mut counts = [0usize; 256];
    for &v in data.iter() {
        counts[((v >> bit_shift) & 0xFF) as usize] += 1;
    }

    if counts.contains(&n) {
        if bit_shift >= 8 {
            american_flag_u128(data, bit_shift - 8);
        } else if bit_shift > 0 {
            data.sort_unstable();
        }
        return;
    }

    let mut starts = [0usize; 256];
    let mut next = [0usize; 256];
    let mut ends = [0usize; 256];
    let mut acc = 0usize;
    for b in 0..256 {
        starts[b] = acc;
        next[b] = acc;
        acc += counts[b];
        ends[b] = acc;
    }

    for b in 0..256 {
        while next[b] < ends[b] {
            let idx = next[b];
            let mut val = data[idx];
            let mut target = ((val >> bit_shift) & 0xFF) as usize;
            if target == b {
                next[b] += 1;
                continue;
            }
            loop {
                let dst = next[target];
                next[target] += 1;
                std::mem::swap(&mut val, &mut data[dst]);
                target = ((val >> bit_shift) & 0xFF) as usize;
                if target == b {
                    data[idx] = val;
                    next[b] += 1;
                    break;
                }
            }
        }
    }

    if bit_shift > 0 {
        let next_shift = bit_shift.saturating_sub(8);
        for b in 0..256 {
            let s = starts[b];
            let e = ends[b];
            if e - s > 1 {
                if bit_shift <= 8 || (e - s) <= 2048 {
                    data[s..e].sort_unstable();
                } else {
                    american_flag_u128(&mut data[s..e], next_shift);
                }
            }
        }
    }
}

/// Helper packing `(delta, count)` varints into one 24-byte stack buffer.
#[inline(always)]
fn encode_delta_count_u128(mut delta: u128, mut count: u32, buf: &mut [u8; 24]) -> usize {
    let mut i = 0usize;
    while delta >= 0x80 {
        buf[i] = ((delta as u8) & 0x7F) | 0x80;
        delta >>= 7;
        i += 1;
    }
    buf[i] = delta as u8;
    i += 1;
    while count >= 0x80 {
        buf[i] = ((count as u8) & 0x7F) | 0x80;
        count >>= 7;
        i += 1;
    }
    buf[i] = count as u8;
    i + 1
}

/// In-memory writer for prefix-partitioned sorted varint bin records (flushed in one contiguous write
/// to the bin's multiplexed `SortedContainer`, keeping total open FDs <= 32!).
struct PartedBinWriter<'a> {
    buf: &'a mut Vec<u8>,
    part_shift: usize,
    part_mask: usize,
    total_records: u64,
    offsets: [u64; MAX_MERGE_PARTS],
    counts: [u64; MAX_MERGE_PARTS],
    cur_part: usize,
    prev_in_part: Option<u128>,
}

impl<'a> PartedBinWriter<'a> {
    fn new(buf: &'a mut Vec<u8>, part_shift: usize, part_mask: usize) -> Self {
        buf.clear();
        Self {
            buf,
            part_shift,
            part_mask,
            total_records: 0,
            offsets: [0u64; MAX_MERGE_PARTS],
            counts: [0u64; MAX_MERGE_PARTS],
            cur_part: usize::MAX,
            prev_in_part: None,
        }
    }

    #[inline(always)]
    fn write_record(&mut self, val: u128, cnt: u32) {
        let p = ((val >> self.part_shift) as usize) & self.part_mask;
        let delta = if p != self.cur_part {
            self.cur_part = p;
            self.offsets[p] = self.buf.len() as u64;
            self.prev_in_part = Some(val);
            val
        } else {
            let prev = self.prev_in_part.unwrap();
            self.prev_in_part = Some(val);
            val - prev
        };
        let mut tmp = [0u8; 24];
        let n = encode_delta_count_u128(delta, cnt, &mut tmp);
        self.buf.extend_from_slice(&tmp[..n]);
        self.counts[p] += 1;
        self.total_records += 1;
    }

    fn write_runs_u64(&mut self, sorted: &[u64], min_count: u32) {
        let mut i = 0usize;
        let n = sorted.len();
        while i < n {
            let val = sorted[i];
            let start = i;
            i += 1;
            while i < n && sorted[i] == val {
                i += 1;
            }
            let cnt = (i - start).min(u32::MAX as usize) as u32;
            if cnt >= min_count {
                self.write_record(val as u128, cnt);
            }
        }
    }

    fn write_runs_u128(&mut self, sorted: &[u128], min_count: u32) {
        let mut i = 0usize;
        let n = sorted.len();
        while i < n {
            let val = sorted[i];
            let start = i;
            i += 1;
            while i < n && sorted[i] == val {
                i += 1;
            }
            let cnt = (i - start).min(u32::MAX as usize) as u32;
            if cnt >= min_count {
                self.write_record(val, cnt);
            }
        }
    }

    fn finish(self) -> (u64, [u64; MAX_MERGE_PARTS], [u64; MAX_MERGE_PARTS]) {
        (self.total_records, self.offsets, self.counts)
    }
}

/// Single-histogram-pass L2-cache 9-bit LSD radix sort (`u64`) operating on a small
/// bucket (`~400 KB`) using a tiny reusable `scratch` Vec.
/// For `k = 21` (`active_bits = 34`), executes ONLY 4 L2-cache passes with zero branches!
fn radix_sort_l2_u64(data: &mut [u64], active_bits: usize, scratch: &mut Vec<u64>) {
    let n = data.len();
    if n <= 96 || active_bits == 0 {
        if active_bits > 0 && n > 1 {
            data.sort_unstable();
        }
        return;
    }
    let num_passes = active_bits.div_ceil(9).min(8);
    let mut hists = [[0usize; 512]; 8];
    for &v in data.iter() {
        for (p, h) in hists.iter_mut().enumerate().take(num_passes) {
            h[((v >> (p * 9)) & 0x1FF) as usize] += 1;
        }
    }

    if scratch.len() < n {
        scratch.resize(n, 0);
    }
    let buf = &mut scratch[..n];
    let mut src_is_data = true;

    for (p, counts) in hists.iter().enumerate().take(num_passes) {
        if counts.contains(&n) {
            continue;
        }
        let shift = p * 9;
        let mut offsets = [0usize; 512];
        let mut acc = 0usize;
        for i in 0..512 {
            offsets[i] = acc;
            acc += counts[i];
        }
        if src_is_data {
            for &v in data.iter() {
                let idx = ((v >> shift) & 0x1FF) as usize;
                buf[offsets[idx]] = v;
                offsets[idx] += 1;
            }
        } else {
            for &v in buf.iter() {
                let idx = ((v >> shift) & 0x1FF) as usize;
                data[offsets[idx]] = v;
                offsets[idx] += 1;
            }
        }
        src_is_data = !src_is_data;
    }

    if !src_is_data {
        data.copy_from_slice(buf);
    }
}

/// Single-histogram-pass L2-cache 8-bit LSD radix sort (`u128`) for `k = 33..=63`.
fn radix_sort_l2_u128(data: &mut [u128], active_bits: usize, scratch: &mut Vec<u128>) {
    let n = data.len();
    if n <= 96 || active_bits == 0 {
        if active_bits > 0 && n > 1 {
            data.sort_unstable();
        }
        return;
    }
    let num_passes = active_bits.div_ceil(8).min(16);
    let mut hists = [[0usize; 256]; 16];
    for &v in data.iter() {
        for (p, h) in hists.iter_mut().enumerate().take(num_passes) {
            h[((v >> (p * 8)) & 0xFF) as usize] += 1;
        }
    }

    if scratch.len() < n {
        scratch.resize(n, 0);
    }
    let buf = &mut scratch[..n];
    let mut src_is_data = true;

    for (p, counts) in hists.iter().enumerate().take(num_passes) {
        if counts.contains(&n) {
            continue;
        }
        let shift = p * 8;
        let mut offsets = [0usize; 256];
        let mut acc = 0usize;
        for i in 0..256 {
            offsets[i] = acc;
            acc += counts[i];
        }
        if src_is_data {
            for &v in data.iter() {
                let idx = ((v >> shift) & 0xFF) as usize;
                buf[offsets[idx]] = v;
                offsets[idx] += 1;
            }
        } else {
            for &v in buf.iter() {
                let idx = ((v >> shift) & 0xFF) as usize;
                data[offsets[idx]] = v;
                offsets[idx] += 1;
            }
        }
        src_is_data = !src_is_data;
    }

    if !src_is_data {
        data.copy_from_slice(buf);
    }
}

/// Expand raw super-k-mer bin directly into 256 top-byte buckets, then sort and stream-write
/// each L2-cache-resident bucket in ascending order (eliminating both the full-bin RAM radix
/// pass and full-bin scratch allocation!).
#[allow(clippy::too_many_arguments)]
fn sort_single_bin_bucketed(
    raw_file: Arc<File>,
    raw_path: &Path,
    chunks: &[(u64, u32)],
    k: usize,
    min_count: u32,
    use_u64: bool,
    direct_trigger_mode: bool,
    top_shift: usize,
    part_shift: usize,
    part_mask: usize,
    max_bucket_cap: usize,
    buckets_u64: &mut [Vec<u64>],
    buckets_u128: &mut [Vec<u128>],
    scratch_u64: &mut Vec<u64>,
    scratch_u128: &mut Vec<u128>,
    pw_buf: &mut Vec<u8>,
) -> Result<(u64, [u64; MAX_MERGE_PARTS], [u64; MAX_MERGE_PARTS]), String> {
    let mut pw = PartedBinWriter::new(pw_buf, part_shift, part_mask);
    let label = raw_path.to_string_lossy();
    let reader = ChunkedBinReader::new(raw_file, raw_path, chunks)
        .map_err(|e| format!("Failed opening chunked bin '{}': {}", label, e))?;

    if use_u64 {
        for b in buckets_u64.iter_mut() {
            b.clear();
        }
        expand_raw_reader_u64(reader, &label, k, direct_trigger_mode, |km| {
            let b = ((km >> top_shift) & 0xFF) as usize;
            buckets_u64[b].push(km);
        })?;
        for b in buckets_u64.iter_mut() {
            if !b.is_empty() {
                radix_sort_l2_u64(b, top_shift, scratch_u64);
                pw.write_runs_u64(b, min_count);
                b.clear();
                if b.capacity() > max_bucket_cap {
                    *b = Vec::new();
                }
            }
        }
        if scratch_u64.capacity() > max_bucket_cap {
            *scratch_u64 = Vec::new();
        }
    } else {
        for b in buckets_u128.iter_mut() {
            b.clear();
        }
        expand_raw_reader_u128(reader, &label, k, direct_trigger_mode, |km| {
            let b = ((km >> top_shift) & 0xFF) as usize;
            buckets_u128[b].push(km);
        })?;
        for b in buckets_u128.iter_mut() {
            if !b.is_empty() {
                radix_sort_l2_u128(b, top_shift, scratch_u128);
                pw.write_runs_u128(b, min_count);
                b.clear();
                if b.capacity() > max_bucket_cap {
                    *b = Vec::new();
                }
            }
        }
        if scratch_u128.capacity() > max_bucket_cap {
            *scratch_u128 = Vec::new();
        }
    }

    Ok(pw.finish())
}

/// Sub-partition an extreme bin into 16 prefix-ordered sub-bins right below any trigger prefix.
#[allow(clippy::too_many_arguments)]
fn sort_large_bin_subpartitioned(
    raw_file: Arc<File>,
    raw_path: &Path,
    chunks: &[(u64, u32)],
    work_dir: &Path,
    bin_id: usize,
    k: usize,
    trigger_len: usize,
    min_count: u32,
    use_u64: bool,
    direct_trigger_mode: bool,
    part_shift: usize,
    part_mask: usize,
    pw_buf: &mut Vec<u8>,
) -> Result<(u64, [u64; MAX_MERGE_PARTS], [u64; MAX_MERGE_PARTS]), String> {
    const SUB_BINS: usize = 16;
    let shift = 2 * (k - trigger_len) - 4;
    let mut sub_paths = Vec::with_capacity(SUB_BINS);
    let mut sub_writers = Vec::with_capacity(SUB_BINS);
    for s in 0..SUB_BINS {
        let p = work_dir.join(format!("sub_{:03}_{:02}.raw", bin_id, s));
        let f = File::create(&p)
            .map_err(|e| format!("Failed creating sub-bin '{}': {}", p.display(), e))?;
        sub_paths.push(p);
        sub_writers.push(BufWriter::with_capacity(64 * 1024, f));
    }

    let label = raw_path.to_string_lossy();
    let reader = ChunkedBinReader::new(raw_file, raw_path, chunks)
        .map_err(|e| format!("Failed opening chunked bin '{}': {}", label, e))?;

    if use_u64 {
        expand_raw_reader_u64(reader, &label, k, direct_trigger_mode, |km| {
            let sb = ((km >> shift) & 0xF) as usize;
            let _ = sub_writers[sb].write_all(&km.to_le_bytes());
        })?;
    } else {
        expand_raw_reader_u128(reader, &label, k, direct_trigger_mode, |km| {
            let sb = ((km >> shift) & 0xF) as usize;
            let _ = sub_writers[sb].write_all(&km.to_le_bytes());
        })?;
    }
    for mut sw in sub_writers {
        sw.flush()
            .map_err(|e| format!("Sub-bin flush error: {}", e))?;
    }

    let mut pw = PartedBinWriter::new(pw_buf, part_shift, part_mask);
    for sp in &sub_paths {
        let sz = fs::metadata(sp).map(|m| m.len() as usize).unwrap_or(0);
        if sz == 0 {
            let _ = fs::remove_file(sp);
            continue;
        }
        let sf = File::open(sp)
            .map_err(|e| format!("Failed opening sub-bin '{}': {}", sp.display(), e))?;
        let slabel = sp.to_string_lossy();
        if use_u64 {
            let mut keys = Vec::with_capacity(sz / 8);
            expand_raw_reader_u64(sf, &slabel, k, true, |km| keys.push(km))?;
            radix_sort_u64(&mut keys, k);
            pw.write_runs_u64(&keys, min_count);
        } else {
            let mut keys = Vec::with_capacity(sz / 16);
            expand_raw_reader_u128(sf, &slabel, k, true, |km| keys.push(km))?;
            radix_sort_u128(&mut keys, k);
            pw.write_runs_u128(&keys, min_count);
        }
        let _ = fs::remove_file(sp);
    }

    Ok(pw.finish())
}

/// Lock-free positioned varint stream reader using `pread` (`FileExt::read_at` on Unix)
/// with fast direct-slice LEB128 decoding.
struct PositionedVarReader<'a> {
    #[cfg(unix)]
    file: &'a File,
    #[cfg(not(unix))]
    reader: BufReader<File>,
    #[cfg(unix)]
    file_pos: u64,
    #[cfg(unix)]
    buf: [u8; PREAD_BUF_BYTES],
    #[cfg(unix)]
    buf_pos: usize,
    #[cfg(unix)]
    buf_len: usize,
    remaining: u64,
    prev_kmer: u128,
    has_prev: bool,
    #[cfg(not(unix))]
    _phantom: std::marker::PhantomData<&'a File>,
}

impl<'a> PositionedVarReader<'a> {
    #[cfg(unix)]
    fn new(file: &'a File, _path: &Path, offset: u64, count: u64) -> io::Result<Self> {
        Ok(Self {
            file,
            file_pos: offset,
            buf: [0u8; PREAD_BUF_BYTES],
            buf_pos: 0,
            buf_len: 0,
            remaining: count,
            prev_kmer: 0,
            has_prev: false,
        })
    }

    #[cfg(not(unix))]
    fn new(_file: &'a File, path: &Path, offset: u64, count: u64) -> io::Result<Self> {
        use std::io::{Seek, SeekFrom};
        let mut f = File::open(path)?;
        f.seek(SeekFrom::Start(offset))?;
        Ok(Self {
            reader: BufReader::with_capacity(PREAD_BUF_BYTES, f),
            remaining: count,
            prev_kmer: 0,
            has_prev: false,
            _phantom: std::marker::PhantomData,
        })
    }

    #[cfg(unix)]
    #[inline(never)]
    fn refill(&mut self) -> io::Result<()> {
        let unread = self.buf_len - self.buf_pos;
        if unread > 0 && self.buf_pos > 0 {
            self.buf.copy_within(self.buf_pos..self.buf_len, 0);
        }
        self.buf_pos = 0;
        self.buf_len = unread;
        while self.buf_len < self.buf.len() {
            let n = self.file.read_at(&mut self.buf[self.buf_len..], self.file_pos)?;
            if n == 0 {
                break;
            }
            self.file_pos += n as u64;
            self.buf_len += n;
            if self.buf_len >= 64 {
                break;
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    #[inline(always)]
    fn next_u64(&mut self) -> io::Result<Option<(u64, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        if self.buf_len - self.buf_pos < 16 {
            self.refill()?;
        }
        let mut idx = self.buf_pos;
        let b0 = self.buf[idx];
        idx += 1;
        let delta = if b0 < 0x80 {
            b0 as u64
        } else {
            let mut res = (b0 & 0x7F) as u64;
            let mut shift = 7u32;
            loop {
                let b = self.buf[idx];
                idx += 1;
                res |= ((b & 0x7F) as u64) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let c0 = self.buf[idx];
        idx += 1;
        let cnt = if c0 < 0x80 {
            c0 as u32
        } else {
            let mut res = (c0 & 0x7F) as u32;
            let mut shift = 7u32;
            loop {
                let b = self.buf[idx];
                idx += 1;
                res |= ((b & 0x7F) as u32) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        self.buf_pos = idx;
        let km = if self.has_prev {
            (self.prev_kmer as u64) + delta
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = km as u128;
        self.remaining -= 1;
        Ok(Some((km, cnt)))
    }

    #[cfg(unix)]
    #[inline(always)]
    fn next_u128(&mut self) -> io::Result<Option<(u128, u32)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        if self.buf_len - self.buf_pos < 24 {
            self.refill()?;
        }
        let mut idx = self.buf_pos;
        let b0 = self.buf[idx];
        idx += 1;
        let delta = if b0 < 0x80 {
            b0 as u128
        } else {
            let mut res = (b0 & 0x7F) as u128;
            let mut shift = 7u32;
            loop {
                let b = self.buf[idx];
                idx += 1;
                res |= ((b & 0x7F) as u128) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        let c0 = self.buf[idx];
        idx += 1;
        let cnt = if c0 < 0x80 {
            c0 as u32
        } else {
            let mut res = (c0 & 0x7F) as u32;
            let mut shift = 7u32;
            loop {
                let b = self.buf[idx];
                idx += 1;
                res |= ((b & 0x7F) as u32) << shift;
                if b < 0x80 {
                    break;
                }
                shift += 7;
            }
            res
        };
        self.buf_pos = idx;
        let km = if self.has_prev {
            self.prev_kmer + delta
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = km;
        self.remaining -= 1;
        Ok(Some((km, cnt)))
    }

    #[cfg(not(unix))]
    fn next_u64(&mut self) -> io::Result<Option<(u64, u32)>> {
        self.next_u128().map(|opt| opt.map(|(k, c)| (k as u64, c)))
    }

    #[cfg(not(unix))]
    fn next_u128(&mut self) -> io::Result<Option<(u128, u32)>> {
        use crate::skd::{read_varint_u128, read_varint_u32};
        if self.remaining == 0 {
            return Ok(None);
        }
        let Some(delta) = read_varint_u128(&mut self.reader)? else {
            return Ok(None);
        };
        let cnt = read_varint_u32(&mut self.reader)?;
        let km = if self.has_prev {
            self.prev_kmer + delta
        } else {
            self.has_prev = true;
            delta
        };
        self.prev_kmer = km;
        self.remaining -= 1;
        Ok(Some((km, cnt)))
    }
}

/// Cache-resident tournament Loser Tree for fast k-way merge (`u64` keys, sentinel = `u64::MAX`).
/// Canonical k-mers for `k <= 32` can never equal `u64::MAX` (since revcomp(TTT..T) = AAA..A = 0).
struct LoserTreeU64 {
    n: usize,
    tree: Vec<usize>,
    keys: Vec<u64>,
    cnts: Vec<u32>,
}

impl LoserTreeU64 {
    fn new(init_keys: Vec<u64>, init_cnts: Vec<u32>) -> Self {
        let m = init_keys.len();
        let n = m.next_power_of_two().max(1);
        let mut keys = vec![u64::MAX; n];
        let mut cnts = vec![0u32; n];
        keys[..m].copy_from_slice(&init_keys[..m]);
        cnts[..m].copy_from_slice(&init_cnts[..m]);

        let mut tree = vec![0usize; n];
        if n > 1 {
            let mut winners = vec![0usize; 2 * n];
            for i in 0..n {
                winners[n + i] = i;
            }
            for p in (1..n).rev() {
                let l = winners[2 * p];
                let r = winners[2 * p + 1];
                if keys[l] <= keys[r] {
                    winners[p] = l;
                    tree[p] = r;
                } else {
                    winners[p] = r;
                    tree[p] = l;
                }
            }
            tree[0] = winners[1];
        }
        Self { n, tree, keys, cnts }
    }

    #[inline(always)]
    fn adjust(&mut self, mut winner: usize) {
        let mut p = (self.n + winner) >> 1;
        while p > 0 {
            let challenger = self.tree[p];
            if self.keys[winner] > self.keys[challenger] {
                self.tree[p] = winner;
                winner = challenger;
            }
            p >>= 1;
        }
        self.tree[0] = winner;
    }

    #[inline(always)]
    fn winner(&self) -> (usize, u64, u32) {
        let idx = self.tree[0];
        (idx, self.keys[idx], self.cnts[idx])
    }

    #[inline(always)]
    fn replace_winner(&mut self, idx: usize, new_key: u64, new_cnt: u32) {
        self.keys[idx] = new_key;
        self.cnts[idx] = new_cnt;
        self.adjust(idx);
    }
}

/// Cache-resident tournament Loser Tree for `u128` keys (`k = 33..=63`, sentinel = `u128::MAX`).
struct LoserTreeU128 {
    n: usize,
    tree: Vec<usize>,
    keys: Vec<u128>,
    cnts: Vec<u32>,
}

impl LoserTreeU128 {
    fn new(init_keys: Vec<u128>, init_cnts: Vec<u32>) -> Self {
        let m = init_keys.len();
        let n = m.next_power_of_two().max(1);
        let mut keys = vec![u128::MAX; n];
        let mut cnts = vec![0u32; n];
        keys[..m].copy_from_slice(&init_keys[..m]);
        cnts[..m].copy_from_slice(&init_cnts[..m]);

        let mut tree = vec![0usize; n];
        if n > 1 {
            let mut winners = vec![0usize; 2 * n];
            for i in 0..n {
                winners[n + i] = i;
            }
            for p in (1..n).rev() {
                let l = winners[2 * p];
                let r = winners[2 * p + 1];
                if keys[l] <= keys[r] {
                    winners[p] = l;
                    tree[p] = r;
                } else {
                    winners[p] = r;
                    tree[p] = l;
                }
            }
            tree[0] = winners[1];
        }
        Self { n, tree, keys, cnts }
    }

    #[inline(always)]
    fn adjust(&mut self, mut winner: usize) {
        let mut p = (self.n + winner) >> 1;
        while p > 0 {
            let challenger = self.tree[p];
            if self.keys[winner] > self.keys[challenger] {
                self.tree[p] = winner;
                winner = challenger;
            }
            p >>= 1;
        }
        self.tree[0] = winner;
    }

    #[inline(always)]
    fn winner(&self) -> (usize, u128, u32) {
        let idx = self.tree[0];
        (idx, self.keys[idx], self.cnts[idx])
    }

    #[inline(always)]
    fn replace_winner(&mut self, idx: usize, new_key: u128, new_cnt: u32) {
        self.keys[idx] = new_key;
        self.cnts[idx] = new_cnt;
        self.adjust(idx);
    }
}

struct PartMergeOut {
    part_path: PathBuf,
    first_record: Option<(u128, u32)>,
    last_kmer: u128,
    num_kmers: u64,
    total_count: u64,
}

#[allow(clippy::too_many_arguments)]
fn merge_one_part(
    part_idx: usize,
    metas: &[SortedBinMeta],
    files: &[File],
    sorted_paths: &[PathBuf],
    work_dir: &Path,
    use_u64: bool,
    hist: &mut [u64],
    overflow: &mut u64,
) -> io::Result<PartMergeOut> {
    let part_path = work_dir.join(format!("skd_part_{:02}.bin", part_idx));
    let mut readers: Vec<PositionedVarReader<'_>> = Vec::new();
    for m in metas {
        let cnt = m.counts[part_idx];
        if cnt > 0 {
            readers.push(PositionedVarReader::new(
                &files[m.group_idx],
                &sorted_paths[m.group_idx],
                m.offsets[part_idx],
                cnt,
            )?);
        }
    }

    if readers.is_empty() {
        return Ok(PartMergeOut {
            part_path,
            first_record: None,
            last_kmer: 0,
            num_kmers: 0,
            total_count: 0,
        });
    }

    let mut w = BufWriter::with_capacity(256 * 1024, File::create(&part_path)?);
    let mut first_record: Option<(u128, u32)> = None;
    let mut last_kmer = 0u128;
    let mut num_kmers = 0u64;
    let mut total_count = 0u64;
    let mut enc_buf = [0u8; 24];

    let mut emit_merged = |km: u128, cnt: u32| -> io::Result<()> {
        if first_record.is_none() {
            first_record = Some((km, cnt));
        } else {
            debug_assert!(km > last_kmer);
            let n = encode_delta_count_u128(km - last_kmer, cnt, &mut enc_buf);
            w.write_all(&enc_buf[..n])?;
        }
        last_kmer = km;
        num_kmers += 1;
        total_count += cnt as u64;
        if (cnt as usize) < hist.len() {
            hist[cnt as usize] += 1;
        } else {
            *overflow += 1;
        }
        Ok(())
    };

    if use_u64 {
        let mut init_k = Vec::with_capacity(readers.len());
        let mut init_c = Vec::with_capacity(readers.len());
        for r in &mut readers {
            match r.next_u64()? {
                Some((km, cnt)) => {
                    init_k.push(km);
                    init_c.push(cnt);
                }
                None => {
                    init_k.push(u64::MAX);
                    init_c.push(0);
                }
            }
        }
        let mut lt = LoserTreeU64::new(init_k, init_c);
        loop {
            let (idx, km, mut cnt) = lt.winner();
            if km == u64::MAX {
                break;
            }
            match readers[idx].next_u64()? {
                Some((nk, nc)) => lt.replace_winner(idx, nk, nc),
                None => lt.replace_winner(idx, u64::MAX, 0),
            }
            // Safety guard in case duplicate keys ever exist across bins
            loop {
                let (tidx, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                cnt = cnt.saturating_add(tcnt);
                match readers[tidx].next_u64()? {
                    Some((nk, nc)) => lt.replace_winner(tidx, nk, nc),
                    None => lt.replace_winner(tidx, u64::MAX, 0),
                }
            }
            emit_merged(km as u128, cnt)?;
        }
    } else {
        let mut init_k = Vec::with_capacity(readers.len());
        let mut init_c = Vec::with_capacity(readers.len());
        for r in &mut readers {
            match r.next_u128()? {
                Some((km, cnt)) => {
                    init_k.push(km);
                    init_c.push(cnt);
                }
                None => {
                    init_k.push(u128::MAX);
                    init_c.push(0);
                }
            }
        }
        let mut lt = LoserTreeU128::new(init_k, init_c);
        loop {
            let (idx, km, mut cnt) = lt.winner();
            if km == u128::MAX {
                break;
            }
            match readers[idx].next_u128()? {
                Some((nk, nc)) => lt.replace_winner(idx, nk, nc),
                None => lt.replace_winner(idx, u128::MAX, 0),
            }
            loop {
                let (tidx, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                cnt = cnt.saturating_add(tcnt);
                match readers[tidx].next_u128()? {
                    Some((nk, nc)) => lt.replace_winner(tidx, nk, nc),
                    None => lt.replace_winner(tidx, u128::MAX, 0),
                }
            }
            emit_merged(km, cnt)?;
        }
    }

    w.flush()?;
    Ok(PartMergeOut {
        part_path,
        first_record,
        last_kmer,
        num_kmers,
        total_count,
    })
}

fn compute_median_from_hist(hist: &[u64], overflow: u64, total: u64) -> u32 {
    if total == 0 {
        return 0;
    }
    let target = total.div_ceil(2);
    let mut acc = 0u64;
    for (val, &cnt) in hist.iter().enumerate() {
        acc += cnt;
        if acc >= target {
            return val as u32;
        }
    }
    if overflow > 0 {
        return (hist.len() - 1) as u32;
    }
    0
}

#[allow(clippy::too_many_arguments)]
fn merge_sorted_bins_parallel_to_skd(
    metas: &[SortedBinMeta],
    sorted_paths: &[PathBuf],
    work_dir: &Path,
    out_path: &Path,
    k: usize,
    min_count: u32,
    trigger: &str,
    use_u64: bool,
    num_parts: usize,
    part_shift: usize,
    part_mask: usize,
    threads: usize,
) -> io::Result<SkdHeader> {
    if metas.is_empty() {
        for p in sorted_paths {
            let _ = fs::remove_file(p);
        }
        let writer = SkdWriter::create(out_path, k, min_count, trigger)?;
        return writer.finish();
    }

    // Open all 32 sorted container files ONCE (<= 32 FDs total; lock-free concurrent `pread`!)
    let mut files = Vec::with_capacity(sorted_paths.len());
    for p in sorted_paths {
        files.push(File::open(p)?);
    }

    // Order non-empty parts largest-first for dynamic work-stealing load balance
    let mut active_parts: Vec<(usize, u64)> = (0..num_parts)
        .filter_map(|p| {
            let total_p: u64 = metas.iter().map(|m| m.counts[p]).sum();
            if total_p > 0 { Some((p, total_p)) } else { None }
        })
        .collect();
    active_parts.sort_unstable_by_key(|a| Reverse(a.1));

    let part_outs: Mutex<Vec<Option<PartMergeOut>>> =
        Mutex::new((0..num_parts).map(|_| None).collect());
    let global_hist: Mutex<(Vec<u64>, u64)> = Mutex::new((vec![0u64; 65_536], 0u64));
    let next_p = AtomicUsize::new(0);
    let first_err: Mutex<Option<io::Error>> = Mutex::new(None);

    let n_threads = threads.max(1).min(active_parts.len().max(1));
    std::thread::scope(|s| {
        for _ in 0..n_threads {
            let next_ref = &next_p;
            let parts_ref = &active_parts;
            let outs_ref = &part_outs;
            let hist_ref = &global_hist;
            let err_ref = &first_err;
            let files_ref = &files;
            s.spawn(move || {
                let mut local_hist = vec![0u64; 65_536];
                let mut local_overflow = 0u64;
                loop {
                    if err_ref.lock().unwrap().is_some() {
                        return;
                    }
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= parts_ref.len() {
                        break;
                    }
                    let p = parts_ref[idx].0;
                    match merge_one_part(
                        p,
                        metas,
                        files_ref,
                        sorted_paths,
                        work_dir,
                        use_u64,
                        &mut local_hist,
                        &mut local_overflow,
                    ) {
                        Ok(out) => {
                            let mut g = outs_ref.lock().unwrap();
                            g[p] = Some(out);
                        }
                        Err(e) => {
                            let mut g = err_ref.lock().unwrap();
                            if g.is_none() {
                                *g = Some(e);
                            }
                            return;
                        }
                    }
                }
                let mut gh = hist_ref.lock().unwrap();
                for (dst, &src) in gh.0.iter_mut().zip(local_hist.iter()) {
                    *dst += src;
                }
                gh.1 += local_overflow;
            });
        }
    });

    // Drop and delete sorted container files before final concatenation
    drop(files);
    for p in sorted_paths {
        let _ = fs::remove_file(p);
    }

    if let Some(err) = first_err.into_inner().unwrap() {
        return Err(err);
    }

    let outs = part_outs.into_inner().unwrap();
    let (hist, overflow) = global_hist.into_inner().unwrap();

    let mut total_num_kmers = 0u64;
    let mut total_count = 0u64;
    for o in outs.iter().flatten() {
        total_num_kmers += o.num_kmers;
        total_count += o.total_count;
    }

    let mut header = SkdHeader {
        k: k as u8,
        key_bytes: if k <= 32 { 8 } else { 16 },
        flags: 0,
        min_count,
        num_kmers: total_num_kmers,
        total_count,
        median_count: compute_median_from_hist(&hist, overflow, total_num_kmers),
        trigger: trigger.to_string(),
        index_offset: 0,
    };

    let out_file = File::create(out_path)?;
    let mut out_w = BufWriter::with_capacity(1024 * 1024, out_file);
    let hdr_bytes = header.to_bytes();
    debug_assert_eq!(hdr_bytes.len(), SKD_HEADER_LEN);
    out_w.write_all(&hdr_bytes)?;

    let mut cur_offset = SKD_HEADER_LEN as u64;
    let mut part_entries: Vec<SkdPartEntry> = Vec::with_capacity(num_parts);
    let mut prev_global_last: Option<u128> = None;
    let mut copy_buf = vec![0u8; 1024 * 1024];
    let mut enc_buf = [0u8; 24];

    for opt_o in outs {
        match opt_o {
            Some(o) => {
                if let Some((first_km, first_cnt)) = o.first_record {
                    let entry_offset = cur_offset;
                    let entry_prev = prev_global_last.unwrap_or(SKD_NO_PREV_KMER);
                    let delta = match prev_global_last {
                        Some(prev) => {
                            debug_assert!(
                                first_km > prev,
                                "Merged partitions must be strictly ascending"
                            );
                            first_km - prev
                        }
                        None => first_km,
                    };
                    let n = encode_delta_count_u128(delta, first_cnt, &mut enc_buf);
                    out_w.write_all(&enc_buf[..n])?;
                    cur_offset += n as u64;

                    // Stream-copy records 1.. directly (already delta-encoded!)
                    let mut pf = File::open(&o.part_path)?;
                    loop {
                        let r = pf.read(&mut copy_buf)?;
                        if r == 0 {
                            break;
                        }
                        out_w.write_all(&copy_buf[..r])?;
                        cur_offset += r as u64;
                    }
                    drop(pf);
                    prev_global_last = Some(o.last_kmer);
                    part_entries.push(SkdPartEntry {
                        byte_offset: entry_offset,
                        count: o.num_kmers,
                        prev_kmer: entry_prev,
                    });
                } else {
                    part_entries.push(SkdPartEntry {
                        byte_offset: cur_offset,
                        count: 0,
                        prev_kmer: prev_global_last.unwrap_or(SKD_NO_PREV_KMER),
                    });
                }
                let _ = fs::remove_file(&o.part_path);
            }
            None => {
                part_entries.push(SkdPartEntry {
                    byte_offset: cur_offset,
                    count: 0,
                    prev_kmer: prev_global_last.unwrap_or(SKD_NO_PREV_KMER),
                });
            }
        }
    }

    // Append compact 64-partition directory (~2 KB) and patch header flags + index_offset
    let index_offset = cur_offset;
    let part_index = SkdPartIndex {
        num_parts: num_parts as u16,
        part_shift: part_shift as u16,
        part_mask: part_mask as u32,
        entries: part_entries,
    };
    part_index.write_to(&mut out_w)?;
    out_w.flush()?;

    header.flags |= SKD_FLAG_PARTITIONS;
    header.index_offset = index_offset;
    let mut raw_file = out_w.into_inner().map_err(|e| e.into_error())?;
    raw_file.seek(SeekFrom::Start(0))?;
    raw_file.write_all(&header.to_bytes())?;
    raw_file.flush()?;
    Ok(header)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::encode_canonical_u128;
    use crate::skd::SkdReader;
    use rustc_hash::FxHashMap;

    #[test]
    fn test_sig8_lut_canonical_invariance() {
        let lut = sig8_lut();
        for x in 0..65_536u64 {
            let rc = revcomp_u64(x, 8);
            assert_eq!(
                lut[x as usize], lut[rc as usize],
                "SIG8_LUT must be strand-invariant for 8-mer {}",
                x
            );
        }
    }

    #[test]
    fn test_radix_sort_u64_and_u128() {
        for &k in &[9usize, 21, 31, 32] {
            let mask = kmer_mask_u64(k);
            let mut v64: Vec<u64> = (0..12_000u64)
                .map(|i| mix_sig(i % 4000) & mask)
                .collect();
            let mut expected64 = v64.clone();
            expected64.sort_unstable();
            radix_sort_u64(&mut v64, k);
            assert_eq!(v64, expected64);
        }

        for &k in &[33usize, 45, 63] {
            let mask = kmer_mask_u128(k);
            let mut v128: Vec<u128> = (0..8_000u64)
                .map(|i| {
                    let lo = mix_sig(i % 3000) as u128;
                    let hi = mix_sig((i % 3000) + 9999) as u128;
                    ((hi << 64) | lo) & mask
                })
                .collect();
            let mut expected128 = v128.clone();
            expected128.sort_unstable();
            radix_sort_u128(&mut v128, k);
            assert_eq!(v128, expected128);
        }
    }

    #[test]
    fn test_loser_tree_u64_exactness() {
        let streams: Vec<Vec<(u64, u32)>> = vec![
            vec![(1, 2), (10, 5), (30, 1)],
            vec![(2, 3), (10, 4), (25, 7), (40, 9)],
            vec![],
            vec![(5, 1), (15, 2)],
            vec![(0, 8), (100, 3)],
        ];
        let mut expected: Vec<(u64, u32)> = streams.iter().flatten().copied().collect();
        expected.sort_unstable_by_key(|&(k, _)| k);

        let mut pos = vec![0usize; streams.len()];
        let mut init_k = Vec::new();
        let mut init_c = Vec::new();
        for (i, st) in streams.iter().enumerate() {
            if let Some(&(k, c)) = st.first() {
                init_k.push(k);
                init_c.push(c);
                pos[i] = 1;
            } else {
                init_k.push(u64::MAX);
                init_c.push(0);
            }
        }
        let mut lt = LoserTreeU64::new(init_k, init_c);
        let mut got = Vec::new();
        loop {
            let (idx, km, cnt) = lt.winner();
            if km == u64::MAX {
                break;
            }
            got.push((km, cnt));
            if pos[idx] < streams[idx].len() {
                let (nk, nc) = streams[idx][pos[idx]];
                pos[idx] += 1;
                lt.replace_winner(idx, nk, nc);
            } else {
                lt.replace_winner(idx, u64::MAX, 0);
            }
        }
        assert_eq!(got.len(), expected.len());
        for (g, e) in got.iter().zip(expected.iter()) {
            assert_eq!(g.0, e.0);
        }
    }

    #[test]
    fn test_count_exactness_vs_naive_hashmap() {
        let dir = std::env::temp_dir().join(format!("sexmer_count_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let fq = dir.join("reads.fq");
        let seqs = [
            "AGAAAAAAAAAAATCCCTTATGGGGGGGGGGCCCCCCCCCC",
            "GGGGGGGGGGCCCCCCCCCCATAAGGGATTTTTTTTTTTCT",
            "agaaaaaaaaaaatcccttatNNNNNccccccccccaaaaa",
            "AGAAAAAAAAAAATCCCTTATTTTTTAAAAAGGGGGCCCCC",
            "AGAAAAAAAAAAATCCCTTATGGGGGGGGGGCCCCCCCCCC",
        ];
        {
            let mut f = File::create(&fq).unwrap();
            for (i, s) in seqs.iter().enumerate() {
                writeln!(f, "@r{}\n{}\n+\n{}", i, s, "I".repeat(s.len())).unwrap();
            }
        }

        let mut expected: FxHashMap<u128, u32> = FxHashMap::default();
        for s in &seqs {
            let b = s.as_bytes();
            for w in b.windows(21) {
                if let Some(c) = encode_canonical_u128(w) {
                    *expected.entry(c).or_insert(0) += 1;
                }
            }
        }
        let mut exp_vec: Vec<(u128, u32)> = expected.into_iter().filter(|&(_, c)| c >= 2).collect();
        exp_vec.sort_unstable_by_key(|&(k, _)| k);

        let logger = Logger::new_stderr_only();
        let cfg1 = CountConfig {
            reads: vec![fq.clone()],
            prefix: "t1".into(),
            outdir: dir.clone(),
            tmpdir: dir.clone(),
            k: 21,
            min_count: 2,
            trigger: None,
            mem_bytes: 256 * 1024 * 1024,
            threads: 1,
        };
        let res1 = run_count(&cfg1, &logger).unwrap();

        let mut cfg4 = cfg1.clone();
        cfg4.prefix = "t4".into();
        cfg4.threads = 4;
        let res4 = run_count(&cfg4, &logger).unwrap();

        let mut r1 = SkdReader::open_checked(&res1.output_path, Some(21)).unwrap();
        let mut got1 = Vec::new();
        while let Some(rec) = r1.next_record().unwrap() {
            got1.push(rec);
        }
        assert_eq!(got1, exp_vec);
        assert_eq!(
            fs::read(&res1.output_path).unwrap(),
            fs::read(&res4.output_path).unwrap()
        );

        let mut cfg_trig = cfg1.clone();
        cfg_trig.prefix = "trig".into();
        cfg_trig.trigger = Some("AG".into());
        let res_trig = run_count(&cfg_trig, &logger).unwrap();
        let tf = TriggerFilter::new("AG", 21).unwrap();
        let exp_trig: Vec<(u128, u32)> = exp_vec
            .into_iter()
            .filter(|&(km, _)| tf.matches_u128(km))
            .collect();
        let mut rt = SkdReader::open_checked(&res_trig.output_path, Some(21)).unwrap();
        let mut got_t = Vec::new();
        while let Some(rec) = rt.next_record().unwrap() {
            got_t.push(rec);
        }
        assert_eq!(got_t, exp_trig);

        let _ = fs::remove_dir_all(&dir);
    }
}
