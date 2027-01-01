//! Single-pass streaming & parallel-partitioned k-way merge sex-specific & sex-biased k-mer scanner (`SEXmer scan`).
//!
//! Zero temporary disk files, O(samples) RAM (<256 MB even on 10+ Gb genomes),
//! 100% deterministic across `-t 1` and `-t N` (order-independent bottom-k neutral sampling),
//! reading `.skd` files with parallel 64-partition lock-free `pread` Loser Trees.

use crate::kmer::decode_kmer_into;
use crate::log::{fmt_commas, Logger};
use crate::skd::{
    detect_k_from_skd, read_skd_header, read_skd_part_index, LoserTreeU128, LoserTreeU64,
    SkdPartIndex, SkdPartReader, SkdReader,
};
use rustc_hash::FxHashSet;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormMode {
    /// Normalize pooled counts by sample count (N_male vs N_female; exact v1.0.0 parity).
    Sample,
    /// Normalize pooled counts by each pool's total mean sequencing depth.
    Depth,
    /// Normalize each individual sample by its own sequencing depth, then average across samples.
    Both,
}

impl NormMode {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "sample" => Ok(NormMode::Sample),
            "depth" => Ok(NormMode::Depth),
            "both" => Ok(NormMode::Both),
            _ => Err(format!(
                "Invalid --norm mode '{}': expected one of sample, depth, both",
                s
            )),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            NormMode::Sample => "sample",
            NormMode::Depth => "depth",
            NormMode::Both => "both",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum KmerCategory {
    Msk = 0,
    Fsk = 1,
    Mbk = 2,
    Fbk = 3,
    Neutral = 4,
}

impl KmerCategory {
    pub fn as_str(&self) -> &'static str {
        match self {
            KmerCategory::Msk => "MSK",
            KmerCategory::Fsk => "FSK",
            KmerCategory::Mbk => "MBK",
            KmerCategory::Fbk => "FBK",
            KmerCategory::Neutral => "neutral",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ScanConfig {
    pub male_files: Vec<PathBuf>,
    pub female_files: Vec<PathBuf>,
    pub prefix: String,
    pub outdir: PathBuf,
    pub min_count: u64,
    pub max_count: u64,
    pub fold_threshold: f64,
    pub min_prop: f64,
    pub max_cross: f64,
    pub norm: NormMode,
    pub neutral_max: usize,
    pub seed: u64,
    pub threads: usize,
}

/// Compact in-memory data passed directly to `sexmer-plot` (avoids re-reading TSV!).
#[derive(Clone, Debug, Default)]
pub struct ScanPlotData {
    pub male_counts: Vec<u32>,
    pub female_counts: Vec<u32>,
    pub categories: Vec<KmerCategory>,
}

#[derive(Clone, Debug)]
pub struct ScanResult {
    pub tsv_path: PathBuf,
    pub msk_fa_path: PathBuf,
    pub fsk_fa_path: PathBuf,
    pub msk_count: u64,
    pub fsk_count: u64,
    pub mbk_count: u64,
    pub fbk_count: u64,
    pub neutral_kept: u64,
    pub neutral_total: u64,
    pub plot_data: ScanPlotData,
}

/// Exact order-independent bottom-k min-hash priority for deterministic uniform neutral sampling.
/// Produces identical uniform random subsets regardless of thread count or partition order.
#[inline(always)]
fn neutral_priority(km: u128, seed: u64) -> u64 {
    let mut x = (km as u64)
        ^ ((km >> 64) as u64).rotate_left(27)
        ^ seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Bounded max-heap keeping the `cap` smallest `(priority, km)` neutral k-mers.
struct NeutralTopK {
    cap: usize,
    heap: BinaryHeap<(u64, u128, u32, u32)>,
    cutoff: u64,
}

impl NeutralTopK {
    fn new(cap: usize) -> Self {
        Self {
            cap,
            heap: BinaryHeap::with_capacity(cap.min(200_000) + 1),
            cutoff: u64::MAX,
        }
    }

    #[inline(always)]
    fn push(&mut self, km: u128, mc32: u32, fc32: u32, seed: u64) {
        let prio = neutral_priority(km, seed);
        if self.heap.len() < self.cap {
            self.heap.push((prio, km, mc32, fc32));
            if self.heap.len() == self.cap {
                self.cutoff = self.heap.peek().unwrap().0;
            }
        } else if prio <= self.cutoff {
            let &(top_p, top_km, _, _) = self.heap.peek().unwrap();
            if prio < top_p || (prio == top_p && km < top_km) {
                self.heap.pop();
                self.heap.push((prio, km, mc32, fc32));
                self.cutoff = self.heap.peek().unwrap().0;
            }
        }
    }

    fn merge_from(&mut self, other: NeutralTopK) {
        for (prio, km, mc32, fc32) in other.heap {
            if self.heap.len() < self.cap {
                self.heap.push((prio, km, mc32, fc32));
                if self.heap.len() == self.cap {
                    self.cutoff = self.heap.peek().unwrap().0;
                }
            } else if prio <= self.cutoff {
                let &(top_p, top_km, _, _) = self.heap.peek().unwrap();
                if prio < top_p || (prio == top_p && km < top_km) {
                    self.heap.pop();
                    self.heap.push((prio, km, mc32, fc32));
                    self.cutoff = self.heap.peek().unwrap().0;
                }
            }
        }
    }

    fn into_sorted_vec(self) -> Vec<(u128, u32, u32)> {
        let mut v: Vec<(u128, u32, u32)> = self
            .heap
            .into_iter()
            .map(|(_, km, mc, fc)| (km, mc, fc))
            .collect();
        v.sort_unstable_by_key(|&(km, _, _)| km);
        v
    }
}

/// Shared classification parameters precomputed once before the merge loop.
struct ClassifyParams {
    nm: usize,
    nm_f: f64,
    nf_f: f64,
    min_count: u64,
    max_count: u64,
    fold_threshold: f64,
    min_male_present: usize,
    min_female_present: usize,
    max_male_cross: usize,
    max_female_cross: usize,
    norm: NormMode,
    pool_depth_m: f64,
    pool_depth_f: f64,
    sample_inv_depth: Vec<f64>,
}

impl ClassifyParams {
    #[inline(always)]
    fn classify(
        &self,
        mc: u64,
        fc: u64,
        m_pres: usize,
        f_pres: usize,
        norm_m_both: f64,
        norm_f_both: f64,
    ) -> Option<KmerCategory> {
        if (mc < self.min_count && fc < self.min_count)
            || mc > self.max_count
            || fc > self.max_count
        {
            return None;
        }

        let (is_mbk_fold, is_fbk_fold) = match self.norm {
            NormMode::Sample => (
                (mc as f64) * self.nf_f >= self.fold_threshold * (fc as f64) * self.nm_f,
                (fc as f64) * self.nm_f >= self.fold_threshold * (mc as f64) * self.nf_f,
            ),
            NormMode::Depth => (
                (mc as f64) * self.pool_depth_f
                    >= self.fold_threshold * (fc as f64) * self.pool_depth_m,
                (fc as f64) * self.pool_depth_m
                    >= self.fold_threshold * (mc as f64) * self.pool_depth_f,
            ),
            NormMode::Both => {
                let nm_val = norm_m_both / self.nm_f;
                let nf_val = norm_f_both / self.nf_f;
                (
                    nm_val >= self.fold_threshold * nf_val,
                    nf_val >= self.fold_threshold * nm_val,
                )
            }
        };

        if m_pres >= self.min_male_present
            && f_pres <= self.max_female_cross
            && mc >= self.min_count
        {
            Some(KmerCategory::Msk)
        } else if f_pres >= self.min_female_present
            && m_pres <= self.max_male_cross
            && fc >= self.min_count
        {
            Some(KmerCategory::Fsk)
        } else if m_pres >= self.min_male_present && fc > 0 && is_mbk_fold {
            Some(KmerCategory::Mbk)
        } else if f_pres >= self.min_female_present && mc > 0 && is_fbk_fold {
            Some(KmerCategory::Fbk)
        } else if mc > 0 && fc > 0 && !is_mbk_fold && !is_fbk_fold {
            Some(KmerCategory::Neutral)
        } else {
            None
        }
    }
}

/// Check if every input `.skd` file has a compatible multi-partition directory.
pub(crate) fn load_compatible_part_indexes(
    paths: &[&PathBuf],
    expected_k: usize,
) -> Result<Option<(usize, Vec<SkdPartIndex>)>, String> {
    let mut indexes = Vec::with_capacity(paths.len());
    let mut sig: Option<(u16, u16, u32)> = None;
    for p in paths {
        let Some((hdr, idx)) = read_skd_part_index(p).map_err(|e| e.to_string())? else {
            return Ok(None);
        };
        if hdr.k as usize != expected_k {
            return Err(format!(
                "K-mer size mismatch in '{}': file has k={}, expected k={}",
                p.display(),
                hdr.k,
                expected_k
            ));
        }
        if idx.num_parts <= 1 {
            return Ok(None);
        }
        let cur = (idx.num_parts, idx.part_shift, idx.part_mask);
        match sig {
            None => sig = Some(cur),
            Some(s) if s != cur => return Ok(None),
            _ => {}
        }
        indexes.push(idx);
    }
    Ok(sig.map(|(n, _, _)| (n as usize, indexes)))
}

/// Compute exact mean depth per sample in O(1) directly from the `.skd` header.
fn sample_mean_depth(path: &Path) -> Result<f64, String> {
    let h = read_skd_header(path).map_err(|e| e.to_string())?;
    if h.num_kmers > 0 && h.total_count > 0 {
        Ok((h.total_count as f64 / h.num_kmers as f64).max(1.0))
    } else {
        Ok(1.0)
    }
}

struct PartScanOut {
    sex_rows: Vec<(u128, u32, u32, KmerCategory)>,
    scanned_unique: u64,
    neutral_total: u64,
}

/// Merge a single disjoint prefix partition across all samples using lock-free `pread` + Loser Tree.
#[allow(clippy::too_many_arguments)]
fn scan_one_partition(
    part_idx: usize,
    files: &[File],
    paths: &[&PathBuf],
    indexes: &[SkdPartIndex],
    params: &ClassifyParams,
    use_u64: bool,
    seed: u64,
    neutral_topk: &mut NeutralTopK,
) -> Result<PartScanOut, String> {
    let total_files = files.len();
    let buf_cap = (2 * 1024 * 1024 / total_files.max(1)).clamp(16 * 1024, 128 * 1024);

    let mut active_readers: Vec<(usize, SkdPartReader<'_>)> = Vec::with_capacity(total_files);
    for s in 0..total_files {
        let entry = indexes[s].entries[part_idx];
        if entry.count > 0 {
            let r = SkdPartReader::new(&files[s], paths[s], entry, buf_cap)
                .map_err(|e| format!("Failed opening partition of '{}': {}", paths[s].display(), e))?;
            active_readers.push((s, r));
        }
    }

    if active_readers.is_empty() {
        return Ok(PartScanOut {
            sex_rows: Vec::new(),
            scanned_unique: 0,
            neutral_total: 0,
        });
    }

    let mut sex_rows: Vec<(u128, u32, u32, KmerCategory)> = Vec::new();
    let mut scanned_unique = 0u64;
    let mut neutral_total = 0u64;
    let nm = params.nm;
    let is_both = params.norm == NormMode::Both;
    let inv_depth = &params.sample_inv_depth;

    if use_u64 {
        let mut init_k = Vec::with_capacity(active_readers.len());
        let mut init_c = Vec::with_capacity(active_readers.len());
        for (_, r) in &mut active_readers {
            match r
                .next_u64()
                .map_err(|e| format!("SKD partition read error: {}", e))?
            {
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
            let (slot, km, first_cnt) = lt.winner();
            if km == u64::MAX {
                break;
            }
            scanned_unique += 1;
            let mut mc = 0u64;
            let mut fc = 0u64;
            let mut m_pres = 0usize;
            let mut f_pres = 0usize;
            let mut norm_m_both = 0.0f64;
            let mut norm_f_both = 0.0f64;

            let sidx = active_readers[slot].0;
            if sidx < nm {
                mc += first_cnt as u64;
                m_pres += 1;
                if is_both {
                    norm_m_both += first_cnt as f64 * inv_depth[sidx];
                }
            } else {
                fc += first_cnt as u64;
                f_pres += 1;
                if is_both {
                    norm_f_both += first_cnt as f64 * inv_depth[sidx];
                }
            }
            match active_readers[slot]
                .1
                .next_u64()
                .map_err(|e| format!("SKD partition read error: {}", e))?
            {
                Some((nk, nc)) => lt.replace_winner(slot, nk, nc),
                None => lt.replace_winner(slot, u64::MAX, 0),
            }

            loop {
                let (tslot, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                let tsidx = active_readers[tslot].0;
                if tsidx < nm {
                    mc += tcnt as u64;
                    m_pres += 1;
                    if is_both {
                        norm_m_both += tcnt as f64 * inv_depth[tsidx];
                    }
                } else {
                    fc += tcnt as u64;
                    f_pres += 1;
                    if is_both {
                        norm_f_both += tcnt as f64 * inv_depth[tsidx];
                    }
                }
                match active_readers[tslot]
                    .1
                    .next_u64()
                    .map_err(|e| format!("SKD partition read error: {}", e))?
                {
                    Some((nk, nc)) => lt.replace_winner(tslot, nk, nc),
                    None => lt.replace_winner(tslot, u64::MAX, 0),
                }
            }

            if let Some(cat) = params.classify(mc, fc, m_pres, f_pres, norm_m_both, norm_f_both) {
                let mc32 = mc.min(u32::MAX as u64) as u32;
                let fc32 = fc.min(u32::MAX as u64) as u32;
                if cat == KmerCategory::Neutral {
                    neutral_total += 1;
                    neutral_topk.push(km as u128, mc32, fc32, seed);
                } else {
                    sex_rows.push((km as u128, mc32, fc32, cat));
                }
            }
        }
    } else {
        let mut init_k = Vec::with_capacity(active_readers.len());
        let mut init_c = Vec::with_capacity(active_readers.len());
        for (_, r) in &mut active_readers {
            match r
                .next_u128()
                .map_err(|e| format!("SKD partition read error: {}", e))?
            {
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
            let (slot, km, first_cnt) = lt.winner();
            if km == u128::MAX {
                break;
            }
            scanned_unique += 1;
            let mut mc = 0u64;
            let mut fc = 0u64;
            let mut m_pres = 0usize;
            let mut f_pres = 0usize;
            let mut norm_m_both = 0.0f64;
            let mut norm_f_both = 0.0f64;

            let sidx = active_readers[slot].0;
            if sidx < nm {
                mc += first_cnt as u64;
                m_pres += 1;
                if is_both {
                    norm_m_both += first_cnt as f64 * inv_depth[sidx];
                }
            } else {
                fc += first_cnt as u64;
                f_pres += 1;
                if is_both {
                    norm_f_both += first_cnt as f64 * inv_depth[sidx];
                }
            }
            match active_readers[slot]
                .1
                .next_u128()
                .map_err(|e| format!("SKD partition read error: {}", e))?
            {
                Some((nk, nc)) => lt.replace_winner(slot, nk, nc),
                None => lt.replace_winner(slot, u128::MAX, 0),
            }

            loop {
                let (tslot, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                let tsidx = active_readers[tslot].0;
                if tsidx < nm {
                    mc += tcnt as u64;
                    m_pres += 1;
                    if is_both {
                        norm_m_both += tcnt as f64 * inv_depth[tsidx];
                    }
                } else {
                    fc += tcnt as u64;
                    f_pres += 1;
                    if is_both {
                        norm_f_both += tcnt as f64 * inv_depth[tsidx];
                    }
                }
                match active_readers[tslot]
                    .1
                    .next_u128()
                    .map_err(|e| format!("SKD partition read error: {}", e))?
                {
                    Some((nk, nc)) => lt.replace_winner(tslot, nk, nc),
                    None => lt.replace_winner(tslot, u128::MAX, 0),
                }
            }

            if let Some(cat) = params.classify(mc, fc, m_pres, f_pres, norm_m_both, norm_f_both) {
                let mc32 = mc.min(u32::MAX as u64) as u32;
                let fc32 = fc.min(u32::MAX as u64) as u32;
                if cat == KmerCategory::Neutral {
                    neutral_total += 1;
                    neutral_topk.push(km, mc32, fc32, seed);
                } else {
                    sex_rows.push((km, mc32, fc32, cat));
                }
            }
        }
    }

    Ok(PartScanOut {
        sex_rows,
        scanned_unique,
        neutral_total,
    })
}

/// Run single-pass streaming (or parallel 64-partition indexed) k-way merge `SEXmer scan`.
pub fn run_scan(cfg: &ScanConfig, logger: &Logger) -> Result<ScanResult, String> {
    if cfg.male_files.is_empty() {
        return Err("At least one male k-mer file (-m/--male) is required".to_string());
    }
    if cfg.female_files.is_empty() {
        return Err("At least one female k-mer file (-f/--female) is required".to_string());
    }
    if cfg.min_count == 0 || cfg.min_count >= cfg.max_count {
        return Err(format!(
            "--min-count ({}) must be >= 1 and less than --max-count ({})",
            cfg.min_count, cfg.max_count
        ));
    }
    if !cfg.fold_threshold.is_finite() || cfg.fold_threshold <= 0.0 {
        return Err(format!(
            "--fold ({}) must be a positive number",
            cfg.fold_threshold
        ));
    }
    if !(0.0..=1.0).contains(&cfg.min_prop) || cfg.min_prop <= 0.0 {
        return Err(format!(
            "--min-prop ({}) must be in (0.0, 1.0]",
            cfg.min_prop
        ));
    }
    if !(0.0..=1.0).contains(&cfg.max_cross) {
        return Err(format!(
            "--max-cross ({}) must be in [0.0, 1.0]",
            cfg.max_cross
        ));
    }

    for p in cfg.male_files.iter().chain(cfg.female_files.iter()) {
        if !p.exists() {
            return Err(format!("Input k-mer file not found: {}", p.display()));
        }
    }

    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("Failed creating output dir '{}': {}", cfg.outdir.display(), e))?;

    let nm = cfg.male_files.len();
    let nf = cfg.female_files.len();
    let k = detect_k_from_skd(&cfg.male_files[0]).map_err(|e| e.to_string())?;
    let use_u64 = k <= 32;

    let min_male_present = ((cfg.min_prop * nm as f64).ceil() as usize).clamp(1, nm);
    let min_female_present = ((cfg.min_prop * nf as f64).ceil() as usize).clamp(1, nf);
    let max_male_cross = ((cfg.max_cross * nm as f64).floor() as usize).clamp(0, nm);
    let max_female_cross = ((cfg.max_cross * nf as f64).floor() as usize).clamp(0, nf);

    let all_paths: Vec<&PathBuf> = cfg
        .male_files
        .iter()
        .chain(cfg.female_files.iter())
        .collect();

    let indexed_parts = if cfg.threads > 1 && cfg.neutral_max > 0 {
        load_compatible_part_indexes(&all_paths, k)?
    } else {
        None
    };

    logger.info(&format!(
        "SEXmer scan started | k={} | males={} | females={} | min_count={} | max_count={} | fold={} | norm={} | neutral={} | mode={}",
        k,
        nm,
        nf,
        cfg.min_count,
        cfg.max_count,
        cfg.fold_threshold,
        cfg.norm.as_str(),
        cfg.neutral_max,
        if let Some((np, _)) = &indexed_parts {
            format!("parallel-indexed ({} parts, {} threads)", np, cfg.threads)
        } else {
            "streaming-loser-tree".to_string()
        }
    ));

    // Compute per-sample normalization weights (instant O(1) for .skd headers!)
    let mut sample_inv_depth = vec![1.0f64; nm + nf];
    let mut pool_depth_m = nm as f64;
    let mut pool_depth_f = nf as f64;

    if matches!(cfg.norm, NormMode::Depth | NormMode::Both) {
        let depths: Vec<f64> = all_paths
            .iter()
            .map(|p| sample_mean_depth(p))
            .collect::<Result<Vec<_>, _>>()?;
        let mut dm_sum = 0.0;
        for i in 0..nm {
            sample_inv_depth[i] = 1.0 / depths[i];
            dm_sum += depths[i];
        }
        let mut df_sum = 0.0;
        for j in 0..nf {
            sample_inv_depth[nm + j] = 1.0 / depths[nm + j];
            df_sum += depths[nm + j];
        }
        pool_depth_m = dm_sum.max(1e-9);
        pool_depth_f = df_sum.max(1e-9);
        logger.info(&format!(
            "Depth normalization | male_pool_depth={:.2} | female_pool_depth={:.2} | ratio_M/F={:.3}",
            pool_depth_m,
            pool_depth_f,
            pool_depth_m / pool_depth_f
        ));
    }

    let params = ClassifyParams {
        nm,
        nm_f: nm as f64,
        nf_f: nf as f64,
        min_count: cfg.min_count,
        max_count: cfg.max_count,
        fold_threshold: cfg.fold_threshold,
        min_male_present,
        min_female_present,
        max_male_cross,
        max_female_cross,
        norm: cfg.norm,
        pool_depth_m,
        pool_depth_f,
        sample_inv_depth,
    };

    let tsv_path = cfg.outdir.join(format!("{}.kmers.tsv", cfg.prefix));
    let msk_fa_path = cfg.outdir.join(format!("{}.MSK.fa", cfg.prefix));
    let fsk_fa_path = cfg.outdir.join(format!("{}.FSK.fa", cfg.prefix));

    let mut tsv_w = BufWriter::with_capacity(
        512 * 1024,
        File::create(&tsv_path).map_err(|e| e.to_string())?,
    );
    let mut msk_w = BufWriter::with_capacity(
        256 * 1024,
        File::create(&msk_fa_path).map_err(|e| e.to_string())?,
    );
    let mut fsk_w = BufWriter::with_capacity(
        256 * 1024,
        File::create(&fsk_fa_path).map_err(|e| e.to_string())?,
    );
    writeln!(tsv_w, "kmer\tmale_count\tfemale_count\tcategory").map_err(|e| e.to_string())?;

    let mut kmer_buf = vec![0u8; k];
    let mut msk_count = 0u64;
    let mut fsk_count = 0u64;
    let mut mbk_count = 0u64;
    let mut fbk_count = 0u64;
    let mut neutral_total = 0u64;
    let mut scanned_unique = 0u64;
    let mut plot_data = ScanPlotData::default();
    let neutral_kept: u64;

    if let Some((num_parts, indexes)) = indexed_parts {
        // Open each sample file ONCE (lock-free concurrent `pread` across all threads!)
        let mut files = Vec::with_capacity(all_paths.len());
        for p in &all_paths {
            files.push(
                File::open(p)
                    .map_err(|e| format!("Failed opening '{}': {}", p.display(), e))?,
            );
        }

        // Order active partitions largest-first for dynamic work-stealing balance
        let mut active_parts: Vec<(usize, u64)> = (0..num_parts)
            .filter_map(|p| {
                let sum_cnt: u64 = indexes.iter().map(|idx| idx.entries[p].count).sum();
                if sum_cnt > 0 { Some((p, sum_cnt)) } else { None }
            })
            .collect();
        active_parts.sort_unstable_by_key(|a| Reverse(a.1));

        let part_outs: Mutex<Vec<Option<PartScanOut>>> =
            Mutex::new((0..num_parts).map(|_| None).collect());
        let global_neutral: Mutex<NeutralTopK> = Mutex::new(NeutralTopK::new(cfg.neutral_max));
        let next_p = AtomicUsize::new(0);
        let first_err: Mutex<Option<String>> = Mutex::new(None);
        let n_threads = cfg.threads.max(1).min(active_parts.len().max(1));

        std::thread::scope(|s| {
            for _ in 0..n_threads {
                let next_ref = &next_p;
                let parts_ref = &active_parts;
                let outs_ref = &part_outs;
                let neut_ref = &global_neutral;
                let err_ref = &first_err;
                let files_ref = &files;
                let paths_ref = &all_paths;
                let idx_ref = &indexes;
                let params_ref = &params;
                let cap = cfg.neutral_max;
                let seed = cfg.seed;

                s.spawn(move || {
                    let mut local_neut = NeutralTopK::new(cap);
                    loop {
                        if err_ref.lock().unwrap().is_some() {
                            return;
                        }
                        let i = next_ref.fetch_add(1, Ordering::Relaxed);
                        if i >= parts_ref.len() {
                            break;
                        }
                        let p = parts_ref[i].0;
                        match scan_one_partition(
                            p,
                            files_ref,
                            paths_ref,
                            idx_ref,
                            params_ref,
                            use_u64,
                            seed,
                            &mut local_neut,
                        ) {
                            Ok(out) => {
                                outs_ref.lock().unwrap()[p] = Some(out);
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
                    neut_ref.lock().unwrap().merge_from(local_neut);
                });
            }
        });

        if let Some(err) = first_err.into_inner().unwrap() {
            return Err(err);
        }

        // Emit sex-specific & sex-biased rows in exact canonical partition order `0..num_parts`
        for out in part_outs.into_inner().unwrap().into_iter().flatten() {
            scanned_unique += out.scanned_unique;
            neutral_total += out.neutral_total;
            for (km, mc32, fc32, cat) in out.sex_rows {
                decode_kmer_into(km, k, &mut kmer_buf);
                tsv_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                writeln!(tsv_w, "\t{}\t{}\t{}", mc32, fc32, cat.as_str())
                    .map_err(|e| e.to_string())?;
                match cat {
                    KmerCategory::Msk => {
                        msk_count += 1;
                        writeln!(msk_w, ">MSK_{} count={}", msk_count, mc32)
                            .map_err(|e| e.to_string())?;
                        msk_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                        msk_w.write_all(b"\n").map_err(|e| e.to_string())?;
                    }
                    KmerCategory::Fsk => {
                        fsk_count += 1;
                        writeln!(fsk_w, ">FSK_{} count={}", fsk_count, fc32)
                            .map_err(|e| e.to_string())?;
                        fsk_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                        fsk_w.write_all(b"\n").map_err(|e| e.to_string())?;
                    }
                    KmerCategory::Mbk => mbk_count += 1,
                    KmerCategory::Fbk => fbk_count += 1,
                    KmerCategory::Neutral => unreachable!(),
                }
                plot_data.male_counts.push(mc32);
                plot_data.female_counts.push(fc32);
                plot_data.categories.push(cat);
            }
        }

        let sorted_neutrals = global_neutral.into_inner().unwrap().into_sorted_vec();
        neutral_kept = sorted_neutrals.len() as u64;
        for (km, mc32, fc32) in sorted_neutrals {
            decode_kmer_into(km, k, &mut kmer_buf);
            tsv_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
            writeln!(tsv_w, "\t{}\t{}\tneutral", mc32, fc32).map_err(|e| e.to_string())?;
            plot_data.male_counts.push(mc32);
            plot_data.female_counts.push(fc32);
            plot_data.categories.push(KmerCategory::Neutral);
        }
    } else {
        // Sequential streaming Loser Tree merge (unindexed small-k `.skd`, `threads == 1`, or `--neutral 0`)
        let total_files = nm + nf;
        let mut readers: Vec<SkdReader> = Vec::with_capacity(total_files);
        for p in &all_paths {
            let r = SkdReader::open_checked(p, Some(k)).map_err(|e| e.to_string())?;
            readers.push(r);
        }

        let mut neutral_topk = NeutralTopK::new(cfg.neutral_max);
        let is_both = params.norm == NormMode::Both;
        let inv_depth = &params.sample_inv_depth;

        let mut handle_kmer = |km: u128,
                               mc: u64,
                               fc: u64,
                               m_pres: usize,
                               f_pres: usize,
                               norm_m_both: f64,
                               norm_f_both: f64|
         -> Result<(), String> {
            let Some(cat) = params.classify(mc, fc, m_pres, f_pres, norm_m_both, norm_f_both) else {
                return Ok(());
            };
            let mc32 = mc.min(u32::MAX as u64) as u32;
            let fc32 = fc.min(u32::MAX as u64) as u32;
            if cat == KmerCategory::Neutral {
                neutral_total += 1;
                if cfg.neutral_max == 0 {
                    decode_kmer_into(km, k, &mut kmer_buf);
                    tsv_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                    writeln!(tsv_w, "\t{}\t{}\tneutral", mc32, fc32)
                        .map_err(|e| e.to_string())?;
                    plot_data.male_counts.push(mc32);
                    plot_data.female_counts.push(fc32);
                    plot_data.categories.push(KmerCategory::Neutral);
                } else {
                    neutral_topk.push(km, mc32, fc32, cfg.seed);
                }
            } else {
                decode_kmer_into(km, k, &mut kmer_buf);
                tsv_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                writeln!(tsv_w, "\t{}\t{}\t{}", mc32, fc32, cat.as_str())
                    .map_err(|e| e.to_string())?;
                match cat {
                    KmerCategory::Msk => {
                        msk_count += 1;
                        writeln!(msk_w, ">MSK_{} count={}", msk_count, mc32)
                            .map_err(|e| e.to_string())?;
                        msk_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                        msk_w.write_all(b"\n").map_err(|e| e.to_string())?;
                    }
                    KmerCategory::Fsk => {
                        fsk_count += 1;
                        writeln!(fsk_w, ">FSK_{} count={}", fsk_count, fc32)
                            .map_err(|e| e.to_string())?;
                        fsk_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                        fsk_w.write_all(b"\n").map_err(|e| e.to_string())?;
                    }
                    KmerCategory::Mbk => mbk_count += 1,
                    KmerCategory::Fbk => fbk_count += 1,
                    KmerCategory::Neutral => unreachable!(),
                }
                plot_data.male_counts.push(mc32);
                plot_data.female_counts.push(fc32);
                plot_data.categories.push(cat);
            }
            Ok(())
        };

        if use_u64 {
            let mut init_k = Vec::with_capacity(total_files);
            let mut init_c = Vec::with_capacity(total_files);
            for (i, r) in readers.iter_mut().enumerate() {
                match r
                    .next_record_u64()
                    .map_err(|e| format!("Failed reading '{}': {}", all_paths[i].display(), e))?
                {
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
                let (idx, km, first_cnt) = lt.winner();
                if km == u64::MAX {
                    break;
                }
                scanned_unique += 1;
                let mut mc = 0u64;
                let mut fc = 0u64;
                let mut m_pres = 0usize;
                let mut f_pres = 0usize;
                let mut norm_m_both = 0.0f64;
                let mut norm_f_both = 0.0f64;

                if idx < nm {
                    mc += first_cnt as u64;
                    m_pres += 1;
                    if is_both {
                        norm_m_both += first_cnt as f64 * inv_depth[idx];
                    }
                } else {
                    fc += first_cnt as u64;
                    f_pres += 1;
                    if is_both {
                        norm_f_both += first_cnt as f64 * inv_depth[idx];
                    }
                }
                match readers[idx]
                    .next_record_u64()
                    .map_err(|e| format!("Stream read error: {}", e))?
                {
                    Some((nkm, ncnt)) => {
                        if nkm <= km {
                            return Err(format!(
                                "Input .skd file '{}' is not strictly sorted in ascending order; regenerate with 'SEXmer count'",
                                all_paths[idx].display()
                            ));
                        }
                        lt.replace_winner(idx, nkm, ncnt);
                    }
                    None => lt.replace_winner(idx, u64::MAX, 0),
                }

                loop {
                    let (tidx, tkm, tcnt) = lt.winner();
                    if tkm != km {
                        break;
                    }
                    if tidx < nm {
                        mc += tcnt as u64;
                        m_pres += 1;
                        if is_both {
                            norm_m_both += tcnt as f64 * inv_depth[tidx];
                        }
                    } else {
                        fc += tcnt as u64;
                        f_pres += 1;
                        if is_both {
                            norm_f_both += tcnt as f64 * inv_depth[tidx];
                        }
                    }
                    match readers[tidx]
                        .next_record_u64()
                        .map_err(|e| format!("Stream read error: {}", e))?
                    {
                        Some((nkm, ncnt)) => {
                            if nkm <= km {
                                return Err(format!(
                                    "Input .skd file '{}' is not strictly sorted in ascending order; regenerate with 'SEXmer count'",
                                    all_paths[tidx].display()
                                ));
                            }
                            lt.replace_winner(tidx, nkm, ncnt);
                        }
                        None => lt.replace_winner(tidx, u64::MAX, 0),
                    }
                }

                handle_kmer(km as u128, mc, fc, m_pres, f_pres, norm_m_both, norm_f_both)?;
            }
        } else {
            let mut init_k = Vec::with_capacity(total_files);
            let mut init_c = Vec::with_capacity(total_files);
            for (i, r) in readers.iter_mut().enumerate() {
                match r
                    .next_record()
                    .map_err(|e| format!("Failed reading '{}': {}", all_paths[i].display(), e))?
                {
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
                let (idx, km, first_cnt) = lt.winner();
                if km == u128::MAX {
                    break;
                }
                scanned_unique += 1;
                let mut mc = 0u64;
                let mut fc = 0u64;
                let mut m_pres = 0usize;
                let mut f_pres = 0usize;
                let mut norm_m_both = 0.0f64;
                let mut norm_f_both = 0.0f64;

                if idx < nm {
                    mc += first_cnt as u64;
                    m_pres += 1;
                    if is_both {
                        norm_m_both += first_cnt as f64 * inv_depth[idx];
                    }
                } else {
                    fc += first_cnt as u64;
                    f_pres += 1;
                    if is_both {
                        norm_f_both += first_cnt as f64 * inv_depth[idx];
                    }
                }
                match readers[idx]
                    .next_record()
                    .map_err(|e| format!("Stream read error: {}", e))?
                {
                    Some((nkm, ncnt)) => {
                        if nkm <= km {
                            return Err(format!(
                                "Input .skd file '{}' is not strictly sorted in ascending order; regenerate with 'SEXmer count'",
                                all_paths[idx].display()
                            ));
                        }
                        lt.replace_winner(idx, nkm, ncnt);
                    }
                    None => lt.replace_winner(idx, u128::MAX, 0),
                }

                loop {
                    let (tidx, tkm, tcnt) = lt.winner();
                    if tkm != km {
                        break;
                    }
                    if tidx < nm {
                        mc += tcnt as u64;
                        m_pres += 1;
                        if is_both {
                            norm_m_both += tcnt as f64 * inv_depth[tidx];
                        }
                    } else {
                        fc += tcnt as u64;
                        f_pres += 1;
                        if is_both {
                            norm_f_both += tcnt as f64 * inv_depth[tidx];
                        }
                    }
                    match readers[tidx]
                        .next_record()
                        .map_err(|e| format!("Stream read error: {}", e))?
                    {
                        Some((nkm, ncnt)) => {
                            if nkm <= km {
                                return Err(format!(
                                    "Input .skd file '{}' is not strictly sorted in ascending order; regenerate with 'SEXmer count'",
                                    all_paths[tidx].display()
                                ));
                            }
                            lt.replace_winner(tidx, nkm, ncnt);
                        }
                        None => lt.replace_winner(tidx, u128::MAX, 0),
                    }
                }

                handle_kmer(km, mc, fc, m_pres, f_pres, norm_m_both, norm_f_both)?;
            }
        }

        if cfg.neutral_max == 0 {
            neutral_kept = neutral_total;
        } else {
            let sorted_neutrals = neutral_topk.into_sorted_vec();
            neutral_kept = sorted_neutrals.len() as u64;
            for (km, mc32, fc32) in sorted_neutrals {
                decode_kmer_into(km, k, &mut kmer_buf);
                tsv_w.write_all(&kmer_buf).map_err(|e| e.to_string())?;
                writeln!(tsv_w, "\t{}\t{}\tneutral", mc32, fc32).map_err(|e| e.to_string())?;
                plot_data.male_counts.push(mc32);
                plot_data.female_counts.push(fc32);
                plot_data.categories.push(KmerCategory::Neutral);
            }
        }
    }

    tsv_w.flush().map_err(|e| e.to_string())?;
    msk_w.flush().map_err(|e| e.to_string())?;
    fsk_w.flush().map_err(|e| e.to_string())?;

    logger.output(&format!("Main k-mer table written to: {}", tsv_path.display()));
    logger.output(&format!("MSK sequences written to: {}", msk_fa_path.display()));
    logger.output(&format!("FSK sequences written to: {}", fsk_fa_path.display()));
    logger.info(&format!(
        "SEXmer scan complete | unique_scanned={} | MSK={} | FSK={} | MBK={} | FBK={} | neutral={}/{} | elapsed={:.1} s",
        fmt_commas(scanned_unique),
        fmt_commas(msk_count),
        fmt_commas(fsk_count),
        fmt_commas(mbk_count),
        fmt_commas(fbk_count),
        fmt_commas(neutral_kept),
        fmt_commas(neutral_total),
        logger.elapsed_secs()
    ));

    if msk_count < 100 && fsk_count < 100 {
        logger.warn(
            "Very few sex-specific k-mers detected (<100 MSK and <100 FSK). For low-coverage (<3x/sample) WGS, consider lowering --min-prop or pooling same-sex FASTQs in 'SEXmer count'.",
        );
    }

    Ok(ScanResult {
        tsv_path,
        msk_fa_path,
        fsk_fa_path,
        msk_count,
        fsk_count,
        mbk_count,
        fbk_count,
        neutral_kept,
        neutral_total,
        plot_data,
    })
}

/// Fast in-process MSK/FSK-only k-way merge used by `SEXmer assign --sic` (zero temp files!).
/// Uses parallel 64-partition lock-free `pread` Loser Tree when `.skd` inputs are indexed.
pub fn scan_markers_only(
    male_files: &[PathBuf],
    female_files: &[PathBuf],
    k: usize,
    min_count: u64,
    max_count: u64,
    threads: usize,
) -> Result<(FxHashSet<u128>, FxHashSet<u128>), String> {
    if male_files.is_empty() || female_files.is_empty() {
        return Err("SIC marker generation requires at least 1 male and 1 female sample".to_string());
    }
    let nm = male_files.len();
    let nf = female_files.len();
    let all_paths: Vec<&PathBuf> = male_files.iter().chain(female_files.iter()).collect();
    let use_u64 = k <= 32;

    if threads > 1 {
        if let Some((num_parts, indexes)) = load_compatible_part_indexes(&all_paths, k)? {
            let mut files = Vec::with_capacity(all_paths.len());
            for p in &all_paths {
                files.push(
                    File::open(p)
                        .map_err(|e| format!("Failed opening '{}': {}", p.display(), e))?,
                );
            }
            let mut active_parts: Vec<(usize, u64)> = (0..num_parts)
                .filter_map(|p| {
                    let s: u64 = indexes.iter().map(|idx| idx.entries[p].count).sum();
                    if s > 0 { Some((p, s)) } else { None }
                })
                .collect();
            active_parts.sort_unstable_by_key(|a| Reverse(a.1));

            let next_p = AtomicUsize::new(0);
            let global_msk: Mutex<FxHashSet<u128>> = Mutex::new(FxHashSet::default());
            let global_fsk: Mutex<FxHashSet<u128>> = Mutex::new(FxHashSet::default());
            let first_err: Mutex<Option<String>> = Mutex::new(None);
            let n_threads = threads.max(1).min(active_parts.len().max(1));
            let buf_cap = (2 * 1024 * 1024 / all_paths.len().max(1)).clamp(16 * 1024, 128 * 1024);

            std::thread::scope(|s| {
                for _ in 0..n_threads {
                    let next_ref = &next_p;
                    let parts_ref = &active_parts;
                    let files_ref = &files;
                    let paths_ref = &all_paths;
                    let idx_ref = &indexes;
                    let msk_ref = &global_msk;
                    let fsk_ref = &global_fsk;
                    let err_ref = &first_err;

                    s.spawn(move || {
                        let mut l_msk = FxHashSet::default();
                        let mut l_fsk = FxHashSet::default();
                        loop {
                            if err_ref.lock().unwrap().is_some() {
                                return;
                            }
                            let i = next_ref.fetch_add(1, Ordering::Relaxed);
                            if i >= parts_ref.len() {
                                break;
                            }
                            let p = parts_ref[i].0;
                            let mut active: Vec<(usize, SkdPartReader<'_>)> = Vec::new();
                            for si in 0..files_ref.len() {
                                let e = idx_ref[si].entries[p];
                                if e.count > 0 {
                                    match SkdPartReader::new(&files_ref[si], paths_ref[si], e, buf_cap)
                                    {
                                        Ok(r) => active.push((si, r)),
                                        Err(er) => {
                                            let mut g = err_ref.lock().unwrap();
                                            if g.is_none() {
                                                *g = Some(er.to_string());
                                            }
                                            return;
                                        }
                                    }
                                }
                            }
                            if active.is_empty() {
                                continue;
                            }
                            let res: Result<(), String> = (|| {
                                if use_u64 {
                                    let mut ik = Vec::with_capacity(active.len());
                                    let mut ic = Vec::with_capacity(active.len());
                                    for (_, r) in &mut active {
                                        match r.next_u64().map_err(|e| e.to_string())? {
                                            Some((km, cnt)) => {
                                                ik.push(km);
                                                ic.push(cnt);
                                            }
                                            None => {
                                                ik.push(u64::MAX);
                                                ic.push(0);
                                            }
                                        }
                                    }
                                    let mut lt = LoserTreeU64::new(ik, ic);
                                    loop {
                                        let (slot, km, fc0) = lt.winner();
                                        if km == u64::MAX {
                                            break;
                                        }
                                        let mut mc = 0u64;
                                        let mut fc = 0u64;
                                        let mut mp = 0usize;
                                        let mut fp = 0usize;
                                        if active[slot].0 < nm {
                                            mc += fc0 as u64;
                                            mp += 1;
                                        } else {
                                            fc += fc0 as u64;
                                            fp += 1;
                                        }
                                        match active[slot].1.next_u64().map_err(|e| e.to_string())? {
                                            Some((nk, nc)) => lt.replace_winner(slot, nk, nc),
                                            None => lt.replace_winner(slot, u64::MAX, 0),
                                        }
                                        loop {
                                            let (ts, tkm, tcnt) = lt.winner();
                                            if tkm != km {
                                                break;
                                            }
                                            if active[ts].0 < nm {
                                                mc += tcnt as u64;
                                                mp += 1;
                                            } else {
                                                fc += tcnt as u64;
                                                fp += 1;
                                            }
                                            match active[ts].1.next_u64().map_err(|e| e.to_string())?
                                            {
                                                Some((nk, nc)) => lt.replace_winner(ts, nk, nc),
                                                None => lt.replace_winner(ts, u64::MAX, 0),
                                            }
                                        }
                                        if mp == nm && fp == 0 && mc >= min_count && mc <= max_count
                                        {
                                            l_msk.insert(km as u128);
                                        } else if fp == nf
                                            && mp == 0
                                            && fc >= min_count
                                            && fc <= max_count
                                        {
                                            l_fsk.insert(km as u128);
                                        }
                                    }
                                } else {
                                    let mut ik = Vec::with_capacity(active.len());
                                    let mut ic = Vec::with_capacity(active.len());
                                    for (_, r) in &mut active {
                                        match r.next_u128().map_err(|e| e.to_string())? {
                                            Some((km, cnt)) => {
                                                ik.push(km);
                                                ic.push(cnt);
                                            }
                                            None => {
                                                ik.push(u128::MAX);
                                                ic.push(0);
                                            }
                                        }
                                    }
                                    let mut lt = LoserTreeU128::new(ik, ic);
                                    loop {
                                        let (slot, km, fc0) = lt.winner();
                                        if km == u128::MAX {
                                            break;
                                        }
                                        let mut mc = 0u64;
                                        let mut fc = 0u64;
                                        let mut mp = 0usize;
                                        let mut fp = 0usize;
                                        if active[slot].0 < nm {
                                            mc += fc0 as u64;
                                            mp += 1;
                                        } else {
                                            fc += fc0 as u64;
                                            fp += 1;
                                        }
                                        match active[slot].1.next_u128().map_err(|e| e.to_string())?
                                        {
                                            Some((nk, nc)) => lt.replace_winner(slot, nk, nc),
                                            None => lt.replace_winner(slot, u128::MAX, 0),
                                        }
                                        loop {
                                            let (ts, tkm, tcnt) = lt.winner();
                                            if tkm != km {
                                                break;
                                            }
                                            if active[ts].0 < nm {
                                                mc += tcnt as u64;
                                                mp += 1;
                                            } else {
                                                fc += tcnt as u64;
                                                fp += 1;
                                            }
                                            match active[ts].1.next_u128().map_err(|e| e.to_string())?
                                            {
                                                Some((nk, nc)) => lt.replace_winner(ts, nk, nc),
                                                None => lt.replace_winner(ts, u128::MAX, 0),
                                            }
                                        }
                                        if mp == nm && fp == 0 && mc >= min_count && mc <= max_count
                                        {
                                            l_msk.insert(km);
                                        } else if fp == nf
                                            && mp == 0
                                            && fc >= min_count
                                            && fc <= max_count
                                        {
                                            l_fsk.insert(km);
                                        }
                                    }
                                }
                                Ok(())
                            })();
                            if let Err(er) = res {
                                let mut g = err_ref.lock().unwrap();
                                if g.is_none() {
                                    *g = Some(er);
                                }
                                return;
                            }
                        }
                        msk_ref.lock().unwrap().extend(l_msk);
                        fsk_ref.lock().unwrap().extend(l_fsk);
                    });
                }
            });

            if let Some(err) = first_err.into_inner().unwrap() {
                return Err(err);
            }
            return Ok((
                global_msk.into_inner().unwrap(),
                global_fsk.into_inner().unwrap(),
            ));
        }
    }

    // Sequential Loser Tree fallback
    let total = nm + nf;
    let mut readers: Vec<SkdReader> = Vec::with_capacity(total);
    for p in &all_paths {
        readers.push(SkdReader::open_checked(p, Some(k)).map_err(|e| e.to_string())?);
    }

    let mut msk = FxHashSet::default();
    let mut fsk = FxHashSet::default();

    if use_u64 {
        let mut ik = Vec::with_capacity(total);
        let mut ic = Vec::with_capacity(total);
        for r in &mut readers {
            match r.next_record_u64().map_err(|e| e.to_string())? {
                Some((km, cnt)) => {
                    ik.push(km);
                    ic.push(cnt);
                }
                None => {
                    ik.push(u64::MAX);
                    ic.push(0);
                }
            }
        }
        let mut lt = LoserTreeU64::new(ik, ic);
        loop {
            let (idx, km, first_cnt) = lt.winner();
            if km == u64::MAX {
                break;
            }
            let mut mc = 0u64;
            let mut fc = 0u64;
            let mut m_pres = 0usize;
            let mut f_pres = 0usize;
            if idx < nm {
                mc += first_cnt as u64;
                m_pres += 1;
            } else {
                fc += first_cnt as u64;
                f_pres += 1;
            }
            match readers[idx].next_record_u64().map_err(|e| e.to_string())? {
                Some((nk, nc)) => lt.replace_winner(idx, nk, nc),
                None => lt.replace_winner(idx, u64::MAX, 0),
            }
            loop {
                let (tidx, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                if tidx < nm {
                    mc += tcnt as u64;
                    m_pres += 1;
                } else {
                    fc += tcnt as u64;
                    f_pres += 1;
                }
                match readers[tidx].next_record_u64().map_err(|e| e.to_string())? {
                    Some((nk, nc)) => lt.replace_winner(tidx, nk, nc),
                    None => lt.replace_winner(tidx, u64::MAX, 0),
                }
            }
            if m_pres == nm && f_pres == 0 && mc >= min_count && mc <= max_count {
                msk.insert(km as u128);
            } else if f_pres == nf && m_pres == 0 && fc >= min_count && fc <= max_count {
                fsk.insert(km as u128);
            }
        }
    } else {
        let mut ik = Vec::with_capacity(total);
        let mut ic = Vec::with_capacity(total);
        for r in &mut readers {
            match r.next_record().map_err(|e| e.to_string())? {
                Some((km, cnt)) => {
                    ik.push(km);
                    ic.push(cnt);
                }
                None => {
                    ik.push(u128::MAX);
                    ic.push(0);
                }
            }
        }
        let mut lt = LoserTreeU128::new(ik, ic);
        loop {
            let (idx, km, first_cnt) = lt.winner();
            if km == u128::MAX {
                break;
            }
            let mut mc = 0u64;
            let mut fc = 0u64;
            let mut m_pres = 0usize;
            let mut f_pres = 0usize;
            if idx < nm {
                mc += first_cnt as u64;
                m_pres += 1;
            } else {
                fc += first_cnt as u64;
                f_pres += 1;
            }
            match readers[idx].next_record().map_err(|e| e.to_string())? {
                Some((nk, nc)) => lt.replace_winner(idx, nk, nc),
                None => lt.replace_winner(idx, u128::MAX, 0),
            }
            loop {
                let (tidx, tkm, tcnt) = lt.winner();
                if tkm != km {
                    break;
                }
                if tidx < nm {
                    mc += tcnt as u64;
                    m_pres += 1;
                } else {
                    fc += tcnt as u64;
                    f_pres += 1;
                }
                match readers[tidx].next_record().map_err(|e| e.to_string())? {
                    Some((nk, nc)) => lt.replace_winner(tidx, nk, nc),
                    None => lt.replace_winner(tidx, u128::MAX, 0),
                }
            }
            if m_pres == nm && f_pres == 0 && mc >= min_count && mc <= max_count {
                msk.insert(km);
            } else if f_pres == nf && m_pres == 0 && fc >= min_count && fc <= max_count {
                fsk.insert(km);
            }
        }
    }

    Ok((msk, fsk))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::count::{run_count, CountConfig};
    use crate::kmer::encode_dna_u128;
    use crate::skd::SkdWriter;

    fn write_skd(path: &Path, items: &[(&[u8], u32)]) {
        let mut w = SkdWriter::create(path, 21, 1, "").unwrap();
        let mut enc: Vec<(u128, u32)> = items
            .iter()
            .map(|&(s, c)| (encode_dna_u128(s).unwrap(), c))
            .collect();
        enc.sort_unstable_by_key(|&(k, _)| k);
        for (k, c) in enc {
            w.write_kmer(k, c).unwrap();
        }
        w.finish().unwrap();
    }

    #[test]
    fn test_scan_unbalanced_and_norm_modes() {
        let dir = std::env::temp_dir().join(format!("sexmer_scan_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let m1 = dir.join("M1.kmers.skd");
        let m2 = dir.join("M2.kmers.skd");
        let f1 = dir.join("F1.kmers.skd");
        let f2 = dir.join("F2.kmers.skd");
        let f3 = dir.join("F3.kmers.skd");
        let f4 = dir.join("F4.kmers.skd");

        let m_items: &[(&[u8], u32)] = &[
            (b"AAAAAAAAAAAAAAAAAAAAA", 10),
            (b"AAAAAAAAAAAAAAAAAAAAG", 10),
            (b"AAAAAAAAAAAAAAAAAAAAT", 20),
            (b"AAAAAAAAAAAAAAAAAAACA", 5),
        ];
        let f_items: &[(&[u8], u32)] = &[
            (b"AAAAAAAAAAAAAAAAAAAAC", 5),
            (b"AAAAAAAAAAAAAAAAAAAAG", 10),
            (b"AAAAAAAAAAAAAAAAAAAAT", 5),
            (b"AAAAAAAAAAAAAAAAAAACA", 20),
        ];
        write_skd(&m1, m_items);
        write_skd(&m2, m_items);
        write_skd(&f1, f_items);
        write_skd(&f2, f_items);
        write_skd(&f3, f_items);
        write_skd(&f4, f_items);

        let logger = Logger::new_stderr_only();
        let cfg = ScanConfig {
            male_files: vec![m1, m2],
            female_files: vec![f1, f2, f3, f4],
            prefix: "test".into(),
            outdir: dir.clone(),
            min_count: 5,
            max_count: 1000,
            fold_threshold: 2.0,
            min_prop: 1.0,
            max_cross: 0.0,
            norm: NormMode::Sample,
            neutral_max: 100,
            seed: 42,
            threads: 2,
        };
        let res = run_scan(&cfg, &logger).unwrap();
        assert_eq!(res.msk_count, 1);
        assert_eq!(res.fsk_count, 1);
        assert_eq!(res.mbk_count, 1);
        assert_eq!(res.fbk_count, 1);
        assert_eq!(res.neutral_kept, 1);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_scan_parallel_indexed_matches_sequential_byte_for_byte() {
        let dir = std::env::temp_dir().join(format!("sexmer_scan_par_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let mut rng = 0xCAFE_BABE_1234_5678u64;
        let bases = *b"ACGT";
        let mut rand_seq = |len: usize| -> String {
            let mut s = String::with_capacity(len);
            for _ in 0..len {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                s.push(bases[((rng >> 62) & 3) as usize] as char);
            }
            s
        };

        // Shared neutral sequences + male-specific + female-specific sequences
        let shared: Vec<String> = (0..15).map(|_| rand_seq(120)).collect();
        let m_only: Vec<String> = (0..3).map(|_| rand_seq(80)).collect();
        let f_only: Vec<String> = (0..4).map(|_| rand_seq(80)).collect();

        let logger = Logger::new_stderr_only();
        let mut m_skds = Vec::new();
        let mut f_skds = Vec::new();

        for i in 0..2 {
            let fa = dir.join(format!("M{}.fa", i));
            let mut body = String::new();
            for (j, s) in shared.iter().enumerate() {
                for rep in 0..6 {
                    body.push_str(&format!(">s{}_{}\n{}\n", j, rep, s));
                }
            }
            for (j, s) in m_only.iter().enumerate() {
                for rep in 0..6 {
                    body.push_str(&format!(">m{}_{}\n{}\n", j, rep, s));
                }
            }
            fs::write(&fa, body).unwrap();
            let res = run_count(
                &CountConfig {
                    reads: vec![fa],
                    prefix: format!("M{}", i),
                    outdir: dir.clone(),
                    tmpdir: dir.clone(),
                    k: 21,
                    min_count: 3,
                    trigger: None,
                    mem_bytes: 512 * 1024 * 1024,
                    threads: 2,
                },
                &logger,
            )
            .unwrap();
            assert!(res.header.has_partitions());
            m_skds.push(res.output_path);
        }

        for i in 0..2 {
            let fa = dir.join(format!("F{}.fa", i));
            let mut body = String::new();
            for (j, s) in shared.iter().enumerate() {
                for rep in 0..6 {
                    body.push_str(&format!(">s{}_{}\n{}\n", j, rep, s));
                }
            }
            for (j, s) in f_only.iter().enumerate() {
                for rep in 0..6 {
                    body.push_str(&format!(">f{}_{}\n{}\n", j, rep, s));
                }
            }
            fs::write(&fa, body).unwrap();
            let res = run_count(
                &CountConfig {
                    reads: vec![fa],
                    prefix: format!("F{}", i),
                    outdir: dir.clone(),
                    tmpdir: dir.clone(),
                    k: 21,
                    min_count: 3,
                    trigger: None,
                    mem_bytes: 512 * 1024 * 1024,
                    threads: 2,
                },
                &logger,
            )
            .unwrap();
            assert!(res.header.has_partitions());
            f_skds.push(res.output_path);
        }

        // Compare threads=1 (sequential Loser Tree) vs threads=4 (parallel 64-partition indexed)
        let r1 = run_scan(
            &ScanConfig {
                male_files: m_skds.clone(),
                female_files: f_skds.clone(),
                prefix: "t1".into(),
                outdir: dir.clone(),
                min_count: 5,
                max_count: 1000,
                fold_threshold: 5.0,
                min_prop: 1.0,
                max_cross: 0.0,
                norm: NormMode::Both,
                neutral_max: 250,
                seed: 42,
                threads: 1,
            },
            &logger,
        )
        .unwrap();

        let r4 = run_scan(
            &ScanConfig {
                male_files: m_skds.clone(),
                female_files: f_skds.clone(),
                prefix: "t4".into(),
                outdir: dir.clone(),
                min_count: 5,
                max_count: 1000,
                fold_threshold: 5.0,
                min_prop: 1.0,
                max_cross: 0.0,
                norm: NormMode::Both,
                neutral_max: 250,
                seed: 42,
                threads: 4,
            },
            &logger,
        )
        .unwrap();

        assert_eq!(fs::read(&r1.tsv_path).unwrap(), fs::read(&r4.tsv_path).unwrap());
        assert_eq!(fs::read(&r1.msk_fa_path).unwrap(), fs::read(&r4.msk_fa_path).unwrap());
        assert_eq!(fs::read(&r1.fsk_fa_path).unwrap(), fs::read(&r4.fsk_fa_path).unwrap());
        assert!(r1.msk_count > 100 && r1.fsk_count > 100 && r1.neutral_kept == 250);

        // Also check scan_markers_only parity (threads=1 vs threads=4)
        let (m1, f1) = scan_markers_only(&m_skds, &f_skds, 21, 5, 1000, 1).unwrap();
        let (m4, f4) = scan_markers_only(&m_skds, &f_skds, 21, 5, 1000, 4).unwrap();
        assert_eq!(m1, m4);
        assert_eq!(f1, f4);
        assert_eq!(m1.len() as u64, r1.msk_count);
        assert_eq!(f1.len() as u64, r1.fsk_count);

        let _ = fs::remove_dir_all(&dir);
    }
}
