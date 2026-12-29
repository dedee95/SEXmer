//! Sex assignment from unknown samples (`SEXmer assign`), supporting standard and SIC modes.
//!
//! Uses canonical 2-bit k-mer matching (strand-invariant for both exact k-mer and long-sequence
//! marker FASTAs) and reuses the zero-temp-file in-process k-way merge for SIC iterations.

use crate::kmer::{encode_canonical_u128, kmer_mask_u128, BASE_TO_2BIT};
use crate::log::{build_thread_pool, fmt_commas, Logger};
use crate::scan::scan_markers_only;
use crate::seqio::{FastxReader, SeqRecord};
use crate::skd::{detect_k_from_skd, read_skd_part_index, SkdPartReader, SkdReader};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// L1-cache-resident 2-probe Bloom filter (64 KiB = 524,288 bits) rejecting >99.5% of
/// non-marker WGS k-mers in a single bit-test before touching the marker `FxHashSet`.
struct MarkerBloom {
    bits: Vec<u64>,
    mask: usize,
}

impl MarkerBloom {
    fn from_u64(set: &FxHashSet<u64>) -> Self {
        let n_bits = (set.len().saturating_mul(16)).next_power_of_two().clamp(1 << 16, 1 << 22);
        let mut bits = vec![0u64; n_bits >> 6];
        let mask = n_bits - 1;
        for &k in set {
            let h = Self::mix64(k);
            let i1 = (h as usize) & mask;
            let i2 = ((h >> 32) as usize) & mask;
            bits[i1 >> 6] |= 1u64 << (i1 & 63);
            bits[i2 >> 6] |= 1u64 << (i2 & 63);
        }
        Self { bits, mask }
    }

    #[inline(always)]
    fn mix64(mut x: u64) -> u64 {
        x ^= x >> 30;
        x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x ^= x >> 27;
        x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^ (x >> 31)
    }

    #[inline(always)]
    fn might_contain_u64(&self, k: u64) -> bool {
        let h = Self::mix64(k);
        let i1 = (h as usize) & self.mask;
        let i2 = ((h >> 32) as usize) & self.mask;
        ((self.bits[i1 >> 6] >> (i1 & 63)) & (self.bits[i2 >> 6] >> (i2 & 63)) & 1) != 0
    }
}

const SIC_MIN_COUNT: u64 = 3;
const SIC_MAX_COUNT: u64 = 1000;
const SIC_MIN_REF: usize = 8;
const SIC_TARGET_REF: usize = 10;
const SIC_MAX_ITER: usize = 10;
const SIC_STRONG_GAP: f64 = 50.0;
const SIC_PATIENCE: usize = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SexSystem {
    XY,
    ZW,
}

impl SexSystem {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_uppercase().as_str() {
            "XY" => Ok(SexSystem::XY),
            "ZW" => Ok(SexSystem::ZW),
            _ => Err(format!("--type must be XY or ZW, got '{}'", s)),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            SexSystem::XY => "XY",
            SexSystem::ZW => "ZW",
        }
    }

    fn high_signal_sex(&self) -> &'static str {
        match self {
            SexSystem::XY => "male",
            SexSystem::ZW => "female",
        }
    }

    fn low_signal_sex(&self) -> &'static str {
        match self {
            SexSystem::XY => "female",
            SexSystem::ZW => "male",
        }
    }
}

#[derive(Clone, Debug)]
pub struct AssignConfig {
    pub markers: Option<PathBuf>,
    pub inputs: Vec<PathBuf>,
    pub sample_names: Option<Vec<String>>,
    pub sex_system: SexSystem,
    pub sic: bool,
    pub known_male: Vec<PathBuf>,
    pub known_female: Vec<PathBuf>,
    pub prefix: String,
    pub outdir: PathBuf,
    pub k: Option<usize>,
    pub threads: usize,
}

#[derive(Clone, Debug)]
pub struct SampleEntry {
    pub order: usize,
    pub sample: String,
    pub path: PathBuf,
}

#[derive(Clone, Debug)]
struct SampleScan {
    order: usize,
    sample: String,
    marker_detected: usize,
    marker_ratio: f64,
    assignment: String,
    confidence: String,
}

#[derive(Clone, Debug)]
struct ClassificationModel {
    method: String,
    threshold: Option<f64>,
    largest_gap: f64,
    gap_low: Option<f64>,
    gap_high: Option<f64>,
    separation: String,
    warning: String,
}

#[derive(Clone, Debug)]
pub struct AssignResult {
    pub report_path: PathBuf,
    pub sic_report_path: Option<PathBuf>,
}

pub fn derive_sample_name(path: &Path) -> String {
    let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("sample");
    for suf in &[".kmers.skd", ".skd"] {
        if let Some(stem) = name.strip_suffix(suf) {
            return stem.to_string();
        }
    }
    name.to_string()
}

fn load_marker_kmers(path: &Path, k: usize) -> Result<(FxHashSet<u128>, usize), String> {
    let mut reader = FastxReader::open(path)
        .map_err(|e| format!("Failed opening marker FASTA '{}': {}", path.display(), e))?;
    let mut rec = SeqRecord::default();
    let mut set = FxHashSet::default();
    let mut records = 0usize;
    let mask = kmer_mask_u128(k);

    while reader
        .next_record(&mut rec)
        .map_err(|e| format!("Failed reading '{}': {}", path.display(), e))?
    {
        if rec.seq.len() < k {
            continue;
        }
        records += 1;
        if rec.seq.len() == k {
            if let Some(c) = encode_canonical_u128(&rec.seq) {
                set.insert(c);
            }
        } else {
            let rc_shift = 2 * (k - 1);
            let mut fwd = 0u128;
            let mut rc = 0u128;
            let mut run = 0usize;
            for &b in &rec.seq {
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
                    set.insert(fwd.min(rc));
                }
            }
        }
    }
    if set.is_empty() {
        return Err(format!("No valid {}-mer markers found in '{}'", k, path.display()));
    }
    Ok((set, records))
}

fn infer_marker_label(path: Option<&Path>, sys: SexSystem) -> (&'static str, &'static str) {
    if let Some(p) = path {
        let base = p
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        if base.contains("msk") {
            return ("MSK", "filename");
        }
        if base.contains("fsk") {
            return ("FSK", "filename");
        }
    }
    match sys {
        SexSystem::XY => ("MSK", "type"),
        SexSystem::ZW => ("FSK", "type"),
    }
}

fn pct(num: usize, den: usize) -> f64 {
    if den == 0 {
        0.0
    } else {
        (num as f64 / den as f64) * 100.0
    }
}

fn scan_samples(
    samples: &[SampleEntry],
    markers: &FxHashSet<u128>,
    k: usize,
    pool: &rayon::ThreadPool,
) -> Result<Vec<SampleScan>, String> {
    let marker_total = markers.len();
    let use_u64 = k <= 32;
    let markers_u64: Option<(FxHashSet<u64>, MarkerBloom)> = if use_u64 {
        let mut s = FxHashSet::with_capacity_and_hasher(markers.len(), Default::default());
        for &m in markers {
            s.insert(m as u64);
        }
        let bloom = MarkerBloom::from_u64(&s);
        Some((s, bloom))
    } else {
        None
    };

    let n_threads = pool.current_num_threads().max(1);
    let par_per_sample = samples.len() < n_threads && n_threads > 1;

    let scan_one = |entry: &SampleEntry| -> Result<SampleScan, String> {
        // Fast parallel 64-partition scan when fewer samples than threads on an indexed `.skd`
        if par_per_sample {
            if let Some((hdr, part_idx)) =
                read_skd_part_index(&entry.path).map_err(|e| e.to_string())?
            {
                if hdr.k as usize != k {
                    return Err(format!(
                        "K-mer size mismatch in '{}': file has k={}, expected k={}",
                        entry.path.display(),
                        hdr.k,
                        k
                    ));
                }
                if part_idx.num_parts > 1 {
                    let file = File::open(&entry.path)
                        .map_err(|e| format!("Failed opening '{}': {}", entry.path.display(), e))?;
                    let active: Vec<_> = part_idx
                        .entries
                        .iter()
                        .copied()
                        .filter(|e| e.count > 0)
                        .collect();
                    let detected: usize = pool.install(|| {
                        active
                            .par_iter()
                            .map(|&pe| -> Result<usize, String> {
                                let mut r = SkdPartReader::new(&file, &entry.path, pe, 64 * 1024)
                                    .map_err(|e| e.to_string())?;
                                let mut d = 0usize;
                                if let Some((ref m64, ref bloom)) = markers_u64 {
                                    while let Some((km, _)) =
                                        r.next_u64().map_err(|e| e.to_string())?
                                    {
                                        if bloom.might_contain_u64(km) && m64.contains(&km) {
                                            d += 1;
                                        }
                                    }
                                } else {
                                    while let Some((km, _)) =
                                        r.next_u128().map_err(|e| e.to_string())?
                                    {
                                        if markers.contains(&km) {
                                            d += 1;
                                        }
                                    }
                                }
                                Ok(d)
                            })
                            .try_reduce(|| 0usize, |a, b| Ok(a + b))
                    })?;
                    return Ok(SampleScan {
                        order: entry.order,
                        sample: entry.sample.clone(),
                        marker_detected: detected,
                        marker_ratio: pct(detected, marker_total),
                        assignment: String::new(),
                        confidence: String::new(),
                    });
                }
            }
        }

        let mut reader = SkdReader::open_checked(&entry.path, Some(k)).map_err(|e| e.to_string())?;
        let mut detected = 0usize;

        if let Some((ref m64, ref bloom)) = markers_u64 {
            while let Some((km, _cnt)) = reader
                .next_record_u64()
                .map_err(|e| format!("Read error in '{}': {}", entry.path.display(), e))?
            {
                if bloom.might_contain_u64(km) && m64.contains(&km) {
                    detected += 1;
                }
            }
        } else {
            while let Some((km, _cnt)) = reader
                .next_record()
                .map_err(|e| format!("Read error in '{}': {}", entry.path.display(), e))?
            {
                if markers.contains(&km) {
                    detected += 1;
                }
            }
        }

        Ok(SampleScan {
            order: entry.order,
            sample: entry.sample.clone(),
            marker_detected: detected,
            marker_ratio: pct(detected, marker_total),
            assignment: String::new(),
            confidence: String::new(),
        })
    };

    if par_per_sample {
        samples.iter().map(scan_one).collect()
    } else {
        pool.install(|| samples.par_iter().map(scan_one).collect())
    }
}

fn build_classification_model(values: &[f64]) -> Result<ClassificationModel, String> {
    if values.is_empty() {
        return Err("No marker-ratio values available for classification".to_string());
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let score_min = sorted[0];
    let score_max = sorted[sorted.len() - 1];

    if sorted.len() < 2 {
        return Ok(ClassificationModel {
            method: "fixed signal rule".into(),
            threshold: None,
            largest_gap: 0.0,
            gap_low: None,
            gap_high: None,
            separation: "one sample".into(),
            warning: "Only one sample was provided; largest-gap clustering is not possible. Fixed high/low marker signal rule was used.".into(),
        });
    }

    let mut best_gap = -1.0f64;
    let mut best_low = sorted[0];
    let mut best_high = sorted[1];
    for w in sorted.windows(2) {
        let gap = w[1] - w[0];
        if gap > best_gap {
            best_gap = gap;
            best_low = w[0];
            best_high = w[1];
        }
    }

    let threshold = (best_low + best_high) / 2.0;
    let has_low = score_min <= 20.0;
    let has_high = score_max >= 80.0;
    if best_gap >= 20.0 && has_low && has_high {
        let (sep, warn) = if best_gap >= 50.0 {
            ("strong", "")
        } else {
            (
                "moderate",
                "MSK/FSK-ratio separation is moderate; inspect the result manually.",
            )
        };
        return Ok(ClassificationModel {
            method: "largest gap clustering".into(),
            threshold: Some(threshold),
            largest_gap: best_gap,
            gap_low: Some(best_low),
            gap_high: Some(best_high),
            separation: sep.into(),
            warning: warn.into(),
        });
    }

    let (sep, warn) = if score_min >= 80.0 {
        (
            "single high-signal group",
            "All samples have high MSK/FSK signal; fixed signal rule was used instead of forcing two clusters.",
        )
    } else if score_max <= 20.0 {
        (
            "single low-signal group",
            "All samples have low MSK/FSK signal; fixed signal rule was used instead of forcing two clusters.",
        )
    } else {
        (
            "no clear separation",
            "MSK/FSK-ratio separation is weak or incomplete; fixed signal rule was used and intermediate samples are ambiguous.",
        )
    };

    Ok(ClassificationModel {
        method: "fixed signal rule".into(),
        threshold: None,
        largest_gap: best_gap,
        gap_low: Some(best_low),
        gap_high: Some(best_high),
        separation: sep.into(),
        warning: warn.into(),
    })
}

fn assign_sex(score: f64, sys: SexSystem, model: &ClassificationModel) -> &'static str {
    if model.method == "largest gap clustering" {
        if let Some(thr) = model.threshold {
            return if score >= thr {
                sys.high_signal_sex()
            } else {
                sys.low_signal_sex()
            };
        }
    }
    if score >= 80.0 {
        sys.high_signal_sex()
    } else if score <= 20.0 {
        sys.low_signal_sex()
    } else {
        "ambiguous"
    }
}

fn confidence_for_ratio(score: f64, model: &ClassificationModel) -> &'static str {
    if model.method == "largest gap clustering" {
        return match model.separation.as_str() {
            "strong" => "high",
            "moderate" => "medium",
            _ => "low",
        };
    }
    if score > 20.0 && score < 80.0 {
        return "low";
    }
    match model.separation.as_str() {
        "one sample" => "medium",
        "single high-signal group" | "single low-signal group" => "high",
        _ => "medium",
    }
}

fn fmt_opt_pct(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{:.4}%", x),
        _ => "NA".into(),
    }
}

fn write_assign_report(
    out_path: &Path,
    sys: SexSystem,
    marker_label: &str,
    marker_source: &str,
    marker_total: usize,
    results: &[SampleScan],
    model: &ClassificationModel,
) -> Result<(), String> {
    let mut sorted_res = results.to_vec();
    sorted_res.sort_by_key(|r| r.order);

    let score_min = sorted_res
        .iter()
        .map(|r| r.marker_ratio)
        .fold(f64::INFINITY, f64::min);
    let score_max = sorted_res
        .iter()
        .map(|r| r.marker_ratio)
        .fold(f64::NEG_INFINITY, f64::max);

    let mut w = BufWriter::new(File::create(out_path).map_err(|e| e.to_string())?);
    writeln!(w, "SEXmer assign result\n").map_err(|e| e.to_string())?;
    writeln!(w, "Classification model").map_err(|e| e.to_string())?;
    writeln!(w, "Method : {}", model.method).map_err(|e| e.to_string())?;
    writeln!(w, "Score used : {} ratio (%)", marker_label).map_err(|e| e.to_string())?;
    writeln!(
        w,
        "{}-ratio minimum : {:.4}%",
        marker_label,
        if score_min.is_finite() { score_min } else { 0.0 }
    )
    .map_err(|e| e.to_string())?;
    writeln!(
        w,
        "{}-ratio maximum : {:.4}%",
        marker_label,
        if score_max.is_finite() { score_max } else { 0.0 }
    )
    .map_err(|e| e.to_string())?;
    writeln!(w, "Gap lower value : {}", fmt_opt_pct(model.gap_low)).map_err(|e| e.to_string())?;
    writeln!(w, "Gap upper value : {}", fmt_opt_pct(model.gap_high)).map_err(|e| e.to_string())?;
    writeln!(w, "Largest gap : {:.4}%", model.largest_gap).map_err(|e| e.to_string())?;
    writeln!(w, "Separation : {}", model.separation).map_err(|e| e.to_string())?;
    if !model.warning.is_empty() {
        writeln!(w, "Warning : {}", model.warning).map_err(|e| e.to_string())?;
    }
    writeln!(w).map_err(|e| e.to_string())?;

    writeln!(
        w,
        "sample\tassignment\tconfidence\t{}_detected\t{}_total\t{}_ratio(%)",
        marker_label, marker_label, marker_label
    )
    .map_err(|e| e.to_string())?;
    for r in &sorted_res {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}",
            r.sample, r.assignment, r.confidence, r.marker_detected, marker_total, r.marker_ratio
        )
        .map_err(|e| e.to_string())?;
    }

    writeln!(w, "\nInterpretation notes").map_err(|e| e.to_string())?;
    if sys == SexSystem::XY {
        writeln!(
            w,
            "High {} ratio indicates male; low {} ratio indicates female.",
            marker_label, marker_label
        )
        .map_err(|e| e.to_string())?;
    } else {
        writeln!(
            w,
            "High {} ratio indicates female; low {} ratio indicates male.",
            marker_label, marker_label
        )
        .map_err(|e| e.to_string())?;
    }
    writeln!(w, "Assignment is based on {} ratio (%) only.", marker_label)
        .map_err(|e| e.to_string())?;
    writeln!(
        w,
        "Largest-gap clustering is used only when both low-ratio and high-ratio groups are clear."
    )
    .map_err(|e| e.to_string())?;
    writeln!(
        w,
        "Fixed signal rule: high ratio >= 80%, low ratio <= 20%, intermediate = ambiguous."
    )
    .map_err(|e| e.to_string())?;
    if marker_source == "type" {
        writeln!(
            w,
            "Marker label was inferred from --type {}; use MSK naming for XY or FSK naming for ZW to make it explicit.",
            sys.as_str()
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

#[derive(Clone)]
struct SicRoundRec {
    ratio: String,
    pseudo_label: String,
    action: String,
}

#[derive(Clone)]
struct SicRoundSummary {
    round: usize,
    male_count: usize,
    female_count: usize,
    largest_gap: f64,
    added_sample: String,
    pseudo_label: String,
    stop_reason: String,
}

fn select_sic_candidate(
    pending: &[SampleEntry],
    latest: &FxHashMap<usize, f64>,
    target_sex: &str,
    sys: SexSystem,
) -> Option<SampleEntry> {
    if pending.is_empty() {
        return None;
    }
    let high_sex = sys.high_signal_sex();
    if target_sex == high_sex {
        let best = pending
            .iter()
            .max_by(|a, b| {
                latest
                    .get(&a.order)
                    .copied()
                    .unwrap_or(-1.0)
                    .total_cmp(&latest.get(&b.order).copied().unwrap_or(-1.0))
                    .then_with(|| b.order.cmp(&a.order))
            })?
            .clone();
        if latest.get(&best.order).copied().unwrap_or(0.0) <= 20.0 {
            return None;
        }
        Some(best)
    } else {
        let best = pending
            .iter()
            .min_by(|a, b| {
                latest
                    .get(&a.order)
                    .copied()
                    .unwrap_or(101.0)
                    .total_cmp(&latest.get(&b.order).copied().unwrap_or(101.0))
                    .then_with(|| a.order.cmp(&b.order))
            })?
            .clone();
        if latest.get(&best.order).copied().unwrap_or(100.0) >= 80.0 {
            return None;
        }
        Some(best)
    }
}

#[allow(clippy::too_many_arguments)]
fn write_sic_report(
    out_path: &Path,
    marker_label: &str,
    male_orig: &[SampleEntry],
    female_orig: &[SampleEntry],
    known_final: &FxHashMap<usize, f64>,
    unknown_orig: &[SampleEntry],
    round_records: &FxHashMap<usize, Vec<SicRoundRec>>,
    round_summaries: &[SicRoundSummary],
    final_results: &[SampleScan],
) -> Result<(), String> {
    let final_sex: FxHashMap<usize, &str> = final_results
        .iter()
        .map(|r| (r.order, r.assignment.as_str()))
        .collect();
    let max_round = round_records.values().map(|v| v.len()).max().unwrap_or(0);

    let mut w = BufWriter::new(File::create(out_path).map_err(|e| e.to_string())?);
    writeln!(w, "Known sample").map_err(|e| e.to_string())?;
    writeln!(w, "file_name\tsample\t{}_ratio(%)\tsex", marker_label).map_err(|e| e.to_string())?;
    for s in male_orig {
        let ratio = known_final
            .get(&s.order)
            .map(|v| format!("{:.4}", v))
            .unwrap_or_else(|| "NA".into());
        writeln!(w, "{}\t{}\t{}\tmale", s.path.display(), s.sample, ratio)
            .map_err(|e| e.to_string())?;
    }
    for s in female_orig {
        let ratio = known_final
            .get(&s.order)
            .map(|v| format!("{:.4}", v))
            .unwrap_or_else(|| "NA".into());
        writeln!(w, "{}\t{}\t{}\tfemale", s.path.display(), s.sample, ratio)
            .map_err(|e| e.to_string())?;
    }

    writeln!(w, "\nUnknown sample").map_err(|e| e.to_string())?;
    write!(w, "file_name\tsample").map_err(|e| e.to_string())?;
    for i in 1..=max_round {
        write!(
            w,
            "\tround{}_{}_ratio(%)\tround{}_pseudo_label\tround{}_action",
            i, marker_label, i, i
        )
        .map_err(|e| e.to_string())?;
    }
    writeln!(w, "\tfinal_sex").map_err(|e| e.to_string())?;

    for s in unknown_orig {
        write!(w, "{}\t{}", s.path.display(), s.sample).map_err(|e| e.to_string())?;
        let recs = round_records.get(&s.order);
        for i in 0..max_round {
            if let Some(r) = recs.and_then(|v| v.get(i)) {
                write!(w, "\t{}\t{}\t{}", r.ratio, r.pseudo_label, r.action)
                    .map_err(|e| e.to_string())?;
            } else {
                write!(w, "\tNA\tNA\tNA").map_err(|e| e.to_string())?;
            }
        }
        let fsex = final_sex.get(&s.order).copied().unwrap_or("NA");
        writeln!(w, "\t{}", fsex).map_err(|e| e.to_string())?;
    }

    writeln!(w, "\nRound summary").map_err(|e| e.to_string())?;
    writeln!(
        w,
        "round\tmale_count\tfemale_count\tmarker_type\tlargest_gap(%)\tadded_sample\tpseudo_label\tstop_reason"
    )
    .map_err(|e| e.to_string())?;
    for rs in round_summaries {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}",
            rs.round,
            rs.male_count,
            rs.female_count,
            marker_label,
            rs.largest_gap,
            rs.added_sample,
            rs.pseudo_label,
            rs.stop_reason
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn run_assign(cfg: &AssignConfig, logger: &Logger) -> Result<AssignResult, String> {
    if cfg.inputs.is_empty() {
        return Err("At least one unknown k-mer file (-i/--input) is required".to_string());
    }
    for p in &cfg.inputs {
        if !p.exists() {
            return Err(format!("Input file not found: {}", p.display()));
        }
    }
    if cfg.sic {
        if cfg.known_male.is_empty() || cfg.known_female.is_empty() {
            return Err("SIC mode (--sic) requires both -m/--male and -f/--female files".to_string());
        }
        for p in cfg.known_male.iter().chain(cfg.known_female.iter()) {
            if !p.exists() {
                return Err(format!("Known reference file not found: {}", p.display()));
            }
        }
    } else if cfg.markers.is_none() {
        return Err("Standard assign mode requires a marker FASTA file (<markers.fa>)".to_string());
    }
    if let Some(ref mp) = cfg.markers {
        if !mp.exists() {
            return Err(format!("Marker FASTA not found: {}", mp.display()));
        }
    }

    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("Failed creating output dir '{}': {}", cfg.outdir.display(), e))?;

    let k = match cfg.k {
        Some(v) => v,
        None => detect_k_from_skd(&cfg.inputs[0]).map_err(|e| e.to_string())?,
    };
    if k == 0 || k > 63 {
        return Err(format!("K-mer size must be 1..=63, got {}", k));
    }

    let names: Vec<String> = match &cfg.sample_names {
        Some(v) => {
            if v.len() != cfg.inputs.len() {
                return Err(format!(
                    "Number of --sample names ({}) must match --input files ({})",
                    v.len(),
                    cfg.inputs.len()
                ));
            }
            v.clone()
        }
        None => cfg.inputs.iter().map(|p| derive_sample_name(p)).collect(),
    };

    let unknown_entries: Vec<SampleEntry> = cfg
        .inputs
        .iter()
        .enumerate()
        .map(|(i, p)| SampleEntry {
            order: i,
            sample: names[i].clone(),
            path: p.clone(),
        })
        .collect();

    {
        let mut seen_names: FxHashSet<&str> = FxHashSet::default();
        for e in &unknown_entries {
            if !seen_names.insert(e.sample.as_str()) {
                logger.warn(&format!(
                    "Duplicate unknown sample name '{}' detected; consider passing distinct names via --sample",
                    e.sample
                ));
                break;
            }
        }
    }

    let pool = build_thread_pool(cfg.threads)?;
    let report_path = cfg.outdir.join(format!("{}.assign.txt", cfg.prefix));

    logger.info(&format!(
        "SEXmer assign started | type={} | k={} | samples={} | sic={} | threads={}",
        cfg.sex_system.as_str(),
        k,
        unknown_entries.len(),
        cfg.sic,
        cfg.threads
    ));

    if !cfg.sic {
        let marker_path = cfg.markers.as_ref().unwrap();
        let (marker_label, marker_source) = infer_marker_label(Some(marker_path), cfg.sex_system);
        if marker_source == "type" {
            logger.warn(&format!(
                "Marker type not detected from filename; using {} for {} system",
                marker_label,
                cfg.sex_system.as_str()
            ));
        }
        let (markers, rec_cnt) = load_marker_kmers(marker_path, k)?;
        logger.info(&format!(
            "Marker index built | label={} | records={} | unique_canonical_kmers={}",
            marker_label,
            fmt_commas(rec_cnt as u64),
            fmt_commas(markers.len() as u64)
        ));

        let mut results = scan_samples(&unknown_entries, &markers, k, &pool)?;
        let scores: Vec<f64> = results.iter().map(|r| r.marker_ratio).collect();
        let model = build_classification_model(&scores)?;
        for r in &mut results {
            r.assignment = assign_sex(r.marker_ratio, cfg.sex_system, &model).into();
            r.confidence = confidence_for_ratio(r.marker_ratio, &model).into();
        }
        if !model.warning.is_empty() {
            logger.warn(&model.warning);
        }

        write_assign_report(
            &report_path,
            cfg.sex_system,
            marker_label,
            marker_source,
            markers.len(),
            &results,
            &model,
        )?;
        logger.output(&format!("Assignment report written to: {}", report_path.display()));
        logger.info(&format!(
            "SEXmer assign complete | method={} | largest_gap={:.2}% | separation={} | elapsed={:.1} s",
            model.method,
            model.largest_gap,
            model.separation,
            logger.elapsed_secs()
        ));
        return Ok(AssignResult {
            report_path,
            sic_report_path: None,
        });
    }

    // SIC MODE
    let marker_label = if cfg.sex_system == SexSystem::XY {
        "MSK"
    } else {
        "FSK"
    };
    let male_orig: Vec<SampleEntry> = cfg
        .known_male
        .iter()
        .enumerate()
        .map(|(i, p)| SampleEntry {
            order: i,
            sample: derive_sample_name(p),
            path: p.clone(),
        })
        .collect();
    let male_len = male_orig.len();
    let female_orig: Vec<SampleEntry> = cfg
        .known_female
        .iter()
        .enumerate()
        .map(|(i, p)| SampleEntry {
            order: male_len + i,
            sample: derive_sample_name(p),
            path: p.clone(),
        })
        .collect();

    let mut male_cur = male_orig.clone();
    let mut female_cur = female_orig.clone();
    let mut pending = unknown_entries.clone();
    let mut round_records: FxHashMap<usize, Vec<SicRoundRec>> = unknown_entries
        .iter()
        .map(|s| (s.order, Vec::new()))
        .collect();
    let mut round_summaries: Vec<SicRoundSummary> = Vec::new();

    let mut best_gap = -1.0f64;
    let mut no_improve = 0usize;
    let mut decision_markers: FxHashSet<u128> = FxHashSet::default();
    let mut markers_need_refresh = true;
    let mut stop_reason = "max_iteration_reached";

    for iteration in 1..=SIC_MAX_ITER {
        if iteration == 1 {
            if let Some(ref mp) = cfg.markers {
                let (m, _) = load_marker_kmers(mp, k)?;
                decision_markers = m;
                markers_need_refresh = false;
            }
        }
        if markers_need_refresh {
            let m_paths: Vec<PathBuf> = male_cur.iter().map(|s| s.path.clone()).collect();
            let f_paths: Vec<PathBuf> = female_cur.iter().map(|s| s.path.clone()).collect();
            let (msk, fsk) = scan_markers_only(
                &m_paths,
                &f_paths,
                k,
                SIC_MIN_COUNT,
                SIC_MAX_COUNT,
                cfg.threads,
            )?;
            decision_markers = if cfg.sex_system == SexSystem::XY {
                msk
            } else {
                fsk
            };
            markers_need_refresh = false;
        }

        if decision_markers.is_empty() {
            return Err(format!(
                "No {} markers available in SIC round {}",
                marker_label, iteration
            ));
        }

        if pending.is_empty() {
            stop_reason = "no_remaining_unknown";
            let res = scan_samples(&unknown_entries, &decision_markers, k, &pool)?;
            let scores: Vec<f64> = res.iter().map(|r| r.marker_ratio).collect();
            let model = build_classification_model(&scores)?;
            round_summaries.push(SicRoundSummary {
                round: iteration,
                male_count: male_cur.len(),
                female_count: female_cur.len(),
                largest_gap: model.largest_gap,
                added_sample: "NA".into(),
                pseudo_label: "NA".into(),
                stop_reason: stop_reason.into(),
            });
            break;
        }

        let scanned = scan_samples(&pending, &decision_markers, k, &pool)?;
        let latest: FxHashMap<usize, f64> = scanned
            .iter()
            .map(|r| (r.order, r.marker_ratio))
            .collect();
        let model_scores: Vec<f64> = if scanned.len() >= 2 {
            scanned.iter().map(|r| r.marker_ratio).collect()
        } else {
            scan_samples(&unknown_entries, &decision_markers, k, &pool)?
                .iter()
                .map(|r| r.marker_ratio)
                .collect()
        };
        let model = build_classification_model(&model_scores)?;
        let largest_gap = model.largest_gap;
        if largest_gap > best_gap {
            best_gap = largest_gap;
            no_improve = 0;
        } else {
            no_improve += 1;
        }

        logger.info(&format!(
            "SIC round {} | refs={}M/{}F | markers={} | remaining={} | largest_gap={:.2}%",
            iteration,
            male_cur.len(),
            female_cur.len(),
            fmt_commas(decision_markers.len() as u64),
            pending.len(),
            largest_gap
        ));

        let scanned_orders: FxHashSet<usize> = scanned.iter().map(|r| r.order).collect();
        for r in &scanned {
            round_records.entry(r.order).or_default().push(SicRoundRec {
                ratio: format!("{:.4}", r.marker_ratio),
                pseudo_label: "NA".into(),
                action: "pending".into(),
            });
        }
        for s in &unknown_entries {
            if !scanned_orders.contains(&s.order) {
                if let Some(v) = round_records.get_mut(&s.order) {
                    if !v.is_empty() {
                        v.push(SicRoundRec {
                            ratio: "NA".into(),
                            pseudo_label: "NA".into(),
                            action: "reference".into(),
                        });
                    }
                }
            }
        }

        let need_male = male_cur.len() < SIC_MIN_REF;
        let need_female = female_cur.len() < SIC_MIN_REF;

        let done_reason = if !need_male && !need_female && largest_gap >= SIC_STRONG_GAP {
            Some("minimum_reference_and_strong_gap_reached")
        } else if male_cur.len() >= SIC_TARGET_REF && female_cur.len() >= SIC_TARGET_REF {
            Some("target_reference_reached")
        } else if no_improve >= SIC_PATIENCE {
            Some("no_largest_gap_improvement")
        } else {
            None
        };

        if let Some(reason) = done_reason {
            stop_reason = reason;
            round_summaries.push(SicRoundSummary {
                round: iteration,
                male_count: male_cur.len(),
                female_count: female_cur.len(),
                largest_gap,
                added_sample: "NA".into(),
                pseudo_label: "NA".into(),
                stop_reason: reason.into(),
            });
            break;
        }

        let targets: Vec<&str> = if need_male && need_female {
            vec!["male", "female"]
        } else if need_male {
            vec!["male"]
        } else if need_female {
            vec!["female"]
        } else if male_cur.len() < female_cur.len() {
            vec!["male"]
        } else if female_cur.len() < male_cur.len() {
            vec!["female"]
        } else {
            stop_reason = "reference_size_sufficient";
            round_summaries.push(SicRoundSummary {
                round: iteration,
                male_count: male_cur.len(),
                female_count: female_cur.len(),
                largest_gap,
                added_sample: "NA".into(),
                pseudo_label: "NA".into(),
                stop_reason: stop_reason.into(),
            });
            break;
        };

        let mut added_samples = Vec::new();
        let mut added_labels = Vec::new();
        for target in targets {
            if let Some(cand) = select_sic_candidate(&pending, &latest, target, cfg.sex_system) {
                pending.retain(|x| x.order != cand.order);
                if target == "male" {
                    male_cur.push(cand.clone());
                } else {
                    female_cur.push(cand.clone());
                }
                if let Some(v) = round_records.get_mut(&cand.order) {
                    if let Some(last) = v.last_mut() {
                        last.pseudo_label = target.into();
                        last.action = "added_to_known".into();
                    }
                }
                added_samples.push(cand.sample);
                added_labels.push(target.to_string());
            }
        }

        if added_samples.is_empty() {
            stop_reason = "no_confident_pseudo_label";
            round_summaries.push(SicRoundSummary {
                round: iteration,
                male_count: male_cur.len(),
                female_count: female_cur.len(),
                largest_gap,
                added_sample: "NA".into(),
                pseudo_label: "NA".into(),
                stop_reason: stop_reason.into(),
            });
            break;
        }

        round_summaries.push(SicRoundSummary {
            round: iteration,
            male_count: male_cur.len(),
            female_count: female_cur.len(),
            largest_gap,
            added_sample: added_samples.join(","),
            pseudo_label: added_labels.join(","),
            stop_reason: "continue".into(),
        });
        markers_need_refresh = true;
    }

    if markers_need_refresh {
        let m_paths: Vec<PathBuf> = male_cur.iter().map(|s| s.path.clone()).collect();
        let f_paths: Vec<PathBuf> = female_cur.iter().map(|s| s.path.clone()).collect();
        let (msk, fsk) = scan_markers_only(
            &m_paths,
            &f_paths,
            k,
            SIC_MIN_COUNT,
            SIC_MAX_COUNT,
            cfg.threads,
        )?;
        let refreshed = if cfg.sex_system == SexSystem::XY {
            msk
        } else {
            fsk
        };
        if !refreshed.is_empty() {
            decision_markers = refreshed;
        }
    }

    let mut final_results = scan_samples(&unknown_entries, &decision_markers, k, &pool)?;
    let final_scores: Vec<f64> = final_results.iter().map(|r| r.marker_ratio).collect();
    let final_model = build_classification_model(&final_scores)?;
    for r in &mut final_results {
        r.assignment = assign_sex(r.marker_ratio, cfg.sex_system, &final_model).into();
        r.confidence = confidence_for_ratio(r.marker_ratio, &final_model).into();
    }

    write_assign_report(
        &report_path,
        cfg.sex_system,
        marker_label,
        "SIC",
        decision_markers.len(),
        &final_results,
        &final_model,
    )?;

    let mut known_all = male_orig.clone();
    known_all.extend(female_orig.iter().cloned());
    let known_scan = scan_samples(&known_all, &decision_markers, k, &pool)?;
    let known_final: FxHashMap<usize, f64> = known_scan
        .into_iter()
        .map(|r| (r.order, r.marker_ratio))
        .collect();

    let sic_report_path = cfg.outdir.join(format!("{}.SIC.report.txt", cfg.prefix));
    write_sic_report(
        &sic_report_path,
        marker_label,
        &male_orig,
        &female_orig,
        &known_final,
        &unknown_entries,
        &round_records,
        &round_summaries,
        &final_results,
    )?;

    logger.output(&format!("Assignment report written to: {}", report_path.display()));
    logger.output(&format!("SIC report written to: {}", sic_report_path.display()));
    logger.info(&format!(
        "SEXmer assign (SIC) complete | stop_reason={} | final_markers={} | largest_gap={:.2}% | elapsed={:.1} s",
        stop_reason,
        fmt_commas(decision_markers.len() as u64),
        final_model.largest_gap,
        logger.elapsed_secs()
    ));

    Ok(AssignResult {
        report_path,
        sic_report_path: Some(sic_report_path),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_assign_standard_skd_and_rejects_non_skd() {
        use crate::kmer::encode_canonical_u128;
        use crate::skd::SkdWriter;

        let dir = std::env::temp_dir().join(format!("sexmer_assign_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let markers = dir.join("test.MSK.fa");
        fs::write(&markers, ">m1\nAAAAAAAAC\n>m2\nAAAAAAAAG\n").unwrap();

        let u1 = dir.join("u1.kmers.skd");
        {
            let mut w = SkdWriter::create(&u1, 9, 3, "").unwrap();
            let mut kmers = vec![
                encode_canonical_u128(b"AAAAAAAAC").unwrap(),
                encode_canonical_u128(b"AAAAAAAAG").unwrap(),
            ];
            kmers.sort_unstable();
            for km in kmers {
                w.write_kmer(km, 5).unwrap();
            }
            w.finish().unwrap();
        }
        let u2 = dir.join("u2.kmers.skd");
        {
            let mut w = SkdWriter::create(&u2, 9, 3, "").unwrap();
            w.write_kmer(encode_canonical_u128(b"CCCCCCCCC").unwrap(), 10)
                .unwrap();
            w.finish().unwrap();
        }

        let logger = Logger::new_stderr_only();
        let res = run_assign(
            &AssignConfig {
                markers: Some(markers.clone()),
                inputs: vec![u1, u2],
                sample_names: Some(vec!["S1".into(), "S2".into()]),
                sex_system: SexSystem::XY,
                sic: false,
                known_male: vec![],
                known_female: vec![],
                prefix: "test".into(),
                outdir: dir.clone(),
                k: None,
                threads: 2,
            },
            &logger,
        )
        .unwrap();

        let report = fs::read_to_string(&res.report_path).unwrap();
        assert!(report.contains("S1\tmale\thigh\t2\t2\t100.0000"));
        assert!(report.contains("S2\tfemale\thigh\t0\t2\t0.0000"));

        // Passing a non-.skd text file must fail with a clear error message
        let legacy = dir.join("bad.dump");
        fs::write(&legacy, "AAAAAAAAC\t5\n").unwrap();
        let err = run_assign(
            &AssignConfig {
                markers: Some(markers),
                inputs: vec![legacy],
                sample_names: None,
                sex_system: SexSystem::XY,
                sic: false,
                known_male: vec![],
                known_female: vec![],
                prefix: "bad".into(),
                outdir: dir.clone(),
                k: None,
                threads: 1,
            },
            &logger,
        )
        .unwrap_err();
        assert!(err.contains("not a valid SEXmer .skd file"), "{}", err);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_assign_sic_iterative_convergence() {
        use crate::kmer::encode_dna_u128;
        use crate::skd::SkdWriter;

        let dir = std::env::temp_dir().join(format!("sexmer_sic_ut_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        // Synthetic ZW system: shared autosomal k-mers + true W-linked FSK k-mers + individual noise
        let shared = [
            "AAAAAAAAAAAAAAAAAAAAA",
            "AAAAAAAAAAAAAAAAAAAAC",
            "AAAAAAAAAAAAAAAAAAAAG",
        ];
        let true_fsk = [
            "CCCCCCCCCCCCCCCCCCCCC",
            "CCCCCCCCCCCCCCCCCCCCA",
            "CCCCCCCCCCCCCCCCCCCCG",
            "CCCCCCCCCCCCCCCCCCCCT",
        ];

        let write_sample = |name: &str, is_female: bool, noise_kmer: &str| -> PathBuf {
            let p = dir.join(format!("{}.kmers.skd", name));
            let mut items: Vec<(u128, u32)> = Vec::new();
            for s in &shared {
                items.push((encode_dna_u128(s.as_bytes()).unwrap(), 10));
            }
            if is_female {
                for s in &true_fsk {
                    items.push((encode_dna_u128(s.as_bytes()).unwrap(), 8));
                }
            }
            items.push((encode_dna_u128(noise_kmer.as_bytes()).unwrap(), 6));
            items.sort_unstable_by_key(|&(k, _)| k);
            items.dedup_by_key(|x| x.0);
            let mut w = SkdWriter::create(&p, 21, 3, "").unwrap();
            for (k, c) in items {
                w.write_kmer(k, c).unwrap();
            }
            w.finish().unwrap();
            p
        };

        let known_m = vec![
            write_sample("KM1", false, "GGGGGGGGGGGGGGGGGGGGA"),
            write_sample("KM2", false, "GGGGGGGGGGGGGGGGGGGGC"),
        ];
        let known_f = vec![
            write_sample("KF1", true, "GGGGGGGGGGGGGGGGGGGGG"),
            write_sample("KF2", true, "GGGGGGGGGGGGGGGGGGGGT"),
        ];
        let unknowns = vec![
            write_sample("U_F1", true, "GGGGGGGGGGGGGGGGGGGAA"),
            write_sample("U_M1", false, "GGGGGGGGGGGGGGGGGGGAC"),
            write_sample("U_F2", true, "GGGGGGGGGGGGGGGGGGGAG"),
            write_sample("U_M2", false, "GGGGGGGGGGGGGGGGGGGAT"),
        ];

        let logger = Logger::new_stderr_only();
        let res = run_assign(
            &AssignConfig {
                markers: None,
                inputs: unknowns,
                sample_names: None,
                sex_system: SexSystem::ZW,
                sic: true,
                known_male: known_m,
                known_female: known_f,
                prefix: "sic_test".into(),
                outdir: dir.clone(),
                k: None,
                threads: 2,
            },
            &logger,
        )
        .unwrap();

        let report = fs::read_to_string(&res.report_path).unwrap();
        assert!(report.contains("U_F1\tfemale\thigh\t4\t4\t100.0000"), "{}", report);
        assert!(report.contains("U_M1\tmale\thigh\t0\t4\t0.0000"), "{}", report);
        assert!(report.contains("U_F2\tfemale\thigh\t4\t4\t100.0000"), "{}", report);
        assert!(report.contains("U_M2\tmale\thigh\t0\t4\t0.0000"), "{}", report);

        let sic_report = fs::read_to_string(res.sic_report_path.unwrap()).unwrap();
        assert!(sic_report.contains("Known sample"));
        assert!(sic_report.contains("Unknown sample"));
        assert!(sic_report.contains("Round summary"));
        assert!(sic_report.contains("added_to_known"));

        let _ = fs::remove_dir_all(&dir);
    }
}
