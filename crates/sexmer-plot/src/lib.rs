//! Pure-Rust hybrid SVG figure generator for SEXmer v2.0.0.
//!
//! Follows `dede.software.md` publication standards:
//! - Pure editable vector SVG (`<text>`, `<line>`, `<rect>`, `<circle>` legend markers)
//! - High-resolution `600 DPI` lossless raster layer (`<image href="data:image/png;base64,..."/>`)
//!   exclusively for dense scatter points and smooth density heatmaps (no separate PNG files!)
//! - Nature physical units: compact `sexplot` (`98 × 48 mm`), compact `abundance` (`106 × 55 mm`,
//!   bottom legend), and dominant **3U** `manhattan` (`135 × 56 mm`, centered non-overlapping chr labels).

mod raster;

use raster::{blues_colormap, gaussian_blur_2d, RgbaCanvas};
use sexmer_core::map::ManhattanData;
use sexmer_core::scan::{KmerCategory, ScanPlotData};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

const MM_TO_PT: f64 = 72.0 / 25.4;
const RASTER_DPI: f64 = 600.0;
const PT_TO_PX: f64 = RASTER_DPI / 72.0;

const FONT_STACK: &str = "Arial, Helvetica, Liberation Sans, DejaVu Sans";
const TEXT_COLOR: &str = "#27343C";
const SPINE_COLOR: &str = "#000000";

const COL_MSK: (u8, u8, u8) = (0x0e, 0x61, 0x6d);
const COL_FSK: (u8, u8, u8) = (0xf7, 0x6e, 0x68);
const COL_MBK: (u8, u8, u8) = (0xfe, 0xc4, 0x4a);
const COL_FBK: (u8, u8, u8) = (0x14, 0x97, 0xa5);
const COL_NEU: (u8, u8, u8) = (0xdd, 0xdd, 0xdd);
const COL_DARK: (u8, u8, u8) = (0x27, 0x34, 0x3c);

const MANHATTAN_COLORS: [(u8, u8, u8); 4] = [
    (0x0e, 0x61, 0x6d), // #0e616d
    (0xff, 0xc3, 0x48), // #ffc348
    (0x14, 0x97, 0xa5), // #1497a5
    (0xf7, 0x6e, 0x68), // #f76e68
];

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}

fn fmt_num(n: f64) -> String {
    if n >= 1_000_000.0 {
        let v = n / 1_000_000.0;
        if (v - v.round()).abs() < 1e-6 {
            format!("{:.0}M", v)
        } else {
            format!("{:.2}M", v)
        }
    } else if n >= 1_000.0 {
        let v = n / 1_000.0;
        if (v - v.round()).abs() < 1e-6 {
            format!("{:.0}K", v)
        } else {
            format!("{:.1}K", v)
        }
    } else if (n - n.round()).abs() < 1e-6 {
        format!("{}", n.round() as i64)
    } else {
        let s = format!("{:.2}", n);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn nice_upper(max_val: f64) -> f64 {
    if !max_val.is_finite() || max_val <= 0.0 {
        return 10.0;
    }
    let exp = max_val.log10().floor();
    let pow10 = 10.0f64.powf(exp);
    let frac = max_val / pow10;
    for &nf in &[1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0] {
        if frac <= nf {
            return nf * pow10;
        }
    }
    10.0 * pow10
}

fn nice_ticks(upper: f64, nbins: usize) -> Vec<f64> {
    if !upper.is_finite() || upper <= 0.0 {
        return vec![0.0, 1.0];
    }
    let raw_step = upper / (nbins.max(1) as f64);
    let exp = raw_step.log10().floor();
    let pow10 = 10.0f64.powf(exp);
    let frac = raw_step / pow10;
    let mut step = 10.0 * pow10;
    for &nf in &[1.0, 2.0, 2.5, 5.0, 10.0] {
        if frac <= nf {
            step = nf * pow10;
            break;
        }
    }
    let mut ticks = Vec::new();
    let mut v = 0.0;
    while v < upper - 1e-9 {
        ticks.push((v * 1e8).round() / 1e8);
        v += step;
    }
    if ticks.is_empty() {
        ticks.push(0.0);
    }
    if ticks.len() > 1 && (upper - *ticks.last().unwrap()) < 0.35 * step {
        *ticks.last_mut().unwrap() = upper;
    } else if *ticks.last().unwrap() < upper - 1e-9 {
        ticks.push(upper);
    }
    ticks
}

fn write_svg_file(path: &Path, content: &str) -> Result<(), String> {
    let f = File::create(path)
        .map_err(|e| format!("Failed creating SVG '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(f);
    w.write_all(content.as_bytes())
        .map_err(|e| format!("Failed writing SVG '{}': {}", path.display(), e))?;
    w.flush()
        .map_err(|e| format!("Failed flushing SVG '{}': {}", path.display(), e))
}

fn svg_open(w_pt: f64, h_pt: f64) -> String {
    format!(
        r##"<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{w:.2}pt" height="{h:.2}pt" viewBox="0 0 {w:.2} {h:.2}">
  <rect x="0" y="0" width="{w:.2}" height="{h:.2}" fill="#FFFFFF"/>
"##,
        w = w_pt,
        h = h_pt
    )
}

/// Compute a clean scatter axis upper bound from the 99.95th percentile of positive counts
/// (with a floor of `min(max, 200)` so integer-count datasets never zoom into a coarse dot grid),
/// capped at 500 for standard cohorts (while still expanding if median depth exceeds 200).
/// Uses an O(1)-RAM 65,536-bin histogram + overflow vector so 10M+ k-mer cohorts allocate almost nothing.
fn sexplot_axis_upper(counts: &[u32]) -> f64 {
    let mut hist = vec![0u64; 65_536];
    let mut overflow: Vec<u32> = Vec::new();
    let mut total_pos = 0u64;
    let mut max_pos = 0u32;
    for &v in counts {
        if v == 0 {
            continue;
        }
        total_pos += 1;
        if v > max_pos {
            max_pos = v;
        }
        if (v as usize) < hist.len() {
            hist[v as usize] += 1;
        } else {
            overflow.push(v);
        }
    }
    if total_pos == 0 {
        return 10.0;
    }
    if !overflow.is_empty() {
        overflow.sort_unstable();
    }
    let nth = |target: u64| -> u32 {
        let mut acc = 0u64;
        for (val, &cnt) in hist.iter().enumerate() {
            acc += cnt;
            if acc > target {
                return val as u32;
            }
        }
        let rem = target.saturating_sub(acc) as usize;
        overflow
            .get(rem.min(overflow.len().saturating_sub(1)))
            .copied()
            .unwrap_or(65_535)
    };
    let p50 = nth(total_pos / 2);
    let p9995 = nth(((total_pos - 1) * 9995) / 10_000);
    let floor = (max_pos as f64).min(200.0);
    let cap = 500.0_f64.max((p50 as f64) * 2.5);
    nice_upper((p9995 as f64).max(floor).min(cap).max(1.0))
}

/// Render `<prefix>.sexplot.svg` (compact `98 × 48 mm`, square scatter + tight FSK/MSK barplot).
pub fn render_sexplot_svg(data: &ScanPlotData, out_path: &Path) -> Result<(), String> {
    let w_pt = 98.0 * MM_TO_PT;
    let h_pt = 48.0 * MM_TO_PT;

    // Left square scatter plot geometry (pt)
    let sx0 = 28.0;
    let sy0 = 8.0;
    let s_size = 104.0; // physically square (~36.7 mm)
    let sx1 = sx0 + s_size;
    let sy1 = sy0 + s_size;

    let axis_max =
        sexplot_axis_upper(&data.male_counts).max(sexplot_axis_upper(&data.female_counts));
    let xmax = axis_max;
    let ymax = axis_max;
    let pad_x = 0.04 * xmax;
    let pad_y = 0.04 * ymax;
    let x_lo = -pad_x;
    let x_hi = xmax + pad_x;
    let y_lo = -pad_y;
    let y_hi = ymax + pad_y;

    let map_sx = |v: f64| sx0 + (v - x_lo) / (x_hi - x_lo) * s_size;
    let map_sy = |v: f64| sy1 - (v - y_lo) / (y_hi - y_lo) * s_size;

    // 600 DPI raster canvas for scatter points (pixel-deduplicated hit cap makes 20M+ points render in <0.15s!)
    let cw = (s_size * PT_TO_PX).round() as usize;
    let ch = (s_size * PT_TO_PX).round() as usize;
    let mut canvas = RgbaCanvas::new_transparent(cw, ch);
    let mut seen = vec![0u8; cw * ch];

    let draw_order = [
        (KmerCategory::Neutral, COL_NEU, 0.35f32, 0.90f64, 12u8),
        (KmerCategory::Mbk, COL_MBK, 0.80f32, 1.05f64, 6u8),
        (KmerCategory::Fbk, COL_FBK, 0.80f32, 1.05f64, 6u8),
        (KmerCategory::Msk, COL_MSK, 0.85f32, 1.15f64, 6u8),
        (KmerCategory::Fsk, COL_FSK, 0.85f32, 1.15f64, 6u8),
    ];

    let inv_x = (cw as f64) / (x_hi - x_lo);
    let inv_y = (ch as f64) / (y_hi - y_lo);

    for &(cat, rgb, alpha, rad_pt, hit_cap) in &draw_order {
        seen.fill(0);
        let rad_px = rad_pt * PT_TO_PX;
        for i in 0..data.categories.len() {
            if data.categories[i] != cat {
                continue;
            }
            let mc = data.male_counts[i] as f64;
            let fc = data.female_counts[i] as f64;
            if mc > xmax || fc > ymax {
                continue;
            }
            let px = (mc - x_lo) * inv_x;
            let py = (y_hi - fc) * inv_y;
            let ix = (px.floor() as isize).clamp(0, (cw - 1) as isize) as usize;
            let iy = (py.floor() as isize).clamp(0, (ch - 1) as isize) as usize;
            let slot = &mut seen[iy * cw + ix];
            if *slot >= hit_cap {
                continue;
            }
            *slot += 1;
            canvas.draw_disc(px, py, rad_px, rgb, alpha);
        }
    }
    let scatter_uri = canvas.to_png_data_uri()?;

    // Bar counts
    let mut fsk_cnt = 0u64;
    let mut msk_cnt = 0u64;
    for &c in &data.categories {
        match c {
            KmerCategory::Fsk => fsk_cnt += 1,
            KmerCategory::Msk => msk_cnt += 1,
            _ => {}
        }
    }

    // Build SVG
    let mut svg = svg_open(w_pt, h_pt);

    // Embedded 600 DPI raster scatter layer
    let _ = writeln!(
        svg,
        r##"  <image x="{:.2}" y="{:.2}" width="{:.2}" height="{:.2}" href="{}" preserveAspectRatio="none"/>"##,
        sx0, sy0, s_size, s_size, scatter_uri
    );

    // Scatter spines (strictly 0..xmax and 0..ymax)
    let bx0 = map_sx(0.0);
    let bx1 = map_sx(xmax);
    let ly0 = map_sy(ymax);
    let ly1 = map_sy(0.0);
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        bx0, sy1, bx1, sy1, SPINE_COLOR
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        sx0, ly0, sx0, ly1, SPINE_COLOR
    );

    // Scatter X ticks & labels
    for t in nice_ticks(xmax, 5) {
        let tx = map_sx(t);
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            tx, sy1, tx, sy1 + 2.4, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="5.8" fill="{}">{}</text>"##,
            tx,
            sy1 + 9.0,
            FONT_STACK,
            TEXT_COLOR,
            fmt_num(t)
        );
    }

    // Scatter Y ticks & labels
    for t in nice_ticks(ymax, 5) {
        let ty = map_sy(t);
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            sx0 - 2.4, ty, sx0, ty, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="end" font-family="{}" font-size="5.8" fill="{}">{}</text>"##,
            sx0 - 4.2,
            ty + 2.0,
            FONT_STACK,
            TEXT_COLOR,
            fmt_num(t)
        );
    }

    // Scatter axis labels
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}">k-mer counts in males</text>"##,
        (bx0 + bx1) * 0.5,
        sy1 + 18.5,
        FONT_STACK,
        TEXT_COLOR
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}" transform="rotate(-90 {:.2} {:.2})">k-mer counts in females</text>"##,
        8.0,
        (ly0 + ly1) * 0.5,
        FONT_STACK,
        TEXT_COLOR,
        8.0,
        (ly0 + ly1) * 0.5
    );

    // Frameless vector Category legend beside scatter
    let leg_x = sx1 + 6.0;
    let leg_y = sy0 + 7.0;
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" font-family="{}" font-size="5.8" fill="{}">Category</text>"##,
        leg_x, leg_y, FONT_STACK, TEXT_COLOR
    );
    let leg_items = [
        ("FSK", "#f76e68"),
        ("MSK", "#0e616d"),
        ("FBK", "#1497a5"),
        ("MBK", "#fec44a"),
    ];
    for (idx, &(lbl, hex)) in leg_items.iter().enumerate() {
        let iy = leg_y + 8.5 + (idx as f64) * 8.2;
        let _ = writeln!(
            svg,
            r##"  <circle cx="{:.2}" cy="{:.2}" r="1.8" fill="{}"/>"##,
            leg_x + 2.5, iy - 1.8, hex
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" font-family="{}" font-size="5.6" fill="{}">{}</text>"##,
            leg_x + 7.2, iy, FONT_STACK, TEXT_COLOR, lbl
        );
    }

    // Right bar panel (tight FSK / MSK gap!)
    let bar_x0 = 205.0;
    let bar_w_total = 62.0;
    let bar_x1 = bar_x0 + bar_w_total;
    let bar_y0 = sy0;
    let bar_y1 = sy1;
    let bar_h = bar_y1 - bar_y0;

    let max_cnt = fsk_cnt.max(msk_cnt) as f64;
    let bar_upper = nice_upper(if max_cnt > 0.0 { max_cnt * 1.18 } else { 10.0 });
    let map_by = |v: f64| bar_y1 - (v / bar_upper) * bar_h;

    let bw = 18.0;
    let gap = 7.5;
    let total_bars_span = 2.0 * bw + gap;
    let x_fsk = bar_x0 + (bar_w_total - total_bars_span) * 0.5;
    let x_msk = x_fsk + bw + gap;

    for &(bx, cnt, hex, lbl) in &[
        (x_fsk, fsk_cnt, "#f76e68", "FSK"),
        (x_msk, msk_cnt, "#0e616d", "MSK"),
    ] {
        let top_y = map_by(cnt as f64);
        let h = (bar_y1 - top_y).max(0.0);
        let _ = writeln!(
            svg,
            r##"  <rect x="{:.2}" y="{:.2}" width="{:.2}" height="{:.2}" fill="{}" stroke="{}" stroke-width="0.35"/>"##,
            bx, top_y, bw, h, hex, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="5.8" font-weight="bold" fill="{}">{}</text>"##,
            bx + bw * 0.5,
            top_y - 2.8,
            FONT_STACK,
            TEXT_COLOR,
            fmt_num(cnt as f64)
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}">{}</text>"##,
            bx + bw * 0.5,
            bar_y1 + 9.0,
            FONT_STACK,
            TEXT_COLOR,
            lbl
        );
    }

    // Bar panel spines & Y ticks
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        bar_x0, bar_y1, bar_x1, bar_y1, SPINE_COLOR
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        bar_x0, bar_y0, bar_x0, bar_y1, SPINE_COLOR
    );
    for t in nice_ticks(bar_upper, 5) {
        let ty = map_by(t);
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            bar_x0 - 2.4, ty, bar_x0, ty, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="end" font-family="{}" font-size="5.8" fill="{}">{}</text>"##,
            bar_x0 - 4.2,
            ty + 2.0,
            FONT_STACK,
            TEXT_COLOR,
            fmt_num(t)
        );
    }
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}" transform="rotate(-90 {:.2} {:.2})">k-mer counts</text>"##,
        bar_x0 - 23.0,
        (bar_y0 + bar_y1) * 0.5,
        FONT_STACK,
        TEXT_COLOR,
        bar_x0 - 23.0,
        (bar_y0 + bar_y1) * 0.5
    );

    svg.push_str("</svg>\n");
    write_svg_file(out_path, &svg)
}

/// Render `<prefix>.abundance.svg` (compact `106 × 55 mm`, square scatter + smooth density, bottom legend).
pub fn render_abundance_svg(data: &ScanPlotData, out_path: &Path) -> Result<(), String> {
    let w_pt = 106.0 * MM_TO_PT;
    let h_pt = 55.0 * MM_TO_PT;

    let n = data.male_counts.len();
    // Exact O(1)-RAM 99th-percentile calculation via 65,536-bin histogram + overflow vector
    // (avoids allocating and sorting a 2*N Vec<u32> when small cohorts have 10M+ k-mers!)
    let mut hist_p99 = vec![0u64; 65_536];
    let mut overflow: Vec<u32> = Vec::new();
    for i in 0..n {
        let m = data.male_counts[i];
        if (m as usize) < hist_p99.len() {
            hist_p99[m as usize] += 1;
        } else {
            overflow.push(m);
        }
        let f = data.female_counts[i];
        if (f as usize) < hist_p99.len() {
            hist_p99[f as usize] += 1;
        } else {
            overflow.push(f);
        }
    }
    let total_vals = n * 2;
    let p99 = if total_vals == 0 {
        10.0
    } else {
        let target_idx = ((total_vals - 1) as f64 * 0.99).round() as u64;
        let mut acc = 0u64;
        let mut found = None;
        for (val, &cnt) in hist_p99.iter().enumerate() {
            acc += cnt;
            if acc > target_idx {
                found = Some(val as u32);
                break;
            }
        }
        let raw_v = match found {
            Some(v) => v,
            None => {
                overflow.sort_unstable();
                let oi = (target_idx - acc) as usize;
                overflow.get(oi).copied().unwrap_or_else(|| *overflow.last().unwrap_or(&10))
            }
        };
        (raw_v as f64).ceil().max(10.0)
    };
    let lim = nice_upper(p99);

    let p_size = 104.0; // physically square (~36.7 mm)
    let py0 = 8.0;
    let py1 = py0 + p_size;
    let p1x0 = 28.0;
    let p2x0 = 186.0;

    // Left panel: 600 DPI scatter with 2% padding and pixel hit cap (instant even on 20M+ points!)
    let pad = 0.02 * lim;
    let lo = -pad;
    let hi = lim + pad;
    let cw = (p_size * PT_TO_PX).round() as usize;
    let ch = (p_size * PT_TO_PX).round() as usize;

    let mut scatter_canvas = RgbaCanvas::new_transparent(cw, ch);
    let mut seen = vec![0u8; cw * ch];
    let rad_px = 0.42 * PT_TO_PX;
    let inv_span = (cw as f64) / (hi - lo);
    for i in 0..n {
        let x = data.male_counts[i] as f64;
        let y = data.female_counts[i] as f64;
        if x > hi || y > hi {
            continue;
        }
        let px = (x - lo) * inv_span;
        let py = (hi - y) * inv_span;
        let ix = (px.floor() as isize).clamp(0, (cw - 1) as isize) as usize;
        let iy = (py.floor() as isize).clamp(0, (ch - 1) as isize) as usize;
        let slot = &mut seen[iy * cw + ix];
        if *slot >= 12 {
            continue;
        }
        *slot += 1;
        scatter_canvas.draw_disc(px, py, rad_px, COL_DARK, 0.35);
    }
    let scatter_uri = scatter_canvas.to_png_data_uri()?;

    // Right panel: 400x400 2D histogram -> Gaussian sigma=3 -> sqrt -> Blues -> bilinear upscale to 600 DPI
    const BINS: usize = 400;
    let mut hist = vec![0.0f64; BINS * BINS];
    for i in 0..n {
        let x = data.male_counts[i] as f64;
        let y = data.female_counts[i] as f64;
        if x < 0.0 || y < 0.0 || x > lim || y > lim {
            continue;
        }
        let bx = ((x / lim) * (BINS as f64)).min((BINS - 1) as f64) as usize;
        let by = ((y / lim) * (BINS as f64)).min((BINS - 1) as f64) as usize;
        hist[by * BINS + bx] += 1.0;
    }
    let smoothed = gaussian_blur_2d(&hist, BINS, BINS, 3.0);
    let disp: Vec<f64> = smoothed.into_iter().map(|v| v.max(0.0).sqrt()).collect();
    let max_d = disp.iter().copied().fold(0.0f64, f64::max).max(1e-9);

    let mut dens_canvas = RgbaCanvas::new_white(cw, ch);
    for py in 0..ch {
        let gy_f = (1.0 - (py as f64 + 0.5) / (ch as f64)) * (BINS as f64 - 1.0);
        let gy0 = (gy_f.floor() as usize).min(BINS - 1);
        let gy1 = (gy0 + 1).min(BINS - 1);
        let fy = gy_f - gy0 as f64;
        for px in 0..cw {
            let gx_f = ((px as f64 + 0.5) / (cw as f64)) * (BINS as f64 - 1.0);
            let gx0 = (gx_f.floor() as usize).min(BINS - 1);
            let gx1 = (gx0 + 1).min(BINS - 1);
            let fx = gx_f - gx0 as f64;

            let v00 = disp[gy0 * BINS + gx0];
            let v10 = disp[gy0 * BINS + gx1];
            let v01 = disp[gy1 * BINS + gx0];
            let v11 = disp[gy1 * BINS + gx1];
            let val = (v00 * (1.0 - fx) + v10 * fx) * (1.0 - fy)
                + (v01 * (1.0 - fx) + v11 * fx) * fy;
            let (r, g, b) = blues_colormap(val / max_d);
            let idx = (py * cw + px) * 4;
            dens_canvas.pixels[idx] = r;
            dens_canvas.pixels[idx + 1] = g;
            dens_canvas.pixels[idx + 2] = b;
            dens_canvas.pixels[idx + 3] = 255;
        }
    }
    let dens_uri = dens_canvas.to_png_data_uri()?;

    let mut svg = svg_open(w_pt, h_pt);
    let ticks = nice_ticks(lim, 5);

    // Draw both panels with vector axes, ticks, and dashed reference lines
    for &(px0, is_padded, ref uri) in &[(p1x0, true, &scatter_uri), (p2x0, false, &dens_uri)] {
        let (d_lo, d_hi) = if is_padded { (lo, hi) } else { (0.0, lim) };
        let mx = |v: f64| px0 + (v - d_lo) / (d_hi - d_lo) * p_size;
        let my = |v: f64| py1 - (v - d_lo) / (d_hi - d_lo) * p_size;

        let _ = writeln!(
            svg,
            r##"  <image x="{:.2}" y="{:.2}" width="{:.2}" height="{:.2}" href="{}" preserveAspectRatio="none"/>"##,
            px0, py0, p_size, p_size, uri
        );

        // Dashed vector reference lines: 1:1 (red), 2:1 (blue), 1:2 (green)
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="#FF0000" stroke-width="0.70" stroke-dasharray="2.6,1.6"/>"##,
            mx(0.0), my(0.0), mx(lim), my(lim)
        );
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="#0000FF" stroke-width="0.70" stroke-dasharray="2.6,1.6"/>"##,
            mx(0.0), my(0.0), mx(lim * 0.5), my(lim)
        );
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="#008000" stroke-width="0.70" stroke-dasharray="2.6,1.6"/>"##,
            mx(0.0), my(0.0), mx(lim), my(lim * 0.5)
        );

        // Spines bounded strictly 0..lim
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            mx(0.0), py1, mx(lim), py1, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            px0, my(lim), px0, my(0.0), SPINE_COLOR
        );

        for &t in &ticks {
            let tx = mx(t);
            let _ = writeln!(
                svg,
                r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
                tx, py1, tx, py1 + 2.4, SPINE_COLOR
            );
            let _ = writeln!(
                svg,
                r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="5.8" fill="{}">{}</text>"##,
                tx,
                py1 + 9.0,
                FONT_STACK,
                TEXT_COLOR,
                fmt_num(t)
            );
            let ty = my(t);
            let _ = writeln!(
                svg,
                r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
                px0 - 2.4, ty, px0, ty, SPINE_COLOR
            );
            let _ = writeln!(
                svg,
                r##"  <text x="{:.2}" y="{:.2}" text-anchor="end" font-family="{}" font-size="5.8" fill="{}">{}</text>"##,
                px0 - 4.2,
                ty + 2.0,
                FONT_STACK,
                TEXT_COLOR,
                fmt_num(t)
            );
        }

        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}">k-mer counts in males</text>"##,
            (mx(0.0) + mx(lim)) * 0.5,
            py1 + 18.0,
            FONT_STACK,
            TEXT_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.0" fill="{}" transform="rotate(-90 {:.2} {:.2})">k-mer counts in females</text>"##,
            px0 - 20.5,
            (my(lim) + my(0.0)) * 0.5,
            FONT_STACK,
            TEXT_COLOR,
            px0 - 20.5,
            (my(lim) + my(0.0)) * 0.5
        );
    }

    // Bottom centered frameless vector legend
    let ly = h_pt - 8.5;
    let leg_specs = [
        (72.0, "#FF0000", "1:1"),
        (106.0, "#0000FF", "2:1 (female-biased)"),
        (188.0, "#008000", "1:2 (male-biased)"),
    ];
    for &(lx, col, lbl) in &leg_specs {
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.80" stroke-dasharray="2.6,1.5"/>"##,
            lx, ly - 1.8, lx + 11.0, ly - 1.8, col
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" font-family="{}" font-size="5.6" fill="{}">{}</text>"##,
            lx + 14.0, ly, FONT_STACK, TEXT_COLOR, lbl
        );
    }

    svg.push_str("</svg>\n");
    write_svg_file(out_path, &svg)
}

fn strip_chr_prefix(chrom: &str) -> &str {
    if chrom.len() > 3 && chrom[..3].eq_ignore_ascii_case("chr") {
        &chrom[3..]
    } else {
        chrom
    }
}

fn natural_sort_key(chrom: &str) -> (u8, u64, String) {
    let stripped = strip_chr_prefix(chrom);
    let lower = stripped.to_ascii_lowercase();
    if let Ok(n) = lower.parse::<u64>() {
        return (0, n, chrom.to_string());
    }
    match lower.as_str() {
        "x" => return (1, 10_000_001, chrom.to_string()),
        "y" => return (1, 10_000_002, chrom.to_string()),
        "z" => return (1, 10_000_003, chrom.to_string()),
        "w" => return (1, 10_000_004, chrom.to_string()),
        "m" | "mt" => return (1, 10_000_005, chrom.to_string()),
        _ => {}
    }
    let digits: String = lower.chars().filter(|c| c.is_ascii_digit()).collect();
    if let Ok(n) = digits.parse::<u64>() {
        return (2, n, chrom.to_string());
    }
    (3, u64::MAX, chrom.to_string())
}

struct ChrLayout {
    orig_idx: usize,
    label: String,
    start_mb: f64,
    end_mb: f64,
    center_mb: f64,
    color: (u8, u8, u8),
}

fn layout_chr_labels(
    chrs: &[ChrLayout],
    x_left: f64,
    x_right: f64,
    plot_w_pt: f64,
) -> (Vec<(f64, String)>, f64, f64, &'static str) {
    let span = (x_right - x_left).max(1e-6);
    let entries: Vec<(f64, String, f64, f64)> = chrs
        .iter()
        .map(|c| {
            let len = (c.end_mb - c.start_mb).max(0.0);
            let x_pt = (c.center_mb - x_left) / span * plot_w_pt;
            (c.center_mb, c.label.clone(), len, x_pt)
        })
        .collect();

    let label_width = |txt: &str, fs: f64, rot: f64| -> f64 {
        if rot == 0.0 {
            txt.len() as f64 * fs * 0.62 + 3.0
        } else if rot <= 45.0 {
            fs * 1.45 + 2.5
        } else {
            fs * 1.15 + 2.0
        }
    };

    let all_fit = |subset: &[(f64, String, f64, f64)], fs: f64, rot: f64| -> bool {
        let mut ord = subset.to_vec();
        ord.sort_by(|a, b| a.3.total_cmp(&b.3));
        for w in ord.windows(2) {
            let req = 0.5 * (label_width(&w[0].1, fs, rot) + label_width(&w[1].1, fs, rot));
            if (w[1].3 - w[0].3) < req {
                return false;
            }
        }
        true
    };

    let greedy = |fs: f64, rot: f64| -> Vec<(f64, String)> {
        let mut ranked = entries.clone();
        ranked.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.3.total_cmp(&b.3)));
        let mut placed: Vec<(f64, String, f64, f64)> = Vec::new();
        for cand in ranked {
            let wc = label_width(&cand.1, fs, rot);
            if rot == 0.0 && ((cand.3 - 0.5 * wc) < -2.0 || (cand.3 + 0.5 * wc) > plot_w_pt + 2.0) {
                continue;
            }
            let conflict = placed.iter().any(|p| {
                let wp = label_width(&p.1, fs, rot);
                (cand.3 - p.3).abs() < 0.5 * (wc + wp)
            });
            if !conflict {
                placed.push(cand);
            }
        }
        placed.sort_by(|a, b| a.0.total_cmp(&b.0));
        placed.into_iter().map(|e| (e.0, e.1)).collect()
    };

    let major: Vec<_> = entries
        .iter()
        .filter(|e| e.2 >= 0.015 * span)
        .cloned()
        .collect();
    let major_ref = if major.is_empty() { &entries } else { &major };

    if all_fit(&entries, 6.0, 0.0) {
        return (
            entries.into_iter().map(|e| (e.0, e.1)).collect(),
            6.0,
            0.0,
            "middle",
        );
    }
    if all_fit(&entries, 5.4, 0.0) {
        return (
            entries.into_iter().map(|e| (e.0, e.1)).collect(),
            5.4,
            0.0,
            "middle",
        );
    }
    if major_ref.len() < entries.len() && all_fit(major_ref, 6.0, 0.0) {
        return (greedy(6.0, 0.0), 6.0, 0.0, "middle");
    }
    if all_fit(&entries, 5.8, 45.0) {
        return (
            entries.into_iter().map(|e| (e.0, e.1)).collect(),
            5.8,
            45.0,
            "end",
        );
    }
    if all_fit(&entries, 5.5, 90.0) {
        return (
            entries.into_iter().map(|e| (e.0, e.1)).collect(),
            5.5,
            90.0,
            "end",
        );
    }
    if major_ref.len() <= 35 && all_fit(major_ref, 5.8, 45.0) {
        return (greedy(5.8, 45.0), 5.8, 45.0, "end");
    }
    (greedy(5.5, 90.0), 5.5, 90.0, "end")
}

/// Render 3U (`135 × 56 mm`) Manhattan SVG with 600 DPI rasterized points & centered non-overlapping labels.
pub fn render_manhattan_svg(data: &ManhattanData, out_path: &Path) -> Result<(), String> {
    let w_pt = 135.0 * MM_TO_PT;
    let h_pt = 56.0 * MM_TO_PT;

    // Order chromosomes naturally
    let mut order: Vec<usize> = (0..data.chroms.len()).collect();
    order.sort_by_key(|&idx| natural_sort_key(&data.chroms[idx].0));

    let mut layouts: Vec<ChrLayout> = Vec::with_capacity(order.len());
    let mut orig_to_layout = vec![0usize; data.chroms.len()];
    let mut offset_mb = 0.0f64;
    for (rank, &orig_idx) in order.iter().enumerate() {
        let (ref name, len_bp) = data.chroms[orig_idx];
        let len_mb = (len_bp as f64) / 1e6;
        let start_mb = offset_mb;
        let end_mb = offset_mb + len_mb;
        orig_to_layout[orig_idx] = rank;
        layouts.push(ChrLayout {
            orig_idx,
            label: strip_chr_prefix(name).to_string(),
            start_mb,
            end_mb,
            center_mb: start_mb + len_mb * 0.5,
            color: MANHATTAN_COLORS[rank % MANHATTAN_COLORS.len()],
        });
        offset_mb = end_mb;
    }

    let x_left = 0.0;
    let x_right = offset_mb.max(1e-6);
    let x_pad = (x_right - x_left) * 0.008;
    let x_lo = x_left - x_pad;
    let x_hi = x_right + x_pad;

    let max_val = data
        .points
        .iter()
        .map(|p| (p.value as f64).max(0.0))
        .fold(0.0f64, f64::max);
    let y_upper = nice_upper(if max_val > 0.0 { max_val } else { 1.0 });
    let y_lo = -0.025 * y_upper;
    let y_hi = 1.02 * y_upper;
    let y_ticks = nice_ticks(y_upper, 5);
    let max_tick_chars = y_ticks
        .iter()
        .map(|&t| fmt_num(t).len())
        .max()
        .unwrap_or(2);

    // Plot area geometry (pt), expanding left margin dynamically for wide Y-tick labels
    let ax_x0 = 32.0 + (max_tick_chars.saturating_sub(3) as f64) * 3.5;
    let ax_x1 = w_pt - 7.0;
    let ax_w = ax_x1 - ax_x0;
    let ax_y0 = 8.0;
    let ax_y1 = h_pt - 24.0;
    let ax_h = ax_y1 - ax_y0;

    let map_x = |v_mb: f64| ax_x0 + (v_mb - x_lo) / (x_hi - x_lo) * ax_w;
    let map_y = |v: f64| ax_y1 - (v - y_lo) / (y_hi - y_lo) * ax_h;

    // 600 DPI raster scatter layer
    let cw = (ax_w * PT_TO_PX).round() as usize;
    let ch = (ax_h * PT_TO_PX).round() as usize;
    let mut canvas = RgbaCanvas::new_transparent(cw, ch);
    let rad_px = 0.78 * PT_TO_PX;

    for pt in &data.points {
        let lay = &layouts[orig_to_layout[pt.chr_idx as usize]];
        let _ = lay.orig_idx;
        let mid_mb = lay.start_mb + ((pt.start as f64 + pt.end as f64) * 0.5) / 1e6;
        let val = (pt.value as f64).max(0.0);
        let px = (mid_mb - x_lo) / (x_hi - x_lo) * (cw as f64);
        let py = (1.0 - (val - y_lo) / (y_hi - y_lo)) * (ch as f64);
        canvas.draw_disc(px, py, rad_px, lay.color, 0.80);
    }
    let scatter_uri = canvas.to_png_data_uri()?;

    let mut svg = svg_open(w_pt, h_pt);

    // Embedded 600 DPI raster points
    let _ = writeln!(
        svg,
        r##"  <image x="{:.2}" y="{:.2}" width="{:.2}" height="{:.2}" href="{}" preserveAspectRatio="none"/>"##,
        ax_x0, ax_y0, ax_w, ax_h, scatter_uri
    );

    // Left spine (outward 3 pt, strictly 0..y_upper) and bottom spine (strictly x_left..x_right)
    let spine_x = ax_x0 - 3.0;
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        spine_x,
        map_y(y_upper),
        spine_x,
        map_y(0.0),
        SPINE_COLOR
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
        map_x(x_left),
        ax_y1,
        map_x(x_right),
        ax_y1,
        SPINE_COLOR
    );

    // Y ticks & labels
    for &t in &y_ticks {
        let ty = map_y(t);
        let _ = writeln!(
            svg,
            r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="0.60"/>"##,
            spine_x - 2.4, ty, spine_x, ty, SPINE_COLOR
        );
        let _ = writeln!(
            svg,
            r##"  <text x="{:.2}" y="{:.2}" text-anchor="end" font-family="{}" font-size="6.2" fill="{}">{}</text>"##,
            spine_x - 4.2,
            ty + 2.1,
            FONT_STACK,
            TEXT_COLOR,
            fmt_num(t)
        );
    }

    // Subtle chromosome boundary minor ticks (deduplicated to >= 2 pt apart)
    let mut raw_bounds = Vec::with_capacity(layouts.len() + 1);
    raw_bounds.push(0.0f64);
    for l in &layouts {
        raw_bounds.push(l.end_mb);
    }
    let mut last_b_pt = -1e9f64;
    for (i, &b_mb) in raw_bounds.iter().enumerate() {
        let bx = map_x(b_mb);
        if i == 0 || i + 1 == raw_bounds.len() || (bx - last_b_pt) >= 2.0 {
            let _ = writeln!(
                svg,
                r##"  <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="#555555" stroke-width="0.45"/>"##,
                bx, ax_y1, bx, ax_y1 + 1.8
            );
            last_b_pt = bx;
        }
    }

    // Centered non-overlapping chromosome labels
    let (placed, x_fs, x_rot, anchor) = layout_chr_labels(&layouts, x_left, x_right, ax_w);
    for (pos_mb, lbl) in &placed {
        let tx = map_x(*pos_mb);
        let ty = ax_y1 + 9.2;
        if x_rot == 0.0 {
            let _ = writeln!(
                svg,
                r##"  <text x="{:.2}" y="{:.2}" text-anchor="{}" font-family="{}" font-size="{:.1}" fill="{}">{}</text>"##,
                tx,
                ty,
                anchor,
                FONT_STACK,
                x_fs,
                TEXT_COLOR,
                xml_escape(lbl)
            );
        } else {
            let _ = writeln!(
                svg,
                r##"  <text x="{:.2}" y="{:.2}" text-anchor="{}" font-family="{}" font-size="{:.1}" fill="{}" transform="rotate(-{:.0} {:.2} {:.2})">{}</text>"##,
                tx,
                ty - 1.5,
                anchor,
                FONT_STACK,
                x_fs,
                TEXT_COLOR,
                x_rot,
                tx,
                ty - 1.5,
                xml_escape(lbl)
            );
        }
    }

    // Axis titles
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.5" fill="{}">Chromosome</text>"##,
        (map_x(x_left) + map_x(x_right)) * 0.5,
        h_pt - 4.0,
        FONT_STACK,
        TEXT_COLOR
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{:.2}" y="{:.2}" text-anchor="middle" font-family="{}" font-size="6.5" fill="{}" transform="rotate(-90 {:.2} {:.2})">{}</text>"##,
        8.5,
        (map_y(y_upper) + map_y(0.0)) * 0.5,
        FONT_STACK,
        TEXT_COLOR,
        8.5,
        (map_y(y_upper) + map_y(0.0)) * 0.5,
        xml_escape(&data.y_label)
    );

    svg.push_str("</svg>\n");
    write_svg_file(out_path, &svg)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sexplot_axis_upper_p99_and_cap() {
        // Small cohort (max = 80): keeps tight 80 axis without stretching to 500
        let v_small: Vec<u32> = (0..1000).map(|i| 10 + (i % 71)).collect();
        assert_eq!(sexplot_axis_upper(&v_small), 80.0);

        // Low-depth cohort with a single 990 outlier: stays cleanly at 200 instead of 1K or coarse 30 grid
        let mut v: Vec<u32> = (0..10_000).map(|i| 10 + (i % 25)).collect();
        v.push(990);
        let u = sexplot_axis_upper(&v);
        assert_eq!(u, 200.0, "expected 200, got {}", u);

        // Repeat-heavy cohort with high tail (99.95% = 850, median = 50) -> capped at 500
        let mut v2: Vec<u32> = vec![50; 800];
        v2.extend(vec![850; 200]);
        assert_eq!(sexplot_axis_upper(&v2), 500.0);

        // Very deep cohort (median = 300, p99.95 = 650) -> cap expands above 500 so signal isn't lost
        let mut v3: Vec<u32> = vec![300; 900];
        v3.extend(vec![650; 100]);
        assert!(sexplot_axis_upper(&v3) >= 650.0);
    }
}
