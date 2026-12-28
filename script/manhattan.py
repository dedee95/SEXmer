#!/usr/bin/env python3

from __future__ import annotations

import argparse
import logging
import math
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

DPI = 400
MM_TO_IN = 1.0 / 25.4
WIDTH_3U_IN = 135.0 * MM_TO_IN
HEIGHT_DEFAULT_IN = 56.0 * MM_TO_IN
TEXT_COLOR = "#27343C"
COLORS = ["#0e616d", "#ffc348", "#1497a5", "#f76e68"]
DEFAULT_FORMAT = "svg"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 6.2,
    "text.color": TEXT_COLOR,
    "axes.labelcolor": TEXT_COLOR,
    "axes.edgecolor": "#000000",
    "axes.linewidth": 0.60,
    "xtick.color": "#000000",
    "ytick.color": "#000000",
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
    "xtick.major.width": 0.60,
    "ytick.major.width": 0.60,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})

class TaggedFormatter(logging.Formatter):
    LEVEL_TAGS = {
        logging.INFO: "[Info]",
        logging.WARNING: "[Warning]",
        logging.ERROR: "[Error]",
    }

    def format(self, record: logging.LogRecord) -> str:
        tag = getattr(record, "tag", None) or self.LEVEL_TAGS.get(record.levelno, "[Info]")
        return f"{tag} {record.getMessage()}"

def setup_logger() -> logging.Logger:
    logger = logging.getLogger("sexmer_manhattan")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(TaggedFormatter())
    logger.addHandler(handler)
    return logger

def log_output(logger: logging.Logger, message: str) -> None:
    logger.info(message, extra={"tag": "[Output]"})

def normalize_columns(columns: Iterable[str]) -> List[str]:
    return [
        c.strip()
        .lower()
        .lstrip("#")
        .replace(" ", "_")
        .replace("-", "_")
        for c in columns
    ]

def detect_input_type(df: pd.DataFrame) -> Tuple[str, str, str]:
    """Return input_type, y_column, y_label."""
    cols = set(df.columns)

    if {"chr", "start", "end", "hits"}.issubset(cols):
        return "kmer", "hits", "Kmer hits"

    if {"chr", "start", "end", "depth"}.issubset(cols):
        return "reads", "depth", "Reads depth"

    if {"chr", "start", "end", "mean_depth"}.issubset(cols):
        return "depth", "mean_depth", "depth"
    if {"chrom", "start", "end", "mean_depth"}.issubset(cols):
        df.rename(columns={"chrom": "chr"}, inplace=True)
        return "depth", "mean_depth", "depth"

    raise ValueError(
        "Input must contain SEXmer map columns: "
        "chr/start/end/hits for k-mer output, or chr/start/end/depth for reads output."
    )

def load_sexmer_table(path: Path) -> Tuple[pd.DataFrame, str, str]:
    df = pd.read_csv(path, sep="\t", comment="#")
    if df.empty:
        raise ValueError(f"Input table is empty: {path}")

    df.columns = normalize_columns(df.columns)
    input_type, y_column, y_label = detect_input_type(df)

    required = ["chr", "start", "end", y_column]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required column(s): {', '.join(missing)}")

    for col in ["start", "end", y_column]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df = df.dropna(subset=["chr", "start", "end", y_column]).copy()
    if df.empty:
        raise ValueError(f"No valid numeric rows found in: {path}")

    df = df[df["end"] > df["start"]].copy()
    if df.empty:
        raise ValueError(f"No valid windows with end > start found in: {path}")

    df["chr"] = df["chr"].astype(str)
    df["pos"] = (df["start"] + df["end"]) / 2.0
    df["plot_value"] = df[y_column].clip(lower=0)
    return df, input_type, y_label

def strip_chr_prefix(chrom: str) -> str:
    chrom_s = str(chrom)
    return chrom_s[3:] if chrom_s.lower().startswith("chr") else chrom_s

def natural_sort_key(chrom: str) -> Tuple[int, float, str]:
    c = strip_chr_prefix(chrom).lower()
    aliases = {"x": 10_000_001, "y": 10_000_002, "m": 10_000_003, "mt": 10_000_003}
    if c.isdigit():
        return (0, int(c), chrom)
    if c in aliases:
        return (1, aliases[c], chrom)
    digits = "".join(ch for ch in c if ch.isdigit())
    if digits:
        return (2, int(digits), chrom)
    return (3, math.inf, chrom)

def prepare_manhattan_data(df: pd.DataFrame) -> Tuple[pd.DataFrame, List[dict]]:
    chroms = sorted(df["chr"].unique(), key=natural_sort_key)
    pieces = []
    chr_info = []
    offset = 0.0

    for idx, chrom in enumerate(chroms):
        chr_df = df[df["chr"] == chrom].copy().sort_values("pos")
        chrom_len = float(chr_df["end"].max())
        start_offset = offset
        end_offset = offset + chrom_len
        center = start_offset + chrom_len / 2.0

        chr_df["cum_pos"] = chr_df["pos"] + offset
        chr_df["chr_idx"] = idx
        pieces.append(chr_df)
        chr_info.append(
            {
                "chr": chrom,
                "start": start_offset,
                "end": end_offset,
                "center": center,
                "color": COLORS[idx % len(COLORS)],
            }
        )
        offset = end_offset

    if not pieces:
        raise ValueError("No chromosome/window data available for plotting")
    return pd.concat(pieces, ignore_index=True), chr_info

def nice_y_upper(values: pd.Series) -> float:
    """Return a rounded y-axis upper bound with a labeled top tick."""
    max_val = float(values.max()) if len(values) else 0.0
    if not math.isfinite(max_val) or max_val <= 0:
        return 1.0

    exponent = math.floor(math.log10(max_val))
    fraction = max_val / (10 ** exponent)

    for nice_fraction in (1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        if fraction <= nice_fraction:
            return nice_fraction * (10 ** exponent)

    return 10.0 * (10 ** exponent)

def nice_y_ticks(y_upper: float, nbins: int = 5) -> List[float]:
    if y_upper <= 0:
        return [0.0, 1.0]
    raw_step = y_upper / nbins
    exp = math.floor(math.log10(raw_step))
    frac = raw_step / (10.0 ** exp)
    step = 10.0 * (10.0 ** exp)
    for nf in (1.0, 2.0, 2.5, 5.0, 10.0):
        if frac <= nf:
            step = nf * (10.0 ** exp)
            break
    ticks: List[float] = []
    v = 0.0
    while v < y_upper - 1e-9:
        ticks.append(round(v, 10))
        v += step
    if not ticks:
        ticks = [0.0]
    if len(ticks) > 1 and (y_upper - ticks[-1]) < 0.35 * step:
        ticks[-1] = y_upper
    elif ticks[-1] < y_upper - 1e-9:
        ticks.append(y_upper)
    return ticks

def choose_figsize(chr_count: int, figsize: Optional[Tuple[float, float]]) -> Tuple[float, float]:
    if figsize is not None:
        return figsize
    return (WIDTH_3U_IN, HEIGHT_DEFAULT_IN)

def layout_chr_labels(
    chr_info: Sequence[dict],
    x_left: float,
    x_right: float,
    fig_width_in: float,
) -> Tuple[List[float], List[str], float, float, str]:
    """Return (positions_mb, labels, fontsize, rotation, ha) with guaranteed zero overlap."""
    span_mb = max(x_right - x_left, 1e-6)
    plot_width_pt = fig_width_in * 72.0 * 0.87

    entries = []
    for item in chr_info:
        center_mb = item["center"] / 1e6
        length_mb = max((item["end"] - item["start"]) / 1e6, 0.0)
        label = strip_chr_prefix(item["chr"])
        x_pt = (center_mb - x_left) / span_mb * plot_width_pt
        entries.append((center_mb, label, length_mb, x_pt))

    def label_width_pt(text: str, font_pt: float, rotation: float) -> float:
        if rotation == 0:
            return len(text) * font_pt * 0.62 + 3.0
        if rotation <= 45:
            return font_pt * 1.45 + 2.5
        return font_pt * 1.15 + 2.0

    def all_fit(subset: Sequence[Tuple[float, str, float, float]], font_pt: float, rotation: float) -> bool:
        ordered = sorted(subset, key=lambda e: e[3])
        for a, b in zip(ordered, ordered[1:]):
            req = 0.5 * (label_width_pt(a[1], font_pt, rotation) + label_width_pt(b[1], font_pt, rotation))
            if (b[3] - a[3]) < req:
                return False
        return True

    def greedy_place(font_pt: float, rotation: float) -> Tuple[List[float], List[str]]:
        ranked = sorted(entries, key=lambda e: (-e[2], e[3]))
        placed: List[Tuple[float, str, float, float]] = []
        for cand in ranked:
            w_cand = label_width_pt(cand[1], font_pt, rotation)
            if rotation == 0 and ((cand[3] - 0.5 * w_cand) < -2.0 or (cand[3] + 0.5 * w_cand) > (plot_width_pt + 2.0)):
                continue
            conflict = False
            for p in placed:
                w_p = label_width_pt(p[1], font_pt, rotation)
                if abs(cand[3] - p[3]) < 0.5 * (w_cand + w_p):
                    conflict = True
                    break
            if not conflict:
                placed.append(cand)
        placed.sort(key=lambda e: e[0])
        return [e[0] for e in placed], [e[1] for e in placed]

    major_entries = [e for e in entries if e[2] >= 0.015 * span_mb] or entries

    if all_fit(entries, 6.0, 0.0):
        return [e[0] for e in entries], [e[1] for e in entries], 6.0, 0.0, "center"
    if all_fit(entries, 5.4, 0.0):
        return [e[0] for e in entries], [e[1] for e in entries], 5.4, 0.0, "center"
    if len(major_entries) < len(entries) and all_fit(major_entries, 6.0, 0.0):
        pos, lbls = greedy_place(6.0, 0.0)
        return pos, lbls, 6.0, 0.0, "center"
    if all_fit(entries, 5.8, 45.0):
        return [e[0] for e in entries], [e[1] for e in entries], 5.8, 45.0, "right"
    if all_fit(entries, 5.5, 90.0):
        return [e[0] for e in entries], [e[1] for e in entries], 5.5, 90.0, "center"

    if len(major_entries) <= 35 and all_fit(major_entries, 5.8, 45.0):
        pos, lbls = greedy_place(5.8, 45.0)
        return pos, lbls, 5.8, 45.0, "right"
    pos, lbls = greedy_place(5.5, 90.0)
    return pos, lbls, 5.5, 90.0, "center"

def filter_boundary_ticks(
    chr_info: Sequence[dict],
    x_left: float,
    x_right: float,
    fig_width_in: float,
    min_gap_pt: float = 2.0,
) -> List[float]:
    span_mb = max(x_right - x_left, 1e-6)
    plot_width_pt = fig_width_in * 72.0 * 0.87
    raw = [0.0] + [item["end"] / 1e6 for item in chr_info]
    kept: List[float] = []
    last_pt = -1e9
    for v in raw:
        pt = (v - x_left) / span_mb * plot_width_pt
        if not kept or (pt - last_pt) >= min_gap_pt:
            kept.append(v)
            last_pt = pt
    if raw and kept and abs(kept[-1] - raw[-1]) > 1e-9:
        kept[-1] = raw[-1]
    return kept

def select_region(
    df: pd.DataFrame,
    chr_info: Sequence[dict],
    target_chr: Optional[str],
    start: Optional[int],
    end: Optional[int],
) -> Tuple[pd.DataFrame, List[dict]]:
    if target_chr is None:
        if start is not None or end is not None:
            raise ValueError("--start/--end require --chr")
        return df, list(chr_info)

    selected = df[df["chr"] == target_chr].copy()
    if selected.empty:
        available = ", ".join(str(item["chr"]) for item in chr_info[:20])
        suffix = " ..." if len(chr_info) > 20 else ""
        raise ValueError(f"Chromosome not found: {target_chr}. Available: {available}{suffix}")

    zoom_start = start if start is not None else float(selected["start"].min())
    zoom_end = end if end is not None else float(selected["end"].max())
    if zoom_end <= zoom_start:
        raise ValueError("--end must be larger than --start")

    selected = selected[(selected["pos"] >= zoom_start) & (selected["pos"] <= zoom_end)].copy()
    if selected.empty:
        raise ValueError(f"No data in region {int(zoom_start):,}-{int(zoom_end):,} on {target_chr}")

    base_info = next(item for item in chr_info if item["chr"] == target_chr)
    selected["cum_pos"] = selected["pos"]
    selected_info = [
        {
            "chr": target_chr,
            "start": float(zoom_start),
            "end": float(zoom_end),
            "center": (float(zoom_start) + float(zoom_end)) / 2.0,
            "color": base_info["color"],
        }
    ]
    return selected, selected_info

def create_plot(
    df: pd.DataFrame,
    chr_info: Sequence[dict],
    output_file: Path,
    y_label: str,
    plot_type: str,
    figsize: Optional[Tuple[float, float]],
    target_chr: Optional[str],
    start: Optional[int],
    end: Optional[int],
    ymax: Optional[float],
) -> None:
    plot_df, plot_chr_info = select_region(df, chr_info, target_chr, start, end)
    fig_size = choose_figsize(len(plot_chr_info), figsize)
    fig, ax = plt.subplots(figsize=fig_size, facecolor="white")

    if plot_type == "scatter":
        color_map = {item["chr"]: item["color"] for item in plot_chr_info}
        colors_col = plot_df["chr"].map(color_map)
        for col_hex in COLORS:
            sub = plot_df[colors_col == col_hex]
            if sub.empty:
                continue
            ax.scatter(
                sub["cum_pos"] / 1e6,
                sub["plot_value"],
                c=col_hex,
                s=2.4,
                alpha=0.80,
                edgecolors="none",
                linewidths=0,
                rasterized=True,
            )
    else:
        grouped = {chrom: g.sort_values("cum_pos") for chrom, g in plot_df.groupby("chr", sort=False)}
        for item in plot_chr_info:
            chr_df = grouped.get(item["chr"])
            if chr_df is None or chr_df.empty:
                continue
            x = chr_df["cum_pos"] / 1e6
            y = chr_df["plot_value"]
            if plot_type == "line":
                ax.fill_between(x, 0, y, color=item["color"], alpha=0.25, linewidth=0, rasterized=True)
                ax.plot(x, y, color=item["color"], linewidth=0.65, alpha=0.90, rasterized=True)
            elif plot_type == "bar":
                step = chr_df["cum_pos"].diff().median()
                width_mb = (step if pd.notna(step) and step > 0 else 100_000) / 1e6
                ax.bar(x, y, color=item["color"], width=width_mb, alpha=0.90, edgecolor="none", rasterized=True)

    if target_chr is None:
        x_left = 0.0
        x_right = max((item["end"] / 1e6 for item in plot_chr_info), default=float(plot_df["cum_pos"].max() / 1e6))
        tick_pos, tick_lbls, x_fs, x_rot, x_ha = layout_chr_labels(plot_chr_info, x_left, x_right, fig_size[0])
        ax.set_xticks(tick_pos)
        ax.set_xticklabels(tick_lbls, fontsize=x_fs, rotation=x_rot, ha=x_ha, color=TEXT_COLOR)
        boundary_ticks = filter_boundary_ticks(plot_chr_info, x_left, x_right, fig_size[0])
        ax.xaxis.set_minor_locator(FixedLocator(boundary_ticks))
        ax.tick_params(axis="x", which="minor", length=1.8, width=0.45, color="#555555", direction="out")
        ax.tick_params(axis="x", which="major", length=0.0, pad=3.0)
        ax.set_xlabel("Chromosome", fontsize=6.5, labelpad=3.5, color=TEXT_COLOR)
    else:
        x_left = (start if start is not None else float(plot_df["pos"].min())) / 1e6
        x_right = (end if end is not None else float(plot_df["pos"].max())) / 1e6
        ax.set_xlabel(f"{target_chr} position (Mb)", fontsize=6.5, labelpad=3.5, color=TEXT_COLOR)
        ax.tick_params(axis="x", which="major", labelsize=6.2, length=2.4, width=0.60, direction="out", pad=2.5, labelcolor=TEXT_COLOR)

    x_range = x_right - x_left
    x_pad = x_range * 0.008 if x_range > 0 else 0.5
    ax.set_xlim(left=x_left - x_pad, right=x_right + x_pad)

    ax.set_ylabel(y_label, fontsize=6.5, labelpad=3.5, color=TEXT_COLOR)

    y_upper = float(ymax) if ymax is not None else nice_y_upper(plot_df["plot_value"])
    if not math.isfinite(y_upper) or y_upper <= 0:
        raise ValueError("--ymax must be a positive number")

    y_lower = -0.025 * y_upper
    ax.set_ylim(y_lower, y_upper * 1.02)
    ax.set_yticks(nice_y_ticks(y_upper, nbins=5))
    ax.tick_params(axis="y", which="major", labelsize=6.2, length=2.4, width=0.60, direction="out", pad=2.5, labelcolor=TEXT_COLOR)

    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.60)
    ax.spines["bottom"].set_linewidth(0.60)
    ax.spines["left"].set_color("#000000")
    ax.spines["bottom"].set_color("#000000")
    ax.spines["left"].set_position(("outward", 3.0))
    ax.spines["bottom"].set_position(("outward", 0.0))
    ax.spines["left"].set_bounds(0.0, y_upper)
    ax.spines["bottom"].set_bounds(x_left, x_right)

    fig.tight_layout(pad=0.35)
    fig.savefig(output_file, dpi=DPI, bbox_inches="tight", pad_inches=0.04, facecolor="white")
    plt.close(fig)

def default_output_stem(
    input_path: Path,
    input_type: str,
    target_chr: Optional[str],
    start: Optional[int],
    end: Optional[int],
) -> str:
    stem = input_path.name
    for suffix in (".kmer.windows.tsv", ".reads.windows.tsv", ".windows.tsv", ".tsv"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break

    parts = [stem, input_type, "manhattan"]
    if target_chr is not None:
        parts.append(str(target_chr))
    if start is not None or end is not None:
        s = start if start is not None else 0
        e = end if end is not None else 0
        parts.append(f"{s}-{e}")
    return ".".join(parts)

class SexmerArgumentParser(argparse.ArgumentParser):
    def format_help(self) -> str:
        return self.description or ""

def parse_args() -> argparse.Namespace:
    help_text = f"""
SEXmer manhattan v3 - Visualize SEXmer map window TSV outputs.

Usage: manhattan_v3.py <window.tsv> [window.tsv ...] [OPTIONS]

Mandatory:
  <window.tsv>         Specify SEXmer map window TSV file(s)
                       Accepts kmer.windows.tsv and reads.windows.tsv outputs

Optional:
  -c, --chr            Plot one chromosome only, e.g. chr5
  --start              Start position for zoom region in bp             [requires: --chr]
  --end                End position for zoom region in bp               [requires: --chr]
  --ymax               Specify maximum value for the Y-axis
  --figsize            Specify figure size in inches, e.g. --figsize 16 6
  -p, --plot-type      Specify plot type: scatter, line, or bar          [default: scatter]
                       Note: line plot is drawn with filled area under the line
  -f, --format         Specify output format: svg, png, or pdf           [default: {DEFAULT_FORMAT}]
  -o, --output         Specify output file name                         [single input only]
  -h, --help           Show this help message and exit
"""
    parser = SexmerArgumentParser(
        add_help=False,
        usage=argparse.SUPPRESS,
        description=help_text,
    )
    parser.add_argument("inputs", nargs="+", metavar="<window.tsv>")
    parser.add_argument("--chr", "-c")
    parser.add_argument("--start", type=int)
    parser.add_argument("--end", type=int)
    parser.add_argument("--ymax", type=float)
    parser.add_argument("--figsize", type=float, nargs=2, metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--plot-type", "-p", choices=["scatter", "line", "bar"], default="scatter")
    parser.add_argument("--format", "-f", choices=["svg", "png", "pdf"], default=DEFAULT_FORMAT)
    parser.add_argument("--output", "-o")
    parser.add_argument("--help", "-h", action="help")
    return parser.parse_args()

def main() -> int:
    args = parse_args()
    logger = setup_logger()

    try:
        if args.output and len(args.inputs) != 1:
            raise ValueError("--output can only be used with one input file")

        figsize = tuple(args.figsize) if args.figsize is not None else None

        for input_name in args.inputs:
            input_path = Path(input_name)
            if not input_path.exists():
                raise FileNotFoundError(f"Input file not found: {input_path}")

            logger.info(f"Reading input data: {input_path}")
            raw_df, input_type, y_label = load_sexmer_table(input_path)
            logger.info(f"Detected input type: {input_type}; Y-axis: {y_label}")

            logger.info("Preparing Manhattan plot data")
            plot_df, chr_info = prepare_manhattan_data(raw_df)

            if args.output:
                output_file = Path(args.output)
            else:
                output_file = input_path.parent / f"{default_output_stem(input_path, input_type, args.chr, args.start, args.end)}.{args.format}"

            logger.info(f"Generating {args.format.upper()} Manhattan plot")
            create_plot(
                df=plot_df,
                chr_info=chr_info,
                output_file=output_file,
                y_label=y_label,
                plot_type=args.plot_type,
                figsize=figsize,
                target_chr=args.chr,
                start=args.start,
                end=args.end,
                ymax=args.ymax,
            )
            log_output(logger, f"Plot file: {output_file}")

        logger.info("Done")
        return 0
    except Exception as exc:
        logger.error(str(exc))
        return 1

if __name__ == "__main__":
    sys.exit(main())