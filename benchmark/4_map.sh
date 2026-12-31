#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# --- Tool binaries ---
SEXMER2_BIN="SEXmer2/SEXmer"
SEXMER1_BIN="SEXmer1/bin/SEXmer"
BOWTIE2_BIN="bowtie2"
BOWTIE2_BUILD_BIN="bowtie2-build"
BWA_BIN="bwa"
MINIMAP2_BIN="minimap2"
BBMAP_BIN="bbmap.sh"
SAMTOOLS_BIN="samtools"

# --- Inputs & output ---
PREFIX="Amborella"
GENOME="Amborella_hap1.fa.gz"
MARKERS="Amborella_10M10F.FSK.fa"
READS1="Amborella_10F_FSK_1.fq.gz"
READS2="Amborella_10F_FSK_2.fq.gz"
OUTDIR="./benchmark"
RESULTS_TSV="${OUTDIR}/4_map_benchmark.tsv"

# --- Shared parameters ---
THREADS=10
MEM_GB=32
WINDOW=10000
STEP=2500
STRICT_CPU_PIN=1      # 1 = pin to exact THREADS cores via taskset (Linux)
CLEAN_OUTPUTS=0       # 1 = remove tool outputs after measuring

# --- Toggles (1 = run, 0 = skip) ---
RUN_KMER_SEXMER2=1
RUN_KMER_SEXMER1=1
RUN_KMER_BOWTIE2=1
RUN_KMER_BWA_ALN=1

RUN_READS_SEXMER2=1
RUN_READS_SEXMER1=1
RUN_READS_BBMAP=1
RUN_READS_MINIMAP2=1
RUN_READS_BWA_MEM=1
RUN_READS_BOWTIE2=1

# --- Helpers ---
OS_TYPE="$(uname -s)"
LOG_DIR="${OUTDIR}/logs"
mkdir -p "$OUTDIR" "$LOG_DIR"

export OMP_NUM_THREADS="$THREADS"
export RAYON_NUM_THREADS="$THREADS"

PIN_CMD=()
if [[ "$STRICT_CPU_PIN" -eq 1 && "$OS_TYPE" == "Linux" ]] && command -v taskset >/dev/null 2>&1; then
    PIN_CMD=(taskset -c "0-$((THREADS - 1))")
fi

SAMTOOLS_SORT_MEM="$(( MEM_GB * 512 / THREADS ))"
[[ "$SAMTOOLS_SORT_MEM" -lt 256 ]] && SAMTOOLS_SORT_MEM=256

log() { echo "[$(date '+%H:%M:%S')] $*" >&2; }
die() { echo "[Error] $*" >&2; exit 1; }

check_bin() {
    local name="$1" path="$2"
    if [[ "$path" == */* ]]; then
        [[ -x "$path" ]] || die "${name} not executable: ${path}"
    else
        command -v "$path" >/dev/null 2>&1 || die "${name} not found in PATH: ${path}"
    fi
}

size_mb() {
    [[ -e "$1" ]] && du -sk "$1" | awk '{printf "%.2f", $1 / 1024.0}' || echo "0.00"
}

LAST_WALL_SEC="0.00"
LAST_CPU_SEC="0.00"
LAST_PEAK_RSS_MB="0.00"

parse_time_file() {
    local tfile="$1"
    if [[ "$OS_TYPE" == "Darwin" ]]; then
        LAST_WALL_SEC="$(awk '/[0-9.]+[[:space:]]+real[[:space:]]+[0-9.]+[[:space:]]+user[[:space:]]+[0-9.]+[[:space:]]+sys/ {printf "%.2f", $1; exit}' "$tfile")"
        LAST_CPU_SEC="$(awk '/[0-9.]+[[:space:]]+real[[:space:]]+[0-9.]+[[:space:]]+user[[:space:]]+[0-9.]+[[:space:]]+sys/ {printf "%.2f", $3 + $5; exit}' "$tfile")"
        LAST_PEAK_RSS_MB="$(awk '/^[[:space:]]*[0-9]+[[:space:]]+maximum resident set size/ {printf "%.2f", $1 / 1048576.0; exit}' "$tfile")"
    else
        LAST_WALL_SEC="$(awk -F': ' '/Elapsed \(wall clock\) time/ {
            n = split($2, a, ":");
            if (n == 3) sec = a[1]*3600 + a[2]*60 + a[3];
            else if (n == 2) sec = a[1]*60 + a[2];
            else sec = a[1];
            printf "%.2f", sec; exit
        }' "$tfile")"
        LAST_CPU_SEC="$(awk -F': ' '
            /User time \(seconds\)/   { u = $2 }
            /System time \(seconds\)/ { s = $2 }
            END { printf "%.2f", u + s }
        ' "$tfile")"
        LAST_PEAK_RSS_MB="$(awk -F': ' '/Maximum resident set size/ {printf "%.2f", $2 / 1024.0; exit}' "$tfile")"
    fi
}

run_timed() {
    local label="$1"; shift
    local tfile="${LOG_DIR}/${label}.time"
    local lfile="${LOG_DIR}/${label}.log"
    if [[ "$OS_TYPE" == "Darwin" ]]; then
        /usr/bin/time -l "$@" >"$lfile" 2>"$tfile"
    else
        /usr/bin/time -v -o "$tfile" "${PIN_CMD[@]}" "$@" >"$lfile" 2>&1
    fi
    parse_time_file "$tfile"
}

add_float() { awk -v a="$1" -v b="$2" 'BEGIN {printf "%.2f", a + b}'; }
max_float() { awk -v a="$1" -v b="$2" 'BEGIN {printf "%.2f", (a > b ? a : b)}'; }

append_tsv() {
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$2" "$3" "$THREADS" "$MEM_GB" "$4" "$5" "$6" "$7" "$8" >> "$RESULTS_TSV"
}

# --- Pre-flight ---
[[ -r "$GENOME" ]]  || die "GENOME not readable: ${GENOME}"
[[ -r "$MARKERS" ]] || die "MARKERS not readable: ${MARKERS}"
[[ -x /usr/bin/time ]] || die "/usr/bin/time not found"

if [[ "$RUN_READS_SEXMER2" -eq 1 || "$RUN_READS_SEXMER1" -eq 1 || "$RUN_READS_BBMAP" -eq 1 || "$RUN_READS_MINIMAP2" -eq 1 || "$RUN_READS_BWA_MEM" -eq 1 || "$RUN_READS_BOWTIE2" -eq 1 ]]; then
    [[ -r "$READS1" ]] || die "READS1 not readable: ${READS1}"
    [[ -r "$READS2" ]] || die "READS2 not readable: ${READS2}"
fi

[[ "$RUN_KMER_SEXMER2"  -eq 1 || "$RUN_READS_SEXMER2" -eq 1 ]] && check_bin "SEXmer2" "$SEXMER2_BIN"
[[ "$RUN_KMER_SEXMER1"  -eq 1 || "$RUN_READS_SEXMER1" -eq 1 ]] && check_bin "SEXmer1" "$SEXMER1_BIN"
[[ "$RUN_KMER_BOWTIE2"  -eq 1 || "$RUN_READS_BOWTIE2" -eq 1 ]] && { check_bin "bowtie2" "$BOWTIE2_BIN"; check_bin "bowtie2-build" "$BOWTIE2_BUILD_BIN"; }
[[ "$RUN_KMER_BWA_ALN"  -eq 1 || "$RUN_READS_BWA_MEM" -eq 1 ]] && check_bin "bwa" "$BWA_BIN"
[[ "$RUN_READS_BBMAP"   -eq 1 ]] && check_bin "bbmap.sh" "$BBMAP_BIN"
[[ "$RUN_READS_MINIMAP2" -eq 1 ]] && check_bin "minimap2" "$MINIMAP2_BIN"
[[ "$RUN_READS_BBMAP" -eq 1 || "$RUN_READS_MINIMAP2" -eq 1 || "$RUN_READS_BWA_MEM" -eq 1 || "$RUN_READS_BOWTIE2" -eq 1 ]] && check_bin "samtools" "$SAMTOOLS_BIN"

if [[ ! -s "$RESULTS_TSV" ]]; then
    printf 'mode\ttool\tstage\tthreads\tmem_budget_gb\twall_sec\tcpu_sec\tpeak_rss_mb\toutput_size_mb\tmapped_count\n' \
        > "$RESULTS_TSV"
fi

# Shared Bowtie2 index cache
BT2_IDX_DIR="${OUTDIR}/bowtie2_index"
BT2_IDX_PREFIX="${BT2_IDX_DIR}/genome"
BT2_IDX_WALL="0.00"; BT2_IDX_CPU="0.00"; BT2_IDX_RSS="0.00"
BT2_IDX_READY=0

ensure_bt2_index() {
    if [[ "$BT2_IDX_READY" -eq 0 ]]; then
        log "Bowtie2 index (shared)"
        rm -rf "$BT2_IDX_DIR" && mkdir -p "$BT2_IDX_DIR"
        run_timed "bowtie2_index" "$BOWTIE2_BUILD_BIN" --threads "$THREADS" "$GENOME" "$BT2_IDX_PREFIX"
        BT2_IDX_WALL="$LAST_WALL_SEC"
        BT2_IDX_CPU="$LAST_CPU_SEC"
        BT2_IDX_RSS="$LAST_PEAK_RSS_MB"
        BT2_IDX_READY=1
    fi
}

# Shared BWA index cache
BWA_IDX_DIR="${OUTDIR}/bwa_index"
BWA_IDX_PREFIX="${BWA_IDX_DIR}/genome"
BWA_IDX_WALL="0.00"; BWA_IDX_CPU="0.00"; BWA_IDX_RSS="0.00"
BWA_IDX_READY=0

ensure_bwa_index() {
    if [[ "$BWA_IDX_READY" -eq 0 ]]; then
        log "BWA index (shared)"
        rm -rf "$BWA_IDX_DIR" && mkdir -p "$BWA_IDX_DIR"
        run_timed "bwa_index" "$BWA_BIN" index -p "$BWA_IDX_PREFIX" "$GENOME"
        BWA_IDX_WALL="$LAST_WALL_SEC"
        BWA_IDX_CPU="$LAST_CPU_SEC"
        BWA_IDX_RSS="$LAST_PEAK_RSS_MB"
        BWA_IDX_READY=1
    fi
}

# ==============================================================================
# PART A: EXACT K-MER MAPPING
# ==============================================================================

# --- A1. SEXmer2 map (k-mer only) ---
if [[ "$RUN_KMER_SEXMER2" -eq 1 ]]; then
    log "K-mer: SEXmer2 map"
    work="${OUTDIR}/kmer_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    run_timed "kmer_sexmer2" \
        "$SEXMER2_BIN" map "$GENOME" "$MARKERS" \
        -p "${PREFIX}_kmer" -w "$WINDOW" -s "$STEP" -t "$THREADS" -o "$work"

    out_mb="$(size_mb "$work")"
    hits="$(grep -h 'hits=' "${LOG_DIR}/kmer_sexmer2.log" "${LOG_DIR}/kmer_sexmer2.time" 2>/dev/null \
            | sed -n 's/.*hits=\([0-9,][0-9,]*\).*/\1/p' | tr -d ',' | tail -n 1 || true)"
    append_tsv "kmer" "SEXmer2_map_kmer" "map_windows" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${hits:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- A2. SEXmer1 map (k-mer only) ---
if [[ "$RUN_KMER_SEXMER1" -eq 1 ]]; then
    log "K-mer: SEXmer1 map"
    work="${OUTDIR}/kmer_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "kmer_sexmer1" \
        "$SEXMER1_BIN" map "$GENOME" "$MARKERS" \
        --prefix "${PREFIX}_kmer" -w "$WINDOW" -s "$STEP" -t "$THREADS" -o "$work" --tmpdir "$tmp"

    out_mb="$(size_mb "$work")"
    hits="$(grep -h 'Marker hits' "${LOG_DIR}/kmer_sexmer1.log" "${LOG_DIR}/kmer_sexmer1.time" 2>/dev/null \
            | sed -n 's/.*Marker hits[[:space:]]*:[[:space:]]*\([0-9][0-9]*\).*/\1/p' | tail -n 1 || true)"
    append_tsv "kmer" "SEXmer1_map_kmer" "map_windows" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${hits:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- A3. Bowtie2 (exact 0-mismatch, all hits) ---
if [[ "$RUN_KMER_BOWTIE2" -eq 1 ]]; then
    ensure_bt2_index
    log "K-mer: Bowtie2"
    work="${OUTDIR}/kmer_bowtie2"
    rm -rf "$work" && mkdir -p "$work"

    bt2_sam="${work}/${PREFIX}_kmer.bowtie2.sam"
    run_timed "kmer_bowtie2_align" \
        "$BOWTIE2_BIN" -f --end-to-end --score-min C,0,0 -L 21 -N 0 -a \
        -p "$THREADS" -x "$BT2_IDX_PREFIX" -U "$MARKERS" -S "$bt2_sam"

    tot_wall="$(add_float "$BT2_IDX_WALL" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$BT2_IDX_CPU" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$BT2_IDX_RSS" "$LAST_PEAK_RSS_MB")"
    sam_mb="$(size_mb "$bt2_sam")"
    hits="$(awk '$1 !~ /^@/ && $3 != "*" {c++} END {print c+0}' "$bt2_sam")"

    append_tsv "kmer" "Bowtie2_align"       "align_only"      "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$sam_mb" "$hits"
    append_tsv "kmer" "Bowtie2_index_align" "index_and_align" "$tot_wall"      "$tot_cpu"      "$tot_rss"          "$sam_mb" "$hits"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- A4. BWA-aln (exact 0-mismatch, 0-gap) ---
if [[ "$RUN_KMER_BWA_ALN" -eq 1 ]]; then
    ensure_bwa_index
    log "K-mer: BWA-aln"
    work="${OUTDIR}/kmer_bwa_aln"
    rm -rf "$work" && mkdir -p "$work"

    sai="${work}/${PREFIX}_kmer.sai"
    sam="${work}/${PREFIX}_kmer.bwa_aln.sam"

    run_timed "kmer_bwa_aln" \
        bash -c '
            set -euo pipefail
            "$1" aln -n 0 -o 0 -t "$2" "$3" "$4" > "$5"
            "$1" samse "$3" "$5" "$4" > "$6"
        ' _ "$BWA_BIN" "$THREADS" "$BWA_IDX_PREFIX" "$MARKERS" "$sai" "$sam"

    tot_wall="$(add_float "$BWA_IDX_WALL" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$BWA_IDX_CPU" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$BWA_IDX_RSS" "$LAST_PEAK_RSS_MB")"
    sam_mb="$(size_mb "$sam")"
    hits="$(awk '$1 !~ /^@/ && $3 != "*" {c++} END {print c+0}' "$sam")"

    append_tsv "kmer" "BWA_aln"            "align_only"      "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$sam_mb" "$hits"
    append_tsv "kmer" "BWA_aln_with_index" "index_and_align" "$tot_wall"      "$tot_cpu"      "$tot_rss"          "$sam_mb" "$hits"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# ==============================================================================
# PART B: PAIRED-END SHORT-READ MAPPING + DEPTH
# ==============================================================================

# --- B1. SEXmer2 map (k-mer + paired short reads + depth + 2 SVGs) ---
if [[ "$RUN_READS_SEXMER2" -eq 1 ]]; then
    log "Reads: SEXmer2 map -r"
    work="${OUTDIR}/reads_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    run_timed "reads_sexmer2" \
        "$SEXMER2_BIN" map "$GENOME" "$MARKERS" \
        -r "${READS1},${READS2}" -x auto \
        -p "${PREFIX}_reads" -w "$WINDOW" -s "$STEP" -t "$THREADS" -o "$work"

    out_mb="$(size_mb "$work")"
    mapped="$(grep -h 'aligned_reads=' "${LOG_DIR}/reads_sexmer2.log" "${LOG_DIR}/reads_sexmer2.time" 2>/dev/null \
              | sed -n 's/.*aligned_reads=\([0-9,][0-9,]*\)\/.*/\1/p' | tr -d ',' | tail -n 1 || true)"
    append_tsv "reads" "SEXmer2_map_reads" "map_align_depth" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${mapped:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- B2. SEXmer1 map (BBMap + window depth + 2 plots) ---
if [[ "$RUN_READS_SEXMER1" -eq 1 ]]; then
    log "Reads: SEXmer1 map -r"
    work="${OUTDIR}/reads_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "reads_sexmer1" \
        "$SEXMER1_BIN" map "$GENOME" "$MARKERS" \
        -r "${READS1},${READS2}" --seq-type short \
        --prefix "${PREFIX}_reads" -w "$WINDOW" -s "$STEP" -t "$THREADS" -o "$work" --tmpdir "$tmp"

    out_mb="$(size_mb "$work")"
    mapped="$(grep -h 'Alignments used' "${LOG_DIR}/reads_sexmer1.log" "${LOG_DIR}/reads_sexmer1.time" 2>/dev/null \
              | sed -n 's/.*Alignments used[[:space:]]*:[[:space:]]*\([0-9][0-9]*\).*/\1/p' | tail -n 1 || true)"
    append_tsv "reads" "SEXmer1_map_reads" "map_align_depth" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${mapped:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- B3. BBMap standalone (-Xmx capped) + samtools sort + depth ---
if [[ "$RUN_READS_BBMAP" -eq 1 ]]; then
    log "Reads: BBMap + samtools"
    work="${OUTDIR}/reads_bbmap"
    rm -rf "$work" && mkdir -p "$work/ref"

    bam="${work}/${PREFIX}.bbmap.sorted.bam"
    depth="${work}/${PREFIX}.bbmap.depth.tsv"

    run_timed "reads_bbmap" \
        bash -c '
            set -euo pipefail
            "$1" -Xmx"${2}g" ref="$3" path="$4" in="$5" in2="$6" \
                out=stdout.sam threads="$7" overwrite=t \
                | "$8" sort -@ "$7" -m "${9}M" -o "${10}" -
            "$8" depth "${10}" > "${11}"
        ' _ "$BBMAP_BIN" "$MEM_GB" "$GENOME" "$work/ref" "$READS1" "$READS2" \
            "$THREADS" "$SAMTOOLS_BIN" "$SAMTOOLS_SORT_MEM" "$bam" "$depth"

    out_mb="$(add_float "$(size_mb "$bam")" "$(size_mb "$depth")")"
    mapped="$("$SAMTOOLS_BIN" view -c -F 4 -F 256 -F 2048 "$bam")"
    append_tsv "reads" "BBMap_samtools" "align_and_depth" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$mapped"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- B4. Minimap2 (-ax sr) + samtools sort + depth ---
if [[ "$RUN_READS_MINIMAP2" -eq 1 ]]; then
    log "Reads: Minimap2 + samtools"
    work="${OUTDIR}/reads_minimap2"
    rm -rf "$work" && mkdir -p "$work"

    bam="${work}/${PREFIX}.minimap2.sorted.bam"
    depth="${work}/${PREFIX}.minimap2.depth.tsv"

    run_timed "reads_minimap2" \
        bash -c '
            set -euo pipefail
            "$1" -ax sr -t "$2" "$3" "$4" "$5" \
                | "$6" sort -@ "$2" -m "${7}M" -o "$8" -
            "$6" depth "$8" > "$9"
        ' _ "$MINIMAP2_BIN" "$THREADS" "$GENOME" "$READS1" "$READS2" \
            "$SAMTOOLS_BIN" "$SAMTOOLS_SORT_MEM" "$bam" "$depth"

    out_mb="$(add_float "$(size_mb "$bam")" "$(size_mb "$depth")")"
    mapped="$("$SAMTOOLS_BIN" view -c -F 4 -F 256 -F 2048 "$bam")"
    append_tsv "reads" "Minimap2_samtools" "align_and_depth" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$mapped"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- B5. BWA-MEM + samtools sort + depth ---
if [[ "$RUN_READS_BWA_MEM" -eq 1 ]]; then
    ensure_bwa_index
    log "Reads: BWA-MEM + samtools"
    work="${OUTDIR}/reads_bwa_mem"
    rm -rf "$work" && mkdir -p "$work"

    bam="${work}/${PREFIX}.bwamem.sorted.bam"
    depth="${work}/${PREFIX}.bwamem.depth.tsv"

    run_timed "reads_bwa_mem" \
        bash -c '
            set -euo pipefail
            "$1" mem -t "$2" "$3" "$4" "$5" \
                | "$6" sort -@ "$2" -m "${7}M" -o "$8" -
            "$6" depth "$8" > "$9"
        ' _ "$BWA_BIN" "$THREADS" "$BWA_IDX_PREFIX" "$READS1" "$READS2" \
            "$SAMTOOLS_BIN" "$SAMTOOLS_SORT_MEM" "$bam" "$depth"

    tot_wall="$(add_float "$BWA_IDX_WALL" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$BWA_IDX_CPU" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$BWA_IDX_RSS" "$LAST_PEAK_RSS_MB")"
    out_mb="$(add_float "$(size_mb "$bam")" "$(size_mb "$depth")")"
    mapped="$("$SAMTOOLS_BIN" view -c -F 4 -F 256 -F 2048 "$bam")"

    append_tsv "reads" "BWA_MEM_samtools"   "align_and_depth"   "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$mapped"
    append_tsv "reads" "BWA_MEM_with_index" "index_align_depth" "$tot_wall"      "$tot_cpu"      "$tot_rss"          "$out_mb" "$mapped"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- B6. Bowtie2 + samtools sort + depth ---
if [[ "$RUN_READS_BOWTIE2" -eq 1 ]]; then
    ensure_bt2_index
    log "Reads: Bowtie2 + samtools"
    work="${OUTDIR}/reads_bowtie2"
    rm -rf "$work" && mkdir -p "$work"

    bam="${work}/${PREFIX}.bowtie2.sorted.bam"
    depth="${work}/${PREFIX}.bowtie2.depth.tsv"

    run_timed "reads_bowtie2" \
        bash -c '
            set -euo pipefail
            "$1" -p "$2" -x "$3" -1 "$4" -2 "$5" \
                | "$6" sort -@ "$2" -m "${7}M" -o "$8" -
            "$6" depth "$8" > "$9"
        ' _ "$BOWTIE2_BIN" "$THREADS" "$BT2_IDX_PREFIX" "$READS1" "$READS2" \
            "$SAMTOOLS_BIN" "$SAMTOOLS_SORT_MEM" "$bam" "$depth"

    tot_wall="$(add_float "$BT2_IDX_WALL" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$BT2_IDX_CPU" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$BT2_IDX_RSS" "$LAST_PEAK_RSS_MB")"
    out_mb="$(add_float "$(size_mb "$bam")" "$(size_mb "$depth")")"
    mapped="$("$SAMTOOLS_BIN" view -c -F 4 -F 256 -F 2048 "$bam")"

    append_tsv "reads" "Bowtie2_samtools"   "align_and_depth"   "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$mapped"
    append_tsv "reads" "Bowtie2_with_index" "index_align_depth" "$tot_wall"      "$tot_cpu"      "$tot_rss"          "$out_mb" "$mapped"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

[[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$BT2_IDX_DIR" "$BWA_IDX_DIR"

log "Done -> ${RESULTS_TSV}"
column -t -s $'\t' "$RESULTS_TSV" 2>/dev/null || cat "$RESULTS_TSV"
