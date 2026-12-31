#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# --- Tool binaries ---
SEXMER2_BIN="SEXmer2/SEXmer"
SEXMER1_BIN="SEXmer1/bin/SEXmer"
BBDUK_BIN="bbduk.sh"
MERYL_BIN="meryl"
MERYL_LOOKUP_BIN="meryl-lookup"
KMC_BIN="kmc"
KMC_TOOLS_BIN="kmc_tools"

# --- Inputs & output ---
SAMPLE_NAME="Amborella_F1"
MARKERS="Amborella_10M10F.FSK.fa"
READ1="Amborella.F1.SRR7500286_forward.fq.gz"
READ2="Amborella.F1.SRR7500286_reverse.fq.gz"
OUTDIR="./benchmark"
RESULTS_TSV="${OUTDIR}/3_reads_benchmark.tsv"

# --- Shared parameters ---
THREADS=10
MEM_GB=32
KMER_SIZE=21
MIN_HITS=1
STRICT_CPU_PIN=1      # 1 = pin to exact THREADS cores via taskset (Linux)
CLEAN_OUTPUTS=0       # 1 = remove tool outputs after measuring

# --- Toggles (1 = run, 0 = skip) ---
RUN_PE_SEXMER2=1
RUN_PE_SEXMER1=1
RUN_PE_BBDUK=1
RUN_PE_MERYL=1

RUN_SE_SEXMER2=1
RUN_SE_SEXMER1=1
RUN_SE_BBDUK=1
RUN_SE_MERYL=1
RUN_SE_KMC=1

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

count_fq_reads() {
    local f="$1"
    if [[ ! -f "$f" ]]; then
        echo "NA"
    elif [[ "$f" == *.gz ]]; then
        echo "$(( $(gzip -dc "$f" | wc -l) / 4 ))"
    else
        echo "$(( $(wc -l < "$f") / 4 ))"
    fi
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

append_tsv() {
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$2" "$SAMPLE_NAME" "$THREADS" "$MEM_GB" "$KMER_SIZE" "$MIN_HITS" \
        "$3" "$4" "$5" "$6" "$7" >> "$RESULTS_TSV"
}

# --- Pre-flight ---
[[ -r "$MARKERS" ]] || die "MARKERS not readable: ${MARKERS}"
[[ -r "$READ1" ]]   || die "READ1 not readable: ${READ1}"
if [[ "$RUN_PE_SEXMER2" -eq 1 || "$RUN_PE_SEXMER1" -eq 1 || "$RUN_PE_BBDUK" -eq 1 || "$RUN_PE_MERYL" -eq 1 ]]; then
    [[ -r "$READ2" ]] || die "READ2 not readable: ${READ2}"
fi
[[ -x /usr/bin/time ]] || die "/usr/bin/time not found"

[[ "$RUN_PE_SEXMER2" -eq 1 || "$RUN_SE_SEXMER2" -eq 1 ]] && check_bin "SEXmer2" "$SEXMER2_BIN"
[[ "$RUN_PE_SEXMER1" -eq 1 || "$RUN_SE_SEXMER1" -eq 1 ]] && check_bin "SEXmer1" "$SEXMER1_BIN"
[[ "$RUN_PE_BBDUK"   -eq 1 || "$RUN_SE_BBDUK"   -eq 1 ]] && check_bin "bbduk.sh" "$BBDUK_BIN"
[[ "$RUN_PE_MERYL"   -eq 1 || "$RUN_SE_MERYL"   -eq 1 ]] && { check_bin "meryl" "$MERYL_BIN"; check_bin "meryl-lookup" "$MERYL_LOOKUP_BIN"; }
[[ "$RUN_SE_KMC"     -eq 1 ]] && { check_bin "kmc" "$KMC_BIN"; check_bin "kmc_tools" "$KMC_TOOLS_BIN"; }

if [[ ! -s "$RESULTS_TSV" ]]; then
    printf 'mode\ttool\tsample\tthreads\tmem_budget_gb\tkmer_size\tmin_hits\twall_sec\tcpu_sec\tpeak_rss_mb\toutput_size_mb\tretained_records\n' \
        > "$RESULTS_TSV"
fi

# Build tiny marker DBs once (<1 s) for meryl-lookup and kmc_tools filter
MARKER_MERYL_DB="${OUTDIR}/markers.meryl"
if [[ "$RUN_PE_MERYL" -eq 1 || "$RUN_SE_MERYL" -eq 1 ]]; then
    rm -rf "$MARKER_MERYL_DB"
    "$MERYL_BIN" k="$KMER_SIZE" threads="$THREADS" memory="$MEM_GB" count "$MARKERS" output "$MARKER_MERYL_DB" >/dev/null 2>&1
fi

MARKER_KMC_DIR="${OUTDIR}/markers_kmc"
MARKER_KMC_DB="${MARKER_KMC_DIR}/markers"
if [[ "$RUN_SE_KMC" -eq 1 ]]; then
    rm -rf "$MARKER_KMC_DIR" && mkdir -p "$MARKER_KMC_DIR/tmp"
    "$KMC_BIN" -k"$KMER_SIZE" -ci1 -fm -t"$THREADS" "$MARKERS" "$MARKER_KMC_DB" "$MARKER_KMC_DIR/tmp" >/dev/null 2>&1
fi

bbduk_bin_args=()
[[ "$BBDUK_BIN" == */* ]] && bbduk_bin_args=(--bbduk-bin "$(dirname "$BBDUK_BIN")")

# ==============================================================================
# PART A: PAIRED-END READ EXTRACTION (R1 + R2)
# ==============================================================================

if [[ "$RUN_PE_SEXMER2" -eq 1 ]]; then
    log "PE: SEXmer2 reads"
    work="${OUTDIR}/pe_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    run_timed "pe_sexmer2" \
        "$SEXMER2_BIN" reads "$MARKERS" -r "${READ1},${READ2}" \
        -p "$SAMPLE_NAME" -k "$KMER_SIZE" -n "$MIN_HITS" -t "$THREADS" -o "$work"

    r1_out="${work}/${SAMPLE_NAME}.sexmer_1.fq.gz"
    r2_out="${work}/${SAMPLE_NAME}.sexmer_2.fq.gz"
    out_mb="$(add_float "$(size_mb "$r1_out")" "$(size_mb "$r2_out")")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "pe" "SEXmer2_reads" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_PE_SEXMER1" -eq 1 ]]; then
    log "PE: SEXmer1 reads"
    work="${OUTDIR}/pe_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "pe_sexmer1" \
        "$SEXMER1_BIN" reads "$MARKERS" -r "${READ1},${READ2}" \
        --prefix "$SAMPLE_NAME" -k "$KMER_SIZE" --hit "$MIN_HITS" \
        -t "$THREADS" -o "$work" --tmpdir "$tmp" "${bbduk_bin_args[@]}"

    r1_out="${work}/${SAMPLE_NAME}.sexmer_1.fq.gz"
    r2_out="${work}/${SAMPLE_NAME}.sexmer_2.fq.gz"
    out_mb="$(add_float "$(size_mb "$r1_out")" "$(size_mb "$r2_out")")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "pe" "SEXmer1_reads" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_PE_BBDUK" -eq 1 ]]; then
    log "PE: BBDuk"
    work="${OUTDIR}/pe_bbduk"
    rm -rf "$work" && mkdir -p "$work"
    r1_out="${work}/${SAMPLE_NAME}.bbduk_1.fq.gz"
    r2_out="${work}/${SAMPLE_NAME}.bbduk_2.fq.gz"

    run_timed "pe_bbduk" \
        "$BBDUK_BIN" -Xmx"${MEM_GB}g" \
        in="$READ1" in2="$READ2" ref="$MARKERS" \
        k="$KMER_SIZE" hdist=0 mm=f minkmerhits="$MIN_HITS" \
        outm="$r1_out" outm2="$r2_out" threads="$THREADS" overwrite=t

    out_mb="$(add_float "$(size_mb "$r1_out")" "$(size_mb "$r2_out")")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "pe" "BBDuk" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_PE_MERYL" -eq 1 ]]; then
    log "PE: meryl-lookup"
    work="${OUTDIR}/pe_meryl"
    rm -rf "$work" && mkdir -p "$work"
    r1_out="${work}/${SAMPLE_NAME}.meryl_1.fq.gz"
    r2_out="${work}/${SAMPLE_NAME}.meryl_2.fq.gz"

    run_timed "pe_meryl" \
        "$MERYL_LOOKUP_BIN" -include \
        -threads "$THREADS" -memory "$MEM_GB" \
        -sequence "$READ1" "$READ2" \
        -mers "$MARKER_MERYL_DB" \
        -output "$r1_out" "$r2_out"

    out_mb="$(add_float "$(size_mb "$r1_out")" "$(size_mb "$r2_out")")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "pe" "meryl_lookup" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# ==============================================================================
# PART B: SINGLE-END READ EXTRACTION (R1 only, includes kmc_tools filter)
# ==============================================================================

if [[ "$RUN_SE_SEXMER2" -eq 1 ]]; then
    log "SE: SEXmer2 reads"
    work="${OUTDIR}/se_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    run_timed "se_sexmer2" \
        "$SEXMER2_BIN" reads "$MARKERS" -r "$READ1" \
        -p "$SAMPLE_NAME" -k "$KMER_SIZE" -n "$MIN_HITS" -t "$THREADS" -o "$work"

    r1_out="${work}/${SAMPLE_NAME}.sexmer.fq.gz"
    out_mb="$(size_mb "$r1_out")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "se" "SEXmer2_reads" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_SE_SEXMER1" -eq 1 ]]; then
    log "SE: SEXmer1 reads"
    work="${OUTDIR}/se_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "se_sexmer1" \
        "$SEXMER1_BIN" reads "$MARKERS" -r "$READ1" \
        --prefix "$SAMPLE_NAME" -k "$KMER_SIZE" --hit "$MIN_HITS" \
        -t "$THREADS" -o "$work" --tmpdir "$tmp" "${bbduk_bin_args[@]}"

    r1_out="${work}/${SAMPLE_NAME}.sexmer.fq.gz"
    out_mb="$(size_mb "$r1_out")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "se" "SEXmer1_reads" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_SE_BBDUK" -eq 1 ]]; then
    log "SE: BBDuk"
    work="${OUTDIR}/se_bbduk"
    rm -rf "$work" && mkdir -p "$work"
    r1_out="${work}/${SAMPLE_NAME}.bbduk.fq.gz"

    run_timed "se_bbduk" \
        "$BBDUK_BIN" -Xmx"${MEM_GB}g" \
        in="$READ1" ref="$MARKERS" \
        k="$KMER_SIZE" hdist=0 mm=f minkmerhits="$MIN_HITS" \
        outm="$r1_out" threads="$THREADS" overwrite=t

    out_mb="$(size_mb "$r1_out")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "se" "BBDuk" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_SE_MERYL" -eq 1 ]]; then
    log "SE: meryl-lookup"
    work="${OUTDIR}/se_meryl"
    rm -rf "$work" && mkdir -p "$work"
    r1_out="${work}/${SAMPLE_NAME}.meryl.fq.gz"

    run_timed "se_meryl" \
        "$MERYL_LOOKUP_BIN" -include \
        -threads "$THREADS" -memory "$MEM_GB" \
        -sequence "$READ1" \
        -mers "$MARKER_MERYL_DB" \
        -output "$r1_out"

    out_mb="$(size_mb "$r1_out")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "se" "meryl_lookup" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

if [[ "$RUN_SE_KMC" -eq 1 ]]; then
    log "SE: kmc_tools filter"
    work="${OUTDIR}/se_kmc"
    rm -rf "$work" && mkdir -p "$work"
    r1_out="${work}/${SAMPLE_NAME}.kmc.fq"

    run_timed "se_kmc" \
        "$KMC_TOOLS_BIN" -t"$THREADS" filter "$MARKER_KMC_DB" "$READ1" -ci"$MIN_HITS" "$r1_out"

    out_mb="$(size_mb "$r1_out")"
    n_rec="$(count_fq_reads "$r1_out")"
    append_tsv "se" "kmc_tools_filter" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$n_rec"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

[[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$MARKER_MERYL_DB" "$MARKER_KMC_DIR"

log "Done -> ${RESULTS_TSV}"
column -t -s $'\t' "$RESULTS_TSV" 2>/dev/null || cat "$RESULTS_TSV"
