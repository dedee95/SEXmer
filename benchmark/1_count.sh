#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# --- Tool binaries ---
SEXMER2_BIN="SEXmer2/SEXmer"
SEXMER1_BIN="SEXmer1/bin/SEXmer"
KMC_BIN="kmc"
KMC_DUMP_BIN="kmc_dump"
JELLYFISH_BIN="jellyfish"
MERYL_BIN="meryl"
DECOMPRESS_BIN="gzip"

# --- Input & output ---
SAMPLE_NAME="Amborella_M1"
READ1="Amborella.M1_1.fq.gz"
READ2="Amborella.M1_2.fq.gz"
OUTDIR="./benchmark"
RESULTS_TSV="${OUTDIR}/1_count_benchmark.tsv"

# --- Shared parameters ---
THREADS=10
MEM_GB=32
KMER_SIZE=21
MIN_KMER=1
JF_HASH_SIZE="2G"     # ~10-14 GiB RAM for k=21 (within MEM_GB=32)
STRICT_CPU_PIN=1      # 1 = pin to exact THREADS cores via taskset (Linux)
CLEAN_OUTPUTS=0       # 1 = remove tool outputs after measuring size & k-mer count

# --- Toggles (1 = run, 0 = skip) ---
RUN_SEXMER2=1
RUN_SEXMER1=1
RUN_KMC3=1
RUN_JELLYFISH=1
RUN_MERYL=1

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
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$2" "$SAMPLE_NAME" "$THREADS" "$MEM_GB" "$KMER_SIZE" "$MIN_KMER" \
        "$3" "$4" "$5" "$6" "$7" >> "$RESULTS_TSV"
}

# --- Pre-flight ---
[[ -r "$READ1" ]] || die "READ1 not readable: ${READ1}"
[[ -r "$READ2" ]] || die "READ2 not readable: ${READ2}"
[[ -x /usr/bin/time ]] || die "/usr/bin/time not found"

[[ "$RUN_SEXMER2"   -eq 1 ]] && check_bin "SEXmer2"   "$SEXMER2_BIN"
[[ "$RUN_SEXMER1"   -eq 1 ]] && check_bin "SEXmer1"   "$SEXMER1_BIN"
[[ "$RUN_KMC3"      -eq 1 ]] && { check_bin "kmc" "$KMC_BIN"; check_bin "kmc_dump" "$KMC_DUMP_BIN"; }
[[ "$RUN_JELLYFISH" -eq 1 ]] && { check_bin "jellyfish" "$JELLYFISH_BIN"; check_bin "decompress" "$DECOMPRESS_BIN"; }
[[ "$RUN_MERYL"     -eq 1 ]] && check_bin "meryl"     "$MERYL_BIN"

if [[ ! -s "$RESULTS_TSV" ]]; then
    printf 'tool\tstage\tsample\tthreads\tmem_budget_gb\tkmer_size\tmin_kmer\twall_sec\tcpu_sec\tpeak_rss_mb\toutput_size_mb\tunique_kmers\n' \
        > "$RESULTS_TSV"
fi

# --- 1. SEXmer2 count ---
if [[ "$RUN_SEXMER2" -eq 1 ]]; then
    log "SEXmer2 count"
    work="${OUTDIR}/sexmer2"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "sexmer2_count" \
        "$SEXMER2_BIN" count "$READ1" "$READ2" \
        -p "$SAMPLE_NAME" -k "$KMER_SIZE" --min-kmer "$MIN_KMER" \
        --mem "${MEM_GB}G" -t "$THREADS" -o "$work" --tmpdir "$tmp"

    out_mb="$(size_mb "${work}/${SAMPLE_NAME}.kmers.skd")"
    uk="$(grep -h 'unique_kmers=' "${LOG_DIR}/sexmer2_count.log" "${LOG_DIR}/sexmer2_count.time" 2>/dev/null \
          | sed -n 's/.*unique_kmers=\([0-9,][0-9,]*\).*/\1/p' | tr -d ',' | tail -n 1 || true)"
    append_tsv "SEXmer2_count" "count_skd" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${uk:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 2. SEXmer1 dump ---
if [[ "$RUN_SEXMER1" -eq 1 ]]; then
    log "SEXmer1 dump"
    work="${OUTDIR}/sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    kmc_bin_args=()
    [[ "$KMC_BIN" == */* ]] && kmc_bin_args=(--kmc-bin "$(dirname "$KMC_BIN")")

    run_timed "sexmer1_dump" \
        "$SEXMER1_BIN" dump --prefix "$SAMPLE_NAME" "$READ1" "$READ2" \
        -k "$KMER_SIZE" --min-count "$MIN_KMER" -t "$THREADS" \
        -o "$work" --tmpdir "$tmp" "${kmc_bin_args[@]}"

    dump_gz="${work}/${SAMPLE_NAME}.dump.gz"
    out_mb="$(size_mb "$dump_gz")"
    uk="$("$DECOMPRESS_BIN" -dc "$dump_gz" | wc -l | awk '{print $1}')"
    append_tsv "SEXmer1_dump" "count_dump_gz" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$uk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 3. KMC3 (kmc + kmc_dump) ---
if [[ "$RUN_KMC3" -eq 1 ]]; then
    log "KMC3"
    work="${OUTDIR}/kmc3"; db_dir="${work}/db"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$db_dir" "$tmp"

    flist="${work}/inputs.lst"
    printf '%s\n%s\n' "$READ1" "$READ2" > "$flist"
    kmc_db="${db_dir}/${SAMPLE_NAME}"
    kmc_txt="${work}/${SAMPLE_NAME}.kmc_dump.txt"

    run_timed "kmc3_count" \
        "$KMC_BIN" -k"${KMER_SIZE}" -ci"${MIN_KMER}" -cs4294967295 \
        -m"${MEM_GB}" -sm -t"${THREADS}" -fq @"${flist}" "${kmc_db}" "${tmp}"
    kmc_wall="$LAST_WALL_SEC"; kmc_cpu="$LAST_CPU_SEC"; kmc_rss="$LAST_PEAK_RSS_MB"
    kmc_db_mb="$(size_mb "$db_dir")"

    run_timed "kmc3_dump" \
        "$KMC_DUMP_BIN" -ci"${MIN_KMER}" "${kmc_db}" "${kmc_txt}"

    tot_wall="$(add_float "$kmc_wall" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$kmc_cpu" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$kmc_rss" "$LAST_PEAK_RSS_MB")"
    txt_mb="$(size_mb "$kmc_txt")"
    uk="$(wc -l < "$kmc_txt" | awk '{print $1}')"

    append_tsv "KMC3_count"      "count_only"     "$kmc_wall" "$kmc_cpu" "$kmc_rss" "$kmc_db_mb" "$uk"
    append_tsv "KMC3_count_dump" "count_and_dump" "$tot_wall" "$tot_cpu" "$tot_rss" "$txt_mb"    "$uk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 4. Jellyfish (count + dump) ---
if [[ "$RUN_JELLYFISH" -eq 1 ]]; then
    log "Jellyfish"
    work="${OUTDIR}/jellyfish"
    rm -rf "$work" && mkdir -p "$work"

    jf_db="${work}/${SAMPLE_NAME}.jf"
    jf_txt="${work}/${SAMPLE_NAME}.jf_dump.tsv"

    run_timed "jellyfish_count" \
        bash -c '
            set -euo pipefail
            "$1" count -C -m "$2" -s "$3" -t "$4" -F 2 -o "$5" \
                <("$6" -dc "$7") <("$6" -dc "$8")
            if [[ ! -f "$5" ]] && ls "${5}_"* >/dev/null 2>&1; then
                "$1" merge -o "$5" "${5}_"*
                rm -f "${5}_"*
            fi
        ' _ "$JELLYFISH_BIN" "$KMER_SIZE" "$JF_HASH_SIZE" "$THREADS" "$jf_db" "$DECOMPRESS_BIN" "$READ1" "$READ2"
    jf_wall="$LAST_WALL_SEC"; jf_cpu="$LAST_CPU_SEC"; jf_rss="$LAST_PEAK_RSS_MB"

    run_timed "jellyfish_dump" \
        "$JELLYFISH_BIN" dump -c -t -L "$MIN_KMER" -o "$jf_txt" "$jf_db"

    tot_wall="$(add_float "$jf_wall" "$LAST_WALL_SEC")"
    tot_cpu="$(add_float "$jf_cpu" "$LAST_CPU_SEC")"
    tot_rss="$(max_float "$jf_rss" "$LAST_PEAK_RSS_MB")"
    out_mb="$(size_mb "$jf_txt")"
    uk="$(wc -l < "$jf_txt" | awk '{print $1}')"

    append_tsv "Jellyfish_count_dump" "count_and_dump" "$tot_wall" "$tot_cpu" "$tot_rss" "$out_mb" "$uk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 5. Meryl (count + optional greater-than filter) ---
if [[ "$RUN_MERYL" -eq 1 ]]; then
    log "Meryl"
    work="${OUTDIR}/meryl"
    rm -rf "$work" && mkdir -p "$work"

    meryl_raw="${work}/${SAMPLE_NAME}.raw.meryl"
    meryl_final="$meryl_raw"

    run_timed "meryl_count" \
        "$MERYL_BIN" k="${KMER_SIZE}" threads="${THREADS}" memory="${MEM_GB}" \
        count "$READ1" "$READ2" output "$meryl_raw"
    tot_wall="$LAST_WALL_SEC"; tot_cpu="$LAST_CPU_SEC"; tot_rss="$LAST_PEAK_RSS_MB"
    stage="count_only"

    if [[ "$MIN_KMER" -gt 1 ]]; then
        meryl_final="${work}/${SAMPLE_NAME}.filt.meryl"
        run_timed "meryl_filter" \
            "$MERYL_BIN" threads="${THREADS}" memory="${MEM_GB}" \
            greater-than "$((MIN_KMER - 1))" "$meryl_raw" output "$meryl_final"
        tot_wall="$(add_float "$tot_wall" "$LAST_WALL_SEC")"
        tot_cpu="$(add_float "$tot_cpu" "$LAST_CPU_SEC")"
        tot_rss="$(max_float "$tot_rss" "$LAST_PEAK_RSS_MB")"
        stage="count_and_filter"
    fi

    out_mb="$(size_mb "$meryl_final")"
    uk="$("$MERYL_BIN" statistics "$meryl_final" 2>/dev/null | awk '/distinct/ {print $2; exit}' || true)"

    append_tsv "Meryl" "$stage" "$tot_wall" "$tot_cpu" "$tot_rss" "$out_mb" "${uk:-NA}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

log "Done -> ${RESULTS_TSV}"
column -t -s $'\t' "$RESULTS_TSV" 2>/dev/null || cat "$RESULTS_TSV"
