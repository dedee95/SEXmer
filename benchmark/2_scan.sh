#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# --- Tool binaries ---
SEXMER2_BIN="SEXmer2/SEXmer"
SEXMER1_BIN="SEXmer1/bin/SEXmer"
KMC_BIN="kmc"
KMC_DUMP_BIN="kmc_dump"
KMC_TOOLS_BIN="kmc_tools"
MERYL_BIN="meryl"

# --- Inputs & output ---
COHORT_NAME="Amborella_3M3F"
MALE_DIR="./1.male"
FEMALE_DIR="./2.female"
MALE_SAMPLES=("Amborella.M1.SRR7500285" "Amborella.M2.SRR7500281" "Amborella.M3.SRR7500288")
FEMALE_SAMPLES=("Amborella.F1.SRR7500286" "Amborella.F2.SRR7500279" "Amborella.F3.SRR7500280")

PREP_DIR="./prep_dbs"
OUTDIR="./benchmark"
RESULTS_TSV="${OUTDIR}/2_scan_benchmark.tsv"

# --- Phase 1 (untimed prep) vs Phase 2 (timed benchmark) budgets ---
PREP_THREADS=32
PREP_MEM_GB=64

THREADS=10
MEM_GB=32
KMER_SIZE=21
MIN_KMER=1
MIN_COUNT=10
MAX_COUNT=1000
STRICT_CPU_PIN=1      # 1 = pin Phase 2 to exact THREADS cores via taskset (Linux)
CLEAN_OUTPUTS=0       # 1 = remove Phase 2 scan outputs after measuring

# --- Toggles (1 = run, 0 = skip) ---
RUN_SEXMER2=1
RUN_SEXMER1=1
RUN_KMC3=1
RUN_MERYL=1

# --- Helpers ---
OS_TYPE="$(uname -s)"
LOG_DIR="${OUTDIR}/logs"
mkdir -p "$PREP_DIR" "$OUTDIR" "$LOG_DIR"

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

join_csv() { local IFS=','; echo "$*"; }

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

append_tsv() {
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$COHORT_NAME" "$THREADS" "$MEM_GB" "$2" "$3" "$4" "$5" "$6" "$7" >> "$RESULTS_TSV"
}

# --- Pre-flight ---
[[ -x /usr/bin/time ]] || die "/usr/bin/time not found"
[[ "$RUN_SEXMER2" -eq 1 ]] && check_bin "SEXmer2" "$SEXMER2_BIN"
[[ "$RUN_SEXMER1" -eq 1 ]] && { check_bin "SEXmer1" "$SEXMER1_BIN"; check_bin "kmc" "$KMC_BIN"; }
[[ "$RUN_KMC3"    -eq 1 ]] && { check_bin "kmc" "$KMC_BIN"; check_bin "kmc_dump" "$KMC_DUMP_BIN"; check_bin "kmc_tools" "$KMC_TOOLS_BIN"; }
[[ "$RUN_MERYL"   -eq 1 ]] && check_bin "meryl" "$MERYL_BIN"

for s in "${MALE_SAMPLES[@]}"; do
    [[ -r "${MALE_DIR}/${s}_forward.fq.gz" && -r "${MALE_DIR}/${s}_reverse.fq.gz" ]] || die "Missing male reads: ${s}"
done
for s in "${FEMALE_SAMPLES[@]}"; do
    [[ -r "${FEMALE_DIR}/${s}_forward.fq.gz" && -r "${FEMALE_DIR}/${s}_reverse.fq.gz" ]] || die "Missing female reads: ${s}"
done

if [[ ! -s "$RESULTS_TSV" ]]; then
    printf 'tool\tcohort\tthreads\tmem_budget_gb\twall_sec\tcpu_sec\tpeak_rss_mb\toutput_size_mb\tmsk_count\tfsk_count\n' \
        > "$RESULTS_TSV"
fi

# ==============================================================================
# PHASE 1: UNTIMED DATA PREPARATION (uses PREP_THREADS & PREP_MEM_GB; resumable)
# ==============================================================================
export OMP_NUM_THREADS="$PREP_THREADS"
export RAYON_NUM_THREADS="$PREP_THREADS"

prep_all_samples() {
    local sex="$1" dir="$2"
    shift 2
    local samples=("$@")

    for s in "${samples[@]}"; do
        local r1="${dir}/${s}_forward.fq.gz"
        local r2="${dir}/${s}_reverse.fq.gz"

        if [[ "$RUN_SEXMER2" -eq 1 ]]; then
            local d="${PREP_DIR}/skd/${sex}"; mkdir -p "$d/tmp"
            if [[ ! -f "${d}/${s}.kmers.skd" ]]; then
                log "Prep [SEXmer2]: ${s}"
                "$SEXMER2_BIN" count "$r1" "$r2" -p "$s" -k "$KMER_SIZE" \
                    --min-kmer "$MIN_KMER" --mem "${PREP_MEM_GB}G" -t "$PREP_THREADS" \
                    -o "$d" --tmpdir "$d/tmp" >/dev/null 2>&1
            fi
        fi

        if [[ "$RUN_SEXMER1" -eq 1 ]]; then
            local d="${PREP_DIR}/dump/${sex}"; mkdir -p "$d/tmp"
            if [[ ! -f "${d}/${s}.dump.gz" ]]; then
                log "Prep [SEXmer1]: ${s}"
                kmc_arg=()
                [[ "$KMC_BIN" == */* ]] && kmc_arg=(--kmc-bin "$(dirname "$KMC_BIN")")
                "$SEXMER1_BIN" dump --prefix "$s" "$r1" "$r2" -k "$KMER_SIZE" \
                    --min-count "$MIN_KMER" -t "$PREP_THREADS" \
                    -o "$d" --tmpdir "$d/tmp" "${kmc_arg[@]}" >/dev/null 2>&1
            fi
        fi

        if [[ "$RUN_KMC3" -eq 1 ]]; then
            local d="${PREP_DIR}/kmc/${sex}"; mkdir -p "$d/tmp"
            if [[ ! -f "${d}/${s}.kmc_pre" ]]; then
                log "Prep [KMC3]: ${s}"
                printf '%s\n%s\n' "$r1" "$r2" > "${d}/${s}.lst"
                "$KMC_BIN" -k"$KMER_SIZE" -ci"$MIN_KMER" -cs4294967295 \
                    -m"$PREP_MEM_GB" -sm -t"$PREP_THREADS" -fq \
                    @"${d}/${s}.lst" "${d}/${s}" "$d/tmp" >/dev/null 2>&1
            fi
        fi

        if [[ "$RUN_MERYL" -eq 1 ]]; then
            local d="${PREP_DIR}/meryl/${sex}"; mkdir -p "$d"
            if [[ ! -d "${d}/${s}.meryl" ]]; then
                log "Prep [Meryl]: ${s}"
                if [[ "$MIN_KMER" -gt 1 ]]; then
                    rm -rf "${d}/${s}.raw.meryl"
                    "$MERYL_BIN" k="$KMER_SIZE" threads="$PREP_THREADS" memory="$PREP_MEM_GB" \
                        count "$r1" "$r2" output "${d}/${s}.raw.meryl" >/dev/null 2>&1
                    "$MERYL_BIN" threads="$PREP_THREADS" memory="$PREP_MEM_GB" \
                        greater-than "$((MIN_KMER - 1))" "${d}/${s}.raw.meryl" \
                        output "${d}/${s}.meryl" >/dev/null 2>&1
                    rm -rf "${d}/${s}.raw.meryl"
                else
                    "$MERYL_BIN" k="$KMER_SIZE" threads="$PREP_THREADS" memory="$PREP_MEM_GB" \
                        count "$r1" "$r2" output "${d}/${s}.meryl" >/dev/null 2>&1
                fi
            fi
        fi
    done
}

log "=== Phase 1: Preparing databases (t=${PREP_THREADS}, mem=${PREP_MEM_GB}G) ==="
prep_all_samples "male"   "$MALE_DIR"   "${MALE_SAMPLES[@]}"
prep_all_samples "female" "$FEMALE_DIR" "${FEMALE_SAMPLES[@]}"

# ==============================================================================
# PHASE 2: TIMED SCAN BENCHMARK (strict THREADS=10, MEM_GB=32, taskset pinned)
# ==============================================================================
export OMP_NUM_THREADS="$THREADS"
export RAYON_NUM_THREADS="$THREADS"

log "=== Phase 2: Benchmarking scan (t=${THREADS}, mem=${MEM_GB}G) ==="

# --- 1. SEXmer2 scan ---
if [[ "$RUN_SEXMER2" -eq 1 ]]; then
    log "Scan: SEXmer2"
    work="${OUTDIR}/scan_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    m_files=(); f_files=()
    for s in "${MALE_SAMPLES[@]}";   do m_files+=("${PREP_DIR}/skd/male/${s}.kmers.skd"); done
    for s in "${FEMALE_SAMPLES[@]}"; do f_files+=("${PREP_DIR}/skd/female/${s}.kmers.skd"); done

    run_timed "scan_sexmer2" \
        "$SEXMER2_BIN" scan \
        -m "$(join_csv "${m_files[@]}")" \
        -f "$(join_csv "${f_files[@]}")" \
        -p "$COHORT_NAME" -c "$MIN_COUNT" -C "$MAX_COUNT" \
        -t "$THREADS" -o "$work"

    out_mb="$(size_mb "$work")"
    msk="$(grep -c '^>' "${work}/${COHORT_NAME}.MSK.fa" 2>/dev/null || echo 0)"
    fsk="$(grep -c '^>' "${work}/${COHORT_NAME}.FSK.fa" 2>/dev/null || echo 0)"
    append_tsv "SEXmer2_scan" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$msk" "$fsk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 2. SEXmer1 scan ---
if [[ "$RUN_SEXMER1" -eq 1 ]]; then
    log "Scan: SEXmer1"
    work="${OUTDIR}/scan_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    m_files=(); f_files=()
    for s in "${MALE_SAMPLES[@]}";   do m_files+=("${PREP_DIR}/dump/male/${s}.dump.gz"); done
    for s in "${FEMALE_SAMPLES[@]}"; do f_files+=("${PREP_DIR}/dump/female/${s}.dump.gz"); done

    run_timed "scan_sexmer1" \
        "$SEXMER1_BIN" scan \
        -m "$(join_csv "${m_files[@]}")" \
        -f "$(join_csv "${f_files[@]}")" \
        --prefix "$COHORT_NAME" --min-count "$MIN_COUNT" --max-count "$MAX_COUNT" \
        --mem "${MEM_GB}G" -t "$THREADS" -o "$work" --tmpdir "$tmp"

    out_mb="$(size_mb "$work")"
    msk="$(grep -c '^>' "${work}/${COHORT_NAME}.MSK.fa" 2>/dev/null || echo 0)"
    fsk="$(grep -c '^>' "${work}/${COHORT_NAME}.FSK.fa" 2>/dev/null || echo 0)"
    append_tsv "SEXmer1_scan" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$msk" "$fsk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 3. kmc_tools complex (MSK + FSK) ---
if [[ "$RUN_KMC3" -eq 1 ]]; then
    log "Scan: kmc_tools complex"
    work="${OUTDIR}/scan_kmc3"
    rm -rf "$work" && mkdir -p "$work"

    m_in=""; f_in=""; m_int=""; f_int=""; m_uni=""; f_uni=""
    for i in "${!MALE_SAMPLES[@]}"; do
        idx=$((i + 1))
        m_in+="m${idx} = ${PREP_DIR}/kmc/male/${MALE_SAMPLES[$i]}"$'\n'
        [[ -z "$m_int" ]] && m_int="m${idx}" || m_int+=" * sum m${idx}"
        [[ -z "$m_uni" ]] && m_uni="m${idx}" || m_uni+=" + m${idx}"
    done
    for i in "${!FEMALE_SAMPLES[@]}"; do
        idx=$((i + 1))
        f_in+="f${idx} = ${PREP_DIR}/kmc/female/${FEMALE_SAMPLES[$i]}"$'\n'
        [[ -z "$f_int" ]] && f_int="f${idx}" || f_int+=" * sum f${idx}"
        [[ -z "$f_uni" ]] && f_uni="f${idx}" || f_uni+=" + f${idx}"
    done

    msk_op="${work}/msk.op"
    fsk_op="${work}/fsk.op"
    msk_db="${work}/${COHORT_NAME}.MSK"
    fsk_db="${work}/${COHORT_NAME}.FSK"

    cat > "$msk_op" <<EOF
INPUT:
${m_in}${f_in}OUTPUT:
${msk_db} = (${m_int}) - (${f_uni})
OUTPUT_PARAMS:
-ci${MIN_COUNT} -cx${MAX_COUNT}
EOF

    cat > "$fsk_op" <<EOF
INPUT:
${m_in}${f_in}OUTPUT:
${fsk_db} = (${f_int}) - (${m_uni})
OUTPUT_PARAMS:
-ci${MIN_COUNT} -cx${MAX_COUNT}
EOF

    run_timed "scan_kmc3" \
        bash -c '
            set -euo pipefail
            "$1" -t"$2" complex "$3"
            "$1" -t"$2" complex "$4"
        ' _ "$KMC_TOOLS_BIN" "$THREADS" "$msk_op" "$fsk_op"

    out_mb="$(size_mb "$work")"
    msk="$("$KMC_DUMP_BIN" "$msk_db" /dev/stdout 2>/dev/null | wc -l | awk '{print $1}')"
    fsk="$("$KMC_DUMP_BIN" "$fsk_db" /dev/stdout 2>/dev/null | wc -l | awk '{print $1}')"
    append_tsv "KMC3_complex" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$msk" "$fsk"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 4. Meryl (intersect-sum + range filter + difference for MSK & FSK) ---
if [[ "$RUN_MERYL" -eq 1 ]]; then
    log "Scan: Meryl"
    work="${OUTDIR}/scan_meryl"
    rm -rf "$work" && mkdir -p "$work"

    m_dbs=(); f_dbs=()
    for s in "${MALE_SAMPLES[@]}";   do m_dbs+=("${PREP_DIR}/meryl/male/${s}.meryl"); done
    for s in "${FEMALE_SAMPLES[@]}"; do f_dbs+=("${PREP_DIR}/meryl/female/${s}.meryl"); done

    msk_db="${work}/${COHORT_NAME}.MSK.meryl"
    fsk_db="${work}/${COHORT_NAME}.FSK.meryl"
    gt_val="$((MIN_COUNT - 1))"
    lt_val="$((MAX_COUNT + 1))"

    run_timed "scan_meryl" \
        bash -c '
            set -euo pipefail
            meryl="$1"; t="$2"; mem="$3"; gt="$4"; lt="$5"; msk="$6"; fsk="$7"; nm="$8"; shift 8
            m_arr=("${@:1:$nm}")
            f_arr=("${@:$((nm + 1))}")
            "$meryl" threads="$t" memory="$mem" \
                difference [ greater-than "$gt" [ less-than "$lt" [ intersect-sum "${m_arr[@]}" ] ] ] \
                "${f_arr[@]}" output "$msk"
            "$meryl" threads="$t" memory="$mem" \
                difference [ greater-than "$gt" [ less-than "$lt" [ intersect-sum "${f_arr[@]}" ] ] ] \
                "${m_arr[@]}" output "$fsk"
        ' _ "$MERYL_BIN" "$THREADS" "$MEM_GB" "$gt_val" "$lt_val" "$msk_db" "$fsk_db" \
            "${#m_dbs[@]}" "${m_dbs[@]}" "${f_dbs[@]}"

    out_mb="$(size_mb "$work")"
    msk="$("$MERYL_BIN" statistics "$msk_db" 2>/dev/null | awk '/distinct/ {print $2; exit}' || echo 0)"
    fsk="$("$MERYL_BIN" statistics "$fsk_db" 2>/dev/null | awk '/distinct/ {print $2; exit}' || echo 0)"
    append_tsv "Meryl_setops" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "${msk:-0}" "${fsk:-0}"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

log "Done -> ${RESULTS_TSV}"
column -t -s $'\t' "$RESULTS_TSV" 2>/dev/null || cat "$RESULTS_TSV"
