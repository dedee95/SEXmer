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

# --- Inputs & output (reuses prep_dbs/ from 2_scan.sh) ---
PREFIX="Amborella_6samples"
SEX_TYPE="ZW"
MARKERS="Amborella_10M10F.FSK.fa"
PREP_DIR="../2.scan_benchmark/prep_dbs"
MALE_SAMPLES=("Amborella.M1.SRR7500285" "Amborella.M2.SRR7500281" "Amborella.M3.SRR7500288")
FEMALE_SAMPLES=("Amborella.F1.SRR7500286" "Amborella.F2.SRR7500279" "Amborella.F3.SRR7500280")
SAMPLE_LABELS=("M1" "M2" "M3" "F1" "F2" "F3")

OUTDIR="./benchmark"
RESULTS_TSV="${OUTDIR}/5_assign_benchmark.tsv"

# --- Shared parameters ---
THREADS=10
MEM_GB=32
KMER_SIZE=21
STRICT_CPU_PIN=1      # 1 = pin to exact THREADS cores via taskset (Linux)
CLEAN_OUTPUTS=0       # 1 = remove tool outputs after measuring

# --- Toggles (1 = run, 0 = skip) ---
RUN_SEXMER2=1
RUN_SEXMER2_SIC=1
RUN_SEXMER1=1
RUN_KMC3=1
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

count_correct_calls() {
    local f="$1"
    [[ -f "$f" ]] || { echo "NA"; return; }
    awk -F'\t' '
        $1 == "sample" { in_tbl = 1; next }
        in_tbl && NF >= 2 {
            s = $1; a = tolower($2);
            if ((s ~ /^M/ && a == "male") || (s ~ /^F/ && a == "female")) ok++;
            next
        }
        in_tbl && NF == 0 { in_tbl = 0 }
        END { print ok + 0 }
    ' "$f"
}

N_SAMPLES="$(( ${#MALE_SAMPLES[@]} + ${#FEMALE_SAMPLES[@]} ))"

append_tsv() {
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$N_SAMPLES" "$THREADS" "$MEM_GB" "$2" "$3" "$4" "$5" "$6" >> "$RESULTS_TSV"
}

# --- Pre-flight ---
[[ -x /usr/bin/time ]] || die "/usr/bin/time not found"
[[ -r "$MARKERS" ]]    || die "MARKERS not readable: ${MARKERS}"
[[ -d "$PREP_DIR" ]]   || die "PREP_DIR not found (run 2_scan.sh first): ${PREP_DIR}"

[[ "$RUN_SEXMER2" -eq 1 || "$RUN_SEXMER2_SIC" -eq 1 ]] && check_bin "SEXmer2" "$SEXMER2_BIN"
[[ "$RUN_SEXMER1" -eq 1 ]] && check_bin "SEXmer1" "$SEXMER1_BIN"
[[ "$RUN_KMC3"    -eq 1 ]] && { check_bin "kmc" "$KMC_BIN"; check_bin "kmc_dump" "$KMC_DUMP_BIN"; check_bin "kmc_tools" "$KMC_TOOLS_BIN"; }
[[ "$RUN_MERYL"   -eq 1 ]] && check_bin "meryl" "$MERYL_BIN"

SKD_FILES=(); DUMP_FILES=(); KMC_DBS=(); MERYL_DBS=()
for s in "${MALE_SAMPLES[@]}"; do
    SKD_FILES+=("${PREP_DIR}/skd/male/${s}.kmers.skd")
    DUMP_FILES+=("${PREP_DIR}/dump/male/${s}.dump.gz")
    KMC_DBS+=("${PREP_DIR}/kmc/male/${s}")
    MERYL_DBS+=("${PREP_DIR}/meryl/male/${s}.meryl")
done
for s in "${FEMALE_SAMPLES[@]}"; do
    SKD_FILES+=("${PREP_DIR}/skd/female/${s}.kmers.skd")
    DUMP_FILES+=("${PREP_DIR}/dump/female/${s}.dump.gz")
    KMC_DBS+=("${PREP_DIR}/kmc/female/${s}")
    MERYL_DBS+=("${PREP_DIR}/meryl/female/${s}.meryl")
done

if [[ "$RUN_SEXMER2" -eq 1 || "$RUN_SEXMER2_SIC" -eq 1 ]]; then
    for f in "${SKD_FILES[@]}"; do [[ -r "$f" ]] || die "Missing .skd: $f"; done
fi
if [[ "$RUN_SEXMER1" -eq 1 ]]; then
    for f in "${DUMP_FILES[@]}"; do [[ -r "$f" ]] || die "Missing .dump.gz: $f"; done
fi
if [[ "$RUN_KMC3" -eq 1 ]]; then
    for d in "${KMC_DBS[@]}"; do [[ -r "${d}.kmc_pre" ]] || die "Missing KMC DB: ${d}.kmc_pre"; done
fi
if [[ "$RUN_MERYL" -eq 1 ]]; then
    for d in "${MERYL_DBS[@]}"; do [[ -d "$d" ]] || die "Missing Meryl DB: $d"; done
fi

if [[ ! -s "$RESULTS_TSV" ]]; then
    printf 'tool\tn_samples\tthreads\tmem_budget_gb\twall_sec\tcpu_sec\tpeak_rss_mb\toutput_size_mb\tcorrect_calls\n' \
        > "$RESULTS_TSV"
fi

MARKER_TOTAL="$(grep -c '^>' "$MARKERS")"

# Build tiny marker DBs once (<1 s) for KMC3 and Meryl intersection
MARKER_KMC_DIR="${OUTDIR}/markers_kmc"
MARKER_KMC_DB="${MARKER_KMC_DIR}/markers"
if [[ "$RUN_KMC3" -eq 1 ]]; then
    rm -rf "$MARKER_KMC_DIR" && mkdir -p "$MARKER_KMC_DIR/tmp"
    "$KMC_BIN" -k"$KMER_SIZE" -ci1 -fm -t"$THREADS" "$MARKERS" "$MARKER_KMC_DB" "$MARKER_KMC_DIR/tmp" >/dev/null 2>&1
fi

MARKER_MERYL_DB="${OUTDIR}/markers.meryl"
if [[ "$RUN_MERYL" -eq 1 ]]; then
    rm -rf "$MARKER_MERYL_DB"
    "$MERYL_BIN" k="$KMER_SIZE" threads="$THREADS" memory="$MEM_GB" count "$MARKERS" output "$MARKER_MERYL_DB" >/dev/null 2>&1
fi

# --- 1. SEXmer2 assign (standard) ---
if [[ "$RUN_SEXMER2" -eq 1 ]]; then
    log "Assign: SEXmer2"
    work="${OUTDIR}/assign_sexmer2"
    rm -rf "$work" && mkdir -p "$work"

    run_timed "assign_sexmer2" \
        "$SEXMER2_BIN" assign "$MARKERS" \
        -i "$(join_csv "${SKD_FILES[@]}")" \
        -s "$(join_csv "${SAMPLE_LABELS[@]}")" \
        --type "$SEX_TYPE" -p "$PREFIX" -t "$THREADS" -o "$work"

    out_mb="$(size_mb "$work")"
    ok="$(count_correct_calls "${work}/${PREFIX}.assign.txt")"
    append_tsv "SEXmer2_assign" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$ok"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 2. SEXmer2 assign (--sic: 1M+1F seeds -> 4 unknowns) ---
if [[ "$RUN_SEXMER2_SIC" -eq 1 ]]; then
    log "Assign: SEXmer2 --sic"
    work="${OUTDIR}/assign_sexmer2_sic"
    rm -rf "$work" && mkdir -p "$work"

    unk_skds=("${SKD_FILES[1]}" "${SKD_FILES[2]}" "${SKD_FILES[4]}" "${SKD_FILES[5]}")
    unk_lbls=("${SAMPLE_LABELS[1]}" "${SAMPLE_LABELS[2]}" "${SAMPLE_LABELS[4]}" "${SAMPLE_LABELS[5]}")

    run_timed "assign_sexmer2_sic" \
        "$SEXMER2_BIN" assign --sic \
        -m "${SKD_FILES[0]}" -f "${SKD_FILES[3]}" \
        -i "$(join_csv "${unk_skds[@]}")" \
        -s "$(join_csv "${unk_lbls[@]}")" \
        --type "$SEX_TYPE" -p "${PREFIX}_sic" -t "$THREADS" -o "$work"

    out_mb="$(size_mb "$work")"
    ok="$(count_correct_calls "${work}/${PREFIX}_sic.assign.txt")"
    append_tsv "SEXmer2_assign_sic" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$ok"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 3. SEXmer1 assign ---
if [[ "$RUN_SEXMER1" -eq 1 ]]; then
    log "Assign: SEXmer1"
    work="${OUTDIR}/assign_sexmer1"; tmp="${work}/tmp"
    rm -rf "$work" && mkdir -p "$tmp"

    run_timed "assign_sexmer1" \
        "$SEXMER1_BIN" assign "$MARKERS" \
        -i "$(join_csv "${DUMP_FILES[@]}")" \
        -s "$(join_csv "${SAMPLE_LABELS[@]}")" \
        --type "$SEX_TYPE" --prefix "$PREFIX" -t "$THREADS" -o "$work" --tmpdir "$tmp"

    out_mb="$(size_mb "$work")"
    ok="$(count_correct_calls "${work}/${PREFIX}.assign.txt")"
    append_tsv "SEXmer1_assign" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$ok"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 4. KMC3 intersect (marker hit ratio across 6 sample DBs) ---
if [[ "$RUN_KMC3" -eq 1 ]]; then
    log "Assign: KMC3 intersect"
    work="${OUTDIR}/assign_kmc3"
    rm -rf "$work" && mkdir -p "$work"
    ratio_tsv="${work}/${PREFIX}.kmc3_ratios.tsv"

    run_timed "assign_kmc3" \
        bash -c '
            set -euo pipefail
            kmc_tools="$1"; kmc_dump="$2"; t="$3"; mdb="$4"; total="$5"; sex_type="$6"; work="$7"; out="$8"; n="$9"; shift 9
            lbls=("${@:1:$n}")
            dbs=("${@:$((n + 1))}")
            printf "sample\tassignment\tmatched\ttotal\tratio_pct\n" > "$out"
            for i in "${!dbs[@]}"; do
                hit_db="${work}/${lbls[$i]}_hits"
                "$kmc_tools" -t"$t" simple "${dbs[$i]}" "$mdb" intersect "$hit_db" >/dev/null
                matched="$("$kmc_dump" "$hit_db" /dev/stdout 2>/dev/null | wc -l | awk "{print \$1}")"
                ratio="$(awk -v m="$matched" -v tot="$total" "BEGIN {printf \"%.4f\", (tot > 0 ? m * 100.0 / tot : 0)}")"
                call="$(awk -v r="$ratio" -v st="$sex_type" "BEGIN {
                    if (st == \"ZW\") print (r >= 50 ? \"female\" : \"male\");
                    else print (r >= 50 ? \"male\" : \"female\");
                }")"
                printf "%s\t%s\t%s\t%s\t%s\n" "${lbls[$i]}" "$call" "$matched" "$total" "$ratio" >> "$out"
            done
        ' _ "$KMC_TOOLS_BIN" "$KMC_DUMP_BIN" "$THREADS" "$MARKER_KMC_DB" "$MARKER_TOTAL" "$SEX_TYPE" \
            "$work" "$ratio_tsv" "$N_SAMPLES" "${SAMPLE_LABELS[@]}" "${KMC_DBS[@]}"

    out_mb="$(size_mb "$work")"
    ok="$(count_correct_calls "$ratio_tsv")"
    append_tsv "KMC3_intersect" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$ok"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

# --- 5. Meryl intersect (marker hit ratio across 6 sample DBs) ---
if [[ "$RUN_MERYL" -eq 1 ]]; then
    log "Assign: Meryl intersect"
    work="${OUTDIR}/assign_meryl"
    rm -rf "$work" && mkdir -p "$work"
    ratio_tsv="${work}/${PREFIX}.meryl_ratios.tsv"

    run_timed "assign_meryl" \
        bash -c '
            set -euo pipefail
            meryl="$1"; t="$2"; mem="$3"; mdb="$4"; total="$5"; sex_type="$6"; work="$7"; out="$8"; n="$9"; shift 9
            lbls=("${@:1:$n}")
            dbs=("${@:$((n + 1))}")
            printf "sample\tassignment\tmatched\ttotal\tratio_pct\n" > "$out"
            for i in "${!dbs[@]}"; do
                hit_db="${work}/${lbls[$i]}_hits.meryl"
                "$meryl" threads="$t" memory="$mem" intersect "${dbs[$i]}" "$mdb" output "$hit_db" >/dev/null 2>&1
                matched="$("$meryl" statistics "$hit_db" 2>/dev/null | awk "/distinct/ {print \$2; exit}")"
                matched="${matched:-0}"
                ratio="$(awk -v m="$matched" -v tot="$total" "BEGIN {printf \"%.4f\", (tot > 0 ? m * 100.0 / tot : 0)}")"
                call="$(awk -v r="$ratio" -v st="$sex_type" "BEGIN {
                    if (st == \"ZW\") print (r >= 50 ? \"female\" : \"male\");
                    else print (r >= 50 ? \"male\" : \"female\");
                }")"
                printf "%s\t%s\t%s\t%s\t%s\n" "${lbls[$i]}" "$call" "$matched" "$total" "$ratio" >> "$out"
            done
        ' _ "$MERYL_BIN" "$THREADS" "$MEM_GB" "$MARKER_MERYL_DB" "$MARKER_TOTAL" "$SEX_TYPE" \
            "$work" "$ratio_tsv" "$N_SAMPLES" "${SAMPLE_LABELS[@]}" "${MERYL_DBS[@]}"

    out_mb="$(size_mb "$work")"
    ok="$(count_correct_calls "$ratio_tsv")"
    append_tsv "Meryl_intersect" "$LAST_WALL_SEC" "$LAST_CPU_SEC" "$LAST_PEAK_RSS_MB" "$out_mb" "$ok"
    [[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$work"
fi

[[ "$CLEAN_OUTPUTS" -eq 1 ]] && rm -rf "$MARKER_KMC_DIR" "$MARKER_MERYL_DB"

log "Done -> ${RESULTS_TSV}"
column -t -s $'\t' "$RESULTS_TSV" 2>/dev/null || cat "$RESULTS_TSV"
