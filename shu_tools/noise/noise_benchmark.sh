#!/bin/bash
# noise_benchmark.sh - comparison of the noise models A / B / C with data (noise_benchmark.py, 2-fold
# cross-validation on the events of a dump; optional MC signal events for the reconstruction-level metrics).
#
# Usage: ./noise_benchmark.sh -d DATA_DUMP [-m "MC_CLEAN.root[ ...]"] [-n NOISE_EVENTS] [-N SIGNAL_EVENTS] [-o OUTDIR] [-x "EXTRA"]
#   -d   dump of data events (PROFILE.dump.root of noise_profile.sh; use >= 200 events)
#   -m   MC files made WITHOUT noise (2-prong / 3-prong); converted with noise_dump_mc
#   -n   noise-only events per model and fold (default 30)    -N  MC signal events per fold (default 40)
#   -x   extra options of noise_extract.py (quoted), e.g. "--min-ped 10 --max-ped 35"
# Output: OUTDIR/benchmark.md (tables), benchmark.json, plots/*.png
source "$(dirname "$0")/../shu_settings.sh"
DUMP=""; MCC=""; NN=30; NS=40; ODIR=""; EXTRA=""
while getopts "d:m:n:N:o:x:h" opt; do
    case $opt in
        d) DUMP="$(readlink -f "$OPTARG")" ;;
        m) MCC="$OPTARG" ;;
        n) NN="$OPTARG" ;;
        N) NS="$OPTARG" ;;
        o) ODIR="$OPTARG" ;;
        x) EXTRA="$OPTARG" ;;
        *) sed -n 2,11p "$0"; exit 1 ;;
    esac
done
[ -f "$DUMP" ] || { sed -n 2,11p "$0"; exit 1; }
setup_libraries
NDIR="$(cd "$(dirname "$0")" && pwd)"
RUN_JSON=$(run_json_path "${RUNID}")
GEO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${RUN_JSON}") || die "run file"
[[ "$GEO" = /* ]] || GEO="${TPCRECO_BUILD}/resources/${GEO}"
ARGS=(--dump "$DUMP" --n-mc "$NN" --n-signal "$NS")
[ -n "$EXTRA" ] && ARGS+=(--extract-opts "$EXTRA")
read -r -a F <<< "$MCC"
for f in "${F[@]}"; do
    out="${f%.root}.frames.root"
    [ -s "$out" ] || "${NDIR}/noise_dump_mc" --geometry "$GEO" --output "$out" "$f" > "${out%.root}.log" 2>&1 || die "noise_dump_mc $f"
    ARGS+=(--mc-signal "$out")
done
[ -n "$ODIR" ] || ODIR="$(dirname "$DUMP")/benchmark_$(date +%Y%m%d_%H%M)"
python3 "${NDIR}/noise_benchmark.py" "${ARGS[@]}" --out "$ODIR" || die "noise_benchmark.py"
echo "Tables: ${ODIR}/benchmark.md"
