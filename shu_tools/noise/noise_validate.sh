#!/bin/bash
# noise_validate.sh - validation plots: data vs MC without noise vs MC with noise (noise_validate.py).
#
# Usage: ./noise_validate.sh -d DATA_DUMP -m "MC_CLEAN.root" -M "MC_NOISE.root[ MC_NOISE2.root ...]" [-n EVENTS] [-P RECO_PROFILE] [-o OUTDIR]
#   -d   dump of data events (PROFILE.dump.root made by noise_profile.sh)
#   -m   MC file(s) of mc_generate.sh made WITHOUT noise          (several files: quoted list)
#   -M   MC file(s) made WITH noise (noise_mc.sh); one label per file = model name in the file name
#   -n   events per sample (default 100)
#   -P   reconstruction profile (pedestal cells for the data processing), default TPCReco defaults
#   -o   output directory (default: next to the data dump, validation_<date>)
# MC files are converted with noise_dump_mc (geometry of the run file) into <file>.frames.root.
source "$(dirname "$0")/../shu_settings.sh"
DUMP=""; MCC=""; MCN=""; NEV=100; PROF=""; ODIR=""
while getopts "d:m:M:n:P:o:h" opt; do
    case $opt in
        d) DUMP="$(readlink -f "$OPTARG")" ;;
        m) MCC="$OPTARG" ;;
        M) MCN="$OPTARG" ;;
        n) NEV="$OPTARG" ;;
        P) PROF="$OPTARG" ;;
        o) ODIR="$OPTARG" ;;
        *) sed -n 2,13p "$0"; exit 1 ;;
    esac
done
[ -f "$DUMP" ] || { sed -n 2,13p "$0"; exit 1; }
setup_libraries
NDIR="$(cd "$(dirname "$0")" && pwd)"
RUN_JSON=$(run_json_path "${RUNID}")
GEO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${RUN_JSON}") || die "run file"
[[ "$GEO" = /* ]] || GEO="${TPCRECO_BUILD}/resources/${GEO}"
PED=()
if [ -n "$PROF" ]; then
    load_profile "$PROF" || die "profile $PROF"
    for i in "${!PROFILE_OPTS[@]}"; do
        case "${PROFILE_OPTS[$i]}" in
            --pedestal.minPedestalCell) PED+=(--min-ped "${PROFILE_OPTS[$((i+1))]}") ;;
            --pedestal.maxPedestalCell) PED+=(--max-ped "${PROFILE_OPTS[$((i+1))]}") ;;
            --pedestal.minSignalCell)   PED+=(--min-sig "${PROFILE_OPTS[$((i+1))]}") ;;
            --pedestal.maxSignalCell)   PED+=(--max-sig "${PROFILE_OPTS[$((i+1))]}") ;;
        esac
    done
fi
convert() {   # MC files -> one frames file
    local out="$1"; shift
    if [ ! -s "$out" ] || [ "$1" -nt "$out" ]; then
        "${NDIR}/noise_dump_mc" --geometry "$GEO" --output "$out" --max-events "$NEV" "$@" > "${out%.root}.log" 2>&1 || die "noise_dump_mc $*"
    fi
}
ARGS=(--data "$DUMP" --max-events "$NEV" "${PED[@]}")
if [ -n "$MCC" ]; then
    read -r -a F <<< "$MCC"
    convert "${F[0]%.root}.frames.root" "${F[@]}"
    ARGS+=(--mc-clean "${F[0]%.root}.frames.root")
fi
read -r -a F <<< "$MCN"
for f in "${F[@]}"; do
    convert "${f%.root}.frames.root" "$f"
    label=$(basename "$f" .root | grep -oE "noise_(overlay|spectral|parametric)" | sed 's/noise_//')
    ARGS+=(--mc-noise "${label:-model}=${f%.root}.frames.root")
done
[ -n "$ODIR" ] || ODIR="$(dirname "$DUMP")/validation_$(date +%Y%m%d_%H%M)"
python3 "${NDIR}/noise_validate.py" "${ARGS[@]}" --out "$ODIR" || die "noise_validate.py"
echo "Plots: ${ODIR}/validation.pdf"
