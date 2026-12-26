#!/bin/bash
# noise_profile.sh - noise / FPN / crosstalk profile of data GRAW files (input of the TPCNoiseSimulator MC module).
#   1) noise_dump_graw: raw frames (all 68 channels incl. FPN, 512 cells, lastCell) -> ROOT
#   2) noise_extract.py: TPCReco processing, noise statistics, spectra, correlations, crosstalk fit,
#      overlay library -> PROFILE.root (module input) + PROFILE.json (numbers)
#
# Usage: ./noise_profile.sh [-c CHUNK | -f "GRAW FILES"] [-n EVENTS] [-e EVERY] [-P RECO_PROFILE] [-q] [-o PREFIX] [-x "EXTRA"]
#   -c   chunk of the run RUNID (grawls, default 0)          -f  explicit GRAW files (one event = all AsAd files)
#   -n   events to dump (default 500)                         -e  take every e-th event (default 1)
#   -P   reconstruction profile of reco_profiles.conf whose pedestal.* options (pedestal / signal cells)
#        are used, default: TPCReco defaults 5-25 / 5-506. Use the profile you reconstruct with.
#   -q   noise statistics only from events without any pulse (recommended when the run has many empty
#        triggers; the crosstalk is always fitted on all events)
#   -o   output prefix (default OUTDIR/runs_<ENERGY>/RUNID/noise/noise_profile_<RUNID>_C<chunk>[_<profile>])
#   -x   extra options of noise_extract.py, e.g. "-x '--library-max 4000 --inpaint-max-channels 0'"
# The dump (about 280 kB per event and AsAd before compression) is kept next to the profile (.dump.root).
source "$(dirname "$0")/../shu_settings.sh"
CHUNK=0; FILES=""; NEV=500; EVERY=1; PROF=""; QUIET=0; PREFIX=""; EXTRA=""
while getopts "c:f:n:e:P:qo:x:h" opt; do
    case $opt in
        c) CHUNK="$OPTARG" ;;
        f) FILES="$OPTARG" ;;
        n) NEV="$OPTARG" ;;
        e) EVERY="$OPTARG" ;;
        P) PROF="$OPTARG" ;;
        q) QUIET=1 ;;
        o) PREFIX="$OPTARG" ;;
        x) EXTRA="$OPTARG" ;;
        *) sed -n 2,18p "$0"; exit 1 ;;
    esac
done
setup_libraries
NDIR="$(cd "$(dirname "$0")" && pwd)"
[ -x "${NDIR}/noise_dump_graw" ] || die "run ./noise_setup.sh first"
RUN_JSON=$(run_json_path "${RUNID}")
GEO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${RUN_JSON}") || die "run file ${RUN_JSON}"
[[ "$GEO" = /* ]] || GEO="${TPCRECO_BUILD}/resources/${GEO}"

if [ -z "$FILES" ]; then
    LIST=$(chunk_files "$CHUNK"); [ -n "$LIST" ] || die "no GRAW files for run ${RUNID} chunk ${CHUNK} in ${DATADIR}"
    read -r -a GRAW <<< "${LIST//,/ }"
else
    read -r -a GRAW <<< "$FILES"
fi
# pedestal / signal cells of the reconstruction profile
PED=(--min-ped 5 --max-ped 25 --min-sig 5 --max-sig 506)
SUFFIX=""
if [ -n "$PROF" ]; then
    load_profile "$PROF" || die "profile $PROF"
    for i in "${!PROFILE_OPTS[@]}"; do
        case "${PROFILE_OPTS[$i]}" in
            --pedestal.minPedestalCell) PED[1]="${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.maxPedestalCell) PED[3]="${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.minSignalCell)   PED[5]="${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.maxSignalCell)   PED[7]="${PROFILE_OPTS[$((i+1))]}" ;;
        esac
    done
    SUFFIX="_${PROF}"
fi
[ -n "$PREFIX" ] || PREFIX="$(run_dir "$RUNID")/noise/noise_profile_${RUNID}_C${CHUNK}${SUFFIX}"
mkdir -p "$(dirname "$PREFIX")"
echo "== Run ${RUNID}, ${#GRAW[@]} GRAW files, geometry $(basename "$GEO"), cells: pedestal ${PED[1]}-${PED[3]}, signal ${PED[5]}-${PED[7]}"
echo "== 1/2 dump of ${NEV} events (every ${EVERY})"
"${NDIR}/noise_dump_graw" --geometry "$GEO" --output "${PREFIX}.dump.root" --max-events "$NEV" --every "$EVERY" --check 3 "${GRAW[@]}" \
    > "${PREFIX}.dump.log" 2>&1 || { tail -5 "${PREFIX}.dump.log"; die "noise_dump_graw"; }
grep -E "Events found|Frames written|reference" "${PREFIX}.dump.log" | sed 's/^/   /'
echo "== check: Python processing == TPCReco (3 events)"
python3 "${NDIR}/noise_extract.py" --dump "${PREFIX}.dump.root" --verify "${PED[@]}" || die "the Python processing differs from TPCReco"
echo "== 2/2 noise_extract.py"
OPTS=("${PED[@]}")
[ "$QUIET" = 1 ] && OPTS+=(--noise-events quiet)
# shellcheck disable=SC2086
python3 "${NDIR}/noise_extract.py" --dump "${PREFIX}.dump.root" --out "$PREFIX" "${OPTS[@]}" $EXTRA 2>&1 | tee "${PREFIX}.log" | grep -vE "^\s+[0-9]+ events" || die "noise_extract.py"
echo "Profile: ${PREFIX}.root (TPCNoiseSimulator: \"NoiseProfile\"), summary ${PREFIX}.json"
