#!/bin/bash
# 02_run_v2.sh - batch reconstruction with tpcReco: standard, shu or hybrid, for a list of chunks.
#
# Usage: ./02_run_v2.sh -c 0[,1,2,3] [-P PROFILE[,PROFILE2,...] | -a standard|shu|hybrid]
#                       [-r RUNID] [-D DATADIR] [-o OUTDIR] [-s SEED] [-n NEVENTS] [-S SHUCONFIG] [-t] [-v]
#   -P PROFILES   profile(s) of reco_profiles.conf (algorithm + TPCReco options, as in 04_webgui_start.sh);
#                 several, comma separated = consecutive runs; output ..._C<chunk>_<profile>.root
#   -a ALGORITHM  without -P: standard, shu (default) or hybrid with the TPCReco default options
#   -s SEED       seed of the shu/hybrid dithering (default 12345; 0 = time(NULL))
#   -n NEVENTS    only the first N events of each chunk (default: all)
#   -S SHUCONFIG  own shu/hybrid parameter file (then -s has no effect, the seed comes from the file)
#   -t            also write the TPCRecoData tree (Track3D of every event, for recoEventsAnalysis)
#   -v            develMode: shu canvas of every event in ..._debug_histos.root
# Output: OUTDIR/runs_<ENERGY>/<RUNID>/v2/<TAG>_<RUNID>_C<chunk>_<label>.root with the trackTree (branch track, plus the
#         branch shu for shu/hybrid) and the shuTree (shu/hybrid); label = profile, or shuV2 / standard /
#         hybrid without -P. Logs in OUTDIR/runs_<ENERGY>/<RUNID>/logs/
source "$(dirname "$0")/shu_settings.sh"
CHUNKS_INPUT=""; NEVENTS=-1; ALGO=""; SHUCONFIG=""; RECOTREE=false; DEVEL=false; PROFILES=""; PASS=()
while getopts "c:r:D:o:s:n:a:P:S:tvh" opt; do
    case $opt in
        c) CHUNKS_INPUT="$OPTARG"; PASS+=(-c "$OPTARG") ;;
        r) RUNID="$OPTARG"; PASS+=(-r "$OPTARG") ;;
        D) DATADIR="$OPTARG"; TAG=$(basename "$DATADIR"); PASS+=(-D "$OPTARG") ;;
        o) OUTDIR="$OPTARG"; PASS+=(-o "$OPTARG") ;;
        s) SEED="$OPTARG"; PASS+=(-s "$OPTARG") ;;
        n) NEVENTS="$OPTARG"; PASS+=(-n "$OPTARG") ;;
        a) ALGO="$OPTARG" ;;
        P) PROFILES="$OPTARG" ;;
        S) SHUCONFIG="$(readlink -f "$OPTARG")"; PASS+=(-S "$SHUCONFIG") ;;
        t) RECOTREE=true; PASS+=(-t) ;;
        v) DEVEL=true; PASS+=(-v) ;;
        *) sed -n 2,19p "$0"; exit 1 ;;
    esac
done
[ -n "$CHUNKS_INPUT" ] || { sed -n 2,19p "$0"; exit 1; }
if [[ "$PROFILES" == *,* ]]; then
    IFS=',' read -r -a PLIST <<< "$PROFILES"
    for P in "${PLIST[@]}"; do "$0" -P "$P" "${PASS[@]}" || exit 1; done
    exit 0
fi
PROFILE_OPTS=()
LABEL=""
if [ -n "$PROFILES" ]; then
    load_profile "$PROFILES" || exit 1
    [ -z "$ALGO" ] || [ "$ALGO" = "$PROFILE_ALGO" ] || die "-a ${ALGO} contradicts profile ${PROFILES} (${PROFILE_ALGO})"
    ALGO="$PROFILE_ALGO"; LABEL="$PROFILES"
    for o in "${PROFILE_OPTS[@]}"; do
        case "$o" in --input.dataFile|--input.readNEvents|--meta.configJson|--web.*|--output.recoTree|--display.develMode)
            die "profile ${LABEL}: option $o is set by the script (or its -t / -v switches)" ;;
        esac
    done
fi
[ -n "$ALGO" ] || ALGO=shu
is_algorithm "$ALGO" || die "-a: one of ${ALGORITHMS}"
IFS=',' read -r -a CHUNKS <<< "$CHUNKS_INPUT"
setup_libraries
unset DISPLAY

RUN_DIR="$(run_dir "$RUNID")"
mkdir -p "${RUN_DIR}/v2" "${RUN_DIR}/logs"
RUN_JSON=$(run_json_path "${RUNID}")
[ -f "${RUN_JSON}" ] || die "missing run file ${RUN_JSON}"
RECO_CFG="${RUN_DIR}/tpcreco_config_${RUNID}.json"
make_reco_config "${RUN_JSON}" "${RECO_CFG}" || die "configuration from ${RUN_JSON}"

ALGO_OPTS=("${PROFILE_OPTS[@]}")
has_opt --reconstruction.algorithm "${ALGO_OPTS[@]}" || ALGO_OPTS+=(--reconstruction.algorithm "${ALGO}")
case "$ALGO" in shu) SUFFIX=shuV2 ;; *) SUFFIX="$ALGO" ;; esac
[ -n "$LABEL" ] && SUFFIX="$LABEL"
if uses_shu "$ALGO" && ! has_opt --reconstruction.shuConfigFile "${ALGO_OPTS[@]}"; then
    if [ -z "$SHUCONFIG" ]; then
        SHUCONFIG="${RUN_DIR}/shuAnalysis_config_seed${SEED}.json"
        make_shu_config "${SEED}" "${SHUCONFIG}" false || die "shu parameters"
    fi
    ALGO_OPTS+=(--reconstruction.shuConfigFile "${SHUCONFIG}")
fi

for CHUNK in "${CHUNKS[@]}"; do
    DATAFILE=$(chunk_files "$CHUNK")
    [ -n "$DATAFILE" ] || die "grawls: no files of chunk ${CHUNK} of run ${RUNID} in ${DATADIR}"
    OUTFILE="${RUN_DIR}/v2/${TAG}_${RUNID}_C${CHUNK}_${SUFFIX}.root"
    WORK="${RUN_DIR}/v2/work_C${CHUNK}_${SUFFIX}"
    LOG="${RUN_DIR}/logs/v2_C${CHUNK}_${SUFFIX}.log"
    rm -rf "${WORK}"; mkdir -p "${WORK}"
    echo "== ${LABEL:+profile ${LABEL}, }${ALGO}, chunk ${CHUNK}$( [ -n "$SHUCONFIG" ] && echo ", shu parameters $(basename "${SHUCONFIG}")" )$( [ "$NEVENTS" -gt 0 ] && echo ", ${NEVENTS} events" )"
    [ ${#PROFILE_OPTS[@]} -gt 0 ] && echo "   options: ${PROFILE_OPTS[*]}"
    START=$(date +%s)
    # tpcReco writes TrackTree_<last GRAW file>.root into the current directory
    ( cd "${WORK}" && "${TPCRECO_BIN}/tpcReco" --meta.configJson "${RECO_CFG}" \
        --input.dataFile "${DATAFILE}" --input.singleAsadGrawFile true \
        --input.readNEvents "${NEVENTS}" "${ALGO_OPTS[@]}" \
        --output.recoTree "${RECOTREE}" --display.develMode "${DEVEL}" ) > "${LOG}" 2>&1
    STATUS=$?
    PRODUCED=$(ls "${WORK}"/TrackTree_*.root 2>/dev/null | head -1)
    if [ $STATUS -ne 0 ] || [ -z "$PRODUCED" ]; then
        echo "ERROR: tpcReco (${ALGO}) chunk ${CHUNK}, exit code ${STATUS}; end of ${LOG}:"; tail -15 "${LOG}"; exit 1
    fi
    mv "$PRODUCED" "$OUTFILE"
    [ -f "${WORK}/tpcReco_debug_histos.root" ] && mv "${WORK}/tpcReco_debug_histos.root" "${OUTFILE%.root}_debug_histos.root"
    rmdir "${WORK}" 2>/dev/null
    echo "   done in $(( $(date +%s) - START )) s: ${OUTFILE}"
    sed 's/\x1b\[[0-9;]*m//g' "${LOG}" | grep -E "shuAnalysis: .*events in the tree|Processing rate" | sed 's/^/   /'
    if [ "$ALGO" = hybrid ]; then
        nV=$(sed 's/\x1b\[[0-9;]*m//g' "${LOG}" | grep -c "Hybrid: TPCReco vertex")
        nF=$(sed 's/\x1b\[[0-9;]*m//g' "${LOG}" | grep -c "Hybrid: no 2-prong TPCReco fit")
        echo "   hybrid: TPCReco vertex used in ${nV} events, shuAnalysis vertex (no 2-prong TPCReco fit) in ${nF}"
    fi
done
