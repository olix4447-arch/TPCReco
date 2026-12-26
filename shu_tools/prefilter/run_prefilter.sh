#!/bin/bash
# run_prefilter.sh - vertex-free pre-filter of one chunk, standard tpcReco of the same chunk, join and histograms.
#
# Usage: ./run_prefilter.sh [-r RUNID] [-c CHUNK] [-D DATADIR] [-o OUTDIR] [-n NEVENTS] [-j JOBS] [-l] [-R]
#   default: the smallest 8.26 MeV chunk with at least 2000 events (run 20260820071526, chunk 1)
#   -j  parallel processes (default 12); the events of the chunk are divided between them
#   -l  only list the smallest chunks of DATADIR with at least MIN events (default 2000): MIN=0 ./run_prefilter.sh -l
#   -R  repeat the standard tpcReco even if its output is already there
# Output: OUTDIR/runs_<ENERGY>/<RUNID>/prefilter_C<chunk>/
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
: "${RUNID:=20260820071526}"
source "$(dirname "$0")/../shu_settings.sh"
PDIR="$(cd "$(dirname "$0")" && pwd)"
CHUNK=1; NEVENTS=-1; JOBS=12; LIST=false; REDO=false
while getopts "r:c:D:o:n:j:lRh" opt; do
    case $opt in
        r) RUNID="$OPTARG" ;;
        c) CHUNK="$OPTARG" ;;
        D) DATADIR="$OPTARG"; TAG=$(basename "$DATADIR") ;;
        o) OUTDIR="$OPTARG" ;;
        n) NEVENTS="$OPTARG" ;;
        j) JOBS="$OPTARG" ;;
        l) LIST=true ;;
        R) REDO=true ;;
        *) sed -n 2,11p "$0"; exit 1 ;;
    esac
done
if $LIST; then exec python3 "${PDIR}/list_chunks.py" "${DATADIR}" 6 "${MIN:-2000}"; fi
setup_libraries
unset DISPLAY

if [ ! -x "${PDIR}/prefilter" ] || [ "${PDIR}/prefilter.cpp" -nt "${PDIR}/prefilter" ]; then
    echo "== Compiling prefilter"
    TFROOT="${TENSORFLOW_ROOT:-$(ls -d /opt/soft/tensorflow-* 2>/dev/null | tail -1)}"
    TFINC=(); TFLIB=()
    [ -d "${TFROOT}/include" ] && TFINC=(-I"${TFROOT}/include")
    [ -d "${TFROOT}/lib" ] && TFLIB=(-L"${TFROOT}/lib" -Wl,-rpath,"${TFROOT}/lib" -Wl,-rpath-link,"${TFROOT}/lib")
    c++ -O2 -fno-access-control -DWITH_GET -I"${TPCRECO_BUILD}/include" "${TFINC[@]}" $(root-config --cflags) "${PDIR}/prefilter.cpp" \
        $(root-config --libs) -lMathCore -lMinuit2 -L"${TPCRECO_BUILD}/lib" -Wl,-rpath,"${TPCRECO_BUILD}/lib" -Wl,-rpath-link,"${TPCRECO_BUILD}/lib" "${TFLIB[@]}" \
        -lTPCReconstruction -lTPCMLReconstruction -lTPCEventSources -lTPCUtilsMC -lTPCGrawToROOT -lTPCDataFormats -lTPCUtilities \
        -lboost_program_options -lboost_filesystem -lboost_system -o "${PDIR}/prefilter" || die "compilation of prefilter.cpp"
fi

DATAFILE=$(chunk_files "$CHUNK")
[ -n "$DATAFILE" ] || die "no files of chunk ${CHUNK} of run ${RUNID} in ${DATADIR}"
RUN_JSON=$(run_json_path "${RUNID}")
[ -f "${RUN_JSON}" ] || die "missing run file ${RUN_JSON}"
RES="$(run_dir "$RUNID")/prefilter_C${CHUNK}"
mkdir -p "$RES"
CFG="${RES}/tpcreco_config.json"
make_reco_config "${RUN_JSON}" "$CFG" || die "configuration from ${RUN_JSON}"
echo "== Files:"; tr , '\n' <<< "$DATAFILE" | xargs ls -lh | awk '{print "   "$5, $9}'

# all parts must succeed; the part files are merged in the order of the events
WORK="${RES}/work"; rm -rf "$WORK"; mkdir -p "$WORK"
run_parts() {   # run_parts NAME: starts part_NAME K for all K, waits, checks
    local k pids=() bad=0
    for ((k = 0; k < JOBS; ++k)); do "part_$1" "$k" > "${WORK}/$1_$k.log" 2>&1 & pids+=($!); done
    for k in "${!pids[@]}"; do wait "${pids[$k]}" || { bad=1; echo "part $k of $1:"; tail -8 "${WORK}/$1_$k.log"; }; done
    return $bad
}
part_name() { printf '%s/%s_%03d.root' "$WORK" "$1" "$2"; }

part_prefilter() {
    PREFILTER_PART="$1/${JOBS}" "${PDIR}/prefilter" "$(part_name prefilter "$1")" --meta.configJson "$CFG" \
        --input.dataFile "$DATAFILE" --input.singleAsadGrawFile true --input.readNEvents "$NEVENTS"
}
PRE="${RES}/prefilter_C${CHUNK}.root"
echo "== Pre-filter (${JOBS} processes)"; START=$(date +%s)
run_parts prefilter || die "prefilter, logs in ${WORK}"
hadd -f "$PRE" "${WORK}"/prefilter_*.root > "${WORK}/hadd.log" 2>&1 || die "hadd, log ${WORK}/hadd.log"
cat "${WORK}"/prefilter_*.log | grep "PREFILTER events" | tr -d , | awk '{n=$6; p+=$8; s+=$10; t+=$8*$13} END {
    printf "   events in the chunk: %d, processed: %d, skipped: %d, pre-filter time: %.0f ms/event\n", n, p, s, t/p}'
echo "   done in $(( $(date +%s) - START )) s: $PRE"

echo "== Standard tpcReco"
STD="${RES}/tpcReco_standard_C${CHUNK}.root"
part_tpcreco() {
    local d="${WORK}/tpc_$1"; mkdir -p "$d"
    [ -s "${WORK}/events_$1.txt" ] || return 0
    ( cd "$d" && "${TPCRECO_BIN}/tpcReco" --meta.configJson "$CFG" --input.dataFile "$DATAFILE" \
        --input.singleAsadGrawFile true --input.eventList "${WORK}/events_$1.txt" \
        --reconstruction.algorithm standard ) && mv "$d"/TrackTree_*.root "$(part_name tpcReco "$1")"
}
if $REDO || [ ! -f "$STD" ]; then
    START=$(date +%s)
    # the same events as in the pre-filter, divided between the processes
    python3 - "$PRE" "$WORK" "$JOBS" <<'PYEOF' || die "event lists"
import sys, uproot
t = uproot.open(sys.argv[1])["prefilterTree"].arrays(["runId", "eventIndex", "eventID"], library="np")
n, jobs = len(t["eventID"]), int(sys.argv[3])
for k in range(jobs):
    with open("%s/events_%d.txt" % (sys.argv[2], k), "w") as f:
        for i in range(n * k // jobs, n * (k + 1) // jobs):
            f.write("%d , %d , %d\n" % (t["runId"][i], t["eventIndex"][i], t["eventID"][i]))
PYEOF
    run_parts tpcreco || die "tpcReco, logs in ${WORK}"
    hadd -f "$STD" "${WORK}"/tpcReco_*.root >> "${WORK}/hadd.log" 2>&1 || die "hadd, log ${WORK}/hadd.log"
    echo "   done in $(( $(date +%s) - START )) s: $STD"
else echo "   already there: $STD (-R repeats it)"; fi

echo "== Join and histograms"
# corners of the active area without and with the 5 mm margin, for the XY plots
export PREFILTER_HULL="${RES}/active_area.txt"
"${PDIR}/prefilter" --hull "$PREFILTER_HULL" "${TPCRECO_BUILD}/resources/$(python3 -c "import json,os,sys; print(os.path.basename(json.load(open(sys.argv[1]))['input']['geometryFile']))" "$CFG")" 0 5 > "${RES}/hull.log" 2>&1 \
    || die "active area, log: ${RES}/hull.log"
python3 "${PDIR}/prefilter_compare.py" "$PRE" "$STD" "$RES" \
    --title "Run ${RUNID}, chunk ${CHUNK}, 8.26 MeV" || die "prefilter_compare.py"
rm -rf "$WORK"
