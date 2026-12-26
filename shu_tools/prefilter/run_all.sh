#!/bin/bash
# run_all.sh - pre-filter and standard tpcReco for ALL runs and chunks of a data directory, without plots.
#
# Usage: ./run_all.sh [-D DATADIR] [-o OUTDIR] [-j JOBS] [-s STEPS]
#   -j  processes at the same time (default 7: the container has 8 CPUs), one chunk per process, largest first
#   -s  steps: "tpcreco prefilter" (default both)
# Finished chunks are skipped, so the same command continues an interrupted run.
# Output: OUTDIR/runs_<ENERGY>/<RUNID>/prefilter_C<chunk>/{prefilter,tpcReco_standard}_C<chunk>.root, log OUTDIR/all_<TAG>/run.log
# Then: ./merge_all.sh (summed files and the plots)
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
JOBS=7; STEPS="tpcreco prefilter"
while getopts "D:o:j:s:h" opt; do
    case $opt in D) DATADIR="$OPTARG" ;; o) OUTDIR="$OPTARG" ;; j) JOBS="$OPTARG" ;; s) STEPS="$OPTARG" ;; *) sed -n 2,11p "$0"; exit 1 ;; esac
done
export PDIR="$(cd "$(dirname "$0")" && pwd)"
source "${PDIR}/../shu_settings.sh"
setup_libraries; unset DISPLAY
ALL="${OUTDIR}/all_${TAG}"; mkdir -p "$ALL"
export DATADIR OUTDIR TPCRECO_BIN ALL MS LD_LIBRARY_PATH TPCRECO_SRC TPCRECO_BUILD

python3 - "$DATADIR" > "${ALL}/chunks.txt" <<'PY' || die "chunk list"
import collections, os, re, sys
size, asads = collections.Counter(), collections.defaultdict(set)
for f in os.listdir(sys.argv[1]):
    m = re.match(r"CoBo\d+_AsAd(\d+)_(\S{19})\.\d+_(\d+)\.graw$", f)
    if m:
        key = (re.sub(r"\D", "", m[2]), int(m[3]))
        size[key] += os.path.getsize(os.path.join(sys.argv[1], f)); asads[key].add(int(m[1]))
for (run, chunk), n in size.most_common():
    if len(asads[(run, chunk)]) != 4: sys.exit("incomplete chunk %s %d" % (run, chunk))
    print(run, chunk, n)
PY

one() {   # one STEP RUNID CHUNK
    local step="$1" chunk="$3" start=$(date +%s); RUNID="$2"
    source "${PDIR}/../shu_settings.sh"
    local res="$(run_dir "$RUNID")/prefilter_C${chunk}"; mkdir -p "$res"
    local out="${res}/${step}_C${chunk}.root"; [ "$step" = tpcreco ] && out="${res}/tpcReco_standard_C${chunk}.root"
    [ -s "$out" ] && { echo "$(date +%T) SKIP $step $RUNID $chunk"; return 0; }
    local cfg="${res}/config_${step}.json" work="${res}/work_${step}" log="${res}/${step}.log" files
    files=$(chunk_files "$chunk"); [ "$(tr , '\n' <<< "$files" | grep -c graw)" = 4 ] || { echo "$(date +%T) FAIL $step $RUNID $chunk: files"; return 1; }
    make_reco_config "$(run_json_path "$RUNID")" "$cfg" > /dev/null || { echo "$(date +%T) FAIL $step $RUNID $chunk: config"; return 1; }
    rm -rf "$work"; mkdir -p "$work"
    local args=(--meta.configJson "$cfg" --input.dataFile "$files" --input.singleAsadGrawFile true)
    if [ "$step" = tpcreco ]; then
        ( cd "$work" && "${TPCRECO_BIN}/tpcReco" "${args[@]}" --reconstruction.algorithm standard > "$log" 2>&1 ) && mv "$work"/TrackTree_*.root "$out"
    else
        "${PDIR}/prefilter" "$work/out.root" "${args[@]}" > "$log" 2>&1 && mv "$work/out.root" "$out"
    fi || { echo "$(date +%T) FAIL $step $RUNID $chunk: $log"; return 1; }
    rm -rf "$work"
    echo "$(date +%T) OK $step $RUNID $chunk $(( $(date +%s) - start )) s"
}
export -f one
for step in $STEPS; do sed "s/^/$step /" "${ALL}/chunks.txt"; done | cut -d' ' -f1-3 \
    | nice -n 15 xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _ >> "${ALL}/run.log" 2>&1
RC=$?
echo "$(date +%T) END steps: $STEPS, exit $RC" >> "${ALL}/run.log"
exit $RC
