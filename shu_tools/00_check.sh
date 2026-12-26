#!/bin/bash
# 00_check.sh - checks that everything is ready for tpcReco / tpcWebGUI with the standard, shu and hybrid
# reconstructions. Changes nothing. Usage: ./00_check.sh [-r RUNID] [-D DATADIR]
source "$(dirname "$0")/shu_settings.sh"
while getopts "r:D:h" opt; do
    case $opt in
        r) RUNID="$OPTARG" ;;
        D) DATADIR="$OPTARG" ;;
        *) echo "Usage: $0 [-r RUNID] [-D DATADIR]"; exit 1 ;;
    esac
done
setup_libraries

nErr=0
ok()   { echo "  [OK]    $*"; }
bad()  { echo "  [ERROR] $*"; nErr=$((nErr+1)); }
warn() { echo "  [WARN]  $*"; }

echo "== Programs (${TPCRECO_BIN})"
for p in tpcReco tpcWebGUI grawls; do
    if [ -x "${TPCRECO_BIN}/$p" ]; then
        missing=$(ldd "${TPCRECO_BIN}/$p" | grep "not found" | awk '{print $1}' | paste -sd' ')
        if [ -n "$missing" ]; then bad "$p: missing libraries: $missing"; else ok "$p"; fi
    else
        bad "$p: not found (make install in ${TPCRECO_BUILD}?)"
    fi
done

echo "== shuAnalysis / hybrid code in the build"
LIB="${TPCRECO_BUILD}/lib/libTPCReconstruction.so"
if nm -DC "$LIB" 2>/dev/null | grep -q "shu::ShuPipeline::reconstruct"; then
    ok "libTPCReconstruction.so contains shu::ShuPipeline"
else
    bad "libTPCReconstruction.so without shu::ShuPipeline: run 'cmake ..' and 'make install' after git apply"
fi
if nm -DC "$LIB" 2>/dev/null | grep -q "TrackBuilder::reconstructHybrid"; then
    ok "libTPCReconstruction.so contains the hybrid algorithm"
else
    warn "no hybrid algorithm in the build (hybrid_algorithm.patch not applied or not rebuilt)"
fi
for f in shuAnalysis_config.json shuAnalysis_config_reproducible.json; do
    if [ -f "${TPCRECO_BUILD}/resources/$f" ]; then ok "resources/$f"; else bad "missing ${TPCRECO_BUILD}/resources/$f"; fi
done
# tpcReco / tpcWebGUI read the list of options from ~/.tpcreco/config/allowedOptions.json (copied by make install)
ALLOWED="${HOME}/.tpcreco/config/allowedOptions.json"
if grep -q '"shuConfigFile"' "${ALLOWED}" 2>/dev/null; then
    ok "${ALLOWED} has reconstruction.algorithm / shuConfigFile"
else
    bad "${ALLOWED} without reconstruction.algorithm: run 'make install' again in ${TPCRECO_BUILD}"
fi

echo "== Reconstruction profiles (${RECO_PROFILES})"
for n in $(list_profiles); do
    if load_profile "$n" 2>/tmp/shu_profile_err.$$; then ok "$n: port ${PROFILE_PORT}, ${PROFILE_ALGO}"; else bad "$(cat /tmp/shu_profile_err.$$)"; fi
done
rm -f /tmp/shu_profile_err.$$

echo "== Data: run ${RUNID} in ${DATADIR}"
RUN_JSON=$(run_json_path "${RUNID}")
if [ -f "${RUN_JSON}" ]; then
    ok "run file $(basename "${RUN_JSON}")"
    geo=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${RUN_JSON}")
    if [ -f "${TPCRECO_BUILD}/resources/${geo}" ]; then ok "geometry ${geo}"; else bad "missing resources/${geo}"; fi
else
    bad "missing run file ${RUN_JSON}"
fi
nChunks=0
for c in $(seq 0 99); do
    files=$(chunk_files "$c")
    [ -z "$files" ] && break
    n=$(echo "$files" | tr ',' '\n' | wc -l)
    size=$(echo "$files" | tr ',' '\n' | xargs du -ch 2>/dev/null | tail -1 | cut -f1)
    if [ "$n" -eq 4 ]; then ok "chunk $c: $n GRAW files (AsAd0-3), $size"; else warn "chunk $c: $n GRAW files (4 expected)"; fi
    nChunks=$((nChunks+1))
done
[ "$nChunks" -eq 0 ] && bad "grawls found no files of run ${RUNID} in ${DATADIR}"

echo "== tpcWebGUI through JupyterLab"
if python3 -c "import jupyter_server_proxy" 2>/dev/null; then
    ok "jupyter-server-proxy found: GUI at ${JUPYTERHUB_SERVICE_PREFIX:-/}proxy/<port>/"
else
    warn "no jupyter_server_proxy module in this python3 (it may be in another environment of the Jupyter server)"
fi
if [ -f "${TPCRECO_BUILD}/web/static/plotly.min.js" ] || [ -f "${TPCRECO_BUILD}/web/plotly.min.js" ]; then
    ok "plotly.min.js installed"
else
    warn "no plotly.min.js in ${TPCRECO_BUILD}/web (the GUI shows no plots)"
fi

echo
if [ "$nErr" -eq 0 ]; then echo "Everything ready (chunks: ${nChunks})."; else echo "Errors: ${nErr}"; fi
exit "$nErr"
