#!/bin/bash
# 04_webgui_start.sh - starts tpcWebGUI in the background, reachable in the browser through JupyterLab
# (jupyter-server-proxy): <JupyterLab address>/user/<user>/proxy/<port>/
#
# Usage: ./04_webgui_start.sh -P PROFILE[,PROFILE2,...] [-c CHUNK] [-p PORT] [-r RUNID] [-D DATADIR] [-o OUTDIR]
#        ./04_webgui_start.sh -a standard|shu|hybrid [-S SHUCONFIG] [-c CHUNK] [-p PORT] ...   (no profile)
#   -P PROFILES   profile(s) of reco_profiles.conf: algorithm, port and TPCReco options (pedestal, hitFilter,
#                 cleanCluster, ...). Several, comma separated = several GUIs at once, each on its own port.
#   -L            list the profiles
#   -c CHUNK      chunk opened at the start (default 0; next chunks: > button on the last event)
#   -p PORT       port (overrides the profile port; one profile only)
#   -a ALGORITHM  without -P: shu (port 8080), standard (8081) or hybrid (8084), TPCReco default options
#                 (prefilter: start it with prefilter/webgui_start.sh, it needs its own build)
#   -S SHUCONFIG  shu/hybrid parameters (default resources/shuAnalysis_config_reproducible.json)
# Example comparison:  ./04_webgui_start.sh -P shu,standard,hybrid
# Logs and files of the GUI: OUTDIR/tpcWebGUI/<RUNID>_<profile>_p<port>/
# Stop: ./05_webgui_stop.sh [-p PORT]  or the Exit button of the GUI.
source "$(dirname "$0")/shu_settings.sh"
CHUNK=0; PORT=""; ALGO=""; SHUCONFIG=""; PROFILES=""; PASS=()
while getopts "P:Lc:p:a:S:r:D:o:h" opt; do
    case $opt in
        P) PROFILES="$OPTARG" ;;
        L) echo "Profiles in ${RECO_PROFILES}:"; for n in $(list_profiles); do load_profile "$n" && \
               printf "  %-16s port %-5s %-9s %s\n" "$n" "$PROFILE_PORT" "$PROFILE_ALGO" "${PROFILE_OPTS[*]}"; done; exit 0 ;;
        c) CHUNK="$OPTARG"; PASS+=(-c "$OPTARG") ;;
        p) PORT="$OPTARG" ;;
        a) ALGO="$OPTARG" ;;
        S) SHUCONFIG="$(readlink -f "$OPTARG")"; PASS+=(-S "$SHUCONFIG") ;;
        r) RUNID="$OPTARG"; PASS+=(-r "$OPTARG") ;;
        D) DATADIR="$OPTARG"; TAG=$(basename "$DATADIR"); PASS+=(-D "$OPTARG") ;;
        o) OUTDIR="$OPTARG"; PASS+=(-o "$OPTARG") ;;
        *) sed -n 2,19p "$0"; exit 1 ;;
    esac
done

# several profiles: one start per profile
if [[ "$PROFILES" == *,* ]]; then
    [ -z "$PORT" ] || die "-p works with one profile only (the ports are in reco_profiles.conf)"
    IFS=',' read -r -a PLIST <<< "$PROFILES"
    nBad=0
    for P in "${PLIST[@]}"; do
        "$0" -P "$P" "${PASS[@]}" || nBad=$((nBad+1))
        echo
    done
    exit "$nBad"
fi

PROFILE_OPTS=()
if [ -n "$PROFILES" ]; then
    load_profile "$PROFILES" || exit 1
    [ -z "$ALGO" ] || [ "$ALGO" = "$PROFILE_ALGO" ] || die "-a ${ALGO} contradicts profile ${PROFILES} (${PROFILE_ALGO})"
    ALGO="$PROFILE_ALGO"; LABEL="$PROFILES"
    [ -n "$PORT" ] || PORT="$PROFILE_PORT"
else
    [ -n "$ALGO" ] || ALGO=shu
    is_algorithm "$ALGO" || die "-a: one of ${ALGORITHMS}"
    LABEL="$ALGO"
    if [ -z "$PORT" ]; then case "$ALGO" in shu) PORT=8080 ;; standard) PORT=8081 ;; hybrid) PORT=8084 ;; prefilter) PORT=8086 ;; esac; fi
fi
for o in "${PROFILE_OPTS[@]}"; do
    case "$o" in --web.*|--input.dataFile|--meta.configJson) die "profile ${LABEL}: option $o is set by the script" ;; esac
done
setup_libraries
unset DISPLAY

# port free?
python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$PORT" 2>/dev/null \
    || die "port ${PORT} in use (tpcWebGUI already running? ./05_webgui_stop.sh -p ${PORT}) - or choose another one: -p 8090"

WORK="$(gui_dir)/${RUNID}_${LABEL}_p${PORT}"     # tpcWebGUI writes its TPCReco_*.root file here ("> & Save" button)
mkdir -p "${WORK}" "$(gui_dir)/pid"
PIDFILE="$(gui_dir)/pid/tpcWebGUI_${PORT}.pid"
RUN_JSON=$(run_json_path "${RUNID}")
[ -f "${RUN_JSON}" ] || die "missing run file ${RUN_JSON}"
RECO_CFG="${WORK}/tpcreco_config_${RUNID}.json"
make_reco_config "${RUN_JSON}" "${RECO_CFG}" >/dev/null || die "configuration from ${RUN_JSON}"
DATAFILE=$(chunk_files "$CHUNK")
[ -n "$DATAFILE" ] || die "grawls: no files of chunk ${CHUNK} of run ${RUNID} in ${DATADIR}"

# options: from the profile, completed with the script defaults (profile options are not repeated)
OPTS=("${PROFILE_OPTS[@]}")
has_opt --reconstruction.algorithm "${OPTS[@]}" || OPTS+=(--reconstruction.algorithm "${ALGO}")
if uses_shu "$ALGO" && ! has_opt --reconstruction.shuConfigFile "${OPTS[@]}"; then
    OPTS+=(--reconstruction.shuConfigFile "${SHUCONFIG:-shuAnalysis_config_reproducible.json}")
fi
# prefilter: view with the XY plane and the printout (length, charge, middle) instead of the width profiles
DEVEL=true; [ "$ALGO" = prefilter ] && DEVEL=false
has_opt --display.develMode "${OPTS[@]}" || OPTS+=(--display.develMode "$DEVEL")
has_opt --display.recoMode "${OPTS[@]}" || OPTS+=(--display.recoMode false)

LOG="${WORK}/tpcWebGUI.log"
CMD=("${TPCRECO_BIN}/tpcWebGUI" --meta.configJson "${RECO_CFG}"
     --input.dataFile "${DATAFILE}" --input.singleAsadGrawFile true "${OPTS[@]}"
     --web.bindAddress 127.0.0.1 --web.port "${PORT}" --web.grawDataDirs "$(dirname "${DATADIR}")")
printf '%q ' "${CMD[@]}" > "${WORK}/command.txt"; echo >> "${WORK}/command.txt"
# 127.0.0.1: local access only, no token - in the browser through the Jupyter proxy (JupyterHub login)
( cd "${WORK}" && exec nohup "${CMD[@]}" > "${LOG}" 2>&1 ) &
PID=$!
echo "${PID}" > "$PIDFILE"

echo "Profile ${LABEL}: algorithm ${ALGO}, chunk ${CHUNK}, port ${PORT}, PID ${PID}"
[ ${#PROFILE_OPTS[@]} -gt 0 ] && echo "  options: ${PROFILE_OPTS[*]}"
echo -n "  starting "
for i in $(seq 1 120); do
    if ! kill -0 "$PID" 2>/dev/null; then
        echo; echo "ERROR: tpcWebGUI stopped; end of ${LOG}:"; tail -20 "${LOG}"; rm -f "$PIDFILE"; exit 1
    fi
    if python3 -c "import urllib.request,sys; urllib.request.urlopen('http://127.0.0.1:%s/api/view' % sys.argv[1], timeout=5)" "$PORT" 2>/dev/null; then
        PREFIX="${JUPYTERHUB_SERVICE_PREFIX:-/}"
        echo " running."
        echo "  browser: ${PREFIX}proxy/${PORT}/   (JupyterLab address with 'lab' -> 'proxy/${PORT}/', trailing slash required)"
        echo "  log: ${LOG}"
        echo "  stop: $(dirname "$0")/05_webgui_stop.sh -p ${PORT}"
        exit 0
    fi
    echo -n "."; sleep 2
done
echo; echo "ERROR: tpcWebGUI does not answer after 240 s; log: ${LOG}"; exit 1
