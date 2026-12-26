#!/bin/bash
# 07_webgui_compare.sh - four tpcWebGUI instances with identical physics settings: standard TPCReco and
# shuAnalysis, each on real data and on Monte Carlo.
#
#   port 8080  data, standard      port 8082  MC, standard
#   port 8081  data, shu           port 8083  MC, shu
#
# Usage: ./07_webgui_compare.sh [-c CHUNK] [-m MCFILE] [-e ENERGY_MEV] [-p PRESSURE_MBAR] [-b FIRST_PORT]
#   -c   chunk of the data run RUNID (default 0)
#   -m   MC file (default ANALYSIS_984/mc/MC_E984/montecarlo_E986_110mbar_mixed/montecarlo_E986_110mbar_mixed_s2000.root,
#        made by: mc/mc_generate.sh -c mc/montecarlo_E986_110mbar_mixed.json -n 100 -s 2000)
#   -e/-p  beam energy and gas pressure written to the common configuration (default 9.86 MeV, 110 mbar)
# The only difference between the pairs is reconstruction.algorithm (+ shuConfigFile for shu).
# Logs: OUTDIR/tpcWebGUI/webgui_compare/<name>_p<port>/tpcWebGUI.log.  Stop: ./05_webgui_stop.sh -p PORT
source "$(dirname "$0")/shu_settings.sh"
CHUNK=0; ENERGY=9.86; PRESSURE=110.0; PORT0=8080
MCFILE="${ANALYSIS_984}/mc/MC_E984/montecarlo_E986_110mbar_mixed/montecarlo_E986_110mbar_mixed_s2000.root"
while getopts "c:m:e:p:b:h" opt; do
    case $opt in
        c) CHUNK="$OPTARG" ;;
        m) MCFILE="$(readlink -f "$OPTARG")" ;;
        e) ENERGY="$OPTARG" ;;
        p) PRESSURE="$OPTARG" ;;
        b) PORT0="$OPTARG" ;;
        *) sed -n 2,16p "$0"; exit 1 ;;
    esac
done
setup_libraries
unset DISPLAY
DIR="$(gui_dir)/webgui_compare"
mkdir -p "$DIR" "$(gui_dir)/pid"

RUN_JSON=$(run_json_path "${RUNID}")
[ -f "${RUN_JSON}" ] || die "missing run file ${RUN_JSON}"
CFG="${DIR}/tpcreco_config_${ENERGY}MeV_${PRESSURE}mbar.json"
make_reco_config "${RUN_JSON}" "${CFG}.tmp" >/dev/null || die "configuration from ${RUN_JSON}"
python3 - "${CFG}.tmp" "${CFG}" "$ENERGY" "$PRESSURE" <<'PYEOF' || die "common configuration"
import json, os, sys
c = json.load(open(sys.argv[1]))
c["beamParameters"]["energy"] = float(sys.argv[3])
c["conditions"]["pressure"] = float(sys.argv[4])
json.dump(c, open(sys.argv[2], "w"), indent=2)
os.remove(sys.argv[1])
PYEOF
GEO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${CFG}")
[ -f "${TPCRECO_BUILD}/resources/${GEO}" ] || die "missing geometry ${TPCRECO_BUILD}/resources/${GEO}"
DATAFILE=$(chunk_files "$CHUNK")
[ -n "$DATAFILE" ] || die "grawls: no files of chunk ${CHUNK} of run ${RUNID} in ${DATADIR}"
[ -f "$MCFILE" ] || die "missing MC file ${MCFILE} (see -m)"

start_one() {  # NAME PORT ALGO INPUT-OPTIONS...
    local name="$1" port="$2" algo="$3"; shift 3
    local work="${DIR}/${name}_p${port}"
    mkdir -p "$work"
    python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$port" 2>/dev/null \
        || { echo "ERROR: port ${port} in use, ${name} not started"; return 1; }
    local cmd=("${TPCRECO_BIN}/tpcWebGUI" --meta.configJson "${CFG}" "$@" --reconstruction.algorithm "$algo")
    uses_shu "$algo" && cmd+=(--reconstruction.shuConfigFile shuAnalysis_config_reproducible.json)
    cmd+=(--display.develMode true --display.recoMode false --web.bindAddress 127.0.0.1 --web.port "$port")
    printf '%q ' "${cmd[@]}" > "${work}/command.txt"; echo >> "${work}/command.txt"
    ( cd "$work" && exec setsid nohup "${cmd[@]}" > "${work}/tpcWebGUI.log" 2>&1 < /dev/null ) &
    local pid=$!
    echo "$pid" > "$(gui_dir)/pid/tpcWebGUI_${port}.pid"     # used by 05_webgui_stop.sh
    local i
    for i in $(seq 1 60); do
        kill -0 "$pid" 2>/dev/null || { echo "ERROR: ${name} stopped, end of ${work}/tpcWebGUI.log:"; tail -15 "${work}/tpcWebGUI.log"; rm -f "$(gui_dir)/pid/tpcWebGUI_${port}.pid"; return 1; }
        python3 -c "import urllib.request,sys; urllib.request.urlopen('http://127.0.0.1:%s/api/view' % sys.argv[1], timeout=5)" "$port" 2>/dev/null \
            && { printf 'OK  %-14s PID %-7s %sproxy/%s/\n' "$name" "$pid" "${JUPYTERHUB_SERVICE_PREFIX:-/}" "$port"; return 0; }
        sleep 2
    done
    echo "ERROR: ${name} does not answer, log ${work}/tpcWebGUI.log"; return 1
}

JOBS=()
start_one data_standard $((PORT0))   standard --input.dataFile "$DATAFILE" --input.singleAsadGrawFile true & JOBS+=($!)
start_one data_shu      $((PORT0+1)) shu      --input.dataFile "$DATAFILE" --input.singleAsadGrawFile true & JOBS+=($!)
start_one mc_standard   $((PORT0+2)) standard --input.dataFile "$MCFILE" & JOBS+=($!)
start_one mc_shu        $((PORT0+3)) shu      --input.dataFile "$MCFILE" & JOBS+=($!)
nBad=0
for j in "${JOBS[@]}"; do wait "$j" || nBad=$((nBad+1)); done
exit "$nBad"
