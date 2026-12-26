#!/bin/bash
# 06_diagnose_webgui.sh - diagnostics of tpcWebGUI crashes (e.g. "free(): invalid size", Aborted).
# Runs several variants and collects everything into one report file:
#   A) gdb backtrace of the shu GUI command (seed per event)
#   B) shu with one random stream (perEventSeed=false, as in 02_run_v2.sh)
#   C) shu without the TPCReco dE/dx fit (tpcreco.dEdxFit=false, chargeRatio=false)
#   D) shu without the scan of the data directory (no --web.grawDataDirs)
#   E) native reconstruction (algorithm=standard)
#   F) tpcReco (no GUI) with the GUI parameters, first 3 events
# Usage: ./06_diagnose_webgui.sh [-c CHUNK]      Time: a few minutes. Ports 8091-8095.
source "$(dirname "$0")/shu_settings.sh"
CHUNK=0
while getopts "c:h" opt; do
    case $opt in
        c) CHUNK="$OPTARG" ;;
        *) sed -n 2,11p "$0"; exit 1 ;;
    esac
done
setup_libraries
unset DISPLAY

DIAG="$(gui_dir)/diag_webgui_${RUNID}"
rm -rf "${DIAG}"; mkdir -p "${DIAG}"
REPORT="$(gui_dir)/diag_webgui_report.txt"
exec > >(tee "${REPORT}") 2>&1

RUN_JSON=$(run_json_path "${RUNID}")
RECO_CFG="${DIAG}/tpcreco_config.json"
make_reco_config "${RUN_JSON}" "${RECO_CFG}" >/dev/null
DATAFILE=$(chunk_files "$CHUNK")
[ -n "$DATAFILE" ] || die "no files of chunk ${CHUNK}"
RES="${TPCRECO_BUILD}/resources"

# shu parameter variants
python3 - "${RES}/shuAnalysis_config_reproducible.json" "${DIAG}" <<'PYEOF'
import json, sys, copy
src, d = sys.argv[1], sys.argv[2]
c = json.load(open(src))
b = copy.deepcopy(c); b["random"]["perEventSeed"] = False
json.dump(b, open(d + "/shu_oneStream.json", "w"), indent=2)
n = copy.deepcopy(c); n["tpcreco"]["dEdxFit"] = False; n["tpcreco"]["chargeRatio"] = False
json.dump(n, open(d + "/shu_noDedx.json", "w"), indent=2)
PYEOF

echo "================ ENVIRONMENT ================"
date
echo "ROOT: $(root-config --version 2>/dev/null)  flags: $(root-config --cflags 2>/dev/null)"
echo "g++: $(g++ --version 2>/dev/null | head -1)"
echo "gdb: $(gdb --version 2>/dev/null | head -1)"
echo "LD_LIBRARY_PATH=${LD_LIBRARY_PATH}"
echo "TENSORFLOW_ROOT=${TENSORFLOW_ROOT:-}"
echo "--- sources"
git -C "${TPCRECO_SRC}" log -1 --format="%h %ci %s" 2>/dev/null
git -C "${TPCRECO_SRC}" status --short 2>/dev/null | head -40
echo "--- modification times (everything rebuilt after the patch?)"
ls -l --time-style=+%F_%T "${TPCRECO_SRC}/Reconstruction/include/TPCReco/TrackBuilder.h" \
      "${TPCRECO_BUILD}"/lib/libTPCReconstruction.so "${TPCRECO_BUILD}"/lib/libTPCWebServerClient.so \
      "${TPCRECO_BUILD}"/lib/libTPCEventSources.so "${TPCRECO_BUILD}/bin/tpcWebGUI" "${TPCRECO_BUILD}/bin/tpcReco" 2>&1 | awk '{print $6, $7}'
echo "--- tpcWebGUI libraries"
ldd "${TPCRECO_BIN}/tpcWebGUI" | grep -E "TPC|libCore|libHist|tensorflow|boost|not found"
echo "--- files of chunk ${CHUNK}"
echo "${DATAFILE}" | tr ',' '\n' | xargs ls -l

# starts tpcWebGUI; waits for a running server or a crash
run_variant() {
    local name="$1" port="$2"; shift 2
    local dir="${DIAG}/${name}"; mkdir -p "$dir"
    ( cd "$dir" && exec "${TPCRECO_BIN}/tpcWebGUI" --meta.configJson "${RECO_CFG}" \
        --input.dataFile "${DATAFILE}" --input.singleAsadGrawFile true \
        --display.develMode true --display.recoMode false \
        --web.bindAddress 127.0.0.1 --web.port "$port" "$@" > log.txt 2>&1 ) &
    local pid=$! result="NO ANSWER after 240 s"
    for i in $(seq 1 120); do
        if ! kill -0 "$pid" 2>/dev/null; then
            wait "$pid"; result="CRASH (exit code $?)"; break
        fi
        if python3 -c "import urllib.request,sys; urllib.request.urlopen('http://127.0.0.1:%s/api/view' % sys.argv[1], timeout=5)" "$port" 2>/dev/null; then
            result="OK (server running, first event reconstructed)"; kill -TERM "$pid"; wait "$pid" 2>/dev/null; break
        fi
        sleep 2
    done
    kill -0 "$pid" 2>/dev/null && kill -KILL "$pid"
    echo; echo "================ ${name}: ${result}"
    sed 's/\x1b\[[0-9;]*m//g' "$dir/log.txt" | grep -vE "^\s*(\||$)|collectEventFragments|Section|Merged|Direction|Ain|^\s+\"" | tail -25
}

echo; echo "================ A) gdb: shu, GUI parameters (shuAnalysis_config_reproducible.json)"
if command -v gdb >/dev/null; then
    mkdir -p "${DIAG}/A_gdb"
    ( cd "${DIAG}/A_gdb" && timeout 300 gdb -q -batch -ex "set pagination off" -ex "set print thread-events off" \
        -ex run -ex "echo \n===== BACKTRACE =====\n" -ex "bt 60" \
        -ex "echo \n===== ALL THREADS =====\n" -ex "thread apply all bt 12" \
        --args "${TPCRECO_BIN}/tpcWebGUI" --meta.configJson "${RECO_CFG}" \
        --input.dataFile "${DATAFILE}" --input.singleAsadGrawFile true \
        --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json \
        --display.develMode true --display.recoMode false \
        --web.bindAddress 127.0.0.1 --web.port 8091 --web.grawDataDirs "$(dirname "${DATADIR}")" > gdb.txt 2>&1 ) &
    GPID=$!
    for i in $(seq 1 150); do
        kill -0 "$GPID" 2>/dev/null || break
        if python3 -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8091/api/view', timeout=5)" 2>/dev/null; then
            echo "(server started under gdb - no crash)"; pkill -TERM -f "^${TPCRECO_BIN}/tpcWebGUI .*--web.port 8091"; break
        fi
        sleep 2
    done
    wait "$GPID" 2>/dev/null
    if grep -q "Program received signal" "${DIAG}/A_gdb/gdb.txt"; then
        sed 's/\x1b\[[0-9;]*m//g' "${DIAG}/A_gdb/gdb.txt" | sed -n '/Program received signal/,$p' | head -150
        echo "--- last lines of the program before the crash"
        sed 's/\x1b\[[0-9;]*m//g' "${DIAG}/A_gdb/gdb.txt" | grep -B12 -m1 "Program received signal" | grep -vE "collectEventFragments|^\s+\""
    else
        echo "no crash under gdb"
    fi
else
    echo "no gdb - backtrace skipped"
fi

run_variant B_shu_oneStream     8092 --reconstruction.algorithm shu --reconstruction.shuConfigFile "${DIAG}/shu_oneStream.json" --web.grawDataDirs "$(dirname "${DATADIR}")"
run_variant C_shu_noDedx        8093 --reconstruction.algorithm shu --reconstruction.shuConfigFile "${DIAG}/shu_noDedx.json" --web.grawDataDirs "$(dirname "${DATADIR}")"
run_variant D_shu_noDirScan     8094 --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json
run_variant E_standard          8095 --reconstruction.algorithm standard --web.grawDataDirs "$(dirname "${DATADIR}")"

echo; echo "================ F) tpcReco (no GUI), GUI parameters, 3 events"
mkdir -p "${DIAG}/F_tpcReco"
( cd "${DIAG}/F_tpcReco" && "${TPCRECO_BIN}/tpcReco" --meta.configJson "${RECO_CFG}" \
    --input.dataFile "${DATAFILE}" --input.singleAsadGrawFile true --input.readNEvents 3 \
    --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json \
    --display.develMode true > log.txt 2>&1 )
echo "exit code: $?"
sed 's/\x1b\[[0-9;]*m//g' "${DIAG}/F_tpcReco/log.txt" | grep -vE "^\s*(\||$)|collectEventFragments|Section|Merged|Direction|Ain|^\s+\"" | tail -15

echo; echo "Report: ${REPORT}"
