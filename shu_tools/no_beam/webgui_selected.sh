#!/bin/bash
# webgui_selected.sh [PORT] - one tpcWebGUI (shu, default port 8080) with the background events after the charge, border and Z cuts.
# The three drift conditions are three data sets in the Open dialog. Stop: ../05_webgui_stop.sh -p PORT
source "$(dirname "$0")/../shu_settings.sh"; setup_libraries; unset DISPLAY; PORT=${1:-8080}
SETS="${OUTDIR}/no_beam/webgui_selected"; WORK="$(gui_dir)/background_selected_shu_p${PORT}"; mkdir -p "$WORK" "$(gui_dir)/pid"
python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$PORT" 2>/dev/null || die "port ${PORT} in use"
F="${SETS}/background_110mbar_1470V.json"; RUNID=$(awk '!/^#/{print $1; exit}' "${F%.json}.txt"); DATADIR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['eventListDataPath'])" "$F")
make_reco_config "$F" "$WORK/config.json" >/dev/null; python3 - "$WORK/config.json" <<'P'
import json,sys; c=json.load(open(sys.argv[1])); [c["input"].pop(k) for k in ("eventList","eventListDataPath")]; json.dump(c,open(sys.argv[1],"w"),indent=1)
P
DATAFILE=$(chunk_files 0); [ -n "$DATAFILE" ] || die "no graw files of run $RUNID in $DATADIR"
( cd "$WORK" && exec nohup "${TPCRECO_BIN}/tpcWebGUI" --meta.configJson "$WORK/config.json" --input.dataFile "$DATAFILE" --input.singleAsadGrawFile true \
  --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json --display.develMode true --display.recoMode false \
  --web.bindAddress 127.0.0.1 --web.port "$PORT" --web.dataSetDirs "$SETS" --web.grawDataDirs "$SETS" > "$WORK/tpcWebGUI.log" 2>&1 ) &
echo $! > "$(gui_dir)/pid/tpcWebGUI_${PORT}.pid"
python3 - "$PORT" "$F" <<'P' || { tail -20 "$WORK/tpcWebGUI.log"; exit 1; }
import json,sys,time,urllib.request as u
b="http://127.0.0.1:%s/api/"%sys.argv[1]
for i in range(90):
    try: u.urlopen(b+"view",timeout=30); break
    except OSError: time.sleep(1)
else: sys.exit("tpcWebGUI does not answer")
r=json.load(u.urlopen(u.Request(b+"command",json.dumps(dict(cmd="openDataSet",path=sys.argv[2])).encode(),{"Content-Type":"application/json"}),timeout=90)); print("data set opened:",r); sys.exit(0 if r.get("ok") else 1)
P
echo "browser: ${JUPYTERHUB_SERVICE_PREFIX:-/}proxy/${PORT}/"
