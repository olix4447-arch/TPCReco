#!/bin/bash
# webgui.sh [SET] [PORT] - one tpcWebGUI for the selected events, the algorithm (tpcReco, shu, prefilter) is changed with the buttons on the page or the key G
#   SET: strict (default), loose or uncertain - opened at the start; the other two are in the "Data set" window of the page
#   PORT: default 8087.  Ctrl+C stops it.  Saved tracks ("& Save"): wyniki/webgui/saved_DATE_TIME.root, a new file at every start
A="$(cd "$(dirname "$0")" && pwd)"; B="$(dirname "$A")"; set_="${1:-strict}"; port="${2:-8087}"; M="$B/build_prefilter"; W="$A/wyniki/webgui"
[ -s "$A/listy/$set_.txt" ] || { sed -n 2,4p "$0"; exit 1; }
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1; mkdir -p "$W/sets"; cd "$W" || exit 1
python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$port" 2>/dev/null || { echo "port $port is in use: another webgui.sh is running? Give another port: bash webgui.sh $set_ 8088"; exit 1; }
python3 - "$A" "$W/sets" <<'P'
import json, sys
A, o = sys.argv[1:]; c = json.load(open(A + "/config/config.json"))
for s, d in (("strict", "22 < L < 75 mm, 0.08 L < Q < 0.25 L - 0.8, below the line -0.7 L + 39.5: 16O + 12C, recommended"), ("loose", "15 < L < 80 mm, 0.07 L < Q < 0.27 L - 0.5, below the line -0.7 L + 39.5: 16O + 12C with more background"), ("uncertain", "between the lines -0.7 L + 39.5 and + 42.5")):
    n = sum(1 for l in open("%s/listy/%s.txt" % (A, s)) if l.strip() and l[0] != "#"); c["input"].update(eventList="%s/listy/%s.txt" % (A, s), eventListDataPath="%s/graw/%s" % (A, s)); json.dump(dict(c, name="8.26 MeV %s: %d events" % (s, n), description=d), open("%s/%s.json" % (o, s), "w"), indent=1)
P
G=$(ls "$A/graw/$set_"/CoBo0_AsAd[0-3]_*.graw | paste -sd,)
HOME="$M/home" "$M/bin/tpcWebGUI" --meta.configJson "$A/config/config.json" --input.dataFile "$G" --input.singleAsadGrawFile true --web.algorithmsFile "$A/config/algorytmy.json" --output.fileName "$W/saved_$(date +%Y%m%d_%H%M%S).root" \
    --display.develMode false --display.recoMode false --web.bindAddress 127.0.0.1 --web.port "$port" --web.dataSetDirs "$W/sets" --web.grawDataDirs "$W/sets" > "$W/tpcWebGUI_$port.log" 2>&1 & P=$!
trap 'kill $P 2>/dev/null; wait $P 2>/dev/null' EXIT; trap 'exit 0' INT TERM
python3 - "$port" "$W/sets/$set_.json" <<'P' || { tail -5 "$W/tpcWebGUI_$port.log"; exit 1; }
import json, os, sys, time, urllib.request as u
b = "http://127.0.0.1:%s/api/" % sys.argv[1]
for i in range(40):
    try: u.urlopen(b + "view", timeout=30); break
    except OSError: time.sleep(1)
else: sys.exit("tpcWebGUI does not answer")
r = json.load(u.urlopen(u.Request(b + "command", json.dumps(dict(cmd="openDataSet", path=sys.argv[2])).encode(), {"Content-Type": "application/json"}), timeout=60)); print("events opened:", r.get("ok"), r.get("error", "")); print("browser: %sproxy/%s/      stop: Ctrl+C" % (os.environ.get("JUPYTERHUB_SERVICE_PREFIX", "/"), sys.argv[1]), flush=True); sys.exit(0 if r.get("ok") else 1)
P
wait $P
