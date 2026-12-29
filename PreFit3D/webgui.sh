#!/bin/bash
# webgui.sh [--18] [PORT] - tpcWebGUI with PreFit3D: all real strict events (8.26 MeV), buttons PreFit3D / tpcReco / shu / prefilter or the key G change the algorithm
#   PORT: default 8089.  Ctrl+C stops it.  PreFit3D results come from the table made by uruchom.sh; after a new run of uruchom.sh: python3 scripts/webdata.py
#   --18: the version of PreFit3D with 18 free parameters (default: 14); it only adds ?par=18 to the address, both versions are always available
#   Box "Bad fits" (key B): events marked by you go to przeglad/zle_dopasowania.csv; its small server uses PORT + 1 (8090)
#   Saved tracks ("& Save"): web_saved/saved_DATE_TIME.root, tracks of tpcReco / shu / prefilter only
P3="$(cd "$(dirname "$0")" && pwd)"
B="$(dirname "$P3")"
A="$B/analiza_wybrane"
q=""
[ "$1" = --18 ] && {
    q="?par=18"
    shift
}
port="${1:-8089}"
M="$B/build_prefilter"
W="$P3/web_saved"
[ -s "$P3/web/prefit3d_data.js" ] || {
    echo "no web/prefit3d_data.js: run python3 scripts/webdata.py"
    exit 1
}
source "$B/shu_tools/shu_settings.sh"
setup_libraries
unset DISPLAY
export OMP_NUM_THREADS=1
mkdir -p "$W/sets"
cd "$W" || exit 1
python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$port" 2>/dev/null || {
    echo "port $port is in use, give another one: bash webgui.sh 8090"
    exit 1
}
python3 - "$A" "$W/sets" <<'P'
import json, sys

A, o = sys.argv[1:]
c = json.load(open(A + "/config/config.json"))
c["input"].update(eventList=A + "/listy/strict.txt", eventListDataPath=A + "/graw/strict")
json.dump(
    dict(
        c, name="8.26 MeV strict, PreFit3D", description="16O + 12C, strict selection"
    ),
    open(o + "/strict.json", "w"),
    indent=1,
)
P
G=$(ls "$A/graw/strict"/CoBo0_AsAd[0-3]_*.graw | paste -sd,)
HOME="$M/home" "$M/bin/tpcWebGUI" --meta.configJson "$A/config/config.json" --input.dataFile "$G" --input.singleAsadGrawFile true --web.documentRoot "$P3/web" --web.algorithmsFile "$A/config/algorytmy.json" --output.fileName "$W/saved_$(date +%Y%m%d_%H%M%S).root" \
    --display.develMode false --display.recoMode false --web.bindAddress 127.0.0.1 --web.port "$port" --web.dataSetDirs "$W/sets" --web.grawDataDirs "$W/sets" >"$W/tpcWebGUI_$port.log" 2>&1 &
P=$!
python3 "$P3/scripts/badfits.py" $((port + 1)) "${BADFITS:-}" $P & # list "Bad fits" (przeglad/zle_dopasowania.csv), ends together with the WebGUI
trap 'kill $P 2>/dev/null; wait $P 2>/dev/null' EXIT
trap 'exit 0' INT TERM
python3 - "$port" "$W/sets/strict.json" "$q" <<'P' || {
import json, os, sys, time, urllib.request as u

b = "http://127.0.0.1:%s/api/" % sys.argv[1]
for i in range(40):
    try:
        u.urlopen(b + "view", timeout=30)
        break
    except OSError:
        time.sleep(1)
else:
    sys.exit("tpcWebGUI does not answer")
r = json.load(
    u.urlopen(
        u.Request(
            b + "command",
            json.dumps(dict(cmd="openDataSet", path=sys.argv[2])).encode(),
            {"Content-Type": "application/json"},
        ),
        timeout=60,
    )
)
print("events opened:", r.get("ok"), r.get("error", ""))
print(
    "browser: %sproxy/%s/%s      stop: Ctrl+C"
    % (os.environ.get("JUPYTERHUB_SERVICE_PREFIX", "/"), sys.argv[1], sys.argv[3]),
    flush=True,
)
sys.exit(0 if r.get("ok") else 1)
P
    tail -5 "$W/tpcWebGUI_$port.log"
    exit 1
}
wait $P
