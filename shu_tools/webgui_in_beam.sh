#!/bin/bash
# webgui_in_beam.sh [ALGORITHM...] - tpcWebGUI with the 17 659 in_beam events of 8.26 MeV, one server per algorithm (default: all three)
#   tpcReco    port 8081  standard reconstruction with stronger cleaning (CLEAN below), TPCReco_merge_AK (build_merge_geant)
#   shu        port 8082  shuAnalysis from the same program as tpcReco (identical to TPCReco_develAK, newer display), 2.8 sigma, fixed seed per event
#   prefilter  port 8086  two most separated pixels, no vertex, TPCReco_prefilter (build_prefilter), 2.6 sigma as in the analysis
# All three open the same event list, so the same number in the List box is the same event. Stop: ./05_webgui_stop.sh -p PORT
source "$(dirname "$0")/shu_settings.sh"; setup_libraries; unset DISPLAY
B=/home/jovyan/HIgS_analysis; OUT="$B/shu_output/16O_12C_cuts/webgui"; SETS="$OUT/data_set"; DATADIR=/home/jovyan/HIgS_2026/E826_110; mkdir -p "$SETS" "$(gui_dir)/pid"
LIST="${LIST:-$B/PDF_wyniki_first_cuts/listy_eventow_8.26MeV/events_8.26MeV_2_border_Z_in_beam.txt}"; RUNID=$(awk '!/^#/{print $1; exit}' "$LIST")
# conditions: mean of the run files, weighted with the number of listed events (110.3-111.4 mbar, the geometry is the same for all runs)
python3 - "$LIST" "$SETS/in_beam_8.26MeV.json" "$OUT/config.json" "$B/TPCReco_merge_AK/resources/HIgS_2026_runs" "$DATADIR" <<'P' || die "data set"
import collections, json, sys
lst, ds, cfg, runs, data = sys.argv[1:]; n = collections.Counter(l.split(",")[0].strip() for l in open(lst) if l.strip() and l[0] != "#"); s = collections.defaultdict(list); g = set()
for r, k in n.items():
    j = json.load(open("%s/%s-%s-%sT%s-%s-%s.json" % (runs, r[:4], r[4:6], r[6:8], r[8:10], r[10:12], r[12:]))); g.add(j["input"]["geometryFile"]); [s[q].append((j["conditions"][q], k)) for q in ("pressure", "temperature") if q in j["conditions"]]
assert len(g) == 1; m = {q: round(sum(a * b for a, b in v) / sum(b for _, b in v), 2) for q, v in s.items()}; c = dict(input=dict(geometryFile=g.pop()), conditions=dict(samplingRate=25.0, **m), beamParameters=dict(energy=8.26)); json.dump(c, open(cfg, "w"), indent=1)
c["input"].update(eventList=lst, eventListDataPath=data); json.dump(dict(c, name="8.26 MeV in_beam: %d events" % sum(n.values()), description="charge > 180000, avgEndpointDist > 12 mm, border 3 mm, beam_cut Y [-10, 9] mm, Z [-46.2, 46.2] mm"), open(ds, "w"), indent=1); print("conditions", m, "events", sum(n.values()))
P
FILES=$(chunk_files 0); [ -n "$FILES" ] || die "no graw files of run $RUNID"
start() {   # NAME PORT BIN HOME OPTIONS...
    local w="$OUT/$1_p$2" name=$1 port=$2 bin=$3 home=$4; shift 4; mkdir -p "$w"
    python3 -c "import socket,sys; s=socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.bind(('127.0.0.1', int(sys.argv[1])))" "$port" 2>/dev/null || { echo "$name: port $port in use"; return 1; }
    ( cd "$w" && HOME="$home" exec nohup "$bin/tpcWebGUI" --meta.configJson "$OUT/config.json" --input.dataFile "$FILES" --input.singleAsadGrawFile true "$@" --display.develMode false --display.recoMode false \
      --web.bindAddress 127.0.0.1 --web.port "$port" --web.dataSetDirs "$SETS" --web.grawDataDirs "$SETS" > "$w/tpcWebGUI.log" 2>&1 ) &
    echo $! > "$(gui_dir)/pid/tpcWebGUI_$port.pid"
    python3 - "$port" "$SETS/in_beam_8.26MeV.json" "$name" <<'P' || { tail -15 "$w/tpcWebGUI.log"; return 1; }
import json, os, sys, time, urllib.request as u
b = "http://127.0.0.1:%s/api/" % sys.argv[1]
for i in range(60):
    try: u.urlopen(b + "view", timeout=30); break
    except OSError: time.sleep(1)
else: sys.exit("%s does not answer" % sys.argv[3])
r = json.load(u.urlopen(u.Request(b + "command", json.dumps(dict(cmd="openDataSet", path=sys.argv[2])).encode(), {"Content-Type": "application/json"}), timeout=90)); print(sys.argv[3], "port", sys.argv[1], "data set ok:", r.get("ok"), r.get("error", ""), "browser: %sproxy/%s/" % (os.environ.get("JUPYTERHUB_SERVICE_PREFIX", "/"), sys.argv[1])); sys.exit(0 if r.get("ok") else 1)
P
}
# stronger cleaning for tpcReco: with the default settings the line fit follows the crosstalk band (same time, many strips); 252 events of two runs,
# end of the track > 10 mm off: 17% -> 6%
CLEAN=(--hitFilter.recoClusterThreshold 100 --hitFilter.recoClusterDeltaStrips 1 --hitFilter.recoClusterDeltaTimeCells 3 --reconstruction.cleanClusterThreshold 0.3 --reconstruction.cleanClusterEmptyBinThreshold 100)
[ $# -gt 0 ] || set -- tpcReco shu prefilter
P=(); for a in "$@"; do case $a in
    tpcReco) start tpcReco 8081 "$B/build_merge_geant/bin" "$B/build_merge_geant/home" --reconstruction.algorithm standard "${CLEAN[@]}" & ;;
    shu) start shu 8082 "$B/build_merge_geant/bin" "$B/build_merge_geant/home" --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json & ;;
    prefilter) start prefilter 8086 "$B/build_prefilter/bin" "$B/build_prefilter/home" --reconstruction.algorithm prefilter --reconstruction.shuConfigFile "$B/shu_tools/prefilter/shuAnalysis_config_nSigma2.6.json" & ;;
    *) die "unknown algorithm $a" ;; esac; P+=($!); done
bad=0; for p in "${P[@]}"; do wait "$p" || bad=1; done; exit $bad
