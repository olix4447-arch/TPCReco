#!/usr/bin/env python3
"""Event lists for tpcWebGUI: no-beam background after the charge, border and Z cuts (no cut on the vertex X and Y), shu reconstruction.
Usage: make_selected_lists.py NO_BEAM_DIR DATADIR OUTDIR     one data set (list + JSON with geometry and pressure) per drift condition"""
import collections, json, os, sys
import numpy as np, uproot
from matplotlib.path import Path
base, data, out = map(os.path.abspath, sys.argv[1:4]); os.makedirs(out, exist_ok=True)
CHARGE, BORDER, SPAN, END = 300e3, 5, 91.1, 2.0       # [ADC], [mm], [mm]: slides 10-13 and 21; [mm] before the end of the time window
AREA = np.loadtxt("/home/jovyan/HIgS_analysis/shu_output/all_E826_110/active_area.txt"); inner = Path(AREA[AREA[:, 0] == BORDER][:, 1:])
sets = collections.OrderedDict(); first = {}; flow = collections.Counter()
for r in (l.split() for l in open(base + "/runs.txt") if l.startswith("background")):
    run, chunk, volt, v = r[1], int(r[2]), int(float(r[4])), float(r[5]); f = uproot.open("%s/shu/%s-%d.root" % (base, run, chunk))["trackTree"]
    t, q = f["track"].array(library="np"), f["shu"].array(library="np")["cluster_total_charge"]; ids = t["eventId"].astype(int)
    if chunk == 0: first[run] = 0; frames = len(ids)
    else: first[run] = chunk * frames
    P = [[t[c + p] for c in "xyz"] for p in ("Vtx", "AlphaEnd", "CarbonEnd")]; m = q > CHARGE; flow["all"] += len(m); flow["charge"] += m.sum()
    for p in P: m = m & inner.contains_points(np.column_stack(p[:2]))
    flow["border"] += m.sum(); pedestal = (25 / 25.0 - 10.24) * v * 10       # Z of time bin 25 (slide 20)
    m &= np.min([p[2] for p in P], 0) > pedestal; m &= abs(P[1][2] - P[0][2]) < SPAN; flow["Z start and span"] += m.sum()
    m &= np.max([p[2] for p in P], 0) < (511 / 25.0 - 10.24) * v * 10 - END; flow["Z end of window"] += m.sum()     # last time bin 511: 50.2 mm at 1470 V, 45.4 at 1568 V, 39.8 at 1372 V
    sets.setdefault(volt, []).extend((run, i - first[run], i) for i in sorted(ids[m]))
for k, (volt, ev) in enumerate(sorted(sets.items(), key=lambda x: {1470: 0, 1568: 1, 1372: 2}[x[0]]), 1):
    cfg = json.load(open("%s/configs/%s.json" % (base, ev[0][0]))); p = 110 if volt == 1470 else 131; name = "background_%dmbar_%dV" % (p, volt)
    open("%s/%s.txt" % (out, name), "w").write("# runId , entry , eventId\n" + "".join("%s , %d , %d\n" % e for e in ev))
    cfg["name"] = "%d. Background %d mbar, %d V: charge + border + Z cuts" % (k, p, volt); cfg["description"] = "%d events, shu: charge > 300000, border 5 mm, Z after time bin 25 and at least 2 mm before the end of the time window, |dZ alpha| < 91.1 mm; no vertex X and Y cut" % len(ev)
    cfg["input"].update(eventList=name + ".txt", eventListDataPath=base + "/graw" if volt == 1372 else data); json.dump(cfg, open("%s/%s.json" % (out, name), "w"), indent=1); print(name, len(ev), dict(collections.Counter(e[0] for e in ev)))
print(dict(flow))
