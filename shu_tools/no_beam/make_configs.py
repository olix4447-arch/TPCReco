#!/usr/bin/env python3
"""Configuration and run list for the no-beam data: OUT/configs/<RUN>.json, OUT/runs.txt (GROUP RUN PRESSURE DRIFT_V VELOCITY SINGLE_ASAD FILES).
Runs that are not in the logbook take the conditions of the nearest logbook run (NEAREST). Drift voltages without a geometry file:
drift velocity interpolated in E/p between the MAGBOLTZ values of the repository (geometry files, 293 K), geometry = copy of the 110 mbar file."""
import glob, json, os, re, sys
import numpy as np
SRC = "/home/jovyan/HIgS_2026/no_beam/"; REPO = "/home/jovyan/HIgS_analysis/TPCReco_develAK/"; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT + "/configs", exist_ok=True)
RUNS = REPO + "Analysis/python/HIgS_2026_runs/"; GEO = REPO + "build/resources/"
NEAREST = {"20260731191018": "2026-08-01T18-39-32", "20260809195737": "2026-08-09T19-04-05", "20260810133722": "2026-08-10T14-41-33", "20260817084825": "2026-08-17T08-19-33", "20260819170140": "2026-08-19T18-01-41", "20260824083340": "2026-08-24T13-33-03"}
VEL = sorted((v / p, w) for p, v, w in ((130, 1372, 0.390), (130, 1568, 0.445), (110, 1470, 0.4921), (130, 1764, 0.500)))      # [V/mbar], [cm/us]
rows = []
for g in ("background", "AmBe_source", "likely_no_beam"):
    files = sorted(glob.glob(SRC + g + "/*.graw")); runs = sorted({re.sub(r"\D", "", re.search(r"_(2026-\d\d-\d\dT[\d:]+)\.", f).group(1)) for f in files})
    for r in runs:
        mine = [f for f in files if re.sub(r"\D", "", re.search(r"_(2026-\d\d-\d\dT[\d:]+)\.", f).group(1)) == r]
        key = NEAREST.get(r) or "%s-%s-%sT%s-%s-%s" % (r[:4], r[4:6], r[6:8], r[8:10], r[10:12], r[12:]); x = json.load(open(RUNS + key + ".json")); volt = x["run"]["drift_V"]; cond = dict(x["conditions"])
        geo = x["input"].get("geometryFile")
        if geo: vel = float(re.search(r"^DRIFT VELOCITY:\s*([\d.]+)", open(GEO + geo).read(), re.M).group(1)); path = geo
        else:
            vel = round(float(np.interp(volt / cond["pressure"], *zip(*VEL))), 4); path = OUT + "/configs/geometry_110mbar_%dV_25MHz.dat" % volt
            t = open(GEO + "geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat").read(); t, k = re.subn(r"(?m)^DRIFT VELOCITY:\s*[\d.]+", "DRIFT VELOCITY: %.4f" % vel, t); assert k == 1; open(path, "w").write(t)
        cond.setdefault("temperature", 296.0)
        json.dump({"input": {"geometryFile": path}, "conditions": cond}, open(OUT + "/configs/%s.json" % r, "w"), indent=2)
        parts = {}
        for f in mine: parts.setdefault(f[-9:-5], []).append(f)
        for c in sorted(parts):
            if len(parts[c]) == 1: parts[c] = [OUT + "/graw/" + os.path.basename(parts[c][0]).replace("CoBo_", "CoBo0_AsAd%d_" % k) for k in range(4)]      # made by split_graw.py
            single = True; assert len(parts[c]) == 4 and all(map(os.path.exists, parts[c])); rows.append((g, r, int(c), cond["pressure"], volt, vel, "true" if single else "false", ",".join(sorted(parts[c]))))
open(OUT + "/runs.txt", "w").write("".join(" ".join(map(str, x)) + "\n" for x in rows))
for x in rows: print(*x[:7])
