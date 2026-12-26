#!/usr/bin/env python3
"""How many MC events (and data events) every cut removes, one after another and each cut alone.
Usage: mc_losses.py DATA_prefilter.root MC_DIR OUTDIR"""
import os, sys
sys.argv = sys.argv[:4] + ["--zcut"]; sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from beam_split import *
STEPS = ("found", "charge", "dist", "border", "beam", "z", "dz")


def masks(t):
    with np.errstate(invalid="ignore"): return dict(found=t["ok"], charge=t["clusterTotalCharge"] > M.CHARGE, dist=t["avgEndpointDist"] > M.DIST, border=inside(t), beam=in_beam(t), z=z_window(t, ZMIN, ZMAX), dz=abs(delta_z(t)) < DZMAX)


def losses(t, truth=False):
    m = masks(t); now = np.ones(len(t["ok"]), bool); r = dict(start=len(now), left=[], lost=[], alone=[], only=[])
    for s in STEPS:
        new = now & m[s]; r["left"].append(int(new.sum())); r["lost"].append(int((now & ~m[s]).sum())); r["alone"].append(int((m["found"] & ~m[s]).sum())); rest = np.logical_and.reduce([m[q] for q in STEPS if q != s]); r["only"].append(int((rest & ~m[s]).sum()))
        if truth and s == "border": gone = now & ~m[s]; r["border_left_detector"], r["border_complete"] = int((gone & ~t["true_inside"]).sum()), int((gone & t["true_inside"]).sum())
        now = new
    assert r["start"] - sum(r["lost"]) == r["left"][-1]; return r


def one(k): return losses(add(M.mc("full", k)), True)


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as p: N = dict(zip(K4, p.map(one, K4)))
    d = data(DATA); N["data"] = losses(d); b = masks(d); q = np.logical_and.reduce([b[s] for s in STEPS if s not in ("beam",)]); N["out_beam"] = int((q & ~b["beam"]).sum()); N["steps"] = STEPS
    json.dump(N, open(DEST + "/numbers.json", "w"), indent=1); [print(k, v) for k, v in N.items()]
