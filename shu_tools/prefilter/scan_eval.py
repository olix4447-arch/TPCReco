#!/usr/bin/env python3
"""Effect of the pre-filter constants, from the files of run_scan.sh. The same events are used for every setting.
Usage: scan_eval.py SCAN_MC_DIR MC_DIR [SCAN_DATA_DIR] [--json OUT]
MC: tracks fully inside the detector, no cuts; good = both 3D ends closer than 5 mm to the truth.  +a/-b: events gained / lost against `default`.
Data: contained tracks after the two cuts; the length peaks near 54 and 59 mm and the separation of the dots."""
import argparse, contextlib, glob, io, json, os, sys
import numpy as np, uproot
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../mc/e826"]
import third_plane as TP, mcdata as M
from matplotlib.path import Path

_b = np.loadtxt(M.BASE + "all_E826_110/active_area.txt"); AREA0, AREA5 = (_b[_b[:, 0] == k][:, 1:] for k in (0, 5))
KIND = ("O16", "O17", "O18", "3prong", "dots")


def tree(files, name, gap=7.0):
    P = []
    for f in files: P.append(uproot.open(f)[name].arrays(library="np"))
    t = {k: np.concatenate([p[k] for p in P]) for k in P[0]}; t["file"] = np.repeat(np.arange(len(P)), [len(p["skipped"]) for p in P])
    t["insideUVW"] = np.zeros(len(t["skipped"]), bool)
    with contextlib.redirect_stdout(io.StringIO()): TP.apply(t, gap, AREA0)
    t["ok"] = ~t["skipped"].astype(bool); return t


def cuts(t, q=M.CHARGE, d=M.DIST): return t["ok"] & (t["clusterTotalCharge"] > q) & (t["avgEndpointDist"] > d)


def contained(t):
    c = np.maximum(t["endpoint1_z"], t["endpoint2_z"]) < 40
    for e in "12": c = c & Path(AREA5).contains_points(np.column_stack([t["endpoint%s_x" % e], t["endpoint%s_y" % e]]))
    return c


def truth(path, n):
    t = uproot.open(path)["TPCData/SimEvent"]; g = lambda b: t["tracks/tracks." + b].array(entry_stop=n)
    stop, start, ins = g("stopPos").tolist(), g("startPos").tolist(), g("isFullyContained").tolist(); E, I = [], []
    for a, b, i in zip(stop, start, ins):
        p = np.array([[q[c] for c in ("fX", "fY", "fZ")] for q in a + b[:1]], float); d = np.linalg.norm(p[:, None] - p[None], axis=2)
        j, k = np.unravel_index(d.argmax(), d.shape); E.append((p[j], p[k])); I.append(all(i))
    return np.array(E), np.array(I)


def quality(t, E, I):
    r = np.array([[t["endpoint%d_%s" % (e, c)] for c in "xyz"] for e in (1, 2)], float).transpose(2, 0, 1)
    err = np.minimum(*(np.linalg.norm(r[:, s] - E, axis=2).max(1) for s in ([0, 1], [1, 0]))); err[~t["ok"]] = 1e9
    return err, t["endpointDist3D"] - np.linalg.norm(E[:, 0] - E[:, 1], axis=1)


def names(f): return [k.split(";")[0] for k in uproot.open(f).keys(recursive=False)]


def width68(x): a, b = np.percentile(x, [16, 84]); return (b - a) / 2


def peak(L, lo, hi):
    """iterated mean and sigma in a window of +-1.5 sigma around the maximum"""
    x = L[(L > lo) & (L < hi)]; h, e = np.histogram(x, np.arange(lo, hi + 0.1, 1.0)); m, s = e[h.argmax()] + 0.5, 1.5
    for _ in range(20):
        y = x[abs(x - m) < 1.5 * s]
        if len(y) < 10: return np.nan, np.nan, len(y)
        m, s = y.mean(), np.clip(y.std() / 0.743, 0.5, 4)      # 0.743: sigma of a Gaussian cut at 1.5 sigma
    return m, s, len(y)


def mc_scan(scan, mcdir):
    R = {}
    for k in KIND:
        files = sorted(glob.glob("%s/mc_%s_*.root" % (scan, k)))
        if not files: continue
        T = [truth("%s/full/%s/%s" % (mcdir, k, os.path.basename(f)), len(uproot.open(f)["default/skipped"].array())) for f in files]
        E, I = (np.concatenate([x[j] for x in T]) for j in (0, 1)); ref = None
        for s in names(files[0]):
            t = tree(files, s); err, dL = quality(t, E, I); good = err < 5; ref = good if s == "default" else ref; m = I & t["ok"]; c = cuts(t)
            R.setdefault(s, {})[k] = dict(n=int(I.sum()), eff=100 * good[I].mean(), eff3=100 * (err[I] < 3).mean(), gained=int((good & ~ref)[I].sum()), lost=int((~good & ref)[I].sum()), err=float(np.median(err[m])),
                                          bias=float(np.median(dL[m])), res=width68(dL[m]), cut=100 * c.mean(), all=len(c), passed=int(c.sum()), skipped=int((~t["ok"]).sum()), charge=float(np.median(t["clusterTotalCharge"][m])), width=float(np.median(t["sumDxDQ_norm"][m])))
    return R


def data_scan(scan):
    files = sorted(glob.glob(scan + "/*.root")); R = {}
    for s in names(files[0]):
        t = tree(files, s); c = cuts(t); L = t["endpointDist3D"][c & contained(t)]; q = t["clusterTotalCharge"]; d = t["ok"] & (q > 4e4) & (q < 1.8e5) & (t["avgEndpointDist"] < 12)
        near = lambda x: int((t["ok"] & (abs(q / 1.8e5 - 1) < x)).sum()); p1, p2 = peak(L, 50, 56.5), peak(L, 56.5, 64)
        R[s] = dict(events=len(c), skipped=int((~t["ok"]).sum()), passed=int(c.sum()), contained=len(L), dots=int(d.sum()), dotQ=float(np.median(q[d])), dotL=float(np.median(t["endpointDist3D"][d])), nearCut=near(0.1), p1=p1, p2=p2, trackQ=float(np.median(q[c])), res3=float(np.mean(t["thirdPlaneResidual"][c] < 3)))
    return R


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("scan"); a.add_argument("mc"); a.add_argument("data", nargs="?"); a.add_argument("--json"); a = a.parse_args(); out = {}
    out["mc"] = R = mc_scan(a.scan, a.mc); kinds = [k for k in KIND if k in R["default"]]
    for k in kinds:
        print("\n== %s, %d contained tracks\n%-10s %7s %7s %9s %7s %7s %6s %8s %7s %9s %6s" % (k, R["default"][k]["n"], "setting", "<5mm %", "<3mm %", "+gain/-loss", "err mm", "bias mm", "res mm", "cuts %", "skipped", "charge", "width"))
        for s in R: x = R[s][k]; print("%-10s %7.2f %7.2f  +%3d/-%3d  %7.2f %7.2f %6.2f %8.2f %7d %9.0f %6.3f" % (s, x["eff"], x["eff3"], x["gained"], x["lost"], x["err"], x["bias"], x["res"], x["cut"], x["skipped"], x["charge"], x["width"]))
    if a.data:
        out["data"] = D = data_scan(a.data); print("\n== data\n%-10s %7s %7s %7s %7s %8s %6s %7s %14s %14s %6s" % ("setting", "events", "skipped", "passed", "contain", "dotQ", "dotL", "nearCut", "peak1 m/s", "peak2 m/s", "res<3"))
        for s, x in D.items(): print("%-10s %7d %7d %7d %7d %8.0f %6.2f %7d %7.2f %6.2f %7.2f %6.2f %6.3f" % (s, x["events"], x["skipped"], x["passed"], x["contained"], x["dotQ"], x["dotL"], x["nearCut"], *x["p1"][:2], *x["p2"][:2], x["res3"]))
    if a.json: json.dump(out, open(a.json, "w"), indent=1)
