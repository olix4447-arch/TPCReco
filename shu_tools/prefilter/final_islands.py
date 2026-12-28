#!/usr/bin/env python3
"""Loose cut and strict cut on the MEASURED charge (the data are not changed; environment CHARGE=corrected: 0.92 Q / (sin theta)^0.2) against the total length, and the division into 16O + 12C, uncertain, 17O + 18O. Data (in_beam, Z cut) and the MC corrected with the strip saturation.
Corrected MC: finished 20k samples, the loss q = g q0 / (1 + (g q0 / Qs)^p)^(1/p) is applied to the charge of every strip (parameters of report/strip_offline.py); the data are compared with this charge directly.
Usage: final_islands.py CACHE.pkl(loss_cache.py) STRIP.json(strip_offline.py) OUTDIR"""
import json, os, pickle, sys
import numpy as np, uproot, awkward as ak
from concurrent.futures import ProcessPoolExecutor
CACHE, STRIP, OUT = sys.argv[1:4]; MCD = "/home/jovyan/HIgS_analysis/shu_output/mc/E826_110_20k_tuned"; KINDS = ("O16", "3prong", "O17", "O18"); K = .9192139212617958; CH = "C" if os.environ.get("CHARGE") == "corrected" else "Q"      # charge used for the cuts and the figures
CUT = {"loose": (15., 80., .07, .27, .5), "strict": (22., 75., .08, .25, .8)}; LOW, UP, SL = (16.7, 18.85, .2) if os.environ.get("LINES") == "old" else (39.5, 42.5, .7)      # dividing lines Q = -SL L + LOW / UP; LINES=old: before 2026-12-27 evening; strict cut from 22 mm (user, 2026-12-27), before 17.5 mm
V = ["endpointDist3D", "endpoint1_z", "endpoint2_z"] + ["endpoint%d%s_strip" % (e, p) for e in (1, 2) for p in "UVW"]
FORM = {n: v for n, v in json.load(open(STRIP)).items()}; os.makedirs(OUT, exist_ok=True)


def part(a):      # charge of the planes after the loss, for every form
    k, i = a; t = uproot.open("%s/full/%s/log/pre_%03d.root" % (MCD, k, i))["prefilterTree"].arrays(V + ["eventID", "clusterTotalCharge", "pixelPlane", "pixelStrip", "dQ"]); m = len(t); n = ak.to_numpy(ak.num(t.dQ)); ev = np.repeat(np.arange(m), n)
    key = ev * 3000 + ak.to_numpy(ak.flatten(t.pixelPlane)) * 1000 + np.floor(ak.to_numpy(ak.flatten(t.pixelStrip)) / 1.5 + .25).astype(int) + 400; u, j = np.unique(key, return_inverse=True); q0 = np.bincount(j, ak.to_numpy(ak.flatten(t.dQ))); e, pl = u // 3000, u % 3000 // 1000; o = {v: ak.to_numpy(t[v]) for v in V + ["eventID", "clusterTotalCharge"]}; o["chunk"] = np.full(m, i)
    for f, x in FORM.items(): p = float(f[2:]); q = np.maximum(q0 * np.array(x["gain"])[pl], 0); q = q / (1 + (q / x["Qs"]) ** p) ** (1 / p); o[f] = np.array([np.bincount(e[pl == c], q[pl == c], m) for c in range(3)]).T / 1e5
    return k, o


def mc():
    p = OUT + "/mc_strip.pkl"
    if os.path.exists(p) and os.path.getmtime(p) > os.path.getmtime(STRIP): return pickle.load(open(p, "rb"))
    code = "import sys,pickle; sys.argv=['x','/dev/null',%r,'/tmp/x','--zcut']; sys.path[:0]=[%r]; import beam_split as bs, uproot; k=%r\nt=bs.sample(k); r=uproot.open(%r+'/full/'+k+'/all_events/prefilter.root')['prefilter'].arrays(['chunk']+%r,library='np'); m=t['sets']['in_beam']; pickle.dump({v:x[m] for v,x in r.items()},open(%r+'/'+k+'.keys','wb'))"
    import subprocess; [q.wait() for q in [subprocess.Popen([sys.executable, "-c", code % (MCD, os.path.dirname(os.path.abspath(__file__)), k, MCD, V + ["eventID", "clusterTotalCharge"], OUT)]) for k in KINDS]]; R = {}
    with ProcessPoolExecutor(7) as pool: X = list(pool.map(part, [(k, i) for k in KINDS for i in range(len(uproot_parts(k)))]))
    for k in KINDS:
        # selection, ends (third plane) and length from the analysed tree, the same as in the data; the charge after the loss from the pixels
        o = [x for q, x in X if q == k]; r = {v: np.concatenate([x[v] for x in o]) for v in o[0]}; f = "%s/%s.keys" % (OUT, k); a = pickle.load(open(f, "rb")); os.remove(f); key = lambda t: t["chunk"].astype(np.int64) * 10 ** 7 + t["eventID"]
        i = np.argsort(key(r)); j = i[np.searchsorted(key(r)[i], key(a))]; assert (key(r)[j] == key(a)).all() and np.allclose(r["clusterTotalCharge"][j], a["clusterTotalCharge"]); R[k] = dict(a, **{f: r[f][j] for f in FORM})
    pickle.dump(R, open(p, "wb")); return R


def uproot_parts(k): import glob; return glob.glob("%s/full/%s/log/pre_*.root" % (MCD, k))
def table(r, q): L = r["endpointDist3D"]; dz = np.abs(r["endpoint1_z"] - r["endpoint2_z"]); u = np.minimum(dz / L, 1); s = np.maximum(np.sqrt(1 - u * u), .05); return dict(L=L, Q=q, u=u, C=K * q / s ** .2)
def inside(L, Q, c): return (L > c[0]) & (L < c[1]) & (Q > c[2] * L) & (Q < c[3] * L - c[4])
def region(L, Q): y = Q + SL * L; return np.where(y < LOW, 1, np.where(y > UP, 3, 2))
def count(t, cut, box=CH, line=CH): m = inside(t["L"], t[box], CUT[cut]); r = region(t["L"], t[line]); return [int((m & (r == i)).sum()) for i in (1, 2, 3)]


R = pickle.load(open(CACHE, "rb")); D = table(R["data"], R["data"]["clusterTotalCharge"] / 1e5); S = mc(); M = {f: {k: table(S[k], S[k][f].sum(1)) for k in KINDS} for f in FORM}; OLD = {k: table(S[k], S[k]["clusterTotalCharge"] / 1e5) for k in KINDS}
if __name__ == "__main__":
    f1 = "p=1"; N = dict(in_beam=len(D["L"]), data={}, MC={}, MC_n={k: len(OLD[k]["L"]) for k in KINDS})
    for c in CUT:
        N["data"][c] = {n: count(D, c, *b) for n, b in (("used", CH + CH), ("cuts and lines on corrected", "CC"), ("cut on measured, lines on corrected", "QC"), ("cuts and lines on measured", "QQ"))}; m = inside(D["L"], D[CH], CUT[c]) & (region(D["L"], D[CH]) == 1); N["data"][c]["16O+12C, 22-48 mm"] = int((m & (D["L"] > 22) & (D["L"] < 48)).sum())
        N["MC"][c] = {n: {k: [round(100 * x / len(t[k]["L"]), 3) for x in count(t[k], c, *b)] for k in KINDS} for n, t, b in [("old MC, measured charge", OLD, "QQ")] + [(f, M[f], CH + CH) for f in FORM]}
    same = inside(D["L"], D["C"], CUT["loose"]), inside(D["L"], D["Q"], CUT["loose"]); N["loose_corrected_vs_measured"] = [int((same[0] & ~same[1]).sum()), int((same[1] & ~same[0]).sum())]
    json.dump(N, open(OUT + "/numbers.json", "w"), indent=1); print(json.dumps(N["data"], indent=0), N["loose_corrected_vs_measured"], N["MC_n"]); [print(c, n, x) for c in CUT for n, x in N["MC"][c].items() if n in ("old MC, measured charge", "p=1", "p=2")]
