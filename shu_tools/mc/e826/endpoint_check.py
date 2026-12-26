"""How well the pre-filter finds endpoints 1 and 2, checked with the MC truth. Usage: endpoint_check.py OUTDIR
endpoint 1 = the end earlier in time (smaller Z), endpoint 2 = the later one. No cuts; tracks fully inside the active volume."""
import glob, itertools, os, sys
import numpy as np, uproot
import mcdata as M

A = np.array([[0.0, 1.0], [np.sqrt(3) / 2, -0.5], [-np.sqrt(3) / 2, -0.5]]); PAIRS = ((0, 1), (0, 2), (1, 2))


def points(v, k):
    """all stop points and the vertex (n, 4, 3), missing = nan; index of the two most distant ones, ordered by Z"""
    P = []
    for f in sorted(glob.glob(M.MC + "%s/%s/mc_%s_*.root" % (v, k, k))):
        t = uproot.open(f)["TPCData/SimEvent"]; stop, start = t["tracks/tracks.stopPos"].array().tolist(), t["tracks/tracks.startPos"].array().tolist()
        for a, b in zip(stop, start):
            p = [[q[c] for c in ("fX", "fY", "fZ")] for q in a] + [[b[0][c] for c in ("fX", "fY", "fZ")]]
            P.append(p[:-1] + [[np.nan] * 3] * (4 - len(p)) + p[-1:])     # columns 0..2 particles, 3 vertex
    P = np.array(P, float); d = np.nan_to_num(np.linalg.norm(P[:, :, None] - P[:, None], axis=3), nan=-1).reshape(len(P), -1).argmax(1)
    i = np.column_stack([d // 4, d % 4]); z = np.take_along_axis(P[:, :, 2], i, 1); i[z[:, 0] > z[:, 1]] = i[z[:, 0] > z[:, 1]][:, ::-1]
    return P, i


def load(v, k):
    t = M.mc(v, k); f = uproot.open(M.MC + "%s/%s/all_events/prefilter.root" % (v, k))["prefilter"]; n = np.arange(len(t["ok"]))
    names = ["endpoint%d%s_%s" % (e, p, w) for e in (1, 2) for p in "UVW" for w in ("time", "strip")]; e2 = f.arrays(names + ["pairCode", "endsSwapped"], library="np")
    P, i = points(v, k); true = np.stack([P[n, i[:, 0]], P[n, i[:, 1]]], 1)         # (n, end, xyz)
    assert np.allclose(np.sort(true[:, :, 2]), np.sort(t["true_ends"][:, :, 2]))
    reco = np.array([[t["endpoint%d_%s" % (e, c)] for c in "xyz"] for e in (1, 2)], float).transpose(2, 0, 1)
    plane = np.array([[[e2["endpoint%d%s_%s" % (e, p, w)] for w in ("time", "strip")] for p in "UVW"] for e in (1, 2)], float).transpose(3, 0, 1, 2)  # (n, end, plane, time/strip)
    tp = np.stack([np.repeat(true[:, :, 2:], 3, 2), true[:, :, :2] @ A.T], 3)       # truth projected on the planes
    allp = np.stack([np.repeat(P[:, :, 2:], 3, 2), P[:, :, :2] @ A.T], 3)            # every point projected (n, 4, plane, 2)
    r = dict(t=t, P=P, idx=i, true=true, reco=reco, plane=plane, tp=tp, allp=allp, ok=t["true_inside"], dz=true[:, 1, 2] - true[:, 0, 2], L=np.linalg.norm(true[:, 1] - true[:, 0], axis=1))
    direct, cross = (np.linalg.norm(reco[:, s] - true, axis=2) for s in ([0, 1], [1, 0]))
    r["direct"], r["cross"] = direct, cross; r["swapped"] = cross.mean(1) < direct.mean(1)
    r["err"] = np.where(r["swapped"][:, None], cross, direct); r["max"] = r["err"].max(1)       # numbering ignored
    # every way to build the 3D ends from the 2D ends: 3 pairs of planes x 2 pairings
    alt = []
    for (a, b), sw in itertools.product(PAIRS, (0, 1)):
        e = []
        for q in (0, 1):
            g = 1 - q if sw else q; S = np.stack([plane[:, q, a, 1], plane[:, g, b, 1]]); xy = np.linalg.inv(A[[a, b]]) @ S
            e.append(np.column_stack([xy.T, 0.5 * (plane[:, q, a, 0] + plane[:, g, b, 0])]))
        e = np.stack(e, 1); alt.append(np.minimum(*(np.linalg.norm(e[:, s] - true, axis=2).max(1) for s in ([0, 1], [1, 0]))))
    r["alt"] = np.array(alt); code = np.array([list(PAIRS).index(p) for p in PAIRS]); r["pair"] = e2["pairCode"].astype(int); r["sw2"] = e2["endsSwapped"].astype(int)
    return r


if __name__ == "__main__":
    q = lambda x: "%6.2f (%5.2f - %5.2f)" % tuple(np.percentile(x, [50, 16, 84]))
    for v, k in itertools.product(("clean", "full"), ("2prong", "3prong")):
        r = load(v, k); m = r["ok"]; n = m.sum(); print("\n==", v, k, "contained tracks", n, "of", len(m), "| skipped", int((~r["t"]["ok"][m]).sum()))
        print("pairs in the tree", np.unique(r["pair"], return_counts=True))
        d = np.minimum(np.linalg.norm(r["plane"] - r["tp"], axis=3).max(1), np.linalg.norm(r["plane"][:, ::-1] - r["tp"], axis=3).max(1))[m]    # worse end, per plane
        print("2D: worse end < 5 mm  U V W", (d < 5).mean(0).round(3), " all three", (d < 5).all(1).mean().round(3), " at least two", ((d < 5).sum(1) >= 2).mean().round(3), "median", np.median(d, 0).round(2))
        for c in (3, 5, 10): print("3D: both ends within %2d mm: %.1f%%" % (c, 100 * (r["max"][m] < c).mean()), end="   ")
        print("\nerror end 1", q(r["err"][m, 0]), " end 2", q(r["err"][m, 1]), " worse", q(r["max"][m]))
        w = r["reco"] if False else np.where(r["swapped"][:, None, None], r["reco"][:, ::-1], r["reco"]); dif = (w - r["true"])[m]
        print("reco - true median x y z  end1", np.median(dif[:, 0], 0).round(2), "end2", np.median(dif[:, 1], 0).round(2), " 68% half width", ((np.percentile(dif, 84, 0) - np.percentile(dif, 16, 0)) / 2).round(2).tolist())
        s = r["swapped"][m]; dz = r["dz"][m]; print("numbers 1 and 2 swapped: %.2f%%" % (100 * s.mean()), {("%g-%g" % (a, b)): "%d/%d" % (s[(dz >= a) & (dz < b)].sum(), ((dz >= a) & (dz < b)).sum()) for a, b in ((0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, 99))})
        bad = m & (r["max"] >= 5); best = r["alt"].min(0); sel = r["alt"][r["pair"] * 2 + r["sw2"], np.arange(len(m))]; other = r["alt"][r["pair"] * 2 + 1 - r["sw2"], np.arange(len(m))]
        print("bad (>=5 mm)", bad.sum(), "| other pairing right", (bad & (other < 5)).sum(), "| other planes right", (bad & (other >= 5) & (best < 5)).sum(), "| no combination right", (bad & (best >= 5)).sum(), "| check chosen==alt", np.abs(sel - np.minimum(r["direct"].max(1), r["cross"].max(1)))[m].max().round(3))
        for name, x, edges in (("true length", r["L"], (0, 20, 30, 35, 40, 50, 60, 70, 90)), ("true dZ", r["dz"], (0, 3, 7, 15, 30, 45, 90)), ):
            print(name, " ".join("%d-%d: %.0f%% (%d)" % (a, b, 100 * (r["max"][m & (x >= a) & (x < b)] < 5).mean(), (m & (x >= a) & (x < b)).sum()) for a, b in zip(edges, edges[1:]) if (m & (x >= a) & (x < b)).sum() > 9))
        first = r["idx"][m, 0]; print("endpoint 1 true particle index (0 alpha, 1 ion/alpha, 2 alpha, 3 vertex)", np.bincount(first, minlength=4))
