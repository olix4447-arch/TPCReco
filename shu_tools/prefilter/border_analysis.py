#!/usr/bin/env python3
"""Third cut of the 8.26 MeV analysis: endpoints 1 and 2 at least MARGIN (default 3) mm inside the active area (XY), after charge > 180 000 ADC and avgEndpointDist > 12 mm,
and the loss of real reactions estimated with the MC.
Usage: border_analysis.py DATA_prefilter.root MC_DIR OUTDIR [MARGIN]     writes figures, numbers.json, prefilter.root (tree of the events that pass) and events.txt"""
import json, os, sys
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "../report")]
MARGIN = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
from slides_826 import *
from border_cut import inside, border_distance, outline, edge_distance
MIX = {"O16": 8.3, "O17": 36.3, "O18": 47.1, "3prong": 8.3}      # reactions [%], composition_four.py with "16O least"


def sample(k):
    t = add(M.mc("full", k)); t["b"], t["pass"] = border_distance(t), inside(t, MARGIN); return t


def outlines(a):
    p = outline(0.0); a.plot(*np.vstack([p, p[:1]]).T, color=INK, lw=1.3); x, y = np.meshgrid(np.linspace(-170, 170, 681), np.linspace(-103, 103, 413))
    a.contour(x, y, edge_distance(x.ravel(), y.ravel()).reshape(x.shape), [MARGIN], colors=CUT, linewidths=1.3)
    a.set_aspect("equal"); a.set_xlabel("X_DET [mm]".replace("_DET", "$_{DET}$")); a.set_ylabel("Y$_{DET}$ [mm]")


if __name__ == "__main__":
    d = data(DATA); d["b"], d["pass"] = border_distance(d), inside(d, MARGIN); c = d["cut2"]; keep = c & d["pass"]
    with ProcessPoolExecutor(4) as p: S = dict(zip(K4, p.map(sample, K4)))
    N = dict(margin=MARGIN, after_two=int(c.sum()), after_border=int(keep.sum()), late=int((keep & (np.maximum(d["endpoint1_z"], d["endpoint2_z"]) >= 40)).sum()), mc={}, margins={}, length={})
    for k, t in S.items():
        q, i, p = t["cut2"], t["true_inside"], t["pass"]; N["mc"][k] = dict(generated=len(q), after_two=int(q.sum()), after_border=int((q & p).sum()), left_removed=int((q & ~i & ~p).sum()), left_kept=int((q & ~i & p).sum()), complete=int((q & i).sum()), complete_lost=int((q & i & ~p).sum()))
    w = {k: MIX[k] * N["mc"][k]["after_two"] / N["mc"][k]["generated"] for k in K4}; W = sum(w.values()); mean = lambda f: sum(w[k] * f(N["mc"][k]) for k in K4) / W
    N["mix_kept"] = 100 * mean(lambda r: r["after_border"] / r["after_two"]); N["mix_left"] = 100 * mean(lambda r: r["left_removed"] / r["after_two"]); N["mix_complete_lost"] = 100 * mean(lambda r: r["complete_lost"] / r["after_two"])
    N["max_reactions_lost"] = keep.sum() * (100 / N["mix_kept"] - 1); N["max_complete_lost"] = keep.sum() * N["mix_complete_lost"] / N["mix_kept"]
    for m in (0, 2, 3, 4, 5, 6, 8, 10, 15): N["margins"][m] = [100 * float((t["b"][t["cut2"]] > m).mean()) for t in (d, *S.values())]
    edges = [12, 20, 30, 45, 50, 53, 56, 59, 62, 70, 85, 100, 150]
    for lo, hi in zip(edges, edges[1:]): N["length"]["%g-%g" % (lo, hi)] = [(int(m.sum()), 100 * float((m & ~t["pass"]).sum() / max(m.sum(), 1))) for t in (d, *S.values()) for m in [t["cut2"] & (t["L3"] >= lo) & (t["L3"] < hi)]]
    # check with the data only: the dip between the peaks (56 mm) against the two maxima; a smooth background cancels to first order
    h = lambda m, a, b: ((d["L3"][m] >= a) & (d["L3"][m] < b)).sum()
    def contrast(m): return h(m, 53, 55) + h(m, 58, 60) - 2.0 * h(m, 55.5, 57.5)
    ca, ck = contrast(c), contrast(keep); boot = []; L = d["L3"][c]; P_ = d["pass"][c]; B = lambda x: np.array([((x >= a) & (x < b)).sum() for a, b in ((53, 55), (58, 60), (55.5, 57.5))], float); na, nk = B(L), B(L[P_]); g = np.random.default_rng(1); v = np.array([1, 1, -2.0])
    for _ in range(4000): x = g.poisson(nk); y = g.poisson(na - nk); boot.append((x @ v) / ((x + y) @ v))
    N["peaks_data"] = dict(before=float(ca), after=float(ck), kept=100 * float(ck / ca), error=100 * float(np.std(boot)))
    pk = lambda t: [100 * float(t["pass"][t["cut2"] & (t["L3"] >= a) & (t["L3"] < b)].mean()) for a, b in ((53, 55), (58, 60))]; N["peaks_mc"] = {k: pk(S[k]) for k in ("O17", "O18")}
    json.dump(N, open(DEST + "/numbers.json", "w"), indent=1); print(json.dumps(N, indent=None))
    # ---- figures
    f, a = fig(700, 225, 2)
    for x, m, t in ((a[0], c, "before the border cut"), (a[1], keep, "after the %g mm border cut" % MARGIN)):
        X = np.concatenate([d["endpoint%d_x" % e][m] for e in (1, 2)]); Y = np.concatenate([d["endpoint%d_y" % e][m] for e in (1, 2)]); image(f, x, X, Y, (180, 110), ((-180, 180), (-110, 110))); outlines(x); x.set_title("%s: %s events" % (t[0].upper() + t[1:], num(m.sum())), loc="left")
    save(f, "b1_endpoints_XY")
    f, a = fig(700, 270, 2); bins = np.linspace(0, 150, 151); x = a[0]
    for m, col, s in ((keep, BLUE, "kept"), (c & ~d["pass"], CUT, "removed")): hh, e = np.histogram(d["L3"][m], bins); x.stairs(hh, e, fill=True, color=col, alpha=0.2); x.stairs(hh, e, color=col, lw=1.4, label="%s by the %g mm border cut: %s" % (s, MARGIN, num(m.sum())))
    x.set_xlim(0, 150); x.set_ylim(0, x.get_ylim()[1] * 1.15); x.legend(fontsize=9); x.set_xlabel("endpointDist3D [mm]"); x.set_ylabel("events / 1 mm"); x.set_title("Length of the kept and removed events", loc="left")
    image(f, a[1], d["L3"][keep], d["Q"][keep], 150, ((0, 150), (0, 30))); a[1].set_xlabel("endpointDist3D [mm]"); a[1].set_ylabel(QL); a[1].set_title("After all three cuts: %s events" % num(keep.sum()), loc="left"); save(f, "b2_length_charge")
    pc = lambda a_, b_: "%.1f%%" % (100 * a_ / b_); rows = [("Sample", "After two cuts", "After border cut", "Kept", "Left the detector", "Complete, but lost")]
    for k in K4: r = N["mc"][k]; rows.append((LABEL[k], num(r["after_two"]), num(r["after_border"]), pc(r["after_border"], r["after_two"]), pc(r["left_removed"], r["after_two"]), pc(r["complete_lost"], r["after_two"])))
    rows += [("MC mix*", "", "", "%.1f%%" % N["mix_kept"], "%.1f%%" % N["mix_left"], "%.1f%%" % N["mix_complete_lost"]), ("data", num(c.sum()), num(keep.sum()), pc(keep.sum(), c.sum()), "–", "–")]; table("b3_table", 690, 175, rows, (0.015, 0.19, 0.36, 0.54, 0.65, 0.825), bold=(5,))
    f, a = fig(400, 270); ms = sorted(N["margins"]); y = np.array([N["margins"][m] for m in ms])
    for j, k in enumerate(("data", *K4)): a.plot(ms, y[:, j], "--o" if k == "3prong" else "-o", ms=4, lw=1.5, color=COL[k], label=LABEL[k])
    a.axvline(MARGIN, color=CUT, lw=1.3); a.set_ylim(0, 103); a.set_xlabel("margin of the border cut [mm]"); a.set_ylabel("kept events [%]"); a.legend(fontsize=8.5, loc="center right", bbox_to_anchor=(1, 0.55)); a.set_title("Kept events against the margin (line: %g mm)" % MARGIN, loc="left"); save(f, "b4_margin")
    # ---- events that pass

    t = uproot.open(DATA)["prefilter"].arrays(library="np"); t = {k: v[keep] for k, v in t.items() if v.dtype != object}
    with uproot.recreate(DEST + "/prefilter.root") as o: o["prefilter"] = t
    np.savetxt(DEST + "/events.txt", np.column_stack([t["run"], t["chunk"], t["eventID"]]).astype(np.int64), fmt="%d", header="run chunk eventID   (all three cuts)")
