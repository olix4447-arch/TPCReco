#!/usr/bin/env python3
"""16O / 12C stage: sum dQ exp(dx) against the total length, sum dQ dx against the total cluster charge, and sum dQ dx / (length x charge), final events (in_beam).
Data and every MC reaction separately, after the same cuts; no mix of reactions. dx = distance [mm] of a pixel from the line endpoint 1 - endpoint 2 of its plane.
Usage: dqdx_maps.py DATA_prefilter.root MC_DIR OUTDIR"""
import os, sys
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]; sys.argv = sys.argv[:4]
from beam_compare import *
from scipy.stats import rankdata
R = "Σ dQ·dx / (length × Cluster total charge)  [%]"; VAR["r"] = (R, np.arange(0, 15.01, 0.2)); LEN, CH = "total length, endpointDist3D [mm]", "Cluster total charge [10⁵ ADC]"
W0, W1 = 28, 46      # length window of 16O and 12C [mm]
auc = lambda a, b: float((rankdata(np.concatenate([a, b]))[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b)))      # chance that a > b
COL["3prong"] = "#c2188f"      # 12C: magenta, the data maps are green


if __name__ == "__main__":
    d = more(extra(data(DATA), DATA), DATA)
    with ProcessPoolExecutor(4) as p: SS = dict(zip(K4, p.map(sample2, K4)))
    for t in [d, *SS.values()]:
        with np.errstate(all="ignore"): t["r"] = 1e2 * t["s1"] / (t["L3"] * t["Q"])
    cut = lambda t: {v: t[v][t["sets"]["in_beam"]] for v in ("L3", "Q", "s1", "se", "r")}; D, S = cut(d), {k: cut(SS[k]) for k in K4}; N = dict(events=dict(data=len(D["r"]), **{k: len(S[k]["r"]) for k in K4}), outside={})
    for t in [D, *S.values()]: assert all(np.isfinite(x).all() for x in t.values()); assert t["L3"].min() > 0
    head = HEAD + ", in_beam"; os.makedirs(DEST, exist_ok=True); pdf = {s: PdfPages("%s/dQdx_maps_%s.pdf" % (DEST, s)) for s in ("lin", "log")}
    def keep(f, sc, name): q = "%s/png/%s" % (DEST, sc); os.makedirs(q, exist_ok=True); f.savefig(q + "/%s.png" % name, dpi=150); pdf[sc].savefig(f, dpi=150); plt.close(f)
    MAP = (("01_dQexpdx_vs_length", "L3", "se", LEN, "log₁₀ ( Σ dQ·exp(dx / 1 mm) / 10⁵ ADC )", ((0, 100), (0.5, 4))), ("02_dQdx_vs_charge", "Q", "s1", CH, "Σ dQ·dx [10⁵ ADC·mm]", ((0, 20), (0, 30))))
    for sc in ("lin", "log"):
        log = sc == "log"
        for name, u, v, lu, lv, lim in MAP:
            f, a = panel(2, 3, (15.5, 9))
            for q, x, lab in [(a[0], D, "data")] + [(q, S[k], "MC " + LABEL[k]) for q, k in zip(a[1:], K4)]:
                out = image(f, q, x[u], x[v], 120, lim, log=log); N["outside"]["%s %s" % (name, lab)] = int(out); q.set_xlabel(lu); q.set_ylabel(lv); q.set_title("%s: %s events" % (lab, num(len(x[u]))) + (", %s outside the axes" % num(out) if out else ""), loc="left")
            q = a[5]; image(f, q, D[u], D[v], 120, lim, cmap=MAP_DATA, log=log); q.set_xlabel(lu); q.set_ylabel(lv); q.set_title("data and MC contours, 50% and 90% of the events", loc="left"); [mc_contours(q, S[k][u], S[k][v], lim, COL[k], "MC " + LABEL[k]) for k in K4]; q.legend(fontsize=8.5, frameon=True, facecolor="white", edgecolor="none", framealpha=.9); f.suptitle(head, x=0.01, ha="left"); keep(f, sc, name)
            f, a = panel(1, 2, (15.5, 7.4)); contour_page(f, a, D[u], D[v], {k: (S[k][u], S[k][v]) for k in K4}, lim, COL, LABEL, log); [(q.set_xlabel(lu), q.set_ylabel(lv)) for q in a]; f.suptitle(head + "  |  contours of 50, 90, 95 and 98%", x=0.01, ha="left"); keep(f, sc, name.replace("_", "_contours_", 1))
        f, a = panel(1, 2, (15.5, 6)); w = lambda t: (t["L3"] >= W0) & (t["L3"] < W1); b = VAR["r"][1]
        for q, sel, lab in ((a[0], lambda t: slice(None), "all lengths"), (a[1], w, "only %d mm ≤ length < %d mm" % (W0, W1))):
            top = 0; ks = K4 if q is a[0] else ("O16", "3prong")
            for k in ks: x = S[k]["r"][sel(S[k])]; y = np.histogram(x, b)[0] / len(x); top = max(top, y.max()); q.stairs(y, b, color=COL[k], lw=1.8, label="MC %s: %s events, median %.2f%%" % (LABEL[k], num(len(x)), np.median(x)))
            x = D["r"][sel(D)]; h = np.histogram(x, b)[0]; c = 0.5 * (b[1:] + b[:-1]); g = h > 0; q.errorbar(c[g], h[g] / len(x), np.sqrt(h[g]) / len(x), fmt="o", ms=3, lw=0.8, color="black", label="data: %s events, median %.2f%%" % (num(len(x)), np.median(x))); top = max(top, (h / len(x)).max())
            q.set_xlim(b[0], b[-1]); q.set_xlabel(R); q.set_ylabel("fraction of events"); log and q.set_yscale("log"); q.set_ylim(top * 3e-4 if log else 0, top * (2.5 if log else 1.12)); q.set_title(lab, loc="left"); q.legend(fontsize=9.5)
        f.suptitle(head + "  |  every distribution has the sum 1", x=0.01, ha="left"); keep(f, sc, "03_dQdx_over_length_charge")
    [p.close() for p in pdf.values()]
    q3 = lambda x: [round(float(v), 2) for v in np.percentile(x, [16, 50, 84])]; T = dict(data=D, **S); W = lambda t: (t["L3"] >= W0) & (t["L3"] < W1)
    N["r_percent_16_50_84"] = {k: q3(t["r"]) for k, t in T.items()}; N["r_window"] = {k: q3(t["r"][W(t)]) for k, t in T.items()}; N["events_window"] = {k: int(W(t).sum()) for k, t in T.items()}; N["r_outside_axis"] = {k: int((t["r"] >= 15).sum()) for k, t in T.items()}
    N["separation_12C_above_16O"] = {v: dict(all=auc(S["3prong"][v], S["O16"][v]), window=auc(S["3prong"][v][W(S["3prong"])], S["O16"][v][W(S["O16"])])) for v in ("r", "se", "s1", "L3", "Q")}
    with uproot.recreate(DEST + "/histograms.root") as o:
        for k, t in T.items(): o["dQdx_over_length_charge_%s" % k] = np.histogram(t["r"], b); [o.__setitem__("%s_%s" % (n[3:], k), np.histogram2d(t[u], t[v], 120, lim)) for n, u, v, _, _, lim in MAP]
    json.dump(N, open(DEST + "/numbers.json", "w"), indent=1); print(json.dumps(N, indent=0))
