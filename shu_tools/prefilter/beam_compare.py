#!/usr/bin/env python3
"""Final data (in_beam) and every MC reaction next to each other, after the same cuts. No mix of reactions, no background model, no fit: every distribution is divided by its own number of events.
Also in two length windows, 50-70 mm (17O, 18O) and 28-46 mm (16O, 12C).
Usage: beam_compare.py DATA_prefilter.root MC_DIR OUTDIR [--zcut=LO,HI]"""
import os, sys
sys.argv = sys.argv[:4] + (sys.argv[4:] or ["--zcut"]); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from beam_split import *
E = "exp(dx / 1 mm)"
VAR.update(s1=("Σ dQ·dx [10⁵ ADC·mm]", np.arange(0, 40.01, 0.5)), se=("log₁₀ ( Σ dQ·%s / 10⁵ ADC )" % E, np.arange(0.5, 4.001, 0.05)), n1=("Σ dQ·dx / Σ dQ [mm]", np.arange(0.4, 3.01, 0.03)), ne=("log₁₀ ( Σ dQ·%s / Σ dQ )" % E, np.arange(0.2, 3.001, 0.04)), dqdx=("dQ/dx = Cluster total charge / length [10³ ADC/mm]", np.arange(0, 40.1, 0.5)))
WIN = {"50_70": ((50, 70), ("O17", "O18"), np.arange(50, 70.1, 0.5)), "28_46": ((28, 46), ("O16", "3prong"), np.arange(28, 46.1, 0.75))}


def more(t, path):
    r = uproot.open(path)["prefilter"].arrays(["sumDxDQ", "sumExpDxDQ", "sumDxDQ_norm", "sumExpDxDQ_norm"], library="np")
    with np.errstate(all="ignore"): t["s1"], t["se"], t["n1"], t["ne"] = r["sumDxDQ"] / 1e5, np.log10(r["sumExpDxDQ"] / 1e5), r["sumDxDQ_norm"], np.log10(r["sumExpDxDQ_norm"])
    return t


def sample2(k): return more(sample(k), MCD + "full/%s/all_events/prefilter.root" % k)


if __name__ == "__main__":
    d = more(extra(data(DATA), DATA), DATA)
    with ProcessPoolExecutor(4) as p: SS = dict(zip(K4, p.map(sample2, K4)))
    I = d["sets"]["in_beam"]; mm = {k: SS[k]["sets"]["in_beam"] for k in K4}; head = HEAD
    ALL = ("L3", "Q", "max", "L2", "avgEndpointDist", "dqdx", "s1", "se", "n1", "ne", "dz", "cosBeam"); st = lambda x: dict(median=float(np.median(x)), q16=float(np.percentile(x, 16)), q84=float(np.percentile(x, 84)))
    N = dict(band=[YMIN, YMAX], z=[ZMIN, ZMAX], events=dict(data=int(I.sum()), **{k: int(mm[k].sum()) for k in K4}), all={v: dict(data=st(d[v][I]), **{k: st(SS[k][v][mm[k]]) for k in K4}) for v in ALL}, windows={}, mc_kept={k: 100 * float(mm[k].mean()) for k in K4})
    pdf = {s: PdfPages("%s/data_and_MC_%s.pdf" % (DEST, s)) for s in ("lin", "log")}
    def keep(f, sc, name): q = "%s/png/%s" % (DEST, sc); os.makedirs(q, exist_ok=True); f.savefig(q + "/%s.png" % name, dpi=150); pdf[sc].savefig(f, dpi=150); plt.close(f)
    def shapes(q, v, log, D, S, b=None):
        lab, b0 = VAR[v]; b = b0 if b is None else b; h = np.histogram(D[v], b)[0]; w = len(D[v]); y = h / w; top = y.max(); c = 0.5 * (b[1:] + b[:-1])
        q.stairs(y, b, fill=True, color="#8a8a8a", alpha=0.35); g = h > 0; q.errorbar(c[g], y[g], np.sqrt(h[g]) / w, fmt="o", ms=2.4, lw=0.8, color="black", label="data, in_beam: %s" % num(w))
        for k, x in S.items(): y = np.histogram(x[v], b)[0] / len(x[v]); top = max(top, y.max()); q.stairs(y, b, color=COL[k], lw=1.6, label="MC %s: %s" % (LABEL[k], num(len(x[v]))))
        q.set_xlim(b[0], b[-1]); q.set_xlabel(lab); q.set_ylabel("fraction of events"); log and q.set_yscale("log"); q.set_ylim(top * 2e-4 if log else 0, top * (2.5 if log else 1.12))
    pick = lambda t, m: {v: t[v][m] for v in VAR}; D, S = pick(d, I), {k: pick(SS[k], mm[k]) for k in K4}; note = "  |  every distribution has the sum 1"
    for sc in ("lin", "log"):
        log = sc == "log"
        for name, vs, shape, size in (("01_length_charge_max", ("L3", "Q", "max"), (1, 3), (15.5, 5.6)), ("02_other_distributions", ("L2", "avgEndpointDist", "maxT", "dz", "cosBeam", "thirdPlaneResidual"), (2, 3), (15.5, 8.4)), ("03_dQdx", ("s1", "se", "dqdx", "n1", "ne"), (2, 3), (15.5, 8.4))):
            f, a = panel(*shape, size); [shapes(q, v, log, D, S) for q, v in zip(a, vs)]
            if len(vs) == 5: a[5].axis("off"); a[5].legend(*a[0].get_legend_handles_labels(), fontsize=11, loc="center")
            else: a[0].legend(fontsize=8.5)
            f.suptitle(head + note, x=0.01, ha="left"); keep(f, sc, name)
        O = pick(d, d["sets"]["out_beam"]); N["events"]["out_beam"] = len(O["L3"]); q5 = ("s1", "se", "dqdx", "n1", "ne"); f, a = panel(2, 3, (15.5, 8.4))      # data only, number of events
        [oned(q, [("in_beam: %s events" % num(len(D["L3"])), D[v], SETS["in_beam"][1]), ("out_beam: %s events" % num(len(O["L3"])), O[v], SETS["out_beam"][1])], v, log) for q, v in zip(a, q5)]; a[5].axis("off"); a[5].legend(*a[0].get_legend_handles_labels(), fontsize=11, loc="center"); f.suptitle(head + "  |  data, number of events", x=0.01, ha="left"); keep(f, sc, "06_dQdx_data_in_out")
        f, a = panel(2, 3, (15.5, 9))
        for r, (lab, x) in enumerate((("in_beam", D), ("out_beam", O))):
            for q, v in zip(a[3 * r:], q5[:3]): image(f, q, x["L3"], x[v], 130, ((0, 200), (VAR[v][1][0], VAR[v][1][-1])), log=log); q.set_xlabel(VAR["L3"][0]); q.set_ylabel(VAR[v][0]); q.set_title("data, %s: %s events" % (lab, num(len(x["L3"]))), loc="left")
        f.suptitle(head, x=0.01, ha="left"); keep(f, sc, "07_dQdx_maps_data")
        for w, ((lo, hi), ks, bl) in WIN.items():
            cut = lambda x: {v: x[v][(x["L3"] >= lo) & (x["L3"] < hi)] for v in x}; Dw, Sw = cut(D), {k: cut(S[k]) for k in ks}; N["windows"][w] = {v: dict(data=st(Dw[v]), **{k: st(Sw[k][v]) for k in ks}) for v in ALL}; N["windows"][w]["events"] = dict(data=len(Dw["L3"]), **{k: len(Sw[k]["L3"]) for k in ks})
            if w == "28_46": o = cut(pick(d, d["sets"]["out_beam"])); N["tail_above_1.2"] = {k: 100 * float((x["ne"] > 1.2).mean()) for k, x in [("data", Dw), ("out_beam", o)] + list(Sw.items())}
            f, a = panel(3, 3, (15.5, 11)); [shapes(q, v, log, Dw, Sw, bl if v == "L3" else None) for q, v in zip(a, ("L3", "Q", "max", "dqdx", "s1", "se", "dz", "n1", "ne"))]; a[0].legend(fontsize=8.5); f.suptitle(head + "  |  only %d mm ≤ length < %d mm, every distribution has the sum 1" % (lo, hi), x=0.01, ha="left"); keep(f, sc, "04_window_%s" % w)
        for i, (v, lv) in enumerate((("Q", (0, 16)), ("max", (0, 6000)), ("se", (0.5, 4)), ("s1", (0, 30)))):
            f, a = panel(2, 3, (15.5, 9))
            for q, x, lab in [(a[0], D, "data, in_beam")] + [(q, S[k], "MC " + LABEL[k]) for q, k in zip(a[1:], K4)]: image(f, q, x["L3"], x[v], 120, ((10, 90), lv), log=log); q.set_xlabel(VAR["L3"][0]); q.set_ylabel(VAR[v][0]); q.set_title(lab, loc="left")
            q = a[5]; q.set_title("data and MC contours (50% and 90% of the events)", loc="left"); image(f, q, D["L3"], D[v], 120, ((10, 90), lv), cmap="Greys", log=log); q.set_xlabel(VAR["L3"][0]); q.set_ylabel(VAR[v][0])
            for k in K4:
                h, ex, ey = np.histogram2d(S[k]["L3"], S[k][v], (60, 60), ((10, 90), lv)); h = np.pad(h, 1); h = sum(np.roll(h, (r, s), (0, 1)) for r in (-1, 0, 1) for s in (-1, 0, 1))[1:-1, 1:-1] / 9; o = np.sort(h.ravel())[::-1]; q.contour(0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1]), h.T, [o[np.searchsorted(np.cumsum(o), fr * o.sum())] for fr in (0.9, 0.5)], colors=COL[k], linewidths=(1.1, 1.9)); q.plot([], [], color=COL[k], lw=2, label=LABEL[k])
            q.legend(fontsize=8); f.suptitle(head, x=0.01, ha="left"); keep(f, sc, "05_map_length_%s" % {"Q": "charge", "max": "max_charge", "se": "dQexpdx", "s1": "dQdx"}[v])
    [p.close() for p in pdf.values()]
    with uproot.recreate(DEST + "/histograms.root") as o:
        for v, (_, b) in VAR.items(): o["%s_data" % v] = np.histogram(D[v], b); [o.__setitem__("%s_MC_%s" % (v, k), np.histogram(S[k][v], b)) for k in K4]
    json.dump(N, open(DEST + "/numbers.json", "w"), indent=1); print(N["events"], N["tail_above_1.2"])
    for w, r in N["windows"].items(): print(w, r["events"]); [print("  ", v, {k: "%.2f [%.2f, %.2f]" % tuple(q.values()) for k, q in r[v].items()}) for v in ALL]
