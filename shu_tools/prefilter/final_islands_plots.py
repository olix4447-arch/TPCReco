#!/usr/bin/env python3
"""Figures of final_islands.py: loose and strict cut on the charge CH of final_islands.py, two islands with the numbers of events, MC with strip saturation. Usage: final_islands_plots.py CACHE.pkl STRIP.json OUTDIR   -> OUTDIR/final_islands.pdf, OUTDIR/png"""
import json, os, sys
import numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]; from final_islands import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap as LS, LogNorm
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 12, "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlesize": 12.5, "legend.framealpha": 1, "legend.fontsize": 10.5})
GREEN, BLUE, ORANGE = (LS.from_list("m", c) for c in (["#a6eb9a", "#4db35e", "#137a3a", "#00401a"], ["#b5d3f5", "#2a78d6", "#0b2f63"], ["#fbc9a8", "#eb6834", "#7a2500"]))
RED, VIO = "#c4161c", "#6a2fb5"; TAG = {1: "¹⁶O + ¹²C", 2: "uncertain", 3: "¹⁷O + ¹⁸O"}; NAME = {"O16": "¹⁶O", "3prong": "¹²C", "O17": "¹⁷O", "O18": "¹⁸O"}; P1 = "p=1"; X, Y = "total length [mm]", ("corrected cluster charge" if CH == "C" else "measured cluster charge") + " [10⁵ ADC]"
XB, YB = np.linspace(8, 100, 116), np.linspace(.5, 18, 101); num = lambda v: format(int(v), ","); A, B = ("O16", "3prong"), ("O17", "O18"); N = json.load(open(OUT + "/numbers.json")); os.makedirs(OUT + "/png", exist_ok=True)


def cuts(a, lw=2.3):
    for n, c, ls in (("loose", RED, "-"), ("strict", VIO, "--")):
        l, m, q, s, k = CUT[n]; a.plot([l, m, m, l, l], [q * l, q * m, s * m - k, s * l - k, q * l], color=c, ls=ls, lw=lw, label="%s cut" % n, zorder=5)
    l, m, q, s, k = CUT["loose"]; x = np.linspace(l, m, 1500)
    for v, ls, t in ((LOW, "-", "¹⁶O + ¹²C below:  y = −%g·x + %g" % (SL, LOW)), (UP, "--", "¹⁷O + ¹⁸O above:  y = −%g·x + %g" % (SL, UP))): y = v - SL * x; i = (y > q * x) & (y < s * x - k); a.plot(x[i], y[i], color="black", ls=ls, lw=lw * .85, label=t, zorder=5)
    a.set(xlim=(XB[0], XB[-1]), ylim=(YB[0], YB[-1]), xlabel=X, ylabel=Y)


def data(f, a, bar=True):
    h = np.histogram2d(D["L"], D[CH], (XB, YB))[0]; g = a.pcolormesh(XB, YB, np.where(h > 0, h, np.nan).T, cmap=GREEN, norm=LogNorm(1, h.max()), rasterized=True); bar and f.colorbar(g, ax=a, pad=.012, label="events / bin"); return int(len(D["L"]) - h.sum())


def simulation(a, form=P1, kinds=A + B):      # colour = the group with more events in the bin
    h = [sum((np.histogram2d(M[form][k]["L"], M[form][k][CH], (XB, YB))[0] for k in g if k in kinds), np.zeros((len(XB) - 1, len(YB) - 1))) for g in (A, B)]
    for i, c in ((0, BLUE), (1, ORANGE)): m = (h[i] > 0) & (h[i] >= h[1 - i]); m.any() and a.pcolormesh(XB, YB, np.where(m, h[i], np.nan).T, cmap=c, norm=LogNorm(1, max(x.max() for x in h)), rasterized=True)


def label(a, i, xy, to, lines, c, size=12.5): a.annotate("%s\n%s" % (TAG[i], "\n".join(lines)), xy, to, fontsize=size, ha="center", va="center", linespacing=1.35, zorder=8, bbox=dict(fc="white", ec=c, lw=1.6, boxstyle="round,pad=.4"), arrowprops=dict(arrowstyle="-", color=c, lw=1.4))
LAB = ((1, (21, 12.6), (36, 6.2), "#1d5fae"), (2, (42.5, 15.9), (46.3, 8.4), "#333333"), (3, (89.5, 7.6), (70.5, 10.8), "#c04a14"))
def table(a, rows, w, y=0., h=1., size=12):
    a.axis("off"); t = a.table(rows, colWidths=w, bbox=[0, y, 1, h], cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(size)
    for (r, c), x in t.get_celld().items(): x.set_edgecolor("#d5d5d5"); x.set_linewidth(.8); r == 0 and (x.set_facecolor("#3c4043"), x.get_text().set_color("white")); c == 0 and (x.get_text().set_ha("left"), setattr(x, "PAD", .04))


if __name__ == "__main__":
    pdf = PdfPages(OUT + "/final_islands.pdf"); keep = lambda f, n: (f.savefig("%s/png/%s.png" % (OUT, n), dpi=200), pdf.savefig(f, dpi=200), plt.close(f)); d = {c: N["data"][c]["used"] for c in CUT}; cnt = lambda i: ["%s cut: %s" % (c, num(d[c][i - 1])) for c in CUT]
    # 1 data
    f = plt.figure(figsize=(13.5, 11.2), layout="constrained"); g = f.add_gridspec(2, 1, height_ratios=[8.6, 1.7]); a = f.add_subplot(g[0]); out = data(f, a); cuts(a); [label(a, i, p, t, cnt(i), c) for i, t, p, c in LAB]; a.legend(loc="lower right", ncols=2); a.set_title("Data 8.26 MeV, in_beam: %s events   (%d outside the axes)" % (num(N["in_beam"]), out))
    table(f.add_subplot(g[1]), [["Events in the data", "¹⁶O + ¹²C", "uncertain", "¹⁷O + ¹⁸O", "inside the cut", "outside"]] + [["%s cut" % c, *map(num, d[c]), num(sum(d[c])), num(N["in_beam"] - sum(d[c]))] for c in CUT], [.2] + [.16] * 5, size=13.5); keep(f, "01_data")
    # slide version of the same plot
    f, a = plt.subplots(figsize=(7.4, 5.6), layout="constrained"); data(f, a); cuts(a, 1.9); [label(a, i, p, t, cnt(i), c, 11) for i, t, p, c in LAB]; h, l = a.get_legend_handles_labels(); f.legend(h, l, loc="outside lower center", ncols=2, fontsize=10.5, frameon=False); f.savefig(OUT + "/png/slide_data.png", dpi=220); plt.close(f)
    # 2 data and corrected MC
    f = plt.figure(figsize=(18, 11), layout="constrained"); g = f.add_gridspec(2, 2, height_ratios=[7.8, 2.4]); a = f.add_subplot(g[0, 0]); data(f, a, False); cuts(a); a.set_title("Data: %s events" % num(N["in_beam"])); a.legend(loc="lower right"); a = f.add_subplot(g[0, 1]); simulation(a); cuts(a); n_ = {k: len(M[P1][k]["L"]) for k in KINDS}
    a.set_title("MC with strip saturation: %s events, the same number simulated for every reaction" % num(sum(n_.values()))); a.get_legend() ; H = [plt.Line2D([], [], marker="s", ls="", ms=11, color=c, label=l) for c, l in (("#2a78d6", "MC ¹⁶O + ¹²C"), ("#eb6834", "MC ¹⁷O + ¹⁸O"))]; a.legend(handles=H, loc="lower right")
    rows = [["MC events in the region [%]", *["%s, %s cut" % (NAME[k], c) for k in KINDS for c in CUT]]] + [[TAG[i], *["%.2f" % N["MC"][c][P1][k][i - 1] for k in KINDS for c in CUT]] for i in (1, 2, 3)] + [["outside the cut", *["%.2f" % (100 - sum(N["MC"][c][P1][k])) for k in KINDS for c in CUT]]]; table(f.add_subplot(g[1, :]), rows, [.16] + [.105] * 8, size=13); keep(f, "02_data_and_corrected_MC")
    f, a = plt.subplots(figsize=(6.4, 5.3), layout="constrained"); simulation(a); cuts(a, 1.8); a.legend(handles=H, loc="upper left"); f.savefig(OUT + "/png/slide_MC.png", dpi=220); plt.close(f)
    # 3 every reaction
    f, a = plt.subplots(2, 2, figsize=(16, 12.4), layout="constrained")
    for q, k in zip(a.ravel(), KINDS): simulation(q, P1, (k,)); cuts(q); v = N["MC"]["loose"][P1][k]; q.set_title("MC with strip saturation, %s: %s events" % (NAME[k], num(n_[k]))); q.text(.02, .97, "loose cut\n¹⁶O + ¹²C  %.2f%%\nuncertain  %.2f%%\n¹⁷O + ¹⁸O  %.2f%%" % tuple(v), transform=q.transAxes, va="top", fontsize=12.5, linespacing=1.4, bbox=dict(fc="white", ec="#bbbbbb"))
    a[1, 1].legend(loc="lower right"); keep(f, "03_MC_reactions")
    # 4 why the MC is corrected: charge per mm against the angle, data, old and corrected MC
    f, a = plt.subplots(1, 2, figsize=(16, 6.4), layout="constrained"); E = np.array([0, .2, .4, .6, .75, .86, .92, .96, 1.0001]); num4 = {}
    for q, (ks, lo, hi, t) in zip(a, ((B, 50, 70, "Long tracks, 50–70 mm (¹⁷O, ¹⁸O)"), (A, 30, 46, "Short tracks, 30–46 mm (¹⁶O, ¹²C)"))):
        for n, S_, c, mk in (("data", [D], "#137a3a", "o"), ("MC without saturation", [OLD[k] for k in ks], "#8a8a8a", "s"), ("MC with strip saturation", [M[P1][k] for k in ks], RED, "D")):
            L, Q, u, C = (np.concatenate([s[v] for s in S_]) for v in ("L", "Q", "u", "C")); r = Q / L; m = (L > lo) & (L < hi) & (r > .085) & (r < .22) & ((Q + .2 * L < 16.7) if ks == A and n == "data" else True); x, y, e = [], [], []
            for p, z in zip(E, E[1:]): i = m & (u >= p) & (u < z); x.append(np.median(u[i])); y.append(np.median(r[i])); e.append(1.25 * np.std(r[i]) / np.sqrt(i.sum()))
            y = np.array(y); y0 = np.median(r[m & (u < .4)]); q.errorbar(x, y / y0, np.array(e) / y0, fmt=mk + "-", color=c, ms=7, lw=1.8, capsize=3, label=n); num4[t.split()[0] + " " + n] = float(y[-1] / y0)
        q.set(xlabel="|ΔZ| / total length   (1 = along the drift)", ylabel="measured charge per mm, relative to |ΔZ|/length < 0.4", ylim=(.6, 1.08), title=t); q.legend(loc="lower left", fontsize=12)
    keep(f, "04_check_of_the_MC"); pdf.close(); json.dump(num4, open(OUT + "/check.json", "w"), indent=1); print(num4)
