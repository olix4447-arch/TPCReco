#!/usr/bin/env python3
"""Distributions of the shuAnalysis results: REAL DATA of a set against the MC of 16O and 12C reconstructed with the same program.   Usage: wykresy_shu.py SET"""
import json, os, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(H); N = sys.argv[1]; D = np.load(S + "/tabele/%s.npz" % N, allow_pickle=True); O, C = (np.load(S + "/tabele/MC_%s_%s.npz" % (k, N), allow_pickle=True) for k in ("O16", "3prong")); g, go, gc = D["good"], O["good"], C["good"]
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True, "axes.titlelocation": "left", "legend.frameon": False}); GR, BL, VI, RE = "#157a37", "#2378d9", "#8e3fae", "#c4161c"
MAP = matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#b4ecac", "#157a37", "#04240f"]); n = int(g.sum()); P = PdfPages(S + "/rozklady_shu_%s.pdf" % N); fold = lambda t: t["drift"]


def h(a, f, b, x, title, mc=True, unit="mm", loc="upper right", top=1.3):
    y = np.histogram(f(D)[g], b)[0]; a.stairs(y, b, fill=True, color="#9be08f"); a.errorbar((b[1:] + b[:-1]) / 2, y, np.sqrt(y), fmt=".", color=GR, ms=4, lw=1, label="real data: %d" % n)
    if mc:
        for t, m, c, l in ((O, go, BL, "MC ¹⁶O, scaled"), (C, gc, VI, "MC ¹²C, scaled")): z = np.histogram(f(t)[m], b)[0]; a.stairs(z * n / m.sum(), b, color=c, lw=2, label=l)
    a.set(xlabel=x, ylabel="events / %g %s" % (b[1] - b[0], unit), title=title); a.set_xlim(b[0], b[-1]); a.set_ylim(0, a.get_ylim()[1] * top); a.legend(loc=loc, fontsize=9.5)


def page(name): f.tight_layout(h_pad=2, w_pad=2, rect=(0, 0, 1, .95)); f.suptitle("shuAnalysis, 8.26 MeV, %s cut: %s" % (N, name), x=.01, ha="left", fontsize=14, weight="bold"); P.savefig(f); plt.close(f)


f, ax = plt.subplots(2, 3, figsize=(15, 9))
h(ax[0, 0], lambda t: t["L"], np.arange(20, 56, 1.), "alpha + second arm [mm]", "Total length", loc="upper left"); h(ax[0, 1], lambda t: t["LA"], np.arange(5, 46, 1.), "length of the longer arm (alpha) [mm]", "Alpha arm"); h(ax[0, 2], lambda t: t["LC"], np.arange(0, 31, 1.), "length of the shorter arm [mm]", "Second arm (¹²C recoil or ⁸Be)")
a = ax[1, 0]; q = a.hist2d(D["LA"][g], D["LC"][g], [np.arange(5, 46, 1), np.arange(0, 31, 1)], cmap=MAP, cmin=1); f.colorbar(q[3], ax=a, label="events")
for t, c, l in ((O, BL, "true ¹⁶O"), (C, VI, "true ¹²C, longest α")): a.plot(np.median(t["tLA"]), np.median(t["tLC"]), "*", ms=17, color=c, mec="white", label=l)
a.set(xlabel="alpha arm [mm]", ylabel="second arm [mm]", title="Real data: both arms"); a.legend(loc="upper right", fontsize=9.5)
h(ax[1, 1], lambda t: t["LC"] / t["L"], np.arange(0, .525, .025), "second arm / total length", "Position of the vertex on the track", unit="", loc="upper left"); a = ax[1, 2]; q = a.hist2d(D["Lpre"], D["LAC"], [np.arange(20, 51, 1)] * 2, cmap=MAP, cmin=1); f.colorbar(q[3], ax=a, label="events"); a.plot([20, 50], [20, 50], color=RE, lw=1.5, ls="--"); a.set(xlabel="pre-filter length [mm]", ylabel="shu: alpha end to second end [mm]", title="Real data, all: shu against pre-filter"); page("lengths")
f, ax = plt.subplots(2, 3, figsize=(15, 9))
h(ax[0, 0], lambda t: t["cosX"], np.arange(-1, 1.01, .1), "cos θ of the alpha to the detector x axis (beam line)", "Alpha direction to the beam line", unit="", loc="upper left", top=1.45); h(ax[0, 1], lambda t: t["phi"], np.arange(-180, 181, 20.), "φ of the alpha around the beam line [deg]", "Alpha azimuth (0°: +y, 90°: +z, drift axis)", unit="deg", loc="upper left", top=1.45); h(ax[0, 2], lambda t: t["drift"], np.arange(0, 91, 5.), "angle to the drift axis [deg]", "Angle to the drift", unit="deg", loc="upper left")
a = ax[1, 0]; b = np.arange(90, 181, 3.); y = np.histogram(D["arms"], b)[0]; a.stairs(y, b, fill=True, color="#9be08f", label="real data, all: %d" % len(g)); [a.stairs(np.histogram(t["arms"], b)[0] * len(g) / len(t["arms"]), b, color=c, lw=2, label=l) for t, c, l in ((O, BL, "MC ¹⁶O, scaled"), (C, VI, "MC ¹²C, scaled"))]; a.axvline(150, color=RE, lw=1.5, ls="--"); a.set(xlabel="angle between the arms [deg]", ylabel="events / 3 deg", title="Quality: straight track = 180°, cut at 150°"); a.legend(loc="upper left", fontsize=9.5)
h(ax[1, 1], lambda t: t["V"][:, 1], np.arange(-20, 21, 1.), "vertex y [mm]", "Vertex across the beam", loc="upper left"); h(ax[1, 2], lambda t: t["V"][:, 2], np.arange(-46, 47, 2.), "vertex z, drift [mm]", "Vertex along the drift", loc="upper right"); page("angles and vertex")
f, ax = plt.subplots(2, 3, figsize=(15, 9))
h(ax[0, 0], lambda t: t["V"][:, 0], np.arange(-170, 171, 10.), "vertex x, along the beam [mm]", "Vertex along the beam", loc="lower center"); h(ax[0, 1], lambda t: t["cluster_total_charge"] / 1e5, np.arange(1, 11, .25), "cluster charge [10⁵ ADC]", "Charge", unit="", loc="upper left"); h(ax[0, 2], lambda t: t["qC"] / (t["qA"] + t["qC"]), np.arange(0, 1.01, .04), "charge of the second arm / all", "Charge sharing", unit="")
b = np.arange(0, 25, 1.)
for a, k, x, tt in ((ax[1, 0], "dV", "distance to the true vertex [mm]", "MC: error of the vertex"),): [a.stairs(np.histogram(t[k][m], b)[0] / m.sum() * 100, b, color=c, lw=2, label="%s: median %.1f mm" % (l, np.median(t[k][m]))) for t, m, c, l in ((O, go, BL, "¹⁶O"), (C, gc, VI, "¹²C"))]; a.set(xlabel=x, ylabel="% of MC events / 1 mm", title=tt); a.legend()
a = ax[1, 1]; b = np.arange(-20, 21, 1.); [a.stairs(np.histogram((t["LA"] - t["tLA"])[m], b)[0] / m.sum() * 100, b, color=c, lw=2, label="%s: median %+.1f mm" % (l, np.median((t["LA"] - t["tLA"])[m]))) for t, m, c, l in ((O, go, BL, "¹⁶O"), (C, gc, VI, "¹²C, longest α"))]; a.set(xlabel="measured − true alpha length [mm]", ylabel="% of MC events / 1 mm", title="MC: error of the alpha arm"); a.set_ylim(0, a.get_ylim()[1] * 1.25); a.legend(loc="upper left")
a = ax[1, 2]; b = np.arange(0, 181, 6.); [a.stairs(np.histogram(t["dang"][m], b)[0] / m.sum() * 100, b, color=c, lw=2, label="%s: reversed %.0f%%" % (l, 100 * (t["dang"][m] > 90).mean())) for t, m, c, l in ((O, go, BL, "¹⁶O"), (C, gc, VI, "¹²C"))]; a.set(xlabel="measured to true alpha direction [deg]", ylabel="% of MC events / 6 deg", title="MC: direction (180°: arms swapped)", yscale="log"); a.legend(); page("vertex x, charge and MC check"); P.close()
st = lambda x: [round(float(v), 2) for v in np.percentile(x, (16, 50, 84))]; J = {"real data": dict(events=len(g), good=n, L=st(D["L"][g]), LA=st(D["LA"][g]), LC=st(D["LC"][g]), ratio=st((D["LC"] / D["L"])[g]))}
for k, t, m in (("MC O16", O, go), ("MC 12C", C, gc)): J[k] = dict(events=len(m), good=int(m.sum()), L=st(t["L"][m]), LA=st(t["LA"][m]), LC=st(t["LC"][m]), ratio=st((t["LC"] / t["L"])[m]), true_LA=st(t["tLA"]), true_LC=st(t["tLC"]), true_ratio=st(t["tLC"] / (t["tLC"] + t["tLA"])), vertex_error=st(t["dV"][m]), LA_error=st((t["LA"] - t["tLA"])[m]), reversed=float((t["dang"][m] > 90).mean()))
json.dump(J, open(S + "/tabele/liczby_%s.json" % N, "w"), indent=1); [print(k, v) for k, v in J.items()]
