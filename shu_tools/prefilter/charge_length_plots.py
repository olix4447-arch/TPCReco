#!/usr/bin/env python3
"""Three 2D plots, before and after the two cuts, for the data and the MC; linear and log colour scale.
  1  Cluster total charge vs endpointDist3D (total length)
  2  max charge vs Cluster total charge
  3  max charge vs endpointDist3D
Two versions of the total length: 3D (endpointDist3D) and 2D sum (endpointDist2D_U + _V + _W; avgEndpointDist of the cut is the mean of the two planes used in 3D).
max charge = the highest pixel of the clean cluster in U, V or W (max of maxPixelChargeU, V, W).
Usage: charge_length_plots.py DATA.root MC_DIR OUTDIR [--cuts CHARGE DIST]
DATA.root: tree prefilter of ALL events (third plane), MC_DIR: output of mc/e826/run_mc.sh and analyse_mc.sh."""
import argparse, os
import numpy as np, uproot
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize

INK, MUTED = "#191919", "#666666"
CMAP = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
                     "grid.color": "#e4e4e4", "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 11})
P = argparse.ArgumentParser(); P.add_argument("data"); P.add_argument("mc"); P.add_argument("out"); P.add_argument("--cuts", type=float, nargs=2, default=(180e3, 12.0))
A = P.parse_args(); QCUT, DCUT = A.cuts


def read(path):
    t = uproot.open(path)["prefilter"].arrays(["skipped", "clusterTotalCharge", "avgEndpointDist", "endpointDist3D"] + [n + p for n in ("maxPixelCharge", "endpointDist2D_") for p in "UVW"], library="np")
    ok = t["skipped"] == 0; v = {"L3": t["endpointDist3D"][ok], "L2": sum(t["endpointDist2D_" + p] for p in "UVW")[ok], "Q": t["clusterTotalCharge"][ok] / 1e5, "M": np.max([t["maxPixelCharge" + p] for p in "UVW"], axis=0)[ok]}
    return v, (t["clusterTotalCharge"][ok] > QCUT) & (t["avgEndpointDist"][ok] > DCUT)


AX = {"L3": "total length = endpointDist3D [mm]", "L2": "total length 2D = sum of U, V, W [mm]", "Q": "Cluster total charge [10$^5$ ADC]", "M": "max charge (highest pixel in U, V, W) [ADC]"}
PLOTS = {l: ((l, "Q"), ("Q", "M"), (l, "M")) for l in ("L3", "L2")}; FOLDER = {"L3": "length_3D", "L2": "length_2D_sum"}
SAMPLES = [("data", "Data 8.26 MeV", A.data)] + [("mc_%s_%s" % (v, k), "MC %s, %s" % (v, n), "%s/%s/%s/all_events/prefilter.root" % (A.mc, v, k))
           for v in ("full", "clean") for k, n in (("all", "all samples"), ("2prong", "2-prong"), ("O16", "$^{16}$O 2-prong"), ("O17", "$^{17}$O 2-prong"), ("O18", "$^{18}$O 2-prong"),
                                                                     ("3prong", "3-prong"), ("dots", "dots")) if os.path.exists("%s/%s/%s/all_events/prefilter.root" % (A.mc, v, k))]
D = {key: read(path) for key, _, path in SAMPLES}
LIM = {"data": {"L3": (0, 200), "L2": (0, 500), "Q": (0, 30), "M": (0, 6000)}, "mc": {"L3": (0, 90), "L2": (0, 250), "Q": (0, 15), "M": (0, 6000)}}

for length in ("L3", "L2"):
    out_dir = os.path.join(A.out, FOLDER[length]); os.makedirs(out_dir, exist_ok=True)
    for scale in ("lin", "log"):
        with PdfPages(os.path.join(out_dir, "charge_length_%s.pdf" % scale)) as pdf:
            for key, name, _ in SAMPLES:
                v, cut = D[key]; lim = LIM["data" if key == "data" else "mc"]; n = 150 if key == "data" else 75
                fig, axes = plt.subplots(2, 3, figsize=(15.5, 9))
                for r, (sel, title) in enumerate(((np.ones(len(cut), bool), "before the cuts"), (cut, "after the cuts"))):
                    for a, (x, y) in zip(axes[r], PLOTS[length]):
                        a.set_xlabel(AX[x]); a.set_ylabel(AX[y]); a.set_xlim(lim[x]); a.set_ylim(lim[y])
                        h, ex, ey = np.histogram2d(v[x][sel], v[y][sel], n, (lim[x], lim[y])); lost = int(sel.sum() - h.sum())
                        a.set_title("%s: %s events" % (title, format(int(sel.sum()), ",").replace(",", " ")), loc="left")
                        if lost: a.text(0.985, 0.975, "%d outside the axes" % lost, transform=a.transAxes, ha="right", va="top", fontsize=8, color=MUTED)
                        if not sel.any(): a.text(0.5, 0.5, "no event passes the cuts", transform=a.transAxes, ha="center", color=MUTED); continue
                        norm = LogNorm(0.8, max(h.max(), 2)) if scale == "log" else Normalize(0, h.max())
                        fig.colorbar(a.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP, norm=norm, rasterized=True), ax=a, label="events")
                        for q, line in ((x, a.axvline), (y, a.axhline)):
                            if q == "Q": line(QCUT / 1e5, color="#c2302e", lw=1.1)
                fig.suptitle("%s   |   cuts: Cluster total charge > %g ADC (red line), avgEndpointDist > %g mm" % (name, QCUT, DCUT), x=0.01, ha="left", fontsize=12)
                fig.tight_layout(rect=(0, 0, 1, 0.98)); pdf.savefig(fig, dpi=200); d = os.path.join(out_dir, "png", scale); os.makedirs(d, exist_ok=True); fig.savefig(os.path.join(d, key + ".png"), dpi=110); plt.close(fig)
for key, name, _ in SAMPLES:
    v, c = D[key]; print("%-16s before %6d after %6d | max charge median before %.0f after %s, highest %.0f" % (key, len(c), c.sum(), np.median(v["M"]), "%.0f" % np.median(v["M"][c]) if c.any() else "-", v["M"].max()))
