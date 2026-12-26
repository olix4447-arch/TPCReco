#!/usr/bin/env python3
"""The avgEndpointDist > 12 mm cut of the 8.26 MeV data and endpointDist3D between 0 and 150 mm.
Usage: cut_12mm_plots.py ALL_DIR SELECTED_DIR     (ALL_DIR/prefilter.root: all events; the figures go to png/{lin,log} of both folders)
12a_cut_12mm.png: rows = all events, events after the charge cut.   12b_endpointDist3D_0_{150,110}mm.png: the events of the folder (line at 12 mm in first_cuts/all_E826_110_third_plane).
Run it again after replot.sh / prefilter_only.sh, which clear the png folders."""
import os, sys
import numpy as np, uproot, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
CHARGE, DIST, RED, BLUE, INK, MUTED = 180e3, 12.0, "#ec4647", "#257de0", "#191919", "#666666"
MAP = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": "#e4e4e4", "grid.linewidth": 0.6,
                     "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 11, "legend.frameon": False})
L3, LA = "endpointDist3D [mm]", "avgEndpointDist [mm]"; full, sel = sys.argv[1:3]; num = lambda v: format(int(v), ",").replace(",", " ")
t = uproot.open(full + "/prefilter.root")["prefilter"].arrays(["clusterTotalCharge", "avgEndpointDist", "endpointDist3D"], library="np"); Q, d, D = (t[k] for k in ("clusterTotalCharge", "avgEndpointDist", "endpointDist3D"))
every = np.ones(len(Q), bool); first = Q > CHARGE; long = d > DIST; both = first & long; stored = uproot.open(sel + "/prefilter.root")["prefilter"].num_entries; assert both.sum() == stored, (both.sum(), stored)
sigma = "2.6" if "nSigma2.6" in full else "2.8"


def stacked(a, x, mask, bins, log):
    """removed by the 12 mm cut (red) and kept (blue), drawn on the same baseline"""
    for m, c, name in ((mask & long, BLUE, "kept"), (mask & ~long, RED, "removed")):
        h, e = np.histogram(x[m], bins); a.stairs(h, e, fill=True, color=c, alpha=0.25); a.stairs(h, e, color=c, lw=1.5, label="%s by avgEndpointDist > 12 mm: %s" % (name, num(m.sum())))
    a.set_xlim(bins[0], bins[-1]); a.set_ylabel("events / %g mm" % (bins[1] - bins[0])); log and a.set_yscale("log"); lo, hi = a.get_ylim(); a.set_ylim(0.7 if log else 0, hi * (12 if log else 1.22)); a.legend(loc="upper right", fontsize=8.5)


def cut_figure(log):
    fig, ax = plt.subplots(2, 3, figsize=(17, 9.6))
    for r, (mask, name) in enumerate(((every, "All events"), (first, "After the charge cut (> 180 000 ADC)"))):
        a = ax[r][0]; stacked(a, d, mask, np.linspace(0, 60, 121), log); a.axvline(DIST, color=INK, lw=1.4); a.set_xlabel(LA); a.set_title("%s: the cut at 12 mm (line)" % name, loc="left")
        a = ax[r][1]; stacked(a, D, mask, np.linspace(0, 150, 151), log); a.set_xlabel(L3); a.set_title("%s: the same events in 3D length" % name, loc="left")
        a = ax[r][2]; h, ex, ey = np.histogram2d(D[mask], d[mask], 150, ((0, 150), (0, 150))); m = a.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=MAP, norm=LogNorm(0.8, h.max()) if log else None, rasterized=True)
        fig.colorbar(m, ax=a, label="events"); a.axhline(DIST, color=RED, lw=1.4); a.set_xlabel(L3); a.set_ylabel(LA); a.set_title("%s: below the line = removed" % name, loc="left")
    fig.suptitle("8.26 MeV, pre-filter %sσ: %s events, charge cut %s, avgEndpointDist > 12 mm: %s" % (sigma, num(len(Q)), num(first.sum()), num(both.sum())), x=0.01, ha="left", fontsize=13); fig.tight_layout(rect=(0, 0, 1, 0.97)); return fig


def length_figure(mask, name, log, top=150, line=False):
    fig, a = plt.subplots(figsize=(13, 6.5)); x = D[mask]; h, e = np.histogram(x, 2 * top, (0, top)); a.stairs(h, e, fill=True, color=BLUE, alpha=0.25); a.stairs(h, e, color=BLUE, lw=1.4); a.set_xlim(0, top); log and a.set_yscale("log"); a.set_ylim(0.7 if log else 0, None)
    if line: a.axvline(DIST, color=RED, lw=1.8, label="12 mm: the cut value (the cut itself is on avgEndpointDist)"); a.legend(loc="upper right", fontsize=10)
    a.set_xticks(range(0, top + 1, 10)); a.set_xlabel(L3); a.set_ylabel("events / 0.5 mm"); a.set_title("8.26 MeV, pre-filter %sσ, %s: %s events, %s of them above %d mm" % (sigma, name, num(len(x)), num((x > top).sum()), top), loc="left"); fig.tight_layout(); return fig


for folder, mask, name in ((full, every, "no cuts"), (sel, both, "after both cuts")):
    for k in ("lin", "log"):
        for fig, f in ((cut_figure(k == "log"), "12a_cut_12mm"), *((length_figure(mask, name, k == "log", top, "third_plane" in folder), "12b_endpointDist3D_0_%dmm" % top) for top in (150, 110))): fig.savefig("%s/png/%s/%s.png" % (folder, k, f), dpi=130); plt.close(fig)
r = first & ~long; print(sigma, "all", len(Q), "| 12 mm alone removes", (~long).sum(), "| after the charge cut:", r.sum(), "their 3D length: median %.1f, 95%% below %.1f, max %.1f" % (np.median(D[r]), np.percentile(D[r], 95), D[r].max()), "| kept: smallest 3D %.1f" % D[both].min())
