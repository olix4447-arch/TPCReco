#!/usr/bin/env python3
"""Join prefilterTree with the standard tpcReco output by eventID and make all histograms.

Usage: prefilter_compare.py PREFILTER.root TPCRECO_standard.root OUTDIR [--title TEXT]      one chunk
       prefilter_compare.py --list FILE OUTDIR [--title TEXT] [--jobs N]                    sum of many chunks
       prefilter_compare.py --prefilter-only [--third-plane GAP] --list FILE OUTDIR        no tpcReco file is opened
FILE: one line per chunk, "RUNID CHUNK PREFILTER.root TPCRECO_standard.root". Events are joined inside each chunk.
Output in OUTDIR: histograms.root (all TH1D / TH2D), png/lin and png/log (every figure with linear and with
logarithmic counts), histograms_lin.pdf, histograms_log.pdf, joined.root (tree "joined", one entry per event), summary.txt
"""
import argparse, os, sys
import third_plane
from multiprocessing import get_context
import numpy as np
import uproot
import ROOT
from scipy.optimize import curve_fit, minimize
from scipy.special import gamma
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.path import Path
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize

ROOT.gROOT.SetBatch(True)
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
COLORS = {"U": "#257de0", "V": "#f47230", "W": "#00b894"}
BLUES = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlesize": 11, "legend.frameon": False})
PENALTY = 900.0       # hit fit loss: TPCReco adds about 1000 for a projection without hits near the line
NONE = -999.0   # missing value in the trees

# tpcReco leaves of the trackTree that are not vertex, alpha or carbon quantities
TPC_LEAVES = {"length": "track length [mm]", "charge": "track charge [ADC]", "lineFitLoss": "hit fit loss",
              "maxProjWidth": "max. projection width (std. dev.) [mm]", "absCosTheta": "|cos #theta| (beam)",
              "phiAxis": "#phi mod #pi (beam) [rad]", "absCosThetaDET": "|cos #theta_{DET}|",
              "phiDETAxis": "#phi_{DET} mod #pi [rad]", "horizontalLostLength": "horizontal lost length [mm]",
              "verticalLostLength": "vertical lost length [mm]"}


def mpl(label):
    """ROOT TLatex label -> matplotlib"""
    for a, b in (("|cos #theta_{DET}|", r"|cos $\theta_{DET}$|"), ("#phi_{DET}", r"$\phi_{DET}$"), ("#theta", r"$\theta$"),
                 ("#phi", r"$\phi$"), ("#pi", r"$\pi$"), ("#Sigma", r"$\Sigma$"), ("X_{DET}", "X$_{DET}$"), ("Y_{DET}", "Y$_{DET}$"), ("Z_{DET}", "Z$_{DET}$"), ("#Delta", "Δ"), ("_{Beam}", "$_{Beam}$"), ("^{2}", "$^2$"), ("_{10}", "$_{10}$")):
        label = label.replace(a, b)
    return label


class Book:
    """Histograms are filled in ROOT; the figures are drawn from the ROOT contents."""
    def __init__(self, outdir, title):
        self.dir, self.title = outdir, title
        for sub in ("png", "png/lin", "png/log"):
            os.makedirs(os.path.join(outdir, sub), exist_ok=True)
            for old in os.listdir(os.path.join(outdir, sub)):      # figures of an earlier run of this script
                if old[:2].isdigit() and old.endswith(".png"):
                    os.remove(os.path.join(outdir, sub, old))
        if os.path.exists(os.path.join(outdir, "histograms.pdf")):
            os.remove(os.path.join(outdir, "histograms.pdf"))      # replaced by _lin and _log
        self.file = ROOT.TFile(os.path.join(outdir, "histograms.root"), "RECREATE")
        self.pdf = {k: PdfPages(os.path.join(outdir, "histograms_%s.pdf" % k)) for k in ("lin", "log")}
        self.n = 0

    @staticmethod
    def limits(x):
        x = x[np.isfinite(x)]
        if not len(x):
            return 0.0, 1.0
        a, b = float(x.min()), float(x.max())
        if len(x) > 10000:      # single extreme events would squeeze all others: they go to the under/overflow bins
            low, high = np.percentile(x, [0.02, 99.98])
            a, b = a if a >= 0 else float(low), float(high)
        pad = 0.02 * (b - a) if b > a else max(abs(a) * 0.05, 0.5)
        return (max(0.0, a - pad) if a >= 0 else a - pad), b + pad   # no negative bins for positive quantities

    def h1(self, name, xlabel, x, bins=40, lim=None, weights=None, ylabel="events"):
        x = np.asarray(x, dtype=float)
        lim = lim or self.limits(x)
        self.file.cd()
        h = ROOT.TH1D(name, "%s;%s;%s" % (self.title, xlabel, ylabel), bins, *lim)
        if weights is not None:
            h.Sumw2()
        w = np.ones(len(x)) if weights is None else np.asarray(weights, dtype=float)
        ok = np.isfinite(x) & np.isfinite(w)
        if ok.any():
            h.FillN(int(ok.sum()), np.ascontiguousarray(x[ok]), np.ascontiguousarray(w[ok]))
        h.Write()
        self.n += 1
        return h

    def h2(self, name, xlabel, ylabel, x, y, bins=(40, 40), xlim=None, ylim=None, weights=None):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        xlim, ylim = xlim or self.limits(x), ylim or self.limits(y)
        self.file.cd()
        h = ROOT.TH2D(name, "%s;%s;%s" % (self.title, xlabel, ylabel), bins[0], *xlim, bins[1], *ylim)
        w = np.ones(len(x)) if weights is None else np.asarray(weights, dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.any():
            h.FillN(int(ok.sum()), np.ascontiguousarray(x[ok]), np.ascontiguousarray(y[ok]), np.ascontiguousarray(w[ok]))
        h.Write()
        self.n += 1
        return h

    def save(self, fig, name, subtitle=""):
        fig.suptitle(self.title + (" - " + subtitle if subtitle else ""), fontsize=12, x=0.01, ha="left")
        for scale in ("lin", "log"):
            for ax in fig.axes:
                if scale in getattr(ax, "set_counts", {}):
                    ax.set_counts[scale]()
            fig.tight_layout(rect=(0, 0, 1, 0.97))
            fig.savefig(os.path.join(self.dir, "png", scale, name + ".png"), dpi=130)
            self.pdf[scale].savefig(fig)
        plt.close(fig)

    def close(self):
        for pdf in self.pdf.values():
            pdf.close()
        self.file.Close()


def ratio(a, b):
    """a / b, not a number for b = 0"""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return np.divide(a, b, out=np.full(len(a), np.nan), where=b > 0)


def contents(h):
    n = h.GetNbinsX()
    return (np.array([h.GetBinLowEdge(i) for i in range(1, n + 2)]), np.array([h.GetBinContent(i) for i in range(1, n + 1)]))


def draw1(ax, h, color=COLORS["U"], label=None, fill=True):
    edges, y = contents(h)
    if fill:
        ax.stairs(y, edges, fill=True, color=color, alpha=0.25)
    ax.stairs(y, edges, color=color, linewidth=1.4, label=label)
    ax.set_xlabel(mpl(h.GetXaxis().GetTitle())); ax.set_ylabel(mpl(h.GetYaxis().GetTitle()))
    note_outside(ax, h)
    ax.top = max(getattr(ax, "top", 1.0), y.max())      # several histograms in one plot
    ax.set_counts = {"lin": lambda: (ax.set_yscale("linear"), ax.set_ylim(0, 1.12 * ax.top)),
                     "log": lambda: (ax.set_yscale("log"), ax.set_ylim(0.5, 2.0 * ax.top))}


def draw2(fig, ax, h, zlabel="events", diagonal=False, cmap=BLUES):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    z = np.array([[h.GetBinContent(i, j) for i in range(1, nx + 1)] for j in range(1, ny + 1)])
    xe = [h.GetXaxis().GetBinLowEdge(i) for i in range(1, nx + 2)]
    ye = [h.GetYaxis().GetBinLowEdge(i) for i in range(1, ny + 2)]
    note_outside(ax, h)
    top = max(1.0, z.max())
    z = np.ma.masked_where(z == 0, z)
    m = ax.pcolormesh(xe, ye, z, cmap=cmap)
    bar = fig.colorbar(m, ax=ax, label=zlabel)
    def scale(log):
        m.set_norm(LogNorm(vmin=0.8, vmax=max(top, 2.0)) if log else Normalize(vmin=0, vmax=top))
        bar.update_normal(m)
    ax.set_counts = {"lin": lambda: scale(False), "log": lambda: scale(True)}
    if diagonal:
        ax.axline((0, 0), slope=1, color=MUTED, linewidth=1, linestyle="--")
    ax.set_xlim(xe[0], xe[-1]); ax.set_ylim(ye[0], ye[-1])
    ax.set_xlabel(mpl(h.GetXaxis().GetTitle())); ax.set_ylabel(mpl(h.GetYaxis().GetTitle()))


def stats(ax, h):
    """Entries, mean, standard deviation, as in the ROOT statistics box"""
    text = "Entries %d\nMean%s %.4g" % (h.GetEntries(), " x" if h.GetDimension() == 2 else "", h.GetMean())
    if h.GetDimension() == 2:
        text += "\nMean y %.4g\nStd dev x %.4g\nStd dev y %.4g" % (h.GetMean(2), h.GetStdDev(), h.GetStdDev(2))
    else:
        text += "\nStd dev %.4g" % h.GetStdDev()
    if getattr(ax, "outside", 0):      # here instead of above the plot, where the title is
        text += "\nOutside axis %d" % ax.outside
        ax.set_title("", loc="right")
    ax.text(0.985, 0.975, text, transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK,
            bbox=dict(facecolor="white", edgecolor=GRID, alpha=0.85))


def note_outside(ax, h):
    """number of events in the under/overflow bins, above the plot"""
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    inside = h.Integral(1, nx, 1, ny) if h.GetDimension() == 2 else h.Integral(1, nx)
    total = h.Integral(0, nx + 1, 0, ny + 1) if h.GetDimension() == 2 else h.Integral(0, nx + 1)
    ax.outside = getattr(ax, "outside", 0) + int(round(total - inside))
    if ax.outside:
        ax.set_title("%d outside the axis" % ax.outside, loc="right", fontsize=8, color=MUTED)


def scatter(ax, x, y, xlabel, ylabel, diagonal=False):
    many = len(x) > 5000      # smaller points, as a bitmap in the PDF
    ax.plot(x, y, "o", ms=1.2 if many else 6 if len(x) < 200 else 3, color=COLORS["U"], mec="none" if many else "white",
            mew=0 if many else 0.8 if len(x) < 200 else 0.2, alpha=0.35 if many else 1, rasterized=many)
    if many:
        ax.set_xlim(*Book.limits(x)); ax.set_ylim(*Book.limits(y))
    if diagonal and len(x):
        a, b = min(np.min(x), np.min(y)), max(np.max(x), np.max(y))
        ax.plot([a, b], [a, b], "--", color=MUTED, lw=1)
        if not many:
            ax.annotate("y = x", (b, b), color=MUTED, ha="right", va="bottom")
    ax.set_xlabel(mpl(xlabel)); ax.set_ylabel(mpl(ylabel))


def grid(n, cols=3, size=(4.3, 3.3)):
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(size[0] * cols, size[1] * rows), squeeze=False)
    for ax in axes.flat[n:]:
        ax.axis("off")
    return fig, list(axes.flat[:n])


# ---- figures of the presentation Shuanalysis985MeV_23.11.2026 without the vertex ------------------------------
CHARGE_CUT = 300e3                    # [ADC] slides 10-12; option --charge-cut, 0 = no cut
SELECT_DIST = None                    # [mm] option --select: cut on avgEndpointDist instead of the border cut
BORDER = 5.0                          # [mm] slide 13; option --border, negative = no cut
# geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat: v = 4.921 mm/us, 25 MHz, trigger delay 10.24 us
Z_PEDESTAL = (25 / 25.0 - 10.24) * 4.921   # [mm] time bin 25, slide 20
Z_SPAN = (98.0, 91.1)                 # [mm] half of the active height, and minus the beam radius, slide 21
POINT_COLORS = {"endpoint 1": "#257de0", "endpoint 2": "#f47230", "middle": "#00b894"}


def active_area(margin=0.0):
    """corners of the UVW active area [mm] (GeometryTPC::GetActiveAreaConvexHull), written by run_prefilter.sh"""
    with open(os.environ["PREFILTER_HULL"]) as f:
        rows = np.array([[float(v) for v in line.split()] for line in f if line.strip()])
    return rows[rows[:, 0] == margin][:, 1:]


def inside(polygon, x, y):
    return Path(polygon).contains_points(np.column_stack([np.nan_to_num(x, nan=1e9), np.nan_to_num(y, nan=1e9)]))


def super_gauss(x, a, mu, w, beta):
    return a * np.exp(-0.5 * np.abs((x - mu) / w) ** beta)


def presentation(book, pre, n):
    charge, qmax = pre["clusterTotalCharge"], pre["maxChargeTime"]
    ends = [np.array([pre["endpoint%d_%s" % (e, c)] for c in "xyz"]) for e in (1, 2)]
    points = {"endpoint 1": ends[0], "endpoint 2": ends[1], "middle": 0.5 * (ends[0] + ends[1])}
    outer, inner = active_area(), active_area(max(BORDER, 0.0))
    select = SELECT_DIST is not None
    second = "avgEndpointDist" if select else "border"
    after_charge = charge > CHARGE_CUT if CHARGE_CUT > 0 else np.ones(n, bool)
    after_border = after_charge if BORDER < 0 else after_charge & inside(inner, *ends[0][:2]) & inside(inner, *ends[1][:2])
    if select:
        after_border = after_charge & (pre["avgEndpointDist"] > SELECT_DIST)
    after_20 = after_border if select else after_charge
    tag = lambda name: name.replace(" ", "")

    # slides 10 - 12: cluster charge before the cut, rejected, after the cut
    qlab, mlab = "Cluster total charge [ADC]", "Cluster max charge (time bin) [ADC]"
    fig, ax = grid(6, size=(5.2, 3.9))
    for k, (name, label, mask) in enumerate((("before", "before the cut", np.ones(n, bool)), ("rejected", "rejected by the cut", ~after_charge),
                                             ("after", "after the cut", after_charge))):
        lim = (0.0, max(CHARGE_CUT, 1.0) * 1.05) if name == "rejected" else (0.0, book.limits(charge)[1])
        h = book.h1("p10_clusterTotalCharge_" + name, qlab, charge[mask], 200 if name == "rejected" else 300, lim)
        draw1(ax[k], h); stats(ax[k], h)
        h = book.h2("p11_clusterTotalCharge_maxCharge_" + name, qlab, mlab, charge[mask], qmax[mask], (150, 150), lim)
        draw2(fig, ax[k + 3], h, cmap="viridis"); stats(ax[k + 3], h)
        ax[k].set_title("Cluster Total Charge, %s: %d events" % (label, mask.sum()), loc="left")
        ax[k + 3].set_title("Total vs max charge, %s" % label, loc="left")
        for a in (ax[k], ax[k + 3]):
            if name != "rejected":
                a.axvline(CHARGE_CUT, color="#ec4647", lw=1.2)
    for a in ax:
        a.xaxis.set_major_locator(MaxNLocator(6)); a.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    book.save(fig, "10_cluster_charge", "slides 10-12, cut %.0f ADC (red)" % CHARGE_CUT)

    # slides 13, 14, 23: XY positions
    steps = (("nocut", "no cuts", np.ones(n, bool)), ("charge", "after the charge cut", after_charge), ("border", "after the charge and %s cuts" % second, after_border))
    fig, ax = grid(9, size=(5.6, 4.0))
    for i, (step, text, mask) in enumerate(steps):
        for k, (name, p) in enumerate(points.items()):
            a = ax[3 * i + k]
            h = book.h2("p13_XY_%s_%s" % (tag(name), step), "X_{DET} [mm]", "Y_{DET} [mm]", p[0][mask], p[1][mask], (180, 140), (-180, 180), (-140, 140))
            draw2(fig, a, h, cmap="viridis"); stats(a, h)
            for polygon, color in ((outer, MUTED),) if select else ((outer, MUTED), (inner, "#ec4647")):
                a.plot(*np.vstack([polygon, polygon[:1]]).T, color=color, lw=1.2)
            a.set_title("%s XY position, %s" % (name.capitalize(), text), loc="left", fontsize=10)
    book.save(fig, "13_XY_position", ("Q > %g ADC and avgEndpointDist > %g mm; %d events after both cuts" % (CHARGE_CUT, SELECT_DIST, after_border.sum())) if select else
              "slides 13, 14, 23; border and %g mm margin (red); %d events after both cuts" % (BORDER, after_border.sum()))

    # slides 15, 16: tilt and offset; slides 17 - 19: Y; slide 22: X (the middle instead of the vertex)
    m = points["middle"]
    fig, ax = grid(4, cols=2, size=(7.0, 4.4))
    x, y = m[0][after_border], m[1][after_border]
    h = book.h2("p15_middle_XY", "X_{DET} [mm]", "Y_{DET} [mm]", x, y, (160, 120), (-160, 160), (-60, 60))
    draw2(fig, ax[0], h, cmap="viridis")
    book.file.cd()
    profile = ROOT.TProfile("p15_middle_profile", book.title + ";X_{DET} [mm];mean Y_{DET} [mm]", 40, -160, 160)
    for u, v in zip(x, y):
        profile.Fill(u, v)
    rows = np.array([(profile.GetBinCenter(i), profile.GetBinContent(i), profile.GetBinError(i)) for i in range(1, 41)
                     if profile.GetBinEntries(i) > 3 and profile.GetBinError(i) > 0]).reshape(-1, 3)
    if len(rows) > 3:
        fit = profile.Fit("pol1", "QSN", "", rows[0, 0] - 4, rows[-1, 0] + 4)
        slope, offset = (fit.Parameter(1), fit.ParError(1)), (fit.Parameter(0), fit.ParError(0))
        ax[1].errorbar(rows[:, 0], rows[:, 1], rows[:, 2], fmt="o", ms=3.5, lw=1, color=INK)
        for a in ax[:2]:
            a.plot([-160, 160], [offset[0] - 160 * slope[0], offset[0] + 160 * slope[0]], color="#ec4647", lw=1.4)
        text = "slope %.4f ± %.4f\noffset %.2f ± %.2f mm\ntilt %.2f° ± %.2f°\nχ²/NDF %.1f / %d" % (
            slope + offset + (np.degrees(np.arctan(slope[0])), np.degrees(slope[1]), fit.Chi2(), fit.Ndf()))
        ax[0].text(0.02, 0.97, text, transform=ax[0].transAxes, va="top", fontsize=9, bbox=dict(facecolor="white", edgecolor=GRID, alpha=0.85))
    profile.Write(); book.n += 1
    ax[1].set_xlabel("X$_{DET}$ [mm]"); ax[1].set_ylabel("mean Y$_{DET}$ [mm]")
    ax[0].set_title("Tilt fit (middle X vs Y)", loc="left"); ax[1].set_title("Mean Y of the middle", loc="left")
    h = book.h1("p18_middle_Y", "Y_{DET} [mm]", y, 120, (-60, 60))
    draw1(ax[2], h); stats(ax[2], h)
    ax[2].set_title("Middle Y position", loc="left")
    edges, counts = contents(h)
    centres = 0.5 * (edges[1:] + edges[:-1])
    try:
        width = max(float(np.std(y)), 1.0)
        # Poisson likelihood (few events per bin); errors from a fit with the errors of the fitted model
        def nll(q):
            f = np.maximum(super_gauss(centres, *q), 1e-9)
            return np.sum(f - counts * np.log(f))
        p = minimize(nll, (max(len(y) / width / 2.5, 0.5), np.median(y), width, 2.0), method="L-BFGS-B",
                     bounds=((1e-3, None), (-60, 60), (0.3, 60), (0.5, 10))).x
        error = np.sqrt(np.maximum(super_gauss(centres, *p), 0.1))
        e = np.sqrt(np.diag(curve_fit(super_gauss, centres, counts, p0=p, sigma=error, absolute_sigma=True,
                                      bounds=([0, -60, 0.3, 0.3], [np.inf, 60, 60, 12]))[1]))
        chi2 = np.sum(((counts - super_gauss(centres, *p)) / error) ** 2)
        sigma = p[2] * 2 ** (1 / p[3]) * np.sqrt(gamma(3 / p[3]) / gamma(1 / p[3]))
        t = np.linspace(-60, 60, 600)
        ax[2].plot(t, np.maximum(super_gauss(t, *p), 1e-3), color="#ec4647", lw=1.4)
        for v in (p[1] - 3 * sigma, p[1] + 3 * sigma):
            ax[2].axvline(v, color="#ec4647", lw=1, ls="--")
        ax[2].text(0.02, 0.97, "super-Gauss fit\nμ %.2f ± %.2f mm\nσ %.2f mm\nβ %.2f ± %.2f\nχ²/NDF %.0f / %d\ndashed: μ ± 3σ" % (
            p[1], e[1], sigma, p[3], e[3], chi2, len(counts) - 4), transform=ax[2].transAxes, va="top", fontsize=9)
    except (RuntimeError, ValueError) as problem:
        print("no super-Gauss fit of the middle Y:", problem)
    ax[2].set_xlim(-100, 100)
    h = book.h1("p22_middle_X", "X_{DET} [mm]", x, 100, (-180, 180))
    draw1(ax[3], h); stats(ax[3], h)
    ax[3].set_title("Middle X position", loc="left")
    book.save(fig, "15_middle_position", "slides 15-19 and 22 with the middle of the track, after the charge and %s cuts" % second)

    # the same distributions for the endpoints, and Z (slides 20, 21)
    fig, ax = grid(9, size=(5.0, 3.6))
    ranges = {"X": (-180, 180), "Y": (-110, 110), "Z": (-55, 55)}
    for i, (axis, lim) in enumerate(ranges.items()):
        for k, (name, p) in enumerate(points.items()):
            a = ax[3 * i + k]
            h = book.h1("p20_%s_%s" % (axis, tag(name)), "%s_{DET} [mm]" % axis, p[i][after_20], 180, lim)
            draw1(a, h, POINT_COLORS[name]); stats(a, h)
            a.set_title("%s %s position" % (name.capitalize(), axis), loc="left")
            if axis == "Z":
                a.axvline(Z_PEDESTAL, color="#ec4647", lw=1.2)
    book.save(fig, "20_position_XYZ", ("after both cuts" if select else "after the charge cut") + "; red: time bin 25 (pedestal cut of slide 20), Z = %.1f mm" % Z_PEDESTAL)

    fig, ax = grid(3, size=(5.4, 4.0))
    dz = ends[1][2] - ends[0][2]
    h = book.h1("p21_deltaZ_endpoints", "#DeltaZ_{DET} = Z(endpoint 2) - Z(endpoint 1) [mm]", dz[after_border], 150, (-110, 110))
    draw1(ax[0], h); stats(ax[0], h); ax[0].set_title("ΔZ span of the endpoints", loc="left")
    for v, style in zip(Z_SPAN, ("-", "--")):
        for sign in (-1, 1):
            ax[0].axvline(sign * v, color="#ec4647", lw=1.2, ls=style)
    ax[0].text(0.02, 0.97, "red: ±%.1f mm\ndashed: ±%.1f mm" % Z_SPAN, transform=ax[0].transAxes, va="top", fontsize=9)
    length = pre["endpointDist3D"]
    cosBeam = np.abs(ends[1][0] - ends[0][0]) / np.where(length > 0, length, np.nan)
    h = book.h1("p24_length_afterCuts", "total length = endpoint distance [mm]", length[after_border], 150, (0, 200))
    draw1(ax[1], h); stats(ax[1], h); ax[1].set_title("Total length", loc="left")
    h = book.h2("p24_absCosBeam_vs_length", "total length = endpoint distance [mm]", "|cos #theta_{Beam}| Lab", length[after_border], cosBeam[after_border], (100, 75), (0, 200), (0, 1))
    draw2(fig, ax[2], h, cmap="viridis"); stats(ax[2], h); ax[2].set_title("|cos θ$_{Beam}$| vs total length", loc="left")
    book.save(fig, "21_deltaZ_length", "after the charge and %s cuts, %d events" % (second, after_border.sum()))
    print("events: %d, after the charge cut: %d, after the %s cut: %d" % (n, after_charge.sum(), second, after_border.sum()))
    if select:
        cut_figure(book, pre, after_charge, after_border)


def cut_figure(book, pre, first, both):
    """the two cuts of --select"""
    Q, d, n = pre["clusterTotalCharge"], pre["avgEndpointDist"], len(first)
    qlab, dlab, red = "Cluster total charge [ADC]", "avgEndpointDist [mm]", "#ec4647"
    fig, ax = grid(6, size=(5.4, 4.0))
    def h(a, name, label, v, mask, lim, title, cut):
        k = book.h1("p11c_" + name, label, v[mask], 200, lim); draw1(a, k); stats(a, k); a.axvline(cut, color=red, lw=1.3)
        a.set_title("%s: %d events" % (title, mask.sum()), loc="left", fontsize=10)
    every = np.ones(n, bool); qz, dz = (0, 6e5), (0, 60)
    h(ax[0], "charge_zoom", qlab, Q, every, qz, "Cut 1, all", CHARGE_CUT)
    h(ax[1], "dist_afterCharge", dlab, d, first, dz, "Cut 2, after cut 1", SELECT_DIST)
    h(ax[2], "dist_afterBoth", dlab, d, both, (0, 200), "After both cuts", SELECT_DIST)
    for a, name, mask, x, y, title in ((ax[3], "all", every, dz, qz, "All events"), (ax[4], "after", both, dz, qz, "After both cuts (zoom)"), (ax[5], "after_full", both, (0, 200), (0, 4e6), "After both cuts")):
        k = book.h2("p11c_charge_vs_dist_" + name, dlab, qlab, d[mask], Q[mask], (120, 120), x, y); draw2(fig, a, k); a.set_title(title, loc="left", fontsize=10)
        a.axhline(CHARGE_CUT, color=red, lw=1.2); a.axvline(SELECT_DIST, color=red, lw=1.2)
    book.save(fig, "11_cuts", "Q > %g ADC: %d -> %d, avgEndpointDist > %g mm: -> %d" % (CHARGE_CUT, n, first.sum(), SELECT_DIST, both.sum()))


def load_chunk(item):
    """One chunk: numbers per event of the pre-filter, of tpcrecoNoVertexTree and of the standard tpcReco (NaN: no
    track), same order. The pixel vectors are reduced here to one number per event, so all chunks fit in the memory."""
    run, chunk, prefile, tpcfile = item
    with uproot.open(prefile) as f:
        pre = f["prefilterTree"].arrays(library="np")
        nov = f["tpcrecoNoVertexTree"].arrays(library="np") if tpcfile != "-" else {}
    if tpcfile == "-":      # --prefilter-only
        assert len(set(pre["eventID"])) == len(pre["eventID"]), "eventID is not unique in " + prefile
        return reduce_pixels(pre, run, chunk), {}, {}, 0
    with uproot.open(tpcfile) as f:
        tree = f["trackTree"]
        prefix = "track/track." if "track/track.eventId" in tree.keys(recursive=True) else None
        track = tree.arrays(library="np") if prefix is None else None
        if prefix is None and "track" in track:      # leaf list = structured array
            track = {k: track["track"][k] for k in track["track"].dtype.names}
        elif prefix:
            track = {k.split(".")[-1]: tree[k].array(library="np") for k in tree.keys(recursive=True) if "/track." in k}
    assert np.array_equal(pre["eventID"], nov["eventID"]), prefile
    ids = pre["eventID"]
    assert len(set(ids)) == len(ids), "eventID is not unique in " + prefile
    index = {int(e): i for i, e in enumerate(track["eventId"])}
    assert len(index) == len(track["eventId"]), "eventId is not unique in " + tpcfile
    found = np.array([int(e) in index for e in ids], dtype=bool)
    row = np.array([index.get(int(e), -1) for e in ids], dtype=int)
    tpc = {"found": found}
    def take(name, func=lambda v: v):
        out = np.full(len(ids), np.nan)
        out[found] = func(track[name].astype(float))[row[found]]
        return out
    for name in ("length", "charge", "lineFitLoss", "maxProjWidth", "horizontalLostLength", "verticalLostLength"):
        tpc[name] = take(name)
    tpc["absCosTheta"], tpc["absCosThetaDET"] = take("cosTheta", np.abs), take("cosThetaDET", np.abs)
    tpc["phiAxis"], tpc["phiDETAxis"] = take("phi", lambda v: np.mod(v, np.pi)), take("phiDET", lambda v: np.mod(v, np.pi))

    return reduce_pixels(pre, run, chunk), nov, tpc, len(index)


def reduce_pixels(pre, run, chunk):
    """charge-weighted sums over all pixels of the clean clusters of the event; dx in mm, exp(dx / 1 mm)"""
    ids = pre["eventID"]
    used = ~pre["skipped"].astype(bool)
    plane, dx, dQ = (pre.pop(k) for k in ("pixelPlane", "dx", "dQ"))
    for k in ("pixelTime", "pixelStrip", "dxdQ"):
        pre.pop(k)
    def moment(f):
        return np.array([np.sum(q * f(d)) if u else NONE for d, q, u in zip(dx, dQ, used)], dtype=float)
    pre["sumDx2DQ"], pre["sumExpDxDQ"] = moment(np.square), moment(np.exp)
    assert np.allclose(moment(lambda d: d)[used], pre["sumDxDQ"][used])
    for name in ("sumDx2DQ", "sumExpDxDQ"):
        pre[name + "_norm"] = np.where(used & (pre["clusterTotalCharge"] > 0), ratio(pre[name], pre["clusterTotalCharge"]), NONE)
    # charge-weighted width of the clean cluster about the endpoint line, largest of the planes
    pre["widthRMS"] = np.array([max(np.sqrt(np.sum(q[p == k] * d[p == k] ** 2) / np.sum(q[p == k])) for k in range(3)) if u else NONE
                                for p, d, q, u in zip(plane, dx, dQ, used)], dtype=float)
    pre["run"], pre["chunk"] = np.full(len(ids), int(run)), np.full(len(ids), int(chunk))
    pre["selectedPair"] = pre["selectedPair"].astype(str)
    return pre


def pairing_figure(book, pre, gap):
    """time-only choice of the pairing against the choice with the third plane"""
    ch = pre["pairingChanged"] == 1
    old, new = pre["endpointDist3D_timeOnly"], pre["endpointDist3D"]
    r0, r1, dt = pre["thirdPlaneResidual_timeOnly"], pre["thirdPlaneResidual"], pre["pairingTimeGap"]
    fig, ax = grid(6, size=(5.4, 4.0))
    def both(a, name, label, u, v, lim, title):
        for tag, x, c, text in (("timeOnly", u, COLORS["V"], "time only"), ("thirdPlane", v, COLORS["U"], "with the third plane")):
            draw1(a, book.h1("p30_%s_%s" % (name, tag), label, x, 100, lim), c, text, fill=False)
        a.legend(loc="center right"); a.set_title(title, loc="left")
    both(ax[0], "length", "endpointDist3D [mm]", old, new, (0, 200), "Length, all events")
    both(ax[1], "length_changed", "endpointDist3D [mm]", old[ch], new[ch], (0, 100), "Length, %d changed events" % ch.sum())
    both(ax[2], "residual_changed", "thirdPlaneResidual [mm]", r0[ch], r1[ch], (0, 40), "Third plane, changed events")
    draw2(fig, ax[3], book.h2("p30_length_new_vs_old", "length, time only [mm]", "length, third plane [mm]", old[ch], new[ch], (75, 75), (0, 150), (0, 150)), diagonal=True)
    ax[3].set_title("Changed events", loc="left")
    draw2(fig, ax[4], book.h2("p30_residualDiff_vs_timeGap", "time distance: other - chosen by time [mm]", "third plane: other - chosen by time [mm]",
                              dt, np.where(ch, r1, pre["otherPairingResidual"]) - r0, (100, 90), (0, 25), (-30, 30)))
    ax[4].axhline(0, color=MUTED, lw=1); ax[4].plot([gap, gap, 0], [-30, 0, 0], color="#ec4647", lw=1.4)
    ax[4].set_title("Changed: below left of red", loc="left", fontsize=10)
    dz = np.abs(pre["endpoint2_z"] - pre["endpoint1_z"])
    draw2(fig, ax[5], book.h2("p30_absDeltaZ_vs_length_changed", "length, third plane [mm]", "|#DeltaZ_{DET}| [mm]", new[ch], dz[ch], (75, 60), (0, 150), (0, 15)))
    ax[5].set_title("Changed events", loc="left")
    book.save(fig, "30_pairing_third_plane", "pairing of the ends: third plane decides if the time distances differ by less than %g mm" % gap)


def summary_prefilter(args, pre, pre_all, nAll, items, nHist):
    n = len(pre["eventID"])
    lines = [args.title, "events: %d, skipped by the pre-filter: %d; %d chunks of %d runs; no tpcReco quantity is used" % (nAll, nAll - n, len(items), len(set(i[0] for i in items))),
             "\nTYPICAL VALUES per event\n%-34s %10s %10s %10s" % ("", "median", "16%", "84%")]
    for k in ("endpointDist3D", "thirdPlaneResidual", "clusterTotalCharge", "sumDxDQ_norm", "sumDx2DQ_norm", "sumExpDxDQ_norm"):
        lines.append("%-34s %10.4g %10.4g %10.4g" % ((k,) + (tuple(np.nanpercentile(pre[k], [50, 16, 84])) if len(pre[k]) else (np.nan,) * 3)))
    if args.select:
        lines.insert(1, "SELECTED EVENTS ONLY: Cluster total charge > %g ADC and avgEndpointDist > %g mm" % tuple(args.select))
    if args.third_plane >= 0:
        ch, old, new = pre["pairingChanged"] == 1, pre["endpointDist3D_timeOnly"], pre["endpointDist3D"]
        lines.append("\nPAIRING OF THE ENDS: third plane decides below a time difference of %g mm" % args.third_plane)
        lines.append("decided by the third plane: %d events, pairing changed: %d" % ((pre["pairingTimeGap"] < args.third_plane).sum(), ch.sum()))
        lines.append("%-22s %8s %8s %14s %14s %14s" % ("length, time only", "events", "changed", "|dL| > 5 mm", "res>5mm before", "after"))
        for a, b in ((0, 8), (8, 15), (15, 30), (30, 60), (60, 100), (100, 1000)):
            m = (old >= a) & (old < b)
            lines.append("%4d - %-15d %8d %8d %14d %14d %14d" % (a, b, m.sum(), (m & ch).sum(), (np.abs(new - old)[m] > 5).sum(),
                         (pre["thirdPlaneResidual_timeOnly"][m] > 5).sum(), (pre["thirdPlaneResidual"][m] > 5).sum()))
    text = "\n".join(lines)
    with open(os.path.join(args.outdir, "summary.txt"), "w") as f:
        f.write(text + "\n")
    print(text + "\n\n%d histograms in %s" % (nHist, args.outdir))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+"); parser.add_argument("--list"); parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--title", default="")
    parser.add_argument("--charge-cut", type=float, default=300e3, help="[ADC], 0 = no cut (figures 10 - 21)")
    parser.add_argument("--border", type=float, default=5.0, help="[mm], negative = no cut (figures 13 - 21)")
    parser.add_argument("--prefilter-only", action="store_true", help="no tpcReco file, figure or column")
    parser.add_argument("--third-plane", type=float, default=-1, metavar="GAP",
                        help="[mm] the third plane chooses the pairing of the ends if the time distances of both pairings differ by less; negative = off")
    parser.add_argument("--select", type=float, nargs=2, metavar=("CHARGE", "DIST"), help="only these two cuts: Cluster total charge "
                        "> CHARGE [ADC], avgEndpointDist > DIST [mm]; figures 01 - 04, 15 - 30 and the tree hold only the selected events")
    args = parser.parse_args()
    global SELECT_DIST
    if args.select:
        args.charge_cut, SELECT_DIST = args.select; args.border = -1.0
    only = args.prefilter_only
    global CHARGE_CUT, BORDER
    CHARGE_CUT, BORDER = args.charge_cut, args.border
    if args.list:
        items = [line.split() for line in open(args.list) if line.strip()]
        args.outdir, = args.files
    else:
        prefile, tpcfile, args.outdir = args.files
        items = [("0", "0", prefile, tpcfile)]
    if only:
        items = [i[:3] + ["-"] for i in map(list, items)]
    if len(items) > 1:
        with get_context("spawn").Pool(args.jobs) as pool:
            parts = pool.map(load_chunk, items, chunksize=1)
    else:
        parts = [load_chunk(i) for i in items]
    join = lambda k: {name: np.concatenate([p[k][name] for p in parts]) for name in parts[0][k]}
    pre_all, nov_all, tpc = join(0), join(1), join(2)
    nTracks = sum(p[3] for p in parts)
    if args.third_plane >= 0:
        third_plane.apply(pre_all, args.third_plane, active_area())
    ids, found = pre_all["eventID"], tpc.pop("found", None)
    nPenalty = 0 if only else int(np.sum(tpc["lineFitLoss"] > PENALTY))
    del parts

    used = ~pre_all["skipped"].astype(bool)
    pre_uncut = None
    if args.select:      # the distances were computed above for all events; from here on only the selected ones
        assert only, "--select needs --prefilter-only"
        pre_uncut = {k: np.where(v[used] == NONE, np.nan, v[used]) if v.dtype.kind == "f" else v[used] for k, v in pre_all.items()}
        keep = used & (pre_all["clusterTotalCharge"] > CHARGE_CUT) & (pre_all["avgEndpointDist"] > SELECT_DIST)
        nBefore = len(keep); pre_all["entry"] = np.arange(nBefore, dtype=np.int64)       # entry in the tree of all events
        pre_all = {k: v[keep] for k, v in pre_all.items()}; ids, used = ids[keep], used[keep]
    pre = {k: v[used] for k, v in pre_all.items()}
    nov = {k: (np.where(v[used] == NONE, np.nan, v[used]) if v.dtype.kind == "f" else v[used]) for k, v in nov_all.items()}
    std = {k: v[used] for k, v in tpc.items()}
    for k, v in pre.items():
        if v.dtype.kind == "f":
            pre[k] = np.where(v == NONE, np.nan, v)
    if not only:
        std["lineFitLoss"] = np.where(std["lineFitLoss"] > PENALTY, np.nan, std["lineFitLoss"])   # only in the histograms
        nov["lineLoss"] = np.where(nov["lineLoss"] > PENALTY, np.nan, nov["lineLoss"])
    n = int(used.sum())

    lit = sum(pre["litPixels" + p] for p in "UVW") if n else np.zeros(0)
    width = pre["widthRMS"]

    book = Book(args.outdir, args.title)
    bins = int(2.25 * np.clip(4 * np.sqrt(max(n, 1)), 20, 60))    # 135 with more than 225 events
    bins2 = (68, 68)
    nInfo = "%d events (%d skipped)" % (n, int((~used).sum()))

    # ---- 1. endpoint distances ------------------------------------------------------------------------
    fig, ax = grid(6)
    draw1(ax[0], book.h1("avgEndpointDist", "avgEndpointDist [mm]", pre["avgEndpointDist"], bins))
    draw1(ax[1], book.h1("endpointDist3D", "endpointDist3D [mm]", pre["endpointDist3D"], bins))
    draw1(ax[2], book.h1("thirdPlaneResidual", "thirdPlaneResidual [mm]", pre["thirdPlaneResidual"], bins))
    lim = book.limits(np.concatenate([pre["endpointDist2D_" + p] for p in "UVW"]))
    for p in "UVW":
        draw1(ax[3], book.h1("endpointDist2D_" + p, "2D endpoint distance [mm]", pre["endpointDist2D_" + p], bins, lim), COLORS[p], p, fill=False)
    ax[3].legend()
    lim = book.limits(np.concatenate([pre["distance" + p] for p in ("UV", "UW", "VW")]))
    for p, c in zip(("UV", "UW", "VW"), COLORS.values()):
        draw1(ax[4], book.h1("distance" + p, "time distance of the ends of two planes [mm]", pre["distance" + p], bins, lim), c, p, fill=False)
    ax[4].legend()
    h = book.h1("selectedPairIndex", "selected pair (0 = UV, 1 = UW, 2 = VW)", pre["selectedPairIndex"], 3, (-0.5, 2.5))
    draw1(ax[5], h); ax[5].set_xticks([0, 1, 2], ["UV", "UW", "VW"]); ax[5].set_xlabel("selected pair")
    book.save(fig, "01_endpoint_distances", nInfo)

    # ---- 2. charge and pixels ----------------------------------------------------------------------------
    fig, ax = grid(5)
    draw1(ax[0], book.h1("clusterTotalCharge", "Cluster total charge U+V+W [ADC]", pre["clusterTotalCharge"], bins))
    lim = book.limits(np.concatenate([pre["clusterTotalCharge" + p] for p in "UVW"]))
    for p in "UVW":
        draw1(ax[1], book.h1("clusterTotalCharge" + p, "Cluster total charge per plane [ADC]", pre["clusterTotalCharge" + p], bins, lim), COLORS[p], p, fill=False)
    ax[1].legend()
    lim = book.limits(np.concatenate([pre["litPixels" + p] for p in "UVW"]).astype(float))
    for p in "UVW":
        draw1(ax[2], book.h1("litPixels" + p, "lit pixels per plane", pre["litPixels" + p], bins, lim), COLORS[p], p, fill=False)
    ax[2].legend()
    draw1(ax[3], book.h1("litPixels", "lit pixels U+V+W", lit, bins))
    draw1(ax[4], book.h1("maxChargeTime", "largest U+V+W charge of a time bin [ADC]", pre["maxChargeTime"], bins))
    book.save(fig, "02_charge_pixels", nInfo)
    for p in "UVW":
        for name, label in (("sumDxDQ_", "#Sigma dQ dx [ADC mm]"), ("sumDxDQ_norm_", "#Sigma dQ dx / #Sigma dQ [mm]")):
            book.h1(name + p, p + ": " + label, pre[name + p], bins)

    # ---- 3. sums of dQ dx, dQ dx^2, dQ exp(dx) -----------------------------------------------------------
    log10 = lambda v: np.log10(np.where(v > 0, v, np.nan))
    Q, length = pre["clusterTotalCharge"], pre["endpointDist3D"]
    energy = "Cluster total charge [ADC]"
    sums = [("dQdx", "#Sigma dQ dx [ADC mm]", pre["sumDxDQ"]),
            ("dQdx2", "#Sigma dQ dx^{2} [ADC mm^{2}]", pre["sumDx2DQ"]),
            ("log10_dQexpdx", "log_{10} #Sigma dQ exp(dx / 1 mm) [ADC]", log10(pre["sumExpDxDQ"]))]
    norms = [("dQdx_norm", "#Sigma dQ dx / #Sigma dQ [mm]", pre["sumDxDQ_norm"]),
             ("dQdx2_norm", "#Sigma dQ dx^{2} / #Sigma dQ [mm^{2}]", pre["sumDx2DQ_norm"]),
             ("log10_dQexpdx_norm", "log_{10} (#Sigma dQ exp(dx / 1 mm) / #Sigma dQ)", log10(pre["sumExpDxDQ_norm"]))]
    fig, ax = grid(6)
    for a, (name, label, v) in zip(ax, sums + norms):
        lim = None
        if n > 10000:      # long tail of a few events
            low, high = np.nanpercentile(v, [0.02, 99.8])
            lim = (0.0 if np.nanmin(v) >= 0 else float(low), 1.1 * float(high))
        draw1(a, book.h1(name, label, v, bins, lim))
    book.save(fig, "03_dQdx_1D", nInfo + ", sums over the pixels of an event")

    # ---- 4. against the total length and the total energy ----------------------------------------------------
    fig, ax = grid(1, cols=1, size=(7.5, 5.5))
    draw2(fig, ax[0], book.h2("energy_vs_length", "total length = endpointDist3D [mm]", energy, length, Q, bins2))
    book.save(fig, "04_energy_vs_length", nInfo)
    for number, axis, xlabel, x in (("04a", "length", "total length = endpointDist3D [mm]", length), ("04b", "energy", energy, Q)):
        fig, ax = grid(6, size=(4.9, 3.8))
        for a, (name, label, v) in zip(ax, sums + norms):
            # a few events with very large sums would squeeze all others: they go to the overflow bins
            ylim = None
            if not name.startswith("log10") and n > 200:
                ylim = (0.0, 1.15 * float(np.nanpercentile(v, 99)))
            draw2(fig, a, book.h2("%s_vs_%s" % (name, axis), xlabel, label, x, v, bins2, ylim=ylim))
        book.save(fig, "%s_dQdx_vs_%s" % (number, axis), nInfo)

    book.h1("widthRMS", "charge-weighted RMS dx, max. of U, V, W [mm]", width, bins)
    diffs = []
    if not only:
        # ---- 5. standard tpcReco, without vertex quantities --------------------------------------------------------
        fig, ax = grid(len(TPC_LEAVES))
        for a, (name, label) in zip(ax, TPC_LEAVES.items()):
            draw1(a, book.h1("tpcReco_" + name, "tpcReco " + label, std[name], bins), COLORS["V"])
        book.save(fig, "05_tpcReco_standard", "standard tpcReco, %d events" % int(np.isfinite(std["length"]).sum()))
        names = [k for k in nov if k not in ("eventID", "hasLine")]
        fig, ax = grid(len(names), cols=5, size=(3.6, 2.7))
        for a, name in zip(ax, names):
            draw1(a, book.h1("tpcNoVertex_" + name, name, nov[name], bins), COLORS["V"])
        book.save(fig, "06_tpcReco_no_vertex", "TPCReco: charge map, clean cluster and 3D line without the vertex fit")

        # ---- 6. comparison, event by event -----------------------------------------------------------------------------
        pairs = [("endpointDist3D", "endpointDist3D [mm]", pre["endpointDist3D"], "tpcReco_length", "tpcReco length [mm]", std["length"], True),
                 ("endpointDist3D", "endpointDist3D [mm]", pre["endpointDist3D"], "lineLength", "TPCReco line length, no vertex fit [mm]", nov["lineLength"], True),
                 ("clusterTotalCharge", "Cluster total charge [ADC]", pre["clusterTotalCharge"], "tpcReco_charge", "tpcReco charge [ADC]", std["charge"], True),
                 ("clusterTotalCharge", "Cluster total charge [ADC]", pre["clusterTotalCharge"], "clusterCharge", "TPCReco clean cluster charge [ADC]", nov["clusterCharge"], True),
                 ("litPixels", "lit pixels U+V+W", lit, "clusterPixels", "TPCReco clean cluster pixels", nov["clusterPixels"], True),
                 ("widthRMS", "charge-weighted RMS dx, max. of U, V, W [mm]", width, "tpcReco_maxProjWidth", "tpcReco max. projection width [mm]", std["maxProjWidth"], True),
                 ("sumDxDQ_norm", "#Sigma dx dQ / Cluster total charge [mm]", pre["sumDxDQ_norm"], "tpcReco_lineFitLoss", "tpcReco hit fit loss", std["lineFitLoss"], False),
                 ("avgEndpointDist", "avgEndpointDist [mm]", pre["avgEndpointDist"], "tpcReco_length", "tpcReco length [mm]", std["length"], True),
                 ("clusterTotalCharge", "Cluster total charge [ADC]", pre["clusterTotalCharge"], "endpointDist3D", "endpointDist3D [mm]", pre["endpointDist3D"], False)]
        fig, ax = grid(len(pairs), size=(4.5, 3.7))
        figh, axh = grid(len(pairs), size=(4.9, 3.7))
        for a, b, (xn, xl, x, yn, yl, y, diag) in zip(ax, axh, pairs):
            x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
            ok = np.isfinite(x) & np.isfinite(y)
            scatter(a, x[ok], y[ok], xl, yl, diag)
            draw2(figh, b, book.h2("%s_vs_%s" % (yn, xn), xl, yl, x[ok], y[ok], bins2), diagonal=diag)
        book.save(fig, "07_comparison_scatter", "pre-filter and tpcReco, same events (one point per event)")
        book.save(figh, "08_comparison_2D", "pre-filter and tpcReco, same events (2D histograms)")
        diffs = [("diff_length_tpcReco", "endpointDist3D - tpcReco length [mm]", pre["endpointDist3D"] - std["length"]),
                 ("diff_length_line", "endpointDist3D - TPCReco line length [mm]", pre["endpointDist3D"] - nov["lineLength"]),
                 ("ratio_charge_tpcReco", "Cluster total charge / tpcReco charge", ratio(pre["clusterTotalCharge"], std["charge"])),
                 ("ratio_charge_cluster", "Cluster total charge / TPCReco clean cluster charge", ratio(pre["clusterTotalCharge"], nov["clusterCharge"])),
                 ("ratio_pixels", "lit pixels / TPCReco clean cluster pixels", ratio(lit, nov["clusterPixels"])),
                 ("diff_width", "RMS dx - tpcReco max. projection width [mm]", width - std["maxProjWidth"])]
        fig, ax = grid(len(diffs))
        for a, (name, label, v) in zip(ax, diffs):
            # tpcReco finds almost no charge in a few events: ratios of thousands
            draw1(a, book.h1(name, label, v, bins, (0.0, 3.0) if name == "ratio_charge_tpcReco" and n > 10000 else None))
        book.save(fig, "09_comparison_differences", "same events")
    presentation(book, pre_uncut or pre, len((pre_uncut or pre)["eventID"]))
    if args.third_plane >= 0:
        pairing_figure(book, pre, args.third_plane)
    nHist = book.n
    book.close()

    # ---- 7. joined tree and summary --------------------------------------------------------------------------------
    scalars = {k: v for k, v in pre_all.items() if v.dtype.kind in "fibu"}
    scalars["pairCode"] = scalars.pop("selectedPairIndex")
    joined = dict(scalars)
    joined.update({"nv_" + k: v for k, v in nov_all.items() if k != "eventID"})
    joined.update({"tpc_" + k: np.where(np.isnan(v), NONE, v) for k, v in tpc.items()})
    if not only:
        joined["tpc_found"] = found
    name = "prefilter" if only else "joined"
    with uproot.recreate(os.path.join(args.outdir, name + ".root")) as f:
        f.mktree(name, {k: v.dtype for k, v in joined.items()}).extend(joined)     # TTree, not RNTuple
    if only:
        summary_prefilter(args, pre, pre_all, len(ids), items, nHist)
        return
    lines = ["%s" % args.title,
             "events: %d, skipped by the pre-filter: %d, with a tpcReco track: %d, joined: %d" % (len(ids), int((~used).sum()), nTracks, int((used & found).sum()))]
    if len(items) > 1:
        lines.append("sum of %d chunks of %d runs" % (len(items), len(set(i[0] for i in items))))
    lines.append("\nTYPICAL VALUES per event. median: half of the events are below; the middle 68% of the events lie between 16% and 84%.")
    lines.append("A - B: difference for the same event (0 = agreement); A / B: ratio (1 = agreement); A is always the pre-filter.")
    lines.append("%-46s %10s %10s %10s" % ("", "median", "16%", "84%"))
    for label, v in [("endpointDist3D [mm]", pre["endpointDist3D"]), ("tpcReco length [mm]", std["length"]),
                     ("TPCReco line length, no vertex [mm]", nov["lineLength"]), ("thirdPlaneResidual [mm]", pre["thirdPlaneResidual"]),
                     ("Cluster total charge [ADC]", pre["clusterTotalCharge"]), ("tpcReco charge [ADC]", std["charge"]),
                     ("sum dQ dx / charge [mm]", pre["sumDxDQ_norm"]),
                     ("sum dQ dx^2 / charge [mm^2]", pre["sumDx2DQ_norm"]), ("sum dQ exp(dx/1mm) / charge", pre["sumExpDxDQ_norm"])] + [(l, v) for _, l, v in diffs]:
        v = v[np.isfinite(v)]
        if len(v):
            lines.append("%-46s %10.4g %10.4g %10.4g" % ((label.replace("#Sigma", "sum"),) + tuple(np.percentile(v, [50, 16, 84]))))
    lines.append("tpcReco line without hits in at least one projection (failed fit, not in the hit fit loss histogram): %d events" % nPenalty)
    lines.append("\nAGREEMENT IN BINS OF THE TRACK LENGTH (dist3D = distance of the two endpoints).")
    lines.append("median differences pre-filter - tpcReco [mm]; |diff|>15 mm: number of events with a large length difference;")
    lines.append("Q/tpcCharge: median fraction of the tpcReco charge found by the pre-filter.")
    L, T, N = pre["endpointDist3D"], std["length"], nov["lineLength"]
    qr = ratio(pre["clusterTotalCharge"], std["charge"])
    lines.append("\n%-15s %6s %21s %21s %13s %13s" % ("dist3D [mm]", "events", "median - length", "median - line length", "|diff|>15 mm", "Q/tpcCharge"))
    for a, b in ((0, 8), (8, 15), (15, 30), (30, 60), (60, 100), (100, 1000)):
        m = (L >= a) & (L < b) & np.isfinite(T)
        if m.any():
            lines.append("%4d - %-8d %6d %21.2f %21.2f %13d %13.3f" % (a, b, m.sum(), np.median((L - T)[m]), np.nanmedian((L - N)[m]),
                         (np.abs(L - T)[m] > 15).sum(), np.nanmedian(qr[m])))
    if len(ids) <= 50:
        lines.append("\n%8s %7s %4s %9s %9s %9s %9s %12s %12s %7s %8s" % ("eventID", "skipped", "pair", "dist3D", "length", "lineLen", "3rdPlane", "charge", "tpcCharge", "pixels", "dxdQ/Q"))
        for i, e in enumerate(ids):
            lines.append("%8d %7s %4s %9.2f %9.2f %9.2f %9.2f %12.0f %12.0f %7d %8.3f" % (
                e, bool(pre_all["skipped"][i]), pre_all["selectedPair"][i] or "-", pre_all["endpointDist3D"][i], tpc["length"][i],
                nov_all["lineLength"][i], pre_all["thirdPlaneResidual"][i], pre_all["clusterTotalCharge"][i], tpc["charge"][i],
                sum(pre_all["litPixels" + p][i] for p in "UVW"), pre_all["sumDxDQ_norm"][i]))
    text = "\n".join(lines)
    with open(os.path.join(args.outdir, "summary.txt"), "w") as f:
        f.write(text + "\n")
    print(text)
    print("\n%d histograms: %s/histograms.root, histograms_lin.pdf, histograms_log.pdf, png/lin, png/log" % (nHist, args.outdir))


if __name__ == "__main__":
    main()
