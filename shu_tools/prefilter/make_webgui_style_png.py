#!/usr/bin/env python3
"""PNG (in English) that shows the steps of the pre-filter on one real event, drawn like TPC Web GUI (colours, axes, side bar, terminal).
Usage: make_webgui_style_png.py MAPS.root RUN CHUNK EVENT OUTPUT.png      MAPS.root from dump_maps (raw maps). Every step is computed here again
and must agree with the stored result of the pre-filter (first_cuts/all_E826_110_nSigma2.6), otherwise the program stops."""
import os, sys, textwrap
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../report"))
from labels_en import english
import numpy as np, uproot, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from matplotlib.patches import Rectangle, FancyBboxPatch
from scipy import ndimage
maps, run, chunk, ev, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
B = "/home/jovyan/HIgS_analysis/shu_output/"; NS, FR, FIRST = 2.6, 0.08, 11
KB = [(53, 42, 135), (15, 92, 221), (20, 129, 214), (6, 164, 202), (46, 183, 164), (135, 191, 119), (209, 187, 89), (254, 200, 50), (249, 251, 14)]
CM = LinearSegmentedColormap.from_list("kBird", [(i / 8, tuple(c / 255 for c in v)) for i, v in enumerate(KB)]); FRAME = "#00339a"; CM.set_bad(FRAME); CM.set_under(FRAME)
BG, BORDER, TEXT, MUTED, NAV, RECO, COND = "#f2f2f2", "#c8c8c8", "#1a1a1a", "#5c5c5c", "#c3c3fa", "#ffff1a", "#1e98bd"
PC = {"U": "#e0601c", "V": "#0a8f6c", "W": "#8a3ab9"}; A = np.array([[0, 1.0], [np.sqrt(3) / 2, -0.5], [-np.sqrt(3) / 2, -0.5]])
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 10, "axes.edgecolor": "#444", "text.color": TEXT, "axes.labelcolor": TEXT})
pl = lambda v, d=1: ("%.*f" % (d, v + 0.0)).replace(".", ",").replace("-", "−")
nn = lambda v: format(int(round(v)), ",").replace(",", " ")

# ---------------------------------------------------------------- the pre-filter
F = uproot.open(maps); P = {}
for p in "UVW":
    z, xe, ye = F["ev%d_%s" % (ev, p)].to_numpy(); x, y = (0.5 * (e[1:] + e[:-1]) for e in (xe, ye)); q = z[FIRST - 1:]
    thr = q.mean() + NS * q.std(ddof=1); above = np.where(z < thr, 0, z); lab, k = ndimage.label(above > FR * above.max()); size = np.bincount(lab.ravel()); size[0] = 0
    clean = np.where(lab == size.argmax(), z, 0); i, j = np.nonzero(clean); pts = np.column_stack([x[i], y[j]]); d = np.linalg.norm(pts[:, None] - pts[None], axis=2); a, b = np.unravel_index(d.argmax(), d.shape)
    ends = pts[sorted((a, b), key=lambda m: pts[m, 0])]
    P[p] = dict(z=z, xe=xe, ye=ye, thr=thr, mean=q.mean(), sd=q.std(ddof=1), above=above, islands=k, clean=clean, ends=ends, L=d.max(), n=len(pts), nAbove=int((above > 0).sum()), Q=clean.sum(), top=above.max())
t = uproot.open(B + "first_cuts/all_E826_110_nSigma2.6/prefilter.root")["prefilter"]; T = t.arrays(["run", "chunk", "eventID"], library="np"); r = int(np.flatnonzero((T["run"] == run) & (T["chunk"] == chunk) & (T["eventID"] == ev))[0])
R = {k: v[0] for k, v in t.arrays(library="np", entry_start=r, entry_stop=r + 1).items()}
pair = {"UV": 0, "UW": 0, "VW": 0}; cross = {}
for k in pair:
    ta, tb = P[k[0]]["ends"][:, 0], P[k[1]]["ends"][:, 0]; o = [np.hypot(*(ta - tb)), np.hypot(*(ta - tb[::-1]))]; pair[k] = min(o); cross[k] = o[1] < o[0]; assert abs(pair[k] - R["distance" + k]) < 1e-3, k
best = min(pair, key=pair.get); third = next(p for p in "UVW" if p not in best); ia, ib, ic = ("UVW".index(p) for p in best + third)
ea, eb = P[best[0]]["ends"], P[best[1]]["ends"][::-1 if cross[best] else 1]
E3 = np.array([[*np.linalg.solve(A[[ia, ib]], [ea[e, 1], eb[e, 1]]), 0.5 * (ea[e, 0] + eb[e, 0])] for e in (0, 1)]); L3 = np.linalg.norm(E3[0] - E3[1]); pred = np.column_stack([E3[:, 2], E3[:, :2] @ A[ic]])
res = min(np.linalg.norm(pred - P[third]["ends"][s], axis=1).mean() for s in (slice(None), slice(None, None, -1))); Q = sum(P[p]["Q"] for p in "UVW"); avg = 0.5 * (P[best[0]]["L"] + P[best[1]]["L"])
for name, mine, tol in [("clusterTotalCharge", Q, 1e-3 * Q), ("endpointDist3D", L3, 0.05), ("avgEndpointDist", avg, 1e-3), ("thirdPlaneResidual", res, 0.05)] + [("litPixels" + p, P[p]["n"], 0) for p in "UVW"] + [("endpointDist2D_" + p, P[p]["L"], 1e-3) for p in "UVW"]:
    print("%-22s here %12.3f  stored %12.3f" % (name, mine, R[name])); assert abs(mine - R[name]) <= tol, name

# ---------------------------------------------------------------- the picture: layout in pixels of a 1900 px wide browser window
W, SIDE, GAP, HEAD = 1900, 360, 8, 52; PH = [340, 340, 340, 370, 440]; H = HEAD + GAP + sum(PH) + GAP * len(PH); PW = (W - SIDE - 5 * GAP) / 3
fig = plt.figure(figsize=(W / 100, H / 100), facecolor=BG); bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, W); bg.set_ylim(H, 0); bg.axis("off")
box = lambda x, y, w, h, fc="white", ec=BORDER, **k: bg.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=0.8, **k))
txt = lambda x, y, s, size=10, **k: bg.text(x, y, s, fontsize=size, va=k.pop("va", "top"), **k)
top = lambda row: HEAD + GAP + sum(PH[:row]) + GAP * row; left = lambda c: GAP + c * (PW + GAP)
box(-2, -2, W + 4, HEAD); txt(14, HEAD / 2, "TPC Web GUI", 12.5, va="center", fontweight="bold"); xx = 136
for cap, val, w, act in (("MODE", "PREFILTER", 92, 0), ("DATA SET ▾", "CoBo0_AsAd*_2026-08-20T07:15:26.248_0000.graw" if run == 20260820071526 else str(run), 350, 1), ("EVENT ID.", str(ev), 70, 1), ("RUN", str(run), 118, 1), ("PRESSURE", "110 mbar", 76, 0)):
    bg.add_patch(FancyBboxPatch((xx, 8), w, 35, boxstyle="round,pad=0,rounding_size=%d" % (3 if act else 0.1), fc="white", ec="#9a9ad0" if act else BORDER, lw=0.8))
    txt(xx + 7, 11.5, cap, 7, color=MUTED); txt(xx + 7, 24, val, 9.5, color="#c00000" if cap == "MODE" else TEXT, fontweight="bold" if cap == "MODE" else "normal", family="DejaVu Sans Mono" if "DATA" in cap else None) if "DATA" not in cap else txt(xx + 7, 25, val, 8, family="DejaVu Sans Mono"); xx += w + 6
txt(xx + 6, HEAD / 2, "●", 9, va="center", color="#2a9d2a"); txt(W - 16, HEAD / 2, "Jak działa prefilter: jedno zdarzenie, 5 kroków", 13, va="center", ha="right", fontweight="bold")


def panel(row, col, xt, yt, l=60, rr=84, tt=16, b=48, cols=1):
    x, y, w, h = left(col), top(row), PW * cols + GAP * (cols - 1), PH[row]; box(x, y, w, h)
    ax = fig.add_axes([(x + l) / W, 1 - (y + h - b) / H, (w - l - rr) / W, (h - tt - b) / H]); ax.set_xlabel(xt, fontsize=10); ax.set_ylabel(yt, fontsize=10, labelpad=2); ax.tick_params(labelsize=8.5, direction="out", length=4, color="#444"); return ax


def heat(row, col, p, z, log, zoom=None):
    ax = panel(row, col, "Time [mm]", p + " [mm]"); ax.set_facecolor(FRAME); norm = LogNorm(1, 10 ** np.ceil(np.log10(P[p]["z"].max()))) if log else Normalize(0, z.max())
    m = ax.pcolormesh(P[p]["xe"], P[p]["ye"], np.ma.masked_less_equal(z, 0).T, cmap=CM, norm=norm, rasterized=True); q = ax.get_position(); c = fig.colorbar(m, cax=fig.add_axes([q.x1 + 10 / W, q.y0, 12 / W, q.height])); c.set_label("Charge/bin [arb. units]", fontsize=8.5); c.ax.tick_params(labelsize=8); c.outline.set_linewidth(0.5)
    if zoom is not None: ax.set_xlim(*zoom[0]); ax.set_ylim(*zoom[1])
    return ax


info = lambda ax, s, x=0.02, y=0.97, **k: ax.text(x, y, s, transform=ax.transAxes, va="top", fontsize=10, bbox=dict(fc="white", ec="none", alpha=0.85, pad=3), **k)
ENDS = lambda ax, e, **k: [ax.plot(*e[m], "o", ms=9, mfc=f, mec=g, mew=1.4, ls="none", zorder=6, **k) for m, f, g in ((0, "white", "black"), (1, "black", "white"))]


def side(row, num, title, color, lines, checks=()):
    x, y, h = W - SIDE - GAP, top(row), PH[row]; box(x, y, SIDE, h); bg.add_patch(FancyBboxPatch((x + 10, y + 10), SIDE - 20, 34, boxstyle="round,pad=0,rounding_size=3", fc=color, ec="#9a9ad0", lw=0.8)); txt(x + SIDE / 2, y + 27, "%d. %s" % (num, title), 12, va="center", ha="center", fontweight="bold", color="white" if color == COND else TEXT)
    yy = y + 58
    for s in lines:
        for i, l in enumerate(textwrap.wrap(s, 46)): txt(x + 14, yy, l, 10.5, gid="description"); yy += 19
        yy += 8
    for on, s in checks: bg.add_patch(FancyBboxPatch((x + 15, yy), 12, 12, boxstyle="round,pad=0,rounding_size=2", fc="#1a73e8" if on else "white", ec="#767676", lw=0.8)); on and bg.plot([x + 17.5, x + 20, x + 24.5], [yy + 6, yy + 9, yy + 3], color="white", lw=1.5); txt(x + 34, yy - 1, s, 10); yy += 20
    assert yy < y + h, (num, yy - y - h)


AX2 = {}
for c, p in enumerate("UVW"):
    D = P[p]; heat(0, c, p, D["z"], True); AX2[p] = heat(1, c, p, D["above"], True); info(AX2[p], "próg = %s + 2,6 · %s = %s ADC\nzostaje %s z %s pikseli" % (pl(D["mean"], 1), pl(D["sd"], 1), pl(D["thr"], 1), nn(D["nAbove"]), nn(D["z"].size)))
    info(heat(2, c, p, D["clean"], True), "wyspy powyżej 8%%: %d, zostaje największa\n%s pikseli, usunięte: %s" % (D["islands"], nn(D["n"]), nn(D["nAbove"] - D["n"])))
    e = D["ends"]; m = e.mean(0); s = max(np.ptp(e[:, 0]) * 0.5 + 9, 24); u = max(np.ptp(e[:, 1]) * 0.5 + 11, 24); ax = heat(3, c, p, D["clean"], False, ((m[0] - s, m[0] + s), (m[1] - u, m[1] + u * 1.35)))
    lost = np.argwhere((D["above"] > 0) & (D["clean"] == 0)); D["lost"] = len(lost)
    if len(lost): low = (D["above"][D["above"] > 0] <= FR * D["top"]).sum(); print(p, "above the threshold but removed in step 3:", len(lost), "| of these below 8%% of the maximum (%.0f ADC): %d, in a smaller island: %d" % (FR * D["top"], low, len(lost) - low))
    if len(lost): AX2[p].plot(0.5 * (D["xe"][1:] + D["xe"][:-1])[lost[:, 0]], 0.5 * (D["ye"][1:] + D["ye"][:-1])[lost[:, 1]], "s", ms=2.6, mfc="red", mec="none", zorder=5)
    ax.plot(*e.T, color="red", lw=1.6, zorder=5); ENDS(ax, e); info(ax, "długość 2D = %s mm\nładunek = %s ADC" % (pl(D["L"]), nn(D["Q"])))
side(0, 1, "Surowe zdarzenie", NAV, ["Three projections of the same track: U, V and W strips against time (in mm).", "The pedestal is already subtracted. Outside the track there are weak signals and noise, 10–100 times weaker than the track.", "The pre-filter does not use the TPCReco filters or reconstruction."], [(True, "Z logscale (kroki 1–3)"), (False, "Manual reco")])
side(1, 2, "Próg: średnia + 2,6σ", RECO, ["The mean and the standard deviation σ of all pixels from time bin 11 on are computed for each plane separately.", "Pixels below the threshold are set to zero. The noise disappears; the track stays, sometimes with a few pixels around it.", "Red: pixels above the threshold that step 3 will remove."])
side(2, 3, "Największa wyspa", RECO, ["Pixels above 8% of the maximum are kept. Those that share a side form an island.", "Only the island with the most pixels goes on. The rest is removed."])
side(3, 4, "Dwa najdalsze piksele", RECO, ["The two most distant pixels of the clean island are found. They are the ends of the 2D track (white and black point).", "There is no vertex, no fit and no split into α and ¹²C.", "The picture is zoomed in, the charge scale is linear."], [(False, "Z logscale"), (True, "Auto zoom")])
side(4, 5, "Para płaszczyzn i 3D", COND, ["The ends of a track have the same times in every plane. The pair that agrees best wins: here %s." % best, "The strips of this pair cross at two points: X and Y of the ends. Z is the mean time.", "The third plane (%s) checks the result. When the times do not settle which ends to connect (difference below 7 mm), it decides." % third, "Finally two cuts: charge > 180 000 ADC and mean 2D length of the selected pair > 12 mm."])

ax = panel(4, 0, "Time [mm]", "", l=40, rr=20, tt=50); txt(left(0) + PW / 2, top(4) + 16, "Czasy końców w trzech płaszczyznach", 11, ha="center"); at = [P[p]["ends"][:, 0] for p in "UVW"]; lo, hi = np.min(at), np.max(at)
for i, p in enumerate("UVW"): y = 2 - i; ax.plot(P[p]["ends"][:, 0], [y, y], color=PC[p], lw=5 if p in best else 2, alpha=1 if p in best else 0.6, solid_capstyle="butt"); ENDS(ax, np.column_stack([P[p]["ends"][:, 0], [y, y]])); [ax.text(v, y + 0.17, pl(v), ha="center", fontsize=9.5) for v in P[p]["ends"][:, 0]]
[ax.axvline(v, color="#888", lw=1, ls=":", zorder=0) for v in E3[:, 2]]; ax.set_yticks([2, 1, 0], "UVW"); [l.set_color(PC[l.get_text()]) or l.set_fontweight("bold") or l.set_fontsize(12) for l in ax.get_yticklabels()]; ax.set_xlim(lo - 6, hi + 6)
ax.set_ylim(-1.75, 2.5)
ax.text(0.03, 0.235, "Niezgodność czasów końców:", transform=ax.transAxes, fontsize=9.5, color=MUTED)
for i, k in enumerate(pair): ax.text(0.03, 0.17 - 0.062 * i, "%s: %s mm%s" % (k, pl(pair[k], 2), "   ← najlepsza para" if k == best else ""), transform=ax.transAxes, fontsize=9.5, fontweight="bold" if k == best else "normal")

ax = panel(4, 1, "x [mm]", "y [mm]", rr=20, tt=50); txt(left(1) + PW / 2, top(4) + 16, "Track projection on the readout plane", 11, ha="center"); ax.set_aspect("equal", adjustable="datalim"); c0 = E3[:, :2].mean(0); s = 0.5 * np.ptp(E3[:, :2], axis=0).max() + 14
for p, e in ((best[0], ea), (best[1], eb), (third, None)):
    k = "UVW".index(p); n = A[k]; dirn = np.array([-n[1], n[0]])
    for m in (0, 1): v = e[m, 1] if e is not None else pred[m, 1] + 0 if False else (e[m, 1] if e is not None else sorted(P[p]["ends"][:, 1], key=lambda q: abs(q - pred[m, 1]))[0]); o = n * v; b0 = (c0 - o) @ dirn; q = o[None] + np.outer([b0 - 400, b0 + 400], dirn); ax.plot(*q.T, color=PC[p], lw=1.6 if e is not None else 1.2, ls="-" if e is not None else "--", label=("paski " + p + ("" if e is not None else " (kontrola)")) if m == 0 else None)
ax.plot(*E3[:, :2].T, color="red", lw=2.4, zorder=5); ENDS(ax, E3[:, :2]); ax.set_ylim(c0[1] - s, c0[1] + s); wx = s * (PW - 80) / (PH[4] - 98); ax.set_xlim(c0[0] - wx, c0[0] + wx); ax.legend(loc="upper right", fontsize=9, framealpha=0.85, edgecolor="#888", fancybox=False)

x, y = left(2), top(4); box(x, y, PW, PH[4], "#1e1e1e", "black"); ok = Q > 180e3 and avg > 12; dt = R["pairingTimeGap"]
G, Y, C_, N = "#4ec94e", "#e5e510", "#29b8db", "#e6e6e6"
L = [("Run %d, chunk %d, event %d" % (run, chunk, ev), C_), ("", N), ("[prefilter] próg 2,6σ, wyspa 8%, od próbki 11", N)] + [("  %s: %4d pikseli, długość 2D %5s mm" % (p, P[p]["n"], pl(P[p]["L"])), N) for p in "UVW"] + [("", N), ("Wybrana para:        %s (%s mm)" % (best, pl(pair[best], 2)), Y), ("Koniec 1 (x,y,z):    %s mm" % "  ".join("%6s" % pl(v) for v in E3[0]), N), ("Koniec 2 (x,y,z):    %s mm" % "  ".join("%6s" % pl(v) for v in E3[1]), N), ("Długość 3D:          %s mm" % pl(L3), Y), ("Odchyłka w %s:        %s mm" % (third, pl(res, 2)), N), ("", N),
     ("Cluster charge:      %s ADC > 180 000   %s" % (nn(Q), "OK" if Q > 180e3 else "NIE"), G if Q > 180e3 else "#f14c4c"), ("avgEndpointDist:     %s mm > 12           %s" % (pl(avg), "OK" if avg > 12 else "NIE"), G if avg > 12 else "#f14c4c"), ("Zdarzenie %s" % ("przechodzi cięcia" if ok else "odrzucone"), G if ok else "#f14c4c")]
for i, (s, c) in enumerate(L): txt(x + 14, y + 16 + 25.5 * i, s, 10, color=c, family="DejaVu Sans Mono")
english(fig); fig.savefig(out, dpi=200, facecolor=BG); print(out, "best pair", best, "gap", dt)
