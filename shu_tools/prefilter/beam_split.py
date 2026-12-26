#!/usr/bin/env python3
"""Distributions after the border cut and its two parts, in_beam and out_beam (beam_cut.py).
Cuts before: Cluster charge > 180 000 ADC, avgEndpointDist > 12 mm, border 3 mm.
Usage: beam_split.py DATA_prefilter.root MC_DIR OUTDIR [NO_BEAM_prefilter.root] [--zcut[=LO,HI]]     (--zcut: also Z of both endpoints in [-46.2, +46.2] mm and |delta Z| < 98 mm)
OUTDIR/{border_cut,in_beam,out_beam}/ : png/{lin,log}, histograms.root, prefilter.root, events.txt;  OUTDIR/comparison/, distributions_{lin,log}.pdf, numbers.json"""
import json, os, sys
ZARG = [x for x in sys.argv if x.startswith("--zcut")]; ZCUT = bool(ZARG); sys.argv = [x for x in sys.argv if x not in ZARG]; NB = sys.argv[4] if len(sys.argv) > 4 else None; sys.argv = sys.argv[:4]
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "../report")]
from slides_826 import *
from border_cut import inside, outline, edge_distance, MARGIN
from beam_cut import in_beam, z_window, delta_z, YMIN, YMAX, ZMIN, ZMAX, DZMAX
from matplotlib.backends.backend_pdf import PdfPages
if ZCUT and "=" in ZARG[0]: ZMIN, ZMAX = map(float, ZARG[0].split("=")[1].split(","))      # test values
SETS = {"border_cut": ("all after the border cut", "#6b6b6b"), "in_beam": ("in_beam", "#2a78d6"), "out_beam": ("out_beam", "#eb6834")}
VAR = {"L3": ("total length, endpointDist3D [mm]", np.arange(0, 201, 2)), "L2": ("total length 2D = sum of U, V, W [mm]", np.arange(0, 501, 5)), "avgEndpointDist": ("avgEndpointDist [mm]", np.arange(0, 181, 2)),
       "Q": ("Cluster total charge [10⁵ ADC]", np.arange(0, 30.01, 0.3)), "max": ("max charge (highest pixel in U, V, W) [ADC]", np.arange(0, 6001, 60)), "maxT": ("Cluster max charge (time bin) [10³ ADC]", np.arange(0, 100.1, 1)),
       "dqdx": ("Cluster total charge / length [10³ ADC/mm]", np.arange(0, 60.1, 0.6)), "w": ("width sumDxDQ_norm [mm]", np.arange(0.4, 3.01, 0.03)), "thirdPlaneResidual": ("thirdPlaneResidual [mm]", np.arange(0, 8.01, 0.1)),
       "dz": ("|ΔZ| between the endpoints [mm]", np.arange(0, 101, 1)), "cosBeam": ("|cos| of the angle to the beam axis", np.arange(0, 1.001, 0.02)), "ymid": ("Y$_{DET}$ of the track middle [mm]", np.arange(-100, 101, 2)),
       "zlo": ("Z$_{DET}$ of endpoint 1 (earlier) [mm]", np.arange(-55, 56, 1)), "zhi": ("Z$_{DET}$ of endpoint 2 (later) [mm]", np.arange(-55, 56, 1)), "dzs": ("ΔZ$_{DET}$, end with the larger X − end with the smaller X [mm]", np.arange(-110, 111, 2)), "xmid": ("X$_{DET}$ of the track middle [mm]", np.arange(-170, 171, 4))}
MAPS = (("L3", "Q", (0, 200), (0, 30)), ("L3", "max", (0, 200), (0, 6000)), ("Q", "max", (0, 30), (0, 6000)), ("L2", "Q", (0, 500), (0, 30)), ("L3", "cosBeam", (0, 200), (0, 1)), ("L3", "dqdx", (0, 200), (0, 60)))
BAND = "[−%g, +%g]" % (-YMIN, YMAX); HEAD = "8.26 MeV, charge > 180 000 ADC, avgEndpointDist > 12 mm, border %g mm" % MARGIN + (", Z = [−%g, +%g] mm" % (-ZMIN, ZMAX) if ZCUT else "")
PAGE1, PAGE2 = ("L3", "L2", "avgEndpointDist", "Q", "max", "maxT", "dqdx", "w", "thirdPlaneResidual"), ("dz", "cosBeam", "xmid", "ymid", "zlo", "zhi")


def extra(t, path):
    t["maxT"] = uproot.open(path)["prefilter/maxChargeTime"].array(library="np") / 1e3; t["zlo"], t["zhi"] = np.minimum(t["endpoint1_z"], t["endpoint2_z"]), np.maximum(t["endpoint1_z"], t["endpoint2_z"])
    with np.errstate(invalid="ignore", divide="ignore"): t["dqdx"] = 100 * t["Q"] / t["L3"]
    t["dzs"] = delta_z(t); b0 = t["cut2"] & inside(t); b = b0 & z_window(t, ZMIN, ZMAX) & (abs(t["dzs"]) < DZMAX) if ZCUT else b0; t["before_z"] = b0; i = in_beam(t); t["sets"] = {"border_cut": b, "in_beam": b & i, "out_beam": b & ~i}; return t


def sample(k): p = MCD + "full/%s/all_events/prefilter.root" % k; return extra(add(M.mc("full", k, False)), p)
def panel(r, c, size): f, a = plt.subplots(r, c, figsize=size, layout="constrained"); return f, a.ravel()


def oned(a, sets, v, log, norm=False):
    lab, b = VAR[v]; top = 0
    for name, x, col in sets:
        h = np.histogram(x, b)[0].astype(float); out = len(x) - h.sum(); h = h / len(x) if norm else h; top = max(top, h.max()); a.stairs(h, b, color=col, lw=1.4, label=name); len(sets) == 1 and a.stairs(h, b, fill=True, color=col, alpha=0.25)
    a.set_xlim(b[0], b[-1]); a.set_xlabel(lab); a.set_ylabel("fraction of events" if norm else "events"); log and a.set_yscale("log"); a.set_ylim((top * 1e-4 if norm else 0.7) if log else 0, top * (2.5 if log else 1.12))
    if len(sets) == 1: a.text(0.985, 0.97, "median %.4g%s" % (np.median(sets[0][1]), "\n%s outside the axis" % num(out) if out else ""), transform=a.transAxes, ha="right", va="top", fontsize=8.5, color="#555555", bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.5))


def area(a, band=True):
    p = outline(); a.plot(*np.vstack([p, p[:1]]).T, color=INK, lw=1.2); x, y = np.meshgrid(np.linspace(-170, 170, 681), np.linspace(-103, 103, 413)); a.contour(x, y, edge_distance(x.ravel(), y.ravel()).reshape(x.shape), [MARGIN], colors=CUT, linewidths=1.1)
    if band: [a.axhline(v, color="#1baf7a", lw=1.2, ls="--") for v in (YMIN, YMAX)]
    a.set_aspect("equal"); a.set_xlim(-180, 180); a.set_ylim(-110, 110); a.set_xlabel("X$_{DET}$ [mm]"); a.set_ylabel("Y$_{DET}$ [mm]")


if __name__ == "__main__":
    d = extra(data(DATA), DATA); S = d["sets"]
    with ProcessPoolExecutor(4) as p: SS = dict(zip(K4, p.map(sample, K4)))
    N = dict(band=[YMIN, YMAX], margin=MARGIN, data={k: int(m.sum()) for k, m in S.items()}, mc={k: {q: int(m.sum()) for q, m in t["sets"].items()} for k, t in SS.items()}, median={k: {v: float(np.median(d[v][m])) for v in VAR} for k, m in S.items()})
    q0 = d["before_z"]; zs = np.array([d["zlo"], d["zhi"]]); N["z_steps"] = dict(before=int(q0.sum()), low=int((q0 & (zs[0] < ZMIN)).sum()), high=int((q0 & (zs[1] > ZMAX)).sum()), dz_alone=int((q0 & (abs(d["dzs"]) >= DZMAX)).sum()), dz_after_z=int((q0 & z_window(d, ZMIN, ZMAX) & (abs(d["dzs"]) >= DZMAX)).sum()), max_dz=float(abs(d["dzs"][q0]).max()), last={"%.2f" % v: int(c) for v, c in zip(*np.unique(d["zhi"][q0 & (d["zhi"] > 48)].round(2), return_counts=True))})
    N["regions"] = {k: {"%g-%g" % r: int((m & (d["L3"] >= r[0]) & (d["L3"] < r[1])).sum()) for r in ((0, 30), (30, 45), (45, 50), (50, 70), (70, 90), (90, 130), (130, 1000))} for k, m in S.items()}; N["late_Z48"] = {k: int((m & (d["zhi"] > 48.2)).sum()) for k, m in S.items()}
    h = lambda m, a, b: ((d["L3"][m] >= a) & (d["L3"][m] < b)).sum(); N["peaks"] = {k: float(h(m, 53, 55) + h(m, 58, 60) - 2.0 * h(m, 55.5, 57.5)) for k, m in S.items()}
    if NB: b = extra(data(NB), NB); N["no_beam"] = {k: int(m.sum()) for k, m in b["sets"].items()}; N["no_beam_L50_70"] = {k: int((m & (b["L3"] >= 50) & (b["L3"] < 70)).sum()) for k, m in b["sets"].items()}
    pdf = {s: PdfPages("%s/distributions_%s.pdf" % (DEST, s)) for s in ("lin", "log")}
    def keep(f, folder, scale, name): q = "%s/%s/png/%s" % (DEST, folder, scale); os.makedirs(q, exist_ok=True); f.savefig(q + "/%s.png" % name, dpi=150); pdf[scale].savefig(f, dpi=150); plt.close(f)
    raw = uproot.open(DATA)["prefilter"].arrays(library="np"); head = HEAD; two = ("in_beam", "out_beam")
    title = {k: "%s  |  %s: %s events" % (head, {"border_cut": "all", "in_beam": "in_beam (track crosses Y = %s mm)" % BAND, "out_beam": "out_beam (track does not cross Y = %s mm)" % BAND}[k], num(S[k].sum())) for k in S}
    for sc in ("lin", "log"):
        log = sc == "log"; ov = lambda: [("%s: %s" % (k, num(S[k].sum())), S[k], SETS[k][1]) for k in two]
        f, a = panel(1, 3, (15.5, 3.4))      # how the data are split
        for x, k in zip(a, S): X = np.concatenate([d["endpoint%d_x" % e][S[k]] for e in (1, 2)]); Y = np.concatenate([d["endpoint%d_y" % e][S[k]] for e in (1, 2)]); image(f, x, X, Y, (180, 110), ((-180, 180), (-110, 110)), log=log); area(x); x.set_title("Endpoints 1 and 2, %s: %s events" % (SETS[k][0], num(S[k].sum())), loc="left")
        f.suptitle(head + "  |  green: beam band Y = %s mm, red: border cut" % BAND, x=0.01, ha="left"); keep(f, "comparison", sc, "01_split_endpoints_XY")
        for i, (vs, shape) in enumerate(((PAGE1, (3, 3)), (PAGE2, (2, 3)))):
            for norm in (False, True):
                f, a = panel(*shape, (15.5, 3.7 * shape[0])); [oned(x, [(n_, d[v][m], c) for n_, m, c in ov()], v, log, norm) for x, v in zip(a, vs)]; a[0].legend(fontsize=9); f.suptitle(head + ("  |  every distribution has the sum 1" if norm else "  |  number of events"), x=0.01, ha="left"); keep(f, "comparison", sc, "0%d_in_vs_out_%s_%d" % (3 if norm else 2, "shape" if norm else "events", i + 1))
        for k, m in S.items():
            for i, (vs, shape) in enumerate(((PAGE1, (3, 3)), (PAGE2, (2, 3)))): f, a = panel(*shape, (15.5, 3.7 * shape[0])); [oned(x, [(k, d[v][m], SETS[k][1])], v, log) for x, v in zip(a, vs)]; f.suptitle(title[k], x=0.01, ha="left"); keep(f, k, sc, "0%d_distributions" % (i + 1))
            f, a = panel(2, 3, (15.5, 9))
            for x, (u, v, lu, lv) in zip(a, MAPS):
                out = image(f, x, d[u][m], d[v][m], 150, (lu, lv), log=log); x.set_xlabel(VAR[u][0]); x.set_ylabel(VAR[v][0])
                if out: x.set_title("%s outside the axes" % num(out), loc="right", fontsize=8, color="#666666")
            f.suptitle(title[k], x=0.01, ha="left"); keep(f, k, sc, "03_charge_length_maps")
        # delta Z and Z with the limits, before and after the Z cut
        f, a = panel(1, 3, (15.5, 4.4)); i = in_beam(d); B0 = {"in_beam": d["before_z"] & i, "out_beam": d["before_z"] & ~i}
        for x, v, lim in zip(a, ("dzs", "zlo", "zhi"), ((-DZMAX, DZMAX), (ZMIN,), (ZMAX,))): oned(x, [("%s: %s" % (k, num(m.sum())), d[v][m], SETS[k][1]) for k, m in B0.items()], v, log); [x.axvline(q, color=INK, lw=1.3, ls="--") for q in lim]
        a[0].legend(fontsize=9, loc="upper center"); f.suptitle("Before the Z cut  |  dashed: |ΔZ| = %g mm, Z = −%g and +%g mm" % (DZMAX, -ZMIN, ZMAX), x=0.01, ha="left"); keep(f, "comparison", sc, "04_deltaZ_Z_limits")
        if ZCUT: f, a = panel(1, 3, (15.5, 4.4)); [oned(x, ov1, v, log) for x, v in zip(a, ("dzs", "zlo", "zhi")) for ov1 in [[(n_, d[v][m], c) for n_, m, c in ov()]]]; a[0].legend(fontsize=9, loc="upper center"); f.suptitle(head + ", |ΔZ| < %g mm" % DZMAX, x=0.01, ha="left"); keep(f, "comparison", sc, "05_deltaZ_after")
        # length against charge, large
        f, a = panel(2, 2, (13.5, 10.5))
        for r, k in enumerate(two):
            for x, (v, lv) in zip(a[2 * r:], (("Q", (0, 30)), ("max", (0, 6000)))): image(f, x, d["L3"][S[k]], d[v][S[k]], 160, ((0, 200), lv), log=log); x.set_xlabel(VAR["L3"][0]); x.set_ylabel(VAR[v][0]); x.set_title("%s: %s events" % (k, num(S[k].sum())), loc="left")
        f.suptitle(head, x=0.01, ha="left"); keep(f, "comparison", sc, "06_length_vs_charge_and_max_charge")
    [p.close() for p in pdf.values()]
    for k, m in S.items():
        q = "%s/%s" % (DEST, k)
        with uproot.recreate(q + "/histograms.root") as o:
            for v, (_, b) in VAR.items(): o[v] = np.histogram(d[v][m], b)
            for u, v, lu, lv in MAPS: o["%s_vs_%s" % (v, u)] = np.histogram2d(d[u][m], d[v][m], 150, (lu, lv))
        with uproot.recreate(q + "/prefilter.root") as o: o["prefilter"] = {c: x[m] for c, x in raw.items() if x.dtype != object}
        np.savetxt(q + "/events.txt", np.column_stack([raw[c][m] for c in ("run", "chunk", "eventID")]).astype(np.int64), fmt="%d", header="run chunk eventID")
    json.dump(N, open(DEST + "/numbers.json", "w"), indent=1); print(json.dumps(N))
