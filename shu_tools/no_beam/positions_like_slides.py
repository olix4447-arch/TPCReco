#!/usr/bin/env python3
"""XY and Z distributions of the no-beam data drawn as in the presentation Shuanalysis985MeV_23.11.2026 (slides 13-23): Vertex, Alpha, Ion.
Usage: positions_like_slides.py NO_BEAM_DIR GROUP OUTDIR      reads NO_BEAM_DIR/{shu,tpcReco}/<RUN>-<CHUNK>.root and runs.txt
Output: OUTDIR/<algorithm>/*.png, OUTDIR/<group>_positions.root, OUTDIR/<group>_rozklady_XY_Z.pdf, OUTDIR/numbers.json
Cuts of the presentation: Cluster total charge > 300 000 ADC, border 5 mm (vertex and both ends), Z after time bin 25 and 2 mm before the end of the time window, |dZ alpha| < 91.1 mm; no cut on the vertex X and Y."""
import json, os, sys
import numpy as np, uproot, ROOT
from matplotlib.path import Path
base, group, out = sys.argv[1:4]; ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kWarning; st = ROOT.gStyle
st.SetPalette(ROOT.kBird); st.SetNumberContours(20); st.SetOptStat("emr"); st.SetPadTickX(1); st.SetPadTickY(1); st.SetTitleBorderSize(0); st.SetTitleFillColor(0); st.SetTitleFont(42, ""); st.SetTitleFontSize(0.055); st.SetStatY(0.905); st.SetStatX(0.985); st.SetStatW(0.21); st.SetStatH(0.15); st.SetHistLineColor(ROOT.kBlue + 2)
AREA = np.loadtxt("/home/jovyan/HIgS_analysis/shu_output/all_E826_110/active_area.txt"); OUTER, INNER = (AREA[AREA[:, 0] == m][:, 1:] for m in (0, 5)); CHARGE = 300e3
RUNS = [l.split() for l in open(base + "/runs.txt") if l.split()[0] == group]
COND = [("p = 110 mbar, 1470 V", 0.4921, ROOT.kBlue + 1), ("p = 131 mbar, 1568 V", 0.445, ROOT.kRed + 1), ("p = 131 mbar, 1372 V", 0.390, ROOT.kGreen + 2)]
P = {"Vertex": "Vtx", "Alpha": "AlphaEnd", "Ion": "CarbonEnd"}


def load(a):
    d = {k: [] for k in ("Q", "v", "type", "length") + tuple(p + c for p in P for c in "XYZ")}
    for r in RUNS:
        f = uproot.open("%s/%s/%s-%s.root" % (base, a, r[1], r[2]))["trackTree"]; t = f["track"].array(library="np"); d["type"].append(t["eventType"]); d["length"].append(t["length"]); d["v"].append(np.full(len(t), float(r[5])))
        d["Q"].append(f["shu"].array(library="np")["cluster_total_charge"] if a == "shu" else t["charge"])
        for p, k in P.items(): [d[p + c].append(t[c.lower() + k]) for c in "XYZ"]
    return {k: np.concatenate(v).astype(float) for k, v in d.items()}


inside = lambda d, p, poly: Path(poly).contains_points(np.column_stack([d[p + "X"], d[p + "Y"]]))
F = ROOT.TFile(out + "/%s_positions.root" % group, "RECREATE"); PDF = out + "/%s_rozklady_XY_Z.pdf" % group; KEEP = []; NUM = {}; FIRST = [True]


def h1(name, title, x, n, lo, hi):
    F.cd(); h = ROOT.TH1D(name, title, n, lo, hi); [h.Fill(v) for v in x]; h.Write(); KEEP.append(h); h.GetXaxis().SetTitleOffset(1.15); h.GetYaxis().SetTitleOffset(1.35); h.SetLineWidth(2); return h


def h2(name, title, x, y):
    F.cd(); h = ROOT.TH2D(name, title + ";X Det [mm];Y Det [mm]", 170, -170, 170, 140, -140, 140); [h.Fill(a, b) for a, b in zip(x, y)]; h.Write(); KEEP.append(h); h.SetStats(1); h.GetYaxis().SetTitleOffset(1.25); return h


def poly(p, color, w):
    q = np.vstack([p, p[:1]]); g = ROOT.TGraph(len(q), q[:, 0].copy(), q[:, 1].copy()); g.SetLineColor(color); g.SetLineWidth(w); KEEP.append(g); g.Draw("L same")


def line(x, y, color, style=1): l = ROOT.TLine(x, 0, x, y); l.SetLineColor(color); l.SetLineStyle(style); l.SetLineWidth(2); KEEP.append(l); l.Draw(); return l


def page(title, nx, ny, name, w=1650, hh=520):
    c = ROOT.TCanvas("c%d" % len(KEEP), "", w, 90 + hh * ny); KEEP.append(c); head = ROOT.TPad("h", "", 0, 1 - 90 / (90 + hh * ny), 1, 1); head.SetFillColor(ROOT.TColor.GetColor("#30394d")); head.Draw(); body = ROOT.TPad("b", "", 0, 0, 1, 1 - 90 / (90 + hh * ny)); body.Draw(); head.cd()
    t = ROOT.TLatex(0.5, 0.5, title); t.SetTextAlign(22); t.SetTextColor(0); t.SetTextFont(132); t.SetTextSize(0.44); t.Draw(); KEEP.extend((head, body, t)); body.Divide(nx, ny, 0.002, 0.002); [(body.cd(i + 1), ROOT.gPad.SetLeftMargin(0.15 if name == "Z" else 0.12), ROOT.gPad.SetRightMargin(0.13 if name.startswith("XY") else 0.04), ROOT.gPad.SetBottomMargin(0.12), ROOT.gPad.SetTopMargin(0.1)) for i in range(nx * ny)]; return c, body


def done(c, a, name): c.SaveAs("%s/%s/%s.png" % (out, a, name)); c.Print(PDF + ("(" if FIRST[0] else "")); FIRST[0] = False


def xy(a, d, rows, title, name, points=("Vertex", "Alpha", "Ion"), names=None):
    c, b = page(title, len(points), len(rows), name)
    for i, (lab, m) in enumerate(rows):
        for j, p in enumerate(points):
            b.cd(i * len(points) + j + 1); h = h2("%s_%s_%d_%s" % (a, name, i, p), "%s XY Position%s" % ((names or points)[j], ", " + lab if len(rows) > 1 else ""), d[p + "X"][m], d[p + "Y"][m]); h.Draw("colz"); poly(OUTER, ROOT.kBlack, 1); poly(INNER, ROOT.kRed, 2)
            ROOT.gPad.Update(); s = h.FindObject("stats"); s and (s.SetX1NDC(0.655), s.SetX2NDC(0.87), s.SetY1NDC(0.76), s.SetY2NDC(0.94), s.SetFillStyle(1001), s.SetFillColor(0), s.Draw()); ROOT.gPad.Modified()
    done(c, a, name)


def split(a, d, m, var, title, axis, n, lo, hi, lines=None):
    """one histogram per gas and drift condition (the time window in mm depends on the drift velocity), normalised to 1"""
    hs = []; leg = ROOT.TLegend(0.36, 0.72, 0.955, 0.895); leg.SetTextSize(0.036); KEEP.append(leg)
    for i, (lab, v, col) in enumerate(COND):
        x = var[m & np.isclose(d["v"], v)]; h = h1("%s_%s_%d" % (a, title.replace(" ", "_").replace("#", ""), i), title + ";" + axis + ";Counts / all", x, n, lo, hi); h.SetStats(0); h.GetYaxis().SetTitleOffset(1.9 if "Span" not in title else 1.6); h.SetLineColor(col); len(x) and h.Scale(1 / len(x)); hs.append(h); leg.AddEntry(h, "%s: %d" % (lab, len(x)), "l")
    top = max(h.GetMaximum() for h in hs) * 1.35; hs[0].SetMaximum(top); hs[0].SetMinimum(0); [h.Draw("hist" + (" same" if i else "")) for i, h in enumerate(hs)]; leg.Draw()
    if lines: [line(v, top * 0.72, col, 2) for v, col in lines]


for a, nm in (("shu", "shuAnalysis"), ("tpcReco", "TPCReco (merge_AK)")):
    os.makedirs(out + "/" + a, exist_ok=True); d = load(a); two = d["type"] == 3; q = two & (d["Q"] > CHARGE); border = q & np.logical_and.reduce([inside(d, p, INNER) for p in P]); yc = border & (abs(d["VertexY"]) < 10); xc = yc & (abs(d["VertexX"]) < 90)
    Zs = np.array([d[p + "Z"] for p in P]); zend = (511 / 25.0 - 10.24) * d["v"] * 10 - 2      # 2 mm before the end of the time window
    zc = border & (Zs.min(0) > (25 / 25.0 - 10.24) * d["v"] * 10) & (abs(d["AlphaZ"] - d["VertexZ"]) < 91.1) & (Zs.max(0) < zend)
    NUM[a] = dict(Zcut=int(zc.sum()), Zcut_by_condition=[int((zc & np.isclose(d["v"], v)).sum()) for _, v, _ in COND], all=len(two), alpha_ion=int(two.sum()), charge=int(q.sum()), border=int(border.sum()), vertexY=int(yc.sum()), vertexX=int(xc.sum()), border_by_condition=[int((border & np.isclose(d["v"], v)).sum()) for _, v, _ in COND]); T = "No beam: background, %s - " % nm
    xy(a, d, [("", q)], T + "XY after the charge cut (300 000): %d events" % q.sum(), "XY_1_charge_cut")
    xy(a, d, [("", border)], T + "TPC border cut 5 mm: %d events" % border.sum(), "XY_2_border_cut")
    xy(a, d, [("", zc)], T + "charge, border and Z cuts: %d events" % zc.sum(), "XY_3_Z_cut")
    c, b = page(T + "vertex X and Y", 2, 2, "V")
    for i, (lab, m) in enumerate((("charge cut", q), ("charge and border cuts", border))):
        b.cd(2 * i + 1); h = h1("%s_vertexX_%d" % (a, i), "Vertex X Position, %s;X Det [mm];Counts" % lab, d["VertexX"][m], 85, -170, 170); h.SetMinimum(0); h.SetMaximum(h.GetMaximum() * 1.6); h.Draw("E1"); mx = h.GetMaximum(); l = [line(s * 90, mx * 0.72, ROOT.kRed) for s in (-1, 1)][0]; g = ROOT.TLegend(0.14, 0.8, 0.50, 0.88); g.SetTextSize(0.035); g.AddEntry(l, "X cut of 9.85 MeV: #pm 90 mm", "l"); g.Draw(); KEEP.append(g)
        b.cd(2 * i + 2); h = h1("%s_vertexY_%d" % (a, i), "Vertex Y Position, %s;Y Det [mm];Counts" % lab, d["VertexY"][m], 55, -110, 110); h.SetFillColor(ROOT.TColor.GetColor("#7ec8fa")); h.SetLineColor(ROOT.kBlack); h.SetLineWidth(1); h.SetMaximum(h.GetMaximum() * 1.6); h.Draw("hist"); mx = h.GetMaximum(); l = [line(s * 10, mx * 0.72, ROOT.kRed) for s in (-1, 1)][0]; g = ROOT.TLegend(0.14, 0.8, 0.50, 0.88); g.SetTextSize(0.035); g.AddEntry(l, "beam region: #pm 10 mm", "l"); g.Draw(); KEEP.append(g)
    done(c, a, "XY_4_vertex_X_Y")
    ped = [((25 / 25.0 - 10.24) * v * 10, col) for _, v, col in COND] + [((511 / 25.0 - 10.24) * v * 10 - 2, col) for _, v, col in COND]
    for lab, m, k in (("charge cut", q, 1), ("charge and border cuts", border, 2), ("charge, border and Z cuts", zc, 3)):
        c, b = page(T + "Z after the %s: %d events" % (lab, m.sum()), 3, 1, "Z")
        for j, p in enumerate(P): b.cd(j + 1); split(a, d, m, d[p + "Z"], "%s Z Position%s" % (p, " " * (k - 1)), "Z Det [mm]", {1: 55, 2: 28, 3: 28}[k], -55, 55, ped)
        done(c, a, "Z_%d_positions_%s" % (k, {1: "charge_cut", 2: "border_cut", 3: "Z_cut"}[k]))
    c, b = page(T + "Z span of the #alpha track", 2, 1, "Z")
    for j, (lab, m) in enumerate((("charge cut", q), ("charge and border cuts", border))): b.cd(j + 1); split(a, d, m, d["AlphaZ"] - d["VertexZ"], "#Delta Z_{#alpha} Span, %s" % lab, "#Delta Z det [mm]", 90 if j == 0 else 45, -135, 135, [(-98, ROOT.kRed), (98, ROOT.kRed)])
    done(c, a, "Z_4_deltaZ_alpha_span")
    if a == "tpcReco":
        one = np.isin(d["type"], (0, 1)) & (d["length"] > 0) & (d["Q"] > CHARGE); NUM[a]["one_track"] = int((np.isin(d["type"], (0, 1)) & (d["length"] > 0)).sum()); NUM[a]["one_track_charge"] = int(one.sum()); xy(a, d, [("", one)], T + "one track only (no #alpha + ion), charge cut: %d events" % one.sum(), "XY_5_one_track", ("Vertex", "Alpha"), ("Track start", "Track end"))
    # numbers for the text
    o = lambda m, p: float((~inside(d, p, INNER))[m].mean()); NUM[a]["outside_5mm_after_charge"] = {p: round(o(q, p), 3) for p in P}; NUM[a]["vertexY_within10_after_charge"] = round(float((abs(d["VertexY"][q]) < 10).mean()), 3); NUM[a]["vertexY_within10_after_border"] = round(float((abs(d["VertexY"][border]) < 10).mean()), 3); NUM[a]["medianZ_vertex"] = [round(float(np.median(d["VertexZ"][q & np.isclose(d["v"], v)])), 1) for _, v, _ in COND]
e = ROOT.TCanvas("e", "", 10, 10); e.Print(PDF + "]"); F.Close(); json.dump(NUM, open(out + "/numbers.json", "w"), indent=1); print(json.dumps(NUM, indent=1))
