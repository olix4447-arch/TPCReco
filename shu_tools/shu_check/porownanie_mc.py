#!/usr/bin/env python3
"""Three versions of the MC (tuned gas + Geant4; measured gas + Geant4; measured gas + SRIM tables) and the REAL DATA, strict cut: pre-filter and shu. -> porownanie_MC_shu_prefilter.pdf, tabele/porownanie_mc.json   Usage: porownanie_mc.py [PNG_DIR]"""
import json, os, sys, textwrap
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(H); sys.path.insert(0, H); from porownanie import load
VER = (("", "Geant4, 113.1 mbar (tuned)", "#7a7a7a"), ("_geant", "Geant4, 110.9 mbar (measured)", "#2378d9"), ("_srim", "SRIM tables, 110.9 mbar (measured)", "#c4161c")); T = {v: load("strict", v) for v, _, _ in VER}; D = T[""]["data"]; g = D["good"]; GR = "#157a37"; md = np.median
A = {v: {k: np.load(S + "/tabele/wszystkie_MC%s_%s_strict.npz" % (v, n)) for k, n in (("O16", "O16"), ("C12", "3prong"))} for v, _, _ in VER}
b = np.arange(22, 52.1, 1.5); hist = lambda x: np.histogram(x, b)[0].astype(float); strict = lambda L, Q: (L > 22) & (L < 75) & (Q > .08 * L) & (Q < .25 * L - .8) & (Q < -.7 * L + 39.5)


def chi2(y, h, n):   # data y against the shape h of n = sum of the MC events
    p = h / h.sum(); e = p * y.sum(); return ((y - e)**2 / np.maximum(y + e**2 / np.maximum(h * n, 1), 1)).sum()


def mixfit(y, ho, hc):   # fraction of 16O, chi2
    best = None
    for f in np.arange(0, 1.001, .02): h = f * ho / ho.sum() + (1 - f) * hc / hc.sum(); c = chi2(y, h, (ho.sum() + hc.sum()) / 2); best = min(best, (c, f)) if best else (c, f)
    return best


J = {}; ybest = hist(D["Lpf"])
for v, n, _ in VER:
    t = T[v]; a = A[v]; r = J[n] = {}; m1 = mixfit(ybest, hist(t["O16"]["Lpf"]), hist(t["C12"]["Lpf"])); m2 = mixfit(hist(D["Lshu"]), hist(t["O16"]["Lshu"]), hist(t["C12"]["Lshu"])); sc = []
    for s in np.arange(.80, 1.2001, .005):   # all lengths of the MC times s, then the cut
        h = []
        for k in ("O16", "C12"): x = a[k]; L = x["L"][x["inbeam"]] * s; h.append(hist(L[strict(L, x["Q"][x["inbeam"]])]))
        sc.append((*mixfit(ybest, *h), s))
    c = min(sc); near = [x[2] for x in sc if x[0] < c[0] + max(1, c[0] / (len(b) - 3))]; r.update(prefilter_chi2=round(m1[0], 1), prefilter_f16O=round(m1[1], 2), shu_chi2=round(m2[0], 1), shu_f16O=round(m2[1], 2), bins=len(b) - 1, best_scale=round(c[2], 3), scale_range=[round(min(near), 3), round(max(near), 3)], scale_chi2=round(c[0], 1), scale_f16O=round(c[1], 2))
    for k in ("O16", "C12"): q = t[k]; o = q["good"]; w = a[k]["inbeam"]; r[k] = {x: round(float(z), 3) for x, z in dict(events=len(q["Lpf"]), kept_by_strict=a[k]["sel"].sum() / w.sum(), truth=md(q["Ltrue"]), truth_before_cut=md(a[k]["true"][w]), prefilter=md(q["Lpf"]), shu=md(q["Lshu"]), prefilter_minus_truth=md(q["pf_dL"]), shu_minus_truth=md(q["shu_dL"]), pf_end=md(q["pf_end"]), shu_end=md(q["shu_end"]), charge=md(q["Qpre"]), good=o.mean(), vertex_error=md(q["dV"][o]), LA=md(q["LA"][o]), LA_true=md(q["tLA"][o]), LC=md(q["LC"][o]), LC_true=md(q["tLC"][o]), ends_differ=(q["ps_end"] > 5).mean()).items()}
J["REAL DATA"] = dict(events=len(g), prefilter=float(md(D["Lpf"])), shu=float(md(D["Lshu"])), charge=float(md(D["Qpre"])), good=float(g.mean()), LA=float(md(D["LA"][g])), LC=float(md(D["LC"][g])), shu_minus_prefilter=float(md(D["Lshu"] - D["Lpf"])), ends_differ=float((D["ps_end"] > 5).mean())); json.dump(J, open(S + "/tabele/porownanie_mc.json", "w"), indent=1); print(json.dumps(J, indent=1))
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False, "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True}); P = PdfPages(S + "/porownanie_MC_shu_prefilter.pdf"); PNG = sys.argv[1] if len(sys.argv) > 1 else None; NP = 0


def page(f, title, text):
    global NP; NP += 1; f.text(.03, .972, title, fontsize=16, weight="bold", va="top"); f.text(.03, .93, "\n".join(textwrap.fill(x, 168) for x in text.split("\n")), fontsize=11, va="top", linespacing=1.4); f.text(.97, .012, str(NP), ha="right", fontsize=9, color="gray"); P.savefig(f); PNG and f.savefig("%s/m%02d.png" % (PNG, NP), dpi=80); plt.close(f)


TEXT = json.load(open(S + "/tabele/teksty_mc.json")) if os.path.exists(S + "/tabele/teksty_mc.json") else ["", "", ""]
f = plt.figure(figsize=(15, 9)); a = f.add_axes([.03, .03, .94, .60]); a.axis("off"); R = []; mm = lambda x: "%.1f mm" % x; V = [J[n] for _, n, _ in VER]; X = J["REAL DATA"]
for k, l in (("O16", "¹⁶O"), ("C12", "¹²C")):
    R += [["%s: prawdziwa długość toru" % l, "nieznana"] + [mm(r[k]["truth_before_cut"]) for r in V], ["%s: prefilter / shu" % l, "%.1f / %.1f mm" % (X["prefilter"], X["shu"]) if k == "O16" else "(jw., mieszanina)"] + ["%.1f / %.1f mm" % (r[k]["prefilter"], r[k]["shu"]) for r in V], ["%s: zostaje w cięciu strict" % l, "–"] + ["%.0f %%" % (100 * r[k]["kept_by_strict"]) for r in V], ["%s: ładunek [10⁵ ADC]" % l, "%.2f" % X["charge"] if k == "O16" else "(jw.)"] + ["%.2f" % r[k]["charge"] for r in V], ["%s: ramię α z shu (prawda)" % l, mm(X["LA"]) if k == "O16" else "(jw.)"] + ["%.1f (%.1f) mm" % (r[k]["LA"], r[k]["LA_true"]) for r in V], ["%s: drugie ramię z shu (prawda)" % l, mm(X["LC"]) if k == "O16" else "(jw.)"] + ["%.1f (%.1f) mm" % (r[k]["LC"], r[k]["LC_true"]) for r in V]]
R += [["zgodność rozkładu długości z danymi, prefilter: χ² (%d binów)" % (len(b) - 1), "–"] + ["%.0f" % r["prefilter_chi2"] for r in V], ["to samo dla shu: χ²", "–"] + ["%.0f" % r["shu_chi2"] for r in V], ["mnożnik długości MC, który najlepiej pasuje do danych", "–"] + ["%.2f (%.2f–%.2f)" % (r["best_scale"], *r["scale_range"]) for r in V]]
tb = a.table(cellText=R, colLabels=["mediany", "DANE RZECZYWISTE", "MC: Geant4, 113,1 mbar\n(dostrojone, dotychczasowe)", "MC: Geant4, 110,9 mbar\n(zmierzone)", "MC: tablice SRIM, 110,9 mbar\n(zmierzone)"], loc="upper left", cellLoc="center", colWidths=[.33, .15, .175, .165, .18]); tb.auto_set_font_size(False); tb.set_fontsize(10.5); tb.scale(1, 1.62)
for (i, j), c in tb.get_celld().items(): c.set_edgecolor("#cccccc"); c.set_text_props(weight="bold" if i == 0 else "normal", ha="left" if j == 0 else "center"); c.PAD = .02; c.set_facecolor("#e8f6e6" if i == 0 else "white"); i == 0 and c.set_height(c.get_height() * 1.6)
page(f, "Poprawione MC, shu i prefilter wobec danych (8,26 MeV, strict)", TEXT[0])
f, ax = plt.subplots(2, 3, figsize=(15, 9)); w = np.diff(b)[0]
for i, (key, nm) in enumerate((("Lpf", "pre-filter"), ("Lshu", "shu"))):
    for j, (v, n, c) in enumerate(VER):
        q = ax[i, j]; y = hist(D[key]); ho, hc = hist(T[v]["O16"][key]), hist(T[v]["C12"][key]); x2, fr = mixfit(y, ho, hc); N = y.sum(); q.stairs(y, b, fill=True, color="#b9ebb0"); q.errorbar((b[1:] + b[:-1]) / 2, y, np.sqrt(y), fmt=".", color=GR, label="real data: %d" % N); o, k = fr * ho / ho.sum() * N, (1 - fr) * hc / hc.sum() * N; q.stairs(o + k, b, color="black", lw=2.2, label="MC sum, χ² = %.0f" % x2); q.stairs(o, b, color="#2378d9", lw=1.6, label="¹⁶O: %.0f%%" % (100 * fr)); q.stairs(k, b, color="#8e3fae", lw=1.6, label="¹²C: %.0f%%" % (100 - 100 * fr)); q.set(title=n, xlabel="track length, %s [mm]" % nm, ylabel="events / 1.5 mm", ylim=(0, 260)); q.legend(fontsize=9, loc="upper left")
f.tight_layout(rect=(0, .01, 1, .85), h_pad=2, w_pad=2); page(f, "Długość toru: dane i trzy wersje MC (góra: prefilter, dół: shu)", TEXT[1])
f, ax = plt.subplots(2, 3, figsize=(15, 9)); q = ax[0, 0]; e = np.arange(20, 50.1, 1); H = q.hist2d(D["Lpf"], D["Lshu"], [e, e], cmap=matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#b4ecac", GR, "#04240f"]), cmin=1); f.colorbar(H[3], ax=q, label="events"); q.plot([20, 50], [20, 50], "--", color="#c4161c"); q.set(title="Real data: event by event", xlabel="pre-filter length [mm]", ylabel="shu length [mm]"); st = lambda q, x, e, c, l, **k: q.stairs(np.histogram(x, e)[0] / len(x) * 100, e, color=c, lw=2, label=l, **k)
q = ax[0, 1]; e = np.arange(-6, 6.1, .5); st(q, D["Lshu"] - D["Lpf"], e, GR, "real data: %+.1f" % md(D["Lshu"] - D["Lpf"])); [st(q, np.concatenate([T[v][k]["Lshu"] - T[v][k]["Lpf"] for k in ("O16", "C12")]), e, c, "%s: %+.1f" % (n.split(" (")[0], md(np.concatenate([T[v][k]["Lshu"] - T[v][k]["Lpf"] for k in ("O16", "C12")])))) for v, n, c in VER]; q.set(title="shu − pre-filter (median)", xlabel="difference of the length [mm]", ylabel="% of events / 0.5 mm"); q.set_ylim(0, q.get_ylim()[1] * 1.45); q.legend(fontsize=9, loc="upper left")
q = ax[0, 2]; e = np.arange(3, 9.1, .3); st(q, D["Qpre"], e, GR, "real data"); [st(q, T[v]["O16"]["Qpre"], e, c, "¹⁶O, " + n.split(" (")[0]) for v, n, c in VER]; q.set(title="Charge (¹⁶O only in the MC)", xlabel="cluster charge [10⁵ ADC]", ylabel="% of events / 0.3"); q.set_ylim(0, q.get_ylim()[1] * 1.45); q.legend(fontsize=9, loc="upper left")
for q, x, lim, tt in ((ax[1, 0], "LA", (8, 42), "shu: alpha arm"), (ax[1, 1], "LC", (2, 26), "shu: second arm")): e = np.arange(*lim, 1.); st(q, D[x][g], e, GR, "real data"); [st(q, T[v]["O16"][x][T[v]["O16"]["good"]], e, c, "¹⁶O, " + n.split(" (")[0]) for v, n, c in VER]; q.set(title=tt, xlabel="length [mm]", ylabel="% of events / 1 mm"); q.set_ylim(0, q.get_ylim()[1] * 1.4); q.legend(fontsize=9, loc="upper left")
q = ax[1, 2]; pos = np.arange(3)
for i, (m, l, h) in enumerate((("prefilter_minus_truth", "pre-filter", ""), ("shu_minus_truth", "shu", "///"))):
    for j, (k, kl) in enumerate((("O16", "¹⁶O"), ("C12", "¹²C"))): z = [r[k][m] for r in V]; q.bar(pos + (2 * j + i - 1.5) * .2, z, .18, color=["#2378d9", "#8e3fae"][j], hatch=h, edgecolor="white", label="%s, %s" % (kl, l))
q.axhline(0, color="black", lw=.8); q.set_xticks(pos, ["Geant4\n113.1 mbar", "Geant4\n110.9 mbar", "SRIM\n110.9 mbar"]); q.set(title="MC: measured − true length (median)", ylabel="[mm]"); q.set_ylim(top=q.get_ylim()[1] + 1.2); q.legend(fontsize=9, ncol=2)
f.tight_layout(rect=(0, .01, 1, .85), h_pad=2, w_pad=2); page(f, "shu i prefilter: ten sam event, ładunek, ramiona i dokładność", TEXT[2]); P.close()
