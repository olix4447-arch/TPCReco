#!/usr/bin/env python3
"""Two ways to select 16O + 12C at 8.26 MeV on the MEASURED charge: (1) only the total length 22-48 mm, (2) cluster charge and total length: loose / strict cut and the dividing lines of final_islands.py.
Data (in_beam) and MC without / with the strip saturation. Figures, event lists, table for select_graw.py.   Usage: two_options.py CACHE.pkl STRIP.json FINAL_ISLANDS_DIR DATA_prefilter.root OUTDIR"""
import os, sys
DATA, DST = sys.argv[4], sys.argv[5]; sys.argv = sys.argv[:4]; sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from final_islands_plots import *
assert CH == "Q"; LO, HI = 22., 48.; os.makedirs(DST + "/lists", exist_ok=True); S1 = M[P1]; J = {}; UL = "measured cluster charge [10⁵ ADC]"
le = lambda t: (t["L"] > LO) & (t["L"] < HI); isl = lambda t, c, q="Q", ln=(SL, LOW, UP): inside(t["L"], t[q], CUT[c]) & (t[q] + ln[0] * t["L"] < ln[1])
SEL = {"1": le, "2 loose": lambda t: isl(t, "loose"), "2 strict": lambda t: isl(t, "strict")}; heavy = int((inside(D["L"], D["Q"], CUT["loose"]) & (region(D["L"], D["Q"]) == 3)).sum())
for n, f_ in SEL.items():
    J[n] = {"data": int(f_(D).sum()), **{w: {k: round(100 * float(f_(T_[k]).mean()), 5) for k in KINDS} for w, T_ in (("without", OLD), ("with", S1))}}; J[n]["17O+18O left, all 18O / all 17O"] = [round(heavy * J[n]["with"][k] / 100, 1) for k in ("O18", "O17")]
    J[n]["not in the loose cut"] = int((f_(D) & ~inside(D["L"], D["Q"], CUT["loose"])).sum()); J[n]["L<27"] = int((f_(D) & (D["L"] < 27)).sum())
J["regions"] = {c: count(D, c) for c in CUT}; J["MC regions"] = {c: {k: [round(100 * x / len(S1[k]["L"]), 2) for x in count(S1[k], c)] for k in KINDS} for c in CUT}; J["in_beam"] = len(D["L"]); old = (.2, 16.7, 18.85); new = (SL, LOW, UP)
def reg3(t, q, ln): i = inside(t["L"], t[q], CUT["loose"]); y = t[q] + ln[0] * t["L"]; return [int((i & m).sum()) for m in (y < ln[1], (y >= ln[1]) & (y <= ln[2]), y > ln[2])]
J["why"] = {n: {"data": reg3(D, q, ln), "MC": {k: [round(100 * v / len(S1[k]["L"]), 2) for v in reg3(S1[k], q, ln)] for k in KINDS}} for n, q, ln in (("measured, first lines", "Q", old), ("corrected, first lines", "C", old), ("measured, new lines", "Q", new), ("corrected, new lines", "C", new))}
# lists and the table for the GRAW file
r = uproot.open(DATA)["prefilter"].arrays(["run", "chunk", "eventIndex", "eventID", "endpointDist3D", "clusterTotalCharge", "sumDxDQ", "litPixelsU", "litPixelsV", "litPixelsW", "endpoint1_z", "endpoint2_z"], library="np"); L, Q = r["endpointDist3D"], r["clusterTotalCharge"] / 1e5; T0 = dict(L=L, Q=Q)
pos = {k: i for i, k in enumerate(zip(r["run"].tolist(), r["eventID"].tolist()))}; at = np.array([pos[k] for k in zip(R["data"]["run"].tolist(), R["data"]["eventID"].tolist())]); assert len(pos) == len(L) and np.allclose(L[at], D["L"]) and np.allclose(Q[at], D["Q"]); beam = np.zeros(len(L), bool); beam[at] = True
order = lambda m: (lambda i: i[np.lexsort((r["eventID"][i], r["chunk"][i], r["run"][i]))])(np.where(m & beam)[0]); lit = sum(r["litPixels" + p] for p in "UVW"); dz = np.abs(r["endpoint1_z"] - r["endpoint2_z"]); s2 = inside(L, Q, CUT["strict"]); rg = region(L, Q); lo2 = inside(L, Q, CUT["loose"])
def txt(n, m, t): i = order(m); open("%s/lists/%s.txt" % (DST, n), "w").write("# 8.26 MeV, in_beam, measured charge, %s: %d events\n# runId , entry , eventId\n" % (t, len(i)) + "".join("%d , %d , %d\n" % (r["run"][j], r["eventIndex"][j], r["eventID"][j]) for j in i)); return len(i)
J["lists"] = {"option1_length_22-48mm": txt("option1_length_22-48mm", le(T0), "22 < total length < 48 mm")}
for c, m in (("loose", lo2), ("strict", s2)):
    for g, n in ((1, "16O_12C"), (2, "uncertain"), (3, "17O_18O")): J["lists"]["option2_%s_%s" % (c, n)] = txt("option2_%s_%s" % (c, n), m & (rg == g), "%s cut, lines -%g L + %g / %g, %s" % (c, SL, LOW, UP, n))
def csvf(p, i, graw):
    with open(p, "w") as f: f.write(("graw_eventId," if graw else "") + "runId,chunk,eventId,length_mm,charge_1e5ADC,abs_dZ_mm,sum_dQdx_1e5ADCmm,lit_pixels,region_loose,region_strict,length_22_48\n"); [f.write(("%d," % n if graw else "") + "%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%d\n" % (r["run"][j], r["chunk"][j], r["eventID"][j], L[j], Q[j], dz[j], r["sumDxDQ"][j] / 1e5, lit[j], lo2[j] * rg[j], s2[j] * rg[j], LO < L[j] < HI)) for n, j in enumerate(i)]
csvf(DST + "/lists/all_in_beam_events.csv", order(beam), False); csvf(DST + "/graw_option2_loose_16O_12C.csv", order(lo2 & (rg == 1)), True)
# figures
def dat(a): h = np.histogram2d(D["L"], D["Q"], (XB, YB))[0]; a.pcolormesh(XB, YB, np.where(h > 0, h, np.nan).T, cmap=GREEN, norm=LogNorm(1, h.max()), rasterized=True)
f, a = plt.subplots(1, 2, figsize=(11.2, 3.35), layout="constrained", sharey=True); dat(a[0]); plt.sca(a[1]); simulation(a[1]); 
def outline(c): l, m, q, s, k = CUT[c]; x = np.linspace(l, m, 1500); up = np.minimum(s * x - k, LOW - SL * x); i = up > q * x; return np.r_[np.c_[x[i], q * x[i]], np.c_[x[i], up[i]][::-1]]
for z, t in zip(a, ("REAL DATA: %s events" % num(len(D["L"])), "MC with strip saturation")):
    z.axvspan(LO, HI, color="#f4b400", alpha=.13, lw=0); [z.axvline(w, color="#b27c00", lw=2) for w in (LO, HI)]; z.add_patch(plt.Polygon(outline("loose"), fc="none", ec=RED, lw=2, zorder=6)); z.add_patch(plt.Polygon(outline("strict"), fc="none", ec="#5b2fc9", lw=2, ls="--", zorder=7)); z.set(xlim=(10, 85), ylim=(1, 16), title=t, xlabel=X)
a[0].set_ylabel(UL); H = [plt.Line2D([], [], color="#b27c00", lw=2, label="option 1: 22 < length < 48 mm"), plt.Line2D([], [], color=RED, lw=2.2, label="option 2, loose cut"), plt.Line2D([], [], color="#5b2fc9", lw=2, ls="--", label="option 2, strict cut")]; f.legend(handles=H, loc="outside lower center", ncols=3, fontsize=11.5, frameon=False); f.savefig(DST + "/two_options.png", dpi=220); plt.close(f)
f, a = plt.subplots(1, 2, figsize=(11.2, 3.5), layout="constrained")
for z, w, b, lab in ((a[0], "L", np.arange(15, 53.1, 1), "total length [mm]"), (a[1], "Q", np.arange(1, 11.1, .25), UL)):
    z.hist(D[w][SEL["1"](D)], b, color="#c9ccd1", label="data, option 1: %s" % num(J["1"]["data"])); z.hist(D[w][SEL["2 strict"](D)], b, color="#4db35e", alpha=.75, label="data, option 2, strict: %s" % num(J["2 strict"]["data"])); mm = SEL["2 strict"](D) & (D["L"] > 30); n_ = int(mm.sum())
    for kk, c in (("O16", "#2a78d6"), ("3prong", "#8e44ad")): t = S1[kk]; g = SEL["2 strict"](t); z.hist(t[w][g], b, weights=np.full(int(g.sum()), n_ / int((g & (t["L"] > 30)).sum())), histtype="step", lw=2, color=c, label="MC %s, scaled" % NAME[kk])
    z.set(xlabel=lab, ylabel="events / bin", xlim=(b[0], b[-1])); z.set_ylim(0, z.get_ylim()[1] * 1.12)
a[0].legend(loc="upper left", fontsize=9.5); f.savefig(DST + "/distributions.png", dpi=220); plt.close(f)
th = lambda t: np.degrees(np.arcsin(np.sqrt(1 - t["u"] ** 2))); g = (D["L"] > 50) & (D["L"] < 70); f, a = plt.subplots(figsize=(5.9, 4.5), layout="constrained"); h = np.histogram2d(th(D)[g], (D["Q"] / D["L"])[g], (np.linspace(0, 90, 61), np.linspace(.08, .24, 55)))[0]; f.colorbar(a.pcolormesh(np.linspace(0, 90, 61), np.linspace(.08, .24, 55), np.where(h > 0, h, np.nan).T, cmap=GREEN, norm=LogNorm(1, h.max()), rasterized=True), ax=a, label="events", pad=.015); e = np.linspace(4, 90, 13)
def med(ts): t_ = np.concatenate([th(t)[(t["L"] > 50) & (t["L"] < 70)] for t in ts]); y_ = np.concatenate([(t["Q"] / t["L"])[(t["L"] > 50) & (t["L"] < 70)] for t in ts]); return zip(*[(np.median(t_[j]), np.median(y_[j])) for j in ((t_ >= p) & (t_ < w) for p, w in zip(e, e[1:]))])
a.plot(*med([D]), "o-", color="black", ms=6, lw=1.6, label="data, median"); a.plot(*med([OLD[k] for k in B]), "s-", color="#d9601a", mec="white", ms=7, lw=1.8, label="MC ¹⁷O + ¹⁸O without saturation, median"); a.set(xlabel="angle to the drift axis θ [deg]   (0 = along the drift)", ylabel="cluster charge / length [10⁵ ADC/mm]", title="data 8.26 MeV, tracks of 50–70 mm"); a.legend(loc="lower right", fontsize=9.5); f.savefig(DST + "/problem.png", dpi=220); plt.close(f)
json.dump(J, open(DST + "/numbers.json", "w"), indent=1); print(json.dumps(J))
