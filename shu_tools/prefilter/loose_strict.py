#!/usr/bin/env python3
"""Loose cut against strict cut, 16O + 12C island at 8.26 MeV: measured charge and length, data (in_beam) and MC with strip saturation.   Usage: loose_strict.py CACHE.pkl STRIP.json FINAL_ISLANDS_DIR OUTDIR   -> loose_strict.png, loose_strict.json"""
import sys
DST = sys.argv.pop()
from final_islands_plots import *
isl = lambda t, c: inside(t["L"], t["Q"], CUT[c]) & (region(t["L"], t["Q"]) == 1); lo, st = isl(D, "loose"), isl(D, "strict"); assert not (st & ~lo).any(); S1 = M[P1]; cutL = CUT["strict"][0]; gone = lo & ~st
J = dict(loose=int(lo.sum()), strict=int(st.sum()), removed=int(gone.sum()), removed_short=int((gone & (D["L"] <= cutL)).sum()), removed_charge=int((gone & (D["L"] > cutL)).sum()))
J["reactions among the removed, MC"] = {k: float(st.sum() * (isl(S1[k], "loose") & ~isl(S1[k], "strict")).sum() / isl(S1[k], "strict").sum()) for k in A}
def outline(c): l, m, q, s, k = CUT[c]; x = np.linspace(l, m, 1500); up = np.minimum(s * x - k, LOW - SL * x); i = up > q * x; return np.r_[np.c_[x[i], q * x[i]], np.c_[x[i], up[i]][::-1]]
f, a = plt.subplots(1, 2, figsize=(11.2, 3.75), layout="constrained"); xb, yb = np.linspace(10, 56, 93), np.linspace(1, 12, 78); h = np.histogram2d(D["L"], D["Q"], (xb, yb))[0]; a[0].pcolormesh(xb, yb, np.where(h > 0, h, np.nan).T, cmap=GREEN, norm=LogNorm(1, h.max()), rasterized=True)
a[0].add_patch(plt.Polygon(outline("loose"), fc="none", ec=RED, lw=2.2, zorder=6, label="loose cut")); a[0].add_patch(plt.Polygon(outline("strict"), fc="none", ec="#5b2fc9", lw=2.2, ls="--", zorder=7, label="strict cut")); a[0].legend(loc="upper left", fontsize=10.5); a[0].set(xlim=(10, 56), ylim=(1, 12), xlabel=X, ylabel="measured cluster charge [10⁵ ADC]", title="REAL DATA")
b = np.arange(15, 51.1, 1); a[1].hist(D["L"][lo], b, color="#a9e29a", label="real data, loose: %s" % num(lo.sum())); a[1].hist(D["L"][st], b, color="#137a3a", label="real data, strict: %s" % num(st.sum())); n = int((st & (D["L"] > 30)).sum())
for k, c in (("O16", "#2a78d6"), ("3prong", "#8e44ad")): g = isl(S1[k], "loose"); L = S1[k]["L"]; a[1].hist(L[g], b, weights=np.full(int(g.sum()), n / int((g & (L > 30)).sum())), histtype="step", lw=2, color=c, label="MC %s, scaled" % NAME[k])
a[1].axvline(cutL, color="#5b2fc9", lw=2, ls="--"); a[1].set(xlabel=X, ylabel="events / mm", title="¹⁶O + ¹²C island", xlim=(15, 51)); a[1].set_ylim(0, a[1].get_ylim()[1] * 1.25); a[1].legend(loc="upper left", fontsize=9.5, ncols=2); f.savefig(DST + "/loose_strict.png", dpi=220); json.dump(J, open(DST + "/loose_strict.json", "w"), indent=1); print(J)
