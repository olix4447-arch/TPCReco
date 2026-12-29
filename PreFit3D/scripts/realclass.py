#!/usr/bin/env python3
"""realclass.py TAG - REAL DATA (strict) and MC v4 (if fitted with the same tag): tests per reaction, all algorithms on the same events: width of the vertex y, direction of the alpha along the drift and along the beam, u+v+w of the ends"""

import sys
from common import *

tag = sys.argv[1]
N = np.linalg.norm
w68 = lambda x: np.subtract(*np.nanpercentile(x, [84, 16])) / 2


def table(name, label):
    Z = np.load(H + "results/old_%s.npz" % name)
    r = np.load(H + "results/fit_%s_%s.npz" % (name, tag))["r"]
    n = len(r)
    i = np.arange(n)
    ok = np.isfinite(r[:, [0, 30, 60]]).all(1)
    h = np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
    g = lambda k: np.stack([r[i, h * 30 + k + q] for q in range(3)], 1)
    M = {"shu": (Z["SV"], Z["SA"]), "tpcReco": (Z["RV"], Z["RA"]), "PreFit3D": (g(1), g(4))}
    sel = ok & (h >= 0)
    if name != "strict":
        L, Q = Z["L"], Z["Q"]
        sel &= (L > 22) & (L < 75) & (Q > 0.08 * L) & (Q < 0.25 * L - 0.8) & (Q < -0.7 * L + 39.5)
    cth = abs((g(4) - g(1))[:, 2]) / N(g(4) - g(1), axis=1)
    for k, nm in ((0, "16O"), (1, "12C")):
        for lab, c in (
            ("all", sel),
            ("|cos| to drift < 0.3", sel & (cth < 0.3)),
            ("> 0.3", sel & (cth >= 0.3)),
        ):
            for a, (v, e) in M.items():
                s = c & (h == k) & np.isfinite(v).all(1) & np.isfinite(e).all(1)
                d = (e - v)[s]
                y = v[s, 1]
                if len(d) < 20:
                    continue
                up = d[:, 2] > 0
                fx = d[:, 0] > 0
                m = len(d)
                er = lambda p: 2 * math.sqrt(max(p * (1 - p), 1e-9) / m) if m else 0
                print(
                    "%-10s %-4s %-22s %-9s n %4d | y median %6.2f width %5.2f mm, |y|>8: %4.1f%% | alpha up %5.1f +- %.1f %% | alpha to +x %5.1f +- %.1f %%"
                    % (
                        label,
                        nm,
                        lab,
                        a,
                        m,
                        np.median(y),
                        w68(y),
                        100 * (abs(y - np.median(y)) > 8).mean(),
                        100 * up.mean(),
                        50 * er(up.mean()),
                        100 * fx.mean(),
                        50 * er(fx.mean()),
                    )
                )


for a in (("strict", "REAL DATA"), ("v4_O16", "MC v4"), ("v4_3prong", "MC v4")):
    if os.path.exists(H + "results/fit_%s_%s.npz" % (a[0], tag)):
        table(*a)
