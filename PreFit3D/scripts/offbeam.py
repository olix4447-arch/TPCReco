#!/usr/bin/env python3
"""offbeam.py TAG - who are the 16O-like events with the vertex outside the beam?  REAL DATA (strict) against MC v4, only the 16O / single alpha class"""

import sys
from common import *

tag = sys.argv[1]
N = np.linalg.norm


def get(name):
    r = np.load(H + "results/fit_%s_%s.npz" % (name, tag))["r"]
    p = H + "results/old_%s.npz" % name
    Z = np.load(p) if os.path.exists(p) else None
    h = np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
    s = (h == 0) & np.isfinite(r[:, 0])
    if name != "strict" and Z is not None:
        L, Q = Z["L"], Z["Q"]
        s &= (L > 22) & (L < 75) & (Q > 0.08 * L) & (Q < 0.25 * L - 0.8) & (Q < -0.7 * L + 39.5)
    v, a = r[:, 1:4], r[:, 4:7]
    return dict(
        i=np.arange(len(r))[s],
        v=v[s],
        d=(a - v)[s],
        a=a[s],
        T=np.exp(r[s, 13]),
        al=(r[:, 60] - r[:, 0])[s],
        c=(r[:, 0] / r[:, 90])[s],
        y0=0.5 * (Z["P"][s, 0, 1] + Z["P"][s, 1, 1]) if Z is not None else a[s, 1],
    )


w = lambda x: "%6.2f [%6.2f %6.2f]" % tuple(np.percentile(x, [50, 16, 84])) if len(x) else "-"
for name, lab in (
    ("strict", "REAL DATA"),
    ("v4_O16", "MC v4 16O"),
    ("v4_alpha", "MC v4 single alpha"),
):
    if not os.path.exists(H + "results/fit_%s_%s.npz" % (name, tag)):
        continue
    D = get(name)
    y = D["v"][:, 1] + (1.7 if name == "strict" else 0.7)
    print("\n%s: %d events of the 16O class" % (lab, len(y)))
    for lo, hi in ((0, 4), (4, 6), (6, 8), (8, 12), (12, 99)):
        s = (abs(y) >= lo) & (abs(y) < hi)
        m = s.sum()
        if m < 5:
            print("|y - beam| %2d-%2d mm: %4d events" % (lo, hi, m))
            continue
        up = (D["d"][s, 2] > 0).mean()
        print(
            "|y - beam| %2d-%2d mm: %4d events (%4.1f%%) | alpha up %4.1f +- %.1f %% | alpha-like %4.1f%% | E(CM) %s MeV | arm %s mm | vertex z %s | alpha end y %s | end of alpha nearer to the beam than the vertex %4.1f%% | cost/pixel %.2f"
            % (
                lo,
                hi,
                m,
                100 * m / len(y),
                100 * up,
                100 * math.sqrt(max(up * (1 - up), 1e-9) / m),
                100 * (D["al"][s] < 0).mean(),
                w(D["T"][s]),
                w(N(D["d"][s], axis=1)),
                w(D["v"][s, 2]),
                w(D["a"][s, 1]),
                100 * (abs(D["a"][s, 1] + 1.7) < abs(y[s])).mean(),
                np.median(D["c"][s]),
            )
        )
