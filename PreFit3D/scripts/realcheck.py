#!/usr/bin/env python3
"""realcheck.py [TAG...] - REAL DATA (strict): tests that need no truth. The vertex must be in the beam (narrow y), the direction of the alpha must be symmetric (up = down along the drift), the reaction energy must make a peak"""

import sys
from common import *

Z = np.load(H + "results/old_strict.npz")
N = np.linalg.norm
n = len(Z["L"])
i = np.arange(n)
O = np.load(H + "results/m1d_strict.npz")["O"]
M = {"shu": (Z["SV"], Z["SA"], Z["SC"]), "tpcReco": (Z["RV"], Z["RA"], Z["RC"])}
M.update(
    {
        k: (O[:, j, :3], O[:, j, 3:6], O[:, j, 6:9])
        for j, k in enumerate(("D pf + shu", "E pf + dQ/dx", "F axis + dQ/dx", "K pf, no model"))
    }
)


def choose(r, margin=0.0):
    c = r[:, [0, 30, 60]].copy()
    c[:, 2] += margin
    return np.argmin(np.nan_to_num(c, nan=1e30), 1)


for t in sys.argv[1:] or ["-"]:
    r = np.load(H + "results/fit_strict%s.npz" % ("" if t == "-" else "_" + t))["r"]
    h = choose(r)
    g = lambda k: np.stack([r[i, h * 30 + k + q] for q in range(3)], 1)
    M["new" + ("" if t == "-" else "_" + t)] = (g(1), g(4), g(7))
    c = r[:, [0, 30, 60]]
    print(
        "fit",
        t,
        "reaction 16O %d 12C %d alpha %d | cost/pixel median %.3f 90%% %.3f |"
        % (
            *np.bincount(h, minlength=3),
            np.median(c.min(1) / r[:, 90]),
            np.percentile(c.min(1) / r[:, 90], 90),
        ),
        "sum of the costs %.0f" % c.min(1).sum(),
        "".join(
            " | %s: gains %s range %.3f sigma %.3f E %.3f +- %.3f"
            % (
                nm,
                np.round(np.median(r[h == k][:, [k * 30 + 15, k * 30 + 16, k * 30 + 17]], 0), 3),
                np.median(r[h == k, k * 30 + 14]),
                np.median(r[h == k, k * 30 + 18]),
                *(lambda T: (np.median(T), np.subtract(*np.percentile(T, [84, 16])) / 2))(
                    np.exp(r[h == k, k * 30 + 13])
                ),
            )
            for k, nm in ((0, "16O"), (1, "12C"))
        ),
    )
w68 = lambda x: np.subtract(*np.nanpercentile(x, [84, 16])) / 2
print(
    "%-15s %10s %10s %12s %12s %12s %12s %12s"
    % (
        "REAL DATA",
        "y median",
        "y width",
        "|y|>8 mm",
        "z width",
        "alpha up/dn",
        "alpha +x/-x",
        "arm sum med",
    )
)
for k, (v, a, c) in M.items():
    ok = np.isfinite(v).all(1) & np.isfinite(a).all(1)
    d = a - v
    y = v[ok, 1]
    print(
        "%-15s %10.2f %10.2f %11.1f%% %12.2f %12.3f %12.3f %12.2f"
        % (
            k,
            np.median(y),
            w68(y),
            100 * (abs(y + 1.8) > 8).mean(),
            w68(v[ok, 2]),
            (d[ok, 2] > 0).sum() / (d[ok, 2] < 0).sum(),
            (d[ok, 0] > 0).sum() / (d[ok, 0] < 0).sum(),
            np.median(N(d, axis=1) + N(np.nan_to_num(c - v), axis=1)),
        ),
        ok.sum(),
    )
