#!/usr/bin/env python3
"""evalfit.py SAMPLE [TAG...] - errors of the fit for several settings (no old algorithms needed); events inside the chamber"""

import sys
from common import *

name = sys.argv[1]
FREE = "+alpha" in sys.argv
T = truth(name)
N = np.linalg.norm
k0 = 0 if name.endswith("O16") else 30
print(
    "%s\n%-8s %5s %8s %22s %22s %22s %8s %16s %10s"
    % (
        name,
        "tag",
        "n",
        "right %",
        "vertex med 90% >2mm%",
        "alpha end med 90% >3mm%",
        "2nd end med 90% >3mm%",
        "E/true",
        "E resolution %",
        "cost/pix",
    )
)
for t in [a for a in sys.argv[2:] if a[0] != '+']:
    f = H + "results/fit_%s%s.npz" % (name, "" if t == "-" else "_" + t)
    if not os.path.exists(f):
        continue
    r = np.load(f)["r"]
    h3 = np.argmin(np.nan_to_num(r[:, [0, 30, 60]], nan=1e30), 1)
    h = h3 if FREE else np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
    O = []
    for i in range(len(r)):
        V, E = T[i]["vertex"], T[i]["ends"]
        x = np.concatenate([V[None], E])
        if (
            (np.abs(x[:, 0]) > 155).any()
            or (np.abs(x[:, 1]) > 85).any()
            or x[:, 2].min() < -48
            or x[:, 2].max() > 45
        ):
            continue
        o = r[i, h[i] * 30 : h[i] * 30 + 30]
        e2 = [o[7:10], o[10:13]]
        e2 = [e for e in e2 if np.isfinite(e).all()] or [o[1:4]]
        far = max(E[1:], key=lambda e: N(e - E[0]))
        O.append(
            [
                N(o[1:4] - V),
                N(o[4:7] - E[0]),
                min(N(e - far) for e in e2),
                h[i] * 30 == k0,
                math.exp(r[i, k0 + 13]) / sum(T[i]["E"]),
                r[i, k0] / r[i, 90],
            ]
        )
    O = np.array(O)
    q = lambda x, c: "%6.2f %6.2f %5.1f" % (
        np.median(x),
        np.percentile(x, 90),
        100 * (x > c).mean(),
    )
    print(
        "%-8s %5d %8.1f %22s %22s %22s %8.3f %16.1f %10.2f"
        % (
            t,
            len(O),
            100 * O[:, 3].mean(),
            q(O[:, 0], 2),
            q(O[:, 1], 3),
            q(O[:, 2], 3),
            np.median(O[:, 4]),
            100 * np.subtract(*np.percentile(O[:, 4], [84, 16])) / 2,
            np.median(O[:, 5]),
        )
    )
