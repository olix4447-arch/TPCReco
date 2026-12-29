#!/usr/bin/env python3
"""flipcheck.py - results of flip.py: could the events outside the beam be good events with the alpha turned round?"""

from common import *

w = lambda x: np.subtract(*np.percentile(x, [84, 16])) / 2
for n, y0 in (("strict", -1.8), ("v4_O16", -0.75)):
    O = np.load(H + "results/flip_%s.npz" % n)["O"]
    O = O[np.isfinite(O[:, 0])]
    i = O[:, 0].astype(int)
    r = np.load(H + "results/fit_%s_final7.npz" % n)["r"][i]
    v = r[:, 1:4]
    d = r[:, 4:7] - v
    dc = (O[:, 2] - O[:, 1]) / 100
    vf = O[:, 3:6]
    cz = d[:, 2] / np.linalg.norm(d, axis=1)
    D = abs(v[:, 1] - y0)
    print(
        "\n%s  n %d, opposite direction better: %d"
        % ("REAL DATA strict" if n == "strict" else "MC v4 16O", len(O), (dc < 0).sum())
    )
    for lab, s in (
        ("in beam, alpha up", (D < 8) & (cz > 0)),
        ("in beam, alpha down", (D < 8) & (cz < 0)),
        ("outside, alpha down", (D >= 8) & (cz < 0)),
        ("outside, alpha up", (D >= 8) & (cz > 0)),
    ):
        if s.sum() < 4:
            continue
        yf = vf[s, 1] - y0
        print(
            "%-20s n %4d | (cost opposite - best)/100: 5%% %.1f 25%% %.1f median %.1f 75%% %.1f | below 1: %4.1f%% below 3: %4.1f%% | opposite vertex y: median %.2f width %.2f, in the beam %4.1f%%"
            % (
                lab,
                s.sum(),
                *np.percentile(dc[s], [5, 25, 50, 75]),
                100 * (dc[s] < 1).mean(),
                100 * (dc[s] < 3).mean(),
                np.median(yf),
                w(yf),
                100 * (abs(yf) < 8).mean(),
            )
        )
    if n == "strict":
        s = (D >= 8) & (cz < 0)
        print(
            "opposite vertex y, events outside:", np.histogram(vf[s, 1], np.arange(-26, 27, 4))[0]
        )
        print(
            "vertex y, events in the beam     :",
            np.histogram(v[D < 8, 1], np.arange(-26, 27, 4))[0],
        )
