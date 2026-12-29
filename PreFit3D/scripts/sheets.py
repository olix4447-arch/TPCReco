#!/usr/bin/env python3
"""sheets.py SAMPLE TAG OUT_PREFIX [EVENTS|FIRST-LAST|list file] - contact sheets of events for the inspection by eye: planes U V W, 24 events per sheet
blue circles: ends of the pre-filter; orange: shu (star = vertex, x = ends); purple +: tpcReco (vertex and ends); red line: new fit (black dot = vertex, thick = alpha); green diamonds: MC truth"""

import sys
from common import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

name, tag, out = sys.argv[1:4]
S = sample(name)
Z = dict(np.load(H + "results/old_%s.npz" % name))
r = np.load(H + "results/fit_%s%s.npz" % (name, "" if tag == "-" else "_" + tag))["r"]
a = sys.argv[4] if len(sys.argv) > 4 else "0-%d" % (len(S) - 1)
ev = (
    [int(x) for x in open(a)]
    if os.path.exists(a)
    else (
        list(range(int(a.split("-")[0]), int(a.split("-")[1]) + 1))
        if "-" in a
        else [int(x) for x in a.split(",")]
    )
)
NC, NR = 4, 6
NM = ("O", "C", "a")


def uv(d, p):
    p = np.atleast_2d(p)
    return (p[:, 0] * AX[d, 0] + p[:, 1] * AX[d, 1]), p[:, 2]


def sheet(k):
    e = ev[k * NC * NR : (k + 1) * NC * NR]
    f, ax = plt.subplots(NR, NC * 3, figsize=(20, 11.2))
    f.subplots_adjust(0.003, 0.003, 0.997, 0.98, 0.02, 0.13)
    [x.axis("off") for x in ax.flat]
    for j, i in enumerate(e):
        P = load(S[i])
        h = int(np.argmin(np.nan_to_num(r[i, [0, 30]], nan=1e30)))
        o = r[i, h * 30 : h * 30 + 30]
        V, A, C1, C2 = o[1:4], o[4:7], o[7:10], o[10:13]
        al = [Z["P"][i][0], Z["P"][i][1], V, A] + [c for c in (C1, C2) if np.isfinite(c).all()]
        for d in range(3):
            x = ax[j // NC, (j % NC) * 3 + d]
            x.axis("on")
            x.set_xticks([])
            x.set_yticks([])
            u, z = np.array([uv(d, q) for q in al])[:, :, 0].T
            cu, cz = (u.min() + u.max()) / 2, (z.min() + z.max()) / 2
            w = max(np.ptp(u), np.ptp(z)) / 2 + 7
            g = P[d].T
            g = g - np.median(g, 1)[:, None]
            m = max(300, np.percentile(g[:, :], 99.95))
            x.imshow(
                np.sqrt(np.clip(g, 0, None) / m),
                origin="lower",
                extent=(Y0[d] - PITCH / 2, Y0[d] + (NS[d] - 0.5) * PITCH, T0, T0 + NT * CELL),
                aspect="equal",
                cmap="Greens",
                vmin=0.05,
                vmax=1.1,
                interpolation="nearest",
            )
            x.set_xlim(cu - w, cu + w)
            x.set_ylim(cz - w, cz + w)
            q = lambda p, *a, **b: x.plot(*uv(d, p), *a, **b)
            q(curve(V, shape(r[i], h)), "-", c="#d00000", lw=1.6)
            [
                q(np.array([V, c]), "-", c="#d00000", lw=0.8)
                for c in (C1, C2)
                if np.isfinite(c).all()
            ]
            q(V, "o", c="k", ms=3.5)
            q(Z["P"][i], "o", mfc="none", mec="#1060ff", ms=7, mew=1.3)
            q(Z["SV"][i], "*", c="#ff8800", ms=8, mec="k", mew=0.4)
            q(np.array([Z["SA"][i], Z["SC"][i]]), "x", c="#ff8800", ms=5, mew=1.4)
            q(np.array([Z["RV"][i], Z["RA"][i], Z["RC"][i]]), "+", c="#8800cc", ms=6, mew=1.2)
            if np.isfinite(Z["tV"][i]).all():
                q(
                    np.concatenate([Z["tV"][i][None], Z["tE"][i]]),
                    "D",
                    mfc="none",
                    mec="#00aaff",
                    ms=4,
                )
            if d == 0:
                x.set_title(
                    "%d %s%s %.1f E%.2f"
                    % (
                        i,
                        NM[h],
                        "a" if r[i, 60] < r[i, h * 30] else "",
                        o[0] / r[i, 90],
                        math.exp(o[13]),
                    ),
                    fontsize=9,
                    loc="left",
                    pad=1,
                )
    f.savefig("%s_%02d.png" % (out, k), dpi=78)
    plt.close(f)


if __name__ == "__main__":
    from multiprocessing import Pool

    n = -(-len(ev) // (NC * NR))
    with Pool(4) as p:
        p.map(sheet, range(n), chunksize=1)
    print(n, "sheets", len(ev), "events")
