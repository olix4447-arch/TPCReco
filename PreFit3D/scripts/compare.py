#!/usr/bin/env python3
"""compare.py SAMPLE [TAG...] - errors of all algorithms on the same MC events (+alpha: the single alpha is allowed as an answer too; strict cut in length and charge of the pre-filter, true event inside the chamber)"""

import sys
from common import *

ALPHA = "+alpha" in sys.argv
name = sys.argv[1]
sys.argv = [a for a in sys.argv if a != "+alpha"]
Z = np.load(H + "results/old_%s.npz" % name)
n = len(Z["L"])
N = np.linalg.norm
L, Q = Z["L"], Z["Q"]
O16 = name.endswith("O16")
strict = (L > 22) & (L < 75) & (Q > 0.08 * L) & (Q < 0.25 * L - 0.8) & (Q < -0.7 * L + 39.5)
V, E = Z["tV"], Z["tE"]
X = np.concatenate([V[:, None], E], 1)
inside = (np.abs(np.nan_to_num(X[:, :, 0])) < 155).all(1) & (
    np.abs(np.nan_to_num(X[:, :, 1])) < 85
).all(1)
sel = strict & inside
A = E[:, 0]
far = np.where(
    (N(E[:, 1] - A, axis=1) >= np.nan_to_num(N(E[:, 2] - A, axis=1)))[:, None],
    E[:, 1],
    np.nan_to_num(E[:, 2]),
)
md = np.nanmedian


def shape(v, a, c):
    return dict(V=v, A=a, C=c)


M = {
    "pre-filter": shape(np.full((n, 3), np.nan), Z["P"][:, 0], Z["P"][:, 1]),
    "shu": shape(Z["SV"], Z["SA"], Z["SC"]),
    "tpcReco": shape(Z["RV"], Z["RA"], Z["RC"]),
}


def new(tag):
    f = np.load(H + "results/fit_%s%s.npz" % (name, tag))
    r = f["r"]
    o = np.full((n, r.shape[1]), np.nan)
    o[int(f["first"]) : int(f["first"]) + len(r)] = r
    c = o[:, [0, 30, 60]].copy()
    c[:, 2] += 0 if ALPHA else 1e20
    h = np.where(np.isfinite(c).all(1), np.argmin(np.nan_to_num(c, nan=1e30), 1), -1)
    i = np.arange(n)
    g = lambda k: np.stack([o[i, h * 30 + k + q] for q in range(3)], 1)
    v, a, c1, c2 = g(1), g(4), g(7), g(10)
    one = h == 2
    c1[one] = v[one]
    c = np.where((np.nan_to_num(N(c2 - a, axis=1), nan=-1) > N(c1 - a, axis=1))[:, None], c2, c1)
    return shape(v, a, c), h, o


if os.path.exists(H + "results/m1d_%s.npz" % name):
    o1 = np.load(H + "results/m1d_%s.npz" % name)["O"]
    for j, k in enumerate(("D pf + shu", "E pf + dQ/dx", "F axis + dQ/dx", "K pf, no model")):
        M[k] = shape(o1[:, j, :3], o1[:, j, 3:6], o1[:, j, 6:9])
if os.path.exists(H + "results/ml_%s.npz" % name):
    o2 = np.load(H + "results/ml_%s.npz" % name)["O"]
    M["I machine l."] = shape(o2[:, 0], o2[:, 1], o2[:, 2])
for t in sys.argv[2:] or [""]:
    t = "" if t == "-" else "_" + t if t else ""
    M["new" + t], h, o = new(t)
print("\n%s: %d events in the strict cut; mm, MC (true values known)" % (name, sel.sum()))
print(
    "%-14s %27s %27s %27s %10s %9s %9s %9s %8s"
    % (
        "",
        "end error med  90%  >5mm",
        "alpha end med  90%  >5mm",
        "vertex med  90%  >5mm",
        "wrong way",
        "length-t",
        "alpha-t",
        "2nd-t",
        "|u+v+w|",
    )
)
ER = {}
for k, m in M.items():
    s = sel & np.isfinite(m["A"]).all(1)
    a, c, v = m["A"][s], m["C"][s], m["V"][s]
    A1, C1, V1 = A[s], far[s], V[s]
    d1 = np.maximum(N(a - A1, axis=1), N(c - C1, axis=1))
    d2 = np.maximum(N(a - C1, axis=1), N(c - A1, axis=1))
    e = np.concatenate(
        [
            np.where(d1 <= d2, N(a - A1, axis=1), N(a - C1, axis=1)),
            np.where(d1 <= d2, N(c - C1, axis=1), N(c - A1, axis=1)),
        ]
    )
    st = lambda x: "%7.2f %6.2f %6.1f%%" % (
        md(x),
        np.nanpercentile(x, 90),
        100 * (np.nan_to_num(x, nan=99) > 5).mean(),
    )
    w = d1 > d2
    LT = N(A1 - C1, axis=1)
    ER[k] = dict(
        ends=e,
        alpha=N(a - A1, axis=1),
        vertex=np.nan_to_num(N(v - V1, axis=1), nan=99),
        wrong=w,
        dL=N(a - c, axis=1) - LT,
    )
    print(
        "%-14s %27s %27s %27s %9.1f%% %9.2f %9.2f %9.2f"
        % (
            k,
            st(e),
            "-" if k == "pre-filter" else st(N(a - A1, axis=1)),
            "-" if k == "pre-filter" else st(N(v - V1, axis=1)),
            np.nan if k == "pre-filter" else 100 * w.mean(),
            md(N(a - c, axis=1) - LT),
            np.nan if k == "pre-filter" else md(N(a - v, axis=1) - N(A1 - V1, axis=1)),
            np.nan if k == "pre-filter" else md(N(c - v, axis=1) - N(C1 - V1, axis=1)),
        ),
        "(%d)" % s.sum(),
    )
if "new" in "".join(M):
    s = sel & (h >= 0)
    print(
        "chosen reaction in the cut: 16O %.1f%% 12C %.1f%% alpha %.1f%%"
        % tuple(100 * (h[s] == k).mean() for k in range(3)),
        "| medians: ln gains",
        np.round(md(np.array([o[s, (0 if O16 else 30) + k] for k in (15, 16, 17)]), 1), 3),
        "ln range %.3f ln sigma %.3f" % tuple(md(o[s, (0 if O16 else 30) + k]) for k in (14, 18)),
        "cost/pixel %.2f" % md(o[s, 0 if O16 else 30] / o[s, 90]),
    )
np.savez(
    H + "results/errors_%s.npz" % name,
    **{k + "|" + q: x for k, d in ER.items() for q, x in d.items()},
)
