#!/usr/bin/env python3
"""methods1d.py SAMPLE [PROCESSES] - the simpler ideas, all built on the pre-filter: only the charge profile dQ/dx along the axis of the track is used.
D  ends of the pre-filter, vertex and direction of shu projected on this axis
E  axis of the pre-filter, templates of dQ/dx (alpha + 12C, alpha + 2 alpha) fitted to the profile: vertex, direction and ends
F  the same with the axis from the moments of the charge (no end points)
K  axis of the pre-filter, no model: ends = 12 % edges, direction = side with less charge per mm (first moment, dxdQ), vertex = steepest rise of dQ/dx
Output: results/m1d_SAMPLE.npz with V_x A_x C_x (n, 3) for x = D E F K, H_x reaction, prof (n, 3, 80) profiles for the machine learning"""

import sys
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))  # common.py and core.py
from common import *
from multiprocessing import Pool

BW = 0.5
NB = 200
S0 = -NB * BW / 2
sgrid = S0 + (np.arange(NB) + 0.5) * BW
F0 = Fitter(core.Tables(H + "results/bragg_geant.txt"), cal())


def templates(sig=1.25):
    TT, HH, TP, OFF = [], [], [], []
    g = np.exp(-0.5 * (np.arange(-12, 13) * BW / sig) ** 2)
    g /= g.sum()
    for h in (0, 1):
        for T in np.exp(np.linspace(math.log(0.35), math.log(2.4), 45)):
            p = np.zeros(NPAR)
            p[5] = math.log(T)
            n, P = core.particles(
                h,
                p,
                np.array([0, 0, 1.0]),
                np.array([0, 1.0, 0]) if h else np.array([0, 0, 1.0]),
                0.0,
                F0.T.range,
                F0.T.E_step,
            )
            q = np.zeros(NB)
            e = []
            for a in P[:n]:
                b = np.linspace(0, a[1] + 2, 400)
                w = -np.diff(F0.vis(int(a[0]), a[1] - b))
                np.add.at(
                    q,
                    np.clip(((((b[1:] + b[:-1]) / 2) * a[4] - S0) / BW).astype(int), 0, NB - 1),
                    w,
                )
                e.append(a[1] * a[4])
            TT.append(np.convolve(q, g, "same"))
            HH.append(h)
            TP.append(T)
            OFF.append((e[0], min(e[1:])))
    return np.array(TT), np.array(HH), np.array(TP), np.array(OFF)


TT, HH, TP, OFF = templates()
FT = np.conj(np.fft.rfft(np.concatenate([TT, TT[:, ::-1]]), 2 * NB))
NT2 = (TT**2).sum(1)
NT2 = np.concatenate([NT2, NT2])


def profile(Q, C, c, u):
    """charge of the pixels of the core against the position along the axis (c, u), every plane separately"""
    R = np.zeros((3, NB))
    wt = np.zeros(3)
    for d in range(3):
        a = AX[d] @ u[:2]
        b = u[2]
        l2 = a * a + b * b
        i, t = np.nonzero(C[d])
        q = Q[d][i, t]
        if l2 < 0.06:
            continue
        s = ((strip_mm(d, i) - AX[d] @ c[:2]) * a + (cell_z(t) - c[2]) * b) / l2
        k = ((s - S0) / BW).astype(int)
        ok = (k >= 0) & (k < NB)
        f = s / BW - S0 / BW - 0.5 - np.floor(s / BW - S0 / BW - 0.5)
        j = np.floor(s / BW - S0 / BW - 0.5).astype(int)
        ok = (j >= 0) & (j < NB - 1)
        np.add.at(R[d], j[ok], (q * (1 - f))[ok])
        np.add.at(R[d], j[ok] + 1, (q * f)[ok])
        wt[d] = l2**2
        R[d] = np.convolve(R[d], np.ones(3) / 3, "same")
    return R, wt


def tfit(R, wt):
    q = (R * (wt / np.maximum(R.sum(1), 1))[:, None]).sum(0)
    q /= max(q.sum(), 1e-9)
    f = np.fft.rfft(q, 2 * NB)
    cc = np.fft.irfft(f[None] * FT, 2 * NB)
    a = cc / NT2[:, None]
    red = cc * a
    k, s = np.unravel_index(red.argmax(), red.shape)
    s = s if s < NB else s - 2 * NB
    g = -1 if k >= len(TT) else 1
    k = k % len(TT)
    v = s * BW * 1.0
    return v if g > 0 else v, g, k


def one(a):
    ev, P, SV, SA = a
    Q, s0, C = clean(load(ev))
    O = np.full((4, 10), np.nan)
    pr = np.zeros((3, NB))
    if C is None:
        return O, pr, np.zeros(6)
    c, ax, rms, W, clo = moments(Q, C, s0)
    m = (P[0] + P[1]) / 2
    L = np.linalg.norm(P[1] - P[0])
    pu = (P[1] - P[0]) / max(L, 1e-6)
    lin = lambda s, c, u: c + s * u
    if np.isfinite(SV).all() and L > 1:
        v = float(np.clip((SV - m) @ pu, -L / 2, L / 2))
        g = 1 if np.linalg.norm(SA - P[1]) < np.linalg.norm(SA - P[0]) else -1
        O[0] = [*lin(v, m, pu), *lin(g * L / 2, m, pu), *lin(-g * L / 2, m, pu), -1]
    for j, (c1, u1) in ((1, (m, pu)), (2, (c, ax))):
        if not np.isfinite(c1).all():
            continue
        R, wt = profile(Q, C, c1, u1)
        v, g, k = tfit(R, wt)
        O[j] = [
            *lin(v, c1, u1),
            *lin(v + g * OFF[k, 0], c1, u1),
            *lin(v + g * OFF[k, 1], c1, u1),
            HH[k],
        ]
        if j == 1:
            q = (R * wt[:, None]).sum(0)
            q = np.convolve(q, np.ones(3) / 3, "same")
            top = np.sort(q)[-8:].mean()
            i = np.nonzero(q > 0.12 * top)[0]
            a0, a1 = sgrid[i[0]], sgrid[i[-1]]
            x = (q * sgrid)[i].sum() / q[i].sum()
            g = -1 if x > (a0 + a1) / 2 else 1
            dq = np.gradient(q) * -g
            w = (sgrid > a0 + 4) & (sgrid < a1 - 4)
            v = sgrid[np.argmax(np.where(w, dq, -1e30))] if w.any() else (a0 + a1) / 2
            e = (a1, a0) if g > 0 else (a0, a1)
            O[3] = [*lin(v, c1, u1), *lin(e[0], c1, u1), *lin(e[1], c1, u1), -1]
        else:
            pr = R
    return O, pr, np.array([*c, *ax])


if __name__ == "__main__":
    name = sys.argv[1]
    S = sample(name)
    Z = (
        np.load(H + "results/old_%s.npz" % name)
        if os.path.exists(H + "results/old_%s.npz" % name)
        else None
    )
    nan = np.full((len(S), 3), np.nan)
    J = [
        (
            (S[i], Z["P"][i], Z["SV"][i], Z["SA"][i])
            if Z is not None
            else (S[i], np.full((2, 3), np.nan), nan[i], nan[i])
        )
        for i in range(len(S))
    ]
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
        R = p.map(one, J, chunksize=20)
    O = np.array([r[0] for r in R])
    np.savez(
        H + "results/m1d_%s.npz" % name,
        O=O,
        prof=np.array([r[1] for r in R], "f4"),
        axis=np.array([r[2] for r in R]),
    )
    print(name, len(S), "done")
