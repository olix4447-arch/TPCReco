"""core.py - PreFit3D: fits a complete event (alpha + 12C or alpha + 2 alpha) to the pixels of the planes U, V, W at the same time.
Model of an event: vertex, direction and energy (two-body kinematics, boost of the gamma beam), mean energy loss along the arms, diffusion, strips, strip saturation, AGET pulse. Nothing in the data is changed."""

import math, numpy as np
from numba import njit

NS = (132, 225, 226)
Y0 = np.array([-98.25, -168.00002, -168.74998])
PITCH = 1.5
T0 = -50.39104
DT = 0.19684
RB = 3
CELL = RB * DT
NT = 512 // RB
V_NS = 0.004921
# (x, y) -> axis of the plane [mm]
AX = np.array([[0.0, 1.0], [math.sqrt(3) / 2, -0.5], [-math.sqrt(3) / 2, -0.5]])
# MeV
MA, MC, MO, MBE = 3727.4, 11174.9, 14895.1, 7454.85
Q_O, Q_C, Q_BE = 7.1619, 7.3666, 0.0918
HYP = {"16O": 0, "12C": 1, "alpha": 2}
# x y z  a b  ln T  ln range scale  ln gU gV gW  ln sigma  c d (direction of the 8Be decay)  e f
# (bend of the alpha track by scattering: shift of its end [mm])  g h (angle of the 12C against the
# alpha, scattering)  i j (kink: shift of the end of the track by one scattering at the point S0
# [mm])  S0 - 0.6 (position of the kink, 0 = vertex, 1 = end)
NPAR = 20
# table of the pulse for the widths WS0 + k WDS (1 = drift over 9.8 cm, as for the beam)
KLOW, KLEN = -8, 25
WS0, WDS, WN = 0.5, 0.1, 21


def time_kernel(peak=224.8, sigz=0.803, sigl=0.2187 * math.sqrt(9.8)):
    """response of a point charge in cells of CELL: AGET shape (as the MC v5) x Gauss(sigZ + longitudinal diffusion); its mean is moved to zero"""
    f = 2.0
    x = np.arange(-6000, 12000) * f / peak
    s = np.where(
        (x > 0) & (x < math.pi),
        np.exp(-3 * np.abs(x)) * np.abs(x) ** 3 * np.sin(np.clip(x, 0, math.pi)),
        0,
    )
    s /= s.sum()
    g = math.hypot(sigz, sigl) / V_NS / f
    y = np.arange(-int(5 * g), int(5 * g) + 1)
    g = np.exp(-0.5 * (y / g) ** 2)
    s = np.convolve(s, g / g.sum(), "same")
    t = np.arange(-6000, 12000) * f * V_NS
    t = t - (s * t).sum()
    c = np.concatenate([[0], np.cumsum(s)])
    e = np.concatenate([t, [t[-1] + f * V_NS]]) - f * V_NS / 2
    k = np.arange(KLOW, KLOW + KLEN + 1) * CELL
    return np.diff(np.interp(k, e, c))


def kernel_table():
    """pulse for several drift distances: the diffusion (along and across the drift) grows as the square root of the distance, width = sqrt(distance / 9.8 cm)"""
    return np.array(
        [time_kernel(sigl=0.2187 * math.sqrt(9.8) * (WS0 + k * WDS)) for k in range(WN)]
    )


class Tables:
    """range [mm] of alpha and 12C against energy, and visible energy between the end of the track and the residual range r (grid DR)"""

    DR = 0.05
    N = 1200
    R0 = -3.0
    # largest energy of a particle in the table [MeV]
    EMAX = 2.4

    def __init__(self, f, yields=True, ay0=0.12689, ay1=0.4, cyC=0.86684, cyB=0.133):
        rows = [l.split() for l in open(f)]
        R = np.array([[float(v) for v in r[1:]] for r in rows if r[0] == "R"])
        D = np.array([[float(v) for v in r] for r in rows if r[0] != "R"])
        self.E = np.linspace(0, self.EMAX, int(round(self.EMAX / 0.005)) + 1)
        self.range = np.zeros((2, len(self.E)))
        self.vis = np.zeros((2, self.N))
        r = self.R0 + np.arange(self.N) * self.DR
        for k, z in enumerate((2, 6)):
            d = D[D[:, 0] == z]
            w = d[:, 3] > 30
            x, y = d[w, 1], d[w, 2]
            cum = np.concatenate([[0], np.cumsum(y) * 0.2])
            edge = np.concatenate([x - 0.1, [x[-1] + 0.1]])
            # energy left at residual r
            slope = y[-5:].mean()
            m = np.interp(r, edge, cum)
            m = np.where(r > edge[-1], cum[-1] + slope * (r - edge[-1]), m)
            e, l = R[R[:, 0] == z, 1], R[R[:, 0] == z, 2]
            b = np.linspace(e.min(), e.max(), 25)
            i = np.digitize(e, b)
            c = [
                (np.median(e[i == j]), np.median(l[i == j]))
                for j in range(1, 25)
                if (i == j).sum() > 8
            ]
            ce, cl = np.array(c).T
            o = np.argsort(ce)
            ce, cl = ce[o], cl[o]
            low = np.interp(self.E, m, r)
            a = np.interp(self.E, ce, cl)
            a = np.where(
                self.E < ce[0], np.maximum(low, 0) * cl[0] / max(np.interp(ce[0], m, r), 0.1), a
            )
            s = (cl[-1] - cl[-4]) / (ce[-1] - ce[-4])
            a = np.where(self.E > ce[-1], cl[-1] + s * (self.E - ce[-1]), a)
            self.range[k] = np.maximum.accumulate(np.maximum(a, 0))
            mid = (m[1:] + m[:-1]) / 2
            yl = (
                np.ones_like(mid)
                if not yields
                else (
                    1 - ay0 * np.exp(-mid / ay1)
                    if z == 2
                    else cyC / (1 + cyB * np.sqrt(np.maximum(mid, 0) / 0.68))
                )
            )
            self.vis[k, 1:] = np.cumsum(np.diff(m) * yl)
        self.E_step = self.E[1]


@njit(cache=True, fastmath=True)
def basis(u):
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.8 else np.array([1.0, 0.0, 0.0])
    e = np.cross(u, a)
    e /= math.sqrt((e * e).sum())
    return e, np.cross(u, e)


@njit(cache=True, fastmath=True)
def lin(t, x):
    i = int(x)
    i = 0 if x < 0 else min(i, len(t) - 2)
    return t[i] + (x - i) * (t[i + 1] - t[i]) if x > 0 else t[0]


@njit(cache=True, fastmath=True)
def particles(h, p, u, w, beam, RNG, eStep):
    """-> number of particles, per particle: table (0 alpha, 1 12C), range, direction (3), energy.   beam = +1 / -1: the photons go along +x / -x, 0: no boost"""
    P = np.zeros((3, 12))
    T = math.exp(p[5])
    lam = math.exp(p[6])
    e1, e2 = basis(u)
    d = u + p[3] * e1 + p[4] * e2
    d /= math.sqrt((d * d).sum())
    V = np.zeros((3, 3))
    m = np.zeros(3)
    n = 1
    if h == 2:
        v = math.sqrt(2 * T / MA)
        V[0] = v * d
        m[0] = MA
    elif h == 0:
        n = 2
        Ea = T * MC / (MA + MC)
        V[0] = math.sqrt(2 * Ea / MA) * d
        V[1] = -V[0] * MA / MC
        m[0], m[1] = MA, MC
        V[:, 0] += beam * (T + Q_O) / MO
    else:
        n = 3
        Ea = T * MBE / (MA + MBE)
        V[0] = math.sqrt(2 * Ea / MA) * d
        b = -V[0] * MA / MBE
        f1, f2 = basis(w)
        q = w + p[11] * f1 + p[12] * f2
        q /= math.sqrt((q * q).sum())
        q *= math.sqrt(Q_BE / MA)
        V[1] = b + q
        V[2] = b - q
        m[:] = MA
        V[:, 0] += beam * (T + Q_C) / (3 * MA)
    for i in range(n):
        s = math.sqrt((V[i] ** 2).sum())
        E = 0.5 * m[i] * s * s
        k = 1 if (h == 0 and i == 1) else 0
        P[i, 0] = k
        P[i, 1] = lam * lin(RNG[k], E / eStep)
        P[i, 2:5] = V[i] / s
        P[i, 5] = E
    P[0, 6:9] = p[13] * e1 + p[14] * e2
    P[0, 9:12] = p[17] * e1 + p[18] * e2
    if h == 0:
        P[1, 2:5] += p[15] * e1 + p[16] * e2
        P[1, 2:5] /= math.sqrt((P[1, 2:5] ** 2).sum())
    return n, P


@njit(cache=True, fastmath=True)
def hinge(s, s0, w):
    """rounded kink: 0 before s0 - w, an arc between s0 - w and s0 + w, a straight line after it (w = 0: a sharp kink)"""
    return max(0.0, s - s0) if abs(s - s0) >= w else (s - s0 + w) ** 2 / (4 * w)


@njit(cache=True, fastmath=True)
def model(h, p, u, w, beam, RNG, VIS, eStep, DR, R0, kern, cal, lo, n, M, sat):
    """expected charge of the pixels.  lo: first strip of U, V, W and first time cell; n: numbers; M: output (3, max strips, cells)"""
    M[:] = 0
    k3, P = particles(h, p, u, w, beam, RNG, eStep)
    lam = math.exp(p[6])
    sig = cal[4] * math.exp(p[10])
    hf, hs = cal[5], math.hypot(sig, cal[6])
    cap, sp, relR, relL = cal[7], cal[8], cal[9], cal[10]
    q1, dec = cal[11], cal[12]
    nt = n[3]
    # pulse for this drift distance
    xk = min(max((math.exp(p[10]) - WS0) / WDS, 0.0), WN - 1.001)
    ik = int(xk)
    K1 = (1 - xk + ik) * kern[ik] + (xk - ik) * kern[ik + 1]
    s0k = 0.6 + p[19]
    kw = cal[13]
    kn = hinge(1.0, s0k, kw)
    # weights of the strips for a charge at (i + .5) / NG of a strip
    HW = 6
    NG = 40
    W = np.zeros((NG, 2 * HW + 1))
    s1, s2 = 1 / (sig * math.sqrt(2)), 1 / (hs * math.sqrt(2))
    for i in range(NG):
        c = np.zeros(2 * HW + 2)
        for j in range(2 * HW + 2):
            x = (j - HW - (i + 0.5) / NG) * PITCH
            c[j] = 0.5 * ((1 - hf) * math.erf(x * s1) + hf * math.erf(x * s2))
        for j in range(2 * HW + 1):
            W[i, j] = c[j + 1] - c[j]
    g = (
        np.array([math.exp(p[7]) * cal[0], math.exp(p[8]) * cal[1], math.exp(p[9]) * cal[2]])
        * cal[3]
    )
    D = np.zeros((nt,))
    O = np.zeros((nt,))
    for a in range(k3):
        k = int(P[a, 0])
        R = P[a, 1]
        ext = -R0 * 0.8 * lam
        m = max(6, int((R + ext) / 0.45))
        ds = (R + ext) / m
        prev = lin(VIS[k], (R / lam - R0) / DR)
        for i in range(m):
            nxt = lin(VIS[k], ((R - (i + 1) * ds) / lam - R0) / DR)
            q = prev - nxt
            prev = nxt
            if q <= 0:
                continue
            s = (i + 0.5) * ds
            sr = min(s / R, 1.2) if R > 1 else 0.0
            b2 = sr * sr
            b3 = hinge(sr, s0k, kw) / kn
            x, y, z = (
                p[0] + s * P[a, 2] + b2 * P[a, 6] + b3 * P[a, 9],
                p[1] + s * P[a, 3] + b2 * P[a, 7] + b3 * P[a, 10],
                p[2] + s * P[a, 4] + b2 * P[a, 8] + b3 * P[a, 11],
            )
            tc = (z - T0) / CELL - lo[3]
            it = int(math.floor(tc))
            ft = tc - it
            if it < 0 or it + 1 >= nt:
                continue
            for d in range(3):
                v = (AX[d, 0] * x + AX[d, 1] * y - Y0[d]) / PITCH + 0.5 - lo[d]
                iv = int(math.floor(v))
                r = W[int((v - iv) * NG)]
                qq = q * g[d]
                for j in range(2 * HW + 1):
                    c = iv + j - HW
                    if 0 <= c < n[d]:
                        M[d, c, it] += qq * r[j] * (1 - ft)
                        M[d, c, it + 1] += qq * r[j] * ft
    for d in range(3):
        for c in range(n[d]):
            I = M[d, c]
            tot = 0.0
            for t in range(nt):
                tot += I[t]
            if tot < 1.0:
                for t in range(nt):
                    I[t] = 0
                continue
            # saturation of a strip, as in the MC v21 / v5
            if sat and tot > 0.12 * cap:
                cum = pf = out = 0.0
                for t in range(nt):
                    q = I[t]
                    cum += q
                    if cum <= 0:
                        continue
                    f = cum / (1 + (cum / cap) ** sp) ** (1 / sp)
                    rel = relR * RB * (1 - math.exp(-max(cum - f - out, 0.0) / relL))
                    out += rel
                    I[t] = f - pf + rel
                    pf = f
            for t in range(nt):
                D[t] = I[t]
                O[t] = 0
            for t in range(nt):
                if D[t] != 0:
                    for j in range(max(0, -(t + KLOW)), min(KLEN, nt - t - KLOW)):
                        O[t + KLOW + j] += D[t] * K1[j]
            mm = 0.0
            for t in range(nt):
                mm = mm * dec + O[t]
                I[t] = (1 - q1) * O[t] + q1 * (1 - dec) * mm
    return M


@njit(cache=True, fastmath=True)
def cost(M, X, n, s0, frac, huber):
    """-2 ln L of the pixels: normal errors sqrt(s0^2 + (frac model)^2), linear beyond `huber` sigma (tracks that are not in the model)"""
    c = 0.0
    for d in range(3):
        for i in range(n[d]):
            for t in range(n[3]):
                m = M[d, i, t]
                v = s0[d] ** 2 + (frac * m) ** 2
                r = (X[d, i, t] - m) / math.sqrt(v)
                a = abs(r)
                c += (r * r if a < huber else 2 * huber * a - huber * huber) + math.log(
                    v / s0[d] ** 2
                )
    return c


@njit(cache=True, fastmath=True)
def fit(
    h,
    p,
    u,
    w,
    X,
    lo,
    n,
    s0,
    frac,
    huber,
    prior,
    beam,
    RNG,
    VIS,
    eStep,
    DR,
    R0,
    kern,
    cal,
    sat,
    nit,
    step,
    free,
    ltmax,
):
    """Levenberg-Marquardt with numerical derivatives; the directions u (alpha) and w (8Be decay) are the origin of the parameters a b c d and move with every step"""
    S = X.shape
    M = np.zeros(S)
    M2 = np.zeros(S)
    J = np.zeros((NPAR, S[0], S[1], S[2]))
    p = p.copy()
    u = u.copy()
    w = w.copy()

    def pr(q):
        c = 0.0
        for i in range(NPAR):
            if prior[i] > 0:
                c += (q[i] / prior[i]) ** 2
        return c

    model(h, p, u, w, beam, RNG, VIS, eStep, DR, R0, kern, cal, lo, n, M, sat)
    best = cost(M, X, n, s0, frac, huber) + pr(p)
    mu = 1e-2
    H = np.zeros((NPAR, NPAR))
    it = 0
    while it < nit:
        it += 1
        for k in range(NPAR):
            if free[k]:
                q = p.copy()
                q[k] += step[k]
                model(h, q, u, w, beam, RNG, VIS, eStep, DR, R0, kern, cal, lo, n, J[k], sat)
                J[k] = (J[k] - M) / step[k]
        H[:] = 0
        G = np.zeros(NPAR)
        g = np.zeros(NPAR)
        for d in range(3):
            for i in range(n[d]):
                for t in range(n[3]):
                    m = M[d, i, t]
                    v = s0[d] ** 2 + (frac * m) ** 2
                    r = X[d, i, t] - m
                    a = abs(r) / math.sqrt(v)
                    y = (1.0 if a < huber else huber / a) / v
                    if m < 0.02 * s0[d]:
                        continue
                    for k in range(NPAR):
                        g[k] = J[k, d, i, t] if free[k] else 0.0
                    for k in range(NPAR):
                        if g[k] == 0:
                            continue
                        G[k] += y * r * g[k]
                        for l in range(k + 1):
                            H[k, l] += y * g[k] * g[l]
        for k in range(NPAR):
            for l in range(k):
                H[l, k] = H[k, l]
            if prior[k] > 0:
                H[k, k] += 1 / prior[k] ** 2
                G[k] -= p[k] / prior[k] ** 2
            if not free[k] or H[k, k] <= 0:
                H[k, :] = 0
                H[:, k] = 0
                H[k, k] = 1
                G[k] = 0
        ok = False
        for tr in range(6):
            A = H.copy()
            for k in range(NPAR):
                A[k, k] *= 1 + mu
            dp = np.linalg.solve(A, G)
            for k, lim in (
                (0, 6.0),
                (1, 6.0),
                (2, 6.0),
                (3, 0.4),
                (4, 0.4),
                (5, 0.3),
                (6, 0.1),
                (7, 0.2),
                (8, 0.2),
                (9, 0.2),
                (10, 0.3),
                (11, 0.7),
                (12, 0.7),
                (13, 2.0),
                (14, 2.0),
                (15, 0.3),
                (16, 0.3),
                (17, 1.5),
                (18, 1.5),
                (19, 0.1),
            ):
                dp[k] = min(lim, max(-lim, dp[k]))
            q = p + dp
            q[5] = min(ltmax, max(math.log(0.12), q[5]))
            q[10] = min(math.log(2.45), max(math.log(0.55), q[10]))
            q[19] = min(0.32, max(-0.45, q[19]))
            model(h, q, u, w, beam, RNG, VIS, eStep, DR, R0, kern, cal, lo, n, M2, sat)
            c = cost(M2, X, n, s0, frac, huber) + pr(q)
            if c < best:
                ok = True
                break
            mu = max(mu, 1e-3) * 6
        if not ok:
            break
        gain = best - c
        best = c
        p = q
        M, M2 = M2, M
        mu = max(mu * 0.25, 1e-6)
        e1, e2 = basis(u)
        b1 = p[13] * e1 + p[14] * e2
        b3 = p[17] * e1 + p[18] * e2
        b2 = p[15] * e1 + p[16] * e2
        u = u + p[3] * e1 + p[4] * e2
        u /= math.sqrt((u * u).sum())
        p[3] = p[4] = 0
        e1, e2 = basis(u)
        p[13], p[14], p[15], p[16] = (
            (b1 * e1).sum(),
            (b1 * e2).sum(),
            (b2 * e1).sum(),
            (b2 * e2).sum(),
        )
        p[17], p[18] = (b3 * e1).sum(), (b3 * e2).sum()
        f1, f2 = basis(w)
        w = w + p[11] * f1 + p[12] * f2
        w /= math.sqrt((w * w).sum())
        p[11] = p[12] = 0
        if gain < 0.2:
            break
    return best, p, u, w, M, H, it
