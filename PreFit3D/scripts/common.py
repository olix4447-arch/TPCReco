"""common.py - samples, cleaning, seeds and the complete fit (methods F, G, H)"""

import json, math, os, sys, numpy as np
from scipy import ndimage

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
sys.path.insert(0, H + "scripts")
import core
from core import NS, Y0, PITCH, T0, DT, RB, CELL, NT, AX, NPAR

SIZE = sum(NS) * 512
KERN = core.kernel_table()
CAL0 = dict(
    gU=0.8805,
    gV=1.0675,
    gW=1.0651,
    scale=637918.0 / 3,
    sig=1.03,
    hf=0.0477,
    hs=2.276,
    cap=55582.0,
    sp=4.1376,
    relR=39.0,
    relL=13188.7,
    tail=0.05775,
    dec=math.exp(-CELL / core.V_NS / 3568.9),
    kw=0.2,
)
# free parameters of the main version (per reaction).  18 (flag par=18): also the range scale and
# the gains of U, V, W, otherwise they stay at the calibration
MAIN = 14
# names of the results in results/
TAGS = {14: "final7", 18: "final6"}
TAG = TAGS[MAIN]
# parts of the model that can be switched off (never done in the main version): indices of their
# parameters.  A part that is off stays at its starting value: the width of the track as for the
# beam (drift 9.8 cm), no bend, no kink, the 12C exactly opposite to the alpha (16O only)
# largest reaction energy T of the fit [MeV] (flag tmax=).  Above TMAX the table of the ranges must reach
# higher too: function tables
TMAX = 3.2
PARTS = {"width": (10,), "bend": (13, 14), "kink": (17, 18, 19), "angle": (15, 16)}


def cal(**k):
    c = dict(CAL0, **k)
    return np.array(list(c.values()))


def tables(tmax=TMAX, **k):
    """range tables: up to tmax = 3.2 MeV the table of 8.26 MeV, above it bragg_wide.txt (Geant4, alpha up to about 2.8 MeV, for 9.84 MeV and 17O / 18O)"""
    if tmax <= TMAX:
        return core.Tables(H + "results/bragg_geant.txt", **k)
    core.Tables.EMAX = round(0.8 * tmax + 0.1, 2)
    core.Tables.N = 1200 + int(1000 * (tmax - TMAX))
    return core.Tables(H + "results/bragg_wide.txt", **k)


def sample(name):
    """-> list of (file, offset in int16 of the first pixel) of every event, and identifiers"""
    R = []
    if name.split("_")[0] in ("v4", "v5"):
        f = H + "maps/%s/maps.i16" % name
        return [(f, i * SIZE) for i in range(os.path.getsize(f) // 2 // SIZE)]
    i = 0
    while os.path.exists(H + "maps/%s_%d.bin" % (name, i)):
        f = H + "maps/%s_%d.bin" % (name, i)
        R += [
            (f, 8 + j * (12 + SIZE) + 12)
            for j in range((os.path.getsize(f) - 16) // (24 + 2 * SIZE))
        ]
        i += 1
    return R


def load(ev):
    x = np.fromfile(ev[0], "<i2", SIZE, offset=2 * ev[1]).astype(np.float64) / 4
    o = 0
    P = []
    # strips x cells of 3 time bins
    for n in NS:
        a = x[o : o + n * 512].reshape(512, n).T
        o += n * 512
        P.append(a[:, : NT * RB].reshape(n, NT, RB).sum(2))
    return P


def clean(P, rel=0.07, near=30):
    """1. base line of every time cell (median of the strips) and noise;  2. core of the track in every plane: connected pixels above a threshold relative to the strongest signal;
    3. cross-talk: a band of the same time cells on many strips next to the track, estimated from the strips beside the core and subtracted (only inside the algorithm);  4. the core once more"""
    s0, Q = np.zeros(3), []
    for d, a in enumerate(P):
        q = a[:, 4 : NT - 4]
        s = 1.4826 * np.median(np.abs(q - np.median(q)))
        med = np.median(np.where(np.abs(a) < 4 * s, a, 0), axis=0)
        a = a - med
        s0[d] = max(5.0, 1.4826 * np.median(np.abs(a[:, 4 : NT - 4])))
        a[:, :3] = 0
        a[:, -3:] = 0
        Q.append(a)

    def core_of(Q):
        sm = [ndimage.uniform_filter(a, 3) for a in Q]
        t = sum(np.sort(a, 0)[-6:].sum(0) for a in sm)
        tm = int(np.convolve(t, np.ones(5), "same").argmax())
        C = []
        for d, a in enumerate(Q):
            m = sm[d] > max(1.8 * s0[d], rel * sm[d].max())
            lab, k = ndimage.label(m, np.ones((3, 3)))
            if k == 0:
                return None
            q = ndimage.sum(a * (np.abs(np.arange(NT) - tm) < 45), lab, np.arange(1, k + 1))
            b = 1 + int(q.argmax())
            keep = lab == b
            i, j = np.nonzero(keep)
            for e in range(1, k + 1):
                if e != b and q[e - 1] > 0.04 * q[b - 1]:
                    x, y = np.nonzero(lab == e)
                    w = np.hypot(
                        (x[:, None] - i[None, ::3]) * PITCH, (y[:, None] - j[None, ::3]) * CELL
                    ).min()
                    if w < 4:
                        keep |= lab == e
            C.append(ndimage.binary_dilation(keep, np.ones((3, 3))))
        return C

    C = core_of(Q)
    if C is None:
        return Q, s0, None
    for d, a in enumerate(Q):
        m = ndimage.binary_dilation(C[d], np.ones((5, 3)))
        i, t = np.nonzero(C[d])
        lo, hi = max(0, i.min() - near), min(NS[d], i.max() + near + 1)
        x = np.ma.array(a[lo:hi], mask=m[lo:hi])
        n = (~m[lo:hi]).sum(0)
        b = np.where(n > 8, np.ma.median(x, axis=0).filled(0), 0)
        Q[d] = a - np.where((np.arange(NT) >= t.min() - 12) & (np.arange(NT) <= t.max() + 20), b, 0)
    return Q, s0, core_of(Q)


def strip_mm(d, i):
    return Y0[d] + i * PITCH


def cell_z(t):
    return T0 + (np.asarray(t) + 0.5) * CELL


A3 = np.linalg.pinv(AX)


def moments(Q, C, s0):
    """centroid, axis and spread of the charge in 3D from the first and second moments of the three planes (no end points are needed)"""
    u, z, uu, uz, zz, W, su = [np.zeros(3) for _ in range(7)]
    for d in range(3):
        i, t = np.nonzero(C[d])
        q = np.maximum(Q[d][i, t], 0)
        W[d] = q.sum()
        x, y = strip_mm(d, i), cell_z(t)
        u[d], z[d] = (q * x).sum() / W[d], (q * y).sum() / W[d]
        uu[d], uz[d], zz[d] = (
            (q * (x - u[d]) ** 2).sum() / W[d],
            (q * (x - u[d]) * (y - z[d])).sum() / W[d],
            (q * (y - z[d]) ** 2).sum() / W[d],
        )
    # minus the diffusion
    c = np.array([*(A3 @ u), z.mean()])
    uu = uu - 1.6
    zzm = zz.mean() - 2.6
    M = np.array([[a[0] ** 2, 2 * a[0] * a[1], a[1] ** 2] for a in AX])
    xx, xy, yy = np.linalg.solve(M, uu)
    xz, yz = A3 @ uz
    V = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zzm]])
    l, e = np.linalg.eigh(V)
    return c, e[:, -1], math.sqrt(max(l[-1], 1.0)), W, float(u.sum())


class Fitter:
    def __init__(
        s,
        tables,
        calib,
        sat=True,
        frac=0.10,
        huber=3.0,
        prior=(0.004, 0.004, 0.5, 0.5, 0.1, 0.4),
        beam=-1.0,
        gate=100.0,
        par=MAIN,
        off=(),
        tmax=TMAX,
    ):
        if par not in TAGS:
            raise ValueError("par: 14 or 18")
        # names of the parts of PARTS that are not fitted (flags width=0 bend=0 kink=0 angle=0)
        s.off_parts = tuple(off)
        s.fixed = [k for a in s.off_parts for k in PARTS[a]]
        s.par = par
        s.tmax = tmax
        s.T = tables
        s.cal = calib
        s.sat = sat
        s.frac = frac
        s.huber = huber
        s.beam = beam
        s.gate = gate
        s.prior = np.zeros(NPAR)
        s.prior[6] = prior[0]
        s.prior[7:10] = prior[1]
        s.prior[10] = prior[2]
        s.prior[13:15] = prior[3]
        s.prior[15:17] = prior[4]
        s.prior[17:19] = prior[5]
        s.prior[19] = 0.3
        s.step = np.array(
            [
                0.15,
                0.15,
                0.15,
                0.01,
                0.01,
                0.01,
                0.01,
                0.01,
                0.01,
                0.01,
                0.02,
                0.05,
                0.05,
                0.15,
                0.15,
                0.02,
                0.02,
                0.1,
                0.1,
                0.02,
            ]
        )
        g = s.cal[:3].mean() * s.cal[3]
        s.vis = lambda k, r: np.interp(
            r, core.Tables.R0 + np.arange(core.Tables.N) * core.Tables.DR, s.T.vis[k]
        )
        s.mev = 1 / (s.cal[3] * s.cal[:3].sum())
        # distance vertex - centroid of the charge along the alpha direction and rms, against T
        s.off = {}
        for h in (0, 1, 2):
            r = []
            for T in np.linspace(0.2, 2.6, 49) if tmax <= TMAX else np.arange(0.2, tmax, 0.05):
                p = np.zeros(NPAR)
                p[5] = math.log(T)
                n, P = core.particles(
                    h, p, np.array([0, 0, 1.0]), np.array([0, 0, 1.0]), 0.0, s.T.range, s.T.E_step
                )
                q = x = xx = 0.0
                for a in P[:n]:
                    b = np.linspace(0, a[1] + 1, 60)
                    m = (b[1:] + b[:-1]) / 2
                    w = -np.diff(s.vis(int(a[0]), a[1] - b))
                    q += w.sum()
                    x += (w * m * a[4]).sum()
                    xx += (w * m * m).sum()
                r.append((T, q, x / q, math.sqrt(xx / q - (x / q) ** 2)))
            s.off[h] = np.array(r).T

    def count(s, h):
        """number of free parameters for the reaction h (0 16O, 1 12C)"""
        return s.par - sum(len(PARTS[a]) for a in s.off_parts if a != "angle" or h == 0)

    def roi(s, Q, C):
        t = np.concatenate([np.nonzero(c)[1] for c in C])
        t0, t1 = max(3, t.min() - 9), min(NT - 3, t.max() + 14)
        lo = [0, 0, 0, t0]
        n = [0, 0, 0, t1 - t0]
        for d in range(3):
            i = np.nonzero(C[d])[0]
            lo[d] = max(0, i.min() - 6)
            n[d] = min(NS[d], i.max() + 7) - lo[d]
        X = np.zeros((3, max(n[:3]), n[3]))
        for d in range(3):
            X[d, : n[d]] = Q[d][lo[d] : lo[d] + n[d], t0:t1]
        return X, np.array(lo), np.array(n)

    def run(s, h, p, u, w, X, lo, n, s0, nit, free=None):
        f = np.ones(NPAR, bool) if free is None else free.copy()
        if s.par == 14:
            f[6:10] = False
        f[s.fixed] = False
        if h != 1:
            f[11:13] = False
        if h != 0:
            f[15:17] = False
        return core.fit(
            h,
            p,
            u,
            w,
            X,
            lo,
            n,
            s0,
            s.frac,
            s.huber,
            s.prior,
            s.beam,
            s.T.range,
            s.T.vis,
            s.T.E_step,
            core.Tables.DR,
            core.Tables.R0,
            KERN,
            s.cal,
            s.sat,
            nit,
            s.step,
            f,
            math.log(s.tmax),
        )

    def seeds(s, h, c, ax, rms, W, more=False):
        q = W.sum() * s.mev
        o = s.off[h]
        Tq = np.interp(q, o[1], o[0])
        Tl = np.interp(rms, o[3], o[0])
        R = []
        T = 0.5 * (Tq + Tl) if 0.5 < Tl / Tq < 2 else Tq
        for sg in (1, -1):
            u = sg * ax
            x = np.interp(T, o[0], o[2])
            p = np.zeros(NPAR)
            p[:3] = c - x * u
            p[5] = math.log(T)
            if h != 1:
                R.append((p, u, ax))
                continue
            e1, e2 = core.basis(u)
            for w in (u, e1, e2) + (
                (e1 + e2, e1 - e2, u + e1, u - e1, u + e2, u - e2) if more else ()
            ):
                R.append((p, u, w / np.linalg.norm(w)))
        return R

    def box(s, C, pf, mm=13.0):
        """region allowed around the ends of the pre-filter: the third arm of 12C fits in it, foreign tracks are cut off"""
        R = []
        for d in range(3):
            u = pf[:, :2] @ AX[d]
            x, y = strip_mm(d, np.arange(NS[d])), cell_z(np.arange(NT))
            ab = np.array([u[1] - u[0], pf[1, 2] - pf[0, 2]])
            l2 = max((ab**2).sum(), 1e-6)
            X, Y = np.meshgrid(x - u[0], y - pf[0, 2], indexing="ij")
            t = np.clip((X * ab[0] + Y * ab[1]) / l2, 0, 1)
            R.append(np.hypot(X - t * ab[0], Y - t * ab[1]) < mm)
        m = [c & b for c, b in zip(C, R)]
        return m if all(a.sum() > 5 for a in m) else C

    def kink(s, h, a, X, lo, n, s0, nit, ft):
        """last stage: one kink of the alpha track.  Three places are tried for 3 steps, then all parameters are free in the best one.  The kink stays only if it lowers the cost by more than s.gate, otherwise the track without a kink is the result"""
        r = []
        for q in (-0.25, 0.0, 0.2):
            p = a[1].copy()
            p[19] = q
            r.append(s.run(h, p, a[2], a[3], X, lo, n, s0, 3, ft))
        b = min(r, key=lambda z: z[0])
        b = s.run(h, b[1], b[2], b[3], X, lo, n, s0, nit)
        return b if a[0] - b[0] > s.gate else a

    def event(s, P, hyps=(0, 1, 2), pf=None, nit=30, more=False):
        Q, s0, C = clean([a.copy() for a in P])
        if C is None:
            return None
        use = pf is not None and np.isfinite(pf).all()
        if use:
            C = s.box(C, pf)
        c, ax, rms, W, closure = moments(Q, C, s0)
        X, lo, n = s.roi(Q, C)
        axes = [ax]
        if use:
            d = pf[1] - pf[0]
            L = np.linalg.norm(d)
            d = d / max(L, 1e-6)
            axes += [d] if L > 5 and abs(d @ ax) < 0.985 else []
        # first the directions, then everything except the kink, then everything
        O = dict(
            s0=s0,
            centroid=c,
            axis=ax,
            rms=rms,
            W=W,
            closure=closure,
            npix=int(n[:3].sum() * n[3]),
            fit={},
        )
        fr = np.ones(NPAR, bool)
        fr[6:11] = False
        fr[13:] = False
        fk = np.ones(NPAR, bool)
        fk[17:] = False
        ft = np.zeros(NPAR, bool)
        ft[17:19] = ft[13:15] = ft[:6] = True
        for h in hyps:
            S = [z for a in axes for z in s.seeds(h, c, a, rms, W, more)]
            r = sorted(
                [s.run(h, p, u, w, X, lo, n, s0, 5, fr) for p, u, w in S], key=lambda a: a[0]
            )
            b = [s.run(h, a[1], a[2], a[3], X, lo, n, s0, nit, fk) for a in r[:3]]
            b.sort(key=lambda a: a[0])
            if "kink" not in s.off_parts:
                b = [
                    s.kink(h, a, X, lo, n, s0, nit, ft)
                    for a in b[: 2 if len(b) > 1 and b[1][0] - b[0][0] < 300 else 1]
                ]
                b.sort(key=lambda a: a[0])
            a = b[0]
            k, K = core.particles(h, a[1], a[2], a[3], s.beam, s.T.range, s.T.E_step)
            ends = np.array([a[1][:3] + z[1] * z[2:5] + z[6:9] + z[9:12] for z in K[:k]])
            O["fit"][h] = dict(
                cost=a[0],
                p=a[1],
                u=a[2],
                w=a[3],
                vertex=a[1][:3].copy(),
                ends=ends,
                E=K[:k, 5].copy(),
                shape=np.concatenate(
                    [K[0, 1] * K[0, 2:5], K[0, 6:12], [0.6 + a[1][19], s.cal[13]]]
                ),
                it=a[6],
                flip=next((z[0] for z in r if z[2] @ a[2] < 0), np.nan) - a[0],
                M=a[4] if s.__dict__.get("keep") else None,
                cov=np.linalg.pinv(a[5]),
            )
        O["X"], O["lo"], O["n"] = (X, lo, n) if s.__dict__.get("keep") else (None, lo, n)
        return O


def curve(V, sh, m=41):
    """points of the fitted alpha track: straight part, bend, kink (the same formula as in core.model).  sh: R d (3), bend (3), kink (3), position of the kink, half width of its arc (without it: a sharp kink); with 9 numbers: the oldest version with a smooth second shape"""
    s = np.linspace(0, 1, m)
    s = np.sort(np.append(s, sh[9])) if len(sh) > 9 else s
    w = sh[10] if len(sh) > 10 else 0.0
    b = (
        np.array([core.hinge(x, sh[9], w) for x in s])[:, None] / core.hinge(1.0, sh[9], w)
        if len(sh) > 9
        else 0
    )
    s = s[:, None]
    b = b if len(sh) > 9 else 10 * s * (s - 0.5) * (s - 1)
    return V + s * sh[:3] + s**2 * sh[3:6] + b * sh[6:9]


def shape(x, h):
    """numbers for curve() from one row of results/fit_*.npz"""
    sh = x[100 + 9 * h : 109 + 9 * h]
    return (
        np.append(sh, [x[127 + h], x[130]] if len(x) > 130 else x[127 + h]) if len(x) > 127 else sh
    )


def truth(name):
    """v4 / v5: vertex and true ends per event: list of dict(vertex, ends, z, E); ends sorted by energy"""
    import glob

    T = np.concatenate(
        [
            np.fromfile(f, "f4").reshape(-1, 9)
            for f in sorted(glob.glob(H + "maps/%s/tracks.*.f32" % name))
        ]
    )
    R = {}
    for r in T:
        R.setdefault(int(r[0]), []).append(r)
    O = []
    for k in sorted(R):
        a = sorted(R[k], key=lambda a: (a[1] != 2, -a[2]))
        O.append(
            dict(
                vertex=np.array(a[0][3:6], float),
                ends=np.array([b[6:9] for b in a], float),
                Z=[int(b[1]) for b in a],
                E=[float(b[2]) for b in a],
            )
        )
    return O
