#!/usr/bin/env python3
"""fit.py SAMPLE PROCESSES [TAG] [KEY=VALUE ...] - complete fit of all events of a sample, the reaction is chosen by the fit.  Output: results/fit_SAMPLE[_TAG].npz
KEY: par=14|18 (free parameters; 14 = main version, 18 = also the range scale and the gains of U, V, W)  parts of the model that can be switched off, all on in the main version: width=1|0 (0: the width of the track, that is the drift distance, is not fitted: always 9.8 cm as for the beam)  bend=1|0 (0: no smooth bend of the alpha track)  kink=1|0 (0: no kink)  angle=1|0 (0: 12C exactly opposite to the alpha in the centre of mass, 16O only)  tmax=3.2 (largest reaction energy of the fit [MeV]; above 3.2 the table of the ranges is results/bragg_wide.txt)  yields=1|0  sat=1|0  rscale=1.04 (range of the particles in the gas times this number, a test)  scale gU gV gW sig ... (constants of CAL0)  max=N  first=N  prior_lam prior_g prior_s prior_bend prior_c prior_kink frac huber  seed=pf|own (with or without the pre-filter)  more=1: more starting points"""

import sys, time
from common import *
from multiprocessing import Pool

A = [a for a in sys.argv[1:] if "=" not in a]
K = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
name, np_ = A[0], int(A[1])
tag = "_" + A[2] if len(A) > 2 else ""
S = sample(name)
first = int(K.pop("first", 0))
S = S[first : first + int(K.pop("max", 10**9))]
tmax = float(K.pop("tmax", TMAX))
tab = tables(tmax, yields=bool(int(K.pop("yields", 1))))
tab.range = tab.range * float(K.pop("rscale", 1))
kw = dict(sat=bool(int(K.pop("sat", 1))), tmax=tmax)
seed = K.pop("seed", "pf")
MORE = bool(int(K.pop("more", 0)))
kw["par"] = int(K.pop("par", MAIN))
kw["off"] = [k for k in PARTS if not int(K.pop(k, 1))]
for k in ("frac", "huber", "gate"):
    if k in K:
        kw[k] = float(K.pop(k))
kw["prior"] = (
    float(K.pop("prior_lam", 0.004)),
    float(K.pop("prior_g", 0.004)),
    float(K.pop("prior_s", 0.5)),
    float(K.pop("prior_bend", 0.5)),
    float(K.pop("prior_c", 0.1)),
    float(K.pop("prior_kink", 0.4)),
)
F = Fitter(tab, cal(**{k: float(v) for k, v in K.items()}), **kw)
PRE = None
# ends of the pre-filter (events, 2, 3)
if seed != "own":
    PRE = np.load(H + "results/old_%s.npz" % name)["P"][first:]


def one(i):
    try:
        o = F.event(load(S[i]), pf=None if PRE is None else PRE[i], more=MORE)
    except np.linalg.LinAlgError:
        o = None
    r = np.full(131, np.nan)
    if o is None:
        return r
    for h in (0, 1, 2):
        f = o["fit"][h]
        e = f["ends"]
        r[h * 30 : h * 30 + 30] = [
            f["cost"],
            *f["vertex"],
            *e[0],
            *(e[1] if len(e) > 1 else [np.nan] * 3),
            *(e[2] if len(e) > 2 else [np.nan] * 3),
            *f["p"][5:11],
            *f["p"][13:17],
            f["flip"],
            f["it"],
            f["E"][0],
            f["cov"][5, 5] ** 0.5,
            *([0] * 3),
        ]
        r[100 + 9 * h : 109 + 9 * h] = f["shape"][:9]
        r[127 + h] = f["shape"][9]
        r[130] = f["shape"][10]
    r[90:100] = [o["npix"], *o["s0"], *o["W"], o["closure"], o["rms"], o["axis"][2]]
    return r


if __name__ == "__main__":
    os.nice(5)
    t = time.time()
    one(0)
    with Pool(np_) as p:
        R = np.array(p.map(one, range(len(S)), chunksize=10))
    np.savez(H + "results/fit_%s%s.npz" % (name, tag), r=R, first=first)
    c = R[:, [0, 30, 60]]
    ok = np.isfinite(c).all(1)
    b = np.argmin(c[ok], 1)
    print(
        name + tag,
        "free parameters 16O %d, 12C %d%s |"
        % (F.count(0), F.count(1), ", off: " + " ".join(F.off_parts) if F.off_parts else ""),
        len(R),
        "events, no result",
        (~ok).sum(),
        "| chosen 16O %d 12C %d alpha %d | %.0f s, %.2f s per event and process"
        % (*np.bincount(b, minlength=3), time.time() - t, (time.time() - t) * np_ / len(R)),
    )
