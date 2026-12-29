#!/usr/bin/env python3
"""flip.py SAMPLE TAG - is the direction of the alpha right?  Every event of the 16O class is fitted once more with the alpha forced to the opposite side.  Output results/flip_SAMPLE.npz: best cost, cost of the opposite direction, its vertex, alpha end, energy"""

import sys
from common import *
from multiprocessing import Pool

name, tag = sys.argv[1:3]
S = sample(name)
P = np.load(H + "results/old_%s.npz" % name)["P"]
r = np.load(H + "results/fit_%s_%s.npz" % (name, tag))["r"]
F = Fitter(core.Tables(H + "results/bragg_geant.txt"), cal())
seeds0 = F.seeds
BEST = {}


def one(i):
    u = r[i, 4:7] - r[i, 1:4]
    u = u / np.linalg.norm(u)
    F.seeds = lambda *a: [z for z in seeds0(*a) if z[1] @ u < 0]
    try:
        o = F.event(load(S[i]), pf=P[i], hyps=(0,))
    except Exception:
        return np.full(10, np.nan)
    f = o["fit"][0]
    return np.array([i, r[i, 0], f["cost"], *f["vertex"], *f["ends"][0], math.exp(f["p"][5])])


if __name__ == "__main__":
    h = np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
    I = np.nonzero(h == 0)[0]
    with Pool(5) as p:
        O = np.array(p.map(one, I, chunksize=8))
    np.savez(H + "results/flip_%s.npz" % name, O=O)
    print(name, len(O), "no result", np.isnan(O[:, 0]).sum())
