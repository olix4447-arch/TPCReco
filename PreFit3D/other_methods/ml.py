#!/usr/bin/env python3
"""ml.py - method I: neural network on the charge profiles dQ/dx of U, V, W along the axis (methods1d.py), trained on MC v5, used on v4 and the real data. Output results/ml_SAMPLE.npz: O (n, 3, 3) vertex, alpha end, second end"""

import sys
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))  # common.py and core.py
from common import *
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler


def feat(name):
    Z = np.load(H + "results/m1d_%s.npz" % name)
    p = Z["prof"][:, :, 40:160].reshape(-1, 3, 60, 2).sum(3)
    q = p.sum((1, 2))
    w = p.sum(2, keepdims=True)
    p = p / np.maximum(q, 1)[:, None, None] * 30
    a = Z["axis"]
    return p, np.stack([np.log(np.maximum(q, 1)) - 13, np.abs(a[:, 5])], 1), a


def flat(p, x, g):
    return np.concatenate([(p if g > 0 else p[:, :, ::-1]).reshape(len(p), -1), x], 1)


X, Y = [], []
for n in ("v5_O16", "v5_3prong"):
    p, x, a = feat(n)
    T = truth(n)
    ok = np.isfinite(a).all(1) & (p.sum((1, 2)) > 5)
    V = np.array([t["vertex"] for t in T])
    A = np.array([t["ends"][0] for t in T])
    C = np.array([max(t["ends"][1:], key=lambda e: np.linalg.norm(e - t["ends"][0])) for t in T])
    ok &= (np.abs(V[:, 0]) < 155) & (np.linalg.norm(V - a[:, :3], axis=1) < 30)
    y = np.stack([((q - a[:, :3]) * a[:, 3:]).sum(1) for q in (V, A, C)], 1)
    for g in (1, -1):
        X.append(flat(p, x, g)[ok])
        Y.append(g * y[ok])
X, Y = np.concatenate(X), np.concatenate(Y)
sc = StandardScaler().fit(X)
M = [
    MLPRegressor(
        hidden_layer_sizes=(200, 100), alpha=3e-2, early_stopping=True, max_iter=300, random_state=i
    ).fit(sc.transform(X), Y / 10)
    for i in range(4)
]
print("trained on", len(X) // 2, "events")
for n in sys.argv[1:]:
    p, x, a = feat(n)
    y = (
        np.mean(
            [
                g * m.predict(sc.transform(flat(np.nan_to_num(p), np.nan_to_num(x), g)))
                for m in M
                for g in (1, -1)
            ],
            0,
        )
        * 10
    )
    np.savez(H + "results/ml_%s.npz" % n, O=a[:, None, :3] + y[:, :, None] * a[:, None, 3:])
    print(n, "done")
