"""Choice of the endpoint pairing with the third plane. Only prefilterTree quantities are used (no tpcReco).

prefilter.cpp takes the pair of planes and the pairing of its ends with the smallest time distance. For nearly horizontal
tracks both pairings have almost the same time distance. Here, if the other pairing of the same pair of planes is worse by
less than `gap` mm, both 3D solutions are projected on the third plane and the one closer to its own ends is taken.
"""
import numpy as np
from matplotlib.path import Path

PLANES, PAIRS = "UVW", ((0, 1), (0, 2), (1, 2))
# strip position [mm] = A . (X_DET, Y_DET); checked below against the values of prefilter.cpp
A = np.array([[0.0, 1.0], [np.sqrt(3) / 2, -0.5], [-np.sqrt(3) / 2, -0.5]])
INSIDE_MARGIN = 5.0     # [mm] kInsideMargin of prefilter.cpp


def solve(T, S, best, swapped):
    """3D ends (2, 3, n) and mean distance to the ends of the third plane, for one pairing per event"""
    n = len(best); ends, residual = np.empty((2, 3, n)), np.empty(n)
    for k, (a, b) in enumerate(PAIRS):
        s = np.flatnonzero(best == k); c = 3 - a - b; inv = np.linalg.inv(A[[a, b]])
        sums = np.zeros((2, len(s)))
        for e in (0, 1):
            f = np.where(swapped[s], 1 - e, e)
            xy = inv @ np.array([S[a, e, s], S[b, f, s]])
            z = 0.5 * (T[a, e, s] + T[b, f, s])
            ends[e][:, s] = np.vstack([xy, z])
            for w in (0, 1):
                g = 1 - e if w else e
                sums[w] += 0.5 * np.hypot(z - T[c, g, s], A[c] @ xy - S[c, g, s])
        residual[s] = sums.min(axis=0)
    return ends, residual


def inside_area(polygon, ends):
    """as in prefilter.cpp: both ends in the active area or closer to it than the margin"""
    path, ok = Path(polygon), np.ones(ends.shape[2], bool)
    for e in (0, 1):
        x, y = ends[e][:2]
        near = path.contains_points(np.column_stack([x, y]))
        for k in range(8):
            near |= path.contains_points(np.column_stack([x + INSIDE_MARGIN * np.cos(k * np.pi / 4), y + INSIDE_MARGIN * np.sin(k * np.pi / 4)]))
        ok &= near
    return ok


def apply(pre, gap, polygon):
    """changes the 3D quantities of `pre` in place; the values of the time-only choice are kept as *_timeOnly"""
    use = np.flatnonzero(~pre["skipped"].astype(bool) & pre["crossOk"].astype(bool))
    get = lambda what: np.array([[pre["endpoint%d%s_%s" % (e, p, what)][use] for e in (1, 2)] for p in PLANES], dtype=float)
    T, S = get("time"), get("strip")
    best, old = pre["selectedPairIndex"][use].astype(int), pre["endsSwapped"][use].astype(bool)
    d = np.array([pre["distance" + p][use] for p in ("UV", "UW", "VW")])
    other = np.array([pre["distance%s_otherPairing" % p][use] for p in ("UV", "UW", "VW")])
    i = np.arange(len(use)); timeGap = other[best, i] - d[best, i]
    ends0, res0 = solve(T, S, best, old)
    ends1, res1 = solve(T, S, best, ~old)
    length = lambda e: np.sqrt(np.sum((e[0] - e[1]) ** 2, axis=0))
    # the time-only solution must reproduce prefilter.cpp
    stored = np.array([[pre["endpoint%d_%s" % (e, c)][use] for c in "xyz"] for e in (1, 2)])
    assert np.abs(ends0 - stored).max() < 1e-3 and np.abs(res0 - pre["thirdPlaneResidual"][use]).max() < 1e-3
    assert np.abs(length(ends0) - pre["endpointDist3D"][use]).max() < 1e-3
    wrong = np.sum(inside_area(polygon, ends0) != pre["insideUVW"][use].astype(bool))
    print("check: time-only choice reproduces prefilter.cpp; insideUVW differs in %d events" % wrong)

    change = (timeGap < gap) & (res1 < res0)
    new = use[change]      # all other events keep exactly the values of prefilter.cpp
    for k in ("endpointDist3D", "thirdPlaneResidual"):
        pre[k + "_timeOnly"] = pre[k].copy()
    for name, v in (("pairingTimeGap", timeGap), ("otherPairingResidual", np.where(change, res0, res1))):
        pre[name] = np.full(len(pre["skipped"]), -999.0); pre[name][use] = v
    pre["pairingChanged"] = np.zeros(len(pre["skipped"]), dtype=np.int32); pre["pairingChanged"][use] = change
    for e in (1, 2):
        for k, c in enumerate("xyz"):
            pre["endpoint%d_%s_timeOnly" % (e, c)] = pre["endpoint%d_%s" % (e, c)].copy()
            pre["endpoint%d_%s" % (e, c)][new] = ends1[e - 1][k][change]
    pre["endpointDist3D"][new], pre["thirdPlaneResidual"][new] = length(ends1)[change], res1[change]
    pre["endsSwapped"][use] = (old ^ change).astype(pre["endsSwapped"].dtype)
    pre["insideUVW"][new] = inside_area(polygon, ends1[:, :, change]).astype(pre["insideUVW"].dtype)
