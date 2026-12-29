#!/usr/bin/env python3
"""webdata.py [PROCESSES] [par=18] - results of PreFit3D for the WebGUI: web/prefit3d_data.js (window.PREFIT3D) and results/profiles_strict.npz; with par=18 the version with 18 free parameters: names with _18
The chosen reaction of every strict event is fitted again (same settings as fit.py, so the same result) to get the model image; from it and from the data: charge along the axis of the alpha, 0 = vertex.
Only planes in which the track is long enough are used (squared projected length > half of the best plane), the same pixels and the same projection for the data and for the model."""

import csv, sys
from common import *
from multiprocessing import Pool

PAR = 18 if "par=18" in sys.argv else MAIN
X18 = "_18" if PAR == 18 else ""
sys.argv = [a for a in sys.argv if a != "par=18"]
S = sample("strict")
r = np.load(H + "results/fit_strict_%s.npz" % TAGS[PAR])["r"]
PF = np.load(H + "results/old_strict.npz")["P"]
F = Fitter(core.Tables(H + "results/bragg_geant.txt"), cal(), par=PAR)
F.keep = True
hyp = np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
BIN = 1.5
EDGE = np.arange(-30, 75.1, BIN)
CEN = (EDGE[1:] + EDGE[:-1]) / 2


def profile(X, lo, n, V, u):
    b = AX @ u[:2]
    l2 = b**2 + u[2] ** 2
    o = np.zeros(len(CEN))
    k = 0
    for d in range(3):
        if l2[d] < 0.5 * l2.max():
            continue
        a = strip_mm(d, lo[d] + np.arange(n[d])) - AX[d] @ V[:2]
        z = cell_z(lo[3] + np.arange(n[3])) - V[2]
        s = (a[:, None] * b[d] + z[None] * u[2]) / l2[d]
        o += np.histogram(s, EDGE, weights=X[d, : n[d], : n[3]])[0]
        k += 1
    return o / k / BIN


def one(i):
    h = int(hyp[i])
    o = F.event(load(S[i]), hyps=(h,), pf=PF[i])
    f = o["fit"][h]
    V = f["vertex"]
    u = f["ends"][0] - V
    u /= np.linalg.norm(u)
    q = lambda X: profile(X, o["lo"], o["n"], V, u)
    return q(o["X"]), q(f["M"]), np.abs(V - r[i, h * 30 + 1 : h * 30 + 4]).max()


if __name__ == "__main__":
    os.nice(5)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as p:
        O = p.map(one, range(len(S)), chunksize=10)
    D, M = np.array([o[0] for o in O]), np.array([o[1] for o in O])
    print("largest difference of the vertex against the table: %.3f mm" % max(o[2] for o in O))
    np.savez(H + "results/profiles_strict%s.npz" % X18, D=D, M=M, x=CEN)
    T = list(csv.DictReader(open(H + "wyniki/PreFit3D_strict%s.csv" % (X18 and "_18par"))))
    E = []
    g = lambda t, k: [float(t["%s_%s" % (k, c)]) for c in "xyz"]
    for i, t in enumerate(T):
        h = int(hyp[i])
        V = r[i, h * 30 + 1 : h * 30 + 4]
        c = curve(V, shape(r[i], h), 15)
        w = np.nonzero(M[i] > 0.01 * M[i].max())[0]
        a, b = max(0, w[0] - 3), min(len(CEN), w[-1] + 4)
        E.append(
            dict(
                run=t["run"],
                re=int(t["run_event"]),
                h=int(t["reaction"]),
                c=c.round(2).tolist(),
                e2=g(t, "end2"),
                e3=g(t, "end3") if h == 1 else None,
                E=float(t["E_cm_MeV"]),
                Ea=float(t["E_alpha_MeV"]),
                L=float(t["alpha_arm_mm"]),
                L2=float(t["arm2_mm"]),
                L3=float(t["arm3_mm"]) if h == 1 else None,
                th=float(t["theta_deg"]),
                ph=float(t["phi_deg"]),
                k=float(t["cost_per_pixel"]),
                rs=float(t["reaction_score"]),
                al=float(t["alpha_score"]),
                ib=int(t["vertex_in_beam"]),
                dr=float(t["drift_cm"]),
                bad=int(t["checked_by_eye_bad"]),
                note=t["note"],
                x0=float(CEN[a]),
                d=(D[i, a:b] / 1e3).round(2).tolist(),
                m=(M[i, a:b] / 1e3).round(2).tolist(),
            )
        )
    f = H + "web/prefit3d_data%s.js" % X18
    open(f, "w").write(
        "window.PREFIT3D = "
        + json.dumps(
            dict(set="/graw/strict/", par=PAR, bin=BIN, events=E),
            ensure_ascii=False,
            separators=(",", ":"),
        )
        + ";\n"
    )
    print(len(E), "events, %.1f MB" % (os.path.getsize(f) / 1e6))
