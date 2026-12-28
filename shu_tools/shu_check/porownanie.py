#!/usr/bin/env python3
"""Pre-filter, shu and the MC truth: errors of the ends, length and direction.   Usage: porownanie.py SET -> tabele/porownanie_SET.json (numbers), function load() for the plots"""
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(H); n = lambda x: np.linalg.norm(x, axis=-1)


def match(a, b, e):   # ends a, b in the order of the reference ends e[:, 0], e[:, 1]
    s = n(a - e[:, 0]) + n(b - e[:, 1]) > n(a - e[:, 1]) + n(b - e[:, 0]); return np.where(s[:, None], b, a), np.where(s[:, None], a, b)


def axis(a, b, c, d): u, v = b - a, d - c; return np.degrees(np.arccos(np.clip(np.abs((u * v).sum(1)) / np.maximum(n(u) * n(v), 1e-9), 0, 1)))


def load(name, tag=""):   # tag of the MC version: "" (tuned gas, Geant4), "_geant", "_srim" (measured gas)
    T = {}
    for k, f in (("data", name), ("O16", "MC%s_O16_%s" % (tag, name)), ("C12", "MC%s_3prong_%s" % (tag, name))):
        t = dict(np.load(S + "/tabele/%s.npz" % f, allow_pickle=True)); t["Lpf"], t["Lshu"] = n(t["P1"] - t["P2"]), n(t["A"] - t["C"]); a, b = match(t["A"], t["C"], np.stack([t["P1"], t["P2"]], 1)); t["ps_end"] = np.maximum(n(a - t["P1"]), n(b - t["P2"])); t["ps_axis"] = axis(a, b, t["P1"], t["P2"])
        if k != "data":
            e = t["E"]; t["Ltrue"] = n(e[:, 0] - e[:, 1]); u = (e[:, 1] - e[:, 0]) / t["Ltrue"][:, None]
            for m, (x, y) in (("pf", (t["P1"], t["P2"])), ("shu", (t["A"], t["C"]))): x, y = match(x, y, e); t[m + "_end"] = np.concatenate([n(x - e[:, 0]), n(y - e[:, 1])]); t[m + "_dL"] = t["Lpf" if m == "pf" else "Lshu"] - t["Ltrue"]; t[m + "_axis"] = axis(x, y, e[:, 0], e[:, 1]); t[m + "_far"] = np.maximum(n(x - e[:, 0]), n(y - e[:, 1])) > 5
        T[k] = t
    return T


if __name__ == "__main__":
    T = load(sys.argv[1]); p = lambda x: [round(float(v), 2) for v in np.percentile(x, (16, 50, 84))]; J = {}
    for k, t in T.items():
        J[k] = dict(events=len(t["Lpf"]), good_shu=round(float(t["good"].mean()), 3), L_prefilter=p(t["Lpf"]), L_shu=p(t["Lshu"]), shu_minus_prefilter=p(t["Lshu"] - t["Lpf"]), ends_differ_over_5mm=round(float((t["ps_end"] > 5).mean()), 4), axis_shu_prefilter_deg=p(t["ps_axis"]))
        if k != "data": J[k].update(L_true=p(t["Ltrue"]), **{m + "_" + q: p(t[m + "_" + q]) for m in ("pf", "shu") for q in ("end", "dL", "axis")}, **{m + "_end_over_5mm": round(float(t[m + "_far"].mean()), 4) for m in ("pf", "shu")})
        print(k); [print("   %-26s" % a, b) for a, b in J[k].items()]
    json.dump(J, open(S + "/tabele/porownanie_%s.json" % sys.argv[1], "w"), indent=1)
