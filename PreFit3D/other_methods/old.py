#!/usr/bin/env python3
"""old.py SAMPLE... - results of the pre-filter, shu and tpcReco and the truth of a sample in one format: results/old_SAMPLE.npz
P (n,2,3) ends of the pre-filter; SV SA SC vertex, alpha end, second end of shu; RV RA RC the same of tpcReco, Rtype; L Q length [mm] and charge [1e5 ADC] of the pre-filter; tV tE (n,3,3) true vertex and ends (alpha first), MC only"""

import csv, glob, sys, uproot
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))  # common.py and core.py
from common import *

M = H + "../shuanalys/MC_nowe/"


def shu(p):
    f = uproot.open(p)
    t = f["tree" if "tree;1" in f else "shuTree"]
    e = t["eventID"].array(library="np")
    a = [
        np.stack([np.asarray(t[b].array()[c]) for c in ("fX", "fY", "fZ")], 1)
        for b in ("vVertex", "vAlpha", "vCarbon")
    ]
    return e, np.stack(a, 1)


def xyz(v):
    return np.array([[t["fX"], t["fY"], t["fZ"]] for t in v.tolist()])


for name in sys.argv[1:]:
    n = len(sample(name))
    O = {k: np.full((n, 3), np.nan) for k in ("SV", "SA", "SC", "RV", "RA", "RC", "tV")}
    O["P"] = np.full((n, 2, 3), np.nan)
    O["Rtype"] = np.full(n, -1)
    O["Rlen"] = np.full(n, np.nan)
    O["tE"] = np.full((n, 3, 3), np.nan)
    O["L"], O["Q"] = np.full(n, np.nan), np.full(n, np.nan)
    a, *b = name.split("_")
    kind = b[0] if b else ""
    if a == "strict" or a == "uncertain" or a == "loose":
        SH = sorted(glob.glob(H + "../shuanalys/dane/%s/part_*/*.root" % a))
        RE = sorted(glob.glob(H + "../analiza_wybrane/wyniki/%s_tpcReco/part_*/*.root" % a))
        PR = [H + "../analiza_wybrane/tabele/%s.root" % a]
        index = lambda p, e: e
    elif a == "v4":
        SH, RE = (
            sorted(glob.glob(H + "v4root/%s/%s_*/*.root" % (kind, x))) for x in ("shu", "reco")
        )
        PR = [H + "v4root/%s/prefilter/all_events/prefilter.root" % kind]
        index = lambda p, e: e
    else:
        SH, RE = (
            sorted(glob.glob(M + "%s/%s/%s/*/*.root" % (a, x, kind))) for x in ("shu", "reco")
        )
        PR = [M + "%s/full/%s/all_events/prefilter.root" % (a, kind)]
        at = {}
        for i in range(n // 100):
            f = uproot.open(M + "%s/full/%s/mc_%s_%03d.root" % (a, kind, kind, i))
            e = f["TPCData/Event/myEventInfo/myEventInfo.eventId"].array(library="np")
            at[i] = {int(x): 100 * i + q for q, x in enumerate(e)}
            s = f["TPCData/SimEvent"]
            sp, st = s["tracks/tracks.stopPos"].array(), s["tracks/tracks.startPos"].array()
            for q in range(100):
                x = xyz(sp[q])
                v = xyz(st[q])[0]
                o = np.argsort(-np.linalg.norm(x - v, axis=1))
                O["tV"][100 * i + q] = v
                O["tE"][100 * i + q, : len(x)] = x[o]
        index = lambda p, e: np.array([at[int(p.split("/")[-2])][int(x)] for x in e])
    for p in SH:
        e, x = shu(p)
        i = index(p, e)
        O["SV"][i], O["SA"][i], O["SC"][i] = x[:, 0], x[:, 1], x[:, 2]
    for p in RE:
        for t in uproot.open(p)["trackTree"]["track"].array(library="np"):
            i = int(index(p, [int(t["eventId"])])[0] if a == "geant" else t["eventId"])
            g = lambda q: [float(t[c + q]) for c in "xyz"]
            O["RV"][i], O["RA"][i], O["RC"][i] = (
                g("Vtx"),
                g("AlphaEnd"),
                g("CarbonEnd") if t["nSegments"] > 1 else g("Vtx"),
            )
            O["Rtype"][i] = int(t["eventType"])
            O["Rlen"][i] = float(t["length"])
    for p in PR:
        t = uproot.open(p)
        t = t["events"] if "events" in t else t["prefilter"]
        x = t.arrays(
            ["endpoint%d_%s" % (k, c) for k in (1, 2) for c in "xyz"]
            + ["endpointDist3D", "clusterTotalCharge", "eventID"],
            library="np",
        )
        g = (
            t["graw_eventId"].array(library="np").astype(int)
            if a not in ("v4", "geant", "srim")
            else np.arange(len(x["eventID"]))
        )
        assert len(g) == n, (len(g), n)
        O["P"][g] = np.stack(
            [np.stack([x["endpoint%d_%s" % (k, c)] for c in "xyz"], 1) for k in (1, 2)], 1
        )
        O["L"][g], O["Q"][g] = x["endpointDist3D"], x["clusterTotalCharge"] / 1e5
    if a == "v4":
        T = truth(name)
        O["tV"] = np.array([t["vertex"] for t in T])
        [O["tE"].__setitem__((i, slice(0, len(t["ends"]))), t["ends"]) for i, t in enumerate(T)]
    np.savez(H + "results/old_%s.npz" % name, **O)
    print(
        name,
        n,
        {
            k: int(np.isfinite(v.reshape(n, -1)[:, 0]).sum())
            for k, v in O.items()
            if v.dtype.kind == "f"
        },
        "types",
        np.unique(O["Rtype"], return_counts=True),
    )
