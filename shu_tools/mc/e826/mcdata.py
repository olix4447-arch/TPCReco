"""Common reader: pre-filter trees of the data and of the MC, MC truth, histogram style."""
import glob, json, os
import numpy as np, uproot
from matplotlib.path import Path

BASE = "/home/jovyan/HIgS_analysis/shu_output/"; MC = os.environ.get("MC_DIR", BASE + "mc/E826_110_20k_tuned/")
CHARGE, DIST = 180e3, 12.0
KINDS = ("2prong", "3prong", "dots")
COLS = ["eventID", "chunk", "run", "skipped", "crossOk", "insideUVW", "clusterTotalCharge", "avgEndpointDist", "endpointDist3D", "thirdPlaneResidual", "thirdPlaneResidual_timeOnly",
        "pairingChanged", "pairingTimeGap", "sumDxDQ_norm", "widthRMS", "maxDx_U", "litPixelsU", "litPixelsV", "litPixelsW", "maxPixelChargeU"] + \
       ["endpoint%d_%s%s" % (e, c, t) for e in (1, 2) for c in "xyz" for t in ("", "_timeOnly")]


def read(path):
    t = uproot.open(path)["prefilter"].arrays([c for c in COLS], library="np")
    ok = (t["skipped"] == 0); t["ok"] = ok
    t["cut1"] = ok & (t["clusterTotalCharge"] > CHARGE); t["cut2"] = t["cut1"] & (t["avgEndpointDist"] > DIST)
    b = np.loadtxt(BASE + "all_E826_110/active_area.txt"); area = Path(b[b[:, 0] == 5][:, 1:])
    # contained: both ends 5 mm inside the active area and not at the end of the time window
    c = t["cut2"] & (np.maximum(t["endpoint1_z"], t["endpoint2_z"]) < 40)
    for e in "12": c = c & area.contains_points(np.column_stack([t["endpoint%s_x" % e], t["endpoint%s_y" % e]]))
    t["contained"] = c
    return t


def data(): return read(BASE + "first_cuts/all_E826_110_third_plane/prefilter.root")


def truth(variant, kind):
    """per event (order of the production): reaction type, true ends (2, 3, n) = two most distant stop / start points, contained"""
    out = {k: [] for k in ("chunk", "eventID", "reaction", "ends", "inside", "energy")}
    for part, f in enumerate(sorted(glob.glob(MC + "%s/%s/mc_%s_*.root" % (variant, kind, kind)))):
        t = uproot.open(f)["TPCData/SimEvent"]; ev = uproot.open(f)["TPCData/Event/myEventInfo/myEventInfo.eventId"].array(library="np")
        stop, start = t["tracks/tracks.stopPos"].array(), t["tracks/tracks.startPos"].array()
        inside, p4 = t["tracks/tracks.isFullyContained"].array(), t["reactionType"].array(library="np")
        for i in range(len(ev)):
            pts = np.array([[p[c] for c in ("fX", "fY", "fZ")] for p in list(stop[i]) + [start[i][0]]], float)
            d = np.linalg.norm(pts[:, None] - pts[None], axis=2); a, b = np.unravel_index(d.argmax(), d.shape)
            out["chunk"].append(part); out["eventID"].append(ev[i]); out["reaction"].append(p4[i]); out["ends"].append([pts[a], pts[b]]); out["inside"].append(all(inside[i]))
    del out["energy"]
    return {k: np.array(v) for k, v in out.items()}


def mc(variant, kind, with_truth=True):
    t = read(MC + "%s/%s/all_events/prefilter.root" % (variant, kind))
    if with_truth:
        r = truth(variant, kind); assert np.array_equal(r["chunk"], t["chunk"]) and np.array_equal(r["eventID"], t["eventID"])
        t.update(reaction=r["reaction"], true_ends=r["ends"], true_inside=r["inside"], true_length=np.linalg.norm(r["ends"][:, 0] - r["ends"][:, 1], axis=1))
        for tag in ("", "_timeOnly"):       # mean distance of the ends to the true ends, in the better order
            e = np.array([[t["endpoint%d_%s%s" % (k, c, tag)] for c in "xyz"] for k in (1, 2)], float).transpose(2, 0, 1); true = t["true_ends"]
            t["end_error" + tag] = np.minimum(np.linalg.norm(e - true, axis=2).mean(1), np.linalg.norm(e[:, ::-1] - true, axis=2).mean(1))
    return t
