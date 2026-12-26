#!/usr/bin/env python3
"""mc_compare_truth.py - compares reconstructed tracks with the Monte Carlo truth, event by event.

Truth : TPCRecoData tree of the MC file (Track3D written by the Track3DBuilder module: one segment per
        primary particle, all starting at the vertex, in the same trigger-shifted frame as the reconstruction).
Reco  : trackTree of the tpcReco output (standard, shu or hybrid), matched by eventId.

Usage:
  mc_compare_truth.py --mc MC_2prong_O16.root --reco std.root shu.root hybrid.root --labels standard shu hybrid
                      [--out compare.root] [--tlib /path/to/TPCReco/build/lib]
Output: a summary table on stdout and (with --out) a ROOT file with one TTree "cmp_<label>" per algorithm
        holding the per-event residuals.
"""
import argparse
import math
import os
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError


def load_tpcreco_libraries(libdir):
    for lib in ("libTPCUtilities.so", "libTPCDataFormats.so"):
        path = os.path.join(libdir, lib) if libdir else lib
        if ROOT.gSystem.Load(path) < 0:
            sys.exit("ERROR: cannot load %s (use --tlib <build>/lib)" % path)


def pid_name(pid):
    return {1: "ALPHA", 2: "CARBON_12"}.get(int(pid), str(int(pid)))


def read_truth(mc_file):
    """eventId -> dict(vertex, arms=[(pid, start, end, length)], reaction)"""
    f = ROOT.TFile.Open(mc_file)
    if not f or f.IsZombie():
        sys.exit("ERROR: cannot open " + mc_file)
    t = f.Get("TPCRecoData")
    truth = {}
    for e in t:
        info = e.EventInfo
        track = e.RecoEvent
        arms = []
        for seg in track.getSegments():
            arms.append((int(seg.getPID()), ROOT.TVector3(seg.getStart()), ROOT.TVector3(seg.getEnd()), seg.getLength()))
        if not arms:
            continue
        truth[int(info.GetEventId())] = {"vertex": ROOT.TVector3(arms[0][1]), "arms": arms}
    f.Close()
    return truth


def read_reco(reco_file):
    """eventId -> dict(vertex, alphaEnd, carbonEnd, eventType)"""
    f = ROOT.TFile.Open(reco_file)
    if not f or f.IsZombie():
        sys.exit("ERROR: cannot open " + reco_file)
    t = f.Get("trackTree")
    reco = {}
    for e in t:
        reco[int(e.eventId)] = {
            "vertex": ROOT.TVector3(e.xVtx, e.yVtx, e.zVtx),
            "alphaEnd": ROOT.TVector3(e.xAlphaEnd, e.yAlphaEnd, e.zAlphaEnd),
            "carbonEnd": ROOT.TVector3(e.xCarbonEnd, e.yCarbonEnd, e.zCarbonEnd),
            "eventType": int(e.eventType),
        }
    f.Close()
    return reco


def angle_deg(a, b):
    if a.Mag() <= 0 or b.Mag() <= 0:
        return float("nan")
    c = max(-1.0, min(1.0, a.Dot(b) / (a.Mag() * b.Mag())))
    return math.degrees(math.acos(c))


def compare_event(tr, rc):
    """residuals of one event. The reconstructed alpha arm is compared with the longest true arm (the alpha of
    16O -> a+12C, the primary alpha of 12C -> a+8Be(-> 2a)); the reconstructed carbon arm with the sum of the other
    true arms (12C, or the 8Be pair direction for 3-prong events)."""
    vt = tr["vertex"]
    arms = sorted(tr["arms"], key=lambda a: -a[3])
    long_arm = arms[0]
    rest_dir = ROOT.TVector3(0, 0, 0)
    rest_end = None
    for a in arms[1:]:
        rest_dir += (a[2] - a[1])
        if rest_end is None or a[3] > (rest_end - vt).Mag():
            rest_end = ROOT.TVector3(a[2])
    vr = rc["vertex"]
    ra = rc["alphaEnd"] - vr
    rcb = rc["carbonEnd"] - vr
    ta = long_arm[2] - vt
    res = {
        "nTrueArms": len(arms),
        "dVertex": (vr - vt).Mag(),
        "dVertexX": vr.X() - vt.X(), "dVertexY": vr.Y() - vt.Y(), "dVertexZ": vr.Z() - vt.Z(),
        "dAlphaEnd": (rc["alphaEnd"] - long_arm[2]).Mag(),
        "dAlphaLength": ra.Mag() - long_arm[3],
        "angleAlpha": angle_deg(ra, ta),
        "angleCarbon": angle_deg(rcb, rest_dir) if rest_dir.Mag() > 0 else float("nan"),
        "dCarbonEnd": (rc["carbonEnd"] - rest_end).Mag() if rest_end is not None else float("nan"),
        # orientation: the reconstructed alpha end is closer to the true long-arm end than to the other ends
        "orientationOK": 1.0 if rest_end is None or (rc["alphaEnd"] - long_arm[2]).Mag() < (rc["alphaEnd"] - rest_end).Mag() else 0.0,
        "trueAlphaLength": long_arm[3],
        "trueOpening": angle_deg(ta, rest_dir) if rest_dir.Mag() > 0 else float("nan"),
    }
    return res


def quantile(values, q):
    v = sorted(x for x in values if not math.isnan(x))
    if not v:
        return float("nan")
    k = (len(v) - 1) * q
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mc", required=True, help="MC file (mcRunController output with the TPCRecoData truth tree)")
    p.add_argument("--reco", required=True, nargs="+", help="tpcReco outputs (trackTree), one per algorithm")
    p.add_argument("--labels", nargs="+", help="labels of the reco files (default: file names)")
    p.add_argument("--out", help="ROOT file with the per-event residual trees")
    p.add_argument("--tlib", default=os.environ.get("TPCRECO_LIB", ""), help="TPCReco lib directory")
    a = p.parse_args()
    labels = a.labels or [os.path.basename(r) for r in a.reco]
    if len(labels) != len(a.reco):
        sys.exit("ERROR: --labels must match --reco")
    load_tpcreco_libraries(a.tlib)

    truth = read_truth(a.mc)
    print("MC truth: %d events (%s)" % (len(truth), a.mc))
    keys = ["dVertex", "dVertexX", "dVertexY", "dVertexZ", "dAlphaEnd", "dAlphaLength", "angleAlpha",
            "angleCarbon", "dCarbonEnd", "orientationOK", "trueAlphaLength", "trueOpening", "nTrueArms"]
    out = ROOT.TFile(a.out, "RECREATE") if a.out else None
    header = "%-10s %6s %7s | %-17s %-17s %-17s %-17s %-17s | %6s" % (
        "algorithm", "events", "eff[%]", "vertex [mm]", "alpha end [mm]", "alpha length [mm]",
        "alpha dir [deg]", "C/8Be dir [deg]", "orient")
    print("\nmedian (68% quantile of |x|) of the residuals reco - truth")
    print(header)
    print("-" * len(header))
    for label, rfile in zip(labels, a.reco):
        reco = read_reco(rfile)
        rows = []
        for evt, tr in truth.items():
            rc = reco.get(evt)
            if rc is None:
                continue
            r = compare_event(tr, rc)
            r["eventId"] = evt
            rows.append(r)
        if out:
            out.cd()
            tree = ROOT.TTree("cmp_" + label, "reco - truth residuals: " + label)
            buf = {k: ROOT.std.vector("double")(1) for k in keys + ["eventId"]}
            for k, v in buf.items():
                tree.Branch(k, v.data(), k + "/D")
            for r in rows:
                for k in buf:
                    buf[k][0] = float(r[k])
                tree.Fill()
            tree.Write()

        def stat(k, absolute=True):
            vals = [r[k] for r in rows]
            if not vals:
                return "%-17s" % "-"
            med = quantile(vals, 0.5)
            q68 = quantile([abs(x) for x in vals] if absolute else vals, 0.68)
            return "%-17s" % ("%.2f (%.2f)" % (med, q68))
        eff = 100.0 * len(rows) / max(1, len(truth))
        orient = 100.0 * sum(r["orientationOK"] for r in rows) / max(1, len(rows))
        print("%-10s %6d %7.1f | %s %s %s %s %s | %5.1f%%" % (
            label, len(rows), eff, stat("dVertex"), stat("dAlphaEnd"), stat("dAlphaLength"),
            stat("angleAlpha"), stat("angleCarbon"), orient))
    if out:
        out.Close()
        print("\nPer-event residuals: " + a.out)


if __name__ == "__main__":
    main()
