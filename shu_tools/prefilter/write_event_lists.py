#!/usr/bin/env python3
"""Three event lists of the 8.26 MeV analysis in the TPCReco format of input.eventList: runId , entry , eventId   (entry = number of the event inside its GRAW chunk).
Usage: write_event_lists.py DATA_prefilter.root OUTDIR"""
import os, sys
import numpy as np, uproot
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from border_cut import inside
from beam_cut import in_beam, z_window, delta_z, DZMAX, YMIN, YMAX, ZMIN, ZMAX
t = uproot.open(sys.argv[1])["prefilter"].arrays(["run", "eventIndex", "eventID", "skipped", "clusterTotalCharge", "avgEndpointDist"] + ["endpoint%d_%s" % (i, c) for i in (1, 2) for c in "xyz"], library="np"); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
two = (t["skipped"] == 0) & (t["clusterTotalCharge"] > 180000) & (t["avgEndpointDist"] > 12); full = two & inside(t) & z_window(t) & (abs(delta_z(t)) < DZMAX); b = in_beam(t)
A = "Cluster charge > 180000 ADC, avgEndpointDist > 12 mm"; Z = A + ", border cut 3 mm, Z of both endpoints in [%g, %g] mm, beam_cut: line between the endpoints %%s Y = [%g, %g] mm" % (ZMIN, ZMAX, YMIN, YMAX)
for name, m, cuts in (("events_8.26MeV_1_charge_avgEndpointDist.txt", two, A), ("events_8.26MeV_2_border_Z_in_beam.txt", full & b, Z % "crosses"), ("events_8.26MeV_3_border_Z_out_beam.txt", full & ~b, Z % "does not cross")):
    x = np.column_stack([t[c][m] for c in ("run", "eventIndex", "eventID")]).astype(np.int64); x = x[np.lexsort((x[:, 2], x[:, 0]))]
    np.savetxt(os.path.join(out, name), x, fmt="%d , %d , %d", header="HIgS 2026, 8.26 MeV, 110 mbar, prefilter 2.6 sigma\ncuts: %s\nevents: %d\nrunId , entry , eventId" % (cuts, len(x))); print(name, len(x))
