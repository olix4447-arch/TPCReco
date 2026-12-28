#!/usr/bin/env python3
"""ROOT table and event list for every selected GRAW file (strict, loose, uncertain): all quantities of the pre-filter analysis, one entry per event, no GRAW files needed.
Usage: selected_tables.py OPTION2_DIR ANALYSIS_prefilter.root OUTDIR"""
import csv, sys
import numpy as np, uproot
Q, SRC, OUT = sys.argv[1:]; tr = uproot.open(SRC)["prefilter"]; a = {k: tr[k].array(library="np") for k in tr.keys()}; a = {k: v for k, v in a.items() if v.dtype != object}; pos = {k: i for i, k in enumerate(zip(a["run"].tolist(), a["eventID"].tolist()))}; assert len(pos) == len(a["run"])
for name, f in (("strict", "E826_in_beam_charge_length_strict"), ("loose", "E826_in_beam_charge_length_loose"), ("uncertain", "E826_in_beam_uncertain")):
    r = list(csv.DictReader(open("%s/%s.csv" % (Q, f)))); i = np.array([pos[int(x["runId"]), int(x["eventId"])] for x in r]); g = np.array([int(x["graw_eventId"]) for x in r]); assert (g == np.arange(len(r))).all()
    t = {k: v[i] for k, v in a.items()}; assert np.allclose(t["endpointDist3D"], [float(x["length_mm"]) for x in r], atol=1e-3) and np.allclose(t["clusterTotalCharge"] / 1e5, [float(x["charge_1e5ADC"]) for x in r], atol=1e-3)
    t = dict(graw_eventId=g.astype(np.int64), region_loose=np.array([int(x["region_loose"]) for x in r], np.int32), region_strict=np.array([int(x["region_strict"]) for x in r], np.int32), **t)
    with uproot.recreate("%s/tabele/%s.root" % (OUT, name)) as o: o["events"] = t
    # after rozdziel.py entry = event number
    open("%s/listy/%s.txt" % (OUT, name), "w").write("# %s: %d events; run of the file name , entry , graw_eventId\n" % (name, len(r)) + "".join("20260819180141 , %d , %d\n" % (n, n) for n in g)); print(name, len(r), "events,", len(t), "quantities")
