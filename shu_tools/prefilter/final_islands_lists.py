#!/usr/bin/env python3
"""One table with all in_beam events and their region after the loose and the strict cut on the charge CH of final_islands.py, and text lists.   Usage: final_islands_lists.py CACHE.pkl STRIP.json FINAL_ISLANDS_DIR LISTS_DIR"""
import os, sys
LISTS = sys.argv.pop(); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from final_islands import *
os.makedirs(LISTS, exist_ok=True); r = R["data"]; reg = {c: np.where(inside(D["L"], D[CH], CUT[c]), region(D["L"], D[CH]), 0) for c in CUT}; o = np.lexsort((r["eventID"], r["run"])); dz = np.abs(r["endpoint1_z"] - r["endpoint2_z"])
with open(LISTS + "/all_in_beam_events.csv", "w") as f:
    f.write("runId,eventId,length_mm,charge_1e5ADC,corrected_charge_1e5ADC,abs_dZ_mm,region_loose,region_strict\n"); [f.write("%d,%d,%.4f,%.4f,%.4f,%.4f,%d,%d\n" % (r["run"][i], r["eventID"][i], D["L"][i], D["Q"][i], D["C"][i], dz[i], reg["loose"][i], reg["strict"][i])) for i in o]
for c in CUT:
    for j, n in ((1, "16O_12C"), (2, "uncertain"), (3, "17O_18O")):
        g = o[reg[c][o] == j]; open("%s/%s_%s.txt" % (LISTS, c, n), "w").write("# 8.26 MeV, in_beam, %s cut on the %s charge, %s: %d events\n# runId , eventId\n" % (c, "corrected" if CH == "C" else "measured", n, len(g)) + "".join("%d , %d\n" % (r["run"][i], r["eventID"][i]) for i in g)); print(c, n, len(g))
