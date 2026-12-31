#!/usr/bin/env python3
"""table.py SAMPLE TAG OUT - table of the results for the user (OUT.csv and OUT.root).  mm, MeV, degrees
reaction: 16O or 12C (smaller cost).  alpha_score = (cost(single alpha) - cost(chosen reaction)) / 100: below 0 the single alpha fits better; alpha_like = 1 marks the events below ALPHA_LIMIT, no event is removed.  theta: angle of the alpha to the photon beam (beam along -x), phi around the beam (0 = +y, 90 = +z).  width_rel: width of the track, 1 = a track from the beam.  drift_cm: drift distance from the width of the track (diffusion), 9.8 = the beam; long_drift = 1 above 14 cm: not from the beam.  Fit with width=0: drift_cm = nan, long_drift = -1 (not known)"""

import sys, csv, uproot
from common import *

# alpha_like = 1 when alpha_score < ALPHA_LIMIT (compared before rounding).  0.5 since 2026-12-30 (before: 0): MC, 88 % instead of 77 % of the single alphas marked
ALPHA_LIMIT = 0.5
name, tag, out = sys.argv[1:4]
N = np.linalg.norm
r = np.load(H + "results/fit_%s_%s.npz" % (name, tag))["r"]
n = len(r)
i = np.arange(n)
h = np.argmin(np.nan_to_num(r[:, [0, 30]], nan=1e30), 1)
g = lambda k: np.stack([r[i, h * 30 + k + q] for q in range(3)], 1)
v, a, c1, c2 = g(1), g(4), g(7), g(10)
d = a - v
u = d / N(d, axis=1)[:, None]
C = {"event": i}
f = H + "../analiza_wybrane/tabele/%s.root" % name
if os.path.exists(f):
    # true run and event number
    t = uproot.open(f)["events"].arrays(["graw_eventId", "run", "eventID"], library="np")
    o = np.argsort(t["graw_eventId"])
    assert len(o) == n and (t["graw_eventId"][o] == i).all()
    C["run"] = t["run"][o]
    C["run_event"] = t["eventID"][o]
C["reaction"] = np.where(h == 0, 16, 12)
for nm, x in (("vertex", v), ("alpha_end", a), ("end2", c1), ("end3", c2)):
    for q in range(3):
        C["%s_%s" % (nm, "xyz"[q])] = x[:, q].round(2)
C["E_cm_MeV"] = np.exp(r[i, h * 30 + 13]).round(3)
C["E_alpha_MeV"] = r[i, h * 30 + 25].round(3)
C["alpha_arm_mm"] = N(d, axis=1).round(2)
C["arm2_mm"] = N(c1 - v, axis=1).round(2)
C["arm3_mm"] = N(c2 - v, axis=1).round(2)
C["theta_deg"] = np.degrees(np.arccos(np.clip(-u[:, 0], -1, 1))).round(1)
C["phi_deg"] = np.degrees(np.arctan2(u[:, 2], u[:, 1])).round(1)
C["cost_per_pixel"] = (r[i, h * 30] / r[:, 90]).round(2)
C["reaction_score"] = ((r[:, 30] - r[:, 0]) / 100).round(1)
C["alpha_score"] = ((r[:, 60] - r[i, h * 30]) / 100).round(3)
C["alpha_like"] = ((r[:, 60] - r[i, h * 30]) / 100 < ALPHA_LIMIT).astype(int)
C["width_rel"] = np.exp(r[i, h * 30 + 18]).round(3)
C["drift_cm"] = (9.8 * np.exp(2 * r[i, h * 30 + 18])).round(1)
C["long_drift"] = (C["drift_cm"] > 14).astype(int)
fixed = (np.nan_to_num(r[i, h * 30 + 18]) == 0).all()
C["drift_cm"], C["long_drift"] = (
    (np.full(n, np.nan), np.full(n, -1)) if fixed else (C["drift_cm"], C["long_drift"])
)
C["vertex_in_beam"] = (abs(v[:, 1] + 1.8) < 8).astype(int)
bad = np.zeros(n, int)
p = H + "przeglad/uwagi.csv"
note = {int(q["event"]): q["uwaga"] for q in csv.DictReader(open(p))} if name == "strict" else {}
C["checked_by_eye_bad"] = np.array([1 if "niewiarygodny" in note.get(k, "") else 0 for k in i])
with open(out + ".csv", "w", newline="") as F:
    w = csv.writer(F)
    w.writerow(list(C) + ["note"])
    [w.writerow([C[k][j] for k in C] + [note.get(j, "")]) for j in range(n)]
with uproot.recreate(out + ".root") as F:
    F["events"] = {k: np.asarray(x) for k, x in C.items()}
print(
    n,
    "events ->",
    out + ".csv / .root |",
    "16O",
    (h == 0).sum(),
    "12C",
    (h == 1).sum(),
    "| 16O class: vertex outside the beam",
    ((h == 0) & (C["vertex_in_beam"] == 0)).sum(),
    "alpha-like",
    ((h == 0) & (C["alpha_like"] == 1)).sum(),
    "long drift",
    ((h == 0) & (C["long_drift"] == 1)).sum(),
)
