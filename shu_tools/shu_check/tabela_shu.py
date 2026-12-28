#!/usr/bin/env python3
"""Flat table: REAL DATA (set SET, shu of tpcReco with its original constants) with the ends of the pre-filter, and MC (with the true vertex and ends, same cuts as the set).   Usage: tabela_shu.py SET [MC_KIND...]
Output: tabele/SET.csv, tabele/SET.npz, tabele/MC_KIND_SET.npz"""
import csv, glob, os, sys
import numpy as np, uproot
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(H); B = os.path.dirname(S); os.makedirs(S + "/tabele", exist_ok=True); MCR = os.environ.get("MC_DIR", B + "/shu_output/mc/E826_110_5k_strip_saturation"); MCD = MCR + "/full/%s/"; SHU = os.environ.get("MC_SHU", S + "/MC"); TAG = os.environ.get("MC_TAG", ""); NAME = sys.argv[1]
CUT = dict(strict=lambda L, Q: (L > 22) & (L < 75) & (Q > .08 * L) & (Q < .25 * L - .8) & (Q < -.7 * L + 39.5), loose=lambda L, Q: (L > 15) & (L < 80) & (Q > .07 * L) & (Q < .27 * L - .5) & (Q < -.7 * L + 39.5), uncertain=lambda L, Q: (L > 15) & (L < 80) & (Q > .07 * L) & (Q < .27 * L - .5) & (Q >= -.7 * L + 39.5) & (Q < -.7 * L + 42.5))[NAME]
SC = ["eventID", "skipped", "isFlipped", "cluster_total_charge", "chi2pdof1", "chi2pdof2"] + ["charge%s%s" % (p, d) for p in ("Alpha", "Carbon") for d in "UVW"]


def shu(p):
    f = uproot.open(p); t = f["tree" if "tree;1" in f else "shuTree"]; a = {k: t[k].array(library="np") for k in SC}; a["pair"] = np.array([str(x) for x in t["selected"].array(library="np")])
    for n, b in (("V", "vVertex"), ("A", "vAlpha"), ("C", "vCarbon")): v = t[b].array(); a[n] = np.stack([np.asarray(v[c]) for c in ("fX", "fY", "fZ")], 1)
    return a


def derived(a):
    d, c = a["A"] - a["V"], a["C"] - a["V"]; n = np.linalg.norm; a["LA"], a["LC"] = n(d, axis=1), n(c, axis=1); a["L"] = a["LA"] + a["LC"]; a["LAC"] = n(a["A"] - a["C"], axis=1); u, w = d / np.maximum(a["LA"], 1e-9)[:, None], c / np.maximum(a["LC"], 1e-9)[:, None]
    a["arms"] = np.degrees(np.arccos(np.clip((u * w).sum(1), -1, 1))); a["cosX"] = u[:, 0]; a["phi"] = np.degrees(np.arctan2(u[:, 2], u[:, 1])); a["drift"] = np.degrees(np.arccos(np.clip(np.abs(u[:, 2]), 0, 1))); a["qA"] = sum(a["chargeAlpha" + p] for p in "UVW"); a["qC"] = sum(a["chargeCarbon" + p] for p in "UVW")
    # sound result: finite ends in the chamber, both arms > 2 mm, arms opposite within 30 deg (two-body decay)
    a["finite"] = (np.abs(np.concatenate([a["V"], a["A"], a["C"]], 1)) < 250).all(1); a["good"] = a["finite"] & (a["LA"] > 2) & (a["LC"] > 2) & (a["arms"] > 150); return a


def ends(v, x):   # true: the two most distant points of the event (vertex, stopping points)
    x = np.concatenate([v[None], x]); d = np.linalg.norm(x[:, None] - x[None], axis=2); i, j = np.unravel_index(d.argmax(), d.shape); return np.stack([x[i], x[j]])


PE = ["endpoint%d_%s" % (i, c) for i in (1, 2) for c in "xyz"]
def compare(a, t, j=slice(None)):   # ends of the pre-filter P1, P2
    a["P1"], a["P2"] = (np.stack([t["endpoint%d_%s" % (i, c)][j] for c in "xyz"], 1) for i in (1, 2)); return a


join = lambda l: {k: np.concatenate([x[k] for x in l]) for k in l[0]}
if __name__ == "__main__":
    a = join([shu(p) for p in sorted(glob.glob("%s/dane/%s/part_*/*.root" % (S, NAME)))]); i = np.argsort(a["eventID"]); a = derived({k: v[i] for k, v in a.items()}); t = uproot.open("%s/analiza_wybrane/tabele/%s.root" % (B, NAME))["events"].arrays(["graw_eventId", "run", "eventID", "endpointDist3D", "clusterTotalCharge"] + PE, library="np"); compare(a, t); assert (a["eventID"] == t["graw_eventId"]).all()
    a.update(run=t["run"], original=t["eventID"], Lpre=t["endpointDist3D"], Qpre=t["clusterTotalCharge"] / 1e5); r = a["cluster_total_charge"] / 1e5 / a["Qpre"]; assert (np.abs(r - 1) < .1).mean() > .97, "the events are not those of the set: charge differs from the pre-filter"; print("same events as in the pre-filter table: charge within 10%% for %d of %d" % ((np.abs(r - 1) < .1).sum(), len(r))); np.savez(S + "/tabele/%s.npz" % NAME, **a)
    with open(S + "/tabele/%s.csv" % NAME, "w", newline="") as f:
        w = csv.writer(f); w.writerow("graw_eventId,runId,eventId,good,total_length_mm,alpha_length_mm,carbon_length_mm,angle_between_arms_deg,vertex_x,vertex_y,vertex_z,alpha_x,alpha_y,alpha_z,carbon_x,carbon_y,carbon_z,cos_theta_x,phi_deg,angle_to_drift_deg,charge_alpha,charge_carbon,plane_pair,prefilter_length_mm,prefilter_charge_1e5ADC".split(","))
        for j in range(len(i)): w.writerow([a["eventID"][j], a["run"][j], a["original"][j], int(a["good"][j])] + ["%.2f" % x for x in (a["L"][j], a["LA"][j], a["LC"][j], a["arms"][j], *a["V"][j], *a["A"][j], *a["C"][j])] + ["%.4f" % a["cosX"][j], "%.1f" % a["phi"][j], "%.1f" % a["drift"][j], "%.0f" % a["qA"][j], "%.0f" % a["qC"][j], a["pair"][j], "%.2f" % a["Lpre"][j], "%.3f" % a["Qpre"][j]])
    print("REAL DATA", NAME, len(i), "good %.1f%%" % (100 * a["good"].mean()))
    for k in sys.argv[2:]:
        import pickle; I = pickle.load(open(MCR + "/in_beam.pkl", "rb"))[k]; ok = {(x, y) for x, y in zip(I["endpointDist3D"], I["clusterTotalCharge"]) if CUT(x, y / 1e5)}; pre = uproot.open(MCD % k + "all_events/prefilter.root")["prefilter"].arrays(["endpointDist3D", "clusterTotalCharge", "eventID"] + PE, library="np"); R = []
        for p in sorted(glob.glob("%s/%s/*/*.root" % (SHU, k))):
            n = int(p.split("/")[-2]); r = shu(p); f = uproot.open(MCD % k + "mc_%s_%03d.root" % (k, n)); e = f["TPCData/Event/myEventInfo/myEventInfo.eventId"].array(library="np"); sim = f["TPCData/SimEvent"]; st, sp = sim["tracks/tracks.stopPos"].array(), sim["tracks/tracks.startPos"].array(); o = 100 * n; assert len(e) == 100 and (pre["eventID"][o:o + 100] == e).all(); at = {int(x): q for q, x in enumerate(e)}; j = np.array([at[int(x)] for x in r["eventID"]])
            xyz = lambda v: np.array([[t["fX"], t["fY"], t["fZ"]] for t in v.tolist()]); T = [(xyz(sp[q])[0], xyz(st[q])) for q in j]; V = np.array([x[0] for x in T]); far = [np.argsort(-np.linalg.norm(x[1] - x[0], axis=1)) for x in T]; r.update(nfile=np.full(len(j), n), tV=V, tA=np.array([x[1][m[0]] for x, m in zip(T, far)]), tC=np.array([x[1][m[1]] for x, m in zip(T, far)]), Lpre=pre["endpointDist3D"][o + j], Qpre=pre["clusterTotalCharge"][o + j] / 1e5, E=np.array([ends(*x) for x in T]), sel=np.array([(x, y) in ok for x, y in zip(pre["endpointDist3D"][o + j], pre["clusterTotalCharge"][o + j])])); compare(r, pre, o + j); R.append(r)
        r = join(R); m = r.pop("sel"); beam = {(x, y) for x, y in zip(I["endpointDist3D"], I["clusterTotalCharge"])}; r["beam"] = np.array([(x, y * 1e5) in beam or (x, np.float64(round(y * 1e5, 3))) in beam for x, y in zip(r["Lpre"], r["Qpre"])]); print("MC" + TAG, k, len(m), "events, in the cut", m.sum(), end=" "); allr = dict(L=r["Lpre"], Q=r["Qpre"], sel=m, true=np.linalg.norm(r["E"][:, 0] - r["E"][:, 1], axis=1), inbeam=r.pop("beam")); np.savez(S + "/tabele/wszystkie_MC%s_%s_%s.npz" % (TAG, k, NAME), **allr); r = derived({q: v[m] for q, v in r.items()}); r["tLA"], r["tLC"] = np.linalg.norm(r["tA"] - r["tV"], axis=1), np.linalg.norm(r["tC"] - r["tV"], axis=1); r["dV"] = np.linalg.norm(r["V"] - r["tV"], axis=1); u = (r["A"] - r["V"]) / np.maximum(r["LA"], 1e-9)[:, None]; tu = (r["tA"] - r["tV"]) / r["tLA"][:, None]; r["dang"] = np.degrees(np.arccos(np.clip((u * tu).sum(1), -1, 1))); np.savez(S + "/tabele/MC%s_%s_%s.npz" % (TAG, k, NAME), **r)
        g = r["good"]; md = np.median; print("good %.1f%% | vertex error median %.1f mm, 90%% %.1f | true alpha %.1f, measured %.1f | true second arm %.1f, measured %.1f | direction reversed (> 90 deg) %.1f%% | direction error median %.1f deg" % (100 * g.mean(), md(r["dV"][g]), np.percentile(r["dV"][g], 90), md(r["tLA"]), md(r["LA"][g]), md(r["tLC"]), md(r["LC"][g]), 100 * (r["dang"][g] > 90).mean(), md(r["dang"][g][r["dang"][g] < 90])))
