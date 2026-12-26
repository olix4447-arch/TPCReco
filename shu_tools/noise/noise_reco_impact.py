#!/usr/bin/env python3
"""noise_reco_impact.py - impact of the noise model on the reconstruction of MC events.

Reads the output directories of ../mc/mc_reconstruct.sh (one directory per MC file: <profile>.root with
trackTree / shuTree and compare.root with the residuals reco - truth) and makes a table per sample and
algorithm: efficiency, median |residual| of vertex / alpha end / alpha length / directions, orientation,
maxProjWidth, lineFitLoss, shu lit pixels (pixels kept by the mean + 2.8 sigma threshold and the island
step), shu fit chi2.

Usage: noise_reco_impact.py LABEL=RECO_DIR [LABEL=RECO_DIR ...] [--out OUTDIR]
       e.g.  "2p none=reco/montecarlo_E984_2prong_O16_s2000"  "2p C=reco/mc2p_overlay_s2000"
"""
import argparse
import json
import os
import sys

import numpy as np


def q68(x):
    x = np.abs(x[np.isfinite(x)])
    return float(np.quantile(x, 0.68)) if x.size else float("nan")


def med(x):
    x = x[np.isfinite(x)]
    return float(np.median(x)) if x.size else float("nan")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("samples", nargs="+", help="LABEL=RECO_DIR")
    p.add_argument("--out", default="reco_impact")
    p.add_argument("--max-events", type=int, default=None, help="use only events with eventId < N (paired samples of different length)")
    p.add_argument("--reference", default=None,
                   help="label of the sample without noise: per-event changes (same events, same seed) are added")
    a = p.parse_args()
    import uproot
    os.makedirs(a.out, exist_ok=True)
    rows = []
    dist = {}
    percmp = {}
    for item in a.samples:
        label, d = item.split("=", 1)
        cmpf = uproot.open(os.path.join(d, "compare.root"))
        for algo in ("standard", "shu", "hybrid"):
            key = f"cmp_{algo}"
            if key not in cmpf:
                continue
            c = cmpf[key].arrays(library="np")
            if a.max_events is not None:
                keep = c["eventId"] < a.max_events
                c = {k: v[keep] for k, v in c.items()}
            percmp[(label, algo)] = c
            n_true = len(c["eventId"])
            ok = np.isfinite(c["dVertex"])
            r = {"sample": label, "algorithm": algo, "events": n_true, "eff_pct": 100.0 * ok.mean() if n_true else float("nan"),
                 "vertex_mm_q68": q68(c["dVertex"]), "alpha_end_mm_q68": q68(c["dAlphaEnd"]),
                 "alpha_length_mm_median": med(c["dAlphaLength"]), "alpha_dir_deg_q68": q68(c["angleAlpha"]),
                 "carbon_dir_deg_q68": q68(c["angleCarbon"]), "orientation_pct": 100.0 * np.nanmean(c["orientationOK"][ok]) if ok.any() else float("nan")}
            rf = os.path.join(d, f"{algo}.root")
            if os.path.exists(rf):
                f = uproot.open(rf)
                tr = f["trackTree"]["track"].array(library="np")
                if a.max_events is not None:
                    tr = tr[tr["eventId"] < a.max_events]
                r["maxProjWidth_median"] = med(tr["maxProjWidth"].astype(float))
                r["lineFitLoss_median"] = med(tr["lineFitLoss"].astype(float))
                dist[(label, algo, "maxProjWidth")] = tr["maxProjWidth"].astype(float)
                if "shu" in f["trackTree"]:
                    s = f["trackTree"]["shu"].array(library="np")
                    if a.max_events is not None:
                        s = s[:len(tr)]
                    lit = s["totalNumberLitPixelsU"] + s["totalNumberLitPixelsV"] + s["totalNumberLitPixelsW"]
                    r["shu_lit_pixels_median"] = med(lit)
                    r["shu_chi2pdof_median"] = med(np.concatenate([s["chi2pdof1"], s["chi2pdof2"]]))
                    r["shu_skipped_pct"] = 100.0 * float(np.mean(s["skipped"] > 0))
                    dist[(label, algo, "shu_lit_pixels")] = lit
            rows.append(r)
    # per-event changes with respect to the sample without noise (same events)
    if a.reference:
        for r in rows:
            ref = percmp.get((a.reference, r["algorithm"]))
            cur = percmp.get((r["sample"], r["algorithm"]))
            if ref is None or cur is None or r["sample"] == a.reference:
                continue
            common, i1, i2 = np.intersect1d(ref["eventId"], cur["eventId"], return_indices=True)
            for var, name in (("dVertex", "vertex"), ("dAlphaEnd", "alpha_end"), ("dAlphaLength", "alpha_length")):
                d = np.abs(cur[var][i2]) - np.abs(ref[var][i1])
                d = d[np.isfinite(d)]
                r[f"{name}_change_mm_median"] = float(np.median(d)) if d.size else float("nan")
                r[f"{name}_change_gt2mm_pct"] = 100.0 * float(np.mean(np.abs(d) > 2.0)) if d.size else float("nan")
    cols = ["sample", "algorithm", "events", "eff_pct", "vertex_mm_q68", "alpha_end_mm_q68", "alpha_length_mm_median", "alpha_dir_deg_q68",
            "carbon_dir_deg_q68", "orientation_pct", "maxProjWidth_median", "lineFitLoss_median", "shu_lit_pixels_median", "shu_chi2pdof_median",
            "shu_skipped_pct"]
    if a.reference:
        cols += ["vertex_change_mm_median", "alpha_end_change_mm_median", "alpha_end_change_gt2mm_pct",
                 "alpha_length_change_mm_median", "alpha_length_change_gt2mm_pct"]
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        L.append("| " + " | ".join((f"{r[c]:.3g}" if isinstance(r.get(c), float) else str(r.get(c, ""))) for c in cols) + " |")
    open(os.path.join(a.out, "reco_impact.md"), "w").write("\n".join(L) + "\n")
    json.dump(rows, open(os.path.join(a.out, "reco_impact.json"), "w"), indent=1)
    print("\n".join(L))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        for var in ("maxProjWidth", "shu_lit_pixels"):
            keys = [k for k in dist if k[2] == var]
            if not keys:
                continue
            fig, ax = plt.subplots(figsize=(8, 4.5))
            allv = np.concatenate([dist[k] for k in keys]); allv = allv[np.isfinite(allv)]
            bins = np.linspace(np.percentile(allv, 1), np.percentile(allv, 99), 30)
            for k in keys:
                ax.hist(dist[k], bins, histtype="step", label=f"{k[0]} / {k[1]}")
            ax.set_title(var); ax.legend(fontsize=7)
            fig.tight_layout(); fig.savefig(os.path.join(a.out, f"{var}.png"), dpi=80); plt.close(fig)
    except Exception as e:  # plots are optional
        print("plots skipped:", e)
    return 0


if __name__ == "__main__":
    sys.exit(main())
