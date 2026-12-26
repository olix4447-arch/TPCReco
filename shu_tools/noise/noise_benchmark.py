#!/usr/bin/env python3
"""noise_benchmark.py - quantitative comparison of the noise models A, B, C with data.

Two-fold cross-validation on the events of a noise_dump_graw file: the profile (models A, B and the
overlay library of C) is extracted from the events at even positions and tested on the events at
odd positions, and the other way round. Compared quantities:
  noise   : mean and sigma per plane (pedestal subtracted), per-channel sigma, per-event baseline
            (DC) offsets, skewness, kurtosis, tail fractions, PSD 0-fs/2, autocorrelation,
            zero-lag correlations (same AGET / same AsAd / other AsAd), AGET-coherent fraction
  reco    : on noise-only events, against held-out real noise blocks (REF = overlay of the library
            of the test events): shuAnalysis threshold (mean + 2.8 sigma), bins above it, islands,
            largest island; standard hit filter (recoClusterThreshold 35 / 2 / 5 and 100 / 1 / 3)
  signal  : with noiseless MC events (noise_dump_mc files, --mc-signal) + crosstalk: fraction of the
            signal charge above the shu threshold, signal bins kept, fake bins, signal fraction in the
            largest island; standard filter fake pixels and signal pixels kept; model vs REF and MC
            without noise vs REF
  xtalk   : closure - the crosstalk fit of noise_extract.py run on MC signal + noise model + crosstalk
Outputs: OUTDIR/benchmark.json, OUTDIR/benchmark.md (tables), OUTDIR/plots/*.png

Usage: noise_benchmark.py --dump dump.root [--mc-signal mc.root ...] --out OUTDIR [--n-mc 30] [--n-signal 40]
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import noiselib as nl          # noqa: E402
import noise_models as nm      # noqa: E402
import noisemetrics as mt      # noqa: E402
import noise_extract as nx     # noqa: E402

MODELS = ["A", "B", "C"]
STD_SETTINGS = {"thr35": (35.0, 2, 5), "thr100": (100.0, 1, 3)}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dump", required=True)
    p.add_argument("--mc-signal", action="append", default=[], help="noise_dump_mc file(s) of noiseless MC events")
    p.add_argument("--out", required=True)
    p.add_argument("--n-mc", type=int, default=30, help="noise-only events per model and fold")
    p.add_argument("--n-signal", type=int, default=40, help="MC signal events per fold")
    p.add_argument("--seed", type=int, default=2024)
    p.add_argument("--extract-opts", default="", help="extra options of noise_extract.py (quoted)")
    p.add_argument("--reuse", action="store_true", help="reuse existing fold profiles")
    return p.parse_args()


def run_extract(dump, select, prefix, extra, reuse):
    if reuse and os.path.exists(prefix + ".root"):
        return
    cmd = [sys.executable, os.path.join(HERE, "noise_extract.py"), "--dump", dump, "--select", select, "--out", prefix] + extra.split()
    nl.log("  " + " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.stderr.write(r.stdout + r.stderr)
        raise SystemExit("noise_extract.py failed")


class ExtractArgs:
    """Default settings of noise_extract.py (signal finding, crosstalk victims)."""
    nsig, pad_before, pad_after, far, xtalk_min_amp = 5.0, 12, 30, 8, 300.0

    def __init__(self, prof):
        self.min_ped, self.max_ped, self.min_sig, self.max_sig = prof.min_ped, prof.max_ped, prof.min_sig, prof.max_sig


def load_data(dump, select, cm, prof):
    """Processed test events with the predicted crosstalk (coefficients of the training profile)
    removed from the channels without signal - the same treatment as the noise statistics."""
    f, _, _ = nl.open_dump(dump)
    args = ExtractArgs(prof)
    xt = nx.Crosstalk(cm, args)
    coef = None
    if prof.xt is not None:
        coef = {k: prof.xt[k] for k in nx.XT_NAMES}
    V = []
    for pos, (ev, lc, raw) in enumerate(nl.iterate_events(f, cm.n_asad)):
        if (select == "even" and pos % 2) or (select == "odd" and not pos % 2):
            continue
        V.append(nx.corrected_event(raw, cm, args, xt, coef))
    return np.array(V)


def load_signal(paths, n, cm):
    """n events taken in turn from the files (e.g. 2-prong and 3-prong samples mixed)."""
    import uproot
    per = [[] for _ in paths]
    want = int(math.ceil(n / len(paths)))
    for i, p in enumerate(paths):
        t = uproot.open(p)["mcframes"]
        for chunk in t.iterate(["v"], step_size=16, entry_stop=want, library="np"):
            for x in chunk["v"]:
                per[i].append(x.reshape(cm.n_asad, 4, 64, nl.N_CELL).astype(np.float64))
    S = [ev for group in zip(*per) for ev in group]
    return np.array(S[:n])


class FakeEV:
    """EventView built from processed values (for the crosstalk closure)."""

    def __init__(self, v, cm, args):
        self.v = v
        self.sc = nl.signal_cells(args.min_sig, args.max_sig)
        self.mask, self.has, _, _ = nl.find_signal(v, self.sc, nsig=args.nsig, pad_before=args.pad_before, pad_after=args.pad_after)
        N = cm.n_chan
        self.vf = v.reshape(N, nl.N_CELL)[:, self.sc]
        self.mf = self.mask.reshape(N, nl.N_CELL)[:, self.sc]
        self.hf = self.has.reshape(N)
        self.raw = None


def xt_closure(V, cm, args):
    class A:  # default extraction settings
        min_sig, max_sig, nsig, pad_before, pad_after, far, xtalk_min_amp = args["min_sig"], args["max_sig"], 5.0, 12, 30, 8, 300.0
    xt = nx.Crosstalk(cm, A)
    acc = nx.Accum.__new__(nx.Accum)
    acc.cm, acc.args, acc.xt = cm, A, xt
    acc.delays = [0]
    acc.xt_events, acc.xt_split, acc.xt_fpn = [], [], []
    for e in range(V.shape[0]):
        acc.add_crosstalk(FakeEV(V[e], cm, A))
    if not acc.xt_events:
        return {}
    XtX = sum(x[0][0] for x in acc.xt_events); Xty = sum(x[0][1] for x in acc.xt_events)
    b = np.linalg.solve(XtX + 1e-9 * np.trace(XtX) / 5 * np.eye(5), Xty)
    return dict(zip(nx.XT_NAMES, b.tolist()))


def noise_metrics(st, ref):
    """Deviations of the noise statistics st from the reference statistics ref."""
    out = {}
    con_sd_ratio = st["sigma_ch"] / np.maximum(ref["sigma_ch"], 1e-9)
    for p in nl.PLANES:
        out[f"sigma_{p}_rel"] = st[p]["sigma_median"] / ref[p]["sigma_median"] - 1
        out[f"mean_{p}_diff"] = st[p]["mean_median"] - ref[p]["mean_median"]
        out[f"dc_rms_{p}_rel"] = st[p]["dc_rms"] / ref[p]["dc_rms"] - 1
        out[f"kurt_{p}_diff"] = st[p].get("kurt", np.nan) - ref[p].get("kurt", np.nan)
        out[f"frac_gt3_{p}_ratio"] = st[p].get("frac_gt3", np.nan) / max(ref[p].get("frac_gt3", np.nan), 1e-12)
    out["sigma_channel_rms_rel"] = float(np.sqrt(np.nanmean((con_sd_ratio[ref["sigma_ch"] > 0] - 1) ** 2)))
    f = st["freq"]
    sel = f > 0.05
    lr = [np.sqrt(np.mean(np.log10(np.maximum(st["psd"][p][sel], 1e-12) / np.maximum(ref["psd"][p][sel], 1e-12)) ** 2)) for p in range(3)]
    out["psd_log10_rms"] = float(np.mean(lr))
    df = f[1] - f[0]
    for lo, hi in ((0.05, 0.5), (0.5, 2.0), (2.0, 5.0), (5.0, f[-1] + 1)):
        b = (f >= lo) & (f < hi)
        out[f"psd_band_{lo:g}_{min(hi, f[-1]):g}MHz_ratio"] = float(st["psd"][:, b].sum() * df / max(ref["psd"][:, b].sum() * df, 1e-12))
    for lag in (1, 5, 10):
        out[f"acorr_lag{lag}_diff"] = float(np.mean(st["acorr"][:, lag] - ref["acorr"][:, lag]))
    for k in ("corr_same_aget", "corr_same_asad", "corr_other_asad"):
        out[k + "_diff"] = st[k] - ref[k]
    out["coherent_fraction_ratio"] = st["coherent_fraction"] / ref["coherent_fraction"] if ref["coherent_fraction"] > 0 else np.nan
    # within-AGET correlation structure
    N = st["corr"].shape[0]
    AG = np.repeat(np.arange(N // 64), 64)
    same = (AG[:, None] == AG[None, :]) & ~np.eye(N, dtype=bool)
    d = (st["corr"] - ref["corr"])[same]
    out["corr_matrix_same_aget_rms_diff"] = float(np.sqrt(np.nanmean(d ** 2)))
    return out


def summarize(table_rows, keys):
    return {k: float(np.nanmean([r[k] for r in table_rows])) for k in keys}


def plot_all(outdir, data_st, model_st, reco_ref, reco_mod, sig_res, cm):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(os.path.join(outdir, "plots"), exist_ok=True)
    col = {"data": "k", "A": "tab:blue", "B": "tab:orange", "C": "tab:green", "REF": "tab:gray", "none": "tab:red"}
    f = data_st["freq"]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    for p in range(3):
        ax[p].semilogy(f, data_st["psd"][p], col["data"], lw=2, label="data (test events)")
        for m in MODELS:
            ax[p].semilogy(f, model_st[m]["psd"][p], col[m], lw=1, label=f"model {m}")
        ax[p].set_title(f"{nl.PLANES[p]}: PSD of the pedestal-subtracted noise"); ax[p].set_xlabel("f [MHz]")
        ax[p].set_ylabel("PSD [ADC$^2$/MHz]")
    ax[0].legend()
    plt.tight_layout(); plt.savefig(os.path.join(outdir, "plots", "psd_data_vs_models.png"), dpi=80); plt.close()
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    L = cm.length.reshape(-1); con = cm.connected.reshape(-1)
    ax[0].scatter(L[con], data_st["sigma_ch"][con], s=4, c="k", label="data")
    for m in MODELS:
        ax[0].scatter(L[con], model_st[m]["sigma_ch"][con], s=2, c=col[m], alpha=0.5, label=m)
    ax[0].set_xlabel("strip length [mm]"); ax[0].set_ylabel("sigma [ADC]"); ax[0].legend(); ax[0].set_title("noise sigma per channel")
    for m in ["data"] + MODELS:
        st = data_st if m == "data" else model_st[m]
        ax[1].plot(st["acorr"].mean(0), col[m], label=m)
    ax[1].axhline(0, color="0.6", lw=0.5); ax[1].set_xlabel("lag [cells]"); ax[1].set_title("autocorrelation"); ax[1].legend()
    plt.tight_layout(); plt.savefig(os.path.join(outdir, "plots", "sigma_acorr.png"), dpi=80); plt.close()
    # reco noise-only distributions
    keys = ["shu_U_threshold", "shu_U_n_above", "shu_U_largest_island", "std_thr35_kept"]
    fig, ax = plt.subplots(1, len(keys), figsize=(18, 4))
    for i, k in enumerate(keys):
        allv = np.concatenate([reco_ref[k]] + [reco_mod[m][k] for m in MODELS])
        bins = np.linspace(np.nanmin(allv), np.nanmax(allv) + 1e-9, 25)
        ax[i].hist(reco_ref[k], bins, histtype="step", color="k", lw=2, label="REF (held-out data noise)")
        for m in MODELS:
            ax[i].hist(reco_mod[m][k], bins, histtype="step", color=col[m], label=m)
        ax[i].set_title(k + " (noise only)", fontsize=9)
    ax[0].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(outdir, "plots", "reco_noise_only.png"), dpi=80); plt.close()
    if sig_res:
        keys = ["shu_U_threshold", "shu_U_signal_charge_above_thr", "shu_U_fake_bins", "std_thr35_fake"]
        fig, ax = plt.subplots(1, len(keys), figsize=(18, 4))
        for i, k in enumerate(keys):
            allv = np.concatenate([sig_res[m][k] for m in sig_res])
            allv = allv[np.isfinite(allv)]
            bins = np.linspace(allv.min(), allv.max() + 1e-9, 25)
            for m in sig_res:
                ax[i].hist(sig_res[m][k], bins, histtype="step", color=col.get(m, "m"), lw=2 if m == "REF" else 1, label=m)
            ax[i].set_title(k + " (MC signal + noise)", fontsize=9)
        ax[0].legend(fontsize=7)
        plt.tight_layout(); plt.savefig(os.path.join(outdir, "plots", "reco_signal.png"), dpi=80); plt.close()


def main():
    a = parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    _, ch, meta = nl.open_dump(a.dump)
    cm = nl.ChannelMap(ch)
    fs = meta["samplingRate"]
    cross = nx.crossing_matrix(cm)
    S_all = load_signal(a.mc_signal, a.n_signal * 2, cm) if a.mc_signal else None
    results = {"folds": [], "inputs": {"dump": a.dump, "mc_signal": a.mc_signal}}
    noise_rows = {m: [] for m in MODELS + ["REF"]}
    reco_rows = {m: [] for m in MODELS}
    sig_rows = {m: [] for m in MODELS + ["none"]}
    xt_rows = []
    keep_for_plots = None
    for fold, (train, test) in enumerate((("even", "odd"), ("odd", "even"))):
        nl.log(f"fold {fold}: profile from {train} events, test on {test} events")
        ptrain = os.path.join(a.out, f"profile_fold{fold}_{train}")
        ptest = os.path.join(a.out, f"profile_fold{fold}_{test}")
        run_extract(a.dump, train, ptrain, a.extract_opts, a.reuse)
        run_extract(a.dump, test, ptest, a.extract_opts, a.reuse)
        prof = nm.NoiseProfile(ptrain + ".root")
        pref = nm.NoiseProfile(ptest + ".root")
        proc = (prof.min_ped, prof.max_ped, prof.min_sig, prof.max_sig)
        sc = nl.signal_cells(prof.min_sig, prof.max_sig)
        Vd = load_data(a.dump, test, cm, prof)
        st_data = mt.noise_stats(Vd, cm, fs, sc)
        st_mod = {}
        V_mod = {}
        for m in MODELS:
            V_mod[m] = nm.generate(prof, m, a.n_mc, rng)
            st_mod[m] = mt.noise_stats(V_mod[m], cm, fs, sc)
            noise_rows[m].append(noise_metrics(st_mod[m], st_data))
        V_ref = nm.generate(pref, "C", a.n_mc, rng)
        st_ref = mt.noise_stats(V_ref, cm, fs, sc)
        noise_rows["REF"].append(noise_metrics(st_ref, st_data))
        # reconstruction-level metrics on noise-only events (models vs held-out real noise)
        rr = mt.reco_metrics(V_ref, cm, STD_SETTINGS)
        rm = {m: mt.reco_metrics(V_mod[m], cm, STD_SETTINGS) for m in MODELS}
        for m in MODELS:
            reco_rows[m].append({k: mt.compare_distributions(rm[m][k], rr[k]) for k in rr})
        fold_res = {"train": train, "test": test, "n_test_events": int(Vd.shape[0]),
                    "data_stats": {p: st_data[p] for p in nl.PLANES} | {k: st_data[k] for k in ("corr_same_aget", "corr_same_asad", "corr_other_asad", "coherent_fraction")},
                    "ref_noise_only": {k: float(np.nanmean(v)) for k, v in rr.items()}}
        # signal events
        sig_res = None
        if S_all is not None and len(S_all):
            S = S_all[fold * a.n_signal:(fold + 1) * a.n_signal] if len(S_all) >= 2 * a.n_signal else S_all
            E = len(S)
            Sflat = S.reshape(E, cm.n_chan, nl.N_CELL)
            truth = np.zeros_like(S)
            truth[..., sc] = S[..., sc]
            tot = {"REF": nm.add_signal(nm.generate(pref, "C", E, rng), Sflat, prof, cross)}
            for m in MODELS:
                tot[m] = nm.add_signal(nm.generate(prof, m, E, rng), Sflat, prof, cross)
            zero = np.full_like(tot["REF"], np.nan); zero[..., sc] = 0.0
            tot["none"] = nm.add_signal(zero, Sflat, prof, cross, xt=False)
            sig_res = {m: mt.reco_metrics(tot[m], cm, STD_SETTINGS, truth=truth) for m in tot}
            for m in MODELS + ["none"]:
                sig_rows[m].append({k: mt.compare_distributions(sig_res[m][k], sig_res["REF"][k]) for k in sig_res["REF"]})
            fold_res["signal_ref"] = {k: float(np.nanmean(v)) for k, v in sig_res["REF"].items()}
            # crosstalk closure (model C noise + crosstalk) and the same without crosstalk
            xt_in = prof.xt
            clo = xt_closure(tot["C"], cm, {"min_sig": prof.min_sig, "max_sig": prof.max_sig})
            nox = nm.add_signal(nm.generate(prof, "C", E, rng), Sflat, prof, cross, xt=False)
            clo0 = xt_closure(nox, cm, {"min_sig": prof.min_sig, "max_sig": prof.max_sig})
            xt_rows.append({"input": {k: xt_in[k] for k in nx.XT_NAMES}, "recovered": clo, "recovered_without_xt": clo0})
        results["folds"].append(fold_res)
        if keep_for_plots is None:
            keep_for_plots = (st_data, st_mod, rr, rm, sig_res)
        nl.log(f"  fold {fold} done, {time.time() - t0:.0f} s")
    # ---- aggregate
    nkeys = noise_rows["A"][0].keys()
    results["noise"] = {m: summarize(noise_rows[m], nkeys) for m in noise_rows}
    results["reco_noise_only"] = {m: {k: {kk: float(np.nanmean([r[k][kk] for r in reco_rows[m]])) for kk in ("mean_model", "mean_ref", "rel_diff", "ks")}
                                      for k in reco_rows[m][0]} for m in MODELS}
    if sig_rows["A"]:
        results["reco_signal"] = {m: {k: {kk: float(np.nanmean([r[k][kk] for r in sig_rows[m]])) for kk in ("mean_model", "mean_ref", "rel_diff", "ks")}
                                      for k in sig_rows[m][0]} for m in sig_rows}
        results["crosstalk_closure"] = xt_rows
    # ranking: mean absolute deviation over normalized key metrics
    keyset = ["sigma_U_rel", "sigma_V_rel", "sigma_W_rel", "sigma_channel_rms_rel", "dc_rms_U_rel", "dc_rms_V_rel", "dc_rms_W_rel",
              "psd_log10_rms", "acorr_lag1_diff", "acorr_lag5_diff", "acorr_lag10_diff", "corr_same_aget_diff", "corr_same_asad_diff",
              "corr_matrix_same_aget_rms_diff"]
    score = {}
    for m in MODELS + ["REF"]:
        score[m] = float(np.nanmean([abs(results["noise"][m][k]) for k in keyset]))
    reco_keys = [k for k in results["reco_noise_only"]["A"] if k.endswith(("threshold", "n_above", "largest_island", "kept"))]
    for m in MODELS:
        score[m + "_reco_ks"] = float(np.nanmean([results["reco_noise_only"][m][k]["ks"] for k in reco_keys]))
        score[m + "_reco_absrel"] = float(np.nanmean([abs(results["reco_noise_only"][m][k]["rel_diff"]) for k in reco_keys]))
    if "reco_signal" in results:
        sk = [k for k in results["reco_signal"]["A"] if any(s in k for s in ("threshold", "signal_charge_above_thr", "signal_bins_kept", "fake", "signal_in_largest", "signal_pixels_kept"))]
        for m in MODELS + ["none"]:
            score[m + "_signal_ks"] = float(np.nanmean([results["reco_signal"][m][k]["ks"] for k in sk]))
            score[m + "_signal_absrel"] = float(np.nanmean([abs(results["reco_signal"][m][k]["rel_diff"]) for k in sk]))
    results["score"] = score
    results["runtime_s"] = time.time() - t0
    nl.save_json(results, os.path.join(a.out, "benchmark.json"))
    plot_all(a.out, *keep_for_plots, cm)
    # ---- markdown tables
    L = ["# Noise model benchmark", "", f"data: {a.dump}; 2-fold cross-validation; {a.n_mc} noise events per model and fold", ""]
    L += ["## Noise statistics (model - data of the held-out events)", "", "| metric | A | B | C | REF |", "|---|---|---|---|---|"]
    for k in nkeys:
        L.append(f"| {k} | " + " | ".join(f"{results['noise'][m][k]:+.3f}" for m in MODELS + ["REF"]) + " |")
    L += ["", "## Reconstruction-level metrics, noise-only events (model vs held-out real noise): relative difference of the mean / KS", "",
          "| metric | REF mean | A | B | C |", "|---|---|---|---|---|"]
    for k in reco_keys:
        L.append(f"| {k} | {results['reco_noise_only']['A'][k]['mean_ref']:.3g} | " +
                 " | ".join(f"{results['reco_noise_only'][m][k]['rel_diff']:+.2f} / {results['reco_noise_only'][m][k]['ks']:.2f}" for m in MODELS) + " |")
    if "reco_signal" in results:
        L += ["", "## MC signal + noise (+crosstalk) vs MC signal + held-out real noise: relative difference / KS", "",
              "| metric | REF mean | no noise | A | B | C |", "|---|---|---|---|---|---|"]
        for k in sk:
            L.append(f"| {k} | {results['reco_signal']['A'][k]['mean_ref']:.3g} | " +
                     " | ".join(f"{results['reco_signal'][m][k]['rel_diff']:+.2f} / {results['reco_signal'][m][k]['ks']:.2f}" for m in ["none"] + MODELS) + " |")
        L += ["", "## Crosstalk closure", ""]
        for i, r in enumerate(xt_rows):
            L.append(f"fold {i}: input " + ", ".join(f"{k}={r['input'][k]:.2e}" for k in nx.XT_NAMES))
            L.append("  recovered (C + crosstalk): " + ", ".join(f"{k}={v:.2e}" for k, v in r["recovered"].items()))
            L.append("  recovered (C, no crosstalk): " + ", ".join(f"{k}={v:.2e}" for k, v in r["recovered_without_xt"].items()))
    L += ["", "## Score (lower = closer to data)", "", "| | " + " | ".join(score.keys()) + " |", "|" + "---|" * (len(score) + 1),
          "| | " + " | ".join(f"{v:.3f}" for v in score.values()) + " |"]
    open(os.path.join(a.out, "benchmark.md"), "w").write("\n".join(L) + "\n")
    nl.log(f"written {a.out}/benchmark.json, benchmark.md, plots/ ({time.time() - t0:.0f} s)")
    for k, v in score.items():
        nl.log(f"  score {k}: {v:.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
