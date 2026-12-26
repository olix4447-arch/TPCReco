#!/usr/bin/env python3
"""noise_validate.py - validation plots: data vs MC without noise vs MC with the noise model.

Inputs : --data      noise_dump_graw file of data events (raw frames; processed here as in TPCReco)
         --mc-clean  noise_dump_mc file of MC events made without TPCNoiseSimulator
         --mc-noise  noise_dump_mc file of MC events made with TPCNoiseSimulator (repeatable, label=path)
Output : OUTDIR/validation.pdf (all plots), OUTDIR/*.png, OUTDIR/validation.json (numbers)

Plots: amplitude distribution of the pedestal-subtracted samples outside the signals; sigma per channel
versus strip length; PSD and autocorrelation; correlation matrix of one AsAd; example 2D projections;
shuAnalysis threshold (mean + 2.8 sigma), bins above it and largest island; standard hit filter pixels;
per-event maximum and total charge (to check MeVToChargeScale of TPCDigitizerSRC); crosstalk response of
quiet strips crossing strips with large signals.

Usage: noise_validate.py --data dump.root --mc-clean mc_clean_frames.root --mc-noise C=mc_noise_frames.root
                         [--max-events 100] --out OUTDIR
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import noiselib as nl          # noqa: E402
import noisemetrics as mt      # noqa: E402
import noise_extract as nx     # noqa: E402

STD = {"thr35": (35.0, 2, 5), "thr100": (100.0, 1, 3)}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", required=True)
    p.add_argument("--mc-clean", default=None)
    p.add_argument("--mc-noise", action="append", default=[], help="LABEL=noise_dump_mc file (repeatable)")
    p.add_argument("--max-events", type=int, default=100)
    p.add_argument("--min-ped", type=int, default=5)
    p.add_argument("--max-ped", type=int, default=25)
    p.add_argument("--min-sig", type=int, default=5)
    p.add_argument("--max-sig", type=int, default=506)
    p.add_argument("--out", required=True)
    return p.parse_args()


def load_data(path, cm, a, n):
    f, _, _ = nl.open_dump(path)
    V = []
    for ev, lc, raw in nl.iterate_events(f, cm.n_asad, max_events=n):
        V.append(nl.tpcreco_process(raw, a.min_ped, a.max_ped, a.min_sig, a.max_sig)[0])
    return np.array(V)


def load_mc(path, cm, sc, n):
    import uproot
    t = uproot.open(path)["mcframes"]
    v = t["v"].array(library="np", entry_stop=n).reshape(-1, cm.n_asad, 4, 64, nl.N_CELL).astype(np.float64)
    out = np.full(v.shape, np.nan)
    out[..., sc] = v[..., sc]
    out[:, ~cm.connected] = np.nan
    return out


def event_charge(V, cm, sc):
    """Per event: maximum sample and sum of the samples inside the signal masks."""
    M, H = mt.masks(V, sc)
    X = np.nan_to_num(V)
    mx = np.nanmax(np.where(cm.connected[None, ..., None], X, -np.inf), axis=(1, 2, 3, 4))
    tot = np.where(M, X, 0).sum(axis=(1, 2, 3, 4))
    return mx, tot, M


def xt_template(V, M, cm, sc, cross, W=30):
    """Mean response of quiet strips crossing strips with large signals (normalized to the aggressor sum)."""
    N = cm.n_chan
    D = cm.dir.reshape(N); SEC = cm.section.reshape(N); ST = cm.strip.reshape(N); CON = cm.connected.reshape(N)
    AG = np.repeat(np.arange(cm.n_asad * 4), 64)
    TV, WT = [], []
    for e in range(V.shape[0]):
        vf = np.nan_to_num(V[e].reshape(N, nl.N_CELL)); mf = M[e].reshape(N, nl.N_CELL)
        hf = mf.any(1) & CON
        sig = np.where(hf)[0]
        if sig.size == 0:
            continue
        S = np.where(mf, vf, 0.0)
        sigset = {}
        for k in sig:
            sigset.setdefault((D[k], SEC[k]), []).append(ST[k])
        for j in np.where(CON & ~hf)[0]:
            ss = sigset.get((D[j], SEC[j]), [])
            if ss and min(abs(ST[j] - s) for s in ss) < 8:
                continue
            cr = [k for k in sig if cross[j, k] and AG[k] != AG[j]]
            if not cr:
                continue
            X = S[cr].sum(0)
            pk = int(np.argmax(X)); A = X[pk]
            if A < 200 or pk - W < sc.start or pk + 2 * W >= sc.stop:
                continue
            TV.append(vf[j, pk - W:pk + 2 * W] / A); WT.append(A * A)
    if not TV:
        return None, 0
    return np.average(np.array(TV), axis=0, weights=np.array(WT)), len(TV)


def main():
    a = parse_args()
    os.makedirs(a.out, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    _, ch, meta = nl.open_dump(a.data)
    cm = nl.ChannelMap(ch)
    fs = meta["samplingRate"]
    sc = nl.signal_cells(a.min_sig, a.max_sig)
    cross = nx.crossing_matrix(cm)
    samples = {"data": load_data(a.data, cm, a, a.max_events)}
    if a.mc_clean:
        samples["MC no noise"] = load_mc(a.mc_clean, cm, sc, a.max_events)
    for item in a.mc_noise:
        label, path = item.split("=", 1) if "=" in item else ("MC + noise", item)
        samples[f"MC + noise ({label})"] = load_mc(path, cm, sc, a.max_events)
    colors = ["k", "tab:red", "tab:blue", "tab:green", "tab:orange", "tab:purple"]
    col = dict(zip(samples, colors))
    summary = {"events": {k: int(v.shape[0]) for k, v in samples.items()}}
    pdf = PdfPages(os.path.join(a.out, "validation.pdf"))

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, name + ".png"), dpi=80)
        pdf.savefig(fig)
        plt.close(fig)

    stats, masks_, charges = {}, {}, {}
    for k, V in samples.items():
        mx, tot, M = event_charge(V, cm, sc)
        masks_[k] = M
        charges[k] = (mx, tot)
        if k != "MC no noise":
            stats[k] = mt.noise_stats(V, cm, fs, sc, M)
    # ---- 1. amplitude distributions
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    bins = np.linspace(-50, 50, 201)
    for p in range(3):
        for k, V in samples.items():
            if k == "MC no noise":
                continue
            X = mt.flat(V, cm)[..., sc]
            MM = mt.flat(masks_[k], cm)[..., sc]
            sel = (cm.dir.reshape(-1) == p)
            x = X[:, sel][~MM[:, sel]]
            x = x[np.isfinite(x)]
            ax[p].hist(x, bins, histtype="step", density=True, color=col[k], label=f"{k}: sigma {x.std():.2f}")
        ax[p].set_yscale("log"); ax[p].set_xlabel("ADC (pedestal subtracted, outside signals)")
        ax[p].set_title(f"plane {nl.PLANES[p]}"); ax[p].legend(fontsize=7)
    save(fig, "amplitude")
    # ---- 2. sigma vs length, PSD, autocorrelation
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    L = cm.length.reshape(-1); con = cm.connected.reshape(-1)
    for k, st in stats.items():
        ax[0].scatter(L[con], st["sigma_ch"][con], s=3, color=col[k], label=k, alpha=0.6)
        ax[1].semilogy(st["freq"], st["psd"].mean(0), color=col[k], label=k)
        ax[2].plot(st["acorr"].mean(0), color=col[k], label=k)
    ax[0].set_xlabel("strip length [mm]"); ax[0].set_ylabel("sigma [ADC]"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("f [MHz]"); ax[1].set_ylabel("PSD [ADC$^2$/MHz]"); ax[1].legend(fontsize=7)
    ax[2].set_xlabel("lag [cells]"); ax[2].set_title("autocorrelation"); ax[2].axhline(0, color="0.6", lw=0.5)
    save(fig, "sigma_psd_acorr")
    # ---- 3. correlation matrices of AsAd 0
    ks = list(stats)
    fig, ax = plt.subplots(1, len(ks), figsize=(5.5 * len(ks), 5))
    ax = np.atleast_1d(ax)
    for i, k in enumerate(ks):
        im = ax[i].imshow(stats[k]["corr"][:256, :256], vmin=-0.2, vmax=0.4, cmap="RdBu_r")
        ax[i].set_title(f"{k}: AsAd 0 correlation", fontsize=9)
        plt.colorbar(im, ax=ax[i], fraction=0.046)
    save(fig, "correlation")
    summary["noise"] = {k: {**{p: st[p] for p in nl.PLANES}, "corr_same_aget": st["corr_same_aget"], "corr_same_asad": st["corr_same_asad"],
                            "corr_other_asad": st["corr_other_asad"], "coherent_fraction": st["coherent_fraction"]} for k, st in stats.items()}
    # ---- 4. example projections
    proj = mt.Projector(cm)
    fig, ax = plt.subplots(len(samples), 3, figsize=(16, 3.6 * len(samples)))
    ax = np.atleast_2d(ax)
    for i, (k, V) in enumerate(samples.items()):
        e = int(np.argmax(charges[k][1]) if k == "data" else 0)
        P = proj(mt.flat(V, cm)[e])
        for p in range(3):
            vmax = max(np.percentile(P[p], 99.9), 30)
            ax[i, p].imshow(P[p], aspect="auto", origin="lower", cmap="viridis", vmin=-20, vmax=vmax)
            ax[i, p].set_title(f"{k}, event {e}, {nl.PLANES[p]}: strip vs time cell", fontsize=9)
    save(fig, "projections")
    # ---- 5. reconstruction-level emulation
    reco = {k: mt.reco_metrics(V, cm, STD) for k, V in samples.items()}
    keys = ["shu_U_threshold", "shu_V_threshold", "shu_W_threshold", "shu_U_n_above", "shu_U_largest_island", "std_thr35_kept", "std_thr100_kept"]
    fig, ax = plt.subplots(2, 4, figsize=(18, 8))
    ax = ax.ravel()
    for i, key in enumerate(keys):
        allv = np.concatenate([reco[k][key] for k in reco])
        allv = allv[np.isfinite(allv)]
        b = np.linspace(allv.min(), allv.max() + 1e-9, 30)
        for k in reco:
            ax[i].hist(reco[k][key], b, histtype="step", color=col[k], label=f"{k}: mean {np.nanmean(reco[k][key]):.3g}")
        ax[i].set_title(key, fontsize=9); ax[i].legend(fontsize=6)
    # ---- 6. charge scale
    for k in charges:
        ax[7].hist(np.log10(np.maximum(charges[k][1], 1)), 30, histtype="step", color=col[k], label=k)
    ax[7].set_title("log10(sum of the signal samples per event)", fontsize=9); ax[7].legend(fontsize=6)
    save(fig, "reco_emulation_and_charge")
    summary["reco_emulation"] = {k: {key: float(np.nanmean(v)) for key, v in r.items()} for k, r in reco.items()}
    summary["charge"] = {k: {"max_sample_median": float(np.median(c[0])), "event_charge_median": float(np.median(c[1]))} for k, c in charges.items()}
    if "MC no noise" in charges:
        summary["charge"]["suggested_MeVToChargeScale_factor"] = float(np.median(charges["data"][1]) / max(np.median(charges["MC no noise"][1]), 1e-9))
    # ---- 7. crosstalk template
    fig, ax = plt.subplots(figsize=(8, 4.5))
    summary["crosstalk_template_peak"] = {}
    for k, V in samples.items():
        tv, n = xt_template(V, masks_[k], cm, sc, cross)
        if tv is None:
            continue
        ax.plot(np.arange(-30, 60), tv, color=col[k], label=f"{k} ({n} victims)")
        summary["crosstalk_template_peak"][k] = float(tv[25:36].mean())
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xlabel("cells from the aggressor peak"); ax.set_ylabel("victim / sum of the crossing aggressors")
    ax.set_title("crosstalk on quiet strips crossing strips with signal"); ax.legend(fontsize=7)
    save(fig, "crosstalk")
    pdf.close()
    nl.save_json(summary, os.path.join(a.out, "validation.json"))
    nl.log(f"written {a.out}/validation.pdf, *.png, validation.json")
    for k, s in summary["noise"].items():
        nl.log(f"  {k}: sigma U/V/W " + "/".join(f"{s[p]['sigma_median']:.2f}" for p in nl.PLANES) +
               f", corr same AGET {s['corr_same_aget']:.3f}")
    for k, r in summary["reco_emulation"].items():
        nl.log(f"  {k}: shu threshold U {r['shu_U_threshold']:.1f}, pixels kept (35/2/5) {r['std_thr35_kept']:.0f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
