"""noisemetrics.py - statistics used to compare data and simulated noise (noise_benchmark.py,
noise_validate.py).

Input arrays are processed waveforms v[E, n_asad, 4, 64, 512] (NaN outside the signal cells), as
TPCReco has them in PEventTPC. Reconstruction-level emulations follow the TPCReco code:
  * 2D projections: EventTPC::get2DProjection - sections merged (summed), x = 512 time cells,
    y = strips 1..GetDirNstrips(dir), cells without data = 0
  * shuAnalysis threshold: ShuDenoising applyThreshold - mean + nSigma * (sample std) of all bins
    with time bin >= thresholdStatsFirstTimeBin (11 = cell 10), bins below set to 0; then
    removeSmallIslands - 4-connected islands of bins > islandFraction * max, largest kept
  * standard hit filter: EventTPC::filterHits(threshold) - seeds above recoClusterThreshold plus the
    envelope of +-recoClusterDeltaStrips, +-recoClusterDeltaTimeCells in the same section
"""
import math

import numpy as np

import noiselib as nl

NFFT = 512
NBIN = NFFT // 2 + 1


def flat(V, cm):
    return V.reshape(V.shape[0], cm.n_chan, nl.N_CELL)


def masks(V, sc, nsig=5.0, pad_before=12, pad_after=30):
    m = np.zeros(V.shape, bool)
    h = np.zeros(V.shape[:-1], bool)
    for e in range(V.shape[0]):
        m[e], h[e], _, _ = nl.find_signal(V[e], sc, nsig=nsig, pad_before=pad_before, pad_after=pad_after)
    return m, h


def noise_stats(V, cm, fs, sc, M=None):
    """Noise statistics of processed events V (samples outside the masks M)."""
    E = V.shape[0]
    N = cm.n_chan
    if M is None:
        M, _ = masks(V, sc)
    X = flat(V, cm)[..., sc]
    MM = flat(M, cm)[..., sc]
    um = ~MM & np.isfinite(X)
    con = cm.connected.reshape(-1)
    D = cm.dir.reshape(-1)
    cnt = um.sum((0, 2))
    x0 = np.where(um, X, 0.0)
    mean = x0.sum((0, 2)) / np.maximum(cnt, 1)
    sd = np.sqrt(np.maximum((x0 ** 2).sum((0, 2)) / np.maximum(cnt, 1) - mean ** 2, 0))
    z = (X - mean[None, :, None]) / np.maximum(sd, 1e-9)[None, :, None]
    out = {"sigma_ch": sd, "mean_ch": mean}
    for p in range(3):
        sel = (D == p)
        zz = z[:, sel][um[:, sel]]
        k = {"sigma_median": float(np.median(sd[sel])), "mean_median": float(np.median(mean[sel]))}
        if zz.size > 10:
            k["skew"] = float(np.mean(zz ** 3)); k["kurt"] = float(np.mean(zz ** 4) - 3)
            for t in (3, 4):
                k[f"frac_gt{t}"] = float(np.mean(np.abs(zz) > t))
        late = um[:, sel].copy()
        late[..., :max(0, 30 - sc.start)] = False
        c2 = late.sum(-1)
        dcv = np.where(late, X[:, sel], 0).sum(-1) / np.maximum(c2, 1)
        k["dc_rms"] = float(np.sqrt(np.mean(dcv[c2 > 50] ** 2))) if (c2 > 50).any() else float("nan")
        out[nl.PLANES[p]] = k
    # spectra and autocorrelation of clean traces
    clean = ~MM.any(-1) & con[None, :]
    w = np.hanning(X.shape[-1])
    psd = np.zeros((3, NBIN)); ac = np.zeros((3, 21))
    for p in range(3):
        sel = clean & (D == p)[None, :]
        tr = X[sel]
        if tr.shape[0] == 0:
            continue
        tr = tr - tr.mean(-1, keepdims=True)
        P = np.abs(np.fft.rfft(tr * w, n=NFFT, axis=-1)) ** 2 * 2.0 / (fs * (w ** 2).sum())
        psd[p] = P.mean(0)
        ac[p] = nl.autocorr(tr, 20).mean(0)
    out["psd"] = psd; out["acorr"] = ac
    out["freq"] = np.fft.rfftfreq(NFFT, d=1.0 / fs)
    # zero-lag correlations (pairwise samples outside the masks)
    C = np.zeros((N, N)); Cn = np.zeros((N, N)); Cs = np.zeros((N, N))
    for e in range(E):
        xx = np.where(um[e], X[e], 0.0); B = um[e].astype(float)
        C += xx @ xx.T; Cn += B @ B.T; Cs += xx @ B.T
    Cn = np.maximum(Cn, 1)
    mu = Cs / Cn
    cv = C / Cn - mu * mu.T
    dg = np.sqrt(np.maximum(np.diag(cv), 1e-12))
    corr = cv / np.outer(dg, dg)
    AG = np.repeat(np.arange(cm.n_asad * 4), 64)
    off = ~np.eye(N, dtype=bool) & con[:, None] & con[None, :]
    sameA = (AG[:, None] == AG[None, :]) & off
    sameAs = (AG[:, None] // 4 == AG[None, :] // 4) & ~sameA & off
    diffAs = (AG[:, None] // 4 != AG[None, :] // 4) & off
    out["corr_same_aget"] = float(np.nanmean(corr[sameA]))
    out["corr_same_asad"] = float(np.nanmean(corr[sameAs]))
    out["corr_other_asad"] = float(np.nanmean(corr[diffAs]))
    out["corr"] = corr
    # coherent variance fraction: AGET block means of clean channels
    cv_frac = []
    for e in range(E):
        for g in range(cm.n_asad * 4):
            ch = np.arange(g * 64, g * 64 + 64)
            ok = clean[e, ch]
            if ok.sum() < 16:
                continue
            tr = X[e, ch[ok]]
            tr = tr - tr.mean(-1, keepdims=True)
            c = tr.mean(0)
            cv_frac.append((c.var() - tr.var(-1).mean() / ok.sum()) / tr.var(-1).mean())
    out["coherent_fraction"] = float(np.mean(cv_frac)) if cv_frac else float("nan")
    return out


# ------------------------------------------------------------------------------------------------
class Projector:
    """Section-merged 2D projections (strip x cell) per plane, as EventTPC::get2DProjection."""

    def __init__(self, cm):
        self.cm = cm
        D = cm.dir.reshape(-1); ST = cm.strip.reshape(-1)
        self.nstrip = [int(ST[D == p].max()) for p in range(3)]
        self.idx = [np.where(D == p)[0] for p in range(3)]
        self.row = [ST[self.idx[p]] - 1 for p in range(3)]

    def __call__(self, vflat_event):
        x = np.nan_to_num(vflat_event)
        out = []
        for p in range(3):
            P = np.zeros((self.nstrip[p], nl.N_CELL))
            np.add.at(P, self.row[p], x[self.idx[p]])
            out.append(P)
        return out


def label_islands(mask):
    """4-connected components of a 2D bool array -> (labels, sizes)."""
    from scipy.ndimage import label
    lab, n = label(mask)
    sizes = np.bincount(lab.ravel())[1:] if n else np.array([], int)
    return lab, sizes


def shu_metrics(P, nsig=2.8, first_cell=10, island_frac=0.08, truth=None):
    """shuAnalysis module-1 emulation on one projection P[strip, cell]."""
    stats = P[:, first_cell:]
    mean = stats.mean()
    sd = stats.std(ddof=1)
    thr = mean + nsig * sd
    H = np.where(P >= thr, P, 0.0)
    r = {"threshold": float(thr), "n_above": int((H > 0).sum())}
    if H.max() > 0:
        lab, sizes = label_islands(H > island_frac * H.max())
        r["n_islands"] = int(len(sizes))
        r["largest_island"] = int(sizes.max()) if len(sizes) else 0
        if truth is not None and len(sizes):
            keep = lab == (np.argmax(sizes) + 1)
            tot = truth.sum()
            r["signal_in_largest"] = float(truth[keep].sum() / tot) if tot > 0 else float("nan")
    else:
        r["n_islands"] = 0; r["largest_island"] = 0
    if truth is not None:
        tot = truth.sum()
        r["signal_charge_above_thr"] = float(truth[H > 0].sum() / tot) if tot > 0 else float("nan")
        sigbins = truth > 0.02 * truth.max() if truth.max() > 0 else np.zeros_like(truth, bool)
        r["signal_bins_kept"] = float((H[sigbins] > 0).mean()) if sigbins.any() else float("nan")
        r["fake_bins"] = int(((H > 0) & ~(truth > 0.5)).sum())
    return r


def std_hit_metrics(vflat_event, cm, thr, dstrip, dcell, truth_flat=None):
    """Standard hit filter: number of kept pixels (sections separate) and, with truth, the fake ones."""
    from scipy.ndimage import binary_dilation
    x = np.nan_to_num(vflat_event)
    D = cm.dir.reshape(-1); S = cm.section.reshape(-1); ST = cm.strip.reshape(-1)
    kept = 0; fake = 0; sig_kept = 0; sig_tot = 0
    for p in range(3):
        for s in np.unique(S[D == p]):
            idx = np.where((D == p) & (S == s))[0]
            smin, smax = ST[idx].min(), ST[idx].max()
            G = np.zeros((smax - smin + 1, nl.N_CELL)); has = np.zeros_like(G, bool)
            G[ST[idx] - smin] = x[idx]
            has[ST[idx] - smin] = np.isfinite(vflat_event[idx])
            seeds = G > thr
            env = binary_dilation(seeds, structure=np.ones((2 * dstrip + 1, 2 * dcell + 1), bool)) & has
            kept += int(env.sum())
            if truth_flat is not None:
                T = np.zeros_like(G); T[ST[idx] - smin] = truth_flat[idx]
                sigpix = T > 0.5
                fake += int((env & ~sigpix).sum()); sig_kept += int((env & sigpix).sum()); sig_tot += int(sigpix.sum())
    r = {"kept": kept}
    if truth_flat is not None:
        r["fake"] = fake
        r["signal_pixels_kept"] = sig_kept / sig_tot if sig_tot else float("nan")
    return r


def reco_metrics(V, cm, std_settings, truth=None, nsig=2.8):
    """Per event: shu metrics per plane and standard hit-filter metrics (averaged over planes)."""
    proj = Projector(cm)
    E = V.shape[0]
    Vf = flat(V, cm)
    Tf = flat(truth, cm) if truth is not None else None
    res = []
    for e in range(E):
        P = proj(Vf[e])
        T = proj(Tf[e]) if Tf is not None else [None] * 3
        r = {}
        for p in range(3):
            m = shu_metrics(P[p], nsig=nsig, truth=T[p])
            for k, v in m.items():
                r[f"shu_{nl.PLANES[p]}_{k}"] = v
        for name, (thr, ds, dc) in std_settings.items():
            m = std_hit_metrics(Vf[e], cm, thr, ds, dc, truth_flat=None if Tf is None else Tf[e])
            for k, v in m.items():
                r[f"std_{name}_{k}"] = v
        res.append(r)
    keys = res[0].keys() if res else []
    return {k: np.array([r.get(k, np.nan) for r in res], float) for k in keys}


def compare_distributions(a, b):
    """Summary of two samples: means, relative difference, KS distance."""
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if a.size == 0 or b.size == 0:
        return {"mean_model": float("nan"), "mean_ref": float("nan"), "rel_diff": float("nan"), "ks": float("nan")}
    from scipy.stats import ks_2samp
    ma, mb = float(a.mean()), float(b.mean())
    return {"mean_model": ma, "mean_ref": mb, "rel_diff": (ma - mb) / mb if mb != 0 else float("nan"),
            "ks": float(ks_2samp(a, b).statistic)}
