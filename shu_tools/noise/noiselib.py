"""noiselib.py - common code of the ELITPC noise / crosstalk tools.

Reads the ROOT file of noise_dump_graw (raw GET frames, channel map), redoes the TPCReco pedestal
processing, finds the signal regions, and provides the helpers shared by noise_extract.py,
noise_models.py and noise_validate.py.

TPCReco processing (GrawToROOT/src/PedestalCalculatorGRAW.cpp, EventSources/src/EventSourceGRAW.cpp),
per event and per AGET, raw value r[ch, cell] (ADC):
    fpn[cell]  = mean of the 4 FPN channels at the cell                      (cells 2..509)
    y[ch,cell] = r[ch,cell] - fpn[cell]
    ped[ch]    = mean of y[ch, cell] over cells minPedestalCell..maxPedestalCell  (5..25)
    v[ch,cell] = y[ch,cell] - ped[ch]       for cells minSignalCell..maxSignalCell (5..506)
v is what PEventTPC holds (noise_extract.py --verify compares with TPCReco itself).
"""
import json
import math
import os
import sys

import numpy as np

N_AGET = 4          # AGET chips per AsAd
N_RAW = 68          # channels per AGET incl. FPN
N_NORM = 64         # signal channels per AGET
N_CELL = 512        # SCA cells
FPN_RAW = (11, 22, 45, 56)
NORMAL_RAW = tuple(c for c in range(N_RAW) if c not in FPN_RAW)   # normal channel n -> raw channel
PLANES = ("U", "V", "W")


def log(msg):
    print(msg, flush=True)


# ------------------------------------------------------------------------------------------------
# input
# ------------------------------------------------------------------------------------------------
def open_dump(path):
    """Opens a noise_dump_graw file. Returns (uproot file, channel map dict, metadata dict)."""
    import uproot
    f = uproot.open(path)
    ch = f["channels"].arrays(library="np")
    meta = {"geometryFile": str(f["geometryFile"].member("fTitle")) if "geometryFile" in f else "",
            "samplingRate": float(f["samplingRate"].member("fVal")) if "samplingRate" in f else 25.0,
            "driftVelocity": float(f["driftVelocity"].member("fVal")) if "driftVelocity" in f else 0.0,
            "stripPitch": float(f["stripPitch"].member("fVal")) if "stripPitch" in f else 1.5}
    return f, ch, meta


class ChannelMap:
    """Channel map of the normal (non-FPN) channels, arrays indexed by [asad, aget, normch]."""

    def __init__(self, ch):
        self.n_asad = int(ch["asad"].max()) + 1
        shape = (self.n_asad, N_AGET, N_NORM)
        self.dir = np.full(shape, -1, int)
        self.section = np.full(shape, -1, int)
        self.strip = np.full(shape, -1, int)
        self.length = np.zeros(shape)
        self.npads = np.zeros(shape, int)
        self.x0 = np.zeros(shape); self.y0 = np.zeros(shape)
        self.x1 = np.zeros(shape); self.y1 = np.zeros(shape)
        for i in range(len(ch["asad"])):
            if ch["isFPN"][i]:
                continue
            k = (ch["asad"][i], ch["aget"][i], ch["normch"][i])
            self.dir[k] = ch["dir"][i]
            self.section[k] = ch["section"][i]
            self.strip[k] = ch["strip"][i]
            self.length[k] = ch["length"][i]
            self.npads[k] = ch["npads"][i]
            self.x0[k] = ch["x0"][i]; self.y0[k] = ch["y0"][i]
            self.x1[k] = ch["x1"][i]; self.y1[k] = ch["y1"][i]
        self.connected = self.dir >= 0
        # flat index helpers: flat = (asad*4 + aget)*64 + normch
        self.n_chan = self.n_asad * N_AGET * N_NORM

    def flat(self, arr):
        return arr.reshape(self.n_chan, *arr.shape[3:])

    def plane_strip_index(self):
        """dict (dir, section, strip) -> flat channel index."""
        d = {}
        it = np.ndindex(self.dir.shape)
        for k in it:
            if self.dir[k] >= 0:
                d[(self.dir[k], self.section[k], self.strip[k])] = (k[0] * N_AGET + k[1]) * N_NORM + k[2]
        return d


def iterate_events(f, n_asad, first=0, max_events=None, step_size=64):
    """Yields (eventIdx, lastCell[asad, aget], raw[asad, aget, 68, 512] float64) for complete events."""
    tree = f["frames"]
    pending = {}
    done = 0
    for chunk in tree.iterate(["event", "asad", "lastCell", "nsamp", "raw"], step_size=step_size, library="np"):
        for i in range(len(chunk["event"])):
            ev = int(chunk["event"][i])
            a = int(chunk["asad"][i])
            if ev not in pending:
                pending[ev] = {}
            pending[ev][a] = (chunk["lastCell"][i], chunk["nsamp"][i], chunk["raw"][i])
            if len(pending[ev]) == n_asad:
                frames = pending.pop(ev)
                if done >= first:
                    raw = np.empty((n_asad, N_AGET, N_RAW, N_CELL))
                    lc = np.empty((n_asad, N_AGET), int)
                    complete = True
                    for aa in range(n_asad):
                        lc[aa] = frames[aa][0]
                        if np.any(frames[aa][1] != N_CELL):
                            complete = False
                        raw[aa] = frames[aa][2].reshape(N_AGET, N_RAW, N_CELL)
                    if complete:
                        yield ev, lc, raw
                done += 1
                if max_events is not None and done >= first + max_events:
                    return
    if pending:
        log(f"WARNING: {len(pending)} incomplete events skipped (missing AsAd frames)")


# ------------------------------------------------------------------------------------------------
# TPCReco processing
# ------------------------------------------------------------------------------------------------
def tpcreco_process(raw, min_ped=5, max_ped=25, min_sig=5, max_sig=506):
    """raw[..., 68, 512] -> (v[..., 64, 512] with NaN outside the signal cells, fpn[..., 512],
    ped[..., 64], y[..., 64, 512] = raw - fpn (no pedestal)). Identical to TPCReco."""
    fpn = raw[..., FPN_RAW, :].mean(axis=-2)                       # [..., 512]
    sig = raw[..., NORMAL_RAW, :]                                  # [..., 64, 512]
    y = sig - fpn[..., None, :]
    lo, hi = max(min_ped, 2), min(max_ped, 509)
    ped = y[..., lo:hi + 1].mean(axis=-1)                          # [..., 64]
    v = np.full(y.shape, np.nan)
    s0, s1 = max(min_sig, 2), min(max_sig, 509)
    v[..., s0:s1 + 1] = y[..., s0:s1 + 1] - ped[..., None]
    return v, fpn, ped, y


def signal_cells(min_sig=5, max_sig=506):
    return slice(max(min_sig, 2), min(max_sig, 509) + 1)


# ------------------------------------------------------------------------------------------------
# signal finding
# ------------------------------------------------------------------------------------------------
def robust_sigma(x, axis=-1):
    """1.4826 * median absolute deviation (NaN for channels without data, e.g. unconnected in MC)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(x, axis=axis, keepdims=True)
        return 1.4826 * np.nanmedian(np.abs(x - med), axis=axis)


def moving_average(x, n):
    """Centered moving average along the last axis (same length, zero padded)."""
    if n <= 1:
        return x
    k = np.ones(n) / n
    pad = n // 2
    xp = np.concatenate([np.zeros(x.shape[:-1] + (pad,)), x, np.zeros(x.shape[:-1] + (n - 1 - pad,))], axis=-1)
    c = np.cumsum(xp, axis=-1)
    c = np.concatenate([np.zeros(x.shape[:-1] + (1,)), c], axis=-1)
    return (c[..., n:] - c[..., :-n]) / n


def find_signal(v, cells, nsig=5.0, min_len=3, pad_before=12, pad_after=30, smooth=3):
    """Signal mask of processed waveforms v[..., 512] (NaN = no data), cells = slice of valid cells.
    A pulse = at least min_len consecutive cells where the moving average (smooth cells) exceeds
    nsig times the robust sigma of the moving average itself (the noise is correlated over a few
    cells, so the sigma of the average is measured, not scaled). Both polarities. The mask is widened
    by pad_before / pad_after cells (the AGET response is about 1 us long at 232 ns peaking time).
    Returns (mask[..., 512], has_signal[...], robust sigma of v[...], robust sigma of the average[...])."""
    x = np.nan_to_num(v)
    xs = moving_average(x, smooth)
    rs = robust_sigma(v[..., cells])
    rss = robust_sigma(xs[..., cells])
    floor = 0.5 * np.nanmedian(rss)
    rss = np.where(np.isfinite(rss), np.maximum(rss, floor), np.inf)
    above = np.zeros(x.shape, bool)
    above[..., cells] = np.abs(xs[..., cells]) > nsig * rss[..., None]
    run = above.copy()
    for s in range(1, min_len):
        run[..., :-s] &= above[..., s:]
        run[..., -s:] = False
    seed = run.copy()
    for s in range(1, min_len):
        seed[..., s:] |= run[..., :-s]
    mask = seed.copy()
    for s in range(1, pad_after + 1):
        mask[..., s:] |= seed[..., :-s]
    for s in range(1, pad_before + 1):
        mask[..., :-s] |= seed[..., s:]
    valid = np.zeros(x.shape[-1], bool)
    valid[cells] = True
    mask &= valid
    return mask, seed.any(axis=-1), rs, rss


# ------------------------------------------------------------------------------------------------
# spectra and correlations
# ------------------------------------------------------------------------------------------------
def welch_psd(x, fs_mhz, nseg=None):
    """One-sided PSD [ADC^2/MHz] of x[..., n] (no NaN), Hann window, segments of nseg (default n)."""
    n = x.shape[-1]
    nseg = nseg or n
    w = np.hanning(nseg)
    scale = 1.0 / (fs_mhz * (w ** 2).sum())
    nst = max(1, (n - nseg) // (nseg // 2) + 1)
    acc = 0.0
    for s in range(nst):
        seg = x[..., s * (nseg // 2): s * (nseg // 2) + nseg]
        seg = seg - seg.mean(axis=-1, keepdims=True)
        X = np.fft.rfft(seg * w, axis=-1)
        acc = acc + (np.abs(X) ** 2)
    p = acc / nst * scale
    p[..., 1:-1] *= 2.0
    f = np.fft.rfftfreq(nseg, d=1.0 / fs_mhz)
    return f, p


def autocorr(x, maxlag):
    """Normalized autocorrelation of x[..., n] (no NaN) for lags 0..maxlag."""
    x = x - x.mean(axis=-1, keepdims=True)
    n = x.shape[-1]
    var = (x * x).mean(axis=-1)
    out = np.empty(x.shape[:-1] + (maxlag + 1,))
    for k in range(maxlag + 1):
        out[..., k] = (x[..., :n - k] * x[..., k:]).mean(axis=-1) / np.where(var > 0, var, 1)
    return out


def moments(x):
    """mean, std, skewness, excess kurtosis of a 1D array (NaN removed)."""
    x = x[np.isfinite(x)]
    if x.size < 4:
        return dict(n=int(x.size), mean=float("nan"), std=float("nan"), skew=float("nan"), kurt=float("nan"))
    m = x.mean()
    d = x - m
    s = math.sqrt((d * d).mean())
    return dict(n=int(x.size), mean=float(m), std=float(s),
                skew=float((d ** 3).mean() / s ** 3) if s > 0 else 0.0,
                kurt=float((d ** 4).mean() / s ** 4 - 3.0) if s > 0 else 0.0)


def tail_fractions(x, sigma):
    """Fractions of |x| > 3, 4, 5 sigma and the Gaussian expectations."""
    x = x[np.isfinite(x)]
    out = {}
    for k in (3, 4, 5):
        out[f"frac_gt{k}sigma"] = float(np.mean(np.abs(x) > k * sigma)) if x.size else float("nan")
        out[f"gauss_gt{k}sigma"] = float(math.erfc(k / math.sqrt(2)))
    return out


# ------------------------------------------------------------------------------------------------
# AGET response (TPCReco StripResponseCalculator, Giovinazzo et al. NIM A 840 (2016) 15)
# ------------------------------------------------------------------------------------------------
def aget_response(t_ns, peaking_ns):
    x = np.clip(t_ns / peaking_ns, 0, None)
    return np.where(x > 0, np.exp(-3 * x) * x ** 3 * np.sin(x), 0.0) * (x < math.pi)


def save_json(obj, path):
    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    with open(path, "w") as fp:
        json.dump(obj, fp, indent=1, default=conv)
