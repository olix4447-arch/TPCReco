#!/usr/bin/env python3
"""noise_extract.py - noise, FPN and crosstalk profile of ELITPC (GET) data.

Input : one or more ROOT files of noise_dump_graw (raw frames of any set of GRAW files).
Output: PREFIX.root  noise profile read by the TPCNoiseSimulator MC module and by noise_models.py
        PREFIX.json  the same numbers in readable form (summary, model parameters, crosstalk)

Measured quantities (TPCReco processed domain unless stated otherwise; "y" = raw - FPN average,
i.e. before the event pedestal of cells minPedestalCell..maxPedestalCell is subtracted):
  * per channel: mean, sigma, skewness, kurtosis of the samples outside the signal regions,
    sigma versus strip length, per-event baseline (DC) offsets left by the event pedestal,
    raw pedestal level (saturation headroom)
  * spectra 0-12.5 MHz: PSD of every channel (y), of the AGET-coherent component, of the FPN
    channels and of their average; cross-spectral matrix of the four AGET-coherent components of
    every AsAd (the coherent noise is common to the 64 channels of an AGET and partly correlated
    between the AGETs of one AsAd)
  * covariance: zero-lag correlation matrix of all channels
  * SCA fixed pattern: inter-event correlation of each channel aligned by time bucket and by
    physical SCA cell (lastCell)
  * crosstalk: response of quiet strips far from the tracks to the signals of
      cross - strips of the other planes that cross them (inter-plane capacitive coupling),
      chip  - the other channels of the same AGET that do not cross them,
      rest  - all remaining channels,
    model  xt(t) = alpha * A(t) + beta * dA/dt  (A = sum of the aggressor signals),
    jackknife errors over events, scan of the delay -3..3 cells
  * overlay library: AGET blocks (64 channels x cells minSignalCell..maxSignalCell) without signal,
    with the predicted crosstalk of the event subtracted; blocks with a few signal channels are
    accepted when --inpaint-max-channels > 0 (the signal cells are refilled with Gaussian noise
    conditioned on the neighbouring cells)

Usage:
  noise_extract.py --dump dump.root [--dump dump2.root ...] --out PREFIX [options]
  noise_extract.py --dump dump.root --verify      (Python processing == TPCReco; dump made with --check N)
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import noiselib as nl  # noqa: E402

NFFT = 512                       # FFT length of the traces (zero padded)
NBIN = NFFT // 2 + 1             # 257 frequency bins, 0 .. fs/2
XT_NAMES = ["alpha_cross", "alpha_chip", "alpha_rest", "beta_cross", "beta_chip"]
XT_SPLIT_NAMES = ["alpha_cross_sameAGET", "alpha_cross_otherAGET", "alpha_chip_noncross",
                  "alpha_rest_otherPlane", "alpha_rest_samePlane"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dump", action="append", required=True, help="noise_dump_graw output (repeatable)")
    p.add_argument("--out", default=None, help="output prefix (PREFIX.root, PREFIX.json)")
    p.add_argument("--first", type=int, default=0, help="first event of every dump file")
    p.add_argument("--max-events", type=int, default=None, help="events per dump file")
    p.add_argument("--min-ped", type=int, default=5)
    p.add_argument("--max-ped", type=int, default=25)
    p.add_argument("--min-sig", type=int, default=5)
    p.add_argument("--max-sig", type=int, default=506)
    p.add_argument("--nsig", type=float, default=5.0, help="pulse threshold [robust sigma of the 3-cell average]")
    p.add_argument("--pad-before", type=int, default=12, help="cells masked before a pulse")
    p.add_argument("--pad-after", type=int, default=30, help="cells masked after a pulse")
    p.add_argument("--far", type=int, default=8, help="crosstalk victims: minimal distance [strips] to a signal strip")
    p.add_argument("--xtalk-min-amp", type=float, default=300.0, help="events used for crosstalk: a channel above [ADC]")
    p.add_argument("--library-max", type=int, default=2000, help="maximal number of overlay blocks")
    p.add_argument("--inpaint-max-channels", type=int, default=6,
                   help="overlay blocks may have up to N channels with signal (refilled); 0 = only blocks without signal")
    p.add_argument("--noise-events", choices=["all", "quiet"], default="all",
                   help="events used for the noise statistics: all, or only events without any pulse")
    p.add_argument("--select", choices=["all", "even", "odd"], default="all",
                   help="use all events, or only those at even / odd positions (train / test split)")
    p.add_argument("--seed", type=int, default=12345, help="random seed of the inpainting")
    p.add_argument("--verify", action="store_true", help="compare the Python processing with the tpcreco tree")
    return p.parse_args()


# ------------------------------------------------------------------------------------------------
def verify(path):
    f, ch, meta = nl.open_dump(path)
    if "tpcreco" not in f:
        nl.log("no tpcreco tree: make the dump with --check N")
        return 1
    cm = nl.ChannelMap(ch)
    idx = cm.plane_strip_index()
    reco = f["tpcreco"].arrays(library="np")
    want = {int(e): k for k, e in enumerate(reco["event"])}
    maxdiff, n, nmiss = 0.0, 0, 0
    for ev, lc, raw in nl.iterate_events(f, cm.n_asad):
        if ev not in want:
            continue
        k = want[ev]
        v = nl.tpcreco_process(raw)[0].reshape(cm.n_chan, nl.N_CELL)
        fi = np.array([idx[(a, b, c)] for a, b, c in zip(reco["dir"][k], reco["section"][k], reco["strip"][k])])
        py = v[fi, reco["cell"][k]]
        maxdiff = max(maxdiff, float(np.max(np.abs(py - reco["val"][k]))))
        n += len(py)
        nmiss += int(np.isfinite(v[cm.connected.reshape(-1)]).sum()) - len(py)
    nl.log(f"verify: {n} values of {len(want)} events, max |Python - TPCReco| = {maxdiff:.3g} ADC, "
           f"samples missing on either side = {nmiss}")
    return 0 if (maxdiff < 1e-6 and nmiss == 0 and n > 0) else 2


# ------------------------------------------------------------------------------------------------
def crossing_matrix(cm):
    """[n_chan, n_chan] bool: connected strips of different planes whose segments intersect."""
    N = cm.n_chan
    D = cm.dir.reshape(N)
    con = cm.connected.reshape(N)
    p0 = np.stack([cm.x0.reshape(N), cm.y0.reshape(N)], 1)
    r = np.stack([cm.x1.reshape(N), cm.y1.reshape(N)], 1) - p0

    def c2(a, b):
        return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
    qp = p0[None, :, :] - p0[:, None, :]
    rxs = c2(r[:, None, :], r[None, :, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = c2(qp, r[None, :, :]) / rxs
        u = c2(qp, r[:, None, :]) / rxs
    return ((np.abs(rxs) > 1e-9) & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
            & con[:, None] & con[None, :] & (D[:, None] != D[None, :]))


def hann_fft(x):
    """rfft (NFFT) of the mean-removed, Hann-windowed traces x[..., n]; returns (X, window power)."""
    n = x.shape[-1]
    w = np.hanning(n)
    xm = x - x.mean(axis=-1, keepdims=True)
    return np.fft.rfft(xm * w, n=NFFT, axis=-1), (w ** 2).sum()


def psd_scale(wpow, fs):
    """|X|^2 -> one-sided PSD [ADC^2/MHz]."""
    s = np.full(NBIN, 2.0 / (fs * wpow))
    s[0] = s[-1] = 1.0 / (fs * wpow)
    return s


def acov_from_psd(psd, fs):
    """Autocovariance [ADC^2] at lags 0..NFFT/2 of a one-sided PSD [ADC^2/MHz]."""
    df = fs / NFFT
    w = np.ones(NBIN); w[0] = w[-1] = 0.5
    lags = np.arange(NFFT // 2 + 1)
    return (np.cos(2 * np.pi * np.outer(lags, np.arange(NBIN)) / NFFT) * (psd * w)[None, :]).sum(1) * df


def selected_events(args, f, n_asad):
    """Complete events of one dump file, filtered by --first / --max-events / --select."""
    for pos, item in enumerate(nl.iterate_events(f, n_asad, first=args.first, max_events=args.max_events)):
        if args.select == "even" and pos % 2:
            continue
        if args.select == "odd" and not pos % 2:
            continue
        yield item


class EventView:
    """One processed event: v, y, masks and the flat views [channel, cell] used by the accumulators."""

    def __init__(self, raw, cm, args):
        self.v, self.fpn, self.ped, self.y = nl.tpcreco_process(raw, args.min_ped, args.max_ped, args.min_sig, args.max_sig)
        self.sc = nl.signal_cells(args.min_sig, args.max_sig)
        self.mask, self.has, self.rs, self.rss = nl.find_signal(self.v, self.sc, nsig=args.nsig,
                                                                pad_before=args.pad_before, pad_after=args.pad_after)
        N = cm.n_chan
        self.vf = self.v.reshape(N, nl.N_CELL)[:, self.sc]
        self.yf = self.y.reshape(N, nl.N_CELL)[:, self.sc]
        self.mf = self.mask.reshape(N, nl.N_CELL)[:, self.sc]
        self.hf = self.has.reshape(N)
        self.raw = raw

    def subtract_crosstalk(self, xt, coef):
        """Removes the predicted crosstalk from the channels without signal (v and y domain)."""
        if coef is None:
            return
        sig, S = xt.aggressors(self)
        if sig.size == 0:
            return
        targets = np.where(~self.hf)[0]
        pred = xt.predict(coef, targets, sig, S)
        self.vf = self.vf.copy(); self.yf = self.yf.copy()
        self.vf[targets] -= pred
        self.yf[targets] -= pred


def corrected_event(raw, cm, args, xt, coef):
    """Processed event v[asad, aget, 64, 512] with the predicted crosstalk removed from the channels
    without signal (NaN outside the signal cells)."""
    ev = EventView(raw, cm, args)
    ev.subtract_crosstalk(xt, coef)
    v = np.full((cm.n_chan, nl.N_CELL), np.nan)
    v[:, ev.sc] = ev.vf
    return v.reshape(ev.v.shape)


class Crosstalk:
    """Regressors of the crosstalk model (aggressor sums seen by target channels)."""

    def __init__(self, cm, args):
        self.cm, self.args = cm, args
        N = cm.n_chan
        self.cross = crossing_matrix(cm)
        self.D = cm.dir.reshape(N); self.SEC = cm.section.reshape(N); self.ST = cm.strip.reshape(N)
        self.CON = cm.connected.reshape(N)
        self.AG = np.repeat(np.arange(cm.n_asad * 4), 64)

    def aggressors(self, ev):
        sig = np.where(ev.hf & self.CON)[0]
        return sig, np.where(ev.mf[sig], ev.vf[sig], 0.0)

    def far_mask(self, sig):
        far = np.ones(self.cm.n_chan, bool)
        for p in range(3):
            for s in np.unique(self.SEC[self.D == p]):
                inplane = (self.D == p) & (self.SEC == s)
                ss = self.ST[sig][(self.D[sig] == p) & (self.SEC[sig] == s)]
                if ss.size == 0:
                    continue
                dist = np.abs(self.ST[inplane][:, None] - ss[None, :]).min(1)
                far[np.where(inplane)[0][dist < self.args.far]] = False
        return far

    def regressors(self, targets, sig, S):
        """A_cross, A_chip, A_rest [n_targets, ncell] for the given target channels."""
        cr = self.cross[np.ix_(targets, sig)]
        same = self.AG[targets][:, None] == self.AG[sig][None, :]
        notself = targets[:, None] != sig[None, :]
        return ((cr.astype(float) @ S), ((same & ~cr & notself).astype(float) @ S),
                ((~same & ~cr & notself).astype(float) @ S), cr, same)

    def predict(self, coef, targets, sig, S):
        Ac, Ah, Ar, _, _ = self.regressors(targets, sig, S)
        return (coef["alpha_cross"] * Ac + coef["alpha_chip"] * Ah + coef["alpha_rest"] * Ar
                + coef["beta_cross"] * np.gradient(Ac, axis=1) + coef["beta_chip"] * np.gradient(Ah, axis=1))


class Accum:
    """Pass 1: streaming accumulators of the noise statistics and of the crosstalk fit."""

    def __init__(self, cm, args, fs, xt, xt_coef=None, fit_crosstalk=True):
        self.cm, self.args, self.fs, self.xt = cm, args, fs, xt
        self.xt_coef, self.fit_crosstalk = xt_coef, fit_crosstalk
        A = cm.n_asad
        N = cm.n_chan
        self.nev = 0; self.nev_noise = 0
        self.mom = np.zeros((5, N))
        self.zbins = np.linspace(-8, 8, 321)
        self.zhist = np.zeros((4, len(self.zbins) - 1))
        self.dc = np.zeros((3, N))
        self.psd_y = np.zeros((N, NBIN)); self.psd_v = np.zeros((N, NBIN)); self.n_psd = np.zeros(N)
        self.csd = np.zeros((A, 4, 4, NBIN), complex); self.n_csd = np.zeros((A, 4, 4))
        self.cinc = np.zeros((A, 4, NBIN))
        self.var_c = np.zeros((A, 4)); self.var_c_inc = np.zeros((A, 4)); self.n_c = np.zeros((A, 4))
        self.psd_fpn = np.zeros((A, 4, 4, NBIN)); self.psd_fpnavg = np.zeros((A, 4, NBIN)); self.n_fpn = 0
        self.var_fpn = np.zeros((A, 4, 4)); self.var_fpnavg = np.zeros((A, 4))
        self.cov = np.zeros((N, N)); self.cov_n = np.zeros((N, N)); self.cov_s = np.zeros((N, N))
        self.pedraw = np.zeros(N); self.n_pedraw = 0
        self.fp_prev = None
        self.fp = np.zeros((2, 2))
        self.delays = list(range(-3, 4))
        self.xt_events = []; self.xt_split = []; self.xt_fpn = []
        self.n_blocks = 0; self.n_quiet_blocks = 0; self.n_quiet_events = 0
        self.wpow = None
        self.library = None

    def add_event(self, ev_id, lc, raw):
        a = self.args
        cm = self.cm
        N = cm.n_chan
        ev = EventView(raw, cm, a)
        self.nev += 1
        con = self.xt.CON
        quiet_event = not ev.hf[con].any()
        self.n_quiet_events += quiet_event
        hb = ev.has.any(-1)
        self.n_blocks += hb.size; self.n_quiet_blocks += int((~hb).sum())
        if self.fit_crosstalk:
            self.add_crosstalk(ev)
        if a.noise_events == "quiet" and not quiet_event:
            return
        ev.subtract_crosstalk(self.xt, self.xt_coef)
        if self.library is not None:
            self.library.add(ev_id, ev)
        self.nev_noise += 1
        vf, yf, mf = ev.vf, ev.yf, ev.mf
        um = ~mf
        # ---- moments, normalized amplitude histograms (running channel mean / sigma)
        x = np.where(um, vf, 0.0)
        if self.nev_noise == 1:
            n0 = np.maximum(um.sum(1), 1)
            mu = x.sum(1) / n0
            sr = np.sqrt(np.maximum((x ** 2).sum(1) / n0 - mu ** 2, 1e-6))
        else:
            n1 = np.maximum(self.mom[0], 1)
            mu = self.mom[1] / n1
            sr = np.sqrt(np.maximum(self.mom[2] / n1 - mu ** 2, 1e-6))
        self.mom[0] += um.sum(1)
        for k in range(1, 5):
            self.mom[k] += (x ** k).sum(1)
        z = (vf - mu[:, None]) / sr[:, None]
        D = self.xt.D
        for p in range(3):
            self.zhist[p] += np.histogram(z[(D == p)[:, None] & um], self.zbins)[0]
        self.zhist[3] += np.histogram(z[(~con)[:, None] & um], self.zbins)[0]
        # ---- per-event DC offsets after the event pedestal
        late = np.zeros(vf.shape[1], bool)
        late[max(0, 30 - ev.sc.start):] = True
        um_late = um & late[None, :]
        cnt = um_late.sum(1)
        ok = cnt > 50
        dcv = np.where(ok, np.where(um_late, vf, 0).sum(1) / np.maximum(cnt, 1), 0)
        self.dc[0] += ok; self.dc[1] += dcv; self.dc[2] += dcv ** 2
        # ---- raw pedestal level (saturation headroom)
        sig_raw = raw[..., list(nl.NORMAL_RAW), :].reshape(N, nl.N_CELL)
        self.pedraw += sig_raw[:, a.min_ped:a.max_ped + 1].mean(1); self.n_pedraw += 1
        # ---- spectra of the clean traces
        clean = ~mf.any(1)
        Xy, wpow = hann_fft(yf)
        Xv, _ = hann_fft(vf)
        self.wpow = wpow
        Py = np.abs(Xy) ** 2
        self.psd_y[clean] += Py[clean]; self.psd_v[clean] += (np.abs(Xv) ** 2)[clean]; self.n_psd += clean
        # ---- AGET-coherent components and their cross spectra within the AsAd
        A = cm.n_asad
        cl4 = (clean & con).reshape(A, 4, 64)
        y4 = (yf - yf.mean(1, keepdims=True)).reshape(A, 4, 64, -1)
        Py4 = Py.reshape(A, 4, 64, NBIN)
        for aa in range(A):
            Xc = np.zeros((4, NBIN), complex); okg = np.zeros(4, bool)
            for g in range(4):
                n = cl4[aa, g].sum()
                if n < 16:
                    continue
                c = y4[aa, g][cl4[aa, g]].mean(0)
                Xc[g] = hann_fft(c[None, :])[0][0]
                okg[g] = True
                self.cinc[aa, g] += Py4[aa, g][cl4[aa, g]].mean(0) / n
                self.var_c[aa, g] += c.var(); self.var_c_inc[aa, g] += y4[aa, g][cl4[aa, g]].var(1).mean() / n
                self.n_c[aa, g] += 1
            for g1 in range(4):
                for g2 in range(4):
                    if okg[g1] and okg[g2]:
                        self.csd[aa, g1, g2] += Xc[g1] * np.conj(Xc[g2]); self.n_csd[aa, g1, g2] += 1
        # ---- FPN channels
        fr = raw[..., list(nl.FPN_RAW), :][..., ev.sc]
        self.psd_fpn += np.abs(hann_fft(fr)[0]) ** 2
        fa = fr.mean(2)
        self.psd_fpnavg += np.abs(hann_fft(fa)[0]) ** 2
        self.var_fpn += fr.var(-1); self.var_fpnavg += fa.var(-1); self.n_fpn += 1
        # ---- zero-lag covariance (pairwise samples outside the signals)
        B = um.astype(float)
        self.cov += x @ x.T; self.cov_n += B @ B.T; self.cov_s += x @ B.T
        # ---- SCA fixed pattern: correlation with the previous event (time bucket / physical cell)
        lcf = np.repeat(lc.reshape(-1), 64)
        cur = (np.where(um, vf, np.nan), lcf)
        if self.fp_prev is not None:
            for kind in range(2):
                x2 = self.fp_prev[0]
                valid = np.ones(N, bool)
                if kind == 1:
                    sh = (lcf - self.fp_prev[1]) % nl.N_CELL
                    full = np.full((N, nl.N_CELL), np.nan); full[:, ev.sc] = self.fp_prev[0]
                    idx = (np.arange(nl.N_CELL)[None, :] + sh[:, None]) % nl.N_CELL
                    x2 = np.take_along_axis(full, idx, axis=1)[:, ev.sc]
                    valid = sh != 0
                m = np.isfinite(cur[0]) & np.isfinite(x2)
                cnt = m.sum(1)
                okc = (cnt > 100) & valid & con
                a1 = np.where(m, cur[0], 0); a2 = np.where(m, x2, 0)
                mu1 = a1.sum(1) / np.maximum(cnt, 1); mu2 = a2.sum(1) / np.maximum(cnt, 1)
                d1 = np.where(m, cur[0] - mu1[:, None], 0); d2 = np.where(m, x2 - mu2[:, None], 0)
                cc = (d1 * d2).sum(1) / np.sqrt((d1 ** 2).sum(1) * (d2 ** 2).sum(1) + 1e-30)
                self.fp[kind, 0] += cc[okc].sum(); self.fp[kind, 1] += okc.sum()
        self.fp_prev = cur

    def add_crosstalk(self, ev):
        a = self.args
        sig, S = self.xt.aggressors(ev)
        if sig.size == 0 or S.max() < a.xtalk_min_amp:
            return
        far = self.xt.far_mask(sig)
        vict = np.where(self.xt.CON & ~ev.hf & far)[0]
        if vict.size == 0:
            return
        A_cross, A_chip, A_rest, cr, same = self.xt.regressors(vict, sig, S)
        Y = ev.vf[vict]
        Y = Y - Y.mean(1, keepdims=True)
        yy = Y.reshape(-1)
        out = {}
        for dl in self.delays:
            regs = [np.roll(A_cross, dl, 1), np.roll(A_chip, dl, 1), np.roll(A_rest, dl, 1)]
            if dl > 0:
                for r in regs:
                    r[:, :dl] = 0
            elif dl < 0:
                for r in regs:
                    r[:, dl:] = 0
            regs += [np.gradient(regs[0], axis=1), np.gradient(regs[1], axis=1)]
            X = np.stack([r - r.mean(1, keepdims=True) for r in regs], -1).reshape(-1, len(regs))
            out[dl] = (X.T @ X, X.T @ yy, float(yy @ yy), yy.size)
        self.xt_events.append(out)
        samep = self.xt.D[vict][:, None] == self.xt.D[sig][None, :]
        regs = [(cr & same).astype(float) @ S, (cr & ~same).astype(float) @ S, (same & ~cr).astype(float) @ S,
                (~same & ~cr & ~samep).astype(float) @ S, (~same & ~cr & samep).astype(float) @ S]
        X = np.stack([r - r.mean(1, keepdims=True) for r in regs], -1).reshape(-1, len(regs))
        self.xt_split.append((X.T @ X, X.T @ yy))
        if ev.raw is None:
            return
        A = self.cm.n_asad
        Sag = np.zeros((A * 4, S.shape[1]))
        np.add.at(Sag, self.xt.AG[sig], S)
        fr = ev.raw[..., list(nl.FPN_RAW), :][..., ev.sc].reshape(A * 4, 4, -1)
        fr = fr - fr.mean(-1, keepdims=True)
        s0 = Sag - Sag.mean(1, keepdims=True)
        okg = Sag.max(1) > a.xtalk_min_amp
        if okg.any():
            self.xt_fpn.append((float((fr[okg] * s0[okg][:, None, :]).sum()), float(4 * (s0[okg] ** 2).sum())))

    # --------------------------------------------------------------------------------------------
    def finish(self):
        cm, fs = self.cm, self.fs
        res = {}
        n = np.maximum(self.mom[0], 1)
        mean = self.mom[1] / n
        var = self.mom[2] / n - mean ** 2
        sd = np.sqrt(np.maximum(var, 0))
        m3 = self.mom[3] / n - 3 * mean * self.mom[2] / n + 2 * mean ** 3
        m4 = self.mom[4] / n - 4 * mean * self.mom[3] / n + 6 * mean ** 2 * self.mom[2] / n - 3 * mean ** 4
        res["mean"], res["sigma"] = mean, sd
        res["skew"] = np.where(sd > 0, m3 / np.maximum(sd, 1e-9) ** 3, 0)
        res["kurt"] = np.where(sd > 0, m4 / np.maximum(sd, 1e-9) ** 4 - 3, 0)
        res["dc_rms"] = np.sqrt(self.dc[2] / np.maximum(self.dc[0], 1))
        res["pedraw"] = self.pedraw / max(self.n_pedraw, 1)
        sc_ = psd_scale(self.wpow, fs)
        npsd = np.maximum(self.n_psd, 1)[:, None]
        res["psd_y"] = self.psd_y / npsd * sc_
        res["psd_v"] = self.psd_v / npsd * sc_
        res["n_psd"] = self.n_psd
        csd = self.csd / np.maximum(self.n_csd, 1)[..., None] * sc_
        nc = np.maximum(self.n_c, 1)
        for g in range(4):
            csd[:, g, g] = np.maximum(np.real(csd[:, g, g]) - self.cinc[:, g] / nc[:, g, None] * sc_, 0)
        for aa in range(cm.n_asad):          # positive semi-definite per frequency
            for k in range(NBIN):
                M = 0.5 * (csd[aa, :, :, k] + csd[aa, :, :, k].conj().T)
                w, U = np.linalg.eigh(M)
                csd[aa, :, :, k] = (U * np.maximum(w, 0)) @ U.conj().T
        res["csd"] = csd
        res["n_csd"] = self.n_csd
        res["psd_coh"] = np.real(np.stack([csd[:, g, g] for g in range(4)], 1))
        res["var_coh"] = np.maximum(self.var_c - self.var_c_inc, 0) / nc
        res["n_c"] = self.n_c
        nf = max(self.n_fpn, 1)
        res["psd_fpn"] = self.psd_fpn / nf * sc_
        res["psd_fpnavg"] = self.psd_fpnavg / nf * sc_
        res["sigma_fpn"] = np.sqrt(self.var_fpn / nf)
        res["sigma_fpnavg"] = np.sqrt(self.var_fpnavg / nf)
        cn = np.maximum(self.cov_n, 1)
        mu_i = self.cov_s / cn
        cv = self.cov / cn - mu_i * mu_i.T
        dg = np.sqrt(np.maximum(np.diag(cv), 1e-12))
        res["corr"] = cv / np.outer(dg, dg)
        res["fixed_pattern"] = {"corr_time_bucket": float(self.fp[0, 0] / max(self.fp[0, 1], 1)),
                                "corr_physical_cell": float(self.fp[1, 0] / max(self.fp[1, 1], 1)),
                                "n_channel_pairs": int(self.fp[0, 1])}
        res["crosstalk"] = self.solve_crosstalk()
        coh_ch = np.repeat(res["psd_coh"].reshape(-1, NBIN), 64, axis=0)
        res["psd_int"] = np.maximum(res["psd_y"] - coh_ch, 0.05 * res["psd_y"])
        return res

    def solve_crosstalk(self):
        evs = self.xt_events
        if not evs:
            return {"n_events": 0}
        k = len(XT_NAMES)

        def solve(XtX, Xty):
            return np.linalg.solve(XtX + 1e-9 * np.trace(XtX) / k * np.eye(k), Xty)
        out = {"n_events": len(evs), "names": XT_NAMES, "delays": {}}
        best = None
        for dl in self.delays:
            XtX = sum(e[dl][0] for e in evs); Xty = sum(e[dl][1] for e in evs); yty = sum(e[dl][2] for e in evs)
            b = solve(XtX, Xty)
            r2 = float(b @ Xty / yty)
            out["delays"][dl] = {"coef": dict(zip(XT_NAMES, b.tolist())), "r2": r2}
            if best is None or r2 > best[1]:
                best = (dl, r2)
        dl = best[0] if (best[0] != 0 and best[1] > 1.02 * out["delays"][0]["r2"]) else 0
        XtX = sum(e[dl][0] for e in evs); Xty = sum(e[dl][1] for e in evs)
        b = solve(XtX, Xty)
        err = np.full(k, np.nan)
        if len(evs) >= 3:
            jk = np.array([solve(XtX - e[dl][0], Xty - e[dl][1]) for e in evs])
            err = np.sqrt((len(jk) - 1) / len(jk) * ((jk - jk.mean(0)) ** 2).sum(0))
        out["delay"] = dl
        out["coef"] = dict(zip(XT_NAMES, b.tolist()))
        out["err"] = dict(zip(XT_NAMES, err.tolist()))
        if self.xt_split:
            XtX = sum(e[0] for e in self.xt_split); Xty = sum(e[1] for e in self.xt_split)
            out["split"] = dict(zip(XT_SPLIT_NAMES, np.linalg.solve(XtX + 1e-9 * np.trace(XtX) / 5 * np.eye(5), Xty).tolist()))
        if self.xt_fpn:
            out["fpn_vs_aget_sum"] = sum(x[0] for x in self.xt_fpn) / max(sum(x[1] for x in self.xt_fpn), 1e-30)
        return out


# ------------------------------------------------------------------------------------------------
def inpaint_block(blk, msk, acov, rng, K=24):
    """Refills the masked cells of blk[64, n] with Gaussian samples conditioned on up to K unmasked
    cells on each side (stationary model with the channel autocovariance acov[ch, lag])."""
    out = blk.astype(float).copy()
    n = blk.shape[1]
    for c in range(blk.shape[0]):
        m = msk[c]
        if not m.any():
            continue
        d = np.diff(np.concatenate([[0], m.astype(int), [0]]))
        for s0, s1 in zip(np.where(d == 1)[0], np.where(d == -1)[0]):
            cond = [i for i in range(max(0, s0 - K), s0) if not m[i]] + [i for i in range(s1, min(n, s1 + K)) if not m[i]]
            gap = list(range(s0, s1))
            idx = np.array(gap + cond)
            lag = np.minimum(np.abs(idx[:, None] - idx[None, :]), acov.shape[1] - 1)
            C = acov[c][lag] + 1e-6 * acov[c][0] * np.eye(len(idx))
            ng = len(gap)
            Cgg, Cgc, Ccc = C[:ng, :ng], C[:ng, ng:], C[ng:, ng:]
            if cond:
                xc = out[c, cond]
                Kc = np.linalg.solve(Ccc, Cgc.T).T
                mu = Kc @ (xc - xc.mean()) + xc.mean()
                Cc = Cgg - Kc @ Cgc.T
            else:
                mu = np.zeros(ng); Cc = Cgg
            w, U = np.linalg.eigh(0.5 * (Cc + Cc.T))
            out[c, gap] = mu + U @ (np.sqrt(np.maximum(w, 0)) * rng.standard_normal(ng))
    return out


class LibraryBuilder:
    """Overlay blocks (processed domain, crosstalk subtracted) collected in pass 2."""

    def __init__(self, args, cm, acov, rng):
        self.args, self.cm, self.acov, self.rng = args, cm, acov, rng
        self.lib = []
        self.stat = {"aget_blocks": 0, "blocks_without_pulse": 0, "rejected_signal": 0, "rejected_pedestal_window": 0}

    def add(self, ev_id, ev):
        a = self.args
        for aa in range(self.cm.n_asad):
            for g in range(4):
                self.stat["aget_blocks"] += 1
                ch0 = (aa * 4 + g) * 64
                m = ev.mf[ch0:ch0 + 64]
                nsig = int(ev.hf[ch0:ch0 + 64].sum())
                self.stat["blocks_without_pulse"] += nsig == 0
                if nsig > a.inpaint_max_channels or m.sum() > 0.1 * m.size:
                    self.stat["rejected_signal"] += 1
                    continue
                if m[:, :a.max_ped + a.pad_before - ev.sc.start + 1].any():
                    self.stat["rejected_pedestal_window"] += 1
                    continue
                blk = ev.vf[ch0:ch0 + 64]
                if m.any():
                    blk = inpaint_block(blk, m, self.acov[ch0:ch0 + 64], self.rng)
                self.lib.append(dict(event=ev_id, asad=aa, aget=g, v=blk.astype(np.float32), nmask=int(m.sum()), nsig=nsig))
                if len(self.lib) > 4 * a.library_max:
                    self.trim()

    def trim(self):
        """Keeps the cleanest blocks, balanced over the AGET positions."""
        if len(self.lib) <= self.args.library_max:
            return
        per = {}
        for b in sorted(self.lib, key=lambda b: b["nmask"]):
            per.setdefault((b["asad"], b["aget"]), []).append(b)
        quota = max(1, self.args.library_max // max(len(per), 1))
        self.lib = [b for k in per for b in per[k][:quota]]

    def result(self):
        self.trim()
        st = dict(self.stat, blocks=len(self.lib))
        return self.lib, st


# ------------------------------------------------------------------------------------------------
def calibrate_spectral(res, cm, fs, args, n_events=40):
    """Model B: the PSD of clean traces misses the slowest drifts (mean removed per trace) and comes
    from fewer traces near the tracks; the intrinsic PSD of every channel is scaled so that the
    generated noise, after the event pedestal, has the measured sigma of the channel."""
    import noise_models as nm

    class P:          # minimal profile for noise_models.generate
        pass
    p = P()
    p.n_asad, p.N, p.fs = cm.n_asad, cm.n_chan, fs
    p.min_ped, p.max_ped, p.min_sig, p.max_sig = args.min_ped, args.max_ped, args.min_sig, args.max_sig
    p.psd_int = res["psd_int"]
    p.csd = res["csd"]
    rng = np.random.default_rng(args.seed + 1)
    sc = nl.signal_cells(args.min_sig, args.max_sig)
    v = nm.generate(p, "B", n_events, rng)[..., sc].reshape(n_events, cm.n_chan, -1)
    sig_b = v.std(axis=(0, 2))
    target = res["sigma"]
    coh_var = np.repeat(res["var_coh"].reshape(-1), 64)
    k2 = (np.maximum(target ** 2 - coh_var, 0.25 * target ** 2)) / np.maximum(sig_b ** 2 - coh_var, 1e-6)
    k2 = np.clip(np.where(res["n_psd"] > 0, k2, 1.0), 0.25, 4.0)
    res["psd_int_raw"] = res["psd_int"].copy()
    res["psd_int"] = res["psd_int"] * k2[:, None]
    res["spectral_scale"] = np.sqrt(k2)


def fit_model_a(res, cm, fs):
    """Model A: P_i(f) = var_i * shape_tau(f) + white + coherent(f). The shape comes from the AGET
    response used in TPCReco (Giovinazzo et al., NIM A 840 (2016) 15): parallel |H|^2 and series
    |f H|^2 terms, peaking time tau fitted."""
    from scipy.optimize import least_squares
    f = np.fft.rfftfreq(NFFT, d=1.0 / fs)
    con = cm.connected.reshape(-1) & (res["n_psd"] > 0)
    P = res["psd_y"][con].mean(0)
    okc = res["n_c"].reshape(-1) > 0
    coh = res["psd_coh"].reshape(-1, NBIN)[okc].mean(0) if okc.any() else np.zeros(NBIN)

    def shapes(tau):
        dt = 5.0
        t = np.arange(8192) * dt
        H = np.abs(np.fft.rfft(nl.aget_response(t, tau))) ** 2
        h2 = np.interp(f, np.fft.rfftfreq(8192, d=dt * 1e-3), H)
        h2 = h2 / h2.max()
        return h2, h2 * f ** 2
    sel = f > 0.06
    target = np.maximum(P - coh, 1e-6)

    def resid(p):
        h2, h2s = shapes(p[0])
        return np.log(p[1] * h2[sel] + p[2] * h2s[sel] + p[3]) - np.log(target[sel])
    r = least_squares(resid, [232.0, 10.0, 20.0, 0.25], bounds=([50, 0, 0, 0], [2000, 1e5, 1e5, 100]))
    tau, a, b, c = r.x
    h2, h2s = shapes(tau)
    shape = a * h2 + b * h2s
    df = f[1] - f[0]
    shape_var = shape[1:].sum() * df
    tot = res["psd_y"][:, 1:].sum(1) * df
    sh_var = np.maximum(tot - c * (f[-1] - f[1]) - coh[1:].sum() * df, 0.05 * tot)
    L = cm.length.reshape(-1)
    D = cm.dir.reshape(-1)
    law = {}
    for p in range(3):
        m = (D == p) & (res["n_psd"] > 0)
        if m.sum() < 5:
            continue
        cf, *_ = np.linalg.lstsq(np.vstack([np.ones(m.sum()), L[m] ** 2]).T, sh_var[m], rcond=None)
        if cf[1] < 0:
            cf = [float(np.mean(sh_var[m])), 0.0]
        law[nl.PLANES[p]] = {"var0": float(max(cf[0], 0.0)), "kL2": float(cf[1])}
    unc = (~cm.connected.reshape(-1)) & (res["n_psd"] > 0)
    law["unconnected"] = {"var0": float(np.median(sh_var[unc])) if unc.any() else float(np.median(sh_var)), "kL2": 0.0}
    selc = (f > 0.03) & (coh > 0)
    coh_par = {"a": 0.0, "fc": 1.0, "w": 0.0}
    if selc.sum() > 10:
        rc = least_squares(lambda p: np.log(p[0] / (1 + (f[selc] / p[1]) ** 2) + p[2]) - np.log(coh[selc] + 1e-9),
                           [coh[selc].max(), 0.5, 0.05], bounds=([0, 0.01, 0], [1e4, 12.5, 10]))
        coh_par = {"a": float(rc.x[0]), "fc": float(rc.x[1]), "w": float(rc.x[2])}
    return {"tau_ns": float(tau), "a_parallel": float(a), "b_series": float(b), "white_psd": float(c),
            "shape_var": float(shape_var), "fit_rms_log": float(np.sqrt(np.mean(r.fun ** 2))),
            "length_law": law, "coherent": coh_par, "shape": shape / shape_var}


# ------------------------------------------------------------------------------------------------
def write_tree(out, name, data):
    """Writes a dict of equal-length arrays as a TTree (fixed-size array branches for 2D arrays);
    TTree, not RNTuple, so that the C++ module reads it with any ROOT 6 version."""
    data = {k: np.ascontiguousarray(v) for k, v in data.items()}
    types = {k: (v.dtype if v.ndim == 1 else np.dtype((v.dtype, v.shape[1:]))) for k, v in data.items()}
    t = out.mktree(name, types)
    t.extend(data)


def write_outputs(prefix, res, acc, cm, meta, args, modelA, library, libstat, t0):
    import uproot
    N = cm.n_chan
    f = np.fft.rfftfreq(NFFT, d=1.0 / acc.fs)
    con = cm.connected.reshape(-1)
    D = cm.dir.reshape(-1)
    L = cm.length.reshape(-1)
    zc = 0.5 * (acc.zbins[1:] + acc.zbins[:-1])
    planes = {}
    for p in range(3):
        m = (D == p)
        h = acc.zhist[p]; tot = max(h.sum(), 1)
        zs = math.sqrt(max((h * zc ** 2).sum() / tot - ((h * zc).sum() / tot) ** 2, 1e-12))
        pl = {"n_channels": int(m.sum()),
              "sigma_median": float(np.median(res["sigma"][m])), "sigma_p10": float(np.percentile(res["sigma"][m], 10)),
              "sigma_p90": float(np.percentile(res["sigma"][m], 90)), "mean_median": float(np.median(res["mean"][m])),
              "skew_median": float(np.median(res["skew"][m])), "kurt_median": float(np.median(res["kurt"][m])),
              "dc_rms_median": float(np.median(res["dc_rms"][m])),
              "length_mm_range": [float(L[m].min()), float(L[m].max())],
              "corr_sigma_length": float(np.corrcoef(L[m], res["sigma"][m])[0, 1]),
              "normalized_sigma": zs}
        for k in (3, 4, 5):
            pl[f"frac_gt{k}sigma"] = float(h[np.abs(zc) > k * zs].sum() / tot)
            pl[f"gauss_gt{k}sigma"] = math.erfc(k / math.sqrt(2))
        planes[nl.PLANES[p]] = pl
    corr = res["corr"]
    AG = acc.xt.AG
    off = ~np.eye(N, dtype=bool) & con[:, None] & con[None, :]
    sameA = (AG[:, None] == AG[None, :]) & off
    sameAs = (AG[:, None] // 4 == AG[None, :] // 4) & ~sameA & off
    diffAs = (AG[:, None] // 4 != AG[None, :] // 4) & off
    crs = acc.xt.cross
    corr_sum = {"same_aget": float(np.nanmean(corr[sameA])), "same_asad_other_aget": float(np.nanmean(corr[sameAs])),
                "other_asad": float(np.nanmean(corr[diffAs])),
                "same_asad_other_aget_crossing": float(np.nanmean(corr[sameAs & crs])) if (sameAs & crs).any() else None,
                "same_asad_other_aget_noncrossing": float(np.nanmean(corr[sameAs & ~crs])) if (sameAs & ~crs).any() else None}
    okc = res["n_c"].reshape(-1) > 0
    csd = res["csd"]
    coh_inter = []
    for aa in range(cm.n_asad):
        for g1 in range(4):
            for g2 in range(g1 + 1, 4):
                den = math.sqrt(max(np.real(csd[aa, g1, g1, 1:].sum() * csd[aa, g2, g2, 1:].sum()), 0))
                if den > 0:
                    coh_inter.append(float(np.real(csd[aa, g1, g2, 1:].sum()) / den))
    sig_con2 = np.median(res["sigma"][con] ** 2)
    summary = {
        "tool": "noise_extract.py", "inputs": args.dump, "select": args.select, "geometry": meta["geometryFile"],
        "sampling_MHz": acc.fs, "events": acc.nev, "events_for_noise": acc.nev_noise, "events_without_pulse": acc.n_quiet_events,
        "processing": {"minPedestalCell": args.min_ped, "maxPedestalCell": args.max_ped, "minSignalCell": args.min_sig, "maxSignalCell": args.max_sig},
        "signal_finding": {"nsig": args.nsig, "pad_before": args.pad_before, "pad_after": args.pad_after,
                           "aget_blocks": acc.n_blocks, "aget_blocks_without_pulse": acc.n_quiet_blocks},
        "planes": planes,
        "unconnected_channels_sigma": res["sigma"][~con].tolist(),
        "sigma_median_before_crosstalk_subtraction": {nl.PLANES[p]: float(np.median(res["sigma_before_xt_subtraction"][D == p])) for p in range(3)},
        "sigma_vs_length_law": modelA["length_law"],
        "spectral_scale_percentiles_5_50_95": np.percentile(res["spectral_scale"][con], [5, 50, 95]).tolist(),
        "fpn": {"sigma_fpn_channel_median": float(np.median(res["sigma_fpn"])), "sigma_fpn_average_median": float(np.median(res["sigma_fpnavg"])),
                "crosstalk_fpn_vs_aget_sum": res["crosstalk"].get("fpn_vs_aget_sum")},
        "coherent": {"sigma_per_aget": np.sqrt(res["var_coh"]).tolist(),
                     "variance_fraction_median": float(np.median(res["var_coh"].reshape(-1)[okc]) / sig_con2) if okc.any() else None,
                     "inter_aget_correlation_mean": float(np.mean(coh_inter)) if coh_inter else None,
                     "blocks_used": res["n_c"].tolist()},
        "psd": {"freq_MHz": f.tolist(),
                "y_mean_connected": res["psd_y"][con & (res["n_psd"] > 0)].mean(0).tolist(),
                "v_mean_connected": res["psd_v"][con & (res["n_psd"] > 0)].mean(0).tolist(),
                "coherent_mean": res["psd_coh"].reshape(-1, NBIN)[okc].mean(0).tolist() if okc.any() else [],
                "fpn_channel_mean": res["psd_fpn"].reshape(-1, NBIN).mean(0).tolist(),
                "fpn_average_mean": res["psd_fpnavg"].reshape(-1, NBIN).mean(0).tolist()},
        "correlation": corr_sum,
        "fixed_pattern": res["fixed_pattern"],
        "crosstalk": res["crosstalk"],
        "modelA": {k: v for k, v in modelA.items() if k != "shape"},
        "library": dict(libstat, per_position=np.bincount([b["asad"] * 4 + b["aget"] for b in library],
                                                          minlength=cm.n_asad * 4).tolist() if library else [],
                        refilled=int(sum(1 for b in library if b["nmask"] > 0))),
        "runtime_s": time.time() - t0,
    }
    nl.save_json(summary, prefix + ".json")
    out = uproot.recreate(prefix + ".root")
    out["profile_json"] = json.dumps({k: summary[k] for k in ("tool", "inputs", "geometry", "sampling_MHz", "events", "processing",
                                                              "modelA", "crosstalk", "library")}, default=float)
    write_tree(out, "channels", {
        "asad": np.repeat(np.arange(cm.n_asad), 256).astype(np.int32), "aget": ((np.arange(N) // 64) % 4).astype(np.int32),
        "normch": (np.arange(N) % 64).astype(np.int32), "dir": D.astype(np.int32), "section": cm.section.reshape(-1).astype(np.int32),
        "strip": cm.strip.reshape(-1).astype(np.int32), "connected": con.astype(np.int32), "length": L,
        "sigma": res["sigma"], "mean": res["mean"], "skew": res["skew"], "kurt": res["kurt"], "dc_rms": res["dc_rms"],
        "pedraw": res["pedraw"], "npsd": res["n_psd"].astype(np.int32),
        "psd_y": res["psd_y"], "psd_int": res["psd_int"], "psd_int_raw": res["psd_int_raw"], "psd_v": res["psd_v"],
        "spectral_scale": res["spectral_scale"]})
    write_tree(out, "coherent", {"asad": np.arange(cm.n_asad).astype(np.int32),        # csd[g1][g2][bin] of the AGET modes
                       "csd_re": np.real(res["csd"]).reshape(cm.n_asad, -1), "csd_im": np.imag(res["csd"]).reshape(cm.n_asad, -1),
                       "nblocks": res["n_csd"].reshape(cm.n_asad, -1).astype(np.int32)})
    xt = res["crosstalk"]
    if xt.get("n_events", 0) > 0:
        d = {k: np.array([xt["coef"][k]]) for k in XT_NAMES}
        d.update({k + "_err": np.array([xt["err"][k]]) for k in XT_NAMES})
        d["delay"] = np.array([xt["delay"]], np.int32)
        write_tree(out, "crosstalk", d)
    law = modelA["length_law"]
    write_tree(out, "modelA", {"tau_ns": np.array([modelA["tau_ns"]]), "white_psd": np.array([modelA["white_psd"]]),
                     "shape": modelA["shape"][None, :].astype(np.float64),
                     "coh_a": np.array([modelA["coherent"]["a"]]), "coh_fc": np.array([modelA["coherent"]["fc"]]),
                     "coh_w": np.array([modelA["coherent"]["w"]]),
                     "law_var0": np.array([[law.get(k, {"var0": 0.0})["var0"] for k in ("U", "V", "W", "unconnected")]]),
                     "law_kL2": np.array([[law.get(k, {"kL2": 0.0})["kL2"] for k in ("U", "V", "W", "unconnected")]])})
    if library:
        write_tree(out, "library", {"event": np.array([b["event"] for b in library], np.int32), "asad": np.array([b["asad"] for b in library], np.int32),
                          "aget": np.array([b["aget"] for b in library], np.int32), "nmask": np.array([b["nmask"] for b in library], np.int32),
                          "data": np.array([np.clip(np.round(b["v"] * 8), -32767, 32767).astype(np.int16).reshape(-1) for b in library])})
    write_tree(out, "corr_matrix", {"row": res["corr"].astype(np.float32)})
    out.close()
    nl.log(f"written {prefix}.root and {prefix}.json")
    return summary


# ------------------------------------------------------------------------------------------------
def main():
    args = parse_args()
    if args.verify:
        return max(verify(p) for p in args.dump)
    if not args.out:
        nl.log("--out is required")
        return 1
    t0 = time.time()
    _, ch, meta = nl.open_dump(args.dump[0])
    cm = nl.ChannelMap(ch)
    fs = meta["samplingRate"]
    xt = Crosstalk(cm, args)
    # pass 1: crosstalk fit (and noise spectra used for the refilling of the library blocks)
    acc1 = Accum(cm, args, fs, xt)
    for path in args.dump:
        f, _, _ = nl.open_dump(path)
        nl.log(f"pass 1: {path}")
        for ev_id, lc, raw in selected_events(args, f, cm.n_asad):
            acc1.add_event(ev_id, lc, raw)
            if acc1.nev % 50 == 0:
                nl.log(f"  {acc1.nev} events, {time.time() - t0:.0f} s")
    if acc1.nev_noise == 0:
        nl.log("no events for the noise statistics (try --noise-events all)")
        return 1
    res1 = acc1.finish()
    coef = res1["crosstalk"].get("coef")
    # pass 2: noise statistics with the predicted crosstalk subtracted, overlay library
    acov = np.array([acov_from_psd(p, fs) for p in res1["psd_y"]])
    acc = Accum(cm, args, fs, xt, xt_coef=coef, fit_crosstalk=False)
    acc.library = LibraryBuilder(args, cm, acov, np.random.default_rng(args.seed))
    for path in args.dump:
        f, _, _ = nl.open_dump(path)
        nl.log(f"pass 2: {path}")
        for ev_id, lc, raw in selected_events(args, f, cm.n_asad):
            acc.add_event(ev_id, lc, raw)
    res = acc.finish()
    res["crosstalk"] = res1["crosstalk"]
    res["crosstalk"]["fpn_vs_aget_sum"] = res1["crosstalk"].get("fpn_vs_aget_sum")
    res["sigma_before_xt_subtraction"] = res1["sigma"]
    modelA = fit_model_a(res, cm, fs)
    library, libstat = acc.library.result()
    calibrate_spectral(res, cm, fs, args)
    s = write_outputs(args.out, res, acc, cm, meta, args, modelA, library, libstat, t0)
    nl.log("summary:")
    for p in ("U", "V", "W"):
        q = s["planes"][p]
        nl.log(f"  {p}: sigma median {q['sigma_median']:.2f} ADC (p10-p90 {q['sigma_p10']:.2f}-{q['sigma_p90']:.2f}), "
               f"DC rms {q['dc_rms_median']:.2f}, kurtosis {q['kurt_median']:+.3f}")
    c = s["coherent"]
    if c["variance_fraction_median"] is not None:
        nl.log(f"  AGET-coherent variance fraction {c['variance_fraction_median']:.3f}, "
               f"correlation of the AGET modes in an AsAd {c['inter_aget_correlation_mean']:.2f}")
    xtc = res["crosstalk"]
    if xtc.get("n_events", 0):
        nl.log("  crosstalk: " + ", ".join(f"{k}={xtc['coef'][k]:.2e}+-{xtc['err'][k]:.1e}" for k in XT_NAMES))
    nl.log(f"  Model A: tau={modelA['tau_ns']:.0f} ns, white={modelA['white_psd']:.3f} ADC^2/MHz")
    nl.log(f"  overlay library: {len(library)} blocks ({s['library']['refilled']} with refilled cells)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
