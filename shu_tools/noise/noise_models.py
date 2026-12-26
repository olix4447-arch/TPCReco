"""noise_models.py - reference (Python) implementation of the ELITPC noise models.

The same algorithms are implemented in C++ in the TPCNoiseSimulator MC module; this module is used
by noise_benchmark.py and noise_validate.py and documents the conventions.

All models produce TPCReco-processed noise v[asad, aget, 64, 512] (NaN outside the signal cells),
i.e. what PEventTPC holds for data:
  Model A  "parametric": per channel noise = white noise shaped by the AGET response (parallel and
           series terms, peaking time fitted), variance from a per-plane law  var0 + kL2 * L^2
           (L = strip length), white floor, one coherent component per AGET with a parametric
           spectrum a / (1 + (f/fc)^2) + w (FPN residual / common mode), independent AGETs.
  Model B  "spectral": per channel the measured intrinsic PSD (Gaussian noise with random phases),
           plus the four AGET-coherent components of every AsAd drawn with the measured 4x4
           cross-spectral matrix (ICARUS / Wire-Cell scheme with inter-group coherence).
  Model C  "overlay": real noise blocks (64 channels of one AGET, processed domain) from the
           library of noise_extract.py, picked per AGET position.
A and B are generated in the "y" domain (raw - FPN average) as stationary noise and then get the
TPCReco event pedestal (mean of cells minPedestalCell..maxPedestalCell) subtracted; the library
blocks of C are already pedestal subtracted.
Signal and crosstalk (any model): total = noise + s + xt - mean_ped(s + xt), clipped at the
saturation level 4095 - (raw pedestal of the channel), where
  xt_j = alpha_cross * sum_{k crosses j} s_k + alpha_chip * sum_{k in AGET(j), not crossing} s_k
       + alpha_rest * sum_{other k} s_k + beta_cross * d/dt(...) + beta_chip * d/dt(...)
"""
import json
import math

import numpy as np

import noiselib as nl

NS = 1024            # synthesis length (no wrap-around correlation inside the 512 cells)
NBIN = 257           # profile frequency grid: 512-point FFT


class NoiseProfile:
    def __init__(self, path):
        import uproot
        f = uproot.open(path)
        self.meta = json.loads(str(f["profile_json"]))
        ch = f["channels"].arrays(library="np")
        self.n_asad = int(ch["asad"].max()) + 1
        self.N = len(ch["asad"])
        self.ch = ch
        self.fs = float(self.meta["sampling_MHz"])
        self.f = np.fft.rfftfreq(512, d=1.0 / self.fs)
        self.psd_int = ch["psd_int"]
        self.psd_y = ch["psd_y"]
        self.pedraw = ch["pedraw"]
        self.connected = ch["connected"].astype(bool)
        coh = f["coherent"].arrays(library="np")
        self.csd = (coh["csd_re"] + 1j * coh["csd_im"]).reshape(self.n_asad, 4, 4, NBIN)
        ma = f["modelA"].arrays(library="np")
        self.A = {k: ma[k][0] for k in ma}
        self.xt = None
        if "crosstalk" in f:
            x = f["crosstalk"].arrays(library="np")
            self.xt = {k: float(x[k][0]) for k in x}
        self.lib = None
        if "library" in f:
            lib = f["library"].arrays(library="np")
            self.lib = {"asad": lib["asad"], "aget": lib["aget"], "event": lib["event"],
                        "data": lib["data"].reshape(len(lib["asad"]), 64, -1).astype(np.float32) / 8.0}
        p = self.meta["processing"]
        self.min_ped, self.max_ped = p["minPedestalCell"], p["maxPedestalCell"]
        self.min_sig, self.max_sig = p["minSignalCell"], p["maxSignalCell"]

    # --------------------------------------------------------------------------------------------
    def psd_modelA(self):
        """[N, NBIN] intrinsic PSD of Model A and [NBIN] coherent PSD."""
        A = self.A
        L = self.ch["length"]
        D = self.ch["dir"]
        var0, kL2 = A["law_var0"], A["law_kL2"]
        pidx = np.where(D >= 0, D, 3)
        var = var0[pidx] + kL2[pidx] * L ** 2
        P = var[:, None] * A["shape"][None, :] + A["white_psd"]
        Pc = A["coh_a"] / (1 + (self.f / A["coh_fc"]) ** 2) + A["coh_w"]
        return P, Pc


def _interp_grid(P, fs):
    """Profile grid (512-point FFT) -> synthesis grid (NS-point FFT), last axis."""
    f0 = np.fft.rfftfreq(512, d=1.0 / fs)
    f1 = np.fft.rfftfreq(NS, d=1.0 / fs)
    flat = P.reshape(-1, P.shape[-1])
    out = np.array([np.interp(f1, f0, row) for row in flat])
    return out.reshape(P.shape[:-1] + (len(f1),))


def _synth(P, fs, rng, size=()):
    """Gaussian stationary noise with one-sided PSD P[..., NS/2+1]: returns [..., size..., 512]."""
    shape = P.shape[:-1] + tuple(size) + (P.shape[-1],)
    amp = np.sqrt(np.maximum(P, 0) * fs * NS / 4.0)
    amp = amp.reshape(P.shape[:-1] + (1,) * len(size) + (P.shape[-1],))
    X = amp * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    X[..., 0] = 0.0          # DC: removed by the event pedestal anyway
    X[..., -1] = 0.0         # Nyquist bin (the C++ module does the same)
    return np.fft.irfft(X, n=NS, axis=-1)[..., :512]


def _synth_coherent(csd, fs, rng, n_events):
    """AGET modes of every AsAd with the 4x4 cross-spectral matrices csd[A, 4, 4, NS/2+1]:
    returns [n_events, A, 4, 512]."""
    A = csd.shape[0]
    K = csd.shape[-1]
    Lm = np.zeros_like(csd)
    for a in range(A):
        for k in range(K):
            M = 0.5 * (csd[a, :, :, k] + csd[a, :, :, k].conj().T)
            w, U = np.linalg.eigh(M)
            Lm[a, :, :, k] = U * np.sqrt(np.maximum(w, 0))
    xi = (rng.standard_normal((n_events, A, 4, K)) + 1j * rng.standard_normal((n_events, A, 4, K)))
    Z = np.einsum("agjk,eajk->eagk", Lm, xi) * math.sqrt(fs * NS / 4.0)
    Z[..., 0] = 0.0
    Z[..., -1] = 0.0
    return np.fft.irfft(Z, n=NS, axis=-1)[..., :512]


def pedestal_process(y, prof):
    """y[..., 512] -> v with the TPCReco event pedestal, NaN outside the signal cells."""
    v = np.full(y.shape, np.nan)
    ped = y[..., prof.min_ped:prof.max_ped + 1].mean(-1, keepdims=True)
    s = slice(prof.min_sig, prof.max_sig + 1)
    v[..., s] = y[..., s] - ped
    return v


def generate(prof, model, n_events, rng, thermal=True, fpn=True, overlay_mode="block", library_events=None):
    """Noise v[n_events, A, 4, 64, 512] of model 'A', 'B' or 'C'."""
    A = prof.n_asad
    if model in ("A", "B"):
        if model == "A":
            P, Pc = prof.psd_modelA()
            csd = np.zeros((A, 4, 4, NBIN), complex)
            for g in range(4):
                csd[:, g, g, :] = Pc
        else:
            P, csd = prof.psd_int, prof.csd
        y = np.zeros((n_events, A, 4, 64, 512))
        if thermal:
            Ps = _interp_grid(P, prof.fs)                                   # [N, K]
            y += np.moveaxis(_synth(Ps, prof.fs, rng, size=(n_events,)), 1, 0).reshape(n_events, A, 4, 64, 512)
        if fpn:
            cs = _interp_grid(csd, prof.fs)
            y += _synth_coherent(cs, prof.fs, rng, n_events)[:, :, :, None, :]
        return pedestal_process(y, prof)
    if model == "C":
        lib = prof.lib
        if lib is None:
            raise RuntimeError("profile has no overlay library")
        sel = np.ones(len(lib["asad"]), bool)
        if library_events is not None:
            sel = np.isin(lib["event"], list(library_events))
        v = np.full((n_events, A, 4, 64, 512), np.nan)
        s = slice(prof.min_sig, prof.max_sig + 1)
        pos = {}
        for i in np.where(sel)[0]:
            pos.setdefault((lib["asad"][i], lib["aget"][i]), []).append(i)
        by_event = {}
        for i in np.where(sel)[0]:
            by_event.setdefault(lib["event"][i], {})[(lib["asad"][i], lib["aget"][i])] = i
        con = prof.connected.reshape(A, 4, 64)
        for e in range(n_events):
            ev_choice = None
            if overlay_mode in ("asad", "event") and by_event:
                ev_choice = rng.choice(list(by_event.keys()))
            for a in range(A):
                if overlay_mode == "asad" and by_event:
                    ev_choice = rng.choice(list(by_event.keys()))
                for g in range(4):
                    if (a, g) not in pos:
                        raise RuntimeError(f"no library block for AsAd {a} AGET {g}")
                    i = by_event.get(ev_choice, {}).get((a, g)) if ev_choice is not None else None
                    if i is None:
                        i = rng.choice(pos[(a, g)])
                    blk = lib["data"][i].astype(float)
                    if not (thermal and fpn):
                        c = blk[con[a, g]].mean(0) if con[a, g].any() else np.zeros(blk.shape[1])
                        blk = (blk - c[None, :]) * thermal + c[None, :] * fpn
                    v[e, a, g, :, s] = blk
        # event pedestal of the cells min_ped..max_ped (TPCReco); a block taken with another pedestal
        # window is converted exactly: v - mean(v[ped]) = y - mean(y[ped])
        v -= np.nanmean(v[..., prof.min_ped:prof.max_ped + 1], axis=-1, keepdims=True)
        return v
    raise ValueError(model)


# ------------------------------------------------------------------------------------------------
def crossing_matrix_from_profile(prof, cm):
    import noise_extract
    return noise_extract.crossing_matrix(cm)


def add_signal(v_noise, s, prof, cross, xt=True, saturation=True, xt_scale=1.0):
    """v_noise[E, A, 4, 64, 512] (NaN outside the signal cells), s[E, N, 512] noiseless signal (any cells).
    Returns the total processed waveform with crosstalk, pedestal effect and saturation."""
    E = v_noise.shape[0]
    N = prof.N
    AG = np.repeat(np.arange(prof.n_asad * 4), 64)
    tot = v_noise.reshape(E, N, 512).copy()
    sl = slice(prof.min_sig, prof.max_sig + 1)
    for e in range(E):
        se = s[e]
        add = se.copy()
        if xt and prof.xt is not None:
            act = np.where(np.abs(se).max(1) > 0)[0]
            if act.size:
                c = prof.xt
                Sa = se[act]
                crm = cross[:, act].astype(float)
                same = (AG[:, None] == AG[act][None, :])
                notself = np.arange(N)[:, None] != act[None, :]
                Ac = crm @ Sa
                Ah = ((same & ~cross[:, act] & notself).astype(float)) @ Sa
                Ar = ((~same & ~cross[:, act] & notself).astype(float)) @ Sa
                xtv = (c["alpha_cross"] * Ac + c["alpha_chip"] * Ah + c["alpha_rest"] * Ar
                       + c["beta_cross"] * np.gradient(Ac, axis=1) + c["beta_chip"] * np.gradient(Ah, axis=1))
                add = add + xt_scale * xtv
        ped = add[:, prof.min_ped:prof.max_ped + 1].mean(1, keepdims=True)
        tot[e, :, sl] += add[:, sl] - ped
        if saturation:
            lim = (4095.0 - prof.pedraw)[:, None]
            tot[e, :, sl] = np.minimum(tot[e, :, sl], lim)
    return tot.reshape(v_noise.shape)
