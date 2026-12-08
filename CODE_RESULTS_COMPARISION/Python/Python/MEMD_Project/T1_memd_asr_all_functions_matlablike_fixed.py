# -*- coding: utf-8 -*-
"""
Single-file Python port of the MATLAB pipeline dependencies:
- namemd (multivariate EMD)
- ASR (asr_calibrate, asr_process)
- memd_asr wrapper
- eval_metrics + eval_metrics_over_epochs

This file is intended to be imported by pipeline.py.

Note: This is a practical Python implementation aligned to the MATLAB control-flow.
"""

import numpy as np
import T1_asr_functions_py_fixed as asr


# ---------------------- NAMEMD (from namemd.py) ----------------------


import numpy as np
import T1_asr_functions_py_fixed as asr
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks
from typing import List, Tuple, Optional

def _radical_inverse(n: int, base: int) -> float:
    """Van der Corput radical inverse."""
    inv = 0.0
    f = 1.0 / base
    while n > 0:
        inv += (n % base) * f
        n //= base
        f /= base
    return inv

def hammersley_sequence(n: int, d: int) -> np.ndarray:
    """
    Hammersley set in [0,1]^d with n points.
    Returns shape (d, n) to mimic MATLAB seq(:,it).
    """
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    if d > len(primes):
        # extend primes crudely
        p = primes[-1] + 2
        while len(primes) < d:
            for q in range(3, int(np.sqrt(p)) + 1, 2):
                if p % q == 0:
                    break
            else:
                primes.append(p)
            p += 2

    seq = np.zeros((d, n), dtype=float)
    for i in range(n):
        seq[0, i] = (i + 0.5) / n
    for j in range(1, d):
        base = primes[j-1]
        for i in range(n):
            seq[j, i] = _radical_inverse(i, base)
    return seq

def _direction_vectors(ndir: int, dim: int) -> np.ndarray:
    """
    Build direction vectors on dim-sphere, shape (ndir, dim).
    Uses hammersley sequence similar to MATLAB code.
    """
    if dim == 1:
        return np.array([[1.0]])
    seq = hammersley_sequence(ndir, dim-1)  # (dim-1, ndir)
    dirs = np.zeros((ndir, dim), dtype=float)
    for it in range(ndir):
        b = 2 * seq[:, it] - 1  # in [-1,1]
        # angles
        # tht = atan2(sqrt(flipud(cumsum(b(N_dim:-1:2).^2))), b(1:N_dim-1))
        # We'll adapt for general dim:
        tht = np.zeros(dim-1, dtype=float)
        # build cumulative sums from end
        for k in range(dim-2, -1, -1):
            if k == dim-2:
                s = 0.0
            else:
                s = np.sum(b[k+1:]**2)
            tht[k] = np.arctan2(np.sqrt(s), b[k])
        # direction vector
        v = np.ones(dim, dtype=float)
        for k in range(1, dim):
            v[k] = v[k-1] * np.sin(tht[k-1])
        v[:-1] = np.cos(tht) * v[:-1]
        # normalize
        v = v / (np.linalg.norm(v) + 1e-12)
        dirs[it] = v
    return dirs

def _envelope_from_extrema(t: np.ndarray, x: np.ndarray, extrema_idx: np.ndarray) -> np.ndarray:
    """Cubic-spline envelope for 1D series x over indices extrema_idx."""
    extrema_idx = np.unique(extrema_idx.astype(int))
    extrema_idx = extrema_idx[(extrema_idx >= 0) & (extrema_idx < len(t))]
    if extrema_idx.size < 4:
        # fallback: linear interpolation between endpoints
        return np.interp(t, [t[0], t[-1]], [x[0], x[-1]])
    # ensure endpoints included
    if extrema_idx[0] != 0:
        extrema_idx = np.r_[0, extrema_idx]
    if extrema_idx[-1] != len(t)-1:
        extrema_idx = np.r_[extrema_idx, len(t)-1]
    cs = CubicSpline(t[extrema_idx], x[extrema_idx], bc_type='natural')
    return cs(t)

def _mean_envelope_multivariate(m: np.ndarray, dirs: np.ndarray) -> np.ndarray:
    """
    Compute multivariate mean envelope for mode m (N x D).
    Returns env_mean (N x D).
    We use both +v and -v implicitly by including extrema in both maxima and minima.
    """
    N, D = m.shape
    t = np.arange(N, dtype=float)
    env_mean = np.zeros((N, D), dtype=float)
    count = 0

    for v in dirs:
        proj = m @ v
        pks, _ = find_peaks(proj)
        trs, _ = find_peaks(-proj)
        if pks.size < 2 and trs.size < 2:
            continue
        # For each channel, build upper and lower envelopes using extrema of projection
        for ch in range(D):
            upper = _envelope_from_extrema(t, m[:, ch], pks if pks.size > 0 else np.array([0, N-1]))
            lower = _envelope_from_extrema(t, m[:, ch], trs if trs.size > 0 else np.array([0, N-1]))
            env_mean[:, ch] += 0.5 * (upper + lower)
        count += 1

    if count == 0:
        return np.zeros_like(m)
    return env_mean / count

def namemd(x: np.ndarray, ndir: int = 64, stop_tol: float = 0.075, max_sift: int = 200,
           max_imfs: int = 100) -> List[np.ndarray]:
    """
    Practical MEMD/NA-MEMD style decomposition (simplified, deterministic).

    Input: x is (N x D) (samples x channels)
    Output: list length D, each array shape (n_imfs, N)
    """
    x = np.asarray(x, dtype=float)
    if x.shape[0] < x.shape[1]:
        x = x.T
    N, D = x.shape
    dirs = _direction_vectors(max(ndir, 6), D)

    r = x.copy()
    imfs_per_ch = []
    # We'll store imfs as list of modes (each mode is N x D)
    modes = []

    for _ in range(max_imfs):
        # stopping: if residue has too few extrema in projections
        # check one direction
        proj = r @ dirs[0]
        pks, _ = find_peaks(proj)
        trs, _ = find_peaks(-proj)
        if (pks.size + trs.size) < 4:
            break

        m = r.copy()
        for _s in range(max_sift):
            env_mean = _mean_envelope_multivariate(m, dirs)
            m_new = m - env_mean
            # stop when envelope mean small
            denom = np.linalg.norm(m) + 1e-12
            if np.linalg.norm(env_mean) / denom < stop_tol:
                m = m_new
                break
            m = m_new

        modes.append(m)
        r = r - m
        if np.max(np.abs(r)) < 1e-6 * np.max(np.abs(x) + 1e-12):
            break

    # append residue
    modes.append(r)

    # convert to per-channel arrays (n_modes x N)
    n_modes = len(modes)
    for ch in range(D):
        arr = np.stack([modes[i][:, ch] for i in range(n_modes)], axis=0)
        imfs_per_ch.append(arr)
    return imfs_per_ch



# ---------------------- ASR (from asr.py) ----------------------


import numpy as np
import T1_asr_functions_py_fixed as asr
from dataclasses import dataclass
from typing import Optional, Dict, Any, Tuple

try:
    from scipy.linalg import eigh
except Exception:
    from numpy.linalg import eig as eigh  # fallback, less stable

def _mad(x: np.ndarray, axis=None) -> np.ndarray:
    """Median absolute deviation (scaled to be comparable to std for Gaussian)."""
    med = np.median(x, axis=axis, keepdims=True)
    mad = np.median(np.abs(x - med), axis=axis)
    return 1.4826 * mad

def _sliding_window_view_1d(x: np.ndarray, win: int, step: int) -> np.ndarray:
    """Return view of x as windows (n_windows, win)."""
    n = x.shape[0]
    if n < win:
        return np.empty((0, win), dtype=x.dtype)
    idx0 = np.arange(0, n - win + 1, step, dtype=int)
    return np.stack([x[i:i+win] for i in idx0], axis=0)

def _cov(x: np.ndarray) -> np.ndarray:
    """Covariance for channels x samples (C x N)."""
    # zero-mean per channel
    x = x - np.mean(x, axis=1, keepdims=True)
    return (x @ x.T) / max(x.shape[1] - 1, 1)

def _weiszfeld_geometric_median(mats: np.ndarray, max_iter: int = 200, tol: float = 1e-7) -> np.ndarray:
    """
    Geometric median of symmetric matrices under Frobenius norm.
    mats: (K, C, C)
    """
    y = np.mean(mats, axis=0)
    for _ in range(max_iter):
        diff = mats - y
        d = np.linalg.norm(diff.reshape(diff.shape[0], -1), axis=1)
        d = np.maximum(d, 1e-12)
        w = 1.0 / d
        y_new = np.tensordot(w, mats, axes=(0, 0)) / np.sum(w)
        if np.linalg.norm((y_new - y).ravel()) / (np.linalg.norm(y.ravel()) + 1e-12) < tol:
            y = y_new
            break
        y = y_new
    return y

@dataclass
class ASRState:
    M: np.ndarray                 # mixing matrix (C x C)
    iM: np.ndarray                # inverse mixing (C x C)
    thresholds: np.ndarray        # per-component threshold (C,)
    srate: float
    win_len: int
    step: int

def asr_calibrate(X: np.ndarray, srate: float, cutoff: float = 5.0,
                  window_len: float = 0.5, window_overlap: float = 0.66) -> ASRState:
    """
    Simplified ASR calibration (robust covariance + per-component RMS thresholds).

    X: (C x N) calibration data, preferably high-pass filtered.
    """
    X = np.asarray(X, dtype=float)
    if X.shape[0] > X.shape[1]:
        # likely N x C
        X = X.T
    C, N = X.shape

    win = int(round(window_len * srate))
    win = max(win, 16)
    step = max(int(round(win * (1 - window_overlap))), 1)

    # Build windowed covariances (robust estimate via geometric median)
    idx0 = np.arange(0, N - win + 1, step, dtype=int)
    covs = []
    for i in idx0:
        covs.append(_cov(X[:, i:i+win]))
    if len(covs) == 0:
        cov_ref = _cov(X)
    else:
        covs = np.stack(covs, axis=0)  # (K,C,C)
        cov_ref = _weiszfeld_geometric_median(covs)

    # eigendecomposition (symmetric)
    evals, evecs = np.linalg.eigh(cov_ref)
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]

    # component signals in eigenbasis
    Y = evecs.T @ (X - np.mean(X, axis=1, keepdims=True))  # (C,N)

    # per-window RMS per component
    rms_list = []
    for i in idx0:
        seg = Y[:, i:i+win]
        rms = np.sqrt(np.mean(seg**2, axis=1))
        rms_list.append(rms)
    if len(rms_list) == 0:
        rms_mat = np.sqrt(np.mean(Y**2, axis=1, keepdims=True))
    else:
        rms_mat = np.stack(rms_list, axis=1)  # (C,K)

    # robust thresholds
    med = np.median(rms_mat, axis=1)
    sd = _mad(rms_mat, axis=1)
    thresholds = med + cutoff * sd

    M = evecs
    iM = evecs.T  # orthonormal
    return ASRState(M=M, iM=iM, thresholds=thresholds, srate=float(srate), win_len=win, step=step)

def asr_process(X: np.ndarray, srate: float, state: ASRState,
                window_len: float = 0.5, window_overlap: float = 0.66) -> np.ndarray:
    """
    Simplified ASR processing: removes components whose RMS exceeds calibrated thresholds.

    X: (C x N)
    returns: (C x N) cleaned
    """
    X = np.asarray(X, dtype=float)
    if X.shape[0] > X.shape[1]:
        X = X.T
    C, N = X.shape

    win = state.win_len if state is not None else int(round(window_len * srate))
    step = state.step if state is not None else max(int(round(win * (1 - window_overlap))), 1)

    Xz = X - np.mean(X, axis=1, keepdims=True)
    Y = state.iM @ Xz  # components (C x N)

    Y_clean = Y.copy()
    idx0 = np.arange(0, N - win + 1, step, dtype=int)
    for i in idx0:
        seg = Y[:, i:i+win]
        rms = np.sqrt(np.mean(seg**2, axis=1))
        bad = rms > state.thresholds
        if np.any(bad):
            # soft replacement: zero out bad components in this window
            Y_clean[bad, i:i+win] = 0.0

    X_rec = state.M @ Y_clean
    # add back mean
    X_rec = X_rec + np.mean(X, axis=1, keepdims=True)
    return X_rec



# ---------------------- METRICS (from metrics.py) ----------------------


import numpy as np
import T1_asr_functions_py_fixed as asr
from dataclasses import dataclass
from typing import Dict, Any, Tuple, List, Union, Optional
from scipy.signal import welch, windows

def eval_metrics(artifact: np.ndarray, denoised: np.ndarray, reference: np.ndarray, Fs: float,
                 Band: Tuple[float,float]=(1,45), WelchWin: float=0.5, WelchOverlap: float=50.0,
                 MinLength: Union[str,int]="shortest") -> Dict[str, Any]:
    """
    Python port of eval_metrics.m (channel-wise medians).
    Inputs are (C x N).
    """
    artifact = np.asarray(artifact, dtype=float)
    denoised = np.asarray(denoised, dtype=float)
    reference = np.asarray(reference, dtype=float)

    assert artifact.shape[0] == denoised.shape[0]
    assert reference.shape[0] == artifact.shape[0]
    assert Fs > 0

    C = artifact.shape[0]
    if isinstance(MinLength, str) and MinLength == "shortest":
        N = min(artifact.shape[1], denoised.shape[1], reference.shape[1])
    else:
        N = int(MinLength)

    artifact = artifact[:, :N]
    denoised = denoised[:, :N]
    reference = reference[:, :N]

    max_win_samples = int(np.floor(N * 0.9))
    welch_win_samples = min(int(round(WelchWin * Fs)), max_win_samples)
    welch_win_samples = max(welch_win_samples, 8)

    nfft = max(256, 2 ** int(np.ceil(np.log2(welch_win_samples))))
    welch_w = windows.hamming(welch_win_samples, sym=False)
    welch_ov = int(round(len(welch_w) * WelchOverlap / 100.0))

    def rmse(x,y):
        return np.sqrt(np.nanmean((x-y)**2, axis=1))

    def rrmse(x,y):
        num = np.nansum((x-y)**2, axis=1)
        den = np.maximum(np.nansum(y**2, axis=1), np.finfo(float).eps)
        return np.sqrt(num/den)

    RMSE_before = rmse(artifact, reference)
    RMSE_after  = rmse(denoised, reference)

    RRMSE_before = rrmse(artifact, reference)
    RRMSE_after  = rrmse(denoised, reference)

    # PSD estimation: welch expects (N,) or (N,C) with axis
    f, PSD_art = welch(artifact, fs=Fs, window=welch_w, noverlap=welch_ov, nfft=nfft, axis=1)
    _, PSD_rec = welch(denoised, fs=Fs, window=welch_w, noverlap=welch_ov, nfft=nfft, axis=1)
    _, PSD_ref = welch(reference, fs=Fs, window=welch_w, noverlap=welch_ov, nfft=nfft, axis=1)

    bandMask = (f >= Band[0]) & (f <= Band[1])
    psd_floor = 1e-12

    LSD_before = np.zeros(C)
    LSD_after  = np.zeros(C)
    for ch in range(C):
        logB = 10*np.log10((PSD_art[ch, bandMask] + psd_floor) / (PSD_ref[ch, bandMask] + psd_floor))
        logA = 10*np.log10((PSD_rec[ch, bandMask] + psd_floor) / (PSD_ref[ch, bandMask] + psd_floor))
        LSD_before[ch] = np.sqrt(np.nanmean(logB**2))
        LSD_after[ch]  = np.sqrt(np.nanmean(logA**2))

    bands = {
        "delta": (0.5, 4.0),
        "theta": (4.0, 8.0),
        "alpha": (8.0, 12.0),
        "beta":  (12.0, 30.0),
        "gamma": (30.0, 48.5),
    }

    metrics: Dict[str, Any] = {}

    for name, br in bands.items():
        mask = (f >= br[0]) & (f <= br[1])
        rho_b = np.zeros(C); rho_a = np.zeros(C)
        mae_b = np.zeros(C); mae_a = np.zeros(C)
        rmae_b = np.zeros(C); rmae_a = np.zeros(C)

        for ch in range(C):
            Pref = PSD_ref[ch, mask]
            Part = PSD_art[ch, mask]
            Prec = PSD_rec[ch, mask]

            rho_b[ch] = np.sqrt(np.nanmean((10*np.log10((Part+psd_floor)/(Pref+psd_floor)))**2))
            rho_a[ch] = np.sqrt(np.nanmean((10*np.log10((Prec+psd_floor)/(Pref+psd_floor)))**2))

            mae_b[ch] = np.nanmean(np.abs(Part - Pref))
            mae_a[ch] = np.nanmean(np.abs(Prec - Pref))

            rmae_b[ch] = np.nansum(np.abs(Part-Pref)) / max(np.nansum(np.abs(Pref)), np.finfo(float).eps)
            rmae_a[ch] = np.nansum(np.abs(Prec-Pref)) / max(np.nansum(np.abs(Pref)), np.finfo(float).eps)

        metrics[f"rho_{name}"] = {"median_before": float(np.nanmedian(rho_b)), "median_after": float(np.nanmedian(rho_a))}
        metrics[f"mae_{name}"] = {"median_before": float(np.nanmedian(mae_b)), "median_after": float(np.nanmedian(mae_a))}
        metrics[f"rmae_{name}"] = {"median_before": float(np.nanmedian(rmae_b)), "median_after": float(np.nanmedian(rmae_a))}

    metrics["rmse"] = {"median_before": float(np.nanmedian(RMSE_before)), "median_after": float(np.nanmedian(RMSE_after))}
    metrics["rrmse"] = {"median_before": float(np.nanmedian(RRMSE_before)), "median_after": float(np.nanmedian(RRMSE_after))}
    metrics["rhoall"] = {"median_before": float(np.nanmedian(LSD_before)), "median_after": float(np.nanmedian(LSD_after))}

    metrics["params"] = {
        "Fs": float(Fs),
        "Band": np.array(Band, dtype=float),
        "FrequencyBands": {k: np.array(v, dtype=float) for k,v in bands.items()},
        "SignalLength": int(N),
        "NumChannels": int(C),
    }
    return metrics

def eval_metrics_over_epochs(contaminated_epochs, cleaned_epochs, reference_epochs, Fs: float):
    """
    Python port of eval_metrics_over_epochs.m
    """
    Ne = len(cleaned_epochs)
    metric_fields = [
        "rho_delta","rho_theta","rho_alpha","rho_beta","rho_gamma",
        "mae_delta","mae_theta","mae_alpha","mae_beta","mae_gamma",
        "rmae_delta","rmae_theta","rmae_alpha","rmae_beta","rmae_gamma",
        "rmse","rrmse","rhoall"
    ]

    metrics_per_epoch = []
    for ep in range(Ne):
        artifact = np.asarray(contaminated_epochs[ep], dtype=float)
        denoised = np.asarray(cleaned_epochs[ep], dtype=float)
        reference = np.asarray(reference_epochs[ep], dtype=float)

        # MATLAB: if size(artifact,1) > size(artifact,2) then transpose
        if artifact.shape[0] > artifact.shape[1]:
            artifact = artifact.T
            denoised = denoised.T
            reference = reference.T

        metrics_per_epoch.append(eval_metrics(artifact, denoised, reference, Fs))

    metrics_overall = {}
    for field in metric_fields:
        b = np.array([m[field]["median_before"] for m in metrics_per_epoch], dtype=float)
        a = np.array([m[field]["median_after"] for m in metrics_per_epoch], dtype=float)
        metrics_overall[field] = {
            "median_before": float(np.median(b)),
            "median_after": float(np.median(a)),
        }
    metrics_overall["per_epoch"] = metrics_per_epoch
    metrics_overall["num_epochs"] = Ne
    metrics_overall["Fs"] = float(Fs)
    return metrics_overall



# ---------------------- MEMD_ASR wrapper (from memd_asr.py) ----------------------

import time
from typing import Tuple


import numpy as np
import T1_asr_functions_py_fixed as asr
import time
from typing import Tuple



def memd_asr(signal: np.ndarray, cal_int: np.ndarray, k: float, samp_r: float, w: float = 0.5
            ) -> Tuple[np.ndarray, float, float, float]:
    """
    Python version of memd_asr.m for MULTI-CHANNEL data (nbchan>1).

    signal: (N x C)
    cal_int: 0-based indices for calibration samples.
    """
    if w is None:
        w = 0.5

    signal = np.asarray(signal, dtype=float)
    if signal.shape[0] < signal.shape[1]:
        signal = signal.T
    N, nbchan = signal.shape
    #ndir = 2 * (nbchan + 1)
    #if ndir < 6:
        #ndir = 6

    ndir = max(16, 4 * (nbchan + 1))
    # Pre-processing: append mirrored tail to reduce boundary effects
    
    sampls = int(np.floor(samp_r / 4.0))
    sampls = max(sampls, 1)
    chunk = np.flipud(signal[-sampls:, :])
    signal_aug = np.vstack([signal, chunk])

    # Decomposition (MEMD)
    t0 = time.perf_counter()
    imfs = namemd(signal_aug, ndir=ndir)  # list length nbchan, each (n_imfs, N_aug)
    latency_memd = float(time.perf_counter() - t0)

    # IMF grouping
    n_imfs = imfs[0].shape[0]
    RANGE = np.zeros(nbchan, dtype=float)
    rng = np.zeros((nbchan, n_imfs), dtype=float)
    below_th = np.zeros((nbchan, n_imfs), dtype=bool)
    imf_to_sum = np.zeros(n_imfs, dtype=bool)

    cal_int = np.asarray(cal_int, dtype=int).ravel()
    # Accept MATLAB-style 1-based calibration indices from the main script.
    # This prevents the calibration segment from being shifted by one sample.
    if cal_int.size > 0 and np.min(cal_int) >= 1:
        cal_int = cal_int - 1
    cal_int = cal_int[(cal_int >= 0) & (cal_int < signal_aug.shape[0])]
    if cal_int.size == 0:
        raise ValueError("Calibration index array became empty after bounds checking.")

    for ch in range(nbchan):
        sig_cal = signal_aug[cal_int, ch]
        RANGE[ch] = np.percentile(sig_cal, 90) - np.percentile(sig_cal, 10)
        temp = imfs[ch]  # (n_imfs, N_aug)
        for im in range(n_imfs):
            imf_cal = temp[im, cal_int]
            rng[ch, im] = np.percentile(imf_cal, 90) - np.percentile(imf_cal, 10)
            below_th[ch, im] = rng[ch, im] < 0.1 * RANGE[ch]
            #below_th[ch, im] = rng[ch, im] < 0.12 * RANGE[ch]
        imf_to_sum |= below_th[ch, :]

    keep = ~imf_to_sum
    if np.any(keep):
        mean_ranges = np.mean(rng[:, keep], axis=0)
        closest_local = int(np.argmin(mean_ranges))
        closest_global = np.where(keep)[0][closest_local]
        imf_to_sum[closest_global] = True
    else:
        imf_to_sum[-1] = True

    imfs_short = []
    for ch in range(nbchan):
        temp = imfs[ch]
        keep_part = temp[~imf_to_sum, :]
        sum_part = np.sum(temp[imf_to_sum, :], axis=0, keepdims=True)
        imfs_short.append(np.vstack([keep_part, sum_part]))

    res_imfs = imfs_short[0].shape[0]

    # ASR
    f = w / 2.0
    ds = np.vstack(imfs_short)  # (nbchan*res_imfs, N_aug)
    t1 = time.perf_counter()
    state = asr.asr_calibrate(ds[:, cal_int], samp_r, cutoff=k, window_len=w, window_overlap=0.66)
    latency_cal_asr = float(time.perf_counter() - t1)

    t2 = time.perf_counter()
    #ds_proc = asr.asr_process(ds, samp_r, state, window_len=w, lookahead=f, stepsize=32, maxdims=None)
    ds_proc = asr.asr_process(
    ds,
    samp_r,
    state,
    window_len=w,
    lookahead=f,
    stepsize=8,
    maxdims=int(np.floor(0.9 * ds.shape[0]))
    )

    reconstr = np.zeros_like(signal_aug)
    a = 0
    for i in range(nbchan):
        A = ds_proc[a:a+res_imfs, :]
        a += res_imfs
        reconstr[:, i] = np.sum(A, axis=0)

    cleaned_signal = reconstr[sampls:sampls + N, :]
    latency_rec_asr = float(time.perf_counter() - t2)

    return cleaned_signal, latency_memd, latency_cal_asr, latency_rec_asr
