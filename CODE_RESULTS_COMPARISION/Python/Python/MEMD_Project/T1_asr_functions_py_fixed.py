import numpy as np
from dataclasses import dataclass
from scipy.signal import butter, filtfilt

@dataclass
class ASRState:
    M: np.ndarray          # mixing matrix / reference covariance eigenvectors (C x C)
    T: np.ndarray          # thresholds per component (C,)
    srate: float
    window_len: float
    window_overlap: float

def _design_filter(srate: float):
    """
    MATLAB asr_calibrate uses a yulewalk equalization filter.
    We approximate it with a stable bandpass that preserves EEG band energy.
    This affects only the calibration statistics, not final length.
    """
    nyq = 0.5 * srate
    low = 0.5 / nyq
    high = min(45.0, nyq - 1.0) / nyq

    # safety guard
    low = max(low, 1e-6)
    high = min(high, 0.999999)
    if high <= low:
        high = min(low + 0.05, 0.999999)

    b, a = butter(4, [low, high], btype='bandpass')
    return b, a

def _sliding_windows(N: int, srate: float, window_len: float, window_overlap: float):
    win = int(round(window_len * srate))
    win = max(win, 1)
    step = int(round(win * (1.0 - window_overlap)))
    step = max(step, 1)
    starts = np.arange(0, max(N - win + 1, 1), step, dtype=int)

    # ensure last window is also included
    if starts.size == 0:
        starts = np.array([0], dtype=int)
    else:
        last_needed = max(N - win, 0)
        if starts[-1] != last_needed:
            starts = np.r_[starts, last_needed]

    return starts, win

def _covariance_windows(X: np.ndarray, srate: float, window_len: float, window_overlap: float):
    # X: (C, N)
    C, N = X.shape
    starts, win = _sliding_windows(N, srate, window_len, window_overlap)
    covs = []
    for st in starts:
        en = min(st + win, N)
        seg = X[:, st:en]
        if seg.shape[1] < 2:
            continue
        cov = np.cov(seg, bias=True)
        covs.append(cov)
    if not covs:
        covs.append(np.cov(X, bias=True))
    return np.stack(covs, axis=2)  # (C,C,K)

def _geometric_median_cov(covs: np.ndarray, max_iter: int = 50, tol: float = 1e-6):
    """
    Geometric median over covariance matrices using Weiszfeld on Frobenius distances.
    covs: (C,C,K)
    """
    C, _, K = covs.shape
    m = np.mean(covs, axis=2)
    for _ in range(max_iter):
        d = np.linalg.norm((covs - m[:, :, None]).reshape(C * C, K), axis=0) + 1e-12
        w = 1.0 / d
        m_new = np.tensordot(covs, w, axes=([2], [0])) / np.sum(w)
        if np.linalg.norm(m_new - m, ord='fro') / (np.linalg.norm(m, ord='fro') + 1e-12) < tol:
            m = m_new
            break
        m = m_new
    return m

def _fit_clean_distribution(log_vars: np.ndarray):
    """
    Robustly estimate mean and std of the 'clean' part of log-variance distribution.
    We approximate MATLAB fit_eeg_distribution using median/MAD.
    """
    med = np.median(log_vars)
    mad = np.median(np.abs(log_vars - med)) + 1e-12
    sigma = 1.4826 * mad
    mu = med
    return mu, sigma

def asr_calibrate(X: np.ndarray, srate: float, cutoff: float = 5.0,
                  window_len: float = 0.5, window_overlap: float = 0.66) -> ASRState:
    """
    Approximate MATLAB asr_calibrate for our pipeline.
    X: (C,N) calibration data (rest)
    """
    X = np.asarray(X, dtype=float)
    if X.shape[0] > X.shape[1]:
        X = X.T
    C, N = X.shape

    b, a = _design_filter(srate)
    pad = int(round(2.0 * srate))
    pad = min(pad, max(1, X.shape[1] // 4))
    Xpad = np.pad(X, ((0, 0), (pad, pad)), mode='reflect')
    Xf_pad = filtfilt(b, a, Xpad, axis=1)
    Xf = Xf_pad[:, pad:-pad]

    covs = _covariance_windows(Xf, srate, window_len, window_overlap)
    R = _geometric_median_cov(covs)

    # eigen decomposition of reference covariance
    evals, evecs = np.linalg.eigh(R)

    # sort descending
    idx = np.argsort(evals)[::-1]
    evals = evals[idx]
    evecs = evecs[:, idx]

    # project calibration windows into eigenspace and get log-variances
    covs_e = np.einsum('ij,jmk,ml->ilk', evecs.T, covs, evecs)
    vars_ = np.clip(np.diagonal(covs_e, axis1=0, axis2=1).T, 1e-12, None)  # (C,K)
    log_vars = np.log(vars_)

    mu = np.zeros(C)
    sig = np.zeros(C)
    for i in range(C):
        mu[i], sig[i] = _fit_clean_distribution(log_vars[i, :])

    # threshold per component (variance domain)
    T = np.exp(mu + cutoff * sig)
    return ASRState(M=evecs, T=T, srate=srate, window_len=window_len, window_overlap=window_overlap)

def asr_process(X: np.ndarray, srate: float, state: ASRState,
                window_len: float = 0.5, lookahead: float = 0.25,
                stepsize: int = 32, maxdims: int = None) -> np.ndarray:
    """
    Improved ASR processing with smooth overlap-add reconstruction.
    X: (C,N)
    returns: cleaned X with smoother continuous reconstruction
    """
    X = np.asarray(X, dtype=float)
    if X.shape[0] > X.shape[1]:
        X = X.T
    C, N = X.shape

    b, a = _design_filter(srate)
    pad = int(round(2.0 * srate))
    pad = min(pad, max(1, X.shape[1] // 4))
    Xpad = np.pad(X, ((0, 0), (pad, pad)), mode='reflect')
    Xf_pad = filtfilt(b, a, Xpad, axis=1)
    Xf = Xf_pad[:, pad:-pad]

    win = int(round(window_len * srate))
    win = max(win, 1)

    step = int(stepsize)
    step = max(step, 1)

    M = state.M
    Mt = M.T

    if maxdims is None:
        maxdims = int(np.floor(0.66 * C))
    if maxdims <= 0:
        maxdims = C

    # overlap-add buffers
    Ysum = np.zeros_like(X, dtype=float)
    Wsum = np.zeros((1, N), dtype=float)

    # smooth synthesis window
    if win > 1:
        w = np.hanning(win)
        if np.all(w == 0):
            w = np.ones(win, dtype=float)
    else:
        w = np.ones(1, dtype=float)

    starts = np.arange(0, max(N - win + 1, 1), step, dtype=int)
    if starts.size == 0:
        starts = np.array([0], dtype=int)
    else:
        last_needed = max(N - win, 0)
        if starts[-1] != last_needed:
            starts = np.r_[starts, last_needed]

    prev_var_e = None
    #alpha_var = 0.6
    alpha_var = 0.25
    
    for st in starts:
        en = min(st + win, N)
        seg = Xf[:, st:en]
        seg_raw = X[:, st:en]

        if seg.shape[1] < 2:
            ww = np.ones((1, en - st), dtype=float)
            Ysum[:, st:en] += seg_raw * ww
            Wsum[:, st:en] += ww
            continue

        #cov = np.cov(seg, bias=True)
        #cov_e = Mt @ cov @ M
        #var_e = np.clip(np.diag(cov_e), 1e-12, None)

        #bad = var_e > state.T
        #if np.any(bad):
            #bad_idx = np.where(bad)[0]
            #if bad_idx.size > maxdims:
                #worst = np.argsort(var_e[bad_idx])[::-1][:maxdims]
                #bad_new = np.zeros_like(bad, dtype=bool)
                #bad_new[bad_idx[worst]] = True
                #bad = bad_new

            #proj = Mt @ seg_raw
            #proj[bad, :] = 0.0
            #rec = M @ proj
        #else:
            #rec = seg_raw.copy()

        cov = np.cov(seg, bias=True)
        cov_e = Mt @ cov @ M
        #prev_var_e = None
        #alpha_var = 0.6
        #var_e = np.clip(np.diag(cov_e), 1e-12, None)
        var_e_raw = np.clip(np.diag(cov_e), 1e-12, None)
        
        if prev_var_e is None:
            var_e = var_e_raw
        else:
            var_e = alpha_var * prev_var_e + (1.0 - alpha_var) * var_e_raw
        prev_var_e = var_e.copy()
        
        #ratio = var_e / np.clip(state.T, 1e-12, None)

        #proc_T = 0.90 * state.T
        #proc_T = 0.85 * state.T
        proc_T = 0.72 * state.T
        #proc_T = 1* state.T
        ratio = var_e / np.clip(proc_T, 1e-12, None)
        bad = ratio > 1.0
        
        if np.any(bad):
            bad_idx = np.where(bad)[0]
            if bad_idx.size > maxdims:
                worst = np.argsort(ratio[bad_idx])[::-1][:maxdims]
                bad_new = np.zeros_like(bad, dtype=bool)
                bad_new[bad_idx[worst]] = True
                bad = bad_new
        
            proj = Mt @ seg_raw
        
            # soft attenuation instead of hard zeroing
            gain = np.ones_like(var_e)
            #gain[bad] = np.sqrt(np.clip(state.T[bad] / var_e[bad], 0.05, 1.0))
            #gain[bad] = np.sqrt(np.clip(state.T[bad] / var_e[bad], 0.07, 1.0))
            #gain[bad] = np.sqrt(np.clip(proc_T[bad] / var_e[bad], 0.07, 1.0))
            gain[bad] = np.sqrt(np.clip(proc_T[bad] / var_e[bad], 0.02, 1.0))
        
            proj = proj * gain[:, None]
            rec = M @ proj
        else:
            rec = seg_raw.copy()

        ww = w[:en - st][None, :]
        Ysum[:, st:en] += rec * ww
        Wsum[:, st:en] += ww

    Wsum[Wsum == 0] = 1.0
    Y = Ysum / Wsum
    return Y