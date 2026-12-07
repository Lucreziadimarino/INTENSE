"""Python port of PeakFrequency.jl_INTENSE by Lucrezia Di Marino and Marco Congedo.
Original: https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE
"""
from typing import NamedTuple
import numpy as np
import pandas as pd

__all__ = ['remove_aperiodic', 'find_peak', 'peak_frequency', 'peakFrequency', 'reports_to_table']

class PeakResult(NamedTuple):
    ok: bool
    reason: str
    peakHz: float | None
    peakBin: int | None
    mins: np.ndarray
    maxs: np.ndarray
    nsmooth: int
    spectrum: np.ndarray


def _frequencies(sr, t, DC=False):
    if not np.isfinite(sr) or sr <= 0 or not isinstance(t, (int, np.integer)) or t < 2:
        raise ValueError('sr must be positive and t must be an integer >= 2')
    return np.arange(0 if DC else 1, t // 2 + 1) * (sr / t)


def _bounds(f, frange):
    lo, hi = float(frange[0]), float(frange[-1])
    if not (f[0] <= lo <= hi <= f[-1]):
        raise ValueError('Frequency interval outside available bins')
    # Nearest bin, with ties resolved toward the lower frequency.
    return int(np.argmin(abs(f-lo))), int(np.argmin(abs(f-hi)))


def _array(spec, f, dims):
    x = np.asarray(spec, dtype=float)
    if x.ndim not in dims or x.shape[0] != len(f):
        raise ValueError('Expected frequency-first spectrum matching sr, t and DC')
    if not np.all(np.isfinite(x)) or np.any(x < 0):
        raise ValueError('Power spectra must be finite and nonnegative')
    return x


def _blackman(x):
    # FourierAnalysis.jl five-point smoother, normalized truncated edges.
    if len(x) < 5:
        raise ValueError('Blackman smoothing requires at least five bins')
    w = np.array([.04, .25, .42, .25, .04])
    return np.convolve(x, w, 'same') / np.convolve(np.ones_like(x), w, 'same')


def remove_aperiodic(spec, sr, t, frange, *, DC=False):
    """Correct only the inclusive frequency interval; return full PSD and beta.

    Input shape (F,) or (F,C); beta shape (2,) or (2,C). Natural logarithms.
    DC is an explicit Python extension; the fitted interval must exclude 0 Hz.
    """
    f = _frequencies(sr,t,DC)
    x = _array(spec,f,(1,2))
    a,b = _bounds(f,frange)
    if b <= a or f[a] <= 0 or np.any(x[a:b+1] <= 0):
        raise ValueError('Fit requires at least two positive-frequency bins with positive power')
    X = np.column_stack((np.ones(b-a+1),np.log(f[a:b+1])))
    y = np.log(x[a:b+1])
    beta = np.linalg.lstsq(X,y,rcond=None)[0]
    corrected = x.copy()
    corrected[a:b+1] = np.exp(y-X@beta)
    return corrected,beta


def find_peak(spec,sr,t,frange,maxiter,maxmins,maxmaxs,*,maxType='max',eliminateTh=1.1,DC=False):
    """Port of Julia extrema detector. All returned bin indices are zero-based."""
    f = _frequencies(sr,t,DC)
    x = _array(spec,f,(1,)).copy()
    a,b = _bounds(f,frange)
    if any(not isinstance(v,(int,np.integer)) or v < 0 for v in (maxiter,maxmins,maxmaxs)):
        raise ValueError('Iteration and extrema limits must be nonnegative integers')
    if maxType not in ('max','first','last'):
        raise ValueError('Unsupported maxType')
    if not np.isfinite(eliminateTh) or eliminateTh < 0:
        raise ValueError('eliminateTh must be finite and nonnegative')
    # Count detection passes, not smoothing operations, as in Julia.
    for nsmooth in range(1,maxiter+2):
        mins, maxs = [], []
        for j in range(a+3,b-2):
            neighbors = x[j+np.array([-3,-2,-1,1,2,3])]
            if np.all(x[j] <= neighbors): mins.append(j)
            if np.all(x[j] >= neighbors): maxs.append(j)
        if (0 < len(mins) <= maxmins and 0 < len(maxs) <= maxmaxs) or nsmooth > maxiter:
            break
        x = _blackman(x)
    mins = np.asarray(mins,dtype=int)
    def result(ok,reason,p=None):
        return PeakResult(ok,reason,None if p is None else float(f[p]),p,mins.copy(),np.asarray(maxs,dtype=int),nsmooth,x)
    if not maxs:
        return result(False,'No maxima found in the selected range')
    if len(maxs)>1 and len(mins):
        with np.errstate(divide='ignore',invalid='ignore'):
            maxs = [j for j in maxs if not (x[j]/x[mins[np.argmin(abs(mins-j))]] < eliminateTh)]
    if not maxs:
        return result(False,'All maxima eliminated by threshold')
    p = maxs[np.argmax(x[maxs])] if maxType=='max' else maxs[0 if maxType=='first' else -1]
    return result(True,'OK',int(p))


def peak_frequency(S,sr,t,frange,maxiter,maxmins,maxmaxs,*,maxType='max',eliminateTh=1.1,minValidChannels=1,channels=None,DC=False):
    """Analyze a sequence of (F,C) PSD arrays or objects with a .y array.

    Returns OK, PF, CoG, OKvec, reports. Missing numeric results are NaN.
    Channel indices are zero-based. CoG uses the final smoothed spectrum.
    """
    if not isinstance(minValidChannels,(int,np.integer)) or minValidChannels<1:
        raise ValueError('minValidChannels must be a positive integer')
    f = _frequencies(sr,t,DC); a,b = _bounds(f,frange)
    reports=[]
    for subj in S:
        y = _array(getattr(subj,'y',subj),f,(2,)); n = y.shape[1]
        chs = np.arange(n) if channels is None else np.asarray(channels)
        if chs.ndim != 1 or chs.dtype.kind not in 'iu' or np.any(chs<0) or np.any(chs>=n) or len(set(chs))!=len(chs):
            raise ValueError('channels must contain distinct zero-based integer indices')
        raw = np.full((b-a+1,n),np.nan); detr = raw.copy(); betas = np.full((2,n),np.nan)
        peaks,cogs,valid = [],[],[]
        corrected,coef = remove_aperiodic(y[:,chs],sr,t,frange,DC=DC)
        for loc,ch in enumerate(chs):
            raw[:,ch] = y[a:b+1,ch]; detr[:,ch] = corrected[a:b+1,loc]; betas[:,ch] = coef[:,loc]
            pk = find_peak(corrected[:,loc],sr,t,frange,maxiter,maxmins,maxmaxs,maxType=maxType,eliminateTh=eliminateTh,DC=DC)
            if not pk.ok: continue
            peaks.append(pk.peakHz); valid.append(int(ch))
            used=pk.spectrum[a:b+1]; den=used.sum()
            if den>0: cogs.append(float(f[a:b+1]@used/den))
        pf=float(np.mean(peaks)) if len(peaks)>=minValidChannels else np.nan
        cog=float(np.mean(cogs)) if len(cogs)>=minValidChannels else np.nan
        ok=bool(np.isfinite(pf) and np.isfinite(cog))
        reason='OK' if ok else ('Insufficient valid channels (CoG)' if not np.isfinite(cog) else 'Insufficient valid channels (PF)')
        reports.append(dict(PF=pf,CoG=cog,ok=ok,reason=reason,f=f[a:b+1].copy(),RawSpec=raw,DetrendedSpec=detr,validChannels=valid,betas=betas,sr=sr,wl=t,DC=DC,taper=None,func=lambda x:x,smoother=None))
    PF=np.array([r['PF'] for r in reports]); CoG=np.array([r['CoG'] for r in reports]); OKvec=np.array([r['ok'] for r in reports],dtype=bool)
    return bool(OKvec.all()),PF,CoG,OKvec,reports


peakFrequency = peak_frequency


def reports_to_table(reports):
    """Return the three columns emitted by the Julia implementation."""
    return pd.DataFrame({'OK':[r['ok'] for r in reports], 'PF_Hz':[r['PF'] for r in reports], 'CoG_Hz':[r['CoG'] for r in reports]})
