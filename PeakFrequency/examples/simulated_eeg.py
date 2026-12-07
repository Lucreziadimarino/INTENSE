"""Deterministic simulated EEG example; not experimental validation."""
import numpy as np
from scipy.signal import welch
from peakfrequency import remove_aperiodic, find_peak, peak_frequency, reports_to_table


def main(plot=False):
    rng=np.random.default_rng(42)
    sr=128; wl=512; n=sr*60
    time=np.arange(n)/sr
    f=np.fft.rfftfreq(n,1/sr)
    noise=np.fft.irfft((f+.1)**(-.8)*np.exp(2j*np.pi*rng.random(len(f))),n=n)
    noise=(noise-noise.mean())/noise.std()
    eeg=noise+1.5*np.sin(2*np.pi*10*time)*(1+.4*np.sin(2*np.pi*.5*time))
    f,p=welch(eeg,fs=sr,nperseg=wl,noverlap=wl//2)
    f,p=f[1:],p[1:]
    corrected,beta=remove_aperiodic(p,sr,wl,(1,45))
    pk=find_peak(corrected,sr,wl,(8,13),10,2,2)
    print('Single-channel peak:',pk.peakHz,'Hz;',pk.reason)
    _,_,_,_,reports=peak_frequency([p[:,None]],sr,wl,(8,13),10,2,2)
    print(reports_to_table(reports).to_string(index=False))
    if plot:
        import matplotlib.pyplot as plt
        plt.plot(f,np.log(p),label='Original PSD')
        plt.plot(f,np.log(corrected),label='Aperiodic-corrected PSD')
        plt.axvspan(8,13,alpha=.12)
        if pk.ok: plt.axvline(pk.peakHz,linestyle='--',label=f'Peak: {pk.peakHz:g} Hz')
        plt.xlim(1,30); plt.xlabel('Frequency (Hz)'); plt.ylabel('Log power / corrected ratio'); plt.legend(); plt.tight_layout(); plt.show()
    return pk

if __name__=='__main__':
    import sys
    main('--plot' in sys.argv)
