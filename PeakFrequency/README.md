<div align="center">

<img src="https://raw.githubusercontent.com/Lucreziadimarino/INTENSE/main/assets/logos/intense.png" width="150" alt="INTENSE logo">

# PeakFrequency

**Spectral peak detection and characterization in EEG power spectra**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](https://github.com/Lucreziadimarino/INTENSE)

</div>

PeakFrequency is a Python package for EEG spectral analysis, adapted from the [original Julia implementation](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE). It estimates the aperiodic background, identifies dominant oscillatory peaks in a chosen frequency band, computes their spectral center of gravity (CoG), and summarizes estimates across channels and subjects. Its scientific rationale follows the spectral literature [^1][^2]. The approach is not restricted to the alpha band.

The [methodological report](https://drive.google.com/file/d/1fnKw9hjp1Qd65Ii2fmmH_7MSKkYIxiIY/view?usp=drive_link) provides the theoretical background.

---

## Index

- [Installation](#installation)
- [Problem Statement, Notation and Nomenclature](#problem-statement-notation-and-nomenclature)
- [API](#api)
- [Examples](#examples)
- [About the Authors](#about-the-authors)
- [Acknowledgment](#acknowledgment)
- [Contribute](#contribute)
- [References](#references)
- [License](#license)

---

## Installation

Python 3.10 or later is required. From the directory containing `pyproject.toml`, run:

```bash
python -m pip install -e ".[examples,test]"
```

NumPy and pandas are runtime dependencies; SciPy and Matplotlib support the examples, and pytest runs the tests.

```python
from peakfrequency import remove_aperiodic, find_peak, peak_frequency, reports_to_table
```

Run the tests with `python -m pytest -q`.

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

Given EEG power spectra, the objective is to quantify a dominant oscillatory frequency and its spectral CoG over a chosen interval [^8], taking the background into account [^1][^2].

Let $\mathbf{s}\in\mathbb{R}^{F}$ denote a spectrum and $\mathbf{S}\in\mathbb{R}^{F\times C}$ a matrix with $F$ frequency bins and $C$ channels. For $K$ subjects, the input is a sequence of such matrices, $\mathcal{S}=\{\mathbf{S}^{(1)},\ldots,\mathbf{S}^{(K)}\}$.

### Aperiodic component modeling and removal

The background is estimated by least-squares fitting in logarithmic coordinates:

$$\log P(f)=\beta_0+\beta_1\log f+\varepsilon(f).$$

Here $\beta_0$ and $\beta_1$ denote the intercept and slope. The corrected values are obtained by exponentiating the residuals.

### Spectral peak detection

Within $[f_{\min}, f_{\max}]$, iterative Blackman smoothing and a local-extrema criterion are used to select a peak, with a threshold for discarding weak maxima.

### Center of gravity estimation

For the spectrum used in the final detection step, the CoG is

$$\mathrm{CoG}=\frac{\sum_i f_i P_i}{\sum_i P_i}.$$

Valid channel estimates are averaged at subject level [^3]. Alpha-frequency applications are discussed in [^4][^5][^6][^7].

> [!NOTE]
> Supply linear power values, not decibels. Frequency spacing is `sr / t`, where `t` denotes FFT length in samples. With `DC=False`, omit the zero-frequency bin. At least seven bins are necessary in the search interval because extrema are compared with three neighbors on either side. The fitted interval must contain positive frequencies and strictly positive power.

[▲ Index](#index)

---

## API

| Function | Purpose |
| :--- | :--- |
| [`remove_aperiodic`](#remove_aperiodic) | Background fitting and correction |
| [`find_peak`](#find_peak) | Spectral peak selection |
| [`peak_frequency`](#peak_frequency) | Multichannel and subject-level estimates |
| [`reports_to_table`](#reports_to_table) | Tabular results |

### remove_aperiodic

```python
remove_aperiodic(spec, sr, t, frange, *, DC=False)
```

Accepts a vector `(F,)` or array `(F, C)`. Fits the background between the nearest bins to the interval endpoints in `frange`. Only the selected segment is corrected. Returns `(corrected, beta)`; the coefficients have shape `(2,)` or `(2, C)`.

### find_peak

```python
find_peak(spec, sr, t, frange, maxiter, maxmins, maxmaxs,
          *, maxType="max", eliminateTh=1.1, DC=False)
```

Searches the selected interval, comparing each candidate to six adjacent bins. Iterative smoothing reduces extrema counts subject to the supplied iteration and extrema limits. When multiple maxima and minima exist, weak maxima are removed using the ratio to their nearest minimum. `maxType` selects the largest (`"max"`), earliest (`"first"`) or latest (`"last"`) surviving maximum.

| Result field | Meaning |
| :--- | :--- |
| `ok`, `reason` | Validity flag and diagnostic |
| `peakHz`, `peakBin` | Frequency and zero-based bin; `None` when unavailable |
| `mins`, `maxs` | Indices of detected extrema |
| `nsmooth` | Number of detection passes, including the initial pass |
| `spectrum` | Full spectrum at the final detection pass |

### peak_frequency

```python
peak_frequency(S, sr, t, frange, maxiter, maxmins, maxmaxs,
               *, maxType="max", eliminateTh=1.1,
               minValidChannels=1, channels=None, DC=False)
```

`S` is a sequence of subject matrices or objects with a `.y` matrix. `channels` selects zero-based column indices; `None` uses every channel. For each selected channel, the routine fits the aperiodic background over `frange`, searches the same band, and computes CoG from the final detector spectrum. Subject estimates require the specified minimum number of valid channels.

Returns `(OK, PF, CoG, OKvec, reports)`: overall validity, subject peak frequencies, subject CoGs, individual validity flags and diagnostic dictionaries. Missing aggregate values are `NaN`. `peakFrequency` is an alias for compatibility with the Julia naming convention.

### reports_to_table

```python
reports_to_table(reports)
```

Returns a pandas DataFrame with one row per subject and columns `OK`, `PF_Hz`, and `CoG_Hz`.

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Peak detection on simulated EEG

The included [example](examples/simulated_eeg.py) generates reproducible colored noise and a modulated 10 Hz oscillation. Welch PSD estimation uses a 512-sample window at 128 Hz, giving 0.25 Hz resolution. The background is fitted over 1–45 Hz and the peak is sought over 8–13 Hz.

```bash
python examples/simulated_eeg.py --plot
```

The original Julia example used a 128-sample window; the longer Python window supplies enough bins for the six-neighbor detector in this band. Signal duration and oscillation amplitude in this demonstration are also adjusted relative to the original example.

### Example 2 — Multichannel analysis on real data

Prepare one NumPy `.npz` file per subject, with an array named `spectra` of shape `(F, C)` containing linear PSD estimates. All subjects must use the same sampling rate, FFT length and DC convention. For instance, for already computed spectra `psd`:

```python
import numpy as np
np.savez("subject01.npz", spectra=psd)
```

Run the supplied [batch example](examples/real_data.py), adjusting the sampling parameters to match your data:

```bash
python examples/real_data.py subject01.npz subject02.npz --sr 128 --nfft 512 --band 8 13
```

The script prints the subject-level results. Add `--dc` if the spectra include the DC bin. The example expects precomputed PSDs, not raw EEG.

> [!NOTE]
> The original Julia repository's real EEG dataset is not bundled here. The Python tests and simulated example do not establish numerical equivalence with Julia or validation on real recordings.

[▲ Index](#index)

---

## About the Authors

The original methodology and Julia implementation are attributed to [Lucrezia Di Marino](https://www.researchgate.net/profile/Lucrezia-Di-Marino-2) (University of Naples Federico II, ICTH) and [Marco Congedo](https://sites.google.com/site/marcocongedo) (CNRS, Université Grenoble Alpes). See the [original repository](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE) for author information and contacts.

## Acknowledgment

This work was conducted within the INTENSE project, with financial support from the Italian Ministry of Enterprises and Made in Italy (MIMIT). The Python implementation adapts the original Julia methodology and retains its software attribution, including the smoothing conventions of [FourierAnalysis.jl](https://github.com/Marco-Congedo/FourierAnalysis.jl).

[INTENSE Biosignal Processing Toolkit](https://github.com/Lucreziadimarino/INTENSE)

## Contribute

Contact the original authors or submit reproducible issues and proposed improvements through the INTENSE repository.

---

## References

[^1]: Dickinson, A., DiStefano, C., Senturk, D., & Jeste, S. S. (2018). Peak alpha frequency is a neural marker of cognitive function across the autism spectrum. *European Journal of Neuroscience*, 47(6), 643–651.
[^2]: Gyurkovics, M., Clements, G. M., Low, K. A., Fabiani, M., & Gratton, G. (2021). The impact of 1/f activity and baseline correction on the results and interpretation of time-frequency analyses of EEG/MEG data: A cautionary tale. *NeuroImage*, 237, 118192.
[^3]: Corcoran, A. W., Alday, P. M., Schlesewsky, M., & Bornkessel-Schlesewsky, I. (2018). Toward a reliable, automated method of individual alpha frequency (IAF) quantification. *Psychophysiology*, 55(7), e13064.
[^4]: Angelakis, E., Lubar, J. F., Stathopoulou, S., & Kounios, J. (2004). Peak alpha frequency: an electroencephalographic measure of cognitive preparedness. *Clinical Neurophysiology*, 115(4), 887–897.
[^5]: Smit, C. M., Wright, M. J., Hansell, N. K., Geffen, G. M., & Martin, N. G. (2006). Genetic variation of individual alpha frequency (IAF) and alpha power in a large adolescent twin sample. *International Journal of Psychophysiology*, 61(2), 235–243.
[^6]: Di Flumeri, G., Aricò, P., Borghini, G., Sciaraffa, N., Di Florio, A., & Babiloni, F. (2019). The dry revolution: Evaluation of three different EEG dry electrode types in terms of signal spectral features, mental states classification and usability. *Sensors*, 19(6), 1365.
[^7]: Chiang, A. K. I., Rennie, C. J., Robinson, P. A., Van Albada, S. J., & Kerr, C. C. (2011). Age trends and sex differences of alpha rhythms including split alpha peaks. *Clinical Neurophysiology*, 122(8), 1505–1517.
[^8]: Klimesch, W. (1999). EEG alpha and theta oscillations reflect cognitive and memory performance: a review and analysis. *Brain Research Reviews*, 29(2–3), 169–195.

## License

[MIT License](LICENSE). Preserve the original copyright notices and attribution.

[▲ Index](#index)
