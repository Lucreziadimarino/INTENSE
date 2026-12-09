
<div align="center">

<img src="../assets/logos/intense.png" width="150" alt="INTENSE logo">

# PeakFrequency

**Spectral peak detection and characterization for frequency-domain EEG alignment**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](../)

</div>

---

## Overview

PeakFrequency is an open-source Python package for the automated identification and characterization of spectral peaks in electroencephalographic (EEG) power spectral density (PSD) representations.

The methodology combines aperiodic spectral component modeling and removal, local spectral peak detection, weak-peak rejection, center of gravity (CoG) estimation, and aggregation of channel-wise estimates at the subject level.

Although particularly relevant to Individual Alpha Frequency (IAF) estimation, the methodology is not restricted to the alpha band and can be applied to arbitrary user-defined frequency intervals.

Within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, PeakFrequency contributes to the development of **software for generalization in biosignal classification**.

This research activity focuses on the development of software for biosignal feature extraction and the identification of classification strategies that are increasingly robust to inter-subject and inter-session variability.

Inter-individual differences in characteristic oscillatory frequencies may affect the comparability of EEG spectral features. The automated estimation of individual peak frequencies, particularly the IAF, supports the definition of subject-specific frequency alignment strategies.

Specifically, individual peak frequency estimates can be used to adapt spectral representations to a common reference frequency through spectral stretching, complementing spatial alignment strategies such as [Riemannian Co-Registration (RCoR)](../RCoR/).

The Python package is based on the methodology introduced in the [original PeakFrequency.jl implementation](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE).

Additional theoretical background is available in the [methodological report](https://drive.google.com/file/d/1fnKw9hjp1Qd65Ii2fmmH_7MSKkYIxiIY/view?usp=drive_link).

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

Python 3.10 or later is required.

Clone the INTENSE repository:

```bash
git clone https://github.com/Lucreziadimarino/INTENSE.git
cd INTENSE/PeakFrequency
```

Install the package together with the optional dependencies required for the examples and tests:

```bash
python -m pip install -e ".[examples,test]"
```

### Dependencies

| Package | Purpose |
| :--- | :--- |
| NumPy | Numerical computations and array operations |
| pandas | Organization of subject-level results |
| SciPy | Signal processing in the examples |
| Matplotlib | Visualization of spectral representations |
| pytest | Software testing |

### Importing the package

```python
from peakfrequency import (
    remove_aperiodic,
    find_peak,
    peak_frequency,
    reports_to_table
)
```

The included software tests can be executed using:

```bash
python -m pytest -q
```

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

EEG power spectra are characterized by the coexistence of narrowband oscillatory components and a broadband aperiodic background.

The aperiodic component generally exhibits a frequency-dependent decay that may affect the identification and interpretation of oscillatory spectral features.

Moreover, characteristic oscillatory frequencies may vary considerably across individuals, affecting the comparability of spectral features extracted using conventional fixed frequency-band definitions.

PeakFrequency addresses the estimation of two complementary spectral descriptors:

- **Peak Frequency (PF):** the frequency corresponding to a selected oscillatory spectral maximum within a specified frequency interval.
- **Center of Gravity (CoG):** the power-weighted mean frequency within the selected frequency interval.

These descriptors are particularly relevant to the characterization of individual EEG spectral organization [[1]](#ref1), [[3]](#ref3), [[8]](#ref8).

The estimation of characteristic spectral peak frequencies also provides a methodological basis for frequency-domain alignment across individuals.

### Notation

Let

```math
\mathbf{s}\in\mathbb{R}^{F}
```

denote a univariate power spectrum, where $`F`$ is the number of frequency bins.

A multichannel spectral representation is defined as:

```math
\mathbf{S}\in\mathbb{R}^{F\times C}
```

where $`C`$ denotes the number of EEG channels.

For a dataset comprising $`K`$ subjects, the input is represented by a collection of spectral matrices:

```math
\mathcal{S}=
\left\{
\mathbf{S}^{(1)},
\mathbf{S}^{(2)},
\ldots,
\mathbf{S}^{(K)}
\right\}
```

### Aperiodic Component Modeling and Removal

The aperiodic contribution to the EEG power spectrum is commonly characterized by a power-law relationship [[2]](#ref2):

```math
P_{\mathrm{aperiodic}}(f)
\propto
\frac{1}{f^{\beta}}
```

The spectral background is estimated using a linear regression in logarithmic coordinates:

```math
\log P(f_i)=
\beta_0+\beta_1\log f_i+\varepsilon(f_i)
```

where:

- $`f_i`$ is the frequency associated with the i-th spectral bin;
- $`P(f_i)`$ is the corresponding spectral power;
- $`\beta_0`$ is the regression intercept;
- $`\beta_1`$ is the spectral slope;
- $`\varepsilon(f_i)`$ is the residual term.

The regression coefficients are estimated through least-squares fitting:

```math
\hat{\boldsymbol{\beta}}
=
\arg\min_{\boldsymbol{\beta}}
\sum_i
\left[
\log P(f_i)
-
\left(
\beta_0+\beta_1\log f_i
\right)
\right]^2
```

The corrected spectrum is obtained by exponentiating the residuals:

```math
P_{\mathrm{corr}}(f_i)
=
\exp
\left[
\log P(f_i)
-
\left(
\hat{\beta}_0+\hat{\beta}_1\log f_i
\right)
\right]
```

This operation attenuates the global spectral slope and facilitates the identification of local oscillatory maxima.

### Spectral Peak Detection

Spectral peak detection is performed within a user-defined frequency interval:

```math
[f_{\min},f_{\max}]
```

Local extrema are identified using a neighborhood-based criterion.

Given a spectrum $`S`$, the spectral bin $`j`$ is classified as a local maximum when:

```math
S(j-k)\leq S(j)\geq S(j+k),
\qquad k\in\{1,2,3\}
```

Conversely, a spectral bin is classified as a local minimum when:

```math
S(j-k)\geq S(j)\leq S(j+k),
\qquad k\in\{1,2,3\}
```

If the number of detected extrema does not satisfy the predefined acceptance criteria, iterative Blackman smoothing is applied.

Weak candidate peaks can be rejected by comparing their amplitude with that of the closest local minimum.

A candidate maximum is discarded when:

```math
\frac{S(j_{\max})}
{S(j_{\min}^{\mathrm{closest}})}
<
\mathrm{eliminateTh}
```

The surviving spectral maximum is selected according to the specified peak-selection criterion.

### Center of Gravity Estimation

For each channel with a valid spectral peak, the CoG is calculated within the selected frequency interval as:

```math
\mathrm{CoG}_{\mathrm{ch}}
=
\frac{
\sum_{j=p_1}^{p_2}f_jS(j)
}{
\sum_{j=p_1}^{p_2}S(j)
}
```

where:

- $`p_1`$ and $`p_2`$ identify the boundaries of the selected frequency interval;
- $`f_j`$ denotes the frequency associated with the j-th spectral bin;
- $`S(j)`$ denotes the spectral value used in the final peak-detection step.

The CoG complements peak frequency estimation by characterizing the overall spectral distribution within the frequency interval of interest [[3]](#ref3), [[8]](#ref8).

### Subject-Level Aggregation

Peak Frequency and CoG are initially estimated independently for each selected EEG channel.

Let $`V`$ denote the set of channels providing valid estimates and $`N_V`$ the corresponding number of channels.

Subject-level Peak Frequency is obtained as:

```math
\mathrm{PF}
=
\frac{1}{N_V}
\sum_{c\in V}\mathrm{PF}_c
```

Similarly, subject-level Center of Gravity is obtained as:

```math
\mathrm{CoG}
=
\frac{1}{N_V}
\sum_{c\in V}\mathrm{CoG}_c
```

Subject-level estimates are retained only when the number of valid channels satisfies the predefined minimum requirement.

Individualized spectral descriptors are particularly relevant to the investigation of cognitive functioning and inter-individual differences in EEG activity [[4]](#ref4), [[5]](#ref5), [[6]](#ref6), [[7]](#ref7).

### Frequency Alignment

Inter-subject differences in characteristic oscillatory frequencies, particularly the Individual Alpha Frequency (IAF), may affect the comparability of EEG spectral representations.

Conventional spectral feature extraction generally relies on predefined frequency-band intervals. However, equivalent oscillatory processes may occur at different frequencies across individuals.

Frequency-domain alignment addresses this methodological issue by adapting individual spectral representations to a common reference frequency [[9]](#ref9).

PeakFrequency supports this procedure by providing subject-specific estimates of characteristic oscillatory frequencies.

An IAF-based spectral alignment strategy can be implemented through spectral stretching, adapting the Fourier analysis window length according to the estimated individual alpha frequency:

```math
\tau_s=
L_0
\frac{f_{\mathrm{ref}}}
{f_{\alpha,s}}
```

where:

- $`\tau_s`$ denotes the subject-specific Fourier analysis window length in samples;
- $`L_0`$ denotes the reference window length in samples;
- $`f_{\alpha,s}`$ denotes the estimated Individual Alpha Frequency of subject s;
- $`f_{\mathrm{ref}}`$ denotes the common reference frequency.

For alpha-based alignment, a reference frequency of 10 Hz can be adopted.

The resulting subject-specific frequency resolution is:

```math
\Delta f_s=
\frac{f_s}{\tau_s}
```

where $`f_s`$ denotes the sampling frequency.

The corresponding reference frequency resolution is:

```math
\Delta f_0=
\frac{f_s}{L_0}
```

Consequently, the individual alpha peak and the reference frequency correspond to the same nominal spectral-bin position:

```math
\frac{f_{\alpha,s}}{\Delta f_s}
=
\frac{f_{\mathrm{ref}}}{\Delta f_0}
```

In practice, the subject-specific window length must be rounded to an integer number of samples.

The equivalent transformation of the frequency coordinates can be expressed as:

```math
f_{\mathrm{aligned}}
=
f
\frac{f_{\mathrm{ref}}}{f_{\alpha,s}}
```

This transformation maps individual alpha frequencies to a common position on the reference frequency grid.

Spectral features can subsequently be extracted using common frequency-band definitions on the aligned representation.

Frequency-domain alignment therefore provides a strategy for addressing inter-subject differences in oscillatory frequencies and supporting the identification of more comparable spectral features across individuals.

This approach complements spatial alignment methods, such as [Riemannian Co-Registration (RCoR)](../RCoR/), which address variability in the spatial structure of EEG representations.

> [!NOTE]
> PeakFrequency estimates the individual spectral peak frequencies required for frequency alignment.
>
> The adaptation of Fourier analysis parameters and the subsequent computation of aligned spectral representations are performed externally within the broader EEG processing pipeline.
>
> Frequency alignment is intended to mitigate inter-subject variability associated with differences in characteristic oscillatory frequencies. Its suitability depends on the investigated EEG features and the specific research application.

### Numerical Considerations

> [!NOTE]
> Input spectra must contain linear power values rather than decibel-transformed values.
>
> Frequency resolution is defined as `sr / t`, where `sr` is the sampling frequency and `t` is the FFT length in samples.
>
> If `DC=False`, the zero-frequency bin must not be included in the input spectrum.
>
> The selected frequency interval must contain at least seven spectral bins to support the neighborhood-based extrema detection criterion.
>
> Aperiodic component fitting requires strictly positive frequencies and spectral power values within the fitted interval.
>
> For classification applications, frequency alignment and other normalization strategies must be incorporated into the experimental protocol without introducing information leakage between training and test data.

[▲ Index](#index)

---

## API

The package provides four main computational functions.

| Function | Description |
| :--- | :--- |
| [`remove_aperiodic`](#remove_aperiodic) | Estimation and removal of the aperiodic spectral component |
| [`find_peak`](#find_peak) | Detection and selection of spectral maxima |
| [`peak_frequency`](#peak_frequency) | Multichannel spectral analysis and subject-level aggregation |
| [`reports_to_table`](#reports_to_table) | Conversion of subject-level results into a tabular representation |

### remove_aperiodic

```python
remove_aperiodic(
    spec,
    sr,
    t,
    frange,
    *,
    DC=False
)
```

Estimates the aperiodic component within a selected frequency interval and corrects the corresponding spectral values.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `spec` | Spectrum of shape `(F,)` or spectral matrix of shape `(F, C)` |
| `sr` | Sampling frequency in Hz |
| `t` | FFT length in samples |
| `frange` | Frequency interval used for aperiodic component estimation |
| `DC` | Specifies whether the zero-frequency bin is included |

#### Returns

| Output | Description |
| :--- | :--- |
| `corrected` | Spectrum containing the corrected frequency segment |
| `beta` | Estimated regression coefficients |

The regression coefficients have shape `(2,)` for a single spectrum and `(2, C)` for a multichannel spectral matrix.

### find_peak

```python
find_peak(
    spec,
    sr,
    t,
    frange,
    maxiter,
    maxmins,
    maxmaxs,
    *,
    maxType="max",
    eliminateTh=1.1,
    DC=False
)
```

Identifies spectral extrema within a selected frequency interval and selects a peak according to the specified criteria.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `spec` | Input spectrum |
| `sr` | Sampling frequency in Hz |
| `t` | FFT length in samples |
| `frange` | Frequency interval of interest |
| `maxiter` | Maximum number of detection iterations |
| `maxmins` | Maximum accepted number of local minima |
| `maxmaxs` | Maximum accepted number of local maxima |
| `maxType` | Peak-selection criterion |
| `eliminateTh` | Relative-amplitude threshold for weak-peak rejection |
| `DC` | Specifies whether the zero-frequency bin is included |

The `maxType` parameter supports the following selection criteria:

| Value | Selection criterion |
| :--- | :--- |
| `"max"` | Largest-amplitude surviving maximum |
| `"first"` | Lowest-frequency surviving maximum |
| `"last"` | Highest-frequency surviving maximum |

#### Returns

| Field | Description |
| :--- | :--- |
| `ok` | Peak-detection validity flag |
| `reason` | Diagnostic information |
| `peakHz` | Estimated peak frequency in Hz |
| `peakBin` | Zero-based index of the selected spectral bin |
| `mins` | Indices of detected local minima |
| `maxs` | Indices of detected local maxima |
| `nsmooth` | Number of detection passes, including the initial pass |
| `spectrum` | Spectrum used in the final detection pass |

When no valid peak is identified, `peakHz` and `peakBin` are returned as `None`.

### peak_frequency

```python
peak_frequency(
    S,
    sr,
    t,
    frange,
    maxiter,
    maxmins,
    maxmaxs,
    *,
    maxType="max",
    eliminateTh=1.1,
    minValidChannels=1,
    channels=None,
    DC=False
)
```

Performs multichannel spectral analysis by combining aperiodic component removal, spectral peak detection, CoG estimation, and subject-level aggregation.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `S` | Collection of subject-level spectral matrices or objects containing a `.y` matrix |
| `sr` | Sampling frequency in Hz |
| `t` | FFT length in samples |
| `frange` | Frequency interval used for fitting and peak detection |
| `maxiter` | Maximum number of detection iterations |
| `maxmins` | Maximum accepted number of local minima |
| `maxmaxs` | Maximum accepted number of local maxima |
| `maxType` | Peak-selection criterion |
| `eliminateTh` | Relative-amplitude threshold |
| `minValidChannels` | Minimum number of valid channels required for subject-level estimation |
| `channels` | Zero-based indices of selected channels; `None` selects all channels |
| `DC` | Specifies whether the zero-frequency bin is included |

#### Returns

```python
OK, PF, CoG, OKvec, reports
```

| Output | Description |
| :--- | :--- |
| `OK` | Overall validity flag |
| `PF` | Subject-level Peak Frequency estimates |
| `CoG` | Subject-level Center of Gravity estimates |
| `OKvec` | Subject-specific validity flags |
| `reports` | Diagnostic dictionaries associated with the individual subjects |

Unavailable subject-level estimates are represented by `NaN`.

### reports_to_table

```python
reports_to_table(reports)
```

Converts the subject-level reports into a pandas DataFrame.

The resulting table contains one row per subject and the following columns:

| Column | Description |
| :--- | :--- |
| `OK` | Subject-level validity |
| `PF_Hz` | Peak Frequency in Hz |
| `CoG_Hz` | Center of Gravity in Hz |

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Peak detection on simulated EEG

The [simulated EEG example](examples/simulated_eeg.py) demonstrates spectral peak identification using a reproducible synthetic signal containing colored noise and a modulated 10 Hz oscillatory component.

The example uses the following parameters:

| Parameter | Value |
| :--- | :--- |
| Sampling frequency | 128 Hz |
| FFT length | 512 samples |
| Frequency resolution | 0.25 Hz |
| Oscillatory component | 10 Hz |
| Aperiodic fitting interval | 1–45 Hz |
| Peak detection interval | 8–13 Hz |

The example illustrates aperiodic spectral component removal and peak identification within the alpha frequency range.

Run the example using:

```bash
python examples/simulated_eeg.py --plot
```

### Example 2 — Multichannel spectral analysis

The [multichannel example](examples/real_data.py) demonstrates how to apply PeakFrequency to precomputed EEG power spectra.

Input data must be provided as NumPy `.npz` files containing an array named `spectra`.

Each spectral matrix must have shape:

```text
(number of frequency bins, number of channels)
```

For example:

```python
import numpy as np

np.savez("subject01.npz", spectra=psd)
```

Here, `psd` denotes a previously computed multichannel power spectral density matrix.

Execute the example using:

```bash
python examples/real_data.py subject01.npz subject02.npz --sr 128 --nfft 512 --band 8 13
```

The script returns the estimated Peak Frequency, Center of Gravity, and validity information for each subject.

If the spectra include the zero-frequency bin, use the additional `--dc` option.

### Example 3 — IAF-based frequency alignment

The following example illustrates how the individual peak frequencies estimated using PeakFrequency can support the definition of subject-specific Fourier analysis parameters for frequency alignment.

Consider three subjects characterized by different Individual Alpha Frequencies.

| Subject | Individual Alpha Frequency |
| :--- | :---: |
| Subject 1 | 8 Hz |
| Subject 2 | 10 Hz |
| Subject 3 | 12 Hz |

Assume a common sampling frequency of 250 Hz, a reference Fourier analysis window duration of 2 seconds, and a reference alpha frequency of 10 Hz.

The corresponding subject-specific window lengths can be calculated as follows:

```python
import numpy as np

# Illustrative subject-level IAF estimates in Hz
iaf = np.array([8.0, 10.0, 12.0])

# Sampling frequency
sr = 250

# Reference window duration in seconds
reference_duration = 2.0

# Reference frequency in Hz
reference_frequency = 10.0

# Reference window length in samples
L0 = int(sr * reference_duration)

# Subject-specific window lengths
window_lengths = np.rint(
    L0 * reference_frequency / iaf
).astype(int)

# Subject-specific frequency resolutions
frequency_resolutions = sr / window_lengths

for i in range(len(iaf)):
    print(
        f"Subject {i + 1}: "
        f"IAF = {iaf[i]:.2f} Hz, "
        f"Window = {window_lengths[i]} samples, "
        f"Resolution = "
        f"{frequency_resolutions[i]:.4f} Hz"
    )
```

The resulting window lengths and frequency resolutions are:

| Subject | IAF (Hz) | Window length (samples) | Frequency resolution (Hz) |
| :--- | :---: | :---: | :---: |
| Subject 1 | 8 | 625 | 0.4000 |
| Subject 2 | 10 | 500 | 0.5000 |
| Subject 3 | 12 | 417 | 0.5995 |

The individual alpha peaks consequently correspond to approximately the same spectral-bin position.

In the reference frequency grid, this position corresponds to 10 Hz.

The subject-specific window lengths can be used for subsequent spectral estimation, assuming that the FFT length is set consistently with the adapted analysis window.

The example illustrates the role of PeakFrequency as a component of a broader frequency-domain normalization strategy.

In practical applications, the illustrative IAF values are replaced by subject-level estimates obtained using the `peak_frequency` function.

> [!NOTE]
> The first two examples require power spectral density representations rather than raw EEG signals as direct input to the PeakFrequency functions.
>
> Spectra supplied together to PeakFrequency must share the same sampling frequency, FFT length, and zero-frequency convention.
>
> The third example illustrates an external frequency-alignment procedure based on estimated peak frequencies. It is not a separate function implemented in the PeakFrequency package.
>
> The original EEG dataset associated with the Julia implementation is not distributed with this Python package. Numerical equivalence between the Python and Julia implementations has not yet been established.

[▲ Index](#index)

---

## About the Authors

The original PeakFrequency methodology and software implementation were developed by:

- **[Lucrezia Di Marino](https://www.researchgate.net/profile/Lucrezia-Di-Marino-2)** — University of Naples Federico II, Italy.
- **[Marco Congedo](https://sites.google.com/site/marcocongedo)** — CNRS, GIPSA-lab, Université Grenoble Alpes, France.

The scientific contribution associated with the INTENSE Project is reported in the [References](#references) section.

Additional information about the original implementation is available in the [PeakFrequency.jl repository](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE).

[▲ Index](#index)

---

## Acknowledgment

This work was developed within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, financially supported by the Italian Ministry of Enterprises and Made in Italy (MIMIT), formerly the Italian Ministry of Economic Development (MISE), within the framework of the *Accordi per l'Innovazione* funding programme.

PeakFrequency contributes to the project research activities focused on **software for generalization in biosignal classification**, supporting inter-subject frequency alignment through the estimation of characteristic EEG oscillatory frequencies.

The Python implementation is based on the original PeakFrequency.jl methodology and preserves its software attribution, including the smoothing conventions of [FourierAnalysis.jl](https://github.com/Marco-Congedo/FourierAnalysis.jl).

Further information about the project, its research objectives, and institutional partners is available in the main repository.

<div align="center">

<a href="../">
<img src="../assets/logos/intense.png" width="120" alt="INTENSE logo">
</a>

**[INTENSE Biosignal Processing Toolkit](../)**

</div>

[▲ Index](#index)

---

## Contribute

Scientific discussions, methodological suggestions, and software contributions are welcome.

Users are encouraged to report issues, propose improvements, and provide reproducible examples through the [GitHub Issues](https://github.com/Lucreziadimarino/INTENSE/issues) section of the INTENSE repository.

When reporting an issue, please specify the software environment, input spectral representation, algorithm parameters, and a minimal reproducible example whenever possible.

[▲ Index](#index)

---

## References

### INTENSE Project Publications

- Di Marino, L., Moccaldi, N., Fiore, G., Congedo, M., & Arpaia, P. (2026). **Improving the accuracy in EEG Spectral Peak Identification: A Julia open-source package.** 2026 IEEE International Conference on Metrology for eXtended Reality, Artificial Intelligence and Neural Engineering (MetroXRAINE).

### Methodological References

<a name="ref1"></a>
**[1]** Dickinson, A., DiStefano, C., Senturk, D., & Jeste, S. S. (2018). Peak alpha frequency is a neural marker of cognitive function across the autism spectrum. *European Journal of Neuroscience*, 47(6), 643–651.

<a name="ref2"></a>
**[2]** Gyurkovics, M., Clements, G. M., Low, K. A., Fabiani, M., & Gratton, G. (2021). The impact of 1/f activity and baseline correction on the results and interpretation of time-frequency analyses of EEG/MEG data: A cautionary tale. *NeuroImage*, 237, 118192.

<a name="ref3"></a>
**[3]** Corcoran, A. W., Alday, P. M., Schlesewsky, M., & Bornkessel-Schlesewsky, I. (2018). Toward a reliable, automated method of individual alpha frequency (IAF) quantification. *Psychophysiology*, 55(7), e13064.

<a name="ref4"></a>
**[4]** Angelakis, E., Lubar, J. F., Stathopoulou, S., & Kounios, J. (2004). Peak alpha frequency: an electroencephalographic measure of cognitive preparedness. *Clinical Neurophysiology*, 115(4), 887–897.

<a name="ref5"></a>
**[5]** Smit, C. M., Wright, M. J., Hansell, N. K., Geffen, G. M., & Martin, N. G. (2006). Genetic variation of individual alpha frequency (IAF) and alpha power in a large adolescent twin sample. *International Journal of Psychophysiology*, 61(2), 235–243.

<a name="ref6"></a>
**[6]** Di Flumeri, G., Aricò, P., Borghini, G., Sciaraffa, N., Di Florio, A., & Babiloni, F. (2019). The dry revolution: Evaluation of three different EEG dry electrode types in terms of signal spectral features, mental states classification and usability. *Sensors*, 19(6), 1365.

<a name="ref7"></a>
**[7]** Chiang, A. K. I., Rennie, C. J., Robinson, P. A., Van Albada, S. J., & Kerr, C. C. (2011). Age trends and sex differences of alpha rhythms including split alpha peaks. *Clinical Neurophysiology*, 122(8), 1505–1517.

<a name="ref8"></a>
**[8]** Klimesch, W. (1999). EEG alpha and theta oscillations reflect cognitive and memory performance: a review and analysis. *Brain Research Reviews*, 29(2–3), 169–195.

<a name="ref9"></a>
**[9]** Doppelmayr, M., Klimesch, W., Pachinger, T., & Ripper, B. (1998). Individual differences in brain dynamics: Important implications for the calculation of event-related band power. *Biological Cybernetics*, 79, 49–57.

[▲ Index](#index)

---

## License

This software is released under the [MIT License](../LICENSE).

The original copyright notices and software attribution must be preserved in accordance with the license terms.

---

<div align="center">

<img src="../assets/logos/intense.png" width="100" alt="INTENSE logo">

**INTENSE**

*INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation*

<sub>Research · Signal Processing · Neurophysiology · Rehabilitation</sub>

<br>

**[Back to Index ↑](#index)** · **[Main Repository →](../)**

</div>
