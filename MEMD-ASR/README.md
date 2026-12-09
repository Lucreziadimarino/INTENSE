
<div align="center">

<img src="../assets/logos/intense.png" width="150" alt="INTENSE logo">

# MEMD-ASR — Multivariate Empirical Mode Decomposition and Artifact Subspace Reconstruction

**Artifact correction in low-density EEG recordings through multivariate signal decomposition and subspace reconstruction**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](../)

</div>

---

## Overview

Multivariate Empirical Mode Decomposition combined with Artifact Subspace Reconstruction (MEMD-ASR) is a hybrid computational methodology for artifact correction in electroencephalographic (EEG) recordings, with particular relevance to low-density EEG systems.

EEG signals acquired using wearable and portable devices are frequently affected by ocular, muscular, and movement-related artifacts, which may compromise the reliability of subsequent neurophysiological analyses.

The limited number of available electrodes may reduce the effectiveness of conventional multichannel artifact correction techniques.

MEMD-ASR addresses this methodological challenge by combining data-driven multivariate signal decomposition with covariance-based artifact subspace reconstruction.

The methodology exploits the decomposition of multichannel EEG signals into intrinsic mode functions (IMFs), followed by amplitude-based IMF grouping, calibration of reference covariance statistics, attenuation of anomalous components, and reconstruction of the corrected EEG signals.

Within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, MEMD-ASR contributes to the development of **software for biosignal processing and classification on portable devices**.

This research activity focuses on the development of software applications for artifact removal from biosignals acquired using low-channel-count devices and for biosignal classification with limited processing latency, supporting diagnostic and rehabilitation applications.

MEMD-ASR contributes to this objective through artifact correction in low-density EEG recordings, supporting the extraction of reliable neurophysiological information.

The methodology complements automatic artifact detection approaches such as the [Improved Riemannian Potato Field (iRPF)](../iRPF/), which identifies potentially contaminated EEG epochs and provides quantitative signal quality information.

The Python implementation provides an offline computational workflow for EEG artifact correction, signal reconstruction, and inspection of temporal and spectral signal characteristics.

Additional theoretical background is provided in the [original methodological publication by Arpaia et al.](https://doi.org/10.1109/JSEN.2023.3307444).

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

Python 3.10 or later is recommended.

Clone the INTENSE repository:

```bash
git clone https://github.com/Lucreziadimarino/INTENSE.git
cd INTENSE/MEMD-ASR
```

Install the required dependencies:

```bash
python -m pip install numpy scipy matplotlib pyedflib
```

### Dependencies

| Package | Purpose |
| :--- | :--- |
| NumPy | Numerical computations, array operations, and matrix decomposition |
| SciPy | Signal filtering, spectral estimation, interpolation, and MAT-file reading |
| Matplotlib | Visualization of reference, contaminated, and reconstructed EEG signals |
| pyEDFlib | Reading and writing EEG recordings in EDF/EDF+ format |

### Importing the package

The Python implementation is organized into reusable computational modules rather than a standalone installable package.

The principal functions are distributed across the following modules:

| Module | Purpose |
| :--- | :--- |
| [`MEMD_ASR_all_functions_matlablike_.py`](MEMD_ASR_all_functions_matlablike_.py) | Multivariate decomposition, IMF grouping, MEMD-ASR reconstruction, and signal comparison |
| [`ASR_functions_.py`](ASR_functions_.py) | ASR reference calibration and component attenuation |
| [`EDF_io_utils_.py`](EDF_io_utils_.py) | EDF/EDF+ input and output and artifact annotation loading |
| [`MAIN_MEMD_pipeline_matlablike_.py`](MAIN_MEMD_pipeline_matlablike_.py) | High-level EEG processing workflow |

The EDF utilities and standalone ASR functions can be imported directly:

```python
from EDF_io_utils_ import (
    read_edf_pyedflib,
    write_edf_pyedflib,
    load_artifact_positions
)

from ASR_functions_ import (
    ASRState,
    asr_calibrate,
    asr_process
)
```

The MEMD-ASR computational module provides the following functions:

```python
from MEMD_ASR_all_functions_matlablike_ import (
    namemd,
    memd_asr,
    eval_metrics,
    eval_metrics_over_epochs
)
```

> [!IMPORTANT]
> The current Python scripts retain internal module names inherited from the original development environment.
>
> Before executing the complete workflow, ensure that the imported module names resolve to the corresponding Python implementations and that the input and output directories are correctly configured.
>
> The Python workflow does not require MATLAB. MAT files containing numerical data or artifact annotations are read through SciPy.

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

EEG recordings consist of a combination of cerebral electrical activity and potentially interfering physiological and non-physiological contributions.

Artifact correction aims to attenuate contaminating signal components while preserving the neurophysiological information relevant to the investigated phenomenon.

In low-density EEG recordings, the limited number of spatial observations may constrain the applicability of conventional source separation approaches.

MEMD-ASR addresses this limitation by combining two complementary computational principles:

- **Multivariate Empirical Mode Decomposition (MEMD):** adaptive decomposition of multichannel signals into oscillatory components associated with different temporal scales.
- **Artifact Subspace Reconstruction (ASR):** calibration-based identification and attenuation of signal components exhibiting excessive variance relative to reference EEG activity.

The combination of these approaches enables artifact correction within an expanded multivariate representation obtained from the original EEG channels.

The methodological foundations of MEMD are described in [[1]](#ref1).

### Notation

Let

```math
X\in\mathbb{R}^{N\times C}
```

denote a multichannel EEG recording, where:

- $`N`$ denotes the number of temporal samples;
- $`C`$ denotes the number of EEG channels;
- $`f_s`$ denotes the sampling frequency in Hz.

At each temporal sample, the multichannel EEG observation is represented as:

```math
\mathbf{x}(t)=
\begin{bmatrix}
x_1(t)\\
x_2(t)\\
\vdots\\
x_C(t)
\end{bmatrix}
```

Conceptually, the contaminated EEG observation can be expressed as:

```math
\mathbf{x}(t)=
\mathbf{s}(t)+\mathbf{a}(t)
```

where:

- $`\mathbf{s}(t)`$ denotes the underlying cerebral signal contribution;
- $`\mathbf{a}(t)`$ denotes the contaminating artifact contribution.

The objective of artifact correction is to estimate a reconstructed signal:

```math
\widehat{\mathbf{s}}(t)
```

in which the influence of artifact contributions is reduced.

### Multivariate Empirical Mode Decomposition

Empirical Mode Decomposition (EMD) is a data-driven approach for the analysis of nonlinear and non-stationary signals.

Unlike conventional decomposition techniques based on predefined basis functions, EMD derives its oscillatory components directly from the temporal structure of the analyzed signal.

The multivariate extension enables the joint decomposition of multiple signals [[1]](#ref1).

For a multichannel EEG recording, MEMD produces a collection of multivariate intrinsic mode functions:

```math
\mathbf{x}(t)=
\sum_{m=1}^{M}
\mathbf{i}_m(t)+\mathbf{r}(t)
```

where:

- $`M`$ denotes the number of extracted intrinsic mode functions;
- $`\mathbf{i}_m(t)`$ denotes the m-th multivariate intrinsic mode function;
- $`\mathbf{r}(t)`$ denotes the residual signal.

Each multivariate intrinsic mode function contains one component for each original EEG channel.

```math
\mathbf{i}_m(t)=
\begin{bmatrix}
i_{1m}(t)\\
i_{2m}(t)\\
\vdots\\
i_{Cm}(t)
\end{bmatrix}
```

The joint decomposition provides corresponding oscillatory modes across the original EEG channels.

### Multivariate Sifting

The multivariate local mean is estimated through projections of the signal onto a collection of direction vectors.

Let

```math
\mathbf{v}_d\in\mathbb{R}^{C},
\qquad
\|\mathbf{v}_d\|_2=1
```

denote a unit direction vector.

The corresponding scalar projection is:

```math
p_d(t)=
\mathbf{v}_d^{\mathsf T}\mathbf{x}(t)
```

Local extrema are identified from the projected signal.

The associated temporal positions are used to construct multichannel envelopes through interpolation.

The local mean is estimated by averaging the envelopes associated with the selected projection directions:

```math
\mathbf{m}(t)=
\frac{1}{D}
\sum_{d=1}^{D}\mathbf{e}_d(t)
```

where:

- $`D`$ denotes the number of contributing projection directions;
- $`\mathbf{e}_d(t)`$ denotes the multivariate envelope estimate associated with direction d.

During the sifting procedure, the local mean is iteratively subtracted:

```math
\mathbf{h}^{(r+1)}(t)=
\mathbf{h}^{(r)}(t)-\mathbf{m}^{(r)}(t)
```

The procedure continues until the stopping criterion is satisfied or the maximum number of sifting iterations is reached.

The extracted component is subsequently subtracted from the residual signal, allowing the identification of additional oscillatory modes.

The provided Python implementation adopts a simplified deterministic MEMD procedure based on Hammersley-type direction sampling, cubic-spline interpolation, and a relative envelope-norm stopping criterion.

The residual is included as the final component of the returned decomposition.

### Calibration-Based IMF Grouping

Following multivariate decomposition, IMF grouping is performed using amplitude-related information estimated from a reference calibration interval.

Let

```math
\mathcal{I}_{\mathrm{cal}}
```

denote the set of temporal samples associated with the reference EEG recording.

For channel c, the reference amplitude range is defined as:

```math
R_c=
Q_{0.90}
\left(
x_c(\mathcal{I}_{\mathrm{cal}})
\right)
-
Q_{0.10}
\left(
x_c(\mathcal{I}_{\mathrm{cal}})
\right)
```

where $`Q_p`$ denotes the quantile associated with probability p.

Similarly, the calibration amplitude range associated with IMF m and channel c is:

```math
R_{c,m}=
Q_{0.90}
\left(
i_{c,m}(\mathcal{I}_{\mathrm{cal}})
\right)
-
Q_{0.10}
\left(
i_{c,m}(\mathcal{I}_{\mathrm{cal}})
\right)
```

A mode satisfies the low-amplitude grouping criterion when:

```math
R_{c,m}<0.1R_c
```

The grouping decision is shared across channels.

Specifically, a mode is selected for grouping when the criterion is satisfied for at least one EEG channel.

The set of selected modes can therefore be expressed as:

```math
\mathcal{G}=
\left\{
m:
\exists c,\ R_{c,m}<0.1R_c
\right\}
```

The implementation additionally includes the remaining mode with the smallest mean calibration amplitude range, when such a mode is available.

The grouped component for channel c is obtained as:

```math
g_c(t)=
\sum_{m\in\mathcal{G}}
i_{c,m}(t)
```

The remaining components are retained separately.

This procedure reduces the number of decomposition components while maintaining a common grouping structure across EEG channels.

The grouping operation does not itself constitute artifact removal.

### Expanded Multivariate Representation

Following IMF grouping, the retained and grouped components are arranged into an expanded signal representation.

Let $`K`$ denote the number of components retained for each EEG channel after grouping.

For channel c, the resulting component representation is:

```math
Z_c\in\mathbb{R}^{K\times N}
```

The components associated with the different EEG channels are concatenated along the component dimension:

```math
Z=
\begin{bmatrix}
Z_1\\
Z_2\\
\vdots\\
Z_C
\end{bmatrix}
\in\mathbb{R}^{CK\times N}
```

This representation provides additional component dimensions derived from the temporal structure of the original EEG signals.

The expanded representation does not introduce additional independent physical measurements.

ASR is subsequently applied to this expanded component space.

### Artifact Subspace Reconstruction

Artifact Subspace Reconstruction is based on the identification of signal components whose statistical characteristics deviate from those estimated during a reference calibration interval.

The calibration stage establishes reference covariance information and component-specific thresholds.

The processing stage identifies components exhibiting excessive variance and attenuates their contribution to the reconstructed signal.

The following formulation describes the ASR implementation called by the MEMD-ASR wrapper.

### ASR Reference Calibration

The reference component signals are divided into overlapping temporal windows.

For the centered data matrix associated with calibration window j:

```math
\widetilde{Z}_j\in
\mathbb{R}^{P\times L}
```

where $`P=CK`$ and $`L`$ is the window length, the covariance matrix is:

```math
C_j=
\frac{1}{L}
\widetilde{Z}_j
\widetilde{Z}_j^{\mathsf T}
```

A robust reference covariance matrix is estimated using the geometric median under the Frobenius norm:

```math
C_{\mathrm{ref}}=
\arg\min_C
\sum_{j=1}^{J}
\|C-C_j\|_F
```

where $`J`$ denotes the number of calibration windows.

The geometric median is approximated using an iterative Weiszfeld procedure.

The reference covariance matrix is decomposed as:

```math
C_{\mathrm{ref}}=
U\Lambda U^{\mathsf T}
```

where:

```math
U^{\mathsf T}U=I
```

and

```math
\Lambda=
\mathrm{diag}
(\lambda_1,\lambda_2,\ldots,\lambda_P)
```

The columns of $`U`$ define the reference component basis.

### Component-Variance Threshold Estimation

The calibration covariance matrices are projected onto the reference eigenvector basis:

```math
B_j=
U^{\mathsf T}C_jU
```

The variance associated with component p and calibration window j is:

```math
v_{p,j}=[B_j]_{pp}
```

The logarithmic variance is:

```math
\ell_{p,j}=\log(v_{p,j})
```

Robust location and dispersion estimates are obtained as:

```math
\mu_p=
\mathrm{median}_j(\ell_{p,j})
```

```math
\sigma_p=
1.4826\,
\mathrm{median}_j
\left(
|\ell_{p,j}-\mu_p|
\right)
```

The component-specific variance threshold is defined as:

```math
T_p=
\exp(\mu_p+k\sigma_p)
```

where $`k`$ denotes the ASR cutoff parameter.

Smaller cutoff values generally result in more restrictive thresholds, whereas larger values permit greater deviations from the calibration distribution.

The selection of ASR parameters is particularly relevant to artifact correction in low-density EEG recordings, as discussed in the associated INTENSE Project publications.

### Component Attenuation

During ASR processing, the covariance structure of each signal window is compared with the reference model.

The window covariance is projected onto the reference basis:

```math
B_j=
U^{\mathsf T}C_jU
```

The corresponding component variances are obtained from its diagonal elements.

The provided implementation applies temporal smoothing to the component variance estimates.

```math
\widetilde{v}_{p,j}=
\alpha\widetilde{v}_{p,j-1}
+
(1-\alpha)v_{p,j}
```

The current implementation uses:

```math
\alpha=0.25
```

The processing thresholds are obtained through an additional scaling of the calibration thresholds:

```math
T_p^{\mathrm{proc}}=0.72T_p
```

Components satisfying

```math
\widetilde{v}_{p,j}>
T_p^{\mathrm{proc}}
```

are candidates for attenuation.

For selected components, the attenuation gain is defined as:

```math
g_{p,j}=
\sqrt{
\max
\left(
0.02,
\min
\left(
1,
\frac{
T_p^{\mathrm{proc}}
}{
\widetilde{v}_{p,j}
}
\right)
\right)
}
```

Components not selected for attenuation retain unit gain.

The number of attenuated components can be limited through the `maxdims` parameter.

For a signal window $`Z_j`$, the reconstructed component representation can be expressed as:

```math
\widehat{Z}_j=
UD_jU^{\mathsf T}Z_j
```

where:

```math
D_j=
\mathrm{diag}
(g_{1,j},g_{2,j},\ldots,g_{P,j})
```

The attenuation procedure reduces the contribution of components exhibiting excessive variance relative to the calibration model.

### Overlap-Add Reconstruction

Successive reconstructed windows are combined using weighted overlap-add synthesis.

Let $`w_j(t)`$ denote the temporal weighting function associated with window j.

The reconstructed component signal is obtained as:

```math
\widehat{\mathbf{z}}(t)=
\frac{
\sum_j w_j(t)
\widehat{\mathbf{z}}_j(t)
}{
\sum_j w_j(t)
}
```

where the denominator is nonzero.

The provided implementation uses Hann window weighting to blend overlapping reconstructed segments.

This procedure is intended to reduce abrupt transitions between neighboring processing windows.

### EEG Signal Reconstruction

Following ASR processing, the expanded component representation is separated into the groups associated with the original EEG channels.

For each channel, the reconstructed EEG signal is obtained by summing its corrected decomposition components:

```math
\widehat{x}_c(t)=
\sum_{m=1}^{K}
\widehat{z}_{c,m}(t)
```

The complete reconstructed EEG representation is:

```math
\widehat{X}\in
\mathbb{R}^{N\times C}
```

The original number of EEG channels is therefore restored.

Unlike artifact rejection approaches, which identify or exclude potentially contaminated epochs, MEMD-ASR modifies the signal representation through component attenuation and reconstruction.

### Temporal Alignment

The high-level processing workflow includes temporal alignment of the reference, contaminated, and reconstructed EEG recordings.

Following the initial trimming procedure, residual temporal discrepancies are estimated using normalized cross-correlation.

For two mean-centered signals x and y, the normalized correlation associated with lag l can be expressed as:

```math
\rho(l)=
\frac{
\sum_{t\in\mathcal{I}_l}
x(t)y(t+l)
}{
\sqrt{
\sum_{t\in\mathcal{I}_l}x^2(t)
}
\sqrt{
\sum_{t\in\mathcal{I}_l}y^2(t+l)
}
}
```

where $`\mathcal{I}_l`$ denotes the overlapping temporal support associated with lag l.

The estimated residual lag is obtained as:

```math
\widehat{l}=
\arg\max_l\rho(l)
```

The compared signals are subsequently shifted and trimmed to a common temporal support.

This procedure belongs to the provided offline comparison workflow and is distinct from the MEMD-ASR artifact correction principle.

### Temporal and Spectral Signal Comparison

The implementation provides numerical descriptors for comparing contaminated and reconstructed EEG signals with a reference recording.

Let:

- $`x_{r,c}(t)`$ denote the reference signal;
- $`x_{a,c}(t)`$ denote the contaminated signal;
- $`x_{d,c}(t)`$ denote the reconstructed signal.

For a generic signal $`x_c(t)`$, the Root Mean Square Error (RMSE) relative to the reference is:

```math
\mathrm{RMSE}_c=
\sqrt{
\frac{1}{N}
\sum_{t=1}^{N}
\left[
x_c(t)-x_{r,c}(t)
\right]^2
}
```

The Relative Root Mean Square Error (RRMSE) is:

```math
\mathrm{RRMSE}_c=
\sqrt{
\frac{
\sum_{t=1}^{N}
\left[
x_c(t)-x_{r,c}(t)
\right]^2
}{
\sum_{t=1}^{N}x_{r,c}^2(t)
}
}
```

The RRMSE provides a dimensionless measure of discrepancy relative to the energy of the reference signal.

Power Spectral Density (PSD) representations are estimated using Welch's method [[2]](#ref2).

Let $`P_c(f)`$ and $`P_{r,c}(f)`$ denote the PSD of the investigated and reference signals, respectively.

The Log-Spectral Distance (LSD) within a frequency interval containing F spectral bins is:

```math
\mathrm{LSD}_c=
\sqrt{
\frac{1}{F}
\sum_{j=1}^{F}
\left[
10\log_{10}
\left(
\frac{
P_c(f_j)+\varepsilon
}{
P_{r,c}(f_j)+\varepsilon
}
\right)
\right]^2
}
```

where $`\varepsilon`$ is a small positive numerical constant.

The implementation also provides frequency-band-specific spectral discrepancy measures, including Relative Mean Absolute Error (RMAE).

The frequency intervals defined in the current implementation are:

| Frequency band | Frequency interval (Hz) |
| :--- | :---: |
| Delta | 0.5–4 |
| Theta | 4–8 |
| Alpha | 8–12 |
| Beta | 12–30 |
| Gamma | 30–48.5 |

The comparison workflow supports separate analyses of annotated artifact intervals and their complementary signal intervals.

These numerical descriptors quantify differences relative to the selected reference recording and should not be interpreted as direct measurements of artifact-free cerebral activity unless an appropriate ground-truth reference is available.

### Artifact Management in Portable EEG Systems

The MEMD-ASR methodology is particularly relevant to wearable and low-density EEG applications, where the limited number of electrodes may constrain conventional artifact correction strategies.

The decomposition stage provides an expanded representation of the recorded signals, enabling subsequent covariance-based component processing.

Following artifact attenuation, the processed components are recombined to obtain reconstructed EEG signals with the original number of channels.

This approach complements [Improved Riemannian Potato Field (iRPF)](../iRPF/), which addresses EEG artifact detection and signal quality assessment.

The two methodologies provide complementary computational tools:

- iRPF identifies potentially contaminated EEG epochs.
- MEMD-ASR attenuates artifact contributions through signal decomposition and reconstruction.

Both methods contribute to the INTENSE research activity dedicated to biosignal processing and classification on portable devices.

### Numerical Considerations

> [!NOTE]
> The MEMD-ASR wrapper expects EEG signals in samples-by-channels format.
>
> The ASR and EDF utility functions conventionally operate on channels-by-samples arrays.
>
> Reference and contaminated recordings must have consistent channel configurations, channel ordering, sampling frequencies, and physical units.
>
> The reference calibration interval should contain representative EEG activity with limited artifact contamination.
>
> MEMD produces data-dependent components; individual IMFs should not automatically be interpreted as independent physiological sources or conventional EEG frequency bands.
>
> The Python implementation uses simplified MEMD and ASR procedures and is not assumed to be numerically identical to other implementations.
>
> The documented workflow is intended for offline processing. Execution on portable hardware and real-time operation are not established by the current software implementation.
>
> For classification applications, calibration and preprocessing must be integrated into the experimental protocol without introducing information leakage between training and test data.

[▲ Index](#index)

---

## API

The Python implementation provides computational functions for multivariate decomposition, artifact correction, signal comparison, and EEG data input and output.

| Function or class | Description |
| :--- | :--- |
| [`namemd`](#namemd) | Joint multivariate empirical mode decomposition |
| [`memd_asr`](#memd_asr) | IMF grouping, ASR processing, and EEG signal reconstruction |
| [`asr_calibrate`](#asr_calibrate) | Estimation of reference covariance statistics and variance thresholds |
| [`asr_process`](#asr_process) | Component attenuation and weighted signal reconstruction |
| [`ASRState`](#asrstate) | Data structure containing ASR calibration parameters |
| [`eval_metrics`](#eval_metrics) | Temporal and spectral signal comparison |
| [`eval_metrics_over_epochs`](#eval_metrics_over_epochs) | Aggregation of epoch-level comparison measures |
| [`read_edf_pyedflib`](#read_edf_pyedflib) | Reading of EDF/EDF+ recordings |
| [`write_edf_pyedflib`](#write_edf_pyedflib) | Export of reconstructed EEG signals |
| [`load_artifact_positions`](#load_artifact_positions) | Loading of artifact annotations from MAT files |

### namemd

```python
namemd(
    x,
    ndir=64,
    stop_tol=0.075,
    max_sift=200,
    max_imfs=100
)
```

Performs a simplified deterministic multivariate empirical mode decomposition.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `x` | Multichannel signal, conventionally shaped `(N, C)` |
| `ndir` | Number of projection directions |
| `stop_tol` | Relative envelope-norm stopping tolerance |
| `max_sift` | Maximum number of sifting iterations per IMF |
| `max_imfs` | Maximum number of extracted IMFs before appending the residual |

#### Returns

| Output | Description |
| :--- | :--- |
| `imfs` | List containing one decomposition array per EEG channel |

Each returned array has shape:

```text
(number of components, number of samples)
```

The final component corresponds to the residual signal.

### memd_asr

```python
memd_asr(
    signal,
    cal_int,
    k,
    samp_r,
    w=0.5
)
```

Performs the combined MEMD-ASR artifact correction procedure.

The function combines boundary extension, multivariate decomposition, calibration-based IMF grouping, ASR processing, and reconstruction of the original EEG channels.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `signal` | Multichannel EEG matrix with shape `(N, C)` |
| `cal_int` | Sample indices identifying the calibration interval |
| `k` | ASR cutoff parameter |
| `samp_r` | Sampling frequency in Hz |
| `w` | ASR processing window duration in seconds |

The function supports one-based calibration indices inherited from the original workflow.

For unambiguous indexing, use a one-based calibration sequence as in the main pipeline.

#### Returns

```python
(
    cleaned_signal,
    latency_memd,
    latency_cal_asr,
    latency_rec_asr
)
```

| Output | Description |
| :--- | :--- |
| `cleaned_signal` | Reconstructed EEG signal with shape `(N, C)` |
| `latency_memd` | Elapsed time associated with decomposition and IMF grouping |
| `latency_cal_asr` | Elapsed time associated with ASR calibration |
| `latency_rec_asr` | Elapsed time associated with ASR processing and reconstruction |

The reported elapsed times are expressed in seconds and depend on the input data and computing environment.

They should not be interpreted directly as real-time acquisition-to-output latency.

### asr_calibrate

The ASR calibration function used by the external ASR module is defined as:

```python
asr_calibrate(
    X,
    srate,
    cutoff=5.0,
    window_len=0.5,
    window_overlap=0.66
)
```

Estimates robust reference covariance statistics and component-specific variance thresholds from the calibration data.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `X` | Reference signal with shape `(C, N)` |
| `srate` | Sampling frequency in Hz |
| `cutoff` | ASR threshold scaling parameter |
| `window_len` | Calibration window duration in seconds |
| `window_overlap` | Fractional overlap between calibration windows |

#### Returns

| Output | Description |
| :--- | :--- |
| `state` | `ASRState` object containing the estimated calibration parameters |

### asr_process

```python
asr_process(
    X,
    srate,
    state,
    window_len=0.5,
    lookahead=0.25,
    stepsize=32,
    maxdims=None
)
```

Applies calibration-based component attenuation to the supplied multivariate signal.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `X` | Multivariate signal with shape `(C, N)` |
| `srate` | Sampling frequency in Hz |
| `state` | Reference calibration parameters |
| `window_len` | Processing window duration in seconds |
| `lookahead` | Parameter retained in the function interface |
| `stepsize` | Processing window advance in samples |
| `maxdims` | Maximum number of components selected for attenuation |

The current implementation uses covariance-based variance estimation, temporal smoothing, component-specific attenuation gains, and Hann-weighted overlap-add reconstruction.

#### Returns

| Output | Description |
| :--- | :--- |
| `cleaned` | Reconstructed multivariate signal with shape `(C, N)` |

### ASRState

The calibration state defined in `ASR_functions_.py` contains the reference information required by the ASR processing stage.

| Field | Description |
| :--- | :--- |
| `M` | Reference orthogonal eigenvector basis |
| `T` | Component-specific variance thresholds |
| `srate` | Calibration sampling frequency |
| `window_len` | Calibration window duration |
| `window_overlap` | Calibration window overlap fraction |

### eval_metrics

```python
eval_metrics(
    artifact,
    denoised,
    reference,
    Fs,
    Band=(1, 45),
    WelchWin=0.5,
    WelchOverlap=50.0,
    MinLength="shortest"
)
```

Computes temporal and spectral discrepancy measures for contaminated and reconstructed EEG signals relative to a reference recording.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `artifact` | Contaminated EEG signal with shape `(C, N)` |
| `denoised` | Reconstructed EEG signal with shape `(C, N)` |
| `reference` | Reference EEG signal with shape `(C, N)` |
| `Fs` | Sampling frequency in Hz |
| `Band` | Frequency interval for broad-band spectral comparison |
| `WelchWin` | Welch window duration in seconds |
| `WelchOverlap` | Welch window overlap expressed as a percentage |
| `MinLength` | Common number of samples used for comparison |

#### Returns

A dictionary containing temporal and spectral comparison measures, including RMSE, RRMSE, log-spectral distance, and frequency-band-specific errors.

The measures describe the signal discrepancy before and after artifact correction.

### eval_metrics_over_epochs

```python
eval_metrics_over_epochs(
    contaminated_epochs,
    cleaned_epochs,
    reference_epochs,
    Fs
)
```

Computes and aggregates temporal and spectral comparison measures across corresponding EEG epochs.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `contaminated_epochs` | Collection of contaminated EEG epochs |
| `cleaned_epochs` | Collection of reconstructed EEG epochs |
| `reference_epochs` | Collection of reference EEG epochs |
| `Fs` | Sampling frequency in Hz |

Each epoch is represented as a numerical array with shape:

```text
(number of channels, number of samples)
```

#### Returns

A dictionary containing epoch-level comparison results and their aggregated statistics.

### read_edf_pyedflib

```python
read_edf_pyedflib(path)
```

Reads multichannel EEG recordings in EDF or EDF+ format.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `path` | Path to the input EDF recording |

#### Returns

```python
data, fs, channel_names
```

| Output | Description |
| :--- | :--- |
| `data` | EEG signal with shape `(C, N)` |
| `fs` | Sampling frequency in Hz |
| `channel_names` | List of EEG channel labels |

### write_edf_pyedflib

```python
write_edf_pyedflib(
    path,
    data,
    fs,
    ch_names
)
```

Exports a multichannel EEG signal in EDF+ format.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `path` | Path to the output EDF recording |
| `data` | EEG signal with shape `(C, N)` |
| `fs` | Sampling frequency in Hz |
| `ch_names` | EEG channel labels |

The function writes the supplied signal using the channel metadata required by the EDF+ output format.

The current implementation assigns microvolts as the physical signal unit.

### load_artifact_positions

```python
load_artifact_positions(mat_path)
```

Loads artifact interval annotations from a MAT data file.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `mat_path` | Path to the MAT file containing artifact annotations |

#### Returns

| Output | Description |
| :--- | :--- |
| `pos` | Integer array containing artifact start and end sample indices |

The expected output shape is:

```text
(number of artifact intervals, 2)
```

The returned sample indices follow the one-based convention of the original annotation files.

Artifact annotations are used by the comparison workflow and are not required as direct inputs to the MEMD-ASR reconstruction function.

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Loading EEG recordings

The provided implementation supports EEG recordings stored in EDF/EDF+ format.

An example dataset is available in:

[`MEMD-ASR-Data_And_Results/Data/Sub1`](MEMD-ASR-Data_And_Results/Data/Sub1/)

The corresponding input files include:

| File | Description |
| :--- | :--- |
| `rest_data_filt_resamp250.edf` | Reference resting-state EEG recording |
| `contaminated_data_filt_resamp250.edf` | Contaminated EEG recording |
| `artifact_info.mat` | Artifact interval annotations |
| `cal_int.mat` | Calibration interval information |

The following example illustrates how to load the reference and contaminated EEG recordings:

```python
from pathlib import Path

from EDF_io_utils_ import read_edf_pyedflib

data_dir = Path(
    "MEMD-ASR-Data_And_Results/Data/Sub1"
)

reference, fs, channels = read_edf_pyedflib(
    str(data_dir / "rest_data_filt_resamp250.edf")
)

contaminated, fs_cont, channels_cont = (
    read_edf_pyedflib(
        str(
            data_dir /
            "contaminated_data_filt_resamp250.edf"
        )
    )
)

print("Reference shape:", reference.shape)
print("Contaminated shape:", contaminated.shape)
print("Sampling frequency:", fs)
print("Channels:", channels)
```

The returned EEG arrays contain channels along rows and temporal samples along columns.

Before combining the recordings, verify their acquisition configurations:

```python
if fs != fs_cont:
    raise ValueError(
        "Sampling frequencies do not match."
    )

if channels != channels_cont:
    raise ValueError(
        "EEG channel configurations do not match."
    )
```

### Example 2 — Multivariate EEG artifact correction

The following example illustrates the computational steps required to apply MEMD-ASR to reference and contaminated EEG recordings.

The reference signal is concatenated with the contaminated signal and used to define the calibration interval.

The example assumes that the internal Python module names resolve correctly, as described in the Installation section.

```python
import numpy as np

from MEMD_ASR_all_functions_matlablike_ import (
    memd_asr
)

# Concatenate recordings along the sample dimension
combined = np.concatenate(
    [reference, contaminated],
    axis=1
)

# One-based calibration sample indices
cal_int = np.arange(
    1,
    reference.shape[1] + 1,
    dtype=int
)

# MEMD-ASR parameters
k = 12
w = 0.5

# Artifact correction
(
    cleaned_signal,
    latency_memd,
    latency_cal_asr,
    latency_rec_asr
) = memd_asr(
    combined.T,
    cal_int,
    k,
    fs,
    w
)

print("Reconstructed shape:", cleaned_signal.shape)
print("MEMD elapsed time:", latency_memd)
print("ASR calibration time:", latency_cal_asr)
print("ASR reconstruction time:", latency_rec_asr)
```

The parameters used in the example correspond to those configured in the provided main processing script.

| Parameter | Value |
| :--- | :---: |
| Sampling frequency | 250 Hz |
| ASR cutoff | 12 |
| ASR window duration | 0.5 s |
| ASR calibration overlap | 0.66 |

The reconstructed signal contains the processed reference and contaminated portions of the concatenated recording.

Temporal alignment and extraction of the reconstructed contaminated portion should follow the conventions implemented in the high-level processing workflow.

### Example 3 — Offline EEG processing workflow

The complete processing workflow is provided in:

[`MAIN_MEMD_pipeline_matlablike_.py`](MAIN_MEMD_pipeline_matlablike_.py)

The workflow comprises the following computational stages:

1. Loading reference and contaminated EEG recordings.
2. Checking sampling frequency and channel-count consistency.
3. Concatenating the reference and contaminated recordings.
4. Defining the reference calibration interval.
5. Applying multivariate empirical mode decomposition.
6. Grouping decomposition components.
7. Calibrating and applying Artifact Subspace Reconstruction.
8. Reconstructing the EEG signals.
9. Aligning the reference, contaminated, and reconstructed signals.
10. Identifying annotated artifact and complementary intervals.
11. Computing temporal and spectral comparison measures.
12. Exporting reconstructed signals and numerical results.

Before execution, the local development environment must provide the expected Python module names and correctly configured data and output paths.

The main entry point is:

```bash
python MAIN_MEMD_pipeline_matlablike_.py
```

The resulting output includes:

| Output | Description |
| :--- | :--- |
| EDF+ recording | Reconstructed concatenated EEG signal |
| Artifact-interval metrics | Aggregated numerical comparison measures for annotated artifact intervals |
| Complementary-interval metrics | Aggregated numerical comparison measures for complementary intervals |
| Latency metrics | Elapsed computation times for the processing stages |
| RRMSE values | Values used for aggregated RRMSE calculations |
| CSV data | Aligned reference, contaminated, and reconstructed time series for the first channel |
| Time-series figure | Visualization of the aligned signals |

Previously generated output examples are available in:

[`MEMD-ASR-Data_And_Results/MEMDResults`](MEMD-ASR-Data_And_Results/MEMDResults/)

<div align="center">

<img src="T1_timeseries.png"
     width="95%"
     alt="Comparison of reference, contaminated, and MEMD-ASR reconstructed EEG signals">

<br>

<sub><b>Figure 1.</b> Example of reference, contaminated, and reconstructed EEG time series associated with the provided MEMD-ASR processing workflow.</sub>

</div>

### Example 4 — Exporting reconstructed EEG signals

The reconstructed EEG signal can be exported using the provided EDF utility function.

```python
from EDF_io_utils_ import write_edf_pyedflib

write_edf_pyedflib(
    "cleaned_recording.edf",
    cleaned_signal.T,
    fs,
    channels
)
```

The output contains the reconstructed concatenated EEG recording.

The transpose is required because the MEMD-ASR wrapper returns a samples-by-channels array, whereas the EDF writing function expects a channels-by-samples representation.

The exported EEG signals can subsequently be used within broader offline EEG analysis workflows.

> [!NOTE]
> The example recordings are intended to illustrate the software workflow.
>
> The selected reference recording and calibration interval must be appropriate for the investigated application.
>
> The full processing workflow retains specific conventions for boundary extension, temporal alignment, artifact annotation handling, and output organization.
>
> The provided Python implementation does not require MATLAB for reading the numerical MAT data files.
>
> The examples describe the current software interfaces and assume that the inherited internal module names and local paths have been resolved.

[▲ Index](#index)

---

## About the Authors

The MEMD-ASR methodology was introduced by:

- **Pasquale Arpaia** — University of Naples Federico II, Italy.
- **Antonio Esposito** — University of Naples Federico II, Italy.
- **Angela Natalizio** — Politecnico di Torino, Italy.
- **Marco Parvis** — Politecnico di Torino, Italy.
- **Marisa Pesola** — University of Naples Federico II, Italy.

The original methodological contribution is described in the article:

*Low-Density EEG Correction With Multivariate Decomposition and Subspace Reconstruction*, published in the IEEE Sensors Journal.

The associated research on ASR parameter optimization for low-density EEG recordings was conducted by Andrea Cataldo, Sabatina Criscuolo, Egidio De Benedetto, Antonio Masciullo, Marisa Pesola, Raissa Schiavoni, and Sara Invitto.

The Python software contribution provided in this repository adapts the MEMD-ASR methodology within the framework of the INTENSE Project.

The associated scientific publications are reported in the [References](#references) section.

[▲ Index](#index)

---

## Acknowledgment

This work was developed within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, financially supported by the Italian Ministry of Enterprises and Made in Italy (MIMIT), formerly the Italian Ministry of Economic Development (MISE), within the framework of the *Accordi per l'Innovazione* funding programme.

MEMD-ASR contributes to the project research activities focused on **software for biosignal processing and classification on portable devices**, supporting artifact correction and reconstruction of low-density EEG signals.

Further information about the project, its research objectives, and institutional partners is available in the main repository.

[▲ Index](#index)

---

## Contribute

Scientific discussions, methodological suggestions, and software contributions are welcome.

Users are encouraged to report issues, propose improvements, and provide reproducible examples through the [GitHub Issues](https://github.com/Lucreziadimarino/INTENSE/issues) section of the INTENSE repository.

When reporting an issue, please specify the software environment, input EEG representation, reference calibration interval, algorithm parameters, and a minimal reproducible example whenever possible.

Please do not upload private EEG recordings or confidential participant information.

[▲ Index](#index)

---

## References

### INTENSE Project Publications

- Arpaia, P., Esposito, A., Natalizio, A., Parvis, M., & Pesola, M. (2023). **Low-Density EEG Correction With Multivariate Decomposition and Subspace Reconstruction.** *IEEE Sensors Journal*, 23(19), 23621–23628. [DOI: 10.1109/JSEN.2023.3307444](https://doi.org/10.1109/JSEN.2023.3307444).

- Cataldo, A., Criscuolo, S., De Benedetto, E., Masciullo, A., Pesola, M., Schiavoni, R., & Invitto, S. (2022). **A Method for Optimizing the Artifact Subspace Reconstruction Performance in Low-Density EEG.** *IEEE Sensors Journal*, 22(21), 21257–21265. [DOI: 10.1109/JSEN.2022.3208768](https://doi.org/10.1109/JSEN.2022.3208768).

### Methodological References

<a name="ref1"></a>
**[1]** Rehman, N., & Mandic, D. P. (2010). Multivariate empirical mode decomposition. *Proceedings of the Royal Society A: Mathematical, Physical and Engineering Sciences*, 466(2117), 1291–1302. [DOI: 10.1098/rspa.2009.0502](https://doi.org/10.1098/rspa.2009.0502).

<a name="ref2"></a>
**[2]** Welch, P. D. (1967). The use of fast Fourier transform for the estimation of power spectra: A method based on time averaging over short, modified periodograms. *IEEE Transactions on Audio and Electroacoustics*, 15(2), 70–73. [DOI: 10.1109/TAU.1967.1161901](https://doi.org/10.1109/TAU.1967.1161901).

[▲ Index](#index)

---

## License

This software is released under the [MIT License](../LICENSE).

The original copyright notices and software attribution must be preserved in accordance with the license terms.

Third-party software and example datasets remain subject to their respective licenses and usage conditions.

---

<div align="center">

<img src="../assets/logos/intense.png" width="100" alt="INTENSE logo">

**INTENSE**

*INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation*

<sub>Research · Signal Processing · Neurophysiology · Rehabilitation</sub>

<br>

**[Back to Index ↑](#index)** · **[Main Repository →](../)**

</div>
