
<div align="center">

<img src="../assets/logos/intense.png" width="150" alt="INTENSE logo">

# iRPF — Improved Riemannian Potato Field

**Automatic EEG artifact detection and signal quality assessment through Riemannian geometry**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](../)

</div>

---

## Overview

The Improved Riemannian Potato Field (iRPF) is a computational method for automatic artifact detection and signal quality assessment in electroencephalographic (EEG) recordings.

EEG signals acquired using wearable and portable devices are particularly susceptible to ocular, muscular, movement-related, and instrumental artifacts, which may affect the reliability of subsequent neurophysiological analyses.

The methodology exploits covariance-based signal representations and multiple complementary artifact detectors, referred to as Riemannian Potatoes, operating on specific channel subsets and frequency intervals.

The improved approach combines preliminary outlier rejection, robust reference matrix estimation, adaptive thresholding, and statistical combination of individual potato outputs to provide an epoch-specific Signal Quality Index (SQI).

Although particularly relevant to wearable and low-density EEG systems, the methodology can be adapted to different electrode configurations and recording conditions.

Within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, iRPF contributes to the development of **software for biosignal processing and classification on portable devices**.

This research activity focuses on the development of software applications for artifact removal from biosignals acquired using low-channel-count devices and for biosignal classification with limited processing latency, supporting diagnostic and rehabilitation applications.

iRPF contributes to this objective through automatic EEG artifact detection and the identification of reliable signal segments for subsequent processing and analysis.

The methodology complements artifact correction approaches such as [MEMD-ASR](../MEMD-ASR/), which aim to attenuate artifact contributions through multivariate signal decomposition and reconstruction.

The Python implementation provides a configurable computational pipeline for EEG epoch selection, signal quality assessment, and inspection of artifact-related patterns.

Additional theoretical background is provided in the [original methodological publication by Hajhassani et al.](https://doi.org/10.1016/j.bspc.2025.108505).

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
cd INTENSE/iRPF
```

Install the required dependencies:

```bash
python -m pip install -r requirements.txt
```

The implementation is organized into reusable Python modules and can be executed locally or within Jupyter Notebook environments.

### Dependencies

| Package | Purpose |
| :--- | :--- |
| NumPy | Numerical computations and matrix operations |
| SciPy | Signal filtering, statistical distributions, and matrix computations |
| pandas | Organization and export of numerical results |
| scikit-learn | Machine learning and numerical utilities |
| pyRiemann | Riemannian geometry-based signal processing utilities |
| Matplotlib | Visualization of EEG signals and signal quality indices |
| ipywidgets | Interactive notebook controls |
| ipympl | Interactive Matplotlib visualization in Jupyter |

### Importing the package

```python
from full_irpf_python_only import (
    FullIRPF,
    PotatoConfig,
    IRPFResult,
    result_to_dataframe,
    save_result_outputs
)

from run_irpf import run_pipeline
from potato_config import IRPF_CONFIG
from diagnostic_plot import plot_diagnostics
```

All Python modules must be available in the working directory or included in the Python import path.

For interactive visualization in Jupyter Notebook, use:

```python
%matplotlib widget
```

Alternatively, static figures can be displayed using:

```python
%matplotlib inline
```

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

EEG recordings are frequently affected by non-cerebral electrical contributions that may alter their temporal, spectral, and spatial characteristics.

Riemannian geometry provides a mathematical framework for identifying abnormal multichannel EEG patterns through the analysis of covariance matrices.

The Riemannian Potato (RP) identifies potentially contaminated EEG epochs as covariance representations that deviate from a reference distribution.

The Riemannian Potato Field (RPF) extends this approach by combining multiple complementary detectors operating on different spatial and spectral representations of the EEG signal.

The Improved Riemannian Potato Field (iRPF) introduces additional mechanisms for adaptive and robust artifact detection [[1]](#ref1).

### Notation

Let

```math
X\in\mathbb{R}^{T\times C}
```

denote a continuous multichannel EEG recording, where:

- $`T`$ denotes the number of temporal samples;
- $`C`$ denotes the number of EEG channels;
- $`f_s`$ denotes the sampling frequency in Hz.

The continuous recording is divided into a collection of EEG epochs:

```math
\mathcal{X}=
\left\{X_1,X_2,\ldots,X_K\right\}
```

where $`K`$ denotes the total number of epochs.

Each epoch is represented as:

```math
X_k\in\mathbb{R}^{L\times C}
```

where $`L`$ is the epoch length in samples.

The corresponding epoch duration is:

```math
T_{\mathrm{epoch}}=
\frac{L}{f_s}
```

### Covariance-Based EEG Representation

Each EEG epoch is represented by its spatial covariance matrix.

Considering a temporally centered epoch:

```math
\widetilde{X}_k=
X_k-\mathbf{1}\bar{x}_k^{\mathsf T}
```

its sample covariance matrix can be expressed as:

```math
C_k=
\frac{1}{L-1}
\widetilde{X}_k^{\mathsf T}
\widetilde{X}_k
```

where $`\bar{x}_k`$ contains the temporal mean of each EEG channel.

Under full-rank conditions, covariance matrices belong to the space of symmetric positive-definite (SPD) matrices:

```math
C_k\in\mathcal{S}_{++}^{C}
```

Covariance representations capture both channel-specific variance and spatial dependencies between EEG channels.

When necessary, numerical regularization can be used to ensure positive definiteness.

### Riemannian Distance

The affine-invariant Riemannian distance between two SPD matrices is defined as:

```math
\delta_R(C_i,C_j)=
\left\|
\log\left(
C_i^{-1/2}C_jC_i^{-1/2}
\right)
\right\|_F
```

where $`\|\cdot\|_F`$ denotes the Frobenius norm and the logarithm is the matrix logarithm.

Equivalently, the distance can be expressed in terms of generalized eigenvalues:

```math
\delta_R(C_i,C_j)=
\sqrt{
\sum_{c=1}^{C}
\log^2(\lambda_c)
}
```

where $`\lambda_c`$ denotes a generalized eigenvalue associated with the matrix pair.

This metric accounts for the non-Euclidean geometry of SPD matrices.

### Riemannian Potato

The Riemannian Potato characterizes EEG epochs according to their deviation from a reference covariance matrix.

For a collection of SPD matrices, a Riemannian reference matrix can be defined through their geometric mean:

```math
G=
\arg\min_{M\in\mathcal{S}_{++}^{C}}
\sum_{k=1}^{K}
\delta_R^2(C_k,M)
```

The distance of each covariance matrix from the reference is:

```math
d_k=\delta_R(C_k,G)
```

Large distances indicate covariance representations that differ substantially from the reference EEG patterns.

The reference matrix and the statistical distribution of distances define an acceptance region for EEG epochs.

The term Riemannian Potato refers to this region of accepted covariance representations around the reference matrix on the SPD manifold.

### Riemannian Potato Field

A single covariance-based detector may exhibit limited sensitivity to artifacts affecting only specific electrodes or frequency components.

The Riemannian Potato Field addresses this limitation by combining a collection of complementary potatoes:

```math
\mathcal{P}=
\left\{P_1,P_2,\ldots,P_J\right\}
```

where $`J`$ denotes the number of potatoes.

Each potato is characterized by:

- A selected group of EEG channels;
- A specific frequency interval;
- A distance metric;
- An optional covariance normalization procedure;
- A reference matrix and associated distance statistics.

Let

```math
X_{k,j}\in\mathbb{R}^{L\times C_j}
```

denote the representation of epoch k obtained after selecting the channel subset and applying the frequency filtering associated with potato j.

The corresponding covariance representation is:

```math
C_{k,j}=
\frac{1}{L-1}
\widetilde{X}_{k,j}^{\mathsf T}
\widetilde{X}_{k,j}
```

where $`C_j`$ denotes the number of channels associated with potato j.

Each potato independently evaluates deviations from its reference model.

The individual potato outputs are subsequently combined to obtain an overall measure of EEG signal quality.

### Preliminary Outlier Rejection

Extreme signal amplitudes may influence the estimation of reference covariance matrices.

To reduce this effect, iRPF incorporates a preliminary outlier rejection procedure based on the Field Root Mean Square (FRMS) [[1]](#ref1).

For a temporal sample $`t`$, FRMS is defined as:

```math
\mathrm{FRMS}(t)=
\sqrt{
\frac{1}{C}
\sum_{c=1}^{C}x_c^2(t)
}
```

The logarithmic representation is:

```math
g(t)=
\log\left(\mathrm{FRMS}(t)\right)
```

In the provided implementation, lower and upper thresholds are estimated from the distribution of logarithmic FRMS values.

The upper threshold is obtained as:

```math
g_{\mathrm{upper}}=
m+\alpha(m-g_{\mathrm{lower}})
```

where:

- $`m`$ is a central estimate of the logarithmic FRMS distribution;
- $`g_{\mathrm{lower}}`$ is the estimated lower threshold;
- $`\alpha`$ is an upper-threshold scaling parameter.

EEG epochs identified as preliminary outliers are excluded from reference model training.

This preliminary procedure limits the influence of extreme observations on subsequent potato model estimation.

### Distance Metrics and Covariance Normalization

The improved methodology incorporates complementary distance measures to characterize different artifact-related covariance patterns.

The affine-invariant Riemannian distance captures changes in multichannel covariance structure.

The Euclidean distance is defined as:

```math
\delta_E(A,B)=
\|A-B\|_F
```

The diagonal-Euclidean distance considers differences between the diagonal elements of covariance matrices:

```math
\delta_{DE}(A,B)=
\sqrt{
\sum_{c=1}^{C}
(A_{cc}-B_{cc})^2
}
```

This representation emphasizes channel-specific variance changes.

When trace normalization is enabled, the normalized covariance matrix is obtained as:

```math
\widehat{C}=
\frac{C}{\mathrm{tr}(C)}
```

where

```math
\mathrm{tr}(C)=
\sum_{c=1}^{C}C_{cc}
```

Trace normalization reduces sensitivity to global amplitude scaling and emphasizes relative covariance structure.

Non-normalized covariance representations retain amplitude-related information.

The combination of normalized and non-normalized covariance representations enables the potato field to characterize complementary aspects of EEG signal contamination.

### Robust Reference Matrix Estimation

The reference model of each potato is estimated through an iterative procedure.

At each iteration:

1. A reference matrix is estimated from the currently retained covariance representations.
2. Distances from the reference matrix are computed.
3. Distance-based statistical scores are evaluated.
4. An adaptive knee-detection procedure identifies potential outliers.
5. The reference model is updated using the retained observations.

For potato j, the reference matrix at iteration r can be represented as:

```math
G_j^{(r)}
```

The corresponding distance of epoch k is:

```math
d_{k,j}^{(r)}
=
\delta_j
\left(
C_{k,j},
G_j^{(r)}
\right)
```

where $`\delta_j`$ denotes the distance metric associated with potato j.

The procedure reduces the influence of anomalous covariance representations without requiring a manually specified fixed rejection threshold.

The reference estimator is selected according to the distance metric associated with each potato.

### Geometric Distance Statistics

For a potato characterized by positive distances:

```math
d_1,d_2,\ldots,d_N
```

the geometric mean is defined as:

```math
\mu_g=
\exp\left(
\frac{1}{N}
\sum_{k=1}^{N}\log d_k
\right)
```

The geometric standard deviation is:

```math
\sigma_g=
\exp\left[
\sqrt{
\frac{1}{N}
\sum_{k=1}^{N}
\left(
\log\frac{d_k}{\mu_g}
\right)^2
}
\right]
```

The standardized distance associated with the k-th epoch is:

```math
z_k=
\frac{
\log(d_k/\mu_g)
}{
\log(\sigma_g)
}
```

The corresponding upper-tail probability score is:

```math
p_k=1-\Phi(z_k)
```

where $`\Phi`$ denotes the cumulative distribution function of the standard normal distribution.

Small probability scores indicate large positive deviations from the reference distance distribution.

Numerical safeguards are applied to avoid logarithms of zero and division by zero.

### Signal Quality Index

For an EEG epoch, the potato field provides a collection of probability scores:

```math
\mathbf{p}_k=
(p_{k1},p_{k2},\ldots,p_{kJ})
```

The provided Python implementation combines these scores using Fisher's and Liptak's methods, followed by a Tippett meta-combination.

Fisher's combination statistic is:

```math
q_{F,k}=
-2\sum_{j=1}^{J}\log(p_{kj})
```

The combined probability score is:

```math
p_{F,k}=
1-F_{\chi^2_{2J}}(q_{F,k})
```

where $`F_{\chi^2_{2J}}`$ is the cumulative distribution function of a chi-square distribution with twice the number of potatoes as its degrees of freedom.

Liptak's combination statistic is:

```math
q_{L,k}=
\frac{1}{\sqrt{J}}
\sum_{j=1}^{J}
\Phi^{-1}(1-p_{kj})
```

The corresponding combined probability score is:

```math
p_{L,k}=
1-\Phi(q_{L,k})
```

The two combined scores are subsequently integrated through Tippett's method:

```math
p_{\min,k}=
\min(p_{F,k},p_{L,k})
```

```math
\mathrm{SQI}_k=
1-(1-p_{\min,k})^2
```

The resulting Signal Quality Index ranges between zero and one:

```math
0\leq\mathrm{SQI}_k\leq1
```

Lower values indicate potentially contaminated EEG epochs, whereas higher values indicate greater consistency with the reference models.

The individual potato outputs may be statistically dependent because the potatoes can operate on overlapping channel subsets and frequency intervals.

Moreover, the Fisher and Liptak combination scores are computed from the same underlying potato outputs and are not generally independent.

Consequently, the resulting SQI should be interpreted as a relative signal quality measure rather than a calibrated probability that an epoch is artifact-free.

### Adaptive Threshold Estimation

The final EEG epoch selection is performed using a data-dependent SQI threshold.

The SQI values are arranged in ascending order:

```math
\mathrm{SQI}_{(1)}
\leq
\mathrm{SQI}_{(2)}
\leq
\ldots
\leq
\mathrm{SQI}_{(K)}
```

A knee-detection procedure identifies a transition in the sorted SQI distribution.

The corresponding SQI value defines the adaptive acceptance threshold:

```math
\tau_{\mathrm{SQI}}=
\mathrm{SQI}_{(k^*)}
```

where $`k^*`$ denotes the selected knee position.

An epoch is classified as acceptable according to the SQI-based criterion:

```math
\mathrm{SQI}_k
\geq
\tau_{\mathrm{SQI}}
```

The threshold is estimated from the recording under analysis rather than being imposed as a universal fixed value.

When no knee is identified, the current implementation uses zero as the SQI threshold.

Additional rejection criteria can be applied depending on the estimator configuration.

### Artifact-Specific Potato Configuration

The provided implementation includes a configurable field of twelve potatoes designed to characterize complementary artifact-related EEG patterns.

The default configurations are defined in [`potato_config.py`](potato_config.py).

| Potato | Artifact target | Frequency interval (Hz) | Distance metric |
| :--- | :--- | :---: | :--- |
| P1 | Frontal ocular covariance | 0.5–10 | Riemannian |
| P2 | Frontal ocular amplitude | 0.5–10 | Euclidean |
| P3 | Frontal local covariance/contact | 1–20 | Riemannian |
| P4 | Central local covariance/contact | 1–20 | Riemannian |
| P5 | Occipital local covariance/contact | 1–20 | Riemannian |
| P6 | Frontal single-channel transients | 0.5–20 | Diagonal-Euclidean |
| P7 | Central single-channel transients | 0.5–20 | Diagonal-Euclidean |
| P8 | Occipital single-channel transients | 0.5–20 | Diagonal-Euclidean |
| P9 | Frontal high-frequency muscle activity | 20–44 | Diagonal-Euclidean |
| P10 | Central/posterior high-frequency muscle activity | 20–44 | Diagonal-Euclidean |
| P11 | Global covariance structure | 0.5–20 | Riemannian |
| P12 | Global amplitude/covariance changes | 0.5–20 | Euclidean |

The configurations can be adapted according to the available EEG electrodes, sampling frequency, artifact characteristics, and recording conditions.

Configurations requiring unavailable EEG channels are automatically excluded by the high-level pipeline.

### Artifact Management in Portable EEG Systems

Wearable EEG devices typically employ a limited number of electrodes to improve portability, usability, and acquisition setup time.

However, the limited number of available channels may complicate the identification and separation of artifact contributions through conventional multichannel signal processing techniques.

The configurable structure of iRPF enables the definition of complementary artifact detectors according to the available electrode montage and the spectral characteristics of potentially contaminating contributions.

The resulting SQI provides a quantitative descriptor of epoch quality that can support the selection of EEG segments for subsequent analysis.

Unlike artifact correction methods, iRPF does not reconstruct the uncontaminated neural components of an EEG signal.

Instead, the methodology identifies potentially contaminated epochs and provides information about their deviation from reference covariance models.

This approach complements [Multivariate Empirical Mode Decomposition – Artifact Subspace Reconstruction (MEMD-ASR)](../MEMD-ASR/), which addresses artifact attenuation through signal decomposition and reconstruction.

The two methodologies therefore provide complementary computational tools for EEG artifact management within the broader research activity dedicated to biosignal processing on portable devices.

### Numerical Considerations

> [!NOTE]
> The input EEG matrix must contain temporal samples along rows and EEG channels along columns.
>
> Channel names and channel ordering must be consistent with the sensor configuration.
>
> Epoch length and slide parameters are expressed in samples. Set `slide=0` for non-overlapping epochs.
>
> All configured frequency intervals must be compatible with the sampling frequency and the Nyquist frequency.
>
> Covariance matrices used with the affine-invariant Riemannian metric must be strictly positive definite.
>
> The preliminary FRMS-based rejection is used for model training. Its inclusion in the final artifact mask depends on the selected estimator configuration.
>
> iRPF performs artifact detection and epoch selection rather than reconstruction of contaminated EEG components.
>
> Artifact-specific potato scores indicate deviations from their reference models and should not be interpreted as definitive identification of individual artifact sources.
>
> For classification applications, reference model estimation and adaptive preprocessing must be integrated into the experimental protocol without introducing information leakage between training and test data.

[▲ Index](#index)

---

## API

The Python implementation provides a high-level processing pipeline, a configurable iRPF estimator, and complementary functions for diagnostic visualization and result export.

| Function or class | Description |
| :--- | :--- |
| [`PotatoConfig`](#potatoconfig) | Configuration of an individual potato |
| [`FullIRPF`](#fullirpf) | Training and application of the iRPF estimator |
| [`IRPFResult`](#irpfresult) | Data structure containing signal quality indices and artifact detection results |
| [`run_pipeline`](#run_pipeline) | Complete EEG artifact detection and epoch selection pipeline |
| [`plot_diagnostics`](#plot_diagnostics) | Interactive visualization of EEG signals and potato outputs |
| [`result_to_dataframe`](#result_to_dataframe) | Conversion of numerical results into a tabular representation |
| [`save_result_outputs`](#save_result_outputs) | Export of numerical results |

### PotatoConfig

```python
PotatoConfig(
    leads,
    bp,
    kind="riemann",
    nor=False
)
```

Defines the spatial, spectral, and mathematical configuration of an individual potato.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `leads` | List of EEG channel names associated with the potato |
| `bp` | Frequency interval expressed as `(low_frequency, high_frequency)` in Hz |
| `kind` | Distance metric associated with the potato |
| `nor` | Enables covariance normalization |

The `kind` parameter supports the following distance configurations:

| Value | Description |
| :--- | :--- |
| `"riemann"` | Affine-invariant Riemannian distance |
| `"euclid"` | Euclidean distance |
| `"diageuclid"` | Diagonal-Euclidean distance |
| `"phop"` | Additional distance feature implemented by the estimator |

### FullIRPF

```python
FullIRPF(
    sensors,
    potato_configs,
    sr=128,
    wl=128,
    slide=0,
    filter_order=2,
    minsteps=2,
    reg=0.0,
    diag_mode="paper",
    frms_mode="paper",
    comb_funcs=("liptak", "fisher"),
    meta_combination="tippett",
    upper_limit=1.0,
    global_prefilter=None,
    global_filter_order=4,
    use_gfrms_for_final_mask=False,
    verbose=False
)
```

Initializes the iRPF estimator and defines its signal processing, reference model estimation, and statistical combination parameters.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `sensors` | EEG channel names in the order of the input matrix columns |
| `potato_configs` | Collection of individual `PotatoConfig` objects |
| `sr` | Sampling frequency in Hz |
| `wl` | Epoch length in samples |
| `slide` | Epoch overlap/slide parameter in samples |
| `filter_order` | Order of the Butterworth filters |
| `minsteps` | Minimum number of adaptive reference estimation iterations |
| `reg` | Covariance regularization parameter |
| `diag_mode` | Convention used for diagonal distance computation |
| `frms_mode` | Convention used for FRMS computation |
| `comb_funcs` | Statistical combination functions |
| `meta_combination` | Statistical meta-combination function |
| `upper_limit` | Scaling parameter for preliminary FRMS-based rejection |
| `global_prefilter` | Optional preliminary band-pass frequency interval |
| `global_filter_order` | Order of the optional preliminary filter |
| `use_gfrms_for_final_mask` | Includes the stored FRMS mask in the final artifact decision when compatible |
| `verbose` | Enables diagnostic information during execution |

The `"paper"` settings are intended to reproduce the distance and FRMS conventions described in the methodological publication.

#### Methods

| Method | Description |
| :--- | :--- |
| `fit(X)` | Estimates the potato field reference models |
| `transform(X)` | Computes individual potato scores, SQI values, and adaptive artifact decisions |
| `fit_transform(X)` | Estimates the reference models and processes the supplied EEG recording |

The input `X` must be a numerical matrix of shape:

```text
(number of samples, number of channels)
```

The `transform` and `fit_transform` methods return an instance of `IRPFResult`.

### IRPFResult

The data structure contains the numerical outputs associated with the EEG artifact detection procedure.

| Field | Description |
| :--- | :--- |
| `sqi` | Signal Quality Index for each EEG epoch |
| `P` | Matrix containing individual potato probability scores |
| `clean_mask` | Boolean mask identifying accepted EEG epochs |
| `artifact_mask` | Boolean mask identifying rejected EEG epochs |
| `p_threshold` | Adaptive SQI threshold |
| `knee_index` | Detected knee position in the sorted SQI distribution |
| `sorted_sqi` | SQI values arranged in ascending order |
| `sortkey` | Indices mapping sorted epochs to their original positions |
| `segments` | Temporal sample intervals associated with the epochs |
| `gfrms_clean_mask` | Preliminary FRMS-based acceptance mask |
| `gfrms_artifact_mask` | Preliminary FRMS-based rejection mask |
| `gfrms_values` | Logarithmic FRMS-related values associated with preliminary epochs |
| `gfrms_threshold_low` | Lower FRMS threshold |
| `gfrms_threshold_high` | Upper FRMS threshold |
| `gfrms_center` | Central FRMS distribution estimate |
| `model` | Estimated potato field model |

The SQI and artifact masks are indexed according to the original temporal order of the EEG epochs.

The preliminary FRMS-related fields describe the training-stage outlier rejection procedure.

### run_pipeline

```python
run_pipeline(
    sensor_file,
    eeg_file,
    output_dir,
    *,
    sr=512,
    wl=512,
    slide=0,
    gfrms_upper_limit=1.618,
    epoch_save_mode="from_ordered_epoch",
    n_best_epochs=136,
    save_from_ordered_epoch=5,
    show_plot=True,
    verbose=True
)
```

Executes the complete EEG artifact detection pipeline, including input loading, potato configuration, model estimation, SQI computation, epoch selection, and result export.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `sensor_file` | Text file containing EEG channel names |
| `eeg_file` | Text file containing continuous multichannel EEG samples |
| `output_dir` | Directory used to save the processing results |
| `sr` | Sampling frequency in Hz |
| `wl` | Epoch length in samples |
| `slide` | Epoch overlap/slide parameter |
| `gfrms_upper_limit` | Scaling parameter for preliminary outlier rejection |
| `epoch_save_mode` | Strategy used to select the exported EEG epochs |
| `n_best_epochs` | Number of epochs retained in best-epoch selection mode |
| `save_from_ordered_epoch` | Starting position in the SQI-sorted epoch collection |
| `show_plot` | Enables visualization of the sorted SQI distribution |
| `verbose` | Enables diagnostic information |

The `epoch_save_mode` parameter supports the following selection criteria:

| Value | Selection criterion |
| :--- | :--- |
| `"after_threshold"` | Select epochs following the threshold position in the sorted collection |
| `"from_ordered_epoch"` | Select epochs starting from a specified one-based ordered position |
| `"best_n"` | Select the specified number of epochs with the highest SQI |
| `"all"` | Select all EEG epochs in SQI order |

#### Returns

The function returns a dictionary containing:

| Field | Description |
| :--- | :--- |
| `result` | Complete `IRPFResult` object |
| `sensors` | EEG channel names |
| `epochs_sorted` | EEG epochs ordered from lowest to highest SQI |
| `sorted_sqi` | Sorted SQI values |
| `threshold_epoch` | Threshold position used by the high-level pipeline |
| `selected_epochs` | EEG epochs retained according to the selected export mode |
| `output_file` | Path to the exported EEG signal |
| `results_dir` | Directory containing numerical results |

The selected EEG epochs are concatenated and saved as a text file containing channel names and numerical signal samples.

> [!IMPORTANT]
> The high-level pipeline exports epochs in SQI order rather than their original chronological order.
>
> For analyses requiring temporal continuity or original epoch ordering, use the `clean_mask`, `segments`, and `sortkey` fields of the result object.
>
> The default export mode performs manual selection. Specify `epoch_save_mode="after_threshold"` when using the adaptive threshold-based export strategy.
>
> The `clean_mask` is the authoritative output for the estimator's automatic epoch classification.

### plot_diagnostics

```python
plot_diagnostics(
    result=run["result"],
    sorted_epochs=run["epochs_sorted"],
    sensors=run["sensors"],
    sr=512,
    threshold_epoch=run["threshold_epoch"],
    potato_config=IRPF_CONFIG
)
```

Provides interactive visualization of EEG signals and the corresponding potato field outputs.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `result` | Output of the iRPF estimator |
| `sorted_epochs` | EEG epochs arranged in SQI order |
| `sensors` | EEG channel names |
| `sr` | Sampling frequency in Hz |
| `threshold_epoch` | Threshold position in the ordered epoch collection |
| `potato_config` | Configuration of the potato field |

The diagnostic visualization includes:

- EEG signals concatenated according to their SQI values;
- A heatmap of individual potato responses;
- The threshold position;
- Information linking ordered epochs to their original epoch indices and temporal positions.

The individual potato responses are represented using:

```math
a_{kj}=
-\log_{10}(p_{kj})
```

Larger values indicate stronger deviations from the corresponding potato reference model.

### result_to_dataframe

```python
result_to_dataframe(
    result,
    prefix="irpf"
)
```

Converts the iRPF numerical results into a pandas DataFrame.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `result` | Output of the iRPF estimator |
| `prefix` | Prefix used to identify the exported results |

#### Returns

A pandas DataFrame containing epoch identifiers, signal quality indices, artifact decisions, individual potato scores, and compatible preliminary FRMS-related information.

### save_result_outputs

```python
save_result_outputs(
    result,
    output_dir,
    prefix="full_irpf_python_only"
)
```

Exports the numerical outputs associated with the iRPF processing procedure to the specified directory.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `result` | Output of the iRPF estimator |
| `output_dir` | Directory used to save the results |
| `prefix` | Prefix used for the exported filenames |

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Artifact detection on multichannel EEG

The following example demonstrates the application of the iRPF pipeline to continuous EEG recordings stored in text format.

The input data consist of two files:

- `sensors.txt`: EEG channel names;
- `recording.txt`: continuous multichannel EEG samples.

An example sensor configuration is:

```text
Fp1 Fp2 Fz C5 Cz C6 O1 O2
```

The EEG recording must contain one temporal sample per row and one channel per column.

The example uses the following parameters:

| Parameter | Value |
| :--- | :--- |
| Sampling frequency | 512 Hz |
| Epoch length | 512 samples |
| Epoch duration | 1 s |
| Epoch overlap | None |
| FRMS upper scaling parameter | 1.618 |
| Epoch selection | Adaptive threshold-based export |

Execute the pipeline using:

```python
from run_irpf import run_pipeline

run = run_pipeline(
    sensor_file="sensors.txt",
    eeg_file="recording.txt",
    output_dir="cleaned_output",
    sr=512,
    wl=512,
    slide=0,
    gfrms_upper_limit=1.618,
    epoch_save_mode="after_threshold",
    show_plot=True
)
```

The function generates a visualization of the sorted SQI distribution and exports the selected EEG epochs together with the corresponding numerical results.

To inspect the results:

```python
result = run["result"]

print("Number of epochs:", len(result.sqi))
print("Accepted epochs:", result.clean_mask.sum())
print("Rejected epochs:", result.artifact_mask.sum())
print("SQI threshold:", result.p_threshold)
```

The proportion of accepted EEG epochs can be computed as:

```python
accepted_percentage = 100 * result.clean_mask.mean()

print(
    f"Accepted epochs: {accepted_percentage:.2f}%"
)
```

### Example 2 — Custom potato field configuration

The following example demonstrates how to configure individual potatoes for a specific EEG electrode montage.

```python
import numpy as np

from full_irpf_python_only import (
    FullIRPF,
    PotatoConfig
)

sensors = [
    "FP1", "FP2", "FZ", "C5",
    "CZ", "C6", "O1", "O2"
]

potatoes = [
    PotatoConfig(
        leads=["FP1", "FP2", "FZ"],
        bp=(0.5, 10.0),
        kind="riemann",
        nor=True
    ),
    PotatoConfig(
        leads=["FP1", "FP2", "FZ"],
        bp=(0.5, 10.0),
        kind="euclid",
        nor=False
    ),
    PotatoConfig(
        leads=["FP1", "FP2", "FZ"],
        bp=(20.0, 44.0),
        kind="diageuclid",
        nor=False
    ),
    PotatoConfig(
        leads=sensors,
        bp=(0.5, 20.0),
        kind="riemann",
        nor=True
    )
]

X = np.loadtxt("recording.txt")

irpf = FullIRPF(
    sensors=sensors,
    potato_configs=potatoes,
    sr=512,
    wl=512,
    slide=0,
    filter_order=4,
    minsteps=2,
    upper_limit=1.618,
    comb_funcs=("liptak", "fisher"),
    meta_combination="tippett",
    verbose=True
)

result = irpf.fit_transform(X)
```

The example illustrates four complementary potato configurations targeting frontal ocular covariance, frontal amplitude variations, high-frequency muscle activity, and global covariance patterns.

The input file must contain numerical EEG samples and must be consistent with the specified channel order.

### Example 3 — Inspection of artifact detection results

The diagnostic interface supports the inspection of EEG signals and individual potato responses.

Using the results obtained in Example 1:

```python
from diagnostic_plot import plot_diagnostics
from potato_config import IRPF_CONFIG

active_config = [
    cfg for cfg in IRPF_CONFIG
    if cfg["channels"] is None
    or all(
        channel.upper() in run["sensors"]
        for channel in cfg["channels"]
    )
]

plot_diagnostics(
    result=run["result"],
    sorted_epochs=run["epochs_sorted"],
    sensors=run["sensors"],
    sr=512,
    threshold_epoch=run["threshold_epoch"],
    potato_config=active_config
)
```

The visualization supports the inspection of the relationship between EEG signal morphology, individual potato responses, and the overall Signal Quality Index.

A guided notebook is also provided in [`example_irpf.ipynb`](example_irpf.ipynb).

### Example 4 — Signal quality assessment in portable EEG applications

The following example illustrates how the iRPF outputs can support subsequent EEG processing and feature extraction.

Using the results obtained in Example 1:

```python
import numpy as np

result = run["result"]

# Signal quality indices in the original epoch order
sqi = result.sqi

# Original indices of accepted EEG epochs
accepted_indices = np.flatnonzero(
    result.clean_mask
)

# Original indices of rejected EEG epochs
rejected_indices = np.flatnonzero(
    result.artifact_mask
)

# Signal quality summary
print("Total epochs:", len(sqi))
print("Accepted epochs:", len(accepted_indices))
print("Rejected epochs:", len(rejected_indices))

print("Median SQI:", np.median(sqi))
```

The accepted epoch indices can be used to select the corresponding EEG representations for subsequent spectral analysis, covariance estimation, and feature extraction.

For example, assuming that a separately computed feature matrix contains one row per original EEG epoch:

```python
features = np.load("eeg_features.npy")

if features.shape[0] != len(result.clean_mask):
    raise ValueError(
        "Features and artifact mask must "
        "refer to the same EEG epochs."
    )

clean_features = features[result.clean_mask]

print("Original feature shape:")
print(features.shape)

print("Accepted feature shape:")
print(clean_features.shape)
```

This procedure preserves the original chronological ordering of the retained feature vectors.

The example illustrates how iRPF can be integrated into broader EEG analysis pipelines for artifact-aware feature extraction.

> [!NOTE]
> The examples require user-provided EEG recordings or precomputed EEG features.
>
> The potato configuration must be adapted when the electrode montage differs from the example configuration.
>
> SQI-based ordering is intended for signal quality inspection and epoch selection. It does not preserve the original temporal sequence of the EEG recording.
>
> Selecting accepted epochs in their original order does not restore temporal continuity across rejected intervals.
>
> For spectral analysis, discontinuous EEG segments should be processed according to an appropriate epoch-based spectral estimation procedure.
>
> The methodology supports EEG signal quality assessment and artifact detection. Biosignal classification and deployment on portable hardware are external to the documented implementation.

[▲ Index](#index)

---

## About the Authors

The original Improved Riemannian Potato Field methodology was developed by:

- **Davoud Hajhassani** — GIPSA-lab, Université Grenoble Alpes, France.
- **Quentin Barthélemy** — FOXSTREAM, France.
- **Jérémie Mattout** — Lyon Neuroscience Research Centre, France.
- **Marco Congedo** — CNRS, GIPSA-lab, Université Grenoble Alpes, France.

The original methodological and software contributions are available in the [Riemannian Artifact Rejection repository](https://github.com/Davoud-Hajhassani/Riemannian-Artifact-Rejection).

The Python pipeline provided in this repository has been organized and adapted within the framework of the INTENSE Project for EEG artifact detection and signal quality assessment.

The scientific contribution associated with the INTENSE Project is reported in the [References](#references) section.

[▲ Index](#index)

---

## Acknowledgment

This work was developed within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, financially supported by the Italian Ministry of Enterprises and Made in Italy (MIMIT), formerly the Italian Ministry of Economic Development (MISE), within the framework of the *Accordi per l'Innovazione* funding programme.

iRPF contributes to the project research activities focused on **software for biosignal processing and classification on portable devices**, supporting automatic EEG artifact detection and signal quality assessment.

The Python implementation is based on the Improved Riemannian Potato Field methodology introduced by Hajhassani et al., whose original scientific and software contributions are gratefully acknowledged.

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

When reporting an issue, please specify the software environment, input EEG representation, algorithm parameters, and a minimal reproducible example whenever possible.

[▲ Index](#index)

---

## References

### INTENSE Project Publications

- Di Marino, L., Moccaldi, N., Congedo, M., Nalin, M., Picciafuoco, M., Duran, D., Visani, E., Lanteri, P., & Arpaia, P. (2026). **Riemannian Geometry-Based Identification of Wearable EEG Features for Assessing Mindfulness Expertise Development in Patients with High-Frequency Migraine.** 2026 IEEE International Conference on Metrology for eXtended Reality, Artificial Intelligence and Neural Engineering (MetroXRAINE).

- Arpaia, P., Congedo, M., Di Marino, L., Visani, E., Grazzi, L., Lanteri, P., Moccaldi, N., Nalin, M., Robbio, R., & Duran, D. (2025). **Riemannian Geometry Methods for Enhancing EEG-Based Assessment of Mindfulness Treatment in Migraine.** 2025 IEEE International Conference on Metrology for eXtended Reality, Artificial Intelligence and Neural Engineering (MetroXRAINE), pp. 1278–1283. [DOI: 10.1109/MetroXRAINE66377.2025.11340384](https://doi.org/10.1109/MetroXRAINE66377.2025.11340384).


### Methodological References

<a name="ref1"></a>
**[1]** Hajhassani, D., Barthélemy, Q., Mattout, J., & Congedo, M. (2026). Improved Riemannian potato field: An automatic artifact rejection method for EEG. *Biomedical Signal Processing and Control*, 112(A), 108505. [DOI: 10.1016/j.bspc.2025.108505](https://doi.org/10.1016/j.bspc.2025.108505). [Open-access preprint](https://arxiv.org/abs/2509.09264).

<a name="ref2"></a>
**[2]** Hajhassani, D., Mattout, J., & Congedo, M. (2024). An automatic Riemannian artifact rejection method for P300-based BCIs. *Proceedings of the 32nd European Signal Processing Conference (EUSIPCO)*, Lyon, France, pp. 1616–1620. [DOI: 10.23919/EUSIPCO63174.2024.10715349](https://doi.org/10.23919/EUSIPCO63174.2024.10715349).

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
