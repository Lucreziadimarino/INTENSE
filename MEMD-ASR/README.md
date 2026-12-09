<div align="center">

<img src="../assets/logos/intense.png" width="150" alt="INTENSE logo">

# MEMD-ASR

**Multivariate EEG decomposition and artifact subspace reconstruction**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![MATLAB](https://img.shields.io/badge/MATLAB-Utilities-orange?style=flat-square)](https://www.mathworks.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](https://github.com/Lucreziadimarino/INTENSE)

</div>

MEMD-ASR combines multivariate empirical mode decomposition (MEMD) with Artifact Subspace Reconstruction (ASR) for offline EEG artifact correction. The pipeline processes resting-state and contaminated recordings, identifies low-amplitude intrinsic mode functions (IMFs), reconstructs a cleaned signal and evaluates the result separately for artifact and clean intervals.

The module provides:

- Joint decomposition of multichannel EEG into IMFs.
- IMF grouping based on resting-state calibration ranges.
- ASR covariance calibration and component-variance thresholds.
- Smooth overlap-add reconstruction with Hann weighting.
- EDF/EDF+ input and output through `pyedflib`.
- Residual timing correction using cross-correlation.
- RMSE, RRMSE, PSD and band-specific RMAE metrics.

The repository includes a MATLAB-compatible Python pipeline and MATLAB utility scripts for comparison.

---

## Index

- [Installation](#installation)
- [Problem Statement, Notation and Nomenclature](#problem-statement-notation-and-nomenclature)
- [Pipeline](#pipeline)
- [API](#api)
- [Examples and Results](#examples-and-results)
- [Repository Structure](#repository-structure)
- [About the Authors](#about-the-authors)
- [Acknowledgment](#acknowledgment)
- [Contribute](#contribute)
- [References](#references)
- [License](#license)

---

## Installation

Python 3.10 or later is recommended. Install the numerical and EDF dependencies:

```bash
python -m pip install numpy scipy matplotlib pyedflib
```

The MATLAB utilities in `MEMD-ASR-Data_And_Results/Utils` require MATLAB and the signal-processing/data dependencies used by the original scripts.

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

Let $\mathbf{x}(t)\in\mathbb{R}^{C}$ denote a multichannel EEG recording with $C$ channels and $N$ samples. MEMD decomposes the recording jointly into intrinsic mode functions:

$$
\mathbf{x}(t)=\sum_{m=1}^{M}\mathbf{i}_m(t)+\mathbf{r}(t).
$$

For a calibration range $q_c$ in channel $c$ and mode range $q_c(m)$, the implementation identifies a low-amplitude mode when

$$
q_c(m)<0.1\,q_c.
$$

A mode is included in the artifact-cleaned grouping when this criterion is met on any channel. The remaining implementation stages apply ASR in the multichannel covariance domain.

For resting-state covariance matrices $\mathbf{R}_{k}$, ASR estimates a geometric reference and an eigenbasis:

$$
\mathbf{R}=\operatorname{median}_{\mathrm{geom}}(\mathbf{R}_k),
\qquad
\mathbf{R}=\mathbf{M}\Lambda\mathbf{M}^{\mathsf T}.
$$

For component $j$, clean log-variance is summarized by median $\mu_j$ and median absolute deviation $\sigma_j$. The variance threshold is

$$
T_j=\exp(\mu_j+k\sigma_j),
$$

where $k$ is the ASR cutoff parameter. Windows exceeding the thresholds are attenuated, and overlapping outputs are blended to reduce discontinuities.

The evaluation framework compares contaminated $\mathbf{x}_{a}$ and cleaned $\mathbf{x}_{c}$ against a resting-state reference $\mathbf{x}_{r}$:

$$
\operatorname{RRMSE}=
\sqrt{
\frac{\sum_t\|\mathbf{x}_{c}(t)-\mathbf{x}_{r}(t)\|_2^2}
{\sum_t\|\mathbf{x}_{r}(t)\|_2^2}
}.
$$

The implementation also reports RMSE, log-spectral distance and band-wise relative mean absolute error for delta, theta, alpha, beta and gamma bands.

> [!NOTE]
> The current Python MEMD code is a practical MATLAB-aligned port. It uses Hammersley-like direction sampling, cubic-spline envelopes and a simplified stopping procedure. Numerical agreement with an external MEMD or native ASR implementation should be established before scientific use.

[▲ Index](#index)

---

## Pipeline

The offline workflow is:

1. Read contaminated and resting-state EDF recordings.
2. Verify channel counts and sampling rates.
3. Concatenate resting-state and contaminated data.
4. Use the resting portion as ASR calibration data.
5. Decompose all channels jointly.
6. Group low-amplitude IMFs and reconstruct the cleaned signal.
7. Estimate residual latency with normalized cross-correlation.
8. Separate artifact and clean intervals.
9. Compute epoch-wise and overall metrics.
10. Export cleaned EDF and JSON/CSV results.

The entry point is [`MAIN_MEMD_pipeline_matlablike_.py`](MAIN_MEMD_pipeline_matlablike_.py). Update `mainDataFolder`, `mainOutFolder`, `subjectList`, sampling frequency and EDF filenames in `main()` for a local dataset.

```bash
python MAIN_MEMD_pipeline_matlablike_.py
```

[▲ Index](#index)

---

## API

| Function | Purpose |
| :--- | :--- |
| [`namemd`](#namemd) | Joint multivariate decomposition into IMFs |
| [`memd_asr`](#memd_asr) | MEMD grouping and ASR processing |
| [`asr_calibrate`](#asr_calibrate) | Learn covariance and component thresholds |
| [`asr_process`](#asr_process) | Attenuate excessive component variance |
| [`eval_metrics`](#eval_metrics) | Channel-wise RMSE, RRMSE and spectral metrics |
| [`eval_metrics_over_epochs`](#eval_metrics_over_epochs) | Aggregate epoch-level metrics |
| [`read_edf_pyedflib`](#edf-io) | Read EDF/EDF+ samples |
| [`write_edf_pyedflib`](#edf-io) | Write cleaned EDF/EDF+ data |

### namemd

```python
namemd(x, ndir=64, stop_tol=0.075, max_sift=200, max_imfs=100)
```

Accepts `x` as `(N, C)` or `(C, N)` and returns a list of multichannel IMF arrays.

### memd_asr

```python
cleaned_signal, latency_memd, latency_cal_asr, latency_rec_asr = memd_asr(
    signal, cal_int, k, samp_r, w=0.5
)
```

- `signal`: multichannel samples shaped `(N, C)`.
- `cal_int`: calibration sample indices; MATLAB-style 1-based indices are converted to 0-based indices.
- `k`: ASR cutoff parameter.
- `samp_r`: sampling rate in Hz.
- `w`: overlap-processing weight.

### asr_calibrate

```python
state = asr_calibrate(
    X, srate, cutoff=5.0,
    window_len=0.5, window_overlap=0.66
)
```

`X` is `(C, N)`. The result is an `ASRState` containing the mixing matrix, component thresholds and processing parameters.

### asr_process

```python
cleaned = asr_process(
    X, srate, state,
    window_len=0.5, lookahead=0.25,
    stepsize=32, maxdims=None
)
```

### eval_metrics

```python
metrics = eval_metrics(
    artifact, denoised, reference, Fs,
    Band=(1, 45), WelchWin=0.5,
    WelchOverlap=50.0, MinLength="shortest"
)
```

Inputs are `(C, N)` arrays. The result contains RMSE, RRMSE, broad-band spectral distance and median band metrics.

### eval_metrics_over_epochs

```python
metrics = eval_metrics_over_epochs(
    contaminated_epochs, cleaned_epochs, reference_epochs, Fs
)
```

Epoch entries must be `(C, N_epoch)` arrays.

### EDF I/O

```python
data, fs, channel_names = read_edf_pyedflib("recording.edf")
write_edf_pyedflib("cleaned.edf", data, fs, channel_names)
```

EDF samples are represented internally as `(C, N)`.

[▲ API](#api) · [▲ Index](#index)

---

## Examples and Results

A sample subject is included under `MEMD-ASR-Data_And_Results/Data/Sub1`:

- `contaminated_data_filt_resamp250.edf`
- `rest_data_filt_resamp250.edf`
- `artifact_info.mat`
- `cal_int.mat`

Generated examples and outputs are stored under:

- `MEMD-ASR-Data_And_Results/MEMDResults`
- `MEMD-ASR-Data_And_Results/Examples/MEMDResults`

The pipeline reports overall artifact-segment and clean-segment metrics, latency metrics, RRMSE values and a full-length time-series figure.

The MATLAB utilities mirror the Python workflow:

- `Utils/memd_asr.m`
- `Utils/asr_calibrate.m`
- `Utils/asr_process.m`
- `Utils/namemd.m`
- `Utils/eval_metrics.m`
- `Utils/eval_metrics_over_epochs.m`

> [!IMPORTANT]
> The bundled EDF and MAT files are research examples, not a general validation dataset. Interpret results with the target recording's annotation quality and clean-rest reference in mind.

[▲ Index](#index)

---

## Repository Structure

```text
MEMD-ASR/
├── MAIN_MEMD_pipeline_matlablike_.py
├── MEMD_ASR_all_functions_matlablike_.py
├── ASR_functions_.py
├── EDF_io_utils_.py
├── T1_timeseries.png
├── MEMD-ASR-Data_And_Results/
│   ├── Data/Sub1/
│   ├── Examples/MEMDResults/
│   ├── MEMDResults/
│   ├── Utils/
│   └── Explanation/
├── media/
└── README.md
```

[▲ Index](#index)

---

## About the Authors

MEMD-ASR was developed within the INTENSE project. Contributor and authorship details should be taken from the repository commit history and the associated project documentation.

## Acknowledgment

This work was conducted within the INTENSE project with financial support from the Italian Ministry of Enterprises and Made in Italy (MIMIT). The implementation adapts and ports MEMD-ASR concepts to an offline Python and MATLAB-oriented EEG-processing workflow.

[INTENSE Biosignal Processing Toolkit](https://github.com/Lucreziadimarino/INTENSE)

## Contribute

Submit reproducible issues and proposed improvements through the [INTENSE repository](https://github.com/Lucreziadimarino/INTENSE/issues). When reporting a problem, include the implementation, EDF sampling/channel information, relevant parameters and a minimal non-sensitive reproduction.

Do not upload private EEG recordings or confidential artifact annotations.

---

## References

Rehman, N., & Mandic, D. P. (2010). Multivariate empirical mode decomposition. *Proceedings of the Royal Society A: Mathematical, Physical and Engineering Sciences*, 466(2117), 1291–1302.

The ASR conventions and artifact-subspace reconstruction principles used by the utility scripts should be cross-checked against the specific MATLAB or original implementation used in a study.

## License

[MIT License](../LICENSE). Preserve project copyright notices and scientific attribution.

[▲ Index](#index)
