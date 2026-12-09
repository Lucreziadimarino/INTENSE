<div align="center">

<img src="intense-logo.png" width="150" alt="INTENSE logo">

# Potato

**Improved Riemannian Potato Field (iRPF) for EEG artifact detection**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](https://github.com/Lucreziadimarino/INTENSE)

</div>

Potato implements the improved Riemannian Potato Field (iRPF) pipeline for EEG quality assessment and artifact detection. It learns covariance-based potato models, evaluates fixed epochs with robust geometric statistics, combines per-potato evidence and estimates a clean/artifact threshold.

The module provides:

- Spatial and spectral potato configurations.
- Riemannian, Euclidean and diagonal-Euclidean covariance features.
- GFRMS outlier rejection and adaptive robust barycenters.
- Fisher, Liptak, Pearson and Tippett p-value combinations.
- Automatic Kneedle thresholding on ordered quality indices.
- Epoch selection and cleaned-signal export.
- Interactive SQI and per-potato diagnostic plots.

The implementation is Python-only and supports Jupyter, Google Colab and direct script execution.

---

## Index

- [Installation](#installation)
- [Problem Statement, Notation and Nomenclature](#problem-statement-notation-and-nomenclature)
- [Project Files](#project-files)
- [API](#api)
- [Examples](#examples)
- [Input and Output](#input-and-output)
- [Customize the Potatoes](#customize-the-potatoes)
- [About the Authors](#about-the-authors)
- [Acknowledgment](#acknowledgment)
- [Contribute](#contribute)
- [References](#references)
- [License](#license)

---

## Installation

Python 3.10 or later is required. From this directory, or in a Colab notebook:

```bash
python -m pip install -r requirements.txt
```

For interactive diagnostic plots:

```python
%matplotlib widget
```

Static plotting can be enabled with:

```python
%matplotlib inline
```

Keep all Python modules in the same folder or add the folder to `PYTHONPATH`.

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

Let $\mathbf{X}\in\mathbb{R}^{N\times C}$ be a continuous multichannel EEG recording with $N$ samples and $C$ channels. The recording is divided into epochs:

$$
\mathbf{E}_e=\mathbf{X}_{[t_e:t_e+W)},
$$

where $W$ is the epoch length in samples.

For every epoch and potato, the selected channels are band-pass filtered and converted into covariance matrices $\mathbf{C}_e\in\mathcal S_{++}^{d}$.

### Potato distance models

A potato is trained by estimating a robust barycenter $\mathbf{G}$ and the distribution of distances $d(\mathbf{C}_e,\mathbf{G})$. The implementation supports:

- `riemann`: affine-invariant Riemannian distance.
- `euclid`: Euclidean covariance distance.
- `diageuclid`: diagonal-only Euclidean distance.
- `phop`: power-of-Hermitian-positive proxy.

The Riemannian squared distance is

$$
d_R^2(\mathbf C,\mathbf G)
=\left\|\log\left(\mathbf G^{-1/2}\mathbf C\mathbf G^{-1/2}\right)\right\|_F^2.
$$

Training can reject GFRMS outliers and update the robust geometric barycenter.

### p-values and combined quality index

Each potato produces an epoch-wise p-value $p_{e,j}$ from its fitted geometric mean and geometric standard deviation. Potato p-values are combined using Fisher, Liptak/Stouffer and Tippett meta-combination, among the available options. The default pipeline uses Liptak and Fisher combinations followed by Tippett meta-combination.

Smaller p-values represent stronger evidence that an epoch is abnormal. The sorted p-values are passed to a Kneedle-style estimator that identifies the clean/artifact threshold.

> [!NOTE]
> iRPF is an artifact-detection and epoch-quality framework, not a signal-correction or reconstruction method. The text export concatenates selected non-artifact-like epochs and does not modify the original samples.

[▲ Index](#index)

---

## Project Files

| File | Purpose |
| :--- | :--- |
| [`full_irpf_python_only.py`](full_irpf_python_only.py) | iRPF models, covariance features, p-value combinations and thresholding |
| [`run_irpf.py`](run_irpf.py) | Text-file I/O, epoch selection and pipeline execution |
| [`irpf_utils.py`](irpf_utils.py) | Filtering, epoching, GFRMS and configuration conversion |
| [`potato_config.py`](potato_config.py) | Default potato definitions and artifact targets |
| [`diagnostic_plot.py`](diagnostic_plot.py) | Interactive SQI and potato-activation plots |
| [`example_irpf.ipynb`](example_irpf.ipynb) | Guided Jupyter/Colab example |
| [`requirements.txt`](requirements.txt) | Python dependencies |

[▲ Index](#index)

---

## API

| Function | Purpose |
| :--- | :--- |
| [`run_pipeline`](#run_pipeline) | Load data, run iRPF and save selected epochs/results |
| [`FullIRPF.fit_transform`](#fullirpf) | Train and evaluate the configured potato field |
| [`cfg_to_potato_config`](#potato-configuration) | Convert dictionaries to `PotatoConfig` objects |
| [`plot_diagnostics`](#interactive-diagnostic-plot) | Visualize ordered epochs and potato activations |
| [`save_result_outputs`](#fullirpf) | Save numeric iRPF outputs |

### run_pipeline

```python
from run_irpf import run_pipeline

run = run_pipeline(
    sensor_file="/content/sensors.txt",
    eeg_file="/content/recording.txt",
    output_dir="/content/potato_output",
    sr=512,
    wl=512,
    slide=0,
    epoch_save_mode="from_ordered_epoch",
    save_from_ordered_epoch=5,
)
```

| Parameter | Meaning |
| :--- | :--- |
| `sensor_file` | Sensor names separated by spaces, commas or tabs |
| `eeg_file` | Numeric samples; rows are samples and columns are channels |
| `output_dir` | Directory for cleaned text and numeric result files |
| `sr` | Sampling rate in Hz |
| `wl` | Epoch length in samples |
| `slide` | Epoch step in samples; `0` means non-overlapping epochs |
| `gfrms_upper_limit` | Upper GFRMS rejection limit |
| `epoch_save_mode` | `"after_threshold"`, `"from_ordered_epoch"`, `"best_n"` or `"all"` |
| `n_best_epochs` | Number of epochs used by `"best_n"` |
| `save_from_ordered_epoch` | 1-based ordered epoch used by `"from_ordered_epoch"` |
| `show_plot` | Display the SQI plot |

The returned dictionary contains the iRPF result, ordered epochs, selected epochs, threshold epoch and output paths.

Supported epoch-selection modes:

- `"after_threshold"`: epochs after the iRPF/Kneedle threshold.
- `"from_ordered_epoch"`: epochs starting from a 1-based ordered epoch.
- `"best_n"`: the requested number of epochs with the highest SQI.
- `"all"`: all sorted epochs.

### FullIRPF

```python
from full_irpf_python_only import FullIRPF

irpf = FullIRPF(
    sensors=sensors,
    potato_configs=potato_configs,
    sr=512,
    wl=512,
    slide=0,
)
result = irpf.fit_transform(X)
```

`X` is `(N, C)`. The `IRPFResult` contains p-values, SQI values, clean/artifact masks, GFRMS values and epoch segments.

### Potato configuration

Edit `IRPF_CONFIG` in `potato_config.py`:

```python
{
    "name": "p1_ocular_cov_riemann",
    "family": "ocular",
    "channels": ["FP1", "FP2", "FZ"],
    "low_freq": 0.5,
    "high_freq": 10.0,
    "metric": "riemann",
    "normalization": "trace",
    "target": "frontal ocular covariance",
    "diag_only": False,
}
```

Channel names must match the sensor file. Configurations requiring unavailable channels are skipped automatically.

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Default pipeline

Edit `SR`, `WL`, `SLIDE`, `DB_DIR`, `SENSOR_FILE`, `EEG_FILE` and `OUTPUT_DIR` in `run_irpf.py`, then run:

```bash
python run_irpf.py
```

For explicit notebook parameters:

```python
from run_irpf import run_pipeline

run = run_pipeline(
    sensor_file="/content/8 canali.txt",
    eeg_file="/content/recording.txt",
    output_dir="/content/potato_output",
    sr=512,
    wl=512,
    slide=0,
)
```

### Example 2 — Interactive diagnostics

```python
from diagnostic_plot import plot_diagnostics
from potato_config import IRPF_CONFIG
from run_irpf import SR

plot_diagnostics(
    result=run["result"],
    sorted_epochs=run["epochs_sorted"],
    sensors=run["sensors"],
    sr=SR,
    threshold_epoch=run["threshold_epoch"],
    potato_config=IRPF_CONFIG,
)
```

The plot shows the concatenated EEG in SQI order and a `-log10(p)` heatmap for every potato.

### Example 3 — Notebook

Open [`example_irpf.ipynb`](example_irpf.ipynb) in Jupyter or Google Colab for a guided workflow.

[▲ Index](#index)

---

## Input and Output

### Sensor file

The sensor file contains channel names separated by spaces, commas or tabs. A line containing only the channel count is ignored.

```text
8
FP1 FP2 FZ C5 CZ C6 O1 O2
```

### EEG file

The EEG file must contain one sample per row and one channel per column. Numeric whitespace, comma and tab delimiters are supported. Non-numeric header lines are skipped.

### Output files

The selected epochs are concatenated and saved as a tab-delimited text file with a channel-name header. The filename contains the selection mode and range.

The `<recording>_full_irpf_results` directory contains the numeric iRPF outputs written by `save_result_outputs`, including p-values, masks and result summaries.

---

## Customize the Potatoes

The default configuration covers:

- Ocular covariance and amplitude.
- Frontal, central and occipital local covariance/contact.
- Low/mid-frequency frontal, central and occipital transients.
- Frontal and posterior high-frequency muscle activity.
- Global covariance and amplitude changes.

Potatoes requiring unavailable channels are skipped. At least one configured potato must match the recording.

[▲ Index](#index)

---

## About the Authors

The improved Riemannian Potato Field methodology is attributed to the INTENSE project contributors and the original Riemannian potato-field research. Refer to the repository commit history for implementation authorship and contacts.

## Acknowledgment

This work was conducted within the INTENSE project with financial support from the Italian Ministry of Enterprises and Made in Italy (MIMIT). The Python implementation adapts potato-field and quality-index conventions to a standalone notebook/script workflow.

[INTENSE Biosignal Processing Toolkit](https://github.com/Lucreziadimarino/INTENSE)

## Contribute

Submit reproducible issues and proposed improvements through the [INTENSE repository](https://github.com/Lucreziadimarino/INTENSE/issues). When reporting a problem, include the sensor configuration, epoch parameters, potato names and a minimal non-sensitive reproduction.

Do not upload private EEG recordings or subject-identifying layouts.

---

## References

Congedo, M., Barachant, A., & Bhatia, R. (2017). Riemannian geometry for EEG-based brain-computer interfaces: A primer and a review. *Brain-Computer Interfaces*, 4(3), 155–174.

Barachant, A., Bonnet, S., Congedo, M., & Jutten, C. (2010). Common spatial pattern revisited by Riemannian geometry. *2010 IEEE 10th International Workshop on Machine Learning for Signal Processing*, 472–478.

## License

[MIT License](../LICENSE). Preserve original copyright notices and scientific attribution.

[▲ Index](#index)
