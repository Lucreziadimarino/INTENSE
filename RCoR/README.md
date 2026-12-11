
<div align="center">

<img src="../assets/logos/intense.png" width="150" alt="INTENSE logo">

# RCoR — Riemannian Co-Registration

**Spatial alignment of covariance-based EEG representations through Riemannian geometry and nuclear-norm optimization**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](../LICENSE)
[![INTENSE](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)](../)

</div>

---

## Overview

Riemannian Co-Registration (RCoR) is an open-source Python package for the alignment of symmetric positive-definite (SPD) matrices through the construction of a common orthogonal eigenvector basis.

In electroencephalographic (EEG) signal analysis, covariance and co-spectral matrices provide compact representations of the spatial relationships between EEG channels.

However, inter-subject and inter-session variability may affect the comparability of these representations and the identification of common neurophysiological patterns across individuals and recording conditions.

The methodology combines eigendecomposition, eigenvector sign synchronization, nuclear-norm optimization, construction of a common orthogonal basis, and reconstruction of SPD matrices while preserving their individual eigenvalue distributions.

Although particularly relevant to covariance-based EEG analysis, the methodology can be applied to collections of SPD matrices arising from other multivariate signal processing applications.

Within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, RCoR contributes to the development of **software for generalization in biosignal classification**.

This research activity focuses on the development of software for biosignal feature extraction and the identification of classification strategies that are increasingly robust to inter-subject and inter-session variability.

RCoR addresses variability in the spatial structure of EEG representations by aligning individual covariance or co-spectral matrices within a common orthogonal eigenvector basis.

This approach complements frequency-domain alignment strategies supported by [PeakFrequency](../PeakFrequency/), which provides estimates of individual characteristic oscillatory frequencies.

Additional theoretical background is provided in the [doctoral thesis by Jacopo Schiavon](https://hdl.handle.net/11577/3449438).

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
cd INTENSE/RCoR
```

Install the package:

```bash
python -m pip install -e .
```

To install the additional dependencies required for the visualization examples, use:

```bash
python -m pip install -e ".[plot]"
```

### Dependencies

| Package | Purpose |
| :--- | :--- |
| NumPy | Numerical computations, matrix operations, eigendecomposition, and singular value decomposition |
| SciPy | Generalized eigenvalue decomposition and computation of affine-invariant Riemannian distances in the examples |
| Matplotlib | Visualization of original and registered SPD matrices |

SciPy and Matplotlib are optional dependencies required for the visualization examples.

### Importing the package

```python
from rcor_nuclear import (
    rr,
    rr_from_evd,
    nuclearnorm,
    RCoRDetails
)
```

[▲ Index](#index)

---

## Problem Statement, Notation and Nomenclature

Symmetric positive-definite matrices are widely used to represent covariance information in multivariate signal processing.

In EEG applications, covariance and co-spectral matrices encode spatial relationships between recording channels and provide mathematical representations suitable for Riemannian geometry-based analysis.

However, EEG representations associated with different individuals or recording sessions may exhibit different eigenvector orientations, potentially affecting their comparability.

Inter-subject variability may arise from differences in neural activity, anatomical characteristics, and head volume conductor properties, influencing the spatial distribution of electrical potentials measured at the scalp.

Riemannian Co-Registration relies on the assumption that common spatial structures may be present across individuals but partially obscured by subject-specific variability.

The methodology addresses this issue by constructing a shared orthogonal eigenvector basis while retaining the individual eigenvalue spectra of the original matrices.

The theoretical foundations of Riemannian Co-Registration are discussed in [[1]](#ref1).

### Notation

Consider a collection of real symmetric positive-definite matrices:

```math
\mathcal{C}=
\left\{C_1,C_2,\ldots,C_n\right\},
\qquad C_i\in\mathcal{S}_{++}^{d}
```

where:

- $`n`$ denotes the number of matrices;
- $`d`$ denotes their common dimension;
- $`\mathcal{S}_{++}^{d}`$ denotes the space of real symmetric positive-definite matrices of dimension $`d\times d`$.

Each matrix admits the following eigendecomposition:

```math
C_i=U_i\Lambda_iU_i^{\mathsf T}
```

where:

```math
U_i\in O(d)
```

is an orthogonal matrix containing the eigenvectors, and

```math
\Lambda_i=
\mathrm{diag}(\lambda_{i1},\ldots,\lambda_{id})
```

is the diagonal matrix of strictly positive eigenvalues.

The eigenvalues are arranged in descending order:

```math
\lambda_{i1}\geq\lambda_{i2}
\geq\ldots\geq\lambda_{id}>0
```

The columns of each eigenvector matrix are ordered consistently with the corresponding eigenvalues.

Each eigenvector is defined up to its sign. Consequently, the same SPD matrix can be represented using different sign configurations of its eigenvector basis.

Let

```math
S_i=
\mathrm{diag}(s_{i1},\ldots,s_{id}),
\qquad s_{ij}\in\{-1,+1\}
```

denote a diagonal sign matrix.

The eigendecomposition remains unchanged under the transformation:

```math
C_i=
(U_iS_i)\Lambda_i(U_iS_i)^{\mathsf T}
```

This sign ambiguity must be addressed before constructing a representative common eigenvector basis.

### Eigenvector Sign Synchronization

The objective is to identify a sign configuration that promotes agreement between the eigenvector bases of the input matrices.

Define the signed sum:

```math
A(S)=\sum_{i=1}^{n}U_iS_i
```

The signs of the first matrix are fixed:

```math
S_1=I_d
```

where $`I_d`$ denotes the identity matrix.

This establishes a global sign convention and removes redundant sign configurations.

The synchronization problem is formulated through maximization of the nuclear norm:

```math
\max_{S_2,\ldots,S_n}
\left\|A(S)\right\|_*
```

The nuclear norm is defined as the sum of the singular values:

```math
\left\|A(S)\right\|_*=
\sum_{k=1}^{d}\sigma_k(A(S))
```

where $`\sigma_k`$ denotes the k-th singular value.

For fixed sign matrices, the associated orthogonal alignment problem can be expressed as:

```math
\min_{\Gamma\in O(d)}
\sum_{i=1}^{n}
\left\|U_iS_i-\Gamma\right\|_F^2
=
2nd-2\left\|A(S)\right\|_*
```

where $`\|\cdot\|_F`$ denotes the Frobenius norm.

Maximizing the nuclear norm therefore corresponds to minimizing the aggregate squared Frobenius discrepancy between the signed eigenvector bases and their optimal common orthogonal representation.

### Column-Wise Initialization

The initial eigenvector sign configuration is determined independently for each eigenvector index.

Let $`u_{ij}`$ denote the j-th eigenvector of matrix $`C_i`$.

For each column, the initialization solves:

```math
\max_{s_{2j},\ldots,s_{nj}}
\left\|
\sum_{i=1}^{n}s_{ij}u_{ij}
\right\|_2^2
```

subject to:

```math
s_{1j}=1,
\qquad
s_{ij}\in\{-1,+1\}
```

All admissible sign configurations are considered for each eigenvector index.

With the first sign fixed, the number of possible configurations per column is:

```math
2^{n-1}
```

Since the squared Frobenius norm separates across columns, this initialization maximizes:

```math
\left\|A(S)\right\|_F^2
=
\sum_{j=1}^{d}
\left\|
\sum_{i=1}^{n}s_{ij}u_{ij}
\right\|_2^2
```

The resulting sign configuration provides the starting point for the nuclear-norm refinement.

### Nuclear-Norm Refinement

Starting from the column-wise initialization, the algorithm applies iterative coordinate-wise sign updates.

For each sign variable associated with matrices other than the first, the algorithm evaluates the effect of reversing its sign.

The corresponding update affects only the associated column of the signed sum:

```math
A_{:,j}^{\mathrm{new}}
=
A_{:,j}-2s_{ij}u_{ij}
```

A candidate sign change is accepted when:

```math
\left\|A^{\mathrm{new}}\right\|_*
-
\left\|A\right\|_*
>
\mathrm{tol}
```

where `tol` denotes the numerical acceptance threshold.

The refinement terminates when:

- A complete pass produces no accepted sign changes;
- The maximum number of refinement passes, specified by `maxiter`, is reached.

The procedure progressively improves the nuclear-norm objective through individual sign changes.

The refinement is greedy and does not guarantee a globally optimal nuclear-norm solution.

### Common Orthogonal Basis

After sign synchronization, the singular value decomposition of the optimized signed sum is computed:

```math
A(S)=P\Sigma Q^{\mathsf T}
```

The common orthogonal basis is obtained from its polar factor:

```math
\Gamma=PQ^{\mathsf T}
```

By construction:

```math
\Gamma^{\mathsf T}\Gamma=I_d
```

The matrix $`\Gamma`$ provides a shared orthogonal eigenvector basis for the registered SPD matrices.

### Reconstruction of Registered SPD Matrices

Each original SPD matrix is reconstructed using its ordered eigenvalues and the common orthogonal basis:

```math
G_i=
\Gamma\Lambda_i\Gamma^{\mathsf T}
```

Equivalently, the registration can be expressed through a matrix-specific orthogonal transformation:

```math
R_i=
\Gamma(U_iS_i)^{\mathsf T}
```

such that:

```math
R_iR_i^{\mathsf T}=I_d
```

and

```math
G_i=
R_iC_iR_i^{\mathsf T}
```

The registered collection is therefore:

```math
\mathcal{G}=
\left\{G_1,G_2,\ldots,G_n\right\}
```

The transformation preserves the eigenvalue spectrum of each original matrix:

```math
\mathrm{eig}(G_i)=\mathrm{eig}(C_i)
```

All registered matrices are expressed in the same orthogonal eigenvector basis.

Consequently, differences between the registered matrices arise from their individual ordered eigenvalue distributions rather than differences in their eigenvector orientations.

The registered matrices are simultaneously diagonalizable and commute pairwise:

```math
G_iG_j=G_jG_i
```

### Reference SPD Matrix

A reference matrix is constructed using the componentwise geometric mean of the ordered eigenvalues.

For each eigenvalue index:

```math
\ell_j=
\left(
\prod_{i=1}^{n}\lambda_{ij}
\right)^{1/n}
```

Equivalently, the geometric mean can be computed in logarithmic coordinates:

```math
\ell_j=
\exp\left(
\frac{1}{n}
\sum_{i=1}^{n}\log\lambda_{ij}
\right)
```

The reference eigenvalue matrix is defined as:

```math
\Lambda_{\mathrm{ref}}=
\mathrm{diag}(\ell_1,\ldots,\ell_d)
```

The final reference SPD matrix is:

```math
M=
\Gamma\Lambda_{\mathrm{ref}}
\Gamma^{\mathsf T}
```

The reference matrix shares the common eigenvector basis with all registered matrices.

It corresponds to the affine-invariant geometric mean of the registered collection, whose matrices are simultaneously diagonalizable.

It should not be confused with the arithmetic mean or, in general, the affine-invariant geometric mean of the original unregistered matrices.

### Spatial Alignment of EEG Representations

Riemannian Co-Registration can be applied to covariance-based or co-spectral representations of EEG activity.

Consider a collection of subject-specific covariance matrices:

```math
\mathcal{C}=
\left\{
C_1,C_2,\ldots,C_n
\right\}
```

where each matrix describes the spatial covariance structure associated with an individual EEG representation.

The co-registration procedure transforms these matrices into a common orthogonal eigenvector basis:

```math
C_i
\longmapsto
G_i=
\Gamma\Lambda_i\Gamma^{\mathsf T}
```

This transformation removes differences in eigenvector orientation while preserving the ordered eigenvalues of each input matrix.

In frequency-domain EEG analysis, the methodology can also be applied to real symmetric positive-definite co-spectral matrices associated with specific frequency bands.

Let

```math
\mathbf{S}_s(f_k)
```

denote the cross-spectral matrix associated with subject s at frequency bin k.

A band-specific co-spectral representation can be obtained by averaging the real parts of the cross-spectral matrices within a selected frequency interval:

```math
C_{s,b}
=
\frac{1}{N_b}
\sum_{k\in\mathcal{B}_b}
\mathrm{Re}
\left(
\mathbf{S}_s(f_k)
\right)
```

where:

- $`s`$ denotes the subject index;
- $`b`$ denotes the frequency-band index;
- $`\mathcal{B}_b`$ denotes the set of frequency bins belonging to frequency band b;
- $`N_b`$ denotes the number of frequency bins within the selected band.

The resulting matrices must satisfy the positive-definiteness requirements of the RCoR algorithm.

For a given frequency band, the collection of subject-specific matrices can then be co-registered within a common orthogonal eigenvector basis.

```math
G_{s,b}
=
\Gamma_b
\Lambda_{s,b}
\Gamma_b^{\mathsf T}
```

The diagonal elements of the registered co-spectral matrices provide the channel-wise power features of the aligned representation:

```math
P_{s,b,c}^{\mathrm{reg}}
=
[G_{s,b}]_{cc}
```

where $`c`$ denotes the channel index.

These features describe the registered representation and should not be interpreted as unchanged spectral power measurements from the original electrode signals.

The preservation of eigenvalues also implies preservation of the trace:

```math
\mathrm{tr}(G_{s,b})
=
\mathrm{tr}(C_{s,b})
```

However, individual diagonal elements and off-diagonal elements are generally modified by the registration.

Spatial alignment is intended to address inter-subject variability associated with differences in the spatial organization of EEG covariance representations.

This approach complements frequency-domain alignment strategies supported by [PeakFrequency](../PeakFrequency/).

While RCoR operates on the spatial structure of matrix representations, PeakFrequency provides individual spectral peak estimates that can be used to adapt spectral representations to a common reference frequency.

The two strategies can be applied independently or combined within a broader EEG processing pipeline.

### Numerical Considerations

> [!NOTE]
> All input matrices must be real, finite, symmetric, strictly positive definite, and have the same dimension.
>
> For EEG covariance and co-spectral matrices, channel ordering must be consistent across all input matrices.
>
> Complex-valued cross-spectral matrices cannot be supplied directly to the real-valued RCoR implementation.
>
> The column-wise initialization involves an exhaustive search whose computational cost grows exponentially with the number of input matrices.
>
> Repeated or nearly repeated eigenvalues may introduce eigenvector ambiguities beyond simple sign changes.
>
> RCoR preserves individual matrix eigenvalues but generally modifies their diagonal and off-diagonal elements.
>
> Spatial alignment is intended to mitigate variability in covariance-based representations. Its suitability depends on the investigated EEG features and the specific research application.
>
> For classification applications, the co-registration procedure must be integrated into the experimental protocol without introducing information leakage between training and test data.

[▲ Index](#index)

---

## API

The package provides three main computational functions and a data structure for accessing intermediate results.

| Function or class | Description |
| :--- | :--- |
| [`rr`](#rr) | Riemannian Co-Registration of a collection of SPD matrices |
| [`rr_from_evd`](#rr_from_evd) | Riemannian Co-Registration from precomputed eigendecompositions |
| [`nuclearnorm`](#nuclearnorm) | Computation of the nuclear norm of a square matrix |
| [`RCoRDetails`](#rcordetails) | Data structure containing intermediate and final computational results |

### rr

```python
rr(
    matrices,
    *,
    tol=1e-12,
    maxiter=100,
    return_details=False
)
```

Performs Riemannian Co-Registration directly from a collection of SPD matrices.

The function computes the eigendecomposition of each input matrix, orders its eigenvalues in descending order, synchronizes eigenvector signs, constructs the common basis, and reconstructs the registered matrices.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `matrices` | Collection of SPD matrices with shape `(n, d, d)` |
| `tol` | Minimum nuclear-norm improvement required to accept a sign change |
| `maxiter` | Maximum number of nuclear-norm refinement passes |
| `return_details` | Return intermediate computational results instead of the default output tuple |

#### Returns

```python
M, Gamma, G
```

| Output | Description |
| :--- | :--- |
| `M` | Reference SPD matrix with shape `(d, d)` |
| `Gamma` | Common orthogonal eigenvector basis with shape `(d, d)` |
| `G` | Registered SPD matrices with shape `(n, d, d)` |

If `return_details=True`, the function returns an instance of `RCoRDetails`.

### rr_from_evd

```python
rr_from_evd(
    eigenvalues,
    eigenvectors,
    *,
    tol=1e-12,
    maxiter=100,
    return_details=False
)
```

Performs Riemannian Co-Registration using previously computed eigendecompositions.

This interface allows the eigendecomposition stage to be performed independently of the sign synchronization and matrix registration stages.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `eigenvalues` | Strictly positive eigenvalues with shape `(n, d)`, ordered from largest to smallest |
| `eigenvectors` | Corresponding orthogonal eigenvector bases with shape `(n, d, d)` |
| `tol` | Minimum nuclear-norm improvement required to accept a sign change |
| `maxiter` | Maximum number of nuclear-norm refinement passes |
| `return_details` | Return intermediate computational results instead of the default output tuple |

Eigenvectors must be stored as columns and must correspond to the ordering of the supplied eigenvalues.

The caller is responsible for ensuring that the supplied eigenvectors form valid orthogonal bases.

#### Returns

```python
M, Gamma, G
```

The returned quantities have the same meaning and dimensions as those provided by `rr`.

### nuclearnorm

```python
nuclearnorm(A)
```

Computes the nuclear norm of a real square matrix.

The implementation evaluates the eigenvalues of the matrix product:

```math
AA^{\mathsf T}
```

The nuclear norm is obtained as:

```math
\left\|A\right\|_*=
\sum_{k=1}^{d}
\sqrt{\max(\mu_k,0)}
```

where $`\mu_k`$ denotes the k-th eigenvalue of $`AA^{\mathsf T}`$.

Small negative numerical values arising from floating-point round-off are clipped to zero before computing the square roots.

#### Parameters

| Parameter | Description |
| :--- | :--- |
| `A` | Real square matrix of shape `(d, d)` |

#### Returns

| Output | Description |
| :--- | :--- |
| Nuclear norm | Floating-point scalar representing the sum of the singular values |

### RCoRDetails

When the option `return_details=True` is specified, the algorithm returns a data structure containing the final results and intermediate computational quantities.

| Field | Description |
| :--- | :--- |
| `M` | Reference SPD matrix |
| `Gamma` | Common orthogonal eigenvector basis |
| `G` | Registered SPD matrices |
| `eigenvalues` | Ordered eigenvalues of the original matrices |
| `eigenvectors` | Original eigenvector bases |
| `signs_initial` | Sign configuration after column-wise initialization |
| `signs_final` | Final sign configuration after refinement |
| `A_initial` | Initial signed sum |
| `A_final` | Final signed sum |
| `nuclear_initial` | Nuclear norm before refinement |
| `nuclear_final` | Nuclear norm after refinement |
| `passes` | Number of refinement passes performed |
| `converged` | Indicates whether the implementation met its convergence criterion |

These quantities support the inspection and interpretation of the computational procedure.

[▲ API](#api) · [▲ Index](#index)

---

## Examples

### Example 1 — Co-registration of SPD matrices

The following example demonstrates the basic functionality of RCoR using two synthetic SPD matrices.

```python
import numpy as np
from rcor_nuclear import rr

C = np.stack([
    np.diag([5.0, 2.0, 0.5]),
    np.array([
        [3.0, 0.4, 0.0],
        [0.4, 2.0, 0.2],
        [0.0, 0.2, 0.9]
    ])
])

M, Gamma, G = rr(C)

print("Reference matrix:")
print(M)

print("Common orthogonal basis:")
print(Gamma)

print("Registered matrices:")
print(G)

print("Output shapes:")
print(M.shape)
print(Gamma.shape)
print(G.shape)
```

The expected output dimensions are:

```text
(3, 3)
(3, 3)
(2, 3, 3)
```

The example illustrates the transformation of a collection of SPD matrices into a common orthogonal eigenvector basis.

The eigenvalues of the original and registered matrices can be compared using:

```python
for i in range(len(C)):

    original_eigenvalues = np.linalg.eigvalsh(C[i])
    registered_eigenvalues = np.linalg.eigvalsh(G[i])

    print(
        f"Matrix {i + 1}:",
        np.allclose(
            original_eigenvalues,
            registered_eigenvalues
        )
    )
```

The corresponding eigenvalue distributions are preserved up to numerical precision.

### Example 2 — Inspection of intermediate results

The optional diagnostic interface provides access to intermediate quantities associated with eigenvector sign synchronization and nuclear-norm optimization.

Using the matrices defined in Example 1:

```python
from rcor_nuclear import rr

details = rr(C, return_details=True)

print("Initial nuclear norm:")
print(details.nuclear_initial)

print("Final nuclear norm:")
print(details.nuclear_final)

print("Refinement passes:")
print(details.passes)

print("Convergence status:")
print(details.converged)
```

The initial and final nuclear norms provide information about the evolution of the optimization objective.

### Example 3 — Visualization of Riemannian Co-Registration

The [visualization example](examples/demo_scatter.py) demonstrates Riemannian Co-Registration using a reproducible collection of synthetic SPD matrices.

The example uses the following parameters:

| Parameter | Value |
| :--- | :--- |
| Number of SPD matrices | 12 |
| Matrix dimension | 8 × 8 |
| Distance metric | Affine-invariant Riemannian distance |
| Dimensionality reduction | Classical multidimensional scaling |
| Visualization dimension | 2 |

Pairwise affine-invariant Riemannian distances are computed between the original and registered matrices.

For two SPD matrices, the distance is defined as:

```math
\delta_R(C_i,C_j)
=
\left\|
\log\left(
C_i^{-1/2}C_jC_i^{-1/2}
\right)
\right\|_F
```

Equivalently:

```math
\delta_R(C_i,C_j)
=
\sqrt{
\sum_{k=1}^{d}
\log^2(\eta_k)
}
```

where $`\eta_k`$ denotes the generalized eigenvalues associated with the matrix pair.

Classical multidimensional scaling (MDS) is applied to the pairwise distance matrix to obtain a two-dimensional representation of:

- Original SPD matrices;
- Registered SPD matrices;
- Arithmetic mean of the original matrices;
- RCoR reference SPD matrix.

<div align="center">

<img src="assets/scatter_example_python.png"
     width="90%"
     alt="Riemannian Co-Registration of synthetic SPD matrices">

<br>

<sub><b>Figure 1.</b> Two-dimensional multidimensional scaling representation of the affine-invariant Riemannian distances between original and registered SPD matrices, including their corresponding arithmetic and RCoR reference matrices.</sub>

</div>

<br>

Run the example using:

```bash
python examples/demo_scatter.py
```

A Jupyter notebook is also provided in [`examples/demo_scatter.ipynb`](examples/demo_scatter.ipynb).

### Example 4 — Spatial alignment of EEG spectral features

The following example illustrates how RCoR can be integrated into an EEG spectral analysis pipeline.

Consider a collection of real symmetric positive-definite co-spectral matrices corresponding to a common frequency band across subjects.

Each matrix has shape:

```text
(number of channels, number of channels)
```

The complete collection is represented by an array of shape:

```text
(number of subjects, number of channels, number of channels)
```

```python
import numpy as np
from rcor_nuclear import rr

# Precomputed subject-specific co-spectral matrices
C = np.load("cospectral_matrices.npy")

# Co-registration
M, Gamma, G = rr(C)

# Original channel-wise band power
power_original = np.diagonal(
    C,
    axis1=-2,
    axis2=-1
).copy()

# Channel-wise band power in the registered representation
power_registered = np.diagonal(
    G,
    axis1=-2,
    axis2=-1
).copy()

print("Original feature shape:")
print(power_original.shape)

print("Registered feature shape:")
print(power_registered.shape)
```

The resulting feature matrices have shape:

```text
(number of subjects, number of channels)
```

This example illustrates the use of RCoR as a spatial alignment component within a broader EEG feature extraction pipeline.

When combined with frequency-domain alignment, the co-spectral matrices can be estimated from spectral representations previously aligned using individual peak frequencies obtained through [PeakFrequency](../PeakFrequency/).

> [!NOTE]
> The visualization examples use synthetic SPD matrices. No private EEG recordings are required to reproduce the corresponding illustration.
>
> The MDS coordinates do not represent individual eigenvalues or EEG channels.
>
> The orientation of the two-dimensional embedding is arbitrary, and the connecting lines are visual guides rather than geodesic trajectories.
>
> Example 4 requires user-provided co-spectral matrices. Spectral estimation is performed externally within the EEG processing pipeline.
>
> The alignment strategies must be defined consistently with the intended analysis and experimental protocol.

[▲ Index](#index)

---

## About the Authors

The Riemannian Co-Registration software contribution within the INTENSE Project is associated with:

- **[Lucrezia Di Marino](https://www.researchgate.net/profile/Lucrezia-Di-Marino-2)** — University of Naples Federico II, Italy.

The theoretical foundations of Riemannian Co-Registration are discussed in the doctoral thesis by Jacopo Schiavon [[1]](#ref1).

The scientific contributions associated with the INTENSE Project are reported in the [References](#references) section.

[▲ Index](#index)

---

## Acknowledgment

This work was developed within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**, financially supported by the Italian Ministry of Enterprises and Made in Italy (MIMIT), formerly the Italian Ministry of Economic Development (MISE), within the framework of the *Accordi per l'Innovazione* funding programme.

RCoR contributes to the project research activities focused on **software for generalization in biosignal classification**, supporting inter-subject spatial alignment through the co-registration of covariance-based EEG representations.

Further information about the project, its research objectives, and institutional partners is available in the main repository.


[▲ Index](#index)

---

## Contribute

Scientific discussions, methodological suggestions, and software contributions are welcome.

Users are encouraged to report issues, propose improvements, and provide reproducible examples through the [GitHub Issues](https://github.com/Lucreziadimarino/INTENSE/issues) section of the INTENSE repository.

When reporting an issue, please specify the software environment, input matrix representation, algorithm parameters, and a minimal reproducible example whenever possible.

[▲ Index](#index)

---

## References

### INTENSE Project Publications

- Di Marino, L., Moccaldi, N., Congedo, M., Nalin, M., Picciafuoco, M., Duran, D., Visani, E., Lanteri, P., & Arpaia, P. (2026). **Riemannian Geometry-Based Identification of Wearable EEG Features for Assessing Mindfulness Expertise Development in Patients with High-Frequency Migraine.** 2026 IEEE International Conference on Metrology for eXtended Reality, Artificial Intelligence and Neural Engineering (MetroXRAINE).

- Arpaia, P., Congedo, M., Di Marino, L., Visani, E., Grazzi, L., Lanteri, P., Moccaldi, N., Nalin, M., Robbio, R., & Duran, D. (2025). **Riemannian Geometry Methods for Enhancing EEG-Based Assessment of Mindfulness Treatment in Migraine.** 2025 IEEE International Conference on Metrology for eXtended Reality, Artificial Intelligence and Neural Engineering (MetroXRAINE), pp. 1278–1283. [DOI: 10.1109/MetroXRAINE66377.2025.11340384](https://doi.org/10.1109/MetroXRAINE66377.2025.11340384).


### Methodological References

<a name="ref1"></a>
**[1]** Schiavon, J. (2022). *Geometria differenziale delle matrici simmetriche e definite positive per applicazioni statistiche*. PhD thesis, University of Padua, Italy. [https://hdl.handle.net/11577/3449438](https://hdl.handle.net/11577/3449438).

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
