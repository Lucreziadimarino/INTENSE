

# INTENSE — Biosignal Processing Toolkit

**Computational methods for reliable EEG processing and quantitative neurophysiological assessment.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)
![Python](https://img.shields.io/badge/Language-Python-3776AB)
![Julia](https://img.shields.io/badge/Language-Julia-9558B2)
![Research](https://img.shields.io/badge/Scope-Research-008080)
![Status](https://img.shields.io/badge/Status-Active%20Development-orange)

---

## Overview

The increasing adoption of wearable electroencephalography (EEG) in real-world applications introduces significant methodological challenges related to signal quality, artifact contamination, inter-subject and inter-session variability, and the reliable extraction of neurophysiological features.

Addressing these challenges is particularly relevant in the context of cognitive assessment, brain–computer interfaces (BCIs), neurofeedback, and neurorehabilitation, where the reliability of physiological measurements plays a fundamental role in the interpretation of brain activity and the development of personalized technological solutions.

This repository collects computational methods, software implementations, and research contributions developed or investigated within the framework of the **INTENSE Project (INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation)**.

The repository brings together complementary methodological approaches based on advanced signal processing, Riemannian geometry, multivariate signal decomposition, and spectral analysis, with a particular focus on:

- **Signal quality assessment and automatic artifact detection;**
- **Artifact attenuation and multivariate signal decomposition;**
- **Covariance-based signal representation and alignment;**
- **Spectral characterization and individualized frequency estimation.**

The overarching objective is to support reliable, transparent, and reproducible neurophysiological assessment by providing computational tools that address methodological challenges arising in EEG-based research and application-oriented scenarios.

Each methodological contribution is organized into a dedicated module, with module-specific documentation, software implementations, usage examples, and scientific references.

---

## Table of Contents

- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Software Modules](#software-modules)
- [Getting Started](#getting-started)
- [Related Publications](#related-publications)
- [Development Status](#development-status)
- [Acknowledgments](#acknowledgments)
- [Citation](#citation)
- [Contributing](#contributing)
- [License](#license)

---

## Repository Structure

The INTENSE repository is organized around four complementary methodological contributions addressing different aspects of EEG processing and analysis, from signal quality assessment and artifact management to covariance-based representations and spectral feature extraction.

<p align="center">
  <img src="./assets/intense_overview.svg"
       alt="Overview of the INTENSE repository and its methodological contributions"
       width="95%">
</p>

<p align="center">
  <em>Figure 1. Overview of the INTENSE repository and its methodological organization.</em>
</p>

The modules are designed as independent methodological contributions that can be used individually or combined according to the requirements of a specific research application.

| Module | Methodological Area | Main Objective | Language | Status |
| :--- | :--- | :--- | :---: | :--- |
| [Potato](./Potato/) | Riemannian geometry and signal quality assessment | Automatic artifact detection | Python |
| [RCoR](./RCoR/) | Riemannian geometry and covariance representation | Co-registration of SPD matrices | Python / Julia |
| [PeakFrequency](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE) | Spectral analysis | Spectral peak characterization and frequency estimation | Julia | Pending integration |
| MEMD-ASR | Multivariate signal decomposition and subspace reconstruction | EEG artifact attenuation | — | Pending integration |

Detailed methodological descriptions, mathematical formulations, implementation details, and practical examples are provided in the documentation of the individual modules, where available.

---

## Software Modules

### Potato

**EEG Signal Quality Assessment and Artifact Detection**

The Potato module addresses automatic artifact detection and EEG signal quality assessment through covariance-based representations and Riemannian geometry.

It provides computational tools for identifying atypical EEG segments based on their deviation from reference covariance representations.

- **Research area:** EEG preprocessing and signal quality assessment.
- **Implementation:** Python.
- **Documentation:** [Potato](./Potato/).

### RCoR

**Riemannian Co-Registration**

The RCoR module focuses on the co-registration of symmetric positive-definite (SPD) matrices and the alignment of covariance-based signal representations within a common orthogonal basis.

The methodology supports the comparison and analysis of covariance representations across subjects, sessions, and experimental conditions.

- **Research area:** Riemannian geometry and covariance alignment.
- **Implementation:** Python and Julia.
- **Documentation:** [RCoR](./RCoR/).

### PeakFrequency

**Spectral Peak Detection and Characterization**

PeakFrequency is a Julia package dedicated to the estimation and characterization of spectral peaks in EEG power spectra, accounting for the contribution of the aperiodic spectral background.

The methodology supports individualized spectral analysis through peak frequency estimation and center-of-gravity computation within user-defined frequency intervals, including applications to individual alpha frequency (IAF) estimation.

- **Research area:** EEG spectral analysis and individualized feature extraction.
- **Implementation:** Julia.
- **Integration status:** Currently hosted in a separate repository.
- **Documentation:** [PeakFrequency.jl_INTENSE](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE).

### MEMD-ASR

**Multivariate Empirical Mode Decomposition and Artifact Subspace Reconstruction**

The MEMD-ASR module addresses artifact attenuation in multichannel EEG recordings through the combined use of Multivariate Empirical Mode Decomposition (MEMD) and Artifact Subspace Reconstruction (ASR).

The methodological framework combines data-adaptive multiscale signal decomposition with subspace-based signal reconstruction, with particular relevance to wearable and low-density EEG systems.

- **Research area:** EEG preprocessing and artifact attenuation.
- **Integration status:** Pending integration.

Software implementations, methodological documentation, and usage examples will be provided upon integration into the repository.

---

## Getting Started

Clone the repository using:

```bash
git clone https://github.com/Lucreziadimarino/INTENSE.git
cd INTENSE
```

INTENSE is organized as a modular research toolkit rather than a single installable software package.

Each module has its own software requirements, dependencies, configuration procedures, and usage instructions.

Please refer to the corresponding module documentation for:

- Software installation and environment configuration;
- Input data requirements;
- Algorithm-specific parameters;
- Usage instructions and practical examples;
- Validation procedures and scientific references.

For contributions currently maintained in external repositories, follow the corresponding repository-specific installation instructions.

---

## Related Publications

This section collects scientific publications and methodological reports associated with the research activities carried out within the INTENSE Project and relevant to the software contributions presented in this repository.

Additional theoretical and methodological references are provided in the documentation of each individual module.

### Potato — EEG Signal Quality Assessment

**Related project publications**

- Arpaia et al. (2025).
  **A Systematic Review of Techniques for Artifact Detection and Artifact Category Identification in Electroencephalography from Wearable Devices.**
  *Sensors*, 25(18), 5770.
  [https://doi.org/10.3390/s25185770](https://doi.org/10.3390/s25185770)

This publication provides a scientific background for artifact detection and signal quality assessment in wearable EEG systems.

<!--
Add scientific publications, conference contributions,
and technical reports specifically associated with
the Potato research activities within the INTENSE Project.
-->

### RCoR — Riemannian Co-Registration

<!--
Add scientific publications, conference contributions,
and methodological reports associated with Riemannian
co-registration research activities within the INTENSE Project.
-->

Project-specific publications and methodological reports will be included as they become available.

### PeakFrequency — Spectral Characterization

**Software and methodological documentation**

- Di Marino, L., & Congedo, M.
  **PeakFrequency — Spectral Peak Characterization.**
  Software and associated methodological documentation.
  [PeakFrequency.jl_INTENSE](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE).

<!--
Add scientific publications and conference contributions
associated with spectral characterization and individualized
frequency estimation within the INTENSE Project.
-->

### MEMD-ASR — EEG Artifact Attenuation

**Related project publications**

- Arpaia, P., Esposito, A., Natalizio, A., Parvis, M., & Pesola, M. (2023).
  **Low-Density EEG Correction With Multivariate Decomposition and Subspace Reconstruction.**
  *IEEE Sensors Journal*, 23(19), 23621–23628.
  [https://doi.org/10.1109/JSEN.2023.3307444](https://doi.org/10.1109/JSEN.2023.3307444)

- Cataldo et al. (2022).
  **A Method for Optimizing the Artifact Subspace Reconstruction Performance in Low-Density EEG.**
  *IEEE Sensors Journal*, 22(21).
  [Full-text publication](https://www.iris.unina.it/retrieve/42f09fca-35a9-490c-b06f-1c8ad992ca6d/A_Method_for_Optimizing_the_Artifact_Subspace_Reconstruction_Performance_in_Low-Density_EEG.pdf).

These studies address methodological challenges associated with artifact attenuation and signal reconstruction in low-density EEG recordings.

---

## Development Status

The INTENSE repository is under active development and will be progressively extended to incorporate additional methodological contributions, software implementations, and research outcomes associated with the project.

### Development Roadmap

- [x] Initial integration of the Potato module.
- [x] Initial integration of the RCoR module.
- [ ] Integration of the PeakFrequency module.
- [ ] Integration of the MEMD-ASR module.
- [ ] Harmonization of module-specific documentation.
- [ ] Integration of project-related scientific publications.
- [ ] Extension of practical examples and validation workflows.
- [ ] Consolidation of software environments and reproducibility guidelines.

Individual modules may differ in implementation maturity, validation status, and software requirements.

The software implementations collected in this repository are intended for research purposes and are not presented as clinically validated tools.

---

## Acknowledgments

### The INTENSE Project

This work was carried out within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**.

INTENSE is a multidisciplinary research and development project aimed at developing innovative technological solutions integrating wearable sensing, artificial intelligence, neurophysiological signal processing, and robotics to support cognitive, neuromotor, and emotional rehabilitation.

The project investigates advanced approaches for physiological monitoring and neurophysiological assessment in real-world environments, with the aim of improving the reliability, personalization, and effectiveness of assessment and rehabilitation procedures.

Research activities involving EEG-based technologies include:

- Assessment of executive function fatigue during gait execution and investigation of fall prevention strategies;
- Neurophysiological monitoring of learning processes during robot-assisted surgical training;
- Neurofeedback-based approaches for emotional regulation;
- Motor imagery-based brain–computer interfaces and exergaming for Parkinson's disease rehabilitation.

The computational methods collected in this repository contribute to the methodological foundations required for reliable EEG processing and quantitative neurophysiological assessment within the broader research framework of INTENSE.

### Funding

The INTENSE Project received financial support from the **Italian Ministry of Economic Development (Ministero dello Sviluppo Economico — MISE)**, now the **Ministry of Enterprises and Made in Italy (Ministero delle Imprese e del Made in Italy — MIMIT)**, within the *Accordi per l'Innovazione* funding programme.

<!--
Grant reference reported in related project publications:
F/310148/01/X56.

Confirm the official repository-level funding statement
and project identification code before publication.
-->

### Project Consortium

The INTENSE Project is coordinated by **ab medica S.p.A.**, in collaboration with academic, clinical, and technological partners:

| Institution | Role |
| :--- | :--- |
| [ab medica S.p.A.](https://abmedica.it/) | Project Coordinator |
| [University of Naples Federico II](https://www.unina.it/) | Academic and Research Partner |
| [University of Salento](https://www.unisalento.it/) | Academic and Research Partner |
| [Fondazione IRCCS Istituto Neurologico Carlo Besta](https://www.istituto-besta.it/) | Clinical and Research Partner |
| Humanware | Technology Partner |

### Research Team

<!--
Add the official list of research team members,
scientific coordinators, institutional affiliations,
and individual contributions to the INTENSE Project.
-->

The authors acknowledge the researchers, engineers, clinical partners, and collaborators involved in the INTENSE Project for their scientific, methodological, and technical contributions.

Module-specific authorship, software contributions, and additional acknowledgments are reported in the corresponding documentation.

### Further Information

- [INTENSE Project — Official project presentation](https://abmedica.it/news/intense-per-supportare-la-riabilitazione-cognitiva-neuromotoria-e-affettiva/)
- [INTENSE Project — CIRMiS, University of Naples Federico II](https://www.cirmis.unina.it/images/projects/INTENSE.pdf)

---

## Citation

If you use the software implementations provided in this repository in academic or scientific work, please acknowledge the corresponding software contribution and cite the relevant methodological publications listed in the module-specific documentation.

When appropriate, please also acknowledge the INTENSE Project.

Repository-level citation metadata will be provided as the software and documentation are consolidated.

---

## Contributing

Scientific discussions, methodological suggestions, software improvements, and contributions aimed at enhancing reproducibility are welcome.

Users are encouraged to report issues, propose improvements, and provide feedback through the GitHub Issues section.

When reporting an issue, please include the affected module, the software environment, and a minimal reproducible example whenever possible.

---

## License

This repository is released under the [MIT License](./LICENSE).

The software may be freely used, modified, and distributed for research, educational, and commercial purposes, subject to the conditions specified in the license.

Third-party software and external dependencies remain subject to their respective licenses.

When using the software in scientific publications, users are encouraged to cite the corresponding methodological references.

---

<p align="center">
  <strong>INTENSE Project</strong><br>
  <em>INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation</em>
</p>
