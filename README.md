
<div align="center">

<img src="./assets/logos/intense.png"
     alt="INTENSE Project"
     width="280">

# INTENSE Biosignal Processing Toolkit

*Computational methods for reliable EEG processing and quantitative neurophysiological assessment.*

<br>

[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](./LICENSE)
[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![Julia](https://img.shields.io/badge/Julia-9558B2?style=flat-square&logo=julia&logoColor=white)](https://julialang.org/)
![EEG](https://img.shields.io/badge/EEG-Signal%20Processing-254B62?style=flat-square)
![Research](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)

<br>

**[Overview](#overview) · [Repository Structure](#repository-structure) · [Software Modules](#software-modules) · [Getting Started](#getting-started) · [Publications](#related-publications) · [Acknowledgments](#acknowledgments)**

</div>

---

## Overview

The increasing adoption of wearable electroencephalography (EEG) in real-world applications introduces significant methodological challenges related to signal quality, artifact contamination, inter-subject and inter-session variability, and the reliable extraction of neurophysiological features.

Addressing these challenges is particularly relevant in the context of cognitive assessment, brain–computer interfaces (BCIs), neurofeedback, and neurorehabilitation, where the reliability of physiological measurements plays a fundamental role in the interpretation of brain activity and the development of personalized technological solutions.

This repository collects computational methods, software implementations, and research contributions developed or investigated within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**.

The repository brings together complementary methodological approaches based on advanced signal processing, Riemannian geometry, multivariate signal decomposition, and spectral analysis, with a particular focus on:

- **Signal quality assessment** and automatic artifact detection;
- **Artifact attenuation** through multivariate signal decomposition and reconstruction;
- **Covariance-based representations** and Riemannian alignment;
- **Spectral characterization** and individualized frequency estimation.

The overarching objective is to support reliable, transparent, and reproducible neurophysiological assessment by providing computational tools that address methodological challenges arising in EEG-based research and application-oriented scenarios.

---

## Repository Structure

The INTENSE repository is organized into four complementary methodological modules, covering different aspects of EEG processing and analysis.

<br>

<div align="center">

<img src="./assets/intense_overview.svg"
     alt="Methodological organization of the INTENSE repository"
     width="95%">

<br>

<sub><b>Figure 1.</b> Overview of the INTENSE repository and its methodological contributions.</sub>

</div>

<br>

The modules represent independent methodological contributions that can be used individually or combined according to the requirements of a specific research application.

| Module | Methodological Area | Main Objective |
| :--- | :--- | :--- |
| **[Potato](./Potato/)** | Signal quality assessment | Automatic artifact detection |
| **[RCoR](./RCoR/)** | Riemannian geometry | Co-registration of SPD matrices |
| **[PeakFrequency](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE)** | Spectral analysis | Spectral peak characterization and frequency estimation |
| **MEMD-ASR** | Multivariate signal decomposition | EEG artifact attenuation and reconstruction |

Each module provides dedicated methodological documentation, software implementations, scientific references, and practical examples.

---

## Software Modules

### 01 · Potato

**EEG Signal Quality Assessment and Artifact Detection**

The Potato module addresses automatic artifact detection and EEG signal quality assessment through covariance-based representations and Riemannian geometry.

It provides computational tools for identifying atypical EEG segments based on their deviation from reference covariance representations.

`EEG preprocessing` `Artifact detection` `Riemannian geometry`

[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)

**[Explore Potato →](./Potato/)**

---

### 02 · RCoR

**Riemannian Co-Registration**

The RCoR module focuses on the co-registration of symmetric positive-definite (SPD) matrices and the alignment of covariance-based signal representations within a common orthogonal basis.

The methodology supports the comparison and analysis of covariance representations across subjects, sessions, and experimental conditions.

`SPD matrices` `Riemannian geometry` `Covariance alignment`

[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![Julia](https://img.shields.io/badge/Julia-9558B2?style=flat-square&logo=julia&logoColor=white)](https://julialang.org/)

**[Explore RCoR →](./RCoR/)**

---

### 03 · PeakFrequency

**Spectral Peak Detection and Characterization**

PeakFrequency is a Julia package dedicated to the estimation and characterization of spectral peaks in EEG power spectra, accounting for the contribution of the aperiodic spectral background.

The methodology supports individualized spectral analysis through peak frequency estimation and center-of-gravity computation within user-defined frequency intervals, including applications to individual alpha frequency (IAF) estimation.

`Spectral analysis` `Peak frequency` `Aperiodic component` `IAF`

[![Julia](https://img.shields.io/badge/Julia-9558B2?style=flat-square&logo=julia&logoColor=white)](https://julialang.org/)

**[Explore PeakFrequency →](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE)**

---

### 04 · MEMD-ASR

**Multivariate Empirical Mode Decomposition and Artifact Subspace Reconstruction**

The MEMD-ASR module addresses artifact attenuation in multichannel EEG recordings through the combined use of Multivariate Empirical Mode Decomposition (MEMD) and Artifact Subspace Reconstruction (ASR).

The methodological framework combines data-adaptive multiscale signal decomposition with subspace-based signal reconstruction, with particular relevance to wearable and low-density EEG systems.

`EEG preprocessing` `MEMD` `ASR` `Artifact attenuation`

<!-- Insert the direct link to the MEMD-ASR branch. -->

---

## Getting Started

Clone the repository:

```bash
git clone https://github.com/Lucreziadimarino/INTENSE.git
cd INTENSE
```

INTENSE is organized as a modular research toolkit rather than a single installable software package.

Each module has its own software requirements, dependencies, configuration procedures, and usage instructions.

Refer to the corresponding module documentation for:

- Software installation and environment configuration;
- Input data requirements;
- Algorithm-specific parameters;
- Usage instructions and practical examples;
- Validation procedures and scientific references.

> [!NOTE]
> The software implementations collected in this repository are intended for scientific research and methodological investigations.

---

## Related Publications

This section collects scientific publications and methodological reports associated with the research activities carried out within the INTENSE Project and relevant to the software contributions presented in this repository.

Additional theoretical and methodological references are provided in the documentation of each individual module.

### Potato · EEG Signal Quality Assessment

**Arpaia et al. (2025)**

A Systematic Review of Techniques for Artifact Detection and Artifact Category Identification in Electroencephalography from Wearable Devices.

*Sensors*, 25(18), 5770.

[![DOI](https://img.shields.io/badge/DOI-10.3390%2Fs25185770-168A83?style=flat-square)](https://doi.org/10.3390/s25185770)

<!-- Add specific INTENSE publications associated with Potato. -->

### RCoR · Riemannian Co-Registration

<!-- Add INTENSE publications and methodological reports associated with Riemannian co-registration. -->

### PeakFrequency · Spectral Characterization

**Di Marino, L., & Congedo, M.**

PeakFrequency — Spectral Peak Characterization.

Software and associated methodological documentation.

[![Software](https://img.shields.io/badge/GitHub-PeakFrequency.jl-254B62?style=flat-square&logo=github&logoColor=white)](https://github.com/Lucreziadimarino/PeakFrequency.jl_INTENSE)

<!-- Add specific INTENSE publications associated with spectral characterization and individualized frequency estimation. -->

### MEMD-ASR · EEG Artifact Attenuation

**Arpaia, P., Esposito, A., Natalizio, A., Parvis, M., & Pesola, M. (2023)**

Low-Density EEG Correction With Multivariate Decomposition and Subspace Reconstruction.

*IEEE Sensors Journal*, 23(19), 23621–23628.

[![DOI](https://img.shields.io/badge/DOI-10.1109%2FJSEN.2023.3307444-168A83?style=flat-square)](https://doi.org/10.1109/JSEN.2023.3307444)

<br>

**Cataldo et al. (2022)**

A Method for Optimizing the Artifact Subspace Reconstruction Performance in Low-Density EEG.

*IEEE Sensors Journal*, 22(21).

[![Publication](https://img.shields.io/badge/Publication-Full%20Text-254B62?style=flat-square)](https://www.iris.unina.it/retrieve/42f09fca-35a9-490c-b06f-1c8ad992ca6d/A_Method_for_Optimizing_the_Artifact_Subspace_Reconstruction_Performance_in_Low-Density_EEG.pdf)

---

## Acknowledgments

<div align="center">

### The INTENSE Project

**INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**

</div>

This work was carried out within the framework of the **INTENSE Project**, a multidisciplinary research and development initiative aimed at developing innovative technological solutions integrating wearable sensing, artificial intelligence, neurophysiological signal processing, and robotics to support cognitive, neuromotor, and emotional rehabilitation.

The project investigates advanced approaches for physiological monitoring and neurophysiological assessment in real-world environments, with the aim of improving the reliability, personalization, and effectiveness of assessment and rehabilitation procedures.

Research activities involving EEG-based technologies include:

- Assessment of executive function fatigue during gait execution and investigation of fall prevention strategies;
- Neurophysiological monitoring of learning processes during robot-assisted surgical training;
- Neurofeedback-based approaches for emotional regulation;
- Motor imagery-based brain–computer interfaces and exergaming for Parkinson's disease rehabilitation.

The computational methods collected in this repository contribute to the methodological foundations required for reliable EEG processing and quantitative neurophysiological assessment within the broader research framework of INTENSE.

### Funding

<br>

<div align="center">

<a href="https://www.mimit.gov.it/">
  <img src="./assets/logos/mimit.png"
       alt="Ministry of Enterprises and Made in Italy"
       width="250">
</a>

<br><br>

<sub><b>Italian Ministry of Enterprises and Made in Italy</b></sub>

<br>

<sub>Accordi per l'Innovazione</sub>

</div>

<br>

The INTENSE Project received financial support from the **Italian Ministry of Economic Development (Ministero dello Sviluppo Economico — MISE)**, now the **Ministry of Enterprises and Made in Italy (Ministero delle Imprese e del Made in Italy — MIMIT)**, within the *Accordi per l'Innovazione* funding programme.

<!-- Confirm official grant reference: F/310148/01/X56. -->

### Project Consortium

The INTENSE Project brings together academic, clinical, and technological partners with complementary expertise in biomedical engineering, neuroscience, rehabilitation, and innovative healthcare technologies.

<br>

<table align="center">
  <tr>
    <td colspan="2" align="center">
      <br>
      <a href="https://abmedica.it/">
        <img src="./assets/logos/abmedica.png"
             alt="ab medica"
             width="200">
      </a>
      <br><br>
      <b>ab medica S.p.A.</b>
      <br>
      <sub>Project Coordinator</sub>
      <br><br>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <br>
      <a href="https://www.unina.it/">
        <img src="./assets/logos/federicoii.png"
             alt="University of Naples Federico II"
             height="75">
      </a>
      &nbsp;&nbsp;
      <a href="https://www.cirmis.unina.it/">
        <img src="./assets/logos/cirmis.png"
             alt="CIRMiS"
             width="150">
      </a>
      <br><br>
      <b>University of Naples Federico II</b>
      <br>
      <sub>CIRMiS — Interdepartmental Research Centre</sub>
      <br>
      <sub>Academic and Research Partner</sub>
      <br><br>
    </td>
    <td align="center" width="50%">
      <br>
      <a href="https://www.unisalento.it/">
        <img src="./assets/logos/unisalento.png"
             alt="University of Salento"
             height="85">
      </a>
      <br><br>
      <b>University of Salento</b>
      <br>
      <sub>Academic and Research Partner</sub>
      <br><br>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <br>
      <a href="https://www.istituto-besta.it/">
        <img src="./assets/logos/besta.png"
             alt="Istituto Neurologico Carlo Besta"
             height="85">
      </a>
      <br><br>
      <b>Fondazione IRCCS Istituto Neurologico Carlo Besta</b>
      <br>
      <sub>Clinical and Research Partner</sub>
      <br><br>
    </td>
    <td align="center" width="50%">
      <br>
      <a href="https://www.hmw.it/">
        <img src="./assets/logos/humanware.png"
             alt="Humanware"
             width="200">
      </a>
      <br><br>
      <b>Humanware</b>
      <br>
      <sub>Technology Partner</sub>
      <br><br>
    </td>
  </tr>
</table>

<br>

### Research Team

<!-- Add the official research team members, scientific coordinators, and institutional affiliations. -->

The authors acknowledge the researchers, engineers, clinical partners, and collaborators involved in the INTENSE Project for their scientific, methodological, and technical contributions.

Module-specific authorship, software contributions, and additional acknowledgments are reported in the corresponding documentation.

### Further Information

- [INTENSE Project — Official project presentation](https://abmedica.it/news/intense-per-supportare-la-riabilitazione-cognitiva-neuromotoria-e-affettiva/)
- [INTENSE Project — CIRMiS, University of Naples Federico II](https://www.cirmis.unina.it/images/projects/INTENSE.pdf)

---

## Citation

If you use the software implementations provided in this repository in academic or scientific work, please acknowledge the corresponding software contribution and cite the relevant methodological publications listed in the module-specific documentation.

When appropriate, please also acknowledge the INTENSE Project.

---

## Contributing

Scientific discussions, methodological suggestions, software improvements, and contributions aimed at enhancing reproducibility are welcome.

Users are encouraged to report issues, propose improvements, and provide feedback through the [GitHub Issues](https://github.com/Lucreziadimarino/INTENSE/issues) section.

When reporting an issue, please include the affected module, the software environment, and a minimal reproducible example whenever possible.

---

## License

This repository is released under the [MIT License](./LICENSE).

The software may be freely used, modified, and distributed for research, educational, and commercial purposes, subject to the conditions specified in the license.

Third-party software and external dependencies remain subject to their respective licenses.

---

<div align="center">

<br>

<img src="./assets/logos/intense.png"
     alt="INTENSE Project"
     width="100">

<br>

**INTENSE**

*INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation*

<br>

<sub>Research · Signal Processing · Neurophysiology · Rehabilitation</sub>

<br><br>

[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](./LICENSE)

**[Back to top ↑](#intense-biosignal-processing-toolkit)**

</div>
