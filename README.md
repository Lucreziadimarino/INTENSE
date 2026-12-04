
<div align="center">

<img src="./assets/logos/intense.png"
     alt="INTENSE Project"
     width="280">

# INTENSE Biosignal Processing Toolkit

*Computational methods for reliable EEG processing and quantitative neurophysiological assessment.*

<br>

[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](./LICENSE)
[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
![EEG](https://img.shields.io/badge/EEG-Signal%20Processing-254B62?style=flat-square)
![Research](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)

<br>

**[Overview](#overview) · [Repository Structure](#repository-structure) · [Getting Started](#getting-started) · [Publications](#related-publications) · [Acknowledgments](#acknowledgments)**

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

<img src="./assets/logos/intense_overview.png"
     alt="Methodological organization of the INTENSE repository"
     width="100%">

<br>

<sub><b>Figure 1.</b> Overview of the INTENSE Biosignal Processing Toolkit and its methodological contributions to EEG processing and analysis. Illustrative representations of the four methods.</sub>

</div>


<br>


The four methodological contributions address complementary aspects of EEG processing and analysis. Each method can be used independently or integrated into a broader processing workflow according to the requirements of a specific research application.

| Method | Processing Stage | Description | Documentation |
| :--- | :--- | :--- | :---: |
| **Improved Riemannian Potato Field (iRPF)** | Artifact detection | Automatic detection and characterization of EEG artifacts based on Riemannian geometry and covariance representations. | [Explore →](./Potato/) |
| **Multivariate Empirical Mode Decomposition – Artifact Subspace Reconstruction (MEMD-ASR)** | Artifact correction | EEG artifact correction through data-adaptive multivariate signal decomposition and subspace reconstruction, with particular relevance to wearable and low-density EEG systems. | [Explore →](../../tree/MEMD-ASR) |
| **Riemannian Co-Registration (RCoR)** | Covariance alignment | Co-registration of symmetric positive-definite (SPD) matrices through the alignment of their eigenvector bases within a common reference space. | [Explore →](./RCoR/) |
| **PeakFrequency** | Spectral analysis | Detection and characterization of EEG spectral peaks accounting for the aperiodic spectral component, including peak frequency and center-of-gravity estimation within user-defined frequency intervals. | [Explore →](../../tree/PeakFrequency) |

Each method is accompanied by dedicated documentation covering its theoretical foundations, algorithmic implementation, software requirements, practical examples, and associated scientific publications.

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

### The INTENSE Project

**INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**

This work was carried out within the framework of the **INTENSE Project**, a multidisciplinary research and development initiative aimed at developing innovative technological solutions integrating wearable sensing, artificial intelligence, neurophysiological signal processing, and robotics to support cognitive, neuromotor, and emotional rehabilitation.

The project investigates advanced approaches for physiological monitoring and neurophysiological assessment in real-world environments, with the aim of improving the reliability, personalization, and effectiveness of assessment and rehabilitation procedures.

Research activities involving EEG-based technologies include:

- Assessment of executive function fatigue during gait execution and investigation of fall prevention strategies;
- Neurophysiological monitoring of learning processes during robot-assisted surgical training;
- Neurofeedback-based approaches for emotional regulation;
- Motor imagery-based brain–computer interfaces and exergaming for Parkinson's disease rehabilitation.

The computational methods collected in this repository contribute to the methodological foundations required for reliable EEG processing and quantitative neurophysiological assessment within the broader research framework of INTENSE.

### Funding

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
             height="60">
      </a>
      &nbsp;&nbsp;
      <a href="https://www.cirmis.unina.it/">
        <img src="./assets/logos/cirmis.png"
             alt="CIRMiS"
             width="175">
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

### Further Information
[INTENSE Project — Official project presentation](https://abmedica.it/news/intense-per-supportare-la-riabilitazione-cognitiva-neuromotoria-e-affettiva/)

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
