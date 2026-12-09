
<div align="center">

<img src="./assets/logos/intense.png"
     alt="INTENSE Project"
     width="280">

# INTENSE Biosignal Processing Toolkit

*Computational methods for reliable EEG processing and quantitative neurophysiological assessment.*

<br>

[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-168A83?style=flat-square)](./LICENSE)
![EEG](https://img.shields.io/badge/EEG-Signal%20Processing-254B62?style=flat-square)
![Research](https://img.shields.io/badge/Research-INTENSE-254B62?style=flat-square)

<br>

**[Overview](#overview) · [Repository Structure](#repository-structure) · [Getting Started](#getting-started) · [Acknowledgments](#acknowledgments) · [Citation](#citation) · [License](#license)**

</div>

---

## Overview

The increasing adoption of wearable electroencephalography (EEG) introduces methodological challenges related to signal quality, artifact contamination, and variability across individuals and recording sessions.

Addressing these challenges is particularly relevant to the development of reliable EEG-based technologies supporting cognitive, neuromotor, and affective rehabilitation.

The **INTENSE Biosignal Processing Toolkit** is a collection of open-source Python software implementations developed or adapted within the framework of the **INTENSE Project — INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**.

The repository contributes to two complementary research activities defined within the project:

- **Software for biosignal processing and classification on portable devices:** development of software applications for artifact removal from biosignals acquired using low-channel-count devices and for biosignal classification with limited processing latency, supporting diagnostic and rehabilitation applications.

- **Software for generalization in biosignal classification:** development of software for offline analysis of large volumes of biosignal data, aimed at updating classification strategies and identifying features that are increasingly robust to inter-subject and inter-session variability.

Within this framework, the toolkit specifically addresses EEG processing and analysis, providing computational tools for artifact management and the mitigation of inter-subject variability.

Its overarching objective is to support reliable, transparent, and reproducible EEG processing and quantitative neurophysiological assessment.

---

## Repository Structure

The INTENSE Biosignal Processing Toolkit comprises four complementary methodological modules addressing different aspects of EEG processing and analysis.

<br>

<div align="center">

<img src="./assets/logos/intense_overview.png"
     alt="Methodological organization of the INTENSE Biosignal Processing Toolkit"
     width="100%">

<br>

<sub><b>Figure 1.</b> Overview of the INTENSE Biosignal Processing Toolkit and illustrative representations of its four methodological contributions.</sub>

</div>

<br>

| Method | Research Objective | Processing Stage | Description | Documentation |
| :--- | :--- | :--- | :--- | :---: |
| **Improved Riemannian Potato Field (iRPF)** | Biosignal processing and classification on portable devices | Artifact detection | Automatic EEG artifact detection and signal quality assessment based on Riemannian geometry. | [Explore →](./iRPF/) |
| **Multivariate Empirical Mode Decomposition – Artifact Subspace Reconstruction (MEMD-ASR)** | Biosignal processing and classification on portable devices | Artifact correction | Artifact attenuation in low-density EEG recordings through multivariate signal decomposition and subspace reconstruction. | [Explore →](./MEMD-ASR/) |
| **Riemannian Co-Registration (RCoR)** | Generalization in biosignal classification | Spatial alignment | Spatial alignment of covariance-based EEG representations to address inter-subject variability while preserving their individual eigenvalue distributions. | [Explore →](./RCoR/) |
| **PeakFrequency** | Generalization in biosignal classification | Frequency alignment support | Automated estimation of individual EEG spectral peak frequencies, accounting for the aperiodic spectral component, to support inter-subject alignment in the frequency domain. | [Explore →](./PeakFrequency/) |

Each module can be used independently or integrated into broader EEG processing and analysis workflows according to the methodological requirements of a specific research application.

Dedicated documentation is provided for each method, including its mathematical foundations, Python implementation, software requirements, application programming interface (API), and practical examples.

Scientific publications resulting from research activities carried out within the INTENSE Project, together with the methodological references supporting each implementation, are reported in the documentation of the corresponding modules.

---

## Getting Started

Clone the repository:

```bash
git clone https://github.com/Lucreziadimarino/INTENSE.git
cd INTENSE
```

The INTENSE Biosignal Processing Toolkit is organized as a modular collection of Python software implementations rather than a single installable package.

Each module has its own dependencies, installation procedures, input data requirements, and usage instructions.

Select the method of interest from the [Repository Structure](#repository-structure) section and follow the instructions provided in its dedicated README.

The module-specific documentation includes:

- Software installation and environment configuration;
- Mathematical foundations and algorithm descriptions;
- Input data requirements and supported formats;
- API documentation and algorithm-specific parameters;
- Practical examples and usage instructions;
- Scientific publications and methodological references.

---

## Acknowledgments

### The INTENSE Project

**INtegrated Technologies and ENhanced SEnsing for cognition and rehabilitation**

The INTENSE Project is a multidisciplinary research and development initiative aimed at creating an integrated system based on artificial intelligence-enhanced interpretation of neurophysiological signals to support cognitive, neuromotor, and affective rehabilitation.

The project combines wearable sensing technologies, artificial intelligence, and robotics to develop innovative solutions for patient monitoring, diagnosis, and therapy.

Its primary objective is to support the assessment of patient performance and neurophysiological responses during rehabilitation, enabling the personalization of treatments and the adaptive delivery of cognitive and motor stimuli.

The project also addresses the integration of monitoring and rehabilitation technologies into telemedicine and telerehabilitation platforms, supporting applications in both clinical and home environments.

### Funding

The INTENSE Project received financial support from the **Italian Ministry of Economic Development (Ministero dello Sviluppo Economico — MISE)**, now the **Ministry of Enterprises and Made in Italy (Ministero delle Imprese e del Made in Italy — MIMIT)**, within the framework of the *Accordi per l'Innovazione* funding programme, pursuant to the Ministerial Decree of 31 December 2021.

<div align="center">

<img src="./assets/logos/mimit.png"
     alt="Ministry of Enterprises and Made in Italy"
     width="200">

</div>

### Project Consortium

The INTENSE Project is coordinated by **ab medica S.p.A.** and brings together academic, clinical, and technological partners with complementary expertise in biomedical engineering, neuroscience, rehabilitation, and innovative healthcare technologies.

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
             height="65">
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
      <sub>CIRMiS — Interdepartmental Research Centre for Healthcare Management and Innovation</sub>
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
      <sub>Department of Engineering for Innovation</sub>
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
             alt="Fondazione IRCCS Istituto Neurologico Carlo Besta"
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
      <b>Humanware S.r.l.</b>
      <br>
      <sub>Technology Partner</sub>
      <br><br>
    </td>
  </tr>
</table>

<br>

### Further Information

- [INTENSE Project — Official project presentation](https://abmedica.it/news/intense-per-supportare-la-riabilitazione-cognitiva-neuromotoria-e-affettiva/)

---

## Citation

If you use the software provided in this repository in academic or scientific work, please cite the relevant scientific publications and acknowledge the corresponding software contributions.

Each module includes dedicated documentation reporting publications resulting from the INTENSE Project and the methodological literature supporting its implementation.

- [Improved Riemannian Potato Field (iRPF)](./iRPF/)
- [Multivariate Empirical Mode Decomposition – Artifact Subspace Reconstruction (MEMD-ASR)](./MEMD-ASR/)
- [Riemannian Co-Registration (RCoR)](./RCoR/)
- [PeakFrequency](./PeakFrequency/)

When appropriate, please also acknowledge the INTENSE Project and its financial support.

---

## Contributing

Scientific discussions, methodological suggestions, and software contributions are welcome.

Users are encouraged to report issues, propose improvements, and provide reproducible examples through the [GitHub Issues](https://github.com/Lucreziadimarino/INTENSE/issues) section of the repository.

When reporting an issue, please specify the affected module, software environment, input data representation, algorithm parameters, and a minimal reproducible example whenever possible.

---

## License

This repository is released under the [MIT License](./LICENSE).

The original copyright notices and software attribution must be preserved in accordance with the license terms.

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
