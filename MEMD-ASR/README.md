**We implemented MEMD–ASR (Multivariate Empirical Mode Decomposition – Artifact Subspace Reconstruction) in Python to reduce high-amplitude artifacts, such as movement artifacts, in multichannel EEG in Python-based EEG analyses.

·         MAIN_MEMD_pipeline_matlablike_.py runs the offline workflow, and EDF_io_utils_.py reads the EEG recordings and artifact annotations and exports the cleaned EEG as an EDF file.

·         MEMD_ASR_all_functions_matlablike_.py uses MEMD to decompose the EEG channels jointly into intrinsic mode functions (IMFs), groups low-amplitude modes, and sums the cleaned modes to reconstruct each channel.

·         ASR_functions_.py uses Artifact Subspace Reconstruction (ASR) to learn variance thresholds from clean resting-state EEG and attenuate components that exceed those thresholds.

The developed novel Python code smooths variance estimates across windows, gradually attenuates high-variance components, and blends overlapping windows with Hann weighting to reduce discontinuities. It also uses cross-correlation to correct residual timing offsets before reporting relative root mean square error (RRMSE) and band-wise relative mean absolute error (RMAE) separately for artifact and clean intervals. This lets us assess how much artifact was removed and how much the clean EEG changed.**


***Python files:***

**Python code at Location:**

> **<span class="mark">MEMD-ASR-Data_And_Results\MEMD_Project</span>**
>
> **Execution file name (need to run only this):**
> <span class="mark">SUb1_matlabParity\_</span>
>
> **Main file:** T1_main_memd_pipeline_matlablike_fixed
>
> **Other helper files ( calling function files):**
> T1_asr_functions_py_fixed;
>
> T1_edf_io_utils_fixed; T1_memd_asr_all_functions_matlablike_fixed

<img src="./media/image1.png" style="width:6.5in;height:1.5875in" />

**Python Results (including metrics, saved array data, and figure)
automatic save at Location:**

**<span class="mark">MEMD-ASR-Data_And_Results\MEMDResults\PreProcessed_Data\Sub1\all</span>**

<img src="./media/image2.png" style="width:6.5in;height:2.11181in" />

**Data at Location:
<span class="mark">MEMD-ASR-Data_And_Results\Data\Sub1</span>**

<img src="./media/image3.png" style="width:6.5in;height:2.05764in" />

***In the Matlab file:***

Pipeline.m is the Matlab code to run as main execution code at the
location :

> <img src="./media/image4.png"
> style="width:4.58333in;height:1.96016in" />

**Results (including metrics, saved array data, and figure) are
automatically saved at Location:
<span class="mark">Matlab\MEMDResults\PreProcessed_Data\Sub1\all</span>**

<img src="./media/image5.png" style="width:6.5in;height:1.09861in" />

**The Read Me file is to understand the significance of each file:**
<img src="./media/image6.png" style="width:6.5in;height:2.42153in" />
