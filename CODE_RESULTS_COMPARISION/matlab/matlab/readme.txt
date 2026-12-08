pipeline script: runs the offline MEMD–ASR (Multivariate Empirical Mode Decomposition + Artifact Subspace Reconstruction) version.

pipeline_online script: runs the online VMD–ASR (Variational Mode Decomposition + Artifact Subspace Reconstruction) version.

Data/ folder: contains all subject-related data required to run the code, including: resting-state (rest) signals, contaminated signals, artifact info (i.e., the time/sample positions where artifacts were injected).

Utils/ folder: contains all auxiliary functions required by, and called within, the main scripts.

MEMDResults/ folder: output directory where results from the pipeline script (offline MEMD–ASR) are saved.

VMDResults/ folder: output directory where results from the pipeline_online script (online VMD–ASR) are saved.

Examples/ folder: contains example outputs/results obtained from prior runs.

Explanation/ folder: contains Word documents explaining the MEMD–ASR and VMD–ASR methods in general, along with detailed documentation of the two pipeline codes.

Tasks/ folder: contains materials related to the project tasks.