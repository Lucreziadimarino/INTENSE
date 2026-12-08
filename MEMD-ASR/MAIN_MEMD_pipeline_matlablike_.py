# main_memd_pipeline.py
"""
Python implementation aligned to MATLAB pipeline.m behavior:

- Runs MEMD-ASR once on concatenated [rest(reference), contaminated(artifact)].
- Aligns/trim signals using the same delay_samples logic.
- Splits the aligned time-series into:
    (a) artifact segments from artifact_info.mat (position_samples)
    (b) clean segments as the complement mask (connected components)
- Computes evaluation metrics OVER EPOCHS within each segment set, then saves ONLY FINAL/OVERALL results
  (no per-epoch arrays) into three separate JSON files:
    1) metrics_overall_art_seg.json
    2) metrics_overall_clean_seg.json
    3) latency_metrics.json
- Saves ONE final full-length figure (not epoch-wise): Figures/timeseries.png
"""

import os
import json
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, filtfilt

from T1_memd_asr_all_functions_matlablike_fixed import memd_asr, eval_metrics_over_epochs
from T1_edf_io_utils_fixed import read_edf_pyedflib, write_edf_pyedflib, load_artifact_positions

def remove_residual_drift(X_nc, fs=250, cutoff=1.0, order=2):
    b, a = butter(order, cutoff / (fs / 2.0), btype='high')
    Y = np.zeros_like(X_nc, dtype=float)
    for ch in range(X_nc.shape[1]):
        Y[:, ch] = filtfilt(b, a, X_nc[:, ch])
    return Y

def metrics_final_only(metrics_overall: dict) -> dict:
    """
    Keep only FINAL/OVERALL scalar fields (drop per-epoch arrays/lists)
    returned by eval_metrics_over_epochs().

    memd_asr_all_functions.eval_metrics_over_epochs returns:
      - metrics_overall[field] = {"median_before":..., "median_after":...}
      - metrics_overall["per_epoch"] = [...]
      - metrics_overall["num_epochs"], metrics_overall["Fs"]

    MATLAB pipeline saves only the final overall struct; you requested NOT epoch-wise.
    So we remove 'per_epoch' and keep the overall medians + small scalar metadata.
    """
    out = {}
    for k, v in metrics_overall.items():
        if k == "per_epoch":
            continue
        if isinstance(v, dict):
            vv = {}
            if "median_before" in v and np.isscalar(v["median_before"]):
                vv["median_before"] = float(v["median_before"])
            if "median_after" in v and np.isscalar(v["median_after"]):
                vv["median_after"] = float(v["median_after"])
            if vv:
                out[k] = vv
        else:
            # keep only scalars
            if np.isscalar(v):
                out[k] = float(v)
    return out


def mask_to_runs(mask_1d: np.ndarray):
    """
    Connected components for boolean mask (True-runs).
    Returns list of (start, end) inclusive indices, 0-based.
    """
    m = np.asarray(mask_1d, dtype=bool)
    if m.size == 0:
        return []
    d = np.diff(m.astype(int))
    starts = np.where(d == 1)[0] + 1
    ends = np.where(d == -1)[0]
    if m[0]:
        starts = np.r_[0, starts]
    if m[-1]:
        ends = np.r_[ends, m.size - 1]
    return list(zip(starts.tolist(), ends.tolist()))


def make_epochs(X_nc: np.ndarray, win: int, hop: int):
    """
    X_nc: (N, C) -> list of epochs, each shaped (C, win)
    """
    X_nc = np.asarray(X_nc)
    if X_nc.ndim != 2:
        raise ValueError(f"make_epochs expects 2D array (N,C). Got shape {X_nc.shape}")
    epochs = []
    N = X_nc.shape[0]
    if N < win:
        return epochs
    for start in range(0, N - win + 1, hop):
        ep = X_nc[start:start + win, :].T  # (C, win)
        epochs.append(ep)
    return epochs


def estimate_lag_samples(x, y, max_lag):
    """
    Estimate lag (in samples) between x and y using normalized cross-correlation.
    Returns lag such that y_shifted[n] = y[n + lag] best aligns with x[n].

    Interpretation:
      - lag > 0: y is BEHIND x (y lags) -> drop first 'lag' samples from y (shift left)
      - lag < 0: y is AHEAD of x -> drop first '-lag' samples from x (shift left)
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    # remove mean to reduce DC bias
    x = x - np.mean(x)
    y = y - np.mean(y)

    best_lag = 0
    best_val = -np.inf

    for lag in range(-max_lag, max_lag + 1):
        if lag >= 0:
            xx = x[:len(x) - lag]
            yy = y[lag:]
        else:
            xx = x[-lag:]
            yy = y[:len(y) + lag]

        if len(xx) < 10:
            continue

        denom = (np.linalg.norm(xx) * np.linalg.norm(yy) + 1e-12)
        val = float(np.dot(xx, yy) / denom)

        if val > best_val:
            best_val = val
            best_lag = lag

    return best_lag, best_val


def apply_lag_to_cleaned(rest_nc, cont_nc, clean_nc, lag):
    """
    Apply lag correction so cleaned matches rest/cont time base.

    We keep rest/cont as the "time truth" and shift cleaned to match.
    Then we trim all arrays to the same final length.
    """
    if lag > 0:
        # cleaned lags behind rest -> drop first 'lag' samples from cleaned
        clean_nc = clean_nc[lag:, :]
    elif lag < 0:
        # cleaned ahead of rest -> drop first '-lag' samples from rest and cont
        rest_nc = rest_nc[-lag:, :]
        cont_nc = cont_nc[-lag:, :]

    Nmin2 = min(rest_nc.shape[0], cont_nc.shape[0], clean_nc.shape[0])
    return rest_nc[:Nmin2, :], cont_nc[:Nmin2, :], clean_nc[:Nmin2, :]


def main():
    # ---- Paths (edit like MATLAB) ----
    mainDataFolder = r"C:\Users\lenovo\Documents\Python\Data"
    mainOutFolder = r"C:\Users\lenovo\Documents\Python\MEMDResults"

    # ---- Subject selection ----
    subjectList = ["Sub1"]
    s = 1
    subj = subjectList[s - 1]

    # ---- Parameters ----
    resampFreq = 250
    ep_length = 1.0  # seconds

    # ASR parameters (same as your script)
    k = 12  # stronger ASR than before so cleaned output differs more clearly from contaminated data
    w = 0.5

    print("subj =", subj)

    # ---- Input EDFs ----
    file_contaminated = os.path.join(mainDataFolder, subj, f"contaminated_data_filt_resamp{resampFreq}.edf")
    file_rest = os.path.join(mainDataFolder, subj, f"rest_data_filt_resamp{resampFreq}.edf")

    if not os.path.exists(file_contaminated):
        raise FileNotFoundError(f"Missing EDF: {file_contaminated}")
    if not os.path.exists(file_rest):
        raise FileNotFoundError(f"Missing EDF: {file_rest}")

    contaminated_data, fs_c, _ = read_edf_pyedflib(file_contaminated)  # (C, N)
    rest_data, fs, ch_names = read_edf_pyedflib(file_rest)             # (C, N)

    # ---- Robust length normalization (EDF readers may pad/trim by record) ----
    # Ensure each file has a consistent sample count across channels, and avoid any trailing padding.
    Ncont = min(contaminated_data[ch].shape[0] for ch in range(contaminated_data.shape[0]))
    Nrest = min(rest_data[ch].shape[0] for ch in range(rest_data.shape[0]))
    contaminated_data = contaminated_data[:, :Ncont]
    rest_data = rest_data[:, :Nrest]

    if abs(fs_c - fs) > 1e-6:
        raise ValueError(f"Sampling rates differ: contaminated={fs_c}, rest={fs}")
    if contaminated_data.shape[0] != rest_data.shape[0]:
        raise ValueError(f"Channel count differs: contaminated={contaminated_data.shape[0]}, rest={rest_data.shape[0]}")

    # ---- MATLAB: reference=rest; artifact=contaminated; all_data=[reference artifact] ----
    reference = rest_data
    artifact = contaminated_data
    all_data = np.concatenate([reference, artifact], axis=1)  # (C, Nref+Nart)

    # ---- calibration indices on reference portion (0-based) ----
    cal_int = np.arange(1, reference.shape[1] + 1, dtype=int)  # 1-based like MATLAB

    # ---- Output folder ----
    outFolder = os.path.join(mainOutFolder, "PreProcessed_Data", subj, "all")
    os.makedirs(outFolder, exist_ok=True)
    print("Saving results to:", outFolder)

    # ---- Run MEMD-ASR ----
    cleaned_signal, latency_memd, latency_cal_asr, latency_rec_asr = memd_asr(all_data.T, cal_int, k, fs, w)
    # cleaned_signal: (N, C)

    # Diagnostics: verify that cleaning has changed the output globally before alignment.
    contaminated_only = all_data[:, reference.shape[1]:]                 # (C, Nart)
    cleaned_only_raw = cleaned_signal[reference.shape[1]:, :].T         # (C, Nart)
    ncmp = min(contaminated_only.shape[1], cleaned_only_raw.shape[1])
    raw_diff = np.max(np.abs(contaminated_only[:, :ncmp] - cleaned_only_raw[:, :ncmp]))
    print(f"Max abs difference between contaminated and cleaned (raw contaminated section) = {raw_diff:.6f}")

    # Save cleaned EDF (kept like your pipeline)
    outfile = os.path.join(outFolder, "T1_data_union_resampled_clean_rt.edf")
    write_edf_pyedflib(outfile, cleaned_signal.T, fs, ch_names)
    print("Saved EDF:", outfile)

    # ---- Alignment (MATLAB-identical) ----
    # MATLAB: hop = 0.1*fs; delay_samples = fs*ep_length + round(hop/2) - 1;
    # Python's built-in round() uses bankers rounding, so we implement MATLAB-style rounding for positive values.
    hop = 0.1 * fs  # keep float like MATLAB
    def matlab_round_pos(x: float) -> int:
        return int(np.floor(x + 0.5))
    delay_samples = int(fs * ep_length + matlab_round_pos(hop / 2.0) - 1)

    # keep only contaminated part from cleaned_signal
    cleaned_signal_aligned = cleaned_signal[rest_data.shape[1]:, :]      # (Nart, C)
    cleaned_signal_aligned = cleaned_signal_aligned[delay_samples:, :]   # shift
    #cleaned_signal_aligned = detrend(cleaned_signal_aligned, axis=0, type="linear")

    rest_data_aligned = rest_data[:, delay_samples:].T                   # (N, C)
    contaminated_aligned = contaminated_data[:, delay_samples:].T         # (N, C)

    # match lengths + MATLAB-like trim
    Nmin = min(cleaned_signal_aligned.shape[0], rest_data_aligned.shape[0], contaminated_aligned.shape[0])
    trimN = int(Nmin - 2 * fs)  # as in your current python file
    #trimN = int(Nmin - 4 * fs) 
    if trimN <= 0:
        raise ValueError("trimN became <= 0. Reduce trimming or check signal length.")

    cleaned_signal_aligned = cleaned_signal_aligned[:trimN, :]
    rest_data_aligned = rest_data_aligned[:trimN, :]
    contaminated_aligned = contaminated_aligned[:trimN, :]


    # ---- Residual alignment fix (cross-correlation) ----
    # MATLAB-style delay_samples gets us close, but Python MEMD/ASR steps can add a constant group delay.
    # We estimate the remaining lag and correct it BEFORE artifact segmentation + metrics.
    ch = 0  # channel-1 (0-based)
    max_lag = int(0.5 * fs)  # search +/- 500 ms
    lag, score = estimate_lag_samples(
        rest_data_aligned[:, ch],
        cleaned_signal_aligned[:, ch],
        max_lag=max_lag
    )
    print(f"Residual lag (samples) = {lag}  ({lag / fs:.4f} s), corr score={score:.4f}")

    rest_data_aligned, contaminated_aligned, cleaned_signal_aligned = apply_lag_to_cleaned(
        rest_data_aligned, contaminated_aligned, cleaned_signal_aligned, lag
    )

    # After lag correction, ALWAYS recompute the signal length
    

    # ---- Sanity check: cleaned should not be identical to contaminated ----
    # If they are identical, MEMD-ASR likely did not run correctly (most commonly due to 0/1-based cal_int mismatch).
    if np.allclose(contaminated_aligned, cleaned_signal_aligned, rtol=0, atol=1e-12):
        raise RuntimeError(
            "BUG DETECTED: contaminated_aligned and cleaned_signal_aligned are still numerically identical after the T1 fixes. "
            "Please re-check that the input EDFs are not already the same and that artifact injection exists in contaminated_data."
        )
    Nsig = rest_data_aligned.shape[0]

    # ---- Load artifact segments from artifact_info.mat (MATLAB position_samples) ----
    artifact_mat_path = os.path.join(mainDataFolder, subj, "artifact_info.mat")
    if not os.path.exists(artifact_mat_path):
        raise FileNotFoundError(f"Missing artifact_info.mat: {artifact_mat_path}")

    pos = load_artifact_positions(artifact_mat_path)  # Nx2, 1-based indexing

    # MATLAB: artifact_pos_aligned = pos - delay_samples;
    pos_aligned = pos.astype(int).copy()
    pos_aligned[:, 0] -= delay_samples
    pos_aligned[:, 1] -= delay_samples

    # IMPORTANT: if lag < 0, rest/contaminated were shifted left by (-lag) samples.
    # Shift artifact positions by the same amount so metric windows stay aligned.
    if lag < 0:
        pos_aligned[:, 0] += lag
        pos_aligned[:, 1] += lag

    # MATLAB: valid = end >= 1
    pos_aligned = pos_aligned[pos_aligned[:, 1] >= 1, :]

    Nsig = rest_data_aligned.shape[0]  # after trim (N, C)

    # MATLAB: clip to [1, Nsig]
    pos_aligned[:, 0] = np.maximum(pos_aligned[:, 0], 1)
    pos_aligned[:, 1] = np.minimum(pos_aligned[:, 1], Nsig)

    # build artifact mask
    cleaned_signal_aligned = remove_residual_drift(cleaned_signal_aligned, fs=250, cutoff=1.0, order=2)
    
    artifact_mask = np.zeros(Nsig, dtype=bool)
    for s1_1b, s2_1b in pos_aligned:
        s1 = int(s1_1b) - 1
        s2 = int(s2_1b) - 1
        if s2 >= s1:
            artifact_mask[s1:s2 + 1] = True

    clean_mask = ~artifact_mask
    clean_runs = mask_to_runs(clean_mask)

    print("Num clean runs:", len(clean_runs))
    if len(clean_runs) > 0:
        s1, s2 = clean_runs[0]
        print("First clean run (s1,s2):", (s1, s2), "len =", s2 - s1 + 1)

    # ---- Build epochs from ARTIFACT segments (MATLAB: 1 epoch = 1 segment, variable length) ----
    art_ref_epochs, art_cont_epochs, art_clean_epochs = [], [], []
    for s1_1b, s2_1b in pos_aligned:
        s1 = int(s1_1b) - 1  # 1-based -> 0-based
        s2 = int(s2_1b) - 1
        s1 = max(s1, 0)
        s2 = min(s2, cleaned_signal_aligned.shape[0] - 1)
        if s2 < s1:
            continue

        seg_ref  = rest_data_aligned[s1:s2 + 1, :]         # (Nseg, C)
        seg_cont = contaminated_aligned[s1:s2 + 1, :]      # (Nseg, C)
        seg_cln  = cleaned_signal_aligned[s1:s2 + 1, :]    # (Nseg, C)

        # MATLAB passes the whole segment; eval_metrics_over_epochs will epoch internally (ep_length) as needed.
        art_ref_epochs.append(seg_ref)
        art_cont_epochs.append(seg_cont)
        art_clean_epochs.append(seg_cln)

    # ---- Build epochs from CLEAN segments ----
    # ---- Build epochs from CLEAN segments (MATLAB: 1 epoch = 1 clean run, variable length) ----
    cl_ref_epochs, cl_cont_epochs, cl_clean_epochs = [], [], []
    for s1, s2 in clean_runs:
        seg_ref  = rest_data_aligned[s1:s2 + 1, :]
        seg_cont = contaminated_aligned[s1:s2 + 1, :]
        seg_cln  = cleaned_signal_aligned[s1:s2 + 1, :]

        cl_ref_epochs.append(seg_ref)
        cl_cont_epochs.append(seg_cont)
        cl_clean_epochs.append(seg_cln)

    if len(art_ref_epochs) == 0 or len(cl_ref_epochs) == 0:
        raise RuntimeError(
            "No segments found for artifact or clean masks. Check artifact_info.mat positions."
        )

    # ---- Metrics (computed over epochs, but saved as FINAL/OVERALL ONLY) ----
    metrics_art_full = eval_metrics_over_epochs(art_cont_epochs, art_clean_epochs, art_ref_epochs, fs)
    metrics_clean_full = eval_metrics_over_epochs(cl_cont_epochs, cl_clean_epochs, cl_ref_epochs, fs)

    # ---- Save the exact RRMSE values used for final median calculation ----
    rrmse_art_before = [ep["rrmse"]["median_before"] for ep in metrics_art_full["per_epoch"]]
    rrmse_art_after  = [ep["rrmse"]["median_after"]  for ep in metrics_art_full["per_epoch"]]
    
    rrmse_clean_before = [ep["rrmse"]["median_before"] for ep in metrics_clean_full["per_epoch"]]
    rrmse_clean_after  = [ep["rrmse"]["median_after"]  for ep in metrics_clean_full["per_epoch"]]
    
    rrmse_values = {
        "art_seg": {
            "before": rrmse_art_before,
            "after": rrmse_art_after
        },
        "clean_seg": {
            "before": rrmse_clean_before,
            "after": rrmse_clean_after
        }
    }
    
    with open(os.path.join(outFolder, "T1_rrmse_values_used_for_median.json"), "w", encoding="utf-8") as f:
        json.dump(rrmse_values, f, indent=2)

    metrics_overall_art_seg = metrics_final_only(metrics_art_full)
    metrics_overall_clean_seg = metrics_final_only(metrics_clean_full)

    # ---- Save 3 final JSON outputs (NOT epoch-wise) ----
    latency_metrics = {
        "latency_memd": float(latency_memd),
        "latency_cal_asr": float(latency_cal_asr),
        "latency_rec_asr": float(latency_rec_asr),
    }

    with open(os.path.join(outFolder, "T1_metrics_overall_art_seg.json"), "w", encoding="utf-8") as f:
        json.dump(metrics_overall_art_seg, f, indent=2)

    with open(os.path.join(outFolder, "T1_metrics_overall_clean_seg.json"), "w", encoding="utf-8") as f:
        json.dump(metrics_overall_clean_seg, f, indent=2)

    with open(os.path.join(outFolder, "T1_latency_metrics.json"), "w", encoding="utf-8") as f:
        json.dump(latency_metrics, f, indent=2)

    print("Saved final JSON files:",
          "metrics_overall_art_seg.json, metrics_overall_clean_seg.json, latency_metrics.json")  

    # ---- Final figure (full-length, not epoch-wise) ----
    # ---- Save aligned data to Excel-friendly CSV (Channel 1) ----
    csvFolder = os.path.join(outFolder, "SavedArrays")
    os.makedirs(csvFolder, exist_ok=True)

    t = np.arange(rest_data_aligned.shape[0]) / fs  # same time vector as plot
    ch = 0  # Channel 1

    csv_path = os.path.join(csvFolder, "T1_aligned_timeseries_ch1.csv")
    csv_data = np.column_stack([
        t,
        rest_data_aligned[:, ch],
        contaminated_aligned[:, ch],
        cleaned_signal_aligned[:, ch],
    ])

    np.savetxt(
        csv_path,
        csv_data,
        delimiter=",",
        header="t,reference,contaminated,cleaned",
        comments=""
    )

    print("Saved Excel CSV:", csv_path)
 

    figFolder = os.path.join(outFolder, "Figures")
    os.makedirs(figFolder, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10, 4), dpi=300)
    ax.plot(t, rest_data_aligned[:, 0], color='red', linewidth=0.8, label='Reference Signal', zorder=1)
    ax.plot(t, contaminated_aligned[:, 0], color='limegreen', linewidth=0.8, label='Contaminated Signal', zorder=2)
    ax.plot(t, cleaned_signal_aligned[:, 0], color='black', linewidth=1.0, label='Cleaned Signal', zorder=3)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Amplitude (µV)")
    ax.legend(loc="best")
    ax.set_title("Final time series (channel 1)")
    ax.grid(True, alpha=0.2)

    fig_path = os.path.join(figFolder, "T1_timeseries.png")
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    print("Saved final figure:", fig_path)

    plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
