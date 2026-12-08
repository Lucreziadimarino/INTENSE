# edf_io_utils.py
import numpy as np
import scipy.io as sio


def read_edf_pyedflib(path: str):
    """
    Read EDF/EDF+ using pyedflib.

    Returns:
        sigs: (C, N) float64
        fs: float
        ch_names: list[str]
    """
    try:
        import pyedflib
    except ImportError as e:
        raise ImportError("pyedflib is required. Install with: pip install pyedflib") from e

    f = pyedflib.EdfReader(path)
    try:
        n = f.signals_in_file
        fs = float(f.getSampleFrequency(0))
        ch_names = list(f.getSignalLabels())
        sigs = np.vstack([f.readSignal(i) for i in range(n)]).astype(np.float64)  # (C, N)
    finally:
        f.close()

    return sigs, fs, ch_names


def write_edf_pyedflib(path: str, data: np.ndarray, fs: float, ch_names):
    """
    Write EDF+ (EDFPLUS) using pyedflib.

    Args:
        path: output EDF filepath
        data: numpy array shaped (C, N)
        fs: sampling frequency (Hz)
        ch_names: list of channel labels (len>=C ideally)
    """
    try:
        import pyedflib
    except ImportError as e:
        raise ImportError("pyedflib is required. Install with: pip install pyedflib") from e

    data = np.asarray(data, dtype=np.float64)
    if data.ndim != 2:
        raise ValueError(f"data must be 2D (C, N). Got shape: {data.shape}")

    C, N = data.shape
    ch_names = list(ch_names) if ch_names is not None else []

    channel_info = []
    for i in range(C):
        sig = data[i, :]
        phys_min = float(np.min(sig))
        phys_max = float(np.max(sig))
        if phys_min == phys_max:
            phys_min -= 1.0
            phys_max += 1.0

        channel_info.append({
            "label": ch_names[i] if i < len(ch_names) else f"Ch{i+1}",
            "dimension": "uV",
            "sample_frequency": float(fs),
            "physical_min": phys_min,
            "physical_max": phys_max,
            "digital_min": -32768,
            "digital_max": 32767,
            "transducer": "",
            "prefilter": ""
        })

    writer = pyedflib.EdfWriter(path, C, file_type=pyedflib.FILETYPE_EDFPLUS)
    try:
        writer.setSignalHeaders(channel_info)
        writer.writeSamples([data[i, :] for i in range(C)])
    finally:
        writer.close()


def load_artifact_positions(mat_path: str):
    """
    Load artifact_info.position_samples from artifact_info.mat

    Returns:
        pos: Nx2 integer array in 1-based indexing (MATLAB-style)
    """
    mat = sio.loadmat(mat_path, struct_as_record=False, squeeze_me=True)

    if "artifact_info" in mat:
        ai = mat["artifact_info"]
        if hasattr(ai, "position_samples"):
            pos = ai.position_samples
        elif isinstance(ai, dict) and "position_samples" in ai:
            pos = ai["position_samples"]
        else:
            raise RuntimeError("artifact_info exists but position_samples field not found.")
    elif "position_samples" in mat:
        pos = mat["position_samples"]
    else:
        raise RuntimeError("artifact_info.mat does not contain artifact_info or position_samples.")

    pos = np.asarray(pos, dtype=int)
    if pos.ndim != 2 or pos.shape[1] != 2:
        raise RuntimeError(f"position_samples expected Nx2, got shape {pos.shape}")
    return pos
