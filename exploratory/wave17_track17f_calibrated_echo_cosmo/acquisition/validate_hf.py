"""Compare the HF-mirror 16 kHz GW190519 strain with the hash-pinned GWOSC 32 s 4 kHz event files."""
import json
import sys

import h5py
import numpy as np
from scipy.signal import decimate, welch

C = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache"
out = {}
for det in ("H1", "L1"):
    x16 = np.load(f"{C}/gwosc_long_strain_w17f/GW190519_hf_parquet_extract/{det}_1242312704_1242316800_16k.npy")
    with h5py.File(f"{C}/wave14_echo/GW190519_153544_{det}.h5", "r") as f:
        s = f["strain/Strain"]
        t0s = float(s.attrs["Xstart"])
        xs = np.asarray(s[:], float)
    g0 = 1242312704
    nan_idx = np.flatnonzero(np.isnan(x16))
    out[det] = {"nan_seconds": [float(nan_idx.min() / 16384 + g0), float(nan_idx.max() / 16384 + g0)] if nan_idx.size else None}
    # 16k segment covering the 32 s file with 8 s margins for the decimation filter
    a = int((t0s - 8 - g0) * 16384)
    seg = x16[a:a + (32 + 16) * 16384]
    if np.isnan(seg).any():
        out[det]["note"] = "nan in comparison segment"
        continue
    d4 = decimate(seg, 4, ftype="fir", n=None, zero_phase=True)
    d4 = d4[8 * 4096:8 * 4096 + xs.size]
    r = d4 - xs
    f, p_r = welch(r, fs=4096, nperseg=4096)
    f, p_s = welch(xs, fs=4096, nperseg=4096)
    band = (f >= 20) & (f <= 1000)
    # also direct sample alignment test: subsample 16k at every 4th sample (no filter)
    raw4 = seg[8 * 16384:8 * 16384 + xs.size * 4:4]
    out[det].update({
        "gwosc_32s_start": t0s,
        "rms_gwosc": float(np.std(xs)),
        "rms_residual_decimated": float(np.std(r)),
        "max_residual_psd_ratio_20_1000Hz": float(np.max(p_r[band] / p_s[band])),
        "median_residual_psd_ratio_20_1000Hz": float(np.median(p_r[band] / p_s[band])),
        "corr_coeff_bandpassed": float(np.corrcoef(d4, xs)[0, 1]),
        "corr_coeff_plain_subsample": float(np.corrcoef(raw4, xs)[0, 1]),
    })
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(json.dumps(out, indent=1))
