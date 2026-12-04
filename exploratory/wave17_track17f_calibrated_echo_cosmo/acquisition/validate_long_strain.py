"""Validate the four 4,096 s strain files (no official checksum is reachable while gwosc.org is down).

Checks per file:
  1. HDF5 parses; strain, DQ and injection masks readable; sample rate 4,096 Hz; GPS start as named.
  2. The 32 s window of the hash-pinned gwosc.org event file (retrieved 2026-12-02) is byte-identical.
  3. GW150914: SHA-1 of the payload equals the Internet Archive CDX digest (base32).
  4. GW190519 (assembled from two OSDF caches): every 64 s block agrees with the independent 16 kHz parquet
     mirror decimated to 4 kHz (corr > 0.9999 where both are valid; identical NaN layout).
Writes strain_validation.json in the track folder.
"""
import base64
import hashlib
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.signal import decimate

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import pinned, save  # noqa: E402

CDX = {"strain_GW150914_H1_4096": "W62F2WSHOCMOMDMO4SW6YJ4O637K5DAI",
       "strain_GW150914_L1_4096": "SPMYFDLXW3PN2Z644FNVD4IBO5YQM434"}
PAIRS = {"strain_GW150914_H1_4096": "gwosc32_GW150914_H1", "strain_GW150914_L1_4096": "gwosc32_GW150914_L1",
         "strain_GW190519_H1_4096": "gwosc32_GW190519_H1", "strain_GW190519_L1_4096": "gwosc32_GW190519_L1"}
MIRROR = {"strain_GW190519_H1_4096": "mirror_GW190519_H1_16k", "strain_GW190519_L1_4096": "mirror_GW190519_L1_16k"}


def read(path):
    with h5py.File(path, "r") as f:
        s = f["strain/Strain"]
        out = {"x": np.asarray(s[:], float), "t0": float(s.attrs["Xstart"]), "dt": float(s.attrs["Xspacing"]),
               "dq": np.asarray(f["quality/simple/DQmask"][:]), "inj": np.asarray(f["quality/injections/Injmask"][:]),
               "dq_names": [n.decode() if isinstance(n, bytes) else str(n) for n in f["quality/simple/DQShortnames"][:]],
               "inj_names": [n.decode() if isinstance(n, bytes) else str(n) for n in f["quality/injections/InjShortnames"][:]]}
    return out


def main():
    res = {}
    for key, short in PAIRS.items():
        p = pinned(key)
        d = read(p)
        s = read(pinned(short))
        off = int(round((s["t0"] - d["t0"]) / d["dt"]))
        seg = d["x"][off:off + s["x"].size]
        r = {"file": p.name, "gps_start": d["t0"], "n_samples": int(d["x"].size), "sample_rate": 1.0 / d["dt"],
             "nan_samples": int(np.isnan(d["x"]).sum()), "dq_names": d["dq_names"], "inj_names": d["inj_names"],
             "dq_seconds_all_bits": {n: int(((d["dq"] >> i) & 1).sum()) for i, n in enumerate(d["dq_names"])},
             "inj_seconds_clear": {n: int(((d["inj"] >> i) & 1).sum()) for i, n in enumerate(d["inj_names"])},
             "gwosc32_identical": bool(np.array_equal(seg, s["x"])), "gwosc32_offset_samples": off,
             "gwosc32_max_abs_diff": float(np.max(np.abs(seg - s["x"]))),
             "gwosc32_max_rel_diff": float(np.max(np.abs(seg - s["x"])) / np.std(s["x"])),
             "gwosc32_n_differing": int(np.sum(seg != s["x"]))}
        if key in CDX:
            sha1 = hashlib.sha1(p.read_bytes()).digest()
            r["sha1_base32"] = base64.b32encode(sha1).decode()
            r["cdx_digest_match"] = r["sha1_base32"] == CDX[key]
        if key in MIRROR:
            m16 = np.load(pinned(MIRROR[key]))
            blocks, worst = [], 1.0
            nan_mismatch = 0
            for b in range(64):
                a16 = m16[b * 64 * 16384:(b + 1) * 64 * 16384]
                a4 = d["x"][b * 64 * 4096:(b + 1) * 64 * 4096]
                n16 = np.isnan(a16).reshape(-1, 4).any(axis=1)
                n4 = np.isnan(a4)
                nan_mismatch += int(np.sum(n16 != n4))
                if n4.any() or n16.any():
                    blocks.append({"block": b, "status": "contains_nan", "nan_4k": int(n4.sum())})
                    continue
                dec = decimate(a16, 4, ftype="fir", zero_phase=True)
                core = slice(4096, dec.size - 4096)  # drop decimation edge effects
                c = float(np.corrcoef(dec[core], a4[core])[0, 1])
                worst = min(worst, c)
                blocks.append({"block": b, "corr": c})
            r["mirror_blocks"] = blocks
            r["mirror_worst_corr"] = worst
            r["mirror_nan_layout_mismatch_samples"] = nan_mismatch
        res[key] = r
        print(key, {k: v for k, v in r.items() if k not in ("mirror_blocks",)})
    save("strain_validation.json", res)


if __name__ == "__main__":
    main()
