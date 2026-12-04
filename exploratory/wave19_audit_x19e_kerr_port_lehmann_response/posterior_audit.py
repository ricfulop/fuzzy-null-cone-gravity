"""Audit X19E probe 6: GW250114 remnant spin from the public posterior release (no strain).

Usage (run with an isolated interpreter, download kept outside this folder):
    python3 -I posterior_audit.py <path to the downloaded PEDataRelease .hdf5>

Reads only final_mass_source, final_mass and final_spin from the posterior_samples tables.
Checks the 19E byte-range digests against the full file, recomputes the 5/50/95% marginal
quantiles, the interleaved little-endian sample digest that 19E froze, and the X19F spin
gate 0.64 <= median <= 0.74 (also the 90% interval and the posterior mass inside the gate)
for every released approximant table. Writes posterior_audit.json next to this file.
"""

import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
URL = ("https://zenodo.org/api/records/20348006/files/"
       "IGWN-GWTC5p0-29ebe06b7_25-GW250114_082203-combined_PEDataRelease.hdf5/content")
MD5_ZENODO = "c19521744221e3117e799739b672f9b0"
PRIMARY = "C00:IMRPhenomXPHM-SpinTaylor"
FIELDS = ("final_mass_source", "final_mass", "final_spin")
GATE = (0.64, 0.74)
Q = (0.05, 0.5, 0.95)


def file_digests(path):
    md5, sha = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            md5.update(block)
            sha.update(block)
    return md5.hexdigest(), sha.hexdigest()


def range_checks(path, frozen):
    out = {}
    with open(path, "rb") as handle:
        for name, rec in sorted(frozen["ranges"].items()):
            lo, hi = rec["range"]
            handle.seek(lo)
            out[name] = hashlib.sha256(handle.read(hi - lo + 1)).hexdigest() == rec["sha256"]
    return out


def main(path):
    frozen = json.loads((ROOT / "inputs" / "posterior_summary_2baf373.json").read_text())
    md5, sha = file_digests(path)
    ranges = range_checks(path, frozen)
    tables = {}
    with h5py.File(path, "r") as f:
        groups = sorted(k for k in f if k.startswith("C00:"))
        for group in groups:
            table = f[group]["posterior_samples"]
            rec = {"count": int(table.shape[0])}
            for name in FIELDS:
                if name in table.dtype.names:
                    x = np.asarray(table[name], dtype="<f8")
                    rec[name] = [float(v) for v in np.quantile(x, Q)]
                    if name == "final_spin":
                        rec["final_spin_gate"] = {
                            "median_in_gate": bool(GATE[0] <= rec[name][1] <= GATE[1]),
                            "interval_in_gate": bool(GATE[0] <= rec[name][0] and rec[name][2] <= GATE[1]),
                            "posterior_fraction_in_gate": float(np.mean((x >= GATE[0]) & (x <= GATE[1]))),
                            "sample_min": float(x.min()), "sample_max": float(x.max())}
                    if group == PRIMARY:
                        rec.setdefault("_arrays", {})[name] = x
            tables[group] = rec
    arrays = tables[PRIMARY].pop("_arrays")
    interleaved = np.column_stack([arrays[name] for name in FIELDS]).ravel().astype("<f8")
    digest = hashlib.sha256(interleaved.tobytes()).hexdigest()
    primary = tables[PRIMARY]
    result = {
        "probe": "X19E audit probe 6: remnant spin from the public posterior, no strain read",
        "download": {"url": URL, "bytes": Path(path).stat().st_size, "md5": md5,
                     "md5_matches_zenodo_listing": md5 == MD5_ZENODO, "sha256": sha,
                     "kept_outside_deliverable": True},
        "frozen_19e_byte_ranges_match": ranges,
        "datasets_read": [f"{g}/posterior_samples[{', '.join(FIELDS)}]" for g in tables],
        "primary_table": PRIMARY,
        "primary_count": primary["count"],
        "primary_quantiles": {name: primary[name] for name in FIELDS},
        "primary_matches_19e_bitwise": {name: primary[name] == frozen["fields"][name] for name in FIELDS},
        "interleaved_samples_sha256": digest,
        "interleaved_samples_sha256_matches_19e": digest == frozen["little_endian_f64_samples_sha256"],
        "x19f_spin_gate": {"rule": "0.64 <= median remnant spin <= 0.74", "primary": primary["final_spin_gate"]},
        "approximant_tables": tables,
    }
    (ROOT / "posterior_audit.json").write_text(json.dumps(result, indent=2, sort_keys=True,
                                                         allow_nan=False) + "\n")
    print(json.dumps({k: result[k] for k in ("primary_matches_19e_bitwise",
                                             "interleaved_samples_sha256_matches_19e",
                                             "x19f_spin_gate")}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
