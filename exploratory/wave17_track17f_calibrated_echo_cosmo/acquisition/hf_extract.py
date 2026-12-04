"""Extract a GPS span of 16 kHz strain (plus 1 Hz DQ/injection masks) from the astro-legacy-archive
GWOSC O3a parquet mirror on Hugging Face, reading only the needed row groups over HTTP.

usage: python -I hf_extract.py <det> <file_stem> <gps_lo> <gps_hi> <outdir>
Writes <outdir>/<det>_<gps_lo>_<gps_hi>_16k.npy (float64), <det>_masks.json and <det>_extract.json.
The parquet files are treated as untrusted data (read with pyarrow, nothing executed).
"""
import hashlib
import json
import sys
import time

import fsspec
import numpy as np
import pyarrow.parquet as pq

BASE = "https://huggingface.co/datasets/astro-legacy-archive/gwosc-o3a-strain/resolve/main/"
det, stem, lo, hi, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
fs = fsspec.filesystem("http")
log = {"det": det, "stem": stem, "gps_lo": lo, "gps_hi": hi, "base_url": BASE, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

url = BASE + stem + "-Strain.parquet"
with fs.open(url, "rb", block_size=1 << 23) as fh:
    pf = pq.ParquetFile(fh)
    md = pf.metadata
    ts = json.loads(md.metadata[b"timestream"].decode())
    fsr = ts["sampling"]["sample_rate_hz"]
    g0 = ts["sampling"]["gps_start"]
    rows_per_rg = md.row_group(0).num_rows
    sec_per_rg = rows_per_rg // fsr
    i0 = (lo - g0) // sec_per_rg
    i1 = (hi - g0 + sec_per_rg - 1) // sec_per_rg
    chunks = []
    for i in range(i0, i1):
        if md.row_group(i).num_rows != rows_per_rg:
            raise ValueError("irregular row group")
        chunks.append(pf.read_row_group(i, columns=["Strain"]).column(0).to_numpy(zero_copy_only=False))
    x = np.concatenate(chunks)
    a = (lo - (g0 + i0 * sec_per_rg)) * fsr
    x = np.ascontiguousarray(x[a:a + (hi - lo) * fsr], dtype="<f8")
    srcs = [s for s in ts["sources"] if s["gps_start"] < hi and s["gps_start"] + s["duration_seconds"] > lo]
    log["sources"] = [{k: s[k] for k in ("url", "sha256", "size_bytes", "gps_start", "duration_seconds", "checked_at")} for s in srcs]
    log["row_groups"] = [int(i0), int(i1)]
    log["sample_rate_hz"] = fsr
    log["provenance"] = ts.get("provenance")
    log["strain_attrs"] = []
    for s in srcs:
        for d in s["hdf5"]["datasets"]:
            if d["path"] == "/strain/Strain":
                log["strain_attrs"].append(d["attributes"])

fn = f"{out}/{det}_{lo}_{hi}_16k.npy"
np.save(fn, x)
log["npy"] = fn
log["npy_sha256"] = hashlib.sha256(open(fn, "rb").read()).hexdigest()
log["n_samples"] = int(x.size)
log["n_nan"] = int(np.isnan(x).sum())

masks = {}
for kind in ("DQmask", "Injmask"):
    murl = BASE + stem + f"-{kind}.parquet"
    with fs.open(murl, "rb", block_size=1 << 22) as fh:
        mpf = pq.ParquetFile(fh)
        mts = json.loads(mpf.metadata.metadata[b"timestream"].decode())
        tab = mpf.read()
        col = tab.column(0).to_numpy(zero_copy_only=False)
        mg0 = mts["sampling"]["gps_start"]
        mfs = mts["sampling"]["sample_rate_hz"]
        sl = col[(lo - mg0) * mfs:(hi - mg0) * mfs]
        masks[kind] = {"values": [int(v) for v in sl], "sample_rate_hz": mfs, "gps_lo": lo,
                       "column": tab.column_names[0], "fields": mts.get("fields"), "source_metadata": mts.get("source_metadata")}
        bits_src = [s for s in mts["sources"] if s["gps_start"] < hi and s["gps_start"] + s["duration_seconds"] > lo]
        names = {}
        for s in bits_src[:1]:
            for d in s["hdf5"]["datasets"]:
                if d["path"] in ("/quality/simple/DQShortnames", "/quality/injections/InjShortnames"):
                    names[d["path"]] = d["value"]
        masks[kind]["shortnames_raw"] = names
json.dump(masks, open(f"{out}/{det}_masks.json", "w"))
log["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
json.dump(log, open(f"{out}/{det}_extract.json", "w"), indent=1)
print(json.dumps({k: log[k] for k in ("det", "n_samples", "n_nan", "npy_sha256", "row_groups")}))
