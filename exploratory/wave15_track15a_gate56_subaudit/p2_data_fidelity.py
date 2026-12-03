#!/usr/bin/env python3
"""Probe 2: Gate 6 dataset fidelity against Gate 0 (2e64ac6).

Independent: own SHA-256/byte-size recomputation, own parsers for the
covariances, byte diff of the loader and manifest taken straight from the
two git commits. Tamper detection exercises the Gate 0 loader (the bytes at
2e64ac6, identical to the Gate 6 copy) in a subprocess against a temporary
cache in which one file is corrupted and one is missing. No audited Gate 5/6
module is imported.

Usage: python3 p2_data_fidelity.py [--cache DIR]  (writes p2_data_fidelity_results.json)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "p2_data_fidelity_results.json"
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
GATE0 = "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
G0DIR = "exploratory/wave14_gate0_hardening_and_dispatch"
DEFAULT_CACHE = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache")


def git_bytes(sha, path):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{sha}:{path}"], capture_output=True, check=True).stdout


def sha(b):
    return hashlib.sha256(b).hexdigest()


def file_sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_des(cache):
    import csv
    with open(cache / "sn/DES-SN5YR_HD.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    err = np.array([float(r["MUERR_FINAL"]) for r in rows])
    raw = (cache / "sn/DES-SN5YR_covsys_000.txt").read_text().split()
    n = int(raw[0])
    cs = np.array(raw[1:], dtype=float).reshape(n, n)
    return rows, err, cs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, default=Path(os.environ.get("QG_DATA_CACHE", str(DEFAULT_CACHE))))
    args = ap.parse_args()
    cache = args.cache
    res = {"probe": "P2 Gate 6 data fidelity vs Gate 0", "imports_from_audited_code": 0, "cache_root": str(cache),
           "cache_present": cache.is_dir()}

    # 1. byte diff loader + manifest between the two commits
    diff = {}
    for name in ("dataset_loaders.py", "datasets_manifest.json"):
        b6, b0 = git_bytes(GATE6, f"{G6DIR}/{name}"), git_bytes(GATE0, f"{G0DIR}/{name}")
        diff[name] = {"gate6_sha256": sha(b6), "gate0_sha256": sha(b0), "byte_identical": b6 == b0,
                      "bytes": len(b6)}
    res["loader_manifest_diff"] = diff
    manifest = json.loads(git_bytes(GATE0, f"{G0DIR}/datasets_manifest.json"))
    files = manifest["files"]

    # 2. recompute SHA-256 and byte size of every cached manifest file
    rows, mism = [], []
    for key, e in files.items():
        p = cache / e["rel_path"]
        ok = p.is_file()
        digest = file_sha(p) if ok else None
        size = p.stat().st_size if ok else None
        good = ok and digest == e["sha256"] and size == e["bytes"]
        rows.append({"key": key, "rel_path": e["rel_path"], "exists": ok, "sha_match": digest == e["sha256"],
                     "size_match": size == e["bytes"], "bytes": size})
        if not good:
            mism.append(key)
    res["manifest_file_count"] = len(files)
    res["manifest_files_matching_sha_and_size"] = len(files) - len(mism)
    res["manifest_mismatches"] = mism
    res["manifest_rows"] = rows

    # 3. the separate GWOSC supplement (6 files) pinned by Gate 6
    supp = json.loads(git_bytes(GATE6, f"{G6DIR}/gwosc_supplement.json"))
    srows = []
    for ev, entries in supp.items():
        meta_urls = None
        mp = cache / entries["meta"]["rel_path"]
        if mp.is_file():
            meta = json.loads(mp.read_text())
            evd = next(iter(meta["events"].values()))
            meta_urls = {s["url"] for s in evd["strain"]}
        for k, e in entries.items():
            p = cache / e["rel_path"]
            d = file_sha(p) if p.is_file() else None
            srows.append({"event": ev, "item": k, "sha_match": d == e["sha256"],
                          "url_listed_in_pinned_event_json": (e["url"] in meta_urls) if (meta_urls and k != "meta") else None})
    res["gwosc_supplement"] = {"files": len(srows), "sha_matches": sum(r["sha_match"] for r in srows),
                               "urls_listed": sum(bool(r["url_listed_in_pinned_event_json"]) for r in srows if r["item"] != "meta"),
                               "rows": srows}

    # 4. tamper detection with the Gate 0 loader bytes in a subprocess
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as td:
        td = Path(td)
        loaddir = td / "loader"; loaddir.mkdir()
        (loaddir / "dataset_loaders.py").write_bytes(git_bytes(GATE0, f"{G0DIR}/dataset_loaders.py"))
        (loaddir / "datasets_manifest.json").write_bytes(git_bytes(GATE0, f"{G0DIR}/datasets_manifest.json"))
        tcache = td / "cache"
        for e in files.values():
            dst = tcache / e["rel_path"]; dst.parent.mkdir(parents=True, exist_ok=True)
            os.symlink(cache / e["rel_path"], dst)
        # corrupt one byte of a copied BAO mean file; remove the SDSS covariance
        victim = tcache / files["desi_dr2_mean"]["rel_path"]
        data = bytearray((cache / files["desi_dr2_mean"]["rel_path"]).read_bytes())
        victim.unlink(); data[-2] ^= 0x01; victim.write_bytes(bytes(data))
        (tcache / files["sdss_dr12_fs_cov"]["rel_path"]).unlink()
        probe = (
            "import sys, json\n"
            "sys.path.insert(0, sys.argv[1])\n"
            "import dataset_loaders as L\n"
            "out = {}\n"
            "for key in ('desi_dr2_mean', 'sdss_dr12_fs_cov', 'desi_dr1_mean'):\n"
            "    try:\n"
            "        L.verified_path(key); out[key] = 'accepted'\n"
            "    except Exception as exc:\n"
            "        out[key] = type(exc).__name__\n"
            "print(json.dumps(out))\n")
        env = dict(os.environ, QG_DATA_CACHE=str(tcache), PYTHONDONTWRITEBYTECODE="1")
        r = subprocess.run([sys.executable, "-c", probe, str(loaddir)], capture_output=True, text=True, env=env,
                           cwd=str(td))
        res["tamper_detection"] = {"stdout": r.stdout.strip(), "returncode": r.returncode,
                                   "result": json.loads(r.stdout) if r.returncode == 0 else None}

    # 5. covariance properties (own parsers)
    rows_des, err, cs = parse_des(cache)
    sym = float(np.max(np.abs(cs - cs.T)))
    ev_sys = np.linalg.eigvalsh(0.5 * (cs + cs.T))
    tot = 0.5 * (cs + cs.T) + np.diag(err ** 2)
    ev_tot = np.linalg.eigvalsh(tot)
    res["des_sn5yr"] = {"n": len(rows_des), "cov_sys_max_asym": sym, "cov_sys_negative_eigenvalues": int(np.sum(ev_sys < 0)),
                        "cov_sys_min_eig": float(ev_sys.min()), "cov_sys_max_eig": float(ev_sys.max()),
                        "cov_sys_most_negative_over_min_diag_err2": float(ev_sys.min() / np.min(err ** 2)),
                        "cov_tot_min_eig": float(ev_tot.min()), "cov_tot_condition": float(ev_tot.max() / ev_tot.min()),
                        "cov_tot_negative_eigenvalues": int(np.sum(ev_tot <= 0))}
    # Pantheon+
    lines = (cache / "sn/Pantheon+SH0ES.dat").read_text().split("\n")
    hdr = lines[0].split()
    body = [l.split() for l in lines[1:] if l.strip()]
    z = np.array([float(b[hdr.index("zHD")]) for b in body])
    raw = (cache / "sn/Pantheon+SH0ES_STAT+SYS.cov").read_text().split()
    n = int(raw[0]); C = np.array(raw[1:], dtype=float).reshape(n, n)
    m = z > 0.01
    Cm = 0.5 * (C + C.T)[np.ix_(m, m)]
    evp = np.linalg.eigvalsh(Cm)
    res["pantheon_plus"] = {"rows": int(n), "rows_z_gt_0p01": int(m.sum()), "raw_max_asym": float(np.max(np.abs(C - C.T))),
                            "subset_min_eig": float(evp.min()), "subset_condition": float(evp.max() / evp.min())}
    # BAO / SDSS files echo
    def read_vec(rel):
        out = []
        for l in (cache / rel).read_text().splitlines():
            s = l.strip()
            if s and not s.startswith("#"):
                p = s.split(); out.append([float(p[0]), float(p[1]), p[2] if len(p) > 2 else ""])
        return out
    res["desi_dr2_mean"] = read_vec("bao/desi_dr2_bao_mean.txt")
    res["desi_dr1_mean"] = read_vec("bao/desi_dr1_bao_mean.txt")
    res["sdss_dr12_mean"] = read_vec("bao/sdss_dr12_fs_mean.dat")
    for rel, key in (("bao/desi_dr2_bao_cov.txt", "desi_dr2_cov_min_eig"), ("bao/desi_dr1_bao_cov.txt", "desi_dr1_cov_min_eig"),
                     ("bao/sdss_dr12_fs_cov.txt", "sdss_cov_min_eig")):
        M = np.loadtxt(cache / rel)
        res[key] = float(np.linalg.eigvalsh(0.5 * (M + M.T)).min())
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    short = {k: v for k, v in res.items() if k not in ("manifest_rows",)}
    short["gwosc_supplement"] = {k: v for k, v in res["gwosc_supplement"].items() if k != "rows"}
    print(json.dumps(short, indent=1))


if __name__ == "__main__":
    main()
