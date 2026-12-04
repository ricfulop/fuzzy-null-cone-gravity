#!/usr/bin/env python3
"""Lead-auditor probe: can Wave 13 Track 4 (a0a5f68) be split onto main (35f67a9)?

Read-only with respect to git: it only uses `git merge-base`, `git ls-tree` and
`git archive`, extracting trees into a throwaway temporary directory. Nothing is
checked out, merged, or cherry-picked, and no quarantined commit is applied
anywhere; the quarantined commit is only named in an ancestry query.

Three layouts are built under a temporary REPO_ROOT and each Track 4 entry
module is imported in a fresh interpreter:
  A. "track4_only":  Track 4 folder alone on top of main's exploratory/ tree.
  B. "rewired_gate0": as A, plus the Wave 14 Gate 0 hardened dataset loaders,
     with common_track4.GATE0_DIR pointed at them (the only source edit).
  C. "rewired_gate0_strict_api": layout B, and checks that every dl.<name> the
     fronts call exists in the hardened loader module.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tarfile
import io
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "probes_lead_results.json"

MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE0_W14 = "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd"
TRACK4 = "a0a5f68"
REVPHYS = "d0e2d6f"
QUARANTINED = "c3c4dca"
T4_DIR = "exploratory/wave13_track4_live_observational_tests"
G0_W14_DIR = "exploratory/wave14_gate0_hardening_and_dispatch"
W12_P1_DIR = "exploratory/wave12_pillar1_bh_interior_and_echoes"
W13_G0_DIR = "exploratory/wave13_gate0_farkas_and_datasets"
FRONTS = ["common_track4", "front_a_kerr_teukolsky_gwosc",
          "front_b_cosmology_mcmc_model_c", "front_c_heasarc_multimessenger_bounds"]
FALLBACK_REPO = Path("/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity")


def repo_root() -> Path:
    try:
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE,
                             capture_output=True, text=True, check=True).stdout.strip()
        root = Path(top)
    except (subprocess.CalledProcessError, FileNotFoundError):
        root = FALLBACK_REPO
    if git(root, "cat-file", "-e", f"{TRACK4}^{{commit}}", check=False).returncode != 0:
        root = FALLBACK_REPO
    return root


def git(root: Path, *args: str, check: bool = True, binary: bool = False):
    return subprocess.run(["git", *args], cwd=root, capture_output=True,
                          text=not binary, check=check)


def is_ancestor(root: Path, a: str, b: str) -> bool:
    return git(root, "merge-base", "--is-ancestor", a, b, check=False).returncode == 0


def extract(root: Path, commit: str, path: str, dest: Path) -> int:
    blob = git(root, "archive", "--format=tar", commit, path, binary=True).stdout
    with tarfile.open(fileobj=io.BytesIO(blob)) as tf:
        members = [m for m in tf.getmembers() if m.isfile()]
        tf.extractall(dest, members=members, filter="data")
    return len(members)


def try_import(folder: Path, module: str) -> dict:
    code = ("import sys; sys.path.insert(0, '.'); "
            f"import {module}; print('IMPORT_OK')")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-c", code], cwd=folder, capture_output=True,
                       text=True, env=env)
    err_lines = [ln for ln in p.stderr.strip().splitlines() if ln.strip()]
    last = err_lines[-1] if err_lines else ""
    missing = re.search(r"No module named '([^']+)'", p.stderr)
    return {"ok": p.returncode == 0 and "IMPORT_OK" in p.stdout,
            "returncode": p.returncode,
            "missing_module": missing.group(1) if missing else None,
            "last_error_line": last[:300]}


def main() -> None:
    root = repo_root()
    res: dict = {"main": MAIN, "gate0_w14": GATE0_W14, "track4": TRACK4,
                 "revphys": REVPHYS}

    # --- ancestry --------------------------------------------------------
    res["ancestry"] = {
        "track4_merge_base_with_main": git(root, "merge-base", TRACK4, MAIN).stdout.strip()[:7],
        "revphys_merge_base_with_main": git(root, "merge-base", REVPHYS, MAIN).stdout.strip()[:7],
        "track4_contains_quarantined": is_ancestor(root, QUARANTINED, TRACK4),
        "revphys_contains_quarantined": is_ancestor(root, QUARANTINED, REVPHYS),
        "main_contains_quarantined": is_ancestor(root, QUARANTINED, MAIN),
    }
    base = git(root, "merge-base", TRACK4, MAIN).stdout.strip()
    names = git(root, "diff", "--name-only", base, TRACK4).stdout.split()
    tops: dict = {}
    for n in names:
        key = "/".join(n.split("/")[:2])
        tops[key] = tops.get(key, 0) + 1
    res["track4_diff_vs_merge_base_by_folder"] = dict(sorted(tops.items()))
    res["main_has_dirs"] = {d: bool(git(root, "ls-tree", "-d", MAIN, d).stdout.strip())
                           for d in (W12_P1_DIR, W13_G0_DIR, T4_DIR)}

    # --- static dependency scan ------------------------------------------
    calls: dict = {}
    for mod in FRONTS:
        src = git(root, "show", f"{TRACK4}:{T4_DIR}/{mod}.py").stdout
        calls[mod] = {
            "dl_calls": sorted(set(re.findall(r"\bdl\.([A-Za-z_][A-Za-z_0-9]*)", src))),
            "m1d_calls": sorted(set(re.findall(r"\bm1d\.([A-Za-z_][A-Za-z_0-9]*)", src))),
            "imports_module1d": bool(re.search(r"^import module1d_kerr_superradiant_echo_phase",
                                               src, re.M)),
        }
    res["static_calls"] = calls
    w14_src = git(root, "show", f"{GATE0_W14}:{G0_W14_DIR}/dataset_loaders.py").stdout
    w14_defs = sorted(set(re.findall(r"^def ([A-Za-z_][A-Za-z_0-9]*)", w14_src, re.M)))
    res["gate0_w14_loader_defs"] = w14_defs
    missing_api = {m: [c for c in v["dl_calls"] if c not in w14_defs] for m, v in calls.items()}
    res["dl_calls_missing_from_gate0_w14"] = missing_api

    # --- live import matrix -----------------------------------------------
    layouts: dict = {}
    with tempfile.TemporaryDirectory(prefix="w14g1_split_") as tmp:
        for layout in ("track4_only", "rewired_gate0"):
            r = Path(tmp) / layout
            r.mkdir()
            n_t4 = extract(root, TRACK4, T4_DIR, r)
            info: dict = {"track4_files": n_t4}
            folder = r / T4_DIR
            if layout == "rewired_gate0":
                info["gate0_files"] = extract(root, GATE0_W14, G0_W14_DIR, r)
                ct = folder / "common_track4.py"
                txt = ct.read_text(encoding="utf-8")
                old = '"wave13_gate0_farkas_and_datasets"'
                assert txt.count(old) == 1
                ct.write_text(txt.replace(old, '"wave14_gate0_hardening_and_dispatch"'),
                              encoding="utf-8")
                info["source_edit"] = "common_track4.GATE0_DIR -> wave14_gate0_hardening_and_dispatch"
            info["imports"] = {m: try_import(folder, m) for m in FRONTS}
            layouts[layout] = info
    res["import_matrix"] = layouts

    rw = layouts["rewired_gate0"]["imports"]
    res["verdict"] = {
        "track4_cherry_pickable_as_is": all(v["ok"] for v in layouts["track4_only"]["imports"].values()),
        "front_b_splittable_with_gate0_rewire": rw["common_track4"]["ok"]
            and rw["front_b_cosmology_mcmc_model_c"]["ok"]
            and not missing_api["front_b_cosmology_mcmc_model_c"],
        "front_a_blocked_by": rw["front_a_kerr_teukolsky_gwosc"]["missing_module"],
        "front_c_blocked_by": rw["front_c_heasarc_multimessenger_bounds"]["missing_module"],
        "blocking_module_lives_only_in": W12_P1_DIR,
    }
    OUT.write_text(json.dumps(res, indent=2, sort_keys=False, allow_nan=False) + "\n",
                   encoding="utf-8")
    print(json.dumps(res["verdict"], indent=2))


if __name__ == "__main__":
    main()
