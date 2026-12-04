"""Rerun Track 20E's own suite, Lean freeze and reproduce.py from a clean checkout
of 167a62c, then apply field mutations and record which tests catch them.

Usage: python3 hygiene_20e.py <detached checkout of 167a62c>
This executes 20E's code (not quarantined) inside that checkout only; nothing is
imported into this folder. Output: hygiene_20e.json next to this file.
"""

import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SUB = "exploratory/wave20_track20e_kerr_port_contact_impedance"
RES_20E = "167a62c9d6ea12c9fb7b8e86b5d0aee7dacc3aaf"
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")

MUTATIONS = [
    ("D_need_value", "prereg_20e.json",
     '"D_need_witness": 1.2678551988411567e-06', '"D_need_witness": 1.3678551988411567e-06'),
    ("mirror_Lambda_bound", "prereg_20e.json",
     '"mirror_Lambda_strict_upper": 1e+60', '"mirror_Lambda_strict_upper": 1e+70'),
    ("handoff_outcome", "wave21_handoff.json",
     '"outcome": "UNDERDETERMINED"', '"outcome": "MIRROR"'),
    ("handoff_D_need_band", "wave21_handoff.json",
     '"D_need_largest_empirical_band_peak": 0.002652368271342364',
     '"D_need_largest_empirical_band_peak": 0.003652368271342364'),
    ("report_headline_outcome", "report.md",
     "**UNDERDETERMINED · Recommend HOLD", "**MIRROR · Recommend RETIRE"),
    ("report_D_need_value", "report.md", "2.65237", "3.65237"),
]


def wait_for_load(limit=24.0):
    while os.getloadavg()[0] > limit:
        time.sleep(30)


def pytest(folder):
    wait_for_load()
    t0 = time.time()
    out = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error",
                          "-v", "-q", "-rA"], cwd=folder, env=ENV, capture_output=True, text=True)
    text = out.stdout + out.stderr
    summary = [ln for ln in text.splitlines() if re.search(r"\d+ (passed|failed)", ln)]
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)",
                                                summary[-1] if summary else "")}
    failed = sorted(set(re.findall(r"FAILED [^:]+::(\w+)", text)))
    return {"returncode": out.returncode, "counts": counts, "failed_tests": failed,
            "seconds": round(time.time() - t0, 1), "summary": summary[-1] if summary else ""}


def lean(folder):
    out = subprocess.run([LEAN, "Freeze20E.lean"], cwd=folder, env=ENV, capture_output=True, text=True)
    src = (folder / "Freeze20E.lean").read_text()
    return {"returncode": out.returncode, "stderr": out.stderr,
            "theorems": len(re.findall(r"^theorem ", src, re.MULTILINE)),
            "no_axioms_lines": out.stdout.count("does not depend on any axioms"),
            "warning": "warning" in out.stdout.lower(), "sorry": "sorry" in src,
            "native_decide": "native_decide" in src}


def git(repo, *args):
    return subprocess.run(("git", *args), cwd=repo, capture_output=True, text=True)


def main(checkout):
    repo = Path(checkout).resolve()
    folder = repo / SUB
    assert git(repo, "rev-parse", "HEAD").stdout.strip() == RES_20E
    assert git(repo, "status", "--porcelain").stdout == ""
    record = {"checkout_head": RES_20E}
    record["pytest_clean"] = pytest(folder)
    record["lean"] = lean(folder)
    wait_for_load()
    t0 = time.time()
    rep = subprocess.run([sys.executable, "reproduce.py"], cwd=folder, env=ENV, capture_output=True, text=True)
    record["reproduce"] = {"returncode": rep.returncode, "seconds": round(time.time() - t0, 1),
                           "tracked_changes_after": git(repo, "status", "--porcelain").stdout.splitlines()}
    git(repo, "checkout", "--", SUB)
    results = []
    for name, file, old, new in MUTATIONS:
        path = folder / file
        text = path.read_text()
        assert text.count(old) >= 1, (name, old)
        path.write_text(text.replace(old, new, 1))
        res = pytest(folder)
        git(repo, "checkout", "--", SUB + "/" + file)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == hashlib.sha256(
            git(repo, "show", f"HEAD:{SUB}/{file}").stdout.encode()).hexdigest()
        results.append({"mutation": name, "file": file, "caught": res["returncode"] != 0,
                        "failed_tests": res["failed_tests"], "counts": res["counts"]})
    record["mutations"] = results
    record["clean_after"] = git(repo, "status", "--porcelain").stdout == ""
    (HERE / "hygiene_20e.json").write_text(json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(record, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
