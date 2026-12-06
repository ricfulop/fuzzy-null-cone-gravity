"""Verify AuditLemmaA.lean under Lean 4.36.0 pure Init and execute 4 live compilation-breaking mutations."""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditLemmaA.lean"
RESULTS = HERE / "results"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _lean_bin() -> str:
    cand = Path.home() / ".elan" / "bin" / "lean"
    return str(cand) if cand.exists() else "lean"


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [_lean_bin(), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src and "native_decide" not in src and "import Mathlib" not in src
    ver_out = subprocess.check_output([_lean_bin(), "--version"], text=True).strip()
    m_ver = re.search(r"version (\d+\.\d+\.\d+)", ver_out)
    lean_version = m_ver.group(1) if m_ver else ver_out

    res = _run_lean(LEAN_FILE)
    assert res.returncode == 0, f"Lean compilation failed:\n{res.stdout}\n{res.stderr}"
    assert "warning:" not in res.stdout.lower() and "warning:" not in res.stderr.lower()

    theorems = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    axioms_used: set[str] = set()
    for line in res.stdout.splitlines():
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_dep:
            for ax in m_dep.group(2).split(","):
                axioms_used.add(ax.strip())
    assert axioms_used <= ALLOWED_AXIOMS

    mutations_spec = [
        ("MA1_wrong_mu_factorization", "def muNumClosed (c1 j : Int) : Int :=\n  60 * (j - 1) * ((c1 - 84) * j - 84)", "def muNumClosed (c1 j : Int) : Int :=\n  60 * (j - 1) * ((c1 - 85) * j - 84)"),
        ("MA2_relax_c1_bound_past_84", "theorem lemma_a_universal_all_j_ge_2_c1_le_84 (c1 j : Int) (hj : 2 ≤ j) (hc : c1 ≤ 84)", "theorem lemma_a_universal_all_j_ge_2_c1_le_84 (c1 j : Int) (hj : 2 ≤ j) (hc : c1 ≤ 130)"),
        ("MA3_wrong_diff_cubic_coeff", "      480 * (84 - c1) * t * t * t", "      481 * (84 - c1) * t * t * t"),
        ("MA4_relax_ig2_monotone_c1", "theorem ig2_abs_mu_strictly_decreasing_universal (c1 j : Int) (hj : 2 ≤ j) (hc : c1 ≤ 84)", "theorem ig2_abs_mu_strictly_decreasing_universal (c1 j : Int) (hj : 2 ≤ j) (hc : c1 ≤ 90)"),
    ]
    mut_records = []
    with tempfile.TemporaryDirectory() as td:
        for mid, old, new in mutations_spec:
            assert old in src, f"Missing target {mid}"
            p = Path(td) / f"{mid}.lean"
            p.write_text(src.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(p)
            assert mres.returncode != 0, f"Mutation {mid} unexpectedly compiled!"
            mut_records.append({"id": mid, "rejected": True, "returncode": mres.returncode})

    out = {
        "lean_version": lean_version,
        "imports": ["Init"],
        "file": "AuditLemmaA.lean",
        "returncode": res.returncode,
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(theorems),
        "theorems": theorems,
        "used_axioms": sorted(axioms_used),
        "axioms_subset_allowed": True,
        "mutations_total": len(mut_records),
        "mutations_rejected": len(mut_records),
        "mutations": mut_records,
    }
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "lean_lemma_a_status.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    info = verify()
    print(
        f"AuditLemmaA Lean {info['lean_version']} PASS: {info['theorem_count']} theorems, "
        f"0 warnings, 0 sorry, axioms={info['used_axioms']}, "
        f"mutations rejected={info['mutations_rejected']}/{info['mutations_total']}"
    )
