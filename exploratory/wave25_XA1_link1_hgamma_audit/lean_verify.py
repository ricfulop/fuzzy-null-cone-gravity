"""Task T4: Lean 4.36.0 pure-Init verification + 5 live failing mutation checks."""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
LEAN_FILE = HERE / "AuditXA1.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _run_lean(path: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src, "Found sorry in Lean file"
    assert "native_decide" not in src, "Found native_decide in Lean file"
    assert re.search(r"^import\s+Init\s*$", src, re.M), "Missing import Init"
    imports = re.findall(r"^import\s+(\S+)", src, re.M)
    assert imports == ["Init"], f"Non-pure-Init imports: {imports}"

    res = _run_lean(LEAN_FILE)
    assert res.returncode == 0, f"Lean compilation failed:\n{res.stdout}\n{res.stderr}"
    assert res.stderr.strip() == "", f"Lean stderr non-empty (warnings?):\n{res.stderr}"
    assert "warning:" not in res.stdout.lower(), f"Lean warning in stdout:\n{res.stdout}"

    # Parse #print axioms lines
    used_axioms: set[str] = set()
    printed_theorems: list[str] = []
    for line in res.stdout.splitlines():
        m_none = re.match(r"'([^']+)' does not depend on any axioms", line.strip())
        if m_none:
            printed_theorems.append(m_none.group(1))
            continue
        m_ax = re.match(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", line.strip())
        if m_ax:
            printed_theorems.append(m_ax.group(1))
            for ax in m_ax.group(2).split(","):
                ax = ax.strip()
                if ax:
                    used_axioms.add(ax)
    assert used_axioms.issubset(ALLOWED_AXIOMS), f"Forbidden axioms: {used_axioms - ALLOWED_AXIOMS}"

    theorems_declared = re.findall(r"^theorem\s+(\w+)", src, re.M)

    # 5 live mutations that MUST break Lean compilation
    mutations = [
        (
            "M1_wrong_ffhh_mass_dimension",
            "((4 + 3 + 1) - 2 * 3 = 2)",
            "((4 + 3 + 1) - 2 * 3 = 4)",
        ),
        (
            "M2_wrong_qed_factor16_threshold",
            "(16 * g2_1440) * 45 = 176 * 1440",
            "(1 * g2_1440) * 45 = 176 * 1440",
        ),
        (
            "M3_wrong_beta_factor4_scaling",
            "4 * (-1 : Int) * 180 = (-1 : Int) * 720",
            "1 * (-1 : Int) * 180 = (-1 : Int) * 720",
        ),
        (
            "M4_negative_bernstein_coeff_q4",
            "def q4BernsteinCoeffs : List Int := [30888000, 30888000, 5408858, 7368495]",
            "def q4BernsteinCoeffs : List Int := [30888000, 30888000, -5408858, 7368495]",
        ),
        (
            "M5_flip_c25_ell22_negative_witness_sign",
            "evalHomogPoly 11 64 21 0 c22AtC25 < 0",
            "evalHomogPoly 11 64 21 0 c22AtC25 > 0",
        ),
    ]
    mutation_results = []
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        for name, old, new in mutations:
            assert old in src, f"Mutation target not found for {name}"
            mut_path = td_path / f"{name}.lean"
            mut_path.write_text(src.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(mut_path)
            assert mres.returncode != 0, f"Live mutation {name} unexpectedly compiled!"
            mutation_results.append(
                {
                    "id": name,
                    "rejected": True,
                    "returncode": mres.returncode,
                    "error_excerpt": (mres.stdout + mres.stderr).strip().splitlines()[0][:160],
                }
            )

    out = {
        "lean_version": "4.36.0",
        "imports": imports,
        "file": LEAN_FILE.name,
        "returncode": res.returncode,
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(theorems_declared),
        "theorems": theorems_declared,
        "axioms_checked_theorems": printed_theorems,
        "used_axioms": sorted(used_axioms),
        "axioms_subset_allowed": True,
        "mutations_total": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "mutations": mutation_results,
    }
    out_dir = HERE / "results"
    out_dir.mkdir(exist_ok=True)
    (out_dir / "lean_status.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    info = verify()
    print(
        f"Lean 4.36.0 PASS: {info['theorem_count']} theorems, 0 warnings, 0 sorry, "
        f"axioms={info['used_axioms']}, mutations rejected={info['mutations_rejected']}/{info['mutations_total']}"
    )
