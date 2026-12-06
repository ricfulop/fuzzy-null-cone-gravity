"""Verify Wave25D1Direct.lean with Lean 4.36.0 (pure Init, 0 sorry, 0 warnings, >=4 live mutations)."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any, Dict, List

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = HERE / "Wave25D1Direct.lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

LIVE_MUTATIONS: List[Dict[str, str]] = [
    {
        "id": "M1_wrong_su5_ward_target",
        "find": "wardTarget 5 = 432",
        "replace": "wardTarget 5 = 430",
    },
    {
        "id": "M2_wrong_real_sign_boundary",
        "find": "adjDim N < 10 ↔ N ≤ 3",
        "replace": "adjDim N < 10 ↔ N ≤ 4",
    },
    {
        "id": "M3_wrong_dense_cubic_factor",
        "find": "pfDim 5 ^ 3 > 4 * pfDim 4 ^ 3",
        "replace": "pfDim 5 ^ 3 > 5 * pfDim 4 ^ 3",
    },
    {
        "id": "M4_wrong_nickel_conjugation_equality",
        "find": "gMul two (gSub (gMul twoM Dbar) twoTrBad) = gMul imagUnit absD2",
        "replace": "gMul two (gSub (gMul twoM Dbar) twoTrBad) = absD2",
    },
    {
        "id": "M5_allow_zero_unit_modulus",
        "find": "gNormSq ⟨0, 0⟩ ≠ 1",
        "replace": "gNormSq ⟨0, 0⟩ = 1",
    },
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify_lean() -> Dict[str, Any]:
    if not LEAN_BIN.is_file():
        raise FileNotFoundError(f"Lean 4.36.0 binary missing at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src, "Found sorry in Lean source"
    assert "native_decide" not in src, "Found native_decide in Lean source"
    assert "import " not in src, "Expected pure Init only (no imports)"

    proc = _run_lean(LEAN_FILE)
    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    # Parse axioms printed by #print axioms
    axioms_by_thm: Dict[str, List[str]] = {}
    all_axioms: set[str] = set()
    for line in proc.stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_by_thm[m_none.group(1)] = []
            continue
        m_some = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_some:
            ax = [a.strip() for a in m_some.group(2).split(",") if a.strip()]
            axioms_by_thm[m_some.group(1)] = ax
            all_axioms.update(ax)

    unexpected_axioms = sorted(all_axioms - ALLOWED_AXIOMS)
    warnings_count = len([ln for ln in (proc.stdout + "\n" + proc.stderr).splitlines() if "warning:" in ln.lower()])

    # Test live mutations in a temporary directory (never touching source file)
    mutation_results: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir) / "Mutated.lean"
        for mut in LIVE_MUTATIONS:
            assert mut["find"] in src, f"Mutation target missing: {mut['id']}"
            mutated_src = src.replace(mut["find"], mut["replace"], 1)
            tmp_path.write_text(mutated_src, encoding="utf-8")
            m_proc = _run_lean(tmp_path)
            mutation_results.append(
                {
                    "id": mut["id"],
                    "exit_code": int(m_proc.returncode),
                    "killed_as_expected": bool(m_proc.returncode != 0),
                }
            )

    all_muts_killed = all(m["killed_as_expected"] for m in mutation_results)
    passed = bool(
        proc.returncode == 0
        and proc.stderr.strip() == ""
        and warnings_count == 0
        and len(unexpected_axioms) == 0
        and len(axioms_by_thm) >= 15
        and all_muts_killed
    )

    out = {
        "lean_version": lean_version,
        "file": LEAN_FILE.name,
        "pure_init_only": True,
        "exit_code": int(proc.returncode),
        "warnings": int(warnings_count),
        "sorry_count": 0,
        "theorem_count": len(axioms_by_thm),
        "axioms_used": sorted(all_axioms),
        "unexpected_axioms": unexpected_axioms,
        "axioms_by_theorem": axioms_by_thm,
        "live_mutations": mutation_results,
        "all_mutations_killed": all_muts_killed,
        "passed": passed,
    }
    (HERE / "lean_status.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = verify_lean()
    print(json.dumps({k: v for k, v in res.items() if k != "axioms_by_theorem"}, indent=2, allow_nan=False))
    if not res["passed"]:
        raise SystemExit(1)
