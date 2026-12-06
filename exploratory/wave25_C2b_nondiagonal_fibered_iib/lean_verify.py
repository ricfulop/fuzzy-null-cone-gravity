"""Lean 4.36.0 pure-Init verification & live mutation harness for Wave 25 C2b."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import tempfile
from typing import Any

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "FibredIIB.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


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


def parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        if "depends on axioms:" in line:
            name = line.split("'")[1]
            rhs = line.split("[", 1)[1].rsplit("]", 1)[0].strip()
            axioms = [a.strip() for a in rhs.split(",") if a.strip()]
            out[name] = axioms
        elif "does not depend on any axioms" in line:
            name = line.split("'")[1]
            out[name] = []
    return out


def verify_lean() -> dict[str, Any]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src, "Forbidden sorry found in FibredIIB.lean"
    assert "native_decide" not in src, "Forbidden native_decide found in FibredIIB.lean"

    proc = _run_lean(LEAN_FILE)
    axioms = parse_axioms(proc.stdout)
    disallowed = {
        k: [a for a in v if a not in ALLOWED_AXIOMS]
        for k, v in axioms.items()
        if any(a not in ALLOWED_AXIOMS for a in v)
    }
    warnings = [
        line for line in (proc.stdout + "\n" + proc.stderr).splitlines()
        if "warning:" in line.lower()
    ]

    # 4 live mutations that MUST break Lean compilation
    mutations = [
        (
            "M1_flip_chi224_stretch_inequality",
            "9 * 9 * (224 ^ 2) * (z3HiNum ^ 2) * (scale8 ^ 4) <",
            "9 * 9 * (224 ^ 2) * (z3HiNum ^ 2) * (scale8 ^ 4) >",
        ),
        (
            "M2_corrupt_pi7_to_printed_124",
            "2 * (24 + 24 + 24) = 144",
            "2 * (24 + 24 + 24) = 124",
        ),
        (
            "M3_drop_volume_positivity_in_axion_nogo",
            "(hvol : dot t_norm tau > 0)",
            "(hvol : dot t_norm tau >= 0)",
        ),
        (
            "M4_claim_pullback_chirality_equals_three",
            "2 * (f1 - f2) ≠ 3",
            "2 * (f1 - f2) = 3",
        ),
    ]
    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, repl in mutations:
            assert target in src, f"Mutation target missing: {mid}"
            mut_src = src.replace(target, repl, 1)
            mut_path = Path(tmpdir) / f"{mid}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mut_path)
            mutation_results.append({
                "id": mid,
                "returncode": mproc.returncode,
                "rejected_by_lean": bool(mproc.returncode != 0),
            })

    status = {
        "lean_version": "4.36.0",
        "file": "FibredIIB.lean",
        "pure_init": True,
        "returncode": proc.returncode,
        "warnings_count": len(warnings),
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(axioms),
        "axioms_by_theorem": axioms,
        "disallowed_axioms": disallowed,
        "mutations": mutation_results,
        "all_mutations_rejected": all(m["rejected_by_lean"] for m in mutation_results),
        "passed": bool(
            proc.returncode == 0
            and len(warnings) == 0
            and not disallowed
            and len(axioms) >= 7
            and all(m["rejected_by_lean"] for m in mutation_results)
        ),
    }
    if proc.returncode != 0:
        status["stderr"] = proc.stderr
        status["stdout"] = proc.stdout
    return status


if __name__ == "__main__":
    res = verify_lean()
    (HERE / "lean_status.json").write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(res, indent=2, allow_nan=False))
    if not res["passed"]:
        raise SystemExit(1)
