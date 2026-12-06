"""Pure-Init Lean 4.36.0 compiler & live breaking mutation harness for X-E-Schema-C2bBridge."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import tempfile
from typing import Any

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditLink4Bridge.lean"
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
            out[name] = [a.strip() for a in rhs.split(",") if a.strip()]
        elif "does not depend on any axioms" in line:
            name = line.split("'")[1]
            out[name] = []
    return out


def verify_lean() -> dict[str, Any]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in src, "Forbidden sorry token in Lean source"
    assert "native_decide" not in src, "Forbidden native_decide in Lean source"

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

    mutations = [
        (
            "M1_weaken_crossing_strict_to_le",
            "(hlo : lo < rhs) (hhi : rhs < hi)",
            "(hlo : lo ≤ rhs) (hhi : rhs ≤ hi)",
        ),
        (
            "M2_claim_excluded_returns_survives",
            "day0Aggregate cs = AggStatus.excluded",
            "day0Aggregate cs = AggStatus.survivesDay0",
        ),
        (
            "M3_flip_decimal28_rounding_inequality",
            "1973269804 * (10 ^ 21) > 100 * 19732698039999999999999999999",
            "1973269804 * (10 ^ 21) ≤ 100 * 19732698039999999999999999999",
        ),
        (
            "M4_claim_repulsive_alpha_positive",
            "a < 0 ∧ (-a) ≥ 1",
            "a > 0 ∧ (-a) ≥ 1",
        ),
        (
            "M5_drop_required_guard_in_unresolved_theorem",
            "(hreq : c.required = true) (hunres : c.status = CheckStatus.unresolved)",
            "(hreq : c.required = false) (hunres : c.status = CheckStatus.unresolved)",
        ),
    ]

    mut_results = []
    with tempfile.TemporaryDirectory() as td:
        for mid, target, repl in mutations:
            assert target in src, f"Missing mutation target: {mid}"
            p = Path(td) / f"{mid}.lean"
            p.write_text(src.replace(target, repl, 1), encoding="utf-8")
            mp = _run_lean(p)
            mut_results.append({
                "id": mid,
                "returncode": mp.returncode,
                "rejected_by_lean": bool(mp.returncode != 0),
            })

    status = {
        "lean_version": "4.36.0",
        "file": "AuditLink4Bridge.lean",
        "pure_init": True,
        "returncode": proc.returncode,
        "warnings_count": len(warnings),
        "sorry_count": 0,
        "native_decide_count": 0,
        "theorem_count": len(axioms),
        "axioms_by_theorem": axioms,
        "disallowed_axioms": disallowed,
        "mutations": mut_results,
        "all_mutations_rejected": all(m["rejected_by_lean"] for m in mut_results),
        "passed": bool(
            proc.returncode == 0
            and len(warnings) == 0
            and not disallowed
            and len(axioms) >= 12
            and all(m["rejected_by_lean"] for m in mut_results)
        ),
    }
    if proc.returncode != 0:
        status["stdout"] = proc.stdout
        status["stderr"] = proc.stderr
    return status


if __name__ == "__main__":
    res = verify_lean()
    (HERE / "lean_status.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=2, allow_nan=False))
    if not res["passed"]:
        raise SystemExit(1)
