"""Verify PilotAudit.lean with Lean 4.36.0: 0 warnings, standard axioms, and 6/6 live mutations killed."""

from __future__ import annotations

import json
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

AUDIT_DIR = Path(__file__).resolve().parent
LEAN_FILE = AUDIT_DIR / "PilotAudit.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

# Live breaking mutations: each replaces an exact statement with a false claim and MUST fail Lean compilation.
MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_wrong_su5_ward_target",
        "wardTarget 5 = 432",
        "wardTarget 5 = 430",
    ),
    (
        "M2_wrong_odd_block_drop",
        "((2 * k + 1) * B) / (2 * B) * (2 * B) + B = (2 * k + 1) * B",
        "((2 * k + 1) * B) / (2 * B) * (2 * B) = (2 * k + 1) * B",
    ),
    (
        "M3_wrong_memory_guard_monotone",
        "(3 * peak) / 2 < initEst",
        "(3 * peak) / 2 ≥ initEst",
    ),
    (
        "M4_wrong_nickel_700_pooled_C",
        "4 * (twoM * D - twoTr) = -3 * (D * D)",
        "4 * (twoM * D - twoTr) = 0 * (D * D)",
    ),
    (
        "M5_wrong_traceless_bound_constant",
        "3 * (l1 * l1 + l2 * l2 + l3 * l3) ≤ 3 * ((l1 + l2 + l3) * (l1 + l2 + l3))",
        "3 * (l1 * l1 + l2 * l2 + l3 * l3) ≤ 2 * ((l1 + l2 + l3) * (l1 + l2 + l3))",
    ),
    (
        "M6_wrong_verdict_blocker_precedence",
        "reduceVerdict .blockerDefect .blockerDefect .blockerDefect .verifiedPass .verifiedPass =\n      .holdPrelaunchFixesRequired",
        "reduceVerdict .blockerDefect .blockerDefect .blockerDefect .verifiedPass .verifiedPass =\n      .verifiedLaunchReady",
    ),
]


def verify_lean() -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean 4.36.0 binary not found at {LEAN_BIN}")

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Static hygiene checks
    forbidden = ("sorry", "admit", "native_decide", "axiom ", "import ")
    for kw in forbidden:
        assert kw not in src, f"forbidden Lean token {kw!r} found in {LEAN_FILE.name}"

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True
    )
    lean_version = ver_proc.stdout.strip()

    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Lean compilation failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
        )
    if proc.stderr.strip():
        raise RuntimeError(f"Lean emitted stderr warnings/errors:\n{proc.stderr}")

    # Parse #print axioms lines
    axiom_lines = [
        line.strip()
        for line in proc.stdout.splitlines()
        if "depends on axioms:" in line or "does not depend on any axioms" in line
    ]
    theorems_checked: list[str] = []
    axioms_used: set[str] = set()
    for line in axiom_lines:
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line)
        m_some = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line)
        if m_none:
            theorems_checked.append(m_none.group(1))
        elif m_some:
            theorems_checked.append(m_some.group(1))
            for ax in m_some.group(2).split(","):
                axioms_used.add(ax.strip())
        else:
            raise RuntimeError(f"Unparsed axiom line: {line}")

    assert not (axioms_used - ALLOWED_AXIOMS), f"Disallowed axioms: {axioms_used - ALLOWED_AXIOMS}"
    assert "warning:" not in proc.stdout.lower(), f"Lean stdout warning:\n{proc.stdout}"
    assert len(theorems_checked) == 20, f"Expected 20 theorems, got {len(theorems_checked)}"

    # Live breaking mutations
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="xd1_lean_mut_") as tmp:
        tmp_dir = Path(tmp)
        for mut_id, target_txt, replacement_txt in MUTATIONS:
            assert target_txt in src, f"Mutation target not found for {mut_id}"
            mutated_src = src.replace(target_txt, replacement_txt, 1)
            assert mutated_src != src
            mut_file = tmp_dir / f"{mut_id}.lean"
            mut_file.write_text(mutated_src, encoding="utf-8")
            mproc = subprocess.run(
                [str(LEAN_BIN), str(mut_file)], capture_output=True, text=True
            )
            killed = mproc.returncode != 0
            mutation_results.append(
                {
                    "id": mut_id,
                    "returncode": int(mproc.returncode),
                    "killed": bool(killed),
                }
            )
            if not killed:
                raise RuntimeError(f"Live mutation {mut_id} unexpectedly compiled!")

    return {
        "probe": "P5_lean4_formalization",
        "grade": "VERIFIED_PASS",
        "lean_version": lean_version,
        "file": LEAN_FILE.name,
        "theorem_count": len(theorems_checked),
        "theorems": theorems_checked,
        "axioms_used": sorted(axioms_used),
        "warnings": 0,
        "sorry_count": 0,
        "mutations_total": len(mutation_results),
        "mutations_killed": sum(1 for m in mutation_results if m["killed"]),
        "mutations": mutation_results,
        "findings": [],
    }


def main() -> None:
    out = verify_lean()
    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
