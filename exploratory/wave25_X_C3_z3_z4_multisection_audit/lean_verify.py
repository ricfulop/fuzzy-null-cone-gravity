"""Verify Z3Z4Audit.lean with Lean 4.36.0 pure Init + 4 live failing mutations."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = HERE / "Z3Z4Audit.lean"
STATUS_PATH = HERE / "lean_status.json"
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


def verify_lean() -> dict:
    source = LEAN_FILE.read_text(encoding="utf-8")
    assert "sorry" not in source.lower(), "Forbidden placeholder in Lean source"
    assert "native_decide" not in source, "Forbidden tactic in Lean source"

    res = _run_lean(LEAN_FILE)
    if res.returncode != 0:
        raise RuntimeError(f"Lean compilation failed:\n{res.stdout}\n{res.stderr}")
    if res.stderr.strip():
        raise RuntimeError(f"Unexpected Lean stderr:\n{res.stderr}")
    if "warning:" in res.stdout.lower():
        raise RuntimeError(f"Unexpected Lean warnings:\n{res.stdout}")

    axioms_by_thm: dict[str, list[str]] = {}
    for line in res.stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_by_thm[m_none.group(1)] = []
            continue
        m_ax = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_ax:
            axs = [a.strip() for a in m_ax.group(2).split(",") if a.strip()]
            axioms_by_thm[m_ax.group(1)] = axs

    if len(axioms_by_thm) != 10:
        raise RuntimeError(f"Expected 10 theorem reports, got {len(axioms_by_thm)}:\n{res.stdout}")

    all_axioms = sorted({a for axs in axioms_by_thm.values() for a in axs})
    disallowed = [a for a in all_axioms if a not in ALLOWED_AXIOMS]
    if disallowed:
        raise RuntimeError(f"Disallowed axioms detected: {disallowed}")

    mutations = [
        (
            "M1_wrong_z3_witness_count",
            "countStrictTierA 3 = 2 /\\ countStrictTierA 4 = 3",
            "countStrictTierA 3 = 0 /\\ countStrictTierA 4 = 3",
        ),
        (
            "M2_wrong_b3_dim5_qqql",
            "modN 3 [0, 0, 0, 2] = 2",
            "modN 3 [0, 0, 0, 2] = 0",
        ),
        (
            "M3_wrong_kimura_z4_todd4",
            "3 * 736 - 768 = 720 * 2",
            "3 * 736 - 768 = 720 * 3",
        ),
        (
            "M4_wrong_v5_orthogonality",
            "(3 * d) * a - d * b1 - d * b2 - d * b3 - d * b4 = 0",
            "(3 * d) * a - d * b1 - d * b2 - d * b3 - d * b4 = 1",
        ),
    ]

    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, target, replacement in mutations:
            if target not in source:
                raise RuntimeError(f"Mutation target missing for {name}")
            mutated = source.replace(target, replacement, 1)
            mut_path = Path(tmpdir) / f"{name}.lean"
            mut_path.write_text(mutated, encoding="utf-8")
            mres = _run_lean(mut_path)
            if mres.returncode == 0:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")
            mutation_results.append({"name": name, "exit_code": mres.returncode, "rejected": True})

    status = {
        "lean_version": "4.36.0",
        "pure_init": True,
        "file": LEAN_FILE.name,
        "theorem_count": len(axioms_by_thm),
        "warnings": 0,
        "sorry_count": 0,
        "native_decide_count": 0,
        "axioms_used": all_axioms,
        "axioms_by_theorem": axioms_by_thm,
        "live_mutations_rejected": len(mutation_results),
        "mutations": mutation_results,
    }
    STATUS_PATH.write_text(
        json.dumps(status, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return status


if __name__ == "__main__":
    out = verify_lean()
    print(
        f"Lean PASS: {out['theorem_count']} theorems, axioms={out['axioms_used']}, "
        f"mutations_rejected={out['live_mutations_rejected']}"
    )
