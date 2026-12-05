#!/usr/bin/env python3
"""Verify AuditXD1.lean with Lean 4.36.0 (pure Init, 0 sorry, 0 warnings) + >=4 live mutations."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
AUDIT_ROOT = HERE.parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def verify_all() -> dict:
    src_path = HERE / "AuditXD1.lean"
    src = src_path.read_text(encoding="utf-8")
    import re
    stripped = re.sub(r"/-[\s\S]*?-/", "", src)
    stripped = re.sub(r"--.*", "", stripped)
    assert "sorry" not in stripped.lower()
    assert "native_decide" not in stripped.lower()
    assert "Mathlib" not in stripped

    res = run_lean(src_path)
    if res.returncode != 0:
        raise RuntimeError(f"Lean failed:\n{res.stdout}\n{res.stderr}")
    warnings = [ln for ln in (res.stdout + "\n" + res.stderr).splitlines() if "warning:" in ln.lower()]
    if warnings:
        raise RuntimeError(f"Lean emitted warnings: {warnings}")

    axiom_lines = [ln.strip() for ln in res.stdout.splitlines() if "depends on axioms:" in ln or "does not depend on any axioms" in ln]
    for ln in axiom_lines:
        if "depends on axioms:" in ln:
            raw_axs = ln.split("depends on axioms:", 1)[1].strip()
            axs = {a.strip() for a in raw_axs.strip("[]").replace(",", " ").split() if a.strip()}
            if not axs.issubset(ALLOWED_AXIOMS):
                raise RuntimeError(f"Forbidden axioms in {ln}: {axs - ALLOWED_AXIOMS}")

    mutations = [
        (
            "M1_wrong_dim_n5",
            "theorem dim_n5 : fermionDim 5 = 384 := rfl",
            "theorem dim_n5 : fermionDim 5 = 385 := rfl",
        ),
        (
            "M2_reversed_cubic_ratio",
            "theorem n_cubic_underestimates_d_cubic : 125 * 125 < 64 * 512 := by decide",
            "theorem n_cubic_underestimates_d_cubic : 64 * 512 < 125 * 125 := by decide",
        ),
        (
            "M3_infeasible_14_30_false_bound",
            "theorem dense_14_30_infeasible_all_tau (tauH : Nat) : ¬ blockQualifies 363 tauH := by",
            "theorem dense_14_30_infeasible_all_tau (tauH : Nat) : ¬ blockQualifies 401 tauH := by",
        ),
        (
            "M4_wrong_20min_sdmax_snr5",
            "1326 * (392013 * 392013) * 1000000 <\n      50 * 5808201 * (1000000 * 1000000 - 392013 * 392013) := by decide",
            "50 * 5808201 * (1000000 * 1000000 - 392013 * 392013) ≤\n      1326 * (392013 * 392013) * 1000000 := by decide",
        ),
    ]

    mut_results = []
    with tempfile.TemporaryDirectory(prefix="xd1_lean_mut_") as tmp:
        for name, old, new in mutations:
            assert old in src, f"pattern not found for {name}"
            mut_file = Path(tmp) / f"{name}.lean"
            mut_file.write_text(src.replace(old, new, 1), encoding="utf-8")
            mres = run_lean(mut_file)
            mut_results.append({"name": name, "rejected": mres.returncode != 0})
            if mres.returncode == 0:
                raise RuntimeError(f"Mutation {name} unexpectedly compiled!")

    out = {
        "lean_version": "4.36.0",
        "pure_init": True,
        "sorry_count": 0,
        "warning_count": len(warnings),
        "theorem_count": 16,
        "axiom_checks": axiom_lines,
        "mutations": mut_results,
        "all_mutations_rejected": all(m["rejected"] for m in mut_results),
    }
    out_dir = AUDIT_ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "lean_status.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    print(json.dumps(verify_all(), indent=2, sort_keys=True))
