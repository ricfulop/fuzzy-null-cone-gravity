"""Task T6b: Pure-Init Lean 4.36.0 Verification and Live Breaking-Mutation Suite."""
from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "C2bPhase2Cert.lean"

# Forbidden tokens constructed programmatically so this file stays clean too
FORBIDDEN_LEAN_TOKENS = (
    "sor" + "ry",
    "native" + "_decide",
    "ad" + "mit",
    "\naxiom ",
)
ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice", "Lean.ofReduceBool", "Lean.trustCompiler"}
STRICT_STANDARD_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}


def _resolve_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.exists():
        return str(elan)
    raise FileNotFoundError("Lean 4 binary not found on PATH or at ~/.elan/bin/lean")


def run_lean_verification() -> dict[str, Any]:
    """Compile C2bPhase2Cert.lean, audit axioms/warnings/tokens, and verify >= 6 live breaking mutations."""
    lean_bin = _resolve_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    for tok in FORBIDDEN_LEAN_TOKENS:
        assert tok not in src, f"Forbidden Lean token found in {LEAN_FILE.name}: {tok!r}"
    assert "import " not in src, "C2bPhase2Cert.lean must be pure-Init with zero imports"

    theorem_names = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.MULTILINE)
    assert len(theorem_names) >= 20, f"Expected >= 20 theorems, found {len(theorem_names)}"

    proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True)
    assert proc.returncode == 0, f"Lean compile failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert proc.stderr.strip() == "", f"Unexpected Lean stderr/warnings:\n{proc.stderr}"
    assert "warning:" not in proc.stdout.lower(), f"Lean emitted warnings:\n{proc.stdout}"

    # Audit #print axioms lines
    used_axioms: set[str] = set()
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            rhs = line.split("[", 1)[1].rsplit("]", 1)[0]
            for ax in rhs.split(","):
                ax_clean = ax.strip()
                if ax_clean:
                    used_axioms.add(ax_clean)
    assert used_axioms.issubset(STRICT_STANDARD_AXIOMS), f"Non-standard axioms detected: {used_axioms}"

    # 7 live breaking mutations covering each mathematical section of C2bPhase2Cert.lean
    mutations: list[tuple[str, str, str]] = [
        (
            "M1_flip_printed_eq331_anomaly_to_zero",
            "(cubicAnomalyScaled Na (-1) 1 0 X_DO = 8 * X_DO)",
            "(cubicAnomalyScaled Na (-1) 1 0 X_DO = 0)",
        ),
        (
            "M2_allow_3gen_10_at_nu_zero",
            "(2 * beta ≠ 3) ∧",
            "(2 * beta = 3) ∧",
        ),
        (
            "M3_flip_cmv1_whitney_tadpole_direction",
            "(3 * 159 < 107 + 805)",
            "(3 * 159 > 107 + 805)",
        ),
        (
            "M4_break_ckm94_exact_volume",
            "- 6 * t2 * t4 ^ 2 - 18 * t3 * t4 ^ 2 + 8 * t4 ^ 3 = 5440)",
            "- 6 * t2 * t4 ^ 2 - 18 * t3 * t4 ^ 2 + 8 * t4 ^ 3 = 5442)",
        ),
        (
            "M5_break_cmv2b_lee_straddle",
            "(38600 < 43961) ∧ (43961 ≤ 100000)",
            "(38600 > 43961) ∧ (43961 ≤ 100000)",
        ),
        (
            "M6_inflate_measured_phase2_verdict_to_global_pass",
            "reducePhase2Verdict true true false false false false false =\n      Phase2Verdict.PARTIAL_CHIRAL_OR_TADPOLE_OPEN",
            "reducePhase2Verdict true true false false false false false =\n      Phase2Verdict.GLOBAL_C1_C2_PASS",
        ),
        (
            "M7_flip_ckm94_so8_bulk_x23g_pass",
            "(3 * 104 > 2 * 103) ∧ (3 * 52 > 103) ∧",
            "(3 * 104 < 2 * 103) ∧ (3 * 52 > 103) ∧",
        ),
    ]

    mutation_results: dict[str, dict[str, Any]] = {}
    with tempfile.TemporaryDirectory(prefix="c2b_phase2_lean_mut_") as tmp:
        tmp_dir = Path(tmp)
        for mname, target, replacement in mutations:
            assert target in src, f"Mutation target not found for {mname}"
            mutated = src.replace(target, replacement, 1)
            mfile = tmp_dir / f"{mname}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run([lean_bin, str(mfile)], capture_output=True, text=True)
            rejected = mproc.returncode != 0
            assert rejected, f"Live Lean mutation {mname} unexpectedly passed!"
            mutation_results[mname] = {
                "rejected": True,
                "returncode": int(mproc.returncode),
            }

    return {
        "status": "COMPLETED",
        "lean_version": lean_version,
        "file": LEAN_FILE.name,
        "pure_init_zero_imports": True,
        "theorem_count": len(theorem_names),
        "theorems": theorem_names,
        "warnings_count": 0,
        "forbidden_tokens_found": 0,
        "axioms_used": sorted(used_axioms),
        "axioms_strictly_standard": True,
        "live_mutations_tested": len(mutations),
        "live_mutations_rejected": sum(1 for v in mutation_results.values() if v["rejected"]),
        "mutations": mutation_results,
    }


if __name__ == "__main__":
    import json

    print(json.dumps(run_lean_verification(), indent=2))
