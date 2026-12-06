"""Verify pure-Init Lean 4.36.0 certificate with >= 6 live failing mutations.

Zero hardcoded home paths; discovers lean from LEAN_BIN, PATH, or ~/.elan.
Enforces:
  - 0 external imports (pure Init)
  - 0 warnings, 0 sorry, 0 Classical.choice, 0 native_decide
  - every theorem depends on 0 axioms
  - 8 distinct live mutations all fail Lean type-checking / kernel verification.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "IkktChiralSmObstruction.lean"

MUTATIONS: List[Tuple[str, str, str, str]] = [
    (
        "finite_n_chiral_index_zero",
        "claim nonzero chiral index = 3",
        r"(theorem finite_n_chiral_index_zero .*? = )0( := by)",
        r"\g<1>3\2",
    ),
    (
        "pure_ikkt_s2_comm_sq_positive",
        "claim commutator-squared trace vanishes for k=2",
        r"s2CommSq 2 = 3",
        r"s2CommSq 2 = 0",
    ),
    (
        "abn_intersecting_s2_tachyon_k2_to_k5",
        "claim ABN intersecting sphere k=5 is tachyon-free",
        r"abnTachyonHolds 5 2 = true",
        r"abnTachyonHolds 5 2 = false",
    ),
    (
        "csz_physical_hessian_tachyonic",
        "reverse CSZ tachyon inequality",
        r"\(-832533 : Int\) < -800000",
        r"(-832533 : Int) > -800000",
    ),
    (
        "sm_hypercharge_and_b_minus_l_anomalies_cancel",
        "falsify SU(2)^2 B anomaly non-vanishing",
        r"\(3 \* \(1 : Int\) ≠ 0\)",
        r"(3 * (1 : Int) = 0)",
    ),
    (
        "ant_ky_obstruction_for_all_k_ge_2",
        "relax k >= 2 bound to k >= 1 (where k_Y = 5/3)",
        r"theorem ant_ky_obstruction_for_all_k_ge_2 : ∀ \(k : Nat\), 2 ≤ k →",
        r"theorem ant_ky_obstruction_for_all_k_ge_2 : ∀ (k : Nat), 1 ≤ k →",
    ),
    (
        "szs_n2_thooft_exceeds_4pi",
        "reverse 't Hooft non-perturbative bound at N=2",
        r"\(652 \* 652 \* 36 : Nat\) > 12566400",
        r"(652 * 652 * 36 : Nat) < 12566400",
    ),
    (
        "w27_2b_verdict_is_obstructed",
        "claim track verdict is VIABLE instead of OBSTRUCTED",
        r"aggregateVerdict w27_2b_measured_candidates = \.IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS",
        r"aggregateVerdict w27_2b_measured_candidates = .IKKT_CHIRAL_SM_VIABLE",
    ),
]


def locate_lean() -> Path:
    """Locate Lean 4.36.0 executable without hardcoded user paths."""
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return Path(env_bin)
    home_toolchain = (
        Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    )
    if home_toolchain.is_file():
        return home_toolchain
    home_bin = Path.home() / ".elan" / "bin" / "lean"
    if home_bin.is_file():
        return home_bin
    found = shutil.which("lean")
    if found:
        return Path(found)
    raise FileNotFoundError("Lean 4 executable not found in LEAN_BIN, ~/.elan, or PATH")


def verify() -> Dict[str, Any]:
    """Compile Lean certificate, verify zero imports/axioms/warnings, run 8 live mutations."""
    lean = locate_lean()
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    source = LEAN_FILE.read_text(encoding="utf-8")

    # Static pure-Init checks
    assert not re.search(r"^\s*import\s+", source, re.MULTILINE), "External imports forbidden"
    assert "sorry" not in source, "sorry forbidden"
    assert "native_decide" not in source, "native_decide forbidden"
    assert "Classical.choice" not in source, "Classical.choice forbidden"
    assert "axiom " not in source, "Custom axioms forbidden"

    base = subprocess.run(
        [str(lean), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        timeout=120,
        env=env,
    )
    assert base.returncode == 0, base.stdout + base.stderr
    assert not base.stderr.strip(), f"Unexpected stderr: {base.stderr}"
    assert "warning:" not in base.stdout, f"Unexpected warning: {base.stdout}"

    theorems = len(re.findall(r"^theorem\s+", source, re.MULTILINE))
    axiom_free_lines = base.stdout.count("does not depend on any axioms")
    assert theorems >= 10, f"Expected >= 10 theorems, found {theorems}"
    assert axiom_free_lines == theorems, (
        f"Expected {theorems} axiom-free #print axioms lines, got {axiom_free_lines}:\n{base.stdout}"
    )

    mutants: List[Dict[str, Any]] = []
    for name, desc, pattern, repl in MUTATIONS:
        mutated, count = re.subn(pattern, repl, source, flags=re.DOTALL)
        assert count == 1, f"Mutation {name} matched {count} times (expected 1)"
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            mpath = Path(tmp) / "Mutant.lean"
            mpath.write_text(mutated, encoding="utf-8")
            res = subprocess.run(
                [str(lean), str(mpath)],
                capture_output=True,
                text=True,
                timeout=120,
                env=env,
            )
            assert res.returncode != 0, f"Mutation {name} unexpectedly compiled!"
            mutants.append(
                {
                    "theorem": name,
                    "mutation": desc,
                    "returncode": int(res.returncode),
                    "failed_as_expected": True,
                }
            )

    version = subprocess.check_output([str(lean), "--version"], text=True, env=env).strip()
    assert "4.36.0" in version, f"Expected Lean 4.36.0, got {version}"

    return {
        "lean_file": LEAN_FILE.name,
        "version": version,
        "external_imports": 0,
        "theorems": theorems,
        "axiom_free_theorems": axiom_free_lines,
        "warnings": 0,
        "sorry": 0,
        "classical_choice": 0,
        "native_decide": 0,
        "live_mutations_count": len(mutants),
        "all_mutations_failed": all(m["failed_as_expected"] for m in mutants),
        "mutations": mutants,
    }


if __name__ == "__main__":
    result = verify()
    out_path = HERE / "lean_verification.json"
    out_path.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(result, indent=2, allow_nan=False))
