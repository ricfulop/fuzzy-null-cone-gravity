"""Pure-Init Lean 4.36.0 runner and mutation verifier for Wave 25 X-C1-P5a."""
from __future__ import annotations

from pathlib import Path
import tempfile
from typing import Any

import lean_check

LANE_DIR = Path(__file__).resolve().parent
LEAN_P5A_FILE = LANE_DIR / "XC1P5Part12Audit.lean"

EXPECTED_P5A_THEOREMS = [
    "base_c2_and_hrr_24",
    "fan_16_cones_unimodular",
    "fan_24_walls_oriented_and_euler_2",
    "tau41_monomial_homogeneity_and_pi_c2",
    "cartan_block_exact_scaling",
    "chi_3294_forces_half_integer_flux",
]

P5A_MUTATIONS = [
    (
        "mut1_c2G_base_chern",
        "let c2G : Int := 4 * 3 - 2 * 2",
        "let c2G : Int := 4 * 3 - 2 * 2 - 1",
    ),
    (
        "mut2_fan_cone_unimodular",
        "(0, 1, 2), (0, 1, 9)",
        "(0, 1, 3), (0, 1, 9)",
    ),
    (
        "mut3_pi_c2_coefficient",
        "12 * 4 = (48 : Int)",
        "12 * 4 = (47 : Int)",
    ),
    (
        "mut4_chi_3294_shift",
        "(3294 * 4 : Int) = 24 * 549",
        "(3292 * 4 : Int) = 24 * 549",
    ),
]


def run_lean_p5a(lean_path: Path = LEAN_P5A_FILE) -> dict[str, Any]:
    """Compile XC1P5Part12Audit.lean, check axioms/warnings, and kill 4 live mutations."""
    if not lean_check.LEAN_BIN.is_file():
        return {"grade": "FAIL", "error": f"Lean missing at {lean_check.LEAN_BIN}"}
    source = lean_path.read_text(encoding="utf-8")
    source_checks = lean_check._check_source_clean(source)

    proc = lean_check._run_lean(lean_path)
    combined = proc.stdout + "\n" + proc.stderr
    zero_warnings = "warning:" not in combined.lower()
    compile_ok = proc.returncode == 0 and zero_warnings

    axioms_map = lean_check._parse_axioms(proc.stdout)
    theorems_present = all(thm in axioms_map for thm in EXPECTED_P5A_THEOREMS)
    axioms_ok = theorems_present and all(
        set(ax).issubset(lean_check.ALLOWED_AXIOMS) for ax in axioms_map.values()
    )

    mutation_results: dict[str, Any] = {}
    all_mutations_killed = True
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_root = Path(tmpdir)
        for name, old_str, new_str in P5A_MUTATIONS:
            cnt = source.count(old_str)
            if cnt != 1:
                mutation_results[name] = {"replaced_count": cnt, "killed": False}
                all_mutations_killed = False
                continue
            mut_file = tmp_root / f"{name}.lean"
            mut_file.write_text(source.replace(old_str, new_str, 1), encoding="utf-8")
            mut_proc = lean_check._run_lean(mut_file)
            killed = mut_proc.returncode != 0
            if not killed:
                all_mutations_killed = False
            mutation_results[name] = {
                "replaced_count": cnt,
                "returncode": mut_proc.returncode,
                "killed": killed,
            }

    all_ok = (
        all(source_checks.values())
        and compile_ok
        and axioms_ok
        and all_mutations_killed
        and len(EXPECTED_P5A_THEOREMS) == 6
    )
    return {
        "grade": "VERIFIED_PASS" if all_ok else "FAIL",
        "lean_binary": str(lean_check.LEAN_BIN),
        "theorem_count": len(EXPECTED_P5A_THEOREMS),
        "theorems": EXPECTED_P5A_THEOREMS,
        "source_checks": source_checks,
        "returncode": proc.returncode,
        "zero_warnings": zero_warnings,
        "axioms_map": axioms_map,
        "axioms_allowed_only": axioms_ok,
        "mutations_killed_count": sum(1 for v in mutation_results.values() if v["killed"]),
        "mutations_total": len(P5A_MUTATIONS),
        "mutations": mutation_results,
    }
