"""Pure-Init Lean 4.36.0 runner and mutation verifier for Wave 25 X-C1-P5b."""
from __future__ import annotations

from pathlib import Path
import tempfile
from typing import Any

import lean_check

LANE_DIR = Path(__file__).resolve().parent
LEAN_P5B_FILE = LANE_DIR / "XC1P5Part34Audit.lean"

EXPECTED_P5B_THEOREMS = [
    "vertical_no_go_det_and_nonintegral_split",
    "cartan_inverse_and_i6_ring_weights",
    "fulton_excess_and_ac1_chiralities",
    "system_3x3_unique_solution_and_gram_posdef",
    "prime_1123_obstruction_for_hypercharge",
]

P5B_MUTATIONS = [
    (
        "mut1_vertical_det",
        "detHiggsScaled = (-78 : Int)",
        "detHiggsScaled = (-77 : Int)",
    ),
    (
        "mut2_fulton_excess_deg",
        "def fultonExcessDeg : Int := 0 - 2 - 2 + 2",
        "def fultonExcessDeg : Int := 0 - 1 - 2 + 2",
    ),
    (
        "mut3_prime_1123_shift",
        "detK5 = 18 * (1123 : Int)",
        "detK5 = 18 * (1121 : Int)",
    ),
    (
        "mut4_nd3_611847_shift",
        "(549 * (1123 : Int) - 1170 * 4 = 611847)",
        "(549 * (1123 : Int) - 1170 * 4 = 611848)",
    ),
]


def run_lean_p5b(lean_path: Path = LEAN_P5B_FILE) -> dict[str, Any]:
    """Compile XC1P5Part34Audit.lean, check axioms/warnings, and kill 4 live mutations."""
    if not lean_check.LEAN_BIN.is_file():
        return {"grade": "FAIL", "error": f"Lean missing at {lean_check.LEAN_BIN}"}
    source = lean_path.read_text(encoding="utf-8")
    source_checks = lean_check._check_source_clean(source)

    proc = lean_check._run_lean(lean_path)
    combined = proc.stdout + "\n" + proc.stderr
    zero_warnings = "warning:" not in combined.lower()
    compile_ok = proc.returncode == 0 and zero_warnings

    axioms_map = lean_check._parse_axioms(proc.stdout)
    theorems_present = all(thm in axioms_map for thm in EXPECTED_P5B_THEOREMS)
    axioms_ok = theorems_present and all(
        set(ax).issubset(lean_check.ALLOWED_AXIOMS) for ax in axioms_map.values()
    )

    mutation_results: dict[str, Any] = {}
    all_mutations_killed = True
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_root = Path(tmpdir)
        for name, old_str, new_str in P5B_MUTATIONS:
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
        and len(EXPECTED_P5B_THEOREMS) == 5
    )
    return {
        "grade": "VERIFIED_PASS" if all_ok else "FAIL",
        "lean_binary": str(lean_check.LEAN_BIN),
        "theorem_count": len(EXPECTED_P5B_THEOREMS),
        "theorems": EXPECTED_P5B_THEOREMS,
        "source_checks": source_checks,
        "returncode": proc.returncode,
        "zero_warnings": zero_warnings,
        "axioms_map": axioms_map,
        "axioms_allowed_only": axioms_ok,
        "mutations_killed_count": sum(1 for v in mutation_results.values() if v["killed"]),
        "mutations_total": len(P5B_MUTATIONS),
        "mutations": mutation_results,
    }
