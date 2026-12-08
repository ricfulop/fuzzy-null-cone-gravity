"""V1B Pure-Init Lean 4.36.0 Verification & Live Adversarial Mutation Harness.

Compiles `lean/Wave32N1StrongFtheory.lean` using local Lean 4.36.0 (`$HOME/.elan/bin/lean`),
verifies:
  1. Exit code 0, zero warnings, zero `import` statements (pure Init).
  2. `#print axioms` on all 16 theorems contains ZERO forbidden axioms
     (`sorryAx`, `Classical.choice`, `Lean.ofReduceBool`, `Lean.trustCompiler`).
  3. 10 live adversarial kernel mutations (modifying constants, flipping inequalities,
     weakening hypotheses, or tampering verdict classification) ALL fail with
     nonzero exit code under Lean 4.36.0.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Any

ROOT = Path(__file__).resolve().parent
LEAN_FILE = ROOT / "lean" / "Wave32N1StrongFtheory.lean"
RESULTS_DIR = ROOT / "results"

FORBIDDEN_AXIOMS = (
    "sorryAx",
    "Classical.choice",
    "Lean.ofReduceBool",
    "Lean.trustCompiler",
)

ADVERSARIAL_MUTATIONS: list[dict[str, str]] = [
    {
        "id": "M01_wang20_wrong_tadpole",
        "description": "Mutate WANG20 Q_O^quot from 75852 to 75853",
        "target": "1820448 = 24 * 75852",
        "replacement": "1820448 = 24 * 75853",
    },
    {
        "id": "M02_wang20_wrong_stw_rank",
        "description": "Mutate WANG20 NHC rank sum from 121328 to 121327",
        "target": "2561 * 8 + 7576 * 4 + 20168 * 2 + 30200 * 1 = 121328",
        "replacement": "2561 * 8 + 7576 * 4 + 20168 * 2 + 30200 * 1 = 121327",
    },
    {
        "id": "M03_lt22_weaken_h31_bound_to_330",
        "description": "Claim LT22 h^{3,1} >= 330 instead of exact tight bound 329",
        "target": "329 ≤ h31 ∧ 3 * 87 < h31 ∧ 3 * 68 < h31",
        "replacement": "330 ≤ h31 ∧ 3 * 87 < h31 ∧ 3 * 68 < h31",
    },
    {
        "id": "M04_li26_claim_tc_clears",
        "description": "Flip Li26 TC obstruction from 3 * 49 < h31 to h31 < 3 * 49",
        "target": "175 ≤ h31 ∧ 3 * 49 < h31 ∧ 3 * 13 < h31",
        "replacement": "175 ≤ h31 ∧ h31 < 3 * 49 ∧ 3 * 13 < h31",
    },
    {
        "id": "M05_global_vise_relax_cap_to_96",
        "description": "Relax LT22 global embedding cap from h11B3 <= 63 to h11B3 <= 96 (where solution exists)",
        "target": "(hCap : h11B3 ≤ 63)\n    (hCMP : 100 ≤ h31)\n    (hMaster : h31 + 3 * h21 + 12 * (qTh + 19)",
        "replacement": "(hCap : h11B3 ≤ 96)\n    (hCMP : 100 ≤ h31)\n    (hMaster : h31 + 3 * h21 + 12 * (qTh + 19)",
    },
    {
        "id": "M06_lt22_c27_nonzero",
        "description": "Claim LT22 C_27 equals 1 instead of 0",
        "target": "-(3 * (k - 3 * k) + 2 * (3 * k)) = 0",
        "replacement": "-(3 * (k - 3 * k) + 2 * (3 * k)) = 1",
    },
    {
        "id": "M07_e6_mod3_divisible_rhs",
        "description": "Change E6 bulk Higgs charge obstruction rhs from -4 to -3 (which IS divisible by 3)",
        "target": "theorem e6_bulk_higgs_mod3_charge_obstruction (b4 : Int) (h : 3 * b4 = -4)",
        "replacement": "theorem e6_bulk_higgs_mod3_charge_obstruction (b4 : Int) (h : 3 * b4 = -3)",
    },
    {
        "id": "M08_species_scale_wrong_direction",
        "description": "Flip WANG20 unconditional species scale inequality to claim Lambda_sp > M_GUT",
        "target": "243536 * 243536 < 424476 * (2000 * 2000)",
        "replacement": "424476 * (2000 * 2000) < 243536 * 243536",
    },
    {
        "id": "M09_junghans_wrong_alpha_window",
        "description": "Claim optimal alpha 20/19 > 9/8 instead of < 9/8",
        "target": "19 < 20 ∧ 20 * 8 < 9 * 19",
        "replacement": "19 < 20 ∧ 9 * 19 < 20 * 8",
    },
    {
        "id": "M10_verdict_false_survivor",
        "description": "Attempt to prove W32-N1 7/7 obstructed run yields Verdict.survivor",
        "target": "classifyVerdict 7 7 0 0 false = Verdict.scopedObstruction",
        "replacement": "classifyVerdict 7 7 0 0 false = Verdict.survivor",
    },
]


def find_lean_binary() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    elan_bin = Path.home() / ".elan" / "bin" / "lean"
    if elan_bin.is_file():
        return str(elan_bin)
    found = shutil.which("lean")
    if found:
        return found
    raise FileNotFoundError("Lean 4 binary not found in ~/.elan/bin/lean or PATH")


def run_lean_file(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        check=False,
    )


def verify_lean_suite() -> dict[str, Any]:
    lean_bin = find_lean_binary()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    source = LEAN_FILE.read_text(encoding="utf-8")
    source_sha256 = hashlib.sha256(source.encode("utf-8")).hexdigest()

    # Check pure-Init: zero top-level import lines
    import_lines = [
        line.strip()
        for line in source.splitlines()
        if line.strip().startswith("import ")
    ]
    assert not import_lines, f"Non-Init imports found: {import_lines}"

    proc = run_lean_file(lean_bin, LEAN_FILE)
    combined_out = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean verification failed:\n{combined_out}"
    assert "warning:" not in combined_out.lower(), f"Lean warnings present:\n{combined_out}"

    # Parse #print axioms output
    axiom_lines = [line.strip() for line in proc.stdout.splitlines() if "depends on axioms:" in line or "does not depend on any axioms" in line]
    theorem_count = len(axiom_lines)
    assert theorem_count == 16, f"Expected 16 #print axioms lines, got {theorem_count}"

    forbidden_found: list[str] = []
    for line in axiom_lines:
        for ax in FORBIDDEN_AXIOMS:
            if ax in line:
                forbidden_found.append(f"{ax} in: {line}")
    assert not forbidden_found, f"Forbidden axioms found: {forbidden_found}"

    # Run all 10 live adversarial mutations in isolated temp files
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w32_n1_lean_mut_") as tmpdir:
        for mut in ADVERSARIAL_MUTATIONS:
            assert mut["target"] in source, f"Mutation target not found for {mut['id']}"
            mutated_src = source.replace(mut["target"], mut["replacement"], 1)
            assert mutated_src != source
            mut_path = Path(tmpdir) / f"{mut['id']}.lean"
            mut_path.write_text(mutated_src, encoding="utf-8")
            mproc = run_lean_file(lean_bin, mut_path)
            rejected = mproc.returncode != 0
            mutation_results.append(
                {
                    "id": mut["id"],
                    "description": mut["description"],
                    "exit_code": int(mproc.returncode),
                    "rejected_by_kernel": bool(rejected),
                    "stderr_excerpt": (mproc.stderr or mproc.stdout).strip()[:240],
                }
            )
            if not rejected:
                raise AssertionError(f"Adversarial mutation {mut['id']} was NOT rejected by Lean kernel!")

    return {
        "check_id": "V1B_pure_init_lean4_verification",
        "lean_binary": lean_bin,
        "lean_version": lean_version,
        "lean_file": str(LEAN_FILE.relative_to(ROOT)),
        "lean_file_sha256": source_sha256,
        "pure_init_zero_imports": True,
        "exit_code": int(proc.returncode),
        "zero_warnings": True,
        "theorem_count_audited": theorem_count,
        "axiom_audit_lines": axiom_lines,
        "forbidden_axioms_checked": list(FORBIDDEN_AXIOMS),
        "forbidden_axioms_found": forbidden_found,
        "adversarial_mutations_total": len(mutation_results),
        "adversarial_mutations_rejected": sum(1 for r in mutation_results if r["rejected_by_kernel"]),
        "all_mutations_rejected": all(r["rejected_by_kernel"] for r in mutation_results),
        "mutations": mutation_results,
        "honest_bounded_scope": (
            "Pure-Init Lean 4.36.0 kernel verification covers exact integer/rational CY4 Euler and "
            "Shioda-Tate-Wazir identities, CY4 Master Tadpole Inequality, LT22/Li26 Euler-Hodge TC "
            "obstructions and global stretched-cone embedding contradiction, LT22 C_27=0 and E6 mod-3 "
            "bulk-Higgs charge no-go, Li26 bulk exotic sum, WANG20 unconditional species-scale ceiling "
            "below M_GUT and M_X^min, Junghans T-brane exact rational identities and tadpole ceiling, "
            "pure D-term SUSY AdS vanishing, and 3-way verdict gate soundness. Does not formalize "
            "continuous 10D supergravity PDEs, toric triangulations, or non-perturbative Kahler potentials."
        ),
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    payload = verify_lean_suite()
    out_path = RESULTS_DIR / "v1b_lean_status.json"
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
