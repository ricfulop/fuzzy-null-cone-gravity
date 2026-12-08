"""Pure-Init Lean 4.36.0 certificate verifier and live adversarial mutation battery for W37-A."""

from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

from strict_json import dump_strict_json

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "W37ACertificate.lean"

EXPECTED_THEOREMS = (
    "sds4_l0_shockwave_eigenvalue_strictly_negative",
    "sds4_l1_recoil_eigenvalue_lifted_positive",
    "sds4_higher_multipole_eigenvalues_positive",
    "regge_smearing_leaves_l0_mode_invariant",
    "otoc_positive_growth_contradicts_cauchy_schwarz",
    "stokes_nonzero_imag_breaks_cyclicity",
    "cui_kolchmeyer_non_traciality_impossible",
    "polchinski_observer_phase_universal_minus_i",
    "ds4_dust_observer_offshell_coeff_exact",
    "graviton_1loop_self_energy_Sds_identities",
    "w34b_boost_tradeoff_exact_floor",
    "chiral_sm_48_weyl_anomaly_and_str_a0",
    "flrw_entropy_growth_forbids_isometric_fixed_dim_embedding",
    "wave25_link1_floor_and_verdict_soundness",
)

FORBIDDEN_TOKENS = (
    "import ",
    "sorry",
    "admit",
    "axiom ",
    "Classical.choice",
    "native_decide",
)

FORBIDDEN_AXIOMS = (
    "sorryAx",
    "Classical.choice",
    "Lean.ofReduceBool",
    "Lean.trustCompiler",
)

# 10 live adversarial statement mutations (each MUST fail Lean typechecking!)
ADVERSARIAL_MUTATIONS: tuple[tuple[str, str, str], ...] = (
    (
        "M01_flip_l0_sign_positive",
        "q * q > 0 ∧ -(3 * p * p - q * q) < 0 :=",
        "q * q > 0 ∧ -(3 * p * p - q * q) > 0 :=",
    ),
    (
        "M02_flip_l1_recoil_negative",
        "3 * (q * q - p * p) > 0 :=",
        "3 * (q * q - p * p) < 0 :=",
    ),
    (
        "M03_wrong_regge_l0_positive",
        "(-mu_sq_num + c * Int.ofNat (ell * (ell + 1))) < 0 :=",
        "(-mu_sq_num + c * Int.ofNat (ell * (ell + 1))) > 0 :=",
    ),
    (
        "M04_claim_otoc_growth_obeys_cs",
        "¬ (S + eps <= S) ∧ ¬ (((S + eps) + (S + eps)) <= 2 * S) :=",
        "(S + eps <= S) ∧ ¬ (((S + eps) + (S + eps)) <= 2 * S) :=",
    ),
    (
        "M05_claim_stokes_jump_zero",
        "b - (-b) ≠ 0 :=",
        "b - (-b) = 0 :=",
    ),
    (
        "M06_claim_cui_kolchmeyer_trace_exists",
        "¬ ∃ L : Int → Int, ∀ e1 e2 e3 e4 : Int, L e4 - L e1 = 2 * (e2 - e3) :=",
        "∃ L : Int → Int, ∀ e1 e2 e3 e4 : Int, L e4 - L e1 = 2 * (e2 - e3) :=",
    ),
    (
        "M07_wrong_polchinski_observer_phase_plus1",
        "((D + 2) - (D - 1)) % 4 = 3 ∧",
        "((D + 2) - (D - 1)) % 4 = 0 ∧",
    ),
    (
        "M08_wrong_ds4_app_f_coeff",
        "(6 : Int) - 15 = -9 ∧",
        "(6 : Int) - 15 = 9 ∧",
    ),
    (
        "M09_strengthen_w34b_floor_too_high",
        "252 * d + 137 * e2 >= 1800 * S ∧",
        "252 * d + 137 * e2 >= 1801 * S ∧",
    ),
    (
        "M10_wrong_sm48_str_a0_zero",
        "(ns + 2 * nv - 2 * nw) = -68 :=",
        "(ns + 2 * nv - 2 * nw) = 0 :=",
    ),
)


def _find_lean_bin() -> str:
    lean_bin = shutil.which("lean")
    if lean_bin:
        return lean_bin
    candidate = Path.home() / ".elan" / "bin" / "lean"
    if candidate.exists():
        return str(candidate)
    raise RuntimeError("Lean 4 binary not found on PATH or in ~/.elan/bin/lean")


def _run_lean(lean_bin: str, file_path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }
    )
    return subprocess.run(
        [lean_bin, "-DwarningAsError=true", file_path.name],
        cwd=str(file_path.parent),
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def verify_lean_certificate(out_path: Path | None = None) -> dict[str, Any]:
    """Compile Pure-Init Lean 4.36.0 certificate, audit axioms, and run 10 live mutations."""
    lean_bin = _find_lean_bin()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version_line = ver_proc.stdout.strip()
    version_is_4360 = "4.36.0" in lean_version_line

    src = LEAN_FILE.read_text(encoding="utf-8")

    # Static pure-Init hygiene check (strip block comments / docstrings? No, inspect code lines cleanly)
    # Remove /- ... -/ comments before checking forbidden tokens so docstring descriptions don't false-trigger
    code_only = re.sub(r"/-[\s\S]*?-/", "", src)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    forbidden_hits = [tok for tok in FORBIDDEN_TOKENS if tok in code_only]

    # Count public theorems
    found_theorems = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", code_only, flags=re.MULTILINE)
    all_expected_present = tuple(found_theorems) == EXPECTED_THEOREMS

    # Compile main Lean file with -DwarningAsError=true
    main_proc = _run_lean(lean_bin, LEAN_FILE)
    main_passed = main_proc.returncode == 0 and main_proc.stdout.strip() == "" and main_proc.stderr.strip() == ""

    # Audit axioms via temporary file appending #print axioms W37A.<thm>
    axiom_audit: dict[str, list[str]] = {}
    forbidden_axioms_found: list[str] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        ax_file = Path(tmpdir) / "W37AAxiomAudit.lean"
        ax_lines = [src, ""] + [f"#print axioms W37A.{thm}" for thm in EXPECTED_THEOREMS]
        ax_file.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_proc = subprocess.run(
            [lean_bin, str(ax_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        ax_ok = ax_proc.returncode == 0
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'W37A\.([A-Za-z0-9_]+)' does not depend on any axioms", line)
            m_deps = re.match(r"^'W37A\.([A-Za-z0-9_]+)' depends on axioms:\s*\[([^\]]*)\]", line)
            if m_none:
                axiom_audit[m_none.group(1)] = []
            elif m_deps:
                deps = [d.strip() for d in m_deps.group(2).split(",") if d.strip()]
                axiom_audit[m_deps.group(1)] = deps
                for d in deps:
                    if d in FORBIDDEN_AXIOMS:
                        forbidden_axioms_found.append(f"{m_deps.group(1)}:{d}")

        # Run 10 live adversarial mutations
        mutation_results: list[dict[str, Any]] = []
        for mut_id, old_snip, new_snip in ADVERSARIAL_MUTATIONS:
            if old_snip not in src:
                raise RuntimeError(f"Mutation {mut_id} target snippet not found in Lean source")
            mut_src = src.replace(old_snip, new_snip, 1)
            mut_file = Path(tmpdir) / f"{mut_id}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            m_proc = _run_lean(lean_bin, mut_file)
            rejected = m_proc.returncode != 0
            mutation_results.append(
                {
                    "id": mut_id,
                    "rejected": rejected,
                    "exit_code": m_proc.returncode,
                }
            )

    mutations_rejected = sum(1 for m in mutation_results if m["rejected"])
    all_passed = bool(
        version_is_4360
        and len(forbidden_hits) == 0
        and all_expected_present
        and len(found_theorems) >= 10
        and main_passed
        and ax_ok
        and len(axiom_audit) == len(EXPECTED_THEOREMS)
        and len(forbidden_axioms_found) == 0
        and mutations_rejected == len(ADVERSARIAL_MUTATIONS)
        and mutations_rejected >= 8
    )

    result = {
        "lean_version": lean_version_line,
        "lean_version_4_36_0": version_is_4360,
        "pure_init_zero_external_imports": len(forbidden_hits) == 0,
        "forbidden_token_hits": forbidden_hits,
        "public_theorem_count": len(found_theorems),
        "public_theorems": found_theorems,
        "main_compile_zero_warnings_passed": main_passed,
        "main_stdout": main_proc.stdout.strip(),
        "main_stderr": main_proc.stderr.strip(),
        "axiom_audit": axiom_audit,
        "forbidden_axioms_found": forbidden_axioms_found,
        "mutations_total": len(ADVERSARIAL_MUTATIONS),
        "mutations_rejected": mutations_rejected,
        "mutation_results": mutation_results,
        "lean_certificate_verified": all_passed,
    }
    if out_path is not None:
        dump_strict_json(out_path, result)
    return result


if __name__ == "__main__":
    res = verify_lean_certificate(HERE / "results" / "lean_status.json")
    print(
        "Lean verified:",
        res["lean_certificate_verified"],
        "theorems:",
        res["public_theorem_count"],
        "mutations rejected:",
        f"{res['mutations_rejected']}/{res['mutations_total']}",
    )
