"""Task 5B: Pure-Init Lean 4.36.0 Kernel Verifier & Live Mutation Suite (W26-3A).

Verifies `lean/Wave26Track3A.lean` with:
- 0 imports beyond `Init`
- 0 warnings, 0 `sorry`, 0 `axiom`, 0 `native_decide`, 0 `Classical.choice`
- 10 live failing kernel mutations (frozen gate minimum: >= 6)
- Dynamic resolution of the `lean` executable (zero hardcoded user paths)

Also integrates Task 5A (`results/t5_independent_crosscheck.json`) to emit the
combined `T5_independent_crosscheck_and_lean` grade into `results/t5_lean_status.json`.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from typing import Any

from verdict import load_gate, strict_json_loads

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave26Track3A.lean"
RESULTS_DIR = HERE / "results"

THEOREM_NAMES: tuple[str, ...] = (
    "ks_h11_2_to_6_ceiling_below_dp1_to_dp5_stretch",
    "dp0_curve_stretch_bracket_and_benchmarks",
    "ckmqv21_dp5_curve_stretch_fail",
    "cglp24_dp7_curve_stretch_fail",
    "same_cy3_tadpole_vs_chi_hat_anticorrelation",
    "negative_chi_noscale_inversion",
    "universal_bulk_axion_zero_mode",
    "cmv11_magnetized_d7_h11_ge_4",
    "ckmqv12_appa_dp8_u1_and_freed_witten_obstruction",
    "even_chirality_cannot_equal_three",
    "dark_radiation_z1_and_z2_exceed_wave25_bound",
    "corpus_18_disjoint_ads_and_sm_survivors",
)

FORBIDDEN_AXIOMS: tuple[str, ...] = (
    "Classical.choice",
    "sorryAx",
    "Lean.ofReduceBool",
    "Lean.trustCompiler",
)

# 10 live failing kernel mutations: each tuple is (id, target_substring, replacement, rationale)
MUTATIONS: tuple[tuple[str, str, str, str], ...] = (
    (
        "M01_ks_ceiling_551_breaks_dp5",
        "def ksMaxAbsChiLowH11 : Nat := 540",
        "def ksMaxAbsChiLowH11 : Nat := 551",
        "Raising KS ceiling above dP_5 floor (550.28) must break Theorem 1.",
    ),
    (
        "M02_dp0_bracket_false_45_above",
        "strictlyAboveDp0StretchFloor 46 1",
        "strictlyAboveDp0StretchFloor 45 1",
        "45 is strictly below dP_0 floor (~45.86), so claiming 45 > floor must fail.",
    ),
    (
        "M03_ckmqv21_false_20x_factor",
        "strictlyBelowDpStretchFloor (19 * 56) 4 2",
        "strictlyBelowDpStretchFloor (20 * 56) 4 2",
        "20 * 56 = 1120 exceeds the 2 x dP_5 floor (~1100.56), so Theorem 3 must fail.",
    ),
    (
        "M04_cglp24_false_276_floor",
        "strictlyBelowDpStretchFloor 275 2 1",
        "strictlyBelowDpStretchFloor 276 2 1",
        "276 exceeds the dP_7 floor (~275.14), so Theorem 4 must fail.",
    ),
    (
        "M05_tadpole_168_breaks_ghsv_bound",
        "L ∈ [138, 20, 124, 16, 24, 60, 20, 16]",
        "L ∈ [168, 20, 124, 16, 24, 60, 20, 16]",
        "Injecting L_cov = 168 violates the GHSV bound L < 168 in Theorem 5.",
    ),
    (
        "M06_noscale_sign_flip",
        "(3 * (4 * V - xi) < 3 * (4 * V - xi) + 3 * xi ↔ 0 < xi)",
        "(3 * (4 * V - xi) < 3 * (4 * V - xi) + 3 * xi ↔ xi < 0)",
        "Flipping the sign of xi in no-scale breaking must fail Theorem 6.",
    ),
    (
        "M07_cmv11_false_h11_ge_5",
        "4 ≤ h11 ∧ h11 ≠ 2 ∧ h11 ≠ 3",
        "5 ≤ h11 ∧ h11 ≠ 2 ∧ h11 ≠ 3",
        "r=1, nSmall=1 permits h11=4, so tightening to 5 <= h11 must fail Theorem 8.",
    ),
    (
        "M08_even_chirality_false_neq_4",
        "theorem even_chirality_cannot_equal_three (k : Int) : 2 * k ≠ 3",
        "theorem even_chirality_cannot_equal_three (k : Int) : 2 * k ≠ 4",
        "k = 2 gives 2*k = 4, so claiming 2*k != 4 must fail Theorem 10.",
    ),
    (
        "M09_dneff_false_z3_exceeds_0p17",
        "((43 ^ 4) * (100 ^ 3) < (17 ^ 3) * ((14 * 9) ^ 3) * 427)",
        "((17 ^ 3) * ((14 * 9) ^ 3) * 427 < (43 ^ 4) * (100 ^ 3))",
        "At Z=3 (SM), Delta N_eff ~ 0.159 < 0.17, so reversing Theorem 11(d) must fail.",
    ),
    (
        "M10_corpus_18_fake_joint_survivor",
        "def smPass (i : Fin 18) : Bool :=\n  i.val == 14",
        "def smPass (i : Fin 18) : Bool :=\n  i.val == 8",
        "Shifting smPass to index 8 (CKMQV12_AppA, in adsPass) must break Theorem 12 disjointness.",
    ),
)


def resolve_lean_binary() -> Path:
    """Resolve Lean executable dynamically without hardcoding user home paths."""
    found = shutil.which("lean")
    if found:
        return Path(found)
    elan_candidate = Path.home() / ".elan" / "bin" / "lean"
    if elan_candidate.exists() and os.access(elan_candidate, os.X_OK):
        return elan_candidate
    raise FileNotFoundError("Could not locate `lean` in PATH or ~/.elan/bin/lean")


def _single_thread_env() -> dict[str, str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def run_lean_verify() -> dict[str, Any]:
    gate = load_gate()
    min_mutations = int(gate["frozen_physics_thresholds"]["min_lean_mutations_rejected"])
    lean_bin = resolve_lean_binary()
    env = _single_thread_env()

    ver_proc = subprocess.run(
        [str(lean_bin), "--version"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    lean_version = ver_proc.stdout.strip()

    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha256 = hashlib.sha256(src.encode("utf-8")).hexdigest()

    # Static pure-Init hygiene audit (ignoring comments)
    code_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_no_comments = re.sub(r"--[^\n]*", "", code_no_comments)
    import_lines = [ln.strip() for ln in code_no_comments.splitlines() if ln.strip().startswith("import ")]
    has_sorry_token = bool(re.search(r"\bsorry\b", code_no_comments))
    has_axiom_decl = bool(re.search(r"^\s*axiom\b", code_no_comments, flags=re.M))
    has_native_decide = bool(re.search(r"\bnative_decide\b", code_no_comments))

    # Compile main certificate
    comp_proc = subprocess.run(
        [str(lean_bin), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        env=env,
    )
    combined_out = (comp_proc.stdout + comp_proc.stderr).strip()
    warning_count = len(re.findall(r"\bwarning:", combined_out, flags=re.I))
    compile_clean = (comp_proc.returncode == 0) and (combined_out == "") and (warning_count == 0)

    # Axiom audit on all 12 theorems via lean --stdin
    axiom_script = src + "\n" + "\n".join(
        f"#print axioms Wave26Track3A.{thm}" for thm in THEOREM_NAMES
    ) + "\n"
    ax_proc = subprocess.run(
        [str(lean_bin), "--stdin"],
        input=axiom_script,
        capture_output=True,
        text=True,
        env=env,
    )
    axioms_by_theorem: dict[str, list[str]] = {}
    forbidden_axioms_found: list[str] = []
    for line in (ax_proc.stdout + "\n" + ax_proc.stderr).splitlines():
        m_none = re.match(r"'Wave26Track3A\.([^']+)' does not depend on any axioms", line.strip())
        if m_none:
            axioms_by_theorem[m_none.group(1)] = []
            continue
        m_dep = re.match(r"'Wave26Track3A\.([^']+)' depends on axioms: \[([^\]]*)\]", line.strip())
        if m_dep:
            ax_list = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            axioms_by_theorem[m_dep.group(1)] = ax_list
            for a in ax_list:
                if a in FORBIDDEN_AXIOMS:
                    forbidden_axioms_found.append(f"{m_dep.group(1)}:{a}")

    all_theorems_audited = (
        ax_proc.returncode == 0
        and len(axioms_by_theorem) == len(THEOREM_NAMES)
        and all(t in axioms_by_theorem for t in THEOREM_NAMES)
    )
    zero_forbidden_axioms = len(forbidden_axioms_found) == 0

    # Live kernel mutation suite
    mutation_results: list[dict[str, Any]] = []
    for mut_id, target, repl, rationale in MUTATIONS:
        if target not in src:
            raise ValueError(f"Mutation {mut_id} target not found in {LEAN_FILE.name}: {target!r}")
        mut_src = src.replace(target, repl, 1)
        m_proc = subprocess.run(
            [str(lean_bin), "--stdin"],
            input=mut_src,
            capture_output=True,
            text=True,
            env=env,
        )
        rejected = m_proc.returncode != 0
        err_first = (m_proc.stdout + "\n" + m_proc.stderr).strip().splitlines()
        mutation_results.append(
            {
                "mutation_id": mut_id,
                "rejected_by_kernel": rejected,
                "exit_code": m_proc.returncode,
                "rationale": rationale,
                "first_diagnostic": err_first[0] if err_first else "",
            }
        )

    mutations_rejected = sum(1 for r in mutation_results if r["rejected_by_kernel"])
    mutations_passed = (mutations_rejected == len(MUTATIONS)) and (mutations_rejected >= min_mutations)

    lean_passed = (
        compile_clean
        and len(import_lines) == 0
        and not has_sorry_token
        and not has_axiom_decl
        and not has_native_decide
        and all_theorems_audited
        and zero_forbidden_axioms
        and mutations_passed
    )

    # Check Task 5A independent crosscheck status
    t5a_path = RESULTS_DIR / "t5_independent_crosscheck.json"
    t5a_passed = False
    t5a_max_rel_err = None
    if t5a_path.exists():
        t5a = strict_json_loads(t5a_path.read_text(encoding="utf-8"))
        t5a_passed = bool(t5a.get("passed"))
        t5a_max_rel_err = t5a.get("max_exact_rel_err")

    t5_grade = "PASS" if (lean_passed and t5a_passed) else "FAIL"

    return {
        "task": "T5_independent_crosscheck_and_lean",
        "grade": t5_grade,
        "t5a_crosscheck_passed": t5a_passed,
        "t5a_max_exact_rel_err": t5a_max_rel_err,
        "lean_passed": lean_passed,
        "lean_version": lean_version,
        "lean_source_file": "lean/Wave26Track3A.lean",
        "lean_source_sha256": src_sha256,
        "imports_beyond_init": len(import_lines),
        "warning_count": warning_count,
        "has_sorry": has_sorry_token,
        "has_axiom_decl": has_axiom_decl,
        "has_native_decide": has_native_decide,
        "theorem_count": len(THEOREM_NAMES),
        "all_theorems_audited": all_theorems_audited,
        "forbidden_axioms_found": forbidden_axioms_found,
        "classical_choice_count": sum(
            1 for ax_l in axioms_by_theorem.values() if "Classical.choice" in ax_l
        ),
        "axioms_by_theorem": axioms_by_theorem,
        "mutations_total": len(MUTATIONS),
        "mutations_rejected": mutations_rejected,
        "min_mutations_required": min_mutations,
        "mutation_results": mutation_results,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = run_lean_verify()
    out_path = RESULTS_DIR / "t5_lean_status.json"
    out_path.write_text(
        json.dumps(out, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"T5 grade: {out['grade']} (T5A={out['t5a_crosscheck_passed']}, Lean={out['lean_passed']})")
    print(
        f"Lean: {out['lean_version']} | theorems={out['theorem_count']} | "
        f"warnings={out['warning_count']} | Classical.choice={out['classical_choice_count']} | "
        f"mutations_rejected={out['mutations_rejected']}/{out['mutations_total']}"
    )
    if out["grade"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
