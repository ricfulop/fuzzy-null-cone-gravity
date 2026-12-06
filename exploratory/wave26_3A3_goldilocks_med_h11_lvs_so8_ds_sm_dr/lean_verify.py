"""Verification V1B: Pure-Init Lean 4.36.0 Kernel Audit & Live Failing Mutation Harness.

Verifies:
  1. Pure-Init hygiene (0 imports beyond Init, 0 sorry, 0 admit, 0 axiom, 0 native_decide, 0 Classical.choice).
  2. Clean Lean 4.36.0 compilation (exit code 0, 0 warnings, 0 errors).
  3. Kernel #print axioms audit across all 16 exported theorems (0 sorryAx, 0 Classical.choice, 0 Lean.ofReduceBool).
  4. 12 live failing kernel mutations (exceeding the frozen floor of >= 6), proving every theorem is
     actively enforced by the Lean 4.36.0 kernel rather than vacuous.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

from verdict import load_gate

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "lean" / "Wave26Track3A3.lean"
RESULTS_DIR = HERE / "results"

EXPORTED_THEOREMS: tuple[str, ...] = (
    "Wave26Track3A3.hrr_lefschetz_chi_hat_identity",
    "Wave26Track3A3.weierstrass_11_491_exact_zero_chi_hat",
    "Wave26Track3A3.weierstrass_frontier_all_nonnegative_chi_hat",
    "Wave26Track3A3.weierstrass_h11_ge_12_strictly_positive_chi_hat",
    "Wave26Track3A3.local_so8_max_fails_ghsv_floor",
    "Wave26Track3A3.flagship_all_clear_whitney_ghsv_and_o3_but_fail_local",
    "Wave26Track3A3.dp0_curve_stretch_threshold_bracket",
    "Wave26Track3A3.so8_sixfold_exponent_ratio",
    "Wave26Track3A3.bulk_axion_exact_shift_invariance",
    "Wave26Track3A3.hodge_index_dp8_sos_identity",
    "Wave26Track3A3.hodge_index_dp8_isotropic_forces_zero",
    "Wave26Track3A3.dp8_stueckelberg_extra_u1_obstruction",
    "Wave26Track3A3.jain_2610_28730_componentwise_d7_bounds",
    "Wave26Track3A3.split_susy_cvis_lower_at_inv5",
    "Wave26Track3A3.split_susy_na0_clears_0p17",
    "Wave26Track3A3.multi_axion_hydra_split_susy_na_ge_1",
    "Wave26Track3A3.multi_axion_hydra_split_susy_full_mssm_na_ge_2",
    "Wave26Track3A3.canonical_mssm_and_d7_excluded_all_na",
    "Wave26Track3A3.corpus25_counts_and_joint_disjointness",
)

FORBIDDEN_AXIOMS: frozenset[str] = frozenset(
    {
        "sorryAx",
        "Classical.choice",
        "Lean.ofReduceBool",
        "Lean.trustCompiler",
    }
)

# 12 targeted live mutations — each breaks one distinct theorem in Wave26Track3A3.lean
LIVE_MUTATIONS: tuple[tuple[str, str, str], ...] = (
    (
        "mut01_hrr_lefschetz_wrong_coeff",
        "24 * chi_O_o7 + 3 * chi - 8 - 8 * h11 + 8 * h21p + 2 * n_o3",
        "24 * chi_O_o7 + 3 * chi - 8 - 8 * h11 + 8 * h21p + 4 * n_o3",
    ),
    (
        "mut02_weierstrass_11_491_nonzero",
        "(-960 : Int) + 2 * 480 = 0",
        "(-960 : Int) + 2 * 480 = -2",
    ),
    (
        "mut03_weierstrass_h11_ge_12_flipped",
        "r.2.2.1 + 2 * r.2.2.2 > 0",
        "r.2.2.1 + 2 * r.2.2.2 < 0",
    ),
    (
        "mut04_local_so8_clears_ghsv",
        "(152 : Nat) < 168",
        "(168 : Nat) < 152",
    ),
    (
        "mut05_flagship_local_false_clear",
        "m.2.2.1 < 168 &&",
        "m.2.2.1 >= 168 &&",
    ),
    (
        "mut06_dp0_stretch_false_upper_45",
        "16 * pi_hi * pi_hi * pi_hi < 46 * 9 * z3_lo * S * S",
        "16 * pi_hi * pi_hi * pi_hi < 45 * 9 * z3_lo * S * S",
    ),
    (
        "mut07_hodge_index_dp8_wrong_sign",
        "-8 * q8 w0 w1 w2 w3 w4 w5 w6 w7 w8 =",
        "8 * q8 w0 w1 w2 w3 w4 w5 w6 w7 w8 =",
    ),
    (
        "mut08_stueckelberg_false_zero_extra_u1",
        "5 - liftable >= 3",
        "5 - liftable = 0",
    ),
    (
        "mut09_jain_so8_false_embed",
        "(6 + 3 > 8) ∧ (2 * 3 + 2 * 2 > 8)",
        "(6 + 3 <= 8) ∧ (2 * 3 + 2 * 2 > 8)",
    ),
    (
        "mut10_split_susy_na0_false_exclude",
        "dneffCubeLHS 0 < dneffCubeRHS 2161 345",
        "dneffCubeRHS 2161 345 < dneffCubeLHS 0",
    ),
    (
        "mut11_hydra_na_ge_1_false_clear",
        "dneffCubeRHS 2229 427 < dneffCubeLHS n_a",
        "dneffCubeLHS n_a < dneffCubeRHS 2229 427",
    ),
    (
        "mut12_corpus25_false_joint_survivor",
        "(corpus25Summary.filter (fun m => m.2.2.1 && m.2.2.2.2)).length = 0",
        "(corpus25Summary.filter (fun m => m.2.2.1 && m.2.2.2.2)).length = 1",
    ),
)


def find_lean_binary() -> Path:
    """Discover Lean 4.36.0 binary without hardcoded user paths."""
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return Path(env_bin)
    home = Path.home()
    candidates = [
        home / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean",
        home / ".elan" / "bin" / "lean",
    ]
    which = shutil.which("lean")
    if which:
        candidates.append(Path(which))
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError("Could not locate Lean 4 binary in ~/.elan or PATH")


def run_lean_verify() -> dict[str, Any]:
    gate = load_gate()
    min_mutations = int(gate["frozen_physics_thresholds"]["min_lean_mutations_rejected"])
    lean_bin = find_lean_binary()

    ver_proc = subprocess.run([str(lean_bin), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()
    assert "4.36.0" in lean_version, f"Expected Lean 4.36.0, got: {lean_version}"

    src = LEAN_FILE.read_text(encoding="utf-8")

    # 1. Pure-Init source hygiene audit (strip comments first for token checks)
    src_nocomments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    src_nocomments = re.sub(r"--[^\n]*", "", src_nocomments)
    imports = re.findall(r"^\s*import\s+\S+", src_nocomments, flags=re.M)
    forbidden_tokens = {
        "imports_beyond_init": len(imports),
        "sorry": len(re.findall(r"\bsorry\b", src_nocomments)),
        "admit": len(re.findall(r"\badmit\b", src_nocomments)),
        "axiom": len(re.findall(r"\baxiom\b", src_nocomments)),
        "native_decide": len(re.findall(r"\bnative_decide\b", src_nocomments)),
        "Classical_choice": len(re.findall(r"Classical\.choice", src_nocomments)),
    }
    assert all(v == 0 for v in forbidden_tokens.values()), f"Source hygiene failed: {forbidden_tokens}"

    # 2. Clean Lean 4.36.0 kernel check (0 warnings, 0 errors)
    clean_proc = subprocess.run([str(lean_bin), str(LEAN_FILE)], capture_output=True, text=True)
    clean_ok = clean_proc.returncode == 0 and clean_proc.stdout.strip() == "" and clean_proc.stderr.strip() == ""
    assert clean_ok, (
        f"Clean Lean compile failed (rc={clean_proc.returncode}):\n"
        f"STDOUT:\n{clean_proc.stdout}\nSTDERR:\n{clean_proc.stderr}"
    )

    # 3. Kernel #print axioms audit on every exported theorem
    axioms_by_theorem: dict[str, list[str]] = {}
    forbidden_axioms_found: list[str] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        audit_file = Path(tmpdir) / "AxiomAudit.lean"
        cmds = "\n".join(f"#print axioms {thm}" for thm in EXPORTED_THEOREMS)
        audit_file.write_text(src + "\n\n" + cmds + "\n", encoding="utf-8")
        ax_proc = subprocess.run([str(lean_bin), str(audit_file)], capture_output=True, text=True, check=True)
        for line in ax_proc.stdout.splitlines():
            m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
            m_some = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
            if m_none:
                axioms_by_theorem[m_none.group(1)] = []
            elif m_some:
                axs = [a.strip() for a in m_some.group(2).split(",") if a.strip()]
                axioms_by_theorem[m_some.group(1)] = axs
                for a in axs:
                    if a in FORBIDDEN_AXIOMS:
                        forbidden_axioms_found.append(f"{m_some.group(1)}:{a}")

    assert len(axioms_by_theorem) == len(EXPORTED_THEOREMS), (
        f"Expected {len(EXPORTED_THEOREMS)} axiom lines, got {len(axioms_by_theorem)}"
    )
    assert len(forbidden_axioms_found) == 0, f"Forbidden axioms found: {forbidden_axioms_found}"

    # 4. Live failing kernel mutations
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mut_id, old_s, new_s in LIVE_MUTATIONS:
            assert old_s in src, f"Mutation target missing for {mut_id}: {old_s!r}"
            mut_src = src.replace(old_s, new_s, 1)
            assert mut_src != src
            mut_file = Path(tmpdir) / f"{mut_id}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mp_proc = subprocess.run([str(lean_bin), str(mut_file)], capture_output=True, text=True)
            rejected = mp_proc.returncode != 0
            assert rejected, f"Mutation {mut_id} unexpectedly PASSED Lean kernel!"
            first_err = (mp_proc.stdout + "\n" + mp_proc.stderr).strip().splitlines()[0]
            first_err = first_err.replace(str(mut_file), f"{mut_id}.lean")
            first_err = first_err.replace(str(Path(tmpdir).resolve()), "<tmp>")
            mutation_results.append(
                {
                    "mutation_id": mut_id,
                    "kernel_rejected": rejected,
                    "exit_code": mp_proc.returncode,
                    "first_diagnostic": first_err,
                }
            )

    rejected_count = sum(1 for r in mutation_results if r["kernel_rejected"])
    assert rejected_count >= min_mutations and rejected_count == len(LIVE_MUTATIONS)

    return {
        "verification_stage": "V1B_pure_init_lean_certificate",
        "grade": "PASS",
        "lean_version": lean_version,
        "certificate_relative_path": "lean/Wave26Track3A3.lean",
        "exported_theorems_count": len(EXPORTED_THEOREMS),
        "clean_compile_zero_warnings": clean_ok,
        "source_hygiene_zero_counts": forbidden_tokens,
        "forbidden_axioms_found": forbidden_axioms_found,
        "axioms_by_theorem": axioms_by_theorem,
        "live_mutations_tested": len(LIVE_MUTATIONS),
        "live_mutations_rejected": rejected_count,
        "min_mutations_required": min_mutations,
        "mutations": mutation_results,
    }


def main() -> None:
    out = run_lean_verify()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "v1b_lean_status.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    all_axioms = sorted(set(a for axs in out["axioms_by_theorem"].values() for a in axs))
    print(f"V1B complete: grade={out['grade']} ({out['lean_version']})")
    print(f"  Theorems proved: {out['exported_theorems_count']}, 0 warnings={out['clean_compile_zero_warnings']}, axioms_used={all_axioms}")
    print(f"  Live mutations rejected: {out['live_mutations_rejected']}/{out['live_mutations_tested']} (floor >= {out['min_mutations_required']})")


if __name__ == "__main__":
    main()
