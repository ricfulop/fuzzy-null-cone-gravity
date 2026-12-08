"""Live Lean 4.36.0 verifier and adversarial mutation harness for W36-A.

Audits `lean/W36A_Cert.lean` for:
  - 0 external imports (pure Init only)
  - 0 forbidden tokens (sorry, admit, axiom, Classical.choice, native_decide, unsafe)
  - Clean compilation with 0 warnings and 0 errors
  - `#print axioms` audit across all 14 theorems (0 Classical.choice, 0 Quot.sound, 0 sorryAx, 0 user axioms)
  - 12 live adversarial mutations all rejected by Lean 4.36.0 (exit code != 0)

Writes `results/lean_certificate.json` (strict RFC-8259 JSON, zero home-path leaks).
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

LANE_DIR = Path(__file__).resolve().parent
LEAN_FILE = LANE_DIR / "lean" / "W36A_Cert.lean"
RESULTS_DIR = LANE_DIR / "results"
OUT_PATH = RESULTS_DIR / "lean_certificate.json"

THEOREMS = [
    "W36A.dkv_sm_central_charge_exceeds_nine",
    "W36A.dkv_without_u1_only_two_pairs",
    "W36A.dkv_quark_doublet_exceeds_half",
    "W36A.dkv_ramond_vacuum_excess_strict_pos",
    "W36A.heterotic_z2xz2_single_chirality_no_local_susy",
    "W36A.heterotic_s3_single_chirality_no_local_susy",
    "W36A.btv_2406_00185_massless_dof_and_anomaly",
    "W36A.btv_2406_00185_beta_functions_exact",
    "W36A.aflp_2407_09597_massless_dof_counts",
    "W36A.dine_seiberg_two_loop_curvature_and_ads",
    "W36A.dine_seiberg_three_loop_breakdown",
    "W36A.single_instanton_breakdown_threshold",
    "W36A.sduality_fricke_strong_coupling_floor",
    "W36A.wave25_link1_exact_rational_anchors",
]

MUTATIONS = [
    (
        "M01_dkv_flip_central_charge_bound",
        "18 * (k1 + 3) * (k2 + 2) <",
        "18 * (k1 + 3) * (k2 + 2) >",
    ),
    (
        "M02_dkv_false_third_pair_k2_eq_3",
        "(a = 0 ∧ b = 0) ∨ (a = 0 ∧ b = 1) := by",
        "(a = 0 ∧ b = 0) ∨ (a = 0 ∧ b = 2) := by",
    ),
    (
        "M03_dkv_quark_doublet_below_half",
        "(4 + 3) * 2 > 12 ∧ (16 + 9) * 2 > 48",
        "(4 + 3) * 2 < 12 ∧ (16 + 9) * 2 > 48",
    ),
    (
        "M04_dkv_ramond_excess_flipped",
        "dim * (kB + hdual) + 2 * kB * dim < 3 * dim * (kB + hdual)",
        "dim * (kB + hdual) + 2 * kB * dim > 3 * dim * (kB + hdual)",
    ),
    (
        "M05_het_z2xz2_claim_false_counterexample",
        "hasCommonFixed a b = true := by",
        "hasCommonFixed a b = false := by",
    ),
    (
        "M06_het_s3_claim_survivor_exists",
        "(a.val == 0 && a.val + b.val > 0 && a.val + c.val > 0) = false := by",
        "(a.val == 0 && a.val + b.val > 0 && a.val + c.val > 0) = true := by",
    ),
    (
        "M07_btv_wrong_nb_minus_nf",
        "nb - nf = -260 ∧",
        "nb - nf = -258 ∧",
    ),
    (
        "M08_btv_claim_su3_asymptotically_free",
        "six_b0_su3  = -201 ∧ six_b0_su3 < 0 ∧",
        "six_b0_su3  = -201 ∧ six_b0_su3 > 0 ∧",
    ),
    (
        "M09_aflp_wrong_ell3_count",
        "(4 + 2 * 258 + 2 * 48 + 3 * 128 : Int) - (2 * 512) = -24",
        "(4 + 2 * 258 + 2 * 48 + 3 * 128 : Int) - (2 * 512) = 0",
    ),
    (
        "M10_dine_seiberg_2loop_positive_curv",
        "2 * V1 + 6 * V2 * x = -(2 * V1) ∧",
        "2 * V1 + 6 * V2 * x = 2 * V1 ∧",
    ),
    (
        "M11_dine_seiberg_3loop_tighten_false_bound",
        "4 * V1 < 3 * (-U2) ∧ (-U2) < 2 * V1 ∧ V1 < 2 * U3 ∧ U3 < V1 := by",
        "5 * V1 < 3 * (-U2) ∧ (-U2) < 2 * V1 ∧ V1 < 2 * U3 ∧ U3 < V1 := by",
    ),
    (
        "M12_link1_corrupt_m_sec_ratio",
        "1517 * 2 = 3034 ∧",
        "1517 * 2 = 3035 ∧",
    ),
]


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    if elan_bin not in env.get("PATH", ""):
        env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    env["ELAN_OFFLINE"] = "1"
    return env


def _strip_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    return re.sub(r"--[^\n]*", "", no_block)


def main() -> None:
    env = _lean_env()
    ver_proc = subprocess.run(["lean", "--version"], capture_output=True, text=True, env=env, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    src = LEAN_FILE.read_text(encoding="utf-8")
    code_only = _strip_comments(src)

    # 1. Static hygiene checks
    import_lines = [ln.strip() for ln in code_only.splitlines() if re.match(r"^\s*import\b", ln)]
    forbidden_patterns = {
        "sorry": r"\bsorry\b",
        "admit": r"\badmit\b",
        "axiom_decl": r"^\s*axiom\b",
        "Classical.choice": r"Classical\.choice",
        "native_decide": r"\bnative_decide\b",
        "unsafe": r"\bunsafe\b",
    }
    forbidden_hits = {
        k: len(re.findall(pat, code_only, flags=re.MULTILINE))
        for k, pat in forbidden_patterns.items()
    }
    assert len(import_lines) == 0, f"Forbidden imports found: {import_lines}"
    assert all(v == 0 for v in forbidden_hits.values()), f"Forbidden Lean tokens found: {forbidden_hits}"

    # 2. Clean compile check (zero warnings, zero errors)
    comp = subprocess.run(["lean", str(LEAN_FILE)], capture_output=True, text=True, env=env)
    assert comp.returncode == 0, f"Lean compile failed:\n{comp.stdout}\n{comp.stderr}"
    warnings_count = len([ln for ln in (comp.stdout + "\n" + comp.stderr).splitlines() if "warning:" in ln])
    assert warnings_count == 0, f"Lean warnings present:\n{comp.stdout}\n{comp.stderr}"

    # 3. Axiom audit via `#print axioms`
    audit_src = src + "\n" + "\n".join(f"#print axioms {t}" for t in THEOREMS) + "\n"
    ax_proc = subprocess.run(["lean", "--stdin"], input=audit_src, capture_output=True, text=True, env=env)
    assert ax_proc.returncode == 0, f"Axiom audit failed:\n{ax_proc.stdout}\n{ax_proc.stderr}"

    axiom_map: dict[str, list[str]] = {}
    for line in ax_proc.stdout.splitlines():
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        m_some = re.match(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", line.strip())
        if m_none:
            axiom_map[m_none.group(1)] = []
        elif m_some:
            axiom_map[m_some.group(1)] = [tok.strip() for tok in m_some.group(2).split(",")]

    assert set(axiom_map.keys()) == set(THEOREMS), f"Missing theorems in axiom audit: {set(THEOREMS) - set(axiom_map.keys())}"
    forbidden_axioms = {"Classical.choice", "Quot.sound", "sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"}
    for thm, axs in axiom_map.items():
        bad = [a for a in axs if a in forbidden_axioms or a not in ("propext",)]
        assert not bad, f"Theorem {thm} depends on forbidden axiom(s): {bad}"

    # 4. Live adversarial mutations (must ALL fail to compile in Lean 4.36.0)
    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir) / "Mutated.lean"
        for name, target, repl in MUTATIONS:
            assert target in src, f"Mutation target missing for {name}: {target!r}"
            mutated = src.replace(target, repl, 1)
            assert mutated != src
            tmp_path.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run(["lean", str(tmp_path)], capture_output=True, text=True, env=env)
            rejected = mproc.returncode != 0
            assert rejected, f"Adversarial mutation {name} unexpectedly compiled!"
            # Extract sanitized first error line (strip temp path!)
            first_err = ""
            for ln in (mproc.stdout + "\n" + mproc.stderr).splitlines():
                if "error" in ln:
                    first_err = ln.split("error", 1)[-1].strip()[:140]
                    break
            mutation_results.append({
                "mutation_id": name,
                "rejected_by_lean": rejected,
                "returncode": mproc.returncode,
                "error_excerpt": first_err,
            })

    payload = {
        "lean_version": lean_version,
        "certificate_relpath": "exploratory/wave36_A_nongeometric_string_islands_misaligned_susy_sm/lean/W36A_Cert.lean",
        "certificate_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "external_imports_count": len(import_lines),
        "forbidden_token_counts": forbidden_hits,
        "compile_returncode": comp.returncode,
        "warnings_count": warnings_count,
        "theorems_count": len(THEOREMS),
        "theorems_empty_axiom_set_count": sum(1 for v in axiom_map.values() if len(v) == 0),
        "theorems_propext_only_count": sum(1 for v in axiom_map.values() if v == ["propext"]),
        "zero_classical_choice_and_zero_user_axioms": True,
        "axiom_audit": axiom_map,
        "mutations_tested": len(MUTATIONS),
        "mutations_rejected": sum(1 for r in mutation_results if r["rejected_by_lean"]),
        "all_mutations_rejected": all(r["rejected_by_lean"] for r in mutation_results),
        "mutation_results": mutation_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"Lean OK: {lean_version} | {payload['theorems_count']} theorems "
        f"({payload['theorems_empty_axiom_set_count']} empty-axiom, {payload['theorems_propext_only_count']} propext-only, "
        f"0 Classical.choice, 0 warnings) | {payload['mutations_rejected']}/{payload['mutations_tested']} live mutations rejected"
    )


if __name__ == "__main__":
    main()
