"""Pure-Init Lean 4.36.0 verifier and live adversarial mutation suite for W39-C.

Checks:
  1. Lean version is 4.36.0.
  2. Zero external imports, zero forbidden tokens (sorry, admit, axiom,
     Classical.choice, native_decide) outside comments.
  3. Clean zero-warning compilation of lean/Wave39CMasterBlueprint.lean.
  4. Exact #print axioms audit on every single theorem (0 sorryAx, 0 Classical.choice).
  5. 12 live adversarial mutations all rejected with exit code != 0.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
LEAN_FILE = TRACK_DIR / "lean" / "Wave39CMasterBlueprint.lean"
RESULTS_DIR = TRACK_DIR / "results"

THEOREM_NAMES = (
    "thm01_sm48_weyl_euler_and_str_a0",
    "thm02_master_zero_survivor_all_16_paradigms",
    "thm03_even_with_cc_oracle_zero_survivors",
    "thm04_every_paradigm_has_at_least_two_hard_fails",
    "thm05_universal_g5_failure_16_of_16",
    "thm06_exact_gate_pass_and_fail_census",
    "thm07_pairwise_copass_exclusivity",
    "thm08_minimal_necessary_escape_theorem",
    "thm09_three_escape_doors_none_closed_and_distinct",
    "thm10_w31ab_unimodular_fR_quadratic_identity",
    "thm11_w34a_blinov_draper_strict_disjointness",
    "thm12_w34b_boost_tradeoff_floor_positive",
    "thm13_w37a_flrw_entropy_growth_forbids_fixed_dim_embedding",
    "thm14_w38b_barvinsky_theta1_exact_factorization",
    "thm15_w38c_hyperbolic_ds_window_and_bbn_shortfall",
    "thm16_wave25_a5_a1c_exact_rational_constants",
    "thm17_wave25_link1_strict_hierarchy_all_three_schemes",
    "thm18_cross_wave_lean_campaign_totals",
    "thm19_three_way_verdict_classifier_soundness",
    "thm20_master_blueprint_w39c_verdict_closure",
)

MUTATIONS: tuple[tuple[str, str, str], ...] = (
    (
        "M01_corrupt_c_weyl_73_to_72",
        "(292 * 30 = 73 * 120)",
        "(292 * 30 = 72 * 120)",
    ),
    (
        "M02_inject_fake_survivor_P04",
        "| .P04 => ⟨.pass,     .pass,     .open_,    .fail,     .fail, .partial_⟩",
        "| .P04 => ⟨.pass,     .pass,     .pass,     .pass,     .pass, .pass⟩",
    ),
    (
        "M03_fake_cc_oracle_survivor_P05",
        "| .P05 => ⟨.pass,     .pass,     .open_,    .fail,     .fail, .partial_⟩",
        "| .P05 => ⟨.pass,     .pass,     .pass,     .pass,     .fail, .pass⟩",
    ),
    (
        "M04_strengthen_min_hard_fails_to_3",
        "(forall p : ParadigmId, hardFailCount p >= 2)",
        "(forall p : ParadigmId, hardFailCount p >= 3)",
    ),
    (
        "M05_corrupt_g5_fail_count_16_to_15",
        "gateStatusCount .G5 .fail = 16",
        "gateStatusCount .G5 .fail = 15",
    ),
    (
        "M06_corrupt_g1_g2_copass_5_to_6",
        "copassCount .G1 .G2 = 5",
        "copassCount .G1 .G2 = 6",
    ),
    (
        "M07_mark_escape_door_D1_closed",
        "| .D1 => false",
        "| .D1 => true",
    ),
    (
        "M08_corrupt_unimodular_551_to_550",
        "551 * p * p + (7 * p + 4 * q) * (7 * p + 4 * q)",
        "550 * p * p + (7 * p + 4 * q) * (7 * p + 4 * q)",
    ),
    (
        "M09_corrupt_blinov_draper_gap",
        "4 * 10000 - 3 * 10251 = 9247",
        "4 * 10000 - 3 * 10251 = 9246",
    ),
    (
        "M10_corrupt_flrw_10985_to_10984",
        "12252 - 1267 = 10985",
        "12252 - 1267 = 10984",
    ),
    (
        "M11_corrupt_barvinsky_factorization",
        "(2 * u - 3) * (u + 1)",
        "(2 * u - 3) * (u - 1)",
    ),
    (
        "M12_corrupt_waves31_38_lean_sum_314_to_315",
        "= 314) /\\",
        "= 315) /\\",
    ),
)


def _find_lean() -> str:
    env_lean = shutil.which("lean")
    if env_lean:
        return env_lean
    candidate = Path.home() / ".elan" / "bin" / "lean"
    if candidate.is_file():
        return str(candidate)
    raise FileNotFoundError("Lean binary not found on PATH or in .elan/bin")


def _strip_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", no_block)


def verify_lean() -> dict[str, Any]:
    lean_bin = _find_lean()
    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()
    is_4_36_0 = "4.36.0" in lean_version

    src = LEAN_FILE.read_text(encoding="utf-8")
    code = _strip_comments(src)
    imports = re.findall(r"^\s*import\s+[^\n]+", code, re.M)
    forbidden = re.findall(r"\b(sorry|admit|axiom|Classical\.choice|native_decide)\b", code)
    declared_theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", code, re.M)

    # 1. Clean compile check (must exit 0 with empty stdout/stderr => 0 warnings).
    compile_proc = subprocess.run(
        [lean_bin, str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    compile_ok = compile_proc.returncode == 0
    warnings_count = len(
        [ln for ln in (compile_proc.stdout + "\n" + compile_proc.stderr).splitlines() if "warning:" in ln.lower()]
    )

    # 2. Axiom audit via temporary file appending #print axioms for every theorem.
    axiom_lines_src = "\n".join(
        f"#print axioms Wave39CMasterBlueprint.{name}" for name in THEOREM_NAMES
    )
    axiom_audit: dict[str, list[str]] = {}
    forbidden_axioms_found: list[str] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        audit_file = Path(tmpdir) / "AxiomAudit.lean"
        audit_file.write_text(src + "\n" + axiom_lines_src + "\n", encoding="utf-8")
        aproc = subprocess.run(
            [lean_bin, str(audit_file)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert aproc.returncode == 0, f"Axiom audit failed: {aproc.stderr}"
        for line in aproc.stdout.splitlines():
            m_none = re.match(r"'Wave39CMasterBlueprint\.([^']+)' does not depend on any axioms", line.strip())
            if m_none:
                axiom_audit[m_none.group(1)] = []
                continue
            m_some = re.match(r"'Wave39CMasterBlueprint\.([^']+)' depends on axioms: \[([^\]]*)\]", line.strip())
            if m_some:
                axs = [a.strip() for a in m_some.group(2).split(",") if a.strip()]
                axiom_audit[m_some.group(1)] = axs
                for ax in axs:
                    if ax in ("Classical.choice", "sorryAx"):
                        forbidden_axioms_found.append(f"{m_some.group(1)}:{ax}")

    # 3. Live adversarial mutation suite.
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, replacement in MUTATIONS:
            if target not in src:
                raise ValueError(f"Mutation {mid} target not found in Lean source")
            mutated = src.replace(target, replacement, 1)
            mfile = Path(tmpdir) / f"{mid}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            mproc = subprocess.run(
                [lean_bin, str(mfile)],
                capture_output=True,
                text=True,
                check=False,
            )
            rejected = mproc.returncode != 0
            mutation_results.append(
                {
                    "id": mid,
                    "returncode": int(mproc.returncode),
                    "rejected": rejected,
                }
            )

    rejected_count = sum(1 for m in mutation_results if m["rejected"])
    zero_axiom_count = sum(1 for v in axiom_audit.values() if len(v) == 0)

    lean_gate_passed = (
        is_4_36_0
        and len(imports) == 0
        and len(forbidden) == 0
        and compile_ok
        and warnings_count == 0
        and len(declared_theorems) >= 16
        and set(declared_theorems) == set(THEOREM_NAMES)
        and len(axiom_audit) == len(THEOREM_NAMES)
        and len(forbidden_axioms_found) == 0
        and rejected_count == len(MUTATIONS)
        and rejected_count >= 10
    )

    return {
        "schema_version": "w39c-lean-verification-v1",
        "track": "W39-C",
        "lean_version": lean_version,
        "is_lean_4_36_0": is_4_36_0,
        "certificate_relpath": "exploratory/wave39_C_master_39wave_toe_obstruction_and_escape_blueprint/lean/Wave39CMasterBlueprint.lean",
        "certificate_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "external_imports_count": len(imports),
        "forbidden_token_hits": forbidden,
        "compile_ok": compile_ok,
        "warnings_count": warnings_count,
        "theorem_count": len(declared_theorems),
        "theorem_names": declared_theorems,
        "zero_axiom_theorem_count": zero_axiom_count,
        "axiom_audit": axiom_audit,
        "forbidden_axioms_found": forbidden_axioms_found,
        "live_mutations_total": len(MUTATIONS),
        "live_mutations_rejected": rejected_count,
        "all_mutations_rejected": rejected_count == len(MUTATIONS),
        "mutations": mutation_results,
        "lean_gate_passed": lean_gate_passed,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = verify_lean()
    out_path = RESULTS_DIR / "lean_verification.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Lean verification complete: version={res['lean_version'][:20]}..., "
        f"compile_ok={res['compile_ok']}, warnings={res['warnings_count']}, "
        f"theorems={res['theorem_count']} (zero_axiom={res['zero_axiom_theorem_count']}), "
        f"mutations_rejected={res['live_mutations_rejected']}/{res['live_mutations_total']}, "
        f"passed={res['lean_gate_passed']}"
    )
    if not res["lean_gate_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
