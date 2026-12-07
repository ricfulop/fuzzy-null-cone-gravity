"""Pillar 4: Live Audited Wave 25 Link-1 Floor Replay & Pure-Init Lean 4.36.0 Certificate Runner."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any

from strict_json import write_strict_json

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
LEAN_FILE = TRACK_DIR / "lean" / "Wave39AConnesNCGSpectral.lean"
DESIGN_GATE_FILE = TRACK_DIR / "design_gate.json"
RESULTS_DIR = TRACK_DIR / "results"

FORBIDDEN_LEAN_TOKENS = (
    r"\bsorry\b",
    r"\badmit\b",
    r"\baxiom\b",
    r"\bClassical\.choice\b",
    r"\bnative_decide\b",
    r"^\s*import\b",
)


def _find_lean_binary() -> Path:
    found = shutil.which("lean")
    if found:
        return Path(found)
    candidate = Path.home() / ".elan" / "bin" / "lean"
    if candidate.exists():
        return candidate
    tc = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if tc.exists():
        return tc
    raise FileNotFoundError("Lean 4.36.0 binary not found on PATH or ~/.elan")


def replay_wave25_pinned_floor() -> dict[str, Any]:
    """Live SHA-256 and exact Fraction replay of all 5 pinned audited Wave 25 files on 1dcaa9a6."""
    gate = json.loads(DESIGN_GATE_FILE.read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]

    file_checks: dict[str, Any] = {}
    parsed: dict[str, dict[str, Any]] = {}
    all_sha_match = True

    for key, spec in pinned.items():
        rel_path = spec["path"]
        expected_sha = spec["sha256"]
        abs_path = REPO_ROOT / rel_path
        raw = abs_path.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        sha_ok = actual_sha == expected_sha
        if not sha_ok:
            all_sha_match = False
        file_checks[key] = {
            "path": rel_path,
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "sha256_match": sha_ok,
        }
        parsed[key] = json.loads(raw.decode("utf-8"))

    c3 = parsed["A5_c3"]
    c4 = parsed["A5_c4"]
    e3 = parsed["A1c_e3"]
    s4 = parsed["A2d_s4"]
    g2 = parsed["A3g_g2"]

    m_prim_c3 = Fraction(c3["common_M_primary_GeV"])
    m_sec_c3 = Fraction(c3["common_M_secondary_GeV"])
    c1_c3 = Fraction(c3["common_c1"])
    h0_c3 = Fraction(c3["common_H0_GeV"])

    m_prim_s4 = Fraction(s4["common_M_primary_GeV"])
    m_sec_s4 = Fraction(s4["common_M_secondary_GeV"])

    det2_c4 = Fraction(c4["pumice_counterexample_det"])
    det3_c4 = Fraction(c4["pumice_3x3_counterexample_det"])

    a_pure_lb = Fraction(int(g2["a_eff_pure_lb"]["man"]), 1 << (-int(g2["a_eff_pure_lb"]["exp"])))
    a_ortho_lb = Fraction(int(g2["a_eff_ortho_lb"]["man"]), 1 << (-int(g2["a_eff_ortho_lb"]["exp"])))

    open_blocker_ids = [
        b["id"] if isinstance(b, dict) else str(b) for b in c4["open_link1_blockers_ledger"]
    ]

    exact_checks = {
        "a5_c3_M_primary_exact_match": m_prim_c3 == Fraction(10219979, 20000000000),
        "a5_c3_M_secondary_exact_2x_primary": m_sec_c3 == 2 * m_prim_c3,
        "a5_c3_common_c1_exact_2801_100": c1_c3 == Fraction(2801, 100),
        "a5_c3_H0_positive_exact": h0_c3 == Fraction(2245193, 15625 * (10**44)),
        "a5_c3_certified_and_consistent": (
            c3["guarded_grade"]["grade"] == "CERTIFIED"
            and c3["sm_positive_control_common_scale_pass"] is True
            and c3["corridor_inconsistency_found"] is False
        ),
        "a5_c4_link1_conditional_and_not_full_pass": (
            c4["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
            and c4["erratum60_status"]["link1_full_pass_granted"] is False
        ),
        "a5_c4_pumice_dets_exact": (
            det2_c4 == Fraction(-95, 256) and det3_c4 == Fraction(-49, 32)
        ),
        "a5_c4_mutations_30_of_30": (
            c4["mutations_passed"] == 30 and c4["mutations_total"] == 30
        ),
        "a5_c4_L1_OPEN_03_present": "L1-OPEN-03" in open_blocker_ids,
        "a1c_e3_all_sm_inside_benchmarks": (
            e3["all_sm_inside_all_benchmarks"] is True
            and float(e3["max_sm_recomp_rel_err"]) < 1e-14
        ),
        "a2d_s4_exact_scale_match_with_a5_c3": (
            m_prim_s4 == m_prim_c3
            and m_sec_s4 == m_sec_c3
            and s4["continuous_all_m_amgm_ir_cert_verified"] is True
            and s4["status"] == "COMPLETED"
        ),
        "a3g_g2_exact_dyadic_bounds": (
            a_pure_lb > Fraction(475, 100)
            and a_ortho_lb > Fraction(647, 100)
            and g2["coord_factor_exact_one_verified"] is True
            and g2["j0_4_counterexample_verified"] is True
            and g2["grade"] == "VERIFIED_PASS"
        ),
    }

    all_fractions_ok = all(exact_checks.values())
    return {
        "pinned_files": file_checks,
        "all_5_sha256_verified": all_sha_match,
        "exact_fraction_checks": exact_checks,
        "all_exact_fractions_verified": all_fractions_ok,
        "wave25_all_5_sha256_and_fractions_verified": bool(all_sha_match and all_fractions_ok),
        "summary_values": {
            "common_M_primary_GeV_exact": str(m_prim_c3),
            "common_M_secondary_GeV_exact": str(m_sec_c3),
            "common_c1_exact": str(c1_c3),
            "pumice_det2_exact": str(det2_c4),
            "pumice_det3_exact": str(det3_c4),
            "a3g_a_eff_pure_lb_float": float(a_pure_lb),
            "a3g_a_eff_ortho_lb_float": float(a_ortho_lb),
            "open_link1_blockers": open_blocker_ids,
            "link1_global_verdict": c4["erratum60_status"]["link1_global_verdict"],
            "link1_full_pass_granted": c4["erratum60_status"]["link1_full_pass_granted"],
        },
    }


def verify_lean_certificate() -> dict[str, Any]:
    """Verify Pure-Init Lean 4.36.0 certificate and run 10 live adversarial mutations."""
    lean_bin = _find_lean_binary()
    ver_proc = subprocess.run(
        [str(lean_bin), "--version"], capture_output=True, text=True, check=True
    )
    lean_version = ver_proc.stdout.strip()

    src = LEAN_FILE.read_text(encoding="utf-8")
    # Check forbidden tokens outside block/line comments
    src_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    src_no_comments = re.sub(r"--.*", "", src_no_comments)
    forbidden_hits: list[str] = []
    for pat in FORBIDDEN_LEAN_TOKENS:
        if re.search(pat, src_no_comments, flags=re.M):
            forbidden_hits.append(pat)

    theorems = re.findall(r"^\s*theorem\s+(\w+)", src_no_comments, flags=re.M)

    # Compile clean Lean file with warning-as-error check
    proc = subprocess.run(
        [str(lean_bin), str(LEAN_FILE)], capture_output=True, text=True
    )
    clean_ok = proc.returncode == 0
    combined_out = (proc.stdout + proc.stderr).strip()
    warning_count = len(re.findall(r"\bwarning:", combined_out))

    # Kernel axiom audit: verify zero Classical.choice and zero sorryAx across all theorems
    axiom_audit_ok = False
    axiom_lines: list[str] = []
    if clean_ok:
        extra_ax = "\n" + "\n".join(f"#print axioms Wave39A.{t}" for t in theorems) + "\n"
        with tempfile.TemporaryDirectory() as axdir:
            ax_path = Path(axdir) / "AxiomCheck.lean"
            ax_path.write_text(src + extra_ax, encoding="utf-8")
            ax_proc = subprocess.run([str(lean_bin), str(ax_path)], capture_output=True, text=True)
            ax_out = (ax_proc.stdout + ax_proc.stderr).strip()
            axiom_lines = [ln.strip() for ln in ax_out.splitlines() if ln.strip()]
            axiom_audit_ok = (
                ax_proc.returncode == 0
                and "Classical.choice" not in ax_out
                and "sorryAx" not in ax_out
                and "Lean.ofReduceBool" not in ax_out
            )

    # 10 live adversarial mutations: every one MUST fail typechecking (exit code != 0)
    mutations: list[tuple[str, str, str]] = [
        ("M01_wrong_dim_H_F", "(3 * 32 = 96)", "(3 * 32 = 90)"),
        ("M02_wrong_gut_5_3", "= 5 * 72)", "= 4 * 72)"),
        ("M03_wrong_gilkey_C2_sign", "(-18) * (3 * riem2", "(18) * (3 * riem2"),
        ("M04_wrong_s2xs2_euler_coeff", "+ 88 * k1 * k2)", "+ 80 * k1 * k2)"),
        ("M05_wrong_subplanckian_g", "5 * 59 * 59 < 3 * 100 * 100", "5 * 80 * 80 < 3 * 100 * 100"),
        ("M06_wrong_A1c_bracket", "3243 * 1000000000000 < 250 * (3601667 : Int) * 3601667", "3243 * 1000000000000 < 250 * (3601665 : Int) * 3601665"),
        ("M07_wrong_beta_eta_sum", "= 109 * 5)", "= 111 * 5)"),
        ("M08_wrong_BL_sign", "3 + r * r < 2 * ((3 + r) * (3 + r))", "3 + r * r > 2 * ((3 + r) * (3 + r))"),
        ("M09_wrong_str_a0_48", "= -68)", "= -64)"),
        ("M10_wrong_bv_quad_coeff", "= -1440)", "= 1440)"),
    ]

    mutation_results: list[dict[str, Any]] = []
    rejected_count = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for mut_id, old_s, new_s in mutations:
            assert old_s in src, f"Mutation target not found for {mut_id}: {old_s}"
            mut_src = src.replace(old_s, new_s, 1)
            mut_path = Path(tmpdir) / f"{mut_id}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mproc = subprocess.run([str(lean_bin), str(mut_path)], capture_output=True, text=True)
            rejected = mproc.returncode != 0
            if rejected:
                rejected_count += 1
            mutation_results.append({
                "id": mut_id,
                "returncode": mproc.returncode,
                "rejected": rejected,
            })

    lean_ok = bool(
        clean_ok
        and axiom_audit_ok
        and warning_count == 0
        and len(forbidden_hits) == 0
        and len(theorems) >= 10
        and rejected_count == len(mutations)
        and "4.36.0" in lean_version
    )

    return {
        "lean_version": lean_version,
        "lean_file_rel": "exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/lean/Wave39AConnesNCGSpectral.lean",
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "compile_returncode": proc.returncode,
        "warnings": warning_count,
        "forbidden_token_hits": forbidden_hits,
        "forbidden_tokens": len(forbidden_hits),
        "kernel_axiom_audit_zero_classical_choice": axiom_audit_ok,
        "theorem_count": len(theorems),
        "theorem_names": theorems,
        "live_mutations_total": len(mutations),
        "live_mutations_rejected": rejected_count,
        "mutation_results": mutation_results,
        "lean_pure_init_verified": lean_ok,
    }


def run_pillar4() -> dict[str, Any]:
    w25 = replay_wave25_pinned_floor()
    lean = verify_lean_certificate()
    out = {
        "pillar": "P4_wave25_link1_floor_crosscheck_and_lean",
        "wave25_pinned_floor": w25,
        "lean_certificate": lean,
        "verdict_inputs_partial": {
            "wave25_all_5_sha256_and_fractions_verified": w25["wave25_all_5_sha256_and_fractions_verified"],
            "lean_pure_init_verified": lean["lean_pure_init_verified"],
            "lean_theorem_count": lean["theorem_count"],
            "lean_live_mutations_rejected": lean["live_mutations_rejected"],
            "lean_warnings": lean["warnings"],
            "lean_forbidden_tokens": lean["forbidden_tokens"],
        },
    }
    write_strict_json(RESULTS_DIR / "p4_results.json", out)
    return out


if __name__ == "__main__":
    res = run_pillar4()
    print("Wave 25 5/5 verified:", res["wave25_pinned_floor"]["wave25_all_5_sha256_and_fractions_verified"])
    ln = res["lean_certificate"]
    print(
        f"Lean: {ln['lean_version']} | ok={ln['lean_pure_init_verified']} | "
        f"thms={ln['theorem_count']} | muts={ln['live_mutations_rejected']}/{ln['live_mutations_total']} | "
        f"warns={ln['warnings']} | forbidden={ln['forbidden_tokens']}"
    )
