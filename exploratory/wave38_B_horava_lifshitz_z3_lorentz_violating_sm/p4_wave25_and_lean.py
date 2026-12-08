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

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
LEAN_FILE = TRACK_DIR / "lean" / "Wave38BHoravaLifshitz.lean"
DESIGN_GATE_FILE = TRACK_DIR / "design_gate.json"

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
    raise FileNotFoundError("Lean 4.36.0 binary not found on PATH or ~/.elan/bin/lean")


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

    # Exact Fraction replay checks across all 5 files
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
    """Compile Pure-Init Lean 4.36.0 certificate, audit tokens/warnings, and reject 10 live mutations."""
    lean_bin = _find_lean_binary()
    ver_proc = subprocess.run(
        [str(lean_bin), "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    version_line = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else ""

    source = LEAN_FILE.read_text(encoding="utf-8")
    # Strip comments before scanning for forbidden tokens (but also verify zero forbidden tokens anywhere in code)
    # Remove block comments /- ... -/ and line comments -- ...
    code_no_block = re.sub(r"/-.*?-/", "", source, flags=re.DOTALL)
    code_only = re.sub(r"--[^\n]*", "", code_no_block)

    forbidden_hits: list[str] = []
    for pat in FORBIDDEN_LEAN_TOKENS:
        if re.search(pat, code_only, flags=re.MULTILINE):
            forbidden_hits.append(pat)

    theorem_names = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", code_only, flags=re.MULTILINE)

    # Compile main certificate
    comp_proc = subprocess.run(
        [str(lean_bin), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    combined_out = (comp_proc.stdout + "\n" + comp_proc.stderr).strip()
    warning_lines = [ln for ln in combined_out.splitlines() if "warning:" in ln.lower()]
    main_compile_ok = comp_proc.returncode == 0 and len(warning_lines) == 0

    # 10 live adversarial mutations (each targets a distinct theorem statement)
    mutations: list[tuple[str, str, str]] = [
        (
            "mut01_projectable_flip_sign",
            "(p - q) * (3 * p - q) > 0",
            "(p - q) * (3 * p - q) < 0",
        ),
        (
            "mut02_barvinsky_wrong_factor",
            "(2 * u - 3) * (u + 1)",
            "(2 * u - 3) * (u + 2)",
        ),
        (
            "mut03_khron_dict_corrupt",
            "(1 + g) - (1 - b) - b = g",
            "(1 + g) - (1 - b) - b = g + 1",
        ),
        (
            "mut04_bbn_wrong_ceiling",
            "8 * a + 21 * g < 2 * q",
            "8 * a + 20 * g < 2 * q",
        ),
        (
            "mut05_crab_exclusion_flip",
            "2435323 * 2435323 * 2 < 79999 * (20000 * 20000)",
            "2435323 * 2435323 * 2 > 79999 * (20000 * 20000)",
        ),
        (
            "mut06_shift_dim_zero_at_D3",
            "2 * (3 - 2) * 3 = 2 * 3",
            "2 * (3 - 2) * 3 = 0",
        ),
        (
            "mut07_guest_wrong_sign",
            "-(4 * a * s) < 0",
            "-(4 * a * s) > 0",
        ),
        (
            "mut08_qcd_exponent_corrupt",
            "17 * 8 * 63 = 68 * 18 * 7",
            "17 * 8 * 63 = 67 * 18 * 7",
        ),
        (
            "mut09_sm48_anomaly_corrupt",
            "3 * (6 + 3 + 3 + 2 + 1 + 1) = 48",
            "3 * (6 + 3 + 3 + 2 + 1 + 1) = 45",
        ),
        (
            "mut10_superluminal_flip",
            "(1 + 3 * x * x) * (1 + 3 * x * x) > 4 * (1 + x * x)",
            "(1 + 3 * x * x) * (1 + 3 * x * x) < 4 * (1 + x * x)",
        ),
    ]

    mutation_results: list[dict[str, Any]] = []
    rejected_count = 0
    with tempfile.TemporaryDirectory(prefix="w38b_lean_mut_") as tmpdir:
        tmp_path = Path(tmpdir)
        for name, target, replacement in mutations:
            if target not in source:
                raise RuntimeError(f"Mutation target not found in Lean source: {name}")
            mutated = source.replace(target, replacement, 1)
            mut_file = tmp_path / f"{name}.lean"
            mut_file.write_text(mutated, encoding="utf-8")
            proc = subprocess.run(
                [str(lean_bin), str(mut_file)],
                capture_output=True,
                text=True,
                check=False,
            )
            rejected = proc.returncode != 0
            if rejected:
                rejected_count += 1
            mutation_results.append(
                {
                    "name": name,
                    "exit_code": proc.returncode,
                    "rejected": rejected,
                }
            )

    lean_ok = (
        main_compile_ok
        and ("4.36.0" in version_line)
        and len(forbidden_hits) == 0
        and len(theorem_names) >= 10
        and rejected_count == len(mutations)
        and rejected_count >= 8
    )

    return {
        "lean_version": version_line,
        "lean_file": "lean/Wave38BHoravaLifshitz.lean",
        "lean_file_sha256": hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest(),
        "main_compile_returncode": comp_proc.returncode,
        "warning_count": len(warning_lines),
        "forbidden_token_count": len(forbidden_hits),
        "forbidden_token_hits": forbidden_hits,
        "theorem_count": len(theorem_names),
        "theorem_names": theorem_names,
        "live_mutations_total": len(mutations),
        "live_mutations_rejected": rejected_count,
        "mutation_results": mutation_results,
        "lean_pure_init_verified": lean_ok,
    }


def run_pillar4() -> dict[str, Any]:
    """Run audited Wave 25 replay and Pure-Init Lean 4.36.0 verification."""
    w25 = replay_wave25_pinned_floor()
    lean = verify_lean_certificate()
    return {
        "pillar": "P4_wave25_link1_floor_crosscheck_and_lean",
        "wave25_replay": w25,
        "lean_certificate": lean,
    }


if __name__ == "__main__":
    res = run_pillar4()
    print("Wave 25 all 5 verified:", res["wave25_replay"]["wave25_all_5_sha256_and_fractions_verified"])
    print("Lean verified:", res["lean_certificate"]["lean_pure_init_verified"])
    print("Lean theorems:", res["lean_certificate"]["theorem_count"])
    print("Lean mutations rejected:", res["lean_certificate"]["live_mutations_rejected"], "/", res["lean_certificate"]["live_mutations_total"])
    print("Lean warnings:", res["lean_certificate"]["warning_count"])
