"""Pillar 4a: Live SHA-256 and exact Fraction replay of 5 pinned audited Wave 25 Link-1 files.

Verifies all 5 pinned files on baseline commit 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb:
  - A5 c3 (exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json)
  - A5 c4 (exploratory/wave25_A5_common_cross_channel_cert/results/c4_results.json)
  - A1c e3 (exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json)
  - A2d S4 (exploratory/wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json)
  - A3g g2 (exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json)
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any

from strict_json import dump_strict_json

REPO_ROOT = Path(__file__).resolve().parents[2]
DESIGN_GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _dyadic_to_fraction(node: dict[str, Any]) -> Fraction:
    """Convert exact dyadic representation {man: int_str, exp: int} to exact Fraction."""
    man = int(node["man"])
    exp = int(node["exp"])
    if exp >= 0:
        return Fraction(man * (2**exp), 1)
    return Fraction(man, 2 ** (-exp))


def run_wave25_link1_floor(out_path: Path | None = None) -> dict[str, Any]:
    """Live-replay SHA-256 digests and exact rational corridor inequalities for all 5 pinned files."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]

    loaded: dict[str, Any] = {}
    pin_report: dict[str, Any] = {}
    all_sha_match = True

    for key, spec in pinned.items():
        rel_path = spec["path"]
        expected_sha = spec["sha256"]
        abs_path = REPO_ROOT / rel_path
        actual_sha = _sha256_file(abs_path)
        matched = actual_sha == expected_sha
        all_sha_match = all_sha_match and matched
        pin_report[key] = {
            "path": rel_path,
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "sha256_match": matched,
        }
        loaded[key] = json.loads(abs_path.read_text(encoding="utf-8"))

    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_s4"]
    g2 = loaded["A3g_g2"]

    # Exact Fraction checks across all 3 canonical IR schemes: 1e-6, 1e-10, H0_over_me
    common_c1 = Fraction(c3["common_c1"])
    common_m_primary = Fraction(c3["common_M_primary_GeV"])
    assert common_c1 == Fraction(2801, 100)
    assert common_m_primary == Fraction(10219979, 20000000000)

    # Check A5 C4 mutation battery & Link-1 conditional honesty
    c4_mutations_passed = int(c4["mutations_passed"])
    c4_mutations_total = int(c4["mutations_total"])
    c4_escaped = bool(c4["mutation_escaped"])
    c4_forged = bool(c4["link1_pass_forged"])
    open_blockers = c4["open_link1_blockers_ledger"]
    blocker_ids = [
        item["id"] if isinstance(item, dict) and "id" in item else str(item)
        for item in (open_blockers if isinstance(open_blockers, list) else open_blockers.keys())
    ]
    l1_open_03_present = any("L1-OPEN-03" in str(x) for x in open_blockers) or (
        "L1-OPEN-03" in json.dumps(open_blockers)
    )

    # Check A2d exact rational slopes
    a2d_g3_slope = Fraction(
        s4["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["log_slope_exact"]
    )
    a2d_g4_slope = Fraction(
        s4["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["log_slope_exact"]
    )
    assert a2d_g3_slope == Fraction(12492480, 330151)
    assert a2d_g4_slope == Fraction(99, 7)

    # Check A1c pure-g2 slope reference 3243/125 = 25.944
    a1c_pure_g2_ref = Fraction(3243, 125)
    a1c_all_sm_inside = bool(e3["all_sm_inside_all_benchmarks"])
    a2d_all_m_amgm = bool(s4["continuous_all_m_amgm_ir_cert_verified"])
    a3g_grade = str(g2["grade"])

    scheme_comparison: dict[str, Any] = {}
    all_hierarchies_verified = True

    for scheme in ("1e-6", "1e-10", "H0_over_me"):
        c3_s = c3["per_mir_scheme"][scheme]
        e3_s = e3["ir_impact_parameter_ceilings"][scheme]
        s4_g4_s = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        g2_s = g2["schemes"][scheme]

        m_gev = Fraction(c3_s["common_M_GeV"])
        mir_over_m = Fraction(c3_s["m_IR_over_M"])
        a5_b_tilde = Fraction(c3_s["common_bmax_tilde_dimless"])
        a5_raw_mb = Fraction(c3_s["common_bmax_Mb_linear_dimless"])
        a5_b_phys = Fraction(c3_s["common_bmax_physical_GeV_inv"])

        # Exact identity check: a5_b_phys == a5_raw_mb / m_gev
        b_phys_identity_exact = a5_b_phys == (a5_raw_mb / m_gev)

        # A1c exact dyadic Fraction lower bound for b_phys (GeV^-1)
        a1c_b_phys_lb = _dyadic_to_fraction(e3_s["b_phys_max_GeV_inv_lb"])
        a1c_b_tilde_lb = _dyadic_to_fraction(e3_s["b_tilde_max_lb"])
        a1c_pure_g2_mg = _dyadic_to_fraction(e3_s["per_benchmark"]["pure_g2_sharp"]["M_g_ub"])

        # A2d and A3g raw Mb integers and physical GeV^-1 exact fractions
        a2d_raw_mb = Fraction(int(s4_g4_s["b_lin_max_int"]), 1)
        a2d_b_phys = Fraction(s4_g4_s["physical_b_lin_max_GeV_inv_exact"])
        a3g_raw_mb = Fraction(int(g2_s["b_raw_Mb_max_binding"]), 1)
        a3g_b_phys = a3g_raw_mb / m_gev

        # Cross-check exact match with A5 c3 stored channel caps
        assert a2d_raw_mb == Fraction(c3_s["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"])
        assert a3g_raw_mb == Fraction(c3_s["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])
        assert a2d_b_phys == Fraction(c3_s["audited_a2d_hh_physical_GeV_inv"])
        assert a3g_b_phys == Fraction(c3_s["audited_a3g_hpsi_physical_GeV_inv"])

        # Strict exact Fraction hierarchy: A5 < A1c < A2d < A3g (physical GeV^-1)
        hierarchy_exact = a5_b_phys < a1c_b_phys_lb < a2d_b_phys < a3g_b_phys
        # Verify A1c pure_g2 M_g_ub is >= 3243/125 and within 1e-8 relative tolerance
        a1c_slope_match = (a1c_pure_g2_mg >= a1c_pure_g2_ref) and (
            abs(float(a1c_pure_g2_mg - a1c_pure_g2_ref)) / float(a1c_pure_g2_ref) < 1e-8
        )

        ok_scheme = b_phys_identity_exact and hierarchy_exact and a1c_slope_match
        all_hierarchies_verified = all_hierarchies_verified and ok_scheme

        scheme_comparison[scheme] = {
            "M_GeV_exact": str(m_gev),
            "m_IR_over_M_exact": str(mir_over_m),
            "A5_binding_channel": str(c3_s["binding_channel"]),
            "A5_common_b_tilde_exact": str(a5_b_tilde),
            "A5_raw_Mb_exact": str(a5_raw_mb),
            "A5_b_phys_GeV_inv_exact": str(a5_b_phys),
            "A5_b_phys_GeV_inv_float": float(a5_b_phys),
            "A1c_b_tilde_lb_float": float(a1c_b_tilde_lb),
            "A1c_b_phys_GeV_inv_lb_exact": str(a1c_b_phys_lb),
            "A1c_b_phys_GeV_inv_lb_float": float(a1c_b_phys_lb),
            "A1c_pure_g2_M_g_ub_float": float(a1c_pure_g2_mg),
            "A1c_pure_g2_exact_ref": str(a1c_pure_g2_ref),
            "A2d_raw_Mb_int": int(a2d_raw_mb),
            "A2d_b_phys_GeV_inv_exact": str(a2d_b_phys),
            "A2d_b_phys_GeV_inv_float": float(a2d_b_phys),
            "A3g_raw_Mb_int": int(a3g_raw_mb),
            "A3g_b_phys_GeV_inv_exact": str(a3g_b_phys),
            "A3g_b_phys_GeV_inv_float": float(a3g_b_phys),
            "b_phys_identity_exact": b_phys_identity_exact,
            "strict_hierarchy_A5_lt_A1c_lt_A2d_lt_A3g_exact": hierarchy_exact,
            "a1c_slope_match": a1c_slope_match,
        }

    verified = bool(
        all_sha_match
        and all_hierarchies_verified
        and c4_mutations_passed == 30
        and c4_mutations_total == 30
        and not c4_escaped
        and not c4_forged
        and l1_open_03_present
        and a1c_all_sm_inside
        and a2d_all_m_amgm
        and a3g_grade == "VERIFIED_PASS"
    )

    result = {
        "pillar": "P4_wave25_link1_floor",
        "baseline_commit": gate["baseline_commit"],
        "all_5_of_5_sha256_verified": all_sha_match,
        "all_3_schemes_exact_fraction_hierarchy_verified": all_hierarchies_verified,
        "p4_wave25_link1_floor_verified": verified,
        "common_c1_exact": str(common_c1),
        "common_M_primary_GeV_exact": str(common_m_primary),
        "a1c_pure_g2_slope_exact": str(a1c_pure_g2_ref),
        "a2d_g3_log_slope_exact": str(a2d_g3_slope),
        "a2d_g4_log_slope_exact": str(a2d_g4_slope),
        "a5_c4_mutations_passed": c4_mutations_passed,
        "a5_c4_mutations_total": c4_mutations_total,
        "a5_c4_l1_open_03_present": l1_open_03_present,
        "a5_c4_open_blocker_ids": blocker_ids,
        "a1c_all_sm_inside_all_benchmarks": a1c_all_sm_inside,
        "a2d_all_m_amgm_verified": a2d_all_m_amgm,
        "a3g_grade": a3g_grade,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
        "pinned_files": pin_report,
        "schemes": scheme_comparison,
    }
    if out_path is not None:
        dump_strict_json(out_path, result)
    return result


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    res = run_wave25_link1_floor(here / "results" / "p4_wave25_link1_floor.json")
    print("P4 Link-1 floor verified:", res["p4_wave25_link1_floor_verified"])
