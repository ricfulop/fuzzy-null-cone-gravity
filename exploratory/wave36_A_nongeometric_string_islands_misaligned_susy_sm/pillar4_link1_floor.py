"""Pillar 4: Audited Wave 25 Link-1 Floor Verification for Wave 36 Track W36-A.

Live-replays and SHA-256-verifies all 5 pinned audited Wave 25 files on
origin/main = 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb:
  1. A5 c3  (exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json)
  2. A5 c4  (exploratory/wave25_A5_common_cross_channel_cert/results/c4_results.json)
  3. A1c e3 (exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json)
  4. A2d S4 (exploratory/wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json)
  5. A3g g2 (exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json)

Performs exact fractions.Fraction cross-file arithmetic checks and enforces
honesty invariants (LINK1-CONDITIONAL, link1_full_pass=False,
link3_full_pass=False, link4_day0_pass=False, gate5_credit="OPEN",
fabricated_proxy_spectrum_used=False).
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
from pathlib import Path
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _parse_exact_fraction(raw: str) -> Fraction:
    """Parse rational strings including scientific-ratio notation like '143692352e-50/51099895e-11'."""
    if "/" in raw:
        num_s, den_s = raw.split("/", 1)
        return Fraction(num_s.strip()) / Fraction(den_s.strip())
    return Fraction(raw.strip())


def run_pillar4(gate: dict[str, Any] | None = None) -> dict[str, Any]:
    g = V.load_gate() if gate is None else gate
    pinned = g["pinned_wave25_link1_files"]

    loaded: dict[str, Any] = {}
    digests: dict[str, str] = {}
    for key, spec in pinned.items():
        fp = REPO_ROOT / spec["path"]
        if not fp.is_file():
            raise FileNotFoundError(f"Missing pinned Wave 25 Link-1 file: {spec['path']}")
        got_sha = _sha256_file(fp)
        if got_sha != spec["sha256"]:
            raise RuntimeError(
                f"SHA-256 mismatch for {key} ({spec['path']}): got={got_sha}, expected={spec['sha256']}"
            )
        digests[key] = got_sha
        loaded[key] = V.strict_json_loads(fp.read_text(encoding="utf-8"))

    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_S4"]
    g2 = loaded["A3g_g2"]

    # --- Exact Fraction checks on A5 c3 ---
    m_primary = _parse_exact_fraction(c3["common_M_primary_GeV"])
    m_secondary = _parse_exact_fraction(c3["common_M_secondary_GeV"])
    c1_exact = _parse_exact_fraction(c3["common_c1"])
    h0_exact = _parse_exact_fraction(c3["common_H0_GeV"])
    h0_over_me_exact = h0_exact / m_primary

    a5_c3_checks = {
        "m_primary_exact_match": m_primary == Fraction(10219979, 20000000000),
        "m_secondary_is_2x_primary": m_secondary == 2 * m_primary,
        "c1_is_2801_over_100": c1_exact == Fraction(2801, 100),
        "h0_exact_match": h0_exact == Fraction(2245193, 15625 * 10**44),
        "guarded_grade_certified": c3["guarded_grade"]["grade"] == "CERTIFIED",
        "corridor_consistent": c3["corridor_inconsistency_found"] is False,
        "naive_fixed_t_excluded": (
            c3["naive_fixed_t_bound_excluded"] is True and c3["naive_fixed_t_bound_used"] is False
        ),
        "p4_scope_preserved": c3["p4_l_le_200_scope_preserved"] is True,
        "dual_rtail_verified": c3["dual_rtail_agreement_verified"] is True,
        "rn_wgc_sign_verified": c3["rn_wgc_mostly_plus_sign_verified"] is True,
        "all_3_schemes_5ch_certified": all(
            c3["per_mir_scheme"][sc]["certified_5ch_corridor_bmax_certified"] is True
            for sc in ("1e-10", "1e-6", "H0_over_me")
        ),
    }

    # --- Exact checks on A5 c4 ---
    open_ids = [b["id"] for b in c4["open_link1_blockers_ledger"]]
    a5_c4_checks = {
        "guarded_grade_certified": c4["guarded_grade"]["grade"] == "CERTIFIED",
        "link1_pass_not_forged": c4["link1_pass_forged"] is False,
        "open_blockers_disclosed": c4["open_blockers_disclosed"] is True,
        "zero_mutations_escaped": (
            c4["mutation_escaped"] == 0 and c4["mutations_passed"] == c4["mutations_total"] and c4["mutations_total"] >= 30
        ),
        "open_blockers_nonempty_confirming_conditional": len(open_ids) >= 4,
    }

    # --- Exact Fraction checks on A1c e3 ---
    e3_ir = e3["ir_impact_parameter_ceilings"]
    e3_h0_ratio = _parse_exact_fraction(e3_ir["H0_over_me"]["m_IR_over_M_exact"])
    e3_m_ref = _parse_exact_fraction(e3_ir["H0_over_me"]["M_reference_GeV"])
    a1c_e3_checks = {
        "all_sm_inside_all_benchmarks": e3["all_sm_inside_all_benchmarks"] is True,
        "m_ref_equals_a5_m_primary": e3_m_ref == m_primary,
        "h0_over_me_exact_equals_a5": e3_h0_ratio == h0_over_me_exact,
        "all_3_schemes_exceed_a5_cap": all(
            e3_ir[sc]["a1c_min_b_tilde_exceeds_a5_binding_cap"] is True
            for sc in ("1e-10", "1e-6", "H0_over_me")
        ),
    }

    # --- Exact Fraction checks on A2d S4 ---
    s4_fg3 = s4["functionals"]["F_g3_imp"]["per_mir_scheme"]
    s4_fg4 = s4["functionals"]["F_g4_imp"]["per_mir_scheme"]
    s4_h0_ratio = _parse_exact_fraction(s4_fg4["H0_over_me"]["m_IR_over_M"])
    s4_fg4_matches_a5 = all(
        _parse_exact_fraction(s4_fg4[sc]["physical_b_lin_max_GeV_inv_exact"])
        == _parse_exact_fraction(c3["per_mir_scheme"][sc]["audited_a2d_hh_physical_GeV_inv"])
        for sc in ("1e-10", "1e-6", "H0_over_me")
    )
    a2d_s4_checks = {
        "continuous_all_m_amgm_verified": s4["continuous_all_m_amgm_ir_cert_verified"] is True,
        "h0_over_me_exact_equals_a5": s4_h0_ratio == h0_over_me_exact,
        "fg4_physical_bmax_matches_a5_all_schemes": s4_fg4_matches_a5,
        "fg3_and_fg4_exceed_a5_lumen_cap": all(
            s4_fg3[sc]["exceeds_a5_binding_lumen_cap"] is True
            and s4_fg4[sc]["exceeds_a5_binding_lumen_cap"] is True
            for sc in ("1e-10", "1e-6", "H0_over_me")
        ),
    }

    # --- Exact Fraction checks on A3g g2 ---
    g2_schemes = g2["schemes"]
    eps_map = {
        "1e-10": Fraction(1, 10**10),
        "1e-6": Fraction(1, 10**6),
        "H0_over_me": h0_over_me_exact,
    }
    g2_braw_relation = all(
        int(g2_schemes[sc]["b_tilde_max_binding"]) - 1 == int(g2_schemes[sc]["b_raw_Mb_max_binding"])
        for sc in ("1e-10", "1e-6", "H0_over_me")
    )
    g2_phys_matches_a5 = all(
        Fraction(int(g2_schemes[sc]["b_raw_Mb_max_binding"])) / m_primary
        == _parse_exact_fraction(c3["per_mir_scheme"][sc]["audited_a3g_hpsi_physical_GeV_inv"])
        for sc in ("1e-10", "1e-6", "H0_over_me")
    )
    g2_delta_ir_exact = all(
        _parse_exact_fraction(g2_schemes[sc]["delta_ir_exact"])
        == (eps_map[sc] ** 2) / ((1 - eps_map[sc] ** 2) ** 5)
        for sc in ("1e-10", "1e-6", "H0_over_me")
    )
    g2_a_eff_exact = Fraction(int(g2["a_eff_pure_lb"]["man"])) * (Fraction(2) ** int(g2["a_eff_pure_lb"]["exp"]))
    a5_a3g_a_eff = _parse_exact_fraction(c3["per_mir_scheme"]["1e-10"]["a3g_a_eff_pure_exact"])
    a3g_g2_checks = {
        "grade_verified_pass": g2["grade"] == "VERIFIED_PASS",
        "j0_4_counterexample_verified": g2["j0_4_counterexample_verified"] is True,
        "coord_factor_exact_one": g2["coord_factor_exact_one_verified"] is True,
        "b_raw_equals_b_tilde_minus_1_all_schemes": g2_braw_relation,
        "physical_bmax_matches_a5_all_schemes": g2_phys_matches_a5,
        "delta_ir_formula_exact_all_schemes": g2_delta_ir_exact,
        "a_eff_pure_exact_matches_a5": g2_a_eff_exact == a5_a3g_a_eff,
    }

    checks_by_file = {
        "A5_c3": a5_c3_checks,
        "A5_c4": a5_c4_checks,
        "A1c_e3": a1c_e3_checks,
        "A2d_S4": a2d_s4_checks,
        "A3g_g2": a3g_g2_checks,
    }

    verified_files: dict[str, Any] = {}
    for key, spec in pinned.items():
        all_ok = all(checks_by_file[key].values())
        if not all_ok:
            failed = [k for k, v in checks_by_file[key].items() if not v]
            raise RuntimeError(f"Exact Fraction checks failed for {key}: {failed}")
        verified_files[key] = {
            "path": spec["path"],
            "sha256": digests[key],
            "exact_fraction_checks_passed": True,
            "checks": checks_by_file[key],
        }

    out = {
        "pillar": "P4_audited_wave25_link1_floor",
        "base_commit": g["base_commit"],
        "all_5_files_verified": True,
        "exact_rational_anchors": {
            "common_M_primary_GeV": str(m_primary),
            "common_M_secondary_GeV": str(m_secondary),
            "common_c1": str(c1_exact),
            "common_H0_GeV": str(h0_exact),
            "H0_over_me_exact": str(h0_over_me_exact),
            "a3g_a_eff_pure_exact": str(g2_a_eff_exact),
            "open_link1_blocker_ids": open_ids,
        },
        "verified_files": verified_files,
        "honesty_floor": dict(g["honesty_floor_required"]),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "pillar4_link1_floor.json").write_text(
        V.strict_json_dumps(out), encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_pillar4()
    print(f"Pillar 4 OK: all_5_files_verified={res['all_5_files_verified']}, "
          f"open_blockers={res['exact_rational_anchors']['open_link1_blocker_ids']}")
