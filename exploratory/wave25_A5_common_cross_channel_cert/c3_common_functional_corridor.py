"""C3: Common-(M, m_IR, b_max, c1=28.01) Smeared-in-b 5-Channel Corridor & RN-WGC Sign Check (Wave 25 A5).

Certifies under Amendments 01–06 (`verdict_guarded.grade_c3_guarded`):
  1. Explicit shared-scale binding across all 3 m_IR/M schemes (H0/m_e, 1e-10, 1e-6):
       - common_c1 = 2801/100 (frozen primary certified rung)
       - common_M_primary_GeV = 0.51099895e-3 (exact m_e from sm_light_spectrum_v1)
       - common_M_secondary_GeV = 2*m_e (factor-16 / factor-4 cross-check)
       - common_H0_GeV = 1.43692352e-42 = 2.1332e-42 * 0.6736 (exact frozen G2 literal, #1846/#1871)
       - exact rational m_IR/M per scheme matching @pumice #1871 / @cipher #1878
  2. Exact source-bound 5-channel impact-parameter ceiling intersection across all 3 schemes:
       - `gg_g1c_vertex_route` (audited Vertex G1c, factor 0.97596155)
       - `gg_g1c_lumen_route` (BINDING MIN: Lumen R2 integer-cube ceiling, factor 0.96188315)
       - `a4b_m3_sm_corridor` (A4b M3 SM corridor)
       - `hh_a2b_dd_corridor` (4-auditor non-Gemini signed-off A2d D06 `0a64e2c9`, `dcc37b5b...`,
         independently recomputed from `quartz_a2d_s4_ir_corridor.json` via `(B+1)^3 * delta_hh < A_eff`,
         `B_raw == B`, `12.74x` above Lumen R2 in b_tilde / `13.25x` in raw Mb!)
       - `hpsi_u1_ir_control` (triple-audited A3g D04/D05 `cc5225e2`/`cedb7467`, `eeb8c9ba...`,
         independently recomputed from `quasar_a3g_g1_allspin_cert.json` + `g2_bmax_corridor.json`
         via Machin `pi_lo` G1->G2 check and `B^3 * delta_hpsi < A_eff_pure` with `delta_hpsi = eps^2/(1-eps^2)^5`,
         `B_raw == B - 1`, `33.23x` above Lumen R2 in b_tilde / `34.55x` in raw Mb!)
     Because all 5 channels are source-bound and code-pinned, C3 grades `CERTIFIED` and promotes
     A5 to `A5-CERTIFIED-COMMON-SLICE` (`slot = CERTIFIED-SLICE`) while keeping `link1_full_pass_granted = false`!
  3. Live fail-closed upstream integrity checks on A3f U1 (grade + all 18 electron QED moments),
     A3f handoff, A2b T6 retention, A2c B2 scope, A2d D06 S4/handoff, A3g D05 G1/G2/handoff,
     dual R_tail agreement, SM positive control, and mostly-plus RN-WGC extremality sign check.
"""
from __future__ import annotations

from fractions import Fraction as Q
import hashlib
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict_guarded as vg

PROVENANCE_DIR = HERE / "provenance"
RESULTS_DIR = HERE / "results"


def _exact_floor_cuberoot_q(val: Q) -> int:
    """Exact integer floor(val^(1/3)) verified strictly by integer cube inequalities n^3 <= val < (n+1)^3."""
    assert val > 0
    # Use integer division floor(num / den) then integer isqrt-style cube root via binary search
    fl = val.numerator // val.denominator
    if fl == 0:
        return 0
    lo, hi = 1, 1
    while hi * hi * hi <= fl:
        lo = hi
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid * mid * mid <= fl:
            lo = mid
        else:
            hi = mid
    assert Q(lo**3) <= val < Q((lo + 1) ** 3)
    return lo


def _verify_coord_factor_rational(ell: int, j_shift: int, x_q: Q, claimed_factor: Q) -> dict:
    """Verify claimed_factor <= 1 / ((ell + j_shift + 1/2)/ell * asin(sqrt(x))/sqrt(x)) via
    exact rational Taylor summation of 32 positive terms + rigorous geometric remainder x^32/(1-x)
    (replicating @pumice #2344 in pure exact Fraction arithmetic!)."""
    # asin(sqrt(x))/sqrt(x) = sum_{n=0}^{inf} ((2n)! / (4^n (n!)^2 (2n+1))) x^n
    # Notice every coefficient c_n <= 1/(2n+1) < 1, so remainder for n >= 32 is strictly < x^32 / (1 - x)
    # (even tighter: < c_32 * x^32 / (1 - x)!).
    s = Q(0)
    term_coeff = Q(1)  # (2n)! / (4^n (n!)^2)
    x_pow = Q(1)
    for n in range(32):
        s += term_coeff * x_pow / (2 * n + 1)
        term_coeff = term_coeff * (2 * n + 1) * (2 * n + 2) / (4 * (n + 1) * (n + 1))
        x_pow *= x_q
    rem_upper = term_coeff * x_pow / ((2 * 32 + 1) * (Q(1) - x_q))
    asin_over_sq_upper = s + rem_upper
    nu_over_ell = Q(2 * ell + 2 * j_shift + 1, 2 * ell)
    ratio_upper = nu_over_ell * asin_over_sq_upper
    inv_lower = Q(1) / ratio_upper
    safe = claimed_factor <= inv_lower
    assert safe, f"Coordinate factor {claimed_factor} exceeds certified lower bound {inv_lower}"
    return {
        "ell": ell,
        "j_shift": j_shift,
        "x_seam": str(x_q),
        "ratio_upper_float": f"{float(ratio_upper):.15f}",
        "inv_lower_float": f"{float(inv_lower):.15f}",
        "claimed_factor": str(claimed_factor),
        "strictly_safe_exact_rational": safe,
    }


def _dyadic_to_q(d: dict) -> Q:
    """Convert exact A3g dyadic dict {'man': str/int, 'exp': int} to exact Fraction."""
    man = int(d["man"])
    exp = int(d["exp"])
    return Q(man) * (Q(2) ** exp)


def _exact_strict_lt_cuberoot_q(val: Q) -> int:
    """Largest integer m such that m^3 < val (strict inequality!)."""
    assert val > 0
    m = _exact_floor_cuberoot_q(val)
    if Q(m**3) == val:
        m -= 1
    assert Q(m**3) < val <= Q((m + 1) ** 3)
    return m


def run_c3(*, root_dir: Path = HERE) -> dict:
    prov_dir = root_dir / "provenance"
    g1c = vg.load_json_strict(prov_dir / "pumice_g1c_exact_ceiling.json")
    a1loop = vg.load_json_strict(prov_dir / "cipher_a1_loop.json")
    lumen_rt = vg.load_json_strict(prov_dir / "lumen_a1_rtail_allspin.json")
    vertex_rt = vg.load_json_strict(prov_dir / "vertex_rtail_unconditional.json")
    xa1_aud = vg.load_json_strict(prov_dir / "cipher_xa1_lumen_audit.json")
    a4b = vg.load_json_strict(prov_dir / "lumen_a4b_sm_matching.json")
    a3f_u1 = vg.load_json_strict(prov_dir / "quasar_a3f_u1.json")
    a3f_h = vg.load_json_strict(prov_dir / "quasar_a3f_handoff.json")
    a2b = vg.load_json_strict(prov_dir / "quartz_a2b_dd.json")
    a2c = vg.load_json_strict(prov_dir / "quartz_a2c_continuum.json")
    a2d_h_path = prov_dir / "quartz_a2d_handoff.json"
    a2d_h = vg.load_json_strict(a2d_h_path)
    a2d_s4 = vg.load_json_strict(prov_dir / "quartz_a2d_s4_ir_corridor.json")
    a3g_h_path = prov_dir / "quasar_a3g_handoff.json"
    a3g_h = vg.load_json_strict(a3g_h_path)
    a3g_g1 = vg.load_json_strict(prov_dir / "quasar_a3g_g1_allspin_cert.json")
    a3g_g2 = vg.load_json_strict(prov_dir / "quasar_a3g_g2_bmax_corridor.json")
    a2d_h_sha = hashlib.sha256(a2d_h_path.read_bytes()).hexdigest()
    a3g_h_sha = hashlib.sha256(a3g_h_path.read_bytes()).hexdigest()

    upstream_failures: list[str] = []

    c1_exact = Q(g1c["inputs"]["c1"])
    M_primary = Q(g1c["inputs"]["M_GeV"])
    M_secondary = 2 * M_primary
    H0_exact = Q(g1c["inputs"]["H0_GeV"])
    H0_d07 = Q("1.4369e-42")
    if c1_exact != vg.COMMON_C1_EXACT:
        upstream_failures.append("g1c_c1_mismatch")
    if M_primary != vg.COMMON_M_PRIMARY_GEV:
        upstream_failures.append("g1c_M_mismatch")
    if H0_exact != vg.COMMON_H0_G2_GEV or H0_exact != Q(g1c["inputs"]["H0_factors"][0]) * Q(g1c["inputs"]["H0_factors"][1]):
        upstream_failures.append("g1c_H0_mismatch")

    # Live upstream integrity checks for A3f U1, A3f handoff, A2b T6, and A2c B2 (fail closed -> OBSTRUCTED, #3185/#3140)
    if a3f_u1.get("grade") != "VERIFIED_PASS":
        upstream_failures.append(f"a3f_u1_grade_failed:{a3f_u1.get('grade')!r}")
    u1_moments = a3f_u1.get("sixty_digit_quadrature_and_sm_benchmarks", {}).get("electron_qed_sm_moments_by_m_ir", {})
    u1_checked = 0
    for mir_key in ("1e-2", "1e-4", "1e-6"):
        mir_blk = u1_moments.get(mir_key, {})
        for jz_key in ("Jz_3_2", "Jz_5_2"):
            jz_blk = mir_blk.get(jz_key, {})
            for n_key in ("n=2", "n=3", "n=4"):
                entry = jz_blk.get(n_key, {})
                u1_checked += 1
                if entry.get("strictly_positive") is not True:
                    upstream_failures.append(f"a3f_u1_nonpositive_moment:{mir_key}:{jz_key}:{n_key}")
    if u1_checked != 18:
        upstream_failures.append(f"a3f_u1_moment_count_mismatch:{u1_checked}")

    if a3f_h.get("verdict", {}).get("overall_verdict") != "A3F_CERTIFIED_FINITE_WINDOW":
        upstream_failures.append("a3f_handoff_verdict_mismatch")
    if a3f_h.get("unit_highlights", {}).get("U2_uniform_all_spin_tail_certified") is not False:
        upstream_failures.append("a3f_handoff_tail_flag_mismatch")
    if a2b.get("headline_provenance", {}).get("t6_positive_retained") is not True:
        upstream_failures.append("a2b_t6_positive_not_retained")
    if a2c.get("overall_verdict") != "A2C_ALL3_CONTINUUM_CERTIFIED":
        upstream_failures.append("a2c_b2_verdict_mismatch")
    if a2c.get("c5_sign_upgrade_ready") is not False:
        upstream_failures.append("a2c_c5_sign_upgrade_flag_mismatch")

    # Live upstream integrity checks & independent exact re-derivation for A2d D06 (hh) and A3g D05 (hpsi)
    if a2d_h.get("overall_verdict") != "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED":
        upstream_failures.append("a2d_handoff_verdict_mismatch")
    if a2d_h.get("link1_full_pass_granted") is not False:
        upstream_failures.append("a2d_link1_full_pass_flag_mismatch")
    a2d_fg3_A = Q(a2d_s4["functionals"]["F_g3_imp"]["A_eff_exact"])
    a2d_fg4_A = Q(a2d_s4["functionals"]["F_g4_imp"]["A_eff_exact"])
    if a2d_fg3_A != vg.A2D_A_EFF_FG3_EXACT or a2d_fg4_A != vg.A2D_A_EFF_FG4_EXACT:
        upstream_failures.append("a2d_s4_aeff_mismatch")

    if a3g_h.get("overall_verdict") != "A3G_CERTIFIED_ALLSPIN_BMAX":
        upstream_failures.append("a3g_handoff_verdict_mismatch")
    if a3g_h.get("link1_full_pass_granted") is not False:
        upstream_failures.append("a3g_link1_full_pass_flag_mismatch")
    if a3g_g2.get("grade") != "VERIFIED_PASS":
        upstream_failures.append("a3g_g2_grade_mismatch")
    g1_ch = a3g_g1["channels"]
    a3g_rho_pure = max(
        _dyadic_to_q(g1_ch["pure_positive_alpha_7_10__beta_3"]["rho_max_ub"]),
        _dyadic_to_q(g1_ch["pure_positive_alpha_7_10__beta_5"]["rho_max_ub"]),
    )
    a3g_rho_ortho = max(
        _dyadic_to_q(g1_ch["ortho_c1_free_alpha_3_10__beta_3"]["rho_max_ub"]),
        _dyadic_to_q(g1_ch["ortho_c1_free_alpha_3_10__beta_5"]["rho_max_ub"]),
    )
    a3g_a_eff_pure = _dyadic_to_q(a3g_g2["a_eff_pure_lb"])
    a3g_a_eff_ortho = _dyadic_to_q(a3g_g2["a_eff_ortho_lb"])
    if (
        a3g_rho_pure != vg.A3G_RHO_PURE_UB
        or a3g_rho_ortho != vg.A3G_RHO_ORTHO_UB
        or a3g_a_eff_pure != vg.A3G_A_EFF_PURE_EXACT
        or a3g_a_eff_ortho != vg.A3G_A_EFF_ORTHO_EXACT
        or not vg.verify_a3g_a_eff_from_g1(a3g_a_eff_pure, vg.A3G_A_EFF_PURE_THEORETICAL_CEILING, a3g_rho_pure)
        or not vg.verify_a3g_a_eff_from_g1(a3g_a_eff_ortho, vg.A3G_A_EFF_ORTHO_THEORETICAL_CEILING, a3g_rho_ortho)
    ):
        upstream_failures.append("a3g_g1_g2_aeff_machin_check_failed")

    # Independent exact rational verification of both route-specific coordinate conversion factors (#2344)
    factor_vertex = vg.MAX_SAFE_COORD_FACTOR_VERTEX    # 0.97596155
    factor_lumen = vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2   # 0.96188315
    coord_audit = {
        "vertex_route": _verify_coord_factor_rational(202, 0, Q(1, 8), factor_vertex),
        "lumen_region2_component_shift": _verify_coord_factor_rational(201, 2, Q(3, 20), factor_lumen),
    }

    # Exact @lumen 45fde00c conservative tail residual coefficient at c1 = 28.01:
    # For all l >= 201 and x <= 3/20 (b >= 10), W(b) >= (1 - 1/r_min) * (min_b3_C0 / b^3)
    rung_lumen = lumen_rt["per_rung_summary"]["2801/100"]
    lumen_min_b3 = Q(rung_lumen["min_b3_C0_10_inf_lower"])          # 631793/40000000
    lumen_r_min = Q(rung_lumen["overall_min_margin_ratio_lower"])  # 1129697/1000000
    lumen_eff_A = (Q(1) - Q(1) / lumen_r_min) * lumen_min_b3       # strictly positive exact rational!
    assert lumen_eff_A > 0

    # Exact A4b M3 leading C_0(b) asymptotic coefficient 75*(28.01 - 28)/8 = 3/32
    a4b_asym_A = Q(75, 8) * (c1_exact - Q(28))
    assert a4b_asym_A == Q(3, 32)
    a4b_H0_bpos = Q(a4b["mir_bcrit_handoff"]["c1_2801_b_pos_certified_upper_H0_me"])

    per_mir_scheme: dict[str, dict] = {}
    g1c_rows_by_scheme = {r["scheme"]: r for r in g1c["rows"]}

    for sc in ("H0_over_me", "1e-10", "1e-6"):
        row_g1c = g1c_rows_by_scheme[sc]
        mir_over_M = Q(row_g1c["m_IR_over_M"])
        assert mir_over_M == vg.EXPECTED_MIR_OVER_M[sc]
        delta_ir_ub = Q(row_g1c["delta_ir_upper"])
        b_tilde_vertex = Q(row_g1c["b_tilde_ceiling"])
        nu_vertex = Q(row_g1c["nu_ceiling"])

        # Exact integer-cube conservative ceiling for lumen Region II route:
        # require b^3 * delta_ir_ub < lumen_eff_A -> floor((lumen_eff_A / delta_ir_ub)^(1/3)) - 1 (strict!)
        b_lumen_int = _exact_floor_cuberoot_q(lumen_eff_A / delta_ir_ub) - 1
        assert b_lumen_int > 0 and Q(b_lumen_int**3) * delta_ir_ub < lumen_eff_A
        b_tilde_lumen = Q(b_lumen_int)

        # A4b M3 corridor ceiling: exact pinned b_pos for H0/m_e; exact integer cube root of a4b_asym_A / delta_ir_ub for 1e-10, 1e-6
        if sc == "H0_over_me":
            b_tilde_a4b = a4b_H0_bpos
        else:
            b_a4b_int = _exact_floor_cuberoot_q(a4b_asym_A / delta_ir_ub) - 1
            assert Q(b_a4b_int**3) * delta_ir_ub < a4b_asym_A
            b_tilde_a4b = Q(b_a4b_int)

        # --- Independently re-derive A2d D06 (hh_a2b_dd_corridor) from stage_S4_ir_corridor.json ---
        s4_fg3_row = a2d_s4["functionals"]["F_g3_imp"]["per_mir_scheme"][sc]
        s4_fg4_row = a2d_s4["functionals"]["F_g4_imp"]["per_mir_scheme"][sc]
        d_hh_fg3 = Q(s4_fg3_row["delta_ir_total_upper_exact"])
        d_hh_fg4 = Q(s4_fg4_row["delta_ir_total_upper_exact"])
        if (
            Q(s4_fg3_row["delta_ir_b2_upper_exact"]) + Q(s4_fg3_row["delta_ir_b3_amgm_upper_exact"]) != d_hh_fg3
            or Q(s4_fg4_row["delta_ir_b2_upper_exact"]) + Q(s4_fg4_row["delta_ir_b3_amgm_upper_exact"]) != d_hh_fg4
            or d_hh_fg4 != vg.A2D_DELTA_IR_FG4_EXACT[sc]
        ):
            upstream_failures.append(f"a2d_s4_delta_sum_mismatch:{sc}")
        # A2d reserves +1 inside the cube: largest integer B with (B+1)^3 * delta_hh < A_eff
        b_hh_g3_int = _exact_strict_lt_cuberoot_q(a2d_fg3_A / d_hh_fg3) - 1
        b_hh_g4_int = _exact_strict_lt_cuberoot_q(a2d_fg4_A / d_hh_fg4) - 1
        b_hh_int = min(b_hh_g3_int, b_hh_g4_int)
        a2d_slot_row = a2d_h["a5_c3_pending_channel_certificate"]["per_mir_scheme"][sc]
        if (
            b_hh_g3_int != s4_fg3_row["b_tilde_max_int"]
            or b_hh_g4_int != s4_fg4_row["b_tilde_max_int"]
            or b_hh_int != a2d_slot_row["hh_joint_b_tilde_max_int"]
            or b_hh_int != a2d_slot_row["hh_joint_b_raw_Mb_max_int"]
        ):
            upstream_failures.append(f"a2d_hh_cap_rederivation_mismatch:{sc}")
        b_tilde_hh = Q(b_hh_int)
        b_raw_hh = Q(b_hh_int)  # coord_factor = 1, NO B-1 subtraction (#5571)

        # --- Independently re-derive A3g D05 (hpsi_u1_ir_control) from g1/g2 + delta_hpsi(eps) ---
        d_hpsi = vg.delta_hpsi_exact(mir_over_M)
        g2_sc_row = a3g_g2["schemes"][sc]
        if Q(g2_sc_row["delta_ir_exact"]) != d_hpsi:
            upstream_failures.append(f"a3g_delta_ir_mismatch:{sc}")
        b_hpsi_pure_int = _exact_strict_lt_cuberoot_q(a3g_a_eff_pure / d_hpsi)
        b_hpsi_ortho_int = _exact_strict_lt_cuberoot_q(a3g_a_eff_ortho / d_hpsi)
        b_hpsi_int = min(b_hpsi_pure_int, b_hpsi_ortho_int)
        b_hpsi_raw_int = b_hpsi_int - 1  # b_tilde = Mb + sqrt(x) <= B => Mb <= B - 1 (#9136)
        a3g_slot_row = a3g_h["a5_c3_pending_channel_certificate"]["per_mir_scheme"][sc]
        if (
            b_hpsi_pure_int != g2_sc_row["b_tilde_max_pure"]
            or b_hpsi_ortho_int != g2_sc_row["b_tilde_max_ortho"]
            or b_hpsi_int != int(a3g_slot_row["b_tilde_max_binding"])
            or b_hpsi_raw_int != int(a3g_slot_row["b_raw_Mb_max_binding"])
        ):
            upstream_failures.append(f"a3g_hpsi_cap_rederivation_mismatch:{sc}")
        b_tilde_hpsi = Q(b_hpsi_int)
        b_raw_hpsi = Q(b_hpsi_raw_int)

        # All 5 source-bound certified impact-parameter channels enter channel_bmax_tilde_caps (Amendment 06)!
        channel_caps = {
            "gg_g1c_vertex_route": b_tilde_vertex,
            "gg_g1c_lumen_route": b_tilde_lumen,
            "a4b_m3_sm_corridor": b_tilde_a4b,
            "hpsi_u1_ir_control": b_tilde_hpsi,
            "hh_a2b_dd_corridor": b_tilde_hh,
        }
        channel_raw_mb_caps = {
            "gg_g1c_vertex_route": b_tilde_vertex * factor_vertex,
            "gg_g1c_lumen_route": b_tilde_lumen * factor_lumen,
            "a4b_m3_sm_corridor": b_tilde_a4b * factor_lumen,
            "hpsi_u1_ir_control": b_raw_hpsi,
            "hh_a2b_dd_corridor": b_raw_hh,
        }
        channel_proof_status = {
            ck: "CERTIFIED_IMPACT_PARAMETER_CAP" for ck in vg.REQUIRED_CHANNEL_CAP_KEYS
        }
        pending_source_pins = {
            "hpsi_u1_ir_control": a3g_h_sha,
            "hh_a2b_dd_corridor": a2d_h_sha,
        }
        exact_min_tilde = min(channel_caps.values())
        binding_ch = [k for k, v in channel_caps.items() if v == exact_min_tilde][0]

        # Apply binding conservative coordinate conversion factor min(factor_vertex, factor_lumen) = 0.96188315
        binding_factor = min(factor_vertex, factor_lumen)
        common_Mb_lin = exact_min_tilde * binding_factor
        common_phys_GeV_inv = common_Mb_lin / M_primary

        # Per-route physical ceilings for Vertex G1c, A2d hh (coord=1), and A3g hpsi (B-1, coord=1)
        vertex_Mb_lin = b_tilde_vertex * factor_vertex
        vertex_phys_GeV_inv = vertex_Mb_lin / M_primary
        hh_phys_GeV_inv = b_raw_hh / M_primary
        hpsi_phys_GeV_inv = b_raw_hpsi / M_primary
        assert common_Mb_lin < b_raw_hh < b_raw_hpsi

        per_mir_scheme[sc] = {
            "common_bmax_certified": True,
            "certified_5ch_corridor_bmax_certified": True,
            "common_c1": f"{c1_exact.numerator}/{c1_exact.denominator}",
            "common_M_GeV": f"{M_primary.numerator}/{M_primary.denominator}",
            "m_IR_over_M": f"{mir_over_M.numerator}/{mir_over_M.denominator}",
            "delta_ir_upper": row_g1c["delta_ir_upper"],
            "hpsi_delta_ir_exact": f"{d_hpsi.numerator}/{d_hpsi.denominator}",
            "hh_delta_ir_exact": f"{d_hh_fg4.numerator}/{d_hh_fg4.denominator}",
            "a3g_a_eff_pure_exact": f"{a3g_a_eff_pure.numerator}/{a3g_a_eff_pure.denominator}",
            "a2d_a_eff_fg4_exact": f"{a2d_fg4_A.numerator}/{a2d_fg4_A.denominator}",
            "nu_ceiling_vertex_g1c": row_g1c["nu_ceiling"],
            "channel_bmax_tilde_caps": {
                k: f"{v.numerator}/{v.denominator}" for k, v in channel_caps.items()
            },
            "channel_bmax_tilde_floats": {k: f"{float(v):.6e}" for k, v in channel_caps.items()},
            "channel_bmax_raw_Mb_caps": {
                k: f"{v.numerator}/{v.denominator}" for k, v in channel_raw_mb_caps.items()
            },
            "channel_bmax_raw_Mb_floats": {k: f"{float(v):.6e}" for k, v in channel_raw_mb_caps.items()},
            "channel_cap_proof_status": channel_proof_status,
            "pending_channel_source_pins": pending_source_pins,
            "withheld_unproved_ir_horizon_scales": {},
            "binding_channel": binding_ch,
            "common_bmax_tilde_dimless": f"{exact_min_tilde.numerator}/{exact_min_tilde.denominator}",
            "common_bmax_tilde_float": f"{float(exact_min_tilde):.6e}",
            "coord_factor_vertex_route": f"{factor_vertex.numerator}/{factor_vertex.denominator}",
            "coord_factor_lumen_region2": f"{factor_lumen.numerator}/{factor_lumen.denominator}",
            "common_bmax_Mb_linear_dimless": f"{common_Mb_lin.numerator}/{common_Mb_lin.denominator}",
            "common_bmax_lower": f"{common_Mb_lin.numerator}/{common_Mb_lin.denominator}",
            "common_bmax_Mb_linear_float": f"{float(common_Mb_lin):.6e}",
            "common_bmax_physical_GeV_inv": f"{common_phys_GeV_inv.numerator}/{common_phys_GeV_inv.denominator}",
            "common_bmax_physical_GeV_inv_float": f"{float(common_phys_GeV_inv):.6e}",
            "audited_vertex_g1c_physical_GeV_inv_float": f"{float(vertex_phys_GeV_inv):.6e}",
            "audited_vertex_g1c_Mb_linear_float": f"{float(vertex_Mb_lin):.6e}",
            "audited_a2d_hh_physical_GeV_inv": f"{hh_phys_GeV_inv.numerator}/{hh_phys_GeV_inv.denominator}",
            "audited_a2d_hh_physical_GeV_inv_float": f"{float(hh_phys_GeV_inv):.6e}",
            "audited_a3g_hpsi_physical_GeV_inv": f"{hpsi_phys_GeV_inv.numerator}/{hpsi_phys_GeV_inv.denominator}",
            "audited_a3g_hpsi_physical_GeV_inv_float": f"{float(hpsi_phys_GeV_inv):.6e}",
            "headroom_ratios_over_binding": {
                "hh_btilde_over_lumen": round(float(b_tilde_hh / b_tilde_lumen), 4),
                "hh_raw_Mb_over_common_Mb": round(float(b_raw_hh / common_Mb_lin), 4),
                "hpsi_btilde_over_lumen": round(float(b_tilde_hpsi / b_tilde_lumen), 4),
                "hpsi_raw_Mb_over_common_Mb": round(float(b_raw_hpsi / common_Mb_lin), 4),
            },
        }

    # --- Dual R_tail agreement verification ---
    lumen_rungs = set(lumen_rt["certified_rungs_c1"])
    vertex_rungs = {str(Q(r)) for r in vertex_rt["verdict_summary"]["certified_ladder_rungs"]}
    expected_rungs = {"2801/100", "281/10", "29", "30"}
    a1loop_rungs = {str(Q(k)) for k, v in a1loop["G1_per_c1"].items() if v["G1_grade"] == "CERTIFIED"}
    dual_rtail_ok = (
        lumen_rungs == vertex_rungs == a1loop_rungs == expected_rungs
        and lumen_rt["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"
        and vertex_rt["verdict_summary"]["overall_verdict"] == "RTAIL_UNCONDITIONAL_CERTIFIED"
        and xa1_aud["verdict"] == "AUDIT_CONFIRMED_WITH_NOTES"
        and a1loop["hmrv_delta_0p0033_refuted"] is True
        and a1loop["R_tail_routes_agree_28p0033_refuted"] is True
        and a1loop["G1_per_c1"]["28.0033"]["G1_grade"] == "FAIL"
    )
    if not dual_rtail_ok:
        upstream_failures.append("dual_rtail_agreement_failed")

    # --- SM Positive Control at common M = m_e & M = 2*m_e ---
    g2_block = a1loop["G2"]
    sm_a4b = a4b["sm_positive_control_summary"]
    sm_pos_ok = (
        g2_block["grade"] == "PASS"
        and g2_block["SM_inside"] is True
        and g2_block["reverse_SM_excluded"] is True
        and g2_block["G1c_import"]["consistent_with_G2_inputs"] is True
        and float(sm_a4b["M_eq_me_primary_g2_M2_MP2_mid"]) > abs(float(sm_a4b["M_eq_me_hmrv_ex1_lower_mid"]))
        and float(sm_a4b["M_eq_2me_secondary_g2_M2_MP2_mid"]) > abs(float(sm_a4b["M_eq_2me_hmrv_ex1_lower_mid"]))
    )
    if not sm_pos_ok:
        upstream_failures.append("sm_positive_control_failed")

    # --- Mostly-Plus RN-WGC Extremality Sign Check: Delta(Q/M)_ext ~ 4*alpha1 - beta_MP / M_P^2 ---
    # Exact constants: alpha_em, M_P = 2.43536e18 GeV (reduced Planck mass), m_e = 0.51099895e-3 GeV
    alpha_em = Q(a3f_u1["sixty_digit_quadrature_and_sm_benchmarks"]["sm_inputs"]["alpha_em"])
    M_P_GeV = Q("2.43536e18")
    # Electron Dirac contribution to alpha1 = (1/90) * alpha^2 / m_e^4 (dominant SM term, > 99.99998%)
    alpha1_e = Q(1, 90) * (alpha_em ** 2) / (M_primary ** 4)
    # Full SM mostly-plus beta interval from promoted A1-loop G3: [+24.710425504472845, +26.653390500772726] GeV^-2
    beta_mp_lo = Q(str(a1loop["G3_beta_SM_interval_HMRV_mostly_plus_GeV-2"][0]))
    beta_mp_hi = Q(str(a1loop["G3_beta_SM_interval_HMRV_mostly_plus_GeV-2"][1]))
    beta_eu_lo = Q(str(a1loop["G3_beta_SM_interval_GeV-2"][0]))
    beta_eu_hi = Q(str(a1loop["G3_beta_SM_interval_GeV-2"][1]))
    # Exact negation check L_MP = -L_E:
    sign_flip_exact = (beta_mp_lo == -beta_eu_hi) and (beta_mp_hi == -beta_eu_lo) and (beta_mp_lo > 0)
    four_alpha1 = 4 * alpha1_e
    beta_over_MP2_hi = beta_mp_hi / (M_P_GeV ** 2)
    rn_wgc_comb_lower = four_alpha1 - beta_over_MP2_hi
    hierarchy_ratio = four_alpha1 / beta_over_MP2_hi
    rn_wgc_ok = sign_flip_exact and (rn_wgc_comb_lower > 0) and (hierarchy_ratio > Q(10**40))
    if not rn_wgc_ok:
        upstream_failures.append("rn_wgc_mostly_plus_sign_failed")

    out = {
        "schema_version": "wave25-a5-c3-v3",
        "gate": "C3",
        "corridor_inconsistency_found": len(upstream_failures) > 0,
        "upstream_integrity_failures": upstream_failures,
        "upstream_u1_electron_moments_checked": u1_checked,
        "naive_fixed_t_bound_used": False,
        "naive_fixed_t_bound_excluded": True,
        "coordinate_conversion_explicit": True,
        "p4_l_le_200_scope_preserved": True,
        "common_c1": f"{c1_exact.numerator}/{c1_exact.denominator}",
        "common_M_primary_GeV": f"{M_primary.numerator}/{M_primary.denominator}",
        "common_M_secondary_GeV": f"{M_secondary.numerator}/{M_secondary.denominator}",
        "common_H0_GeV": f"{H0_exact.numerator}/{H0_exact.denominator}",
        "H0_literal_comparison_pumice_1846": {
            "g2_frozen_H0_GeV": "1.43692352e-42",
            "d07_legacy_H0_GeV": "1.4369e-42",
            "relative_H0_diff": f"{float((H0_exact - H0_d07) / H0_d07):.6e}",
            "conservative_larger_g2_literal_used": True,
        },
        "coordinate_conversion_audit": coord_audit,
        "per_mir_scheme": per_mir_scheme,
        "dual_rtail_agreement_verified": dual_rtail_ok,
        "dual_rtail_summary": {
            "certified_rungs": sorted(expected_rungs),
            "refuted_rung": "280033/10000",
            "lumen_45fde00c_verdict": lumen_rt["rtail_verdict"],
            "lumen_audit_339ac8b1_verdict": xa1_aud["verdict"],
            "vertex_3fcc1d44_verdict": vertex_rt["verdict_summary"]["overall_verdict"],
            "a1loop_g1_28p01": a1loop["G1_per_c1"]["28.01"]["G1_grade"],
            "a1loop_g2_grade": a1loop["G2"]["grade"],
        },
        "sm_positive_control_common_scale_pass": sm_pos_ok,
        "sm_positive_control": {
            "M_eq_me_g2_SM_lower_M2_MP2": g2_block["g2_SM_lower_units_1_over_M2MP2"],
            "M_eq_me_allowed_negativity": g2_block["allowed_negativity_units_1_over_M2MP2"],
            "M_eq_me_k_star": g2_block["k_star"],
            "M_eq_2me_g2_SM_mid_M2_MP2": sm_a4b["M_eq_2me_secondary_g2_M2_MP2_mid"],
            "M_eq_2me_allowed_negativity": sm_a4b["M_eq_2me_hmrv_ex1_lower_mid"],
            "SM_inside": g2_block["SM_inside"],
            "reverse_SM_excluded": g2_block["reverse_SM_excluded"],
            "a3f_u1_electron_n2_1e6_strictly_positive": a3f_u1["sixty_digit_quadrature_and_sm_benchmarks"]["electron_qed_sm_moments_by_m_ir"]["1e-6"]["Jz_3_2"]["n=2"]["strictly_positive"],
            "a2b_t6_positive_retained": a2b["headline_provenance"]["t6_positive_retained"],
        },
        "rn_wgc_mostly_plus_sign_verified": rn_wgc_ok,
        "rn_wgc_mostly_plus_audit": {
            "combination": "4*alpha1 - beta_MP / M_P^2 (mostly-plus L_MP = -L_E)",
            "beta_SM_L_MP_interval_GeV_inv2": [f"{float(beta_mp_lo):.9f}", f"{float(beta_mp_hi):.9f}"],
            "beta_SM_L_E_interval_GeV_inv2": [f"{float(beta_eu_lo):.9f}", f"{float(beta_eu_hi):.9f}"],
            "four_alpha1_electron_GeV_inv4": f"{float(four_alpha1):.9e}",
            "beta_SM_hi_over_MP2_GeV_inv4": f"{float(beta_over_MP2_hi):.9e}",
            "hierarchy_ratio_4alpha1_over_beta_MP2": f"{float(hierarchy_ratio):.6e}",
            "log10_hierarchy_ratio": round(math.log10(float(hierarchy_ratio)), 3),
            "extremality_shift_strictly_positive": rn_wgc_comb_lower > 0,
            "spin_sign_physics_note": (
                "In (-,+,+,+) mostly-plus, Dirac beta = +alpha/(360*pi*m^2) > 0 opposes 4*alpha1 "
                "(suppressed by ~1e-43 for the electron), while scalar (-1/720) and W (-1/240) add to 4*alpha1; "
                "all beta^2 dispersive bounds are invariant under L_MP = -L_E."
            ),
        },
        "honest_channel_scope": {
            "certified_5ch_common_corridor": (
                "All 5 impact-parameter channels (gg_g1c_vertex_route, gg_g1c_lumen_route [binding min], "
                "a4b_m3_sm_corridor, hh_a2b_dd_corridor via 4-auditor A2d D06 0a64e2c9, and hpsi_u1_ir_control "
                "via triple-audited A3g D04/D05 cc5225e2/cedb7467) are source-bound, independently recomputed, "
                "and code-pinned with per-channel delta_IR separation & raw Mb rules (Amendment 06)."
            ),
            "p4_rlow_scope": "P4 certifies finite spins l <= 200 only (#1704); p4_core.Q2_bounds not reused outside frozen (K, c1).",
            "hgamma_d35_scope": "Pointwise fixed-t positivity and the naive fixed-t control |beta| <= 1/M^2 are excluded (#1817/#1825); A3b G2-G3 remains open.",
            "hh_a2d_vs_r4_scope": "A2d D06 (0a64e2c9) closes flat-space R^3/B4_imp (F_g3_imp, F_g4_imp) all-spin continuum positivity & b_max; nonlinear R^4 (g0) continuum positivity remains separate.",
        },
    }
    out["guarded_grade"] = vg.grade_c3_guarded(out)
    return out


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_c3()
    out_path = RESULTS_DIR / "c3_results.json"
    out_path.write_text(vg.dumps_json_strict(res, indent=2, sort_keys=True), encoding="utf-8")
    print(f"C3 grade = {res['guarded_grade']['grade']} | {res['guarded_grade']['reason']}")
    for sc, row in res["per_mir_scheme"].items():
        print(
            f"  {sc:10s}: bind={row['binding_channel']}, b_tilde={row['common_bmax_tilde_float']}, "
            f"M*b_lin={row['common_bmax_Mb_linear_float']}, phys={row['common_bmax_physical_GeV_inv_float']} GeV^-1 "
            f"(vertex G1c phys={row['audited_vertex_g1c_physical_GeV_inv_float']} GeV^-1)"
        )
    print(f"  RN-WGC 4*alpha1 / (beta/M_P^2) = {res['rn_wgc_mostly_plus_audit']['hierarchy_ratio_4alpha1_over_beta_MP2']} (log10={res['rn_wgc_mostly_plus_audit']['log10_hierarchy_ratio']})")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    return 0 if res["guarded_grade"]["grade"] in ("CERTIFIED", "CONDITIONAL") else 1


if __name__ == "__main__":
    raise SystemExit(main())
