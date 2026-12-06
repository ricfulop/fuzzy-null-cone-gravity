"""Master computation pipeline for Wave 25 Lane B8d-KS106-Kahler-ExtCone (Probes M1..M4).

Executes cleanly in zero-slot local mode ($0 remote spend, 0 tracked runs):
  - M1: 9/9 pin verification + strict rc==1 quarantine + exact 80-digit chi=+204 BBHL no-go
        + GL(4,Z) automorphism & R19/R30 non-transport audit (@nickel #9077/#9093)
        + independent R19 & R30 105-modulus intersection rings, regularity, S=P^2 decoupling,
        + 82 E3 = 63 K3-disjoint + 19 K3-intersecting genus-0 Newton curve audit (@voxel #9068, @krypton #9091).
  - M2: All-10/10 B1c high-L strong primal-dual linear-equivalence LP (M2a)
        + exact-Fraction dilated stretched tips & globally concave damped-Newton KKT alignment (M2b).
  - M3: Triangulation-independent Pfaffian-hierarchy lower bound + exact-Fraction stretched Farkas
        + strong primal-dual homogeneous max_t_ratio bounds + certified K_ext bistellar flop walks.
  - M4: Pinned 105-modulus chamber export (38-field B8d->B8b contract) + live 105x105 real Kahler metric
        (tree & negative-xi BBHL chi=+204) + same-frame string/Einstein physical scale envelope across
        all 6 B1c KS_106_4_17 HKTY multishell finalist pairs.
"""

from __future__ import annotations

import math
import time
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

from pin_loader import LANE_DIR, sha256_file, strict_json_dumps, verify_and_load_all_pins
from probe_m2a_lin_equiv import run_probe_m2a
import toric_kahler_106 as tk


def _compute_80digit_bbhl_ks106() -> dict[str, Any]:
    """Exact 80-digit mpmath BBHL alpha'^3 constant for KS_106_4_17 (h11=106, h21=4, chi=+204)."""
    mp.mp.dps = 80
    chi = mp.mpf(204)
    zeta3 = mp.zeta(3)
    xi = -chi * zeta3 / (2 * (2 * mp.pi) ** 3)
    v_s_min_0p05 = abs(xi) / mp.mpf("0.1")  # |xi| / (2 V_s) <= 0.05  <=>  V_s >= |xi| / 0.1
    ws_exp = mp.exp(-2 * mp.pi)
    return {
        "h11": 106,
        "h21": 4,
        "chi": 204,
        "working_precision_dps": 80,
        "zeta3_60d": mp.nstr(zeta3, 60),
        "xi_bbhl_60d": mp.nstr(xi, 60),
        "xi_bbhl_float": float(xi),
        "xi_bbhl_strictly_negative": bool(xi < 0),
        "standard_lvs_topologically_obstructed": bool(xi < 0),
        "V_s_min_for_eps_bbhl_0p05_60d": mp.nstr(v_s_min_0p05, 60),
        "V_s_min_for_eps_bbhl_0p05_float": float(v_s_min_0p05),
        "worldsheet_exp_neg_2pi_at_vC_1_60d": mp.nstr(ws_exp, 60),
        "worldsheet_exp_neg_2pi_at_vC_1_float": float(ws_exp),
    }


def _build_b1c_witness_scale_envelope(
    b1c_results: dict[str, Any],
    b8c_c3: dict[str, Any],
    bbhl: dict[str, Any],
    ks106_r_star_minus_1_q: Fraction,
) -> list[dict[str, Any]]:
    """Build exact same-frame physical scale table across all 6 unique B1c KS_106_4_17 finalist pairs."""
    fins = b1c_results["P3_ks106_4_17_exact_hkty_gv"]["lp_complete_multishell_finalists"]
    # Also cross-check B8c C3 conditional rows (40-digit V_E_min)
    c3_by_idx = {
        int(row["witness_index"]): row
        for row in b8c_c3["expects_from_B8c_ks106_17_conditional"]
    }

    # Group swap-twin pairs: (4,5), (14,15), (30,31), (64,65), (72,73), (96,97)
    pairs = [(72, 73), (14, 15), (4, 5), (64, 65), (30, 31), (96, 97)]
    fin_by_idx = {int(f["witness_index"]): f for f in fins}
    xi_f = float(bbhl["xi_bbhl_float"])

    out: list[dict[str, Any]] = []
    for w_rep, w_twin in pairs:
        f = fin_by_idx[w_rep]
        c3 = c3_by_idx[w_rep]
        # Prefer exact multi-shell c3 g_s and W0_abs_dkm (which incorporate Li_2 multi-shell refinement from B1c)
        g_s = float(c3["g_s"])
        w0 = float(c3["W0_abs_dkm"])
        tau_e3_E = math.log(1.0 / w0) / (2.0 * math.pi)
        tau_so8_E = 6.0 * tau_e3_E
        tau_e3_s = g_s * tau_e3_E
        tau_so8_s = g_s * tau_so8_E
        xi_hat = xi_f / (g_s ** 1.5)
        v_e_min = abs(xi_hat) / 0.1
        # Verify exact agreement with B8c C3 V_min_for_alpha_prime_0p05
        c3_v_e_min = float(c3["V_min_for_alpha_prime_0p05"])
        if abs(v_e_min - c3_v_e_min) > 1e-7 * c3_v_e_min:
            raise RuntimeError(
                f"BBHL V_E_min mismatch vs B8c C3 on w[{w_rep}]: {v_e_min} vs {c3_v_e_min}"
            )
        # Triangulation-independent Pfaffian hierarchy lower bound at tau_min_E = tau_e3_E:
        # Delta(tau/N)_E >= (R* - 1) * tau_e3_E derived live from certified M2a R*
        min_pfaffian_log10 = (2.0 * math.pi * float(ks106_r_star_minus_1_q) * tau_e3_E) / math.log(10.0)
        out.append(
            {
                "witness_pair": [w_rep, w_twin],
                "representative_witness_index": w_rep,
                "swap_twin_witness_index": w_twin,
                "M_rep": [int(x) for x in f["M"]],
                "K_pub_rep": [int(x) for x in f["K_pub"]],
                "Q_PFV": str(f["Q_PFV"]),
                "case_i_headroom": str(f["case_I_su7_so3_headroom"]),
                "all_even_both": bool(f["all_even_both"]),
                "g_s": g_s,
                "W0_abs_dkm": w0,
                "tau_e3_einstein": tau_e3_E,
                "tau_so8_einstein": tau_so8_E,
                "tau_e3_string": tau_e3_s,
                "tau_so8_string": tau_so8_s,
                "xi_hat_einstein": xi_hat,
                "V_E_min_for_eps_bbhl_0p05": v_e_min,
                "V_s_min_for_eps_bbhl_0p05": float(bbhl["V_s_min_for_eps_bbhl_0p05_float"]),
                "b8c_c3_V_E_min_match_ok": True,
                "min_pfaffian_hierarchy_log10_at_tau_e3_E": min_pfaffian_log10,
            }
        )
    return out


def _evaluate_same_frame_scales_on_tip(
    tip: dict[str, Any],
    geom: dict[str, Any],
    witness_table: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute exact same-frame string/Einstein curve & volume scalings on a stretched tip across all 6 witness pairs.

    In string frame: tau_s(lambda_s * t_tip) = lambda_s^2 * tau_tip_s, V_s = lambda_s^3 * V_tip_s,
    V_E = V_s / g_s^{3/2}, and min Mori curve volume v_{C,s,min} = lambda_s * min(W t_tip) = lambda_s.
    """
    t_tip = np.array(tip["t_tip"], dtype=float)
    v_tip_s = float(tip["V_tip"])
    tau_e3_min_s = float(tip["tau_e3_range"][0])
    tau_e3_max_s = float(tip["tau_e3_range"][1])
    tau_so8_min_s = float(tip["tau_so8_range"][0])
    tau_so8_max_s = float(tip["tau_so8_range"][1])
    n_bulk = len(geom["bulk_rays"])

    rows: dict[str, Any] = {}
    for w in witness_table:
        w_key = f"w{w['representative_witness_index']}"
        g_s = float(w["g_s"])
        tau_e3_s_target = float(w["tau_e3_string"])
        xi_hat = float(w["xi_hat_einstein"])

        # Same-frame lambda_s matching smallest E3 divisor or largest E3 divisor to target tau_e3_s
        lam_min_e3 = math.sqrt(tau_e3_s_target / tau_e3_min_s)
        lam_max_e3 = math.sqrt(tau_e3_s_target / tau_e3_max_s)

        v_s_at_lam_min = (lam_min_e3 ** 3) * v_tip_s
        v_E_at_lam_min = v_s_at_lam_min / (g_s ** 1.5)
        eps_bbhl_at_lam_min = abs(xi_hat) / (2.0 * v_E_at_lam_min)

        v_E_at_unscaled_tip = v_tip_s / (g_s ** 1.5)
        eps_bbhl_at_unscaled_tip = abs(xi_hat) / (2.0 * v_E_at_unscaled_tip)

        row: dict[str, Any] = {
            "witness_pair": w["witness_pair"],
            "all_even_both": w["all_even_both"],
            "g_s": g_s,
            "W0_abs_dkm": w["W0_abs_dkm"],
            "tau_e3_einstein_target": w["tau_e3_einstein"],
            "tau_e3_string_target": tau_e3_s_target,
            "unscaled_tip_V_s": v_tip_s,
            "unscaled_tip_V_E": v_E_at_unscaled_tip,
            "unscaled_tip_eps_bbhl": eps_bbhl_at_unscaled_tip,
            "unscaled_tip_clears_bbhl_0p05": bool(eps_bbhl_at_unscaled_tip <= 0.05),
            "same_frame_lambda_s_match_min_e3": lam_min_e3,
            "same_frame_lambda_s_match_max_e3": lam_max_e3,
            "rescaled_min_e3_V_s": v_s_at_lam_min,
            "rescaled_min_e3_V_E": v_E_at_lam_min,
            "rescaled_min_e3_eps_bbhl": eps_bbhl_at_lam_min,
            "rescaled_min_e3_clears_bbhl_0p05": bool(eps_bbhl_at_lam_min <= 0.05),
            "rescaled_min_e3_min_curve_vol_s": lam_min_e3,
            "rescaled_min_e3_stretched_vC_ge_1": bool(lam_min_e3 >= 1.0),
            "rescaled_min_e3_worldsheet_exp": math.exp(-2.0 * math.pi * lam_min_e3),
        }

        # Live 105x105 real Kahler metric at rescaled KKLT scale (Einstein-frame coordinates t_E = t_s / sqrt(g_s)!)
        if w["representative_witness_index"] in (72, 14, 4, 64):
            t_E_unscaled = t_tip / math.sqrt(g_s)
            t_E_rescaled = (lam_min_e3 * t_tip) / math.sqrt(g_s)
            row["metric_105_bbhl_at_unscaled_tip_E"] = tk.compute_kahler_metric_105(
                t_E_unscaled, geom["kappa_sparse"], n_bulk, xi_hat=xi_hat
            )
            row["metric_105_bbhl_at_rescaled_min_e3_E"] = tk.compute_kahler_metric_105(
                t_E_rescaled, geom["kappa_sparse"], n_bulk, xi_hat=xi_hat
            )

        rows[w_key] = row
    return rows


def _format_chamber_export(
    chamber_id: str,
    mark_id: str,
    polytope_id: str,
    geom: dict[str, Any],
    tip_amb: dict[str, Any],
    tip_cy3: dict[str, Any],
    conc_results: dict[str, Any],
    metric_summary: dict[str, Any],
    witness_scales_cy3: dict[str, Any],
    parity_t: list[int],
    step_note: str,
) -> dict[str, Any]:
    """Build strict 38-field B8d->B8b chamber export record."""
    kappa_ser = [
        [i, j, k, str(int(v)) if v.denominator == 1 else str(v)]
        for (i, j, k, v) in geom["kappa_sparse"]
    ]
    c2_ser = [str(int(v)) if v.denominator == 1 else str(v) for v in geom["c2_bulk"]]

    any_aligned = any(
        bool(v.get("aligned_interior_achieved", False)) for v in conc_results.values()
    )
    # Seed for downstream B8b solver: exact CY3 stretched tip (strictly inside W_ce t >= 1)
    t_seed = list(tip_cy3["t_tip"])

    return {
        "chamber_id": chamber_id,
        "mark_id": mark_id,
        "polytope_id": polytope_id,
        "ray_id": int(geom["target_ray"]),
        "target_ray": int(geom["target_ray"]),
        "star_verts": [int(x) for x in geom["star_verts"]],
        "fan_sha256": str(geom["fan_sha256"]),
        "primal_fan_sha256": str(geom["fan_sha256"]),
        "parity_t": [int(x) for x in parity_t],
        "bulk_rays_105": [int(x) for x in geom["bulk_rays"]],
        "so8_rays_23": [int(x) for x in geom["so8_rays"]],
        "e3_rays_82": [int(x) for x in geom["e3_rays"]],
        "e3_k3_disjoint_rays_63": [int(x) for x in geom["e3_k3_disjoint_rays"]],
        "e3_k3_intersecting_rays_19": [int(x) for x in geom["e3_k3_intersecting_rays"]],
        "k3_ray": int(geom["k3_ray"]),
        "k3_cube": int(geom["k3_cube"]),
        "k3_c2": int(geom["k3_c2"]),
        "basis_complementary_det": int(geom["comp_det"]),
        "basis_complementary_snf": [int(x) for x in geom["comp_snf"]],
        "basis_complementary_plus_S_snf": [int(x) for x in geom["comp_plus_s_snf"]],
        "s_diagonal_decoupled": bool(geom["s_diagonal_decoupled"]),
        "smooth_o3_o7": bool(geom["smooth_o3_o7"]),
        "kappa_sparse_105": kappa_ser,
        "c2_dot_105": c2_ser,
        "mori_walls_encoding": "sparse_exact_fraction_pairs_[col_idx, rational_str]",
        "mori_amb_walls": tk.serialize_sparse_walls(geom["W_bulk_frac"]),
        "mori_amb_walls_count": len(geom["W_bulk_frac"]),
        "mori_cy3_walls": tk.serialize_sparse_walls(geom["W_ce_frac"]),
        "mori_cy3_walls_count": len(geom["W_ce_frac"]),
        "mori_cy3_cx_walls_count": len(geom["W_cx_frac"]),
        "mori_cy3_eff_curves_count": len(geom["W_eff_frac"]),
        "kahler_frame": "string_frame",
        "stretched_feasible": bool(tip_amb["feasible"] and tip_cy3["feasible"]),
        "stretched_aligned_feasible": bool(any_aligned),
        "t_align_seed_105": t_seed,
        "stretched_amb_tip_t_105": list(tip_amb["t_tip"]),
        "stretched_amb_tip_t_105_exact_frac": list(tip_amb["t_tip_exact_frac"]),
        "stretched_cy3_tip_t_105": list(tip_cy3["t_tip"]),
        "stretched_cy3_tip_t_105_exact_frac": list(tip_cy3["t_tip_exact_frac"]),
        "stretched_amb_tip_volume": float(tip_amb["V_tip"]),
        "stretched_cy3_tip_volume": float(tip_cy3["V_tip"]),
        "stretched_amb_min_c_dot_t": float(tip_amb["min_c_dot_t"]),
        "stretched_cy3_min_c_dot_t": float(tip_cy3["min_c_dot_t"]),
        "stretched_amb_tau_K3": float(tip_amb["tau_K3"]),
        "stretched_cy3_tau_K3": float(tip_cy3["tau_K3"]),
        "stretched_amb_tau_so8_range": list(tip_amb["tau_so8_range"]),
        "stretched_amb_tau_e3_range": list(tip_amb["tau_e3_range"]),
        "stretched_cy3_tau_so8_range": list(tip_cy3["tau_so8_range"]),
        "stretched_cy3_tau_e3_range": list(tip_cy3["tau_e3_range"]),
        "stretched_amb_hessian_inertia": list(tip_amb["hessian_inertia"]),
        "stretched_cy3_hessian_inertia": list(tip_cy3["hessian_inertia"]),
        "concave_alignment_results": conc_results,
        "metric_105x105_summary": metric_summary,
        "b1c_witness_same_frame_scales_cy3": witness_scales_cy3,
        "chamber_note": step_note,
    }


def _audit_farkas_and_homogeneous_ratios(
    W_rows_frac: list[list[Fraction]],
    cone_label: str,
    *,
    full_105_scan: bool,
) -> dict[str, Any]:
    """Run exact-Fraction stretched Farkas bounds and strong primal-dual homogeneous max_t_ratio bounds."""
    n_cols = len(W_rows_frac[0])
    indices = list(range(n_cols)) if full_105_scan else list(range(0, n_cols, 5))

    stretched_certified: list[dict[str, Any]] = []
    pos_count = 0
    neg_count = 0
    indef_count = 0
    for j in indices:
        found = False
        for sgn in (1, -1):
            rec = tk.certify_stretched_farkas_bound(W_rows_frac, j, sgn=sgn)
            if rec["certified"]:
                if not tk.verify_serialized_farkas_witness(W_rows_frac, rec, "stretched"):
                    raise RuntimeError(f"Zero-LP replay failed on stretched Farkas {cone_label} col {j}")
                stretched_certified.append(rec)
                if sgn == 1:
                    pos_count += 1
                else:
                    neg_count += 1
                found = True
                break
        if not found:
            indef_count += 1

    # Select extremal signed coordinate pairs for exact strong primal-dual homogeneous max_t_ratio!
    by_lb = sorted(stretched_certified, key=lambda r: r["exact_lower_bound_float"])
    hom_certs: list[dict[str, Any]] = []
    if len(by_lb) >= 4:
        # Test top-5 highest-bound vs bottom-5 lowest-bound signed pairs
        top_cands = by_lb[-5:][::-1]
        bot_cands = by_lb[:5]
        tested_pairs: set[tuple[int, int]] = set()
        for hi in top_cands:
            for lo in bot_cands:
                pair = (hi["col_idx"], lo["col_idx"])
                if pair[0] == pair[1] or pair in tested_pairs:
                    continue
                tested_pairs.add(pair)
                hrec = tk.certify_homogeneous_t_ratio_bound(
                    W_rows_frac, hi["col_idx"], hi["sgn"], lo["col_idx"], lo["sgn"]
                )
                if hrec["certified"] and Fraction(hrec["exact_ratio_lower_bound"]) > Fraction(1):
                    if not tk.verify_serialized_farkas_witness(W_rows_frac, hrec, "homogeneous_ratio"):
                        raise RuntimeError(f"Zero-LP replay failed on homogeneous ratio {cone_label} {pair}")
                    hom_certs.append(hrec)
                    if len(hom_certs) >= 6:
                        break
            if len(hom_certs) >= 6:
                break

    hom_certs.sort(key=lambda r: -r["exact_ratio_lower_bound_float"])
    best_hom = hom_certs[0] if hom_certs else None

    # Keep all stretched certificates compact (keep full dual witness for top-8 + bottom-4 + any negative coords)
    # Wait: keep ALL verified stretched witnesses? Let's check size: 100 coords x ~15 dual entries ~ 40 KB (tiny!)
    return {
        "cone_label": cone_label,
        "walls_count": len(W_rows_frac),
        "cols_scanned": len(indices),
        "stretched_sign_definite_certified_count": len(stretched_certified),
        "stretched_positive_certified_count": pos_count,
        "stretched_negative_certified_count": neg_count,
        "stretched_indefinite_count": indef_count,
        "stretched_min_exact_lb": by_lb[0]["exact_lower_bound"] if by_lb else None,
        "stretched_max_exact_lb": by_lb[-1]["exact_lower_bound"] if by_lb else None,
        "stretched_witnesses": stretched_certified,
        "homogeneous_ratio_certified_count": len(hom_certs),
        "max_certified_homogeneous_t_ratio_exact": best_hom["exact_ratio_lower_bound"] if best_hom else None,
        "max_certified_homogeneous_t_ratio_float": best_hom["exact_ratio_lower_bound_float"] if best_hom else None,
        "homogeneous_ratio_witnesses": hom_certs,
    }


def run_all_probes(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    t_start = time.time()
    gate, audit, loaded = verify_and_load_all_pins()
    res_dir = lane_dir / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    b1c_results = loaded["B1c_results"]
    b2_d26 = loaded["B2_d26_witnesses"]
    b8c_c3 = loaded["B8c_c3"]
    marks = b1c_results["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
    m19, m30 = marks[0], marks[1]

    # ---- Probe M2a: All-10/10 high-L strong primal-dual linear equivalence ----
    print("[M2a] Running all-10/10 B1c high-L strong primal-dual linear-equivalence LP...")
    m2a = run_probe_m2a(lane_dir=lane_dir, write_output=True)
    ks106_r_star_q = Fraction(m2a["ks106_dp0_R_star_exact"][0])
    ks106_r_minus_1_q = ks106_r_star_q - Fraction(1)
    b8a_headline = loaded["B8a_d05_handoff"]["all11_lin_equiv_summary"]["headline"]
    ks74_r_star_q = Fraction(b8a_headline["KS_74_4_04_R11_exact_spread"])
    if ks74_r_star_q != Fraction(b8a_headline["KS_74_4_04_R13_exact_spread"]):
        raise RuntimeError("Pinned B8a R11/R13 spread mismatch")
    ks74_r_minus_1_q = ks74_r_star_q - Fraction(1)
    log_hier_gain_q = ks74_r_minus_1_q / ks106_r_minus_1_q

    # ---- Probe M1: Polytope, Automorphisms, Regularity, Independent R19/R30 Geometry, K3-E3 Newton ----
    print("[M1] Building KS_106_4_17 exact polytope, automorphisms, regularity, and R19/R30 rings...")
    bbhl = _compute_80digit_bbhl_ks106()
    witness_table = _build_b1c_witness_scale_envelope(b1c_results, b8c_c3, bbhl, ks106_r_minus_1_q)

    P = tk.ReflexivePolytope(m19["dual_vertices_M"])
    cones19 = [tuple(int(x) for x in c) for c in m19["primal_cones"]]
    cones30 = [tuple(int(x) for x in c) for c in m30["primal_cones"]]
    if tk.fan_sha256(cones19) != m19["primal_fan_sha256"]:
        raise RuntimeError("R19 primal_fan_sha256 mismatch!")
    if tk.fan_sha256(cones30) != m30["primal_fan_sha256"]:
        raise RuntimeError("R30 primal_fan_sha256 mismatch!")

    aut_audit = tk.verify_involution_and_automorphisms(
        P,
        [int(x) for x in m19["o7_rays"]],
        140,
        cones19,
        cones30,
        [int(x) for x in m19["star_verts"]],
        [int(x) for x in m30["star_verts"]],
    )

    reg19, h19 = tk.certify_fan_regularity_and_extract_heights(P, cones19)
    reg30, h30 = tk.certify_fan_regularity_and_extract_heights(P, cones30)
    if not (reg19 and reg30):
        raise RuntimeError(f"Regularity certification failed: R19={reg19}, R30={reg30}")

    geoms: dict[str, dict[str, Any]] = {}
    k3_newton: dict[str, dict[str, Any]] = {}
    cones_by_key = {"R19": cones19, "R30": cones30}
    heights_by_key = {"R19": h19, "R30": h30}
    marks_by_key = {"R19": m19, "R30": m30}

    for key in ("R19", "R30"):
        m = marks_by_key[key]
        cones = cones_by_key[key]
        wmap: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
        for c in cones:
            for tri in combinations(c, 3):
                wmap.setdefault(tri, []).append(c)
        geom = tk.extract_contracted_bulk_geometry(
            P, cones, wmap, int(m["target_ray"]), [int(x) for x in m["star_verts"]], [int(x) for x in m["parity_t"]]
        )
        geoms[key] = geom
        k3_newton[key] = tk.verify_k3_e3_newton_curves(
            P, cones, geom["e3_rays"], geom["k3_ray"], [int(x) for x in m["parity_t"]]
        )

    # Basis-independent R19 vs R30 intersection-ring comparison
    r19_dc = geoms["R19"]["d_cubes_by_ray"]
    r30_dc = geoms["R30"]["d_cubes_by_ray"]
    dc_diff_rays = [r for r in P.active if r19_dc[r] != r30_dc[r]]
    r19_c2 = geoms["R19"]["c2_by_ray"]
    r30_c2 = geoms["R30"]["c2_by_ray"]
    c2_diff_rays = [r for r in P.active if r19_c2[r] != r30_c2[r]]

    # Cross-check B2 D26 Castelnuovo zero-torsion summary for R19 & R30
    b2_ks106_by_id = {rec["mark_id"]: rec for rec in b2_d26["b1c_ks106_castelnuovo_zero_torsion"]}
    b2_d26_summary = {
        key: {
            "mark_id": marks_by_key[key]["mark_id"],
            "certified_rational_count": int(b2_ks106_by_id[marks_by_key[key]["mark_id"]]["certified_rational_count"]),
            "delta0_full_H2_neutral_rank": int(b2_ks106_by_id[marks_by_key[key]["mark_id"]]["delta0_full_H2_neutral_rank"]),
            "unproved_count": len(b2_ks106_by_id[marks_by_key[key]["mark_id"]]["unproved_surfaces"]),
        }
        for key in ("R19", "R30")
    }

    m1_out = {
        "schema_version": "wave25-B8d-m1-geometry-involution-v1",
        "lane": gate["lane"],
        "pin_and_quarantine_audit": audit,
        "bbhl_80digit_chi_pos204": bbhl,
        "involution_and_automorphisms": aut_audit,
        "b2_d26_castelnuovo_zero_torsion_check": b2_d26_summary,
        "basis_independent_r19_vs_r30_comparison": {
            "active_rays_total": len(P.active),
            "r19_nnz_kappa_105": len(geoms["R19"]["kappa_sparse"]),
            "r30_nnz_kappa_105": len(geoms["R30"]["kappa_sparse"]),
            "d_cube_differing_rays_count": len(dc_diff_rays),
            "d_cube_differing_rays": dc_diff_rays,
            "c2_dot_differing_rays_count": len(c2_diff_rays),
            "c2_dot_differing_rays": c2_diff_rays,
            "distinct_intersection_rings_certified": bool(len(dc_diff_rays) > 0),
        },
        "chambers": {
            key: {
                "mark_id": marks_by_key[key]["mark_id"],
                "target_ray": geoms[key]["target_ray"],
                "star_verts": geoms[key]["star_verts"],
                "k3_ray": geoms[key]["k3_ray"],
                "k3_cube": geoms[key]["k3_cube"],
                "k3_c2": geoms[key]["k3_c2"],
                "fan_sha256": geoms[key]["fan_sha256"],
                "cones_count": geoms[key]["cones_count"],
                "regular_mpcp_frst_certified": True,
                "so8_count": len(geoms[key]["so8_rays"]),
                "e3_count": len(geoms[key]["e3_rays"]),
                "bulk_count": len(geoms[key]["bulk_rays"]),
                "comp_det": geoms[key]["comp_det"],
                "comp_snf": geoms[key]["comp_snf"],
                "comp_plus_s_snf": geoms[key]["comp_plus_s_snf"],
                "s_cube": geoms[key]["s_cube"],
                "s_c2": geoms[key]["s_c2"],
                "s_diagonal_decoupled": geoms[key]["s_diagonal_decoupled"],
                "smooth_o3_o7": geoms[key]["smooth_o3_o7"],
                "o5_curves_count": geoms[key]["o5_curves_count"],
                "o7_intersections_count": geoms[key]["o7_intersections_count"],
                "nnz_kappa_105": len(geoms[key]["kappa_sparse"]),
                "mori_amb_walls_count": len(geoms[key]["W_bulk_frac"]),
                "mori_cy3_cx_walls_count": len(geoms[key]["W_cx_frac"]),
                "mori_cy3_eff_curves_count": len(geoms[key]["W_eff_frac"]),
                "mori_cy3_walls_count": len(geoms[key]["W_ce_frac"]),
                "k3_e3_newton_curves": k3_newton[key],
            }
            for key in ("R19", "R30")
        },
    }
    (res_dir / "m1_geometry_and_involution.json").write_text(strict_json_dumps(m1_out), encoding="utf-8")

    # ---- Probe M2b: Exact-Fraction Stretched Tips & Globally Concave KKT Certificates ----
    print("[M2b] Computing exact-Fraction stretched tips & 8 damped-Newton concave KKT certificates...")
    tips_amb: dict[str, dict[str, Any]] = {}
    tips_cy3: dict[str, dict[str, Any]] = {}
    conc_by_key: dict[str, dict[str, Any]] = {}

    for key in ("R19", "R30"):
        geom = geoms[key]
        c_105 = np.array([6.0] * len(geom["so8_rays"]) + [1.0] * len(geom["e3_rays"]))
        k3_hit_set = set(geom["e3_k3_intersecting_rays"])
        c_86 = np.array(
            [6.0] * len(geom["so8_rays"])
            + [0.0 if r in k3_hit_set else 1.0 for r in geom["e3_rays"]]
        )
        t_amb = tk.solve_stretched_tip(
            geom["W_bulk_frac"], geom["kappa_sparse"], c_105, P, geom["bulk_rays"], geom["comp_rays"], len(geom["so8_rays"])
        )
        t_cy3 = tk.solve_stretched_tip(
            geom["W_ce_frac"], geom["kappa_sparse"], c_105, P, geom["bulk_rays"], geom["comp_rays"], len(geom["so8_rays"])
        )
        tips_amb[key] = t_amb
        tips_cy3[key] = t_cy3

        conc_map: dict[str, Any] = {}
        for cname, W_u, t_start_vec in [
            ("amb_KV", geom["W_unique_frac"], np.array(t_amb["t_tip"])),
            ("cy3_Wce", geom["W_ce_unique_frac"], np.array(t_cy3["t_tip"])),
        ]:
            for tname, cvec in [
                ("uniform_so8_6_e3_1", c_105),
                ("k3_disjoint_86_only_so8_6_e3_1", c_86),
            ]:
                tag = f"{cname}__{tname}"
                res_c = tk.solve_concave_kklt_alignment(W_u, geom["kappa_sparse"], cvec, t_start_vec)
                conc_map[tag] = res_c
                print(
                    f"  {key} {tag:40s}: phi={res_c['phi_opt']:.8f} act={res_c['active_walls_count']:3d} "
                    f"kkt={res_c['kkt_certified']} res={res_c['kkt_residual_l2']:.2e} comp={res_c['kkt_complementarity']:.2e}"
                )
        conc_by_key[key] = conc_map

    all_kkt_certified = all(
        v["kkt_certified"] for cmap in conc_by_key.values() for v in cmap.values()
    )
    any_canonical_aligned = any(
        v["aligned_interior_achieved"] for cmap in conc_by_key.values() for v in cmap.values()
    )

    m2b_out = {
        "schema_version": "wave25-B8d-m2b-tips-concave-v1",
        "lane": gate["lane"],
        "all_8_concave_kkt_certified": all_kkt_certified,
        "any_canonical_aligned_interior": any_canonical_aligned,
        "all_4_exact_rational_stretched_tips_ge_1": all(
            tips_amb[k]["exact_rational_W_t_ge_1_certified"] and tips_cy3[k]["exact_rational_W_t_ge_1_certified"]
            for k in ("R19", "R30")
        ),
        "chambers": {
            key: {
                "tip_amb": {kk: vv for kk, vv in tips_amb[key].items() if kk not in ("t_tip", "t_tip_exact_frac", "tau_tip")},
                "tip_cy3": {kk: vv for kk, vv in tips_cy3[key].items() if kk not in ("t_tip", "t_tip_exact_frac", "tau_tip")},
                "concave_alignment": {
                    tag: {kk: vv for kk, vv in rec.items() if kk != "t_opt_unit_ct"}
                    for tag, rec in conc_by_key[key].items()
                },
            }
            for key in ("R19", "R30")
        },
    }
    (res_dir / "m2b_stretched_tips_and_concave.json").write_text(strict_json_dumps(m2b_out), encoding="utf-8")

    # ---- Probe M3: Exact-Fraction Farkas + Homogeneous max_t_ratio + Certified K_ext Bistellar Flop Walks ----
    print("[M3] Certifying exact-Fraction stretched Farkas, homogeneous max_t_ratio, and K_ext flop walks...")
    farkas_reports: dict[str, Any] = {}
    for key in ("R19", "R30"):
        geom = geoms[key]
        farkas_reports[f"{key}_cy3_Wce"] = _audit_farkas_and_homogeneous_ratios(
            geom["W_ce_frac"], f"{key}_cy3_Wce", full_105_scan=True
        )
        farkas_reports[f"{key}_amb_KV"] = _audit_farkas_and_homogeneous_ratios(
            geom["W_bulk_frac"], f"{key}_amb_KV", full_105_scan=False
        )
        print(
            f"  Farkas {key} CY3: {farkas_reports[f'{key}_cy3_Wce']['stretched_sign_definite_certified_count']}/105 stretched, "
            f"max_hom_ratio={farkas_reports[f'{key}_cy3_Wce']['max_certified_homogeneous_t_ratio_exact']} "
            f"({farkas_reports[f'{key}_cy3_Wce']['homogeneous_ratio_certified_count']} primal-dual certs)"
        )

    walk_reports: dict[str, Any] = {}
    best_flop_bundles: dict[str, dict[str, Any] | None] = {}
    for key in ("R19", "R30"):
        m = marks_by_key[key]
        geom = geoms[key]
        c_105 = np.array([6.0] * len(geom["so8_rays"]) + [1.0] * len(geom["e3_rays"]))
        w_rep, buns = tk.bistellar_extcone_flop_walk(
            P,
            cones_by_key[key],
            heights_by_key[key],
            int(m["target_ray"]),
            [int(x) for x in m["star_verts"]],
            [int(x) for x in m["parity_t"]],
            c_105,
            max_distinct_chambers=5,
            perturbation_seeds=14,
        )
        walk_reports[key] = w_rep
        # Select best genuine CY3 2-face flopped chamber (highest phi_ce among genuine 2-face flops)
        gen_flops = [b for b in buns if b["summary"]["is_genuine_cy3_2face_flop_vs_base"]]
        gen_flops.sort(key=lambda b: -(b["summary"]["concave_ce_phi_opt"] or 0.0))
        best_flop_bundles[key] = gen_flops[0] if gen_flops else None
        print(
            f"  Flop walk {key}: distinct={w_rep['distinct_valid_chambers_found']}, "
            f"genuine_2face={w_rep['genuine_cy3_2face_flops_found']}, "
            f"any_aligned={w_rep['any_aligned_interior_found']}"
        )

    m3_out = {
        "schema_version": "wave25-B8d-m3-farkas-pfaffian-extcone-v1",
        "lane": gate["lane"],
        "triangulation_independent_pfaffian_hierarchy": {
            "R_star_exact": str(ks106_r_star_q),
            "R_star_minus_1_exact": str(ks106_r_minus_1_q),
            "log10_A_ratio_per_unit_tau_min_E": float((2.0 * math.pi * float(ks106_r_minus_1_q)) / math.log(10.0)),
            "ks74_04_R_star_minus_1_exact": str(ks74_r_minus_1_q),
            "ks74_04_log10_A_ratio_per_unit_tau_min_E": float((2.0 * math.pi * float(ks74_r_minus_1_q)) / math.log(10.0)),
            "log_hierarchy_improvement_factor_exact": str(log_hier_gain_q),
            "log_hierarchy_improvement_factor_float": float(log_hier_gain_q),
            "w72_all_even_min_log10_A_ratio": next(
                w["min_pfaffian_hierarchy_log10_at_tau_e3_E"] for w in witness_table if w["representative_witness_index"] == 72
            ),
            "w64_deepest_w0_min_log10_A_ratio": next(
                w["min_pfaffian_hierarchy_log10_at_tau_e3_E"] for w in witness_table if w["representative_witness_index"] == 64
            ),
        },
        "farkas_and_homogeneous_ratio_audits": farkas_reports,
        "extcone_bistellar_flop_walks": walk_reports,
        "any_aligned_interior_found_in_extcone_walk": any(
            w["any_aligned_interior_found"] for w in walk_reports.values()
        ),
    }
    (res_dir / "m3_farkas_pfaffian_and_extcone.json").write_text(strict_json_dumps(m3_out), encoding="utf-8")

    # ---- Probe M4: Pinned 105-Modulus Chamber Export + Live 105x105 Kahler Metric + Physical Scales ----
    print("[M4] Building pinned 105-modulus B8d->B8b chamber export + live 105x105 metric diagnostics...")
    chambers_export: dict[str, Any] = {}
    for key in ("R19", "R30"):
        m = marks_by_key[key]
        geom = geoms[key]
        w_scales = _evaluate_same_frame_scales_on_tip(tips_cy3[key], geom, witness_table)
        w72_row = next(w for w in witness_table if w["representative_witness_index"] == 72)
        g_s_72 = float(w72_row["g_s"])
        xi_hat_72 = float(w72_row["xi_hat_einstein"])
        t_cy3_s = np.array(tips_cy3[key]["t_tip"], dtype=float)
        met_summary = {
            "string_frame_cy3_tip_tree": tk.compute_kahler_metric_105(t_cy3_s, geom["kappa_sparse"], 105, xi_hat=0.0),
            "einstein_frame_cy3_tip_w72_tree": tk.compute_kahler_metric_105(
                t_cy3_s / math.sqrt(g_s_72), geom["kappa_sparse"], 105, xi_hat=0.0
            ),
            "einstein_frame_cy3_tip_w72_bbhl": tk.compute_kahler_metric_105(
                t_cy3_s / math.sqrt(g_s_72), geom["kappa_sparse"], 105, xi_hat=xi_hat_72
            ),
            "einstein_frame_rescaled_min_e3_w72_bbhl": w_scales["w72"]["metric_105_bbhl_at_rescaled_min_e3_E"],
        }
        cid = f"KS_106_4_17_{key}_canonical"
        chambers_export[cid] = _format_chamber_export(
            chamber_id=cid,
            mark_id=str(m["mark_id"]),
            polytope_id="KS_106_4_17",
            geom=geom,
            tip_amb=tips_amb[key],
            tip_cy3=tips_cy3[key],
            conc_results={
                tag: {kk: vv for kk, vv in rec.items() if kk != "t_opt_unit_ct"}
                for tag, rec in conc_by_key[key].items()
            },
            metric_summary=met_summary,
            witness_scales_cy3=w_scales,
            parity_t=[int(x) for x in m["parity_t"]],
            step_note=f"Canonical pinned B1c FRST {m['mark_id']} ({geom['cones_count']} cones).",
        )

        # Also export best genuine CY3 2-face flopped chamber if found!
        fb = best_flop_bundles[key]
        if fb is not None:
            f_geom = fb["geom"]
            f_tip_amb = fb["tip_amb"]
            f_tip_cy3 = fb["tip_cy3"]
            f_scales = _evaluate_same_frame_scales_on_tip(f_tip_cy3, f_geom, witness_table)
            ft_s = np.array(f_tip_cy3["t_tip"], dtype=float)
            f_met = {
                "string_frame_cy3_tip_tree": tk.compute_kahler_metric_105(ft_s, f_geom["kappa_sparse"], 105, xi_hat=0.0),
                "einstein_frame_cy3_tip_w72_bbhl": tk.compute_kahler_metric_105(
                    ft_s / math.sqrt(g_s_72), f_geom["kappa_sparse"], 105, xi_hat=xi_hat_72
                ),
                "einstein_frame_rescaled_min_e3_w72_bbhl": f_scales["w72"]["metric_105_bbhl_at_rescaled_min_e3_E"],
            }
            f_conc = {
                "amb_KV__uniform_so8_6_e3_1": {kk: vv for kk, vv in fb["conc_amb"].items() if kk != "t_opt_unit_ct"},
                "cy3_Wce__uniform_so8_6_e3_1": {kk: vv for kk, vv in fb["conc_ce"].items() if kk != "t_opt_unit_ct"},
            }
            fcid = f"KS_106_4_17_{key}_best_2face_flop"
            chambers_export[fcid] = _format_chamber_export(
                chamber_id=fcid,
                mark_id=str(m["mark_id"]),
                polytope_id="KS_106_4_17",
                geom=f_geom,
                tip_amb=f_tip_amb,
                tip_cy3=f_tip_cy3,
                conc_results=f_conc,
                metric_summary=f_met,
                witness_scales_cy3=f_scales,
                parity_t=[int(x) for x in m["parity_t"]],
                step_note=(
                    f"Certified genuine CY3 2-face flop ({fb['label']}, "
                    f"cones_diff={fb['summary']['cones_sym_diff_vs_base']}, "
                    f"cy3_triple_diff={fb['summary']['cy3_distinct_triple_sym_diff_vs_base']}) off {m['mark_id']}."
                ),
            )

    # Verify every exported chamber satisfies ALL 38 required contract fields from frozen design_gate.json
    req_fields = list(gate["b8d_to_b8b_export_contract"]["required_chamber_fields"])
    for cid, ch in chambers_export.items():
        missing = [f for f in req_fields if f not in ch]
        if missing:
            raise RuntimeError(f"Exported chamber {cid} missing required contract fields: {missing}")

    m4_out = {
        "schema_version": "wave25-B8d-ks106-chambers-for-b8b-v1",
        "producer_lane": gate["lane"],
        "consumer_lane": "B8b-KS74-KKLT-Hessian-Link4 (105-mode KS_106_4_17 intake)",
        "frozen_b8d_design_gate_sha256": audit["task0_immutable_sha256"]["design_gate.json"],
        "frozen_b8b_design_gate_sha256": audit["pinned_inputs"]["B8b_gate"]["sha256"],
        "frozen_b8b_d12_handoff_sha256": audit["pinned_inputs"]["B8b_d12_handoff"]["sha256"],
        "kahler_frame": "string_frame",
        "frame_conversion": {
            "t_E_from_t_s": "t_E = g_s^(-1/2) * t_s",
            "tau_E_from_tau_s": "tau_E = g_s^(-1) * tau_s",
            "V_E_from_V_s": "V_E = g_s^(-3/2) * V_s",
            "xi_hat_from_xi_bbhl": "xi_hat = xi_bbhl / g_s^(3/2)",
            "K_IJbar_convention": "K_{I Jbar} = (1/4) d^2K/(dtau_I dtau_J); real axion kinetic matrix is 2*K_{I Jbar}",
        },
        "contract_fields_count": len(req_fields),
        "b8d_contract_verified": True,
        "bbhl_80digit_chi_pos204": bbhl,
        "b1c_ks106_witness_scale_envelope": witness_table,
        "chambers_count": len(chambers_export),
        "chambers": chambers_export,
    }
    # Compact RFC-8259 JSON for the large chamber export file (fast load + clean git footprint)
    export_path = res_dir / "b8d_ks106_chambers_for_b8b.json"
    export_path.write_text(strict_json_dumps(m4_out, indent=None) + "\n", encoding="utf-8")

    elapsed = time.time() - t_start
    print(
        f"\nB8d Probes M1..M4 COMPLETE in {elapsed:.1f}s!\n"
        f"  Exported {len(chambers_export)} chambers -> {export_path.name} "
        f"({export_path.stat().st_size} B, sha256={sha256_file(export_path)[:16]}...)"
    )
    return {
        "elapsed_seconds": elapsed,
        "m1": m1_out,
        "m2a": m2a,
        "m2b": m2b_out,
        "m3": m3_out,
        "m4_path": str(export_path),
        "m4_bytes": export_path.stat().st_size,
        "m4_sha256": sha256_file(export_path),
    }


if __name__ == "__main__":
    run_all_probes()
