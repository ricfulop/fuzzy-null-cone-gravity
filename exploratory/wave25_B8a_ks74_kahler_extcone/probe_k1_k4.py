"""Probes K1, K2b, K3, and K4 for Wave 25 Lane B8a-KS74-Kahler-ExtCone.

Executes the full geometry, concave alignment, exact-Fraction Farkas bulk pre-solve,
K_ext bistellar flop walk, and pinned B8a->B8b JSON export across:
  - Target 1: KS_74_4_04_R11_canonical (782c8242...)
  - Target 2: KS_74_4_04_R13_canonical (7fc44ead..., separate bulk tensor vs R11)
  - Target 3: KS_74_4_28_R69_canonical (53b6e8b0..., full-H2 rank-69/73 fluxless-SO8 control)
  - Control : KS_59_3_02_R7_positive_control (c6d57df3..., unique R*=1 & 58/58 full-H2 control)

Zero cross-lane imports; all upstream inputs loaded strictly through pin_loader.py.
"""

from __future__ import annotations

import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

import pin_loader as pl
import probe_k2a_lin_equiv as k2a
import toric_kahler as tk


def _b6b_witness_map(b6b_results: dict[str, Any]) -> dict[int, dict[str, Any]]:
    """Index B6b Case-I KS_74_4_04_alt_15cone witnesses by witness_index."""
    out: dict[int, dict[str, Any]] = {}
    for row in b6b_results["witness_records"]:
        if row.get("chamber_id") == "KS_74_4_04_alt_15cone":
            out[int(row["witness_index"])] = row
    return out


def _extract_w0_gs(row: dict[str, Any]) -> tuple[float, float]:
    """Extract 5-shell Li2 (|W_0|_DKM, g_s) from a pinned B6b witness row."""
    m5 = row["multi_shell_li2"]
    w0 = abs(float(m5["w0_dkm"]))
    gs = float(m5["gs"])
    if not (w0 > 0.0 and gs > 0.0):
        raise ValueError(f"Invalid 5-shell (|W_0|, g_s) on witness {row.get('witness_index')}: {m5}")
    return w0, gs


def _build_target_vectors(
    bulk_rays: list[int],
    so8_rays: list[int],
    w8_w0_gs: tuple[float, float],
    w49_w0_gs: tuple[float, float],
    is_ks74_04_r11: bool,
) -> dict[str, np.ndarray]:
    """Construct the 5 pre-registered KKLT target action weight vectors."""
    so8_set = set(so8_rays)
    c_unif = np.array([6.0 if r in so8_set else 1.0 for r in bulk_rays], dtype=float)
    targets: dict[str, np.ndarray] = {"uniform_so8_6_e3_1": c_unif}

    def _shifted(w0: float, gs: float, odd_r1: set[int], odd_r82: set[int]) -> np.ndarray:
        s_targ = math.log(1.0 / w0)
        ds_r1 = math.pi / (2.0 * gs)
        ds_82 = math.pi / gs
        vec = []
        for r in bulk_rays:
            if r in so8_set:
                vec.append(6.0)
            elif r in odd_r82:
                vec.append(max(0.05, 1.0 - ds_82 / s_targ))
            elif r in odd_r1:
                vec.append(max(0.05, 1.0 - ds_r1 / s_targ))
            else:
                vec.append(1.0)
        return np.array(vec, dtype=float)

    if is_ks74_04_r11:
        targets["r11_mask00_w8_deltaS_shifted"] = _shifted(*w8_w0_gs, {16, 24, 40}, set())
        targets["r11_mask10_w8_deltaS_shifted"] = _shifted(*w8_w0_gs, {24}, {82})
        targets["r11_mask00_w49_deltaS_shifted"] = _shifted(*w49_w0_gs, {16, 24, 40}, set())
        targets["r11_mask10_w49_deltaS_shifted"] = _shifted(*w49_w0_gs, {24}, {82})
    return targets


def _build_chamber_from_mark(
    mark: dict[str, Any],
    b1b_cands_by_id: dict[str, dict[str, Any]],
) -> tuple[tk.ReflexivePolytope, list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]], dict[int, Fraction], int]:
    pid = mark["parent_polytope_id"]
    if pid in b1b_cands_by_id:
        primal_verts = b1b_cands_by_id[pid]["primal_vertices"]
    else:
        primal_verts = tk.primal_vertices_from_dual_vertices(mark["dual_vertices_M"])
    P = tk.ReflexivePolytope(primal_verts)
    rS = int(mark["target_ray"])
    star = [int(x) for x in mark["star_verts"]]
    cones, walls, _, heights, seed = tk.build_targeted_frst(P, rS, star, sorted(P.tight[rS]))
    sha = tk.fan_sha256(cones)
    if sha != mark["primal_fan_sha256"]:
        raise RuntimeError(f"Canonical fan SHA mismatch on {mark['id']}: {sha} vs {mark['primal_fan_sha256']}")
    return P, cones, walls, heights, seed


def _sparse_kappa_json(kappa_sparse: list[tuple[int, int, int, Fraction]]) -> list[list[Any]]:
    out = []
    for i, j, k, val in kappa_sparse:
        v_enc: Any = int(val) if val.denominator == 1 else str(val)
        out.append([int(i), int(j), int(k), v_enc])
    return out


def _frac_list_json(vals: list[Fraction]) -> list[Any]:
    return [int(v) if v.denominator == 1 else str(v) for v in vals]


def _sparse_walls_json(W_frac: list[list[Fraction]]) -> list[list[list[Any]]]:
    """Encode exact-Fraction Mori/effective-curve wall rows sparsely in bulk_rays_73 column order."""
    return [
        [[col, int(val) if val.denominator == 1 else str(val)] for col, val in enumerate(row) if val != 0]
        for row in W_frac
    ]


_FRAME_CONVERSION_DOC: dict[str, str] = {
    "definition": "Stretched curve bounds W t_s >= 1 and volumes (V_tip, tau) are in string frame (e^{-2 pi c_min} = e^{-2 pi}).",
    "t_E_from_t_s": "t_s / sqrt(g_s)",
    "tau_E_from_tau_s": "tau_s / g_s",
    "V_E_from_V_s": "V_s / g_s^(3/2)",
    "reference": "arXiv:2406.13751 pp. 15-16",
}


def run_probes_k1_to_k4(lane_dir: Path = pl.LANE_DIR, write_outputs: bool = True) -> dict[str, Any]:
    """Execute Probes K1, K2 (incl. K2a+K2b), K3, and K4 end-to-end."""
    gate, blobs, pin_audit = pl.verify_and_load_pinned_inputs(lane_dir)
    k2a_out = k2a.run_probe_k2a(lane_dir, write_output=write_outputs)

    b1b_by_id = {c["id"]: c for c in blobs["B1b_handoff"]["candidates"]}
    marks_by_fan = {m["primal_fan_sha256"]: m for m in blobs["B1b_case1_marks"]["case1_marks"]}

    # Extract pinned B6b w[8], w[9], w[12], w[13], w[17], w[49] physical scales (explicit Einstein & string frames)
    b6b_w = _b6b_witness_map(blobs["B6b_results"])
    b6b_scales: dict[str, dict[str, Any]] = {}
    for widx in (8, 9, 12, 13, 17, 49):
        if widx in b6b_w:
            w0, gs = _extract_w0_gs(b6b_w[widx])
            s_targ = math.log(1.0 / w0)
            tau_e3_e = s_targ / (2.0 * math.pi)
            tau_so8_e = 6.0 * tau_e3_e
            b6b_scales[f"w[{widx}]"] = {
                "abs_W0": w0,
                "g_s": gs,
                "S_target_ln_inv_W0": s_targ,
                "tau_target_approx_frame": "einstein_frame",
                "tau_E3_target_approx": tau_e3_e,
                "tau_SO8_target_approx": tau_so8_e,
                "tau_E3_target_einstein_approx": tau_e3_e,
                "tau_SO8_target_einstein_approx": tau_so8_e,
                "tau_E3_target_string_approx": gs * tau_e3_e,
                "tau_SO8_target_string_approx": gs * tau_so8_e,
                "deltaS_rank1_pi_over_2gs": math.pi / (2.0 * gs),
                "deltaS_e82_pi_over_gs": math.pi / gs,
            }
    w8_pair = (b6b_scales["w[8]"]["abs_W0"], b6b_scales["w[8]"]["g_s"])
    w49_pair = (b6b_scales["w[49]"]["abs_W0"], b6b_scales["w[49]"]["g_s"])

    # Combine 3 target (74,4) champions + 1 positive control KS_59_3_02 R7
    chamber_specs = list(gate["target_champions_and_fans"]) + list(gate["positive_control_chambers"])

    k1_records: dict[str, Any] = {}
    k2b_records: dict[str, Any] = {}
    k3_records: dict[str, Any] = {}
    k4_chambers_for_b8b: dict[str, Any] = {}

    built_cache: dict[str, dict[str, Any]] = {}

    for spec in chamber_specs:
        cid = spec["chamber_id"]
        mark = marks_by_fan[spec["primal_fan_sha256"]]
        P, cones, walls, heights, seed = _build_chamber_from_mark(mark, b1b_by_id)
        geom = tk.extract_contracted_bulk_geometry(
            P, cones, walls, int(spec["target_ray"]), [int(x) for x in spec["star_verts"]], [int(x) for x in spec["parity_t"]]
        )
        two_faces = P.primal_2faces_and_dual_lengths()
        built_cache[cid] = {"P": P, "cones": cones, "walls": walls, "heights": heights, "geom": geom, "spec": spec}

        # Target vectors for K2b
        is_r11 = cid == "KS_74_4_04_R11_canonical"
        targets = _build_target_vectors(geom["bulk_rays"], geom["so8_rays"], w8_pair, w49_pair, is_r11)
        c_unif = targets["uniform_so8_6_e3_1"]

        # Stretched ambient KC tip and CY3 effective-curve (W_ce = W_cx + W_eff) tip
        tip_amb = tk.solve_stretched_tip(
            geom["W_bulk_frac"], geom["kappa_sparse"], c_unif, P, geom["bulk_rays"], geom["comp_rays"]
        )
        tip_cy3 = tk.solve_stretched_tip(
            geom["W_ce_frac"], geom["kappa_sparse"], c_unif, P, geom["bulk_rays"], geom["comp_rays"]
        )

        # K1 Geometry Record
        k1_records[cid] = {
            "chamber_id": cid,
            "polytope_id": spec["polytope_id"],
            "is_positive_control": cid == "KS_59_3_02_R7_positive_control",
            "h11": P.h11,
            "h21": P.h21,
            "chi": geom["chi"],
            "xi_bbhl": geom["xi_bbhl"],
            "lvs_standard_xi_gt_0_obstructed": bool(geom["xi_bbhl"] < 0.0),
            "target_ray": geom["target_ray"],
            "star_verts": geom["star_verts"],
            "k3_ray": geom["k3_ray"],
            "primal_fan_sha256": geom["fan_sha256"],
            "seed_used": seed,
            "cones_count": geom["cones_count"],
            "so8_count": len(geom["so8_rays"]),
            "e3_count": len(geom["e3_rays"]),
            "bulk_count": len(geom["bulk_rays"]),
            "basis_complementary_det": geom["comp_det"],
            "basis_complementary_snf": geom["comp_snf"],
            "basis_complementary_plus_S_snf": geom["comp_plus_s_snf"],
            "s_cube": geom["s_cube"],
            "s_c2": geom["s_c2"],
            "s_diagonal_decoupled": geom["s_diagonal_decoupled"],
            "s_mixed_nonzero_count": geom["s_mixed_nonzero_count"],
            "kappa_bulk_nnz": len(geom["kappa_sparse"]),
            "total_ambient_walls": geom["total_walls"],
            "forced_zero_walls_at_tS0": geom["forced_zero_walls_count"],
            "bulk_ambient_walls": len(geom["W_bulk_frac"]),
            "bulk_cy3_walls_cx_pos": len(geom["W_bulk_cy3_subindices"]),
            "bulk_cy3_eff_curves_2cone": len(geom["W_eff_frac"]),
            "bulk_cy3_ce_total_walls": len(geom["W_ce_frac"]),
            "bulk_facet_walls_cx_zero": len(geom["W_bulk_facet_subindices"]),
            "unique_bulk_inequalities": len(geom["W_unique_frac"]),
            "unique_cy3_ce_inequalities": len(geom["W_ce_unique_frac"]),
            "primal_2faces_count": len(two_faces),
            "primal_2faces_with_dual_lstar_pos": sum(1 for f in two_faces if f["dual_edge_l_star"] > 0),
            "smooth_o3_o7": geom["smooth_o3_o7"],
            "o5_curves_count": geom["o5_curves_count"],
            "o7_intersections_count": geom["o7_intersections_count"],
            "hodge_index_inertia_at_tip": tip_amb["hessian_inertia"] if tip_amb["feasible"] else None,
            "hodge_index_1_h11m2_verified": bool(
                tip_amb["feasible"] and tip_amb["hessian_inertia"] == [1, len(geom["bulk_rays"]) - 1, 0]
            ),
        }

        # K2b Concave Alignment across all targets on ambient K_V AND CY3 effective-curve cone W_ce
        conc_results: dict[str, Any] = {}
        t_init_amb = np.array(tip_amb["t_tip"], dtype=float)
        t_init_ce = np.array(tip_cy3["t_tip"], dtype=float)
        for tname, cvec in targets.items():
            conc_amb = tk.solve_concave_kklt_alignment(
                geom["W_unique_frac"], geom["kappa_sparse"], cvec, t_init_amb
            )
            # Also solve on CY3 effective-curve cone W_ce = W_cx + W_eff
            conc_cy3 = tk.solve_concave_kklt_alignment(
                geom["W_ce_unique_frac"], geom["kappa_sparse"], cvec, t_init_ce
            )
            conc_results[tname] = {
                "ambient_KV": {k: v for k, v in conc_amb.items() if k not in ("t_opt", "tau_opt")},
                "cy3_W_ce": {k: v for k, v in conc_cy3.items() if k not in ("t_opt", "tau_opt")},
            }
            if tname == "uniform_so8_6_e3_1":
                best_t_seed = conc_amb["t_opt"]

        k2b_records[cid] = {
            "chamber_id": cid,
            "stretched_ambient_tip": {k: v for k, v in tip_amb.items() if k not in ("t_tip", "tau_tip")},
            "stretched_cy3_tip": {k: v for k, v in tip_cy3.items() if k not in ("t_tip", "tau_tip")},
            "concave_alignment_by_target": conc_results,
        }

        # K3: Exact-Fraction Farkas bulk pre-solve (on R11 missing rays + R69 deficit rays) + K_ext flop walk
        farkas_bulk: dict[str, Any] = {}
        if cid == "KS_74_4_04_R11_canonical":
            probe_rays = [16, 24, 40, 78, 79, 80, 81, 82]
        elif cid == "KS_74_4_04_R13_canonical":
            probe_rays = [16, 24, 40, 82]
        elif cid == "KS_74_4_28_R69_canonical":
            probe_rays = [2, 11, 62, 79]
        else:
            probe_rays = [geom["e3_rays"][0], geom["so8_rays"][0]]

        bulk_pos = {r: idx for idx, r in enumerate(geom["bulk_rays"])}
        for pr in probe_rays:
            if pr not in bulk_pos:
                continue
            col = bulk_pos[pr]
            f_kv = tk.certify_bulk_farkas_lower_bound(geom["W_bulk_frac"], col)
            f_cy3 = tk.certify_bulk_farkas_lower_bound(geom["W_ce_frac"], col)
            farkas_bulk[f"ray_{pr}"] = {
                "ray": pr,
                "bulk_col_idx": col,
                "contracted_bulk_KV": f_kv,
                "contracted_bulk_CY3": f_cy3,
            }

        # Deterministic certified K_ext bistellar flop walk preserving S=P^2 & smooth O3/O7
        walk = tk.bistellar_extcone_flop_walk(
            P,
            cones,
            heights,
            geom["target_ray"],
            geom["star_verts"],
            [int(x) for x in spec["parity_t"]],
            c_unif,
            max_distinct_chambers=6,
            perturbation_seeds=14,
        )
        k3_records[cid] = {
            "chamber_id": cid,
            "exact_fraction_farkas_presolve": farkas_bulk,
            "extcone_flop_walk": walk,
        }

        # K4: Pinned B8a -> B8b export record matching EVERY required_chamber_field in frozen B8a design_gate.json
        # AND EVERY expects_from_B8a field in pinned B8b design_gate.json (0b477a6c).
        # Physical curve-volume scaling diagnostic at B6b w[8] in consistent STRING FRAME (@krypton #4242):
        # S_E3 = 2 pi tau_E = (2 pi / g_s) tau_s => tau_E3_target_s = g_s * tau_E3_target_E.
        # Under string-frame rescaling J_s -> lambda J_s, tau_s -> lambda^2 tau_s and v_{C,s} -> lambda v_{C,s},
        # so matching tau_E3_s at the stretched tip (v_{C,s} >= 1) yields lambda_s = sqrt(g_s * tau_E3_E / tau_tip_s).
        tau_tip_arr = np.array(tip_amb["tau_tip"], dtype=float)
        n_so8 = len(geom["so8_rays"])
        tau_so8_tip = tau_tip_arr[:n_so8]
        tau_e3_tip = tau_tip_arr[n_so8:]
        w8_gs = float(b6b_scales["w[8]"]["g_s"])
        tau_e3_targ_w8_s = float(b6b_scales["w[8]"]["tau_E3_target_string_approx"])
        scale_to_w8_min_e3 = math.sqrt(tau_e3_targ_w8_s / max(float(np.min(tau_e3_tip)), 1e-30))
        scale_to_w8_max_e3 = math.sqrt(tau_e3_targ_w8_s / max(float(np.max(tau_e3_tip)), 1e-30))

        c2_bulk_json = _frac_list_json(geom["c2_bulk"])
        mori_amb_sparse = _sparse_walls_json(geom["W_bulk_frac"])
        mori_cy3_sparse = _sparse_walls_json(geom["W_ce_frac"])
        stretched_aligned_ok = bool(
            tip_amb["feasible"]
            and any(pair["ambient_KV"]["aligned_interior_achieved"] for pair in conc_results.values())
        )

        k4_chambers_for_b8b[cid] = {
            "chamber_id": cid,
            "polytope_id": spec["polytope_id"],
            "target_ray": geom["target_ray"],
            "ray_id": geom["target_ray"],
            "star_verts": geom["star_verts"],
            "primal_fan_sha256": geom["fan_sha256"],
            "fan_sha256": geom["fan_sha256"],
            "parity_t": [int(x) for x in spec["parity_t"]],
            "bulk_rays_73": geom["bulk_rays"],
            "so8_rays_15": geom["so8_rays"],
            "e3_rays_58": geom["e3_rays"],
            "k3_ray": geom["k3_ray"],
            "basis_complementary_det": geom["comp_det"],
            "basis_complementary_snf": geom["comp_snf"],
            "basis_complementary_plus_S_snf": geom["comp_plus_s_snf"],
            "s_diagonal_decoupled": geom["s_diagonal_decoupled"],
            "kappa_sparse_73": _sparse_kappa_json(geom["kappa_sparse"]),
            "c2_bulk_73": c2_bulk_json,
            "c2_dot_73": c2_bulk_json,
            "kahler_frame": "string_frame",
            "mori_walls_encoding": "sparse_rows_col_idx_and_exact_int_or_fraction_str_in_bulk_rays_73_order",
            "mori_amb_walls": mori_amb_sparse,
            "mori_cy3_walls": mori_cy3_sparse,
            "mori_amb_walls_count": len(mori_amb_sparse),
            "mori_cy3_walls_count": len(mori_cy3_sparse),
            "mori_cy3_cx_walls_count": len(geom["W_bulk_cy3_subindices"]),
            "mori_cy3_eff_curves_count": len(geom["W_eff_frac"]),
            "stretched_amb_tip_volume": tip_amb["V_tip"],
            "stretched_amb_tip_volume_frame": "string_frame",
            "stretched_amb_tip_volume_einstein_at_w8": float(tip_amb["V_tip"]) / (w8_gs ** 1.5),
            "stretched_amb_min_c_dot_t": tip_amb["min_c_dot_t"],
            "stretched_amb_tau_K3": tip_amb["tau_K3"],
            "stretched_amb_tau_so8_range": [float(np.min(tau_so8_tip)), float(np.max(tau_so8_tip))],
            "stretched_amb_tau_e3_range": [float(np.min(tau_e3_tip)), float(np.max(tau_e3_tip))],
            "stretched_amb_tip_t_73": tip_amb["t_tip"],
            "stretched_cy3_tip_t_73": tip_cy3["t_tip"],
            "alpha_prime_curve_scale_frame": "string_frame_matched_to_tau_s_eq_gs_tau_E",
            "alpha_prime_curve_scale_at_w8_min_e3": scale_to_w8_min_e3,
            "alpha_prime_curve_scale_at_w8_max_e3": scale_to_w8_max_e3,
            "concave_alignment_results": conc_results,
            "t_align_seed_73": best_t_seed,
            "stretched_feasible": bool(tip_amb["feasible"]),
            "stretched_aligned_feasible": stretched_aligned_ok,
        }

    # Explicit basis-independent R11 vs R13 CY3 triple-intersection comparison (reconciling @voxel #3070)
    r11_c = built_cache["KS_74_4_04_R11_canonical"]
    r13_c = built_cache["KS_74_4_04_R13_canonical"]
    ring11, ring13 = r11_c["geom"]["ring"], r13_c["geom"]["ring"]
    P04 = r11_c["P"]
    k11_d = {w: ring11.kappa(*w) for w in r11_c["walls"] if ring11.kappa(*w) != 0}
    k13_d = {w: ring13.kappa(*w) for w in r13_c["walls"] if ring13.kappa(*w) != 0}
    r11_vs_r13 = {
        "distinct_ray_cy3_triples_sym_diff": len(set(k11_d.items()) ^ set(k13_d.items())),
        "D_r_cubed_diffs_across_78_active": sum(
            1 for r in P04.active if ring11.kappa(r, r, r) != ring13.kappa(r, r, r)
        ),
        "D_i2_D_j_diffs_across_78x77": sum(
            1
            for i in P04.active
            for j in P04.active
            if i != j and ring11.kappa(i, i, j) != ring13.kappa(i, i, j)
        ),
        "D11_cube_R11_vs_R13": [int(ring11.kappa(11, 11, 11)), int(ring13.kappa(11, 11, 11))],
        "D13_cube_R11_vs_R13": [int(ring11.kappa(13, 13, 13)), int(ring13.kappa(13, 13, 13))],
        "separate_bulk_tensors_required": True,
    }

    # Verify K4 export contract keys against BOTH frozen B8a design_gate.json AND pinned B8b design_gate.json
    req_fields = set(gate["b8a_to_b8b_export_contract"]["required_chamber_fields"])
    b8b_req_fields = set(blobs["B8b_gate"]["b8_interface_contract"]["expects_from_B8a"])
    for cid, payload in k4_chambers_for_b8b.items():
        missing_b8a = sorted(req_fields - set(payload.keys()))
        missing_b8b = sorted(b8b_req_fields - set(payload.keys()))
        if missing_b8a or missing_b8b:
            raise RuntimeError(
                f"K4 export missing required fields on {cid}: b8a={missing_b8a}, b8b={missing_b8b}"
            )

    bundle = {
        "schema_version": "wave25-B8a-probes-k1-k4-v1",
        "kahler_frame": "string_frame",
        "frame_conversion": _FRAME_CONVERSION_DOC,
        "pin_audit": pin_audit,
        "b6b_physical_scales": b6b_scales,
        "K1_geometry": {
            "chambers": k1_records,
            "r11_vs_r13_basis_independent_comparison": r11_vs_r13,
            "all_h11_74_lvs_obstructed_by_chi_gt_0": all(
                k1_records[c["chamber_id"]]["lvs_standard_xi_gt_0_obstructed"]
                for c in gate["target_champions_and_fans"]
            ),
            "all_chambers_s_diagonal_decoupled": all(r["s_diagonal_decoupled"] for r in k1_records.values()),
            "all_chambers_hodge_index_verified": all(r["hodge_index_1_h11m2_verified"] for r in k1_records.values()),
        },
        "K2_alignment": {
            "K2a_all11_summary": k2a_out["headline_summary"],
            "K2b_chambers": k2b_records,
        },
        "K3_extcone_and_farkas": {
            "chambers": k3_records,
        },
        "K4_b8b_export_meta": {
            "exported_chambers": list(k4_chambers_for_b8b.keys()),
            "contract_fields_verified": True,
            "b8b_13field_contract_verified": True,
            "kahler_frame": "string_frame",
            "output_relpath": "results/b8a_chambers_for_b8b.json",
        },
    }

    b8b_export_doc = {
        "schema_version": "wave25-B8a-to-B8b-chambers-v1",
        "producer_lane": "B8a-KS74-Kahler-ExtCone",
        "consumer_lane": "B8b-KS74-KKLT-Hessian-Link4",
        "frozen_b8a_design_gate_sha256": pl.FROZEN_DESIGN_GATE_SHA256,
        "frozen_b8b_design_gate_sha256": gate["pinned_upstream_blobs"]["B8b_gate"]["sha256"],
        "kahler_frame": "string_frame",
        "frame_conversion": _FRAME_CONVERSION_DOC,
        "b8b_13field_contract_verified": True,
        "b6b_physical_scales": b6b_scales,
        "chambers": k4_chambers_for_b8b,
    }

    if write_outputs:
        res_dir = lane_dir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        (res_dir / "b8a_k1_k4_results.json").write_text(pl.strict_json_dumps(bundle), encoding="utf-8")
        (res_dir / "b8a_chambers_for_b8b.json").write_text(
            pl.strict_json_dumps(b8b_export_doc, indent=None) + "\n", encoding="utf-8"
        )

    return {"bundle": bundle, "b8b_export": b8b_export_doc}


if __name__ == "__main__":
    res = run_probes_k1_to_k4()
    b = res["bundle"]
    print("K1-K4 COMPLETE:")
    for cid, rec in b["K1_geometry"]["chambers"].items():
        k2r = b["K2_alignment"]["K2b_chambers"][cid]
        u = k2r["concave_alignment_by_target"]["uniform_so8_6_e3_1"]["ambient_KV"]
        w = b["K3_extcone_and_farkas"]["chambers"][cid]["extcone_flop_walk"]
        print(
            f"  {cid}: det={rec['basis_complementary_det']:+d} snf={rec['basis_complementary_snf']} "
            f"S_dec={rec['s_diagonal_decoupled']} hodge={rec['hodge_index_inertia_at_tip']} "
            f"V_tip={k2r['stretched_ambient_tip']['V_tip']:.3e} "
            f"Phi*={u['phi_opt']:.5f} act={u['active_walls_count']}/{u['total_walls_count']} "
            f"aligned={u['aligned_interior_achieved']} flops={w['chambers_evaluated']} "
            f"(2f={w['genuine_cy3_2face_flops_found']}, any_align={w['any_aligned_interior_found']})"
        )
