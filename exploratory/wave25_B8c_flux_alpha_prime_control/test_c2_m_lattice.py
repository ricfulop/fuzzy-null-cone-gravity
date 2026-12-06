"""Tests for Task C2: exact M-lattice obstructions, Pfaffian bounds, and 16/16 Fraction Farkas duals."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction

import pytest

from task_c2_m_lattice_obstructions import (
    B1B_HANDOFF_REL,
    B1B_HANDOFF_SHA256,
    LANE_DIR,
    SCRATCH_ROOT,
    _build_r11_frst_certified,
    _det_q,
    _dot,
    _facet_normals,
    _load_pinned_scratch,
    _Ring,
    _verify_homogeneous_exact_cone,
)
from verdict import loads_strict_json


def test_c2_m_lattice_and_16_farkas_duals_exact() -> None:
    disk = loads_strict_json((LANE_DIR / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))
    r = disk["ks74_04_r11"]
    assert r["m_star"] == [1, 1, 0, 0]
    assert r["pos_rays_78_82"] == [78, 79, 80, 81, 82]
    assert r["e3_only_spread_exact"] == "35/3"
    assert r["kklt_6_1_spread_exact"] == "101/3"
    assert r["pigeonhole_78_minus_5_lt_74"] is True
    assert r["complementary_det_picZ_index"] == 6
    assert r["stretched_S_curve_H_in_div74_S"] == -3
    assert r["stretched_t_S_upper_bound_on_CY"] == "-1/3"
    assert disk["ks59_03_02_mirror_snf"] == [1, 1, 1, 2]
    assert disk["all_4_r11_neutral_masks_farkas_excluded_on_contracted_bulk"] is True

    # Independently rebuild R11 fan & verify ALL 16 exported rational Farkas duals A^T lam == e_r (no linprog!)
    gate = loads_strict_json((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pins = gate["upstream_immutable_pins"]
    b2c = _load_pinned_scratch(pins["B2_case1_crosswalk_json"]["scratch_relpath"], pins["B2_case1_crosswalk_json"]["sha256"])
    b1bm = _load_pinned_scratch(pins["B1b_case1_p2_marks_json"]["scratch_relpath"], pins["B1b_case1_p2_marks_json"]["sha256"])
    b1bh = _load_pinned_scratch(B1B_HANDOFF_REL, B1B_HANDOFF_SHA256)

    inv = b2c["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    pts = [tuple(int(c) for c in p) for p in inv["primal_points_N"]]
    active = [int(i) for i in inv["active_primal_ray_indices"]]
    cand04 = next(c for c in b1bh["candidates"] if c["polytope_id"] == "KS_74_4_04")
    normals = _facet_normals([tuple(int(c) for c in v) for v in cand04["primal_vertices"]])
    tight = {i: frozenset(u for u, n in enumerate(normals) if _dot(n, pts[i]) == -1) for i in active}
    cones, walls = _build_r11_frst_certified(pts, normals, active, tight)
    r11_sha = hashlib.sha256(json.dumps([list(c) for c in cones], separators=(",", ":")).encode()).hexdigest()
    assert r11_sha == r["primal_fan_sha256"]

    ring = _Ring(pts, cones)
    o7_all = sorted(i for i in active if tuple(c & 1 for c in pts[i]) == (1, 1, 1, 1))
    so8s = sorted(k for k in o7_all if k not in {11, 99})
    e3s = sorted(k for k in active if k not in set(o7_all) | {2, 5, 32})
    div74 = e3s + so8s + [11]

    # Verify independent m*=(1,1,0,0) partition directly
    assert [x for x in e3s if pts[x][0] + pts[x][1] > 0] == [78, 79, 80, 81, 82]
    assert sum(pts[x][0] + pts[x][1] for x in e3s if pts[x][0] + pts[x][1] > 0) == 6
    assert sum(-(pts[x][0] + pts[x][1]) for x in e3s if pts[x][0] + pts[x][1] < 0) == 70
    assert sum(-(pts[x][0] + pts[x][1]) for x in so8s if pts[x][0] + pts[x][1] < 0) == 22
    assert abs(int(_det_q([list(pts[x]) for x in [2, 5, 32, 99]]))) == 6

    wall_list = sorted(walls)
    W_kv_74 = [[ring.A(x, *w) for x in div74] for w in wall_list]
    W_cx_74 = [
        [ring.A(x, *w) for x in div74]
        for w in wall_list
        if sum((ring.A(rho, *w) for rho in set(w) | ring.link[frozenset(w)]), Fraction(0)) > 0
    ]
    c2s = sorted({tuple(sorted((c[i], c[j]))) for c in cones for i in range(4) for j in range(i + 1, 4)})
    W_eff_74 = [
        [ring.kappa(a, b, x) for x in div74]
        for a, b in c2s
        if any(ring.kappa(a, b, k) != 0 for k in ((set(ring.neighbours(a)) | {a}) & (set(ring.neighbours(b)) | {b})))
    ]
    A_bulk_kv = [row[:73] for row in W_kv_74 if row[73] >= 0]
    A_bulk_cy = [row[:73] for row in (W_cx_74 + W_eff_74) if row[73] >= 0]
    assert len(A_bulk_kv) == r["contracted_bulk_kv_rows"]
    assert len(A_bulk_cy) == r["contracted_bulk_cy_rows"]

    for dual_map, A_mat, expected in [
        (r["farkas_duals_contracted_kv"], A_bulk_kv, {"82": "2131", "16": "188", "24": "923", "40": "639"}),
        (r["farkas_duals_contracted_cy"], A_bulk_cy, {"82": "109", "16": "31", "24": "174", "40": "129"}),
    ]:
        assert set(dual_map) == {"82", "16", "24", "40", "78", "79", "80", "81"}
        for r_str, entry in dual_map.items():
            ir = div74.index(int(r_str))
            sparse = []
            for wi, val in entry["sparse_lambda"]:
                assert type(wi) is int and 0 <= wi < len(A_mat)
                sparse.append((wi, Fraction(val)))
            assert all(v > 0 for _, v in sparse)
            assert sum((v for _, v in sparse), Fraction(0)) == Fraction(entry["min_t_lower_bound"])
            for j in range(73):
                col_sum = sum((v * A_mat[wi][j] for wi, v in sparse), Fraction(0))
                assert col_sum == (Fraction(1) if j == ir else Fraction(0))
            if r_str in expected:
                assert entry["min_t_lower_bound"] == expected[r_str]

    # Verify ALL 1,460/1,460 exact Fraction homogeneous Farkas duals & 10/10 exact primal witnesses (zero linprog!)
    assert r["max_t_ratio_scope"] == "exact_fraction_farkas_and_primal_certified_fixed_r11_cone"
    hom_path = LANE_DIR / "results" / "c2_homogeneous_exact_duals.json"
    assert hashlib.sha256(hom_path.read_bytes()).hexdigest() == r["homogeneous_exact_duals_json_sha256"]
    hom_data = loads_strict_json(hom_path.read_text(encoding="utf-8"))
    for key, W_full, exp_per_a, exp_worst in [
        ("homogeneous_CY", W_cx_74 + W_eff_74, {"78": "68", "79": "52", "80": "78", "81": "116/5", "82": "39"}, "78"),
        ("homogeneous_KV", W_kv_74, {"78": "114/17", "79": "472/69", "80": "114/17", "81": "472/69", "82": "171/34"}, "472/69"),
    ]:
        blk = hom_data[key]
        assert len(blk["duals_730"]) == 730 and len(blk["primal_witnesses_5"]) == 5
        best_a: dict[int, Fraction] = {a: Fraction(0) for a in (78, 79, 80, 81, 82)}
        seen = set()
        for a_star, ray_b, sgn, mu_s, nz_pos in blk["duals_730"]:
            assert (a_star, ray_b, sgn) not in seen
            seen.add((a_star, ray_b, sgn))
            ia, ib = div74.index(a_star), div74.index(ray_b)
            Nb = Fraction(1 if ib < 58 else 6)
            mu = Fraction(mu_s)
            acc = [Fraction(0)] * 74
            for ri, val_s in nz_pos:
                assert type(ri) is int and 0 <= ri < len(W_full)
                v = Fraction(val_s)
                assert v > 0
                row = W_full[ri]
                for j in range(74):
                    if row[j]:
                        acc[j] += v * row[j]
            for j in range(74):
                assert acc[j] == ((mu if j == ia else Fraction(0)) - (sgn * Nb if j == ib else Fraction(0)))
            if mu > best_a[a_star]:
                best_a[a_star] = mu
        for a_star in (78, 79, 80, 81, 82):
            assert best_a[a_star] == Fraction(exp_per_a[str(a_star)])
            pw = blk["primal_witnesses_5"][str(a_star)]
            assert type(pw["ray"]) is int and type(pw["sgn"]) is int and pw["sgn"] in (-1, 1)
            ia, ib = div74.index(a_star), div74.index(pw["ray"])
            assert 0 <= ib < 73
            Nb = Fraction(1 if ib < 58 else 6)
            t_vec = [Fraction(x) for x in pw["t_74"]]
            assert t_vec[ia] == Fraction(1)
            for row in W_full:
                assert sum((row[j] * t_vec[j] for j in range(74) if row[j]), Fraction(0)) >= 0
            assert pw["sgn"] * Nb * t_vec[ib] == Fraction(exp_per_a[str(a_star)])
        assert r["max_t_ratio_homogeneous"][key]["worst_N_b_abs_tb_over_t_astar_exact"] == exp_worst

    # Verify all 11/11 B1b marks & cross-check B8a K2a if present in scratch
    assert len(disk["all_11_b1b_marks_exact_m_duals"]) == 11
    obs_9 = [m for m in disk["all_11_b1b_marks_exact_m_duals"] if m["triangulation_independent_obstructed"]]
    assert len(obs_9) == 9
    pf = r["pfaffian_log10_lower_bounds"]
    assert pf["tau_min_1_CY"] > 87.0
    assert pf["tau_min_w8_CY"] > 389.0
    assert pf["tau_min_w8_CY_with_3052_ray82_suppression"] > 398.0

    k2a_path = SCRATCH_ROOT / "wave25-B8a-ks74-kahler-extcone-2026-12-05/results/k2a_lin_equiv_all11.json"
    if k2a_path.exists():
        k2a = loads_strict_json(k2a_path.read_text(encoding="utf-8"))
        hs = k2a["headline_summary"]
        assert hs["KS_74_4_04_R11_exact_spread"] == r["kklt_6_1_spread_exact"]
        assert hs["KS_74_4_04_R11_dual_m"] == r["m_star"]
        assert hs["KS_59_3_02_R7_exact_spread"] == "1"
        assert hs["KS_59_3_02_R7_forced_comp"] == ["3", "3", "3", "120"]
        for mine, theirs in zip(disk["all_11_b1b_marks_exact_m_duals"], k2a["records"]):
            assert mine["polytope_id"] == theirs["parent_polytope_id"]
            assert mine["target_ray"] == theirs["target_ray"]
            assert mine["kklt_6_1_spread_exact"] == theirs["exact_min_kklt_spread"]
            if mine["triangulation_independent_obstructed"]:
                assert mine["m_star"] == theirs["exact_dual_certificate"]["m"]


def test_c2_primal_verifier_rejects_non_unit_sgn_and_nonbulk_ray() -> None:
    """Live regression for @krypton #4567 & @swift-cobalt #4649: refuse sgn!=+-1 & ib>=73."""
    import copy

    gate = loads_strict_json((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pins = gate["upstream_immutable_pins"]
    b2c = _load_pinned_scratch(pins["B2_case1_crosswalk_json"]["scratch_relpath"], pins["B2_case1_crosswalk_json"]["sha256"])
    b1bh = _load_pinned_scratch(B1B_HANDOFF_REL, B1B_HANDOFF_SHA256)
    inv = b2c["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    pts = [tuple(int(c) for c in p) for p in inv["primal_points_N"]]
    active = [int(i) for i in inv["active_primal_ray_indices"]]
    cand04 = next(c for c in b1bh["candidates"] if c["polytope_id"] == "KS_74_4_04")
    normals = _facet_normals([tuple(int(c) for c in v) for v in cand04["primal_vertices"]])
    tight = {i: frozenset(u for u, n in enumerate(normals) if _dot(n, pts[i]) == -1) for i in active}
    cones, walls = _build_r11_frst_certified(pts, normals, active, tight)
    ring = _Ring(pts, cones)
    o7_all = sorted(i for i in active if tuple(c & 1 for c in pts[i]) == (1, 1, 1, 1))
    so8s = sorted(k for k in o7_all if k not in {11, 99})
    e3s = sorted(k for k in active if k not in set(o7_all) | {2, 5, 32})
    div74 = e3s + so8s + [11]
    wall_list = sorted(walls)
    W_cx_74 = [
        [ring.A(x, *w) for x in div74]
        for w in wall_list
        if sum((ring.A(rho, *w) for rho in set(w) | ring.link[frozenset(w)]), Fraction(0)) > 0
    ]
    c2s = sorted({tuple(sorted((c[i], c[j]))) for c in cones for i in range(4) for j in range(i + 1, 4)})
    W_eff_74 = [
        [ring.kappa(a, b, x) for x in div74]
        for a, b in c2s
        if any(ring.kappa(a, b, k) != 0 for k in ((set(ring.neighbours(a)) | {a}) & (set(ring.neighbours(b)) | {b})))
    ]
    W_ce_74 = W_cx_74 + W_eff_74
    hom_cy = loads_strict_json((LANE_DIR / "results" / "c2_homogeneous_exact_duals.json").read_text(encoding="utf-8"))["homogeneous_CY"]

    # Construct @krypton #4567's exact mixed feasible CY point for a*=80:
    # 117/118 * (5/3 * t_81) + 1/118 * t_80 gives t^80 = 1, 6*t^31 = 39!
    i80 = div74.index(80)
    t80 = [Fraction(x) for x in hom_cy["primal_witnesses_5"]["80"]["t_74"]]
    t81 = [Fraction(x) for x in hom_cy["primal_witnesses_5"]["81"]["t_74"]]
    scale81 = Fraction(1) / t81[i80]  # 5/3
    t_mix = [Fraction(117, 118) * (scale81 * t81[j]) + Fraction(1, 118) * t80[j] for j in range(74)]
    assert t_mix[i80] == Fraction(1) and 6 * t_mix[div74.index(31)] == Fraction(39)

    for bad_sgn in (2, True, 1):
        mut = copy.deepcopy(hom_cy)
        mut["primal_witnesses_5"]["80"]["sgn"] = bad_sgn
        mut["primal_witnesses_5"]["80"]["t_74"] = [str(x) for x in t_mix]
        with pytest.raises(ValueError):
            _verify_homogeneous_exact_cone(W_ce_74, div74, mut)

    # Also verify non-bulk S ray (ray 11, ib=73) is strictly rejected on primal side
    mut_s = copy.deepcopy(hom_cy)
    mut_s["primal_witnesses_5"]["80"]["ray"] = 11
    with pytest.raises(ValueError):
        _verify_homogeneous_exact_cone(W_ce_74, div74, mut_s)

    # Regression for @swift-prism #4811: reject non-int / bool / negative / OOB dual row indices ri
    for bad_ri in (True, -1, len(W_ce_74), "1"):
        mut_ri = copy.deepcopy(hom_cy)
        mut_ri["duals_730"][0][4][0][0] = bad_ri
        with pytest.raises(ValueError):
            _verify_homogeneous_exact_cone(W_ce_74, div74, mut_ri)
