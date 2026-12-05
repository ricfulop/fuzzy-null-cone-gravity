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
            sparse = [(int(wi), Fraction(val)) for wi, val in entry["sparse_lambda"]]
            assert all(v > 0 for _, v in sparse)
            assert sum((v for _, v in sparse), Fraction(0)) == Fraction(entry["min_t_lower_bound"])
            for j in range(73):
                col_sum = sum((v * A_mat[wi][j] for wi, v in sparse), Fraction(0))
                assert col_sum == (Fraction(1) if j == ir else Fraction(0))
            if r_str in expected:
                assert entry["min_t_lower_bound"] == expected[r_str]

    # Verify Pfaffian bounds & cross-check B8a K2a if present in scratch
    pf = r["pfaffian_log10_lower_bounds"]
    assert pf["tau_min_1_CY"] > 87.0
    assert pf["tau_min_4p3956_w8_CY"] > 389.0
    assert pf["tau_min_4p3956_w8_CY_with_3052_ray82_suppression"] > 398.0

    k2a_path = SCRATCH_ROOT / "wave25-B8a-ks74-kahler-extcone-2026-12-05/results/k2a_lin_equiv_all11.json"
    if k2a_path.exists():
        k2a = loads_strict_json(k2a_path.read_text(encoding="utf-8"))
        hs = k2a["headline_summary"]
        assert hs["KS_74_4_04_R11_exact_spread"] == r["kklt_6_1_spread_exact"]
        assert hs["KS_74_4_04_R11_dual_m"] == r["m_star"]
        assert hs["KS_59_3_02_R7_exact_spread"] == "1"
        assert hs["KS_59_3_02_R7_forced_comp"] == ["3", "3", "3", "120"]
