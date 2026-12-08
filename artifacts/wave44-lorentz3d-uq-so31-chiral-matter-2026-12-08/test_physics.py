"""Physics tests: small live recomputations of every load-bearing claim plus consistency of the stored records.

Live checks use the same library (common.py) at small levels; record checks read results/*.json, re-apply the
frozen reducer and compare against the preregistered expectation.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import verdict as V  # noqa: E402

RESULTS = HERE / "results"
EXPECTED_LABEL = "OBSTRUCTED_3D_EXACT_NOGO"


def load(name: str) -> dict:
    return C.read_json(RESULTS / name)


# ---------------------------------------------------------------------------
# Live: the 15 commutators, closed forms, Hopf structure
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("kind", ["A", "B", "B1"])
def test_fifteen_commutators_eleven_exact_four_deformed(kind):
    p = 11
    for names in (("g",), ("g", "f"), ("g", "g")):
        m = C.product(names, p, kind) if len(names) > 1 else C.particle(names[0], p, kind)
        defects = C.defect_ops(m)
        assert len(defects) == 15
        a, b = C.weights(m)
        for name, d in defects.items():
            if not C.pair_is_deformed(name):
                assert C.opnorm(d) <= 1e-12, (kind, names, name)
                continue
            da = np.array([float(C.delta_mp(x, p, kind)) for x in a])
            db = np.array([float(C.delta_mp(x, p, kind)) for x in b])
            closed = np.max(np.abs(da + db)) if name in ("Lx,Ly", "Kx,Ky") else np.max(np.abs(da - db))
            assert abs(C.opnorm(d) - closed) <= 1e-12 * max(1.0, closed), (kind, names, name)


def test_defect_constant_42_and_10():
    p = 4001
    for kind, c in (("A", math.pi ** 2), ("B", math.pi ** 2), ("B1", 1.0)):
        assert abs(abs(float(C.delta_mp(4, p, kind))) * p * p / c - 42.0) < 1e-4
        assert abs(abs(float(C.delta_mp(2.5, p, kind))) * p * p / c - 10.0) < 1e-4
        assert float(C.delta_mp(0.5, p, kind)) == 0.0


@pytest.mark.parametrize("kind", ["A", "B"])
def test_hopf_closure_and_coassociativity(kind):
    p = 9
    left = C.product(("g", "f", "f"), p, kind, "left")
    right = C.product(("g", "f", "f"), p, kind, "right")
    for key in C.KEYS:
        assert np.max(np.abs(left[key] - right[key])) <= 1e-12, key
    # [E, F] = [2 X_z]_q on the coproduct module, both factors
    for sec in ("A", "B"):
        e, f, z = left["E" + sec], left["F" + sec], left[sec + "z"]
        target = np.diag([C.qnum(2 * w, p, kind) for w in np.diag(z).real])
        assert np.max(np.abs(e @ f - f @ e - target)) <= 1e-11, sec


@pytest.mark.parametrize("kind", ["A", "B"])
def test_r_matrix_intertwines_coproduct(kind):
    p = 9
    m1, m2 = C.particle("g", p, kind), C.particle("f", p, kind)
    r = C.r_double(m1, m2, p, kind)
    d12, d21 = C.coprod(m1, m2, p, kind), C.coprod(m2, m1, p, kind)
    perm = C.flip(m1["Az"].shape[0], m2["Az"].shape[0])
    for key in C.KEYS:
        lhs = perm @ r @ d12[key]
        rhs = d21[key] @ perm @ r
        assert np.max(np.abs(lhs - rhs)) <= 1e-11 * max(1.0, np.max(np.abs(lhs))), key


# ---------------------------------------------------------------------------
# Live: UV no-go, compact control, IR bound
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("kind", ["A", "B"])
def test_lorentz_star_forms_isotropic_and_split(kind):
    p = 9
    for name in ("dirac", "g"):
        m = C.particle(name, p, kind)
        res = C.invariant_forms(m, C.STAR_LORENTZ)
        assert len(res["forms"]) == 2, name
        iso = C.structural_isotropic(m, C.STAR_LORENTZ)
        assert len(iso) == m["Az"].shape[0] - (2 if name == "g" else 0)
        for g in res["forms"]:
            assert C.invariance_residual(m, C.STAR_LORENTZ, g) <= 1e-12
            for u in iso:
                assert abs(g[u, u]) <= 1e-13
            pos, neg, _zero = C.inertia(g)
            assert pos == neg, (name, pos, neg)


@pytest.mark.parametrize("kind", ["A", "B"])
def test_compact_star_positive_control(kind):
    p = 9
    m = C.particle("g", p, kind)
    res = C.invariant_forms(m, C.STAR_COMPACT)
    val, _g = C.best_margin(res["forms"])
    assert val > 1e-3


def test_ir_bound_is_level_independent():
    for p in (9, 41):
        for names, lb in ((("f",), 1.0), (("g",), 4.0), (("g", "f"), 5.0), (("g", "g"), 8.0)):
            m = C.product(names, p, "A") if len(names) > 1 else C.particle(names[0], p, "A")
            a, b = C.weights(m)
            assert abs(2.0 * float(np.max(np.abs(a - b))) - lb) < 1e-12
            _lops, kops = C.cartesian(m)
            eig = np.linalg.eigvals(kops[2])
            assert abs(float(np.max(np.abs(eig.imag))) * 2.0 - lb) < 1e-9


# ---------------------------------------------------------------------------
# Live: chirality, Koszul signs, Theorem A
# ---------------------------------------------------------------------------
def test_no_mirror_components_in_chiral_products():
    for kind in ("A", "B"):
        m = C.product(("g", "f", "f"), 7, kind)
        _a, b = C.weights(m)
        assert np.allclose(b, np.round(b)), kind
        gamma_b = np.exp(2j * math.pi * b)
        assert np.max(np.abs(gamma_b - 1.0)) <= 1e-12


def test_koszul_signs_and_ghost_totals():
    def tri(n):
        return n * (n - 1) // 2

    dims = [1, 1, 1, 2, 2, 5, 5, 14, 14]
    for n in range(40):
        assert tri(n) % 2 == (n // 2) % 2
    pairs = [(a, b) for a in range(9) for b in range(9) if a + b]
    naive = sum(dims[a] * dims[b] for a, b in pairs if (a // 2 + b // 2) % 2)
    full = sum(dims[a] * dims[b] for a, b in pairs if a % 2 and b % 2)
    graded = sum(dims[a] * dims[b] for a, b in pairs if (tri(a) + tri(b) + a // 2 + b // 2) % 2)
    assert (naive, full, graded) == (1012, 484, 0)


def test_theorem_a_identity_six_directions_live():
    _basis, gens = C.qgn_single(4, 8)
    lops, kops = gens[:3], gens[3:]
    values = []
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            c = 3 - a - b
            y = C.EPS[(b, a, c)] * kops[c]
            comm = lops[b] @ kops[a] - kops[a] @ lops[b]
            assert np.max(np.abs(comm - 1j * y)) <= 1e-12
            st = C.theorem_a_stats(kops[a], y, lops[b], "bw")
            assert st["identity_residual_rel"] <= 1e-12
            assert st["d_norm"] >= st["l_norm"]
            values.append(st["d_norm"])
    assert (max(values) - min(values)) / np.mean(values) <= 1e-12


# ---------------------------------------------------------------------------
# Records
# ---------------------------------------------------------------------------
def test_verdict_record_matches_frozen_reducer():
    summary = load("summary.json")
    ver = load("verdict.json")
    out = V.reduce(summary)
    assert out["label"] == ver["label"] == EXPECTED_LABEL
    assert ver["matches_preregistered"] is True
    f = out["flags"]
    for d in ("A", "B"):
        assert f[f"CONSTRUCTIVE_{d}"] and f[f"NOGO_CERT_{d}"]
        assert not f[f"UV_UNITARY_{d}"] and not f[f"IR_UNITARY_{d}"]
    assert f["COMMON"] and f["LEAN_OK"] and f["THEOREM_A_3D_OK"] and f["NOGO_EXACT"]
    b1 = ver["diagnostic_B1_flags_not_gating"]
    assert b1["CONSTRUCTIVE"] and b1["NOGO_CERT"] and not b1["UV_UNITARY"] and not b1["IR_UNITARY"]


def test_comm15_records_scaling_and_closed_form():
    s1 = load("s1_hopf_comm15.json")
    for kind in C.KINDS:
        d = s1[kind]
        assert -2.05 <= V.scaling_slope(d["gg_worst_by_rung"]) <= -1.95
        assert -2.05 <= V.scaling_slope(d["gf_worst_by_rung"]) <= -1.95
        assert d["exact_commutators_max_abs"] <= 1e-14 and d["closed_form_max_abs"] <= 1e-14
        for row in d["comm15_rows"]:
            assert row["f"]["worst_numeric"] <= 1e-14
            assert sorted(row["gg"]["deformed_pairs_above_1e-14"]) == ["Kx,Ky", "Lx,Ky", "Lx,Ly", "Ly,Kx"]
    assert s1["A"]["lorentz_star_orientation"] == "anti_compatible"
    assert s1["B"]["lorentz_star_orientation"] == "compatible"
    assert abs(s1["A"]["gg_times_p2_top"] / math.pi ** 2 - 42.0) < 1e-3
    assert abs(s1["B1"]["gg_times_p2_top"] - 42.0) < 1e-3


def test_unitarity_records():
    s2 = load("s2_unitarity.json")
    for kind in C.KINDS:
        d = s2[kind]
        assert not any(d["posdef_by_rung"]) and all(d["certificate_by_rung"])
        assert d["ir_herm_lb_by_module_top"] == {"f": 1.0, "g": 4.0, "gf": 5.0, "gg": 8.0}
        assert set(d["ir_herm_lb_by_rung"]) == {8.0}
        assert d["random_inner_product_min_ratio"] >= 1.0
        assert d["compact_margin_min"] > 0.0
        assert d["lorentz_margin_max"] <= 1e-9
        assert d["singlet_dim_top"]["g_g"] == 2 and d["singlet_dim_top"]["g"] == 0


def test_chirality_sewing_area_records():
    s3 = load("s3_chirality_sewing_area.json")
    assert s3["matter"]["anomaly_sums_zero"] and s3["matter"]["inv1_charges_agree"]
    assert s3["matter"]["sums"]["components"] == 48
    for kind in C.KINDS:
        d = s3[kind]
        assert d["chirality"]["mirror_components_total"] == 0 and d["chirality"]["weyl_intertwiner_dim"] == 0
        sw = d["sewing"]
        assert set(sw["naive_ghosts_per_area"]) == {1012} and set(sw["fullword_ghosts_per_area"]) == {484}
        assert set(sw["mixed_naive_ghosts_per_area"]) == {102} and set(sw["mixed_fullword_ghosts_per_area"]) == {48}
        assert sw["graded_ghosts_total"] == 0 and sw["mixed_graded_ghosts_total"] == 0
        assert abs(d["area"]["alpha_local_top"] - 1.0) <= 0.01


def test_theorem_a_records():
    s4 = load("s4_theorem_a_3d.json")
    g = s4["gate_fields"]
    assert len(g["d_norm_by_instance"]) == len(g["l_norm_by_instance"]) == 144
    assert all(d > l for d, l in zip(g["d_norm_by_instance"], g["l_norm_by_instance"]))
    assert all(t >= f for t, f in zip(g["transverse_sq_by_single_rung"], g["transverse_floor_by_single_rung"]))
    assert g["identity_residual_max"] <= 1e-12 and g["direction_spread_max"] <= 1e-12
    for row in s4["hopf_trace_diagnostic"]:
        assert row["trace_identity_rel_max"] <= 1e-12
