"""Unit tests for W49-XCOSMO probes P2a (pq_selection.py), P2c (axion_relic.py) and P2d (singlet.py).

Fast: no child processes, no full relic grid.  W48/W47 sources are read as text by singlet.py only.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import axion_relic as ar  # noqa: E402
import pq_selection as pq  # noqa: E402
import singlet as sg  # noqa: E402

FERMS = pq.SM_FERMIONS + pq.vl_fermions()

# (2N, E) per W48 row, pillar_m1.py:117-186; recomputed by hand from the species content.
EXPECTED = {
    "PQ_A_KSVZ_1D_left": (Fr(1), Fr(1, 3)),
    "PQ_E_KSVZ_Q1_minus_D1": (Fr(1), Fr(4, 3)),
    "PQ_B_KSVZ_2D_sym": (Fr(2), Fr(2, 3)),
    "PQ_C_KSVZ_1Q": (Fr(2), Fr(5, 3)),
    "PQ_D_KSVZ_all_2Q2D": (Fr(6), Fr(4)),
    "PQ_F_DFSZ_I_SM": (Fr(6), Fr(8)),
    "PQ_G_DFSZ_II_SM": (Fr(6), Fr(2)),
    "PQ_H_DFSZ_cubic_SM": (Fr(3), Fr(4)),
}


def _table(rid: str) -> dict:
    spec = pq.ROW_TABLES[rid]
    if spec["kind"] == "KSVZ":
        return pq.ksvz_table(spec["dirac"])
    return pq.dfsz_table(spec["x"][0], spec["x"][1], spec["lepton"])[0]


@pytest.fixture(scope="module")
def pq_run() -> dict:
    return pq.run()


@pytest.fixture(scope="module")
def sg_run() -> dict:
    return sg.run()


# ---------------------------------------------------------------- P2a anomaly integers


@pytest.mark.parametrize("rid", sorted(EXPECTED))
def test_anomaly_integers(rid: str) -> None:
    two_n, e_an = pq.anomalies(FERMS, _table(rid))
    assert (two_n, e_an) == EXPECTED[rid]
    assert abs(two_n).denominator == 1


def test_ndw_one_only_for_rows_a_and_e() -> None:
    ones = sorted(rid for rid in EXPECTED if abs(pq.anomalies(FERMS, _table(rid))[0]) == 1)
    assert ones == ["PQ_A_KSVZ_1D_left", "PQ_E_KSVZ_Q1_minus_D1"]


def test_anomaly_independent_of_chirality_split() -> None:
    base = pq.anomalies(FERMS, pq.ksvz_table({"Q1": (Fr(1), Fr(0)), "D1": (Fr(-1), Fr(0))}))
    for sq in pq.splittings(Fr(1)):
        for sd in pq.splittings(Fr(-1)):
            assert pq.anomalies(FERMS, pq.ksvz_table({"Q1": sq, "D1": sd})) == base


def test_dfsz_yukawas_pq_invariant() -> None:
    for x_u, x_d, lep in ((Fr(-1), Fr(1), "I"), (Fr(-1), Fr(1), "II"), (Fr(0), Fr(1), "I")):
        f, s = pq.dfsz_table(x_u, x_d, lep)
        assert f["q"] + f["uc"] + s["Hu"] == 0          # q uc H_u
        assert f["q"] + f["dc"] - s["Hd"] == 0          # q dc H_d*
        lep_h = s["Hd"] if lep == "I" else s["Hu"]
        assert f["l"] + f["ec"] - lep_h == 0            # l ec H_d* (I) or l ec H_u* (II)


# ---------------------------------------------------------------- P2a operator charges and A6


def test_op_key_is_order_independent() -> None:
    assert pq.op_key("Q1 dc Hc") == pq.op_key("dc Q1 Hc")
    assert pq.op_key("Q1 dc Hc") != pq.op_key("Q1 dc H")


def test_row_e_w48_chirality_forbids_q1_width_ops() -> None:
    res = pq.analyse(_table("PQ_E_KSVZ_Q1_minus_D1"), "KSVZ")
    assert res["w48_ops_forbidden"] == ["Q1 dc Hc", "Q1 uc H"]
    assert res["decay"]["Q1"]["renormalizable_decay_path"]
    assert any(pq.op_key(w) == pq.op_key("q Q1c") for w in res["decay"]["Q1"]["direct_ops_with_SM"])
    assert res["baryon_violating_allowed_ops"] == []


def test_row_e_alternative_splitting_allows_w48_ops() -> None:
    res = pq.analyse(pq.ksvz_table({"Q1": (Fr(0), Fr(-1)), "D1": (Fr(-1), Fr(0))}), "KSVZ")
    assert res["all_w48_width_ops_allowed"] and res["all_vl_have_decay_path"]


def test_row_a_width_ops_allowed() -> None:
    res = pq.analyse(_table("PQ_A_KSVZ_1D_left"), "KSVZ")
    assert res["all_w48_width_ops_allowed"] and res["all_vl_have_decay_path"]


def test_a6_flags(pq_run: dict) -> None:
    a6 = pq_run["A6"]
    assert a6["i_row_mismatch"] is False
    assert a6["ii_fires_w48_chirality"] is True
    assert a6["ii_fires_any_consistent_chirality_reading"] is False
    assert a6["iii_fires_w48_chirality"] is False
    assert a6["iii_fires_any_consistent_chirality_reading"] is False
    assert a6["iv_fires"] is False
    assert a6["fires"] is True and a6["fires_any_consistent_chirality_reading"] is False


def test_axion_quality_n_min() -> None:
    assert [pq.n_min(fa) for fa in (8.68e10, 1.23e11, 2.22e11, 1.0e12)] == [12, 13, 13, 14]
    # theta_bar(n) is monotone in n here since phi_norm f_a << M_P
    assert pq.theta_shift(13, 1.23e11) < 1.0e-10 < pq.theta_shift(12, 1.23e11)


# ---------------------------------------------------------------- P2c misalignment physics


def test_harmonic_limit_theta_squared() -> None:
    om = ar.solve_omega(np.array([1.0e11, 1.0e12]), np.array([0.01, 0.02]), "w48", "w48_table")["omega"]
    ratio = om[:, 1] / om[:, 0]
    assert np.all(np.abs(ratio / 4.0 - 1.0) < 2.0e-4)


@pytest.mark.parametrize("chi_model", ar.CHI_MODELS)
@pytest.mark.parametrize("g_model", ar.G_MODELS)
def test_harmonic_limit_fa_scaling_seven_sixths(chi_model: str, g_model: str) -> None:
    # chi ~ T^-n with n = 8.16 and constant g_*: Omega ~ f_a^((6+n)/(4+n)) = f_a^1.1645 ~ f_a^(7/6)
    fa = np.array([1.0e11, 1.0e12, 1.0e13])
    om = ar.solve_omega(fa, np.array([0.01]), chi_model, g_model)["omega"][:, 0]
    slopes = np.diff(np.log(om)) / np.diff(np.log(fa))
    assert np.all(np.abs(slopes - 7.0 / 6.0) < 0.02)


def test_rk4_matches_dop853() -> None:
    rk = ar.solve_omega(np.array([2.0e11]), np.array([1.0]), "w48", "w48_table")["omega"][0, 0]
    dp = ar.dop853_single(2.0e11, 1.0, "w48", "w48_table")
    assert abs(rk / dp - 1.0) < 1.0e-5


def test_isocurvature_hmax_formula() -> None:
    fa = np.array([1.0e12])
    slope = np.array([2.0])
    h = ar.h_max_from_slope(fa, slope)[0]
    p_iso = (h / (2.0 * math.pi * fa[0])) ** 2 * slope[0] ** 2
    assert abs(p_iso / (p_iso + ar.A_S) / ar.BETA_ISO_MAX - 1.0) < 1.0e-12


# ---------------------------------------------------------------- P2d singlet algebra


@pytest.mark.parametrize("lam_s", sg.LAMBDA_S_VALUES)
def test_gamma_s_independent_of_lambda_s(lam_s: float) -> None:
    p = sg.singlet_point(lam_s)
    assert p["Gamma_rel_diff"] < 1.0e-12
    assert abs(p["Gamma_S_goldstone_GeV"] - 0.05 * 1.0e7 / (4.0 * math.pi)) < 1.0e-6
    assert p["tau_S_s"] < 0.1


def test_gamma_identity_exact() -> None:
    assert all(v["equal"] for v in sg.exact_gamma_identity().values())


def _second_derivative_exact(f, x: list, i: int) -> Fr:
    """Exact d^2 f / d x_i^2 for a polynomial of degree <= 5 (Richardson on central differences)."""
    def d2(h: Fr) -> Fr:
        up = list(x)
        dn = list(x)
        up[i] += h
        dn[i] -= h
        return (f(up) - 2 * f(x) + f(dn)) / (h * h)
    return (4 * d2(Fr(1)) - d2(Fr(2))) / 3


def test_thermal_mass_coefficient_from_potential() -> None:
    # V = lH |H|^4 + (1/2) lHS |H|^2 S^2 + (1/4) lS S^4 (W47 rge_core.py:183), |H|^2 = (h1^2+..+h4^2)/2.
    lh, lhs, ls = Fr(13, 100), Fr(3, 1000), Fr(7, 10000)

    def v(phi: list) -> Fr:
        hh = sum(c * c for c in phi[:4]) / 2
        s = phi[4]
        return lh * hh * hh + lhs * hh * s * s / 2 + ls * s ** 4 / 4

    def trace_hessian(s: Fr) -> Fr:
        x = [Fr(0)] * 4 + [s]
        return sum(_second_derivative_exact(v, x, i) for i in range(5))

    # high-T mass of S: Pi_S / T^2 = (1/24) d^2 Tr(M^2) / dS^2 (bosons only couple to S here)
    coeff = (trace_hessian(Fr(1)) - 2 * trace_hessian(Fr(0)) + trace_hessian(Fr(-1))) / 24
    assert coeff == lhs / 6 + ls / 4


def test_tc_and_treh_values() -> None:
    lo = sg.singlet_point(5.0e-7)
    hi = sg.singlet_point(0.04)
    assert lo["T_c_below_T_reh"] and lo["T_reh_over_T_c"] > 100.0
    assert abs(lo["T_c_GeV"] / 9.7285077e8 - 1.0) < 1.0e-6
    assert abs(lo["T_reh_GeV"] / 1.6828886e11 - 1.0) < 1.0e-6
    assert abs(hi["T_c_GeV"] / 4.4804666e7 - 1.0) < 1.0e-6
    pi_c = lo["thermal_mass_coeff_Pi_over_T2"]
    assert abs(lo["T_c_GeV"] - 1.0e7 / math.sqrt(2.0 * pi_c)) < 1.0e-3


def test_a9_flags(sg_run: dict) -> None:
    a9 = sg_run["A9"]
    assert a9["fires"] is True


# ---------------------------------------------------------------- outputs and hygiene


def _strict_load(text: str):
    def bad(tok: str):
        raise ValueError(tok)
    return json.loads(text, parse_constant=bad)


@pytest.mark.parametrize("mod,name", [(pq, "pq_selection.json"), (sg, "singlet.json")])
def test_results_reproduce_byte_exactly(mod, name: str) -> None:
    path = LANE / "results" / name
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    _strict_load(text)
    assert mod.dump(mod.run()) == text


def test_axion_local_json_strict() -> None:
    path = LANE / "results" / "axion_relic_local.json"
    if not path.exists():
        pytest.skip("results/axion_relic_local.json not generated yet")
    with open(path, encoding="utf-8") as fh:
        data = _strict_load(fh.read())
    assert data["A8"]["fires"] in (True, False)


MY_FILES = ["pq_selection.py", "axion_relic.py", "singlet.py", "tests/test_probe2.py", "lean/PQSelection.lean",
            "lean/PQSelection.mutations.json", "notes/d2_notes.md", "results/pq_selection.json",
            "results/singlet.json", "results/axion_relic_local.json"]


@pytest.mark.parametrize("rel", MY_FILES)
def test_hygiene(rel: str) -> None:
    path = LANE / rel
    if not path.exists():
        pytest.skip(rel + " not present")
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    banned = bytes([111, 114, 120]).decode()
    assert banned not in text.lower()
    for root in ("Users", "home", "private", "tmp", "var/folders"):
        assert "/" + root + "/" not in text
    if rel.endswith(".json"):
        _strict_load(text)
