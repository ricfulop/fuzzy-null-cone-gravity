"""Unit tests for W49-XCOSMO probes P3a (supertrace.py) and P1d (w261r2_audit.py).

Fast: no child processes.  W47 results.json is read as data for masses and scales.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import supertrace as st  # noqa: E402
import w261r2_audit as wa  # noqa: E402

W47_RESULTS = REPO / "exploratory" / "wave47_desert_complete_stability_unification_neutrinos" / "results.json"
G3 = {"g3_at_TOP": 1.1651599142857143, "g3_at_M_VL": 0.67}


@pytest.fixture(scope="module")
def w47() -> dict:
    return json.loads(W47_RESULTS.read_text(encoding="utf-8"))


def _info(w47: dict, arch: str) -> dict:
    rec = w47["C1"][arch + "_benchmark"]
    return {"W": int(rec["species"]["W"]), "M_VL_GeV": float(rec["unification"]["M_VL_GeV"]),
            "M_U_GeV": float(rec["unification"]["M_U_GeV"]),
            "ceiling_100p5_GeV": float(rec["species"]["ceiling_alpha100p5_GeV"])}


# ---------------------------------------------------------------- Euler-Heisenberg coefficients

def test_euler_heisenberg_a1_a2_exact() -> None:
    eh = wa.euler_heisenberg_lagrangian_coefficients()
    assert (eh["dirac"]["a1"], eh["dirac"]["a2"]) == (Fr(1, 90), Fr(7, 360))
    assert (eh["complex_scalar"]["a1"], eh["complex_scalar"]["a2"]) == (Fr(7, 1440), Fr(1, 1440))


def test_hmrv_map_and_bds08_beta() -> None:
    lit = wa.literature_coefficients()
    assert (lit["dirac"]["g2"], lit["dirac"]["f2"], lit["dirac"]["beta"]) == (Fr(11, 45), Fr(-1, 15), Fr(1, 360))
    assert (lit["complex_scalar"]["g2"], lit["complex_scalar"]["f2"], lit["complex_scalar"]["beta"]) == (
        Fr(2, 45), Fr(1, 30), Fr(-1, 720))
    for sp in ("dirac", "complex_scalar"):
        a1, a2 = lit[sp]["a1"], lit[sp]["a2"]
        assert lit[sp]["g2"] == 8 * (a1 + a2) and lit[sp]["f2"] == 8 * (a1 - a2)


def test_w48_coefficient_ratios() -> None:
    rows = {(r["spin"], r["coefficient"]): r for r in wa.coefficient_comparison()}
    assert rows[("dirac_fermion", "g2")]["w48_over_literature"] == "4"
    assert rows[("dirac_fermion", "f2")]["w48_over_literature"] == "4"
    assert rows[("complex_scalar", "g2")]["w48_over_literature"] == "11/2"
    assert rows[("complex_scalar", "f2")]["w48_over_literature"] == "2"
    assert rows[("dirac_fermion", "beta")]["w48_over_literature"] == "-1"
    assert rows[("complex_scalar", "beta")]["w48_over_literature"] == "-1"
    assert rows[("real_scalar", "g2")]["agree"] and rows[("weyl_fermion", "beta")]["agree"]
    assert sum(1 for r in rows.values() if not r["agree"]) == 6


def test_literature_shift_normalization() -> None:
    f = {"spin": "dirac_fermion", "n_real_dof": 36, "sum_Nc_Q2": 4.0, "sum_Nc_Q4": 4.0 / 3.0, "db1_1L": [0.8, 4.0, 4.0]}
    a = 0.03
    sh = wa.field_shift_phys(f, 1.0e16, (a, a, a), "literature")
    alpha_em = 1.0 / ((5.0 / 3.0) / a + 1.0 / a)
    assert sh["g_2"] == pytest.approx((11.0 / 45.0) * (4.0 / 3.0) * alpha_em ** 2 / 1.0e64, rel=1e-14)
    assert sh["beta"] == pytest.approx((1.0 / 360.0) / math.pi * 4.0 * alpha_em / 1.0e32, rel=1e-14)
    w48 = wa.field_shift_phys(f, 1.0e16, (a, a, a), "w48")
    assert w48["g_2"] / sh["g_2"] == pytest.approx(4.0, rel=1e-14)
    assert w48["beta"] / sh["beta"] == pytest.approx(-1.0, rel=1e-14)


def test_unit_round_trip() -> None:
    hat = {"g_2": 2.0, "f_2": 0.4, "g_3": 0.05, "beta": 0.29, "c_R2": 0.0, "c_hpsi": 1.0, "c_R2F2": 0.015,
           "c_hh": 0.0, "c_4psi": 1.0}
    back = wa.phys_to_hat(wa.hat_to_phys(hat, 3.29e15), 3.29e15)
    for k, v in hat.items():
        assert back[k] == pytest.approx(v, rel=1e-14, abs=0.0)


# ---------------------------------------------------------------- scale-consistent rule

def test_scale_consistent_rule_drops_every_benchmark_field(w47: dict) -> None:
    for arch in ("C1a_N1", "C1a_N2"):
        m_u = float(w47["C1"][arch + "_benchmark"]["unification"]["M_U_GeV"])
        for m_eff in (m_u, wa.SMG):
            fields = wa.actual_fields(arch, 3.1622776601683794e-4, w47, 2.2218079604e11)
            masses = [m for f in fields for m in f["actual_masses_GeV"]]
            assert masses and all(m < m_eff / 10.0 for m in masses)
            assert not any(m >= m_eff for m in masses)


def test_scale_consistent_rule_keeps_heavy_field() -> None:
    f = {"spin": "complex_scalar", "n_real_dof": 4, "sum_Nc_Q2": 1.0, "sum_Nc_Q4": 1.0, "db1_1L": [0.1, 1.0 / 6.0, 0.0]}
    m, m_eff, a = 2.0e16, 1.0e16, 0.03
    contributes = m >= m_eff
    sh = wa.field_shift_phys(f, m, (a, a, a), "literature")
    assert contributes and sh["g_2"] > 0.0 and sh["beta"] < 0.0


def test_n2_majorana_split(w47: dict) -> None:
    fields = {f["name"]: f for f in wa.actual_fields("C1a_N2", 3.16e-4, w47, 2.2218079604e11)}
    nf = fields["N_1_N_2_N_3_weyl"]
    assert nf["actual_masses_GeV"] == [2.0e11, 8.0e11, 3.0e12]
    assert [s["n_real_dof"] for s in nf["split"]] == [1, 1, 1] and nf["field"]["n_real_dof"] == 3


# ---------------------------------------------------------------- supertrace counts

STAIRS = {
    ("w48_content", "C1a_N1"): [-68, -68, -67, -139, -134, -130],
    ("w48_content", "C1a_N2"): [-62, -62, -61, -133, -135, -133, -135, -134, -136],
    ("dof_complete", "C1a_N1"): [-67, -67, -66, -138, -137, -133, -129],
    ("dof_complete", "C1a_N2"): [-61, -61, -60, -132, -131, -133, -131, -133, -135],
    ("dof_complete_fa_1e12", "C1a_N1"): [-67, -67, -66, -138, -137, -133, -129],
    ("dof_complete_fa_1e12", "C1a_N2"): [-61, -61, -60, -132, -134, -133, -131, -133, -135],
}
UV = {"w48_content": (-130, -136, 410, 404), "dof_complete": (-129, -135, 411, 405),
      "dof_complete_fa_1e12": (-129, -135, 411, 405)}


@pytest.mark.parametrize("variant", st.VARIANTS)
def test_staircases_uv_and_species(w47: dict, variant: str) -> None:
    for i, arch in enumerate(("C1a_N1", "C1a_N2")):
        for ls in st.LAMBDA_S_VALUES:
            b = st.budget(arch, variant, ls, _info(w47, arch), G3, 2.2218079604e11)
            assert b["staircase_Str_M0"] == STAIRS[(variant, arch)]
            assert b["Str_M0_uv"] == UV[variant][i]
            assert b["W"] == UV[variant][2 + i] == b["n_s_uv"] + 3 * b["n_Weyl_uv"] + 144
            assert b["n_F_uv"] == 168 and b["n_B_uv"] - 24 == b["n_s_uv"]
            assert b["no_rung_reaches_zero"] and b["max_rung_Str_M0"] <= -60
            assert b["Str_M2_exact_rational_vs_float_rel"] < 1e-12


def test_w48_content_supertraces_match_printed(w47: dict) -> None:
    n1 = st.budget("C1a_N1", "w48_content", 0.04, _info(w47, "C1a_N1"), G3, 2.2218079604e11)
    n2 = st.budget("C1a_N2", "w48_content", 0.04, _info(w47, "C1a_N2"), G3, 2.2218079604e11)
    assert f"{n1['Str_M2_total_GeV2']:.3e}" == "4.100e+25" and f"{n2['Str_M2_total_GeV2']:.3e}" == "-1.818e+25"
    assert f"{n1['Str_M4_total_GeV4']:.3e}" == "3.290e+50" and f"{n2['Str_M4_total_GeV4']:.3e}" == "-1.618e+50"
    assert round(n1["totals"]["uv_MU_tuning_digits"], 2) == 110.56
    assert round(n2["totals"]["uv_MP_tuning_digits"], 2) == 119.48


def test_saxion_threshold_convention(w47: dict) -> None:
    b = st.budget("C1a_N1", "dof_complete", 0.04, _info(w47, "C1a_N1"), G3, 2.2218079604e11)
    pq = b["pq_sector"]
    assert pq["saxion_mass_GeV"] == pytest.approx(math.sqrt(0.08) * 2.2218079604e11, rel=1e-15)
    assert pq["pq_tree_GeV4"] == pytest.approx(-0.01 * 2.2218079604e11 ** 4, rel=1e-15)
    assert pq["axion_mass_over_QCD_rung_scale"] < 1e-12


def test_species_ceiling_formula(w47: dict) -> None:
    for arch in ("C1a_N1", "C1a_N2"):
        info = _info(w47, arch)
        assert st.species_ceiling(info["W"]) == pytest.approx(info["ceiling_100p5_GeV"], rel=1e-10)
    assert st.species_ceiling(411) < st.species_ceiling(410)


# ---------------------------------------------------------------- two-loop QCD RG identity

def test_qcd_rg_identity_exact() -> None:
    r = st.qcd_rg_identity()
    assert r["log_coefficient"] == 0 and r["log2_coefficient"] == 0 and r["beta_constant_B"] == 32
    assert r["a2_required_by_log_cancellation"] == 3
    assert st.qcd_rg_identity(a0=Fr(-1000))["beta_constant_B"] == 32
    assert st.qcd_rg_identity(a1=Fr(-7))["beta_constant_B"] == 16
    assert st.qcd_rg_identity(a2=Fr(2))["log_coefficient"] != 0
    assert st.qcd_rg_identity(c_ms=Fr(1))["log_coefficient"] == 0


def test_w48_numeric_rg_check_transcription() -> None:
    num = st.w48_numeric_rg_check()
    assert num["max_rel_err"] < 1e-7
    assert num["expected_beta2_GeV4"] == pytest.approx(6.287914131e32, rel=1e-9)


# ---------------------------------------------------------------- committed results, if present

def _reject_constant(c: str) -> None:
    raise ValueError(c)


@pytest.mark.parametrize("name,keys", [
    ("supertrace.json", ("A12_i", "A12_ii", "A12_fired")),
    ("w261r2_audit.json", ("A3_i", "A3_ii", "A3_iii", "A3_fired")),
])
def test_results_strict_json_and_hygiene(name: str, keys: tuple[str, ...]) -> None:
    path = LANE / "results" / name
    if not path.is_file():
        pytest.skip("results not generated yet")
    text = path.read_text(encoding="utf-8")
    doc = json.loads(text, parse_constant=_reject_constant)
    assert bytes([111, 114, 120]).decode() not in text.lower()
    for root in ("/" + "Users" + "/", "/" + "home" + "/", "~" + "/"):
        assert root not in text
    assert all(isinstance(doc["triggers"][k], bool) for k in keys)
