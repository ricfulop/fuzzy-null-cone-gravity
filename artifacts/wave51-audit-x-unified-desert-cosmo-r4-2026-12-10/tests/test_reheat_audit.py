"""Fast tests for reheat_audit.py (probe C: reheating, stress grid, walls, F2 substitutions)."""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import reheat_audit as ra  # noqa: E402

PARTS = LANE / "results" / "parts"
ASSIGNED = {
    "I_regimes_solved": int,
    "I_stress_variants_solved": int,
    "C_reheat_min_T_over_MPhi1": float,
    "C_stress_min_T_frag_over_MPhi1": float,
    "C_walls_min_Tann_over_Tdom": float,
    "C_walls_formation_precedes_annihilation": bool,
    "C_reheat_max_rel_err_T": float,
    "C_walls_rel_err_Tann_over_Tdom": float,
}
REGIME_FIELDS = (
    "T_reh_GeV", "T_max_GeV", "N_eq_efolds", "z_reheat", "rho_S_eq_GeV4", "rho_R_eq_GeV4", "H_eq_GeV",
    "gstar_rho_at_Treh", "gstar_s_at_Treh", "m_H_thermal_at_Treh_GeV", "two_mH_over_MS_at_Treh",
    "G_12_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV", "G_LD_broken_eq_GeV", "G_bulk_eq_GeV",
    "G_22_eq_GeV", "Gamma_total_eq_GeV", "on_shell_1to2_blocked_at_Treh",
)


def test_quartic_oscillator_frequency():
    k = quad(lambda x: 1.0 / math.sqrt(1.0 - x ** 4), 0.0, 1.0, limit=200)[0]
    period = 4.0 * math.sqrt(2.0) * k          # for lambda = A = 1
    assert abs(2.0 * math.pi / period - ra.C_Q) < 1e-9
    assert abs(ra.C_Q - 0.8472130847939792) < 1e-12


def test_sm_gauge_coefficients():
    assert np.allclose(ra.B_SM, [41.0 / 10.0, -19.0 / 6.0, -7.0])
    ref = [[199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0], [9.0 / 10.0, 35.0 / 6.0, 12.0], [11.0 / 10.0, 9.0 / 2.0, -26.0]]
    assert np.allclose(ra.BIJ_SM, ref)


def test_vacuum_relations():
    v = ra.V_VAC
    assert v < 0.0
    m2 = 3.0 * ra.LAM_S * v * v + ra.MU3 * v - ra.M0SQ
    assert abs(m2 / ra.M_S ** 2 - 1.0) < 1e-12
    assert abs(ra.KAPPA_H ** 2 / (2.0 * ra.M_S ** 2) - ra.DLH) < 1e-6
    assert abs(ra.THERM_S * ra.T_C ** 2 / ra.M0SQ - 1.0) < 1e-14


def test_gstar_limits():
    g_hi = ra.gstar(1e16)
    assert abs(g_hi[0] - 180.75) < 1e-3 and abs(g_hi[1] - 180.75) < 1e-3
    g_lo = ra.gstar(1e4)
    assert abs(g_lo[0] - 107.75) < 1e-9 and abs(g_lo[1] - 107.75) < 1e-9


def test_thermal_integral_spline():
    for a in (0.3, 0.43, 1.0, 1.9, 4.0, 11.0):
        assert abs(float(ra.ithermal(a)) / ra._ithermal_exact(a) - 1.0) < 1e-7


def test_wall_bias_and_tension():
    s = ra.wall_state(0.0)
    vt = math.sqrt(ra.M0SQ / ra.LAM_S)
    assert abs(s["Delta_V"] / (ra.MU3 * vt ** 3 / 3.0) - 1.0) < 1e-6
    assert abs(s["sigma"] / (2.0 * math.sqrt(2.0) / 3.0 * math.sqrt(ra.LAM_S) * vt ** 3) - 1.0) < 1e-14


def test_fragmented_solve_matches_archive():
    r4 = ra.r4_regimes()["incoherent_fragmented"]
    cpl = ra.Couplings()
    opts, cutoff, _ = ra.regime_opts("incoherent_fragmented")
    res = ra.solve_once(cpl, opts, cutoff, float(r4["gstar_rho_at_Treh"]), float(r4["T_reh_GeV"]))
    t = res["model"].temp(res["model"].unpack(res["N_eq"], res["y_eq"])[1])
    assert res["equality"]
    assert abs(t / float(r4["T_reh_GeV"]) - 1.0) < 1e-5


def _load(name: str) -> dict:
    return json.loads((PARTS / name).read_text())


def test_parts_file_schema():
    part = _load("c_reheat.json")
    assert part["schema"] == 1 and part["baseline"] == ra.BASELINE and part["producer"] == "reheat_audit.py"
    meas = part["measurements"]
    assert set(meas) == set(ASSIGNED)
    for k, typ in ASSIGNED.items():
        v = meas[k]
        assert type(v) is typ, k
        if typ is float:
            assert math.isfinite(v)
    assert meas["I_regimes_solved"] <= 9 and meas["I_stress_variants_solved"] <= 24
    regs = part["diagnostics"]["regimes"]
    assert set(regs) == set(ra.REGIMES)
    assert part["diagnostics"]["kinetics_regime_mapping"] == {"coh": "coupled_oscillating_condensate",
                                                              "frag": "incoherent_fragmented"}
    assert len(part["diagnostics"]["stress_grid"]["rows"]) == 24


def test_subs_satisfy_reducer_arithmetic():
    subs = _load("subs_F2_reheat.json")
    assert subs["schema"] == 1 and subs["set"] == "F2" and subs["baseline"] == ra.BASELINE
    assert subs["rehash"] == []
    vals: dict = {}
    for e in subs["edits"]:
        assert e["file"] == "results/evidence.json"
        assert e["path"][0] == "cosmology"
        vals[tuple(e["path"])] = e["value"]
    lhs = math.sqrt(4.0 * ra.LAM_S * ra.DLH)
    mp = 2.43536e18
    for n in ra.REGIMES:
        r = {f: vals[("cosmology", "reheating", "regimes", n, f)] for f in REGIME_FIELDS}
        t = r["T_reh_GeV"]
        assert math.isclose(r["rho_S_eq_GeV4"], r["rho_R_eq_GeV4"], rel_tol=1e-3)
        assert math.isclose(r["rho_R_eq_GeV4"], math.pi ** 2 / 30.0 * r["gstar_rho_at_Treh"] * t ** 4, rel_tol=1e-3)
        assert math.isclose(r["H_eq_GeV"], math.sqrt((r["rho_S_eq_GeV4"] + r["rho_R_eq_GeV4"]) / 3.0) / mp, rel_tol=1e-3)
        assert math.isclose(r["G_22_eq_GeV"], lhs * lhs / (64.0 * math.pi ** 3) * t, rel_tol=1e-3)
        chans = sum(r[k] for k in ("G_12_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV", "G_LD_broken_eq_GeV",
                                   "G_bulk_eq_GeV", "G_22_eq_GeV"))
        assert math.isclose(r["Gamma_total_eq_GeV"], chans, rel_tol=1e-4)
        assert math.isclose(r["z_reheat"], ra.M_PHI1 / t, rel_tol=1e-6)
        assert math.isclose(r["two_mH_over_MS_at_Treh"], 2.0 * r["m_H_thermal_at_Treh_GeV"] / ra.M_S, rel_tol=1e-6)
    top = vals[("cosmology", "reheating", "T_reh_GeV")]
    assert top == vals[("cosmology", "reheating", "regimes", "coupled_oscillating_condensate", "T_reh_GeV")]
    assert top == vals[("cosmology", "wall", "T_reh")]


def test_written_files_hygiene():
    banned = chr(111) + chr(114) + chr(120)
    lane26 = chr(119) + "26" + chr(45) + "1" + chr(114)
    pats = [re.compile(banned, re.I), re.compile(lane26, re.I), re.compile("ab0ae" + "252"),
            re.compile(r"/(Users|private|var/folders|tmp)/"), re.compile(r"\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b")]
    files = [LANE / "reheat_audit.py", Path(__file__), PARTS / "c_reheat.json", PARTS / "subs_F2_reheat.json"]
    for f in files:
        text = f.read_text()
        rel = str(f.relative_to(LANE.parents[1]))
        for p in pats:
            assert not p.search(text), (f.name, p.pattern)
            assert not p.search(rel), (rel, p.pattern)
