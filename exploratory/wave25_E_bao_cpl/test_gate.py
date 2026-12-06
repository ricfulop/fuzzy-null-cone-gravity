"""Pytest contract for the frozen E-BAO gate (wave 25, lane E-BAO).

Checks the data pins, the frozen numbers, the pre-grid grades, the verdict map
(reachability and single-grade flips), strict JSON, the records and the
deliverable hygiene contract. No test is skipped.
"""

import copy
import csv
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
import pytest  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import chord_witnesses as cw  # noqa: E402
import region_grid as rg  # noqa: E402
import sumline_slope_grid as sg  # noqa: E402
import upper_left_rays as ul  # noqa: E402
import verdict as gate  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)

FROZEN = {
    "bbn_mean": 0.02218,
    "bbn_sd": 0.00055,
    "n_eff": 3.044,
    "sigma_m_nu_ev": 0.06,
    "omega_gamma_h2": 2.4728e-5,
    "rd_norm_mpc": 147.05,
    "delta_chi2": 5.991,
    "planck_rd_mpc": 147.09,
    "planck_rd_sd_mpc": 0.26,
    "planck_tol": 0.01,
    "c_over_100": 2997.92458,
    "brackets": [0.99, 1.0, 1.01],
    "sigma_window": [1.65, 1.75],
    "g2a_omega_m": [0.2975, 0.0086],
    "g2a_h_rd": [101.54, 0.73],
    "g2b_omega_m": [0.2977, 0.0086],
    "g2b_h0": [68.51, 0.58],
}

DECISION_COLUMNS = ["id", "key", "decision", "source_or_reason", "status"]
TOP_LEVEL_FILES = {
    "design_gate.json",
    "verdict.py",
    "test_gate.py",
    "decisions.tsv",
    "report.md",
    "gate_status.json",
    "bao_model.py",
    "region_edges.py",
    "calibrate_g2.py",
    "calibration_status.json",
    "calibrate_g2b.py",
    "calibration_g2b_status.json",
    "calibrate_g2c.py",
    "calibration_g2c_status.json",
    "region_grid.py",
    "region_grid_status.json",
    "region_grid_map.csv",
    "upper_left_rays.py",
    "upper_left_rays_status.json",
    "sumline_slope_grid.py",
    "sumline_slope_grid_status.json",
    "chord_witnesses.py",
    "chord_witnesses_status.json",
}
DATA_FILES = {"desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt"}

PRE_PASS = {name: "PASS" for name in gate.PRE_GRID_GATES}
BASE = dict(PRE_PASS, G3="PENDING", G4="PENDING")
OPEN_BASE = dict(PRE_PASS, G3="PASS", G4="PASS")

SINGLE_FLIP_EXPECTED = {
    ("G0", "FAIL"): "STOP_DATA_PIN",
    ("G0", "PENDING"): "OPEN_GATE_PENDING",
    ("G1", "FAIL"): "STOP_CALIBRATION",
    ("G1", "PENDING"): "OPEN_GATE_PENDING",
    ("G2a", "FAIL"): "STOP_CALIBRATION",
    ("G2a", "PENDING"): "OPEN_GATE_PENDING",
    ("G2b", "FAIL"): "STOP_CALIBRATION",
    ("G2b", "PENDING"): "OPEN_GATE_PENDING",
    ("G2c", "FAIL"): "STOP_CALIBRATION",
    ("G2c", "PENDING"): "OPEN_GATE_PENDING",
    ("G3", "FAIL"): "GRID_UNRESOLVED",
    ("G3", "PENDING"): "GRID_PERMITTED",
    ("G4", "FAIL"): "GRID_UNRESOLVED",
    ("G4", "PENDING"): "GRID_PERMITTED",
}


def _design():
    return gate.load_json_strict(gate.DESIGN_PATH)


def _region(inside, touches=False, delta=None):
    if delta is None:
        delta = tuple(4.6 if flag else 6.5 for flag in inside)
    return {
        "lcdm_inside_by_bracket": dict(zip(gate.BRACKET_KEYS, inside)),
        "delta_chi2_lcdm_by_bracket": dict(zip(gate.BRACKET_KEYS, delta)),
        "touches_prior_box": touches,
    }


def test_frozen_numbers_match_design_file():
    d = _design()
    assert d["prior_bbn"]["omega_b_mean"] == FROZEN["bbn_mean"]
    assert d["prior_bbn"]["omega_b_sd"] == FROZEN["bbn_sd"]
    assert d["neutrino_radiation"]["n_eff"] == FROZEN["n_eff"]
    assert d["neutrino_radiation"]["sigma_m_nu_ev"] == FROZEN["sigma_m_nu_ev"]
    assert d["neutrino_radiation"]["omega_gamma_h2"] == FROZEN["omega_gamma_h2"]
    fit = d["rd_fit"]
    assert fit["norm_mpc"] == FROZEN["rd_norm_mpc"]
    assert (fit["pivot_omega_b"], fit["exponent_omega_b"]) == (0.02236, -0.13)
    assert (fit["pivot_omega_bc"], fit["exponent_omega_bc"]) == (0.1432, -0.23)
    assert (fit["pivot_n_eff"], fit["exponent_n_eff"]) == (3.04, -0.1)
    anchor = d["planck_anchor"]
    assert anchor["r_drag_mpc"] == FROZEN["planck_rd_mpc"]
    assert anchor["r_drag_sd_mpc"] == FROZEN["planck_rd_sd_mpc"]
    assert anchor["tolerance_fraction"] == FROZEN["planck_tol"]
    assert d["region_rule"]["delta_chi2_threshold"] == FROZEN["delta_chi2"]
    assert d["observables"]["c_over_100_mpc"] == FROZEN["c_over_100"]
    assert d["r_d_bracket"]["factors"] == FROZEN["brackets"]
    assert d["model"]["prior_box"] == {"w0": [-3.0, 1.0], "wa": [-3.0, 2.0]}
    assert d["grid"]["coarse_step"] == 0.05
    targets = d["calibration_targets"]
    assert targets["G2a"]["targets"] == {"Omega_m": FROZEN["g2a_omega_m"], "h_r_d_mpc": FROZEN["g2a_h_rd"]}
    assert targets["G2b"]["targets"] == {"Omega_m": FROZEN["g2b_omega_m"], "H0": FROZEN["g2b_h0"]}
    assert targets["G2c"]["sigma_window"] == FROZEN["sigma_window"]


def test_gate_and_class_names_match_code():
    d = _design()
    assert set(d["gates"]) == set(gate.ALL_GATES)
    assert set(d["verdict_classes"]) == set(gate.VERDICT_CLASSES)


def test_status_at_freeze_matches_computed_grades():
    # G2a is now graded from calibration_status.json. Its status at freeze stays PENDING as recorded.
    d = _design()
    grades, _ = gate.compute_grades(d)
    for name in ("G0", "G1"):
        assert d["gates"][name]["status_at_freeze"] == grades[name], name
    for name in gate.ALL_GATES:
        if name not in ("G0", "G1"):
            assert d["gates"][name]["status_at_freeze"] == "PENDING", name


def test_g0_data_pins_and_layout_pass():
    grade, evidence = gate.grade_g0(_design())
    assert grade == "PASS", evidence["problems"]
    assert evidence["mean_rows"] == 13
    assert evidence["cov_shape"] == [13, 13]


def test_data_folder_holds_only_the_two_pinned_files():
    names = {p.name for p in (HERE / "data").iterdir()}
    assert names == DATA_FILES


def test_g1_planck_anchor_passes_within_tolerance():
    grade, evidence = gate.grade_g1(_design())
    assert grade == "PASS"
    assert 147.0 < evidence["rd_eq2_mpc"] < 147.5
    assert evidence["relative_difference"] <= FROZEN["planck_tol"]


def test_eq2_reproduces_its_fiducial_normalisation():
    fit = _design()["rd_fit"]
    assert abs(gate.rd_fit_mpc(0.02236, 0.1432, 3.04, fit) - 147.05) < 1e-9


def test_threshold_is_wilks_95_percent_two_dof():
    assert round(-2.0 * math.log(0.05), 3) == FROZEN["delta_chi2"]
    assert _design()["region_rule"]["dof"] == 2
    assert gate.DELTA_CHI2_THRESHOLD == FROZEN["delta_chi2"]


def test_sigma_window_matches_scipy_chi2_two_dof():
    from scipy.stats import chi2

    for n_sigma in FROZEN["sigma_window"]:
        coverage = math.erf(n_sigma / math.sqrt(2.0))
        assert abs(gate.delta_chi2_from_sigma(n_sigma) - chi2.ppf(coverage, 2)) < 1e-9


def test_g2c_window_is_the_paper_preference_band():
    lo, hi = gate.g2c_window(_design())
    assert 4.6 < lo < 4.7
    assert 5.0 < hi < 5.1


def test_every_verdict_class_is_reachable():
    reached = {
        gate.verdict(dict(BASE, G0="FAIL")),
        gate.verdict(dict(BASE, G2b="FAIL")),
        gate.verdict(dict(BASE, G2a="PENDING")),
        gate.verdict(BASE),
        gate.verdict(dict(OPEN_BASE, G4="FAIL"), _region((True, True, True))),
        gate.verdict(OPEN_BASE, _region((True, True, False))),
        gate.verdict(OPEN_BASE, _region((True, True, True), touches=True)),
        gate.verdict(OPEN_BASE, _region((True, True, True))),
        gate.verdict(OPEN_BASE, _region((False, False, False))),
    }
    assert reached == set(gate.VERDICT_CLASSES)


def test_single_grade_flips_follow_the_designed_map():
    assert gate.verdict(BASE) == "GRID_PERMITTED"
    for (name, grade), expected in SINGLE_FLIP_EXPECTED.items():
        assert gate.verdict(dict(BASE, **{name: grade})) == expected, (name, grade)


def test_region_flags_drive_the_post_grid_verdict():
    assert gate.verdict(OPEN_BASE, _region((True, True, True))) == "LCDM_INSIDE_95"
    assert gate.verdict(OPEN_BASE, _region((False, False, False))) == "LCDM_OUTSIDE_95"
    assert gate.verdict(OPEN_BASE, _region((True, True, True), touches=True)) == "REGION_TOUCHES_PRIOR_BOX"
    assert gate.verdict(OPEN_BASE, _region((True, True, False))) == "RD_SENSITIVE"
    assert gate.verdict(dict(OPEN_BASE, G3="PENDING"), _region((True, True, True))) == "OPEN_GATE_PENDING"
    assert gate.verdict(dict(OPEN_BASE, G4="PENDING"), _region((True, True, True))) == "OPEN_GATE_PENDING"
    assert gate.verdict(dict(OPEN_BASE, G3="FAIL"), _region((True, True, True))) == "GRID_UNRESOLVED"
    assert gate.verdict(dict(OPEN_BASE, G3="FAIL"), _region((True, True, False))) == "GRID_UNRESOLVED"


def test_verdict_fails_closed_on_bad_input():
    with pytest.raises(ValueError):
        gate.verdict({"G0": "PASS"})
    with pytest.raises(ValueError):
        gate.verdict(dict(BASE, G0="MAYBE"))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, {"lcdm_inside_by_bracket": {"1.00": True}, "touches_prior_box": False})


def test_verdict_rejects_non_boolean_or_inconsistent_region_records():
    base = _region((True, True, True))
    string_flags = dict(zip(gate.BRACKET_KEYS, ("False", "False", "False")))
    none_flags = dict(zip(gate.BRACKET_KEYS, (None, None, None)))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, dict(base, lcdm_inside_by_bracket=string_flags))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, dict(base, lcdm_inside_by_bracket=none_flags))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, dict(base, touches_prior_box="false"))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, _region((True, True, True), delta=(6.5, 6.5, 6.5)))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, _region((True, True, True), delta=(float("nan"), 4.6, 4.6)))
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE, _region((True, True, True), delta=(-1.0, 4.6, 4.6)))


def test_verdict_rejects_post_grid_passes_without_a_region():
    with pytest.raises(ValueError):
        gate.verdict(OPEN_BASE)
    with pytest.raises(ValueError):
        gate.verdict(dict(BASE, G3="PASS"))


def test_rd_fit_rejects_non_positive_or_non_finite_inputs():
    fit = _design()["rd_fit"]
    for bad in (-0.02, 0.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            gate.rd_fit_mpc(bad, 0.1432, 3.04, fit)
        with pytest.raises(ValueError):
            gate.rd_fit_mpc(0.02236, bad, 3.04, fit)


def test_g0_rejects_a_non_finite_covariance(monkeypatch):
    import numpy as np

    monkeypatch.setattr(gate, "read_covariance", lambda path: np.full((13, 13), np.inf))
    grade, evidence = gate.grade_g0(_design())
    assert grade == "FAIL"
    assert any("non-finite" in problem for problem in evidence["problems"])


def test_status_file_is_strict_json_and_reproducible():
    stored = gate.load_json_strict(gate.STATUS_PATH)
    assert stored == gate.compute_status()
    assert stored["verdict"] == "GRID_PERMITTED"
    assert stored["grid_run"] is False
    assert stored["grades"]["G0"] == "PASS"
    assert stored["grades"]["G1"] == "PASS"
    assert stored["grades"]["G2c"] == "PASS"
    assert stored["grades"]["G3"] == "PENDING" and stored["grades"]["G4"] == "PENDING"


def test_sumline_slope_grid_plan_computes_nothing():
    plan = sg.plan()
    assert plan["computed"] is False
    assert plan["interval"]["points_per_factor"] == sg.N_GRID


def test_sumline_slope_grid_status_is_strict_and_consistent():
    stored = gate.load_json_strict(sg.STATUS_PATH)
    assert stored["schema"] == sg.SCHEMA
    assert stored["grid_run"] is True
    assert stored["interval"]["x_lo"] == sg.X_LO and stored["interval"]["x_hi"] == sg.X_HI
    summary = stored["summary"]
    level = summary["level_T"]
    assert abs(level - 11.6093834629) <= 1e-9
    assert abs(summary["slope_threshold"] - 15.0 / (2.0 * math.sqrt(level))) <= 1e-12
    assert abs(summary["margin_primary"] - (summary["slope_threshold"] - summary["sup_primary"])) <= 1e-12
    assert abs(summary["L_implied_primary"] - 2.0 * math.sqrt(level) * summary["sup_primary"]) <= 1e-9
    assert summary["sup_primary"] == max(f["sup_projected"] for f in stored["factors"].values())
    assert summary["jacobian_evaluations"] <= sg.JAC_CAP
    assert stored["checks"] and all(c["passed"] for c in stored["checks"])
    assert all(f["box_active_points"] == 0 for f in stored["factors"].values())


def test_sumline_slope_grid_argmax_reproduces():
    stored = gate.load_json_strict(sg.STATUS_PATH)
    key = stored["summary"]["argmax_factor"]
    entry = stored["factors"][key]
    factor = float(key)
    x = float(entry["argmax_x"])
    ctx = rg.setup()
    pt = sg.Sumline(ctx, factor).point(x, np.array(entry["argmax_nu"], dtype=float))
    assert abs(pt["s2"] - entry["sup_projected"]) <= 1e-7
    assert abs(pt["F"] - rg.make_objective(ctx, x, -x, factor)(pt["nu"])) <= 1e-9


def test_chord_witnesses_plan_computes_nothing():
    before = dict(cw.BUDGET)
    plan = cw.plan(gate.load_json_strict(cw.FINE_STATUS))
    assert plan["computed"] is False
    assert plan["profile_calls"] == cw.N_WITNESS
    assert plan["chords_per_factor"] == {"0.99": 8, "1.00": 8, "1.01": 8}
    assert cw.BUDGET == before


def test_chord_witnesses_status_is_strict_and_consistent():
    stored = gate.load_json_strict(cw.OUT_PATH)
    assert stored["schema"] == cw.SCHEMA
    assert stored["run"] is True
    rows = [row for key in stored["witnesses"] for row in stored["witnesses"][key]]
    assert len(rows) == cw.N_WITNESS
    assert all(row["ok"] for row in rows)
    chords = [c for key in stored["chords"] for c in stored["chords"][key]]
    assert len(chords) == 24
    assert all(c["certified_uniform"] and c["certified_limit"] for c in chords)
    sup = max(c["M_enclosed"] for c in chords)
    assert stored["summary"]["sup_M_enclosed"] == sup
    assert sup <= cw.M_THRESHOLD
    assert stored["summary"]["profile_calls"] == cw.N_WITNESS
    assert stored["checks"] and all(c["passed"] for c in stored["checks"])
    for name, digest in stored["inputs_sha256"].items():
        assert gate.sha256_of(HERE / name) == digest


def test_chord_enclosure_reproduces_the_stored_bound():
    from mpmath import iv

    stored = gate.load_json_strict(cw.OUT_PATH)
    ctx = rg.setup()
    iv.dps = cw.IV_DPS
    lo, hi = cw.chords(stored["witnesses"]["0.99"])[-1]
    pieces = cw.enclose_chord(ctx, 0.99, lo, hi)
    recorded = stored["chords"]["0.99"][-1]["pieces"]
    assert [p["x"] for p in pieces] == [s["x"] for s in recorded]
    for p, s in zip(pieces, recorded):
        assert abs(p["q_upper"] - s["q_upper"]) <= 1e-9 * s["q_upper"]


def test_chord_interval_matches_the_frozen_model():
    from mpmath import iv

    stored = gate.load_json_strict(cw.OUT_PATH)
    ctx = rg.setup()
    iv.dps = cw.IV_DPS
    lo, hi = cw.chords(stored["witnesses"]["1.01"])[0]
    x = 0.5 * (float(lo["w0"]) + float(hi["w0"]))
    _, m, _ = cw.chord_eval(ctx, 1.01, lo, hi, iv.mpf(x))
    frozen = cw.frozen_model(ctx, 1.01, lo, hi, x)
    assert max(abs(cw._mid(v) - f) / abs(f) for v, f in zip(m, frozen)) <= cw.TOL_FROZEN


def test_strict_load_refuses_a_repeated_json_key(tmp_path):
    flat = tmp_path / "flat.json"
    flat.write_text('{"x": 1, "x": 2}', encoding="utf-8")
    with pytest.raises(ValueError):
        gate.load_json_strict(flat)
    nested = tmp_path / "nested.json"
    nested.write_text('{"a": {"x": 1, "x": 2}}', encoding="utf-8")
    with pytest.raises(ValueError):
        gate.load_json_strict(nested)
    distinct = tmp_path / "distinct.json"
    distinct.write_text('{"x": 1, "y": {"x": 2}}', encoding="utf-8")
    assert gate.load_json_strict(distinct) == {"x": 1, "y": {"x": 2}}


def test_dump_refuses_non_finite_numbers(tmp_path):
    target = tmp_path / "bad.json"
    with pytest.raises(ValueError):
        gate.dump_json_strict({"x": float("nan")}, target)
    assert not target.exists()


def test_decisions_tsv_is_well_formed_without_duplicates():
    with open(HERE / "decisions.tsv", "r", encoding="utf-8") as handle:
        lines = [line.rstrip("\n") for line in handle if line.strip()]
    assert lines[0].split("\t") == DECISION_COLUMNS
    rows = [line.split("\t") for line in lines[1:]]
    assert rows and all(len(row) == len(DECISION_COLUMNS) for row in rows)
    assert len({row[0] for row in rows}) == len(rows)
    assert len({row[1] for row in rows}) == len(rows)
    assert len({tuple(row) for row in rows}) == len(rows)
    statuses = {row[4] for row in rows}
    assert statuses <= {"FROZEN", "SUPERSEDED", "AMENDMENT"}
    if "SUPERSEDED" in statuses:
        assert "AMENDMENT" in statuses


def test_report_carries_the_verdict_and_honest_open_limits():
    with open(HERE / "report.md", "r", encoding="utf-8") as handle:
        text = handle.read()
    verdict = gate.compute_status()["verdict"]
    assert f"**Verdict at this commit: `{verdict}`.**" in text
    assert "## Honest Open Limits" in text
    assert "## Pre-grid amendments" in text


def test_folder_holds_only_the_expected_files():
    files = {p.name for p in HERE.iterdir() if p.is_file()}
    dirs = {p.name for p in HERE.iterdir() if p.is_dir()}
    assert files == TOP_LEVEL_FILES
    assert dirs == {"data"}


def test_banned_token_absent_from_every_path_and_file():
    for path in HERE.rglob("*"):
        rel = path.relative_to(REPO_ROOT).as_posix().lower()
        assert BANNED not in rel, rel
        if path.is_file():
            with open(path, "rb") as handle:
                assert BANNED.encode("ascii") not in handle.read().lower(), path.name


def test_no_bytecode_or_cache_directories_are_left_behind():
    assert not list(HERE.rglob("__pycache__"))
    assert not list(HERE.rglob("*.pyc"))


def _bm():
    import bao_model

    return bao_model


def _fid_orr():
    d = _design()
    nr = d["neutrino_radiation"]
    return _bm().omega_r(d["nuisance"]["h_fid_bao_only"], nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])


def test_bao_only_h_fid_is_the_planck_central_value():
    assert _design()["nuisance"]["h_fid_bao_only"] == 0.6736
    assert 9.0e-5 < _fid_orr() < 9.4e-5


def test_cpl_expansion_is_normalised_at_zero_redshift():
    bm = _bm()
    for om, w0, wa in ((0.2975, -1.0, 0.0), (0.30, -0.5, -1.0), (0.35, -0.8, 0.3)):
        assert float(bm.e_of_z(0.0, om, _fid_orr(), w0, wa)) == pytest.approx(1.0, abs=1e-15)


def test_lcdm_expansion_matches_its_closed_form():
    bm = _bm()
    om, orr = 0.2975, _fid_orr()
    z = np.linspace(0.0, 2.33, 41)
    closed = np.sqrt(om * (1.0 + z) ** 3 + orr * (1.0 + z) ** 4 + (1.0 - om - orr))
    assert np.max(np.abs(bm.e_of_z(z, om, orr, -1.0, 0.0) - closed)) < 1e-14


def test_einstein_de_sitter_comoving_integral_matches_closed_form():
    bm = _bm()
    z = np.array([0.295, 0.51, 1.484, 2.33])
    closed = 2.0 * (1.0 - (1.0 + z) ** -0.5)
    assert np.max(np.abs(bm.comoving_integral(z, 1.0, 0.0, -1.0, 0.0) - closed)) < 1e-12


def test_quadrature_order_does_not_change_the_integral():
    bm = _bm()
    z = np.array([0.295, 2.33])
    lo = bm.comoving_integral(z, 0.2975, _fid_orr(), -0.8, -0.4, order=48)
    hi = bm.comoving_integral(z, 0.2975, _fid_orr(), -0.8, -0.4, order=96)
    assert np.max(np.abs(lo - hi) / hi) < 1e-12


def test_dv_is_the_geometric_mean_of_dm_and_dh():
    bm = _bm()
    om, p, orr, z = 0.2975, 101.54, _fid_orr(), 0.51
    ic = bm.comoving_integral(z, om, orr, -1.0, 0.0)[0]
    ez = float(bm.e_of_z(z, om, orr, -1.0, 0.0))
    dm = bm.C_OVER_100_MPC * ic / p
    dh = bm.C_OVER_100_MPC / (ez * p)
    dv_model = bm.bao_vector([[z, 0.0, "DV_over_rs"]], om, p, orr)[0]
    assert dv_model == pytest.approx((z * dm * dm * dh) ** (1.0 / 3.0), rel=1e-13)


def _starts_like(pre, om, p):
    """Nelder-Mead runs at the frozen starts, each reporting convergence to (om, p)."""
    return [{"start": list(s), "x": [om, p], "chi2": 0.0, "success": True} for s in pre["nelder_mead_starts"]]


def _fit_like(om, p, s_om, s_p, starts=None, newton=(0.0, 0.0), double=None):
    """A fit dict whose record guards all hold: Cov, correlation and Hessian agree with the sigmas. No objective stands behind
    it, so its replay keys are False (board #3375); the rule keys are what a test of the rules reads."""
    d = _design()
    pre = d["calibration_targets"]["G2a"]["numerical_preconditions"]
    if starts is None:
        starts = _starts_like(pre, om, p)
    if double is None:
        double = (s_om, s_p)
    return {
        "omega_m_map": om,
        "p_map_mpc": p,
        "sigma_omega_m": s_om,
        "sigma_p_mpc": s_p,
        "starts": starts,
        "newton_step": list(newton),
        "sigma_at_double_step": list(double),
        "steps": list(pre["hessian_steps"]),
        "h_fid": d["nuisance"]["h_fid_bao_only"],
        "omega_r": _fid_orr(),
        "chi2_min": 0.0,
        "correlation": 0.0,
        "cov": [[s_om * s_om, 0.0], [0.0, s_p * s_p]],
        "hessian": [[2.0 / (s_om * s_om), 0.0], [0.0, 2.0 / (s_p * s_p)]],
        "gradient": [0.0, 0.0],
    }


def test_g2a_judge_applies_the_frozen_rules_at_their_edges():
    """Each frozen G2a rule at its edge, read from its own key. A synthetic fit has no objective behind it, so its replay keys
    are False, and the edges are judged through the rule keys (board #3375)."""
    d = _design()
    spec = d["calibration_targets"]["G2a"]
    pre = spec["numerical_preconditions"]
    (om_t, om_sd), (p_t, p_sd) = spec["targets"]["Omega_m"], spec["targets"]["h_r_d_mpc"]

    def rules(fit):
        return gate.g2a_checks(fit, d)

    inside = rules(_fit_like(om_t + 0.49 * om_sd, p_t - 0.49 * p_sd, om_sd, p_sd))
    assert inside["map_omega_m_within_tolerance"] is True and inside["map_h_r_d_within_tolerance"] is True
    assert rules(_fit_like(om_t + 0.51 * om_sd, p_t, om_sd, p_sd))["map_omega_m_within_tolerance"] is False
    assert rules(_fit_like(om_t, p_t + 0.51 * p_sd, om_sd, p_sd))["map_h_r_d_within_tolerance"] is False
    assert rules(_fit_like(om_t, p_t, 0.84 * om_sd, p_sd))["sigma_omega_m_ratio_in_window"] is False
    assert rules(_fit_like(om_t, p_t, 0.86 * om_sd, p_sd))["sigma_omega_m_ratio_in_window"] is True
    assert rules(_fit_like(om_t, p_t, 1.16 * om_sd, p_sd))["sigma_omega_m_ratio_in_window"] is False
    assert rules(_fit_like(om_t, p_t, om_sd, 1.16 * p_sd))["sigma_h_r_d_ratio_in_window"] is False
    assert rules(_fit_like(float("nan"), p_t, om_sd, p_sd))["map_omega_m_within_tolerance"] is False
    off_map = _starts_like(pre, om_t + 0.5 * om_sd, p_t)
    assert rules(_fit_like(om_t, p_t, om_sd, p_sd, starts=off_map))["starts_converged_and_agree"] is False
    unconverged = _starts_like(pre, om_t, p_t)
    unconverged[0]["success"] = False
    assert rules(_fit_like(om_t, p_t, om_sd, p_sd, starts=unconverged))["starts_converged_and_agree"] is False
    assert rules(_fit_like(om_t, p_t, om_sd, p_sd, newton=(0.01 * om_sd, 0.0)))["newton_step_small"] is False
    assert rules(_fit_like(om_t, p_t, om_sd, p_sd, double=(1.001 * om_sd, p_sd)))["sigma_stable_at_double_step"] is False


def test_g2a_record_is_strict_current_and_self_consistent():
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    assert record["schema"] == gate.CALIBRATION_SCHEMA and record["stage"] == "G2a"
    assert record["inputs"] == {name: gate.sha256_of(HERE / name) for name in gate.G2A_INPUTS}
    assert record["checks"] == gate.g2a_checks(record["fit"], d)
    assert record["grade"] == gate.judge_g2a(record["fit"], d)
    assert gate.grade_g2a(d)[0] == record["grade"]


def test_g2a_fit_reproduces_the_stored_record_to_1e6():
    import calibrate_g2

    d = _design()
    stored = gate.load_json_strict(gate.CALIBRATION_PATH)
    fresh = calibrate_g2.build_record(d)
    for key in ("omega_m_map", "p_map_mpc", "sigma_omega_m", "sigma_p_mpc", "correlation", "chi2_min"):
        assert abs(fresh["fit"][key] - stored["fit"][key]) < 1e-6 * max(1.0, abs(stored["fit"][key])), key
    for label, row in stored["sensitivity"].items():
        for key in ("omega_m_map", "p_map_mpc"):
            assert abs(fresh["sensitivity"][label][key] - row[key]) < 1e-6, (label, key)
    assert fresh["grade"] == stored["grade"]
    assert fresh["inputs"] == stored["inputs"]


def test_stale_g2a_record_is_pending_not_graded(tmp_path, monkeypatch):
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    record["inputs"]["bao_model.py"] = "0" * 64
    target = tmp_path / "calibration_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_PATH", target)
    grade, evidence = gate.grade_g2a(d)
    assert grade == "PENDING" and "bao_model.py" in evidence["reason"]
    assert gate.compute_grades(d)[0]["G2a"] == "PENDING"


def test_missing_g2a_record_is_pending(tmp_path, monkeypatch):
    monkeypatch.setattr(gate, "CALIBRATION_PATH", tmp_path / "absent.json")
    assert gate.grade_g2a(_design())[0] == "PENDING"


def test_g2a_record_that_disagrees_with_its_numbers_is_refused(tmp_path, monkeypatch):
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    record["grade"] = "FAIL" if record["grade"] == "PASS" else "PASS"
    target = tmp_path / "calibration_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2a(_design())


EXPECTED_G2A_CHECKS = {
    "map_omega_m_within_tolerance",
    "map_h_r_d_within_tolerance",
    "sigma_omega_m_ratio_in_window",
    "sigma_h_r_d_ratio_in_window",
    "starts_converged_and_agree",
    "newton_step_small",
    "sigma_stable_at_double_step",
    "starts_are_the_frozen_starts",
    "hessian_steps_are_the_frozen_steps",
    "omega_r_is_the_frozen_h_fid_value",
    "chi2_min_is_finite_and_non_negative",
    "hessian_exactly_symmetric",
    "hessian_positive_definite",
    "sigma_and_correlation_match_cov",
    "cov_is_twice_inverse_hessian",
    "map_is_the_least_scoring_endpoint",
    *gate.G2A_REPLAY_KEYS,
    "all",
}


def _stored_fit():
    """A deep copy of the stored G2a fit, so that a test can alter one field without touching the record."""
    return copy.deepcopy(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"])


def _set_path(obj, path, value):
    for key in path[:-1]:
        obj = obj[key]
    obj[path[-1]] = value


def _setter(path, value):
    return lambda fit: _set_path(fit, path, value)


def _truncate_starts(fit):
    fit["starts"] = fit["starts"][:1]


def _move_first_start(fit):
    fit["starts"][0]["start"] = [0.99, 1.0]


def _double_hessian(fit):
    fit["hessian"] = [[2.0 * value for value in row] for row in fit["hessian"]]


def _halve_sigma_omega_m(fit):
    fit["sigma_omega_m"] = 0.5 * fit["sigma_omega_m"]


# Each mutation of the stored fit fails exactly the named guard(s), and nothing else.
MUTATIONS = [
    # the kept start is not the least, so the stored MAP is no longer one of the recorded endpoints (board #4009)
    ("truncated start list", _truncate_starts, {"starts_are_the_frozen_starts", "map_is_the_least_scoring_endpoint"}),
    ("first start moved to [0.99, 1.0]", _move_first_start, {"starts_are_the_frozen_starts"}),
    ("Hessian steps [99, 99]", _setter(("steps",), [99, 99]), {"hessian_steps_are_the_frozen_steps"}),
    ("Omega_r 0.5", _setter(("omega_r",), 0.5), {"omega_r_is_the_frozen_h_fid_value"}),
    ("h_fid 0.70", _setter(("h_fid",), 0.70), {"omega_r_is_the_frozen_h_fid_value"}),
    (
        "chi2_min -999",
        _setter(("chi2_min",), -999.0),
        {"chi2_min_is_finite_and_non_negative", "chi2_min_is_the_objective_at_map"},
    ),
    (
        "cov 1e9 diagonal",
        _setter(("cov",), [[1e9, 0.0], [0.0, 1e9]]),
        {"sigma_and_correlation_match_cov", "cov_is_twice_inverse_hessian"},
    ),
    ("correlation +0.924", _setter(("correlation",), 0.924), {"sigma_and_correlation_match_cov"}),
    (
        "Hessian doubled",
        _double_hessian,
        {"cov_is_twice_inverse_hessian", "hessian_is_the_objective_hessian_at_map"},
    ),
    (
        "sigma_omega_m halved alone",
        _halve_sigma_omega_m,
        {"sigma_omega_m_ratio_in_window", "sigma_stable_at_double_step", "sigma_and_correlation_match_cov"},
    ),
    ("first run reports no success", _setter(("starts", 0, "success"), False), {"starts_converged_and_agree"}),
    ("first run success as integer 1", _setter(("starts", 0, "success"), 1), {"starts_converged_and_agree"}),
]


@pytest.mark.parametrize("label, mutate, expected", MUTATIONS, ids=[m[0] for m in MUTATIONS])
def test_each_record_mutation_is_caught_by_its_named_check(label, mutate, expected):
    d = _design()
    fit = _stored_fit()
    mutate(fit)
    checks = gate.g2a_checks(fit, d)
    failing = {name for name, ok in checks.items() if name != "all" and ok is not True}
    assert failing == expected, label
    assert checks["all"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


BOOL_PATHS = [
    ("omega_m_map", ("omega_m_map",)),
    ("p_map_mpc", ("p_map_mpc",)),
    ("sigma_omega_m", ("sigma_omega_m",)),
    ("sigma_p_mpc", ("sigma_p_mpc",)),
    ("correlation", ("correlation",)),
    ("chi2_min", ("chi2_min",)),
    ("h_fid", ("h_fid",)),
    ("omega_r", ("omega_r",)),
    ("newton_step", ("newton_step", 1)),
    ("sigma_at_double_step", ("sigma_at_double_step", 0)),
    ("steps", ("steps", 0)),
    ("cov", ("cov", 0, 1)),
    ("hessian", ("hessian", 1, 1)),
    ("start coordinate", ("starts", 0, "start", 1)),
    ("run x", ("starts", 2, "x", 0)),
]


@pytest.mark.parametrize("path", [p for _, p in BOOL_PATHS], ids=[i for i, _ in BOOL_PATHS])
def test_a_bool_where_a_number_belongs_is_refused_as_malformed(path):
    fit = _stored_fit()
    _set_path(fit, path, True)
    with pytest.raises(ValueError):
        gate.g2a_checks(fit, _design())


NON_FINITE = [
    (("chi2_min",), float("nan")),
    (("chi2_min",), float("inf")),
    (("omega_r",), float("nan")),
    (("cov", 0, 0), float("inf")),
    (("hessian", 1, 1), float("nan")),
    (("steps", 1), float("inf")),
]


@pytest.mark.parametrize("path, value", NON_FINITE)
def test_a_non_finite_record_value_fails_closed(path, value):
    fit = _stored_fit()
    _set_path(fit, path, value)
    assert gate.judge_g2a(fit, _design()) == "FAIL"


def test_the_stored_record_passes_every_named_check():
    checks = gate.g2a_checks(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"], _design())
    assert set(checks) == EXPECTED_G2A_CHECKS
    assert all(value is True for value in checks.values())


def test_a_truncated_record_is_refused_when_its_stored_checks_are_kept(tmp_path, monkeypatch):
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    record["fit"]["starts"] = record["fit"]["starts"][:1]
    target = tmp_path / "calibration_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2a(_design())


def test_a_tampered_fit_cannot_grade_pass_even_with_matching_stored_checks(tmp_path, monkeypatch):
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    record["fit"]["starts"] = record["fit"]["starts"][:1]
    record["checks"] = gate.g2a_checks(record["fit"], d)
    record["grade"] = gate.judge_g2a(record["fit"], d)
    target = tmp_path / "calibration_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_PATH", target)
    grade, evidence = gate.grade_g2a(d)
    assert grade == "FAIL"
    assert evidence["checks"]["starts_are_the_frozen_starts"] is False


def _correlated_fit(rho):
    """The stored fit with its archived sigmas, Cov at correlation rho, and H = 2 Cov^-1 (the audit #1328 construction)."""
    fit = _stored_fit()
    s_om, s_p = fit["sigma_omega_m"], fit["sigma_p_mpc"]
    cov = np.array([[s_om * s_om, rho * s_om * s_p], [rho * s_om * s_p, s_p * s_p]])
    fit["correlation"] = rho
    fit["cov"] = cov.tolist()
    h = 2.0 * np.linalg.inv(cov)
    fit["hessian"] = (0.5 * (h + h.T)).tolist()  # exactly symmetric, so the exact checks judge only definiteness (A13)
    return fit


def test_an_indefinite_covariance_is_refused_though_the_consistency_guards_pass():
    """Audit #1328 and #1491: correlation 1.1 with the archived sigmas and H = 2 Cov^-1 passed the sigma and correlation
    guard and the 2 H^-1 equality. Cov and H are indefinite, and the producer refuses such a Hessian."""
    d = _design()
    fit = _correlated_fit(1.1)
    checks = gate.g2a_checks(fit, d)
    assert checks["sigma_and_correlation_match_cov"] is True
    assert gate._hessian_is_symmetric_positive_definite(fit["hessian"]) is False
    assert gate._cov_is_twice_inverse_hessian_n(fit["cov"], fit["hessian"]) is False
    assert np.linalg.eigvalsh(np.array(fit["hessian"]))[0] < 0.0
    assert checks["cov_is_twice_inverse_hessian"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


def test_a_positive_definite_covariance_with_real_correlation_passes_the_covariance_checks():
    """The covariance guards accept a correlated positive-definite pair. The objective replay still refuses the record, because
    this Hessian is not the frozen objective's at the stored MAP (board #3375)."""
    d = _design()
    fit = _correlated_fit(0.5)
    assert gate._hessian_is_symmetric_positive_definite(fit["hessian"]) is True
    assert gate._cov_is_twice_inverse_hessian_n(fit["cov"], fit["hessian"]) is True
    checks = gate.g2a_checks(fit, d)
    assert checks["cov_is_twice_inverse_hessian"] is True
    assert checks["hessian_is_the_objective_hessian_at_map"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


def _ulp_up(*path):
    """A mutation: the stored value at path, moved up by one binary64 unit in the last place."""

    def mutate(fit):
        value = fit
        for key in path:
            value = value[key]
        _set_path(fit, path, math.nextafter(value, math.inf))

    return mutate


ULP_TAMPERS = [
    ("chi2_min", _ulp_up("chi2_min"), "chi2_min_is_the_objective_at_map"),
    ("gradient", _ulp_up("gradient", 0), "gradient_is_the_objective_gradient_at_map"),
    ("hessian", _ulp_up("hessian", 0, 0), "hessian_is_the_objective_hessian_at_map"),
    ("newton step", _ulp_up("newton_step", 0), "newton_step_is_the_objective_newton_step_at_map"),
    ("double-step sigma", _ulp_up("sigma_at_double_step", 0), "sigma_at_double_step_is_the_objective_double_step_sigma"),
    ("start chi2", _ulp_up("starts", 0, "chi2"), "starts_chi2_are_the_objective_at_their_endpoints"),
]


@pytest.mark.parametrize("label, mutate, key", ULP_TAMPERS, ids=[t[0] for t in ULP_TAMPERS])
def test_a_one_ulp_change_to_a_replayed_quantity_is_refused_by_its_replay_key(label, mutate, key):
    d = _design()
    fit = _stored_fit()
    mutate(fit)
    checks = gate.g2a_checks(fit, d)
    assert checks[key] is False, label
    assert checks["all"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


def test_a_moved_map_with_its_own_chi2_is_refused_by_the_derivative_keys():
    """A chi2 replay alone accepts a MAP moved within tolerance_sigma, when chi2_min is set to the objective there. The gradient,
    the Hessian, the Newton step and the double-step sigmas still belong to the original MAP, so they refuse it (board #3375)."""
    d = _design()
    fit = _stored_fit()
    fit["omega_m_map"] = fit["omega_m_map"] + 0.4 * fit["sigma_omega_m"]  # 0.4 fitted sigma; the target tolerance is 0.5 sigma
    rows, data, cov_inv, orr = gate.bao_replay_inputs(d)
    objective = gate.g2a_objective(rows, data, cov_inv, orr, d)
    fit["chi2_min"] = float(objective(np.array([fit["omega_m_map"], fit["p_map_mpc"]])))
    checks = gate.g2a_checks(fit, d)
    assert checks["map_omega_m_within_tolerance"] is True
    assert checks["chi2_min_is_the_objective_at_map"] is True
    assert checks["gradient_is_the_objective_gradient_at_map"] is False
    assert checks["newton_step_is_the_objective_newton_step_at_map"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


def test_a_map_outside_the_omega_m_box_fails_every_replay_key_without_raising():
    d = _design()
    fit = _stored_fit()
    fit["omega_m_map"] = 0.99  # outside the Omega_m box [0.05, 0.95], where the objective is constant and has no replay
    checks = gate.g2a_checks(fit, d)
    assert all(checks[name] is False for name in gate.G2A_REPLAY_KEYS)
    assert gate.judge_g2a(fit, d) == "FAIL"


def test_a_forged_g2a_chi2_min_cannot_leave_the_g2c_window_graded(tmp_path, monkeypatch):
    """Krypton, board #3375: a G2a chi2_min moved by -0.05, with its checks and grade regenerated, used to grade the G2c window
    through the G2a reference. The objective replay now grades that G2a record FAIL, so the window waits for a PASS."""
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_PATH)
    record["fit"]["chi2_min"] = record["fit"]["chi2_min"] - 0.05
    record["checks"] = gate.g2a_checks(record["fit"], d)
    record["grade"] = gate.judge_g2a(record["fit"], d)
    target = tmp_path / "calibration_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_PATH", target)
    grade, evidence = gate.grade_g2c(d)
    assert grade == "PENDING"
    assert "G2a reference is FAIL" in evidence["reason"]


def test_g2b_preconditions_are_frozen_inside_the_nuisance_box():
    d = _design()
    spec = d["calibration_targets"]["G2b"]
    pre = spec["numerical_preconditions"]
    assert pre["amendment"] == "A07"
    assert any(a["id"] == "A07" and a["before_calibration_fit"] is True for a in d["amendments"])
    (om_lo, om_hi), (h_lo, h_hi) = d["nuisance"]["omega_m_box"], d["nuisance"]["h_box"]
    assert len(pre["nelder_mead_starts"]) == 4
    for om, h, omega_b in pre["nelder_mead_starts"]:
        assert om_lo < om < om_hi and h_lo < h < h_hi and omega_b > 0.0
    assert len(pre["nelder_mead_simplex_steps"]) == 3 and all(step > 0.0 for step in pre["nelder_mead_simplex_steps"])
    assert len(pre["hessian_steps"]) == 3 and all(step > 0.0 for step in pre["hessian_steps"])
    assert pre["starts_chi2_agreement_abs"] > 0.0
    assert spec["tolerance_sigma"] == 0.5


G2B_MAP = (0.2977, 0.6851, 0.02218)
G2B_SDS = (0.0086, 0.0058, 0.00055)
EXPECTED_G2B_CHECKS = {
    "map_omega_m_within_tolerance",
    "map_h0_within_tolerance",
    "starts_converged_and_agree",
    "starts_chi2_agree_with_map",
    "newton_step_small",
    "newton_step_is_minus_hinv_gradient",
    "sigma_stable_at_double_step",
    "hessian_exactly_symmetric",
    "hessian_positive_definite",
    "starts_are_the_frozen_starts",
    "hessian_steps_are_the_frozen_steps",
    "simplex_steps_are_the_frozen_steps",
    "map_inside_nuisance_box",
    "chi2_min_is_finite_and_non_negative",
    "sigmas_match_cov_diagonal",
    "cov_exactly_symmetric",
    "cov_is_twice_inverse_hessian",
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
    "map_is_the_least_scoring_endpoint",
    "all",
}


def _stored_g2b_fit():
    """A deep copy of the stored G2b fit, so that a test can alter one field without touching the record."""
    return copy.deepcopy(gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["fit"])


def _g2b_starts(mapped):
    pre = _design()["calibration_targets"]["G2b"]["numerical_preconditions"]
    return [{"start": list(s), "x": list(mapped), "chi2": 0.0, "success": True} for s in pre["nelder_mead_starts"]]


def _g2b_fit(mapped=G2B_MAP, sds=G2B_SDS, hess=None, starts=None, newton=None, double=None, chi2_min=0.0):
    """A G2b fit dict whose record guards hold by construction: Cov = 2 H^-1 with H = diag(2 / sd^2) unless hess is
    given, and the gradient is -H times the Newton step, so the stored Newton step is exactly -H^-1 times the gradient."""
    pre = _design()["calibration_targets"]["G2b"]["numerical_preconditions"]
    sd = np.array(sds, dtype=float)
    h_mat = np.diag(2.0 / sd**2) if hess is None else np.array(hess, dtype=float)
    step = np.zeros(3) if newton is None else np.array(newton, dtype=float)
    grad = -h_mat @ step
    cov = 2.0 * np.linalg.inv(h_mat)
    cov = 0.5 * (cov + cov.T)
    return {
        "omega_m_map": float(mapped[0]),
        "h_map": float(mapped[1]),
        "omega_b_map": float(mapped[2]),
        "chi2_min": float(chi2_min),
        "sigma_omega_m": float(sds[0]),
        "sigma_h": float(sds[1]),
        "sigma_omega_b": float(sds[2]),
        "cov": cov.tolist(),
        "hessian": h_mat.tolist(),
        "gradient": grad.tolist(),
        "newton_step": step.tolist(),
        "starts": _g2b_starts(mapped) if starts is None else starts,
        "steps": list(pre["hessian_steps"]),
        "simplex_steps": list(pre["nelder_mead_simplex_steps"]),
        "sigma_at_double_step": [float(v) for v in (sds if double is None else double)],
    }


def test_g2b_judge_applies_the_frozen_rules_at_their_edges():
    """Each frozen G2b rule at its edge, read from its own key. A synthetic fit has no objective behind it, so every replay key is
    False on it and the edges are judged through the rule keys (the G2a pattern, board #3375)."""
    d = _design()
    spec = d["calibration_targets"]["G2b"]
    (om_t, om_sd), (h0_t, h0_sd) = spec["targets"]["Omega_m"], spec["targets"]["H0"]
    sds = (om_sd, h0_sd / 100.0, G2B_SDS[2])
    centre = (om_t, h0_t / 100.0, G2B_MAP[2])

    def rules(fit):
        checks = gate.g2b_checks(fit, d)
        assert all(checks[key] is False for key in gate.G2B_REPLAY_KEYS)
        return checks

    # map rule: MAP within 0.5 target sigma of Omega_m and of H0 = 100 h
    inside = rules(_g2b_fit((om_t + 0.49 * om_sd, (h0_t - 0.49 * h0_sd) / 100.0, G2B_MAP[2]), sds))
    assert inside["map_omega_m_within_tolerance"] is True and inside["map_h0_within_tolerance"] is True
    moved = _g2b_fit((om_t + 0.51 * om_sd, h0_t / 100.0, G2B_MAP[2]), sds)
    assert rules(moved)["map_omega_m_within_tolerance"] is False
    moved = _g2b_fit((om_t, (h0_t + 0.51 * h0_sd) / 100.0, G2B_MAP[2]), sds)
    assert rules(moved)["map_h0_within_tolerance"] is False
    # A07 (i): every start converged and within 0.001 fitted sigma of the MAP
    near = _g2b_starts(centre)
    near[0]["x"][2] += 0.0009 * sds[2]
    assert rules(_g2b_fit(centre, sds, starts=near))["starts_converged_and_agree"] is True
    far = _g2b_starts(centre)
    far[0]["x"][2] += 0.0011 * sds[2]
    assert rules(_g2b_fit(centre, sds, starts=far))["starts_converged_and_agree"] is False
    off = _g2b_starts(centre)
    off[0]["x"][0] += 0.5 * sds[0]
    assert rules(_g2b_fit(centre, sds, starts=off))["starts_converged_and_agree"] is False
    unconverged = _g2b_starts(centre)
    unconverged[0]["success"] = False
    assert rules(_g2b_fit(centre, sds, starts=unconverged))["starts_converged_and_agree"] is False
    # A07 (v): every start's chi2 within 1e-6 of the MAP chi2
    chi = _g2b_starts(centre)
    chi[1]["chi2"] = 5e-7
    assert rules(_g2b_fit(centre, sds, starts=chi))["starts_chi2_agree_with_map"] is True
    chi[1]["chi2"] = 2e-6
    assert rules(_g2b_fit(centre, sds, starts=chi))["starts_chi2_agree_with_map"] is False
    # A07 (ii): Newton step below 0.001 fitted sigma in each parameter
    assert rules(_g2b_fit(centre, sds, newton=(0.0009 * sds[0], 0.0, 0.0)))["newton_step_small"] is True
    assert rules(_g2b_fit(centre, sds, newton=(0.0011 * sds[0], 0.0, 0.0)))["newton_step_small"] is False
    # A07 (iii): sigmas at doubled Hessian steps agree to 1e-4 relative
    doubled = (sds[0] * 1.00009, sds[1], sds[2])
    assert rules(_g2b_fit(centre, sds, double=doubled))["sigma_stable_at_double_step"] is True
    doubled = (sds[0] * 1.0002, sds[1], sds[2])
    assert rules(_g2b_fit(centre, sds, double=doubled))["sigma_stable_at_double_step"] is False
    assert rules(_g2b_fit(centre, sds, chi2_min=float("nan")))["chi2_min_is_finite_and_non_negative"] is False


def test_an_indefinite_g2b_hessian_is_refused_by_the_positive_definite_rules():
    d = _design()
    hess = [[2.0, 3.0, 0.0], [3.0, 2.0, 0.0], [0.0, 0.0, 1.0]]
    fit = _g2b_fit(G2B_MAP, G2B_SDS, hess=hess)
    checks = gate.g2b_checks(fit, d)
    assert checks["hessian_positive_definite"] is False
    assert checks["cov_is_twice_inverse_hessian"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_g2b_judge_on_the_stored_record_is_the_full_named_check_set():
    checks = gate.g2b_checks(_stored_g2b_fit(), _design())
    assert set(checks) == EXPECTED_G2B_CHECKS
    assert all(value is True for value in checks.values())


def test_g2b_record_is_strict_current_and_self_consistent():
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    assert record["schema"] == gate.CALIBRATION_G2B_SCHEMA and record["stage"] == "G2b"
    assert record["inputs"] == {name: gate.sha256_of(HERE / name) for name in gate.G2B_INPUTS}
    assert record["checks"] == gate.g2b_checks(record["fit"], d)
    assert record["grade"] == gate.judge_g2b(record["fit"], d)
    assert gate.grade_g2b(d)[0] == record["grade"]


def test_g2b_is_wired_into_the_grade_map():
    d = _design()
    grades, evidence = gate.compute_grades(d)
    assert grades["G2b"] == gate.grade_g2b(d)[0]
    assert evidence["G2b"]["checks"] == gate.g2b_checks(_stored_g2b_fit(), d)


def test_g2b_fit_reproduces_the_stored_record_to_1e6():
    import calibrate_g2b

    d = _design()
    stored = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    fresh = calibrate_g2b.build_record(d)
    for key in ("omega_m_map", "h_map", "omega_b_map", "sigma_omega_m", "sigma_h", "sigma_omega_b", "chi2_min"):
        assert abs(fresh["fit"][key] - stored["fit"][key]) < 1e-6 * max(1.0, abs(stored["fit"][key])), key
    assert fresh["checks"] == stored["checks"]
    assert fresh["grade"] == stored["grade"]
    assert fresh["inputs"] == stored["inputs"]


def test_stale_g2b_record_is_pending_not_graded(tmp_path, monkeypatch):
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    record["inputs"]["bao_model.py"] = "0" * 64
    target = tmp_path / "calibration_g2b_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2B_PATH", target)
    grade, evidence = gate.grade_g2b(d)
    assert grade == "PENDING" and "bao_model.py" in evidence["reason"]
    assert gate.compute_grades(d)[0]["G2b"] == "PENDING"


def test_missing_g2b_record_is_pending(tmp_path, monkeypatch):
    monkeypatch.setattr(gate, "CALIBRATION_G2B_PATH", tmp_path / "absent.json")
    assert gate.grade_g2b(_design())[0] == "PENDING"


def test_g2b_record_that_disagrees_with_its_numbers_is_refused(tmp_path, monkeypatch):
    record = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    record["grade"] = "FAIL" if record["grade"] == "PASS" else "PASS"
    target = tmp_path / "calibration_g2b_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2B_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2b(_design())


def test_a_truncated_g2b_record_is_refused_when_its_stored_checks_are_kept(tmp_path, monkeypatch):
    record = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    record["fit"]["starts"] = record["fit"]["starts"][:1]
    target = tmp_path / "calibration_g2b_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2B_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2b(_design())


def test_a_tampered_g2b_fit_cannot_grade_pass_even_with_matching_stored_checks(tmp_path, monkeypatch):
    d = _design()
    record = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)
    record["fit"]["starts"] = record["fit"]["starts"][:1]
    record["checks"] = gate.g2b_checks(record["fit"], d)
    record["grade"] = gate.judge_g2b(record["fit"], d)
    target = tmp_path / "calibration_g2b_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2B_PATH", target)
    grade, evidence = gate.grade_g2b(d)
    assert grade == "FAIL"
    assert evidence["checks"]["starts_are_the_frozen_starts"] is False


def _g2b_first_start_moved(fit):
    fit["starts"][0]["start"] = [0.21, 0.62, 0.0215]


def _g2b_starts_cut_to_one(fit):
    fit["starts"] = fit["starts"][:1]


def _g2b_first_chi2_off(fit):
    fit["starts"][0]["chi2"] += 1e-3


def _g2b_first_x_displaced(fit):
    fit["starts"][0]["x"][0] += 0.5 * fit["sigma_omega_m"]


def _g2b_first_no_success(fit):
    fit["starts"][0]["success"] = False


def _g2b_first_success_as_int(fit):
    fit["starts"][0]["success"] = 1


def _g2b_gradient_off(fit):
    fit["gradient"][0] += 1e-3


def _g2b_newton_large(fit):
    fit["newton_step"][0] = 0.01 * fit["sigma_omega_m"]


def _g2b_double_step_off(fit):
    fit["sigma_at_double_step"][0] *= 1.001


def _g2b_sigma_omega_m_halved(fit):
    fit["sigma_omega_m"] *= 0.5


def _g2b_hessian_doubled(fit):
    fit["hessian"] = [[2.0 * value for value in row] for row in fit["hessian"]]


def _g2b_cov_off_diagonal(fit):
    fit["cov"][0][1] += 1e-6


def _g2b_chi2_negative(fit):
    fit["chi2_min"] = -999.0


# Each mutation of the stored G2b fit fails exactly the named check(s), and nothing else.
G2B_MUTATIONS = [
    ("first start moved off the frozen start", _g2b_first_start_moved, {"starts_are_the_frozen_starts"}),
    (
        "start list cut to one run",
        _g2b_starts_cut_to_one,
        {"starts_are_the_frozen_starts", "map_is_the_least_scoring_endpoint"},
    ),
    ("Hessian steps [99, 99, 99]", _setter(("steps",), [99.0, 99.0, 99.0]), {"hessian_steps_are_the_frozen_steps"}),
    (
        "simplex steps [0.02, 0.02, 0.001]",
        _setter(("simplex_steps",), [0.02, 0.02, 0.001]),
        {"simplex_steps_are_the_frozen_steps"},
    ),
    (
        "first run chi2 off by 1e-3",
        _g2b_first_chi2_off,
        {"starts_chi2_agree_with_map", "starts_chi2_are_the_objective_at_their_endpoints"},
    ),
    (
        "chi2_min -999",
        _g2b_chi2_negative,
        {
            "chi2_min_is_finite_and_non_negative",
            "starts_chi2_agree_with_map",
            "chi2_min_is_the_objective_at_map",
        },
    ),
    (
        "first run x displaced by half a sigma",
        _g2b_first_x_displaced,
        {"starts_converged_and_agree", "starts_chi2_are_the_objective_at_their_endpoints"},
    ),
    ("first run reports no success", _g2b_first_no_success, {"starts_converged_and_agree"}),
    ("first run success as integer 1", _g2b_first_success_as_int, {"starts_converged_and_agree"}),
    (
        "gradient[0] off by 1e-3",
        _g2b_gradient_off,
        {"newton_step_is_minus_hinv_gradient", "gradient_is_the_objective_gradient_at_map"},
    ),
    ("Newton step 0.01 sigma in Omega_m", _g2b_newton_large, {"newton_step_small", "newton_step_is_minus_hinv_gradient"}),
    (
        "double-step sigma of Omega_m off by 0.1 percent",
        _g2b_double_step_off,
        {"sigma_stable_at_double_step", "sigma_at_double_step_is_the_objective_double_step_sigma"},
    ),
    (
        "sigma_omega_m halved alone",
        _g2b_sigma_omega_m_halved,
        {"sigmas_match_cov_diagonal", "sigma_stable_at_double_step"},
    ),
    (
        "Hessian doubled",
        _g2b_hessian_doubled,
        {
            "cov_is_twice_inverse_hessian",
            "newton_step_is_minus_hinv_gradient",
            "hessian_is_the_objective_hessian_at_map",
        },
    ),
    (
        "Cov off-diagonal moved alone",
        _g2b_cov_off_diagonal,
        {"cov_exactly_symmetric", "cov_is_twice_inverse_hessian"},
    ),
]


@pytest.mark.parametrize("label, mutate, expected", G2B_MUTATIONS, ids=[m[0] for m in G2B_MUTATIONS])
def test_each_g2b_record_mutation_is_caught_by_its_named_check(label, mutate, expected):
    d = _design()
    fit = _stored_g2b_fit()
    mutate(fit)
    checks = gate.g2b_checks(fit, d)
    failing = {name for name, ok in checks.items() if name != "all" and ok is not True}
    assert failing == expected, label
    assert checks["all"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


G2B_BOOL_PATHS = [
    ("omega_m_map", ("omega_m_map",)),
    ("h_map", ("h_map",)),
    ("omega_b_map", ("omega_b_map",)),
    ("sigma_h", ("sigma_h",)),
    ("chi2_min", ("chi2_min",)),
    ("gradient", ("gradient", 0)),
    ("newton_step", ("newton_step", 1)),
    ("sigma_at_double_step", ("sigma_at_double_step", 0)),
    ("steps", ("steps", 0)),
    ("simplex_steps", ("simplex_steps", 0)),
    ("cov", ("cov", 0, 1)),
    ("hessian", ("hessian", 1, 1)),
    ("start coordinate", ("starts", 0, "start", 1)),
    ("run x", ("starts", 2, "x", 0)),
    ("run chi2", ("starts", 0, "chi2")),
]


@pytest.mark.parametrize("path", [p for _, p in G2B_BOOL_PATHS], ids=[i for i, _ in G2B_BOOL_PATHS])
def test_a_bool_where_a_g2b_number_belongs_is_refused_as_malformed(path):
    fit = _stored_g2b_fit()
    _set_path(fit, path, True)
    with pytest.raises(ValueError):
        gate.g2b_checks(fit, _design())


NON_FINITE_G2B = [
    (("chi2_min",), float("nan")),
    (("sigma_h",), float("nan")),
    (("cov", 0, 0), float("inf")),
    (("hessian", 1, 1), float("nan")),
    (("gradient", 0), float("inf")),
]


@pytest.mark.parametrize("path, value", NON_FINITE_G2B)
def test_a_non_finite_g2b_record_value_fails_closed(path, value):
    fit = _stored_g2b_fit()
    _set_path(fit, path, value)
    assert gate.judge_g2b(fit, _design()) == "FAIL"


G2B_ULP_TAMPERS = [
    ("chi2_min", _ulp_up("chi2_min"), "chi2_min_is_the_objective_at_map"),
    ("gradient", _ulp_up("gradient", 0), "gradient_is_the_objective_gradient_at_map"),
    ("hessian", _ulp_up("hessian", 0, 0), "hessian_is_the_objective_hessian_at_map"),
    (
        "double-step sigma",
        _ulp_up("sigma_at_double_step", 0),
        "sigma_at_double_step_is_the_objective_double_step_sigma",
    ),
    ("start chi2", _ulp_up("starts", 0, "chi2"), "starts_chi2_are_the_objective_at_their_endpoints"),
]


@pytest.mark.parametrize("label, mutate, key", G2B_ULP_TAMPERS, ids=[t[0] for t in G2B_ULP_TAMPERS])
def test_a_one_ulp_change_to_a_replayed_g2b_quantity_is_refused_by_its_replay_key(label, mutate, key):
    d = _design()
    fit = _stored_g2b_fit()
    mutate(fit)
    checks = gate.g2b_checks(fit, d)
    assert checks[key] is False, label
    assert checks["all"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


def _g2b_objective_for_tests():
    d = _design()
    rows, data, cov_inv, _ = gate.bao_replay_inputs(d)
    return gate.g2b_objective(rows, data, cov_inv, d)


def test_the_stored_g2b_record_passes_every_replay_key_and_the_least_scoring_key():
    checks = gate.g2b_checks(_stored_g2b_fit(), _design())
    assert all(checks[key] is True for key in gate.G2B_REPLAY_KEYS + ("map_is_the_least_scoring_endpoint",))


def test_a_g2b_map_moved_with_its_own_chi2_is_refused_by_the_derivative_and_endpoint_keys():
    """A chi2 replay alone accepts a MAP moved within tolerance_sigma, when chi2_min is set to the objective there. The gradient,
    the Hessian and the endpoints still belong to the genuine MAP, so they refuse it (board #4194)."""
    d = _design()
    fit = _stored_g2b_fit()
    fit["omega_m_map"] = fit["omega_m_map"] + 0.4 * fit["sigma_omega_m"]  # 0.4 fitted sigma, inside the 0.5 target sigma
    moved = np.array([fit["omega_m_map"], fit["h_map"], fit["omega_b_map"]])
    fit["chi2_min"] = float(_g2b_objective_for_tests()(moved))
    checks = gate.g2b_checks(fit, d)
    assert checks["map_omega_m_within_tolerance"] is True
    assert checks["chi2_min_is_the_objective_at_map"] is True
    assert checks["gradient_is_the_objective_gradient_at_map"] is False
    assert checks["hessian_is_the_objective_hessian_at_map"] is False
    assert checks["map_is_the_least_scoring_endpoint"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_a_g2b_map_outside_the_nuisance_box_fails_every_replay_key_without_raising():
    d = _design()
    fit = _stored_g2b_fit()
    fit["omega_m_map"] = 0.99  # outside the Omega_m box [0.05, 0.95], where the objective is constant and has no replay
    checks = gate.g2b_checks(fit, d)
    assert all(checks[key] is False for key in gate.G2B_REPLAY_KEYS)
    assert checks["map_inside_nuisance_box"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


@pytest.mark.parametrize("start", [0, 2, 3])
def test_a_g2b_map_moved_onto_each_non_minimum_start_with_recomputed_derivatives_fails_only_the_least_scoring_key(start):
    """Start 1 is the least-scoring endpoint of the stored record, and starts 0, 2 and 3 are not (boards #4194, #4260). With the
    MAP moved onto one of them and every derivative and chi2 recomputed there, the least-scoring key alone refuses it."""
    d = _design()
    stored = _stored_g2b_fit()
    fit = _recomputed_g2b_fit(stored["starts"][start]["x"], starts=stored["starts"])
    checks = gate.g2b_checks(fit, d)
    assert _false_keys(checks) == {"map_is_the_least_scoring_endpoint", "all"}
    assert gate.judge_g2b(fit, d) == "FAIL"


def _recomputed_g2b_fit(mapped, starts=None):
    """A G2b fit whose every number is recomputed from the frozen objective at mapped. Unless starts is given, every Nelder-Mead
    endpoint is placed there. Only the distance of mapped from the genuine optimum is left for the rules to see (board #4194)."""
    d = _design()
    pre = d["calibration_targets"]["G2b"]["numerical_preconditions"]
    rows, data, cov_inv, _ = gate.bao_replay_inputs(d)
    objective = gate.g2b_objective(rows, data, cov_inv, d)
    steps = list(pre["hessian_steps"])
    x = np.array(mapped, dtype=float)
    chi2 = float(objective(x))
    hess = gate.central_hessian(objective, x, steps)
    grad = gate.central_gradient(objective, x, steps)
    cov = 2.0 * np.linalg.inv(hess)
    cov = 0.5 * (cov + cov.T)
    sigma = np.sqrt(np.diag(cov))
    newton = -np.linalg.solve(hess, grad)
    hess_double = gate.central_hessian(objective, x, [2.0 * s for s in steps])
    if starts is None:
        starts = [
            {"start": list(s), "x": [float(v) for v in x], "chi2": chi2, "success": True} for s in pre["nelder_mead_starts"]
        ]
    return {
        "omega_m_map": float(x[0]),
        "h_map": float(x[1]),
        "omega_b_map": float(x[2]),
        "chi2_min": chi2,
        "sigma_omega_m": float(sigma[0]),
        "sigma_h": float(sigma[1]),
        "sigma_omega_b": float(sigma[2]),
        "cov": cov.tolist(),
        "hessian": hess.tolist(),
        "gradient": grad.tolist(),
        "newton_step": newton.tolist(),
        "starts": starts,
        "steps": steps,
        "simplex_steps": list(pre["nelder_mead_simplex_steps"]),
        "sigma_at_double_step": np.sqrt(np.diag(2.0 * np.linalg.inv(hess_double))).tolist(),
    }


def test_the_all_endpoints_forgery_at_0p3_sigma_is_refused_by_the_newton_rule():
    """The forgery that moves the MAP, places every endpoint on it and recomputes every derivative from the frozen objective. The
    replay keys and the least-scoring key all hold, so the Newton rule (0.001 fitted sigma) is what refuses it (board #4194)."""
    d = _design()
    stored = _stored_g2b_fit()
    mapped = (stored["omega_m_map"] + 0.3 * stored["sigma_omega_m"], stored["h_map"], stored["omega_b_map"])
    fit = _recomputed_g2b_fit(mapped)
    checks = gate.g2b_checks(fit, d)
    assert all(checks[key] is True for key in gate.G2B_REPLAY_KEYS + ("map_is_the_least_scoring_endpoint",))
    assert checks["map_omega_m_within_tolerance"] is True
    assert checks["newton_step_small"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


@pytest.mark.parametrize("offset_sigma, accepted", [(0.0009, True), (0.0011, False)], ids=["0.0009 sigma", "0.0011 sigma"])
def test_the_all_endpoints_forgery_is_accepted_only_inside_the_newton_tolerance(offset_sigma, accepted):
    """Open Limit 17, pinned (board #4510). An all-endpoints forgery, with every derivative recomputed, moved by offset_sigma of
    the fitted sigma in both coordinates, passes while its Newton step is inside newton_step_sigma and is refused beyond it. The
    judge does not show that the four starts were run, or that the MAP is the global minimum."""
    d = _design()
    stored = _stored_g2b_fit()
    mapped = (
        stored["omega_m_map"] + offset_sigma * stored["sigma_omega_m"],
        stored["h_map"] + offset_sigma * stored["sigma_h"],
        stored["omega_b_map"],
    )
    fit = _recomputed_g2b_fit(mapped)
    checks = gate.g2b_checks(fit, d)
    assert checks["map_is_the_least_scoring_endpoint"] is True
    assert checks["newton_step_small"] is accepted
    assert gate.judge_g2b(fit, d) == ("PASS" if accepted else "FAIL")


def _g2b_moved_fit(omega_m, h, truthful):
    """The stored G2b fit with the MAP and every Nelder-Mead endpoint moved to (omega_m, h), with omega_b unchanged and every
    derivative left as stored. With truthful, chi2_min and each endpoint chi2 are the frozen objective at the moved point;
    otherwise the stored chi2 values are kept (boards #4194 and #4206)."""
    fit = _stored_g2b_fit()
    omega_b = fit["omega_b_map"]
    fit["omega_m_map"], fit["h_map"] = float(omega_m), float(h)
    for run in fit["starts"]:
        run["x"] = [float(omega_m), float(h), float(omega_b)]
    if truthful:
        value = float(_g2b_objective_for_tests()(np.array([omega_m, h, omega_b], dtype=float)))
        fit["chi2_min"] = value
        for run in fit["starts"]:
            run["chi2"] = value
    return fit


def _false_keys(checks):
    return {key for key, value in checks.items() if value is False}


@pytest.mark.parametrize("offset", [0.1, 1.0, 1.0e6], ids=["0.1", "1", "1e6"])
def test_a_coordinated_chi2_offset_on_the_map_and_every_endpoint_fails_only_the_chi2_replays(offset):
    """Boards #4194 and #4279: chi2_min and each endpoint chi2 raised by the same offset. Every record guard and the least-scoring
    key still hold, so the two chi2 replays alone refuse it."""
    d = _design()
    fit = _stored_g2b_fit()
    fit["chi2_min"] = fit["chi2_min"] + offset
    for run in fit["starts"]:
        run["chi2"] = run["chi2"] + offset
    checks = gate.g2b_checks(fit, d)
    assert _false_keys(checks) == {
        "chi2_min_is_the_objective_at_map",
        "starts_chi2_are_the_objective_at_their_endpoints",
        "all",
    }
    assert gate.judge_g2b(fit, d) == "FAIL"


@pytest.mark.parametrize(
    "offset_sd",
    [(0.0, 0.0), (0.49, 0.49)],
    ids=["at the exact targets", "0.49 target sd off target in both coordinates"],
)
def test_pumice_4206_moved_coordinates_with_truthful_chi2_and_stale_derivatives_fail_the_derivative_replays(offset_sd):
    """Board #4206: the MAP and every endpoint moved to a point inside the target tolerance, with chi2 truthful there and the
    gradient, Hessian and double-step sigmas kept from the genuine MAP. The chi2 replays pass and the record guards hold, so only
    the derivative replays refuse it."""
    d = _design()
    fit = _g2b_moved_fit(G2B_MAP[0] + offset_sd[0] * G2B_SDS[0], G2B_MAP[1] + offset_sd[1] * G2B_SDS[1], truthful=True)
    checks = gate.g2b_checks(fit, d)
    assert checks["map_omega_m_within_tolerance"] is True and checks["map_h0_within_tolerance"] is True
    assert checks["newton_step_small"] is True
    assert checks["newton_step_is_minus_hinv_gradient"] is True
    assert checks["chi2_min_is_the_objective_at_map"] is True
    assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is True
    assert checks["map_is_the_least_scoring_endpoint"] is True
    assert _false_keys(checks) == {
        "gradient_is_the_objective_gradient_at_map",
        "hessian_is_the_objective_hessian_at_map",
        "sigma_at_double_step_is_the_objective_double_step_sigma",
        "all",
    }
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_helix_4194_map_and_endpoints_moved_by_0p3_sd_with_nothing_else_changed_fail_every_replay_key():
    """Board #4194: the MAP and every endpoint moved to 0.3 target sd off target in both coordinates, with the stored chi2 and
    derivatives unchanged. The endpoints sit on the MAP, so the least-scoring key holds, and each replay key refuses it."""
    d = _design()
    fit = _g2b_moved_fit(G2B_MAP[0] + 0.3 * G2B_SDS[0], G2B_MAP[1] + 0.3 * G2B_SDS[1], truthful=False)
    checks = gate.g2b_checks(fit, d)
    assert checks["map_omega_m_within_tolerance"] is True and checks["map_h0_within_tolerance"] is True
    assert checks["map_is_the_least_scoring_endpoint"] is True
    assert _false_keys(checks) == set(gate.G2B_REPLAY_KEYS) | {"all"}
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_doubled_stencil_sigmas_set_equal_to_the_base_sigmas_fail_only_the_double_step_replay():
    """Board #4279 control (b): the stored double-step sigmas replaced by the base sigmas. The frozen sigma_stable_at_double_step
    rule still holds, since the difference is zero, so the double-step replay alone refuses it."""
    d = _design()
    fit = _stored_g2b_fit()
    fit["sigma_at_double_step"] = [fit["sigma_omega_m"], fit["sigma_h"], fit["sigma_omega_b"]]
    checks = gate.g2b_checks(fit, d)
    assert checks["sigma_stable_at_double_step"] is True
    assert _false_keys(checks) == {"sigma_at_double_step_is_the_objective_double_step_sigma", "all"}
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_a_coherently_scaled_hessian_gradient_covariance_and_sigmas_fail_only_the_derivative_replays():
    """Board #4279 control (c): the Hessian and gradient multiplied by 4, Cov by 1/4, and the sigmas and double-step sigmas
    by 1/2. These are powers of two, so every scaling is exact in binary64. The Newton step and Cov = 2 H^-1 are preserved, so the record
    guards hold, and only the gradient, Hessian and double-step replays refuse it."""
    d = _design()
    fit = _stored_g2b_fit()
    fit["hessian"] = [[4.0 * v for v in row] for row in fit["hessian"]]
    fit["gradient"] = [4.0 * v for v in fit["gradient"]]
    fit["cov"] = [[0.25 * v for v in row] for row in fit["cov"]]
    fit["sigma_omega_m"] = 0.5 * fit["sigma_omega_m"]
    fit["sigma_h"] = 0.5 * fit["sigma_h"]
    fit["sigma_omega_b"] = 0.5 * fit["sigma_omega_b"]
    fit["sigma_at_double_step"] = [0.5 * v for v in fit["sigma_at_double_step"]]
    checks = gate.g2b_checks(fit, d)
    assert checks["newton_step_small"] is True
    assert checks["newton_step_is_minus_hinv_gradient"] is True
    assert checks["cov_is_twice_inverse_hessian"] is True
    assert checks["sigmas_match_cov_diagonal"] is True
    assert _false_keys(checks) == {
        "gradient_is_the_objective_gradient_at_map",
        "hessian_is_the_objective_hessian_at_map",
        "sigma_at_double_step_is_the_objective_double_step_sigma",
        "all",
    }
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_g2c_preconditions_are_frozen_inside_the_prior_box():
    d = _design()
    spec = d["calibration_targets"]["G2c"]
    pre = spec["numerical_preconditions"]
    assert pre["amendment"] == "A08"
    assert any(a["id"] == "A08" and a["before_calibration_fit"] is True for a in d["amendments"])
    om_lo, om_hi = d["nuisance"]["omega_m_box"]
    (w0_lo, w0_hi), (wa_lo, wa_hi) = d["model"]["prior_box"]["w0"], d["model"]["prior_box"]["wa"]
    lcdm_w0, lcdm_wa = -1.0, 0.0
    assert w0_lo < lcdm_w0 < w0_hi and wa_lo < lcdm_wa < wa_hi, "LCDM must lie inside the prior box"
    assert lcdm_w0 + lcdm_wa < 0.0
    assert len(pre["nelder_mead_starts"]) == 4
    for om, p, w0, wa in pre["nelder_mead_starts"]:
        assert om_lo < om < om_hi and p > 0.0
        assert w0_lo < w0 < w0_hi and wa_lo < wa < wa_hi and w0 + wa < 0.0
    assert len(pre["nelder_mead_simplex_steps"]) == 4 and all(step > 0.0 for step in pre["nelder_mead_simplex_steps"])
    assert len(pre["hessian_steps"]) == 4 and all(step > 0.0 for step in pre["hessian_steps"])
    assert pre["starts_chi2_agreement_abs"] > 0.0
    assert spec["sigma_window"] == FROZEN["sigma_window"]


# --- A09: scale-free covariance guard for the G2a and G2b records -----------------------------------


def test_a09_is_recorded_before_the_g2c_fit():
    a09 = [a for a in _design()["amendments"] if a["id"] == "A09"]
    assert len(a09) == 1
    assert a09[0]["pre_grid"] is True and a09[0]["before_calibration_fit"] is True
    assert set(a09[0]["amends"]) == {"calibration_targets.G2a", "calibration_targets.G2b", "gates.G2a", "gates.G2b"}


def test_a09_tolerance_is_the_frozen_numerical_bound():
    assert gate.COV_CONGRUENCE_TOLERANCE == 1e-9


def test_a09_archived_covariances_pass_the_congruence_guard():
    g2a = gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]
    g2b = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["fit"]
    assert gate._cov_is_twice_inverse_hessian(g2a) is True
    assert gate._cov_is_twice_inverse_hessian_n(g2b["cov"], g2b["hessian"]) is True


def test_a09_refuses_the_coordinated_variance_ratio_that_the_absolute_tolerance_accepted():
    cov, hess = np.diag([2.0, 2.0, 1e-12]), np.diag([1.0, 1.0, 1e21])
    # the absolute-tolerance rule that A09 replaces accepted this pair
    assert np.allclose(cov, 2.0 * np.linalg.inv(hess), rtol=1e-9, atol=1e-12 * 2.0)
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is False


def test_a09_refuses_the_same_coordinated_pair_through_the_g2a_rule():
    fit = {"cov": [[2.0, 0.0], [0.0, 1e-12]], "hessian": [[1.0, 0.0], [0.0, 1e21]]}
    assert gate._cov_is_twice_inverse_hessian(fit) is False


@pytest.mark.parametrize("k", [0, 19, 20, 50, 300])
def test_a09_a_factor_two_variance_error_is_refused_at_every_unit_scale(k):
    # H = I with Cov = diag(2, 2, 4) is off by a factor two in the third variance. Reparameterising the third
    # coordinate by 2**-k changes both matrices, and the congruence residual does not move, so every scale refuses.
    hess = np.diag([1.0, 1.0, 4.0 ** k])
    bad_cov = np.diag([2.0, 2.0, 4.0 * 4.0 ** (-k)])
    good_cov = 2.0 * np.linalg.inv(hess)
    assert gate._cov_is_twice_inverse_hessian_n(bad_cov.tolist(), hess.tolist()) is False
    assert gate._cov_is_twice_inverse_hessian_n(good_cov.tolist(), hess.tolist()) is True


def test_a09_full_norm_refuses_a_residual_that_the_symmetry_tolerance_accepts():
    a, b = 1e-9 - 1e-19, 1e-9 + 5e-19
    cov = [[2.0, 2.0 * a], [2.0 * b, 2.0]]
    assert np.allclose(cov, np.transpose(cov), rtol=1e-9, atol=0.0)
    assert gate._cov_is_twice_inverse_hessian_n(cov, np.eye(2).tolist()) is False


@pytest.mark.parametrize(
    "h_scale, cov_scale, expected",
    [
        (1e-308, 1.0, False),  # H = 1e-308 I with a unit covariance: residual 1
        (1e-308, 1e308, False),  # residual 1/2; 2 H^-1 = 2e308 is not representable
        (1e308, 1e308, False),  # the congruence product overflows and is refused without a warning
        (2e-308, 1e308, True),  # exact: 2 H^-1 = 1e308 I
        (1e308, 2e-308, True),  # exact: 2 H^-1 = 2e-308 I
        (1e-300, 2e300, True),
        (1e300, 2e-300, True),
    ],
)
def test_a09_extreme_scales_are_judged_without_warnings(h_scale, cov_scale, expected):
    hess = (h_scale * np.eye(3)).tolist()
    cov = (cov_scale * np.eye(3)).tolist()
    assert gate._cov_is_twice_inverse_hessian_n(cov, hess) is expected


def test_a09_a_non_finite_newton_reference_is_refused_without_a_warning():
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0], (1e-308 * np.eye(2)).tolist(), [1e300, 1e300]) is False


# --- A10: scale-free Newton-consistency check for the G2b record -----------------------------------


def test_a10_is_recorded_before_the_g2c_fit():
    a10 = [a for a in _design()["amendments"] if a["id"] == "A10"]
    assert len(a10) == 1
    assert a10[0]["pre_grid"] is True and a10[0]["before_calibration_fit"] is True
    assert set(a10[0]["amends"]) == {"calibration_targets.G2b", "gates.G2b"}


def test_a10_tolerance_is_the_frozen_bound():
    assert gate.NEWTON_RESIDUAL_TOLERANCE == 1e-9


def test_a10_archived_g2b_newton_step_passes_the_residual_guard():
    fit = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["fit"]
    assert gate._newton_is_minus_hinv_gradient(fit["newton_step"], fit["hessian"], fit["gradient"]) is True


@pytest.mark.parametrize("k", [0, 39, 40, 100, 300])
def test_a10_a_doubled_third_component_is_refused_at_every_unit_scale(k):
    # H = I, grad = (-t, 0, -t) with t = 2**-24. Under the exact reparameterisation q3 = 2**-k x3 the Hessian, the
    # gradient and the step transform together, so the residual does not move and the doubled step must fail at
    # every scale. The power-of-two arithmetic is exact.
    t = 2.0 ** -24
    hess = np.diag([1.0, 1.0, 4.0 ** k]).tolist()
    grad = [-t, 0.0, -t * 2.0 ** k]
    consistent = [t, 0.0, t * 2.0 ** (-k)]
    doubled = [t, 0.0, 2.0 * t * 2.0 ** (-k)]
    assert gate._newton_is_minus_hinv_gradient(consistent, hess, grad) is True
    assert gate._newton_is_minus_hinv_gradient(doubled, hess, grad) is False


@pytest.mark.parametrize("s", [1e-300, 1.0, 1e300])
def test_a10_the_guard_judges_the_same_at_extreme_common_scales(s):
    t = 2.0 ** -24
    eye = np.eye(3).tolist()
    grad = [-s * t, 0.0, -s * t]
    assert gate._newton_is_minus_hinv_gradient([s * t, 0.0, s * t], eye, grad) is True
    assert gate._newton_is_minus_hinv_gradient([s * t, 0.0, 2.0 * s * t], eye, grad) is False


def test_a10_a_zero_gradient_requires_a_zero_step():
    eye = np.eye(3).tolist()
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0, 0.0], eye, [0.0, 0.0, 0.0]) is True
    assert gate._newton_is_minus_hinv_gradient([1e-300, 0.0, 0.0], eye, [0.0, 0.0, 0.0]) is False


def test_a10_a_tiny_gradient_with_a_zero_step_is_refused_exactly():
    # Exact arithmetic does not underflow: the residual is the gradient itself (1e-300 against H = 1e300 I), so it is refused
    hess = (1e300 * np.eye(3)).tolist()
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0, 0.0], hess, [1e-300, 0.0, 0.0]) is False


def test_a10_an_extreme_hessian_is_refused_by_the_g2b_checks_without_a_warning():
    fit = _stored_g2b_fit()
    fit["hessian"] = (1e-308 * np.eye(3)).tolist()
    fit["cov"] = (1e308 * np.eye(3)).tolist()
    checks = gate.g2b_checks(fit, _design())
    assert checks["cov_is_twice_inverse_hessian"] is False
    assert checks["newton_step_is_minus_hinv_gradient"] is False
    assert checks["all"] is False


# --- A11: equilibrated, Cholesky-based guards for the stored pairs ---------------------------------

G2A_SCALES = [(1e-140, 1e140), (1e-10, 1e10), (1.0, 1.0), (1e10, 1e-10), (1e140, 1e-140)]
G2B_SCALES = [(1e-140, 1.0, 1e140), (1e-10, 1.0, 1e10), (1.0, 1.0, 1.0), (1e10, 1.0, 1e-10), (1e140, 1e-140, 1.0)]


def _a11_pair(record):
    path = gate.CALIBRATION_PATH if record == "G2a" else gate.CALIBRATION_G2B_PATH
    fit = gate.load_json_strict(path)["fit"]
    return np.asarray(fit["cov"], dtype=float), np.asarray(fit["hessian"], dtype=float)


def _a11_rescaled(cov, hess, scales):
    # x = S y: the Hessian transforms as S H S and the covariance as S^-1 Cov S^-1. Each entry multiplies the same two
    # factors in either order, so a symmetric pair stays exactly symmetric after rescaling (A13).
    s = np.asarray(scales, dtype=float)
    inv = 1.0 / s
    return cov * np.outer(inv, inv), hess * np.outer(s, s)


def test_a11_is_recorded_before_the_g2c_fit():
    a11 = [a for a in _design()["amendments"] if a["id"] == "A11"]
    assert len(a11) == 1
    assert a11[0]["pre_grid"] is True and a11[0]["before_calibration_fit"] is True
    assert set(a11[0]["amends"]) == {"calibration_targets.G2a", "calibration_targets.G2b", "gates.G2a", "gates.G2b"}


def test_a11_archived_pairs_pass_the_equilibrated_guards():
    cov, hess = _a11_pair("G2a")
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is True
    cov, hess = _a11_pair("G2b")
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is True
    assert gate._hessian_is_symmetric_positive_definite(hess.tolist()) is True


@pytest.mark.parametrize("scales", G2A_SCALES)
def test_a11_the_genuine_g2a_pair_passes_under_diagonal_rescalings(scales):
    cov, hess = _a11_rescaled(*_a11_pair("G2a"), scales)
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is True


@pytest.mark.parametrize("scales", G2B_SCALES)
def test_a11_the_genuine_g2b_pair_passes_under_diagonal_rescalings(scales):
    cov, hess = _a11_rescaled(*_a11_pair("G2b"), scales)
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is True
    assert gate._hessian_is_symmetric_positive_definite(hess.tolist()) is True


@pytest.mark.parametrize("record, scales_list", [("G2a", G2A_SCALES), ("G2b", G2B_SCALES)])
def test_a11_a_factor_two_variance_error_is_refused_under_every_rescaling(record, scales_list):
    base_cov, base_hess = _a11_pair(record)
    for scales in scales_list:
        cov, hess = _a11_rescaled(base_cov, base_hess, scales)
        for i in range(base_cov.shape[0]):
            bad = cov.copy()
            bad[i, i] *= 2.0
            assert gate._cov_is_twice_inverse_hessian_n(bad.tolist(), hess.tolist()) is False


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_a11_an_extreme_asymmetric_pair_is_refused_without_a_warning(sign):
    hess = [[1.0, sign * 1e308], [-sign * 1e308, 1.0]]
    cov = [[2.0, 0.0], [0.0, 2.0]]
    assert gate._hessian_is_symmetric_positive_definite(hess) is False
    assert gate._cov_is_twice_inverse_hessian_n(cov, hess) is False


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_a11_the_full_g2b_grader_refuses_an_extreme_asymmetric_hessian_without_a_warning(sign):
    fit = _stored_g2b_fit()
    fit["hessian"] = [[1.0, sign * 1e308, 0.0], [-sign * 1e308, 1.0, 0.0], [0.0, 0.0, 1.0]]
    checks = gate.g2b_checks(fit, _design())
    assert checks["hessian_exactly_symmetric"] is False
    assert gate.judge_g2b(fit, _design()) == "FAIL"


# --- A12: exact rational form of the Newton residual for the G2b record ----------------------------


def test_a12_is_recorded_before_the_g2c_fit():
    a12 = [a for a in _design()["amendments"] if a["id"] == "A12"]
    assert len(a12) == 1
    assert a12[0]["pre_grid"] is True and a12[0]["before_calibration_fit"] is True
    assert set(a12[0]["amends"]) == {"calibration_targets.G2b", "gates.G2b"}


def test_a12_bound_is_the_exact_square_of_the_frozen_tolerance():
    assert gate.NEWTON_RESIDUAL_BOUND_SQUARED == Fraction(1, 10**18)


def test_a12_archived_g2b_record_is_exactly_symmetric_and_inside_the_exact_bound():
    fit = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["fit"]
    hess = fit["hessian"]
    assert all(hess[i][j] == hess[j][i] for i in range(3) for j in range(3))
    assert gate._newton_is_minus_hinv_gradient(fit["newton_step"], hess, fit["gradient"]) is True


@pytest.mark.parametrize("m, expected", [(3, False), (4, True), (5, False)])
def test_a12_subnormal_doubled_steps_are_decided_exactly(m, expected):
    # Board #1990: H = diag(1, 1, 4), step (0, 0, -u) with u = 2**-1074, gradient (0, 0, m u). The exact relative residual
    # is |4 - m| / m, so m = 3 and m = 5 fail and m = 4 is the valid control.
    u = 2.0 ** -1074
    hess = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 4.0]]
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0, -u], hess, [0.0, 0.0, m * u]) is expected


def test_a12_the_wide_range_control_is_judged_exactly():
    # Board #1995: H = diag(u, u, 1), step (2**1022, 2**1023, 0), gradient -H step. Each product is exact, so the residual is zero.
    u = 2.0 ** -1074
    hess = [[u, 0.0, 0.0], [0.0, u, 0.0], [0.0, 0.0, 1.0]]
    step = [2.0 ** 1022, 2.0 ** 1023, 0.0]
    grad = [-u * step[0], -u * step[1], 0.0]
    assert gate._newton_is_minus_hinv_gradient(step, hess, grad) is True


@pytest.mark.parametrize("k", [1, 10, 20, 24, 26, 30, 40, 52])
def test_a12_a_correlated_valid_system_passes_and_its_doubled_step_fails(k):
    # Boards #1981 and #2011: a correlated block with diagonal (1 + v)/2 and off-diagonal (1 - v)/2, v = 2**-k, and a unit
    # direction. Every entry is exact in binary64 for k <= 52, and the valid step (1, -1, 0) has zero residual.
    v = 2.0 ** -k
    a, b = (1.0 + v) / 2.0, (1.0 - v) / 2.0
    hess = [[a, b, 0.0], [b, a, 0.0], [0.0, 0.0, 1.0]]
    grad = [-v, v, 0.0]
    assert gate._newton_is_minus_hinv_gradient([1.0, -1.0, 0.0], hess, grad) is True
    assert gate._newton_is_minus_hinv_gradient([2.0, -2.0, 0.0], hess, grad) is False


@pytest.mark.parametrize("power", [-600, -300, 0, 300, 600])
def test_a12_the_verdict_is_unchanged_by_a_power_of_two_common_scale(power):
    # Scaling H and the gradient by 2**power scales both quadratic forms by the same factor, so the ratio is unchanged.
    s = 2.0 ** power
    v = 2.0 ** -26
    a, b = (1.0 + v) / 2.0, (1.0 - v) / 2.0
    hess = [[a * s, b * s, 0.0], [b * s, a * s, 0.0], [0.0, 0.0, s]]
    grad = [-v * s, v * s, 0.0]
    assert gate._newton_is_minus_hinv_gradient([1.0, -1.0, 0.0], hess, grad) is True
    assert gate._newton_is_minus_hinv_gradient([2.0, -2.0, 0.0], hess, grad) is False


def test_a12_the_hessian_must_be_exactly_symmetric_not_merely_within_a_tolerance():
    # The float guard of A07 (iv) accepted a relative asymmetry of 2**-52 under its 1e-9 tolerance. A13 removes that tolerance,
    # so the exact Hessian check and the exact Newton residual both refuse the pair.
    hess = [[2.0, 1.0], [1.0 + 2.0 ** -52, 2.0]]
    assert gate._hessian_is_symmetric_positive_definite(hess) is False
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0], hess, [0.0, 0.0]) is False


def test_a12_an_indefinite_or_singular_hessian_is_refused_exactly():
    indefinite = [[1.0, 0.0], [0.0, -1.0]]
    singular = [[1.0, 1.0], [1.0, 1.0]]
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0], indefinite, [0.0, 0.0]) is False
    assert gate._newton_is_minus_hinv_gradient([1.0, -1.0], singular, [0.0, 0.0]) is False


@pytest.mark.parametrize("exponent, expected", [(-30, True), (-29, False)])
def test_a12_the_frozen_bound_is_decided_exactly(exponent, expected):
    # H = I, gradient (1, 0, 0), step (-1 + eps, 0, 0): the exact relative residual is eps. 2**-30 is below 1e-9, 2**-29 above.
    eps = 2.0 ** exponent
    eye = np.eye(3).tolist()
    assert gate._newton_is_minus_hinv_gradient([-1.0 + eps, 0.0, 0.0], eye, [1.0, 0.0, 0.0]) is expected


def test_a12_non_finite_inputs_are_refused_without_a_warning():
    eye = np.eye(2).tolist()
    assert gate._newton_is_minus_hinv_gradient([float("nan"), 0.0], eye, [1.0, 0.0]) is False
    assert gate._newton_is_minus_hinv_gradient([0.0, 0.0], [[float("inf"), 0.0], [0.0, 1.0]], [1.0, 0.0]) is False


def test_a12_vectors_and_matrix_of_different_lengths_are_refused_as_malformed():
    with pytest.raises(ValueError):
        gate._newton_is_minus_hinv_gradient([0.0, 0.0], np.eye(3).tolist(), [0.0, 0.0, 0.0])


# --- A13: exact covariance block and exact Hessian check, replacing the float forms of A07 (iv), A09 and A11 ----------------


def test_a13_is_recorded_before_the_g2c_fit():
    a13 = [a for a in _design()["amendments"] if a["id"] == "A13"]
    assert len(a13) == 1
    assert a13[0]["pre_grid"] is True and a13[0]["before_calibration_fit"] is True
    assert set(a13[0]["amends"]) == {"calibration_targets.G2a", "calibration_targets.G2b", "gates.G2a", "gates.G2b"}


def test_a13_bound_is_the_exact_decimal_and_not_the_binary64_value():
    assert gate.COV_BLOCK_TOLERANCE == Fraction(1, 10**9)
    assert gate.COV_BLOCK_TOLERANCE != Fraction(1e-9)
    assert gate.COV_BLOCK_TOLERANCE ** 2 == gate.NEWTON_RESIDUAL_BOUND_SQUARED


def test_a13_archived_pairs_are_exactly_symmetric_and_pass_the_exact_checks():
    for path, record in ((gate.CALIBRATION_PATH, "G2a"), (gate.CALIBRATION_G2B_PATH, "G2b")):
        fit = gate.load_json_strict(path)["fit"]
        assert gate._exact_symmetric(gate._exact_matrix(fit["cov"])), record
        assert gate._exact_symmetric(gate._exact_matrix(fit["hessian"])), record
        assert gate._cov_is_twice_inverse_hessian_n(fit["cov"], fit["hessian"]) is True, record
        assert gate._hessian_is_symmetric_positive_definite(fit["hessian"]) is True, record


def _k_family_pair(k, eps=1e-9):
    # Board #2067: H = I and Cov = 2 (I + S), with S = eps [[0, 1, q], [1, 0, 0], [q, 0, 0]] and q = 2**-k.
    q = 2.0 ** -k
    s = [[0.0, eps, eps * q], [eps, 0.0, 0.0], [eps * q, 0.0, 0.0]]
    cov = [[2.0 * ((1.0 if i == j else 0.0) + s[i][j]) for j in range(3)] for i in range(3)]
    return cov, np.eye(3).tolist()


@pytest.mark.parametrize("k", [0, 24, 26, 30, 40, 60])
def test_a13_the_k_family_of_board_2067_is_refused_exactly(k):
    # The spectral norm of S is eps sqrt(1 + q^2). The binary64 value of 1e-9 exceeds the decimal bound, so each k lies above it.
    eps, q = Fraction(1e-9), Fraction(2.0 ** -k)
    assert eps * eps * (1 + q * q) > gate.COV_BLOCK_TOLERANCE ** 2
    cov, eye = _k_family_pair(k)
    assert gate._cov_is_twice_inverse_hessian_n(cov, eye) is False


@pytest.mark.parametrize("k, expected", [(25, False), (26, True)])
def test_a13_the_q_term_decides_the_k_family_at_the_decimal_bound(k, expected):
    # One ulp below the binary64 value of 1e-9 lies about 1.4e-16 relative inside the decimal bound, so the residual
    # eps sqrt(1 + q^2) is inside it exactly when q^2 is at most about 2.9e-16, that is k >= 26.
    cov, eye = _k_family_pair(k, eps=float(np.nextafter(1e-9, 0.0)))
    assert gate._cov_is_twice_inverse_hessian_n(cov, eye) is expected


@pytest.mark.parametrize("k, expected", [(31, True), (30, False)])
def test_a13_a_non_identity_hessian_is_decided_at_the_exact_threshold(k, expected):
    # H = [[3, 1], [1, 1]] and Cov = 2 H^-1 + x [[0, 1], [1, 0]] with x = 2**-k. The residual H^(1/2) (x [[0, 1], [1, 0]] / 2) H^(1/2)
    # has spectral norm x (1 + sqrt(3)) / 2, about 1.366 x: at most 1e-9 for x = 2**-31 and above it for x = 2**-30.
    x = 2.0 ** -k
    hess = [[3.0, 1.0], [1.0, 1.0]]
    cov = [[1.0, -1.0 + x], [-1.0 + x, 3.0]]
    assert gate._cov_is_twice_inverse_hessian_n(cov, hess) is expected


def test_a13_the_contact_at_the_decimal_bound_is_decided_exactly():
    below = float(np.nextafter(1e-9, 0.0))
    eye = np.eye(2).tolist()
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 2.0 * below], [2.0 * below, 2.0]], eye) is True
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 2.0 * 1e-9], [2.0 * 1e-9, 2.0]], eye) is False
    above = float(np.nextafter(1e-9, 1.0))
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 2.0 * above], [2.0 * above, 2.0]], eye) is False


@pytest.mark.parametrize("k, expected", [(4, True), (5, False), (6, False)])
def test_a13_the_three_entry_witness_of_boards_2132_and_2134_separates_the_decimal_bound(k, expected):
    # H = I3 and Cov = 2 (I + S), with S12 = S21 = nextafter(binary64 1e-9, 0) and S13 = S31 = k 2**-58. The residual norm is
    # sqrt(a^2 + b^2): inside the decimal bound for k = 4 and above it for k = 5 and 6. The binary64 bound would accept k = 5.
    a = float(np.nextafter(1e-9, 0.0))
    b = k * 2.0 ** -58
    s = [[0.0, a, b], [a, 0.0, 0.0], [b, 0.0, 0.0]]
    cov = [[2.0 * ((1.0 if i == j else 0.0) + s[i][j]) for j in range(3)] for i in range(3)]
    assert gate._cov_is_twice_inverse_hessian_n(cov, np.eye(3).tolist()) is expected


def test_a13_an_asymmetric_hessian_is_refused_at_any_size():
    tiny = 2.0 ** -60
    eye = np.eye(2).tolist()
    assert gate._hessian_is_symmetric_positive_definite([[1.0, tiny], [0.0, 1.0]]) is False
    assert gate._cov_is_twice_inverse_hessian_n(eye, [[1.0, tiny], [0.0, 1.0]]) is False


def test_a13_an_indefinite_or_singular_hessian_is_refused_exactly():
    assert gate._hessian_is_symmetric_positive_definite([[1.0, 0.0], [0.0, -1.0]]) is False
    assert gate._hessian_is_symmetric_positive_definite([[1.0, 1.0], [1.0, 1.0]]) is False
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 0.0], [0.0, -2.0]], [[1.0, 0.0], [0.0, -1.0]]) is False
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 0.0], [0.0, 2.0]], [[1.0, 1.0], [1.0, 1.0]]) is False


A13_POWER_SCALES = [
    ("G2a", (2.0 ** -200, 2.0 ** 200)),
    ("G2a", (2.0 ** -300, 2.0 ** 100)),
    ("G2b", (2.0 ** -200, 1.0, 2.0 ** 200)),
    ("G2b", (2.0 ** -300, 2.0 ** 100, 1.0)),
]


@pytest.mark.parametrize("record, scales", A13_POWER_SCALES)
def test_a13_power_of_two_rescalings_of_the_archived_pairs_are_exact(record, scales):
    cov, hess = _a11_rescaled(*_a11_pair(record), scales)
    assert gate._cov_is_twice_inverse_hessian_n(cov.tolist(), hess.tolist()) is True
    assert gate._hessian_is_symmetric_positive_definite(hess.tolist()) is True


# --- A14: scope of the exact covariance check. G2a keeps the norm of its residual and its 1e-9 relative record guard.
# Exact symmetry of H is required for G2a, G2b and G2c, and exact symmetry of Cov for G2b and G2c only. ---------------------


def test_a14_is_recorded_before_the_g2c_fit():
    amendments = _design()["amendments"]
    a14 = [a for a in amendments if a["id"] == "A14"]
    assert len(a14) == 1
    assert a14[0]["pre_grid"] is True and a14[0]["before_calibration_fit"] is True
    assert set(a14[0]["amends"]) == {"gates.G2a", "gates.G2b"}
    ids = [a["id"] for a in amendments]
    assert ids.index("A15") == ids.index("A14") + 1


@pytest.mark.parametrize("k, expected", [(30, True), (29, False)])
def test_a14_an_asymmetric_cov_is_decided_by_its_norm_alone(k, expected):
    # H = I and Cov = 2 (I + S) with S = a [[0, 1], [-1, 0]] and a = 2**-k, so ||S||_2 = a. The bound holds for k = 30 and
    # fails for k = 29, and Cov is asymmetric in both cases. No symmetric part is taken (board #2256).
    a = 2.0 ** -k
    cov = [[2.0, 2.0 * a], [-2.0 * a, 2.0]]
    assert gate._cov_is_exactly_symmetric(cov) is False
    assert gate._cov_is_twice_inverse_hessian_n(cov, np.eye(2).tolist()) is expected


def test_a14_a_one_sided_tiny_cov_asymmetry_is_inside_the_bound():
    tiny = 2.0 ** -60
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, tiny], [0.0, 2.0]], np.eye(2).tolist()) is True


def test_a14_asymmetry_beyond_the_norm_bound_and_zero_or_indefinite_cov_are_refused():
    # Board #2266: C = [[2, 1e-8, 0], [-1e-8, 2, 0], [0, 0, 2]] has ||S||_2 = 5e-9. A zero or indefinite Cov also fails.
    eye = np.eye(3).tolist()
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 1e-8, 0.0], [-1e-8, 2.0, 0.0], [0.0, 0.0, 2.0]], eye) is False
    assert gate._cov_is_twice_inverse_hessian_n([[0.0] * 3 for _ in range(3)], eye) is False
    assert gate._cov_is_twice_inverse_hessian_n([[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, -2.0]], eye) is False


def test_a14_the_exact_symmetry_of_cov_has_no_tolerance():
    assert gate._cov_is_exactly_symmetric([[2.0, 0.0], [0.0, 2.0]]) is True
    assert gate._cov_is_exactly_symmetric([[2.0, 1e-300], [0.0, 2.0]]) is False
    assert gate._cov_is_exactly_symmetric([[2.0, float("nan")], [float("nan"), 2.0]]) is False


def test_a14_a_one_ulp_asymmetric_g2a_covariance_passes_as_the_frozen_norm_allows():
    # Boards #2201, #2242 and #2250: the frozen G2a producer writes 2 inv(H) without symmetrizing it, so one ulp is legitimate.
    d = _design()
    fit = gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]
    fit["cov"][0][1] = float(np.nextafter(fit["cov"][0][1], np.inf))
    assert fit["cov"][0][1] != fit["cov"][1][0]
    checks = gate.g2a_checks(fit, d)
    assert checks["sigma_and_correlation_match_cov"] is True
    assert checks["cov_is_twice_inverse_hessian"] is True
    assert checks["hessian_exactly_symmetric"] is True
    assert gate.judge_g2a(fit, d) == "PASS"


def test_a14_a_relative_cov_asymmetry_beyond_the_record_guard_still_fails_g2a():
    # The record guard of A12, sigma_and_correlation_match_cov, keeps the 1e-9 relative symmetry of Cov for G2a.
    d = _design()
    fit = gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]
    fit["cov"][0][1] = fit["cov"][0][1] * (1.0 + 1e-8)
    checks = gate.g2a_checks(fit, d)
    assert checks["sigma_and_correlation_match_cov"] is False
    assert gate.judge_g2a(fit, d) == "FAIL"


def test_a14_a_one_ulp_asymmetric_g2a_hessian_is_refused_by_its_own_key():
    d = _design()
    fit = gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]
    fit["hessian"][0][1] = float(np.nextafter(fit["hessian"][0][1], np.inf))
    checks = gate.g2a_checks(fit, d)
    assert checks["hessian_exactly_symmetric"] is False
    assert checks["all"] is False


def test_a14_an_indefinite_g2a_hessian_is_refused_by_its_own_key():
    checks = gate.g2a_checks(_correlated_fit(1.1), _design())
    assert checks["hessian_exactly_symmetric"] is True
    assert checks["hessian_positive_definite"] is False
    assert checks["cov_is_twice_inverse_hessian"] is False


def test_a14_a_one_ulp_asymmetric_g2b_covariance_is_refused_by_its_own_key():
    d = _design()
    fit = gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["fit"]
    fit["cov"][0][1] = float(np.nextafter(fit["cov"][0][1], np.inf))
    checks = gate.g2b_checks(fit, d)
    assert checks["cov_exactly_symmetric"] is False
    assert checks["cov_is_twice_inverse_hessian"] is True
    assert checks["all"] is False
    assert gate.judge_g2b(fit, d) == "FAIL"


def test_a14_the_norm_reads_the_stored_values_and_a_symmetric_midpoint_can_leave_the_bound():
    # Board #2219: H = I3 and C = 2 (I + S), with S12 = a_hi, S21 = a_lo, S13 = b_lo and S31 = b_hi, one ulp apart in pairs.
    # The raw C is inside the bound, and its stored symmetric midpoint is outside it. So the G2c norm is read on the stored,
    # symmetrized values (boards #2209 and #2229), and the verdict never symmetrizes first.
    a_lo = float.fromhex("0x1.84bc6eb0a9603p-31")
    a_hi = float.fromhex("0x1.84bc6eb0a9604p-31")
    b_lo = float.fromhex("0x1.84bc6eb0abd0fp-31")
    b_hi = float.fromhex("0x1.84bc6eb0abd10p-31")
    s = np.array([[0.0, a_hi, b_lo], [a_lo, 0.0, 0.0], [b_hi, 0.0, 0.0]])
    raw = 2.0 * (np.eye(3) + s)
    midpoint = 0.5 * (raw + raw.T)
    eye = np.eye(3).tolist()
    assert gate._cov_is_twice_inverse_hessian_n(raw.tolist(), eye) is True
    assert gate._cov_is_exactly_symmetric(midpoint.tolist()) is True
    assert gate._cov_is_twice_inverse_hessian_n(midpoint.tolist(), eye) is False


@pytest.mark.parametrize("power", [-80, 0, 80])
def test_a14_the_covariance_symmetry_guard_of_g2a_is_two_way_as_in_a11_and_a12(power):
    # Board #2287: this contact pair passes the one-way comparison and fails the reverse one. A11 and A12 applied both,
    # through allclose(C, C.T, rtol=1e-9). Power-of-two scalings are exact and keep the pair at the contact.
    root = 2.0 ** (power // 2)
    scale = root * root
    c_op = -float.fromhex("0x1.7ff2b17445a5ap-9") * scale
    c_po = -float.fromhex("0x1.7ff2b16dd49a5p-9") * scale
    assert gate._close(c_po, c_op, 1e-9) is True
    assert gate._close(c_op, c_po, 1e-9) is False

    def record(lower):
        return {
            "cov": [[scale, c_op], [lower, scale]],
            "sigma_omega_m": root,
            "sigma_p_mpc": root,
            "correlation": c_op / scale,
        }

    assert gate._cov_matches_sigmas(record(c_op)) is True
    assert gate._cov_matches_sigmas(record(c_po)) is False


def test_a14_the_portable_one_ulp_g2a_fixture_of_board_2336_passes_the_covariance_rules_and_is_not_exactly_symmetric():
    # Board #2336 (krypton): the archived G2a Hessian with H[1][1] set from a hex literal, and a Cov pair one ulp apart,
    # stored as hex literals so the replay does not depend on the rounding of a linked LAPACK inverse. A12 and A14 grade it
    # PASS; A13 failed it on cov_is_twice_inverse_hessian alone.
    d = _design()
    fit = copy.deepcopy(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"])
    fit["hessian"][1][1] = float.fromhex("0x1.9470251769901p+4")
    c00 = float.fromhex("0x1.375556d7ad117p-14")
    c01 = float.fromhex("-0x1.7ff2b00fa0e22p-8")
    c10 = float.fromhex("-0x1.7ff2b00fa0e23p-8")
    c11 = float.fromhex("0x1.154294bc464f8p-1")
    fit["cov"] = [[c00, c01], [c10, c11]]
    s_om, s_p = float(np.sqrt(c00)), float(np.sqrt(c11))
    fit["sigma_omega_m"], fit["sigma_p_mpc"] = s_om, s_p
    fit["correlation"] = c01 / (s_om * s_p)
    assert c01 != c10
    assert gate._cov_is_exactly_symmetric(fit["cov"]) is False
    checks = gate.g2a_checks(fit, d)
    assert checks["sigma_and_correlation_match_cov"] is True
    assert checks["cov_is_twice_inverse_hessian"] is True
    assert checks["hessian_exactly_symmetric"] is True
    assert checks["hessian_positive_definite"] is True
    # The fixture's H[1][1] is not the frozen objective's at the MAP, so the replay refuses it (board #3375). The covariance
    # rules of A12 and A14 still pass, and the Hessian replay key is the only failure.
    failing = {name for name, ok in checks.items() if name != "all" and ok is not True}
    assert failing == {"hessian_is_the_objective_hessian_at_map"}, failing
    assert gate.judge_g2a(fit, d) == "FAIL"


# --- A15: exact-decimal G2c record, recorded before any G2c fit. G2a and G2b are unchanged. -----------------------------


def test_a15_is_recorded_before_the_g2c_fit():
    d = _design()
    amendments = d["amendments"]
    a15 = [a for a in amendments if a["id"] == "A15"]
    assert len(a15) == 1
    assert a15[0]["pre_grid"] is True and a15[0]["before_calibration_fit"] is True
    assert set(a15[0]["amends"]) == {"calibration_targets.G2c", "gates.G2c"}
    ids = [a["id"] for a in amendments]
    assert ids.index("A16") == ids.index("A15") + 1
    assert "A15 was made after the G2a and G2b fits" in d["freeze_note"]


def test_a16_is_recorded_before_the_g2c_fit_and_completes_a15():
    d = _design()
    amendments = d["amendments"]
    a16 = [a for a in amendments if a["id"] == "A16"]
    assert len(a16) == 1
    assert a16[0]["pre_grid"] is True and a16[0]["before_calibration_fit"] is True
    assert set(a16[0]["amends"]) == {"calibration_targets.G2c", "gates.G2c"}
    ids = [a["id"] for a in amendments]
    assert ids.index("A17") == ids.index("A16") + 1
    assert "A16 was made after the G2a and G2b fits" in d["freeze_note"]
    rows = [line.split("\t") for line in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()]
    assert all(len(row) == 5 for row in rows)
    assert any(row[0] == "A16" and row[4] == "AMENDMENT" for row in rows)
    assert "A16, correction and completion of the G2c record of A15" in (HERE / "report.md").read_text(encoding="utf-8")


# --- A17: settlement of the G2c contract, recorded before the G2c fit. G2a and G2b are unchanged. -----------------

def test_a17_is_recorded_before_the_g2c_fit_and_settles_the_g2c_contract():
    d = _design()
    amendments = d["amendments"]
    ids = [a["id"] for a in amendments]
    a17 = [a for a in amendments if a["id"] == "A17"]
    assert len(a17) == 1
    assert a17[0]["pre_grid"] is True and a17[0]["before_calibration_fit"] is True
    assert set(a17[0]["amends"]) == {"calibration_targets.G2c", "gates.G2c"}
    assert ids.index("A17") == ids.index("A16") + 1
    assert ids.index("A18") == ids.index("A17") + 1
    assert "A17 was made after the G2a and G2b fits and before any G2c fit" in d["freeze_note"]
    rows = [line.split("\t") for line in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()]
    assert all(len(row) == 5 for row in rows)
    assert any(row[0] == "A17" and row[4] == "AMENDMENT" for row in rows)
    report = (HERE / "report.md").read_text(encoding="utf-8")
    assert "A17, settlement of the G2c contract before the fit" in report


def test_a17_the_window_endpoints_are_the_binary64_values_of_g2c_window():
    lo, hi = gate.g2c_window(_design())
    assert (lo, hi) == (4.6264239967849425, 5.048501630480656)
    assert lo < hi


# --- A18: exact arithmetic of the G2c correlation and its guards, recorded before the G2c fit. -----------------------

def test_a18_is_recorded_before_the_g2c_fit_and_pins_the_exact_correlation_arithmetic():
    d = _design()
    amendments = d["amendments"]
    ids = [a["id"] for a in amendments]
    a18 = [a for a in amendments if a["id"] == "A18"]
    assert len(a18) == 1
    assert a18[0]["pre_grid"] is True and a18[0]["before_calibration_fit"] is True
    assert set(a18[0]["amends"]) == {"calibration_targets.G2c", "gates.G2c"}
    assert ids.index("A18") == ids.index("A17") + 1
    assert ids.index("A19") == ids.index("A18") + 1
    assert "A18 was made after the G2a and G2b fits and before any G2c fit" in d["freeze_note"]
    rows = [line.split("\t") for line in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()]
    assert all(len(row) == 5 for row in rows)
    assert any(row[0] == "A18" and row[4] == "AMENDMENT" for row in rows)
    report = (HERE / "report.md").read_text(encoding="utf-8")
    assert "A18, exact arithmetic of the G2c correlation" in report


def _exact_two_way_guard(c12, s1, s2, rho):
    """A18 (c): the two-way test of A16 (c)(ii) and |rho| < 1, decided in Fraction on the stored decimal values."""
    from decimal import Decimal

    r = Fraction(Decimal(c12)) / (Fraction(Decimal(s1)) * Fraction(Decimal(s2)))
    x = Fraction(Decimal(rho))
    tol = Fraction(1, 10**9)
    return abs(x - r) <= tol * abs(r) and abs(r - x) <= tol * abs(x) and abs(x) < 1


def test_a18_the_grading_fixture_of_krypton_is_refused_exactly_and_the_next_decimal_passes():
    boundary = "0.003333333330000000003333333330000000003333"
    next_decimal = "0.003333333330000000003333333330000000003334"
    assert _exact_two_way_guard("0.001", "0.3", "1", boundary) is False
    assert _exact_two_way_guard("0.001", "0.3", "1", next_decimal) is True


def test_a18_the_natural_form_differs_from_the_producer_route_on_some_control_and_the_grade_is_unchanged():
    import random
    from decimal import Decimal, ROUND_HALF_EVEN, localcontext

    rng = random.Random(20261204)
    p = 40
    differs = 0
    for _ in range(400):
        a = Decimal(rng.randrange(10**39, 10**40))
        b = Decimal(rng.randrange(10**39, 10**40))
        with localcontext() as ctx:
            ctx.prec = p
            ctx.rounding = ROUND_HALF_EVEN
            s1 = a.sqrt()
            s2 = b.sqrt()
            rho_target = Decimal(rng.randrange(-9 * 10**39, 9 * 10**39)) / Decimal(10**40)
            c12 = rho_target * s1 * s2
            r = Fraction(c12) / (Fraction(s1) * Fraction(s2))
            exact = Decimal(r.numerator) / Decimal(r.denominator)
            natural = c12 / (s1 * s2)
        assert _exact_two_way_guard(c12, s1, s2, exact) is True
        assert _exact_two_way_guard(c12, s1, s2, natural) is True
        if exact != natural:
            differs += 1
    assert differs >= 1


# --- A19: digit count and fixtures of the G2c record, recorded before the G2c fit. ------------------------------------

def test_a19_is_recorded_before_the_g2c_fit_and_fixes_the_digit_count_and_the_witnesses():
    d = _design()
    amendments = d["amendments"]
    ids = [a["id"] for a in amendments]
    a19 = [a for a in amendments if a["id"] == "A19"]
    assert len(a19) == 1
    assert a19[0]["pre_grid"] is True and a19[0]["before_calibration_fit"] is True
    assert set(a19[0]["amends"]) == {"calibration_targets.G2c", "gates.G2c"}
    assert ids.index("A19") == ids.index("A18") + 1
    assert amendments[-1]["id"] == "A19"
    assert "A19 was made after the G2a and G2b fits and before any G2c fit" in d["freeze_note"]
    rows = [line.split("\t") for line in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()]
    assert all(len(row) == 5 for row in rows)
    assert rows[-1][0] == "A19" and rows[-1][4] == "AMENDMENT"
    report = (HERE / "report.md").read_text(encoding="utf-8")
    assert "with nineteen pre-grid amendments" in report
    assert "A08 to A19" in report
    assert "A19, digit count and fixtures of the G2c record" in report


def _exact_variance_guard(cov_ii, sigma):
    """A19 (b): |Cov_ii - sigma^2| <= 1e-9 sigma^2, decided in Fraction on the stored decimal strings."""
    from decimal import Decimal

    c = Fraction(Decimal(cov_ii))
    s = Fraction(Decimal(sigma))
    return abs(c - s * s) <= Fraction(1, 10**9) * s * s


def test_a19_the_variance_witness_is_refused_by_the_exact_guard():
    assert _exact_variance_guard(
        "1.002248176735429645021178491388264611826",
        "1.001123456789012345678901234567890123456",
    ) is False


def test_a19_the_producer_witness_is_the_exact_quotient_and_the_natural_form_differs():
    from decimal import Decimal, ROUND_HALF_EVEN, localcontext

    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_HALF_EVEN
        s1 = Decimal(2).sqrt()
        s2 = Decimal(3).sqrt()
        r = Fraction(Decimal("1")) / (Fraction(s1) * Fraction(s2))
        exact = Decimal(r.numerator) / Decimal(r.denominator)
        natural = Decimal("1") / (s1 * s2)
    assert str(exact) == "0.4082482904638630163662140124509818986609"
    assert str(natural) == "0.4082482904638630163662140124509818986608"
    assert exact != natural


def test_a19_the_digit_count_is_the_coefficient_length_with_trailing_zeros_included():
    from decimal import Decimal, ROUND_HALF_EVEN, localcontext

    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_HALF_EVEN
        root = Decimal(2).sqrt()
    assert len(root.as_tuple().digits) == 40
    assert str(root).endswith("0")
    assert len(Decimal("0.4082482904638630163662140124509818986609").as_tuple().digits) == 40
    assert len(Decimal(2).as_tuple().digits) == 1


def test_a19_the_window_is_the_one_minus_erf_form_and_not_the_erfc_form():
    import math

    lo, hi = gate.g2c_window(_design())
    assert hi == 5.048501630480656
    assert -2.0 * math.log(math.erfc(1.75 / math.sqrt(2.0))) == 5.048501630480658


# --- G2c: the exact judge on the stored decimals, the producer, the record and the rule-8 fixtures (A15 to A19). ----------


def _g2c_record():
    return gate.load_json_strict(gate.CALIBRATION_G2C_PATH)


def _g2c_fit():
    return copy.deepcopy(_g2c_record()["fit"])


def _g2a_chi2():
    return gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]["chi2_min"]


def _exact_matrix_from_text(rows):
    from decimal import Decimal

    return [[Fraction(Decimal(text)) for text in row] for row in rows]


def _diagonal(values):
    n = len(values)
    return [[values[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]


OBJECTIVE_REPLAY_KEYS = (
    "chi2_min_is_the_objective_at_map",
    "gradient_is_the_objective_gradient_at_map",
    "hessian_is_the_objective_hessian_at_map",
    "sigma_at_double_step_is_the_objective_double_step_sigma",
    "starts_chi2_are_the_objective_at_their_endpoints",
)


def test_g2c_keys_are_the_a17_set_and_the_five_objective_replay_keys():
    g2b = set(gate.load_json_strict(gate.CALIBRATION_G2B_PATH)["checks"])
    expected = (g2b - {"map_omega_m_within_tolerance", "map_h0_within_tolerance", "map_inside_nuisance_box"}) | {
        "map_inside_prior_box",
        "sigma_and_correlation_match_cov",
        "delta_chi2_inside_sigma_window",
        "map_is_the_least_scoring_endpoint",
        *OBJECTIVE_REPLAY_KEYS,
    }
    assert set(gate.G2C_KEYS) | {"all"} == expected
    assert len(gate.G2C_KEYS) == 23
    assert gate.G2C_REPLAY_KEYS == OBJECTIVE_REPLAY_KEYS
    assert set(_g2c_record()["checks"]) == expected


def test_g2c_stored_record_is_the_judge_output_and_the_grade_map_wires_it_in():
    d = _design()
    record = _g2c_record()
    assert record["schema"] == gate.CALIBRATION_G2C_SCHEMA and record["stage"] == "G2c"
    assert record["checks"] == gate.g2c_checks(record["fit"], d, _g2a_chi2())
    assert record["grade"] == gate.judge_g2c(record["fit"], d, _g2a_chi2()) == "PASS"
    grades, evidence = gate.compute_grades(d)
    assert grades["G2c"] == gate.grade_g2c(d)[0] == "PASS"
    assert evidence["G2c"]["checks"] == record["checks"]


def test_g2c_fit_reproduces_the_stored_record():
    import calibrate_g2c

    d = _design()
    stored = _g2c_record()
    fresh = calibrate_g2c.build_record(d)
    for key in ("omega_m_map", "p_map_mpc", "w0_map", "wa_map", "chi2_min"):
        assert abs(fresh["fit"][key] - stored["fit"][key]) < 1e-6 * max(1.0, abs(stored["fit"][key])), key
    for fresh_text, stored_text in zip(fresh["fit"]["sigma"], stored["fit"]["sigma"]):
        assert abs(Fraction(fresh_text) - Fraction(stored_text)) <= Fraction(1, 10**6) * Fraction(stored_text)
    assert fresh["grade"] == stored["grade"] == "PASS"
    assert fresh["checks"] == stored["checks"]
    assert fresh["inputs"] == stored["inputs"]


def test_p_is_the_least_integer_at_least_40_for_which_the_a15_bound_holds():
    fit = _g2c_record()["fit"]
    h = _exact_matrix_from_text(fit["hessian"])
    p, k, _ = gate.g2c_precision(h, gate._exact_ldl(h))
    assert p == fit["p_digits"] == 40
    assert Fraction(1, 10 ** (p - 1)) * k <= Fraction(1, 10**9)


def test_stored_cov_is_the_once_rounded_two_inverse_of_the_stored_hessian():
    fit = _g2c_record()["fit"]
    h = _exact_matrix_from_text(fit["hessian"])
    p, _, inverse = gate.g2c_precision(h, gate._exact_ldl(h))
    for i in range(4):
        for j in range(4):
            assert fit["cov"][i][j] == str(gate.round_fraction(2 * inverse[i][j], p))


@pytest.mark.parametrize(
    "bad", ["NaN", "Infinity", "-Infinity", "1_000", " 0.5", "0.5x", "", "1e5000", "1e-5000", "1,5"]
)
def test_g2c_decimal_fields_refuse_anything_but_a_finite_decimal_numeral(bad):
    fit = _g2c_fit()
    fit["sigma"][0] = bad
    with pytest.raises(ValueError):
        gate.g2c_checks(fit, _design(), _g2a_chi2())


def test_g2c_decimal_fields_refuse_json_numbers():
    mutations = (
        lambda fit: fit["cov"][0].__setitem__(0, 2.0),
        lambda fit: fit["hessian"][1].__setitem__(1, 1.0),
        lambda fit: fit["sigma"].__setitem__(2, 0.4),
        lambda fit: fit.__setitem__("correlation_omega_m_p", -0.9),
    )
    for mutate in mutations:
        fit = _g2c_fit()
        mutate(fit)
        with pytest.raises(ValueError):
            gate.g2c_checks(fit, _design(), _g2a_chi2())


def test_g2c_singular_indefinite_or_asymmetric_hessian_is_judged_false_and_never_raises():
    hessians = (
        [["1", "0", "0", "0"], ["0", "2", "0", "0"], ["0", "0", "4", "0"], ["0", "0", "0", "0"]],
        [["1", "0", "0", "0"], ["0", "-2", "0", "0"], ["0", "0", "4", "0"], ["0", "0", "0", "8"]],
        [["1", "0.5", "0", "0"], ["0", "2", "0", "0"], ["0", "0", "4", "0"], ["0", "0", "0", "8"]],
    )
    for hess in hessians:
        fit = _g2c_fit()
        fit["hessian"] = [list(row) for row in hess]
        checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
        assert checks["all"] is False
        assert checks["cov_is_twice_inverse_hessian"] is False
        assert checks["sigma_and_correlation_match_cov"] is False
        assert checks["hessian_exactly_symmetric"] is False or checks["hessian_positive_definite"] is False


def test_g2c_variance_witness_of_a19_is_refused_by_the_exact_guard():
    from decimal import Decimal

    sigma = Fraction(Decimal("1.001123456789012345678901234567890123456"))
    cov_ii = Fraction(Decimal("1.002248176735429645021178491388264611826"))
    assert gate._variance_guard_exact(cov_ii, sigma) is False


def test_g2c_producer_witness_of_a19_rounds_once_and_the_natural_form_differs():
    from decimal import Decimal, ROUND_HALF_EVEN, localcontext

    s1 = gate.decimal_sqrt("2", 40)
    s2 = gate.decimal_sqrt("3", 40)
    rho = gate.round_fraction(Fraction(1) / (Fraction(s1) * Fraction(s2)), 40)
    assert str(rho) == "0.4082482904638630163662140124509818986609"
    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_HALF_EVEN
        natural = Decimal(1) / (s1 * s2)
    assert str(natural) == "0.4082482904638630163662140124509818986608"
    assert str(rho) != str(natural)


def test_g2c_grading_boundary_of_a18_is_refused_exactly_and_the_next_decimal_passes():
    from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR

    c12, s1, s2 = Fraction(Decimal("0.001")), Fraction(Decimal("0.3")), Fraction(1)
    r = c12 / (s1 * s2)
    lower = r / (1 + gate.COVARIANCE_GUARD)  # the least rho with |r - rho| <= 1e-9 |rho|
    below = Fraction(gate.round_fraction(lower, 40, ROUND_FLOOR))
    above = Fraction(gate.round_fraction(lower, 40, ROUND_CEILING))
    assert below < lower <= above
    assert gate._correlation_guard_exact(c12, s1, s2, below) is False
    assert gate._correlation_guard_exact(c12, s1, s2, above) is True
    assert gate._correlation_guard_exact(c12, s1, s2, Fraction(Decimal("0.00333333333"))) is False
    assert str(gate.round_fraction(r, 40)) == "0.00" + "3" * 40


def test_g2c_digit_count_counts_the_coefficient_with_trailing_zeros():
    from decimal import Decimal

    root = gate.decimal_sqrt("2", 40)
    assert len(root.as_tuple().digits) == 40
    assert str(root).endswith("0")
    assert len(Decimal("0.4082482904638630163662140124509818986609").as_tuple().digits) == 40
    assert len(Decimal(2).as_tuple().digits) == 1


def test_g2c_sigma_with_one_extra_trailing_zero_is_refused_by_the_digit_count():
    fit = _g2c_fit()
    fit["sigma"][0] = fit["sigma"][0] + "0"
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["sigmas_match_cov_diagonal"] is True
    assert checks["sigma_and_correlation_match_cov"] is False


def test_g2c_p_must_be_the_rule_value_and_a_moved_correlation_is_refused():
    from decimal import Decimal

    fit = _g2c_fit()
    fit["p_digits"] = 41
    assert gate.g2c_checks(fit, _design(), _g2a_chi2())["sigma_and_correlation_match_cov"] is False
    fit = _g2c_fit()
    fit["correlation_omega_m_p"] = str(Decimal(fit["correlation_omega_m_p"]) * Decimal("1.000001"))
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["sigma_and_correlation_match_cov"] is False
    assert checks["sigmas_match_cov_diagonal"] is True


def test_g2c_rule_8_fixture_of_board_2479_needs_p_52_and_the_rule_selects_it():
    from decimal import Decimal

    a = Fraction(Decimal("0." + "9" * 41))  # 1 - u with u = 1e-41, exact
    zero, one = Fraction(0), Fraction(1)
    h = [[one, a, zero, zero], [a, one, zero, zero], [zero, zero, one, zero], [zero, zero, zero, one]]
    p, k, inverse = gate.g2c_precision(h, gate._exact_ldl(h))
    assert p == 52
    assert Fraction(1, 10**50) * k > gate.COVARIANCE_GUARD  # p = 51 fails the A15 bound
    cov_40 = [[Fraction(gate.round_fraction(2 * inverse[i][j], 40)) for j in range(4)] for i in range(4)]
    cov_52 = [[Fraction(gate.round_fraction(2 * inverse[i][j], 52)) for j in range(4)] for i in range(4)]
    assert gate._cov_is_twice_inverse_hessian_exact(cov_40, h) is False
    assert gate._cov_is_twice_inverse_hessian_exact(cov_52, h) is True


def test_g2c_rule_8_variance_changes_at_cond_1e9_fail_at_1e8_and_factor_two_and_pass_at_1e10():
    h = _diagonal([Fraction(1), Fraction(1), Fraction(1), Fraction(9, 10**10)])
    base_44 = Fraction(gate.round_fraction(Fraction(2) / Fraction(9, 10**10), 40))
    base = _diagonal([Fraction(2), Fraction(2), Fraction(2), base_44])
    assert gate._cov_is_twice_inverse_hessian_exact(base, h) is True

    def with_variance(scale):
        cov = [row[:] for row in base]
        cov[3][3] = Fraction(gate.round_fraction(base_44 * scale, 40))
        return cov

    assert gate._cov_is_twice_inverse_hessian_exact(with_variance(Fraction(2)), h) is False
    assert gate._cov_is_twice_inverse_hessian_exact(with_variance(1 + Fraction(1, 10**8)), h) is False
    assert gate._cov_is_twice_inverse_hessian_exact(with_variance(1 + Fraction(1, 10**10)), h) is True


def test_g2c_window_judges_delta_chi2_inside_and_outside_the_frozen_band():
    d = _design()
    fit = _g2c_fit()
    base = fit["chi2_min"]
    assert gate.g2c_checks(fit, d, base + 4.8)["delta_chi2_inside_sigma_window"] is True
    assert gate.g2c_checks(fit, d, base + 4.5)["delta_chi2_inside_sigma_window"] is False
    assert gate.g2c_checks(fit, d, base + 5.2)["delta_chi2_inside_sigma_window"] is False


def test_g2c_moved_start_step_or_simplex_is_refused_by_its_key():
    d = _design()
    moved = _g2c_fit()
    moved["starts"][0]["start"][0] = 0.31
    assert gate.g2c_checks(moved, d, _g2a_chi2())["starts_are_the_frozen_starts"] is False
    stepped = _g2c_fit()
    stepped["steps"][1] = 2.0e-4
    assert gate.g2c_checks(stepped, d, _g2a_chi2())["hessian_steps_are_the_frozen_steps"] is False
    simplex = _g2c_fit()
    simplex["simplex_steps"][2] = 0.2
    assert gate.g2c_checks(simplex, d, _g2a_chi2())["simplex_steps_are_the_frozen_steps"] is False


def test_g2c_map_outside_the_prior_box_or_with_w0_plus_wa_nonnegative_is_refused():
    d = _design()
    fit = _g2c_fit()
    fit["wa_map"] = -3.5
    assert gate.g2c_checks(fit, d, _g2a_chi2())["map_inside_prior_box"] is False
    fit = _g2c_fit()
    fit["w0_map"], fit["wa_map"] = 0.5, -0.2
    assert gate.g2c_checks(fit, d, _g2a_chi2())["map_inside_prior_box"] is False


def test_stale_g2c_record_is_pending_not_graded(tmp_path, monkeypatch):
    d = _design()
    record = _g2c_record()
    record["inputs"]["bao_model.py"] = "0" * 64
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    grade, evidence = gate.grade_g2c(d)
    assert grade == "PENDING" and "bao_model.py" in evidence["reason"]
    assert gate.compute_grades(d)[0]["G2c"] == "PENDING"


def test_missing_g2c_record_is_pending(tmp_path, monkeypatch):
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", tmp_path / "absent.json")
    assert gate.grade_g2c(_design())[0] == "PENDING"


def test_g2c_record_that_disagrees_with_its_numbers_is_refused(tmp_path, monkeypatch):
    record = _g2c_record()
    record["grade"] = "FAIL" if record["grade"] == "PASS" else "PASS"
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2c(_design())


def test_a_tampered_g2c_fit_cannot_grade_pass_even_with_matching_stored_checks(tmp_path, monkeypatch):
    d = _design()
    record = _g2c_record()
    record["fit"]["starts"] = record["fit"]["starts"][:1]
    record["checks"] = gate.g2c_checks(record["fit"], d, _g2a_chi2())
    record["grade"] = gate.judge_g2c(record["fit"], d, _g2a_chi2())
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    grade, evidence = gate.grade_g2c(d)
    assert grade == "FAIL"
    assert evidence["checks"]["starts_are_the_frozen_starts"] is False


def test_the_g2c_diagnostics_are_derived_from_the_stored_hessian_and_reproduce_the_block():
    """Boards #3646 item 3 and #4148: the four exact fields regenerate from the stored Hessian, the eigenvalues agree, and the
    evidence carries the derived block."""
    d = _design()
    record = _g2c_record()
    derived = gate.g2c_derived_diagnostics(record["fit"])
    assert gate._g2c_diagnostics_agree(record["diagnostics"], derived) is True
    for name in ("K", "bound_10_pow_1_minus_p_times_K", "kappa_inf", "cond_H_enclosure"):
        assert derived[name] == record["diagnostics"][name]
    grade, evidence = gate.grade_g2c(d)
    assert grade == "PASS"
    assert evidence["diagnostics"] == derived


def _k_changed(diag):
    diag["K"] = "5767.03"


def _bound_changed(diag):
    diag["bound_10_pow_1_minus_p_times_K"] = "5.76703E-36"


def _kappa_changed(diag):
    diag["kappa_inf"] = "1.87833E+6"


def _enclosure_lower_changed(diag):
    diag["cond_H_enclosure"] = ["3333.22", diag["cond_H_enclosure"][1]]


def _enclosure_upper_changed(diag):
    diag["cond_H_enclosure"] = [diag["cond_H_enclosure"][0], "1.26381E+6"]


def _eigenvalue_forged(diag):
    diag["eigenvalues_H_approximate"][0] *= 1.0 + 1.0e-6


def _eigenvalue_dropped(diag):
    diag["eigenvalues_H_approximate"] = diag["eigenvalues_H_approximate"][:3]


def _block_emptied(diag):
    diag.clear()


def _block_with_an_extra_key(diag):
    diag["note"] = "not a field"


G2C_DIAGNOSTIC_TAMPERS = [
    ("K", _k_changed),
    ("bound", _bound_changed),
    ("kappa_inf", _kappa_changed),
    ("enclosure lower", _enclosure_lower_changed),
    ("enclosure upper", _enclosure_upper_changed),
    ("eigenvalue forged by 1e-6 relative", _eigenvalue_forged),
    ("eigenvalue dropped", _eigenvalue_dropped),
    ("empty block", _block_emptied),
    ("extra key", _block_with_an_extra_key),
]


@pytest.mark.parametrize("label, mutate", G2C_DIAGNOSTIC_TAMPERS, ids=[t[0] for t in G2C_DIAGNOSTIC_TAMPERS])
def test_a_g2c_stored_diagnostic_that_disagrees_with_the_hessian_is_refused(label, mutate, tmp_path, monkeypatch):
    record = _g2c_record()
    mutate(record["diagnostics"])
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    with pytest.raises(ValueError):
        gate.grade_g2c(_design())


def test_an_eigenvalue_within_the_tolerance_is_accepted_and_the_evidence_reports_the_derived_value(tmp_path, monkeypatch):
    d = _design()
    record = _g2c_record()
    record["diagnostics"]["eigenvalues_H_approximate"][0] *= 1.0 + 1.0e-13
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    grade, evidence = gate.grade_g2c(d)
    assert grade == "PASS"
    assert evidence["diagnostics"] == gate.g2c_derived_diagnostics(record["fit"])
    assert evidence["diagnostics"]["eigenvalues_H_approximate"][0] != record["diagnostics"]["eigenvalues_H_approximate"][0]


def test_a_g2c_hessian_without_an_exact_ldl_factor_has_no_diagnostics():
    fit = _g2c_record()["fit"]
    fit["hessian"][0][0] = "-1.0"
    with pytest.raises(ValueError):
        gate.g2c_derived_diagnostics(fit)


@pytest.mark.parametrize(
    "change",
    [
        lambda fit: fit.__setitem__("h_fid", 99.0),
        lambda fit: fit.__setitem__("omega_r", 0.5),
        lambda fit: (fit.pop("h_fid"), fit.pop("omega_r")),
    ],
    ids=["h_fid changed", "omega_r changed", "both deleted"],
)
def test_a_tampered_g2c_fiducial_or_omega_r_cannot_grade_pass(change, tmp_path, monkeypatch):
    """Board #3646 item 1: the G2c chi2 replay requires omega_r_is_frozen, so a changed or deleted h_fid or omega_r is refused."""
    record = _g2c_record()
    change(record["fit"])
    target = tmp_path / "calibration_g2c_status.json"
    gate.dump_json_strict(record, target)
    monkeypatch.setattr(gate, "CALIBRATION_G2C_PATH", target)
    with pytest.raises((KeyError, ValueError)):
        gate.grade_g2c(_design())


def test_a_g2c_double_step_sigma_equal_to_the_base_sigma_is_refused_by_its_replay_key():
    """Board #3646 item 2: the double-step sigma is replayed, so a copy of the base sigma is refused."""
    fit = _g2c_record()["fit"]
    fit["sigma_at_double_step"] = [float(text) for text in fit["sigma"]]
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["sigma_at_double_step_is_the_objective_double_step_sigma"] is False
    assert checks["all"] is False


def _g2c_fit_with(**changes):
    fit = _g2c_fit()
    fit.update(changes)
    return fit


def test_g2c_moved_w0_and_wa_with_the_stored_chi2_min_is_refused_by_the_objective_at_map():
    d = _design()
    for w0, wa in ((-2.0, 0.0), (-2.5, 1.0)):
        checks = gate.g2c_checks(_g2c_fit_with(w0_map=w0, wa_map=wa), d, _g2a_chi2())
        assert checks["map_inside_prior_box"] is True, (w0, wa)
        assert checks["chi2_min_is_the_objective_at_map"] is False, (w0, wa)
        assert checks["all"] is False, (w0, wa)


def test_the_stored_g2c_record_passes_the_five_objective_replay_keys():
    checks = gate.g2c_checks(_g2c_fit(), _design(), _g2a_chi2())
    for name in OBJECTIVE_REPLAY_KEYS:
        assert checks[name] is True, name


def test_a_tampered_chi2_min_is_refused_by_the_objective_at_map():
    checks = gate.g2c_checks(_g2c_fit_with(chi2_min=_g2c_fit()["chi2_min"] + 1e-6), _design(), _g2a_chi2())
    assert checks["chi2_min_is_the_objective_at_map"] is False
    assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is True


def test_a_tampered_start_chi2_is_refused_by_the_endpoint_replay():
    fit = _g2c_fit()
    fit["starts"][1]["chi2"] = fit["starts"][1]["chi2"] + 1e-7
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is False
    assert checks["chi2_min_is_the_objective_at_map"] is True


def test_an_endpoint_outside_the_region_cannot_pass_by_storing_the_outside_value():
    fit = _g2c_fit()
    fit["starts"][0]["x"][3] = 0.5  # w0 + wa > 0, so this endpoint lies outside the region
    fit["starts"][0]["chi2"] = gate.G2C_OUTSIDE
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is False
    assert checks["all"] is False


def test_a_tampered_gradient_component_is_refused_by_the_gradient_replay():
    fit = _g2c_fit()
    fit["gradient"][2] = fit["gradient"][2] + 1e-7
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["gradient_is_the_objective_gradient_at_map"] is False
    assert checks["chi2_min_is_the_objective_at_map"] is True


def test_a_tampered_hessian_entry_is_refused_by_the_hessian_replay():
    fit = _g2c_fit()
    fit["hessian"][1][1] = repr(float(fit["hessian"][1][1]) * (1.0 + 1e-4))
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["hessian_is_the_objective_hessian_at_map"] is False
    assert checks["gradient_is_the_objective_gradient_at_map"] is True


def test_a_map_outside_the_region_gives_false_for_the_replay_keys_without_a_raise():
    checks = gate.g2c_checks(_g2c_fit_with(wa_map=-3.5), _design(), _g2a_chi2())
    assert checks["map_inside_prior_box"] is False
    for name in OBJECTIVE_REPLAY_KEYS:
        assert checks[name] is False, name


def test_a_chi2_moved_by_less_than_the_old_tolerance_is_refused_exactly():
    base = _g2c_fit()["chi2_min"]
    for moved in (math.nextafter(base, math.inf), base + 2e-9, base * (1.0 + 5e-10)):
        checks = gate.g2c_checks(_g2c_fit_with(chi2_min=moved), _design(), _g2a_chi2())
        assert checks["chi2_min_is_the_objective_at_map"] is False, moved
        assert checks["all"] is False, moved


def test_a_one_ulp_change_to_a_gradient_component_or_a_start_chi2_is_refused_exactly():
    fit = _g2c_fit()
    fit["gradient"][1] = math.nextafter(fit["gradient"][1], math.inf)
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["gradient_is_the_objective_gradient_at_map"] is False
    assert checks["all"] is False
    fit = _g2c_fit()
    fit["starts"][2]["chi2"] = math.nextafter(fit["starts"][2]["chi2"], math.inf)
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is False
    assert checks["all"] is False


def test_a_hessian_entry_moved_by_1e_minus_30_in_both_copies_is_refused_exactly():
    from decimal import Decimal, localcontext

    fit = _g2c_fit()
    with localcontext() as context:
        context.prec = 200
        bumped = str(Decimal(fit["hessian"][0][1]) + Decimal("1e-30"))
    fit["hessian"][0][1] = bumped
    fit["hessian"][1][0] = bumped
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["hessian_exactly_symmetric"] is True
    assert checks["hessian_is_the_objective_hessian_at_map"] is False
    assert checks["all"] is False


def test_a_one_ulp_change_to_the_stored_double_step_sigma_is_refused_by_its_replay():
    fit = _g2c_fit()
    fit["sigma_at_double_step"][0] = math.nextafter(fit["sigma_at_double_step"][0], math.inf)
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["sigma_at_double_step_is_the_objective_double_step_sigma"] is False
    assert checks["all"] is False


def test_a_zero_drift_double_step_sigma_passes_the_drift_rule_but_not_its_replay():
    fit = _g2c_fit()
    fit["sigma_at_double_step"] = [float(text) for text in fit["sigma"]]
    checks = gate.g2c_checks(fit, _design(), _g2a_chi2())
    assert checks["sigma_stable_at_double_step"] is True
    assert checks["sigma_at_double_step_is_the_objective_double_step_sigma"] is False
    assert checks["all"] is False


def test_the_window_edges_are_decided_on_the_replayed_chi2_so_a_stored_shift_cannot_move_them():
    d = _design()
    replayed = _g2c_fit()["chi2_min"]
    lo, hi = gate.g2c_window(d)
    cases = (
        (replayed + lo - 1e-9, -2e-9, False),  # replayed delta 1e-9 below the lower edge; the stored chi2 is moved to read inside
        (replayed + hi + 1e-9, 2e-9, False),  # replayed delta 1e-9 above the upper edge; the stored chi2 is moved to read inside
        (replayed + lo + 1e-9, 2e-9, True),  # replayed delta 1e-9 inside the lower edge; the stored chi2 is moved to read outside
        (replayed + hi - 1e-9, -2e-9, True),  # replayed delta 1e-9 inside the upper edge; the stored chi2 is moved to read outside
    )
    for ref, shift, inside in cases:
        checks = gate.g2c_checks(_g2c_fit_with(chi2_min=replayed + shift), d, ref)
        assert checks["delta_chi2_inside_sigma_window"] is inside, (ref, shift)
        assert checks["chi2_min_is_the_objective_at_map"] is False, (ref, shift)
        assert checks["all"] is False, (ref, shift)


def test_a_record_without_omega_r_is_malformed_even_when_the_map_is_outside_the_box():
    fit = _g2c_fit_with(wa_map=-3.5)
    del fit["omega_r"]
    with pytest.raises(KeyError):
        gate.g2c_checks(fit, _design(), _g2a_chi2())


def _g2a_fit():
    return copy.deepcopy(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"])


def _non_minimum_starts(runs):
    """Indices of the starts whose stored chi2 lies strictly above the least one: genuine non-minimum endpoints."""
    least = min(run["chi2"] for run in runs)
    return [k for k, run in enumerate(runs) if run["chi2"] > least]


def test_the_least_scoring_rule_on_its_edges():
    rule = gate._map_is_the_least_scoring_endpoint
    pts = [(0.1, 2.0), (0.3, 4.0)]
    assert rule((0.1, 2.0), pts, [1.0, 2.0]) is True
    assert rule((0.3, 4.0), pts, [1.0, 2.0]) is False  # a recorded endpoint, but not the least score
    assert rule((0.3, 4.0), pts, [1.0, 1.0]) is True  # a tie: either tied endpoint attains the least score
    assert rule((0.2, 3.0), pts, [1.0, 2.0]) is False  # not a recorded endpoint
    assert rule((0.1, 2.0), pts, None) is False  # no replay
    assert rule((0.1, 2.0), [], []) is False  # no endpoints
    assert rule((0.1, 2.0), pts, [1.0]) is False  # the lengths differ
    assert rule((0.1, 2.0), pts, [1.0, float("nan")]) is False
    assert rule((0.1, 2.0), pts, [1.0, float("inf")]) is False


def test_the_stored_g2a_and_g2c_maps_are_the_least_scoring_endpoints():
    d = _design()
    assert gate.g2a_checks(_g2a_fit(), d)["map_is_the_least_scoring_endpoint"] is True
    assert gate.g2c_checks(_g2c_fit(), d, _g2a_chi2())["map_is_the_least_scoring_endpoint"] is True


def test_a_genuine_non_minimum_endpoint_moved_onto_the_map_is_refused_by_the_least_scoring_rule_in_g2a():
    """Board #4021: the MAP is set to a genuine non-minimum endpoint, with that endpoint's objective replayed. The recorded
    endpoints still contain the MAP vector, so membership alone would pass. Only the score comparison refuses it."""
    d = _design()
    fit = _g2a_fit()
    alternatives = _non_minimum_starts(fit["starts"])
    assert alternatives, "the archived starts must include a genuine non-minimum endpoint"
    for k in alternatives:
        moved = copy.deepcopy(fit)
        moved["omega_m_map"], moved["p_map_mpc"] = moved["starts"][k]["x"]
        moved["chi2_min"] = moved["starts"][k]["chi2"]
        checks = gate.g2a_checks(moved, d)
        assert checks["chi2_min_is_the_objective_at_map"] is True, k
        assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is True, k
        assert checks["map_is_the_least_scoring_endpoint"] is False, k
        assert checks["all"] is False, k


def test_a_genuine_non_minimum_endpoint_moved_onto_the_map_is_refused_by_the_least_scoring_rule_in_g2c():
    d = _design()
    fit = _g2c_fit()
    alternatives = _non_minimum_starts(fit["starts"])
    assert alternatives, "the archived starts must include a genuine non-minimum endpoint"
    for k in alternatives:
        moved = copy.deepcopy(fit)
        moved["omega_m_map"], moved["p_map_mpc"], moved["w0_map"], moved["wa_map"] = moved["starts"][k]["x"]
        moved["chi2_min"] = moved["starts"][k]["chi2"]
        checks = gate.g2c_checks(moved, d, _g2a_chi2())
        assert checks["chi2_min_is_the_objective_at_map"] is True, k
        assert checks["starts_chi2_are_the_objective_at_their_endpoints"] is True, k
        assert checks["map_is_the_least_scoring_endpoint"] is False, k
        assert checks["all"] is False, k


def test_a_map_off_every_recorded_endpoint_is_refused_by_the_least_scoring_rule():
    d = _design()
    fit = _g2a_fit()
    fit["omega_m_map"] = fit["omega_m_map"] + 1e-9
    assert gate.g2a_checks(fit, d)["map_is_the_least_scoring_endpoint"] is False
    fit = _g2c_fit()
    fit["omega_m_map"] = fit["omega_m_map"] + 1e-9
    assert gate.g2c_checks(fit, d, _g2a_chi2())["map_is_the_least_scoring_endpoint"] is False


def test_the_correlation_label_is_pinned_in_the_producer_the_judge_and_the_report():
    phrase = "p-digit quotient of the stored sigmas (A16 (c))"
    for name in ("calibrate_g2c.py", "verdict.py", "report.md"):
        assert phrase in (HERE / name).read_text(encoding="utf-8"), name


# --- D01 region grid (region_grid.py: a read-only diagnostic that grades G3 and G4 for the record it writes) ---

REGION_STATUS_PATH = HERE / "region_grid_status.json"
REGION_MAP_PATH = HERE / "region_grid_map.csv"
COARSE_NODE_COUNT = 6290  # 81 x 101 coarse nodes at step 0.05 with w0 + wa < 0


def test_fast_bao_vector_equals_the_frozen_bao_vector_on_random_points():
    ctx = rg.setup()
    rng = np.random.default_rng(11)
    for _ in range(25):
        om = rng.uniform(0.05, 0.95)
        p = rng.uniform(60.0, 160.0)
        orr = rng.uniform(1e-6, 1e-4)
        w0 = rng.uniform(-3.0, 1.0)
        wa = rng.uniform(-3.0, 2.0)
        frozen = _bm().bao_vector(ctx["rows"], om, p, orr, w0, wa)
        fast = rg.bao_fast(ctx, om, p, orr, w0, wa)
        assert float(np.max(np.abs(frozen - fast) / np.abs(frozen))) <= 1e-12


def test_coarse_grid_is_the_frozen_node_set():
    ctx = rg.setup()
    nodes = rg.coarse_nodes(ctx, 1)
    assert len(nodes) == COARSE_NODE_COUNT
    assert all(w0 + wa < 0.0 for w0, wa in nodes)
    assert all(-3.0 <= w0 <= 1.0 and -3.0 <= wa <= 2.0 for w0, wa in nodes)
    assert (-1.0, 0.0) in nodes


def test_exit_distance_stops_at_the_first_edge_of_the_admissible_set():
    ctx = rg.setup()
    mle = (-0.2, -2.7)
    for theta in np.linspace(0.0, 2.0 * math.pi, 73)[:-1]:
        d0, d1 = math.cos(theta), math.sin(theta)
        t = rg.exit_distance(ctx, mle, d0, d1)
        w0, wa = mle[0] + t * d0, mle[1] + t * d1
        assert min(abs(w0 + 3.0), abs(w0 - 1.0), abs(wa + 3.0), abs(wa - 2.0), abs(w0 + wa)) < 1e-9
        assert -3.0 - 1e-9 <= w0 <= 1.0 + 1e-9 and -3.0 - 1e-9 <= wa <= 2.0 + 1e-9 and w0 + wa <= 1e-9
        assert rg.admissible(ctx, mle[0] + 0.999 * t * d0, mle[1] + 0.999 * t * d1)


def _per_factor(delta, h, spread=1e-12, bracket=0.004, edge=False):
    point = {"t": 0.0, "w0": 0.0, "wa": 0.0, "dchi2": 0.0, "spread": spread, "h": h}
    rays = [
        {"k": k, "edge": edge, "t_exit": 1.0, "lo": point, "hi": point, "bracket": 0.0 if edge else bracket}
        for k in range(72)
    ]
    return {"lcdm": {"delta_chi2": delta, "h": h, "inside": delta <= gate.DELTA_CHI2_THRESHOLD}, "mle": {"spread": spread}, "rays": rays}


def _per(d099=4.66, d100=4.66, d101=4.66, h=0.68, **kwargs):
    return {"0.99": _per_factor(d099, h, **kwargs), "1.00": _per_factor(d100, h, **kwargs), "1.01": _per_factor(d101, h, **kwargs)}


def test_g3_passes_a_consistent_bracket_and_refuses_a_broken_one():
    ctx = rg.setup()
    assert rg.grade_g3(ctx, _per())["grade"] == "PASS"
    assert rg.grade_g3(ctx, _per(d101=4.66 + 0.02))["grade"] == "FAIL"
    assert rg.grade_g3(ctx, _per(h=0.97))["grade"] == "FAIL"


def test_g4_refuses_an_unresolved_ray_a_disagreeing_start_or_a_missing_ray():
    ctx = rg.setup()
    assert rg.grade_g4(ctx, _per(), 72)["grade"] == "PASS"
    assert rg.grade_g4(ctx, _per(bracket=0.01), 72)["grade"] == "FAIL"
    assert rg.grade_g4(ctx, _per(spread=0.02), 72)["grade"] == "FAIL"
    assert rg.grade_g4(ctx, _per(), 71)["grade"] == "FAIL"


def test_the_region_record_passes_the_frozen_judge_and_reproduces_the_stored_verdict():
    status = gate.load_json_strict(REGION_STATUS_PATH)
    for name, digest in status["inputs"].items():
        assert gate.sha256_of(HERE / name) == digest, name
    assert status["settings"]["n_rays"] == 72 and status["settings"]["coarse_stride"] == 1
    gate._check_region(status["region_record"])
    grades = dict(gate.compute_grades(gate.load_json_strict(gate.DESIGN_PATH))[0])
    grades["G3"] = status["G3"]["grade"]
    grades["G4"] = status["G4"]["grade"]
    assert gate.verdict(grades, status["region_record"]) == status["verdict"]
    assert gate.verdict(grades, status["region_record"]) in gate.VERDICT_CLASSES


def test_the_map_file_holds_every_coarse_node_at_each_bracket_factor():
    with open(REGION_MAP_PATH, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 3 * COARSE_NODE_COUNT
    assert {row["factor"] for row in rows} == {"0.99", "1.00", "1.01"}


def test_upper_left_plan_is_the_declared_sector_and_computes_nothing(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the plan must not run the bisection or the profile")

    monkeypatch.setattr(ul.rg, "ray_record", refuse)
    monkeypatch.setattr(ul.rg, "profile", refuse)
    plan = ul.plan()
    assert plan["n_rays"] == 1440 and plan["step_deg"] == 0.25
    assert plan["ray_k"] == list(range(396, 429))
    assert plan["angles_deg"][0] == 99.0 and plan["angles_deg"][-1] == 107.0
    assert 100.0 in plan["angles_deg"] and 105.0 in plan["angles_deg"]
    assert 500 <= plan["profile_calls_upper_bound"] <= 2000


def test_default_entry_point_prints_the_plan_and_runs_nothing(monkeypatch, capsys):
    def refuse(*args, **kwargs):
        raise AssertionError("the default entry point must not run")

    monkeypatch.setattr(ul, "run", refuse)
    assert ul.main([]) == 0
    assert "profile_calls_upper_bound" in capsys.readouterr().out


def test_fine_rays_reproduce_the_stored_72_ray_records_at_factor_one():
    status = gate.load_json_strict(rg.STATUS_PATH)
    ctx = rg.setup()
    stored = status["factors"]["1.00"]
    mle = stored["mle"]
    for theta in ul.CHECK_DEG:
        k_fine = round(theta / ul.STEP_DEG)
        k_stored = round(theta * rg.N_RAYS / 360.0)
        new = ul.ray_at(ctx, 1.0, (mle["w0"], mle["wa"]), mle["chi2"], mle["spread"], k_fine)
        old = stored["rays"][k_stored]
        assert old["theta_deg"] == pytest.approx(theta, abs=1e-9)
        assert new["edge"] == old["edge"]
        for side in ("lo", "hi"):
            assert new[side]["t"] == pytest.approx(old[side]["t"], abs=ul.CHECK_TOL)
            assert new[side]["dchi2"] == pytest.approx(old[side]["dchi2"], abs=ul.CHECK_TOL)
