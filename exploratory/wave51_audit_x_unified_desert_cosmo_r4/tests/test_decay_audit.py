"""Fast deterministic tests for decay_audit.py (probe B decay)."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(LANE))

import decay_audit as da  # noqa: E402

KEYS = {"B_charm_fcnc_ratio", "B_vl_tau_max_s", "B_charm_fcnc_abs_log10_vs_R4", "B_vl_tau_abs_log10_vs_R4"}


def test_heavy_limit_singlet_width():
    w = np.array([0.0, 0.0, 1.0])
    m, y = 2.0e8, 1.0e-7
    g = da.singlet_d_width(m, y, w, 173.15)
    assert math.isclose(g["Gamma_total"], y * y * m / (16.0 * math.pi), rel_tol=1e-9)
    assert math.isclose(g["Gamma_W"], 2.0 * g["Gamma_Z"], rel_tol=1e-9)
    assert math.isclose(g["Gamma_Z"], g["Gamma_h"], rel_tol=1e-9)


def test_doublet_component_width():
    w = np.array([0.0, 0.0, 1.0])
    m, y = 3.0e9, 1.0e-7
    g = da.doublet_component_width(m, y, w, 173.15)
    target = y * y * m / (32.0 * math.pi)
    assert math.isclose(g["Gamma_up_component"], target, rel_tol=1e-9)
    assert math.isclose(g["Gamma_down_component"], target, rel_tol=1e-9)


def test_kinematic_threshold_closes():
    assert da.gamma_vector(100.0, 0.1, 30.0, 80.0, 246.0, neutral=False) == 0.0
    assert da.gamma_higgs(130.0, 0.1, 10.0, 125.2, 246.0) == 0.0


def test_degenerate_identical_couplings_leave_a_stable_state():
    assert da.degenerate_eigen_couplings([[1e-7], [1e-7]])[1] == 0.0
    sv = da.degenerate_eigen_couplings([[1e-7, 0.0], [0.0, 2e-7]])
    assert min(sv) > 0.0


def test_charm_box_scaling():
    a = da.charm_box(1e-3, 1e8, 173.15)
    b = da.charm_box(2e-3, 1e8, 173.15)
    assert math.isclose(b["C1_at_M_GeV_m2"] / a["C1_at_M_GeV_m2"], 16.0, rel_tol=1e-12)
    assert 0.3 < a["QCD_LO_running_factor_M_to_3GeV"] < 1.0
    assert a["tree_level_DeltaC2"] == 0.0


def test_alpha_s_continuity_and_value():
    mt = 173.15
    assert math.isclose(da.alpha_s_lo(da.CONST["m_Z"], mt), 0.118, rel_tol=1e-12)
    lo = da.alpha_s_lo(mt * (1 - 1e-12), mt)
    hi = da.alpha_s_lo(mt * (1 + 1e-12), mt)
    assert abs(lo - hi) < 1e-9


def test_compute_measurements_and_outputs():
    res = da.compute()
    meas = res["measurements"]
    assert set(meas) == KEYS
    for v in meas.values():
        assert isinstance(v, float) and math.isfinite(v)
    assert meas["B_charm_fcnc_ratio"] < 1.0
    assert meas["B_vl_tau_max_s"] == sys.float_info.max
    diag = res["diagnostics"]["vl"]
    assert diag["n_stable_Q_combinations"] == 1
    assert diag["tau_decaying_states_max_kt2_s"] < 0.1
    assert diag["central_point"]["tau_D_rel_diff_vs_heavy_limit"] < 1e-9
    da.main()
    part = json.loads((LANE / "results" / "parts" / "b_decay.json").read_text())
    subs = json.loads((LANE / "results" / "parts" / "subs_F1_decay.json").read_text())
    assert part["schema"] == 1 and part["producer"] == "decay_audit.py"
    assert set(part["measurements"]) == KEYS
    assert subs["set"] == "F1" and subs["rehash"] == []
    for e in subs["edits"]:
        assert e["file"] == "results/evidence.json" and e["path"][:2] == ["rge", "decay"]


def test_outputs_deterministic():
    p = LANE / "results" / "parts" / "b_decay.json"
    da.main()
    first = p.read_bytes()
    da.main()
    assert p.read_bytes() == first


def test_hygiene_of_owned_files():
    banned = [chr(111) + chr(114) + chr(120)]
    banned_paths = ["/" + "Users/", "/" + "private/", "/var/" + "folders", "/" + "tmp/", "ab0ae" + "252"]
    owned = [LANE / "decay_audit.py", Path(__file__),
             LANE / "results" / "parts" / "b_decay.json", LANE / "results" / "parts" / "subs_F1_decay.json"]
    for f in owned:
        text = f.read_text()
        low = text.lower()
        rel = str(f.relative_to(LANE)).lower()
        for tok in banned:
            assert tok not in low and tok not in rel, f.name
        for tok in banned_paths:
            assert tok not in text, f.name
