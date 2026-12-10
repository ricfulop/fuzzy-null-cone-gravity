"""Tests for eft_audit.py (probe D: independent Wilson matching and live AMD-01 scoring).

Fast and deterministic: no RGE flow is rerun here; the running couplings are read back from the
written parts file, and the pinned AMD-01 gate re-scores the stored payloads.
"""
from __future__ import annotations

import json
import math
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LANE))

import eft_audit as E  # noqa: E402

PARTS = LANE / "results" / "parts"
ASSIGNED = {
    "I_wilson_rungs", "I_wilson_channels", "I_amd_payloads_scored", "I_amd_controls_scored",
    "D_flavor_top_phi_abs_max", "D_amd_1x_admissible", "D_amd_2x_admissible", "D_amd_controls_native_match",
    "D_wilson_max_rel_err", "D_amd_R4_payloads_admissible", "D_amd_min_margin_rel_err",
    "D_amd_subS_min_margin_rel_err",
}
INT_KEYS = {k for k in ASSIGNED if k.startswith("I_") or k.endswith("_admissible") or k.endswith("_match")}
ALLOWED_REHASH = {"spark_manifest", "two_loop_coverage", "phi1_state", "parameter_sha256"}


def _json(path: Path):
    return json.loads(path.read_text())


@pytest.fixture(scope="module")
def part():
    return _json(PARTS / "d_eft.json")


@pytest.fixture(scope="module")
def subs():
    return _json(PARTS / "subs_F3_eft.json")


@pytest.fixture(scope="module")
def gate():
    mod, bounds, custody = E.load_gate()
    return mod, bounds, custody


def _edit(subs, path):
    return next(e["value"] for e in subs["edits"] if e["path"] == path)


# ----------------------------------------------------------------------------- first-principles pieces
def test_euler_heisenberg_coefficients():
    eh = E.euler_heisenberg()
    assert eh["dirac"]["a1"] == Fr(1, 90) and eh["dirac"]["a2"] == Fr(7, 360)
    assert eh["complex_scalar"]["a1"] == Fr(7, 1440) and eh["complex_scalar"]["a2"] == Fr(1, 1440)
    assert eh["dirac"]["g_2"] == Fr(11, 45) and eh["dirac"]["f_2"] == Fr(-1, 15)
    assert eh["complex_scalar"]["g_2"] == Fr(2, 45) and eh["complex_scalar"]["f_2"] == Fr(1, 30)


def test_bernoulli_numbers():
    b = E.bernoulli(8)
    assert [b[0], b[2], b[4], b[6], b[8]] == [Fr(1), Fr(1, 6), Fr(-1, 30), Fr(1, 42), Fr(-1, 30)]


def test_vacuum_polarisation_two_routes_and_current_factor():
    vp = E.vacuum_polarisation()  # raises if the Feynman-parameter and dispersive routes disagree
    assert vp["dirac"]["Pi2_alpha_over_pi"] == Fr(1, 140)
    assert vp["complex_scalar"]["Pi2_alpha_over_pi"] == Fr(1, 1680)
    assert vp["dirac"]["c_4psi"] == Fr(2, 35) and vp["complex_scalar"]["c_4psi"] == Fr(1, 210)
    assert abs(E.chiral_current_factor() - 2.0) < 1e-12


def test_helicity_map_factor_eight():
    chk = E.eh_helicity_map_check()
    assert chk["rows"]
    for row in chk["rows"]:
        assert abs(row["c_MHV_per_unit_a1_plus_a2"] - 8.0) < 1e-9
        assert abs(row["c_AP_per_unit_a1_minus_a2"] - 8.0) < 1e-9
        assert row["mhv_when_a1_plus_a2_is_zero"] < 1e-12
        assert row["allplus_when_a1_minus_a2_is_zero"] < 1e-12


def test_own_kernels_against_r4_closed_forms():
    b = np.array([0.15, 0.4, 0.7, 0.9])
    c = np.array([-0.8, -0.2, 0.3, 0.85])
    B, C = np.meshgrid(b, c, indexing="ij")
    for spin in ("complex_scalar", "dirac"):
        k3, k1 = E.hgamma_kernels(B, C, spin)
        r3, r1 = E.r4_stated_kernels(B.ravel(), C.ravel(), spin)
        assert np.max(np.abs(k3 / r3 - 1)) < 1e-10 and np.max(np.abs(k1 / r1 - 1)) < 1e-10
    for proc in ("scalar", "vl"):
        ra, rb = E.r4_stated_kernels(B.ravel(), C.ravel(), proc)
        assert np.max(np.abs(E.htop_kernels(B, C, proc, "L") / ra - 0.25)) < 1e-10
        assert np.max(np.abs(E.htop_kernels(B, C, proc, "R") / rb - 0.25)) < 1e-10


def test_ward_identities():
    assert E.qed_gauge_residual() < 1e-12
    x = np.array([0.2, 0.5])
    c = np.array([-0.4, 0.6])
    for proc in ("scalar", "vl"):
        for ch in ("L", "R"):
            assert np.max(np.abs(E.htop_kernels(x, c, proc, ch, ward=True))) < 1e-12


def test_moment_ratios_are_rational_and_resolution_stable():
    want = {"R2F2_dirac_over_scalar": "11/2", "hpsi_vl_L_over_scalar_sum": "1/2",
            "hpsi_vl_R_over_scalar_sum": "7/12", "hpsi_scalar_L_over_scalar_sum": "1/3"}
    assert E.mixed_channel_moments(96)["ratios_rational"] == want
    assert E.mixed_channel_moments(120)["ratios_rational"] == want


def test_rel_err_zero_rule():
    assert E.rel_err(Fr(0), Fr(0)) == 0.0
    assert E.rel_err(Fr(1, 10 ** 30), Fr(0)) == 1.0
    assert E.rel_err(Fr(3), Fr(13)) == pytest.approx(10 / 13, rel=1e-15)


# ----------------------------------------------------------------------------- flavour structure
def test_flavour_texture_has_no_phi_top_entry():
    assert E.phi_top_couplings() == {"Phi1": 0, "Phi2": 0}
    assert E.flavour_symmetry_check()


def test_flavour_check_catches_a_planted_phi_top_entry(monkeypatch):
    monkeypatch.setattr(E, "TEXTURE", E.TEXTURE + [("Phi1", "qL3", "uc3", "planted")])
    assert E.phi_top_couplings()["Phi1"] == 1
    assert not E.flavour_symmetry_check()
    field = {"field": "Phi1"}
    with pytest.raises(ArithmeticError):
        E.top_probe_channels(field, {}, Fr(0))


# ----------------------------------------------------------------------------- parts and subs files
def test_parts_schema_and_types(part):
    assert part["schema"] == 1
    assert part["baseline"] == E.BASELINE
    assert part["producer"] == "eft_audit.py"
    meas = part["measurements"]
    assert set(meas) == ASSIGNED
    for k, v in meas.items():
        if k in INT_KEYS:
            assert type(v) is int, k
        else:
            assert type(v) is float and math.isfinite(v), k


def test_measurement_values_recount_from_written_rows(part, subs):
    meas = part["measurements"]
    rows_1x = _edit(subs, ["eft", "live_scores"])
    rows_2x = _edit(subs, ["eft", "live_scores_2x"])
    assert meas["I_amd_payloads_scored"] == len(rows_1x) + len(rows_2x) == 72
    assert meas["D_amd_1x_admissible"] == sum(r["native_status"] == "ADMISSIBLE" for r in rows_1x)
    assert meas["D_amd_2x_admissible"] == sum(r["native_status"] == "ADMISSIBLE" for r in rows_2x)
    assert meas["I_wilson_rungs"] == len({r["rung"] for r in rows_1x}) == 9
    diag = part["diagnostics"]
    assert meas["D_wilson_max_rel_err"] == diag["comparison_with_r4"]["max"]
    assert meas["I_amd_controls_scored"] == len(diag["controls"]["r4_archived_live"])
    assert meas["D_amd_controls_native_match"] == sum(
        c["live"] == diag["controls"]["designed_native"][c["control"]] for c in diag["controls"]["r4_archived_live"])
    margins = diag["margins"]
    assert meas["D_amd_min_margin_rel_err"] == abs(margins["mine_min"] / margins["r4_min"] - 1)
    assert meas["D_amd_subS_min_margin_rel_err"] == abs(margins["mine_sub_S_min"] / margins["r4_sub_S_min"] - 1)


def test_subs_schema_and_paths_exist_in_r4_evidence(subs):
    assert subs["schema"] == 1 and subs["set"] == "F3" and subs["baseline"] == E.BASELINE
    assert subs["producer"] == "eft_audit.py"
    assert set(subs["rehash"]) <= ALLOWED_REHASH
    evidence = _json(E.R4 / "results" / "evidence.json")
    for edit in subs["edits"]:
        assert edit["file"] == "results/evidence.json"
        node = evidence
        for key in edit["path"]:
            assert key in node, edit["path"]
            node = node[key]
        assert type(node) is type(edit["value"]) or {type(node), type(edit["value"])} <= {int, float}, edit["path"]


def test_gate_custody_pins(gate):
    _, _, custody = gate
    assert custody["pins_match"]
    assert custody["uv_eft_gate_py_sha256"] == "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646"
    assert custody["gate_bounds_json_sha256"] == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"


def test_stored_rows_rescore_identically(gate, subs):
    mod, bounds, _ = gate
    for path in (["eft", "live_scores"], ["eft", "live_scores_2x"]):
        for row in _edit(subs, path):
            live = mod.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
            assert live["status"] == row["native_status"]
            assert live.get("min_coupled_margin") == row["coupled_margin"]


def test_tampered_payload_changes_the_live_margin(gate, subs):
    mod, bounds, _ = gate
    row = _edit(subs, ["eft", "live_scores"])[0]
    bad = dict(row["coefficient_payload"])
    bad["g_2"] = E.dec37(Fr(bad["g_2"]) * 2)
    live = mod.evaluate_uv_vacuum(bad, bounds=bounds)
    assert live.get("min_coupled_margin") != row["coupled_margin"]


def test_shift_reassembly_from_stored_couplings(part):
    diag = part["diagnostics"]
    params = _json(E.R4 / "parameters.json")
    central = _json(E.R4 / "results" / "evidence.json")["rge"]["central_point"]
    fields = E.field_table(params, central)
    inputs = diag["inputs_from_r4"]["couplings"]
    couplings = {"gauge": {k: tuple(v) for k, v in inputs["gauge_g1_g2"].items()},
                 "yt_at_MS": inputs["yt_at_MS"], "d12_at_MD": inputs["d12_at_MD"], "yQ_at_MQ": inputs["yQ_at_MQ"]}
    coeff = E.wilson_coefficients({"ratios_rational": diag["per_spin_coefficients"]["mixed_channel_moments"]
                                   ["ratios_rational"]})
    sin_theta = E.mixing_angle(params)
    for tag, fac in (("1x", 1), ("2x", 2)):
        stored = {r["field"]: r["shifts"] for r in diag["shifts"][tag]}
        for f in fields:
            sh = E.field_shifts(f, couplings, coeff, sin_theta, fac)["shifts"]
            assert {k: E.dec37(v) for k, v in sh.items()} == stored[f["field"]], (tag, f["field"])


def test_c_hpsi_counting_attribution(part):
    audit = part["diagnostics"]["comparison_with_r4"]["c_hpsi_counting_audit"]
    for name, own_ratio in (("D", 6 / 13), ("Q", 7 / 13)):
        assert audit[name]["rel_err_rebuilt_vs_r4"] < 1e-12
        assert audit[name]["own_over_r4_fixed_hpp"] == pytest.approx(own_ratio, rel=1e-9)
    assert part["diagnostics"]["comparison_with_r4"]["max_rel_err_excluding_c_hpsi"] < 1e-12
    assert part["measurements"]["D_wilson_max_rel_err"] == pytest.approx(7 / 13, rel=1e-12)


def test_two_x_doubles_only_the_mixed_channels(part):
    hyp = part["diagnostics"]["hypotheses"]["two_x_payload_is_twice_one_x"]
    for side in ("r4_sub_S_ratio_2x_over_1x", "this_lane_sub_S_ratio_2x_over_1x"):
        ratios = hyp[side]
        assert ratios["c_R2F2"] == pytest.approx(2.0, rel=1e-9)
        assert ratios["c_hpsi"] == pytest.approx(2.0, rel=1e-9)
        for ch in ("g_2", "f_2", "beta", "g_3", "c_4psi"):
            assert ratios[ch] == pytest.approx(1.0, rel=1e-12)


def test_sub_s_rung_integrates_s(part, subs):
    for path in (["eft", "live_scores"], ["eft", "live_scores_2x"]):
        for row in _edit(subs, path):
            names = {i["field"] for i in row["integrated_masses"]}
            if row["rung"] == "sub_S":
                assert names == {"S", "Phi1", "D", "Phi2", "Q", "PQ_radial"}
            if row["rung"] == "S":
                assert "S" not in names
    hyp = part["diagnostics"]["hypotheses"]["sub_S_integrates_S"]
    assert hyp["r4_rows_with_S_integrated"] == 8 and hyp["own_rows_with_S_integrated"] == 8


# ----------------------------------------------------------------------------- hygiene
def _owned_files():
    return [LANE / "eft_audit.py", LANE / "tests" / "test_eft_audit.py",
            PARTS / "d_eft.json", PARTS / "subs_F3_eft.json"]


def test_hygiene_of_owned_files():
    token = chr(111) + chr(114) + chr(120)
    slash = chr(47)
    banned = [token, "ab0a" + "e252", "w26" + chr(45) + "1r"]
    abs_paths = [slash + "Users" + slash, slash + "private" + slash, slash + "var" + slash + "folders",
                 slash + "tmp" + slash, slash + "home" + slash, chr(126) + slash]
    ip = re.compile(r"(?<![\w.])\d{1,3}(?:\.\d{1,3}){3}(?![\w.])")
    for path in _owned_files():
        rel = path.relative_to(LANE.parents[1]).as_posix().lower()
        assert token not in rel
        text = path.read_text()
        low = text.lower()
        for item in banned + abs_paths:
            assert item.lower() not in low, (path.name, item)
        assert not ip.search(text), path.name
