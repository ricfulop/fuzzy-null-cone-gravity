"""Task-0 tests for Wave 51 Track 1 fail-closed schemas and boundary rules."""
from copy import deepcopy
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import FULL, GATE, INVALID, OBSTRUCTED, PARTIAL, reduce


@pytest.fixture
def evidence():
    fingerprint = "a" * 64
    state = "b" * 64
    anchors = GATE["Lambda_sp_anchors"]
    sp_w48 = anchors["W48"] * sqrt(anchors["base_W"] / GATE["W"])
    sp_cinf = anchors["W49_CINF"] * sqrt(anchors["base_W"] / GATE["W"])
    m_d = 6.0e8
    m_q = 2.4e9
    m_phi1 = 5.0e10
    m_phi2 = 2.0e11
    t_reh = 1.492e11
    z_reh = m_phi1 / t_reh

    rge = {
        key: GATE[key]
        for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "PQ", "E_over_N", "N_DW")
    }
    rge.update(
        Lambda_sp_W48=sp_w48,
        Lambda_sp_Cinf=sp_cinf,
        M_S=1.0e7,
        M_D=m_d,
        M_Q=m_q,
        M_PQ_radial=5.3785e10,
        M_Phi1=m_phi1,
        M_Phi2=m_phi2,
        M_U=1.8e16,
        additional_colored_multiplets=0,
        phi1_state_sha256=state,
        two_loop_coverage_sha256="c" * 64,
        beta_orders={key: 2 for key in GATE["required_two_loop_sectors"]},
        generated_portal={
            "beta_lambda_HPQ_fermion_det": -1.0e-15,
            "expected_minus_12_ypq2_yd12_over_16pi2": -1.0e-15,
        },
        finite_threshold_matching={
            "delta_lambda_H_tree": 0.05,
            "delta_lambda_H_1loop": 1.2e-6,
            "delta_mH2_1loop": -3.4e10,
            "delta_mS2_1loop": 5.6e9,
            "delta_tS_1loop": 7.8e12,
        },
        grids={
            str(n): [
                dict(
                    offsets=list(offsets),
                    M_U=1.8e16,
                    M_D=m_d,
                    M_Q=m_q,
                    min_lambda_H=0.02,
                    min_lambda_S=4.5e-7,
                    min_lambda_PQ=0.035,
                    max_alpha=0.05,
                    max_yukawa_squared=1.0,
                    max_abs_lambda=0.3,
                    inverse_alpha_residual=1e-13,
                )
                for offsets in product(range(-n, n + 1), repeat=3)
            ]
            for n in (2, 3)
        },
        decay=dict(
            y_mix=1e-5,
            y_lo=0.258,
            y_hi=0.258002,
            margin_lo=1e-6,
            margin_hi=-1e-6,
            tau_max_s=1e-20,
            fcnc_ratio=1e-18,
        ),
    )

    cosmology = dict(
        axion=dict(
            angle_min=0,
            angle_max=GATE["perturbative_limit"] / 4,
            Omega_h2=0.12,
            H_star_over_2pi_GeV=2.3e12,
            scan=[dict(fa_GeV=fa, Omega_h2=0.12) for fa in (1e11, 1.9016e11, 2.5e11)],
        ),
        wall=dict(
            Delta_V=3.3e25,
            T_ann=1.0e8,
            T_dom=6.5e3,
            T_reh=t_reh,
            tau_S=1.6e-29,
            pta_ratio_max=1e-36,
            cmb_ratio=1e-17,
        ),
        inflation=dict(
            N_star=55,
            ns=0.965,
            r=0.0036,
            As=2.10e-9,
            beta_iso=1e-28,
            Lambda_uni=7.1e16,
            mu_3_at_pivot_GeV=1.0e-4,
            mu_HS_at_pivot_GeV=1.0e-4,
        ),
    )

    sol = dict(eta_B=6.12e-10, Delta_N_eff=0.022)
    kinetics = dict(
        phi1_state_sha256=state,
        equilibrium_Phi1=dict(
            Radau=deepcopy(sol),
            LSODA=deepcopy(sol),
            z_initial=z_reh,
            initial_doublet_fraction=1.0,
            sin_delta=0.25,
            sin_delta_required=0.25,
        ),
        empty_Phi1=dict(
            Radau=deepcopy(sol),
            LSODA=deepcopy(sol),
            z_initial=z_reh,
            initial_doublet_fraction=0.0,
            sin_delta=0.25,
            sin_delta_required=0.25,
        ),
        symmetry="Z3_lep",
        majorana_operator_charge_mod3=2,
        m_beta_beta=0,
    )

    masses = {
        "S": 1.0e7,
        "D": m_d,
        "Q": m_q,
        "PQ_radial": 5.3785e10,
        "Phi1": m_phi1,
        "Phi2": m_phi2,
    }
    matching = {}
    for ch in GATE["wilson_channels"]:
        terms = [
            dict(field=f, mass_GeV=masses[f], shift=1e-40 if f == "Q" else 0.0)
            for f in GATE["heavy_fields"]
        ]
        matching[ch] = dict(
            shift=1e-40,
            unit=GATE["wilson_physical_units"][ch],
            source="test fixture first-principles derivation",
            mass_terms=terms,
        )

    eft = dict(
        matching=matching,
        live_scores=[
            dict(rung=r, baseline=b, unit=u, status="ADMISSIBLE", coupled_margin=280.0)
            for r, b, u in product(GATE["rungs"], GATE["wilson_bases"], GATE["units"])
        ],
        controls=[
            dict(control=c, unit=u, status=v)
            for c, v in GATE["controls"].items()
            for u in GATE["units"]
        ],
        bounds_sha256=GATE["amd_bounds_sha256"],
        c_hh=0.0,
        c_R2=0.0,
    )

    result = dict(
        schema=2,
        model=GATE["model"],
        parameter_sha256=fingerprint,
        rge=rge,
        cosmology=cosmology,
        kinetics=kinetics,
        eft=eft,
    )
    for block in (rge, cosmology, kinetics, eft):
        block["parameter_sha256"] = fingerprint
    return result


def test_full_closure(evidence):
    res = reduce(evidence)
    assert res["verdict"] == FULL
    assert res["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}


def test_real_two_loop_box_counterexample_obstructs(evidence):
    evidence["rge"]["grids"]["3"][0]["M_U"] = GATE["MU_floor_GeV"]
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R1"] is False


def test_mixed_order_is_partial(evidence):
    evidence["rge"]["beta_orders"]["Phi_quartics"] = 1
    res = reduce(evidence)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R1"] is False
    assert res["pillars"]["R2"] is False


def test_empty_phi1_failure_obstructs(evidence):
    evidence["kinetics"]["empty_Phi1"]["sin_delta_required"] = 2.5
    evidence["kinetics"]["empty_Phi1"]["sin_delta"] = 1.0
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False


def test_neff_out_of_window_obstructs(evidence):
    evidence["kinetics"]["equilibrium_Phi1"]["Radau"]["Delta_N_eff"] = 0.002
    evidence["kinetics"]["equilibrium_Phi1"]["LSODA"]["Delta_N_eff"] = 0.002
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False


def test_uncomputed_or_zero_channel_is_partial(evidence):
    evidence["eft"]["matching"]["c_hpsi"] = None
    res = reduce(evidence)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R4"] is False


def test_zero_placeholder_channel_rejected(evidence):
    for item in evidence["eft"]["matching"]["c_R2F2"]["mass_terms"]:
        item["shift"] = 0.0
    evidence["eft"]["matching"]["c_R2F2"]["shift"] = 0.0
    res = reduce(evidence)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R4"] is False


def test_wrong_g3_unit_rejected(evidence):
    evidence["eft"]["matching"]["g_3"]["unit"] = "GeV^-6"
    res = reduce(evidence)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R4"] is False


def test_gh_pq_restoration_gate(evidence):
    evidence["cosmology"]["axion"]["H_star_over_2pi_GeV"] = 1.0e11
    res = reduce(evidence)
    assert res["pillars"]["R2"] is False


@pytest.mark.parametrize("change", [
    "duplicate_grid", "pooled_model", "wrong_channel", "nested_mismatch", "bad_species", "wrong_schema"
])
def test_invalid_fail_closed(evidence, change):
    if change == "duplicate_grid":
        evidence["rge"]["grids"]["2"][0] = evidence["rge"]["grids"]["2"][1]
    elif change == "pooled_model":
        evidence["eft"]["parameter_sha256"] = "d" * 64
    elif change == "wrong_channel":
        del evidence["eft"]["matching"]["g_3"]
    elif change == "nested_mismatch":
        evidence["rge"]["grids"]["2"][0]["M_U"] = 1.79e16
    elif change == "bad_species":
        evidence["rge"]["Lambda_sp_Cinf"] = 5.0e16
    elif change == "wrong_schema":
        evidence["schema"] = 1
    assert reduce(evidence)["verdict"] == INVALID


def test_r_qd_drift_fails_grid(evidence):
    evidence["rge"]["grids"]["3"][0]["M_Q"] *= 1.5
    res = reduce(evidence)
    assert res["box_pass_counts"][3] == 342
    assert res["verdict"] == OBSTRUCTED
