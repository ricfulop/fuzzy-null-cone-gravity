"""Task-0 tests for fail-closed schemas and numerical boundary conditions."""
from copy import deepcopy
from itertools import product
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import GATE, FULL, INVALID, OBSTRUCTED, PARTIAL, reduce


@pytest.fixture
def evidence():
    fingerprint = "a" * 64
    state = "b" * 64
    rge = {
        key: GATE[key] for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "PQ", "E_over_N", "N_DW")
    }
    rge.update(
        Lambda_sp=4e16, M_U=2e16, additional_colored_multiplets=0,
        phi1_state_sha256=state, two_loop_coverage_sha256="c" * 64,
        beta_orders={key: 2 for key in GATE["required_two_loop_sectors"]},
        grids={str(n): [
            dict(offsets=list(offsets), M_U=2e16, min_lambda_H=0.01,
                 max_alpha=0.2, max_abs_lambda=0.5)
            for offsets in product(range(-n, n + 1), repeat=3)
        ] for n in (2, 3)},
        decay=dict(y_lo=0.259, y_hi=0.259001, margin_lo=1e-6,
                   margin_hi=-1e-6, tau_max_s=1e-7, fcnc_ratio=0.1),
    )
    cosmology = dict(
        axion=dict(angle_min=0, angle_max=GATE["perturbative_limit"] / 4,
                   Omega_h2=0.12, scan=[dict(fa_GeV=fa) for fa in (1e11, 2e11, 2.5e11)]),
        wall=dict(Delta_V=1e15, T_ann=100, T_dom=1, tau_S=1e-25,
                  pta_ratio_max=0.01, cmb_ratio=0.01),
        inflation=dict(N_star=55, ns=0.965, r=0.004, As=2.1e-9, beta_iso=0, Lambda_uni=6e16),
    )
    solution = dict(eta_B=6.12e-10, Delta_N_eff=0.019)
    kinetics = dict(phi1_state_sha256=state, Radau=deepcopy(solution), LSODA=deepcopy(solution),
                    sin_delta=0.04, symmetry="Z3_lep", m_beta_beta=0)
    eft = dict(
        matching={c: dict(shift=0, source="test fixture", mass_terms=[{"mass": 100}])
                  for c in GATE["wilson_channels"]},
        live_scores=[dict(rung=r, baseline=b, unit=u, status="ADMISSIBLE", coupled_margin=1)
                     for r, b, u in product(GATE["rungs"], GATE["wilson_bases"], GATE["units"])],
        controls=[dict(control=c, unit=u, status=v)
                  for c, v in GATE["controls"].items() for u in GATE["units"]],
        bounds_sha256=GATE["amd_bounds_sha256"], c_hh=0, c_R2=0,
    )
    result = dict(schema=1, model=GATE["model"], parameter_sha256=fingerprint,
                  rge=rge, cosmology=cosmology, kinetics=kinetics, eft=eft)
    for block in (rge, cosmology, kinetics, eft):
        block["parameter_sha256"] = fingerprint
    return result


def test_all_pillars(evidence):
    assert reduce(evidence)["verdict"] == FULL


def test_real_two_loop_counterexample(evidence):
    evidence["rge"]["grids"]["3"][0]["M_U"] = GATE["MU_floor_GeV"]
    assert reduce(evidence)["verdict"] == OBSTRUCTED


def test_mixed_order_counterexample_is_partial(evidence):
    evidence["rge"]["beta_orders"]["Phi_quartics"] = 1
    evidence["rge"]["grids"]["3"][0]["M_U"] = GATE["MU_floor_GeV"]
    result = reduce(evidence)
    assert result["verdict"] == PARTIAL
    assert result["box_pass_counts"][3] == 342


@pytest.mark.parametrize("change", ["duplicate_grid", "pooled_model", "wrong_channel"])
def test_invalid(evidence, change):
    if change == "duplicate_grid":
        evidence["rge"]["grids"]["2"][0] = evidence["rge"]["grids"]["2"][1]
    if change == "pooled_model":
        evidence["eft"]["parameter_sha256"] = "b" * 64
    if change == "wrong_channel":
        del evidence["eft"]["matching"]["g_3"]
    assert reduce(evidence)["verdict"] == INVALID


@pytest.mark.parametrize("section,key,value,pillar", [
    ("wall", "T_ann", 0.01, "U2"), ("wall", "pta_ratio_max", None, "U2"),
    ("inflation", "Lambda_uni", 4e16, "U2"), ("inflation", "r", float("nan"), "U2"),
])
def test_cosmo_gates(evidence, section, key, value, pillar):
    evidence["cosmology"][section][key] = value
    assert reduce(evidence)["pillars"][pillar] is False


def test_kinetics_state_binding(evidence):
    evidence["kinetics"]["phi1_state_sha256"] = "d" * 64
    assert reduce(evidence)["pillars"]["U3"] is False


def test_uncomputed_channel(evidence):
    evidence["eft"]["matching"]["g_3"] = None
    assert reduce(evidence)["pillars"]["U4"] is False
