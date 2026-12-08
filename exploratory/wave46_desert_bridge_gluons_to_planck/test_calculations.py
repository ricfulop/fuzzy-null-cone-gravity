import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from architectures import ANNIHILATION_ANCHOR, ps_gauge, species, species_cap, vl_shift
from sm import ALPHAS, LOOP, MP, MZ, SM_B, TIGHT, initial, qcd_run, sm_flow, sm_rhs, summarize

HERE = Path(__file__).resolve().parent


def test_weak_coupling_gauge_beta_matches_one_loop():
    state = np.array([1e-5, 2e-5, 3e-5, 0, 0, 0, 0])
    np.testing.assert_allclose(sm_rhs(0, state)[:3]*LOOP/state[:3]**3, SM_B, rtol=1e-10)


def test_beta_lambda_top_only_independent_polynomial():
    # The gY convention used in Buttazzo et al., Appendix B.
    gp, g, gs, y, h = .36, .64, 1.13, .93, .12
    one = (24*h*h + (12*y*y-9*g*g-3*gp*gp)*h - 6*y**4
           + 3/8*(2*g**4+(g*g+gp*gp)**2))
    two = (-312*h**3 + (108*g*g+36*gp*gp-144*y*y)*h*h
           + (80*gs*gs+45/2*g*g+85/6*gp*gp-3*y*y)*y*y*h
           - (73/8*g**4-39/4*g*g*gp*gp-629/24*gp**4)*h
           + (.5*(305/8*g**6-289/24*g**4*gp*gp-559/24*g*g*gp**4-379/24*gp**6))
           + 30*y**6-y**4*(32*gs*gs+8/3*gp*gp)
           + y*y*(-9/4*g**4+21/2*g*g*gp*gp-19/4*gp**4))
    state = np.array([gp*math.sqrt(5/3), g, gs, y, 0, 0, h])
    assert sm_rhs(0, state)[6] == pytest.approx(one/LOOP+two/LOOP**2, abs=2e-16)


def test_input_and_tolerance_checks():
    assert initial()[0] == 172.57
    loose = summarize(sm_flow())
    tight = summarize(sm_flow(rtol=TIGHT))
    assert len(loose["quartic_zeroes_GeV"]) == 1
    assert tight["quartic_zeroes_GeV"][0] == pytest.approx(loose["quartic_zeroes_GeV"][0], rel=1e-7)
    assert loose["quartic_min"] < loose["quartic_at_endpoint"] < 0
    assert set(loose["crossings_GeV"]) == {"12", "13", "23"}


def test_qcd_anchor_and_perturbative_stop():
    stages, result = qcd_run()
    assert 1/stages[2].sol(math.log(MZ))[0] == pytest.approx(ALPHAS)
    assert 1/stages[0].y[0,-1] == pytest.approx(.5, rel=1e-9)
    assert 1/stages[-1].sol(math.log(MP))[0] == result["alpha_s_MP_QCD_only"]
    assert .25 < result["formal_three_loop_singularity_GeV"] < result["marker_GeV"]
    assert result["alpha_s_0p25"] is None


def test_group_theory():
    base, two = ps_gauge()
    np.testing.assert_allclose(base, [-7/3, 11/6, 17/2])
    np.testing.assert_allclose(two[2], [1245/2, 93/2, 515/2])
    shift = vl_shift("triplet0", 10)
    assert SM_B[2]+shift[0][2] == pytest.approx(-1/3)
    assert SM_B[2]+vl_shift("triplet0", 11)[0][2] == pytest.approx(1/3)


@pytest.mark.parametrize("mu", [1e3,1e5,1e7,1e9,1e11,1e13,1e15,1e17])
def test_species_integer_ceiling_and_strict_boundary(mu):
    n = species_cap(mu, 293, 1)
    bound = (ANNIHILATION_ANCHOR/Fraction(str(mu)))**2*292
    assert 293+n < bound <= 294+n
    assert species(294) < species(292)


def test_live_gate_scores_inherited_vectors_and_refuses_unmatched_architectures():
    live = json.loads((HERE/"results.json").read_text())["D3"]
    assert all(row["admissible"] for model in live["controls_inherited_not_matched_to_A_D"].values()
               for row in model.values())
    for row in live["unmatched_architectures"].values():
        assert not row["matching_supplied"]
        assert row["gate_status_for_scale_only_request"] == "FAIL_CLOSED_INVALID"
        assert "missing_required_key:c_hpsi" in row["validation_errors"]
