import glob
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import p5_a6_engine  # noqa: E402


@pytest.fixture(autouse=True)
def no_bytecode():
    yield
    for d in glob.glob(os.path.join(HERE, "**", "__pycache__"), recursive=True):
        shutil.rmtree(d, ignore_errors=True)


def load(name):
    def bad(x):
        raise ValueError(x)
    with open(os.path.join(HERE, name)) as fh:
        return json.loads(fh.read(), parse_constant=bad)


@pytest.fixture(scope="module")
def baseline():
    return p5_a6_engine.run()


def test_conventions_committed():
    c = load("p5_conventions_results.json")
    assert c["vector_Omega_equals_s_R_s"] == "-1" and c["spinor_Omega_equals_c_gamma_gamma_R_c"] == "-1/4"
    assert c["lichnerowicz_half_gg_Omega_equals_minus_R_over_4"] and c["Omega_grav_equals_minus_half_T_R_both"]
    assert c["uniform_rule_E_grav_spinor_is_minus_R_over_4"] and c["uniform_rule_E_grav_vector_is_minus_2_Ric"]
    assert c["uniform_rule_E_grav_vector_is_minus_Ric"] is False
    assert c["uniform_rule_E_F_spinor_is_half_gamma_gamma_F"] and c["uniform_rule_E_F_vector_is_2F"]
    assert c["tr_T_ab_zero"] and c["sphere_S2_R"] == "2"


def test_conventions_recompute_matches_committed():
    import p5_conventions
    assert p5_conventions.run() == load("p5_conventions_results.json")


def test_engine_reproduces_committed_and_claim(baseline):
    assert baseline == load("p5_a6_results.json")
    assert all(baseline["w_matches_claim"].values()) and all(baseline["dirac_matches_drummond_hathrell"].values())
    assert baseline["susy_weyl_N1_N2_N4_zero"] and baseline["xi_H_only_in_RF2"]


def test_independent_seed_same_numbers(baseline):
    other = p5_a6_engine.run(seed=7, nsamp=5)
    assert other["L_alpha_over_pi_m2"] == baseline["L_alpha_over_pi_m2"]


@pytest.mark.parametrize("kw", [{"flip_vector_EF": -1}, {"s_override": 1}])
def test_mutations_break_w_or_susy(kw):
    m = p5_a6_engine.run(nsamp=4, **kw)
    assert not all(m["w_matches_claim"].values()) and not m["susy_weyl_N1_N2_N4_zero"]
