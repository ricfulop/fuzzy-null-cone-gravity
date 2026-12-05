"""A1b-3: heat-kernel rederivation of the Drummond-Hathrell coefficients (exact arithmetic)."""
import copy
import json
import os
import random
from fractions import Fraction as Fr

import pytest

import heat_kernel_dh as H
import reproduce
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")


@pytest.fixture(scope="module")
def built():
    return H.build()


def test_geometry_gates():
    g = H.gammas()
    assert H.check_clifford(g)
    R = H.curvature(random.Random(3))
    assert H.curvature_symmetries_ok(R)
    assert H.scalar(H.curvature(random.Random(5), pairs=0)) == 0
    # Lichnerowicz and gamma covariant constancy each pick s = +1 and reject s = -1
    assert H.lichnerowicz_residual(R, g, 1) == H._zero() != H.lichnerowicz_residual(R, g, -1)
    assert H.gamma_constancy_residual(R, g, 1) == H._zero() != H.gamma_constancy_residual(R, g, -1)
    assert H.fixed_spin_sign(R, g) == 1


def test_pair_bianchi_identity_used_in_reduction():
    # R_{acbd} F_ab F_cd = Q/2 (used to reduce X1)
    rng = random.Random(9)
    for _ in range(4):
        R, F = H.curvature(rng), H.field(rng)
        r = range(4)
        lhs = sum(R[a][c][b][d] * F[a][b] * F[c][d] for a in r for b in r for c in r for d in r)
        assert 2 * lhs == H.invariants(R, F)["Q"]


def test_headline_dh_reproduced(built):
    assert built["fit_residuals_zero"]
    assert built["dirac"] == {"RFF": "-1/144", "P": "13/360", "Q": "-1/360", "J2": "-1/30"}
    assert set(built["dirac_over_DH80_signed"].values()) == {"-1"}
    assert built["scalar_minimal"]["Q"] == "1/720"
    assert built["dirac_over_scalar_Q"] == "-2"
    assert built["scalar_conformal_xi_1_6"]["RFF"] == "0"  # conformal coupling kills R F^2
    assert built["hmrv_M_eq_2m_over_heat_kernel_Q_abs"] == "1/2"


def test_a4_normalisation_calibration(built):
    # QED screening log: Gamma_E ~ (e^2/48 pi^2) F^2 log = (1/3) e^2/(16 pi^2); scalar QED 1/4 of that
    a4 = built["a4_F2_log_coefficient_e2_over_16pi2"]
    assert (a4["dirac"], a4["scalar"], a4["dirac_over_scalar"]) == ("1/3", "1/12", "4")


def test_mutation_riemann_sign_detected(monkeypatch):
    monkeypatch.setattr(H, "R_V_SIGN", 1)
    d, _ = H.effective_lagrangian("dirac")
    assert d["Q"] != Fr(-1, 360)


def test_mutation_spin_sign_detected():
    d, _ = H.effective_lagrangian("dirac", s=-1)
    assert d["Q"] != Fr(-1, 360) and d["RFF"] == Fr(-1, 144)


def test_mutation_reduction_detected(monkeypatch):
    monkeypatch.setattr(H, "X1_REDUCED", {"RFF": 0, "P": 2, "Q": 1, "J2": 2})
    d, _ = H.effective_lagrangian("dirac")
    assert {b: d[b] / H.DH_DIRAC[b] for b in H.BASIS} != {b: Fr(-1) for b in H.BASIS}


def test_serialized_and_tamper(built):
    with open(RESULT) as f:
        data = strict_json.load(f)
    fresh = strict_json.loads(json.dumps(built, sort_keys=True))
    assert data["a1b3_heat_kernel_dh"] == fresh
    bad = copy.deepcopy(data)
    bad["a1b3_heat_kernel_dh"]["dirac"]["Q"] = "-1/720"
    assert bad["a1b3_heat_kernel_dh"] != fresh
