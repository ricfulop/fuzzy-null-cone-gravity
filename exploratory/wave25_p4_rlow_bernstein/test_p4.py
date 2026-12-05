"""Fast tests for P4 (the full ladder is run by run_p4.py). Floats appear only as test diagnostics.

Run: python3 -B -m pytest -p no:cacheprovider -W error -q test_p4.py
"""
import pathlib
import shutil
import sys
from fractions import Fraction as F

import numpy as np
import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p4_core as core  # noqa: E402

C1_LADDER_TEST = (F(280033, 10000), F(29))


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)


def test_certifier_selftest_C5():
    assert core.certify_positive([F(1), F(1)])["verdict"] == "CERTIFIED"
    neg = [F(1, 2), F(-1)]
    assert core.certify_positive(neg)["verdict"] != "CERTIFIED"
    w = core.negative_witness(neg)
    assert w is not None and F(1, 2) < w <= 1
    assert core.exact_value(neg, w) < 0


def test_pi_identity_exact_for_small_even_l():
    for l in (0, 2, 4, 6, 8, 10):
        c = [core.pochhammer(-l, k) * core.pochhammer(l + 1, k) // core.math.factorial(k) ** 2
             for k in range(l + 1)]
        N = c + [0, 0]                  # padded, as in p4_core.pi_coeffs
        N[1] -= 1                       # P_l(1-2s) - s
        pi = core.pi_coeffs(l)
        prod = [F(0)] * (len(pi) + 1)   # (1-s) * Pi(s)
        for k, p in enumerate(pi):
            prod[k] += p
            prod[k + 1] -= p
        for k in range(max(len(N), len(prod))):
            nk = N[k] if k < len(N) else 0
            pk = prod[k] if k < len(prod) else 0
            assert pk == nk, (l, k)


def test_legendre_hypergeometric_exact_at_one_third():
    s = F(1, 3)
    z = 1 - 2 * s
    for l in range(0, 11, 2):
        p_prev, p_cur = F(1), z
        if l == 0:
            p_l = p_prev
        else:
            for n in range(1, l):
                p_prev, p_cur = p_cur, ((2 * n + 1) * z * p_cur - n * p_prev) / (n + 1)
            p_l = p_cur
        hyp = sum((F(core.pochhammer(-l, k) * core.pochhammer(l + 1, k), core.math.factorial(k) ** 2)
                   * s ** k for k in range(l + 1)), F(0))
        assert hyp == p_l, l


@pytest.mark.parametrize("c1", list(core.LADDER) + [F(279, 10)])
def test_normalization_and_moments(c1):
    phi = core.phi_coeffs(c1)
    assert core.moment(phi, 0) == 1           # (3.42)
    assert core.moment(phi, 2) == 0           # beta decoupling (3.42)


def test_Q1_l2_is_one_exactly():
    for c1 in C1_LADDER_TEST:
        assert core.Q1_coeffs(2, c1) == [F(1), F(0)]


def _quad_nodes():
    t, w = np.polynomial.legendre.leggauss(400)
    return (t + 1) / 2, w / 2


def test_Q1_matches_quadrature_diagnostic():
    c1 = F(280033, 10000)
    x = F(1, 2)
    p, w = _quad_nodes()
    phi = core.phi_coeffs(c1)
    phi_f = np.array([float(sum(phi[n] * pp ** n for n in range(len(phi)))) for pp in p])
    s = p * p * float(x)
    pi = core.pi_coeffs(4)
    Pi = sum(pi[k] * s ** k for k in range(len(pi)))
    quad = float(np.sum(w * phi_f * Pi))
    exact = float(core.exact_value(core.Q1_coeffs(4, c1), x))
    assert abs(quad - exact) < 1e-10


@pytest.mark.parametrize("l", [2, 3])
def test_Q2_bracket_matches_quadrature_diagnostic(l):
    c1 = F(280033, 10000)
    p, w = _quad_nodes()
    phi = core.phi_coeffs(c1)
    phi_f = np.array([float(sum(phi[n] * pp ** n for n in range(len(phi)))) for pp in p])
    f = core.f_coeffs(l)
    lower, upper, psi = core.Q2_bounds(l, c1)
    for x in (F(3, 10), F(9, 10)):
        s = p * p * float(x)
        Fl = sum(float(f[k]) * s ** k for k in range(len(f)))
        Q2 = float(np.sum(w * phi_f * (Fl + s / (1 + s))))
        lo = float(core.exact_value(lower, x))
        hi = float(core.exact_value(upper, x))
        assert lo - 1e-10 <= Q2 <= hi + 1e-10, (l, float(x))


def test_remainder_constant_psi_is_positive_and_small():
    _, _, psi = core.Q2_bounds(2, F(280033, 10000))
    assert 0 < psi < F(1, 10 ** 6)


@pytest.mark.parametrize("l", [0, 2, 4])
def test_small_Q1_are_certified(l):
    assert core.verdict_for("Q1", l, F(280033, 10000))["verdict"] == "CERTIFIED"


def test_small_Q2_l2_certified_at_binding_c1():
    assert core.verdict_for("Q2", 2, F(280033, 10000))["verdict"] == "CERTIFIED"


def test_progress_lines_are_tagged_json(capsys):
    import json as _json

    import run_p4
    rec = {"functional": "Q1", "l": 4, "c1": "280033/10000", "verdict": "CERTIFIED", "seconds": 0.1}
    run_p4.emit("ladder", 1500, rec)
    lines = capsys.readouterr().out.strip().splitlines()
    assert len(lines) == 2
    TAG = "::" + "".join(chr(c) for c in (111, 114, 120)) + ":: "
    assert run_p4.PROGRESS_TAG == TAG
    assert all(line.startswith(TAG) for line in lines)
    step = _json.loads(lines[0][len(TAG):])
    assert step["phase"] == "ladder" and step["step"] == run_p4._EMITTED["ladder"]
    assert step["of"] == 1500 and step["unit"] == "polynomials"
    assert step["m"]["certified_share"] == round(run_p4._CERT["ladder"] / run_p4._EMITTED["ladder"], 4)
    row = _json.loads(lines[1][len(TAG):])
    assert row["row"] == "ladder" and row["m"]["certified"] == 1 and row["m"]["l"] == 4
