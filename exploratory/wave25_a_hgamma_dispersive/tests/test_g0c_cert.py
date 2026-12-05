"""D59: exact slice-rank certificate for the G0c contact basis, with mutations."""
import os
import sys

import pytest
import sympy as sp

import contact_basis_cert as C
import strict_json

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g0c_cert as G  # noqa: E402


def test_certificate_passes_and_matches_disk():
    d = G.build()
    assert d["certificate"] == "PASS" and d["exact"]["total"] == 6
    with open(os.path.join(HERE, "results", "a3b_g0c_cert.json")) as f:
        assert strict_json.load(f) == strict_json.loads(strict_json.dumps(d))


def test_slice_momentum_mutation_detected(monkeypatch):
    bad = list(C.LT)
    bad[3] = (C.x / (C.x - C.y), C.z / (C.x - C.y))  # sign flip on lt4[0]
    monkeypatch.setattr(C, "LT", bad)
    assert C.momentum_residual() != [[0, 0], [0, 0]]


def test_bose_symmetrization_matters():
    r_sym, _ = C.sector_rank((-1, -1, -2, -2))
    r_raw, _ = C.sector_rank((-1, -1, -2, -2), bose=False)
    assert (r_sym, r_raw) == (2, 3)


def test_rank_detects_a_planted_independent_function():
    hm = (-1, -1, -2, -2)
    exprs = [sum(C.mono_on_slice(m, p) for p in C.CB.bose_perms(hm)) for m in C.CB.monomials(hm)]
    rows, ok = C.poly_rows(exprs + [C.x ** 3 * C.z])  # not a combination of the sector's functions
    assert ok and C.exact_rank(rows) == C.exact_rank(rows[:-1]) + 1


def test_non_polynomial_flagged():
    _, ok = C.poly_rows([1 / (C.x - C.y) ** (C.K + 1)])
    assert ok is False


def test_operator_span_recomputed_live():
    """@quartz #2906: the certificate reads operator_span_rank from results/a3b_g0c.json; recompute it live here so the
    certificate test is self-contained (exact Gaussian-rational rank on the G0c points)."""
    live = C.CB.build()
    assert live["operator_span_rank"] == 6 == live["total_basis_dimension"]
    assert {k: v["basis_rank"] for k, v in live["sectors"].items()} == C.certify()["sectors"]
