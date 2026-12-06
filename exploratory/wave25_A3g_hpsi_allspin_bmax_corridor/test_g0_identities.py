"""Unit G0 verification tests for Wave 25 Lane A3g."""
from __future__ import annotations

import json
import pathlib

import sympy as sp

import a3g_g0_identities as g0_mod
from verdict import grade_g0_identities

HERE = pathlib.Path(__file__).resolve().parent
G0_JSON = HERE / "results" / "g0_identities.json"


def test_g0_serialized_and_regraded_pass():
    d = json.loads(G0_JSON.read_text(encoding="utf-8"))
    assert d["grade"] == "VERIFIED_PASS"
    assert d["convex_jacobi_to_legendre_beta3"]["all_exact"] is True
    assert d["convex_jacobi_to_legendre_beta5"]["all_exact"] is True
    assert d["convex_jacobi_to_legendre_beta3"]["e_r_strictly_lt_beta_over_2_all_k_ge_0"] is True
    assert d["convex_jacobi_to_legendre_beta5"]["e_r_strictly_lt_beta_over_2_all_k_ge_0"] is True
    assert d["convex_jacobi_to_legendre_beta3"]["seam_k55_weights"] == ["29/226", "87/230", "42/113", "14/115"]
    assert d["overall_max_rel_err"] < 1e-35
    assert d["abel_and_mehler_fubini"]["mutations_killed"] == 4
    regraded = grade_g0_identities(
        beta3_convex_exact=d["convex_jacobi_to_legendre_beta3"]["all_exact"],
        beta5_convex_exact=d["convex_jacobi_to_legendre_beta5"]["all_exact"],
        mehler_fubini_max_rel_err=d["overall_max_rel_err"],
        mutations_killed=d["abel_and_mehler_fubini"]["mutations_killed"],
    )
    assert regraded == "VERIFIED_PASS"


def test_g0_live_symbolic_convex_weights_and_positivity():
    k = sp.Symbol("k", integer=True, nonnegative=True)
    for beta in (3, 5):
        w = g0_mod.symbolic_jacobi_to_legendre_weights(beta)
        assert len(w) == beta + 1
        assert sp.simplify(sum(w.values()) - 1) == 0
        for r, expr in w.items():
            num, den = sp.fraction(sp.together(expr))
            nc = [int(c) for c in sp.Poly(sp.expand(num), k).all_coeffs()]
            dc = [int(c) for c in sp.Poly(sp.expand(den), k).all_coeffs()]
            assert all(c >= 0 for c in nc) and nc[-1] > 0
            assert all(c >= 0 for c in dc) and dc[-1] > 0
