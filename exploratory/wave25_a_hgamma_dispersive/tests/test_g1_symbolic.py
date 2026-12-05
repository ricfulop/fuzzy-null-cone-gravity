"""A3b G1-m2 (@xenon #3122, D80): the n = 5 / n = 6 sample checks of g1_prefactor_check and g1_crossing_map upgraded to
exact symbolic identities in Q(s, t, u), with no sampled points.

Prefactor: Pbar swaps angle <-> square on the same pair, so each factor of P Pbar is (<ij>[ij])^p = (-s_ij)^p (s_ij =
<ij>[ji]); massless 4-point momentum conservation gives s_ij = s_kl for complementary pairs, proved below on a generic
rational spinor parametrization. Crossing: each signed D30 form f obeys f(s, t, u) = g(u, t, s) as rational functions.
"""
import os
import sys

import pytest
import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_crossing_map as X  # noqa: E402
import g1_prefactor_check as G  # noqa: E402

S, T, U = sp.symbols("s t u")
PAIR = {frozenset((1, 2)): S, frozenset((3, 4)): S, frozenset((1, 3)): T, frozenset((2, 4)): T,
        frozenset((1, 4)): U, frozenset((2, 3)): U}


def _ang(x, y):
    return x[0] * y[1] - x[1] * y[0]


def generic_on_shell():
    """lam_1..4, lt_1, lt_2 free symbols; lt_3, lt_4 solved from sum_i lam_i lt_i = 0 (contract with <4| and <3|)."""
    lam = [sp.symbols("a%d_0:2" % i) for i in range(1, 5)]
    lt = [sp.symbols("b%d_0:2" % i) for i in range(1, 3)]
    l3 = [-(_ang(lam[3], lam[0]) * lt[0][k] + _ang(lam[3], lam[1]) * lt[1][k]) / _ang(lam[3], lam[2]) for k in range(2)]
    l4 = [-(_ang(lam[2], lam[0]) * lt[0][k] + _ang(lam[2], lam[1]) * lt[1][k]) / _ang(lam[2], lam[3]) for k in range(2)]
    return lam, lt + [l3, l4]


def test_generic_spinors_conserve_momentum_and_pair_invariants():
    lam, lt = generic_on_shell()
    for k in range(2):
        for m in range(2):
            assert sp.cancel(sum(lam[i][k] * lt[i][m] for i in range(4))) == 0
    sij = lambda i, j: _ang(lam[i - 1], lam[j - 1]) * _ang(lt[j - 1], lt[i - 1])
    for (a, b), (c, d) in (((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))):
        assert sp.cancel(sij(a, b) - sij(c, d)) == 0
    assert sp.cancel(sij(1, 2) + sij(1, 3) + sij(1, 4)) == 0  # s + t + u = 0


def ppbar_symbolic(brs):
    """P Pbar = prod (<ij>[ij])^p = prod (-s_ij)^p, then s_ij -> s, t, u by the pair invariants."""
    return sp.Mul(*[(-PAIR[frozenset((i, j))]) ** p for _, i, j, p in brs])


@pytest.mark.parametrize("name", sorted(G.CLASSES))
def test_prefactor_ppbar_equals_target_identically(name):
    hel, brs, target = G.CLASSES[name]
    assert G.weights(brs) == hel
    assert sp.expand(ppbar_symbolic(brs) - target(S, T, U)) == 0  # ratio +1 for every class, in Q[s, t, u]


def test_bracket_factor_lemma_on_free_spinors():
    """The bracket-to-invariant step: for every ordered pair i != j (CLASSES uses i > j too, e.g. ("s", 4, 1), @swift-pumice
    #4018), <ij>[ij] = -s_ij on free spinors (no on-shell input), and
    g1_prefactor_check.value(swap=True) swaps angle <-> square on the same ordered pair, so P Pbar factorizes into
    (<ij>[ij])^p exactly. Expanding the full degree-40 products on the rational parametrization is avoided (D80)."""
    lam = [sp.symbols("a%d_0:2" % i) for i in range(1, 5)]
    lt = [sp.symbols("b%d_0:2" % i) for i in range(1, 5)]
    used = {(i - 1, j - 1) for _, brs, _ in G.CLASSES.values() for _, i, j, _ in brs}
    pairs = [(i, j) for i in range(4) for j in range(4) if i != j]
    assert used <= set(pairs) and any(i > j for i, j in used)
    for i, j in pairs:
        sij = _ang(lam[i], lam[j]) * _ang(lt[j], lt[i])
        assert sp.expand(_ang(lam[i], lam[j]) * _ang(lt[i], lt[j]) + sij) == 0


def test_live_value_swap_gives_minus_sij(monkeypatch):
    """D83 (@pumice #4086): bind the live g1_prefactor_check.value() itself, not only the formula. With a symbolic scalar
    initializer, value * value(swap=True) = -s_ij exactly for both bracket types on all 12 ordered pairs (24 cases), so a
    swap-only sign or bracket mutation in value() fails here directly."""
    monkeypatch.setattr(G.CB, "Q", sp.Integer)
    lam = [sp.symbols("a%d_0:2" % i) for i in range(1, 5)]
    lt = [sp.symbols("b%d_0:2" % i) for i in range(1, 5)]
    n = 0
    for i in range(1, 5):
        for j in range(1, 5):
            if i == j:
                continue
            sij = _ang(lam[i - 1], lam[j - 1]) * _ang(lt[j - 1], lt[i - 1])
            for ty in ("a", "s"):
                brs = [(ty, i, j, 1)]
                assert sp.expand(G.value(brs, lam, lt) * G.value(brs, lam, lt, swap=True) + sij) == 0
                n += 1
    assert n == 24


def test_prefactor_symbolic_mutation_fails():
    hel, brs, _ = G.CLASSES["elastic_3"]
    assert sp.expand(ppbar_symbolic(brs) - (S ** 3 * U) ** 2) != 0  # elastic -1 modulus on elastic 3
    bad = [b if b[:3] != ("s", 4, 1) else ("s", 4, 1, 1) for b in G.CLASSES["flip_-1_-3"][1]]
    assert sp.expand(ppbar_symbolic(bad) - G.CLASSES["flip_-1_-3"][2](S, T, U)) != 0


def _crossing_residuals(forms, cross):
    out = []
    for (lam, k), f in forms.items():
        cl = X.canon(cross(lam))
        g = forms.get((cl, k)) or forms.get((X.canon((cl[2], cl[3], cl[0], cl[1])), k))
        out.append(None if g is None else sp.cancel(f(S, T, U) - g(U, T, S)))
    return out


def test_crossing_identities_exact_in_q_stu():
    res = _crossing_residuals(X.FORMS, X.cross_su)
    assert len(res) == 7 and all(r == 0 for r in res)  # free s, t, u: no use of s + t + u = 0


@pytest.mark.parametrize("which", ["no_flip", "wrong_sign"])
def test_crossing_symbolic_mutations_fail(which):
    forms, cross = dict(X.FORMS), X.cross_su
    if which == "no_flip":
        cross = lambda lam: (lam[0], lam[3], lam[2], lam[1])
    else:
        forms[((1, 2, -1, -2), 2)] = lambda s, t, u: -4 * t * (s * s - u * u)
    assert not all(r == 0 for r in _crossing_residuals(forms, cross))
