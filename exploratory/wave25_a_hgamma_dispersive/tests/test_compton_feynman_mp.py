"""A3b G0b prep (D42): multiprecision engine derived from the float engine by declared substitutions only."""
import mpmath as mp
import numpy as np
import pytest

import compton_feynman as C
import compton_feynman_mp as M


def _items(mod, f):
    a, b = (f("0.4"), f("0.3")), (f("1.1"), f("0.2"))
    k1, k2 = mod.mom(f("1"), *a), mod.mom(f("1"), *b)
    return [("g", k1, mod.pol_vec(*a, 1)), ("g", -k2, np.conj(mod.pol_vec(*b, 1))), ("h", k2 - k1, np.eye(4))]


def test_mp_vertex_matches_float_and_carries_digits():
    E, text = M.build()
    assert "dtype=complex" not in text and "math." not in text and "np.linalg.solve" not in text
    old = mp.mp.dps
    try:
        mp.mp.dps = 40
        vm = E.vertex(_items(E, mp.mpf))
        mp.mp.dps = 60
        vm60 = E.vertex(_items(E, mp.mpf))
    finally:
        mp.mp.dps = old
    vf = C.vertex(_items(C, float))
    assert abs(complex(vm) - vf) < 1e-13
    assert abs(vm60 - vm) < mp.mpf(10) ** -35  # consistency only; cannot detect a binary64 leak (@helix #1982)


def _vertex_theta(E, th):
    f = mp.mpf
    a, b = (th, f("0.3")), (f("1.1"), f("0.2"))
    k1, k2 = E.mom(f(1), *a), E.mom(f(1), *b)
    return E.vertex([("g", k1, E.pol_vec(*a, 1)), ("g", -k2, np.conj(E.pol_vec(*b, 1))), ("h", k2 - k1, np.eye(4))])


def test_no_binary64_leak_tiny_perturbation():
    """@helix #1982: a 1e-30 shift at dps 60 must move the vertex by delta * derivative; a float leak gives 0."""
    E, _ = M.build()
    old = mp.mp.dps
    try:
        mp.mp.dps = 60
        th, d, h = mp.mpf("0.4"), mp.mpf(10) ** -30, mp.mpf(10) ** -15
        v0 = _vertex_theta(E, th)
        dv = _vertex_theta(E, th + d) - v0
        deriv = (_vertex_theta(E, th + h) - _vertex_theta(E, th - h)) / (2 * h)
        assert dv != 0
        assert abs(dv / (d * deriv) - 1) < mp.mpf(10) ** -20
    finally:
        mp.mp.dps = old


def test_missing_anchor_is_refused(monkeypatch):
    monkeypatch.setattr(M, "SUBS", M.SUBS + [("this text is not in the engine", "x")])
    with pytest.raises(ValueError):
        M.build()


def test_fast_path_elastic_closed_form_30_digits():
    E, _ = M.build()
    old = mp.mp.dps
    try:
        mp.mp.dps = 30
        en, th = mp.mpf("0.7"), mp.mpf("1.2")
        a = E.amplitude(en, th, mp.mpf(0), ("g", "h", "g", "h"), (1, 2, 1, 2))
        s, t = 4 * en ** 2, -2 * en ** 2 * (1 - mp.cos(th))
        assert abs(a - s * s / -t) < mp.mpf(10) ** -27
    finally:
        mp.mp.dps = old


def test_sparse_nilmul_matches_dense():
    E, _ = M.build()
    E.set_nb(3)
    a = np.array([mp.mpf(k + 1) * (1 if k % 3 else 0) for k in range(8)], dtype=object)
    b = np.array([mp.mpc(k, 1 - k) for k in range(8)], dtype=object)
    dense = np.einsum("i,j,ijk->k", a, b, E.S)
    assert all(abs(x - y) == 0 for x, y in zip(E.nilmul(a, b), dense))
    A = np.array([[a, b], [b, a]], dtype=object)
    assert all(abs(x - y) == 0 for x, y in zip(E.nm("ab,bc->ac", A, A).ravel(),
                                                np.einsum("abX,bcY,XYZ->acZ", A, A, E.S).ravel()))


def test_leak_detector_catches_a_float_cast():
    """Mutation: casting theta to binary64 inside the momentum makes the 1e-30 response vanish or go wrong."""
    E, _ = M.build()
    real_mom = E.mom
    E.mom = lambda en, th, ph: real_mom(en, mp.mpf(float(th)), ph)
    old = mp.mp.dps
    try:
        mp.mp.dps = 60
        th, d, h = mp.mpf("0.4"), mp.mpf(10) ** -30, mp.mpf(10) ** -15
        dv = _vertex_theta(E, th + d) - _vertex_theta(E, th)
        deriv = (_vertex_theta(E, th + h) - _vertex_theta(E, th - h)) / (2 * h)
        assert dv == 0 or abs(dv / (d * deriv) - 1) > mp.mpf(10) ** -20
    finally:
        mp.mp.dps = old
        E.mom = real_mom


def test_constants_binary_exact():
    """@helix #2002: the 1e-30 probe cannot see a theta-independent binary64 factor, so every float constant and
    float literal in the substituted engine must be a short dyadic rational (exactly representable)."""
    import re
    from fractions import Fraction

    E, text = M.build()
    consts = [E.KAPPA, E.S_EH, E.XI, E.BETA] + [float(x) for x in E.ETA.ravel()]
    # sweep() holds only G0a sample points (E, theta, phi), never constants of the amplitude path; drop its body
    i = text.index("def sweep(")
    j = text.find("\ndef ", i + 1)
    path_text = text[:i] + (text[j:] if j >= 0 else "")
    lits = [float(x) for x in re.findall(r"(?<![\w.])(\d+\.\d+(?:e-?\d+)?)", path_text)]
    assert lits, "literal scan found nothing"
    for x in consts + lits:
        if isinstance(x, mp.mpf):  # D51: KAPPA, XI, BETA are mp; read the exact binary value
            man, exp = x.man_exp
            f = Fraction(int(man)) * Fraction(2) ** int(exp)
        else:
            f = Fraction(x)
        assert f.denominator & (f.denominator - 1) == 0 and f.denominator <= 2 ** 4, x
        assert abs(f.numerator) <= 2 ** 10, x
    assert "math." not in text and "float(" not in text  # no binary64 transcendental or cast survives


def test_constants_check_mutation():
    from fractions import Fraction
    bad = 0.1  # e.g. a coupling typed as a decimal
    f = Fraction(bad)
    assert not (f.denominator & (f.denominator - 1) == 0 and f.denominator <= 2 ** 4)


INJECTIONS = ["1e-1", ".1", "1. / 10", "(1 / 10)", "np.sqrt(2)", "np.pi / np.pi", "0.1", "float(2)", "math.pi"]


def test_ast_audit_clean_and_catches_injections():
    """@helix #2054: the scan itself is mutation-tested on the real build() text, one injection at a time."""
    _, text = M.build()
    assert M.audit_constants(text) == []
    anchor = "Ci = -1j * (KAPPA / 2)"
    assert text.count(anchor) == 1
    for inj in INJECTIONS:
        bad = text.replace(anchor, f"Ci = -1j * ({inj}) * (KAPPA / 2)")
        assert M.audit_constants(bad), inj
    ok = text.replace(anchor, "Ci = -1j * (2.5E-1 * 4) * (KAPPA / 2)")  # dyadic literal stays allowed
    assert M.audit_constants(ok) == []


HELIX_2115 = ["KAPPA / 3", "KAPPA ** 0.5", "2 ** 0.5", "pow(KAPPA, 0.5)", "KAPPA / (1 + 2)",
              '__import__("cmath").sqrt(2)', "numpy.sqrt(2)"]


def test_constants_are_mp_and_helix_2115_forms_closed():
    """@helix #2115 (D51): each of the 7 forms is either refused by the AST audit or, with KAPPA = mp.mpf(2), evaluates
    exactly in mp (checked against the exact value at dps 60, where a binary64 fold would miss by ~1e-17)."""
    mod, text = M.build()
    assert all(isinstance(getattr(mod, k), mp.mpf) for k in ("KAPPA", "XI", "BETA"))
    anchor = "Ci = -1j * (KAPPA / 2)"
    caught, exact_ok = [], []
    for inj in HELIX_2115:
        if M.audit_constants(text.replace(anchor, f"Ci = -1j * ({inj}) * (KAPPA / 2)")):
            caught.append(inj)
            continue
        with mp.workdps(60):
            ns = {"KAPPA": mod.KAPPA, "mp": mp}
            val = eval(inj, ns)  # noqa: S307 - fixed test strings only
            exact = mp.mpf(2) / 3  # both non-refused forms equal 2/3
            assert isinstance(val, mp.mpf) and abs(val - exact) < mp.mpf(10) ** -55, inj
        exact_ok.append(inj)
    assert sorted(caught + exact_ok) == sorted(HELIX_2115)
    assert set(exact_ok) == {"KAPPA / 3", "KAPPA / (1 + 2)"}


def test_float_constant_mutation_would_leak():
    """Control: with the D51 SUBS removed, KAPPA / 3 folds in binary64 (the gap #2115 reported)."""
    with mp.workdps(60):
        assert abs(mp.mpf(2.0 / 3) - mp.mpf(2) / 3) > mp.mpf(10) ** -18


HELIX_2240 = ["ETA[0, 0] / 3", "np.eye(4)[0, 0] / 3", "np.trace(ETA) / 3", 'getattr(np, "sqrt")(2)', "(2).__truediv__(3)",
              "S_EH / 3"]


def test_helix_2240_forms_closed_and_scope():
    """D53: ETA, S_EH and the identity basis are mp; each #2240/#2247 form is refused or exact at dps 60. sum([1.0]) / 3
    still passes the scan and folds in binary64: the static audit is one leg, not a proof (scope, @helix #2240)."""
    mod, text = M.build()
    assert all(isinstance(x, mp.mpf) for x in list(mod.ETA.ravel()) + [mod.S_EH] + [v for b in mod.VB for v in b])
    anchor = "Ci = -1j * (KAPPA / 2)"
    exact = {"ETA[0, 0] / 3": (1, 3), "np.trace(ETA) / 3": (-2, 3), "S_EH / 3": (-1, 3)}
    refused = []
    for inj in HELIX_2240:
        if M.audit_constants(text.replace(anchor, f"Ci = -1j * ({inj}) * (KAPPA / 2)")):
            refused.append(inj)
            continue
        with mp.workdps(60):
            val = eval(inj, {"ETA": mod.ETA, "S_EH": mod.S_EH, "np": mod.np})  # noqa: S307 - fixed test strings
            num, den = exact[inj]
            assert isinstance(val, mp.mpf) and abs(val - mp.mpf(num) / den) < mp.mpf(10) ** -55, inj
    assert sorted(refused) == sorted(['np.eye(4)[0, 0] / 3', 'getattr(np, "sqrt")(2)', "(2).__truediv__(3)"])
    assert M.audit_constants(text.replace(anchor, "Ci = -1j * (KAPPA ** (-1)) * (KAPPA / 2)")) == []
    # documented incompleteness: passes the scan, so the anchors / theta-probe must carry the guarantee
    assert M.audit_constants(text.replace(anchor, "Ci = -1j * (sum([1.0]) / 3) * (KAPPA / 2)")) == []
