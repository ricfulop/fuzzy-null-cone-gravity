"""D98: A3b G2 preflight record and its derivation checks (frozen HMRV Example-1 Lambda1 on the Compton kernels)."""
import hashlib
import os
import sys

import pytest
import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g2_preflight as G  # noqa: E402
import strict_json  # noqa: E402

RECORD = os.path.join(HERE, "results", "a3b_g2_preflight.json")
RECORD_SHA256 = "f87feec4a7cd337e48b282997fe7bd0561466d89398c86f5c7dde2c97d344039"


def _record():
    with open(RECORD, "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == RECORD_SHA256
    return strict_json.loads(raw.decode())


def regrade(d):
    """Recompute the preflight label from the record's exact strings, never from its booleans."""
    enc = d["negative_enclosures"]
    ladder_neg = all(sp.Rational(v) < 0 for v in enc["J5_m1_alpha0"]["values"].values())
    ladder_full = sorted(enc["J5_m1_alpha0"]["values"]) == sorted(G.LADDER) == sorted(d["ladder"])
    corners = enc["J5_m101_100_alpha_family"]["corners"]
    keys = {f"{c}|{A}" for c in (G.LADDER[0], G.LADDER[-1]) for A in (0, 1)}  # exact corner keys (#9707)
    corners_neg = set(corners) == keys and all(sp.Rational(v) < 0 for v in corners.values())
    bilinear = enc["J5_m101_100_alpha_family"]["bilinear_degrees"] == [1, 1]
    rows = d["kernel_residue_rows"]
    kern = (len(rows) == 10 and all(r["contribution_equals_minus_kernel"] is True for r in rows)
            and {r["lambda"] for r in rows} == {-1, 3})
    ns = {n: sp.Symbol(n) for n in ("a", "t", "beta")}
    low = sp.simplify(sp.sympify(d["low_side_K_a"], locals=ns) - sp.sympify("1/t + 4*a*beta**2", locals=ns)) == 0
    frozen = d["phi_norm"] == "1" and d["phi_p2_moment"] == "0"
    ok = ladder_neg and ladder_full and corners_neg and bilinear and kern and low and frozen
    return "NEGATIVE_ENCLOSURE_AT_EVERY_LADDER_VALUE" if ok else "NO_NEGATIVE_ENCLOSURE"


def test_record_pinned_and_regrades():
    d = _record()
    assert d["preflight_label"] == regrade(d) == "NEGATIVE_ENCLOSURE_AT_EVERY_LADDER_VALUE"
    assert d["control_matches_G0d"] is True and d["control_sign_change"] is True
    assert sp.sympify(d["control_large_b_coefficient"]) == sp.Rational(75, 8) * (sp.Symbol("c1") - 28)


@pytest.mark.parametrize("mut", ["positive_corner", "drop_corner", "renamed_corner", "row_false", "low_side",
                                 "ladder_value", "phi_norm"])
def test_record_tamper_regrades_negative(mut):
    d = _record()
    if mut == "positive_corner":
        d["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"]["30|1"] = "1/1000"
    elif mut == "drop_corner":
        d["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"].pop("30|1")
    elif mut == "renamed_corner":
        cs = d["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"]
        cs["29|1"] = cs.pop("30|1")
    elif mut == "row_false":
        d["kernel_residue_rows"][7]["contribution_equals_minus_kernel"] = False
    elif mut == "low_side":
        d["low_side_K_a"] = "1/t - 4*a*beta**2"
    elif mut == "ladder_value":
        d["negative_enclosures"]["J5_m1_alpha0"]["values"]["30"] = "61/572"
    else:
        d["phi_norm"] = "2"
    assert regrade(d) == "NO_NEGATIVE_ENCLOSURE"


def test_live_exact_values_match_record():
    d = _record()
    L5 = sp.factor(G.lam1(G.kernel(3, 5, 1, -G.p ** 2, 0)))
    assert str(L5) == d["negative_enclosures"]["J5_m1_alpha0"]["Lambda1"] == "(11*c1 - 452)/1144"
    assert sp.solve(L5, G.c1)[0] == sp.Rational(452, 11)
    Lw = sp.expand(G.lam1(G.kernel(3, 5, sp.Rational(101, 100), -G.p ** 2, G.al * (1 - G.p ** 2))))
    assert str(Lw.subs({G.c1: 30, G.al: 1})) == d["negative_enclosures"]["J5_m101_100_alpha_family"]["corners"]["30|1"]


@pytest.mark.parametrize("lam,J", [(-1, 2), (3, 5)])
def test_live_residue_kernel(lam, J):
    assert sp.simplify(G.heavy_contribution(lam, J) + G.kernel(lam, J, G.m, G.t, G.a)) == 0


@pytest.mark.parametrize("lam,J", [(-1, 2), (3, 5)])
def test_mutant_prefactor_sign_flips_kernel(lam, J):
    """P = -s^3 u (P_JW > 0) would make every heavy contribution positive: caught."""
    bad = G.heavy_contribution(lam, J, P=lambda ss, tt: -G.prefactor(ss, tt))
    assert sp.simplify(bad + G.kernel(lam, J, G.m, G.t, G.a)) != 0
    assert sp.simplify(bad - G.kernel(lam, J, G.m, G.t, G.a)) == 0


def test_mutant_ucut_weight_sign():
    """The u-cut weight m^2 + t - a with a's sign flipped is not what the residue gives."""
    bad = (G.m ** 2 + G.t + G.a) * sp.jacobi(2, 0, 6, 1 + 2 * G.t / G.m ** 2) / G.m ** 8
    assert sp.simplify(G.heavy_contribution(3, 5) + bad) != 0


def test_mutant_raised_ladder_is_not_negative():
    """c1 = 42 (above 452/11) makes the J = 5, m = M value positive: the enclosure is ladder-specific."""
    L5 = G.lam1(G.kernel(3, 5, 1, -G.p ** 2, 0))
    assert L5.subs(G.c1, 42) > 0 and L5.subs(G.c1, 30) < 0


def test_mutant_phi_coefficient_breaks_decoupling():
    phi_bad = (1 - G.p) ** 3 * (G.c1 * G.p + (2100 - 50 * G.c1) / sp.Integer(8) * G.p ** 2
                                + 63 * (G.c1 - 60) / sp.Integer(8) * G.p ** 3)
    assert sp.simplify(sp.integrate(sp.expand(phi_bad * G.p ** 2), (G.p, 0, 1))) != 0
    assert sp.simplify(G.lam1(G.p ** 2)) == 0
