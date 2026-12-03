"""Exact smoothness certificates for the explicit instance (Task 1), via Singular
Groebner bases (passagemath-singular 10.8.15) over GF(p).

Method.  Y4 and every locus below are defined by integer polynomials.  On every
affine chart U_sigma x U_tau of X5 = P39 x P_F11 (18 x 7 = 126 charts, each
C^5 because all cones are unimodular) we compute a reduced Groebner basis of
(F, dF/dz_1..dF/dz_5) over GF(p).  The basis {1} means V(F) has no singular
point over the algebraic closure of GF(p).  The family over Spec Z_(p) is
projective, so its non-smooth locus is closed with closed image; missing the
closed point it must be empty, and the generic fiber (over Q) is smooth.
The same argument certifies the three genus-10 matter curves (complete
intersections, rank of the 2x3 Jacobian), the gauge surfaces, and the
transversality of the Yukawa intersections (Jacobian determinant with the three
equations).  The two genus-82 curves V(s3, P_H) and V(s9, P_R) are reported as
singular: they are nodal for every F11 instance (see curve_singularities.py).

Run with:  uv run --isolated --no-project --with passagemath-singular python smoothness_check.py
"""
from __future__ import annotations

import json
import sys
import time
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import instance  # noqa: E402
import p39_base as pb  # noqa: E402
import toric_core as tc  # noqa: E402
from sage.all__sagemath_singular import GF, QQ, PolynomialRing, matrix  # noqa: E402

PRIMES = [32003, 1000003]


def base_section_poly(name, R, gens3, cone):
    """s_name in chart cone (x_l = 1 for l not in cone), as polynomial in gens3."""
    out = R(0)
    for m, c in instance.laurent_terms(name):
        ex = instance.cox_exponents(m)
        mon = R(c)
        for g, l in zip(gens3, cone):
            mon *= g ** ex[l - 1]
        out += mon
    return out


def fiber_monomial(name, R, gens2, fcone):
    ex = tc.F11_MONOMIALS[name]
    mon = R(1)
    for g, k in zip(gens2, fcone):
        mon *= g ** ex[k - 1]
    return mon


def check_Y4(p):
    _, fcones = tc.fiber_cones()
    R = PolynomialRing(GF(p), "a,b,c,y,z", order="degrevlex")
    a, b, c, y, z = R.gens()
    bad = []
    n = 0
    for cone in pb.cones():
        S = {s: base_section_poly(s, R, (a, b, c), cone) for s in instance.NAMES}
        for fc in fcones:
            F = sum(S[s] * fiber_monomial(s, R, (y, z), fc) for s in instance.NAMES)
            I = R.ideal([F] + [F.derivative(v) for v in R.gens()])
            gb = I.groebner_basis()
            n += 1
            if not (len(gb) == 1 and gb[0] == 1):
                bad.append((cone, fc))
    return {"prime": p, "charts": n, "singular_charts": len(bad), "smooth": not bad}


def curve_ideal(kind, R, gens, cone):
    S = {s: base_section_poly(s, R, gens, cone) for s in instance.NAMES}
    if kind == "(3,2)_1/6":
        return [S["s3"], S["s9"]]
    if kind == "(3b,1)_-2/3":
        return [S["s5"], S["s9"]]
    if kind == "(1,1)_1":
        return [S["s1"], S["s5"]]
    if kind == "(1,2)_-1/2":
        PH = S["s2"] * S["s5"] ** 2 + S["s1"] * (S["s1"] * S["s9"] - S["s5"] * S["s6"])
        return [S["s3"], PH]
    if kind == "(3b,1)_1/3":
        PR = S["s3"] * S["s5"] ** 2 + S["s6"] * (S["s1"] * S["s6"] - S["s2"] * S["s5"])
        return [S["s9"], PR]
    raise KeyError(kind)


CURVES = ["(3,2)_1/6", "(1,2)_-1/2", "(3b,1)_-2/3", "(3b,1)_1/3", "(1,1)_1"]


def check_curves(p):
    R = PolynomialRing(GF(p), "a,b,c", order="degrevlex")
    gens = R.gens()
    out = {}
    for kind in CURVES:
        bad = 0
        for cone in pb.cones():
            f1, f2 = curve_ideal(kind, R, gens, cone)
            J = matrix(R, [[f.derivative(v) for v in gens] for f in (f1, f2)])
            minors = J.minors(2)
            I = R.ideal([f1, f2] + minors)
            gb = I.groebner_basis()
            if not (len(gb) == 1 and gb[0] == 1):
                bad += 1
        out[kind] = {"smooth": bad == 0, "bad_charts": bad}
    return out


def check_surfaces(p):
    R = PolynomialRing(GF(p), "a,b,c", order="degrevlex")
    gens = R.gens()
    out = {}
    for s in instance.NAMES:
        bad = 0
        for cone in pb.cones():
            f = base_section_poly(s, R, gens, cone)
            gb = R.ideal([f] + [f.derivative(v) for v in gens]).groebner_basis()
            if not (len(gb) == 1 and gb[0] == 1):
                bad += 1
        out[f"V({s})"] = {"smooth": bad == 0, "bad_charts": bad}
    return out


YUKAWA = {
    "Y1": ("s3", "s5", "s9"),
    "Y3": ("s3", "s6", "s9"),
    "Y4": ("s1", "s3", "s5"),
    "Y6": ("s1", "s5", "s9"),
}


def torus_ring(field):
    R = PolynomialRing(field, "a,b,c,w", order="degrevlex")
    return R


def laurent_to_poly(terms, R, shift=1):
    """t^m -> t^{m+shift(1,1,1)} (polynomial); multiplying by a torus unit does not change zero sets in the torus."""
    a, b, c, w = R.gens()
    out = R(0)
    for m, coef in terms:
        e = [x + shift for x in m]
        assert min(e) >= 0
        out += coef * a ** e[0] * b ** e[1] * c ** e[2]
    return out


def sec_terms(name):
    return instance.laurent_terms(name)


def mul_terms(t1, t2):
    out = {}
    for m1, c1 in t1:
        for m2, c2 in t2:
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = out.get(m, 0) + c1 * c2
    return [(m, c) for m, c in out.items() if c]


def add_terms(*ts):
    out = {}
    for t in ts:
        for m, c in t:
            out[m] = out.get(m, 0) + c
    return [(m, c) for m, c in out.items() if c]


def scale_terms(t, k):
    return [(m, k * c) for m, c in t]


def PH_terms():
    s1, s2, s5, s6, s9 = (sec_terms(n) for n in ("s1", "s2", "s5", "s6", "s9"))
    return add_terms(mul_terms(s2, mul_terms(s5, s5)), mul_terms(s1, mul_terms(s1, s9)),
                     scale_terms(mul_terms(s1, mul_terms(s5, s6)), -1))


def PR_terms():
    s1, s2, s3, s5, s6 = (sec_terms(n) for n in ("s1", "s2", "s3", "s5", "s6"))
    return add_terms(mul_terms(s3, mul_terms(s5, s5)), mul_terms(s6, mul_terms(s1, s6)),
                     scale_terms(mul_terms(s2, mul_terms(s5, s6)), -1))


def yukawa_counts(field):
    """Point counts (with and without multiplicity) of the Yukawa loci inside the torus,
    plus transversality.  Torus: (a,b,c) with w*a*b*c = 1."""
    R = torus_ring(field)
    a, b, c, w = R.gens()
    unit = w * a * b * c - 1
    out = {}
    loci = dict(YUKAWA)
    for name, (x, y, z) in loci.items():
        fs = [laurent_to_poly(sec_terms(n), R, shift=1) for n in (x, y, z)]
        I = R.ideal(fs + [unit])
        vd = I.vector_space_dimension()
        J = matrix(R, [[f.derivative(v) for v in (a, b, c)] for f in fs]).det()
        tr = R.ideal(fs + [unit, J]).groebner_basis()
        out[name] = {"points_with_multiplicity": int(vd), "transverse": len(tr) == 1 and tr[0] == 1}
    # Y2 = V(s3, s9, s2 s5 - s1 s6) ; Y5 = V(s9, s5, s6^2) ~ 2 V(s5, s6, s9)
    s3 = laurent_to_poly(sec_terms("s3"), R)
    s9 = laurent_to_poly(sec_terms("s9"), R)
    q = laurent_to_poly(add_terms(mul_terms(sec_terms("s2"), sec_terms("s5")),
                                  scale_terms(mul_terms(sec_terms("s1"), sec_terms("s6")), -1)), R, shift=2)
    I = R.ideal([s3, s9, q, unit])
    J = matrix(R, [[f.derivative(v) for v in (a, b, c)] for f in (s3, s9, q)]).det()
    tr = R.ideal([s3, s9, q, unit, J]).groebner_basis()
    out["Y2"] = {"points_with_multiplicity": int(I.vector_space_dimension()), "transverse": len(tr) == 1 and tr[0] == 1}
    s5 = laurent_to_poly(sec_terms("s5"), R)
    s6 = laurent_to_poly(sec_terms("s6"), R)
    I = R.ideal([s9, s5, s6, unit])
    J = matrix(R, [[f.derivative(v) for v in (a, b, c)] for f in (s9, s5, s6)]).det()
    tr = R.ideal([s9, s5, s6, unit, J]).groebner_basis()
    out["Y5_reduced_V(s5,s6,s9)"] = {"points_with_multiplicity": int(I.vector_space_dimension()),
                                     "transverse": len(tr) == 1 and tr[0] == 1}
    return out


def yukawa_outside_torus(p):
    """Yukawa loci must avoid the toric boundary: check V(three sections, x_l) empty in each chart."""
    R = PolynomialRing(GF(p), "a,b,c", order="degrevlex")
    gens = R.gens()
    bad = []
    triples = list(YUKAWA.values()) + [("s5", "s6", "s9")]
    for cone in pb.cones():
        S = {s: base_section_poly(s, R, gens, cone) for s in instance.NAMES}
        for tri in triples:
            I = R.ideal([S[t] for t in tri] + [gens[0] * gens[1] * gens[2]])
            gb = I.groebner_basis()
            if not (len(gb) == 1 and gb[0] == 1):
                bad.append((cone, tri))
    return {"boundary_hits": len(bad)}


OUT = HERE / "data" / "smoothness_certificates.json"


def _save(key, value, seconds):
    res = json.loads(OUT.read_text()) if OUT.exists() else {}
    res["method"] = __doc__.strip().splitlines()[0]
    res["software"] = "passagemath-singular 10.8.15 (Singular kernel)"
    res[key] = value
    res.setdefault("seconds", {})[key] = seconds
    OUT.write_text(json.dumps(res, indent=1, allow_nan=False, sort_keys=True) + "\n")


def main(stages):
    """Stages: 'p<prime>' runs every check over GF(prime); 'QQ' runs the Yukawa counts over QQ.
    Each stage is saved to data/smoothness_certificates.json as soon as it finishes."""
    for st in stages:
        if st == "QQ":
            t0 = time.time()
            _save("yukawa_QQ", yukawa_counts(QQ), round(time.time() - t0, 1))
            print("QQ done", flush=True)
            continue
        p = int(st[1:])
        for key, fn in ((f"curves_GF{p}", lambda: check_curves(p)),
                        (f"surfaces_GF{p}", lambda: check_surfaces(p)),
                        (f"yukawa_boundary_GF{p}", lambda: yukawa_outside_torus(p)),
                        (f"yukawa_GF{p}", lambda: yukawa_counts(GF(p))),
                        (f"Y4_GF{p}", lambda: check_Y4(p))):
            t0 = time.time()
            _save(key, fn(), round(time.time() - t0, 1))
            print(key, "done", round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or [f"p{p}" for p in PRIMES] + ["QQ"])
