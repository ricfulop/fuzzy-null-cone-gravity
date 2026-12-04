"""Singularities of the two genus-82 matter curves in B (Task 3 scope).

Structural fact (exact, instance independent):
  P_H = s2 s5^2 + s1 (s1 s9 - s5 s6)  lies in (s1, s5)^2, so C_H = V(s3, P_H) is singular
  along Y4 = V(s1, s3, s5);  P_R = s3 s5^2 + s6 (s1 s6 - s2 s5) lies in (s5, s6)^2, so
  C_R = V(s9, P_R) is singular along Y5 = V(s5, s6, s9).  Both loci have Kbar^3 = 18 points.
Certificate (this script, Singular over GF(p)):
  (a) the singular scheme Sing = V(f1, f2, 2x2 minors of the Jacobian) misses the toric boundary
      in every chart;
  (b) in the torus, length(Sing) = 18 = length(Sing + I_Yuk) = length(I_Yuk), with the Yukawa
      scheme reduced (transverse); hence Sing = Yukawa locus as schemes, every singular point has
      Tjurina number 1 on the smooth surface V(f1), i.e. it is an ordinary node (A1).
  Then p_a = 82, 18 nodes, geometric genus of the normalization = 82 - 18 = 64.
The GF(p) statement lifts to QQ as an upper bound on the singular locus away from the
listed points by the same properness argument as smoothness_check.py; the 18 nodes over QQ
follow from the structural fact plus transversality of the Yukawa points.

Run: uv run --isolated --no-project --with passagemath-singular python curve_singularities.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import p39_base as pb  # noqa: E402
import smoothness_check as S  # noqa: E402
from sage.all__sagemath_singular import GF, PolynomialRing, matrix  # noqa: E402

PRIMES = [32003, 1000003]
CASES = {"(1,2)_-1/2": ("s1", "s3", "s5"), "(3b,1)_1/3": ("s5", "s6", "s9")}


def sing_ideal(R, gens, f1, f2):
    J = matrix(R, [[f.derivative(v) for v in gens] for f in (f1, f2)])
    return R.ideal([f1, f2] + J.minors(2))


def check(p):
    out = {}
    Rc = PolynomialRing(GF(p), "a,b,c", order="degrevlex")
    gc = Rc.gens()
    for kind, yuk in CASES.items():
        boundary = 0
        for cone in pb.cones():
            f1, f2 = S.curve_ideal(kind, Rc, gc, cone)
            I = sing_ideal(Rc, gc, f1, f2) + Rc.ideal([gc[0] * gc[1] * gc[2]])
            gb = I.groebner_basis()
            if not (len(gb) == 1 and gb[0] == 1):
                boundary += 1
        # torus computation, variables a, b, c, w with w a b c = 1 (Laurent shift by (1,1,1) or (3,3,3))
        R = S.torus_ring(GF(p))
        a, b, c, w = R.gens()
        unit = w * a * b * c - 1
        terms = {n: S.sec_terms(n) for n in ("s1", "s2", "s3", "s5", "s6", "s9")}
        if kind == "(1,2)_-1/2":
            f1 = S.laurent_to_poly(terms["s3"], R, shift=1)
            f2 = S.laurent_to_poly(S.PH_terms(), R, shift=3)
        else:
            f1 = S.laurent_to_poly(terms["s9"], R, shift=1)
            f2 = S.laurent_to_poly(S.PR_terms(), R, shift=3)
        Js = matrix(R, [[f.derivative(v) for v in (a, b, c)] for f in (f1, f2)])
        Is = R.ideal([f1, f2, unit] + Js.minors(2))
        Iy = R.ideal([S.laurent_to_poly(terms[n], R, shift=1) for n in yuk] + [unit])
        len_sing = int(Is.vector_space_dimension())
        len_both = int((Is + Iy).vector_space_dimension())
        len_yuk = int(Iy.vector_space_dimension())
        out[kind] = {
            "yukawa_locus": "V(" + ",".join(yuk) + ")",
            "charts_with_boundary_singularity": boundary,
            "length_sing_scheme_torus": len_sing,
            "length_sing_plus_yukawa": len_both,
            "length_yukawa": len_yuk,
            "all_singularities_ordinary_nodes_at_yukawa": boundary == 0 and len_sing == len_both == len_yuk == 18,
            "arithmetic_genus": 82,
            "nodes": len_sing,
            "geometric_genus_normalization": 82 - len_sing,
        }
    return out


if __name__ == "__main__":
    t0 = time.time()
    res = {"method": __doc__.strip().splitlines()[0]}
    for p in PRIMES:
        res[f"GF{p}"] = check(p)
    res["seconds"] = round(time.time() - t0, 1)
    (HERE / "data" / "curve_singularities.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))
