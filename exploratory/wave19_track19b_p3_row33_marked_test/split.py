"""Study the two split (3,2)-labelled triplet ideals on the reference."""
from sage.all__sagemath_singular import GF, PolynomialRing, matrix

from charts import evaluate, is_unit


def split_base_checks(data, prime):
    ring = PolynomialRing(GF(prime), list("abcd"), order="degrevlex")
    a,b,c,d = base = ring.gens()
    cubic = evaluate(data["W3"],base)
    plane = evaluate(data["W2"],base)
    coefs = {i:evaluate(data["coefficients"][str(i)],base) for i in (6,7,9,10)}
    g = coefs[6]*coefs[10]-coefs[7]*coefs[9]
    line = ring.ideal([c,d])
    cubic_split = ring.ideal([cubic,g])
    assert all(f.reduce(line.groebner_basis()) == 0 for f in [cubic,g])
    residual, exponent = cubic_split.saturation(line)
    generators = list(residual.groebner_basis())
    jac = matrix(ring, [[f.derivative(x) for x in base] for f in generators])

    def projective_empty(values):
        return [is_unit(ring.ideal([*values,k-1])) for k in base]

    return {
        "prime": prime, "line": ["c","d"], "saturation_exponent": int(exponent),
        "residual_dimension_cone": int(residual.dimension()),
        "residual_smooth_cover": projective_empty([*generators,*jac.minors(2)]),
        "rank_zero_empty_cover": projective_empty([cubic,*coefs.values()]),
        "e1_f1_extra_surface_empty_cover": projective_empty([plane,cubic,coefs[6],coefs[7]]),
        "d6_d9_on_line_common_zero_empty_cover": projective_empty([c,d,coefs[6],coefs[9]]),
    }
