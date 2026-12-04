"""Audit X19B: the divisor-product lattice L and the residue of x = G + c2/2.

L is generated over Z by the 21 products of the six integral divisors
(H, X, Y, E1, F1, F2) restricted to Y.  Two integer combinations define the same
element of L exactly when their pairing vectors against the products agree,
which is valid because the image of the products in H^4(Y, Q) carries a
nondegenerate pairing (rank upper bound = Gram rank, checked separately).
"""
from fractions import Fraction
from math import lcm

from sage.all__sagemath_singular import QQ, ZZ, matrix


def lattice_data(gram_rows):
    """gram_rows: 21x21 integer Gram of the products. Returns basis and Smith form."""
    N = matrix(ZZ, gram_rows)
    E, U = N.echelon_form(transformation=True)  # U * N = E (row HNF)
    r = N.rank()
    coeffs = U[:r]  # integer combinations of products giving a Z-basis of L
    gram_L = coeffs * N * coeffs.transpose()
    assert gram_L.rank() == r
    smith = sorted(abs(int(v)) for v in gram_L.smith_form()[0].diagonal())
    return {"rank": int(r), "coeffs": coeffs, "gram_L": gram_L, "smith": smith,
            "discriminant": abs(int(gram_L.det()))}


def coordinates(lat, pair_vector):
    """Coordinates in the L basis of the element of L_Q with the given product pairings."""
    s = lat["coeffs"] * matrix(QQ, [[QQ(v.numerator) / QQ(v.denominator)] for v in pair_vector])
    alpha = lat["gram_L"].change_ring(QQ).solve_right(s)
    return [Fraction(int(a.numerator()), int(a.denominator())) for a in alpha.column(0)]


def order_mod_L(coords):
    return lcm(*(c.denominator for c in coords))


def rank_upper_bound(chow, extra_relations):
    """dim of degree-2 part of A(X)/(I_SR + extra), restricted to the six-divisor products.

    extra_relations are classes known to vanish on Y (as ring elements).
    Returns dim span{products} in the quotient, an upper bound for their span in H^4(Y,Q).
    """
    R = chow.R
    I = chow.I + R.ideal(extra_relations)
    gb = I.groebner_basis()
    names = chow.basis6
    prods = []
    for i in range(len(names)):
        for j in range(i, len(names)):
            prods.append(chow.div(names[i]) * chow.div(names[j]))
    nfs = [p.reduce(gb) for p in prods]
    mons = sorted({m for f in nfs for m in f.monomials()}, key=str)
    M = matrix(QQ, [[f.monomial_coefficient(m) for m in mons] for f in nfs]) if mons else matrix(QQ, 0, 0)
    return int(M.rank()) if mons else 0
