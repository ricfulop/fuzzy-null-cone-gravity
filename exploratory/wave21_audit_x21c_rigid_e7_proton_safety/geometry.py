"""Intersection numbers via degree integration on projective bundles and blowups."""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import prod

import sympy as sp

from fibre import CENTERS

S, E, F, P, A, H, *EX = VARS = sp.symbols("sigma E1 E2 F a H U1:8")
BASE = (S, E, F, P, A)
B = A + 5*S + 5*E + 2*F + 3*P
L = A + S + E + F + P
D56 = 4*L - 3*A
G5 = 6*L - 5*A
RAYS = (E+P, F+P, P, E, F, S, S+E+F+P, A, A+4*S+3*E)
KAEHLER = (E+P, F+P, E+F+P, S+E+F+P, A+4*S+4*E+4*F+4*P)
FORM = ((-1, 0, 1), (0, -1, 1), (1, 1, -1))
COORDS = {"x": H + 2*L, "y": H + 3*L, "s": A, "z": H}
CENTRE_CLASSES = []
Y = 3*H + 6*L
for i, (center, exception) in enumerate(zip(CENTERS, EX), 1):
    CENTRE_CLASSES.append(tuple(COORDS[v] for v in center))
    for v in center:
        COORDS[v] -= exception
    COORDS[f"e{i}"] = exception
    Y -= (len(center)-1)*exception

# Appendix B (B.4), in the final ambient variety.
u, v, w, q, r, t, j = EX
CARTAN_DIVISORS = (
    u-v, -u+2*v-w-r-t, u-2*v+w+2*r+t-j, j, w-q-r,
    -w+2*q+r-t-j, -u+2*v-w-2*r+j,
)


def terms(expression):
    polynomial = expression if isinstance(expression, sp.Poly) else sp.Poly(expression, *VARS)
    return polynomial.terms()


@lru_cache(maxsize=None)
def integral_x(m):
    sigma, e, f, p, a, *_ = m
    if a > 1:
        return sum(c * integral_x((sigma+i, e+k, f, p, 1))
                   for (i, k, _, _, _, *_), c in terms((-4*S-3*E)**(a-1)))
    if sigma > 1:
        return sum(c * integral_x((1, e+i, f+k, p+l, a))
                   for (_, i, k, l, _, *_), c in terms((-E-F-P)**(sigma-1)))
    if sigma != 1 or a != 1 or e+f+p != 2:
        return 0
    indices = [0]*e + [1]*f + [2]*p
    return FORM[indices[0]][indices[1]]


def integrate_x(expression):
    return sum(c * integral_x(m[:5]) for m, c in terms(expression))


@lru_cache(maxsize=None)
def exceptional_push(i, k):
    center = CENTRE_CLASSES[i]
    codim = len(center)
    return terms((-1)**(codim-1) * prod(center) * sum(
        prod(items) for items in combinations_with_replacement(center, k-codim)
    ))


@lru_cache(maxsize=None)
def integrate_ambient_monomial(m):
    for i in reversed(range(len(EX))):
        index = 6+i
        if m[index]:
            if m[index] < len(CENTRE_CLASSES[i]):
                return 0
            rest = (*m[:index], 0, *m[index+1:])
            return sum(c * integrate_ambient_monomial(tuple(a+b for a, b in zip(rest, n)))
                       for n, c in exceptional_push(i, m[index]))

    # P(O + L^2 + L^3), with H(H+2L)(H+3L)=0.
    power = m[5]
    if power < 2:
        return 0
    coeff = (-1)**(power-2)*sum(2**j * 3**(power-2-j) for j in range(power-1))
    base_monomial = prod(x**k for x, k in zip(BASE, m[:5]))
    return coeff * integrate_x(B * base_monomial * L**(power-2))


def integrate_ambient(expression):
    return sum(c * integrate_ambient_monomial(m) for m, c in terms(expression) if c)


@lru_cache(maxsize=None)
def chern_factors(max_degree):
    # Smooth hypersurface B in X, relative Euler sequence for the projective
    # bundle, and relative toric Euler sequence after the star subdivisions.
    classes = (*(v for v in RAYS if v != A), *COORDS.values())
    result = [1] + [0]*max_degree
    for divisor in classes:
        for i in range(max_degree, 0, -1):
            result[i] = sp.expand(result[i] + divisor*result[i-1])
    for divisor in (B, Y):
        for i in range(1, max_degree+1):
            result[i] = sp.expand(result[i] - divisor*result[i-1])
    return tuple(result)


def sigma_data():
    def pairing(d, e):
        return integrate_x(B*A*d*e)
    bases = BASE[:4]
    return {
        "gram": [[pairing(d, e) for e in bases] for d in bases],
        "k_pairings": [pairing(-L+A, x) for x in bases],
        "k_square": pairing(-L+A, -L+A),
        "c56_pairings": [pairing(D56, x) for x in bases],
        "c56_genus": 1 + pairing(D56, D56-L+A)/2,
        "nonminimal_points": pairing(D56, G5),
    }


@lru_cache(maxsize=1)
def compact_geometry():
    result = sigma_data()
    _, c1, c2, _, c4 = chern_factors(4)
    assert c1 == 0
    result["euler"] = integrate_ambient(c4*Y)
    point_surface = COORDS["e4"]*D56*G5
    result["point_surface_c2"] = integrate_ambient(c2*point_surface)/result["nonminimal_points"]
    result["cartan_triple"] = [
        [integrate_ambient(Y*d*e*P*E) for e in CARTAN_DIVISORS] for d in CARTAN_DIVISORS
    ]
    return result


if __name__ == "__main__":
    import pprint
    pprint.pprint(compact_geometry())
