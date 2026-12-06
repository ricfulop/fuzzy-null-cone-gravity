"""Nef coefficient lifts of the paired matter-parity tops in 1807.01320."""
from itertools import combinations_with_replacement, product

from sympy import prod

ROWS = {
    31: [(1, 3, 7, 3), (3, 1, 5, 1), (1, 2, 5, 3), (2, 1, 5, 2), (3, 1, 5, 2)],
    32: [(1, 3, 7, 4), (3, 1, 5, 4), (1, 2, 5, 4), (2, 1, 5, 4), (3, 1, 5, 3)],
}


def coefficient_classes(top, K, W, U, S, V):
    if top == 31:
        return (3*K-S-V-W, 2*K-V-W-U, K+S-V-W-2*U,
                2*K-S, K, S-U, K+V-S, V, S+V-K-U)
    return (3*K-S-V-W, 2*K-V-W, K+S-V-W-U,
            2*K-S, K, S-U, K+V-S, V-U, S+V-K-2*U)


def coefficient_lifts(base, top, degrees):
    H, *exc = base.basis
    K = base.k
    n2, n3, s7, s9 = degrees
    W, U = n2*H, n3*H
    # On a K-trivial curve the sum [d1]+[d10] has negative degree.
    shared_sum = 2*K - W - (1 if top == 31 else 2)*U
    if not base.nef(shared_sum):
        return [], [list(map(int, c)) for c in base.mori if base.degree(shared_sum, c) < 0]

    # S7 and S9 are each nef and bounded above by 2K in nef order.
    # E-line inequalities give 0 <= m_i <= 4 for point blowups. After
    # blowing up the joining line, 0 <= m_F <= 2 and 0 <= m_i-m_F <= 2.
    def lifts(degree):
        for weights in product(range(5), repeat=len(exc)):
            D = degree*H - sum(w*E for w, E in zip(weights, exc, strict=True))
            if base.nef(D) and base.nef(2*K-D):
                yield D

    options = []
    for S, V in product(lifts(s7), lifts(s9)):
        coeffs = coefficient_classes(top, K, W, U, S, V)
        if all(base.nef(D) for D in coeffs):
            options.append((W, U, S, V, coeffs))
    return options, []


def ambient_component_checks(base, top, W, U, coefficients):
    """Positive-dimensional jumps from whole ambient fiber components."""
    # The order is d1,d2,d3,d5,d6,d7,d8,d9,d10. Only the supports
    # of the exceptional-coordinate factors matter for this test.
    factors = {
        31: ["af", "agf", "agf", "fj", "", "g", "bfj", "bj", "bgj"],
        32: ["afj", "aj", "agj", "fj", "", "g", "bf", "bgf", "bgf"],
    }[top]
    # a,b = e0,e1 and g,f,j = f0,f1,f2. A generic component
    # over each visible stratum sets precisely one ray per wall to zero.
    forbidden = {31: ("aj",), 32: ("bj",)}[top]
    checks = []
    for a, f in product(("", "a", "b"), ("", "g", "f", "j")):
        zero_rays = a + f
        if zero_rays in forbidden:
            continue
        survivors = [i for i, support in enumerate(factors) if not set(zero_rays) & set(support)]
        divisors = ([W] if a else []) + ([U] if f else [])
        divisors += [coefficients[i] for i in survivors]
        codimension = len(divisors)
        if any(D == 0 for D in divisors) or codimension > 3:
            nonflat = False
        else:
            nonflat = any(base.integral(prod(divisors) * prod(extra)) != 0
                          for extra in combinations_with_replacement(base.basis, 3-codimension))
        checks.append({"zero_rays": zero_rays, "surviving_coefficients": [(1,2,3,5,6,7,8,9,10)[i] for i in survivors],
                       "generic_whole_ambient_component": nonflat})
    return checks
