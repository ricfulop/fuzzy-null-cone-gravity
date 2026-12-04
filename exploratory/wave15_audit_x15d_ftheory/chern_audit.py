"""Chern classes in the ordinary cubic projective bundle using Segre pushforward."""
from itertools import combinations_with_replacement
from math import prod

from sympy import QQ
from sympy.polys.rings import ring

R, L, S, b2, b3, H, e1, e2, e3, e4, e5 = ring("L,S,b2,b3,H,e1,e2,e3,e4,e5", QQ)
weights = (1, 1, 2, 3, 1, 1, 1, 1, 1, 1)


def grade(poly, low, high=None):
    high = low if high is None else high
    return R.from_dict({m: c for m, c in poly.items()
                        if low <= sum(k*w for k, w in zip(m, weights)) <= high})


def inverse_linear(x):
    return sum((-x)**i for i in range(5))


def homogeneous(roots, k):
    return sum(prod(term) for term in combinations_with_replacement(roots, k))


def contract(poly, variable, roots, blowup=True):
    i = R.gens.index(variable)
    powers = {k: R.zero.copy() for k in range(6)}
    for m, c in poly.items():
        powers[m[i]][m[:i]+(0,)+m[i+1:]] = c
    codim = len(roots)
    const = powers[0] if blowup else R.zero
    start = codim if blowup else codim-1
    factor = (-1)**(codim-1)*prod(roots) if blowup else 1
    return const + factor*sum(powers[k]*homogeneous(roots, k-start) for k in range(start, 6))


def geometry(restricted):
    x, y, w = H+2*L, H+3*L, S
    divisors = {"x": x, "y": y, "w": w}
    hypersurface = 3*H+6*L
    chern = grade((1+L+b2+b3)*(1+H)*(1+x)*(1+y), 0, 4)
    if restricted:
        centers = [("x", "y", "w"), ("y", "e1"), ("x", "e2"), ("y", "e3"), ("x", "y")]
    else:
        centers = [("x", "y", "w"), ("x", "y", "e1"), ("y", "e1"), ("y", "e2")]
    steps = []
    for i, (exc, center) in enumerate(zip((e1,e2,e3,e4,e5), centers)):
        roots = [divisors[k] for k in center]
        steps.append((exc, roots))
        ratio = 1+exc
        for d in roots:
            # (1+d-E)/(1+d) = 1-E/(1+d).
            ratio = grade(ratio*(1-exc*inverse_linear(d)), 0, 4)
        chern = grade(chern*ratio, 0, 4)
        for k in center:
            divisors[k] -= exc
        divisors[f"e{i+1}"] = exc
        hypersurface -= (len(center)-1)*exc
    c = grade(chern*inverse_linear(hypersurface), 0, 4)
    assert grade(c, 1) == 0

    def push(p):
        p *= hypersurface
        for exc, roots in reversed(steps):
            p = contract(p, exc, roots)
        return contract(p, H, [R.zero, -2*L, -3*L], blowup=False)

    euler = push(grade(c, 4))
    threefold = push(grade(c, 3))
    out = {"chi4": str(euler), "chi3": str(threefold)}
    if restricted:
        c2 = grade(c, 2)
        square = push(c2*c2)
        assert 3*square-euler == 60*L*b2
        assert push(c2) == 12*L
        shioda = 5*(e5-H/3-L)+sum(t*divisors[k] for k,t in zip(("e1","e2","e3","e4"), (2,3,4,6)))
        assert push(shioda*shioda) == 30*S-50*L
        assert push(shioda*e5) == 6*S-10*L
        assert push(c2*shioda) == 30*S*S-84*L*S+60*L*L
        out.update(c2_square=str(square), todd=str(3*square-euler), height=str(-push(shioda*shioda)),
                   c2_shioda=str(push(c2*shioda)), c2_extra_section=str(push(c2*e5)))
    return euler, threefold, out


def run():
    ordinary, ordinary3, smooth = geometry(False)
    restricted, restricted3, abelian = geometry(True)
    assert ordinary == 360*L**3-750*L*L*S+525*L*S*S-120*S**3+12*L*b2
    assert restricted == 144*L**3-264*L*L*S+162*L*S*S-30*S**3+12*L*b2
    a, b = 3*L-2*S, 4*L-3*S
    assert restricted-ordinary == -3*a*b*(a+b-L)
    assert restricted3-ordinary3 == 2*a*b
    assert restricted3 == -36*L*L+46*L*S-18*S*S
    # P² base; S is a line. Dimensions weight charged hypermultiplets.
    euler = -36*9+46*3-18
    h11 = 1+1+4+1
    neutral = 1+h11-euler//2
    charged = 10*3+5*(7+12)+7*9
    vectors = 24+1
    assert neutral+charged-vectors == 273
    return {"ordinary": smooth, "restricted": abelian, "P2_anomaly":
            {"neutral": neutral, "weighted_charged": charged, "vectors": vectors, "H_minus_V": 273}}


if __name__ == "__main__":
    print(run())
