"""Rational split-signature momentum charts derived from the R2 sampler."""
from fractions import Fraction as Q
import random

from klt5_sym import add, bracket, outer, scale


def rational_spinors(spinors):
    l, t = (tuple(tuple(map(Q, spinor)) for spinor in block) for block in spinors)
    if len(l) != len(t) or any(len(s) != 2 or not any(s) for s in l+t):
        raise ValueError("expected two equally sized sequences of nonzero two-spinors")
    if any(sum(p) for p in zip(*(outer(a,b) for a,b in zip(l,t)))):
        raise ValueError("all-outgoing momenta must sum to zero")
    return l, t


def from_momenta(momenta):
    """Factor five row-major bispinors with a canonical little-group phase."""
    l,t = [],[]
    for momentum in momenta:
        p = tuple(map(Q,momentum))
        if len(p) != 4 or not any(p) or p[0]*p[3] != p[1]*p[2]:
            raise ValueError("expected a nonzero rank-one row-major bispinor per leg")
        column = 0 if p[0] or p[2] else 1
        angle = p[column::2]
        pivot = 0 if angle[0] else 1
        row = p[2*pivot:2*pivot+2]
        l.append(angle)
        t.append(tuple(x/angle[pivot] for x in row))
    return rational_spinors((l,t))


def invariants(l,t):
    return tuple(tuple(bracket(a,b)*bracket(c,d) for b,d in zip(l,t)) for a,c in zip(l,t))


def solve(l, t, pair=(0,1)):
    t = list(t)
    a, b = pair
    rest = tuple(i for i in range(len(l)) if i not in pair)
    denominator = bracket(l[a], l[b])
    t[a] = tuple(-sum(bracket(l[k],l[b])*t[k][j] for k in rest)/denominator for j in range(2))
    t[b] = tuple(-sum(bracket(l[a],l[k])*t[k][j] for k in rest)/denominator for j in range(2))
    return tuple(t)


def sample_spinor(rng):
    components = tuple(i for i in range(-24,25) if i)
    return tuple(Q(rng.choice(components),29) for _ in range(2))


def points(seed, n, draws):
    rng = random.Random(seed)
    samples = []
    while len(samples) < draws:
        l, t = (tuple(sample_spinor(rng) for _ in range(n)) for _ in range(2))
        if any(not bracket(x,y) for i,x in enumerate(l) for y in l[:i]):
            continue
        t = solve(l,t)
        invariants_flat = [abs(s) for i,row in enumerate(invariants(l,t)) for s in row[:i]]
        if min(invariants_flat) < Q(1,250) or max(invariants_flat) > Q(3,5):
            continue
        q, r = sample_spinor(rng), sample_spinor(rng)
        if all(bracket(q,x)*bracket(r,y) for x,y in zip(l,t)):
            samples.append((l,t,q,r))
    return samples


def soft_point(l,t,q,r,eps,pair=(0,1)):
    ll = l + (scale(eps,q),)
    return ll, solve(ll,t+(r,),pair)


def collinear_point(l,t,q,r,eps,a,b):
    ll = (add(scale(a,l[0]),scale(eps,q)),
          add(scale(b,l[0]),scale(-eps*a/b,q))) + l[1:]
    tt = (add(scale(a,t[0]),r),add(scale(b,t[0]),scale(-a/b,r))) + t[1:]
    return ll, solve(ll,tt,(2,3))
