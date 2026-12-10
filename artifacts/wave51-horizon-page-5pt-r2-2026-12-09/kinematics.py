"""Rational 4D spinors on real split-signature slices."""
from decimal import Decimal as D
from fractions import Fraction as Q
import random

from amplitudes import bracket, invariants


def scaled(x, v):
    return tuple(x*y for y in v)


def add(v, w):
    return tuple(x+y for x,y in zip(v,w))


def solve(l,t,pair=(0,1)):
    """Complete the two selected right-handed spinors by momentum conservation."""
    t = list(t)
    a,b = pair
    rest = [k for k in range(len(l)) if k not in pair]
    det = bracket(l[a],l[b])
    t[a] = tuple(-sum(bracket(l[k],l[b])*t[k][j] for k in rest)/det for j in range(2))
    t[b] = tuple(-sum(bracket(l[a],l[k])*t[k][j] for k in rest)/det for j in range(2))
    return t


def momentum(l,t):
    return [sum(x[i]*y[j] for x,y in zip(l,t)) for i in range(2) for j in range(2)]


def convert(block):
    return [tuple(D(v.numerator)/D(v.denominator) for v in spinor) for spinor in block]


def points(seed, n, draws):
    rng = random.Random(seed)
    def spinor():
        return tuple(Q(rng.choice([k for k in range(-24,25) if k]),29) for _ in range(2))
    samples=[]
    while len(samples)<draws:
        l,t = [spinor() for _ in range(n)],[spinor() for _ in range(n)]
        if any(not bracket(x,y) for i,x in enumerate(l) for y in l[:i]):
            continue
        t = solve(l,t)
        s = invariants(l,t)
        mins = min(abs(s[i][j]) for i in range(n) for j in range(i))
        if mins < Q(1,250) or max(map(abs,sum(s,[]))) > Q(3,5):
            continue
        q,r = spinor(),spinor()
        if any(not bracket(q,x)*bracket(r,y) for x,y in zip(l,t)):
            continue
        if any(momentum(l,t)):
            raise ArithmeticError("Rational completion failed")
        samples.append((l,t,q,r))
    return samples


def soft_point(l,t,q,r,eps):
    ll = l+[scaled(eps,q)]
    return ll, solve(ll,t+[r])


def collinear_point(l,t,q,r,eps,a,b):
    ll = [add(scaled(a,l[0]),scaled(eps,q)),
          add(scaled(b,l[0]),scaled(-eps*a/b,q))]+l[1:]
    tt = [add(scaled(a,t[0]),r),add(scaled(b,t[0]),scaled(-a/b,r))]+t[1:]
    return ll,solve(ll,tt,(2,3))
