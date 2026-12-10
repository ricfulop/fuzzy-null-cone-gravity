"""Exact rational SYM component amplitudes and independent polarization currents.

The bosonic current includes a dimensionally reduced gluon for a scalar pair.
The gaugino current is the two-Weyl-spinor restriction of arXiv:1510.08846,
Eqs. (2.15)-(2.18), (3.2) and (3.5). Each copy in the test has at most one
fermion pair and never requires a scalar-gluino Yukawa vertex.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod

from klt5_disk import cycle

FLAVORS = (0, 1, 2, 3)
EMPTY = ()
ZERO = (Q(0),)*5
ZERO_SPINOR = (Q(0),)*4


def bracket(a, b):
    return a[0]*b[1] - a[1]*b[0]


def scale(c, a):
    return tuple(c*x for x in a)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def outer(a, b):
    return tuple(x*y for x in a for y in b) + (Q(0),)


def dot(a, b):
    return (a[0]*b[3]+a[3]*b[0]-a[1]*b[2]-a[2]*b[1])/2 + a[4]*b[4]


def slash(p, s):
    """Weyl block matrix with off-diagonal blocks p and adj(p)."""
    a, b, c, d, _ = p
    u, v, x, y = s
    return a*x+b*y, c*x+d*y, d*u-b*v, -c*u+a*v


def bilinear(x, y):
    """Vector with dot(P,j) proportional to the Weyl gamma bilinear."""
    return add(outer(x[:2], (-y[3], y[2])), outer(y[:2], (-x[3], x[2])))


def sign(indices):
    return (-1)**sum(a > b for a, b in combinations(indices, 2))


def mhv_numerator(spinors, states):
    pairs = [tuple(i for i, flavors in enumerate(states) if f in flavors) for f in FLAVORS]
    if any(len(pair) != 2 for pair in pairs):
        return Q(0)
    # Put the product of four angle brackets into external-leg Grassmann order.
    return sign([i for pair in pairs for i in pair])*prod(bracket(spinors[a], spinors[b])
                                                         for a, b in pairs)


def parketaylor(spinors, states):
    numerator = mhv_numerator(spinors, states)
    return lambda order: numerator/prod(bracket(spinors[a], spinors[b]) for a,b in cycle(order))


def polarization(l, t, leg, helicity, reference):
    if helicity == "+":
        return scale(1/bracket(l[reference], l[leg]), outer(l[reference], t[leg]))
    return scale(1/bracket(t[reference], t[leg]), outer(l[leg], t[reference]))


def current_amplitudes(l, t, states, replace=None):
    """Return an exact polarization-linear color amplitude evaluator.

    replace can be (leg, five-vector), including the leg momentum for a Ward
    check. The returned color amplitudes use one fixed external Grassmann order.
    """
    mom = tuple(outer(a,b) for a,b in zip(l,t))
    fermions = tuple(i for i, st in enumerate(states) if len(st) % 2)
    ref = [next(j for j in range(len(l)) if j != i and
                bracket(l[j], l[i])*bracket(t[j], t[i])) for i in range(len(l))]
    root = next(i for i, st in enumerate(states) if len(st) in (0, 4))

    def wavefunction(i, st):
        size = len(st)
        if replace is not None and i == replace[0]:
            if size not in (0, 4):
                raise ValueError("a vector replacement needs an open gluon")
            return replace[1], ZERO_SPINOR
        if size in (0, 4):
            return polarization(l, t, i, "+" if size == 0 else "-", ref[i]), ZERO_SPINOR
        if size == 2:
            return (Q(0), Q(0), Q(0), Q(0), Q(1)), ZERO_SPINOR
        if size == 3:
            return ZERO, l[i] + (Q(0), Q(0))
        return ZERO, (Q(0), Q(0), t[i][1], -t[i][0])

    external = tuple(wavefunction(i, st) for i, st in enumerate(states))

    @lru_cache(None)
    def total(word):
        return tuple(sum(mom[i][k] for i in word) for k in range(5))

    def numerator(word):
        e, spin = ZERO, ZERO_SPINOR
        p = total(word)
        for i in range(1, len(word)):
            x, y = word[:i], word[i:]
            px, py = total(x), total(y)
            ex, sx = current(x)
            ey, sy = current(y)
            cubic = add(add(scale(-2*dot(px,ey),ex), scale(2*dot(py,ex),ey)),
                        scale(dot(ex,ey),add(px,scale(-1,py))))
            if any(sx) and any(sy):
                cubic = add(cubic, scale(2, bilinear(sx, sy)))
            e = add(e, cubic)
            if any(sx) or any(sy):
                spin = add(spin, slash(p, add(slash(ex,sy),scale(-1,slash(ey,sx)))))
            for j in range(i+1,len(word)):
                ex, ey, ez = (current(part)[0] for part in (x, word[i:j], word[j:]))
                quartic = add(scale(2*dot(ex,ez),ey),
                              add(scale(-dot(ex,ey),ez),scale(-dot(ey,ez),ex)))
                e = add(e, quartic)
        return e, spin

    @lru_cache(None)
    def current(word):
        if len(word) == 1:
            return external[word[0]]
        p = total(word)
        e, spin = numerator(word)
        inverse_mass_squared = 1/dot(p,p)
        return scale(inverse_mass_squared,e), scale(inverse_mass_squared,spin)

    def evaluate(order):
        i = order.index(root)
        word = order[i+1:] + order[:i]
        phase = sign([j for j in word if j in fermions])
        return phase*dot(numerator(word)[0],external[root][0])

    return evaluate
