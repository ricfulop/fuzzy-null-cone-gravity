"""Explicit all-orders forbidding elements for mass-matrix entries of a component witness.

For a support S (components (name, weight)), the vacuum stabiliser inside
(Cartan torus R^16) x (discrete group D, exponents mod (4,4,4,2,2,2,2,2,2)) is
  H = {(e, u) : e.geo(c)/N + w_c.u = 0 mod 1 for every c in S}.
A superpotential entry a*b*(dressing) carries the character of a*b times a
monomial in S, and W carries W_CHARACTER = (2,2,2,0,...,0) with weight 0. If
some h in H gives a*b a phase different from W's, then no dressing of any degree
can make the entry allowed: every dressing is H-neutral. This module finds such
an h for each stabiliser-forbidden entry and verifies it in exact arithmetic.
The certificate (e, u) is then re-checked in Lean as integer arithmetic.
"""
from fractions import Fraction as F
from itertools import product

import exact as X
import spectrum as S
import couplings as C


def _disc_phase(e, g):
    return S.geo_phase(e, g)


def element_phase(fields, name, w, e, u):
    g = S.geo(fields[name.split("[")[0]])
    return X.frac_mod1(_disc_phase(e, g) + X.dot(w, u))


def entry_phase(fields, a, b, e, u):
    w = C.ext_weight(fields, a, b)
    g = [x + y for x, y in zip(S.geo(fields[a]), S.geo(fields[b]))]
    return X.frac_mod1(_disc_phase(e, g) + X.dot(w, u) - _disc_phase(e, C.W_CHARACTER))


def find_forbidding_element(fields, comps, a, b, candidates=()):
    """Return (e, u) in H with entry phase != 0, or None if the entry is H-allowed."""
    for e, u in candidates:
        if entry_phase(fields, a, b, e, u) != 0:
            return e, u
    A = [list(w) for _, w in comps] + [list(C.ext_weight(fields, a, b))]
    K = X.left_kernel(A)
    ga = [x + y for x, y in zip(S.geo(fields[a]), S.geo(fields[b]))]
    for t in (F(1, 2), F(1, 4), F(3, 4), F(1, 3), F(2, 3), F(1, 6), F(5, 6)):
        for e in product(range(4), range(4), range(4), range(2), range(2), range(2),
                         range(2), range(2), range(2)):
            bvec = [-_disc_phase(e, S.geo(fields[n.split("[")[0]])) for n, _ in comps]
            bvec.append(t - _disc_phase(e, ga) + _disc_phase(e, C.W_CHARACTER))
            if all(X.frac_mod1(sum((F(y) * bb for y, bb in zip(k, bvec)), F(0))) == 0 for k in K):
                u = X.solve_mod1(A, bvec)
                return list(e), u
    return None


def certify(fields, comps, entries, seed_elements=()):
    """Certificates for the listed entries; each is re-verified exactly."""
    cands = list(seed_elements)
    out = {}
    for a, b in entries:
        r = find_forbidding_element(fields, comps, a, b, cands)
        if r is None:
            out["%s-%s" % (a, b)] = None
            continue
        e, u = r
        assert all(element_phase(fields, n, w, e, u) == 0 for n, w in comps)
        ph = entry_phase(fields, a, b, e, u)
        assert ph != 0
        if (e, u) not in cands:
            cands.append((e, u))
        out["%s-%s" % (a, b)] = {"element_index": cands.index((e, u)), "entry_phase": str(ph)}
    return out, cands
