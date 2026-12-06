"""Audit X24B's own massless-spectrum engine for the Z2 x Z2 (+ free Z2) heterotic orbifold.

Written for this audit.  It does not import or copy any code of Track 24B, Audit X23F,
Track 23F, Track 23D or Audit X23D.  Lattice enumeration works on integers (4x scaled
coordinates); everything else is exact Fractions.

Physics conventions (standard; stated so they can be audited):
* Lambda = E8 x E8, each factor {p in Z^8 u (Z+1/2)^8 : sum p even}.
* Constructing element g = (theta^k omega^l, sum n_a e_a); local shift
  V_g = k V1 + l V2 + sum n_a W_a, local twist v_g = k v1 + l v2.
* Left movers p_sh = p + V_g with p_sh^2 = 2 (untwisted) or p_sh^2/2 + N - 3/4 = 0
  (Z2 twisted, delta_c = 1/4), N in {0, 1/2}.
* Bosonic component of the left-chiral multiplet: untwisted q = e_i; twisted
  q_sh = (0,1/2,1/2), (1/2,0,1/2), (1/2,1/2,0) for T(1,0), T(0,1), T(1,1).
  H-momentum R = q_sh - N_hol + N_antihol, doubled R' = 2R (the source's Z4 charges).
* Projection for h in the centraliser of g:
      p_sh.V_h - R.v_h - (V_g.V_h - v_g.v_h)/2  in Z  (zero discrete torsion).
* The free Z2 (tau, W_free) pairs fixed tori; one representative per pair is kept
  (n4 = 0 for T(1,0), n2 = 0 otherwise) and the partner's weights are compared.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

import model_input as MI

HALF = F(1, 2)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def vadd(*vs):
    return tuple(sum(c, F(0)) for c in zip(*vs))


def vscale(c, v):
    return tuple(F(c) * x for x in v)


def integral(x):
    return F(x).denominator == 1


# ----------------------------------------------------------------------- lattice shells
def _shell8(shift, norm):
    """All x = p + shift (p in E8) with x.x == norm, as Fraction 8-tuples."""
    s4 = [int(4 * F(c)) for c in shift]
    assert all(F(c) * 4 == v for c, v in zip(shift, s4)), "shift must have denominator <= 4"
    target = int(16 * F(norm))
    assert F(target, 16) == F(norm)
    rmax = isqrt(target)
    out = []
    for parity in (0, 2):  # 4p = 0 mod 4 (integral p) or 2 mod 4 (half-integral p)
        cand = []
        for c in s4:
            vals = []
            for X in range(-rmax, rmax + 1):
                if (X - c - parity) % 4 == 0:
                    vals.append(X)
            cand.append(vals)
        if any(not vals for vals in cand):
            continue
        suffix = [0] * 9
        for i in range(7, -1, -1):
            suffix[i] = suffix[i + 1] + min(v * v for v in cand[i])

        def walk(i, acc, n2, psum4):
            if n2 + suffix[i] > target:
                return
            if i == 8:
                if n2 == target and psum4 % 8 == 0:
                    out.append(tuple(F(v, 4) for v in acc))
                return
            for X in cand[i]:
                acc.append(X)
                walk(i + 1, acc, n2 + X * X, psum4 + X - s4[i])
                acc.pop()

        walk(0, [], 0, 0)
    return out


def shell16(shift, norm):
    """All p_sh = p + shift, p in E8 x E8, with p_sh^2 == norm."""
    res = []
    for na in sorted({F(k, 16) for k in range(0, int(16 * norm) + 1)}):
        A = _shell8(shift[:8], na)
        if not A:
            continue
        B = _shell8(shift[8:], F(norm) - na)
        for a in A:
            for b in B:
                res.append(a + b)
    return res


ZERO16 = tuple(F(0) for _ in range(16))
ZERO3 = (F(0), F(0), F(0))


# ----------------------------------------------------------------------- gauge sector
def gauge_roots():
    out = []
    for p in shell16(ZERO16, 2):
        if all(integral(dot(p, V)) for V in (MI.V1, MI.V2, MI.W_FREE, *MI.WILSON.values())):
            out.append(p)
    return out


# ----------------------------------------------------------------------- matter sectors
def untwisted_states():
    states = []
    shell = shell16(ZERO16, 2)
    for i in range(3):
        q = tuple(F(1) if j == i else F(0) for j in range(3))
        for p in shell:
            if not integral(dot(p, MI.V1) - dot(q, MI.TWIST1)):
                continue
            if not integral(dot(p, MI.V2) - dot(q, MI.TWIST2)):
                continue
            if not all(integral(dot(p, W)) for W in MI.WILSON.values()):
                continue
            if not integral(dot(p, MI.W_FREE)):
                continue
            states.append({"sector": (0, 0), "n": (None,) * 6, "w": p,
                           "R": tuple(2 * x for x in q), "osc": None})
    return states


# (k, l): localisation directions, rotated planes (0-based), q_sh, centraliser partner
TWISTED = {
    (1, 0): {"loc": (3, 4, 5, 6), "planes": (1, 2), "qsh": (0, HALF, HALF),
             "partner": ("omega", (5, 6)), "trans": (1, 2), "tau_fix": 4, "tau_flip": (4, 6)},
    (0, 1): {"loc": (1, 2, 5, 6), "planes": (0, 2), "qsh": (HALF, 0, HALF),
             "partner": ("theta", (5, 6)), "trans": (3, 4), "tau_fix": 2, "tau_flip": (2, 6)},
    (1, 1): {"loc": (1, 2, 3, 4), "planes": (0, 1), "qsh": (HALF, HALF, 0),
             "partner": ("theta", (3, 4)), "trans": (5, 6), "tau_fix": 2, "tau_flip": (2, 4)},
}


def local_shift(k, l, n):
    v = vadd(vscale(k, MI.V1), vscale(l, MI.V2))
    for a, na in n.items():
        if na:
            v = vadd(v, vscale(na, MI.WILSON[a]))
    return v


def local_twist(k, l):
    return vadd(vscale(k, MI.TWIST1), vscale(l, MI.TWIST2))


def twisted_states(k, l, n):
    spec = TWISTED[(k, l)]
    Vg, vg = local_shift(k, l, n), local_twist(k, l)
    kind, dirs = spec["partner"]
    if kind == "omega":
        Vh = vadd(MI.V2, *[vscale(n.get(a, 0), MI.WILSON[a]) for a in dirs])
        vh = MI.TWIST2
    else:
        Vh = vadd(MI.V1, *[vscale(n.get(a, 0), MI.WILSON[a]) for a in dirs])
        vh = MI.TWIST1
    centraliser = [(Vg, vg), (Vh, vh)] + [(MI.WILSON[a], ZERO3) for a in spec["trans"]]
    qsh = tuple(F(x) for x in spec["qsh"])
    variants = [(F(3, 2), None)]
    for pl in spec["planes"]:
        variants += [(HALF, (pl, +1)), (HALF, (pl, -1))]
    shells = {}
    out = []
    for norm, osc in variants:
        if norm not in shells:
            shells[norm] = shell16(Vg, norm)
        R = list(qsh)
        if osc is not None:
            R[osc[0]] += -1 if osc[1] > 0 else 1
        R = tuple(R)
        for psh in shells[norm]:
            if all(integral(dot(psh, VV) - dot(R, vv) - HALF * (dot(Vg, VV) - dot(vg, vv)))
                   for VV, vv in centraliser):
                nn = tuple(n.get(a) for a in range(1, 7))
                out.append({"sector": (k, l), "n": nn, "w": psh,
                            "R": tuple(2 * x for x in R), "osc": osc})
    return out


def fixed_tori(k, l):
    spec = TWISTED[(k, l)]
    reps = []
    for bits in product((0, 1), repeat=4):
        n = dict(zip(spec["loc"], bits))
        if n[spec["tau_fix"]] == 0:
            reps.append(n)
    return reps


def tau_partner(k, l, n):
    m = dict(n)
    for a in TWISTED[(k, l)]["tau_flip"]:
        m[a] ^= 1
    return m


def all_states(check_partners=True):
    states = untwisted_states()
    partner_ok = True
    for kl in ((1, 0), (0, 1), (1, 1)):
        for n in fixed_tori(*kl):
            st = twisted_states(kl[0], kl[1], n)
            if check_partners:
                pt = twisted_states(kl[0], kl[1], tau_partner(kl[0], kl[1], n))
                key = lambda s: (s["w"], s["R"])  # noqa: E731
                if sorted(map(key, st)) != sorted(map(key, pt)):
                    partner_ok = False
            states.extend(st)
    return states, partner_ok


# ----------------------------------------------------------------------- irreps
def root_factors(roots):
    """Split the root system into simple factors (connected under non-orthogonality)."""
    left = list(roots)
    facs = []
    while left:
        comp = [left.pop()]
        grew = True
        while grew:
            grew = False
            for r in list(left):
                if any(dot(r, s) != 0 for s in comp):
                    comp.append(r)
                    left.remove(r)
                    grew = True
        facs.append(comp)
    return facs


def group_irreps(states, roots):
    """Connected components of weights (same sector, fixed torus, R', oscillator) under roots."""
    rootset = set(roots)
    buckets = {}
    for s in states:
        buckets.setdefault((s["sector"], s["n"], s["R"], s["osc"]), []).append(s["w"])
    irreps = []
    for key, ws in buckets.items():
        remaining = list(ws)
        while remaining:
            comp = [remaining.pop()]
            grew = True
            while grew:
                grew = False
                for w in list(remaining):
                    if any(tuple(a - b for a, b in zip(w, c)) in rootset for c in comp):
                        comp.append(w)
                        remaining.remove(w)
                        grew = True
            irreps.append({"sector": key[0], "n": key[1], "R": key[2], "osc": key[3],
                           "weights": sorted(comp)})
    return irreps


def projector_out(vectors, span):
    """Orthogonal projection of each vector onto the complement of span (exact Gram-Schmidt)."""
    basis = []
    for s in span:
        v = list(s)
        for b, bb in basis:
            c = dot(v, b) / bb
            v = [x - c * y for x, y in zip(v, b)]
        if any(x != 0 for x in v):
            basis.append((tuple(v), dot(v, v)))
    out = []
    for w in vectors:
        v = list(w)
        for b, bb in basis:
            c = dot(v, b) / bb
            v = [x - c * y for x, y in zip(v, b)]
        out.append(tuple(v))
    return out
