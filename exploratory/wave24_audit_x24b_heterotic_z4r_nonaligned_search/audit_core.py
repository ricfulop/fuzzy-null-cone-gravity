"""Audit X24B core: exact D-terms, stabiliser lattice, remnant phases, anomalies, mass patterns.

Independent of Track 24B's code.  Inputs: this audit's spectrum engine (spec_engine.py), the
Table E.2 labels (labels.py) and the 24B witness data copied to data/witness_24b.json.
"""
import json
import os
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd

import labels as L
import spec_engine as E

HERE = os.path.dirname(os.path.abspath(__file__))
MATTER = {"q": ["q1", "q2", "q3"], "ub": ["ub1", "ub2", "ub3"], "db": ["db1", "db2", "db3"],
          "l": ["l1", "l2", "l3"], "eb": ["eb1", "eb2", "eb3"]}
MATTER15 = [n for v in MATTER.values() for n in v]
HB = ["hb%d" % i for i in range(1, 7)]
H = ["h%d" % i for i in range(1, 7)]
DB = ["deltab%d" % i for i in range(1, 4)]
DL = ["delta%d" % i for i in range(1, 4)]
W_DISC = (2, 2, 2, 0, 0, 0, 0, 0, 0)       # superpotential: R' = 2 mod 4 in every plane
ORDERS = L.DISC_ORDER                       # (4,4,4,2,2,2,2,2,2)
GROUPS = ("SU3c", "SU2L", "SU3h", "SLOT4", "SLOT5")   # SLOT4 = SU(2)_z, SLOT5 = SU(2)_y


@lru_cache(maxsize=1)
def model():
    return L.build()


def fields():
    return model()["fields"]


def disc(name):
    return L.discrete(fields()[name])


# ---------------------------------------------------------------- hidden blocks and axes
BLOCKS = {"x": ("SU3h", "x1", 3), "y": ("SLOT5", "y1", 2), "z": ("SLOT4", "z1", 2)}


def block_of(name):
    for pre in ("xb", "x", "y", "z"):
        if name.startswith(pre) and name[len(pre):].isdigit():
            return ("x" if pre in ("x", "xb") else pre), (-1 if pre == "xb" else 1)
    return None


@lru_cache(maxsize=None)
def axes(name):
    """Weights of a hidden-block field ordered by the 24B axis convention (sorted labels of the
    block reference; antitriplets use the dual weight)."""
    blk, sign = block_of(name)
    ref = fields()[BLOCKS[blk][1]]
    labels_ = sorted(tuple(a - b for a, b in zip(w, ref["pab"])) for w in ref["weights"])
    f = fields()[name]
    bylab = {tuple(sign * (a - b) for a, b in zip(w, f["pab"])): w for w in f["weights"]}
    assert set(bylab) == set(labels_)
    return tuple(bylab[lab] for lab in labels_)


# ---------------------------------------------------------------- witness input
def load_witness():
    with open(os.path.join(HERE, "data", "witness_24b.json"), encoding="utf-8") as fh:
        w = json.load(fh)
    pts = {}
    for n, dirs in w["Dflat"]["directions"].items():
        pts[n] = (F(w["Dflat"]["norms_squared"][n]), tuple(F(x) for x in dirs))
    return w, pts


def dflat_check(pts, sign=+1):
    """Exact moment map at the point. Returns Cartan residual (16), hidden moment matrices."""
    T = model()["T"]
    M16 = [F(0)] * 16
    mats = {"x": [[F(0)] * 3 for _ in range(3)], "y": [[F(0)] * 2 for _ in range(2)],
            "z": [[F(0)] * 2 for _ in range(2)]}
    for n, (n2, d) in pts.items():
        dd = sum(x * x for x in d)
        assert dd == 1, n
        f = fields()[n]
        b = block_of(n)
        if b is None:
            assert len(d) == 1 and len(f["weights"]) == 1
            M16 = [a + n2 * c for a, c in zip(M16, f["weights"][0])]
            continue
        blk, sg = b
        ws = axes(n)
        for a, w in enumerate(ws):
            M16 = [m + n2 * d[a] * d[a] * c for m, c in zip(M16, w)]
        m = mats[blk]
        for i in range(len(d)):
            for j in range(len(d)):
                m[i][j] += sg * n2 * d[i] * d[j]
    resid = [m + sign * t for m, t in zip(M16, T)]
    offdiag = {k: [(i, j, m[i][j]) for i in range(len(m)) for j in range(len(m)) if i != j and m[i][j] != 0]
               for k, m in mats.items()}
    traceless = {k: all(m[i][i] == m[0][0] for i in range(len(m))) and not offdiag[k] for k, m in mats.items()}
    return {"cartan_residual": resid, "moments": mats, "offdiag_nonzero": offdiag, "traceless_zero": traceless}


def individual_offdiag(pts):
    out = {}
    for n, (n2, d) in pts.items():
        if block_of(n) and sum(1 for x in d if x != 0) > 1:
            sg = block_of(n)[1]
            out[n] = {"%d%d" % (i + 1, j + 1): sg * n2 * d[i] * d[j]
                      for i in range(len(d)) for j in range(i + 1, len(d)) if d[i] * d[j] != 0}
    return out


# ---------------------------------------------------------------- hidden invariants
def hidden_names():
    names = [n for n, f in fields().items() if f["rep"][:2] == ["1", "1"] and
             E.dot(f["pab"], model()["gens"]["q_Y"]) == 0]
    return sorted(names)


def invariant_generators():
    """All generators of hidden-invariant polynomials in the Y = 0 SM singlets (first fundamental
    theorem): singlets, x xbar pairings, x x x and xb xb xb determinants, y y and z z brackets."""
    names = hidden_names()
    singles = [n for n in names if block_of(n) is None]
    xs = sorted(n for n in names if block_of(n) == ("x", 1))
    xbs = sorted(n for n in names if block_of(n) == ("x", -1))
    ys = sorted(n for n in names if block_of(n) and block_of(n)[0] == "y")
    zs = sorted(n for n in names if block_of(n) and block_of(n)[0] == "z")
    gens = [(n,) for n in singles]
    gens += [(a, b) for a in xs for b in xbs]
    gens += list(combinations(xs, 3)) + list(combinations(xbs, 3))
    gens += list(combinations(ys, 2)) + list(combinations(zs, 2))
    return gens


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def invariant_value_dirs(gen, pts):
    """Value of an invariant generator on the unit directions (zero iff the invariant vanishes)."""
    if any(n not in pts for n in gen):
        return F(0)
    d = [pts[n][1] for n in gen]
    if len(gen) == 1:
        return F(1)
    if len(gen) == 2 and block_of(gen[0])[0] == "x":
        return sum(a * b for a, b in zip(d[0], d[1]))
    if len(gen) == 2:
        return d[0][0] * d[1][1] - d[0][1] * d[1][0]
    return det3(*d)


# ---------------------------------------------------------------- characters and lattices
@lru_cache(maxsize=1)
def denom():
    den = 1
    for f in fields().values():
        for x in f["pab"]:
            den = den * x.denominator // gcd(den, x.denominator)
    return den


def char_of(names):
    """Integer character: (den * U(1) projection (16), R' (3), discrete Z2s (6)) of a product."""
    den = denom()
    v = [0] * 25
    for n in names:
        f = fields()[n]
        for i, x in enumerate(f["pab"]):
            v[i] += int(x * den)
        d = disc(n)
        for j in range(9):
            v[16 + j] += d[j]
    return v


def hnf(rows):
    """Row-style Hermite echelon form of an integer lattice (list of int lists)."""
    A = [list(r) for r in rows if any(r)]
    if not A:
        return []
    ncol = len(A[0])
    out = []
    for c in range(ncol):
        while True:
            nz = [r for r in A if r[c] != 0]
            if len(nz) <= 1:
                break
            nz.sort(key=lambda r: abs(r[c]))
            p = nz[0]
            for r in nz[1:]:
                q = r[c] // p[c]
                for k in range(ncol):
                    r[k] -= q * p[k]
            A = [r for r in A if any(r)]
        piv = [r for r in A if r[c] != 0]
        if piv:
            p = piv[0]
            if p[c] < 0:
                p[:] = [-x for x in p]
            out.append(p)
            A = [r for r in A if r is not p]
    for i, p in enumerate(out):  # reduce above pivots
        c = next(k for k, x in enumerate(p) if x != 0)
        for q in out[:i]:
            m = q[c] // p[c]
            if m:
                q[:] = [a - m * b for a, b in zip(q, p)]
    return out


def member(v, H):
    v = list(v)
    for p in H:
        c = next(k for k, x in enumerate(p) if x != 0)
        if v[c] % p[c] != 0:
            return False
        m = v[c] // p[c]
        if m:
            v = [a - m * b for a, b in zip(v, p)]
    return not any(v)


def torsion_rows():
    rows = []
    for j, m in enumerate(ORDERS):
        r = [0] * 25
        r[16 + j] = m
        rows.append(r)
    return rows


def w_char():
    return [0] * 16 + list(W_DISC)


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


# ---------------------------------------------------------------- phases of explicit elements
def theta_phase(e):
    return F(sum(e[:3]), 4)


def disc_phase(e, d):
    return sum((F(ei * di, m) for ei, di, m in zip(e, d, ORDERS)), F(0))


def weight_phase(t, e, w, d):
    return (E.dot(t, w) + disc_phase(e, d)) % 1


def field_phases(t, e, name):
    f = fields()[name]
    d = disc(name)
    return [weight_phase(t, e, w, d) for w in f["weights"]]


def multiplicity(f, g):
    dims = {"1": 1, "2": 2, "3": 3, "3b": 3}
    rep = dict(zip(GROUPS, f["rep"]))
    if rep[g] == "1":
        return 0, 0
    two_l = 1
    other = 1
    for h in GROUPS:
        if h != g:
            other *= dims[rep[h]]
    return two_l, other


def anomaly_phases(t, e):
    """Mixed G-G-g instanton phases (mod 1) for the five non-abelian factors; non-abelian Cartan
    parts of t are dropped (connected gauge elements are anomaly free), so the U(1) projection
    pab is used.  Fermion phase = boson phase - theta phase; gauginos carry the theta phase."""
    th = theta_phase(e)
    adj2l = {"SU3c": 6, "SU2L": 4, "SU3h": 6, "SLOT4": 4, "SLOT5": 4}
    out = {}
    for g in GROUPS:
        tot = adj2l[g] * th
        for n, f in fields().items():
            two_l, other = multiplicity(f, g)
            if not two_l:
                continue
            ph = E.dot(t, f["pab"]) + disc_phase(e, disc(n)) - th
            tot += two_l * other * ph
        out[g] = tot % 1
    return out


def instanton_character(g):
    """Integer character (same units as char_of) of the G-instanton 't Hooft vertex: sum over
    fermion zero modes; gauginos carry R' = 1 in every plane.  Phase of element (t,e) on it is
    the mixed anomaly phase A_G(t,e)."""
    den = denom()
    adj2l = {"SU3c": 6, "SU2L": 4, "SU3h": 6, "SLOT4": 4, "SLOT5": 4}
    v = [0] * 25
    for j in range(3):
        v[16 + j] += adj2l[g]
    for n, f in fields().items():
        two_l, other = multiplicity(f, g)
        if not two_l:
            continue
        k = two_l * other
        for i, x in enumerate(f["pab"]):
            v[i] += k * int(x * den)
        d = disc(n)
        for j in range(9):
            v[16 + j] += k * (d[j] - (1 if j < 3 else 0))
    return v
