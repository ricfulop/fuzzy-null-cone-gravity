"""Independent heterotic Z2 x Z2 (+ free Z2) orbifold spectrum engine for Audit X23F.

Model inputs are transcribed by this audit from Kappl et al., arXiv:1012.4574v1,
Appendix E, Eqs. (E.1)-(E.5) (PDF sha256 13bac25b3cc57564a044b4f2b8a6268470f248db18bb360d5da279c1d58fd7cf,
read as text through alphaXiv). No code of Track 23F, Track 23D or Audit X23D
is imported or copied.

Conventions (this engine's own):
- E8 x E8 weights are 16-tuples of Fractions; p_sh = p + V_g.
- Left-chiral twisted states carry q_sh = +R_sector/2 (internal components),
  where R(T(1,0)) = (0,1,1), R(T(0,1)) = (1,0,1), R(T(1,1)) = (1,1,0) in
  doubled units, as quoted below Table E.1 of the source.
- R = q_sh - N + Nbar (oscillator occupation numbers); doubled R = 2R.
- Projection phase for h in the centralizer of the constructing element g:
      p_sh.V_h - R.v_h - (1/2)(V_g.V_h - v_g.v_h)  in Z   (zero discrete torsion)
  The variant is fixed by matching the 92-irrep / 178-weight benchmark and the
  rep content of every fixed point of Table E.2 (see spectrum_match in reproduce).
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

h = F(1, 2)
q = F(1, 4)


def vec(a, b):
    return tuple(F(x) for x in a) + tuple(F(x) for x in b)


# ---- (E.1) shifts, (E.2) Wilson lines, (E.3)-(E.4) free action ----
V1 = vec([-h, -h, 0, 0, 0, 0, 0, 0], [0] * 8)
V2 = vec([0, h, -h, 0, 0, 0, 0, 0], [0] * 8)
W1 = vec([0] * 8, [0] * 8)
W3 = vec([3 * h, h, h, h, h, h, h, -h], [0, 0, h, h, h, h, 1, 1])
W5 = vec([F(-7, 4), F(7, 4), F(-1, 4), F(-3, 4), q, q, q, F(-3, 4)],
         [F(-3, 4), F(5, 4), F(-5, 4), F(-5, 4), q, q, F(-3, 4), F(5, 4)])
W6 = vec([3 * h, h, -3 * h, -h, -h, -3 * h, h, h],
         [-3 * h, -h, -h, 3 * h, -3 * h, -h, -3 * h, 3 * h])
W2 = W6
W4 = W6
WL = {1: W1, 2: W2, 3: W3, 4: W4, 5: W5, 6: W6}
Wfree = tuple(F(3, 2) * x for x in W2)        # (E.4): W = (W2+W4+W6)/2 = 3/2 W2
v1 = (F(0), h, -h)                              # twist vectors (internal)
v2 = (-h, F(0), h)
T_ANOM_SOURCE = W3                              # (3.9): t_anom = W3 + lattice
T_X_SOURCE = vec([4, 0, 10, -10, -10, -10, -10, -10], [-10, 0, 5, 5, -5, 15, -10, 0])  # (3.12)
G_ANOM = (0, 0, 0, 0, 1, 0, 0, 0)               # (E.5): (k,l;n1..n6) = (0,0;0,0,1,0,0,0)

ZERO16 = tuple(F(0) for _ in range(16))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scal(c, a):
    return tuple(F(c) * x for x in a)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def isint(x):
    return F(x).denominator == 1


# ---- E8 x E8 lattice enumeration ----

def _half_candidates(Vh, norm2):
    """All p in E8 with |p + Vh|^2 <= norm2; returns list of (p_sh_half, norm)."""
    out = []
    bound = norm2
    for halfint in (False, True):
        cands = []
        for i in range(8):
            lst = []
            off = h if halfint else F(0)
            lo = int((-Vh[i] - 3) // 1) - 1
            for n in range(lo, lo + 8):
                p = F(n) + off
                s = p + Vh[i]
                if s * s <= bound:
                    lst.append(p)
            cands.append(lst)
        # DFS with pruning
        def rec(i, acc, nrm, ssum):
            if nrm > bound:
                return
            if i == 8:
                if (ssum % 2) == 0:
                    out.append((tuple(acc), nrm))
                return
            for p in cands[i]:
                s = p + Vh[i]
                acc.append(s)
                rec(i + 1, acc, nrm + s * s, ssum + p)
                acc.pop()
        rec(0, [], F(0), F(0))
    return out


def shifted_vectors(V, norm2):
    """All p_sh = p + V with p in E8xE8 and |p_sh|^2 == norm2."""
    A = _half_candidates(V[:8], norm2)
    B = _half_candidates(V[8:], norm2)
    byn = {}
    for b, nb in B:
        byn.setdefault(nb, []).append(b)
    res = []
    for a, na in A:
        rest = norm2 - na
        for b in byn.get(rest, []):
            res.append(a + b)
    return res


# ---- gauge group ----

def gauge_roots():
    roots = []
    for p in shifted_vectors(ZERO16, F(2)):
        if all(isint(dot(p, X)) for X in (V1, V2, W3, W5, W6, Wfree)):
            roots.append(p)
    return roots


# ---- sectors ----

SECTORS = {(1, 0): (1, 2), (0, 1): (0, 2), (1, 1): (0, 1)}   # twisted planes (0-based)
QSH = {(1, 0): (F(0), h, h), (0, 1): (h, F(0), h), (1, 1): (h, h, F(0))}


def fixed_points(sec):
    """Representative constructing translations (n1..n6), None = unlocalised (*)."""
    out = []
    if sec == (1, 0):
        for n3, n5, n6 in product((0, 1), repeat=3):
            out.append((None, None, n3, 0, n5, n6))
    elif sec == (0, 1):
        for n1, n5, n6 in product((0, 1), repeat=3):
            out.append((n1, 0, None, None, n5, n6))
    else:
        for n1, n3, n4 in product((0, 1), repeat=3):
            out.append((n1, 0, n3, n4, None, None))
    return out


def local_shift(sec, n):
    k, l = sec
    V = add(scal(k, V1), scal(l, V2))
    for a in range(6):
        if n[a]:
            V = add(V, scal(n[a], WL[a + 1]))
    return V


def local_twist(sec):
    k, l = sec
    return tuple(k * a + l * b for a, b in zip(v1, v2))


def centralizer(sec, n):
    """Generators (V_h, v_h) of the centralizer of g = (theta^k omega^l, n.e)."""
    Vg = local_shift(sec, n)
    vg = local_twist(sec)
    z3 = (F(0),) * 3
    gens = [(Vg, vg)]
    if sec == (1, 0):
        Vo = add(V2, add(scal(n[4], W5), scal(n[5], W6)))
        gens += [(Vo, v2), (W1, z3), (W2, z3)]
    elif sec == (0, 1):
        Vt = add(V1, add(scal(n[4], W5), scal(n[5], W6)))
        gens += [(Vt, v1), (W3, z3), (W4, z3)]
    else:
        Vt = add(V1, add(scal(n[2], W3), scal(n[3], W4)))
        gens += [(Vt, v1), (W5, z3), (W6, z3)]
    return Vg, vg, gens


def oscillators(sec):
    """(label, N_L, dR) with dR the change of R from one oscillator."""
    res = [("none", F(0), (F(0),) * 3)]
    for pl in SECTORS[sec]:
        d = [F(0)] * 3
        d[pl] = F(-1)
        res.append(("a%d" % (pl + 1), h, tuple(d)))       # holomorphic: R -> R-1
        d2 = [F(0)] * 3
        d2[pl] = F(1)
        res.append(("a%dbar" % (pl + 1), h, tuple(d2)))   # antiholomorphic: R -> R+1
    return res


def twisted_states(sec, n, vac_coeff=F(1, 2), rsign=1):
    Vg, vg, gens = centralizer(sec, n)
    dc = F(1, 4)  # two Z2-twisted planes: 2 * (1/2)(1/2)(1/2)
    states = []
    for lab, NL, dR in oscillators(sec):
        target = 2 * (1 - dc - NL)          # p_sh^2 = 2(1 - dc - N_L)
        R = tuple(a + b for a, b in zip(QSH[sec], dR))
        for psh in shifted_vectors(Vg, target):
            ok = True
            for Vh, vh in gens:
                ph = dot(psh, Vh) - rsign * dot(R, vh) - vac_coeff * (dot(Vg, Vh) - dot(vg, vh))
                if not isint(ph):
                    ok = False
                    break
            if ok:
                states.append({"sector": sec, "n": n, "osc": lab, "R2": tuple(int(2 * x) for x in R),
                               "psh": psh})
    return states


def untwisted_states():
    states = []
    qv = {0: (F(1), F(0), F(0)), 1: (F(0), F(1), F(0)), 2: (F(0), F(0), F(1))}
    for i in range(3):
        for p in shifted_vectors(ZERO16, F(2)):
            c1 = dot(p, V1) - dot(qv[i], v1)
            c2 = dot(p, V2) - dot(qv[i], v2)
            if isint(c1) and isint(c2) and all(isint(dot(p, X)) for X in (W3, W5, W6, Wfree)):
                states.append({"sector": (0, 0), "n": (None,) * 6, "osc": "U%d" % (i + 1),
                               "R2": tuple(int(2 * x) for x in qv[i]), "psh": p})
    return states


def all_states(vac_coeff=F(1, 2), rsign=1):
    st = untwisted_states()
    for sec in ((1, 0), (0, 1), (1, 1)):
        for n in fixed_points(sec):
            st += twisted_states(sec, n, vac_coeff, rsign)
    return st


# ---- group theory of the unbroken algebra ----

def root_factors(roots):
    """Split roots into simple factors by connectivity (non-orthogonality)."""
    rs = list(roots)
    comp = {}
    cid = 0
    for r in rs:
        if r in comp:
            continue
        stack = [r]
        comp[r] = cid
        while stack:
            a = stack.pop()
            for b in rs:
                if b not in comp and dot(a, b) != 0:
                    comp[b] = cid
                    stack.append(b)
        cid += 1
    facs = {}
    for r, c in comp.items():
        facs.setdefault(c, []).append(r)
    return list(facs.values())


def project_out(vecs, basis):
    """Orthogonal projection of each vector onto the complement of span(basis)."""
    # Gram-Schmidt over Q
    ortho = []
    for b in basis:
        w = b
        for o in ortho:
            w = sub(w, scal(dot(w, o) / dot(o, o), o))
        if any(x != 0 for x in w):
            ortho.append(w)
    out = []
    for v in vecs:
        w = v
        for o in ortho:
            w = sub(w, scal(dot(w, o) / dot(o, o), o))
        out.append(w)
    return out, ortho


def irreps(states, roots):
    """Group states into irreps: same (sector, n, osc, R2) and connected by roots."""
    groups = {}
    for s in states:
        key = (s["sector"], s["n"], s["osc"], s["R2"])
        groups.setdefault(key, []).append(s["psh"])
    rootset = set(roots)
    out = []
    for key, ws in groups.items():
        wset = list(ws)
        seen = set()
        for w in wset:
            if w in seen:
                continue
            comp = [w]
            seen.add(w)
            stack = [w]
            while stack:
                a = stack.pop()
                for r in roots:
                    b = add(a, r)
                    if b in wset and b not in seen:
                        seen.add(b)
                        comp.append(b)
                        stack.append(b)
            out.append({"sector": key[0], "n": key[1], "osc": key[2], "R2": key[3],
                        "weights": sorted(comp)})
    return out
