"""Independent Z2 x Z2 (+ freely acting Z2) heterotic orbifold spectrum engine (Audit X23D).

Written from scratch for this audit; no code from Track 23D was imported, copied or read
while writing it. Conventions (stated so an auditor can change them):

* E8 x E8 lattice: each factor is {p in Z^8 or (Z+1/2)^8 : sum p even}.
* Twists v1 = (0, 1/2, -1/2), v2 = (-1/2, 0, 1/2) on the three complex planes.
* Constructing element g = (theta^k omega^l, n_alpha e_alpha); local shift
  V_g = k V1 + l V2 + sum n_alpha W_alpha with the literal representatives of the source.
* Left movers: p_sh = p + V_g, massless iff p_sh^2/2 + N - 1 + dc = 0, dc = 1/4 for a
  Z2 twist acting on two planes (twisted), dc = 0 untwisted.
* Right movers (bosonic component of the left-chiral multiplet): q_sh = q + v_g with
  q_sh^2 = 1/2 (twisted) and the positive solution: T(1,0) -> (0,1/2,1/2),
  T(0,1) -> (1/2,0,1/2), T(1,1) -> (1/2,1/2,0); untwisted U_i -> e_i.
* H-momentum R = q_sh - N + Nbar (N, Nbar: left-moving oscillator numbers), and the
  integer R charge used in the source is R' = 2R.
* Projection for every generator h of the centraliser Z(g):
      p_sh.V_h - R.v_h - (1/2)(V_g.V_h - v_g.v_h) = 0 mod 1,
  zero discrete torsion.  The free translation tau = (e2+e4+e6)/2 with embedding
  W = (3/2) W2 acts freely on every fixed torus; it pairs fixed tori and adds the
  projection p.W in Z on untwisted states.  For twisted sectors one representative
  of each tau orbit is kept (n4 = 0 for T(1,0), n2 = 0 for T(0,1) and T(1,1)); the
  partner is computed too, and the two projected weight sets are compared.
"""
from fractions import Fraction as Fr
from itertools import product
import sys

sys.setrecursionlimit(10000)
H = Fr(1, 2)


def fv(xs):
    return tuple(Fr(x) for x in xs)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), Fr(0))


def add(*vs):
    out = [Fr(0)] * len(vs[0])
    for v in vs:
        for i, x in enumerate(v):
            out[i] += x
    return tuple(out)


def scal(c, v):
    return tuple(Fr(c) * x for x in v)


def is_int(x):
    return Fr(x).denominator == 1


def in_e8(v8):
    """Membership of an 8-vector in the E8 root lattice."""
    if all(is_int(x) for x in v8):
        pass
    elif all(is_int(x - H) for x in v8):
        pass
    else:
        return False
    return is_int(sum(v8, Fr(0)) / 2)


def in_lattice(v16):
    return in_e8(v16[:8]) and in_e8(v16[8:])


def e8_coset_points(shift8, maxnorm):
    """All x = p + shift with p in E8 and x.x <= maxnorm, returned as {norm: [x,...]}."""
    out = {}
    for half in (Fr(0), H):
        # candidate values for each coordinate of p
        cand = []
        r = int(float(maxnorm) ** 0.5) + 2
        for s in shift8:
            vals = []
            c = -int(s)  # centre the window on -s (|p + s| small)
            for m in range(c - r - 1, c + r + 2):
                p = Fr(m) + half
                x = p + s
                if x * x <= maxnorm:
                    vals.append((p, x))
            cand.append(vals)

        def rec(i, psum, norm, xs):
            if norm > maxnorm:
                return
            if i == 8:
                if is_int(psum / 2):
                    out.setdefault(norm, []).append(tuple(xs))
                return
            for p, x in cand[i]:
                rec(i + 1, psum + p, norm + x * x, xs + [x])

        rec(0, Fr(0), Fr(0), [])
    return out


def shifted_vectors(shift16, norm):
    """All p_sh = p + shift (p in E8 x E8) with p_sh^2 == norm exactly."""
    a = e8_coset_points(shift16[:8], norm)
    b = e8_coset_points(shift16[8:], norm)
    res = []
    for na, la in a.items():
        nb = norm - na
        if nb in b:
            for xa in la:
                for xb in b[nb]:
                    res.append(xa + xb)
    return res


class Model:
    def __init__(self, V1, V2, W, Wfree, v1, v2):
        self.V1, self.V2 = fv(V1), fv(V2)
        self.W = {a: fv(w) for a, w in W.items()}  # alpha = 1..6
        self.Wfree = fv(Wfree)
        self.v1, self.v2 = fv(v1), fv(v2)
        self.zero16 = tuple([Fr(0)] * 16)
        self.zero3 = tuple([Fr(0)] * 3)

    # ---- local data -------------------------------------------------------------
    def Vg(self, k, l, n):
        """n: dict alpha -> 0/1"""
        v = add(scal(k, self.V1), scal(l, self.V2))
        for a, na in n.items():
            if na:
                v = add(v, scal(na, self.W[a]))
        return v

    def vg(self, k, l):
        return add(scal(k, self.v1), scal(l, self.v2))

    # ---- gauge group ------------------------------------------------------------
    def roots(self):
        out = []
        for p in shifted_vectors(self.zero16, Fr(2)):
            if not is_int(dot(p, self.V1)) or not is_int(dot(p, self.V2)):
                continue
            if not all(is_int(dot(p, w)) for w in self.W.values()):
                continue
            if not is_int(dot(p, self.Wfree)):
                continue
            out.append(p)
        return out

    # ---- untwisted matter ---------------------------------------------------------
    def untwisted(self):
        states = []
        roots2 = shifted_vectors(self.zero16, Fr(2))
        for i in range(3):
            q = [Fr(0)] * 3
            q[i] = Fr(1)
            q = tuple(q)
            for p in roots2:
                if not is_int(dot(p, self.V1) - dot(q, self.v1)):
                    continue
                if not is_int(dot(p, self.V2) - dot(q, self.v2)):
                    continue
                if not all(is_int(dot(p, w)) for w in self.W.values()):
                    continue
                if not is_int(dot(p, self.Wfree)):
                    continue
                states.append(dict(sector='U%d' % (i + 1), k=0, l=0, n={}, psh=p,
                                   qsh=q, osc=None, R=q))
        return states

    # ---- twisted matter -----------------------------------------------------------
    SECTORS = {
        # (k,l): (localisation directions, rotated planes, q_sh, centraliser recipe)
        (1, 0): dict(loc=(3, 4, 5, 6), planes=(1, 2), qsh=(0, H, H), trans=(1, 2),
                     other=('omega', (5, 6))),
        (0, 1): dict(loc=(1, 2, 5, 6), planes=(0, 2), qsh=(H, 0, H), trans=(3, 4),
                     other=('theta', (5, 6))),
        (1, 1): dict(loc=(1, 2, 3, 4), planes=(0, 1), qsh=(H, H, 0), trans=(5, 6),
                     other=('theta', (3, 4))),
    }

    def twisted_sector(self, k, l, n):
        """Projected massless left-chiral states of constructing element (k,l;n)."""
        spec = self.SECTORS[(k, l)]
        Vg = self.Vg(k, l, n)
        vg = self.vg(k, l)
        qsh = fv(spec['qsh'])
        # centraliser generators h: (V_h, v_h)
        gens = []
        kind, dirs = spec['other']
        if kind == 'omega':
            Vh = add(self.V2, *[scal(n.get(a, 0), self.W[a]) for a in dirs])
            gens.append((Vh, self.v2))
        else:
            Vh = add(self.V1, *[scal(n.get(a, 0), self.W[a]) for a in dirs])
            gens.append((Vh, self.v1))
        gens.append((Vg, vg))
        for a in spec['trans']:
            gens.append((self.W[a], self.zero3))
        states = []
        # oscillator-free states and oscillator states (N = 1/2)
        options = [(Fr(3, 2), None)]
        for pl in spec['planes']:
            for sgn in (+1, -1):  # +1: holomorphic (N), -1: antiholomorphic (Nbar)
                options.append((Fr(1, 2), (pl, sgn)))
        cache = {}
        for norm, osc in options:
            if norm not in cache:
                cache[norm] = shifted_vectors(Vg, norm)
            R = list(qsh)
            if osc is not None:
                pl, sgn = osc
                R[pl] += Fr(-1) if sgn > 0 else Fr(1)
            R = tuple(R)
            for psh in cache[norm]:
                ok = True
                for Vh, vh in gens:
                    ph = dot(psh, Vh) - dot(R, vh) - H * (dot(Vg, Vh) - dot(vg, vh))
                    if not is_int(ph):
                        ok = False
                        break
                if ok:
                    states.append(dict(sector='T%d%d' % (k, l), k=k, l=l, n=dict(n),
                                       psh=psh, qsh=qsh, osc=osc, R=R))
        return states

    def fixed_tori(self, k, l, representative=True):
        loc = self.SECTORS[(k, l)]['loc']
        out = []
        for bits in product((0, 1), repeat=4):
            n = dict(zip(loc, bits))
            if representative:
                # tau shifts n2,n4,n6 -> keep n4 = 0 (T10) or n2 = 0 (T01, T11)
                if (k, l) == (1, 0) and n[4] != 0:
                    continue
                if (k, l) in ((0, 1), (1, 1)) and n[2] != 0:
                    continue
            out.append(n)
        return out

    @staticmethod
    def tau_partner(k, l, n):
        m = dict(n)
        if (k, l) == (1, 0):
            m[4] ^= 1
            m[6] ^= 1
        elif (k, l) == (0, 1):
            m[2] ^= 1
            m[6] ^= 1
        else:
            m[2] ^= 1
            m[4] ^= 1
        return m

    def spectrum(self):
        st = self.untwisted()
        for kl in ((1, 0), (0, 1), (1, 1)):
            for n in self.fixed_tori(*kl):
                st.extend(self.twisted_sector(kl[0], kl[1], n))
        return st
