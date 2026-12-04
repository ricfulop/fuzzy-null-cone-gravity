"""Wave 19 Track 19A: SU(2) and SU(3) tops over the F2 fiber (own code).

Conventions (identical to X18A fivefold.py, commit 3dd2915):
  fiber rays  x=(1,0), t=(-1,0), y=(0,1), s=(0,-1);
  coefficient b_m multiplies x^(m1+1) t^(1-m1) y^(m2+1) s^(1-m2), m in {-1,0,1}^2,
  with the 1807.01320 labels b1=(1,1) b2=(1,0) b3=(1,-1) b5=(0,1) b6=(0,0)
  b7=(0,-1) b8=(-1,1) b9=(-1,0) b10=(-1,-1).
  Coefficient classes (1807.01320 eq:coefficients_F2_classes_noTop): [b_m] = Kbar + m1 (Kbar - S9) + m2 (Kbar - S7).

A top over a base divisor W is fixed by its height-one slice Q (a lattice polygon
containing 0; 0 is the affine node).  The exceptional coordinate of the point u
appears in b_m with exponent ord_Q(m) + <m,u>, ord_Q(m) = max_{u in Q} (-<m,u>),
so b_m = w^ord_Q(m) d_m and [d_m] = [b_m] - ord_Q(m) W.

Classes are 5-tuples of Fractions over the symbols (Kbar, S7, S9, W2, W3).
"""
from fractions import Fraction as Fr
from itertools import product

FIBER = {"x": (1, 0), "t": (-1, 0), "y": (0, 1), "s": (0, -1)}
FIBER_ORDER = ("x", "y", "t", "s")          # counter-clockwise
LABEL = {(1, 1): 1, (1, 0): 2, (1, -1): 3, (0, 1): 5, (0, 0): 6, (0, -1): 7,
         (-1, 1): 8, (-1, 0): 9, (-1, -1): 10}
MS = sorted(LABEL, key=lambda m: LABEL[m])
SYMS = ("Kbar", "S7", "S9", "W2", "W3")


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def b_class(m):
    """[b_m] as (Kbar, S7, S9, W2, W3) coefficients."""
    m1, m2 = m
    return (Fr(1 + m1 + m2), Fr(-m2), Fr(-m1), Fr(0), Fr(0))


def ord_q(Q, m):
    return max(-dot(m, u) for u in Q)


def exc_exponent(Q, m, u):
    return ord_q(Q, m) + dot(m, u)


def d_class(m, Q2=((0, 0),), Q3=((0, 0),)):
    b = b_class(m)
    return (b[0], b[1], b[2], b[3] - ord_q(Q2, m), b[4] - ord_q(Q3, m))


def width(Q, m):
    """ord(m) + ord(-m) = lattice width of Q in direction m."""
    return ord_q(Q, m) + ord_q(Q, (-m[0], -m[1]))


def translate(Q, c):
    return tuple(sorted((u[0] + c[0], u[1] + c[1]) for u in Q))


def normalize(Q):
    """Translation class representative: shift the lexicographic minimum to 0."""
    q0 = min(Q)
    return translate(Q, (-q0[0], -q0[1]))


# ---------------------------------------------------------------- enumeration
ALLOWED_EDGE_DIRS = {(1, 0), (0, 1), (1, 1), (1, -1)}


def _primitive(v):
    from math import gcd
    g = gcd(abs(v[0]), abs(v[1]))
    return (v[0] // g, v[1] // g), g


def _edge_ok(a, b):
    d, g = _primitive((b[0] - a[0], b[1] - a[1]))
    if g != 1:
        return False
    if d[0] < 0 or (d[0] == 0 and d[1] < 0):
        d = (-d[0], -d[1])
    return d in ALLOWED_EDGE_DIRS


def su2_tops():
    """Segments {0,u}, u primitive with lattice length 1 in an allowed direction,
    up to translation ({0,u} ~ {0,-u})."""
    out = set()
    for u in product((-1, 0, 1), repeat=2):
        if u != (0, 0) and _edge_ok((0, 0), u):
            out.add(normalize(((0, 0), u)))
    return sorted(out)


def su3_tops():
    """Lattice triangles with three lattice points, all edges primitive and in
    allowed directions, up to translation."""
    pts = [p for p in product(range(-1, 2), repeat=2)]
    out = set()
    for a in pts:
        for b in pts:
            tri = {(0, 0), a, b}
            if len(tri) != 3:
                continue
            (p, q, r) = sorted(tri)
            area2 = abs((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
            if area2 != 1:          # unimodular triangle: exactly 3 lattice points
                continue
            if all(_edge_ok(u, v) for u, v in ((p, q), (q, r), (p, r))):
                out.add(normalize((p, q, r)))
    return sorted(out)


# ---------------------------------------------------------------- D4 action
D4 = [((1, 0), (0, 1)), ((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((-1, 0), (0, -1)),
      ((0, 1), (1, 0)), ((0, -1), (1, 0)), ((0, 1), (-1, 0)), ((0, -1), (-1, 0))]


def act(g, u):
    return (g[0][0] * u[0] + g[0][1] * u[1], g[1][0] * u[0] + g[1][1] * u[1])


def act_Q(g, Q):
    return normalize(tuple(act(g, u) for u in Q))


def swaps_factors(g):
    """True if g exchanges the two P1 factors (then sigma -> -sigma)."""
    return g[0][0] == 0


def d4_orbits(pairs):
    seen, orbits = set(), []
    for p in pairs:
        if p in seen:
            continue
        orb = sorted({(act_Q(g, p[0]), act_Q(g, p[1])) for g in D4})
        orbits.append(orb)
        seen.update(orb)
    return orbits


def geometric_class(Q2, Q3):
    """(i) SU(2) parallel to a leg of the SU(3) triangle; (ii) parallel to the
    hypotenuse; (iii) perpendicular to the hypotenuse."""
    u = (Q2[1][0] - Q2[0][0], Q2[1][1] - Q2[0][1])
    p, q, r = Q3
    edges = [(q[0] - p[0], q[1] - p[1]), (r[0] - p[0], r[1] - p[1]), (r[0] - q[0], r[1] - q[1])]
    hyp = [e for e in edges if abs(e[0]) == 1 and abs(e[1]) == 1][0]
    if u[0] == 0 or u[1] == 0:
        return "i"
    if u[0] * hyp[1] - u[1] * hyp[0] == 0:
        return "ii"
    return "iii"


# ---------------------------------------------------------------- top fan
class TopFan:
    """3D fan in (fiber lattice) x (height) over one base divisor W.
    Rays: fiber rays at height 0 and top points at height 1.  Maximal cones are
    frozensets of ray names.  Star subdivisions keep it simplicial."""

    def __init__(self, prefix, extra=None):
        import math
        self.prefix = prefix
        self.fiber = dict(FIBER)
        if extra is not None:
            self.fiber[extra[0]] = tuple(extra[1])
        self.ray = {n: (v[0], v[1], 0) for n, v in self.fiber.items()}
        a = prefix + "0"
        self.ray[a] = (0, 0, 1)
        self.point = {(0, 0): a}
        cyc = sorted(self.fiber, key=lambda n: math.atan2(self.fiber[n][1], self.fiber[n][0]))
        k = len(cyc)
        self.cones = {frozenset((a, cyc[i], cyc[(i + 1) % k])) for i in range(k)}

    def has_cone(self, names):
        s = frozenset(names)
        return any(s <= c for c in self.cones)

    def subdivide(self, names, new):
        s = frozenset(names)
        v = tuple(sum(self.ray[n][k] for n in names) for k in range(3))
        self.ray[new] = v
        newc = set()
        for c in self.cones:
            if s <= c:
                for g in s:
                    newc.add((c - {g}) | {new})
            else:
                newc.add(c)
        self.cones = newc
        if v[2] == 1:
            self.point[(v[0], v[1])] = new
        return v

    def two_cones(self):
        out = set()
        for c in self.cones:
            for a in c:
                for b in c:
                    if a < b:
                        out.add((a, b))
        return sorted(out)


def blowup_sequence(Q, prefix, extra=None):
    """Star subdivisions realizing the top with slice Q (0 = affine node).
    Returns (fan, [(center_names, new_name), ...]).  Each new point u is written
    as (v,1) + sum of 1 or 2 fiber rays with v an existing top point and the
    generators spanning an existing cone (hence a transverse complete
    intersection, so Aluffi's blowup formula applies)."""
    fan = TopFan(prefix, extra)
    FIB = fan.fiber
    todo = sorted((u for u in Q if u != (0, 0)), key=lambda u: (abs(u[0]) + abs(u[1]), u))
    seq = []
    k = 1
    while todo:
        progress = False
        for u in list(todo):
            done = False
            for v, vn in sorted(fan.point.items()):
                diff = (u[0] - v[0], u[1] - v[1])
                for r in FIB:                      # d = 2
                    if FIB[r] == diff and fan.has_cone((vn, r)):
                        name = f"{prefix}{k}"
                        fan.subdivide((vn, r), name)
                        seq.append(((vn, r), name))
                        done = True
                        break
                if done:
                    break
                for r1 in FIB:                     # d = 3
                    for r2 in FIB:
                        if r1 < r2 and (FIB[r1][0] + FIB[r2][0], FIB[r1][1] + FIB[r2][1]) == diff \
                                and fan.has_cone((vn, r1, r2)):
                            name = f"{prefix}{k}"
                            fan.subdivide((vn, r1, r2), name)
                            seq.append(((vn, r1, r2), name))
                            done = True
                            break
                    if done:
                        break
                if done:
                    break
            if done:
                todo.remove(u)
                k += 1
                progress = True
        if not progress:
            raise ValueError(f"cannot realize top {Q}")
    return fan, seq


def monomial_exponents(m, fans):
    """Exponents of every toric coordinate in the monomial of b_m (with d_m = 1)."""
    e = {n: dot(m, v) + 1 for n, v in FIBER.items()}
    for fan in fans:
        Q = list(fan.point)
        for u, n in fan.point.items():
            e[n] = exc_exponent(Q, m, u)
    return e


# reference placements (X18A convention), verified against 1807.01320
Y31 = {"Q2": ((-1, 0), (0, 0)), "Q3": ((-1, 1), (0, 0), (0, 1))}      # eq:coefficients_top3x1, eq:coefficients_F2_classes_top3x1
Y32 = {"Q2": ((-1, 0), (0, 0)), "Q3": ((0, 0), (0, 1), (1, 1))}       # Table 4.1

# paper eq:coefficients_F2_classes_top3x1 and Table 4.1 classes, (Kbar, S7, S9, W2, W3)
PAPER_Y31 = {1: (3, -1, -1, -1, 0), 2: (2, 0, -1, -1, -1), 3: (1, 1, -1, -1, -2), 5: (2, -1, 0, 0, 0),
             6: (1, 0, 0, 0, 0), 7: (0, 1, 0, 0, -1), 8: (1, -1, 1, 0, 0), 9: (0, 0, 1, 0, 0),
             10: (-1, 1, 1, 0, -1)}
PAPER_Y32 = {1: (3, -1, -1, -1, 0), 2: (2, 0, -1, -1, 0), 3: (1, 1, -1, -1, -1), 5: (2, -1, 0, 0, 0),
             6: (1, 0, 0, 0, 0), 7: (0, 1, 0, 0, -1), 8: (1, -1, 1, 0, 0), 9: (0, 0, 1, 0, -1),
             10: (-1, 1, 1, 0, -2)}
# paper eq:coefficients_top3x1 and Table 4.1 exceptional factorizations
PAPER_EXC_Y31 = {1: {"e0": 1, "f1": 1}, 2: {"e0": 1, "f0": 1, "f1": 1}, 3: {"e0": 1, "f0": 2, "f1": 1},
                 5: {"f1": 1, "f2": 1}, 6: {}, 7: {"f0": 1}, 8: {"e1": 1, "f1": 1, "f2": 2},
                 9: {"e1": 1, "f2": 1}, 10: {"e1": 1, "f0": 1, "f2": 1}}
PAPER_EXC_Y32 = {1: {"e0": 1, "f1": 1, "f2": 2}, 2: {"e0": 1, "f2": 1}, 3: {"e0": 1, "f0": 1, "f2": 1},
                 5: {"f1": 1, "f2": 1}, 6: {}, 7: {"f0": 1}, 8: {"e1": 1, "f1": 1},
                 9: {"e1": 1, "f0": 1, "f1": 1}, 10: {"e1": 1, "f0": 2, "f1": 1}}


def exceptional_factorization(Q2, Q3):
    f2, _ = blowup_sequence(Q2, "e")
    f3, _ = blowup_sequence(Q3, "f")
    out = {}
    for m in MS:
        e = monomial_exponents(m, (f2, f3))
        out[LABEL[m]] = {n: k for n, k in e.items() if n[0] in "ef" and k}
    return out


def all_combinations():
    return [(q2, q3) for q2 in su2_tops() for q3 in su3_tops()]


if __name__ == "__main__":
    print("SU(2) tops:", su2_tops())
    print("SU(3) tops:", su3_tops())
    orbs = d4_orbits(all_combinations())
    for o in orbs:
        print(len(o), {geometric_class(*p) for p in o})
    for name, ref, pc, pe in (("Y31", Y31, PAPER_Y31, PAPER_EXC_Y31), ("Y32", Y32, PAPER_Y32, PAPER_EXC_Y32)):
        cls = {LABEL[m]: d_class(m, ref["Q2"], ref["Q3"]) for m in MS}
        ok = all(tuple(int(c) for c in cls[i]) == pc[i] for i in pc)
        print(name, "classes match paper:", ok, " factorization match:",
              exceptional_factorization(ref["Q2"], ref["Q3"]) == pe)
