"""Exact equivariant data for the BHOP Schoen quotient, computed over Q(omega).

Probe 1 of the audit.  Independent of 24D's code.

* Eq. (109)-(111) of hep-th/0410055: B = {mu F + nu G = 0}, F ~ x^2 y + w y^2 z + w^2 z^2 x,
  G ~ x^3 + y^3 + z^3 + 6 x y z.  We check P*F = w^2 F, P*G = G, D*F = w F, D*G = G and
  that the printed base factor [mu : w nu] does not preserve B while [mu : w^2 nu] does.
* Fixed points of every non-identity element h = P^a (DP)^b on B, in the F + s G marking.
* Freeness on the fibre product with g -> (h, h^{-1}) and the reciprocal gluing s1 s2 = A,
  A^3 = -3/3888^2 (the value fixed by the Eq. (110) prefactors; checked exactly below).
* Spin(10) root and spinor characters from the vector phases, Dynkin-index columns,
  the (8, 6, 5) sums, the matching columns v_c and the 10-sector zero-mode projection.
"""
from fractions import Fraction as Q
from itertools import product

from common import dot


class W:
    """a + b*w with w = exp(2 pi i/3), w^2 = -1 - w; exact rational coefficients."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Q(a), Q(b)

    def __add__(self, o):
        o = cast(o)
        return W(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return W(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-cast(o))

    def __rsub__(self, o):
        return cast(o) - self

    def __mul__(self, o):
        o = cast(o)
        # (a + b w)(c + d w) = ac + (ad + bc) w + bd w^2, w^2 = -1 - w
        return W(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a - self.b * o.b)

    __rmul__ = __mul__

    def norm(self):
        return self.a * self.a - self.a * self.b + self.b * self.b

    def conj(self):
        return W(self.a - self.b, -self.b)

    def inv(self):
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError
        c = self.conj()
        return W(c.a / n, c.b / n)

    def __truediv__(self, o):
        return self * cast(o).inv()

    def __pow__(self, k):
        out = W(1)
        base = self if k >= 0 else self.inv()
        for _ in range(abs(k)):
            out = out * base
        return out

    def __eq__(self, o):
        o = cast(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def iszero(self):
        return self.a == 0 and self.b == 0

    def __repr__(self):
        return f"({self.a})+({self.b})w"


def cast(x):
    return x if isinstance(x, W) else W(x)


OMEGA = W(0, 1)
ONE = W(1)


def wpow(k):
    return OMEGA ** (k % 3)


# Polynomials in x, y, z: dict (i, j, k) -> W.
F_POLY = {(2, 1, 0): ONE, (0, 2, 1): OMEGA, (1, 0, 2): wpow(2)}
G_POLY = {(3, 0, 0): ONE, (0, 3, 0): ONE, (0, 0, 3): ONE, (1, 1, 1): W(6)}


def evaluate(poly, v):
    total = W(0)
    for (i, j, k), c in poly.items():
        total = total + c * (v[0] ** i) * (v[1] ** j) * (v[2] ** k)
    return total


def gradient(poly, v):
    out = []
    for axis in range(3):
        total = W(0)
        for exps, c in poly.items():
            e = list(exps)
            if e[axis] == 0:
                continue
            coeff = c * e[axis]
            e[axis] -= 1
            total = total + coeff * (v[0] ** e[0]) * (v[1] ** e[1]) * (v[2] ** e[2])
        out.append(total)
    return out


# Linear maps as 3x3 matrices over Q(w); act on column vectors v -> M v.
def mat_mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), W(0)) for j in range(3)] for i in range(3)]


def mat_vec(A, v):
    return [sum((A[i][k] * v[k] for k in range(3)), W(0)) for i in range(3)]


def mat_pow(A, k):
    out = [[W(int(i == j)) for j in range(3)] for i in range(3)]
    for _ in range(k % 3):
        out = mat_mul(out, A)
    return out


P = [[W(0), ONE, W(0)], [W(0), W(0), ONE], [ONE, W(0), W(0)]]  # (x,y,z) -> (y,z,x)
D = [[ONE, W(0), W(0)], [W(0), OMEGA, W(0)], [W(0), W(0), wpow(2)]]
DP = mat_mul(D, P)


def scaling_factor(poly, M):
    """Return c with poly(M v) = c poly(v) as polynomials, or None.  Exact over Q(w):
    poly(M v) is expanded monomial by monomial and compared coefficientwise."""
    factor = None
    expanded = {}
    for (i, j, k), c in poly.items():
        # (M v)_r = sum_s M[r][s] v_s; expand the product of linear forms.
        factors = [M[0]] * i + [M[1]] * j + [M[2]] * k
        terms = {(0, 0, 0): c}
        for row in factors:
            new = {}
            for exps, coef in terms.items():
                for s in range(3):
                    if row[s].iszero():
                        continue
                    e = list(exps)
                    e[s] += 1
                    key = tuple(e)
                    new[key] = new.get(key, W(0)) + coef * row[s]
            terms = new
        for key, coef in terms.items():
            expanded[key] = expanded.get(key, W(0)) + coef
    expanded = {k: v for k, v in expanded.items() if not v.iszero()}
    if set(expanded) != set(poly):
        return None
    for key, coef in poly.items():
        ratio = expanded[key] / coef
        if factor is None:
            factor = ratio
        elif not (factor == ratio):
            return None
    return factor


def proportional(u, v):
    cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return all(c.iszero() for c in cross)


CANDIDATES = [[ONE, W(0), W(0)], [W(0), ONE, W(0)], [W(0), W(0), ONE]]
CANDIDATES += [[ONE, wpow(j), wpow(k)] for j in range(3) for k in range(3)]


def element(a, b):
    return mat_mul(mat_pow(P, a), mat_pow(DP, b))


def fixed_points_P2(M):
    """Projective fixed points.  Each non-scalar Heisenberg element has 3 distinct eigenvalues,
    so its fixed set is exactly 3 points; we find them among the 12 Hesse candidates and
    certify the count via the characteristic polynomial lambda^3 - det (trace and second
    invariant vanish)."""
    pts = [v for v in CANDIDATES if proportional(mat_vec(M, v), v)]
    tr = M[0][0] + M[1][1] + M[2][2]
    minors = W(0)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        minors = minors + M[i][i] * M[j][j] - M[i][j] * M[j][i]
    return pts, tr.iszero() and minors.iszero()


def pencil_parameter(v):
    """s with F(v) + s G(v) = 0, as ('finite', W) or ('inf',) or ('base',)."""
    f, g = evaluate(F_POLY, v), evaluate(G_POLY, v)
    if f.iszero() and g.iszero():
        return ("base",)
    if g.iszero():
        return ("inf",)
    return ("finite", -(f / g))


GLUE_CUBE = Q(-3, 3888 ** 2)  # (a^2)^3 for s1 s2 = a^2, from the Eq. (110) prefactors


def glue_cube_from_prefactors():
    """Eq. (110): F = 2^(1/3) F0, G = c G0 with c = -(3 + i sqrt3)/36.  In the F0 + s G0
    marking of B1, s1 = (nu c)/(mu 2^(1/3)); the reciprocal marking of B2 gives
    s1 s2 = c^2 / 2^(2/3), so (s1 s2)^3 = c^6 / 4.  With i sqrt3 = 1 + 2w,
    3 + i sqrt3 = 4 + 2w and c = -(4 + 2w)/36."""
    c = W(-4, -2) / 36
    return (c ** 6) / 4


def schoen_data():
    rows = []
    identities = {
        "P*F/F": scaling_factor(F_POLY, P),
        "P*G/G": scaling_factor(G_POLY, P),
        "D*F/F": scaling_factor(F_POLY, D),
        "D*G/G": scaling_factor(G_POLY, D),
        "(DP)*F/F": scaling_factor(F_POLY, DP),
        "(DP)*G/G": scaling_factor(G_POLY, DP),
    }
    assert identities["P*F/F"] == wpow(2) and identities["P*G/G"] == ONE
    assert identities["D*F/F"] == OMEGA and identities["D*G/G"] == ONE
    assert identities["(DP)*F/F"] == ONE and identities["(DP)*G/G"] == ONE

    # Eq. (111) check on an explicit point of B (Eq. 109 convention mu F + nu G = 0).
    v = [W(1), W(2), W(-1, 1)]
    f, g = evaluate(F_POLY, v), evaluate(G_POLY, v)
    mu, nu = g, -f  # mu f + nu g = 0
    image = mat_vec(P, v)
    fi, gi = evaluate(F_POLY, image), evaluate(G_POLY, image)
    on_b_printed = (mu * fi + OMEGA * nu * gi).iszero()
    on_b_repaired = (mu * fi + wpow(2) * nu * gi).iszero()
    assert not on_b_printed and on_b_repaired

    glue_cube = glue_cube_from_prefactors()
    assert glue_cube == W(GLUE_CUBE)

    elements = [(a, b) for a in range(3) for b in range(3) if (a, b) != (0, 0)]
    pairings = 0
    compatible = 0
    for a, b in elements:
        h = element(a, b)
        hinv = element(-a, -b)
        pts, char_ok = fixed_points_P2(h)
        pts_inv, char_ok_inv = fixed_points_P2(hinv)
        assert len(pts) == 3 and char_ok and len(pts_inv) == 3 and char_ok_inv
        assert all(any(proportional(p, q) for q in pts_inv) for p in pts)
        params = [pencil_parameter(p) for p in pts]
        assert all(par[0] != "base" for par in params)
        base_factor = wpow(2 * a)  # s -> w^(2a) s on B1
        if a == 0:
            # Base-trivial: every point of Fix is fixed on B; must be singular fibre nodes.
            for p, par in zip(pts, params):
                assert par[0] == "finite"
                grad = [x + par[1] * y for x, y in zip(gradient(F_POLY, p), gradient(G_POLY, p))]
                assert all(gc.iszero() for gc in grad)
            fixed_s1 = params
        else:
            # Non-trivial base action: fixed only over s = 0 or s = infinity.
            fixed_s1 = [par for par in params if par[0] == "inf" or par[1].iszero()]
            assert len(fixed_s1) == len(params)
        fixed_s2 = [pencil_parameter(p) for p in pts_inv]
        # Pairing rule s1 s2 = A with A^3 = GLUE_CUBE; s1 = 0 pairs with s2 = inf.
        for p1 in fixed_s1:
            for p2 in fixed_s2:
                pairings += 1
                if p1[0] == "inf" or p2[0] == "inf":
                    ok = (p1[0] == "inf" and p2[0] == "finite" and p2[1].iszero()) or \
                         (p2[0] == "inf" and p1[0] == "finite" and p1[1].iszero())
                elif p1[1].iszero() or p2[1].iszero():
                    ok = False
                else:
                    ok = (p1[1] * p2[1]) ** 3 == glue_cube
                compatible += int(ok)
        rows.append({
            "element_P_DP_exponents": [a, b],
            "base_factor_on_s1": repr(base_factor),
            "fixed_points_in_P2": [[repr(c) for c in p] for p in pts],
            "pencil_parameters": [par[0] if par[0] != "finite" else repr(par[1]) for par in params],
            "at_rotation_end_s0": a != 0,
            "I1_nodes": a == 0,
        })
    s_star_cubes = sorted({repr(pencil_parameter(p)[1] ** 3) for p in fixed_points_P2(DP)[0]})
    return {
        "identities": {k: repr(v) for k, v in identities.items()},
        "eq111_printed_preserves_B": on_b_printed,
        "eq111_repaired_w2_preserves_B": on_b_repaired,
        "glue_cube": GLUE_CUBE,
        "I1_node_parameter_cubes": s_star_cubes,
        "elements": rows,
        "eigenline_pairings_checked": pairings,
        "fixed_pairs_on_fibre_product": compatible,
        "free": compatible == 0,
    }


# ----------------------------------------------------------------------------------------
# Spin(10): vector phases (colour (2,2), weak (0,2)), hypercharge and 3(B-L) weights.
VECTOR_PHASE = [(2, 2)] * 3 + [(0, 2)] * 2
Y_WEIGHT = [Q(-1, 3)] * 3 + [Q(1, 2)] * 2
BL3_WEIGHT = [-2, -2, -2, 0, 0]
COLOUR, WEAK = range(3), range(3, 5)


def addc(*chars):
    return tuple(sum(c[i] for c in chars) % 3 for i in range(2))


def scalec(k, c):
    return tuple((k * x) % 3 for x in c)


def kernel(char):
    return sorted((m, n) for m in range(3) for n in range(3) if (char[0] * m + char[1] * n) % 3 == 0)


def roots():
    out = []
    for i in range(5):
        for j in range(i + 1, 5):
            for si, sj in product((1, -1), repeat=2):
                vec = [0] * 5
                vec[i], vec[j] = si, sj
                out.append(tuple(vec))
    return out


def weight_data(vec):
    """vec has entries in {0, +-1} (roots, vector weights) or +-1/2 (spinor weights)."""
    char = (0, 0)
    for k, x in enumerate(vec):
        # A spinor phase sum_i eps_i theta_i / 2 equals 2 sum eps_i theta_i mod 3.
        coeff = Q(x)
        mult = int(coeff * 2) * 2 if coeff.denominator == 2 else int(coeff)
        char = addc(char, scalec(mult, VECTOR_PHASE[k]))
    y = sum(Q(x) * Y_WEIGHT[k] for k, x in enumerate(vec))
    bl3 = sum(Q(x) * BL3_WEIGHT[k] for k, x in enumerate(vec))
    return char, y, bl3


# Cartan elements for the quadratic indices (fundamental index 1/2).
H3 = [Q(1, 2), Q(-1, 2), 0, 0, 0]
H2 = [0, 0, 0, Q(1, 2), Q(-1, 2)]


def class_of(vec):
    c = sum(abs(vec[k]) for k in COLOUR)
    w = sum(abs(vec[k]) for k in WEAK)
    if c == 2 and sum(vec[k] for k in COLOUR) == 0:
        return "SU3"
    if w == 2 and sum(vec[k] for k in WEAK) == 0:
        return "SU2"
    if c == 1 and w == 1:
        sc = sum(vec[k] for k in COLOUR)
        sw = sum(vec[k] for k in WEAK)
        return "XY" if sc * sw < 0 else "XpYp"
    if c == 2:
        return "U3"
    if w == 2:
        return "WR"
    raise ValueError(vec)


def spin10_data():
    classes = {}
    for vec in roots():
        name = class_of(vec)
        char, y, bl3 = weight_data(vec)
        row = classes.setdefault(name, {"roots": 0, "chars": set(), "T": [Q(0)] * 3})
        row["roots"] += 1
        row["chars"].add(char)
        row["T"][0] += Q(3, 5) * y * y
        row["T"][1] += dot(H2, vec) ** 2
        row["T"][2] += dot(H3, vec) ** 2
    unbroken = {k: v for k, v in classes.items() if k in ("SU3", "SU2")}
    assert all(v["chars"] == {(0, 0)} for v in unbroken.values())
    heavy = {k: classes[k] for k in ("XY", "XpYp", "U3", "WR")}
    broken_T = [sum(v["T"][i] for v in heavy.values()) for i in range(3)]
    broken_roots = sum(v["roots"] for v in heavy.values())
    out = {}
    for name, v in heavy.items():
        chars = sorted(v["chars"])
        assert len(chars) == 2 and scalec(2, chars[0]) == chars[1]
        T = v["T"]
        rel = (T[0] - T[1], T[2] - T[1])
        out[name] = {
            "roots": v["roots"],
            "characters": [list(c) for c in chars],
            "kernel": kernel(chars[0]),
            "T": T,
            "v_minus3T": [-3 * rel[0], -3 * rel[1]],
            "v_minus2T": [-2 * rel[0], -2 * rel[1]],
        }
    kernels = [tuple(map(tuple, out[k]["kernel"])) for k in out]
    assert len(set(kernels)) == 4  # the four distinct order-3 subgroups

    # Spinor: half-spin weights with an odd number of minus signs reproduce u^c, d^c, ...
    spinor = {}
    names = {(Q(1, 6), 1): "Q", (Q(-2, 3), -1): "u", (Q(1, 3), -1): "d", (Q(-1, 2), -3): "L",
             (Q(1), 3): "e", (Q(0), 3): "N"}
    for eps in product((1, -1), repeat=5):
        sign = 1
        for e in eps:
            sign *= e
        if sign != -1:
            continue
        vec = [Q(e, 2) for e in eps]
        char, y, bl3 = weight_data(vec)
        key = names[(y, bl3)]
        spinor.setdefault(key, set()).add(char)
    assert all(len(v) == 1 for v in spinor.values())
    spinor = {k: list(next(iter(v))) for k, v in spinor.items()}

    vector = {}
    for k in range(5):
        for s in (1, -1):
            vec = [0] * 5
            vec[k] = s
            char, y, bl3 = weight_data(vec)
            name = ("T" if s == 1 else "Tbar") if k in COLOUR else ("Hu" if s == 1 else "Hd")
            vector.setdefault(name, set()).add(char)
    vector = {k: list(next(iter(v))) for k, v in vector.items()}

    # 10-sector zero modes: H^1(X~, wedge^2 V) characters (hep-th/0602073 Eq. 20) in the
    # additive (chi1 exponent, chi2 exponent) notation.
    h1_wedge2 = [(0, 1), (0, 2), (1, 2), (2, 1)]
    ten_modes = {}
    for name, char in vector.items():
        need_pair = scalec(2, tuple(char))
        ten_modes[name] = {
            "paired_with_inverse": sum(1 for c in h1_wedge2 if c == need_pair),
            "paired_with_equal": sum(1 for c in h1_wedge2 if c == tuple(char)),
        }
    # H^1(X~, V) = 3 R (regular representation; hep-th/0602073 Eq. 17): 3 of each species.
    families = {name: 3 for name in spinor}

    triplet_T = [Q(3, 5) * Q(1, 9) * 3, Q(0), Q(1, 2)]  # one chiral (3,1)_{-1/3}
    triplet_column = [triplet_T[0] - triplet_T[1], triplet_T[2] - triplet_T[1]]
    return {
        "classes": out,
        "broken_T": broken_T,
        "broken_roots": broken_roots,
        "spinor": spinor,
        "vector": vector,
        "ten_sector_modes": ten_modes,
        "families_per_species": families,
        "triplet_column": triplet_column,
        "triplet_kernel": kernel(tuple(vector["T"])),
        "common_column": [sum(out[k]["v_minus3T"][i] for k in out) for i in range(2)],
    }


def split_columns():
    """19 split columns (T1-T2, T3-T2) relative to M_S; sum equals MSSM - SM."""
    def index(dim3, dim2, y):
        return [Q(3, 5) * y * y * dim3 * dim2, Q(dim3, 2) if dim2 == 2 else Q(0),
                Q(dim2, 2) if dim3 == 3 else Q(0)]

    matter = [(3, 2, Q(1, 6)), (3, 1, Q(-2, 3)), (3, 1, Q(1, 3)), (1, 2, Q(-1, 2)), (1, 1, Q(1))]
    higgs = index(1, 2, Q(1, 2))
    cols = []
    for _gen in range(3):
        for entry in matter:
            cols.append([Q(1, 3) * x for x in index(*entry)])
    cols.append([Q(0), Q(0), Q(2)])               # gluino
    cols.append([Q(0), Q(4, 3), Q(0)])            # wino
    cols.append([Q(4, 3) * x for x in higgs])     # higgsinos
    cols.append([Q(1, 3) * x for x in higgs])     # heavy Higgs doublet
    total = [sum(c[i] for c in cols) for i in range(3)]
    assert total == [Q(5, 2), Q(25, 6), Q(4)]
    return [[c[0] - c[1], c[2] - c[1]] for c in cols], total


if __name__ == "__main__":
    import json
    from common import to_jsonable
    print(json.dumps(to_jsonable({"schoen": schoen_data(), "spin10": spin10_data()}), indent=1)[:3000])
