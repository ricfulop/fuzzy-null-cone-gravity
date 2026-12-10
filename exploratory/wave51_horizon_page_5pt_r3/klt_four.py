"""KLT-factorized closed-string four-point residue blocks (pillar H2-R3, four-point part).

This replaces the unfactorized Wave 49/R2 opposite-helicity pole ansatz with genuine
type II tree amplitudes. They are built by the open-string KLT relation

    M_4 = -sin(pi s) A_open(1,2,3,4) A_open(1,2,4,3),
    A_open(order) = A_N=4(order) * Gamma(1-s) Gamma(1-x) / Gamma(1-s-x),

in closed-string units in which the massive poles sit at s = n = 1, 2, 3, ...  Using
sin(pi s) = pi / (Gamma(s) Gamma(1-s)) and s+t+u = 0 this is identically

    M_4 = pi * M_FT * VS,  M_FT = -s A_N=4(1,2,3,4) A_N=4(1,2,4,3),
    VS = Gamma(1-s)Gamma(1-t)Gamma(1-u) / (Gamma(1+s)Gamma(1+t)Gamma(1+u)),

where M_FT is the N=8 supergravity tree from field-theory KLT. The factor pi is the
open/closed coupling normalization; every block below uses M_4 / pi.

Checks are tree-level and finite-truncation statements about regulated amplitudes:
levels n = 1..12 at fixed tension, and a compactly supported smearing of the tension.
They are not a statement of full nonperturbative four-dimensional gravitational
consistency.

Conventions (centre-of-mass frame, s = 1 for spinors, c = cos(theta/2), g = sin(theta/2)):
  incoming particle 1 along +z with spinor (1, 0), particle 2 along -z with (0, 1);
  outgoing legs are the same spinors rotated by R_y(theta): (c, g) and (-g, c);
  incoming legs are crossed with lambda(-p) = i lambda(p), tilde-lambda(-p) = i tilde-lambda(p).
  With this rotation-covariant choice the in- and out-bases coincide at theta = 0, so the
  Jacob-Wick residue block R_ca(J) = (2J+1)/2 int dcos d^J_{l_a l_c} [-Res M(a->c)] must be
  real symmetric with no hand-inserted phase. The only fixed choice is one overall sign,
  calibrated so that the elastic hh residue is positive.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from math import comb, factorial
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
DESIGN = json.loads((HERE / "design_gate.json").read_text())
H2 = DESIGN["h2"]
STATES = tuple(H2["states"])
LAM = dict(H2["helicity_weight"])
LEVELS = tuple(H2["levels"])
SMEARED_S = tuple(H2["smeared_s"])
T_LO, T_HI = (Fraction(str(v)) for v in H2["smearing_interval"])
SMEAR_CENTRE, SMEAR_HALF = (T_LO + T_HI) / 2, (T_HI - T_LO) / 2

# Double-copy states as sets of N=4 Grassmann indices (Nair superfield: g+ ~ 1, lambda_A ~ eta^A,
# phi_AB ~ eta^A eta^B, bar-lambda ~ eta^3, g- ~ eta^4). Left factor (x) right factor.
ETA = {"g+": frozenset(), "g-": frozenset({1, 2, 3, 4}), "phi12": frozenset({1, 2}),
       "phi34": frozenset({3, 4}), "lam1": frozenset({1}), "lam234": frozenset({2, 3, 4})}
# Positive-helicity member (moves along +z when incoming) and its CPT conjugate.
PAIR = {
    "hh": (("g+", "g+"), ("g-", "g-")),            # h(+2) = g+ (x) g+, h(-2) = g- (x) g-
    "gg": (("g+", "phi12"), ("g-", "phi34")),      # graviphoton(+1) = g+ (x) phi_12, CPT: g- (x) phi_34
    "pp": (("lam1", "phi12"), ("lam234", "phi34")),  # psi(+1/2) = lambda_1 (x) phi_12, CPT: bar-lambda^{234} (x) phi_34
}
FACTOR_CHANNEL = {"hh": ("G", "G"), "gg": ("G", "S"), "pp": ("F", "S")}
FACTOR_LAM = {"G": 2, "F": 1, "S": 0}
STATE_NOTE = {
    "hh": "(h^{+2}, h^{-2}); h = g (x) g",
    "gg": "(gamma^{+1}, gamma^{-1}); gamma^{+1} = g^+ (x) phi_12, CPT conjugate g^- (x) phi_34",
    "pp": "(psi^{+1/2}, bar-psi^{-1/2}); psi^{+1/2} = lambda^+_1 (x) phi_12, CPT conjugate bar-lambda^{-,234} (x) phi_34",
}


def states_for(j):
    return [s for s in STATES if LAM[s] <= j]


def fstr(q):
    return str(Fraction(q))


# ----------------------------------------------------------------------------------------
# Exact spinor-helicity algebra: Gaussian rationals and monomials coef * c^a * g^b
# ----------------------------------------------------------------------------------------
def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gdiv(x, y):
    d = y[0] ** 2 + y[1] ** 2
    return ((x[0] * y[0] + x[1] * y[1]) / d, (x[1] * y[0] - x[0] * y[1]) / d)


def gscale(x, q):
    return (x[0] * q, x[1] * q)


ONE, I_UNIT, ZERO = (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(0), Fraction(0))


def poly(*terms):
    """Polynomial in (c, g) as {(a, b): gaussian}; terms are (gaussian, a, b)."""
    out = {}
    for coef, a, b in terms:
        key = (a, b)
        out[key] = (out.get(key, ZERO)[0] + coef[0], out.get(key, ZERO)[1] + coef[1])
    return {k: v for k, v in out.items() if v != ZERO}


def pmul(p, q):
    return poly(*[(gmul(x, y), a1 + a2, b1 + b2) for (a1, b1), x in p.items() for (a2, b2), y in q.items()])


def psub(p, q):
    return poly(*[(v, a, b) for (a, b), v in p.items()], *[((-v[0], -v[1]), a, b) for (a, b), v in q.items()])


def reduce_trig(p):
    """Use c^2 = 1 - g^2 until every c-power is 0 or 1 (a canonical form)."""
    while any(a >= 2 for a, _ in p):
        terms = []
        for (a, b), v in p.items():
            if a >= 2:
                terms += [(v, a - 2, b), ((-v[0], -v[1]), a - 2, b + 2)]
            else:
                terms.append((v, a, b))
        p = poly(*terms)
    return p


def as_monomial(p):
    p = reduce_trig(p)
    if len(p) != 1:
        raise ValueError(f"bracket is not a monomial: {p}")
    (a, b), v = next(iter(p.items()))
    return (v, a, b)


def mono_mul(x, y):
    return (gmul(x[0], y[0]), x[1] + y[1], x[2] + y[2])


def mono_div(x, y):
    return (gdiv(x[0], y[0]), x[1] - y[1], x[2] - y[2])


def exact_spinors():
    """Angle spinors of the four all-outgoing legs as polynomials in (c, g)."""
    def comp(coef, a=0, b=0):
        return poly((coef, a, b))
    zero = {}
    return [
        (comp(I_UNIT), zero),                       # leg 1: i * (1, 0)
        (zero, comp(I_UNIT)),                       # leg 2: i * (0, 1)
        (comp(ONE, 1, 0), comp(ONE, 0, 1)),         # leg 3: (c, g)
        (comp((Fraction(-1), Fraction(0)), 0, 1), comp(ONE, 1, 0)),  # leg 4: (-g, c)
    ]


@lru_cache(maxsize=None)
def exact_brackets():
    lam = exact_spinors()
    out = {}
    for i in range(4):
        for j in range(4):
            if i != j:
                out[i, j] = as_monomial(psub(pmul(lam[i][0], lam[j][1]), pmul(lam[i][1], lam[j][0])))
    return out


def grassmann_sign(sets):
    """Sign taking prod_A (eta_iA^A eta_jA^A) to leg-major order prod_leg prod_{A in leg} eta^A."""
    produced = []
    for a in range(1, 5):
        legs = [i for i in range(4) if a in sets[i]]
        if len(legs) != 2:
            return 0, None
        produced += [(legs[0], a), (legs[1], a)]
    target = [(i, a) for i in range(4) for a in sorted(sets[i])]
    perm = [target.index(x) for x in produced]
    inversions = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])
    pairs = [tuple(i for i in range(4) if a in sets[i]) for a in range(1, 5)]
    return (-1) ** inversions, pairs


def n4_component(sets, order, bracket, mul, div, one):
    """Component of delta^8(Q) / (<o1 o2><o2 o3><o3 o4><o4 o1>) selected by the eta-sets."""
    sign, pairs = grassmann_sign(sets)
    if sign == 0:
        return None
    value = one(sign)
    for i, j in pairs:
        value = mul(value, bracket(i, j))
    for i, j in zip(order, order[1:] + order[:1]):
        value = div(value, bracket(i, j))
    return value


def legs(a, c):
    """All-outgoing (left, right) states of a -> c: crossed in-pair (CPT conjugates), then out-pair."""
    plus, minus = PAIR[a]
    return [minus, plus, PAIR[c][0], PAIR[c][1]]


def exact_amplitudes(a, c):
    """Exact monomials A_L(1,2,3,4), A_R(1,2,4,3) and M_raw = -s A_L A_R at s = 1."""
    br = exact_brackets()
    lg = legs(a, c)
    def one(sign):
        return ((Fraction(sign), Fraction(0)), 0, 0)
    left = n4_component([ETA[x[0]] for x in lg], [0, 1, 2, 3], lambda i, j: br[i, j], mono_mul, mono_div, one)
    right = n4_component([ETA[x[1]] for x in lg], [0, 1, 3, 2], lambda i, j: br[i, j], mono_mul, mono_div, one)
    raw = mono_mul(((Fraction(-1), Fraction(0)), 0, 0), mono_mul(left, right))
    return left, right, raw


def hint_exponents(a, c):
    la, lc = LAM[a], LAM[c]
    return la + lc + 2 * (4 - max(la, lc)), abs(la - lc)


@lru_cache(maxsize=None)
def kernel():
    """Derive K_ac and P_ac = c^p g^q with M_raw = K s^4 P / (s t u) (at s = 1: K P / (g^2 c^2))."""
    raw = {}
    for a in STATES:
        for c in STATES:
            left, right, m = exact_amplitudes(a, c)
            coef, pa, pb = m
            if coef[1] != 0 or abs(coef[0]) != 1:
                raise ValueError(f"non-unit KLT coefficient for {a}->{c}: {coef}")
            p, q = pa + 2, pb + 2
            if (p, q) != hint_exponents(a, c):
                raise ValueError(f"angular structure differs from c^(la+lc) g^|la-lc| (c^2)^(4-max) for {a}->{c}")
            raw[a, c] = {"K": int(coef[0]), "p": p, "q": q, "left": left, "right": right}
    eta = raw["hh", "hh"]["K"]  # -Res(M/pi) = K n^4 P common_n; calibrate hh elastic positive
    eff = {key: eta * v["K"] for key, v in raw.items()}
    return raw, eta, eff


# ----------------------------------------------------------------------------------------
# Exact angular projections
# ----------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def wigner_terms(j, m1, m2):
    """d^j_{m1 m2}(theta) = sqrt(F) * sum coef c^a g^b (Wigner's formula, Condon-Shortley phases)."""
    big_f = factorial(j + m1) * factorial(j - m1) * factorial(j + m2) * factorial(j - m2)
    terms = []
    for k in range(0, 2 * j + 1):
        e = (j + m2 - k, k, m1 - m2 + k, j - m1 - k)
        if min(e) < 0:
            continue
        terms.append((Fraction((-1) ** (m1 - m2 + k), factorial(e[0]) * factorial(e[1]) * factorial(e[2]) * factorial(e[3])),
                      2 * j + m2 - m1 - 2 * k, m1 - m2 + 2 * k))
    return big_f, tuple(terms)


def beta_cg(a, b):
    """int_0^1 dx c^a g^b with x = g^2 (a, b even, non-negative)."""
    if a < 0 or b < 0 or a % 2 or b % 2:
        raise ValueError(f"non-polynomial angular integrand c^{a} g^{b}")
    i, k = b // 2, a // 2
    return Fraction(factorial(i) * factorial(k), factorial(i + k + 1))


def project(j, m1, m2, terms):
    """(2j+1)/2 int dcos d^j_{m1 m2} f  =  sqrt(F) * r ; f = sum coef c^a g^b (gaussian coefs)."""
    big_f, dts = wigner_terms(j, m1, m2)
    re, im = Fraction(0), Fraction(0)
    for dc, da, db in dts:
        for coef, a, b in terms:
            w = dc * beta_cg(da + a, db + b)
            re += coef[0] * w
            im += coef[1] * w
    return big_f, ((2 * j + 1) * re, (2 * j + 1) * im)


def polymul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for k, y in enumerate(q):
            r[i + k] += x * y
    return r


@lru_cache(maxsize=None)
def common(n):
    """-Res_{s=n}[VS/(s t u)] = prod_{a<n} (a+t)^2 / (n (n-1)! n!) at t = -n x, as a polynomial in x."""
    p = [Fraction(1, n * factorial(n - 1) * factorial(n))]
    for a in range(1, n):
        p = polymul(p, [Fraction(a * a), Fraction(-2 * a * n), Fraction(n * n)])
    return tuple(p)


def residue_terms(a, c, n):
    """Calibrated -Res_{s=n}[M(a->c)/pi] = K_eff n^4 c^p g^q common_n(x), as (gaussian, c-power, g-power)."""
    raw, _, eff = kernel()
    k = eff[a, c] * n ** 4
    p, q = raw[a, c]["p"], raw[a, c]["q"]
    return [((Fraction(k) * v, Fraction(0)), p, q + 2 * e) for e, v in enumerate(common(n)) if v]


@lru_cache(maxsize=None)
def exact_block(n, j):
    """R_ca(J) = D_c D_a Q_ca with D_a^2 = (J+l_a)!(J-l_a)!/(J!)^2; Q exact rational."""
    st = states_for(j)
    d2 = [Fraction(factorial(j + LAM[s]) * factorial(j - LAM[s]), factorial(j) ** 2) for s in st]
    q = [[None] * len(st) for _ in st]
    for ia, a in enumerate(st):
        for ic, c in enumerate(st):
            big_f, (re, im) = project(j, LAM[a], LAM[c], residue_terms(a, c, n))
            if im != 0:
                raise ValueError("imaginary residue projection")
            q[ic][ia] = re * factorial(j) ** 2   # row: out-state c, column: in-state a
    return tuple(st), tuple(d2), tuple(tuple(r) for r in q)


def det(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    return sum((-1) ** k * m[0][k] * det([row[:k] + row[k + 1:] for row in m[1:]]) for k in range(n))


def exact_rank(q):
    rows = [list(r) for r in q]
    rank, col, ncol = 0, 0, len(rows[0]) if rows else 0
    while rank < len(rows) and col < ncol:
        piv = next((i for i in range(rank, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][col] / rows[rank][col]
            rows[i] = [x - factor * y for x, y in zip(rows[i], rows[rank])]
        rank += 1
        col += 1
    return rank


def principal_minors(q):
    n = len(q)
    return [det([[q[i][k] for k in sub] for i in sub]) for size in range(1, n + 1) for sub in combinations(range(n), size)]


def block_float(st, d2, q, prec=40):
    with mp.workdps(prec):
        d = [mp.sqrt(mp.mpf(v.numerator) / v.denominator) for v in d2]
        return [[float(d[i] * d[k] * mp.mpf(q[i][k].numerator) / q[i][k].denominator) for k in range(len(st))]
                for i in range(len(st))]


def fixed_level(n):
    blocks, diag = [], []
    for j in range(1, 2 * n + 5):
        st, d2, q = exact_block(n, j)
        if any(q[i][k] != q[k][i] for i in range(len(st)) for k in range(len(st))):
            raise ValueError(f"KLT residue block not symmetric at n={n}, J={j}")
        m = block_float(st, d2, q)
        minors = principal_minors([list(r) for r in q])
        with mp.workdps(40):
            d = [mp.sqrt(mp.mpf(v.numerator) / v.denominator) for v in d2]
        rank = exact_rank(q)
        ev = np.linalg.eigvalsh(np.array(m)).tolist()
        blocks.append({"J": j, "states": list(st), "matrix": m,
                       "exact": [[fstr(v) for v in r] for r in q],
                       "scale": [float(v) for v in d]})
        diag.append({"J": j, "states": list(st), "Q": [[fstr(v) for v in r] for r in q],
                     "D2": [fstr(v) for v in d2], "eigenvalues": ev,
                     "min_principal_minor": fstr(min(minors)), "psd_exact": all(v >= 0 for v in minors),
                     "rank": rank})
    return blocks, diag


# ----------------------------------------------------------------------------------------
# Independent factorization construction: closed residue = (open residue) x (open residue)
# combined with Clebsch-Gordan coefficients.
# ----------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def open_pochhammer(n, side):
    """Res_{s=n} Gamma(1-s)Gamma(1-z)/Gamma(1-s-z) = z(z+1)...(z+n-1)/(n-1)!, z = -n c^2 (L) or -n g^2 (R).
    Returned as coefficients of c^(2e) (L) or g^(2e) (R)."""
    p = [Fraction(1, factorial(n - 1))]
    for k in range(n):
        p = polymul(p, [Fraction(k), Fraction(-n)])
    return tuple(p)


def open_terms(a, c, n, side):
    raw, _, _ = kernel()
    mono = raw[a, c]["left" if side == "L" else "right"]
    coef, pa, pb = mono
    out = []
    for e, v in enumerate(open_pochhammer(n, side)):
        if v:
            out.append((gscale(coef, v), pa + 2 * e, pb) if side == "L" else (gscale(coef, v), pa, pb + 2 * e))
    return out


def open_coefficients(a, c, n, side):
    """Expansion coefficients of the open residue factor in d^j_{l_a l_c} (factor helicities)."""
    ka = FACTOR_LAM[FACTOR_CHANNEL[a][0 if side == "L" else 1]]
    kc = FACTOR_LAM[FACTOR_CHANNEL[c][0 if side == "L" else 1]]
    terms = open_terms(a, c, n, side)
    coeffs = {}
    for j in range(max(ka, kc), n + 4):
        big_f, (re, im) = project(j, ka, kc, terms)
        if re or im:
            coeffs[j] = (big_f, re, im)
    return ka, kc, coeffs


@lru_cache(maxsize=None)
def cg(j1, m1, j2, m2, j, m):
    """Condon-Shortley Clebsch-Gordan <j1 m1 j2 m2 | j m> = sqrt(arg) * total (exact parts)."""
    if m1 + m2 != m or not abs(j1 - j2) <= j <= j1 + j2 or abs(m1) > j1 or abs(m2) > j2 or abs(m) > j:
        return Fraction(0), Fraction(0)
    arg = Fraction((2 * j + 1) * factorial(j + j1 - j2) * factorial(j - j1 + j2) * factorial(j1 + j2 - j),
                   factorial(j1 + j2 + j + 1))
    arg *= (factorial(j1 + m1) * factorial(j1 - m1) * factorial(j2 + m2) * factorial(j2 - m2)
            * factorial(j + m) * factorial(j - m))
    total = Fraction(0)
    for k in range(0, j1 + j2 + 1):
        e = (k, j1 + j2 - j - k, j1 - m1 - k, j2 + m2 - k, j - j2 + m1 + k, j - j1 - m2 + k)
        if min(e) < 0:
            continue
        total += Fraction((-1) ** k, factorial(e[0]) * factorial(e[1]) * factorial(e[2])
                          * factorial(e[3]) * factorial(e[4]) * factorial(e[5]))
    return arg, total


def mpq(q):
    return mp.mpf(q.numerator) / q.denominator


def factorized_block(n, j):
    """Closed block from Kronecker products of open-string residue blocks (mpmath, 40 digits)."""
    _, eta, _ = kernel()
    st = states_for(j)
    out = mp.matrix(len(st), len(st))
    for ia, a in enumerate(st):
        for ic, c in enumerate(st):
            la, lca, lcoef = open_coefficients(a, c, n, "L")
            ra, rca, rcoef = open_coefficients(a, c, n, "R")
            total = mp.mpc(0)
            for jl, (fl, xl, yl) in lcoef.items():
                for jr, (fr, xr, yr) in rcoef.items():
                    g1 = cg(jl, la, jr, ra, j, LAM[a])
                    g2 = cg(jl, lca, jr, rca, j, LAM[c])
                    if g1[1] == 0 or g2[1] == 0:
                        continue
                    amp = mp.sqrt(mpq(Fraction(fl * fr) * g1[0] * g2[0])) * mpq(g1[1] * g2[1])
                    total += amp * mp.mpc(mpq(xl), mpq(yl)) * mp.mpc(mpq(xr), mpq(yr))
            out[ic, ia] = eta * (-1) ** n * total
    return st, out


def open_blocks_exact(n, side):
    """Open-string factor blocks r^j (exact) with B^j = diag(sqrt f) r^j diag(sqrt f), per factor spin j."""
    idx = 0 if side == "L" else 1
    chans = sorted({FACTOR_CHANNEL[s][idx] for s in STATES}, key=lambda x: -FACTOR_LAM[x])
    rep = {ch: next(s for s in STATES if FACTOR_CHANNEL[s][idx] == ch) for ch in chans}
    rows = []
    for j in range(0, n + 4):
        live = [ch for ch in chans if FACTOR_LAM[ch] <= j]
        mat = [[Fraction(0)] * len(live) for _ in live]
        for ia, x in enumerate(live):
            for ic, y in enumerate(live):
                big_f, (re, im) = project(j, FACTOR_LAM[x], FACTOR_LAM[y], open_terms(rep[x], rep[y], n, side))
                if im != 0:
                    raise ValueError("imaginary open-string residue projection")
                mat[ic][ia] = re * factorial(j) ** 2
        if live and any(v for r in mat for v in r):
            rows.append({"j": j, "channels": live, "r": mat})
    return rows


def schur_certificate(n):
    """Every open factor block is semidefinite with one sign per side; then the closed block, a sum of
    Clebsch-Gordan congruences of principal submatrices of Kronecker products, is PSD (Schur)."""
    _, eta, _ = kernel()
    out = {"n": n}
    signs = []
    for side in ("L", "R"):
        rows = open_blocks_exact(n, side)
        side_sign = None
        detail = []
        for row in rows:
            r = row["r"]
            symmetric = all(r[i][k] == r[k][i] for i in range(len(r)) for k in range(len(r)))
            pos = all(v >= 0 for v in principal_minors(r))
            neg = all(v >= 0 for v in principal_minors([[-v for v in x] for x in r]))
            sign = 1 if pos and not neg else -1 if neg and not pos else 0
            detail.append({"j": row["j"], "channels": row["channels"], "symmetric": symmetric,
                           "sign": sign, "rank": exact_rank(r), "r": [[fstr(v) for v in x] for x in r]})
            if not symmetric or sign == 0 or side_sign not in (None, sign):
                side_sign = 0
            elif side_sign is None:
                side_sign = sign
        out[side] = detail
        signs.append(side_sign or 0)
    out["sign_L"], out["sign_R"] = signs
    out["certified"] = signs[0] != 0 and signs[1] != 0 and eta * (-1) ** n * signs[0] * signs[1] == 1
    return out


# ----------------------------------------------------------------------------------------
# Numerical contour check of the actual open-string KLT product
# ----------------------------------------------------------------------------------------
def numeric_brackets(theta):
    c, g = mp.cos(theta / 2), mp.sin(theta / 2)
    i = mp.mpc(0, 1)
    lam = [(i, mp.mpc(0)), (mp.mpc(0), i), (c, g), (-g, c)]
    return {(p, q): lam[p][0] * lam[q][1] - lam[p][1] * lam[q][0] for p in range(4) for q in range(4) if p != q}


def numeric_factors(a, c, theta):
    br = numeric_brackets(theta)
    lg = legs(a, c)
    mul, div = (lambda x, y: x * y), (lambda x, y: x / y)
    left = n4_component([ETA[x[0]] for x in lg], [0, 1, 2, 3], lambda p, q: br[p, q], mul, div, mp.mpf)
    right = n4_component([ETA[x[1]] for x in lg], [0, 1, 3, 2], lambda p, q: br[p, q], mul, div, mp.mpf)
    return left, right


def m4_open_product(s, theta, left, right):
    """-sin(pi s) A_open(1234) A_open(1243); s_23 = -s c^2 (ordering 1234), s_24 = -s g^2 (1243)."""
    c2, g2 = mp.cos(theta / 2) ** 2, mp.sin(theta / 2) ** 2
    x23, x24 = -s * c2, -s * g2
    fl = mp.gamma(1 - s) * mp.gamma(1 - x23) * mp.rgamma(1 - s - x23)
    fr = mp.gamma(1 - s) * mp.gamma(1 - x24) * mp.rgamma(1 - s - x24)
    return -mp.sinpi(s) * left * fl * right * fr


def analytic_residue(a, c, n, theta):
    """Res_{s=n} M_4 = -pi * K_raw n^4 P(theta) common_n(x)."""
    raw, _, _ = kernel()
    cc, gg = mp.cos(theta / 2), mp.sin(theta / 2)
    x = gg ** 2
    com = sum(mpq(v) * x ** e for e, v in enumerate(common(n)))
    return -mp.pi * raw[a, c]["K"] * n ** 4 * cc ** raw[a, c]["p"] * gg ** raw[a, c]["q"] * com


def contour_checks(prec=30, points=64, radius="0.25"):
    rows = []
    with mp.workdps(prec):
        r = mp.mpf(radius)
        for n in LEVELS:
            for theta in (mp.mpf("0.7"), mp.mpf("1.9")):
                for a in STATES:
                    for c in STATES:
                        left, right = numeric_factors(a, c, theta)
                        acc = mp.mpc(0)
                        for k in range(points):
                            ph = mp.expjpi(2 * mp.mpf(k) / points)
                            acc += m4_open_product(n + r * ph, theta, left, right) * r * ph
                        numeric = acc / points
                        target = analytic_residue(a, c, n, theta)
                        rows.append({"n": n, "theta": float(theta), "in": a, "out": c,
                                     "numeric": [float(numeric.real), float(numeric.imag)],
                                     "analytic": float(target),
                                     "relative": float(abs(numeric - target) / abs(target))})
    return rows


def vs_identity_checks(prec=30):
    """-sin(pi s) F(s,u) F(s,t) = -pi s VS(s,t,u) and numeric spinor amplitudes = exact monomials."""
    out = {"klt_vs": 0.0, "spinor_vs_exact": 0.0}
    raw, _, _ = kernel()
    with mp.workdps(prec):
        for s, theta in ((mp.mpc("0.37", "0.21"), mp.mpf("0.9")), (mp.mpc("2.6", "-0.4"), mp.mpf("2.3")),
                         (mp.mpc("-1.3", "0.8"), mp.mpf("1.4"))):
            c2, g2 = mp.cos(theta / 2) ** 2, mp.sin(theta / 2) ** 2
            t, u = -s * g2, -s * c2
            lhs = m4_open_product(s, theta, 1, 1)
            vs = mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u) * mp.rgamma(1 + s) * mp.rgamma(1 + t) * mp.rgamma(1 + u)
            out["klt_vs"] = max(out["klt_vs"], float(abs(lhs + mp.pi * s * vs) / abs(mp.pi * s * vs)))
        for theta in (mp.mpf("0.4"), mp.mpf("1.3"), mp.mpf("2.8")):
            cc, gg = mp.cos(theta / 2), mp.sin(theta / 2)
            for a in STATES:
                for c in STATES:
                    left, right = numeric_factors(a, c, theta)
                    for num, mono in ((left, raw[a, c]["left"]), (right, raw[a, c]["right"])):
                        ex = mp.mpc(mpq(mono[0][0]), mpq(mono[0][1])) * cc ** mono[1] * gg ** mono[2]
                        out["spinor_vs_exact"] = max(out["spinor_vs_exact"], float(abs(num - ex) / abs(ex)))
    return out


# ----------------------------------------------------------------------------------------
# Smeared tension: exact weights and an independent deformed-contour spectral density
# ----------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def bump_norm(prec):
    with mp.workdps(prec + 10):
        return mp.quad(lambda x: mp.exp(-1 / (1 - x * x)), [-1, 0, 1])


def bump(u, prec):
    """Normalized C-infinity Friedrichs bump on the tension interval (same profile as R2 amplitudes.rule)."""
    x = (u - mpq(SMEAR_CENTRE)) / mpq(SMEAR_HALF)
    return mp.exp(-1 / (1 - x * x)) / (mpq(SMEAR_HALF) * bump_norm(prec))


def smear_levels(s):
    s = Fraction(str(s))
    return [n for n in range(1, 1000) if T_LO < s / n < T_HI]


def weight(s, n, prec=40):
    """w_n(s) = rho(s/n) * (s/n^2) [Jacobian of delta(s/T - n)] * (s/n) [M_FT homogeneous of degree 1]."""
    with mp.workdps(prec):
        sv = mpq(Fraction(str(s)))
        return bump(sv / n, prec) * sv ** 2 / n ** 3


def de_rule(m, tol):
    h = mp.mpf(2) ** (-m)
    out, k = [], 0
    while True:
        t = k * h
        sh = mp.pi / 2 * mp.sinh(t)
        x, w = mp.tanh(sh), h * mp.pi / 2 * mp.cosh(t) / mp.cosh(sh) ** 2
        if w < tol:
            return out
        out.append((x, w))
        if k:
            out.append((-x, w))
        k += 1


def tension_contour(s, m, depth, prec):
    """Nodes of int_C du rho(u) Gamma(1-s/u)/Gamma(1+s/u) * (...), C = u - i depth (u-1)(2.5-u)/0.5625.
    The contour passes below the poles u = s/n, which is the s + i0 prescription."""
    sv = mpq(Fraction(str(s)))
    lo, hi = mpq(T_LO), mpq(T_HI)
    cuts = sorted([lo, hi] + [sv / n for n in smear_levels(s)])
    tol = mp.mpf(10) ** (-prec - 8)
    rule = de_rule(m, tol)
    nodes = []
    for a, b in zip(cuts, cuts[1:]):
        for x, w in rule:
            t = (a + b) / 2 + (b - a) / 2 * x
            if not lo < t < hi:
                continue
            u = t - mp.mpc(0, 1) * depth * (t - lo) * (hi - t) / mpq(SMEAR_HALF) ** 2
            du = 1 - mp.mpc(0, 1) * depth * ((hi - t) - (t - lo)) / mpq(SMEAR_HALF) ** 2
            sig = sv / u
            pre = bump(u, prec) * du * w * (b - a) / 2 * mp.gamma(1 - sig) * mp.rgamma(1 + sig)
            if abs(pre) > tol:
                nodes.append((sig, pre))
    return nodes


def density_factor(nodes, x):
    """(1/pi) Im int_C du rho(u) VS(s/u, theta), with t/u = -(s/u) x, u-channel -(s/u)(1-x)."""
    total = mp.mpc(0)
    for sig, pre in nodes:
        p, q = sig * x, sig * (1 - x)
        total += pre * mp.gamma(1 + p) * mp.gamma(1 + q) * mp.rgamma(1 - p) * mp.rgamma(1 - q)
    return mp.im(total) / mp.pi


def gauss_legendre(npts):
    """Gauss-Legendre nodes/weights on [-1, 1] at the working precision (Newton from float seeds)."""
    seeds, _ = np.polynomial.legendre.leggauss(npts)
    out = []
    for x0 in seeds:
        x = mp.mpf(float(x0))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for k in range(2, npts + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = npts * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < mp.mpf(10) ** (-mp.mp.dps + 2):
                break
        p0, p1 = mp.mpf(1), x
        for k in range(2, npts + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = npts * (x * p1 - p0) / (x * x - 1)
        out.append((x, 2 / ((1 - x * x) * dp * dp)))
    return out


def wigner_jacobi(j, m1, m2, z):
    """d^j_{m1 m2} via Jacobi polynomials (independent of the exact Wigner sum)."""
    sign = 1
    if abs(m1) > abs(m2):
        m1, m2, sign = m2, m1, (-1) ** (m1 - m2)
    if m2 < 0:
        m1, m2 = -m2, -m1
        if abs(m1) > abs(m2):
            m1, m2, sign = m2, m1, sign * (-1) ** (m1 - m2)
    c, g = mp.sqrt((1 + z) / 2), mp.sqrt((1 - z) / 2)
    norm = mp.sqrt(mp.factorial(j + m2) * mp.factorial(j - m2) / (mp.factorial(j + m1) * mp.factorial(j - m1)))
    return sign * norm * g ** (m2 - m1) * c ** (m2 + m1) * mp.jacobi(j - m2, m2 - m1, m2 + m1, z)


def smeared_direct(s, m=6, depth="0.15", prec=34):
    """Direct projection of (1/pi) Im M_smeared(s + i0, theta) on d^J (mpmath Gauss-Legendre)."""
    raw, _, eff = kernel()
    levels = smear_levels(s)
    top = 2 * levels[-1] + 2
    with mp.workdps(prec):
        nodes = tension_contour(s, m, mp.mpf(depth), prec)
        sv = mpq(Fraction(str(s)))
        quad = gauss_legendre(top + 4)
        spins = range(1, top + 3)
        acc = {j: {} for j in spins}
        for z, w in quad:
            x = (1 - z) / 2
            cc, gg = mp.sqrt((1 + z) / 2), mp.sqrt(x)
            dens = density_factor(nodes, x) * sv / (gg ** 2 * cc ** 2)
            for j in spins:
                st = states_for(j)
                for a in st:
                    for c in st:
                        val = eff[a, c] * cc ** raw[a, c]["p"] * gg ** raw[a, c]["q"] * dens
                        acc[j][a, c] = acc[j].get((a, c), 0) + w * wigner_jacobi(j, LAM[a], LAM[c], z) * val
        blocks = []
        for j in spins:
            st = states_for(j)
            blocks.append((j, st, [[(2 * j + 1) / mp.mpf(2) * acc[j][a, c] for a in st] for c in st]))
        return levels, blocks, len(nodes)


def smeared_from_levels(s, j, prec=40):
    """Weighted sum of exact level blocks, sum_n w_n(s) R_n(J)."""
    st = states_for(j)
    with mp.workdps(prec):
        out = [[mp.mpf(0)] * len(st) for _ in st]
        for n in smear_levels(s):
            if j > 2 * n + 4:
                continue
            _, d2, q = exact_block(n, j)
            w = weight(s, n, prec)
            for i in range(len(st)):
                for k in range(len(st)):
                    if q[i][k]:
                        out[i][k] += w * mp.sqrt(mpq(d2[i] * d2[k])) * mpq(q[i][k])
        return out


def smeared_section(prec=34):
    rows, discrepancy, diag = [], 0.0, []
    for s in SMEARED_S:
        levels, blocks, count = smeared_direct(s, prec=prec)
        if levels != [n for n in range(1, 1000) if float(T_LO) < s / n < float(T_HI)]:
            raise ValueError("smeared level window disagrees with the reducer's float window")
        top = 2 * levels[-1] + 2
        out, refs = [], []
        for j, st, mat in blocks:
            refs.append(smeared_from_levels(s, j))
            out.append({"J": j, "states": st, "matrix": [[float(v) for v in r] for r in mat]})
        size_all = max(float(abs(v)) for ref in refs for r in ref for v in r)
        worst, level_rel, sym, ev = 0.0, 0.0, 0.0, []
        for (j, st, mat), ref, b in zip(blocks, refs, out):
            size = max(float(abs(v)) for r in ref for v in r)
            for i in range(len(st)):
                for k in range(len(st)):
                    diff = float(abs(mat[i][k] - ref[i][k]))
                    worst = max(worst, diff / size if size else diff / size_all)
                    level_rel = max(level_rel, diff / size_all)
                    sym = max(sym, float(abs(mat[i][k] - mat[k][i])) / size_all)
            if j <= top:
                m = np.array(b["matrix"])
                ev.append(float(min(np.linalg.eigvalsh(m)) / np.max(np.abs(m))))
        rows.append({"s": s, "levels": levels, "blocks": out})
        discrepancy = max(discrepancy, worst)
        diag.append({"s": s, "levels": levels, "weights": [float(weight(s, n)) for n in levels],
                     "contour_nodes": count, "max_block_relative_discrepancy": worst,
                     "max_relative_discrepancy_vs_row_size": level_rel, "symmetry_defect": sym,
                     "min_relative_eigenvalue": min(ev)})
    return rows, discrepancy, diag


# ----------------------------------------------------------------------------------------
# Legacy (Wave 49/R2) control
# ----------------------------------------------------------------------------------------
LEGACY_TERMS = {  # n^4 * (coef, c-power, g-power), upper triangle with d^J_{l_i l_k}
    ("hh", "hh"): [(Fraction(1), 8, 0)],
    ("gg", "gg"): [(Fraction(1), 8, 0)],
    ("pp", "pp"): [(Fraction(1), 8, 0), (Fraction(3, 2), 4, 2)],
    ("hh", "gg"): [(Fraction(1), 6, 2)],
    ("hh", "pp"): [(Fraction(1), 5, 3)],
    ("gg", "pp"): [(Fraction(-1), 7, 1)],
}


def legacy_exact_block(n, j):
    st = states_for(j)
    out = [[None] * len(st) for _ in st]
    for i, a in enumerate(st):
        for k, c in enumerate(st):
            key = (a, c) if i <= k else (c, a)
            m1, m2 = LAM[key[0]], LAM[key[1]]
            terms = [((coef * n ** 4 * v, Fraction(0)), p, q + 2 * e)
                     for coef, p, q in LEGACY_TERMS[key] for e, v in enumerate(common(n)) if v]
            big_f, (re, _) = project(j, m1, m2, terms)
            out[i][k] = (big_f, re)
    return st, out


def legacy_section():
    st, blk = legacy_exact_block(1, 3)
    # det = F_00 r_00 F_11 r_11 ... with sqrt factors: R_ik = sqrt(F_ik) r_ik and F_ik = f_i f_k.
    f = [factorial(3 + LAM[s]) * factorial(3 - LAM[s]) for s in st]
    r = [[blk[i][k][1] for k in range(2)] for i in range(2)]
    exact_det = f[0] * f[1] * (r[0][0] * r[1][1] - r[0][1] * r[1][0])
    from partial_waves import coupled_level  # copied R2 module, used exactly as R2 did
    minima, drift, float_vs_exact = [], 0.0, 0.0
    for n in range(1, 4):
        a, b = [coupled_level(n, size) for size in (48, 96)]
        drift = max(drift, max(float(np.max(np.abs(np.array(x["matrix"]) - np.array(y["matrix"])))) for x, y in zip(a, b)))
        minima.append([min(min(row["eigenvalues"]) for row in b if len(row["channels"]) == dim) for dim in (2, 3)])
        for row in b:
            stx, ex = legacy_exact_block(n, row["J"])
            m = np.array([[float(mp.sqrt(ex[i][k][0]) * mpq(ex[i][k][1])) for k in range(len(stx))]
                          for i in range(len(stx))])
            float_vs_exact = max(float_vs_exact, float(np.max(np.abs(m - np.array(row["matrix"])))))
    return {"det_n1_J3": [exact_det.numerator, exact_det.denominator], "minima": minima}, \
           {"node_drift_48_96": drift, "float_vs_exact_projection": float_vs_exact,
            "minima_order": "[min eigenvalue over 2x2 blocks, min eigenvalue over 3x3 blocks] (R2 partial_waves.run)"}


# ----------------------------------------------------------------------------------------
def run(smeared_prec=34):
    raw, eta, eff = kernel()
    fixed, fixed_diag = [], []
    for n in LEVELS:
        blocks, diag = fixed_level(n)
        fixed.append({"n": n, "blocks": blocks})
        active = [d for d in diag if d["J"] <= 2 * n + 2]
        fixed_diag.append({
            "n": n, "blocks": diag,
            "min_eigenvalue": min(min(d["eigenvalues"]) for d in active),
            "min_eigenvalue_below_leading_spin": min(min(d["eigenvalues"]) for d in active if d["J"] < 2 * n + 2),
            "min_principal_minor": fstr(min(Fraction(d["min_principal_minor"]) for d in active)),
            "min_nonzero_principal_minor": fstr(min(m for d in active for m in principal_minors(
                [[Fraction(v) for v in r] for r in d["Q"]]) if m > 0)),
            "leading_spin_rank": active[-1]["rank"],
            "all_psd_exact": all(d["psd_exact"] for d in active)})

    # exact PSD certificate for every level used by the smeared rows
    extra = []
    for n in range(1, max(max(smear_levels(s)) for s in SMEARED_S) + 1):
        worst, ok = None, True
        for j in range(1, 2 * n + 5):
            st, d2, q = exact_block(n, j)
            minors = principal_minors([list(r) for r in q])
            ok &= all(v >= 0 for v in minors)
            if j > 2 * n + 2:
                ok &= all(v == 0 for r in q for v in r)
            worst = min(minors) if worst is None else min(worst, min(minors))
        extra.append({"n": n, "psd_exact": ok, "min_principal_minor": fstr(worst)})

    # determinant certificate
    st, d2, q = exact_block(1, 3)
    det_q = q[0][0] * q[1][1] - q[0][1] * q[1][0]
    klt_det = det_q * d2[0] * d2[1]

    # factorization cross-check
    gram = 0.0
    with mp.workdps(40):
        for n in LEVELS:
            level_size = max(abs(v) for b in fixed[n - 1]["blocks"] for r in b["matrix"] for v in r)
            for b in fixed[n - 1]["blocks"]:
                stx, fac = factorized_block(n, b["J"])
                _, d2x, qx = exact_block(n, b["J"])
                size = max(max(abs(v) for r in b["matrix"] for v in r), 0.0) or level_size
                for i in range(len(stx)):
                    for k in range(len(stx)):
                        direct = mp.sqrt(mpq(d2x[i] * d2x[k])) * mpq(qx[i][k])
                        gram = max(gram, float(abs(fac[i, k] - direct)) / size)
    schur = [schur_certificate(n) for n in range(1, max(max(smear_levels(s)) for s in SMEARED_S) + 1)]

    contour = contour_checks()
    identities = vs_identity_checks()
    smeared, smear_disc, smear_diag = smeared_section(smeared_prec)
    legacy, legacy_diag = legacy_section()

    hint = exact_block(1, 3)
    g_, f_ = hint[1][0] * hint[2][0][0], hint[1][1] * hint[2][1][1]
    off2 = hint[1][0] * hint[1][1] * hint[2][0][1] ** 2
    diagnostics = {
        "scope": "tree-level type II KLT residues at finite truncation (levels 1..12, J <= 2n+4); not full nonperturbative 4D quantum-gravity consistency",
        "normalization": "M_4 = -sin(pi s) A_open(1234) A_open(1243) = pi * M_FT * VS; blocks use -Res[M_4/pi] = K n^4 P(theta) prod_{a<n}(a+t)^2/(n (n-1)! n!)",
        "partial_wave": "R_ca(J) = (2J+1)/2 int dcos d^J_{l_a l_c}(theta) [-Res M(a->c)]; row c (out), column a (in); matrix = D Q D",
        "states": STATE_NOTE,
        "phase_convention": ("incoming spinors (1,0),(0,1) crossed with lambda(-p)=i lambda(p); outgoing spinors R_y(theta)(1,0)=(c,g), "
                             "R_y(theta)(0,1)=(-g,c). In- and out-bases coincide at theta=0, so Hermiticity is a test, not an input."),
        "overall_sign_calibration": eta,
        "kernel_raw": {f"{a}->{c}": {"K": v["K"], "P": f"c^{v['p']} g^{v['q']}"} for (a, c), v in raw.items()},
        "kernel_effective": {f"{a}->{c}": v for (a, c), v in eff.items()},
        "forward_universality": {a: eff[a, a] for a in STATES},
        "hint_n1_J3": {"g": fstr(g_), "f": fstr(f_), "off_squared": fstr(off2), "det": fstr(g_ * f_ - off2)},
        "fixed": fixed_diag,
        "exact_psd_levels": extra,
        "factorization": {"gram_defect": gram,
                          "schur_certified_levels": [row["n"] for row in schur if row["certified"]],
                          "schur": [row for row in schur if row["n"] <= max(LEVELS)],
                          "schur_signs": [[row["n"], row["sign_L"], row["sign_R"]] for row in schur],
                          "construction": "closed residue = (-1)^n eta * A_L f_L(s_23) * A_R f_R(s_24); open factors expanded in d^j and recombined with Clebsch-Gordan coefficients"},
        "contour_rows": contour,
        "identities": identities,
        "smeared": smear_diag,
        "smeared_weighted_sum_discrepancy": smear_disc,
        "smeared_weights": "w_n(s) = rho(s/n) * s^2 / n^3: Jacobian s/n^2 of delta(s/T - n) times T = s/n from M_FT homogeneous of degree 1",
        "legacy": legacy_diag,
        "convention_invariance": convention_invariance(),
    }
    return {"fixed": fixed, "smeared": smeared, "klt_det_n1_J3": [klt_det.numerator, klt_det.denominator],
            "gram_defect": gram, "contour": [row["relative"] for row in contour], "legacy": legacy,
            "diagnostics": diagnostics}


def convention_invariance():
    """Eigenvalues are invariant under channel rephasing; PSD (inertia) under positive channel rescaling."""
    out = []
    rescale = {"hh": Fraction(1, 2), "gg": Fraction(3), "pp": Fraction(5, 7)}
    signs = {"hh": 1, "gg": -1, "pp": -1}
    for n in (1, 2, 3):
        for j in range(1, 2 * n + 3):
            st, d2, q = exact_block(n, j)
            base = np.linalg.eigvalsh(np.array(block_float(st, d2, q)))
            ph = [[signs[st[i]] * signs[st[k]] * q[i][k] for k in range(len(st))] for i in range(len(st))]
            rs = [[rescale[st[i]] * rescale[st[k]] * q[i][k] for k in range(len(st))] for i in range(len(st))]
            out.append({"n": n, "J": j,
                        "rephase_eigen_shift": float(np.max(np.abs(np.linalg.eigvalsh(np.array(block_float(st, d2, ph))) - base))),
                        "rescaled_psd_exact": all(v >= 0 for v in principal_minors(rs))})
    return {"max_rephase_eigen_shift": max(r["rephase_eigen_shift"] for r in out),
            "rescaled_all_psd": all(r["rescaled_psd_exact"] for r in out)}


if __name__ == "__main__":
    result = run()
    target = HERE / "results" / "dev"
    target.mkdir(parents=True, exist_ok=True)
    (target / "klt_four.json").write_text(json.dumps(result, allow_nan=False, indent=1) + "\n")
