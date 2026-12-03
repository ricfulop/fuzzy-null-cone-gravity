"""Independent IKKT checks for the X15E audit (own gammas, own Pfaffians, own quadrature).

1. Octonion-built SO(9) gammas (a construction unrelated to Track 15E's Kronecker chain).
2. Exact modular Pfaffians with primes below 2^31, CRT and an exact Hadamard bound:
   * Euclidean SU(3) at 15E's two certified integer points (sign and magnitude),
   * an opposite-sign SU(3) pair found from my own random search,
   * the Euclidean SU(4) phase witness as exact Gaussian integers.
3. SU(2): numerical identity Pf = c det(Gram)^4 (Euclidean) and Pf = c det(G_s - x0 x0^T)^4
   (Lorentzian), the quartic action identity, then the N=2 Lorentzian time extent by a
   cumulant expansion of the time Gaussian and a radial-simplex quadrature.
4. Euclidean SU(2) quadrature, Ward identities and the exact Ward interval [81/2300, 27/20].
5. A one-dimensional Cauchy check showing why a radial-only contour cannot move per-angle weights.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.special import roots_legendre

from audit_common import TRACK15E_MIRROR, merge_section, read_json

# ---------------------------------------------------------------------------
# 1. Gamma matrices from octonion left multiplication
# ---------------------------------------------------------------------------

FANO = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]


def octonion_left():
    """Integer 8x8 left-multiplication matrices L(e_i), i = 1..7."""
    table = {}
    for a, b, c in FANO:
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            table[(x, y)] = (1, z)
            table[(y, x)] = (-1, z)
    mats = []
    for i in range(1, 8):
        L = np.zeros((8, 8), dtype=np.int64)
        for j in range(8):
            if j == 0:
                sign, k = 1, i
            elif j == i:
                sign, k = -1, 0
            else:
                sign, k = table[(i, j)]
            L[k, j] = sign
        mats.append(L)
    return mats


def so9_gammas():
    """Nine real symmetric 16x16 integer matrices with {g_i, g_j} = 2 delta_ij."""
    sig = octonion_left() + [np.eye(8, dtype=np.int64)]
    zero = np.zeros((8, 8), dtype=np.int64)
    gam = [np.block([[zero, s], [s.T, zero]]) for s in sig]
    gam.append(np.block([[np.eye(8, dtype=np.int64), zero], [zero, -np.eye(8, dtype=np.int64)]]))
    return gam


def clifford_defect(gam):
    worst = 0
    for i, a in enumerate(gam):
        if np.any(a != a.T):
            return -1
        for j, b in enumerate(gam):
            target = 2 * np.eye(16, dtype=np.int64) * (i == j)
            worst = max(worst, int(np.max(np.abs(a @ b + b @ a - target))))
    return worst


# ---------------------------------------------------------------------------
# su(N) bases and the fermion matrix
# ---------------------------------------------------------------------------


def integer_basis(n):
    """Generalized Gell-Mann basis in Track 15E's stated integer normalization."""
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex)
            a[i, j] = a[j, i] = 1
            rows.append(a)
            a = np.zeros((n, n), complex)
            a[i, j], a[j, i] = -1j, 1j
            rows.append(a)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        for m in range(k):
            a[m, m] = 1
        a[k, k] = -k
        rows.append(a)
    return np.asarray(rows)


def orthonormal_su2():
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
         np.array([[1, 0], [0, -1]], complex)]
    return np.asarray(s) / math.sqrt(2)


def adjoint_forms(basis, coords):
    """F[mu, a, b] = -i Tr(T_a [X_mu, T_b]) with X_mu = sum_c coords[mu, c] T_c."""
    X = np.einsum("mc,cij->mij", coords, basis)
    comm = np.einsum("mij,bjk->mbik", X, basis) - np.einsum("bij,mjk->mbik", basis, X)
    return -1j * np.einsum("aij,mbji->mab", basis, comm)


def fermion_matrix(sigmas, basis, coords):
    F = adjoint_forms(basis, coords)
    return sum(np.kron(s, f) for s, f in zip(sigmas, F))


def euclidean_sigmas(gam9):
    return [1j * np.eye(16)] + [g.astype(complex) for g in gam9]


def lorentzian_sigmas(gam9):
    return [np.eye(16, dtype=complex)] + [g.astype(complex) for g in gam9]


# ---------------------------------------------------------------------------
# 2. Exact modular Pfaffians
# ---------------------------------------------------------------------------


def pf_mod(matrix, p):
    """Pfaffian of an integer skew matrix modulo a prime p < 2^31 (Schur-complement elimination)."""
    a = np.asarray(matrix, dtype=np.int64) % p
    n = len(a)
    if n % 2 or np.any((a + a.T) % p):
        raise ValueError("expected an even skew matrix")
    value = 1
    for k in range(0, n, 2):
        nz = np.flatnonzero(a[k, k + 1:])
        if nz.size == 0:
            return 0
        j = k + 1 + int(nz[0])
        if j != k + 1:
            a[[k + 1, j]] = a[[j, k + 1]]
            a[:, [k + 1, j]] = a[:, [j, k + 1]]
            value = -value
        piv = int(a[k, k + 1])
        value = (value * piv) % p
        inv = pow(piv, p - 2, p)
        u, v = a[k, k + 2:].copy(), a[k + 1, k + 2:].copy()
        upd = (np.outer(v, u) % p - np.outer(u, v) % p) % p
        a[k + 2:, k + 2:] = (a[k + 2:, k + 2:] + (upd * inv) % p) % p
    return value % p


def pf_float(matrix):
    """Floating Pfaffian with partial pivoting (value, not log)."""
    a = np.array(matrix, dtype=complex)
    n = len(a)
    value = 1 + 0j
    for k in range(0, n, 2):
        j = k + 1 + int(np.argmax(np.abs(a[k, k + 1:])))
        if j != k + 1:
            a[[k + 1, j]] = a[[j, k + 1]]
            a[:, [k + 1, j]] = a[:, [j, k + 1]]
            value = -value
        piv = a[k, k + 1]
        if piv == 0:
            return 0j
        value *= piv
        u, v = a[k, k + 2:].copy(), a[k + 1, k + 2:].copy()
        a[k + 2:, k + 2:] += (np.outer(v, u) - np.outer(u, v)) / piv
    return value


def primes_below(limit, count, residue=None):
    out, q = [], limit - 1
    while len(out) < count:
        if q % 2 and all(q % d for d in range(3, int(q ** 0.5) + 1, 2)):
            if residue is None or q % 4 == residue:
                out.append(q)
        q -= 1
    return out


def hadamard_sq(int_rows):
    """Exact integer bound B with |Pf|^2 = |det| <= prod ||row||_2, returned as prod ||row||^2."""
    bound = 1
    for row in int_rows:
        bound *= sum(int(v) * int(v) for v in row)
    return bound


def crt_signed(residues, primes):
    x, m = 0, 1
    for r, p in zip(residues, primes):
        x += m * (((r - x) * pow(m, -1, p)) % p)
        m *= p
    if x > m // 2:
        x -= m
    return x, m


def exact_real_pf(int_matrix):
    rows = [[int(v) for v in row] for row in int_matrix]
    b2 = hadamard_sq(rows)               # |Pf|^4 <= b2  (|Pf|^2 <= sqrt(b2))
    primes, residues, modulus = [], [], 1
    pool = primes_below(2 ** 31, 400)
    for p in pool:
        # need modulus > 2 |Pf|; sufficient: modulus^4 > 16 * b2
        if modulus ** 4 > 16 * b2:
            break
        primes.append(p)
        residues.append(pf_mod(int_matrix, p))
        modulus *= p
    value, modulus = crt_signed(residues, primes)
    if value ** 4 > b2:
        raise ArithmeticError("CRT value violates the Hadamard bound")
    return value, modulus, b2, primes


def sqrt_minus_one(p):
    for g in range(2, p):
        r = pow(g, (p - 1) // 4, p)
        if (r * r) % p == p - 1:
            return r
    raise ValueError


def exact_gaussian_pf(re_part, im_part):
    """Exact Gaussian-integer Pfaffian a + b i via primes p = 1 mod 4 (i -> r, r^2 = -1)."""
    rows = [[int(x) ** 2 + int(y) ** 2 for x, y in zip(r1, r2)] for r1, r2 in zip(re_part, im_part)]
    b2 = 1
    for row in rows:
        b2 *= sum(row)
    primes = []
    ra, rb, modulus = [], [], 1
    for p in primes_below(2 ** 31, 600, residue=1):
        if modulus ** 4 > 16 * b2:
            break
        r = sqrt_minus_one(p)
        u = pf_mod(re_part + r * im_part, p)
        v = pf_mod(re_part - r * im_part, p)
        inv2 = pow(2, p - 2, p)
        ra.append(((u + v) * inv2) % p)
        rb.append(((u - v) * inv2 * pow(r, p - 2, p)) % p)
        primes.append(p)
        modulus *= p
    a, _ = crt_signed(ra, primes)
    b, _ = crt_signed(rb, primes)
    if (a * a + b * b) ** 2 > b2:
        raise ArithmeticError("Gaussian CRT value violates the Hadamard bound")
    return a, b, len(primes)


def iangle(y, x):
    """atan2 for arbitrarily large integers (scaled to float range)."""
    shift = max(abs(x).bit_length(), abs(y).bit_length(), 60) - 60
    return math.atan2(y >> shift if y >= 0 else -((-y) >> shift),
                      x >> shift if x >= 0 else -((-x) >> shift))


def to_int_matrix(m):
    re = np.rint(m.real).astype(np.int64)
    im = np.rint(m.imag).astype(np.int64)
    if np.max(np.abs(m.real - re)) > 1e-9 or np.max(np.abs(m.imag - im)) > 1e-9:
        raise ArithmeticError("matrix is not Gaussian-integral")
    return re, im


def pfaffian_checks(gam9):
    cert = read_json(TRACK15E_MIRROR / "pfaffian_certificate.json")
    sig_e = euclidean_sigmas(gam9)
    out = {"source": "pfaffian_certificate.json integer coordinates (data only)"}
    # --- SU(3) signed pair at 15E's certified points (rows 0 and 9 vanish) ---
    basis3 = integer_basis(3)
    su3 = []
    for row in cert["euclidean_su3_signed_exact"]:
        x = np.asarray(row["integer_coordinates"], dtype=float)
        re, im = to_int_matrix(fermion_matrix(sig_e, basis3, x))
        if np.any(im):
            raise ArithmeticError("SU(3) witness is not real")
        value, modulus, b2, primes = exact_real_pf(re)
        fl = pf_float(re.astype(float))
        su3.append({"pfaffian": str(value), "sign": int(np.sign(value)),
                    "matches_15E_integer": value == int(row["pfaffian"]),
                    "abs_matches_15E": abs(value) == abs(int(row["pfaffian"])),
                    "float_sign_agrees": bool(np.sign(fl.real) == np.sign(value)),
                    "primes_used": len(primes), "prime_max": max(primes),
                    "modulus_exceeds_twice_bound": modulus ** 4 > 16 * b2,
                    "decimal_digits": len(str(abs(value)))})
    out["su3_certified_points"] = su3
    out["su3_opposite_signs_verified"] = su3[0]["sign"] * su3[1]["sign"] == -1
    # --- my own random search on 8-plane configurations, orthogonal-to-15E seed ---
    rng = np.random.default_rng(91500)
    signs, found = [], None
    for trial in range(40):
        x = np.zeros((10, 8))
        x[1:9] = rng.integers(-2, 3, (8, 8))
        re, _ = to_int_matrix(fermion_matrix(sig_e, basis3, x))
        s = int(np.sign(pf_float(re.astype(float)).real))
        signs.append(s)
        if found is None and len(set(signs)) == 2:
            found = trial
            break
    own_pair = None
    if found is not None:
        # exact recomputation of the last two draws with opposite signs
        idx_pos = signs.index(1)
        idx_neg = signs.index(-1)
        rng = np.random.default_rng(91500)
        draws = []
        for trial in range(found + 1):
            x = np.zeros((10, 8))
            x[1:9] = rng.integers(-2, 3, (8, 8))
            draws.append(x)
        exact = []
        for k in (idx_pos, idx_neg):
            re, _ = to_int_matrix(fermion_matrix(sig_e, basis3, draws[k]))
            exact.append(exact_real_pf(re)[0])
        own_pair = {"trials_needed": found + 1, "exact_values_sign": [int(np.sign(v)) for v in exact],
                    "exact_digits": [len(str(abs(v))) for v in exact]}
    out["su3_own_random_pair"] = own_pair
    # --- SU(3) with a generic 10-direction point: Pfaffian is real (rank <= 8) ---
    rng = np.random.default_rng(7)
    x = rng.integers(-2, 3, (10, 8)).astype(float)
    m = fermion_matrix(sig_e, basis3, x)
    out["su3_generic_10d_float_pf_imag_over_abs"] = float(abs(pf_float(m).imag) / abs(pf_float(m)))
    # --- SU(4) phase witness: exact Gaussian integers ---
    w4 = [w for w in cert["witnesses"] if w["N"] == 4][0]
    basis4 = integer_basis(4)
    vals = []
    for coords in w4["integer_coordinates"]:
        re, im = to_int_matrix(fermion_matrix(sig_e, basis4, np.asarray(coords, dtype=float)))
        a, b, nprime = exact_gaussian_pf(re, im)
        vals.append((a, b, nprime))
    (a1, b1, n1), (a2, b2_, n2) = vals
    cross_im = b1 * a2 - a1 * b2_          # Im(Pf1 * conj Pf2)
    p = 65537
    r = 256
    img = lambda a, b: (a + r * b) % p
    imgc = lambda a, b: (a - r * b) % p
    cross_mod = (img(a1, b1) * imgc(a2, b2_) - img(a2, b2_) * imgc(a1, b1)) % p
    out["su4_witness"] = {
        "pf1": [str(a1), str(b1)], "pf2": [str(a2), str(b2_)],
        "arg1_rad": iangle(b1, a1), "arg2_rad": iangle(b2_, a2),
        "im_pf1_conj_pf2_nonzero": cross_im != 0,
        "relative_phase_rad": iangle(cross_im, a1 * a2 + b1 * b2_),
        "cross_difference_mod_65537": int(cross_mod),
        "fifteen_e_cross_difference_mod_65537": int(w4["relative_phase_cross_difference_mod"]),
        "matches_15E_up_to_conjugation": int(cross_mod) in (int(w4["relative_phase_cross_difference_mod"]),
                                                            (p - int(w4["relative_phase_cross_difference_mod"])) % p),
        "primes_used": [n1, n2]}
    return out


# ---------------------------------------------------------------------------
# 3. SU(2) identities and the Lorentzian benchmark
# ---------------------------------------------------------------------------


def su2_identities(gam9, samples=6):
    rng = np.random.default_rng(1505)
    T = orthonormal_su2()
    ratios_e, ratios_l, pf_l_real_nonneg, action_err = [], [], [], []
    quartic = np.full((10, 10), 1 - 1j)
    quartic[0, :] = quartic[:, 0] = 1 + 1j
    for _ in range(samples):
        x = rng.normal(size=(10, 3))
        G = x.T @ x
        Gs = x[1:].T @ x[1:]
        pe = pf_float(fermion_matrix(euclidean_sigmas(gam9), T, x))
        pl = pf_float(fermion_matrix(lorentzian_sigmas(gam9), T, x))
        ratios_e.append(pe / np.linalg.det(G) ** 4)
        ratios_l.append(pl / np.linalg.det(Gs - np.outer(x[0], x[0])) ** 4)
        pf_l_real_nonneg.append(abs(pl.imag) / abs(pl) < 1e-10 and pl.real >= 0)
        # action identity: -(N/4) sum_{mu != nu} c Tr[X,X]^2 vs reduced Gram form
        X = np.einsum("mc,cij->mij", x, T)
        s4 = 0
        for mu in range(10):
            for nu in range(10):
                if mu != nu:
                    cm = X[mu] @ X[nu] - X[nu] @ X[mu]
                    s4 += -(2 / 4) * quartic[mu, nu] * np.trace(cm @ cm)
        lam = np.linalg.eigvalsh(Gs)
        e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]
        red = 2 * (1 - 1j) * e2 + 2 * (1 + 1j) * (x[0] @ x[0] * np.trace(Gs) - x[0] @ Gs @ x[0])
        action_err.append(abs(s4 - red) / abs(red))
    re, rl = np.asarray(ratios_e), np.asarray(ratios_l)
    return {"euclidean_pf_over_detG4_relative_spread": float(np.ptp(np.abs(re)) / np.mean(np.abs(re))),
            "euclidean_ratio_phase_spread": float(np.ptp(np.angle(re))),
            "lorentzian_pf_over_det(Gs-x0x0)^4_relative_spread": float(np.ptp(np.abs(rl)) / np.mean(np.abs(rl))),
            "lorentzian_ratio_phase_spread": float(np.ptp(np.angle(rl))),
            "lorentzian_su2_pf_real_nonnegative_all_samples": bool(all(pf_l_real_nonneg)),
            "quartic_action_identity_max_relative_error": float(max(action_err))}


def gauss_legendre(a, b, n):
    x, w = roots_legendre(n)
    return (b - a) / 2 * x + (b + a) / 2, (b - a) / 2 * w


def simplex_rule(n):
    """Ordered simplex u1 >= u2 >= u3 >= 0, sum 1; Duffy map with Jacobian s/6 (times 1 for trace)."""
    s, ws = gauss_legendre(0, 1, n)
    t, wt = gauss_legendre(0, 1, n)
    S, Tt = np.meshgrid(s, t, indexing="ij")
    W = np.outer(ws, wt) * S / 6
    c = S * Tt / 3
    d = S * (1 - Tt) / 2
    e = 1 - S
    u3, u2 = c, c + d
    u1 = c + d + e
    return np.stack([u1.ravel(), u2.ravel(), u3.ravel()]), W.ravel()


def radial_rule(rmax, panels, per_panel):
    edges = np.linspace(0, rmax, panels + 1)
    xs, ws = zip(*(gauss_legendre(a, b, per_panel) for a, b in zip(edges[:-1], edges[1:])))
    return np.concatenate(xs), np.concatenate(ws)


def lorentzian_x0sq(eps=1.0, m2=1.0, rmax=60.0, panels=12, per_panel=24, nsimp=64):
    """<Tr X_0^2 / N> for N=2 via eigenvalues of the 9x3 spatial block and an exact time Gaussian."""
    u, wu = simplex_rule(nsimp)
    r, wr = radial_rule(rmax, panels, per_panel)
    num = 0j
    den = 0j
    cs, ct = 2 * (eps - 1j), 2 * (eps + 1j)
    e2u = u[0] * u[1] + u[0] * u[2] + u[1] * u[2]
    vand = (u[0] - u[1]) * (u[0] - u[2]) * (u[1] - u[2])
    prod_u = u[0] * u[1] * u[2]
    for ri, wri in zip(r, wr):
        lam = ri * u                                     # 3 x P
        A = m2 + ct * (ri - lam)                        # time precision per G-eigendirection
        h = 1 / (2 * A)                                 # <z_a^2>
        w = h / lam                                     # Q = sum w_a zeta_a^2
        kap = [None] + [2 ** (n - 1) * math.factorial(n - 1) * np.sum(w ** n, axis=0) for n in range(1, 5)]
        mom = [np.ones_like(kap[1]), kap[1], kap[2] + kap[1] ** 2,
               kap[3] + 3 * kap[2] * kap[1] + kap[1] ** 3,
               kap[4] + 4 * kap[3] * kap[1] + 3 * kap[2] ** 2 + 6 * kap[2] * kap[1] ** 2 + kap[1] ** 4]
        # joint cumulants with one R = sum h_a zeta_a^2 and j copies of Q
        kr = [2 ** j * math.factorial(j) * np.sum(h * w ** j, axis=0) for j in range(5)]
        eq = sum(math.comb(4, k) * (-1) ** k * mom[k] for k in range(5))
        erq_k = []
        for k in range(5):
            erq_k.append(sum(math.comb(k, j) * kr[j] * mom[k - j] for j in range(k + 1)))
        erq = sum(math.comb(4, k) * (-1) ** k * erq_k[k] for k in range(5))
        base = (wri * ri ** 2 * (ri ** 3 * prod_u) ** 6.5 * ri ** 3 * vand * wu
                * np.prod(A, axis=0) ** -0.5 * np.exp(-m2 * ri - cs * ri ** 2 * e2u))
        den += np.sum(base * eq)
        num += np.sum(base * erq)
    return num / den / 2


def euclidean_su2(m2=1.0, rmax=80.0, panels=16, per_panel=24, nsimp=64):
    """Euclidean SU(2): weight det(G)^7 |Vandermonde| exp(-m2 trG - 2 e2) for the 10x3 Gram."""
    u, wu = simplex_rule(nsimp)
    r, wr = radial_rule(rmax, panels, per_panel)
    e2u = u[0] * u[1] + u[0] * u[2] + u[1] * u[2]
    vand = (u[0] - u[1]) * (u[0] - u[2]) * (u[1] - u[2])
    prod_u = u[0] * u[1] * u[2]
    mom = np.zeros(6)
    for ri, wri in zip(r, wr):
        base = wri * ri ** 2 * (ri ** 3 * prod_u) ** 7 * ri ** 3 * vand * wu * np.exp(-m2 * ri - 2 * ri ** 2 * e2u)
        s, q = ri, 2 * ri ** 2 * e2u
        mom += [np.sum(base), np.sum(base * s), np.sum(base * q), np.sum(base * s * s),
                np.sum(base * s * q), 0.0]
    z = mom[0]
    es, eq, ess, esq = mom[1] / z, mom[2] / z, mom[3] / z, mom[4] / z
    return {"extent_per_axis": es / 20, "ward1_residual": m2 * es + 2 * eq - 27,
            "ward2_residual": m2 * ess + 2 * esq - 28 * es}


def ward_interval():
    """Exact Ward interval for <Tr X_mu^2 / N> at m = 1 from two Ward identities and 0 <= q <= 2 s^2/3."""
    D, p = 30, 24
    w1 = Fraction(D + p, 2)             # m^2 <s> + 2<q> = 27
    w2 = Fraction(D + p + 2, 2)         # m^2 <s^2> + 2<sq> = 28 <s>
    upper_s = w1                        # q >= 0
    lower_s = w1 / (1 + Fraction(4, 3) * w2)   # 27 <= <s> + (4/3)<s^2> <= <s>(1 + (4/3) 28)
    return {"ward_constants": [str(w1), str(w2)], "s_interval": [str(lower_s), str(upper_s)],
            "extent_interval": [str(lower_s / 20), str(upper_s / 20)],
            "matches_15E": [str(lower_s / 20), str(upper_s / 20)] == ["81/2300", "27/20"]}


def gram_bound_check(samples=20000):
    rng = np.random.default_rng(3)
    worst = -1.0
    for _ in range(samples // 1000):
        x = rng.normal(size=(1000, 10, 3)) * rng.exponential(size=(1000, 1, 1))
        lam = np.linalg.eigvalsh(np.einsum("nmi,nmj->nij", x, x))
        s = lam.sum(axis=1)
        q = 2 * (lam[:, 0] * lam[:, 1] + lam[:, 0] * lam[:, 2] + lam[:, 1] * lam[:, 2])
        worst = max(worst, float(np.max(q / (2 * s ** 2 / 3))))
    return worst


# ---------------------------------------------------------------------------
# 5. Radial contours cannot change per-angle weights (Cauchy)
# ---------------------------------------------------------------------------


def radial_cauchy_demo():
    from scipy.integrate import quad
    a, b, k = 1.0 + 0.3j, 0.7 - 0.9j, 13

    def f(z):
        return z ** k * np.exp(-a * z * z - b * z ** 4)

    def ray(theta):
        e = np.exp(1j * theta)
        re = quad(lambda t: (f(t * e) * e).real, 0, np.inf, limit=400, epsabs=0, epsrel=1e-13)[0]
        im = quad(lambda t: (f(t * e) * e).imag, 0, np.inf, limit=400, epsabs=0, epsrel=1e-13)[0]
        return re + 1j * im

    base = ray(0.0)
    rotated = ray(0.12)
    return {"relative_change_between_rays": float(abs(rotated - base) / abs(base)),
            "note": "Both rays lie in the convergence sector, so the per-angle radial integral is contour independent."}


def main():
    gam9 = so9_gammas()
    out = {"gamma_construction": "octonion left multiplication (Fano triples), integer 16x16",
           "clifford_max_defect": clifford_defect(gam9)}
    out["pfaffians"] = pfaffian_checks(gam9)
    out["su2_identities"] = su2_identities(gam9)
    coarse = lorentzian_x0sq(panels=14, per_panel=28, nsimp=72)
    fine = lorentzian_x0sq(panels=20, per_panel=32, nsimp=96)
    ref = complex(0.0538362979, -0.0401134226)
    out["lorentzian_n2"] = {
        "x0sq": [fine.real, fine.imag],
        "coarse_vs_fine_abs": abs(fine - coarse),
        "abs_difference_to_gate5a_reference": abs(fine - ref),
        "imag_over_one_percent_width": abs(fine.imag) / (0.01 * abs(fine.real)),
        "distance_to_real_slice": abs(fine.imag)}
    e_coarse = euclidean_su2(panels=16, per_panel=28, nsimp=72)
    e_fine = euclidean_su2(panels=24, per_panel=32, nsimp=96)
    out["euclidean_su2"] = {"extent_fine": e_fine["extent_per_axis"],
                            "extent_coarse_diff": abs(e_fine["extent_per_axis"] - e_coarse["extent_per_axis"]),
                            "ward1_residual": e_fine["ward1_residual"],
                            "ward2_residual": e_fine["ward2_residual"],
                            "difference_to_15E_0.2236277576": abs(e_fine["extent_per_axis"] - 0.2236277576149293)}
    wi = ward_interval()
    lo, hi = Fraction(wi["extent_interval"][0]), Fraction(wi["extent_interval"][1])
    wi["quadrature_inside"] = bool(float(lo) <= e_fine["extent_per_axis"] <= float(hi))
    wi["max_sampled_q_over_bound"] = gram_bound_check()
    out["ward"] = wi
    out["radial_cauchy"] = radial_cauchy_demo()
    merge_section("ikkt", out)
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, default=str)[:6000])
