"""Shared tools for W44-LORENTZ3D: q-numbers, U_q(sl2) (x) U_q(sl2) Lorentz modules, coproducts,
R-matrices, star structures and invariant forms, q-Gel'fand-Naimark generators, Bisognano-Wichmann
statistics, strict JSON, decisions and figures.

Every stage imports this module first. It pins all BLAS pools to one thread before NumPy loads, so
replays are single-threaded and deterministic.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
import scipy.sparse as sps  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = Path(os.environ.get("W44_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W44_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W44_DECISIONS", str(HERE / "decisions.tsv")))

with open(HERE / "design_gate.json", "r", encoding="utf-8") as _handle:
    DESIGN = json.loads(_handle.read())

BANNED = chr(111) + chr(114) + chr(120)
BETA = 2.0 * math.pi
AREAS = DESIGN["scales"]["areas_planck"]
LADDER = DESIGN["scales"]["numeric_ladders"]
THR = DESIGN["thresholds"]
W43_DIR = REPO / "exploratory" / "wave43_fusion_b_multiparticle_qlorentz_chiral_matter"
INV2_DIR = REPO / "exploratory" / "wave42_inv2_covariant_horizon_algebra_uq_boost"
INV1_DIR = REPO / "exploratory" / "wave42_inv1_instanton_safe_chiral_smg"
KINDS = ("A", "B", "B1")
GATED = ("A", "B")
KEYS = ("EA", "FA", "Az", "EB", "FB", "Bz")
SPECIES = 48


# ---------------------------------------------------------------------------
# Scales
# ---------------------------------------------------------------------------
def level_primary(area: int) -> int:
    return area // 4


def p_primary(area: int) -> int:
    return level_primary(area) + 2


def level_secondary(area: int) -> int:
    return math.isqrt(int(area))


def n_cell_of_area(area: int) -> int:
    jm = math.isqrt(int(area))
    return 2 * (((jm + 1) ** 2) // 2)


# ---------------------------------------------------------------------------
# q-numbers for the three parameterizations
#   A : q = exp(i pi/p),  [x] = sin(pi x/p)/sin(pi/p)
#   B : q = exp(-pi/p),   [x] = sinh(pi x/p)/sinh(pi/p)
#   B1: q = exp(-1/p),    [x] = sinh(x/p)/sinh(1/p)   (diagnostic)
# ---------------------------------------------------------------------------
def qnum(x, p: int, kind: str) -> float:
    if kind == "A":
        return math.sin(math.pi * x / p) / math.sin(math.pi / p)
    if kind == "B":
        return math.sinh(math.pi * x / p) / math.sinh(math.pi / p)
    if kind == "B1":
        return math.sinh(x / p) / math.sinh(1.0 / p)
    raise ValueError(kind)


def qnum_mp(x, p: int, kind: str):
    x = mp.mpf(x)
    if kind == "A":
        return mp.sin(mp.pi * x / p) / mp.sin(mp.pi / p)
    if kind == "B":
        return mp.sinh(mp.pi * x / p) / mp.sinh(mp.pi / p)
    if kind == "B1":
        return mp.sinh(x / p) / mp.sinh(mp.mpf(1) / p)
    raise ValueError(kind)


def log_q(p: int, kind: str) -> complex:
    """log q for the parameterization: i pi/p, -pi/p or -1/p."""
    if kind == "A":
        return complex(0.0, math.pi / p)
    if kind == "B":
        return complex(-math.pi / p, 0.0)
    if kind == "B1":
        return complex(-1.0 / p, 0.0)
    raise ValueError(kind)


def qval(p: int, kind: str) -> complex:
    lq = log_q(p, kind)
    return complex(math.exp(lq.real) * math.cos(lq.imag), math.exp(lq.real) * math.sin(lq.imag))


def qpow_diag(weights, p: int, kind: str, s: float) -> np.ndarray:
    """Diagonal matrix q^(s w) for the given weights."""
    lq = log_q(p, kind)
    w = np.asarray(weights, dtype=float)
    return np.diag(np.exp(s * w * lq.real) * np.exp(1j * s * w * lq.imag))


@mp.workdps(40)
def delta_mp(x, p: int, kind: str):
    """delta(x) = x - [2x]_q/2: the deformation of [A_x, A_y] = i A_z on weight x (40 digits)."""
    return mp.mpf(x) - qnum_mp(2 * mp.mpf(x), p, kind) / 2


# ---------------------------------------------------------------------------
# U_q(sl2)_A (x) U_q(sl2)_B modules (dense; dimensions here are at most a few hundred)
# ---------------------------------------------------------------------------
def spin(j2: int, p: int, kind: str):
    """Spin j = j2/2 module: (Az, E, F) with basis m = -j..j ascending, E|m> = sqrt([j-m][j+m+1])|m+1>."""
    d = j2 + 1
    ms = [(-j2 + 2 * i) / 2.0 for i in range(d)]
    az = np.diag(ms).astype(complex)
    e = np.zeros((d, d), dtype=complex)
    j = j2 / 2.0
    for i, m in enumerate(ms[:-1]):
        e[i + 1, i] = math.sqrt(qnum(j - m, p, kind) * qnum(j + m + 1, p, kind))
    return az, e, e.T.copy()


def lorentz_irrep(ja2: int, jb2: int, p: int, kind: str) -> dict:
    """(j_A, j_B) = V_jA (x) V_jB with A acting on the first factor and B on the second."""
    a = spin(ja2, p, kind)
    b = spin(jb2, p, kind)
    ia, ib = np.eye(ja2 + 1), np.eye(jb2 + 1)
    return {"Az": np.kron(a[0], ib), "EA": np.kron(a[1], ib), "FA": np.kron(a[2], ib),
            "Bz": np.kron(ia, b[0]), "EB": np.kron(ia, b[1]), "FB": np.kron(ia, b[2])}


def dsum(*mods) -> dict:
    out = {}
    for key in KEYS:
        blocks = [m[key] for m in mods]
        n = sum(b.shape[0] for b in blocks)
        mat = np.zeros((n, n), dtype=complex)
        o = 0
        for b in blocks:
            s = b.shape[0]
            mat[o:o + s, o:o + s] = b
            o += s
        out[key] = mat
    return out


PARTICLES = {"f": ((1, 0),), "fbar": ((0, 1),), "g": ((4, 0), (0, 4)), "v": ((1, 1),),
             "dirac": ((1, 0), (0, 1))}


def particle(name: str, p: int, kind: str) -> dict:
    return dsum(*[lorentz_irrep(a, b, p, kind) for (a, b) in PARTICLES[name]])


def weights(m: dict):
    return np.diag(m["Az"]).real.copy(), np.diag(m["Bz"]).real.copy()


def coprod(m1: dict, m2: dict, p: int, kind: str) -> dict:
    """Symmetric Drinfeld-Jimbo coproduct in each factor: Delta(E) = E (x) q^(X_z) + q^(-X_z) (x) E."""
    i1, i2 = np.eye(m1["Az"].shape[0]), np.eye(m2["Az"].shape[0])
    out = {}
    for sec in ("A", "B"):
        z1, z2 = m1[sec + "z"], m2[sec + "z"]
        w1, w2 = np.diag(z1).real, np.diag(z2).real
        out[sec + "z"] = np.kron(z1, i2) + np.kron(i1, z2)
        for g in ("E", "F"):
            out[g + sec] = (np.kron(m1[g + sec], qpow_diag(w2, p, kind, 1.0))
                            + np.kron(qpow_diag(w1, p, kind, -1.0), m2[g + sec]))
    return out


def product(names, p: int, kind: str, assoc: str = "left") -> dict:
    """Coproduct module of the named particles, ((1 2) 3) for assoc='left', (1 (2 3)) for 'right'."""
    mods = [particle(n, p, kind) for n in names]
    if assoc == "left":
        out = mods[0]
        for m in mods[1:]:
            out = coprod(out, m, p, kind)
        return out
    out = mods[-1]
    for m in reversed(mods[:-1]):
        out = coprod(m, out, p, kind)
    return out


def cartesian(m: dict):
    """L_i = A_i + B_i, K_i = -i (A_i - B_i) with A_x = (E + F)/2, A_y = (E - F)/(2i)."""
    ax = 0.5 * (m["EA"] + m["FA"])
    ay = (m["EA"] - m["FA"]) / 2j
    az = m["Az"]
    bx = 0.5 * (m["EB"] + m["FB"])
    by = (m["EB"] - m["FB"]) / 2j
    bz = m["Bz"]
    lops = [ax + bx, ay + by, az + bz]
    kops = [-1j * (ax - bx), -1j * (ay - by), -1j * (az - bz)]
    return lops, kops


EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}
GEN_NAMES = ("Lx", "Ly", "Lz", "Kx", "Ky", "Kz")
PAIRS = [(s, t) for s in range(6) for t in range(s + 1, 6)]            # the 15 unordered pairs
DEFORMED = {("Lx", "Ly"), ("Kx", "Ky"), ("Lx", "Ky"), ("Ly", "Kx")}     # predicted deformed pairs


def classical_target(s: int, t: int, lops, kops):
    """Right-hand side of [G_s, G_t] in so(3,1): [L,L] = i eps L, [L,K] = i eps K, [K,L] = i eps K, [K,K] = -i eps L."""
    gs, gt = s // 3, t // 3
    i, j = s % 3, t % 3
    out = np.zeros_like(lops[0])
    for k in range(3):
        e = EPS.get((i, j, k), 0)
        if not e:
            continue
        if gs == 0 and gt == 0:
            out = out + 1j * e * lops[k]
        elif gs != gt:
            out = out + 1j * e * kops[k]
        else:
            out = out - 1j * e * lops[k]
    return out


def defect_ops(m: dict) -> dict:
    """The 15 defect operators [G_s, G_t] - (classical right-hand side), keyed 'Lx,Ly' etc."""
    lops, kops = cartesian(m)
    gens = lops + kops
    out = {}
    for s, t in PAIRS:
        d = gens[s] @ gens[t] - gens[t] @ gens[s] - classical_target(s, t, lops, kops)
        out[f"{GEN_NAMES[s]},{GEN_NAMES[t]}"] = d
    return out


def pair_is_deformed(name: str) -> bool:
    a, b = name.split(",")
    return (a, b) in DEFORMED or (b, a) in DEFORMED


def opnorm(m) -> float:
    if m.size == 0:
        return 0.0
    return float(np.linalg.norm(m, 2))


# ---------------------------------------------------------------------------
# R-matrices
# ---------------------------------------------------------------------------
def flip(d1: int, d2: int) -> np.ndarray:
    """Permutation P: V1 (x) V2 -> V2 (x) V1."""
    perm = np.zeros((d1 * d2, d1 * d2))
    for i in range(d1):
        for j in range(d2):
            perm[j * d1 + i, i * d2 + j] = 1.0
    return perm


def r_sector(m1: dict, m2: dict, p: int, kind: str, sec: str) -> np.ndarray:
    """R_X = q^(2 X_z (x) X_z) sum_n q^(n(n-1)/2) (q - q^-1)^n/[n]! (q^(n X_z) E^n (x) F^n q^(-n X_z))."""
    q = qval(p, kind)
    z1, z2 = m1[sec + "z"], m2[sec + "z"]
    e1, f2 = m1["E" + sec], m2["F" + sec]
    w1, w2 = np.diag(z1).real, np.diag(z2).real
    lq = log_q(p, kind)
    expo = 2.0 * np.kron(w1, w2)
    pref = np.diag(np.exp(expo * lq.real) * np.exp(1j * expo * lq.imag))
    total = np.zeros((len(w1) * len(w2),) * 2, dtype=complex)
    fact = 1.0
    en = np.eye(len(w1), dtype=complex)
    fn = np.eye(len(w2), dtype=complex)
    for n in range(0, max(len(w1), len(w2)) + 1):
        if n > 0:
            fact *= qnum(n, p, kind)
            en = en @ e1
            fn = fn @ f2
        term = np.kron(qpow_diag(w1, p, kind, n) @ en, fn @ qpow_diag(w2, p, kind, -n))
        if not np.any(term):
            continue
        total += (q ** (n * (n - 1) / 2.0)) * ((q - 1.0 / q) ** n) / fact * term
    return pref @ total


def r_double(m1: dict, m2: dict, p: int, kind: str) -> np.ndarray:
    """Quantum-double orientation R = R_A (R_B)_21^(-1) on V1 (x) V2."""
    d1, d2 = m1["Az"].shape[0], m2["Az"].shape[0]
    perm = flip(d1, d2)
    rb21 = perm.T @ r_sector(m2, m1, p, kind, "B") @ perm
    return r_sector(m1, m2, p, kind, "A") @ np.linalg.inv(rb21)


# ---------------------------------------------------------------------------
# Star structures and invariant Hermitian forms
# ---------------------------------------------------------------------------
STAR_LORENTZ = {"EA": "FB", "FA": "EB", "Az": "Bz", "EB": "FA", "FB": "EA", "Bz": "Az"}
STAR_COMPACT = {"EA": "FA", "FA": "EA", "Az": "Az", "EB": "FB", "FB": "EB", "Bz": "Bz"}
STARS = {"lorentz": STAR_LORENTZ, "compact": STAR_COMPACT}


def support_ok(m: dict, star: dict, i: int, j: int) -> bool:
    """G_ij may be nonzero only if the Cartan equations X_z^dagger G = G X_z^* allow it."""
    for key in ("Az", "Bz"):
        if abs(m[key][i, i].real - m[star[key]][j, j].real) > 1e-9:
            return False
    return True


def structural_isotropic(m: dict, star: dict) -> list:
    """Weight vectors u with G_uu = 0 for every invariant form (support_ok(u, u) fails)."""
    n = m["Az"].shape[0]
    return [u for u in range(n) if not support_ok(m, star, u, u)]


def invariant_forms(m: dict, star: dict, tol: float = 1e-11) -> dict:
    """Real basis of Hermitian G with X^dagger G = G X^* for all six generators.

    The Cartan equations restrict the support of G exactly; the root-vector equations are solved on that
    support as a sparse linear system whose Gram matrix is diagonalized. Returns the forms (Frobenius
    normalized, orthonormal), the support size and the spectral gap of the system.
    """
    n = m["Az"].shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i, n) if support_ok(m, star, i, j)]
    units = []
    for (i, j) in pairs:
        units.append((i, j, 1.0 + 0.0j))
        if i != j:
            units.append((i, j, 1.0j))
    xs = {k: sps.csr_matrix(m[k]) for k in KEYS}
    xh = {k: xs[k].conj().T.tocsr() for k in KEYS}
    roots = ("EA", "FA", "EB", "FB")
    rows, cols, vals = [], [], []
    for u, (i, j, c) in enumerate(units):
        if i == j:
            g = sps.coo_matrix(([c], ([i], [j])), shape=(n, n)).tocsr()
        else:
            g = sps.coo_matrix(([c, np.conj(c)], ([i, j], [j, i])), shape=(n, n)).tocsr()
        for t, key in enumerate(roots):
            r = (xh[key] @ g - g @ xs[star[key]]).tocoo()
            for rr, cc, v in zip(r.row, r.col, r.data):
                base = ((t * n + int(rr)) * n + int(cc)) * 2
                if v.real != 0.0:
                    rows.append(u)
                    cols.append(base)
                    vals.append(float(v.real))
                if v.imag != 0.0:
                    rows.append(u)
                    cols.append(base + 1)
                    vals.append(float(v.imag))
    if not units:
        return {"forms": [], "support": 0, "gap_rel": 1.0, "null_rel_max": 0.0}
    amat = sps.csr_matrix((vals, (rows, cols)), shape=(len(units), len(roots) * n * n * 2))
    gram = (amat @ amat.T).toarray()
    w, v = np.linalg.eigh(gram)
    scale = max(1.0, float(w[-1]))
    null = w <= tol * scale
    forms = []
    for col in v[:, null].T:
        g = np.zeros((n, n), dtype=complex)
        for coef, (i, j, c) in zip(col, units):
            g[i, j] += coef * c
            if i != j:
                g[j, i] += coef * np.conj(c)
        forms.append(g / np.linalg.norm(g))
    gap = float(w[~null][0] / scale) if np.any(~null) else 1.0
    null_max = float(np.max(w[null]) / scale) if np.any(null) else 0.0
    return {"forms": forms, "support": len(pairs), "gap_rel": gap, "null_rel_max": null_max}


def invariance_residual(m: dict, star: dict, g: np.ndarray) -> float:
    return max(float(np.max(np.abs(m[k].conj().T @ g - g @ m[star[k]]))) for k in KEYS)


def singlet_dim(m: dict, tol: float = 1e-10) -> int:
    """Dimension of the trivial isotypic component: common kernel of the six generators."""
    stack = np.vstack([m[k] for k in KEYS])
    s = np.linalg.svd(stack, compute_uv=False)
    scale = max(1.0, float(s[0]))
    return int(m["Az"].shape[0] - np.sum(s > tol * scale))


def inertia(mat, tol: float = 1e-9):
    vals = np.linalg.eigvalsh(0.5 * (mat + mat.conj().T))
    scale = float(np.max(np.abs(vals))) if len(vals) else 1.0
    return (int(np.sum(vals > tol * scale)), int(np.sum(vals < -tol * scale)),
            int(np.sum(np.abs(vals) <= tol * scale)))


def best_margin(forms: list, starts: int = 2, axes: int = 4, seed: int = 7):
    """max over unit coefficient vectors c of lambda_min(sum c_k G_k) (SLSQP with the analytic gradient
    v^dagger G_k v of the lowest eigenvalue, fixed starts).

    Any feasible c gives a valid value, so the result is a certified lower bound of the maximum;
    returns (value, form attaining it).
    """
    from scipy.optimize import minimize
    if not forms:
        return -math.inf, None
    fs = [0.5 * (f + f.conj().T) for f in forms]
    k = len(fs)

    def comb(c):
        return sum(ci * f for ci, f in zip(c, fs))

    def value_and_grad(c):
        vals, vecs = np.linalg.eigh(comb(c))
        v = vecs[:, 0]
        grad = np.array([float(np.real(v.conj() @ f @ v)) for f in fs])
        return -float(vals[0]), -grad

    def lam_unit(c):
        c = np.asarray(c, dtype=float)
        return float(np.linalg.eigvalsh(comb(c / np.linalg.norm(c)))[0])

    rng = np.random.default_rng(seed)
    best_val, best_c = -math.inf, None
    candidates = [np.eye(k)[i] for i in range(min(k, axes))] + [rng.standard_normal(k) for _ in range(starts)]
    for x0 in candidates:
        x0 = x0 / np.linalg.norm(x0)
        for sgn in (1.0, -1.0):
            if k == 1:
                c = sgn * x0
            else:
                res = minimize(value_and_grad, sgn * x0, jac=True, method="SLSQP",
                               constraints=[{"type": "eq", "fun": lambda c: float(c @ c) - 1.0,
                                             "jac": lambda c: 2.0 * c}],
                               options={"maxiter": 120, "ftol": 1e-14})
                c = res.x
            val = lam_unit(c)
            if val > best_val:
                best_val, best_c = val, np.asarray(c) / np.linalg.norm(c)
    g = comb(best_c)
    return best_val, g / np.linalg.norm(g)


# ---------------------------------------------------------------------------
# q-Gel'fand-Naimark comparison model (W42-INV2 2B type, standard vector convention)
# ---------------------------------------------------------------------------
def qgn_generators(k02: int, j2_hi: int, p, rephase: bool = True):
    """Hermitian (L_x, L_y, L_z, K_x, K_y, K_z) on shells k0 <= j <= j_hi (doubled labels j2, m2).

    K_z |j,m> = C_j sqrt(j^2 - m^2)|j-1,m> - C_(j+1) sqrt((j+1)^2 - m^2)|j+1,m>,
    C_j = i sqrt(w_j/(4 j^2 - 1)), w_j = [j - k0]_q [j + k0]_q at q = exp(i pi/p) (p = None: j^2 - k0^2);
    K_x = -i[L_y, K_z], K_y = i[L_x, K_z] (standard vector convention). With rephase, the exact unitary
    diag(i^s), s the shell index, is applied, which makes L_x, L_z, K_x, K_z real. Returns (basis, gens)
    with dense complex generators.
    """
    basis = [(j2, m2) for j2 in range(k02, j2_hi + 1, 2) for m2 in range(-j2, j2 + 1, 2)]
    idx = {jm: i for i, jm in enumerate(basis)}
    dim = len(basis)
    lx = np.zeros((dim, dim), dtype=complex)
    ly = np.zeros((dim, dim), dtype=complex)
    lz = np.zeros((dim, dim), dtype=complex)
    kz = np.zeros((dim, dim), dtype=complex)

    def w_of(j2):
        if p is None:
            return (j2 * j2 - k02 * k02) / 4.0
        return qnum((j2 - k02) / 2.0, p, "A") * qnum((j2 + k02) / 2.0, p, "A")

    def cj(j2):
        w = w_of(j2)
        if w < 0.0:
            raise ValueError(f"negative structure coefficient at 2j={j2}: {w}")
        return 1j * math.sqrt(w / (j2 * j2 - 1.0))

    for (j2, m2), col in idx.items():
        j, m = j2 / 2.0, m2 / 2.0
        lz[col, col] = m
        if m2 + 2 <= j2:
            row = idx[(j2, m2 + 2)]
            amp = math.sqrt((j - m) * (j + m + 1))
            lx[row, col] += 0.5 * amp
            ly[row, col] += -0.5j * amp
        if m2 - 2 >= -j2:
            row = idx[(j2, m2 - 2)]
            amp = math.sqrt((j + m) * (j - m + 1))
            lx[row, col] += 0.5 * amp
            ly[row, col] += 0.5j * amp
        if j2 - 2 >= k02 and abs(m2) <= j2 - 2:
            kz[idx[(j2 - 2, m2)], col] += cj(j2) * math.sqrt(j * j - m * m)
        if j2 + 2 <= j2_hi and abs(m2) <= j2 + 2:
            kz[idx[(j2 + 2, m2)], col] += -cj(j2 + 2) * math.sqrt((j + 1) ** 2 - m * m)
    if rephase:
        powers = (1.0 + 0.0j, 1.0j, -1.0 + 0.0j, -1.0j)
        ph = np.array([powers[((j2 - k02) // 2) % 4] for (j2, _m2) in basis])
        kz = (ph.conj()[:, None] * kz) * ph[None, :]
        if np.any(kz.imag):
            raise AssertionError("rephased K_z is not exactly real")
    kx = -1j * (ly @ kz - kz @ ly)
    ky = 1j * (lx @ kz - kz @ lx)
    gens = [lx, ly, lz, kx, ky, kz]
    for g in gens:
        if np.linalg.norm(g - g.conj().T) > 1e-11 * max(1.0, np.linalg.norm(g)):
            raise ValueError("generator not Hermitian")
    return basis, gens


def qgn_single(k02: int, p: int, rephase: bool = True):
    """Full finite q-GN module: shells k0 .. p - 1 - k0."""
    return qgn_generators(k02, 2 * p - 2 - k02, p, rephase)


def primitive_two(gens1, gens2):
    """Primitive coproduct of six dense generators on V1 (x) V2."""
    e1 = np.eye(gens1[0].shape[0])
    e2 = np.eye(gens2[0].shape[0])
    return [np.kron(a, e2) + np.kron(e1, b) for a, b in zip(gens1, gens2)]


def phi_q(j, p: int) -> float:
    """q-GN structure function Phi_p(j) = [2j+1]_q/(2j+1) at q = exp(i pi/p)."""
    return qnum(2 * j + 1, p, "A") / (2 * j + 1)


# ---------------------------------------------------------------------------
# Bisognano-Wichmann statistics (W42-INV2 definitions)
# ---------------------------------------------------------------------------
def logsumexp(x) -> float:
    x = np.asarray(x, dtype=float)
    top = float(np.max(x))
    return top + math.log(float(np.sum(np.exp(x - top))))


def kms_residual(energies, logw, n_sub: int = 240, n_tests: int = 3, seed: int = 42) -> float:
    """KMS check |phi(A B) - phi(B sigma_{i beta}(A))| / (||A|| ||B||) at beta = 2 pi (W42-INV2 definition)."""
    energies = np.asarray(energies, dtype=float)
    logw = np.asarray(logw, dtype=float)
    rng = np.random.default_rng(seed)
    dim = len(energies)
    order = np.argsort(-logw, kind="stable")
    heavy = order[: min(dim, n_sub // 2)]
    rest = order[min(dim, n_sub // 2):]
    extra = rng.choice(rest, size=min(len(rest), n_sub // 2), replace=False) if len(rest) else np.array([], int)
    sub = np.concatenate([heavy, np.sort(extra)]).astype(int)
    e = energies[sub]
    lw = logw[sub]
    worst = 0.0
    for _ in range(n_tests):
        a = rng.standard_normal((len(sub), len(sub))) + 1j * rng.standard_normal((len(sub), len(sub)))
        b = rng.standard_normal((len(sub), len(sub))) + 1j * rng.standard_normal((len(sub), len(sub)))
        na, nb = np.linalg.norm(a, 2), np.linalg.norm(b, 2)
        lhs = np.sum(np.exp(lw) * np.einsum("mn,nm->m", a, b))
        expo = lw[:, None] - BETA * (e[None, :] - e[:, None])
        rhs = np.sum(np.exp(expo) * b * a.T)
        worst = max(worst, float(abs(lhs - rhs) / (na * nb)))
    return worst


def eigh_hermitian(x: np.ndarray):
    """numpy.linalg.eigh (divide and conquer); exactly real input uses the real symmetric driver."""
    if np.iscomplexobj(x) and not np.any(x.imag):
        vals, vecs = np.linalg.eigh(np.ascontiguousarray(x.real))
        return vals, vecs.astype(complex)
    return np.linalg.eigh(x)


def theorem_a_stats(x, y, l, state: str, beta: float = BETA, eig=None) -> dict:
    """||D||_rho, ||L||_rho, ||Y||_rho, identity residual, stationarity and KMS for D = [X, Y] + i L.

    state 'bw': rho = exp(-beta X)/Z from the eigendecomposition of X; state 'trace': rho = 1/d.
    """
    d = x.shape[0]
    if state == "trace":
        dmat = x @ y - y @ x + 1j * l
        tr_dd = float(np.real(np.sum(np.abs(dmat) ** 2))) / d
        tr_ll = float(np.real(np.sum(np.abs(l) ** 2))) / d
        tr_yy = float(np.real(np.sum(np.abs(y) ** 2))) / d
        tr_ld = complex(np.sum(l.conj() * dmat)) / d          # Tr(L^dagger D)/d = Tr(L D)/d for Hermitian L
        denom = tr_yy + tr_ll
        return {"dim": d, "d_norm": math.sqrt(max(tr_dd, 0.0)), "l_norm": math.sqrt(max(tr_ll, 0.0)),
                "y_norm": math.sqrt(max(tr_yy, 0.0)), "identity_residual_rel": float(abs(tr_ld - 1j * denom) / denom),
                "stationarity": 0.0, "kms_residual": None}
    vals, vecs = eig if eig is not None else eigh_hermitian(x)
    logw = -beta * vals
    log_z = logsumexp(logw)
    w = np.exp(logw - log_z)
    xv, yv, lv = x @ vecs, y @ vecs, l @ vecs
    dv = x @ yv - y @ xv + 1j * lv
    tr_dd = float(np.sum(w * np.sum(np.abs(dv) ** 2, axis=0)))
    tr_ll = float(np.sum(w * np.sum(np.abs(lv) ** 2, axis=0)))
    tr_yy = float(np.sum(w * np.sum(np.abs(yv) ** 2, axis=0)))
    tr_ld = complex(np.sum(w * np.einsum("ik,ik->k", lv.conj(), dv)))
    resid = xv - vecs * vals[None, :]
    s_mat = (vecs.conj().T @ resid) * w[None, :]
    comm_f = float(np.linalg.norm(s_mat - s_mat.conj().T))
    x_f = math.sqrt(float(np.sum(vals ** 2)))
    rho_f = math.sqrt(float(np.sum(w ** 2)))
    denom = tr_yy + tr_ll
    return {"dim": d, "d_norm": math.sqrt(max(tr_dd, 0.0)), "l_norm": math.sqrt(max(tr_ll, 0.0)),
            "y_norm": math.sqrt(max(tr_yy, 0.0)), "identity_residual_rel": float(abs(tr_ld - 1j * denom) / denom),
            "stationarity": comm_f / (x_f * rho_f), "kms_residual": kms_residual(vals, logw - log_z),
            "x_min_eig": float(vals.min()), "x_max_eig": float(vals.max())}


# ---------------------------------------------------------------------------
# Matter content: three families of 16 left-handed Weyl components (with nu^c)
# ---------------------------------------------------------------------------
# (name, multiplicity per family, 6 Y, 3 (B - L))
SM16 = (("Q", 6, 1, 1), ("u^c", 3, -4, -1), ("d^c", 3, 2, -1), ("L", 2, -3, -3), ("e^c", 1, 6, 3),
        ("nu^c", 1, 0, 3))
FAMILIES = 3


def anomaly_sums() -> dict:
    """Exact integer sums over the 48 components of Y, Y^3, B-L and (B-L)^3 (in units of 1/6 and 1/3)."""
    comps = [(y, bl) for (_n, mult, y, bl) in SM16 for _ in range(mult)] * FAMILIES
    return {"components": len(comps), "sum_6Y": sum(y for y, _ in comps), "sum_6Y_cubed": sum(y ** 3 for y, _ in comps),
            "sum_3BL": sum(b for _, b in comps), "sum_3BL_cubed": sum(b ** 3 for _, b in comps),
            "sum_6Y_squared_3BL": sum(y * y * b for y, b in comps), "sum_6Y_3BL_squared": sum(y * b * b for y, b in comps)}


# ---------------------------------------------------------------------------
# Strict JSON, hashing, decisions
# ---------------------------------------------------------------------------
def _clean(obj):
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.floating):
        obj = float(obj)
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, mp.mpf):
        obj = float(obj)
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError("non-finite float in results")
        return float(f"{obj:.12g}") if obj != 0.0 else 0.0
    return obj


def dumps_strict(obj) -> str:
    return json.dumps(_clean(obj), indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = dumps_strict(obj)
    if BANNED in text.lower():
        raise ValueError(f"banned token in {path.name}")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def _reject(token):
    raise ValueError(f"non-finite constant {token}")


def read_json(path: Path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.loads(handle.read(), parse_constant=_reject)


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path: Path) -> str:
    with open(path, "rb") as handle:
        return sha256_bytes(handle.read())


def record_decision(step: str, decision: str, reason: str, evidence: str) -> None:
    """Record one row in decisions.tsv: replace an existing (step, decision) row in place, else append."""
    rows = []
    if DECISIONS.exists():
        with open(DECISIONS, "r", encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
    header = ["step", "decision", "reason", "evidence"]
    if not rows:
        rows = [header]
    new_row = [step, decision, reason, evidence]
    for cell in new_row:
        if "\t" in cell or "\n" in cell:
            raise ValueError("tab or newline in a decisions cell")
    hits = [i for i, r in enumerate(rows) if r != header and (r[0], r[1]) == (step, decision)]
    if hits:
        rows[hits[0]] = new_row
        rows = [r for i, r in enumerate(rows) if i not in hits[1:]]
    else:
        rows.append(new_row)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    for r in rows:
        writer.writerow(r)
    text = buf.getvalue()
    if BANNED in text.lower():
        raise ValueError("banned token in decisions.tsv")
    with open(DECISIONS, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)


# ---------------------------------------------------------------------------
# Figures: Arial only, no mathtext, banned-token-free binaries
# ---------------------------------------------------------------------------
def setup_matplotlib():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams["font.family"] = "Arial"
    rcParams["font.sans-serif"] = ["Arial"]
    rcParams["mathtext.default"] = "regular"
    rcParams["text.usetex"] = False
    rcParams["axes.unicode_minus"] = False
    rcParams["pdf.fonttype"] = 42
    rcParams["ps.fonttype"] = 42
    rcParams["axes.formatter.use_mathtext"] = False
    rcParams["font.size"] = 7
    rcParams["axes.labelsize"] = 7
    rcParams["axes.titlesize"] = 7.5
    rcParams["xtick.labelsize"] = 6.5
    rcParams["ytick.labelsize"] = 6.5
    rcParams["legend.fontsize"] = 6
    rcParams["axes.linewidth"] = 0.6
    rcParams["lines.linewidth"] = 1.1
    rcParams["lines.markersize"] = 3.5
    return plt


def plain_log_axis(ax, axis: str = "y"):
    from matplotlib.ticker import FuncFormatter, NullFormatter, LogLocator

    def fmt(value, _pos):
        if value <= 0:
            return ""
        exponent = math.log10(value)
        if abs(exponent - round(exponent)) < 1e-9:
            return f"1e{int(round(exponent))}"
        return ""

    target = ax.yaxis if axis == "y" else ax.xaxis
    target.set_major_locator(LogLocator(base=10.0, numticks=12))
    target.set_major_formatter(FuncFormatter(fmt))
    target.set_minor_formatter(NullFormatter())


def plain_log2_axis(ax, axis: str = "x"):
    """Log axis in base 2 with plain integer labels (areas 128 .. 65536)."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    target = ax.xaxis if axis == "x" else ax.yaxis
    ticks = [a for a in AREAS]
    target.set_major_locator(FixedLocator(ticks))
    target.set_major_formatter(FuncFormatter(lambda v, _pos: f"{int(round(v))}"))
    target.set_minor_formatter(NullFormatter())


def save_figure(fig, stem: Path) -> list:
    """Save PDF and 300-dpi PNG; cycle compression until no banned 3-byte token appears."""
    from matplotlib import rcParams
    stem.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        rcParams["pdf.compression"] = level
        buf = io.BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None,
                                                 "Producer": None, "Creator": None})
        data = buf.getvalue()
        if BANNED.encode() not in data.lower():
            with open(stem.with_suffix(".pdf"), "wb") as handle:
                handle.write(data)
            written.append(stem.with_suffix(".pdf").name)
            break
    else:
        raise RuntimeError("could not write a clean PDF")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level},
                    metadata={"Software": None})
        data = buf.getvalue()
        if BANNED.encode() not in data.lower():
            with open(stem.with_suffix(".png"), "wb") as handle:
                handle.write(data)
            written.append(stem.with_suffix(".png").name)
            break
    else:
        raise RuntimeError("could not write a clean PNG")
    return written
