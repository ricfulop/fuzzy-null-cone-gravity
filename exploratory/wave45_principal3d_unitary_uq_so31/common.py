"""Shared tools for W45-PRINCIPAL3D.

Truncated Gel'fand-Naimark principal series of so(3,1), its Curtright-Zachos q-deformation into a
*-representation of U_q(sl2)_A (x) U_q(sl2)_B with the Lorentz star, two-particle operators as sums of
Kronecker terms, R-matrix factors, link-state sewing, Bisognano-Wichmann statistics, strict JSON,
decisions and figures.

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
from functools import cache
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = Path(os.environ.get("W45_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W45_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W45_DECISIONS", str(HERE / "decisions.tsv")))

with open(HERE / "design_gate.json", "r", encoding="utf-8") as _handle:
    DESIGN = json.loads(_handle.read())

BANNED = chr(111) + chr(114) + chr(120)
BETA = 2.0 * math.pi
AREAS = DESIGN["scales"]["areas_planck"]
THR = DESIGN["thresholds"]
SEW = DESIGN["scales"]["sewing"]
W44_DIR = REPO / "exploratory" / "wave44_lorentz3d_uq_so31_chiral_matter"
AUDIT_DIR = REPO / "exploratory" / "wave44_audit_x_fusionb_hopf_qlorentz_chiral"
GATED = ("A", "B")
KEYS = ("EA", "FA", "Az", "EB", "FB", "Bz")
SPECIES = 48

# particle name -> (2 k0, rho); k0 = m is the signed helicity
PARTICLES = {"g": (4, 1.0), "f": (1, 1.0), "fbar": (-1, 1.0), "f_rho0": (1, 0.0), "fbar_rho0": (-1, 0.0)}
N_VALID = 16          # validity truncation for design A (single particle)
N_TWO_CAP = 10        # two-particle cap
N_R_CAP = 6           # R-matrix factor tests
N_Q_CAP = 6           # QYBE on f (x) f (x) f
N_COASSOC = 3         # coassociativity probes
N_TA2_CAP = 3         # Theorem A two-particle ladder
N_RUNIT = 4           # dense R unitarity diagnostic
N_INTERTWINER = 2     # first three K-types
IR_SINGLE = 3
IR_TWO = 2
IR_QYBE = 1


# ---------------------------------------------------------------------------
# Scales
# ---------------------------------------------------------------------------
def level(area: int) -> int:
    return area // 4


def p_of(area: int) -> int:
    return level(area) + 2


def shells(area: int) -> int:
    """N(A) = floor(log2 A) - 2."""
    return int(area).bit_length() - 1 - 2


def n_two(area: int) -> int:
    return min(shells(area), N_TWO_CAP)


def n_r(area: int) -> int:
    return min(shells(area), N_R_CAP)


def n_q(area: int) -> int:
    return min(shells(area), N_Q_CAP)


def n_ta2(area: int) -> int:
    return min(shells(area), N_TA2_CAP)


def n_cell_of_area(area: int) -> int:
    jm = math.isqrt(int(area))
    return 2 * (((jm + 1) ** 2) // 2)


# ---------------------------------------------------------------------------
# q-numbers
#   A : real q = exp(-pi/p), [x] = sinh(pi x/p)/sinh(pi/p)
#   B : q = 1,               [x] = x
#   A1: q = exp(i pi/p),     [x] = sin(pi x/p)/sin(pi/p)   (diagnostic)
# ---------------------------------------------------------------------------
def qbr(y, p: int, kind: str):
    y = np.asarray(y, dtype=complex)
    if kind == "A":
        return np.sinh(math.pi * y / p) / math.sinh(math.pi / p)
    if kind == "A1":
        return np.sin(math.pi * y / p) / math.sin(math.pi / p)
    if kind == "B":
        return y.copy()
    raise ValueError(kind)


def qbr_mp(x, p: int, kind: str):
    x = mp.mpmathify(x)
    if kind == "A":
        return mp.sinh(mp.pi * x / p) / mp.sinh(mp.pi / p)
    if kind == "A1":
        return mp.sin(mp.pi * x / p) / mp.sin(mp.pi / p)
    return x


def gfun(y, p: int, kind: str):
    """[y]_q / y, entire in y (equal to 1 at q = 1)."""
    y = np.asarray(y, dtype=complex)
    if kind == "B":
        return np.ones_like(y)
    z = math.pi * y / p
    small = np.abs(z) < 1e-5
    zs = np.where(small, 1.0, z)
    if kind == "A":
        ratio = np.where(small, 1 + z * z / 6 + z ** 4 / 120, np.sinh(zs) / zs)
        return ratio * (math.pi / p) / math.sinh(math.pi / p)
    ratio = np.where(small, 1 - z * z / 6 + z ** 4 / 120, np.sin(zs) / zs)
    return ratio * (math.pi / p) / math.sin(math.pi / p)


def log_q(p: int, kind: str) -> complex:
    if kind == "A":
        return complex(-math.pi / p)
    if kind == "A1":
        return complex(0.0, math.pi / p)
    return 0j


def qval(p: int, kind: str) -> complex:
    return complex(np.exp(log_q(p, kind)))


def delta_loop(p: int, kind: str) -> float:
    """Loop value [2]_q of the design."""
    if kind == "A":
        return 2.0 * math.cosh(math.pi / p)
    if kind == "A1":
        return 2.0 * math.cos(math.pi / p)
    return 2.0


# ---------------------------------------------------------------------------
# Classical truncated principal series (q = 1)
# ---------------------------------------------------------------------------
def gn_coeffs(k0: float, rho: float):
    def a_coef(j):
        return -k0 * rho / (j * (j + 1))           # A_j = i k0 c/(j(j+1)) with c = i rho

    def c_abs2(j):
        return (j * j - k0 * k0) * (j * j + rho * rho) / (j * j * (4 * j * j - 1))

    def c_coef(j):
        return complex(0.0, math.sqrt(max(c_abs2(j), 0.0)))   # C_j = (i/j) sqrt(...)
    return a_coef, c_abs2, c_coef


def gn_classical(k02: int, rho: float, nsh: int) -> dict:
    """GN principal series (k0 = k02/2) compressed to j = |k0| .. |k0| + nsh.

    K_z is assembled from its diagonal and its upper (j-1 <- j) entries plus their adjoint, and
    K_- = K_+^dagger, so every generator is exactly Hermitian in floating point; the formula values of
    the lower K_z entries and of K_- are kept for the construction-validity check.
    """
    k0 = k02 / 2.0
    j2min = abs(k02)
    j2max = j2min + 2 * nsh
    basis = [(j2, m2) for j2 in range(j2min, j2max + 1, 2) for m2 in range(-j2, j2 + 1, 2)]
    idx = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    a_coef, c_abs2, c_coef = gn_coeffs(k0, rho)
    lp = np.zeros((n, n))
    lz = np.zeros(n)
    kz_diag = np.zeros(n)
    kz_up = np.zeros((n, n), dtype=complex)
    kz_low_formula = np.zeros((n, n), dtype=complex)
    kp = np.zeros((n, n), dtype=complex)
    km_formula = np.zeros((n, n), dtype=complex)
    for (j2, m2), col in idx.items():
        j, m = j2 / 2.0, m2 / 2.0
        lz[col] = m
        if m2 + 2 <= j2:
            lp[idx[(j2, m2 + 2)], col] = math.sqrt((j - m) * (j + m + 1))
        kz_diag[col] = -a_coef(j) * m
        if j2 - 2 >= j2min and abs(m2) <= j2 - 2:
            kz_up[idx[(j2 - 2, m2)], col] = c_coef(j) * math.sqrt(j * j - m * m)
        if j2 + 2 <= j2max:
            kz_low_formula[idx[(j2 + 2, m2)], col] = -c_coef(j + 1) * math.sqrt((j + 1) ** 2 - m * m)
        if j2 - 2 >= j2min and abs(m2 + 2) <= j2 - 2:
            kp[idx[(j2 - 2, m2 + 2)], col] += c_coef(j) * math.sqrt((j - m) * (j - m - 1))
        if m2 + 2 <= j2:
            kp[idx[(j2, m2 + 2)], col] += -a_coef(j) * math.sqrt((j - m) * (j + m + 1))
        if j2 + 2 <= j2max:
            kp[idx[(j2 + 2, m2 + 2)], col] += c_coef(j + 1) * math.sqrt((j + m + 1) * (j + m + 2))
        if j2 - 2 >= j2min and abs(m2 - 2) <= j2 - 2:
            km_formula[idx[(j2 - 2, m2 - 2)], col] += -c_coef(j) * math.sqrt((j + m) * (j + m - 1))
        if m2 - 2 >= -j2:
            km_formula[idx[(j2, m2 - 2)], col] += -a_coef(j) * math.sqrt((j + m) * (j - m + 1))
        if j2 + 2 <= j2max:
            km_formula[idx[(j2 + 2, m2 - 2)], col] += -c_coef(j + 1) * math.sqrt((j - m + 1) * (j - m + 2))
    lp_c = lp.astype(complex)
    lm_c = lp_c.conj().T
    kz = np.diag(kz_diag).astype(complex) + kz_up + kz_up.conj().T
    km = kp.conj().T
    lx = 0.5 * (lp_c + lm_c)
    ly = -0.5j * (lp_c - lm_c)
    lzm = np.diag(lz).astype(complex)
    kx = 0.5 * (kp + km)
    ky = -0.5j * (kp - km)
    shell2 = np.array([b[0] for b in basis])
    return {"k02": k02, "k0": k0, "rho": rho, "nsh": nsh, "basis": basis, "dim": n, "shell2": shell2,
            "m2": np.array([b[1] for b in basis]), "L": [lx, ly, lzm], "K": [kx, ky, kz], "Lp": lp_c, "Kp": kp,
            "lz_diag": lz, "formula_residual": max(float(np.max(np.abs(km_formula - km))),
                                                   float(np.max(np.abs(kz_low_formula - np.tril(kz, -1)))))}


def ir_mask(cl: dict, n_ir: int) -> np.ndarray:
    """The n_ir lowest K-types."""
    return cl["shell2"] <= abs(cl["k02"]) + 2 * (n_ir - 1)


def top_mask(cl: dict) -> np.ndarray:
    return cl["shell2"] == cl["shell2"].max()


# ---------------------------------------------------------------------------
# Curtright-Zachos deformation (designs A, A1) and the q = 1 Hopf data (design B)
# ---------------------------------------------------------------------------
def cz_deform(cl: dict, p: int, kind: str) -> dict:
    """U_q(sl2)_A (x) U_q(sl2)_B data on the truncation: E, F, X_z, q^(+-X_z), [2 X_z]_q and dX."""
    lx, ly, lz = cl["L"]
    kx, ky, kz = cl["K"]
    n = cl["dim"]
    lp = cl["Lp"]
    lm = lp.conj().T
    kp = cl["Kp"]
    km = kp.conj().T
    ap, am = 0.5 * (lp + 1j * kp), 0.5 * (lm + 1j * km)
    bp, bm = 0.5 * (lp - 1j * kp), 0.5 * (lm - 1j * km)
    az = 0.5 * (lz + 1j * kz)
    bz = 0.5 * (lz - 1j * kz)
    mus = cl["lz_diag"]
    u = np.zeros((n, n), dtype=complex)
    kap = np.zeros(n)
    keys = np.round(mus * 2).astype(int)
    for mu in sorted(set(keys.tolist())):
        sel = np.where(keys == mu)[0]
        w, v = np.linalg.eigh(kz[np.ix_(sel, sel)])
        u[np.ix_(sel, sel)] = v
        kap[sel] = w
    a = 0.5 * (mus + 1j * kap)
    b = np.conj(a)
    uh = u.conj().T

    def fc(values):
        return (u * values[None, :]) @ uh

    k0, rho = cl["k0"], cl["rho"]
    ja = 0.5 * (k0 + 1j * rho - 1.0)
    lq = log_q(p, kind)
    if kind == "B":
        phi = np.ones(n, dtype=complex)
    else:
        phi = np.sqrt(gfun(ja - a, p, kind) * gfun(ja + a + 1.0, p, kind))
    fa = fc(phi)
    fb = fc(np.conj(phi))
    if kind == "B":
        eye = np.eye(n, dtype=complex)
        zero = np.zeros((n, n), dtype=complex)
        return {"EA": ap, "FA": am, "Az": az, "EB": bp, "FB": bm, "Bz": bz, "qA": eye, "qAi": eye.copy(),
                "qB": eye.copy(), "qBi": eye.copy(), "q2A": 2.0 * az, "q2B": 2.0 * bz, "dA": zero, "dB": zero.copy(),
                "U": u, "a": a, "phi": phi, "ja": ja, "kind": kind, "p": p, "dim": n}
    out = {"EA": ap @ fa, "FA": fa @ am, "Az": az, "EB": bp @ fb, "FB": fb @ bm, "Bz": bz,
           "qA": fc(np.exp(lq * a)), "qAi": fc(np.exp(-lq * a)), "qB": fc(np.exp(lq * b)), "qBi": fc(np.exp(-lq * b)),
           "q2A": fc(qbr(2 * a, p, kind)), "q2B": fc(qbr(2 * b, p, kind)),
           "dA": fc(0.5 * (qbr(2 * a, p, kind) - 2 * a)), "dB": fc(0.5 * (qbr(2 * b, p, kind) - 2 * b)),
           "U": u, "a": a, "phi": phi, "ja": ja, "kind": kind, "p": p, "dim": n}
    return out


def cartesian(m: dict):
    """L_i = A_i + B_i, K_i = -i (A_i - B_i) from the E, F, X_z data."""
    ax = 0.5 * (m["EA"] + m["FA"])
    ay = -0.5j * (m["EA"] - m["FA"])
    bx = 0.5 * (m["EB"] + m["FB"])
    by = -0.5j * (m["EB"] - m["FB"])
    az, bz = m["Az"], m["Bz"]
    return [ax + bx, ay + by, az + bz], [-1j * (ax - bx), -1j * (ay - by), -1j * (az - bz)]


def particle(name: str, nsh: int, p: int, kind: str) -> dict:
    """Single-particle data for a design: classical matrices and (for every kind) the Hopf data."""
    k02, rho = PARTICLES[name]
    cl = gn_classical(k02, rho, nsh)
    hop = cz_deform(cl, p, kind)
    if kind == "B":
        lops, kops = cl["L"], cl["K"]
    else:
        lops, kops = cartesian(hop)
    return {"name": name, "cl": cl, "hop": hop, "L": lops, "K": kops, "kind": kind, "p": p}


# ---------------------------------------------------------------------------
# Lorentz algebra bookkeeping
# ---------------------------------------------------------------------------
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}
GEN_NAMES = ("Lx", "Ly", "Lz", "Kx", "Ky", "Kz")
PAIRS = [(s, t) for s in range(6) for t in range(s + 1, 6)]
PAIR_NAMES = [GEN_NAMES[s] + GEN_NAMES[t] for s, t in PAIRS]
DEFORMED = ("LxLy", "KxKy", "LxKy", "LyKx")


def target_terms(s: int, t: int):
    """Classical right-hand side of [G_s, G_t] as a list of (coefficient, generator index)."""
    gs, gt = s // 3, t // 3
    i, j = s % 3, t % 3
    out = []
    for k in range(3):
        e = EPS.get((i, j, k), 0)
        if not e:
            continue
        if gs == 0 and gt == 0:
            out.append((1j * e, k))
        elif gs != gt:
            out.append((1j * e, 3 + k))
        else:
            out.append((-1j * e, k))
    return out


def defects_dense(lops, kops) -> dict:
    g = list(lops) + list(kops)
    out = {}
    for (s, t), name in zip(PAIRS, PAIR_NAMES):
        d = g[s] @ g[t] - g[t] @ g[s]
        for c, k in target_terms(s, t):
            d = d - c * g[k]
        out[name] = d
    return out


def closed_forms_dense(hop: dict) -> dict:
    da, db = hop["dA"], hop["dB"]
    return {"LxLy": 1j * (da + db), "KxKy": -1j * (da + db), "LxKy": da - db, "LyKx": -(da - db)}


def cubic_laws(lz, kz, eye):
    """Leading (pi/p)^2 coefficients of the deformed defects: (L^3 - 3K^2 L - L)/6, (3K L^2 - K^3 - K)/6."""
    ll = (lz @ lz @ lz - 3.0 * (kz @ kz @ lz) - lz) / 6.0
    lk = (3.0 * (kz @ lz @ lz) - kz @ kz @ kz - kz) / 6.0
    return ll, lk


def opnorm(x) -> float:
    if x.size == 0:
        return 0.0
    return float(np.linalg.norm(x, 2))


# ---------------------------------------------------------------------------
# Two-particle operators as sums of Kronecker terms
# ---------------------------------------------------------------------------
class KOp:
    """Operator sum_k c_k a_k (x) b_k on V1 (x) V2 (row index i1 * n2 + i2)."""

    def __init__(self, terms):
        self.terms = [(complex(c), a, b) for c, a, b in terms]

    @property
    def shape(self):
        return self.terms[0][1].shape[0], self.terms[0][2].shape[0]

    def __add__(self, other):
        return KOp(self.terms + other.terms)

    def __sub__(self, other):
        return KOp(self.terms + [(-c, a, b) for c, a, b in other.terms])

    def scale(self, s):
        return KOp([(s * c, a, b) for c, a, b in self.terms])

    def __matmul__(self, other):
        return KOp([(c1 * c2, a1 @ a2, b1 @ b2) for c1, a1, b1 in self.terms for c2, a2, b2 in other.terms])

    def dagger(self):
        return KOp([(np.conj(c), a.conj().T, b.conj().T) for c, a, b in self.terms])

    def flip_terms(self):
        """The same operator written on V2 (x) V1."""
        return KOp([(c, b, a) for c, a, b in self.terms])

    def cols(self, i1, i2) -> np.ndarray:
        """Dense columns (n1 n2) x (k1 k2) of the operator restricted to the product of index sets."""
        n1, n2 = self.shape
        i1 = np.asarray(i1)
        i2 = np.asarray(i2)
        k1 = int(i1.sum()) if i1.dtype == bool else len(i1)
        k2 = int(i2.sum()) if i2.dtype == bool else len(i2)
        nk = len(self.terms)
        uu = np.empty((nk, n1, k1), dtype=complex)
        vv = np.empty((nk, n2, k2), dtype=complex)
        for t, (c, a, b) in enumerate(self.terms):
            uu[t] = c * a[:, i1]
            vv[t] = b[:, i2]
        prod = uu.reshape(nk, n1 * k1).T @ vv.reshape(nk, n2 * k2)
        return prod.reshape(n1, k1, n2, k2).transpose(0, 2, 1, 3).reshape(n1 * n2, k1 * k2)

    def dense(self) -> np.ndarray:
        n1, n2 = self.shape
        return self.cols(np.ones(n1, bool), np.ones(n2, bool))

    def apply(self, block: np.ndarray) -> np.ndarray:
        """Apply to a block of column vectors (n1 n2, c)."""
        n1, n2 = self.shape
        cols = block.shape[1]
        x = block.reshape(n1, n2 * cols)
        out = np.zeros((n1, n2, cols), dtype=complex)
        for c, a, b in self.terms:
            t1 = (a @ x).reshape(n1, n2, cols)
            out += c * np.matmul(b, t1)
        return out.reshape(n1 * n2, cols)

    def norm_bound(self) -> float:
        return float(sum(abs(c) * opnorm(a) * opnorm(b) for c, a, b in self.terms))


def kop_single(x, eye2, first=True) -> KOp:
    return KOp([(1.0, x, eye2)]) if first else KOp([(1.0, eye2, x)])


def restricted_terms(op: KOp, i1, i2, coef=1.0) -> list:
    """Kronecker terms of coef * op with both factors restricted to the given columns."""
    return [(coef * c, a[:, i1], b[:, i2]) for c, a, b in op.terms]


def product_terms(x: KOp, y: KOp, i1, i2, coef=1.0) -> list:
    """Column-restricted Kronecker terms of coef * (x @ y): (a_x a_y[:, i1]) (x) (b_x b_y[:, i2])."""
    out = []
    for c2, a2, b2 in y.terms:
        a2c, b2c = a2[:, i1], b2[:, i2]
        for c1, a1, b1 in x.terms:
            out.append((coef * c1 * c2, a1 @ a2c, b1 @ b2c))
    return out


def cols_from_terms(terms, n1: int, n2: int) -> np.ndarray:
    """Assemble sum_k c_k u_k (x) v_k from column-restricted factors with one GEMM."""
    nk = len(terms)
    k1 = terms[0][1].shape[1]
    k2 = terms[0][2].shape[1]
    uu = np.empty((nk, n1, k1), dtype=complex)
    vv = np.empty((nk, n2, k2), dtype=complex)
    for t, (c, a, b) in enumerate(terms):
        uu[t] = c * a
        vv[t] = b
    prod = uu.reshape(nk, n1 * k1).T @ vv.reshape(nk, n2 * k2)
    return prod.reshape(n1, k1, n2, k2).transpose(0, 2, 1, 3).reshape(n1 * n2, k1 * k2)


def commutator_defect_cols(gens: list, s: int, t: int, i1, i2) -> np.ndarray:
    """Columns of [G_s, G_t] minus its classical right-hand side on the product of index sets."""
    n1, n2 = gens[0].shape
    terms = product_terms(gens[s], gens[t], i1, i2) + product_terms(gens[t], gens[s], i1, i2, -1.0)
    for c, k in target_terms(s, t):
        terms += restricted_terms(gens[k], i1, i2, -c)
    return cols_from_terms(terms, n1, n2)


STAR = {"EA": "FB", "FA": "EB", "EB": "FA", "FB": "EA", "Az": "Bz", "Bz": "Az"}


def star_residuals(h: dict) -> dict:
    """Operator norms of the single-particle star residuals X^dagger - X^* and of the q-power residuals."""
    out = {x: opnorm(h[x].conj().T - h[STAR[x]]) for x in KEYS}
    for s, t in (("A", "B"), ("B", "A")):
        out["q" + s] = opnorm(h["q" + s].conj().T - h["q" + t])
        out["q" + s + "i"] = opnorm(h["q" + s + "i"].conj().T - h["q" + t + "i"])
    return out


def star_bounds_two(h1: dict, h2: dict) -> dict:
    """Full-space bounds on ||Delta(X)^dagger - Delta(X^*)|| from single-particle star residuals.

    For Y = E_s or F_s with Delta(Y) = Y (x) q^(s_z) + q^(-s_z) (x) Y and partner sector s':
    ||Y1^dag - Y1^*|| ||q^(s_z)|| + ||Y1^*|| ||(q^(s_z))^dag - q^(s'_z)|| + ||(q^(-s_z))^dag - q^(-s'_z)|| ||Y2||
    + ||q^(-s'_z)|| ||Y2^dag - Y2^*||; for X_z the sum of the two factor residuals. The Lorentz generators
    L_x, L_y, K_x, K_y are half-sums of +-Delta(E), +-Delta(F), so their bound is half the sum over the four.
    """
    r1, r2 = star_residuals(h1), star_residuals(h2)
    out = {}
    for y in ("EA", "FA", "EB", "FB"):
        s = y[1]
        sp = "B" if s == "A" else "A"
        ys = STAR[y]
        out[y] = (r1[y] * opnorm(h2["q" + s]) + opnorm(h1[ys]) * r2["q" + s]
                  + r1["q" + s + "i"] * opnorm(h2[y]) + opnorm(h1["q" + sp + "i"]) * r2[y])
    for z in ("Az", "Bz"):
        out[z] = r1[z] + r2[z]
    half = 0.5 * sum(out[y] for y in ("EA", "FA", "EB", "FB"))
    zz = out["Az"] + out["Bz"]
    out["lorentz"] = [half, half, zz, half, half, zz]
    return out


def coproduct(h1: dict, h2: dict) -> dict:
    """Drinfeld-Jimbo coproduct images (primitive when the q-powers are identities)."""
    e1 = np.eye(h1["dim"], dtype=complex)
    e2 = np.eye(h2["dim"], dtype=complex)
    out = {}
    for s in ("A", "B"):
        out[s + "z"] = KOp([(1, h1[s + "z"], e2), (1, e1, h2[s + "z"])])
        for g in ("E", "F"):
            out[g + s] = KOp([(1, h1[g + s], h2["q" + s]), (1, h1["q" + s + "i"], h2[g + s])])
    return out


def coproduct_op(h1: dict, h2: dict) -> dict:
    """Delta^op images written on V1 (x) V2."""
    e1 = np.eye(h1["dim"], dtype=complex)
    e2 = np.eye(h2["dim"], dtype=complex)
    out = {}
    for s in ("A", "B"):
        out[s + "z"] = KOp([(1, h1[s + "z"], e2), (1, e1, h2[s + "z"])])
        for g in ("E", "F"):
            out[g + s] = KOp([(1, h1["q" + s], h2[g + s]), (1, h1[g + s], h2["q" + s + "i"])])
    return out


def two_generators(p1: dict, p2: dict):
    """Two-particle L_i, K_i as KOps: primitive classical matrices for B, Drinfeld-Jimbo images otherwise."""
    e1 = np.eye(p1["cl"]["dim"], dtype=complex)
    e2 = np.eye(p2["cl"]["dim"], dtype=complex)
    if p1["kind"] == "B":
        lops = [KOp([(1, x, e2), (1, e1, y)]) for x, y in zip(p1["L"], p2["L"])]
        kops = [KOp([(1, x, e2), (1, e1, y)]) for x, y in zip(p1["K"], p2["K"])]
        return lops, kops
    d = coproduct(p1["hop"], p2["hop"])
    ax = (d["EA"] + d["FA"]).scale(0.5)
    ay = (d["EA"] - d["FA"]).scale(-0.5j)
    bx = (d["EB"] + d["FB"]).scale(0.5)
    by = (d["EB"] - d["FB"]).scale(-0.5j)
    lops = [ax + bx, ay + by, d["Az"] + d["Bz"]]
    kops = [(ax - bx).scale(-1j), (ay - by).scale(-1j), (d["Az"] - d["Bz"]).scale(-1j)]
    return lops, kops


def herm_defect_two(p1: dict, p2: dict, x: KOp, gen: int) -> KOp:
    """Delta(X) - Delta(X)^dagger; for the primitive q = 1 coproduct the single-particle differences
    X - X^dagger are formed first, so an exactly Hermitian single-particle generator gives exactly 0."""
    if p1["kind"] == "B":
        g1 = (list(p1["L"]) + list(p1["K"]))[gen]
        g2 = (list(p2["L"]) + list(p2["K"]))[gen]
        e1 = np.eye(p1["cl"]["dim"], dtype=complex)
        e2 = np.eye(p2["cl"]["dim"], dtype=complex)
        return KOp([(1, g1 - g1.conj().T, e2), (1, e1, g2 - g2.conj().T)])
    return x - x.dagger()


def defects_kop(lops, kops) -> dict:
    g = list(lops) + list(kops)
    out = {}
    for (s, t), name in zip(PAIRS, PAIR_NAMES):
        d = (g[s] @ g[t]) - (g[t] @ g[s])
        for c, k in target_terms(s, t):
            d = d - g[k].scale(c)
        out[name] = d
    return out


def fc_two_cols(h1: dict, h2: dict, f, sector: str, i1, i2) -> np.ndarray:
    """Columns of f(Delta(X_z)) = (U1 (x) U2) diag(f(x1 + x2)) (U1 (x) U2)^dagger, X = A or B."""
    u1, u2 = h1["U"], h2["U"]
    a1, a2 = h1["a"], h2["a"]
    if sector == "B":
        a1, a2 = np.conj(a1), np.conj(a2)
    w = np.kron(u1.conj().T[:, i1], u2.conj().T[:, i2])
    vals = f((a1[:, None] + a2[None, :]).reshape(-1))
    w = w * vals[:, None]
    n1, n2 = len(a1), len(a2)
    cols = w.shape[1]
    t = (u1 @ w.reshape(n1, n2 * cols)).reshape(n1, n2, cols)
    return np.matmul(u2, t).reshape(n1 * n2, cols)


# ---------------------------------------------------------------------------
# R-matrix factors R_X = q^(2 X_z (x) X_z) sum_n c_n (q^(n X_z) E^n (x) F^n q^(-n X_z))
# ---------------------------------------------------------------------------
def r_factor(h1: dict, h2: dict, sector: str) -> dict:
    p, kind = h1["p"], h1["kind"]
    lq = log_q(p, kind)
    q = np.exp(lq)
    e1, f2 = h1["E" + sector], h2["F" + sector]
    n1, n2 = h1["dim"], h2["dim"]
    terms = [(1.0, np.eye(n1, dtype=complex), np.eye(n2, dtype=complex))]
    if kind != "B":
        en = np.eye(n1, dtype=complex)
        fn = np.eye(n2, dtype=complex)
        q1n = np.eye(n1, dtype=complex)
        q2n = np.eye(n2, dtype=complex)
        fact = 1.0 + 0j
        for n in range(1, 4 * max(n1, n2) + 4):
            en = en @ e1
            fn = fn @ f2
            if not np.any(np.abs(en) > 1e-300) or not np.any(np.abs(fn) > 1e-300):
                break
            q1n = q1n @ h1["q" + sector]
            q2n = q2n @ h2["q" + sector + "i"]
            fact *= complex(qbr(n, p, kind))
            coef = (q ** (n * (n - 1) / 2.0)) * ((q - 1 / q) ** n) / fact
            terms.append((coef, q1n @ en, fn @ q2n))
    x1, x2 = h1["a"], h2["a"]
    if sector == "B":
        x1, x2 = np.conj(x1), np.conj(x2)
    phase = np.exp(2.0 * lq * np.outer(x1, x2)) if kind != "B" else np.ones((n1, n2), dtype=complex)
    return {"S": KOp(terms), "U1": h1["U"], "U2": h2["U"], "phase": phase, "n1": n1, "n2": n2}


def r_apply(r: dict, block: np.ndarray) -> np.ndarray:
    """R_X applied to a block (n1 n2, c): sum part first, then the q^(2 X_z (x) X_z) prefactor."""
    y = r["S"].apply(block)
    n1, n2 = r["n1"], r["n2"]
    cols = y.shape[1]
    u1, u2 = r["U1"], r["U2"]
    t = (u1.conj().T @ y.reshape(n1, n2 * cols)).reshape(n1, n2, cols)
    t = np.matmul(u2.conj().T, t)
    t = t * r["phase"][:, :, None]
    t = (u1 @ t.reshape(n1, n2 * cols)).reshape(n1, n2, cols)
    return np.matmul(u2, t).reshape(n1 * n2, cols)


def r_apply_tensor(r: dict, tensor: np.ndarray, axes) -> np.ndarray:
    """Apply an R factor on two axes of a (d1, d2, d3, cols) tensor."""
    i, j = axes
    moved = np.moveaxis(tensor, (i, j), (0, 1))
    shp = moved.shape
    flat = moved.reshape(shp[0] * shp[1], -1)
    out = r_apply(r, flat).reshape(shp)
    return np.moveaxis(out, (0, 1), (i, j))


def r_dense(r: dict) -> np.ndarray:
    n = r["n1"] * r["n2"]
    return r_apply(r, np.eye(n, dtype=complex))


def flip(d1: int, d2: int) -> np.ndarray:
    perm = np.zeros((d1 * d2, d1 * d2))
    for i in range(d1):
        for j in range(d2):
            perm[j * d1 + i, i * d2 + j] = 1.0
    return perm


# ---------------------------------------------------------------------------
# Link-state sewing (standard modules with t through-lines; W44 audit conventions)
# ---------------------------------------------------------------------------
@cache
def links(n: int, through: int) -> tuple:
    def walk(i, stack, pair):
        if len(stack) > n - i + through:
            return
        if i == n:
            if len(stack) == through:
                yield pair
            return
        yield from walk(i + 1, stack + (i,), pair)
        if stack:
            mate = stack[-1]
            changed = list(pair)
            changed[mate], changed[i] = i, mate
            yield from walk(i + 1, stack[:-1], tuple(changed))

    return tuple(walk(0, (), (-1,) * n))


@cache
def loops(n: int, through: int) -> np.ndarray:
    states = links(n, through)

    def count(a, b):
        unseen = set(range(n))
        cycles = 0
        while unseen:
            pending = [unseen.pop()]
            ends_a, ends_b = 0, 0
            while pending:
                i = pending.pop()
                ends_a += a[i] == -1
                ends_b += b[i] == -1
                for k in (a[i], b[i]):
                    if k in unseen:
                        unseen.remove(k)
                        pending.append(k)
            if ends_a != ends_b:
                return -1
            cycles += ends_a == ends_b == 0
        return cycles

    result = np.zeros((len(states), len(states)), dtype=int)
    for i, a in enumerate(states):
        for j in range(i + 1):
            result[i, j] = result[j, i] = count(a, states[j])
    return result


def loop_gram(n: int, delta: float, through: int) -> np.ndarray:
    counts = loops(n, through)
    return np.where(counts >= 0, float(delta) ** np.maximum(counts, 0), 0.0)


@cache
def reconnect(n: int, at: int, through: int):
    states = links(n, through)
    lookup = {state: i for i, state in enumerate(states)}
    move, fixed = np.zeros((len(states), len(states))), np.zeros(len(states))
    for col, state in enumerate(states):
        a, b = state[at:at + 2]
        if a == at + 1:
            fixed[col] = 1
            continue
        if a == b == -1:
            continue
        new = list(state)
        new[at], new[at + 1] = at + 1, at
        if a != -1:
            new[a] = b
        if b != -1:
            new[b] = a
        move[lookup[tuple(new)], col] = 1
    return move, np.diag(fixed)


def cap(n: int, at: int, delta: float, through: int) -> np.ndarray:
    move, fixed = reconnect(n, at, through)
    return move + delta * fixed


def projector(n: int, at: int, delta: float, through: int) -> np.ndarray:
    """Jones-Wenzl P_4 on the strands at .. at + 3."""
    operator = np.eye(len(links(n, through)))
    q_prev, q_current = 1.0, delta
    for i in range(3):
        operator = operator - q_prev / q_current * (operator @ cap(n, at + i, delta, through) @ operator)
        q_prev, q_current = q_current, delta * q_current - q_prev
    return operator


def compressed(gram: np.ndarray, word: str, delta: float, through: int) -> np.ndarray:
    n = 4 * word.count("g") + word.count("f")
    at = 0
    proj = np.eye(len(gram))
    for c in word:
        if c == "g":
            proj = projector(n, at, delta, through) @ proj
        at += 4 if c == "g" else 1
    u, s, _ = np.linalg.svd(proj)
    basis = u[:, s > 1e-9]
    return basis.T @ gram @ basis


def inertia(gram: np.ndarray):
    if gram.size == 0:
        return 0, 1.0
    values = np.linalg.eigvalsh((gram + gram.T) / 2)
    scaled = values / max(float(np.max(np.abs(values))), 1e-200)
    return int(np.sum(scaled < -1e-12)), float(np.min(scaled))


def rev(count: int) -> int:
    return -1 if (count * (count - 1) // 2) % 2 else 1


def outgoing_sign(n_f: int, t: int) -> int:
    return rev(n_f) * rev(t)


def loop_parity_signs(n: int, through: int):
    """Signs s with (-1)^loops(a, b) = (-1)^((n - t)/2) s_a s_b on every nonzero pair (spanning tree)."""
    counts = loops(n, through)
    dim = len(counts)
    base = (-1) ** ((n - through) // 2)
    s = np.zeros(dim)
    for root in range(dim):
        if s[root] != 0:
            continue
        s[root] = 1.0
        stack = [root]
        while stack:
            i = stack.pop()
            for j in range(dim):
                if counts[i, j] >= 0 and s[j] == 0:
                    s[j] = s[i] * base * (-1) ** int(counts[i, j])
                    stack.append(j)
    return s


# ---------------------------------------------------------------------------
# Bisognano-Wichmann statistics (W42-INV2 definitions, as in W44)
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
    """numpy.linalg.eigh (divide and conquer) on the Hermitian part."""
    return np.linalg.eigh(0.5 * (x + x.conj().T))


def theorem_a_stats(x, y, l, state: str, top=None, beta: float = BETA, eig=None) -> dict:
    """||D||_rho, ||L||_rho, identity residual, stationarity, KMS and top-shell weight for D = [X, Y] + i L."""
    d = x.shape[0]
    dmat = x @ y - y @ x + 1j * l
    if state == "trace":
        w = np.full(d, 1.0 / d)
        vecs = np.eye(d, dtype=complex)
        vals = None
    else:
        vals, vecs = eig if eig is not None else eigh_hermitian(x)
        logw = -beta * vals
        log_z = logsumexp(logw)
        w = np.exp(logw - log_z)
    dv, lv, yv = dmat @ vecs, l @ vecs, y @ vecs
    tr_dd = float(np.sum(w * np.sum(np.abs(dv) ** 2, axis=0)))
    tr_ll = float(np.sum(w * np.sum(np.abs(lv) ** 2, axis=0)))
    tr_yy = float(np.sum(w * np.sum(np.abs(yv) ** 2, axis=0)))
    tr_ld = complex(np.sum(w * np.einsum("ik,ik->k", lv.conj(), dv)))
    denom = tr_yy + tr_ll
    out = {"dim": d, "d_norm": math.sqrt(max(tr_dd, 0.0)), "l_norm": math.sqrt(max(tr_ll, 0.0)),
           "y_norm": math.sqrt(max(tr_yy, 0.0)), "identity_residual_rel": float(abs(tr_ld - 1j * denom) / denom)}
    if top is not None:
        dtop = dv[top, :]
        out["top_shell_weight"] = float(np.sum(w * np.sum(np.abs(dtop) ** 2, axis=0)) / max(tr_dd, 1e-300))
    if state == "trace":
        out.update({"stationarity": 0.0, "kms_residual": 0.0})
        return out
    xv = x @ vecs
    resid = xv - vecs * vals[None, :]
    s_mat = (vecs.conj().T @ resid) * w[None, :]
    comm_f = float(np.linalg.norm(s_mat - s_mat.conj().T))
    x_f = math.sqrt(float(np.sum(vals ** 2)))
    rho_f = math.sqrt(float(np.sum(w ** 2)))
    out.update({"stationarity": comm_f / (x_f * rho_f), "kms_residual": kms_residual(vals, logw - log_z)})
    return out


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


def fmt(x: float, digits: int = 3) -> str:
    return f"{x:.{digits}e}"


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

    def fmt_tick(value, _pos):
        if value <= 0:
            return ""
        exponent = math.log10(value)
        if abs(exponent - round(exponent)) < 1e-9:
            return f"1e{int(round(exponent))}"
        return ""

    target = ax.yaxis if axis == "y" else ax.xaxis
    target.set_major_locator(LogLocator(base=10.0, numticks=12))
    target.set_major_formatter(FuncFormatter(fmt_tick))
    target.set_minor_formatter(NullFormatter())


def plain_log2_axis(ax, axis: str = "x", ticks=None):
    """Log axis with plain integer labels at the given ticks (default: the area ladder)."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    target = ax.xaxis if axis == "x" else ax.yaxis
    target.set_major_locator(FixedLocator(list(ticks if ticks is not None else AREAS)))
    target.set_major_formatter(FuncFormatter(lambda v, _pos: f"{int(round(v))}"))
    target.set_minor_formatter(NullFormatter())


def save_figure(fig, stem: Path) -> list:
    """Save PDF and 300-dpi PNG; cycle compression until no banned 3-byte token appears."""
    from matplotlib import rcParams
    stem.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for level_c in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        rcParams["pdf.compression"] = level_c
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
    for level_c in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level_c},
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
