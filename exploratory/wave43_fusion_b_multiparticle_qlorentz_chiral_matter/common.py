"""Shared tools for W43-FUSION-B: q-numbers, U_q(su(1,1)) modules and coproducts, q-GN generators,
Bisognano-Wichmann statistics, strict JSON, decisions and figures.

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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = Path(os.environ.get("W43_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W43_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W43_DECISIONS", str(HERE / "decisions.tsv")))

with open(HERE / "design_gate.json", "r", encoding="utf-8") as _handle:
    DESIGN = json.loads(_handle.read())

BANNED = chr(111) + chr(114) + chr(120)
BETA = 2.0 * math.pi
AREAS = DESIGN["scales"]["areas_planck"]
LADDER = DESIGN["scales"]["numeric_ladders"]
THR = DESIGN["thresholds"]
INV2_DIR = REPO / "exploratory" / "wave42_inv2_covariant_horizon_algebra_uq_boost"
INV3_DIR = REPO / "exploratory" / "wave42_inv3_ghostfree_sm48_uv_graviton_synthesis"

# SM48 content (W42-INV3): C^2 anomaly (4 + 3*48 + 12*12)/120 = 73/30; 48-Weyl share 144/292
KAPPA_SM48 = 73.0 / (480.0 * math.pi)
WEYL_SHARE = Fraction(144, 292)
INV3_ROOT = 21.2372893605


# ---------------------------------------------------------------------------
# Scales
# ---------------------------------------------------------------------------
def level_primary(area: int) -> int:
    return area // 4


def level_secondary(area: int) -> int:
    return math.isqrt(int(area))


def n_cell_of_area(area: int) -> int:
    jm = math.isqrt(int(area))
    return 2 * (((jm + 1) ** 2) // 2)


# ---------------------------------------------------------------------------
# q-numbers at q = exp(i pi / p)
# ---------------------------------------------------------------------------
def qnum(x, p: int) -> float:
    return math.sin(x * math.pi / p) / math.sin(math.pi / p)


def qnum_mp(x, p: int):
    return mp.sin(mp.mpf(x) * mp.pi / p) / mp.sin(mp.pi / p)


def phi_q(j, p: int) -> float:
    """q-GN structure function Phi_p(j) = [2j+1]_q/(2j+1)."""
    return qnum(2 * j + 1, p) / (2 * j + 1)


# ---------------------------------------------------------------------------
# U_q(su(1,1)) finite unitary helicity modules (dense, small p)
# ---------------------------------------------------------------------------
def dj_module(kappa2: int, p: int, sign: int = +1):
    """Finite unitary module D^(sign)_kappa, kappa = kappa2/2, weights sign*(kappa + n), n = 0..p - kappa2.

    D^+: J_+|n> = sqrt([n + 1][kappa2 + n]) |n + 1>, J_- = J_+^dagger.
    D^-: J_-|n> = sqrt([n + 1][kappa2 + n]) |n + 1> (weight decreases), J_+ = J_-^dagger.
    Returns (J0, J+, J-) as dense complex matrices.
    """
    kappa = kappa2 / 2.0
    d = p - kappa2 + 1
    j0 = np.diag([sign * (kappa + n) for n in range(d)]).astype(complex)
    step = np.zeros((d, d), dtype=complex)
    for n in range(d - 1):
        step[n + 1, n] = math.sqrt(qnum(n + 1, p) * qnum(kappa2 + n, p))
    if sign > 0:
        return j0, step, step.conj().T
    return j0, step.conj().T, step


def qpow(j0, p: int, s: float):
    return np.diag(np.exp(1j * math.pi * s * np.diag(j0).real / p))


def coproduct(m1, m2, p: int, kind: str = "hopf"):
    """Two-particle generators (J0, J+, J-) for kind in {'hopf', 'hopf_op', 'prim'}."""
    a0, ap, am = m1
    b0, bp, bm = m2
    ia, ib = np.eye(a0.shape[0]), np.eye(b0.shape[0])
    j0 = np.kron(a0, ib) + np.kron(ia, b0)
    if kind == "hopf":
        jp = np.kron(ap, qpow(b0, p, 1)) + np.kron(qpow(a0, p, -1), bp)
        jm = np.kron(am, qpow(b0, p, 1)) + np.kron(qpow(a0, p, -1), bm)
    elif kind == "hopf_op":
        jp = np.kron(qpow(a0, p, 1), bp) + np.kron(ap, qpow(b0, p, -1))
        jm = np.kron(qpow(a0, p, 1), bm) + np.kron(am, qpow(b0, p, -1))
    elif kind == "prim":
        jp = np.kron(ap, ib) + np.kron(ia, bp)
        jm = np.kron(am, ib) + np.kron(ia, bm)
    else:
        raise ValueError(kind)
    return j0, jp, jm


def qnum_of_diag(diag_vals, p: int):
    return np.array([qnum(v, p) for v in np.asarray(diag_vals).real])


def r_matrix(m1, m2, p: int):
    """Universal R = q^(2 J0 x J0) sum_n q^(n(n-1)/2) (q - q^-1)^n/[n]! (q^(n J0) J+^n x (-J-)^n q^(-n J0))."""
    a0, ap, _am = m1
    b0, _bp, bm = m2
    q = complex(math.cos(math.pi / p), math.sin(math.pi / p))
    w1, w2 = np.diag(a0).real, np.diag(b0).real
    pref = np.diag(np.exp(1j * math.pi * 2.0 * np.kron(w1, w2) / p))
    total = np.zeros((len(w1) * len(w2),) * 2, dtype=complex)
    fact = 1.0
    apn = np.eye(len(w1), dtype=complex)
    bmn = np.eye(len(w2), dtype=complex)
    for n in range(0, p):
        if n > 0:
            fact *= qnum(n, p)
            apn = apn @ ap
            bmn = bmn @ (-bm)
        term = np.kron(qpow(a0, p, n) @ apn, bmn @ qpow(b0, p, -n))
        if not np.any(term):
            continue
        total += (q ** (n * (n - 1) / 2.0)) * ((q - 1.0 / q) ** n) / fact * term
    return pref @ total


def flip(d1: int, d2: int):
    """Permutation P: V1 (x) V2 -> V2 (x) V1."""
    perm = np.zeros((d1 * d2, d1 * d2))
    for i in range(d1):
        for j in range(d2):
            perm[j * d1 + i, i * d2 + j] = 1.0
    return perm


def boosts(j0, jp, jm):
    """(X, Y, L) = (K_x, K_y, L_z) with K_x = (J+ + J-)/2, K_y = (J+ - J-)/(2i), L_z = J0."""
    return 0.5 * (jp + jm), (jp - jm) / 2j, j0


def opnorm(m) -> float:
    return float(np.linalg.norm(m, 2))


# ---------------------------------------------------------------------------
# Sparse (dictionary) action at large p, in 40-digit arithmetic
# ---------------------------------------------------------------------------
class SparseModule:
    """D^(sign)_kappa at level p acting on dict vectors {n: coefficient} with mpmath numbers."""

    def __init__(self, kappa2: int, p: int, sign: int):
        self.kappa2, self.p, self.sign = kappa2, p, sign
        self.dim = p - kappa2 + 1

    def weight(self, n: int):
        return self.sign * (mp.mpf(self.kappa2) / 2 + n)

    def amp(self, n: int):
        """Matrix element of the step operator |n> -> |n + 1>."""
        return mp.sqrt(qnum_mp(n + 1, self.p) * qnum_mp(self.kappa2 + n, self.p))

    def raise_weight(self, n: int):
        """J+ |n> as a list of (n', coefficient)."""
        if self.sign > 0:
            return [(n + 1, self.amp(n))] if n + 1 < self.dim else []
        return [(n - 1, self.amp(n - 1))] if n >= 1 else []

    def lower_weight(self, n: int):
        if self.sign > 0:
            return [(n - 1, self.amp(n - 1))] if n >= 1 else []
        return [(n + 1, self.amp(n))] if n + 1 < self.dim else []

    def index_of_weight(self, w) -> int:
        n = int(round(abs(float(w)) - self.kappa2 / 2.0))
        if abs(self.weight(n) - w) > mp.mpf(10) ** (-20) or not 0 <= n < self.dim:
            raise ValueError("weight not in module")
        return n


def qphase(w, p: int, s: int):
    return mp.expj(mp.pi * s * w / p)


def sparse_apply(m1: SparseModule, m2: SparseModule, vec: dict, op: str, kind: str) -> dict:
    """Apply a two-particle generator (op in {'+', '-', '0'}) of the given coproduct kind to vec."""
    out: dict = {}
    p = m1.p

    def add(key, val):
        out[key] = out.get(key, mp.mpc(0)) + val

    for (n1, n2), c in vec.items():
        w1, w2 = m1.weight(n1), m2.weight(n2)
        if op == "0":
            add((n1, n2), c * (w1 + w2))
            continue
        s1 = m1.raise_weight(n1) if op == "+" else m1.lower_weight(n1)
        s2 = m2.raise_weight(n2) if op == "+" else m2.lower_weight(n2)
        if kind == "hopf":
            f1, f2 = qphase(w2, p, 1), qphase(w1, p, -1)
        elif kind == "hopf_op":
            f1, f2 = qphase(w2, p, -1), qphase(w1, p, 1)
        else:
            f1 = f2 = mp.mpf(1)
        for m, a in s1:
            add((m, n2), c * a * f1)
        for m, a in s2:
            add((n1, m), c * a * f2)
    return out


def vadd(*terms) -> dict:
    out: dict = {}
    for coef, vec in terms:
        for k, v in vec.items():
            out[k] = out.get(k, mp.mpc(0)) + coef * v
    return out


def vnorm(vec: dict):
    return mp.sqrt(mp.fsum(abs(v) ** 2 for v in vec.values()))


def sparse_defect(m1: SparseModule, m2: SparseModule, vec: dict, kind: str) -> dict:
    """D psi = [X, Y] psi + i L psi with X = (P + M)/2, Y = (P - M)/(2i) for the coproduct `kind`."""
    def xop(v):
        return vadd((mp.mpf(1) / 2, sparse_apply(m1, m2, v, "+", kind)),
                    (mp.mpf(1) / 2, sparse_apply(m1, m2, v, "-", kind)))

    def yop(v):
        return vadd((1 / mp.mpc(0, 2), sparse_apply(m1, m2, v, "+", kind)),
                    (-1 / mp.mpc(0, 2), sparse_apply(m1, m2, v, "-", kind)))

    return vadd((1, xop(yop(vec))), (-1, yop(xop(vec))), (mp.mpc(0, 1), sparse_apply(m1, m2, vec, "0", kind)))


# ---------------------------------------------------------------------------
# q-Gel'fand-Naimark generators with half-integer shells (2B, W42-INV2 conventions)
# ---------------------------------------------------------------------------
def qgn_generators(k02: int, j2_hi: int, p, sparse: bool = True):
    """Hermitian (L_x, L_y, L_z, K_x, K_y, K_z) on shells k0 <= j <= j_hi (doubled labels j2, m2).

    K_z |j,m> = C_j sqrt(j^2 - m^2)|j-1,m> - C_{j+1} sqrt((j+1)^2 - m^2)|j+1,m>,
    C_j = i sqrt(w_j/(4 j^2 - 1)), w_j = [j - k0]_q [j + k0]_q (p = None: classical j^2 - k0^2);
    K_x = i[L_y, K_z], K_y = -i[L_x, K_z] (W42-INV2 conventions). Returns (basis, index, gens).
    """
    import scipy.sparse as sps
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
        return qnum((j2 - k02) / 2.0, p) * qnum((j2 + k02) / 2.0, p)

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
            row = idx[(j2 - 2, m2)]
            kz[row, col] += cj(j2) * math.sqrt(j * j - m * m)
        if j2 + 2 <= j2_hi and abs(m2) <= j2 + 2:
            row = idx[(j2 + 2, m2)]
            kz[row, col] += -cj(j2 + 2) * math.sqrt((j + 1) ** 2 - m * m)
    kx = 1j * (ly @ kz - kz @ ly)
    ky = -1j * (lx @ kz - kz @ lx)
    gens = [lx, ly, lz, kx, ky, kz]
    for g in gens:
        if np.linalg.norm(g - g.conj().T) > 1e-11 * max(1.0, np.linalg.norm(g)):
            raise ValueError("generator not Hermitian")
    if sparse:
        gens = [sps.csr_matrix(g) for g in gens]
    return basis, idx, gens


def two_sparse(gens1, gens2):
    """Primitive coproduct of six sparse generators on V1 (x) V2."""
    import scipy.sparse as sps
    e1 = sps.identity(gens1[0].shape[0], dtype=complex, format="csr")
    e2 = sps.identity(gens2[0].shape[0], dtype=complex, format="csr")
    return [(sps.kron(a, e2, format="csr") + sps.kron(e1, b, format="csr")).tocsr() for a, b in zip(gens1, gens2)]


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


def bw_statistics(blocks, beta: float = BETA) -> dict:
    """Bisognano-Wichmann state exp(-beta X)/Z on a direct sum of blocks (X, Y, L), each dense or sparse.

    Returns ||D||_rho, ||L||_rho, ||Y||_rho, the Theorem A identity residual, stationarity
    ||[X, rho]||_F/(||X||_F ||rho||_F) and the KMS residual; eigenvectors from numpy.linalg.eigh.
    """
    eig = []
    for (x, _y, _l) in blocks:
        xd = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
        if np.iscomplexobj(xd) and not np.any(xd.imag):
            xd = np.ascontiguousarray(xd.real)          # exactly real X: real symmetric driver
        vals, vecs = np.linalg.eigh(xd)
        eig.append((vals, vecs))
        del xd
    all_vals = np.concatenate([v for v, _ in eig])
    logw_all = -beta * all_vals
    log_z = logsumexp(logw_all)
    tr_dd = tr_ll = tr_yy = 0.0
    tr_ld = 0.0 + 0.0j
    comm_f2 = x_f2 = rho_f2 = 0.0
    for (x, y, l), (vals, vecs) in zip(blocks, eig):
        w = np.exp(-beta * vals - log_z)
        xv = x @ vecs
        yv = y @ vecs
        lv = l @ vecs
        dv = x @ yv - y @ xv + 1j * lv
        tr_dd += float(np.sum(w * np.sum(np.abs(dv) ** 2, axis=0)))
        tr_ll += float(np.sum(w * np.sum(np.abs(lv) ** 2, axis=0)))
        tr_yy += float(np.sum(w * np.sum(np.abs(yv) ** 2, axis=0)))
        tr_ld += complex(np.sum(w * np.einsum("ik,ik->k", lv.conj(), dv)))
        resid = xv - vecs * vals[None, :]
        s_mat = (vecs.conj().T @ resid) * w[None, :]
        comm_f2 += float(np.linalg.norm(s_mat - s_mat.conj().T) ** 2)
        x_f2 += float(np.sum(vals ** 2))
        rho_f2 += float(np.sum(w ** 2))
    denom = tr_yy + tr_ll
    return {
        "dim": int(len(all_vals)),
        "k_bw": math.sqrt(max(tr_dd, 0.0)),
        "l_rms": math.sqrt(max(tr_ll, 0.0)),
        "y_rms": math.sqrt(max(tr_yy, 0.0)),
        "identity_residual_rel": float(abs(tr_ld - 1j * denom) / denom),
        "stationarity": math.sqrt(comm_f2) / (math.sqrt(x_f2) * math.sqrt(rho_f2)),
        "kms_residual": kms_residual(all_vals, logw_all - log_z),
        "x_min_eig": float(all_vals.min()),
        "x_max_eig": float(all_vals.max()),
    }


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
        return float(f"{obj:.15g}") if obj != 0.0 else 0.0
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
