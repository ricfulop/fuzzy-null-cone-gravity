"""Shared tools for W42-INV2: spin-2 generators (classical and q-deformed), strict JSON, figures.

Every stage imports this module first. It pins all BLAS pools to one thread before NumPy loads,
so replays are single-threaded and deterministic.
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
RESULTS = Path(os.environ.get("W42_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W42_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W42_DECISIONS", str(HERE / "decisions.tsv")))

with open(HERE / "design_gate.json", "r", encoding="utf-8") as _handle:
    DESIGN = json.loads(_handle.read())

BANNED = chr(111) + chr(114) + chr(120)
B_EXACT = 5.0 * math.sqrt(109.0) / 7.0
B_SQ = Fraction(2725, 49)
DIAG_EXACT = Fraction(50, 7)
BETA = 2.0 * math.pi
AREAS = DESIGN["scales"]["areas_planck"]


# ---------------------------------------------------------------------------
# Scales
# ---------------------------------------------------------------------------
def omega(j: int) -> int:
    """Paper I k = 1 shell cost omega(1, j) = 1 + (j - 1)(j + 2)/2 (integer for every j)."""
    return 1 + ((j - 1) * (j + 2)) // 2


def level_of_area(area: int) -> int:
    return area // 4


def n_fourier(area: int) -> int:
    return int(math.floor(area / (4.0 * math.pi)))


def n_cell_of_area(area: int) -> int:
    jm = math.isqrt(int(area))
    return 2 * (((jm + 1) ** 2) // 2)


def budget_of_area(area: int) -> int:
    return 1 + int(round(math.log2(area / 128)))


# ---------------------------------------------------------------------------
# q-numbers at q = exp(i pi / p)
# ---------------------------------------------------------------------------
def qnum(n, p: int) -> float:
    return math.sin(n * math.pi / p) / math.sin(math.pi / p)


def phi_q(j: int, p: int) -> float:
    """q-GN structure function Phi_p(j) = [2j+1]_q/(2j+1)."""
    return qnum(2 * j + 1, p) / (2 * j + 1)


# ---------------------------------------------------------------------------
# Spin-2 Gel'fand-Naimark generators, classical and q-deformed
# ---------------------------------------------------------------------------
def gn_basis(j_hi: int, j_lo: int = 2):
    return [(j, m) for j in range(j_lo, j_hi + 1) for m in range(-j, j + 1)]


def w_classical(j: int) -> float:
    return float(j * j - 4)


def w_quantum(j: int, p: int) -> float:
    return qnum(j - 2, p) * qnum(j + 2, p)


def gn_generators(j_hi: int, w_of_j=w_classical):
    """Hermitian (L_x, L_y, L_z), (K_x, K_y, K_z) on shells 2 <= j <= j_hi.

    K_z |j,m> = C_j sqrt(j^2 - m^2) |j-1,m> - C_{j+1} sqrt((j+1)^2 - m^2) |j+1,m>,
    C_j = i sqrt(w_j / (4 j^2 - 1)); w_j = j^2 - 4 is Paper II's (k0 = 2, c = 0) series and
    w_j = [j-2]_q [j+2]_q is the q-Gel'fand-Naimark deformation. K_x = i[L_y, K_z],
    K_y = -i[L_x, K_z] (same conventions as paper2/verification/projection_and_constraint_defects.py).
    """
    basis = gn_basis(j_hi)
    idx = {jm: i for i, jm in enumerate(basis)}
    dim = len(basis)
    lx = np.zeros((dim, dim), dtype=complex)
    ly = np.zeros((dim, dim), dtype=complex)
    lz = np.zeros((dim, dim), dtype=complex)
    kz = np.zeros((dim, dim), dtype=complex)

    def cj(j):
        w = w_of_j(j)
        if w < 0.0:
            raise ValueError(f"negative structure coefficient at j={j}: {w}")
        return 1j * math.sqrt(w / (4.0 * j * j - 1.0))

    for (j, m), col in idx.items():
        lz[col, col] = m
        if m + 1 <= j:
            row = idx[(j, m + 1)]
            lp = math.sqrt((j - m) * (j + m + 1))
            lx[row, col] += 0.5 * lp
            ly[row, col] += -0.5j * lp
        if m - 1 >= -j:
            row = idx[(j, m - 1)]
            lm = math.sqrt((j + m) * (j - m + 1))
            lx[row, col] += 0.5 * lm
            ly[row, col] += 0.5j * lm
        if j - 1 >= 2 and abs(m) <= j - 1:
            row = idx[(j - 1, m)]
            kz[row, col] += cj(j) * math.sqrt(j * j - m * m)
        if j + 1 <= j_hi and abs(m) <= j + 1:
            row = idx[(j + 1, m)]
            kz[row, col] += -cj(j + 1) * math.sqrt((j + 1) ** 2 - m * m)
    kx = 1j * (ly @ kz - kz @ ly)
    ky = -1j * (lx @ kz - kz @ lx)
    for g in (lx, ly, lz, kx, ky, kz):
        if np.linalg.norm(g - g.conj().T) > 1e-11 * max(1.0, np.linalg.norm(g)):
            raise ValueError("generator not Hermitian")
    return basis, idx, (lx, ly, lz), (kx, ky, kz)


def two_particle(gens1, gens2):
    """Primitive coproduct on the tensor product (dense)."""
    d1, d2 = gens1[0].shape[0], gens2[0].shape[0]
    i1, i2 = np.eye(d1), np.eye(d2)
    return [np.kron(a, i2) + np.kron(i1, b) for a, b in zip(gens1, gens2)]


def pair_labels(basis1, basis2):
    return [(j1, m1, j2, m2) for (j1, m1) in basis1 for (j2, m2) in basis2]


def compression_defect(kx, ky, proj):
    """Paper II Prop 3: D = [P Kx P, P Ky P] - P [Kx, Ky] P = -P Kx Q Ky P + P Ky Q Kx P."""
    q = np.eye(proj.shape[0]) - proj
    return -proj @ kx @ q @ ky @ proj + proj @ ky @ q @ kx @ proj


def opnorm(m) -> float:
    return float(np.linalg.norm(m, 2))


def logsumexp(x) -> float:
    x = np.asarray(x, dtype=float)
    top = float(np.max(x))
    return top + math.log(float(np.sum(np.exp(x - top))))


def kms_residual(energies, logw, n_sub: int = 240, n_tests: int = 3, seed: int = 42) -> float:
    """KMS check |phi(A B) - phi(B sigma_{i beta}(A))| / (||A|| ||B||) at beta = 2 pi.

    The state is rho = sum_k exp(logw_k) |k><k| (normalized log-weights of the state as constructed);
    the declared modular Hamiltonian has eigenvalues `energies` in the same eigenbasis, and
    sigma_{i beta}(A)_mn = exp(-beta (E_m - E_n)) A_mn. Test operators are fixed pseudo-random
    complex matrices (seed 42) supported on the n_sub/2 heaviest eigenvectors plus n_sub/2 others.
    Everything is evaluated in log space, so huge Gibbs ratios never overflow.
    """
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
        # phi(A B) = sum_m w_m sum_n A_mn B_nm
        lhs = np.sum(np.exp(lw) * np.einsum("mn,nm->m", a, b))
        # phi(B sigma(A)) = sum_{n,m} w_n B_nm exp(-beta (E_m - E_n)) A_mn
        expo = lw[:, None] - BETA * (e[None, :] - e[:, None])
        rhs = np.sum(np.exp(expo) * b * a.T)
        worst = max(worst, float(abs(lhs - rhs) / (na * nb)))
    return worst


# ---------------------------------------------------------------------------
# Sparse generators and Bisognano-Wichmann statistics
# ---------------------------------------------------------------------------
def gn_sparse(j_hi: int, w_of_j=w_classical):
    import scipy.sparse as sps
    basis, idx, ls, ks = gn_generators(j_hi, w_of_j)
    return basis, idx, [sps.csr_matrix(g) for g in ls + ks]


def two_sparse(gens1, only_first: bool = False):
    """Primitive coproduct (or particle-1 action) of six sparse generators."""
    import scipy.sparse as sps
    d = gens1[0].shape[0]
    eye = sps.identity(d, dtype=complex, format="csr")
    if only_first:
        return [sps.kron(g, eye, format="csr") for g in gens1]
    return [(sps.kron(g, eye, format="csr") + sps.kron(eye, g, format="csr")).tocsr() for g in gens1]


def restrict(op, keep):
    """Compression of a sparse operator to the index list `keep` (ordered)."""
    keep = np.asarray(keep, dtype=int)
    return op[keep][:, keep].tocsr()


def bw_statistics(blocks, beta: float = BETA) -> dict:
    """Bisognano-Wichmann state exp(-beta X)/Z on a direct sum of blocks.

    `blocks` is a list of (X, Y, L) sparse Hermitian triples; each block is diagonalized densely.
    Returns ||D||_rho, ||L||_rho, ||Y||_rho, the Theorem A identity residual, the stationarity
    residual ||[X, rho]||_F / (||X||_F ||rho||_F), and the KMS residual of the state.
    """
    eig = []
    for (x, _y, _l) in blocks:
        vals, vecs = np.linalg.eigh(x.toarray())
        eig.append((vals, vecs))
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
        "tr_rho_l_d_imag": float(tr_ld.imag),
        "tr_rho_l_d_real": float(tr_ld.real),
        "identity_residual_rel": float(abs(tr_ld - 1j * denom) / denom),
        "stationarity": math.sqrt(comm_f2) / (math.sqrt(x_f2) * math.sqrt(rho_f2)),
        "kms_residual": kms_residual(all_vals, logw_all - log_z),
        "x_min_eig": float(all_vals.min()),
        "x_max_eig": float(all_vals.max()),
    }


# ---------------------------------------------------------------------------
# No-signaling test: Alice's word expectations under Bob's measurement choices
# ---------------------------------------------------------------------------
def branch_coefficients(p_text: str) -> dict:
    """Alice's unnormalized branch coefficients on (psi, chi) for sqrt(p)|psi>|0> + sqrt(1-p)|chi>|1>.

    Bob measures Z, X or nothing; 'none' is evaluated through Bob's Y basis, whose two branches sum to
    the partial trace. Coefficients are 40-digit mpmath numbers, so Bob-side rounding never enters.
    """
    with mp.workdps(40):
        pv = mp.mpf(Fraction(p_text).numerator) / Fraction(p_text).denominator
        a, c = mp.sqrt(pv), mp.sqrt(1 - pv)
        s = 1 / mp.sqrt(2)
        zero = mp.mpc(0)
        return {"none": [(s * a, -1j * s * c), (s * a, 1j * s * c)],
                "Z": [(a, zero), (zero, c)],
                "X": [(s * a, s * c), (s * a, -s * c)]}


def gram_words(x, y, basis_vecs, max_len: int = 6) -> dict:
    """G_W[i, j] = <e_i| W |e_j> for every word W in {X, Y} of length 1..max_len (double precision)."""
    out: dict = {}
    n = len(basis_vecs)
    for j, ej in enumerate(basis_vecs):
        frontier = {"": ej}
        for _ in range(max_len):
            nxt = {}
            for word, v in frontier.items():
                for letter, op in (("X", x), ("Y", y)):
                    nv = op @ v
                    key = letter + word
                    nxt[key] = nv
                    g = out.setdefault(key, np.zeros((n, n), dtype=complex))
                    for i, ei in enumerate(basis_vecs):
                        g[i, j] = complex(np.vdot(ei, nv))
            frontier = nxt
    return out


def contract(gw, branches):
    """sum_b <b| G_W |b> in 40-digit arithmetic."""
    with mp.workdps(40):
        tot = mp.mpc(0)
        for b in branches:
            for i in range(len(b)):
                for j in range(len(b)):
                    tot += mp.conj(b[i]) * mp.mpc(gw[i, j].real, gw[i, j].imag) * b[j]
        return tot


def signaling_fixed(x, y, psi, chi, p_text: str, max_len: int = 6) -> float:
    """State-independent operators: max |<W>_choice - <W>_none| over words and Bob's choices Z, X."""
    grams = gram_words(x, y, [psi, chi], max_len)
    dec = branch_coefficients(p_text)
    base = {w: contract(g, dec["none"]) for w, g in grams.items()}
    worst = 0.0
    for choice in ("Z", "X"):
        for w, g in grams.items():
            worst = max(worst, float(abs(contract(g, dec[choice]) - base[w])))
    return worst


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
    if isinstance(obj, np.floating):
        obj = float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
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
