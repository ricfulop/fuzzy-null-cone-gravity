"""Shared tools for W29-R3B: spin-2 boost generators, projector algebra, strict JSON, figures.

All modules import this file first; it pins every BLAS thread pool to one thread before
NumPy is imported, so a replay is single-threaded and deterministic.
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

HERE = Path(__file__).resolve().parent
RESULTS = Path(os.environ.get("W29_RESULTS_DIR", str(HERE / "results")))
FIGURES = Path(os.environ.get("W29_FIGURES_DIR", str(HERE / "figures")))
DECISIONS = Path(os.environ.get("W29_DECISIONS", str(HERE / "decisions.tsv")))

BANNED = chr(111) + chr(114) + chr(120)
BASELINE_EXACT = 5.0 * math.sqrt(109.0) / 7.0
BASELINE_SQ = Fraction(2725, 49)
TWO_PI = 2.0 * math.pi
GAMMA_BI = 0.274067
LAMBDA_OBS_LP2 = 2.888e-122


# ---------------------------------------------------------------------------
# Scales (design gate: units_and_scales)
# ---------------------------------------------------------------------------
def omega(j: int) -> int:
    """Paper I k = 1 shell cost omega(1, j) = 1 + (j - 1)(j + 2)/2 (an integer for every j)."""
    return 1 + ((j - 1) * (j + 2)) // 2


def n_fourier(area: float) -> int:
    """Brown-York ceiling in clock quanta: floor(E_max R / hbar) = floor(A / (4 pi))."""
    return int(math.floor(area / (4.0 * math.pi)))


def j_max_of_area(area: float) -> int:
    return int(math.isqrt(int(area)))


def n_cell_of_area(area: float) -> int:
    jm = j_max_of_area(area)
    return 2 * (((jm + 1) ** 2) // 2)


# ---------------------------------------------------------------------------
# Spin-2 Gel'fand-Naimark generators (Paper II construction, k0 = 2, c = 0)
# ---------------------------------------------------------------------------
def gn_basis(j_hi: int, j_lo: int = 2):
    return [(j, m) for j in range(j_lo, j_hi + 1) for m in range(-j, j + 1)]


def gn_generators(j_hi: int):
    """Hermitian (L_x, L_y, L_z, K_x, K_y, K_z) on shells 2 <= j <= j_hi.

    Identical conventions to paper2/verification/projection_and_constraint_defects.py:
    C_j = i sqrt((j^2 - 4)/(4 j^2 - 1)), K_x = i[L_y, K_z], K_y = -i[L_x, K_z].
    Matrix elements among shells j <= j_hi are exact (the truncation commutes with L).
    """
    basis = gn_basis(j_hi)
    idx = {jm: i for i, jm in enumerate(basis)}
    dim = len(basis)
    lx = np.zeros((dim, dim), dtype=complex)
    ly = np.zeros((dim, dim), dtype=complex)
    lz = np.zeros((dim, dim), dtype=complex)
    kz = np.zeros((dim, dim), dtype=complex)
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
            cj = 1j * math.sqrt((j * j - 4.0) / (4.0 * j * j - 1.0))
            kz[row, col] += cj * math.sqrt(j * j - m * m)
        if j + 1 <= j_hi and abs(m) <= j + 1:
            row = idx[(j + 1, m)]
            cj1 = 1j * math.sqrt(((j + 1) ** 2 - 4.0) / (4.0 * (j + 1) ** 2 - 1.0))
            kz[row, col] += -cj1 * math.sqrt((j + 1) ** 2 - m * m)
    kx = 1j * (ly @ kz - kz @ ly)
    ky = -1j * (lx @ kz - kz @ lx)
    for g in (lx, ly, lz, kx, ky, kz):
        assert np.linalg.norm(g - g.conj().T) < 1e-12
    return basis, idx, (lx, ly, lz), (kx, ky, kz)


class TwoGraviton:
    """Two distinguishable spin-2 gravitons on shells j1 in [2, j1_hi], j2 in [2, j2_hi]."""

    def __init__(self, j1_hi: int, j2_hi: int):
        self.b1, _, l1, k1 = gn_generators(j1_hi)
        self.b2, _, l2, k2 = gn_generators(j2_hi)
        d1, d2 = len(self.b1), len(self.b2)
        i1, i2 = np.eye(d1), np.eye(d2)
        self.k1 = [np.kron(g, i2) for g in k1]          # IR graviton's own boosts K^(1)
        self.k2 = [np.kron(i1, g) for g in k2]
        self.l1 = [np.kron(g, i2) for g in l1]
        self.l2 = [np.kron(i1, g) for g in l2]
        self.K = [a + b for a, b in zip(self.k1, self.k2)]
        self.L = [a + b for a, b in zip(self.l1, self.l2)]
        self.labels = [(j1, m1, j2, m2) for (j1, m1) in self.b1 for (j2, m2) in self.b2]
        self.j1 = np.array([s[0] for s in self.labels])
        self.j2 = np.array([s[2] for s in self.labels])
        self.cost = np.array([omega(s[0]) + omega(s[2]) for s in self.labels])
        self.dim = len(self.labels)
        self.index = {s: i for i, s in enumerate(self.labels)}

    def ket(self, j1, m1, j2, m2):
        v = np.zeros(self.dim, dtype=complex)
        v[self.index[(j1, m1, j2, m2)]] = 1.0
        return v

    def total_j_projectors(self, j1: int, j2: int):
        """Spectral projectors of total J^2 inside the (j1, j2) block (exact integer J)."""
        sel = np.where((self.j1 == j1) & (self.j2 == j2))[0]
        jsq = sum(g @ g for g in self.L)
        blk = jsq[np.ix_(sel, sel)]
        vals, vecs = np.linalg.eigh(blk)
        out = {}
        for jtot in range(abs(j1 - j2), j1 + j2 + 1):
            mask = np.abs(vals - jtot * (jtot + 1)) < 1e-8
            sub = vecs[:, mask]
            proj = np.zeros((self.dim, self.dim), dtype=complex)
            proj[np.ix_(sel, sel)] = sub @ sub.conj().T
            out[jtot] = proj
        return out


def compression_defect(kx: np.ndarray, ky: np.ndarray, proj: np.ndarray) -> np.ndarray:
    """Paper II Prop 3: D = [P Kx P, P Ky P] - P [Kx, Ky] P = -P Kx Q Ky P + P Ky Q Kx P."""
    q = np.eye(proj.shape[0]) - proj
    return -proj @ kx @ q @ ky @ proj + proj @ ky @ q @ kx @ proj


def diag_projector(mask) -> np.ndarray:
    return np.diag(np.asarray(mask, dtype=float)).astype(complex)


def defect_block(kx: np.ndarray, ky: np.ndarray, mask):
    """P x P block of the Prop 3 defect for a diagonal projector P = 1(mask) (other blocks vanish)."""
    mask = np.asarray(mask, dtype=bool)
    p = np.where(mask)[0]
    q = np.where(~mask)[0]
    blk = -kx[np.ix_(p, q)] @ ky[np.ix_(q, p)] + ky[np.ix_(p, q)] @ kx[np.ix_(q, p)]
    return blk, p


# ---------------------------------------------------------------------------
# Strict JSON, hashing, decisions
# ---------------------------------------------------------------------------
def _clean(obj):
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, float) and not math.isfinite(obj):
        raise ValueError("non-finite float in results")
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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        h.update(handle.read())
    return h.hexdigest()


def record_decision(step: str, decision: str, reason: str, evidence: str) -> None:
    """Append one row to decisions.tsv unless an identical (step, decision) row exists."""
    rows = []
    if DECISIONS.exists():
        with open(DECISIONS, "r", encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
    header = ["step", "decision", "reason", "evidence"]
    if not rows:
        rows = [header]
    key = (step, decision)
    rows = [r for r in rows if r == header or (r[0], r[1]) != key]
    rows.append([step, decision, reason, evidence])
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
    rcParams["svg.fonttype"] = "none"
    rcParams["svg.hashsalt"] = "w29-r3b"
    rcParams["axes.formatter.use_mathtext"] = False
    rcParams["font.size"] = 7
    rcParams["axes.labelsize"] = 7
    rcParams["xtick.labelsize"] = 6.5
    rcParams["ytick.labelsize"] = 6.5
    rcParams["legend.fontsize"] = 6
    rcParams["axes.linewidth"] = 0.6
    rcParams["lines.linewidth"] = 1.1
    rcParams["lines.markersize"] = 3.5
    return plt


def plain_log_axis(ax, axis: str = "y"):
    from matplotlib.ticker import FuncFormatter, NullFormatter

    def fmt(value, _pos):
        if value <= 0:
            return ""
        exponent = math.log10(value)
        if abs(exponent - round(exponent)) < 1e-9:
            return f"1e{int(round(exponent))}"
        return ""

    target = ax.yaxis if axis == "y" else ax.xaxis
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
    buf = io.StringIO()
    fig.savefig(buf, format="svg", metadata={"Date": None, "Creator": None})
    text = buf.getvalue()
    if BANNED in text.lower():
        raise RuntimeError("banned token in SVG")
    with open(stem.with_suffix(".svg"), "w", encoding="utf-8") as handle:
        handle.write(text)
    written.append(stem.with_suffix(".svg").name)
    return written
