"""Wave 14 Gate 3 shared engine: thread caps, strict JSON / TSV, provenance, exact spin-weighted
fields, Arial plotting and isolated read-only imports.

Provenance. The exact spin-weighted field engine (``ExactField``, ``gaunt_spin_exact``, the eth
factors) is a minimal port of ``track1_common.py`` from Wave 13 Track 1, pinned commit
4cea7e9046fccdce9442e2ab196d331178b2eb81. Track 1 is not an ancestor of ``main`` (it sits on the
quarantined Wave 12 history), so nothing here imports or checks out that commit. The reference
values quoted from it are recorded in ``TRACK1_REFERENCE`` with their blob hashes.

The R = 8 four-graviton positivity system is ``main``'s Attack 1 builder
(``exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py``), imported
read-only through ``import_isolated``. No quarantined Wave 12 code is used.
"""

from __future__ import annotations

import csv
import functools
import importlib.util
import json
import math
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

for _var, _val in (
    ("OMP_NUM_THREADS", "2"),
    ("OPENBLAS_NUM_THREADS", "2"),
    ("MKL_NUM_THREADS", "2"),
    ("TORCH_NUM_THREADS", "4"),
    ("ELAN_OFFLINE", "1"),
    ("PYTHONDONTWRITEBYTECODE", "1"),
):
    os.environ.setdefault(_var, _val)
sys.dont_write_bytecode = True

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from sympy.physics.wigner import wigner_3j  # noqa: E402

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"
MIRROR_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                  "wave14-gate3-nonlinear-corner-2026-12-02")
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = PKG_DIR / "wave14_gate3_theorems.lean"
ATTACK1_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"

BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINED_COMMIT = "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9"

_BANNED = chr(111) + chr(114) + chr(120)
ALLOWED_PDF_FONTS = ("ArialMT", "Arial-BoldMT")

# Values quoted from Wave 13 Track 1 (commit 4cea7e9). They are used only as reproduction targets.
TRACK1_REFERENCE: Dict[str, Any] = {
    "commit": "4cea7e9046fccdce9442e2ab196d331178b2eb81",
    "folder": "exploratory/wave13_track1_paper2_common_regulator",
    "blobs": {
        "module1_results.json": "2cab803a5aebf276254443d885c0466df80d063a",
        "module2_results.json": "f718a5a29f6b8b99ec16f824f9cedbb4d934cfd6",
        "module3_results.json": "81ae335d23385c49c94df15ae3c86ca891de4703",
        "module4_results.json": "056e7f45d52a6a4e882132e2ad9b4b14487b49b0",
    },
    "W3_finite_L_exact": "(-749736 + 227657*sqrt(6))/(9335088*pi)",
    "W3_finite_L_float": -0.006550012827885017,
    "nu_sq_formula": "(2l-1)^2 (2l+1)^2 (2l+3)^2 / (6 pi^2 (l-1) l^2 (l+1)^2 (l+2))",
    "nu_2": 1.1370578351324443,
    "entropy_per_mode_large_l_nats": 0.0976,
    "krein_nc1_min": -0.09620271847511425,
    "krein_nc3_min": -0.14617272478158316,
    "wave10_mean_ratio_to_hemisphere": 0.07587116699689006,
    "wave10_gamma_J": 4.0,
    "uq_optical_defects_k_4_8_16_32_64_256": [0.030, 0.057, 0.033, 0.012, 0.0034, 0.00023],
}


# ----------------------------------------------------------------------------------------------
# Strict JSON / TSV helpers
# ----------------------------------------------------------------------------------------------
def assert_clean_text(text: str, label: str = "payload") -> None:
    if _BANNED in text.lower():
        raise ValueError(f"banned three-letter token found in {label}")


def sanitize_json(obj: Any, path: str = "root") -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v, f"{path}.{k}") for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v, f"{path}[{i}]") for i, v in enumerate(obj)]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist(), path)
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"non-finite float at {path}: {val}")
        return val
    if isinstance(obj, complex):
        if not (math.isfinite(obj.real) and math.isfinite(obj.imag)):
            raise ValueError(f"non-finite complex at {path}")
        return {"re": obj.real, "im": obj.imag}
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, str):
        assert_clean_text(obj, path)
        return obj
    if obj is None:
        return None
    if isinstance(obj, sp.Basic):
        return str(obj)
    raise TypeError(f"unsupported JSON type at {path}: {type(obj)!r}")


def save_json_strict(path: Path | str, payload: Any) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    encoded = json.dumps(sanitize_json(payload), indent=2, allow_nan=False) + "\n"
    assert_clean_text(encoded, out.name)
    out.write_text(encoded, encoding="utf-8")
    return out


def _reject_constant(val: str) -> None:
    raise ValueError(f"non-standard JSON constant {val!r}")


def load_json_strict(path: Path | str) -> Any:
    raw = Path(path).read_text(encoding="utf-8")
    assert_clean_text(raw, Path(path).name)
    return json.loads(raw, parse_constant=_reject_constant)


DECISION_HEADER = ["phase", "decision", "why", "evidence", "result"]


def record_decision(phase: str, decision: str, why: str, evidence: str, result: str,
                    log_path: Path = DECISIONS_TSV) -> None:
    """Idempotent decision log: a row is keyed by (phase, decision); re-running a module
    replaces its row instead of appending a duplicate."""

    def _clean(val: str) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_clean_text(s, "decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    rows: List[List[str]] = []
    if log_path.exists() and log_path.stat().st_size > 0:
        with open(log_path, encoding="utf-8", newline="") as fh:
            rows = [r for r in csv.reader(fh, delimiter="\t")][1:]
    new = [_clean(phase), _clean(decision), _clean(why), _clean(evidence), _clean(result)]
    rows = [r for r in rows if r[:2] != new[:2]]
    rows.append(new)
    with open(log_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(DECISION_HEADER)
        w.writerows(rows)


class Checks:
    """Named pass/fail records stored in each module's JSON."""

    def __init__(self) -> None:
        self.rows: List[Dict[str, Any]] = []

    def le(self, name: str, value: float, bound: float) -> None:
        self.rows.append({"name": name, "kind": "le", "value": float(value), "bound": float(bound),
                          "pass": bool(float(value) <= float(bound))})

    def ge(self, name: str, value: float, bound: float) -> None:
        self.rows.append({"name": name, "kind": "ge", "value": float(value), "bound": float(bound),
                          "pass": bool(float(value) >= float(bound))})

    def flag(self, name: str, ok: bool, note: str = "") -> None:
        self.rows.append({"name": name, "kind": "flag", "value": bool(ok), "note": note, "pass": bool(ok)})

    def all_pass(self) -> bool:
        return all(r["pass"] for r in self.rows)

    def failed(self) -> List[str]:
        return [r["name"] for r in self.rows if not r["pass"]]


# ----------------------------------------------------------------------------------------------
# Isolated read-only imports (main only)
# ----------------------------------------------------------------------------------------------
_ISOLATED: Dict[str, Any] = {}


def import_isolated(path: Path, alias: str) -> Any:
    """Import ``path`` under ``alias`` with its folder first on sys.path; restores sys.path and
    shadowed module names afterwards. Bytecode writing stays disabled."""
    if alias in _ISOLATED:
        return _ISOLATED[alias]
    saved_path = list(sys.path)
    saved_mods = {}
    sibling_names = [p.stem for p in path.parent.glob("*.py")]
    for name in sibling_names:
        if name in sys.modules:
            saved_mods[name] = sys.modules.pop(name)
    try:
        sys.path.insert(0, str(path.parent))
        spec = importlib.util.spec_from_file_location(alias, str(path))
        mod = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(mod)
    finally:
        sys.path[:] = saved_path
        for name in sibling_names:
            if name in sys.modules and name not in saved_mods:
                del sys.modules[name]
        sys.modules.update(saved_mods)
    _ISOLATED[alias] = mod
    return mod


# ----------------------------------------------------------------------------------------------
# Exact spin-weighted Gaunt engine (port of Track 1, commit 4cea7e9)
# ----------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def w3j(l1: int, l2: int, l3: int, m1: int, m2: int, m3: int) -> sp.Expr:
    if m1 + m2 + m3 != 0 or l3 < abs(l1 - l2) or l3 > l1 + l2:
        return sp.Integer(0)
    if abs(m1) > l1 or abs(m2) > l2 or abs(m3) > l3:
        return sp.Integer(0)
    return sp.sympify(wigner_3j(l1, l2, l3, m1, m2, m3))


@functools.lru_cache(maxsize=None)
def gaunt_spin_exact(s1: int, l1: int, m1: int, s2: int, l2: int, m2: int,
                     s3: int, l3: int, m3: int) -> sp.Expr:
    """Exact integral of s1Y_{l1m1} s2Y_{l2m2} s3Y_{l3m3} over S^2 (needs s1+s2+s3 = 0)."""
    if s1 + s2 + s3 != 0 or m1 + m2 + m3 != 0:
        return sp.Integer(0)
    if l1 < abs(s1) or l2 < abs(s2) or l3 < abs(s3):
        return sp.Integer(0)
    a = w3j(l1, l2, l3, m1, m2, m3)
    if a == 0:
        return sp.Integer(0)
    b = w3j(l1, l2, l3, -s1, -s2, -s3)
    if b == 0:
        return sp.Integer(0)
    return sp.sqrt(sp.Integer((2 * l1 + 1) * (2 * l2 + 1) * (2 * l3 + 1)) / (4 * sp.pi)) * a * b


def gaunt_spin_float(s1: int, l1: int, m1: int, s2: int, l2: int, m2: int,
                     s3: int, l3: int, m3: int) -> float:
    return float(gaunt_spin_exact(s1, l1, m1, s2, l2, m2, s3, l3, m3))


def eth_factor(s: int, l: int) -> sp.Expr:
    """eth sY_lm = sqrt((l-s)(l+s+1)) (s+1)Y_lm."""
    return sp.sqrt(sp.Integer((l - s) * (l + s + 1)))


def ethbar_factor(s: int, l: int) -> sp.Expr:
    """ethbar sY_lm = -sqrt((l+s)(l-s+1)) (s-1)Y_lm."""
    return -sp.sqrt(sp.Integer((l + s) * (l - s + 1)))


def exact_simplify(expr: sp.Expr) -> sp.Expr:
    e = sp.expand(expr)
    if e == 0:
        return sp.Integer(0)
    e = sp.radsimp(sp.simplify(e))
    return sp.Integer(0) if sp.expand(e) == 0 else e


class ExactField:
    """Exact spin-weighted field: spin s and coefficients {(l, m): SymPy number}."""

    __slots__ = ("s", "c")

    def __init__(self, s: int, coeffs: Optional[Dict[Tuple[int, int], Any]] = None):
        self.s = int(s)
        self.c: Dict[Tuple[int, int], sp.Expr] = {}
        for (l, m), v in (coeffs or {}).items():
            v = sp.Rational(v.numerator, v.denominator) if isinstance(v, Fraction) else sp.sympify(v)
            if v != 0:
                if l < abs(self.s) or abs(m) > l:
                    raise ValueError(f"invalid mode (s={s}, l={l}, m={m})")
                self.c[(int(l), int(m))] = v

    def band(self) -> int:
        return max((l for (l, _m) in self.c), default=-1)

    def __add__(self, other: "ExactField") -> "ExactField":
        assert self.s == other.s
        out = dict(self.c)
        for k, v in other.c.items():
            out[k] = sp.expand(out.get(k, 0) + v)
        return ExactField(self.s, {k: v for k, v in out.items() if v != 0})

    def __sub__(self, other: "ExactField") -> "ExactField":
        return self + other.scale(-1)

    def scale(self, a: Any) -> "ExactField":
        return ExactField(self.s, {k: sp.expand(a * v) for k, v in self.c.items()})

    def weight(self, w: Dict[int, Any]) -> "ExactField":
        """Diagonal regulator acting on the harmonic degree l (weight w[l], default 0)."""
        return ExactField(self.s, {k: sp.expand(sp.sympify(w.get(k[0], 0)) * v) for k, v in self.c.items()})

    def conj(self) -> "ExactField":
        """conj(sY_lm) = (-1)^(s+m) (-s)Y_{l,-m}."""
        return ExactField(-self.s, {(l, -m): sp.expand(((-1) ** ((self.s + m) % 2)) * sp.conjugate(v))
                                    for (l, m), v in self.c.items()})

    def eth(self) -> "ExactField":
        out = {}
        for (l, m), v in self.c.items():
            f = eth_factor(self.s, l)
            if f != 0:
                out[(l, m)] = sp.expand(f * v)
        return ExactField(self.s + 1, out)

    def ethbar(self) -> "ExactField":
        out = {}
        for (l, m), v in self.c.items():
            f = ethbar_factor(self.s, l)
            if f != 0:
                out[(l, m)] = sp.expand(f * v)
        return ExactField(self.s - 1, out)

    def project(self, L: int) -> "ExactField":
        return ExactField(self.s, {k: v for k, v in self.c.items() if k[0] <= L})

    def complement(self, L: int) -> "ExactField":
        return ExactField(self.s, {k: v for k, v in self.c.items() if k[0] > L})

    def mul(self, other: "ExactField") -> "ExactField":
        """Exact pointwise product with complete spin-weighted Gaunt coefficients."""
        s3 = self.s + other.s
        out: Dict[Tuple[int, int], sp.Expr] = {}
        for (l1, m1), a in self.c.items():
            for (l2, m2), b in other.c.items():
                m3 = m1 + m2
                lo = max(abs(l1 - l2), abs(s3), abs(m3))
                for l3 in range(lo, l1 + l2 + 1):
                    g = gaunt_spin_exact(self.s, l1, m1, other.s, l2, m2, -s3, l3, -m3)
                    if g == 0:
                        continue
                    sign = (-1) ** ((s3 + m3) % 2)
                    out[(l3, m3)] = out.get((l3, m3), 0) + sign * g * a * b
        return ExactField(s3, {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0})


def exact_inner(f: ExactField, g: ExactField) -> sp.Expr:
    """<f, g> = integral of conj(f) g over S^2 (same spin)."""
    assert f.s == g.s
    tot = sp.Integer(0)
    for k, v in f.c.items():
        if k in g.c:
            tot += sp.conjugate(v) * g.c[k]
    return exact_simplify(tot)


def max_abs_coeff(f: ExactField) -> float:
    return max((abs(complex(sp.N(v, 30))) for v in f.c.values()), default=0.0)


# Numeric spin-weighted harmonics (Goldberg closed form, accurate for small l) -----------------
def swsh(s: int, l: int, m: int, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """sY_lm(theta, phi), Goldberg convention (same as Track 1)."""
    if l < abs(s) or abs(m) > l:
        return np.zeros(np.broadcast(theta, phi).shape, dtype=complex)
    x = np.cos(theta)
    log_pref = 0.5 * (math.lgamma(l + m + 1) + math.lgamma(l - m + 1) + math.log(2 * l + 1)
                      - math.log(4.0 * math.pi) - math.lgamma(l + s + 1) - math.lgamma(l - s + 1))
    sign_m = -1.0 if (m % 2) else 1.0
    sh = np.sqrt(np.clip((1.0 - x) / 2.0, 0.0, None))
    ch = np.sqrt(np.clip((1.0 + x) / 2.0, 0.0, None))
    total = np.zeros_like(x, dtype=float)
    for r in range(max(0, m - s), min(l - s, l + m) + 1):
        b1 = math.comb(l - s, r)
        b2 = math.comb(l + s, r + s - m)
        if b1 == 0 or b2 == 0:
            continue
        sgn = -1.0 if ((l - r - s) % 2) else 1.0
        total = total + sgn * float(b1) * float(b2) * sh ** (2 * l - 2 * r - s + m) * ch ** (2 * r + s - m)
    return sign_m * math.exp(log_pref) * total * np.exp(1j * m * phi)


def sphere_grid(n_theta: int = 48, n_phi: int = 96) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n_theta)
    theta = np.arccos(x)
    phi = np.arange(n_phi) * 2.0 * math.pi / n_phi
    TH, PH = np.meshgrid(theta, phi, indexing="ij")
    W = np.outer(w, np.full(n_phi, 2.0 * math.pi / n_phi))
    return TH, PH, W


# ----------------------------------------------------------------------------------------------
# Quantum numbers and small utilities
# ----------------------------------------------------------------------------------------------
def q_number(n: float, k: Optional[int]) -> float:
    """Quantum integer [n]_q at q = exp(i pi/(k+2))."""
    if k is None or k <= 0:
        return float(n)
    a = math.pi / (k + 2)
    return math.sin(n * a) / math.sin(a)


def fit_slope(x: Sequence[float], y: Sequence[float]) -> float:
    lx, ly = np.log(np.asarray(x, float)), np.log(np.abs(np.asarray(y, float)))
    return float(np.polyfit(lx, ly, 1)[0])


def gaussian_mode_entropy(nu: float) -> float:
    a, b = 0.5 * (nu + 1.0), 0.5 * (nu - 1.0)
    return a * math.log(a) - (b * math.log(b) if b > 0 else 0.0)


def nu_sq_track1(l: int) -> float:
    """Track 1's exact symplectic eigenvalue of the pulled-back (area, expansion) corner pair."""
    D = (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
    return D * D / (6.0 * (l - 1) * l * l * (l + 1) ** 2 * (l + 2) * math.pi ** 2)


def nu_sq_track1_exact(l: int) -> sp.Expr:
    D = (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
    return sp.Rational(D * D, 6 * (l - 1) * l * l * (l + 1) ** 2 * (l + 2)) / sp.pi ** 2


# ----------------------------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------------------------
def apply_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "text.usetex": False,
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 9.0,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
        "figure.titlesize": 11.0,
        "figure.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "lines.linewidth": 1.6,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.12,
    })


def pdf_fonts(path: Path) -> List[str]:
    out = subprocess.run([str(PDF_FONTS_BIN), str(path)], capture_output=True, text=True, check=True).stdout
    names = []
    for line in out.splitlines()[2:]:
        if line.strip():
            names.append(line.split()[0].split("+", 1)[-1])
    return names


def save_fig_triplet(fig: Any, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, Any]:
    """300-dpi PNG plus SVG and PDF; enforce Arial-only PDF fonts and a clean byte stream."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: Dict[str, Any] = {}
    for ext in ("png", "svg", "pdf"):
        out = out_dir / f"{stem}.{ext}"
        if ext == "png":
            fig.savefig(out, format="png", dpi=300, metadata={"Software": None})
        elif ext == "svg":
            fig.savefig(out, format="svg", metadata={"Creator": "wave14_gate3", "Date": None})
        else:
            fig.savefig(out, format="pdf", metadata={"Creator": "wave14_gate3", "Producer": "matplotlib",
                                                     "CreationDate": None})
        paths[ext] = str(out.relative_to(PKG_DIR))
    fonts = pdf_fonts(out_dir / f"{stem}.pdf")
    bad = [f for f in fonts if f not in ALLOWED_PDF_FONTS]
    if bad or not fonts:
        raise RuntimeError(f"non-Arial fonts in {stem}.pdf: {fonts}")
    paths["pdf_fonts"] = sorted(set(fonts))
    svg_text = (out_dir / f"{stem}.svg").read_text(encoding="utf-8")
    if "$" in svg_text:
        raise RuntimeError(f"mathtext dollar sign in {stem}.svg")
    for ext in ("png", "svg", "pdf"):
        if _BANNED.encode() in (out_dir / f"{stem}.{ext}").read_bytes().lower():
            raise RuntimeError(f"banned byte sequence in {stem}.{ext}")
    return paths


def scan_banned(paths: Iterable[Path]) -> List[str]:
    """Files whose bytes contain the banned token (case-insensitive); must be empty."""
    bad = []
    for p in paths:
        if p.is_file() and _BANNED.encode() in p.read_bytes().lower():
            bad.append(str(p))
    return bad
