#!/usr/bin/env python3
"""Wave 13 Track 1 shared engine: strict JSON/TSV helpers, isolated imports, Arial plotting,
and two independent spin-weighted harmonic engines.

* ``ExactField`` multiplies spin-weighted fields with exact SymPy 3j-symbol Gaunt coefficients
  (algebraic numbers, no floating point).
* ``SpinGrid`` evaluates the Goldberg closed form on a Gauss-Legendre x uniform-phi grid and
  analyses products by quadrature (exact for band-limited data when the grid is large enough).

The two engines share only the spectral eth convention, which is itself checked against a
finite-difference eth operator in ``engine_self_checks``.
"""

from __future__ import annotations

import csv
import datetime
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

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as sp
from sympy.physics.wigner import wigner_3j

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = PKG_DIR / "wave13_track1_common_regulator_theorems.lean"
WAVE10_DIR = REPO_ROOT / "exploratory" / "wave10_pillar2_unified_master_action"
WAVE12_DIR = REPO_ROOT / "exploratory" / "wave12_pillar2_loop_positivity_and_modular_gravity"
WAVE4_DIR = REPO_ROOT / "paper2" / "verification" / "wave4_20261129"
WAVE5_CORNER_DIR = REPO_ROOT / "paper2" / "verification" / "wave5_20261129" / "corner_action"

_FORBIDDEN_TOKEN = chr(111) + chr(114) + chr(120)
ALLOWED_PDF_FONTS = ("ArialMT", "Arial-BoldMT")


# ----------------------------------------------------------------------------------------------
# Strict JSON / TSV helpers
# ----------------------------------------------------------------------------------------------
def assert_no_forbidden_tokens(text: str, label: str = "payload") -> None:
    """Reject the banned 3-letter token anywhere in text (case-insensitive)."""
    if _FORBIDDEN_TOKEN in text.lower():
        raise ValueError(f"Banned 3-letter token detected in {label}")


def frac_str(val: Any) -> str:
    """Render a Fraction / SymPy rational as 'p/q' (or 'p')."""
    if isinstance(val, Fraction):
        return str(val.numerator) if val.denominator == 1 else f"{val.numerator}/{val.denominator}"
    return str(sp.sympify(val))


def sanitize_json(obj: Any, path: str = "root") -> Any:
    """Recursively convert NumPy / SymPy / Fraction types and reject NaN, Inf and banned tokens."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v, f"{path}.{k}") for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v, f"{path}[{i}]") for i, v in enumerate(obj)]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist(), path)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, Fraction):
        return frac_str(obj)
    if isinstance(obj, sp.Basic):
        return str(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float at {path}: {val}")
        return val
    if isinstance(obj, (complex, np.complexfloating)):
        re_v, im_v = float(obj.real), float(obj.imag)
        if not (math.isfinite(re_v) and math.isfinite(im_v)):
            raise ValueError(f"Non-finite complex at {path}: {obj}")
        return {"re": re_v, "im": im_v}
    if isinstance(obj, str):
        assert_no_forbidden_tokens(obj, path)
        return obj
    if obj is None:
        return None
    raise TypeError(f"Unsupported JSON type at {path}: {type(obj)!r}")


def save_json_strict(path: Path | str, payload: Any) -> Path:
    """Write strict RFC-8259 JSON (allow_nan=False) after validating finiteness and tokens."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    encoded = json.dumps(clean, indent=2, allow_nan=False) + "\n"
    assert_no_forbidden_tokens(encoded, out.name)
    out.write_text(encoded, encoding="utf-8")
    return out


def _reject_json_constant(val: str) -> None:
    raise ValueError(f"Non-standard JSON constant {val!r} rejected")


def load_json_strict(path: Path | str) -> Any:
    raw = Path(path).read_text(encoding="utf-8")
    assert_no_forbidden_tokens(raw, Path(path).name)
    return json.loads(raw, parse_constant=_reject_json_constant)


def append_decision(phase: str, decision: str, why: str, evidence: str, result: str,
                    log_path: Path = DECISIONS_TSV) -> None:
    """Append a single-line row ``ts phase decision why evidence result`` to decisions.tsv."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    exists = log_path.exists() and log_path.stat().st_size > 0

    def _clean(val: str) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_no_forbidden_tokens(s, "decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    row = [datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           _clean(phase), _clean(decision), _clean(why), _clean(evidence), _clean(result)]
    with open(log_path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


# ----------------------------------------------------------------------------------------------
# Isolated imports of earlier waves (both Wave 10 and Wave 12 ship a module named
# ``pillar2_common``; importing them side by side would otherwise alias the wrong one).
# ----------------------------------------------------------------------------------------------
_ISOLATED_CACHE: Dict[str, Any] = {}


def import_isolated(path: Path, alias: str, extra_paths: Sequence[Path] = (),
                    shadow_names: Sequence[str] = ("pillar2_common",)) -> Any:
    """Import ``path`` under ``alias`` with its own folder first on sys.path, restoring
    sys.path and any shadowed module names afterwards. Bytecode writing stays disabled."""
    if alias in _ISOLATED_CACHE:
        return _ISOLATED_CACHE[alias]
    saved_path = list(sys.path)
    saved_mods = {n: sys.modules.pop(n) for n in list(shadow_names) if n in sys.modules}
    try:
        for p in [path.parent, *extra_paths][::-1]:
            sys.path.insert(0, str(p))
        spec = importlib.util.spec_from_file_location(alias, str(path))
        mod = importlib.util.module_from_spec(spec)
        sys.modules[alias] = mod
        spec.loader.exec_module(mod)
    finally:
        sys.path[:] = saved_path
        for n in shadow_names:
            sys.modules.pop(n, None)
        sys.modules.update(saved_mods)
    _ISOLATED_CACHE[alias] = mod
    return mod


# ----------------------------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------------------------
def apply_arial_style() -> None:
    """Arial-only rcParams, TrueType embedding, no LaTeX and no mathtext."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "text.usetex": False,
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 9.5,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.8,
        "figure.titlesize": 11.5,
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
    """Return embedded font names reported by pdffonts (one PDF per call)."""
    out = subprocess.run([str(PDF_FONTS_BIN), str(path)], capture_output=True, text=True, check=True).stdout
    names = []
    for line in out.splitlines()[2:]:
        if line.strip():
            name = line.split()[0]
            names.append(name.split("+", 1)[-1])
    return names


def save_fig_triplet(fig: Any, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, Any]:
    """Save 300-dpi PNG, SVG and PDF; enforce Arial-only embedded PDF fonts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: Dict[str, Any] = {}
    for ext in ("png", "svg", "pdf"):
        out = out_dir / f"{stem}.{ext}"
        kwargs: Dict[str, Any] = {"format": ext, "metadata": {"Creator": "wave13_track1"}}
        if ext == "png":
            kwargs["dpi"] = 300
            kwargs.pop("metadata")
        if ext == "svg":
            kwargs["metadata"] = {"Creator": "wave13_track1", "Date": None}
        if ext == "pdf":
            kwargs["metadata"] = {"Creator": "wave13_track1", "Producer": "matplotlib", "CreationDate": None}
        fig.savefig(out, **kwargs)
        paths[ext] = str(out.relative_to(PKG_DIR))
    fonts = pdf_fonts(out_dir / f"{stem}.pdf")
    bad = [f for f in fonts if f not in ALLOWED_PDF_FONTS]
    if bad or not fonts:
        raise RuntimeError(f"Non-Arial fonts in {stem}.pdf: {fonts}")
    paths["pdf_fonts"] = sorted(set(fonts))
    svg_text = (out_dir / f"{stem}.svg").read_text(encoding="utf-8")
    if "$" in svg_text:
        raise RuntimeError(f"mathtext dollar sign found in {stem}.svg")
    assert_no_forbidden_tokens(svg_text, f"{stem}.svg")
    return paths


# ----------------------------------------------------------------------------------------------
# Exact spin-weighted Gaunt engine (SymPy algebraic numbers)
# ----------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def w3j(l1: int, l2: int, l3: int, m1: int, m2: int, m3: int) -> sp.Expr:
    if m1 + m2 + m3 != 0:
        return sp.Integer(0)
    if l3 < abs(l1 - l2) or l3 > l1 + l2:
        return sp.Integer(0)
    if abs(m1) > l1 or abs(m2) > l2 or abs(m3) > l3:
        return sp.Integer(0)
    return sp.sympify(wigner_3j(l1, l2, l3, m1, m2, m3))


@functools.lru_cache(maxsize=None)
def gaunt_spin_exact(s1: int, l1: int, m1: int, s2: int, l2: int, m2: int,
                     s3: int, l3: int, m3: int) -> sp.Expr:
    """Exact integral of s1Y_{l1m1} s2Y_{l2m2} s3Y_{l3m3} over S^2 (requires s1+s2+s3=0)."""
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


def eth_factor(s: int, l: int) -> sp.Expr:
    """eth sY_lm = sqrt((l-s)(l+s+1)) (s+1)Y_lm."""
    return sp.sqrt(sp.Integer((l - s) * (l + s + 1)))


def ethbar_factor(s: int, l: int) -> sp.Expr:
    """ethbar sY_lm = -sqrt((l+s)(l-s+1)) (s-1)Y_lm."""
    return -sp.sqrt(sp.Integer((l + s) * (l - s + 1)))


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

    def copy(self) -> "ExactField":
        return ExactField(self.s, dict(self.c))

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
        """Exact pointwise product, expanded with complete spin-weighted Gaunt coefficients."""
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
    """<f, g> = integral conj(f) g dOmega (same spin)."""
    assert f.s == g.s
    tot = sp.Integer(0)
    for k, v in f.c.items():
        if k in g.c:
            tot += sp.conjugate(v) * g.c[k]
    return exact_simplify(tot)


def exact_simplify(expr: sp.Expr) -> sp.Expr:
    """Exact simplification only (no float-guessing nsimplify)."""
    e = sp.expand(expr)
    if e == 0:
        return sp.Integer(0)
    e = sp.radsimp(sp.simplify(e))
    return sp.expand(e) if sp.expand(e) == 0 else e


# ----------------------------------------------------------------------------------------------
# Numerical spin-weighted harmonic engine (Goldberg closed form + quadrature)
# ----------------------------------------------------------------------------------------------
def swsh_theta_goldberg(s: int, l: int, m: int, x: np.ndarray) -> np.ndarray:
    """Goldberg closed form (alternating sum). Accurate only for l <~ 25; kept as a cross-check."""
    if l < abs(s) or abs(m) > l:
        return np.zeros_like(x, dtype=float)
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
        total += sgn * float(b1) * float(b2) * sh ** (2 * l - 2 * r - s + m) * ch ** (2 * r + s - m)
    return sign_m * math.exp(log_pref) * total


def _jacobi_rec(n: int, a: int, b: int, x: np.ndarray) -> np.ndarray:
    """P_n^(a,b)(x) by the standard forward three-term recurrence (stable on [-1, 1])."""
    p0 = np.ones_like(x, dtype=float)
    if n == 0:
        return p0
    p1 = (a + 1) + (a + b + 2) * (x - 1.0) / 2.0
    for k in range(2, n + 1):
        c = 2 * k + a + b
        a1 = 2 * k * (k + a + b) * (c - 2)
        a2 = (c - 1) * (c * (c - 2) * x + a * a - b * b)
        a3 = 2 * (k + a - 1) * (k + b - 1) * c
        p0, p1 = p1, (a2 * p1 - a3 * p0) / a1
    return p1


def swsh_theta(s: int, l: int, m: int, x: np.ndarray) -> np.ndarray:
    """Real theta-part lambda with sY_lm = lambda(cos theta) exp(i m phi), Goldberg sign convention,
    evaluated stably as (1-x)^(|m+s|/2) (1+x)^(|m-s|/2) P_n^(|m+s|,|m-s|)(x)."""
    x = np.asarray(x, dtype=float)
    if l < abs(s) or abs(m) > l:
        return np.zeros_like(x, dtype=float)
    a, b = abs(m + s), abs(m - s)
    n = l - (a + b) // 2
    log_h = ((a + b + 1) * math.log(2.0) + math.lgamma(n + a + 1) + math.lgamma(n + b + 1)
             - math.log(2 * n + a + b + 1) - math.lgamma(n + a + b + 1) - math.lgamma(n + 1))
    norm = math.exp(-0.5 * (math.log(2.0 * math.pi) + log_h))
    sign = (-1.0 if (m % 2) else 1.0) if m >= -s else (-1.0 if (s % 2) else 1.0)
    with np.errstate(under="ignore"):
        env = np.clip(1.0 - x, 0.0, None) ** (a / 2.0) * np.clip(1.0 + x, 0.0, None) ** (b / 2.0)
    return sign * norm * env * _jacobi_rec(n, a, b, x)


class SpinGrid:
    """Gauss-Legendre (x) by uniform (phi) grid with spectral analysis/synthesis for spins |s| <= smax."""

    def __init__(self, n_x: int, n_phi: int, band: int, spins: Iterable[int]):
        self.n_x, self.n_phi, self.band = int(n_x), int(n_phi), int(band)
        if self.n_phi <= 2 * self.band:
            raise ValueError("n_phi must exceed 2*band to avoid m aliasing")
        self.x, self.w = leggauss(self.n_x)
        self.phi = 2.0 * math.pi * np.arange(self.n_phi) / self.n_phi
        self.idx: Dict[int, List[Tuple[int, int]]] = {}
        self.lam: Dict[int, np.ndarray] = {}
        self.pos: Dict[int, Dict[Tuple[int, int], int]] = {}
        for s in spins:
            lm = [(l, m) for l in range(abs(s), self.band + 1) for m in range(-l, l + 1)]
            self.idx[s] = lm
            self.pos[s] = {k: i for i, k in enumerate(lm)}
            self.lam[s] = np.array([swsh_theta(s, l, m, self.x) for (l, m) in lm])

    def m_of(self, s: int) -> np.ndarray:
        return np.array([m for (_l, m) in self.idx[s]], dtype=int)

    def l_of(self, s: int) -> np.ndarray:
        return np.array([l for (l, _m) in self.idx[s]], dtype=int)

    def synth(self, s: int, coeff: np.ndarray) -> np.ndarray:
        """Coefficient vector (ordered as idx[s]) -> grid values (n_x, n_phi)."""
        G = np.zeros((self.n_x, self.n_phi), dtype=complex)
        ms = self.m_of(s)
        contrib = coeff[:, None] * self.lam[s]
        for m in np.unique(ms):
            sel = ms == m
            G[:, m % self.n_phi] += contrib[sel].sum(axis=0)
        return np.fft.ifft(G, axis=1) * self.n_phi

    def analyse(self, s: int, f: np.ndarray, band: Optional[int] = None) -> np.ndarray:
        """Grid values -> coefficients <sY_lm, f> for l <= band (default: grid band)."""
        F = np.fft.fft(f, axis=1) * (2.0 * math.pi / self.n_phi)
        ms = self.m_of(s)
        cols = F[:, ms % self.n_phi].T
        coeff = (self.lam[s] * cols * self.w[None, :]).sum(axis=1)
        if band is not None:
            coeff = np.where(self.l_of(s) <= band, coeff, 0.0)
        return coeff

    def inner(self, f: np.ndarray, g: np.ndarray) -> complex:
        """Quadrature <f, g> = integral conj(f) g dOmega on the grid."""
        return complex(np.sum(self.w[:, None] * np.conj(f) * g) * (2.0 * math.pi / self.n_phi))

    def project(self, s: int, f: np.ndarray, L: int) -> np.ndarray:
        return self.synth(s, self.analyse(s, f, band=L))

    def eth_coeff(self, s: int, coeff: np.ndarray) -> np.ndarray:
        """Spectral eth: spin s coefficients -> spin s+1 coefficients (same grid band)."""
        out = np.zeros(len(self.idx[s + 1]), dtype=complex)
        for i, (l, m) in enumerate(self.idx[s]):
            if l >= abs(s + 1):
                out[self.pos[s + 1][(l, m)]] = math.sqrt((l - s) * (l + s + 1)) * coeff[i]
        return out

    def ethbar_coeff(self, s: int, coeff: np.ndarray) -> np.ndarray:
        out = np.zeros(len(self.idx[s - 1]), dtype=complex)
        for i, (l, m) in enumerate(self.idx[s]):
            if l >= abs(s - 1):
                out[self.pos[s - 1][(l, m)]] = -math.sqrt((l + s) * (l - s + 1)) * coeff[i]
        return out

    def from_dict(self, s: int, d: Dict[Tuple[int, int], complex]) -> np.ndarray:
        v = np.zeros(len(self.idx[s]), dtype=complex)
        for k, a in d.items():
            v[self.pos[s][k]] = complex(a)
        return v


def eth_fd(s: int, f_func: Any, theta: np.ndarray, phi: np.ndarray, h: float = 1e-5) -> np.ndarray:
    """Finite-difference eth = -(sin th)^s (d_th + i csc th d_phi) (sin th)^(-s) on a test function."""
    st = np.sin(theta)

    def g(th: np.ndarray, ph: np.ndarray) -> np.ndarray:
        return np.sin(th) ** (-s) * f_func(th, ph)

    d_th = (g(theta + h, phi) - g(theta - h, phi)) / (2 * h)
    d_ph = (g(theta, phi + h) - g(theta, phi - h)) / (2 * h)
    return -(st ** s) * (d_th + 1j * d_ph / st)


def engine_self_checks(L: int = 6) -> Dict[str, float]:
    """Orthonormality, conjugation, eth convention (finite differences) and exact-vs-quadrature Gaunt."""
    band = 3 * L
    grid = SpinGrid(n_x=2 * band + 4, n_phi=4 * band + 4, band=band, spins=range(-4, 5))
    TH = np.arccos(grid.x)[:, None] * np.ones((1, grid.n_phi))
    PH = np.ones((grid.n_x, 1)) * grid.phi[None, :]

    def Y(s: int, l: int, m: int) -> np.ndarray:
        return swsh_theta(s, l, m, grid.x)[:, None] * np.exp(1j * m * grid.phi)[None, :]

    ortho = 0.0
    for s in (-2, 0, 2, 3):
        for (l1, m1) in [(l, m) for l in range(abs(s), L + 1) for m in range(-l, l + 1)][:40]:
            for (l2, m2) in [(l, m) for l in range(abs(s), L + 1) for m in range(-l, l + 1)][:40]:
                val = grid.inner(Y(s, l1, m1), Y(s, l2, m2))
                ortho = max(ortho, abs(val - (1.0 if (l1, m1) == (l2, m2) else 0.0)))
    conj_err = 0.0
    for (s, l, m) in [(2, 3, 1), (2, 2, -2), (1, 4, 3), (-2, 5, 0)]:
        lhs = np.conj(Y(s, l, m))
        rhs = ((-1) ** ((s + m) % 2)) * Y(-s, l, -m)
        conj_err = max(conj_err, float(np.max(np.abs(lhs - rhs))))
    eth_err = 0.0
    th = np.linspace(0.3, 2.8, 9)
    ph = np.linspace(0.1, 6.0, 9)
    THt, PHt = np.meshgrid(th, ph, indexing="ij")
    for (s, l, m) in [(0, 2, 1), (1, 3, -1), (2, 3, 2), (-1, 2, 0), (2, 4, -3)]:
        f = lambda a, b, s=s, l=l, m=m: swsh_theta(s, l, m, np.cos(a)) * np.exp(1j * m * b)
        fd = eth_fd(s, f, THt, PHt)
        spec = (math.sqrt((l - s) * (l + s + 1)) * swsh_theta(s + 1, l, m, np.cos(THt)) * np.exp(1j * m * PHt)
                if l >= abs(s + 1) else 0.0 * THt)
        eth_err = max(eth_err, float(np.max(np.abs(fd - spec))))
    gaunt_err = 0.0
    cases = [(2, 2, 0, -2, 2, 0, 0, 2, 0), (2, 3, 1, -2, 2, -1, 0, 4, 0), (2, 2, 2, 2, 3, -1, -4, 5, -1),
             (1, 2, 1, 1, 3, 0, -2, 4, -1), (0, 2, 1, 2, 2, 0, -2, 3, -1), (0, 1, 1, -2, 3, 2, 2, 3, -3)]
    for (s1, l1, m1, s2, l2, m2, s3, l3, m3) in cases:
        q = np.sum(grid.w[:, None] * Y(s1, l1, m1) * Y(s2, l2, m2) * Y(s3, l3, m3)) * 2 * math.pi / grid.n_phi
        ex = complex(sp.N(gaunt_spin_exact(s1, l1, m1, s2, l2, m2, s3, l3, m3), 30))
        gaunt_err = max(gaunt_err, abs(q - ex))
    xs = np.linspace(-0.97, 0.97, 41)
    gold = 0.0
    for s in range(-4, 5):
        for l in range(abs(s), 13):
            for m in range(-l, l + 1):
                gold = max(gold, float(np.max(np.abs(swsh_theta(s, l, m, xs) - swsh_theta_goldberg(s, l, m, xs)))))
    xh, wh = leggauss(260)
    hi_norm = 0.0
    for s in (0, 2, -3, 4):
        for l in (40, 80, 120):
            for m in (0, 1, l // 3, l - 1, l):
                lam = swsh_theta(s, l, m, xh)
                hi_norm = max(hi_norm, abs(2 * math.pi * float(np.sum(wh * lam * lam)) - 1.0))
    return {"orthonormality_max_err": ortho, "conjugation_max_err": conj_err,
            "jacobi_vs_goldberg_max_err_l_le_12": gold, "high_l_norm_max_err_l_le_120": hi_norm,
            "eth_finite_difference_max_err": eth_err, "gaunt_exact_vs_quadrature_max_err": gaunt_err}


# ----------------------------------------------------------------------------------------------
# Legendre (Paper II scalar) exact helpers on Fractions
# ----------------------------------------------------------------------------------------------
def legendre_poly(n: int) -> List[Fraction]:
    """Coefficients (index = power) of P_n via Bonnet recursion, exact."""
    p0, p1 = [Fraction(1)], [Fraction(0), Fraction(1)]
    if n == 0:
        return p0
    for k in range(1, n):
        a = [Fraction(0)] + [Fraction(2 * k + 1, k + 1) * c for c in p1]
        b = [Fraction(k, k + 1) * c for c in p0] + [Fraction(0)] * 2
        p0, p1 = p1, [a[i] - (b[i] if i < len(b) else 0) for i in range(len(a))]
    return p1


def poly_mul(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_add(a: Sequence[Fraction], b: Sequence[Fraction], cb: Fraction = Fraction(1)) -> List[Fraction]:
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + cb * (b[i] if i < len(b) else 0) for i in range(n)]


def poly_avg(p: Sequence[Fraction]) -> Fraction:
    """Normalized sphere average (1/2) integral_{-1}^{1} p(x) dx."""
    return sum((c / (k + 1) for k, c in enumerate(p) if k % 2 == 0), Fraction(0))


def legendre_coeffs(p: Sequence[Fraction]) -> Dict[int, Fraction]:
    """Exact Legendre expansion coefficients of a polynomial."""
    deg = len(p) - 1
    out = {}
    for n in range(deg + 1):
        Pn = legendre_poly(n)
        c = poly_avg(poly_mul(p, Pn)) * (2 * n + 1)
        if c != 0:
            out[n] = c
    return out


def legendre_from_coeffs(cs: Dict[int, Fraction]) -> List[Fraction]:
    out: List[Fraction] = [Fraction(0)]
    for n, c in cs.items():
        out = poly_add(out, legendre_poly(n), c)
    return out


def band_project_poly(p: Sequence[Fraction], L: int) -> List[Fraction]:
    return legendre_from_coeffs({n: c for n, c in legendre_coeffs(p).items() if n <= L})


def band_complement_poly(p: Sequence[Fraction], L: int) -> List[Fraction]:
    return legendre_from_coeffs({n: c for n, c in legendre_coeffs(p).items() if n > L})


def q_number(n: float, k: int) -> float:
    """Quantum integer [n]_q at q = exp(i pi/(k+2)) (real for |q| = 1)."""
    if k is None or k <= 0:
        return float(n)
    a = math.pi / (k + 2)
    return math.sin(n * a) / math.sin(a)


def scan_banned_tokens(paths: Iterable[Path]) -> List[str]:
    """Return a list of files containing the banned token (should be empty)."""
    bad = []
    for p in paths:
        try:
            txt = p.read_text(encoding="utf-8", errors="ignore")
        except (OSError, UnicodeDecodeError):
            continue
        if _FORBIDDEN_TOKEN in txt.lower():
            bad.append(str(p))
    return bad
