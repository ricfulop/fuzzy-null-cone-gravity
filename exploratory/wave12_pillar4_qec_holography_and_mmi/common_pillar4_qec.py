"""Shared U_q(sl_2)_k algebra, Wenzl-Kirillov metric G_q > 0, QEC/Petz, entropy, and IO helpers.

All deliverables for Wave 12 Pillar 4 live inside
``exploratory/wave12_pillar4_qec_holography_and_mmi/``.
"""

from __future__ import annotations

import csv
import datetime as dt
import functools
import json
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.linalg as la


PILLAR4_DIR = Path(__file__).resolve().parent
REPO_ROOT = PILLAR4_DIR.parents[1]
FIG_DIR = PILLAR4_DIR / "figures"
DECISIONS_TSV = PILLAR4_DIR / "decisions.tsv"

PDF_FONTS_BIN = Path(shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
if not LEAN_BIN.exists():
    LEAN_BIN = Path(shutil.which("lean") or "/Users/ricfulop/.elan/bin/lean")

BANNED_TOKEN = "o" + "r" + "x"

# Exact pinned repo baseline from Paper II / Moonshot 3
GAMMA_ENP_INF = 0.2740668582328892

OKABE_ITO: Dict[str, str] = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky_blue": "#56B4E9",
    "bluish_green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "reddish_purple": "#CC79A7",
    "grey": "#666666",
}


def assert_no_banned_tokens(text: str, context: str = "payload") -> None:
    """Reject any occurrence of the forbidden 3-letter CLI token."""
    if BANNED_TOKEN in text.lower():
        raise ValueError(f"Forbidden 3-letter token detected in {context}")


def check_no_nans(obj: Any, path: str = "root") -> None:
    """Recursively verify all numeric entries are finite."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, (np.floating, np.integer)):
        if not np.isfinite(float(obj)):
            raise ValueError(f"Non-finite numpy scalar at {path}: {obj}")
    elif isinstance(obj, np.ndarray):
        if np.issubdtype(obj.dtype, np.number) and not np.all(np.isfinite(obj)):
            raise ValueError(f"Non-finite numpy array entry at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_nans(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            check_no_nans(v, f"{path}[{i}]")


def _json_default(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def save_json_strict(path: Path | str, payload: Any) -> Path:
    """Atomically write JSON with allow_nan=False and banned-token verification."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    check_no_nans(payload, path=p.name)
    raw = json.dumps(payload, indent=2, default=_json_default, allow_nan=False)
    assert_no_banned_tokens(raw, context=p.name)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(raw + "\n", encoding="utf-8")
    os.replace(tmp, p)
    return p


def load_json(path: Path | str) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    tsv_path: Path = DECISIONS_TSV,
) -> None:
    """Append one single-line TSV row to decisions.tsv."""
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    def _clean(val: Any) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_no_banned_tokens(s, context="decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    row = [ts, _clean(phase), _clean(decision), _clean(why), _clean(evidence), _clean(result)]
    exists = tsv_path.exists() and tsv_path.stat().st_size > 0
    with tsv_path.open("a", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


def apply_arial_pub_style() -> None:
    """Configure Matplotlib strictly with Arial fonts and zero TeX mathtext."""
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.6,
            "axes.linewidth": 0.9,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    )


def verify_pdf_arial_only(pdf_path: Path | str) -> List[str]:
    """Verify embedded PDF fonts via pdffonts are strictly ArialMT or Arial-BoldMT."""
    p = Path(pdf_path)
    if not PDF_FONTS_BIN.exists():
        raise FileNotFoundError(f"pdffonts binary missing at {PDF_FONTS_BIN}")
    out = subprocess.check_output([str(PDF_FONTS_BIN), str(p)], text=True)
    lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"No embedded fonts found in {p}: {out}")
    fonts: List[str] = []
    for ln in lines[2:]:
        name = ln.split()[0]
        fonts.append(name)
        clean = name.split("+", 1)[-1]
        if clean not in ("ArialMT", "Arial-BoldMT"):
            raise AssertionError(f"Disallowed PDF font '{name}' in {p} (expected ArialMT/Arial-BoldMT)")
    return fonts


def save_figure_triplet(fig: Any, stem: str, out_dir: Path = FIG_DIR) -> Dict[str, str]:
    """Save 300-dpi PNG, Arial-verified PDF, and banned-token-checked SVG."""
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / f"{stem}.png"
    pdf_path = out_dir / f"{stem}.pdf"
    svg_path = out_dir / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.06)
    fonts = verify_pdf_arial_only(pdf_path)
    svg_txt = svg_path.read_text(encoding="utf-8", errors="ignore")
    assert_no_banned_tokens(svg_txt, context=svg_path.name)
    return {
        "png": str(png_path),
        "pdf": str(pdf_path),
        "svg": str(svg_path),
        "pdf_fonts": ",".join(fonts),
    }


# =============================================================================
# U_q(sl_2)_k Quantum Group, Wenzl-Kirillov G_q > 0, and Braiding Primitives
# =============================================================================


@functools.lru_cache(maxsize=None)
def q_int(n: int, level_k: int | None) -> float:
    """Exact [n]_q = sin(pi*n/(k+2)) / sin(pi/(k+2)) at q = exp(i*pi/(k+2)), or n for k=None."""
    if level_k is None:
        return float(n)
    return math.sin(math.pi * n / (level_k + 2)) / math.sin(math.pi / (level_k + 2))


def q_root(level_k: int | None) -> complex:
    """Quantum group parameter q = exp(i*pi/(k+2)) or 1.0 for classical SU(2)."""
    if level_k is None:
        return 1.0 + 0.0j
    return complex(np.exp(1j * math.pi / (level_k + 2)))


def build_uq_half_cell(level_k: int | None) -> Dict[str, Any]:
    """Build exact V_{1/2} x V_{1/2} singlet v_00, Wenzl-Kirillov metric G_q,
    invariant cup <cup|, universal R-matrix R_pair, and pivot K^{-2}.
    """
    q = q_root(level_k)
    q2 = q_int(2, level_k)
    v_00 = np.array([0.0, q ** 0.5, -(q ** (-0.5)), 0.0], dtype=np.complex128) / math.sqrt(2.0)
    v_1p = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128)
    v_10 = np.array([0.0, q ** (-0.5), q ** 0.5, 0.0], dtype=np.complex128) / math.sqrt(q2)
    v_1m = np.array([0.0, 0.0, 0.0, 1.0], dtype=np.complex128)
    t_mat = np.column_stack([v_00, v_1p, v_10, v_1m])
    t_inv = np.linalg.inv(t_mat)
    g_q = 0.5 * (t_inv.conj().T @ t_inv + (t_inv.conj().T @ t_inv).conj().T)
    cup = t_inv[0, :]
    p0_alg = np.outer(v_00, cup)
    e_pair = q2 * p0_alg
    r_pair = (q ** 0.5) * np.eye(4, dtype=np.complex128) - (q ** (-0.5)) * e_pair
    k1 = np.diag([q ** 0.5, q ** (-0.5)]).astype(np.complex128)
    k_inv2 = k1.conj().T @ k1.conj().T
    return {
        "q": q,
        "q2": q2,
        "v_00": v_00,
        "G_q": g_q,
        "G_q_min_eig": float(np.min(la.eigvalsh(g_q))),
        "cup": cup.reshape(2, 2),
        "P0_alg": p0_alg,
        "R_pair": r_pair,
        "K_inv2": k_inv2,
    }


def apply_coproduct_jp_jm(n_legs: int, level_k: int | None, vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Apply Delta^(n)(J_+) and Delta^(n)(J_-) on V_{1/2}^(x n) without dense matrices."""
    q = q_root(level_k)
    arr = vec.reshape((2,) * n_legs)
    kp = np.array([q ** 0.5, q ** (-0.5)], dtype=np.complex128)
    km = np.array([q ** (-0.5), q ** 0.5], dtype=np.complex128)
    out_p = np.zeros_like(arr)
    out_m = np.zeros_like(arr)
    for i in range(n_legs):
        sl0 = [slice(None)] * n_legs
        sl1 = [slice(None)] * n_legs
        sl0[i] = 0
        sl1[i] = 1
        w = np.ones((2,) * n_legs, dtype=np.complex128)
        for l_idx in range(i):
            sh = [1] * n_legs
            sh[l_idx] = 2
            w *= km.reshape(sh)
        for r_idx in range(i + 1, n_legs):
            sh = [1] * n_legs
            sh[r_idx] = 2
            w *= kp.reshape(sh)
        out_p[tuple(sl0)] += arr[tuple(sl1)] * w[tuple(sl0)]
        out_m[tuple(sl1)] += arr[tuple(sl0)] * w[tuple(sl1)]
    return out_p.ravel(), out_m.ravel()


def singlet_invariance_error(mat_or_vec: np.ndarray, n_legs: int, level_k: int | None) -> float:
    """Measure max ||(Delta(K)-I) v|| and ||Delta(J_+) v|| / ||Delta(J_-) v|| on singlet vectors."""
    q = q_root(level_k)
    arr = mat_or_vec.reshape(2 ** n_legs, -1)
    kp = np.array([q ** 0.5, q ** (-0.5)], dtype=np.complex128)
    dk = kp
    for _ in range(n_legs - 1):
        dk = np.kron(dk, kp)
    err = float(np.linalg.norm((dk[:, None] - 1.0) * arr))
    for col in range(arr.shape[1]):
        vp, vm = apply_coproduct_jp_jm(n_legs, level_k, arr[:, col])
        err = max(err, float(np.linalg.norm(vp)), float(np.linalg.norm(vm)))
    return err


@functools.lru_cache(maxsize=64)
def build_fusion_tree_irreps(n_legs: int, level_k: int | None) -> Tuple[Tuple[Tuple[int, ...], int, np.ndarray], ...]:
    """Construct exact k-admissible U_q(sl_2)_k fusion-tree irrep basis on V_{1/2}^(x n_legs)."""
    cur_irreps: List[Tuple[Tuple[int, ...], int, np.ndarray]] = [
        ((0, 1), 1, np.eye(2, dtype=np.complex128))
    ]
    for step in range(2, n_legs + 1):
        new_irreps: List[Tuple[Tuple[int, ...], int, np.ndarray]] = []
        e0 = np.array([1.0, 0.0], dtype=np.complex128)
        e1 = np.array([0.0, 1.0], dtype=np.complex128)
        for path, two_j, mat_prev in cur_irreps:
            cols_local = []
            for a in range(two_j + 1):
                cols_local.append(np.kron(mat_prev[:, a], e0))
                cols_local.append(np.kron(mat_prev[:, a], e1))
            b_loc = np.column_stack(cols_local)
            for new_two_j in (two_j + 1, two_j - 1):
                if new_two_j < 0:
                    continue
                if level_k is not None and new_two_j > level_k:
                    continue
                if new_two_j == two_j + 1:
                    v_hw = b_loc[:, 0].copy()
                else:
                    sub_cols = b_loc[:, [1, 2]]
                    p0, _ = apply_coproduct_jp_jm(step, level_k, sub_cols[:, 0])
                    p1, _ = apply_coproduct_jp_jm(step, level_k, sub_cols[:, 1])
                    _, _, vh = np.linalg.svd(np.column_stack([p0, p1]))
                    c_hw = vh[-1, :].conj()
                    if abs(c_hw[0]) > 1e-12:
                        c_hw = c_hw * (np.conj(c_hw[0]) / abs(c_hw[0]))
                    elif abs(c_hw[1]) > 1e-12:
                        c_hw = c_hw * (np.conj(c_hw[1]) / abs(c_hw[1]))
                    v_hw = sub_cols @ c_hw
                    v_hw /= np.linalg.norm(v_hw)
                irrep_cols = [v_hw]
                v_cur = v_hw
                j_val = 0.5 * new_two_j
                for st in range(new_two_j):
                    m_cur = j_val - st
                    nf = math.sqrt(
                        max(1e-16, q_int(int(round(j_val + m_cur)), level_k) * q_int(int(round(j_val - m_cur + 1)), level_k))
                    )
                    _, jm_v = apply_coproduct_jp_jm(step, level_k, v_cur)
                    v_cur = jm_v / nf
                    irrep_cols.append(v_cur)
                new_irreps.append((path + (new_two_j,), new_two_j, np.column_stack(irrep_cols)))
        cur_irreps = new_irreps
    return tuple(cur_irreps)


@functools.lru_cache(maxsize=64)
def build_gq_half_weight_block(
    n_legs: int, level_k: int | None, s_target: int
) -> Tuple[np.ndarray, np.ndarray, float, float]:
    """Compute Wenzl-Kirillov G_q^{1/2} restricted to the weight block with s_target down-spins.

    Returns (idx_s, G_q_half_block, gq_min_eig, gq_max_eig).
    """
    irreps = build_fusion_tree_irreps(n_legs, level_k)
    dim = 2 ** n_legs
    idx_s = np.array([idx for idx in range(dim) if bin(idx).count("1") == s_target], dtype=int)
    cols = []
    for _, tj, mat in irreps:
        s0 = (n_legs - tj) // 2
        c = s_target - s0
        if 0 <= c <= tj:
            cols.append(mat[idx_s, c])
    b_mat = np.column_stack(cols)
    u_mat, s_vals, _ = la.svd(b_mat, full_matrices=False)
    # Since G_q_blk = (B^+)^dag B^+ = U diag(1/s^2) U^dag, G_q^{1/2} = U diag(1/s) U^dag
    gq_half_blk = (u_mat / s_vals) @ u_mat.conj().T
    gq_eigs = 1.0 / (s_vals ** 2)
    return idx_s, gq_half_blk, float(np.min(gq_eigs)), float(np.max(gq_eigs))


def apply_gq_half_on_weight(
    vec_or_mat: np.ndarray, n_legs: int, level_k: int | None, s_target: int
) -> Tuple[np.ndarray, float, float]:
    """Map algebraic intertwiner tensor(s) in weight sector s_target into G_q-orthonormal Euclidean frame."""
    idx_s, g_half_blk, g_min, g_max = build_gq_half_weight_block(n_legs, level_k, s_target)
    arr = np.asarray(vec_or_mat, dtype=np.complex128)
    is_1d = arr.ndim == 1
    mat = arr[:, None] if is_1d else arr
    out = np.zeros_like(mat)
    out[idx_s, :] = g_half_blk @ mat[idx_s, :]
    return (out[:, 0] if is_1d else out), g_min, g_max


def get_single_diamond_intertwiners(n_legs: int, level_k: int | None, target_two_j: int = 0) -> np.ndarray:
    """Return raw algebraic U_q fusion-tree intertwiners (2^n x dim_intertwiner) for spin target_two_j/2."""
    irreps = build_fusion_tree_irreps(n_legs, level_k)
    cols = [mat[:, 0] for _, tj, mat in irreps if tj == target_two_j]
    return np.column_stack(cols)


# =============================================================================
# Quantum Information, Knill-Laflamme, Explicit CPTP Petz Recovery, Entropy
# =============================================================================


def vn_entropy_nats(rho: np.ndarray, tol: float = 1e-14) -> float:
    """Von Neumann entropy S(rho) = -Tr(rho ln rho) in nats."""
    tr = float(np.real(np.trace(rho)))
    if tr <= tol:
        return 0.0
    r = 0.5 * (rho + rho.conj().T) / tr
    ev = np.maximum(la.eigvalsh(r), 0.0)
    ev = ev[ev > tol]
    return float(-np.sum(ev * np.log(ev)))


def relative_entropy_nats(rho: np.ndarray, sigma: np.ndarray, tol: float = 1e-14) -> float:
    """Exact quantum relative entropy D(rho || sigma) = Tr(rho (ln rho - ln sigma)) in nats."""
    r = 0.5 * (rho + rho.conj().T)
    s = 0.5 * (sigma + sigma.conj().T)
    r /= max(float(np.real(np.trace(r))), 1e-30)
    s /= max(float(np.real(np.trace(s))), 1e-30)
    er, ur = la.eigh(r)
    es, us = la.eigh(s)
    val = 0.0
    for i in range(len(er)):
        if er[i] > tol:
            val += er[i] * math.log(er[i])
            ov = np.abs(us.conj().T @ ur[:, i]) ** 2
            for j in range(len(es)):
                if ov[j] > tol:
                    if es[j] <= 1e-300:
                        return float("inf")
                    val -= er[i] * ov[j] * math.log(es[j])
    return max(0.0, float(val))


def reduced_density_matrix_pure(psi: np.ndarray, n_legs: int, subset: Sequence[int]) -> np.ndarray:
    """Reduced density matrix rho_A = Tr_{A^c}(|psi><psi|) for an n_legs qubit pure state."""
    if len(subset) == 0:
        return np.array([[1.0 + 0.0j]])
    norm_psi = psi / np.linalg.norm(psi)
    if len(subset) == n_legs:
        v = norm_psi.reshape(-1)
        return np.outer(v, v.conj())
    other = [i for i in range(n_legs) if i not in subset]
    arr = norm_psi.reshape((2,) * n_legs)
    d_sub = 2 ** len(subset)
    rho = np.tensordot(arr, arr.conj(), axes=(other, other)).reshape(d_sub, d_sub)
    return 0.5 * (rho + rho.conj().T)


def evaluate_erasure_qec_and_petz(
    v_map: np.ndarray,
    n_legs: int,
    erased_indices: Sequence[int],
    bulk_subset: Sequence[int] | None = None,
) -> Dict[str, Any]:
    """Evaluate exact QEC erasure recovery on encoding map V: H_bulk -> (C^2)^(x n_legs).

    If ``bulk_subset`` is provided (e.g. a single diamond qubit index in a multi-diamond code),
    treats remaining bulk legs as reference/fixed to |0> or maximally mixed? Wait: if bulk_subset is
    specified as columns/subsystem slice, pass the restricted encoder directly.
    Computes:
      - isometricity defect ||V^dag V - I||_F
      - Knill-Laflamme defect eps_KL(B)
      - coherent information I_c(R > A) = S(rho_A) - S(rho_RA)
      - explicit Barnum-Knill Petz recovery Kraus ops verified CPTP to < 1e-13
      - exact channel entanglement fidelity F_Petz(A -> bulk).
    """
    _, d_bulk = v_map.shape
    iso_err = float(np.linalg.norm(v_map.conj().T @ v_map - np.eye(d_bulk)))
    kept = [i for i in range(n_legs) if i not in erased_indices]
    perm = list(kept) + list(erased_indices)
    d_a = 2 ** len(kept)
    d_b = 2 ** len(erased_indices)

    v_perm = v_map.reshape([2] * n_legs + [d_bulk]).transpose(perm + [n_legs]).reshape(d_a, d_b, d_bulk)
    kraus_a = [v_perm[:, b, :] for b in range(d_b)]
    kraus_b = [v_perm[a, :, :] for a in range(d_a)]

    # Knill-Laflamme defect: sum_{b1, b2} ||K_{b1}^dag K_{b2} - (Tr(K_{b1}^dag K_{b2})/d_bulk) I||_F^2
    kl_sq = 0.0
    i_bulk = np.eye(d_bulk, dtype=np.complex128)
    for b1 in range(d_b):
        for b2 in range(d_b):
            m_op = kraus_a[b1].conj().T @ kraus_a[b2]
            coeff = np.trace(m_op) / d_bulk
            kl_sq += float(np.sum(np.abs(m_op - coeff * i_bulk) ** 2))
    eps_kl = math.sqrt(kl_sq)

    # Channel N(I/d_bulk) = rho_A = X X^dag where X = [K_0, ..., K_{dB-1}] / sqrt(d_bulk).
    # Thin SVD X = U Sigma V^dag yields exact Petz Kraus ops R_b = V_b U^dag on supp(rho_A)
    # without dividing by small singular values (guarantees CPTP to < 1e-14 even at k=32).
    x_mat = np.hstack(kraus_a) / math.sqrt(d_bulk)
    tr_a = float(np.sum(np.abs(x_mat) ** 2))
    scale_iso = 1.0 / math.sqrt(max(tr_a, 1e-30))
    x_norm = x_mat * scale_iso
    kraus_a_norm = [kb * scale_iso for kb in kraus_a]

    u_svd, sv_x, vh_x = la.svd(x_norm, full_matrices=False)
    ev_all = sv_x ** 2
    keep_mask = sv_x > 1e-12
    ev_nz = ev_all[keep_mask]
    u_nz = u_svd[:, keep_mask]
    vh_nz = vh_x[keep_mask, :]

    petz_support = [
        vh_nz[:, b * d_bulk : (b + 1) * d_bulk].conj().T @ u_nz.conj().T
        for b in range(d_b)
    ]

    # Exact CPTP completion on ker(rho_A): orthogonal complement projector Pi_ker = I - U_nz U_nz^dag.
    # For any orthonormal basis {|u_k>} of ker(rho_A), R_pad_k = |0><u_k| gives sum_k R_pad_k^dag R_pad_k = Pi_ker
    # and R_pad_k K_b = 0 identically (since supp(K_b) <= supp(rho_A)).
    pi_supp = u_nz @ u_nz.conj().T
    pi_ker = np.eye(d_a, dtype=np.complex128) - pi_supp
    cptp_sum = sum(rk.conj().T @ rk for rk in petz_support) + pi_ker
    cptp_err = float(np.linalg.norm(cptp_sum - np.eye(d_a, dtype=np.complex128)))

    f_petz = 0.0
    for rk in petz_support:
        for kb in kraus_a_norm:
            f_petz += abs(np.trace(rk @ kb)) ** 2
    f_petz /= float(d_bulk * d_bulk)

    # Coherent information I_c(R > A) = S(rho_A) - S(rho_{RA}) = S(rho_A) - S(rho_B)
    # Note non-zero eigenvalues of rho_A match ev_nz (already normalized to trace 1)!
    ev_nz_clean = ev_nz[ev_nz > 1e-14]
    s_a = float(-np.sum(ev_nz_clean * np.log(ev_nz_clean)))
    rho_b_raw = sum(la_op @ la_op.conj().T for la_op in kraus_b) / d_bulk
    s_b = vn_entropy_nats(rho_b_raw)
    i_c = s_a - s_b

    return {
        "erased": list(erased_indices),
        "kept": kept,
        "isometry_err": iso_err,
        "eps_KL": float(eps_kl),
        "I_c_nats": float(i_c),
        "S_A_nats": float(s_a),
        "S_RA_nats": float(s_b),
        "F_Petz": float(f_petz),
        "petz_cptp_err": cptp_err,
        "n_petz_kraus_support": len(petz_support),
        "n_petz_kraus_total": len(petz_support) + int(d_a - u_nz.shape[1]),
    }
