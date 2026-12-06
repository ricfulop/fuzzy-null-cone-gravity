"""Portable SHA-256-verified upstream pin loader and shared 105-modulus geometry primitives for Lane B8e."""
from __future__ import annotations

import hashlib
import os
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

from verdict import loads_strict_json

LANE_DIR = Path(__file__).resolve().parent
HERMETIC_UPSTREAM_DIR = LANE_DIR / "inputs" / "upstream"
DEFAULT_SCRATCH_ROOT = (
    Path(os.environ["WAVE25_SCRATCH_ROOT"])
    if os.environ.get("WAVE25_SCRATCH_ROOT")
    else (
        HERMETIC_UPSTREAM_DIR
        if HERMETIC_UPSTREAM_DIR.is_dir()
        else Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
    )
)


def load_design_gate(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    return loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))


def load_amendment_01(lane_dir: Path = LANE_DIR) -> dict[str, Any] | None:
    p = lane_dir / "amendment_01.json"
    if not p.is_file():
        return None
    doc = loads_strict_json(p.read_text(encoding="utf-8"))
    if doc.get("schema") != "wave25_B8e_amendment_01_v1" or doc.get("amendment_id") != "B8e-AMD-01":
        raise ValueError(f"Invalid amendment_01.json header in {p}")
    return doc


def load_verified_pin_bytes(
    slot: str,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    lane_dir: Path = LANE_DIR,
    *,
    allow_amendment_override: bool = True,
) -> tuple[bytes, str]:
    """Load an immutable D00-pinned (or amendment_01-overridden) upstream file, asserting exact byte length and SHA-256."""
    dg = load_design_gate(lane_dir)
    info = dg["upstream_immutable_pins"][slot]
    path = Path(scratch_root) / info["scratch_relpath"]
    if not path.exists():
        raise FileNotFoundError(f"Missing pinned upstream artifact {slot!r}: {path}")
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    if len(raw) == info["bytes"] and sha == info["sha256"]:
        return raw, sha
    if allow_amendment_override:
        amd = load_amendment_01(lane_dir)
        overrides = (amd or {}).get("upstream_pin_overrides", {})
        if slot in overrides:
            ov = overrides[slot]
            if ov.get("d00_sha256") != info["sha256"] or ov.get("d00_bytes") != info["bytes"]:
                raise ValueError(f"amendment_01.json d00 anchor mismatch on {slot!r}")
            if len(raw) == ov["bytes"] and sha == ov["sha256"]:
                return raw, sha
            raise ValueError(
                f"Pin mismatch on {slot!r}: got ({len(raw)} B, {sha}), expected D00 ({info['bytes']} B, {info['sha256']}) "
                f"or amendment_01 ({ov['bytes']} B, {ov['sha256']})"
            )
    if len(raw) != info["bytes"]:
        raise ValueError(f"Pin byte length mismatch on {slot!r}: {len(raw)} != {info['bytes']}")
    raise ValueError(f"Pin SHA-256 mismatch on {slot!r}: {sha} != {info['sha256']}")


def load_verified_pin_json(
    slot: str,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    lane_dir: Path = LANE_DIR,
) -> tuple[Any, str]:
    raw, sha = load_verified_pin_bytes(slot, scratch_root=scratch_root, lane_dir=lane_dir)
    return loads_strict_json(raw.decode("utf-8")), sha


def parse_kappa_triples_float(triples_raw: list[list[Any]]) -> list[tuple[int, int, int, float]]:
    return [(int(i), int(j), int(k), float(Fraction(v))) for i, j, k, v in triples_raw]


def parse_kappa_triples_fraction(triples_raw: list[list[Any]]) -> list[tuple[int, int, int, Fraction]]:
    return [(int(i), int(j), int(k), Fraction(v)) for i, j, k, v in triples_raw]


def eval_cy3_geom_105(
    t: np.ndarray,
    triples: list[tuple[int, int, int, float]],
    n: int = 105,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Evaluate volume V, divisor volumes tau_I = dV/dt_I, and Jacobian A_IJ = d^2 V / (dt_I dt_J)."""
    V = 0.0
    tau = np.zeros(n, dtype=float)
    A = np.zeros((n, n), dtype=float)
    for i, j, k, val in triples:
        if i == j == k:
            V += val * (t[i] ** 3) / 6.0
            tau[i] += val * (t[i] ** 2) / 2.0
            A[i, i] += val * t[i]
        elif i == j:
            V += val * (t[i] ** 2) * t[k] / 2.0
            tau[i] += val * t[i] * t[k]
            tau[k] += val * (t[i] ** 2) / 2.0
            A[i, i] += val * t[k]
            A[i, k] += val * t[i]
            A[k, i] += val * t[i]
        elif j == k:
            V += val * t[i] * (t[j] ** 2) / 2.0
            tau[i] += val * (t[j] ** 2) / 2.0
            tau[j] += val * t[i] * t[j]
            A[j, j] += val * t[i]
            A[i, j] += val * t[j]
            A[j, i] += val * t[j]
        elif i == k:
            V += val * (t[i] ** 2) * t[j] / 2.0
            tau[i] += val * t[i] * t[j]
            tau[j] += val * (t[i] ** 2) / 2.0
            A[i, i] += val * t[j]
            A[i, j] += val * t[i]
            A[j, i] += val * t[i]
        else:
            V += val * t[i] * t[j] * t[k]
            tau[i] += val * t[j] * t[k]
            tau[j] += val * t[i] * t[k]
            tau[k] += val * t[i] * t[j]
            A[i, j] += val * t[k]
            A[j, i] += val * t[k]
            A[i, k] += val * t[j]
            A[k, i] += val * t[j]
            A[j, k] += val * t[i]
            A[k, j] += val * t[i]
    return V, tau, A


def eval_bbhl_kahler_metric_105(
    t_E: np.ndarray,
    triples: list[tuple[int, int, int, float]],
    xi_hat: float,
    n: int = 105,
) -> dict[str, Any]:
    """Compute exact 105x105 negative-xi_BBHL Kahler metric K_{IJbar}, K_I, and no-scale check."""
    V, tau, A = eval_cy3_geom_105(t_E, triples, n=n)
    V_tilde = V + xi_hat / 2.0
    if V_tilde <= 0.0:
        raise ValueError(f"Non-positive V_tilde={V_tilde} at V={V}, xi_hat={xi_hat}")
    A_inv = np.linalg.inv(A)
    K_mat = -A_inv / (4.0 * V_tilde) + np.outer(t_E, t_E) / (8.0 * V_tilde * V_tilde)
    K_mat = 0.5 * (K_mat + K_mat.T)
    K_vec = -t_E / (2.0 * V_tilde)
    K_inv = np.linalg.inv(K_mat)
    eigs_K = np.linalg.eigvalsh(K_mat)
    noscale_num = float(K_vec @ K_inv @ K_vec)
    noscale_exact = 3.0 + (3.0 * xi_hat) / (4.0 * V - xi_hat)
    return {
        "V": V,
        "V_tilde": V_tilde,
        "tau": tau,
        "A": A,
        "K_vec": K_vec,
        "K_mat": K_mat,
        "K_inv": K_inv,
        "min_eig_K": float(eigs_K[0]),
        "max_eig_K": float(eigs_K[-1]),
        "cond_K": float(eigs_K[-1] / eigs_K[0]),
        "strictly_spd": bool(eigs_K[0] > 0.0),
        "noscale_num": noscale_num,
        "noscale_exact": noscale_exact,
        "noscale_abs_err": abs(noscale_num - noscale_exact),
        "K_Kinv_max_err": float(np.max(np.abs(K_mat @ K_inv - np.eye(n)))),
    }


def solve_exact_fraction_rref(
    rows_matrix: list[list[Fraction]],
    rhs: list[Fraction],
) -> list[Fraction] | None:
    """Solve M y = rhs over exact Fraction via RREF; returns particular solution or None if inconsistent."""
    m_rows = len(rows_matrix)
    if m_rows == 0:
        return []
    m_cols = len(rows_matrix[0])
    aug = [rows_matrix[i][:] + [rhs[i]] for i in range(m_rows)]
    pivots: list[tuple[int, int]] = []
    r = 0
    for c in range(m_cols):
        piv = next((rr for rr in range(r, m_rows) if aug[rr][c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            aug[r], aug[piv] = aug[piv], aug[r]
        pv = aug[r][c]
        aug[r] = [x / pv for x in aug[r]]
        for rr in range(m_rows):
            if rr != r and aug[rr][c] != 0:
                fac = aug[rr][c]
                aug[rr] = [aug[rr][k] - fac * aug[r][k] for k in range(m_cols + 1)]
        pivots.append((r, c))
        r += 1
        if r == m_rows:
            break
    for rr in range(r, m_rows):
        if aug[rr][m_cols] != 0:
            return None
    sol = [Fraction(0)] * m_cols
    for rr, c in pivots:
        sol[c] = aug[rr][m_cols]
    return sol
