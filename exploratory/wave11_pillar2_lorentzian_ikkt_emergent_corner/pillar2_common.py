#!/usr/bin/env python3
"""Shared matrix-algebra, strict RFC-8259 JSON IO, hygiene, and decision-log utilities for Wave 11 Pillar 2."""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import math
from pathlib import Path
from typing import Any, List, Sequence

import numpy as np

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
FIG_DIR = PKG_DIR / "figures"
DECISIONS_TSV = PKG_DIR / "decisions.tsv"

_FORBIDDEN_TOKEN = chr(111) + chr(114) + chr(120)


def assert_no_forbidden_tokens(text: str, label: str = "payload") -> None:
    """Reject the banned 3-letter token anywhere in generated outputs."""
    if _FORBIDDEN_TOKEN in text.lower():
        raise ValueError(f"Banned 3-letter token detected in {label}")


def sanitize_json(obj: Any, path: str = "root") -> Any:
    """Recursively convert NumPy types and reject NaN, Inf, or banned tokens."""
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
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float at {path}: {val}")
        return val
    if isinstance(obj, (complex, np.complexfloating)):
        return {
            "re": sanitize_json(float(np.real(obj)), f"{path}.re"),
            "im": sanitize_json(float(np.imag(obj)), f"{path}.im"),
        }
    if isinstance(obj, str):
        assert_no_forbidden_tokens(obj, path)
    return obj


def write_strict_json(path: Path | str, payload: Any) -> Path:
    """Write strict RFC-8259 JSON (`allow_nan=False`) after structural checks."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    encoded = json.dumps(clean, indent=2, allow_nan=False) + "\n"
    assert_no_forbidden_tokens(encoded, out.name)
    out.write_text(encoded, encoding="utf-8")
    return out


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def append_decision(
    phase: str,
    decision: str,
    why: str,
    evidence: str,
    result: str,
    log_path: Path = DECISIONS_TSV,
) -> None:
    """Append one plain-text single-line row to decisions.tsv."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    exists = log_path.exists()

    def _clean(val: str) -> str:
        s = " ".join(str(val).replace("\t", " ").splitlines()).strip()
        assert_no_forbidden_tokens(s, "decisions.tsv")
        if s and s[0] in ("=", "+", "-", "@", '"'):
            s = "'" + s
        return s

    row = [
        datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        _clean(phase),
        _clean(decision),
        _clean(why),
        _clean(evidence),
        _clean(result),
    ]
    with open(log_path, "a", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writerow(["ts", "phase", "decision", "why", "evidence", "result"])
        writer.writerow(row)


def su_n_basis(N: int) -> np.ndarray:
    """Orthonormal Hermitian traceless basis of su(N) with Tr(T_a T_b) = delta_ab."""
    basis: List[np.ndarray] = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for i in range(N):
        for j in range(i + 1, N):
            a = np.zeros((N, N), dtype=np.complex128)
            a[i, j] = inv_sqrt2
            a[j, i] = inv_sqrt2
            basis.append(a)
            b = np.zeros((N, N), dtype=np.complex128)
            b[i, j] = -1j * inv_sqrt2
            b[j, i] = 1j * inv_sqrt2
            basis.append(b)
    for k in range(1, N):
        h = np.zeros((N, N), dtype=np.complex128)
        for m in range(k):
            h[m, m] = 1.0
        h[k, k] = -float(k)
        h /= math.sqrt(float(k * (k + 1)))
        basis.append(h)
    return np.stack(basis, axis=0)


def adjoint_matrices(X: Sequence[np.ndarray], T: np.ndarray) -> List[np.ndarray]:
    """Compute real antisymmetric adjoint matrices (P_mu)_{ab} = Tr(T_a i[X_mu, T_b]) via fast BLAS."""
    d_su, N, _ = T.shape
    T_left = T.reshape(d_su, N * N)
    P_list: List[np.ndarray] = []
    for Xmu in X:
        if np.all(Xmu == 0):
            P_list.append(np.zeros((d_su, d_su), dtype=np.float64))
            continue
        comm = 1j * (np.matmul(Xmu[None, :, :], T) - np.matmul(T, Xmu[None, :, :]))
        comm_mat = comm.transpose(2, 1, 0).reshape(N * N, d_su)
        Pmu = np.real(T_left @ comm_mat)
        Pmu = 0.5 * (Pmu - Pmu.T)
        P_list.append(Pmu)
    return P_list
