"""B8b D08 Exact-Fraction, Divisor-Coordinate, Square-Root-Free H4 Engine & Acyclic Byte-Bound Ledger.

Zero Cholesky, zero eigh, zero binary64 rounding, zero square roots on decisive certificates.
Leaves frozen 0b477a6c (design_gate.json, verdict.py, test_gate.py) and amendments 01-03 untouched.

Implements:
  1. Exact Fraction linear algebra & inertia primitives (mat_is_exact_spd, mat_is_exact_psd,
     mat_exact_inertia with 1x1 + 2x2 hyperbolic pivots, rational_solve, rational_nullspace).
  2. Basis-independent canonical Fourier support-graph separation via q1^T G^{-1} q2 != 0
     (#3569, #3605, #3628).
  3. Exact divisor-coordinate Fourier force Gram & sqrt-free R^2 g (-lambda_v) <= delta^2 M_v^3
     (#3422, #3438, #3476, #3483, #3515, #3567, #3582, #3588, #3604, #3667).
  4. Exact congruence spectator LMIs & v-scale-invariant Gronwall + forced spectator energy bounds
     (#3405, #3493, #3500, #3511, #3528, #3550, #3573, #3685).
  5. Exact interval quartic enclosure (#3562), eigenpair inertia/residual/frequency-drift (#3767,
     #3785), force projection leakage (#3834, #3851), and rank-1 axial-slack quadratic Hessian
     leakage with both general H0 - h G + l A_v >= 0 spectator floor (#3887) and lightest-mode
     inertia floor (#3856, #3869).
  6. Exact divisor-coordinate steady saxion KKT resonance solve + finite-time, growing-drive, &
     short-time joint cancellation bounds via exact_sum_sqrt_le (#3328, #3393, #3634, #3661,
     #3698, #3720, #3748, #3750, #3823, #3868).
  7. Exact-rational direct BHSR evaluator (matching E-Schema a30762c1 exact_rational_direct_bhsr_v1
     + all 5 direct predicates over Fraction, #3637) and acyclic 3-layer byte-bound manifest/
     solution/corridor ledger reducer (#3643, #3666, #3719, #3722, #3749, #3760, #3774).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any

from verdict import REQUIRED_GATES, reduce_b8b_verdict

PINNED_BHSR_DESIGN_GATE_SHA256 = "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268"
PINNED_BHSR_VERDICT_PY_SHA256 = "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2"
PINNED_B1B_CASE1_MARKS_RELPATH = "wave25-B1b-moritz-trilayer-screen-2026-12-04/case1_p2_marks.json"
PINNED_B1B_CASE1_MARKS_SHA256 = "f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb"
PINNED_B1C_RESULTS_RELPATH = "wave25-B1c-high-L-ks-screen-2026-12-04/results/b1c_results.json"
PINNED_B1C_RESULTS_SHA256 = "42d51a597122bffcd9f4e98df1a272b3668a267601427c50b2bc5cb40d3a4661"
LANE_DIR = Path(__file__).resolve().parent
DEFAULT_SCRATCH_ROOT = (
    Path(os.environ["WAVE25_SCRATCH_ROOT"])
    if os.environ.get("WAVE25_SCRATCH_ROOT")
    else Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
)
_GEOMETRY_REGISTRY_CACHE: dict[str, dict[tuple[str, str, str], dict[str, Any]]] = {}

PHYSICAL_VACUUM_CLASSIFICATION = "PHYSICAL_VACUUM_CANDIDATE"
SYNTHETIC_CONTROL_CLASSIFICATION = "SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM"
BANNED_PHYSICAL_TOKENS: frozenset[str] = frozenset(
    {
        "SYNTHETIC",
        "CALIBRATION",
        "CONTROL",
        "MOCK",
        "PROXY",
        "FIXTURE",
        "PLACEHOLDER",
        "TEST",
        "DUMMY",
        "FAKE",
    }
)
BANNED_SCHEMA_TOKENS: frozenset[str] = frozenset(
    {
        "SYNTHETIC",
        "MOCK",
        "PROXY",
        "FIXTURE",
        "PLACEHOLDER",
        "TEST",
        "DUMMY",
        "FAKE",
    }
)
REQUIRED_PHYSICAL_EVIDENCE_SLOTS: frozenset[str] = frozenset(
    {
        "h1_calibration",
        "h2_nullspace_and_farkas",
        "h3_kklt_hessian_and_obstruction",
        "b8a_chambers_for_b8b",
        "b8c_c3_bbhl_control",
    }
)
# Code-pinned immutable physical evidence SHA-256 digests + frozen governance amendment B8b-AMD-06
# pinning physical evidence AND the production manifest/solution/corridor/owner trust root
# (#11420/#11439/#11469/#11480/#11504/#11509).
PINNED_AMD06_TRUST_ROOT_SHA256 = "18334697bfa533b868ba6af7b5971484592bcffe9301e24e620b5c6850bd204f"
PINNED_PHYSICAL_EVIDENCE_SHA256: dict[str, str] = {
    "h1_calibration": "7f975c346ae9985074877be3133cf18d1098e05d331080fb78786ab54bb2ab96",
    "h2_nullspace_and_farkas": "156750eabb01ef248a40e99b93ca713fba287482d9bccf32179d3023991e9be3",
    "h3_kklt_hessian_and_obstruction": "bcb3aa79d5367de4dd7edbfa734f0c44d78a456883ce7dd5f5901a97e69c9593",
    "b8a_chambers_for_b8b": "d6acfeec44b2e798501e4b10514bd26989dbf2e9093210d596a029fbdb44e5d2",
    "b8c_c3_bbhl_control": "c60e402902717053c7496f460a06ad5a6435c72c1bbe4f40d8b8d95c0443d9f0",
}


def load_trusted_production_root(amendment_path: Path | None = None) -> dict[str, Any]:
    """Load and SHA-256-verify the frozen B8b-AMD-06 production trust-root governance amendment."""
    path = Path(amendment_path) if amendment_path is not None else (LANE_DIR / "amendment_06.json")
    if not path.is_file():
        raise FileNotFoundError(f"Missing required frozen trust-root amendment: {path}")
    raw = path.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != PINNED_AMD06_TRUST_ROOT_SHA256:
        raise ValueError(
            f"Trusted production governance amendment SHA-256 mismatch: "
            f"{actual_sha} != {PINNED_AMD06_TRUST_ROOT_SHA256}"
        )
    doc = loads_strict_json_decimal(raw.decode("utf-8"))
    if not isinstance(doc, dict) or doc.get("schema") != "wave25_B8b_amendment_06_v1":
        raise ValueError("Invalid B8b-AMD-06 governance amendment schema")
    root = doc.get("production_trust_root")
    if not isinstance(root, dict):
        raise ValueError("Missing production_trust_root in B8b-AMD-06")
    phys = root.get("physical_evidence_sha256")
    if not isinstance(phys, dict) or phys != PINNED_PHYSICAL_EVIDENCE_SHA256:
        raise ValueError("B8b-AMD-06 physical_evidence_sha256 disagrees with code-pinned constants")
    return root

REQUIRED_NON_AXION_CORRIDORS: frozenset[str] = frozenset(
    {
        "proton_decay",
        "primordial_r_and_axion_isocurvature",
        "thermal_axiverse_delta_neff",
        "bao_and_neutrino_mass",
        "short_range_gravity",
    }
)
VALID_BHSR_MODE_STATUSES: frozenset[str] = frozenset(
    {"EXCLUDED_95", "WITHIN_SCREEN", "FLAGGED_SENSITIVITY", "OPEN"}
)
REQUIRED_SCOPE_EVIDENCE_FLAGS: tuple[str, ...] = (
    "decisive_certificate",
    "fixed_saxion_potential_isolated",
    "whitened_spectator_positivity_pass",
    "saxion_decoupling_pass",
)
_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
_PLACEHOLDER_PREFIXES = ("REPLACE_WITH_", "TBD", "TODO", "UNKNOWN", "ANONYMOUS", "DUMMY", "PLACEHOLDER")
_EXACT_BHSR_GATE_CACHE: dict[str, dict[str, Any]] = {}


def _is_valid_sha256(val: Any) -> bool:
    return isinstance(val, str) and bool(_HEX64_RE.fullmatch(val)) and val != ("0" * 64)


def _is_valid_candidate_id(val: Any) -> bool:
    if not isinstance(val, str) or not val or val != val.strip():
        return False
    upper = val.upper()
    return not any(upper.startswith(p) for p in _PLACEHOLDER_PREFIXES)


def _reject_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 constant rejected: {token!r}")


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
        out[k] = v
    return out


def loads_strict_json_decimal(text: str) -> Any:
    """Strict RFC-8259 JSON parser preserving exact decimal values via Decimal (no binary64 loss)."""
    if "\x00" in text:
        raise ValueError("NUL byte rejected in strict JSON")
    return json.loads(
        text,
        parse_constant=_reject_constant,
        parse_float=Decimal,
        object_pairs_hook=_no_dup_pairs,
    )


def to_exact_fraction(val: Any, *, allow_float: bool = False) -> Fraction:
    """Strictly parse int, Fraction, Decimal, or decimal string into exact Fraction (rejects bool)."""
    if isinstance(val, bool):
        raise TypeError(f"bool is not a valid rational scalar: {val!r}")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, Decimal):
        if not val.is_finite():
            raise ValueError(f"Non-finite Decimal rejected: {val!r}")
        return Fraction(val)
    if isinstance(val, str):
        s = val.strip()
        if not s:
            raise ValueError("Empty string is not a valid rational scalar")
        d = Decimal(s)
        if not d.is_finite():
            raise ValueError(f"Non-finite decimal string rejected: {val!r}")
        return Fraction(d)
    if allow_float and isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float rejected: {val!r}")
        return Fraction(val)
    raise TypeError(f"Expected exact rational representation (int/Fraction/Decimal/str), got {type(val).__name__}")


def _normalize_exact_vector(
    vec: Any,
    *,
    expected_len: int | None = None,
    require_nonzero: bool = False,
    name: str = "vector",
) -> list[Fraction]:
    """Normalize a 1D sequence into exact Fraction entries with strict length validation (#4074/#4171)."""
    if not isinstance(vec, (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple, got {type(vec).__name__}")
    out = [to_exact_fraction(x) for x in vec]
    if expected_len is not None and len(out) != expected_len:
        raise ValueError(f"{name} length mismatch: expected {expected_len}, got {len(out)}")
    if require_nonzero and all(x == 0 for x in out):
        raise ValueError(f"{name} must be nonzero")
    return out


def _normalize_exact_matrix(
    A: Any,
    *,
    require_square: bool = True,
    require_symmetric: bool = False,
    expected_dim: int | None = None,
    allow_empty: bool = False,
    name: str = "matrix",
) -> list[list[Fraction]]:
    """Normalize a 2D matrix into exact Fraction entries with strict shape/symmetry guards (#4074/#4096/#4124/#4146/#4171)."""
    if not isinstance(A, (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple of rows, got {type(A).__name__}")
    m = len(A)
    if m == 0:
        if not allow_empty:
            raise ValueError(f"{name} must be non-empty")
        if expected_dim is not None and expected_dim != 0:
            raise ValueError(f"{name} dimension mismatch: expected {expected_dim}, got 0")
        return []
    rows: list[list[Fraction]] = []
    n_cols: int | None = None
    for i, row in enumerate(A):
        if not isinstance(row, (list, tuple)):
            raise TypeError(f"{name} row {i} must be a list or tuple")
        if n_cols is None:
            n_cols = len(row)
        elif len(row) != n_cols:
            raise ValueError(f"{name} is ragged at row {i}: expected {n_cols} cols, got {len(row)}")
        rows.append([to_exact_fraction(x) for x in row])
    assert n_cols is not None
    if require_square and m != n_cols:
        raise ValueError(f"{name} must be square, got {m}x{n_cols}")
    if expected_dim is not None:
        if m != expected_dim or (require_square and n_cols != expected_dim):
            raise ValueError(f"{name} dimension mismatch: expected {expected_dim}x{expected_dim}, got {m}x{n_cols}")
    if require_symmetric:
        if m != n_cols:
            raise ValueError(f"{name} must be square to be symmetric, got {m}x{n_cols}")
        for i in range(m):
            for j in range(i + 1, m):
                if rows[i][j] != rows[j][i]:
                    raise ValueError(f"{name} is not symmetric at ({i},{j})")
    return rows


def _check_symmetric(A: list[list[Any]], *, expected_dim: int | None = None, name: str = "matrix") -> int:
    M = _normalize_exact_matrix(A, require_square=True, require_symmetric=True, expected_dim=expected_dim, allow_empty=True, name=name)
    return len(M)


def mat_is_exact_spd(A: list[list[Any]]) -> bool:
    """Certify exact strict positive definiteness via Fraction LDL^T (zero floats/sqrt, #3511/#3573/#4074)."""
    M = _normalize_exact_matrix(A, require_square=True, require_symmetric=True, allow_empty=True, name="A")
    n = len(M)
    for k in range(n):
        d = M[k][k]
        if d <= 0:
            return False
        for i in range(k + 1, n):
            factor = M[i][k] / d
            for j in range(i, n):
                val = M[i][j] - factor * M[k][j]
                M[i][j] = val
                M[j][i] = val
    return True


def mat_is_exact_psd(A: list[list[Any]]) -> bool:
    """Certify exact positive semidefiniteness via Fraction Schur complement (handles rank-deficient PSD, #4096)."""
    M = _normalize_exact_matrix(A, require_square=True, require_symmetric=True, allow_empty=True, name="A")
    n = len(M)
    for k in range(n):
        d = M[k][k]
        if d < 0:
            return False
        if d == 0:
            for j in range(k + 1, n):
                if M[k][j] != 0:
                    return False
            continue
        for i in range(k + 1, n):
            factor = M[i][k] / d
            for j in range(i, n):
                val = M[i][j] - factor * M[k][j]
                M[i][j] = val
                M[j][i] = val
    return True


def mat_exact_inertia(A: list[list[Any]]) -> tuple[int, int, int]:
    """Compute exact (n_pos, n_zero, n_neg) inertia of symmetric Fraction matrix via exact congruence (#3767/#3829/#3873)."""
    M = _normalize_exact_matrix(A, require_square=True, require_symmetric=True, allow_empty=True, name="A")
    n = len(M)
    active = list(range(n))
    n_pos = 0
    n_zero = 0
    n_neg = 0
    while active:
        diag_piv = next((idx for idx in active if M[idx][idx] != 0), None)
        if diag_piv is not None:
            d = M[diag_piv][diag_piv]
            if d > 0:
                n_pos += 1
            else:
                n_neg += 1
            rest = [idx for idx in active if idx != diag_piv]
            for i in rest:
                fac = M[i][diag_piv] / d
                for j in rest:
                    if j >= i:
                        val = M[i][j] - fac * M[diag_piv][j]
                        M[i][j] = val
                        M[j][i] = val
            active = rest
            continue
        pair = None
        for a_i in range(len(active)):
            p = active[a_i]
            for a_j in range(a_i + 1, len(active)):
                q = active[a_j]
                if M[p][q] != 0:
                    pair = (p, q)
                    break
            if pair is not None:
                break
        if pair is None:
            n_zero += len(active)
            break
        p, q = pair
        a = M[p][q]
        n_pos += 1
        n_neg += 1
        rest = [idx for idx in active if idx != p and idx != q]
        for i in rest:
            mip, miq = M[i][p], M[i][q]
            for j in rest:
                if j >= i:
                    val = M[i][j] - (mip * M[q][j] + miq * M[p][j]) / a
                    M[i][j] = val
                    M[j][i] = val
        active = rest
    return (n_pos, n_zero, n_neg)


def _rational_solve_consistent(A: list[list[Any]], b: list[Any]) -> list[Fraction] | None:
    """Exact RREF solver over Fraction for general (possibly singular) square A z = b (#4992/#4679/#4693).

    Returns a particular solution z with exact zero residual if b lies in range(A), or None if inconsistent.
    """
    A_norm = _normalize_exact_matrix(A, require_square=True, require_symmetric=False, allow_empty=True, name="A")
    n = len(A_norm)
    b_norm = _normalize_exact_vector(b, expected_len=n, name="b")
    M = [A_norm[i][:] + [b_norm[i]] for i in range(n)]
    pivot_cols: list[tuple[int, int]] = []
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        if piv != row:
            M[row], M[piv] = M[piv], M[row]
        pv = M[row][col]
        for c in range(col, n + 1):
            M[row][c] /= pv
        for r in range(n):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                for c in range(col, n + 1):
                    M[r][c] -= fac * M[row][c]
        pivot_cols.append((row, col))
        row += 1
        if row == n:
            break
    for r in range(row, n):
        if M[r][n] != 0:
            return None
    z = [Fraction(0)] * n
    for r, col in pivot_cols:
        z[col] = M[r][n]
    for i in range(n):
        if _vec_dot(A_norm[i], z) != b_norm[i]:
            return None
    return z


def rational_solve(A: list[list[Any]], b: list[Any]) -> list[Fraction]:
    """Exact Gaussian elimination over Fraction for nonsingular square A x = b (#4124/#4171)."""
    A_norm = _normalize_exact_matrix(A, require_square=True, require_symmetric=False, allow_empty=True, name="A")
    n = len(A_norm)
    b_norm = _normalize_exact_vector(b, expected_len=n, name="b")
    M = [A_norm[i][:] + [b_norm[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix in rational_solve")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for c in range(col, n + 1):
            M[col][c] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for c in range(col, n + 1):
                    M[r][c] -= fac * M[col][c]
    return [M[i][n] for i in range(n)]


def rational_nullspace(A: list[list[Any]]) -> list[list[Fraction]]:
    """Exact RREF over Fraction returning basis vectors spanning ker(A) (each vector length n_cols, #4146)."""
    M = _normalize_exact_matrix(A, require_square=False, require_symmetric=False, allow_empty=True, name="A")
    if not M:
        return []
    m = len(M)
    n = len(M[0])
    piv_cols: list[int] = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(n)]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis: list[list[Fraction]] = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = -M[row_idx][fc]
        basis.append(vec)
    return basis


def _vec_dot(u: list[Fraction], v: list[Fraction]) -> Fraction:
    return sum((a * b for a, b in zip(u, v)), Fraction(0))


def _mat_vec(A: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [_vec_dot(row, v) for row in A]


def _mat_transpose(A: list[list[Fraction]]) -> list[list[Fraction]]:
    if not A:
        return []
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def _mat_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    Bt = _mat_transpose(B)
    return [[_vec_dot(row, col) for col in Bt] for row in A]


def _mat_add_scaled(
    A: list[list[Fraction]], B: list[list[Fraction]], scale_a: Fraction, scale_b: Fraction
) -> list[list[Fraction]]:
    n = len(A)
    return [[scale_a * A[i][j] + scale_b * B[i][j] for j in range(n)] for i in range(n)]


def rational_sqrt_upper(x: Any, bits: int = 80) -> Fraction:
    """Certified exact rational upper bound r >= sqrt(x) with r^2 >= x (zero floats)."""
    xf = to_exact_fraction(x)
    if xf < 0:
        raise ValueError("Cannot upper-bound sqrt of negative Fraction")
    if xf == 0:
        return Fraction(0)
    p, q = xf.numerator, xf.denominator
    prod = p * q
    shift = max(0, bits - (prod.bit_length() // 2) + 2)
    scaled = prod << (2 * shift)
    root = math.isqrt(scaled)
    if root * root < scaled:
        root += 1
    r = Fraction(root, q << shift)
    assert r * r >= xf
    return r


def rational_sqrt_lower(x: Any, bits: int = 80) -> Fraction:
    """Certified exact rational lower bound r <= sqrt(x) with r^2 <= x (zero floats)."""
    xf = to_exact_fraction(x)
    if xf < 0:
        raise ValueError("Cannot lower-bound sqrt of negative Fraction")
    if xf == 0:
        return Fraction(0)
    p, q = xf.numerator, xf.denominator
    prod = p * q
    shift = max(0, bits - (prod.bit_length() // 2) + 2)
    scaled = prod << (2 * shift)
    root = math.isqrt(scaled)
    r = Fraction(root, q << shift)
    assert r * r <= xf
    return r


def rational_exp_upper_exact(x: Any, n_terms: int = 10) -> Fraction:
    """Certified exact rational upper bound E^+(x) >= exp(x) for x >= 0 via Taylor + geometric tail & dyadic halving (#4193/#4256)."""
    if type(n_terms) is not int or n_terms < 1:
        raise ValueError(f"n_terms must be native int >= 1, got {n_terms!r}")
    xf = to_exact_fraction(x)
    if xf < 0:
        raise ValueError("rational_exp_upper_exact requires x >= 0")
    if xf == 0:
        return Fraction(1)
    m = 0
    xm = xf
    while xm > Fraction(1, 2):
        xm /= 2
        m += 1
    s_n = Fraction(1)
    term = Fraction(1)
    for k in range(1, n_terms + 1):
        term = term * xm / k
        s_n += term
    next_term = term * xm / (n_terms + 1)
    tail = next_term / (Fraction(1) - xm / (n_terms + 2))
    out = s_n + tail
    for _ in range(m):
        out = out * out
    return out


def exact_sum_sqrt_le(u: Any, v: Any, t: Any) -> bool:
    """Exact sqrt-free test of sqrt(u) + sqrt(v) <= t for nonnegative rationals u, v, t (#3823 + #3868).

    Enforces u >= 0, v >= 0, t >= 0 BEFORE checking r := t^2 - u - v >= 0 and r^2 >= 4*u*v.
    """
    u_f = to_exact_fraction(u)
    v_f = to_exact_fraction(v)
    t_f = to_exact_fraction(t)
    if u_f < 0 or v_f < 0 or t_f < 0:
        raise ValueError("exact_sum_sqrt_le requires nonnegative rationals u, v, t")
    r = t_f * t_f - u_f - v_f
    return bool(r >= 0 and (r * r >= 4 * u_f * v_f))


def exact_sum_sqrt_lt(u: Any, v: Any, t: Any) -> bool:
    """Strict exact sqrt-free test of sqrt(u) + sqrt(v) < t for nonnegative u, v and t > 0 (#4256)."""
    u_f = to_exact_fraction(u)
    v_f = to_exact_fraction(v)
    t_f = to_exact_fraction(t)
    if u_f < 0 or v_f < 0 or t_f <= 0:
        raise ValueError("exact_sum_sqrt_lt requires u >= 0, v >= 0, t > 0")
    r = t_f * t_f - u_f - v_f
    return bool(r > 0 and (r * r > 4 * u_f * v_f))


def certify_lmi_bound_exact(H0: list[list[Any]], M: list[list[Any]], rel_bits: int = 40) -> Fraction:
    """Certify tight exact rational c >= 0 such that -c*H0 <= M <= c*H0 via exact Fraction PSD checks (#3500/#4124/#4171)."""
    H0_f = _normalize_exact_matrix(H0, require_square=True, require_symmetric=True, allow_empty=True, name="H0")
    n = len(H0_f)
    M_f = _normalize_exact_matrix(M, require_square=True, require_symmetric=True, expected_dim=n, allow_empty=True, name="M")
    if n == 0 or all(M_f[i][j] == 0 for i in range(n) for j in range(n)):
        return Fraction(0)
    if not mat_is_exact_spd(H0_f):
        raise ValueError("H0 must be strictly positive definite for LMI certification")
    if n == 1:
        exact_c = abs(M_f[0][0] / H0_f[0][0])
        assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, exact_c, Fraction(-1)))
        assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, exact_c, Fraction(1)))
        return exact_c
    Hinv_M_cols = [rational_solve(H0_f, [M_f[i][j] for i in range(n)]) for j in range(n)]
    tr_sq = Fraction(0)
    for i in range(n):
        for j in range(n):
            tr_sq += Hinv_M_cols[j][i] * Hinv_M_cols[i][j]
    hi = rational_sqrt_upper(tr_sq, bits=40)
    assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, hi, Fraction(-1)))
    assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, hi, Fraction(1)))
    lo = Fraction(0)
    for _ in range(rel_bits):
        mid = (lo + hi) / 2
        if mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, mid, Fraction(-1))) and mat_is_exact_psd(
            _mat_add_scaled(H0_f, M_f, mid, Fraction(1))
        ):
            hi = mid
        else:
            lo = mid
    assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, hi, Fraction(-1)))
    assert mat_is_exact_psd(_mat_add_scaled(H0_f, M_f, hi, Fraction(1)))
    return hi


def certify_gram_2x2_upper(g11: Fraction, g12: Fraction, g22: Fraction, bits: int = 80) -> Fraction:
    """Certify exact rational r >= 0 such that r^2 I - [[g11, g12], [g12, g22]] >= 0 (#3582)."""
    if g11 < 0 or g22 < 0 or g11 * g22 < g12 * g12:
        raise ValueError("Invalid non-PSD 2x2 Gram matrix")
    if g11 == 0 and g22 == 0:
        return Fraction(0)
    disc = (g11 - g22) ** 2 + 4 * g12 * g12
    lam_hi = (g11 + g22 + rational_sqrt_upper(disc, bits=bits)) / 2
    r = rational_sqrt_upper(lam_hi, bits=bits)
    r2 = r * r
    assert r2 >= g11 and r2 >= g22 and (r2 - g11) * (r2 - g22) >= g12 * g12
    return r


def merge_exact_fourier_terms(
    terms: list[tuple[list[Any], Any, Any]],
) -> list[tuple[tuple[Fraction, ...], Fraction, Fraction]]:
    """Canonicalize and merge exact-equal wavevectors (folding -q into +q, dropping exact zero terms)."""
    merged_cos: dict[tuple[Fraction, ...], Fraction] = defaultdict(Fraction)
    merged_sin: dict[tuple[Fraction, ...], Fraction] = defaultdict(Fraction)
    for q_raw, c_raw, s_raw in terms:
        q = [to_exact_fraction(x) for x in q_raw]
        c = to_exact_fraction(c_raw)
        s = to_exact_fraction(s_raw)
        if all(x == 0 for x in q):
            continue
        first_nz = next(x for x in q if x != 0)
        if first_nz < 0:
            q = [-x for x in q]
            s = -s
        key = tuple(q)
        merged_cos[key] += c
        merged_sin[key] += s
    out: list[tuple[tuple[Fraction, ...], Fraction, Fraction]] = []
    for key in sorted(set(merged_cos.keys()) | set(merged_sin.keys())):
        c = merged_cos[key]
        s = merged_sin[key]
        if c != 0 or s != 0:
            out.append((key, c, s))
    return out


def certify_fourier_support_components_exact(
    terms: list[tuple[list[Any], Any, Any]],
    G_metric: list[list[Any]],
) -> dict[str, Any]:
    """Basis-independent Fourier support-graph separation in divisor coordinates (#3569/#3605/#3628)."""
    G_f = _normalize_exact_matrix(G_metric, require_square=True, require_symmetric=True, name="G_metric")
    if not mat_is_exact_spd(G_f):
        raise ValueError("Kinetic metric G_metric must be exact SPD")
    n_dim = len(G_f)
    merged = merge_exact_fourier_terms(terms)
    m = len(merged)
    if m == 0:
        return {"n_merged_terms": 0, "components": []}
    qs = [_normalize_exact_vector(list(t[0]), expected_len=n_dim, name="q") for t in merged]
    Ginv_qs = [rational_solve(G_f, q) for q in qs]

    adj: list[list[int]] = [[] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if _vec_dot(qs[i], Ginv_qs[j]) != 0:
                adj[i].append(j)
                adj[j].append(i)

    visited = [False] * m
    components: list[dict[str, Any]] = []
    n_dim = len(G_metric)
    for start in range(m):
        if visited[start]:
            continue
        stack = [start]
        visited[start] = True
        comp: list[int] = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for nb in adj[u]:
                if not visited[nb]:
                    visited[nb] = True
                    stack.append(nb)
        comp.sort()
        comp_qs = [qs[idx] for idx in comp]
        rank = n_dim - len(rational_nullspace(comp_qs))
        axis_dir = Ginv_qs[comp[0]] if rank == 1 else None
        components.append(
            {
                "term_indices": comp,
                "rank": rank,
                "isolated_1d": rank == 1,
                "axis_direction_divisor_coords": axis_dir,
            }
        )
    return {"n_merged_terms": m, "components": components}


def certify_divisor_coord_fourier_isolation_exact(
    terms: list[tuple[list[Any], Any, Any]],
    G_metric: list[list[Any]],
    v_dir: list[Any],
    delta_force: Fraction = Fraction(1, 10**6),
    delta_spectator_hess: Fraction = Fraction(1, 10**6),
    s_variation_L1: Any | None = None,
    T_forced: Any | None = None,
    u0_forced: Any = Fraction(0),
    u_budget_forced: Any | None = None,
    y0_H0_sq_forced: Any | None = None,
    ydot0_G_sq_forced: Any | None = None,
    d_tube_nonlinear: Any | None = None,
) -> dict[str, Any]:
    """100% Exact-Fraction, Divisor-Coordinate, Sqrt-Free Fixed-Saxion H4 Certificate (#4170/#4174/#4193)."""
    G_f = _normalize_exact_matrix(G_metric, require_square=True, require_symmetric=True, name="G_metric")
    n = len(G_f)
    if not mat_is_exact_spd(G_f):
        raise ValueError("G_metric must be exact SPD")
    v = _normalize_exact_vector(v_dir, expected_len=n, require_nonzero=True, name="v_dir")

    Gv = _mat_vec(G_f, v)
    g_norm = _vec_dot(v, Gv)
    assert g_norm > 0

    merged = merge_exact_fourier_terms(terms)
    for q_tup, _, _ in merged:
        if len(q_tup) != n:
            raise ValueError(f"Wavevector length mismatch: expected {n}, got {len(q_tup)}")
    G_metric = G_f
    grad0 = [Fraction(0)] * n
    H0 = [[Fraction(0)] * n for _ in range(n)]
    M_v = Fraction(0)
    lam_v = Fraction(0)

    B_perp_cols = rational_nullspace([Gv])
    assert len(B_perp_cols) == n - 1
    B_perp = _mat_transpose(B_perp_cols) if B_perp_cols else []
    B_perp_T = B_perp_cols

    force_sin: dict[Fraction, list[Fraction]] = defaultdict(lambda: [Fraction(0)] * n)
    force_cos: dict[Fraction, list[Fraction]] = defaultdict(lambda: [Fraction(0)] * n)
    spec_cos: dict[Fraction, list[list[Fraction]]] = defaultdict(lambda: [[Fraction(0)] * n for _ in range(n)])
    spec_sin: dict[Fraction, list[list[Fraction]]] = defaultdict(lambda: [[Fraction(0)] * n for _ in range(n)])

    for q_tup, c, s in merged:
        q = list(q_tup)
        qv = _vec_dot(q, v)
        for i in range(n):
            grad0[i] += s * q[i]
            for j in range(n):
                H0[i][j] += (-c) * q[i] * q[j]
        M_v += (-c) * (qv**2)
        lam_v += c * (qv**4)

        if n > 1:
            if qv == 0:
                for i in range(n):
                    force_cos[Fraction(0)][i] += (-s) * q[i]
            else:
                sign = Fraction(1) if qv > 0 else Fraction(-1)
                omega = abs(qv)
                for i in range(n):
                    force_sin[omega][i] += (c * sign) * q[i]
                    force_cos[omega][i] += (-s) * q[i]
                    for j in range(n):
                        spec_cos[omega][i][j] += (-c) * q[i] * q[j]
                        spec_sin[omega][i][j] += (-s * sign) * q[i] * q[j]

    reasons: list[str] = []
    if any(x != 0 for x in grad0):
        reasons.append("non_zero_exact_grad0")
    if not mat_is_exact_spd(H0):
        reasons.append("H0_not_exact_spd")
    if M_v <= 0:
        reasons.append("non_positive_M_v")
    if lam_v >= 0:
        reasons.append("non_negative_exact_quartic_lambda_v")

    H0_v = _mat_vec(H0, v)
    if any(_vec_dot(bcol, H0_v) != 0 for bcol in B_perp_cols):
        reasons.append("v_not_exact_generalized_eigenvector_of_H0_wrt_G")

    def _spec_covec_dot(beta: list[Fraction], gamma: list[Fraction]) -> Fraction:
        Ginv_gamma = rational_solve(G_metric, gamma)
        return _vec_dot(beta, Ginv_gamma) - (_vec_dot(beta, v) * _vec_dot(gamma, v)) / g_norm

    all_force_freqs = sorted(set(force_sin.keys()) | set(force_cos.keys()))
    r_dc = Fraction(0)
    r_pos_sum = Fraction(0)
    for freq in all_force_freqs:
        fc = force_cos.get(freq, [Fraction(0)] * n)
        if freq == 0:
            r_dc = rational_sqrt_upper(_spec_covec_dot(fc, fc))
        else:
            fs = force_sin.get(freq, [Fraction(0)] * n)
            g11 = _spec_covec_dot(fs, fs)
            g12 = _spec_covec_dot(fs, fc)
            g22 = _spec_covec_dot(fc, fc)
            r_pos_sum += certify_gram_2x2_upper(g11, g12, g22)
    R_force = r_dc + r_pos_sum

    force_gate_pass = False
    if M_v > 0 and lam_v < 0:
        df = to_exact_fraction(delta_force)
        lhs = (R_force * R_force) * g_norm * (-lam_v)
        rhs = (df * df) * (M_v**3)
        force_gate_pass = lhs <= rhs
        if not force_gate_pass:
            reasons.append("exact_sqrt_free_force_budget_exceeded")

    H_perp_0 = _mat_mul(B_perp_T, _mat_mul(H0, B_perp)) if n > 1 else []
    delta_H = Fraction(0)
    L_s_hat = Fraction(0)
    lmi_pass = True
    if n > 1 and mat_is_exact_spd(H_perp_0):
        all_spec_freqs = sorted(set(spec_cos.keys()) | set(spec_sin.keys()))
        for freq in all_spec_freqs:
            C_proj = _mat_mul(B_perp_T, _mat_mul(spec_cos[freq], B_perp))
            S_proj = _mat_mul(B_perp_T, _mat_mul(spec_sin[freq], B_perp))
            c_w = certify_lmi_bound_exact(H_perp_0, C_proj)
            s_w = certify_lmi_bound_exact(H_perp_0, S_proj)
            delta_H += 2 * c_w + s_w
            L_s_hat += freq * (c_w + s_w)
        if delta_H >= 1 or delta_H > to_exact_fraction(delta_spectator_hess):
            lmi_pass = False
            reasons.append("exact_congruence_spectator_lmi_exceeded")
    elif n > 1:
        lmi_pass = False
        reasons.append("H_perp_0_not_exact_spd")

    B_gronwall: Fraction | None = None
    forced_u_upper_exact: Fraction | None = None
    linearized_axis_response_pass = False
    nonlinear_tube_bootstrap_pass = False
    nonlinear_tube_certificate: dict[str, Any] | None = None
    finite_time_trajectory_certified = False
    if s_variation_L1 is not None and lmi_pass and delta_H < 1:
        s_var_q = to_exact_fraction(s_variation_L1)
        if s_var_q < 0:
            raise ValueError("s_variation_L1 must be non-negative")
        B_gronwall = (L_s_hat * s_var_q) / (Fraction(1) - delta_H)
    u0_q_check = to_exact_fraction(u0_forced)
    if u0_q_check < 0:
        raise ValueError("u0_forced must be non-negative")
    if d_tube_nonlinear is not None and to_exact_fraction(d_tube_nonlinear) <= 0:
        raise ValueError("d_tube_nonlinear must be strictly positive")
    finite_time_requested = (
        T_forced is not None
        or u_budget_forced is not None
        or y0_H0_sq_forced is not None
        or ydot0_G_sq_forced is not None
        or d_tube_nonlinear is not None
        or u0_q_check != 0
    )
    if finite_time_requested:
        # Finite-time spectator trajectory gate (#4170/#4174/#4193/#4478/#4959):
        # requires BOTH linearized axis-response bound AND nonlinear Fourier tube bootstrap on the same potential!
        if T_forced is None or s_variation_L1 is None or u_budget_forced is None:
            reasons.append("incomplete_finite_time_trajectory_specification")
        elif B_gronwall is None or delta_H >= 1:
            reasons.append("spectator_lmi_failed_for_finite_time_bound")
        else:
            T_q = to_exact_fraction(T_forced)
            u0_q = u0_q_check
            u_bud_q = to_exact_fraction(u_budget_forced)
            if T_q < 0 or u0_q < 0 or u_bud_q <= 0:
                raise ValueError("Require T_forced >= 0, u0_forced >= 0, u_budget_forced > 0")
            if (y0_H0_sq_forced is None) != (ydot0_G_sq_forced is None):
                raise ValueError("Provide both y0_H0_sq_forced and ydot0_G_sq_forced, or neither")
            if y0_H0_sq_forced is not None:
                y0_sq_q = to_exact_fraction(y0_H0_sq_forced)
                ydot0_sq_q = to_exact_fraction(ydot0_G_sq_forced)
                if y0_sq_q < 0 or ydot0_sq_q < 0:
                    raise ValueError("Initial squared energy components must be non-negative")
                if u0_q == 0 and (y0_sq_q > 0 or ydot0_sq_q > 0):
                    u0_q = rational_sqrt_upper(y0_sq_q + ydot0_sq_q, bits=60)
                elif y0_sq_q + ydot0_sq_q > u0_q * u0_q:
                    raise ValueError("y0_H0_sq_forced + ydot0_G_sq_forced exceeds u0_forced^2")
            else:
                # Conservative worst-case split: y0_H0^2 <= u0^2 and 2U(0) + ydot0_G^2 <= kappa_hi * u0^2 (since kappa_hi >= 1)
                y0_sq_q = u0_q * u0_q
                ydot0_sq_q = Fraction(0)

            exp_hi = rational_exp_upper_exact(B_gronwall / 2)
            forced_u_upper_exact = exp_hi * (u0_q + T_q * R_force)
            if (forced_u_upper_exact * forced_u_upper_exact) >= (Fraction(1) - delta_H) * (u_bud_q * u_bud_q):
                reasons.append("finite_time_spectator_response_budget_exceeded")
            else:
                linearized_axis_response_pass = True

            # Bind exact nonlinear Fourier tube curvature + bootstrap directly to the same merged terms (#4478)!
            if n == 1:
                nonlinear_tube_bootstrap_pass = True
            else:
                d_eval = to_exact_fraction(d_tube_nonlinear) if d_tube_nonlinear is not None else u_bud_q
                if d_eval <= 0 or d_eval > u_bud_q:
                    raise ValueError("d_tube_nonlinear must satisfy 0 < d_tube_nonlinear <= u_budget_forced")

                harmonic_terms_tube: list[tuple[Any, ...]] = []
                deriv_terms_tube: list[tuple[Any, ...]] = []
                for q_tup, c, s in merged:
                    q = list(q_tup)
                    p = [_vec_dot(bcol, q) for bcol in B_perp_cols]
                    if all(x == 0 for x in p):
                        continue
                    qv = _vec_dot(q, v)
                    if qv == 0:
                        # Exact s-independent spectator term: A = -c (cos), B = -s (signed sin)
                        harmonic_terms_tube.append((p, abs(c), -s, True))
                    else:
                        amp = rational_sqrt_upper(c * c + s * s, bits=40)
                        harmonic_terms_tube.append((p, amp, amp, False))
                        d_amp = abs(qv) * amp
                        deriv_terms_tube.append((p, d_amp, d_amp, False))

                # For exact trivial equilibrium (y0=0, ydot0=0, R_force=0 -> y(t) == 0 identically),
                # constructively find d_cert <= d_eval where kappa_lo(d_cert) > 0; otherwise test d_eval directly.
                d_cert = d_eval
                curv_res = certify_fourier_tube_curvature_bounds_exact(
                    H_perp_0,
                    d_cert,
                    harmonic_terms_tube,
                    axis_delta_H0=delta_H,
                    axis_deriv_L0=L_s_hat,
                    axis_deriv_terms=deriv_terms_tube,
                )
                if y0_sq_q == 0 and ydot0_sq_q == 0 and R_force == 0 and not curv_res["kappa_positive"]:
                    for _ in range(120):
                        d_cert = d_cert / 2
                        curv_res = certify_fourier_tube_curvature_bounds_exact(
                            H_perp_0,
                            d_cert,
                            harmonic_terms_tube,
                            axis_delta_H0=delta_H,
                            axis_deriv_L0=L_s_hat,
                            axis_deriv_terms=deriv_terms_tube,
                        )
                        if curv_res["kappa_positive"]:
                            break

                if not curv_res["kappa_positive"]:
                    nonlinear_tube_certificate = {
                        "d_radius_evaluated": d_cert,
                        "curvature": curv_res,
                        "bootstrap": None,
                        "passed": False,
                    }
                    reasons.append("nonlinear_spectator_tube_curvature_nonpositive")
                else:
                    kappa_hi = Fraction(1) + delta_H + curv_res["curvature_tube_change_exact"]
                    boot_res = certify_nonlinear_spectator_tube_bootstrap_exact(
                        d_radius=d_cert,
                        kappa_lo=curv_res["kappa_lo_exact"],
                        L_tube=curv_res["L_tube_exact"],
                        s_variation_L1=s_var_q,
                        T_duration=T_q,
                        R_force_sq_upper=R_force * R_force,
                        y0_H0_sq=y0_sq_q,
                        ydot0_G_sq=ydot0_sq_q,
                        kappa_hi=kappa_hi,
                    )
                    nonlinear_tube_certificate = {
                        "d_radius_evaluated": d_cert,
                        "curvature": curv_res,
                        "bootstrap": boot_res,
                        "passed": bool(boot_res["no_exit_certified"]),
                    }
                    if boot_res["no_exit_certified"]:
                        nonlinear_tube_bootstrap_pass = True
                    else:
                        reasons.append("nonlinear_spectator_tube_bootstrap_failed")

            finite_time_trajectory_certified = bool(linearized_axis_response_pass and nonlinear_tube_bootstrap_pass)
    elif R_force > 0:
        # Nonzero normal force actively drives spectators off-axis (#4951/#5313): cannot certify decisive
        # isolation without finite-time linearized + nonlinear tube trajectory bounds!
        reasons.append("nonzero_normal_force_requires_finite_time_tube_certificate")

    isolated = len(reasons) == 0
    decisive_ok = bool(isolated and (R_force == 0 or finite_time_trajectory_certified))
    return {
        "decisive_certificate": decisive_ok,
        "requires_finite_time_certificate": bool(R_force > 0),
        "exact_fraction_zero_sqrt": True,
        "g_norm": g_norm,
        "M_v_exact": M_v,
        "lambda_v_exact": lam_v,
        "R_force_exact_upper": R_force,
        "force_gate_pass": force_gate_pass,
        "delta_H_lmi_exact": delta_H,
        "L_s_hat_gronwall_exact": L_s_hat,
        "lmi_positivity_pass": lmi_pass,
        "B_gronwall_exact": B_gronwall,
        "forced_u_upper_exact": forced_u_upper_exact,
        "linearized_axis_response_pass": linearized_axis_response_pass,
        "nonlinear_tube_bootstrap_pass": nonlinear_tube_bootstrap_pass,
        "nonlinear_tube_certificate": nonlinear_tube_certificate,
        "finite_time_trajectory_certified": finite_time_trajectory_certified,
        "fixed_saxion_potential_isolated": isolated,
        "failure_reasons": reasons,
    }


def certify_quartic_interval_enclosure_exact(
    terms_with_rel_radius: list[tuple[Any, Any, Any]],
) -> dict[str, Any]:
    """Exact interval enclosure on V_xxxx = sum c_k k^4 with independent relative radius r_k (#3562)."""
    center = Fraction(0)
    half_width = Fraction(0)
    for k_raw, c_raw, r_raw in terms_with_rel_radius:
        k = to_exact_fraction(k_raw)
        c = to_exact_fraction(c_raw)
        r = to_exact_fraction(r_raw)
        if r < 0:
            raise ValueError("Relative radius must be non-negative")
        term = c * (k**4)
        center += term
        half_width += abs(term) * r
    lo = center - half_width
    hi = center + half_width
    if hi < 0:
        sign_cert = "CERTIFIED_ATTRACTIVE_NEGATIVE"
    elif lo > 0:
        sign_cert = "CERTIFIED_REPULSIVE_POSITIVE"
    else:
        sign_cert = "OPEN_SPANS_ZERO"
    return {
        "V_xxxx_center": center,
        "V_xxxx_half_width": half_width,
        "V_xxxx_lo": lo,
        "V_xxxx_hi": hi,
        "quartic_sign_status": sign_cert,
    }


def certify_divisor_coord_saxion_exact(
    G_s: list[list[Any]],
    H_s: list[list[Any]],
    C_vec: list[Any],
    g_prime_vec: list[Any],
    m_ax_sq: Any,
    lambda_frozen: Any,
    A_drive: Any = Fraction(1),
    T_duration: Any | None = None,
    rho_lower: Any | None = None,
    tol_rel_shift: Any = Fraction(5, 100),
    tol_disp: Any = Fraction(1, 10),
    tol_ft_amp: Any = Fraction(1, 10),
) -> dict[str, Any]:
    """100% Exact-Fraction, Divisor-Coordinate, Sqrt-Free Steady & Finite-Time Saxion Certificate (#4074/#4171)."""
    G_s = _normalize_exact_matrix(G_s, require_square=True, require_symmetric=True, name="G_s")
    n = len(G_s)
    H_s = _normalize_exact_matrix(H_s, require_square=True, require_symmetric=True, expected_dim=n, name="H_s")
    if not mat_is_exact_spd(G_s):
        raise ValueError("G_s must be exact SPD")
    if not mat_is_exact_spd(H_s):
        raise ValueError("H_s must be exact SPD")
    m2 = to_exact_fraction(m_ax_sq)
    lam = to_exact_fraction(lambda_frozen)
    A = to_exact_fraction(A_drive)
    tol_rs = to_exact_fraction(tol_rel_shift)
    tol_d = to_exact_fraction(tol_disp)
    tol_ft = to_exact_fraction(tol_ft_amp)
    if m2 <= 0:
        raise ValueError("m_ax_sq must be positive")
    if lam >= 0:
        raise ValueError("lambda_frozen must be negative")

    C = _normalize_exact_vector(C_vec, expected_len=n, name="C_vec")
    gp = _normalize_exact_vector(g_prime_vec, expected_len=n, name="g_prime_vec")
    b0 = [m2 * gp[i] - C[i] for i in range(n)]
    b2m = [m2 * gp[i] + C[i] for i in range(n)]
    A2_4 = (A * A) / 4
    A4_16 = A2_4 * A2_4

    z0 = rational_solve(H_s, b0)
    delta_lam_0 = -2 * _vec_dot(b0, z0)
    z0_Gs_sq = _vec_dot(z0, _mat_vec(G_s, z0))
    static_eq_disp_sq = A4_16 * z0_Gs_sq

    D = _mat_add_scaled(H_s, G_s, Fraction(1), -4 * m2)
    N_cols = rational_nullspace(D)
    resonant_hit = any(_vec_dot(ncol, b2m) != 0 for ncol in N_cols)

    z2m: list[Fraction] | None = None
    z2m_Gs_sq: Fraction | None = None
    signed_2m_contraction: Fraction | None = None
    delta_lam_total: Fraction | None = None
    if not resonant_hit:
        k = len(N_cols)
        if k == 0:
            z2m = rational_solve(D, b2m)
        else:
            Gs_N = [_mat_vec(G_s, ncol) for ncol in N_cols]
            KKT = [[Fraction(0)] * (n + k) for _ in range(n + k)]
            for i in range(n):
                for j in range(n):
                    KKT[i][j] = D[i][j]
                for a in range(k):
                    KKT[i][n + a] = Gs_N[a][i]
                    KKT[n + a][i] = Gs_N[a][i]
            rhs = b2m + [Fraction(0)] * k
            sol = rational_solve(KKT, rhs)
            z2m = sol[:n]
            assert _mat_vec(D, z2m) == b2m
            assert all(_vec_dot(Gs_N[a], z2m) == 0 for a in range(k))
        z2m_Gs_sq = _vec_dot(z2m, _mat_vec(G_s, z2m))
        signed_2m_contraction = -_vec_dot(b2m, z2m)
        delta_lam_total = delta_lam_0 + signed_2m_contraction

    tol_shift_ok = abs(delta_lam_0) <= tol_rs * abs(lam)
    steady_pass = bool(
        (not resonant_hit)
        and tol_shift_ok
        and (delta_lam_total is not None and abs(delta_lam_total) <= tol_rs * abs(lam))
        and (static_eq_disp_sq <= tol_d * tol_d)
        and (z2m_Gs_sq is not None and A4_16 * z2m_Gs_sq <= tol_d * tol_d)
    )

    ft_sep_pass: bool | None = None
    ft_joint_pass: bool | None = None
    ft_pass: bool | None = None
    ft_stat_sq_exact: Fraction | None = None
    ft_dyn_sq_exact: Fraction | None = None
    ft_joint_u_sq_exact: Fraction | None = None
    ft_joint_v_sq_exact: Fraction | None = None
    if T_duration is not None:
        T = to_exact_fraction(T_duration)
        if T < 0:
            raise ValueError("T_duration must be non-negative")
        rho = Fraction(0) if rho_lower is None else to_exact_fraction(rho_lower)
        if rho < 0:
            raise ValueError("rho_lower must be non-negative")
        if rho > 0:
            if not mat_is_exact_psd(_mat_add_scaled(H_s, G_s, Fraction(1), -(rho * rho))):
                raise ValueError("Certified H_s >= rho^2 G_s failed for supplied rho_lower")
        omega_lo = rational_sqrt_lower(4 * m2, bits=60)

        b0_Ginv_sq = _vec_dot(b0, rational_solve(G_s, b0))
        b2m_Ginv_sq = _vec_dot(b2m, rational_solve(G_s, b2m))

        stat_fac = (T * T) / 2 if rho == 0 else min((T * T) / 2, T / rho)
        ft_stat_sq_exact = min(A4_16 * (stat_fac * stat_fac) * b0_Ginv_sq, 4 * A4_16 * z0_Gs_sq)

        dyn_fac = min((T * T) / 2, T / (rho + omega_lo))
        dyn_duhamel_sq = A4_16 * (dyn_fac * dyn_fac) * b2m_Ginv_sq
        ft_dyn_sq_exact = min(dyn_duhamel_sq, 4 * A4_16 * z2m_Gs_sq) if z2m_Gs_sq is not None else dyn_duhamel_sq

        ft_sep_pass = exact_sum_sqrt_le(ft_stat_sq_exact, ft_dyn_sq_exact, tol_ft)

        bdiff = [b0[i] - b2m[i] for i in range(n)]
        bdiff_Ginv_sq = _vec_dot(bdiff, rational_solve(G_s, bdiff))
        ft_joint_u_sq_exact = A4_16 * (((T * T) / 2) ** 2) * bdiff_Ginv_sq
        ft_joint_v_sq_exact = A4_16 * (((4 * m2 * (T**4)) / 24) ** 2) * b2m_Ginv_sq
        ft_joint_pass = exact_sum_sqrt_le(ft_joint_u_sq_exact, ft_joint_v_sq_exact, tol_ft)

        ft_pass = bool(tol_shift_ok and (ft_sep_pass or ft_joint_pass))

    return {
        "exact_fraction_zero_sqrt": True,
        "b0": b0,
        "b2m": b2m,
        "delta_lambda_0_static": delta_lam_0,
        "static_equilibrium_disp_Gs_sq": static_eq_disp_sq,
        "resonant_contact_hit": resonant_hit,
        "z2m_exact": z2m,
        "z2m_Gs_sq": z2m_Gs_sq,
        "signed_2m_contraction": signed_2m_contraction,
        "delta_lambda_total": delta_lam_total,
        "steady_state_decoupling_pass": steady_pass,
        "ft_stat_sq_exact": ft_stat_sq_exact,
        "ft_dyn_sq_exact": ft_dyn_sq_exact,
        "ft_joint_u_sq_exact": ft_joint_u_sq_exact,
        "ft_joint_v_sq_exact": ft_joint_v_sq_exact,
        "finite_time_separate_pass": ft_sep_pass,
        "finite_time_joint_short_time_pass": ft_joint_pass,
        "finite_time_decoupling_pass": ft_pass,
    }


def certify_eigenpair_residual_and_drift_exact(
    H: list[list[Any]],
    G: list[list[Any]],
    v_approx: list[Any],
    mu_approx: Any,
    delta_gap: Any,
    wavevectors: list[list[Any]],
) -> dict[str, Any]:
    """Certify isolated generalized eigenpair residual & frequency-drift bounds without Cholesky/sqrt (#3767/#3785/#4074/#4171)."""
    H = _normalize_exact_matrix(H, require_square=True, require_symmetric=True, name="H")
    n = len(H)
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, expected_dim=n, name="G")
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    mu = to_exact_fraction(mu_approx)
    delta = to_exact_fraction(delta_gap)
    if delta <= 0:
        raise ValueError("delta_gap must be strictly positive")

    _, z_lo, neg_lo = mat_exact_inertia(_mat_add_scaled(H, G, Fraction(1), -(mu - delta)))
    _, z_hi, neg_hi = mat_exact_inertia(_mat_add_scaled(H, G, Fraction(1), -(mu + delta)))
    unique_isolated_in_band = (z_lo == 0) and (z_hi == 0) and (neg_hi - neg_lo == 1)

    Gv = _mat_vec(G, v)
    Hv = _mat_vec(H, v)
    g_norm = _vec_dot(v, Gv)
    r = [Hv[i] - mu * Gv[i] for i in range(n)]
    r_Ginv_r = _vec_dot(r, rational_solve(G, r))
    eta_sq = r_Ginv_r / g_norm

    certified = bool(unique_isolated_in_band and (eta_sq < delta * delta))
    delta_sq = delta * delta
    vec_err_G_sq_upper = (2 * g_norm * eta_sq) / delta_sq if certified else None
    freq_drift_sq_uppers: list[Fraction] | None = None
    freq_drift_uppers: list[Fraction] | None = None
    q_norms = [_normalize_exact_vector(q_raw, expected_len=n, name="wavevector") for q_raw in wavevectors]
    if certified:
        freq_drift_sq_uppers = []
        freq_drift_uppers = []
        for q in q_norms:
            q_Ginv_q = _vec_dot(q, rational_solve(G, q))
            d_sq = (2 * g_norm * q_Ginv_q * eta_sq) / delta_sq
            freq_drift_sq_uppers.append(d_sq)
            freq_drift_uppers.append(rational_sqrt_upper(d_sq, bits=60))

    return {
        "unique_isolated_in_band": unique_isolated_in_band,
        "eta_sq_exact": eta_sq,
        "delta_gap_sq_exact": delta_sq,
        "eigenpair_gap_certified": certified,
        "eigenvector_err_G_sq_upper": vec_err_G_sq_upper,
        "freq_drift_sq_uppers": freq_drift_sq_uppers,
        "freq_drift_uppers": freq_drift_uppers,
    }


def certify_growing_drive_divisor_coord_exact(
    G_s: list[list[Any]],
    H_s: list[list[Any]],
    b_covec: list[Any],
    rho_lower: Any,
    I_int: Any,
    tol_amp: Any = Fraction(1, 10),
) -> dict[str, Any]:
    """100% Exact-Fraction, Sqrt-Free Divisor-Coordinate Growing-Drive Saxion Bound (#3328 + #3750)."""
    G_s = _normalize_exact_matrix(G_s, require_square=True, require_symmetric=True, name="G_s")
    n = len(G_s)
    H_s = _normalize_exact_matrix(H_s, require_square=True, require_symmetric=True, expected_dim=n, name="H_s")
    if not mat_is_exact_spd(G_s):
        raise ValueError("G_s must be exact SPD")
    rho = to_exact_fraction(rho_lower)
    I_val = to_exact_fraction(I_int)
    tol = to_exact_fraction(tol_amp)
    if rho <= 0 or I_val < 0 or tol < 0:
        raise ValueError("Require rho > 0, I_int >= 0, tol_amp >= 0")
    if not mat_is_exact_psd(_mat_add_scaled(H_s, G_s, Fraction(1), -(rho * rho))):
        raise ValueError("Certified H_s >= rho^2 G_s failed for supplied rho_lower")
    b = _normalize_exact_vector(b_covec, expected_len=n, name="b_covec")
    b_Ginv_b = _vec_dot(b, rational_solve(G_s, b))
    amp_sq_upper = (I_val * I_val * b_Ginv_b) / (rho * rho)
    return {
        "exact_fraction_zero_sqrt": True,
        "amp_Gs_sq_upper": amp_sq_upper,
        "tol_amp_sq": tol * tol,
        "growing_drive_pass": bool(amp_sq_upper <= tol * tol),
    }


def certify_force_projection_leakage_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    beta_covec: list[Any],
    eta_sq: Any,
    delta_gap_sq: Any,
) -> dict[str, Any]:
    """Exact squared nominal spectator projection & eigenvector-drift force leakage (#3834 + #3851)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    beta = _normalize_exact_vector(beta_covec, expected_len=n, name="beta_covec")
    eta2 = to_exact_fraction(eta_sq)
    d2 = to_exact_fraction(delta_gap_sq)
    if eta2 < 0 or d2 <= 0:
        raise ValueError("Require eta_sq >= 0 and delta_gap_sq > 0")
    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    beta_Ginv_beta = _vec_dot(beta, rational_solve(G, beta))
    bv = _vec_dot(beta, v)
    nominal_proj_sq = beta_Ginv_beta - (bv * bv) / g_norm
    leakage_sq = (eta2 * beta_Ginv_beta) / d2
    return {
        "exact_fraction_zero_sqrt": True,
        "nominal_spectator_proj_sq": nominal_proj_sq,
        "drift_leakage_sq": leakage_sq,
        "full_covec_norm_sq": beta_Ginv_beta,
    }


def certify_spectator_floor_lmi_exact(
    G: list[list[Any]],
    H0: list[list[Any]],
    v_approx: list[Any],
    h_floor: Any,
    ell_slack: Any,
    eta_sq: Any,
    delta_gap_sq: Any,
) -> dict[str, Any]:
    """Certify true spectator floor h_{min,perp} = h - ell*(eta^2/delta^2) > 0 via H0 - h*G + ell*A_v >= 0 (#3887)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    H0 = _normalize_exact_matrix(H0, require_square=True, require_symmetric=True, expected_dim=n, name="H0")
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    h = to_exact_fraction(h_floor)
    ell = to_exact_fraction(ell_slack)
    eta2 = to_exact_fraction(eta_sq)
    d2 = to_exact_fraction(delta_gap_sq)
    if ell < 0 or eta2 < 0 or d2 <= 0:
        raise ValueError("Invalid parameter signs in spectator floor LMI")
    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    M = [[H0[i][j] - h * G[i][j] + ell * (Gv[i] * Gv[j]) / g_norm for j in range(n)] for i in range(n)]
    lmi_ok = mat_is_exact_psd(M)
    h_min_perp = h - (ell * eta2) / d2
    certified = bool(lmi_ok and h_min_perp > 0)
    return {
        "exact_fraction_zero_sqrt": True,
        "lmi_psd": lmi_ok,
        "h_min_perp_exact": h_min_perp if certified else None,
        "spectator_floor_certified": certified,
    }


def certify_rank_one_slack_hessian_leakage_exact(
    G: list[list[Any]],
    H0: list[list[Any]],
    C_harmonic: list[list[Any]],
    v_approx: list[Any],
    h_min: Any,
    c_slack: Any,
    kappa_slack: Any,
    eta_sq: Any,
    delta_gap_sq: Any,
    *,
    ell_floor_slack: Any | None = None,
    lightest_mode_spectator_floor: bool = False,
    mu_approx: Any | None = None,
    delta_gap: Any | None = None,
) -> dict[str, Any]:
    """Exact quadratic-in-angle Hessian leakage bound via rank-one axial slack A_v (#3856 + #3869 + #3887 + #3907)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    H0 = _normalize_exact_matrix(H0, require_square=True, require_symmetric=True, expected_dim=n, name="H0")
    C_harmonic = _normalize_exact_matrix(C_harmonic, require_square=True, require_symmetric=True, expected_dim=n, name="C_harmonic")
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    hm_in = to_exact_fraction(h_min)
    c = to_exact_fraction(c_slack)
    kap = to_exact_fraction(kappa_slack)
    eta2 = to_exact_fraction(eta_sq)
    d2 = to_exact_fraction(delta_gap_sq)
    if hm_in <= 0 or c < 0 or kap < 0 or eta2 < 0 or d2 <= 0:
        raise ValueError("Invalid parameter signs in rank-one slack Hessian leakage certificate")

    if ell_floor_slack is not None:
        # General #3887 spectator-floor LMI H0 - h*G + ell*A_v >= 0 -> h_min_perp = h - ell*(eta^2/delta^2) > 0
        fl = certify_spectator_floor_lmi_exact(G, H0, v, hm_in, ell_floor_slack, eta2, d2)
        if not fl["spectator_floor_certified"]:
            raise ValueError("Spectator floor LMI H0 - h*G + ell*A_v >= 0 failed (#3887)")
        hm_eff = fl["h_min_perp_exact"]
        floor_mode = "general_lmi_3887"
    elif lightest_mode_spectator_floor:
        if mu_approx is None or delta_gap is None:
            raise ValueError("mu_approx and delta_gap required for lightest_mode_spectator_floor (#3869)")
        if not mat_is_exact_spd(H0):
            raise ValueError("H0 must be exact SPD for lightest_mode_spectator_floor (#3907 blocks tachyonic lambda_1 <= 0)")
        mu = to_exact_fraction(mu_approx)
        dg = to_exact_fraction(delta_gap)
        if dg <= 0 or dg * dg != d2 or eta2 >= d2:
            raise ValueError("Invalid (delta_gap, eta_sq) for lightest-mode certification")
        _, z_lo, neg_lo = mat_exact_inertia(_mat_add_scaled(H0, G, Fraction(1), -(mu - dg)))
        _, z_hi, neg_hi = mat_exact_inertia(_mat_add_scaled(H0, G, Fraction(1), -(mu + dg)))
        if not (z_lo == 0 and neg_lo == 0 and z_hi == 0 and neg_hi == 1):
            raise ValueError("Target mode not certified as unique lightest eigenvalue in (mu-delta, mu+delta)")
        _, _, neg_hm = mat_exact_inertia(_mat_add_scaled(H0, G, Fraction(1), -hm_in))
        if neg_hm != 1:
            raise ValueError(f"Expected n_neg(H0 - h_min_perp*G) == 1 for spectator floor, got {neg_hm}")
        hm_eff = hm_in
        floor_mode = "lightest_inertia_3869"
    else:
        if not mat_is_exact_psd(_mat_add_scaled(H0, G, Fraction(1), -hm_in)):
            raise ValueError("H0 >= h_min * G certification failed")
        hm_eff = hm_in
        floor_mode = "full_space_3856"

    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    M_bound = [[c * H0[i][j] + kap * (Gv[i] * Gv[j]) / g_norm for j in range(n)] for i in range(n)]
    upper_ok = mat_is_exact_psd(_mat_add_scaled(M_bound, C_harmonic, Fraction(1), Fraction(-1)))
    lower_ok = mat_is_exact_psd(_mat_add_scaled(M_bound, C_harmonic, Fraction(1), Fraction(1)))
    lmi_certified = bool(upper_ok and lower_ok)
    rel_bound = (c + (kap * eta2) / (d2 * hm_eff)) if lmi_certified else None
    return {
        "exact_fraction_zero_sqrt": True,
        "floor_mode": floor_mode,
        "effective_h_min_perp": hm_eff,
        "lmi_certified": lmi_certified,
        "relative_true_spectator_curvature_bound": rel_bound,
    }


def certify_approx_plane_spectator_floor_exact(
    G: list[list[Any]],
    H0: list[list[Any]],
    v_approx: list[Any],
    mu_approx: Any,
    lam1_lo: Any,
    h_exact_plane: Any,
) -> dict[str, Any]:
    """Certify exact-plane spectator floor h on w^perp_G AND reduced floor h-(h-lam1_lo)*s^2 on v^perp_G (#3895/#3907/#3908)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    H0 = _normalize_exact_matrix(H0, require_square=True, require_symmetric=True, expected_dim=n, name="H0")
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    if not mat_is_exact_spd(H0):
        raise ValueError("H0 must be exact SPD (#3907)")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    mu = to_exact_fraction(mu_approx)
    l1_lo = to_exact_fraction(lam1_lo)
    h = to_exact_fraction(h_exact_plane)
    if l1_lo <= 0 or h <= mu or h < l1_lo:
        raise ValueError("Require 0 < lam1_lo <= h and mu < h")
    if not mat_is_exact_psd(_mat_add_scaled(H0, G, Fraction(1), -l1_lo)):
        raise ValueError("H0 >= lam1_lo * G certification failed")
    _, _, neg_h = mat_exact_inertia(_mat_add_scaled(H0, G, Fraction(1), -h))
    if neg_h != 1:
        raise ValueError(f"Expected exactly 1 eigenvalue < h on exact spectator plane, got {neg_h}")

    Gv = _mat_vec(G, v)
    Hv = _mat_vec(H0, v)
    g_norm = _vec_dot(v, Gv)
    if g_norm <= 0:
        raise ValueError("v_approx must be nonzero")
    r = [Hv[i] - mu * Gv[i] for i in range(n)]
    eta_sq = _vec_dot(r, rational_solve(G, r)) / g_norm
    gap = h - mu
    sin_sq_upper = eta_sq / (gap * gap)
    if sin_sq_upper >= 1:
        raise ValueError("Residual too large to certify angle sin^2(theta) < 1")
    h_approx_plane = h - (h - l1_lo) * sin_sq_upper
    return {
        "exact_fraction_zero_sqrt": True,
        "exact_plane_floor": h,
        "lam1_lo_certified": l1_lo,
        "eta_sq_exact": eta_sq,
        "sin_sq_upper_exact": sin_sq_upper,
        "approx_plane_floor_exact": h_approx_plane,
        "approx_plane_positive": bool(h_approx_plane > 0),
    }


def certify_directional_frequency_drift_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    q_covec: list[Any],
    sin_upper: Any,
    cos_lower: Any,
    budget_d: Any | None = None,
) -> dict[str, Any]:
    """Sqrt-free directional frequency drift |q^T(w-v)| <= sqrt(g q_perp^T G^-1 q_perp s^2) + |q^T v| s^2/(1+c_lo) (#3905)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    q = _normalize_exact_vector(q_covec, expected_len=n, name="q_covec")
    s = to_exact_fraction(sin_upper)
    c_lo = to_exact_fraction(cos_lower)
    if s < 0 or s >= 1 or c_lo < 0 or c_lo * c_lo > Fraction(1) - s * s:
        raise ValueError("Invalid (sin_upper, cos_lower): require 0 <= s < 1, c_lo >= 0, c_lo^2 <= 1 - s^2")
    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    if g_norm <= 0:
        raise ValueError("v_approx must be nonzero")
    qv = _vec_dot(q, v)
    alpha = qv / g_norm
    q_perp = [q[i] - alpha * Gv[i] for i in range(n)]
    qp_Ginv_qp = _vec_dot(q_perp, rational_solve(G, q_perp))
    b_long = abs(qv) * (s * s) / (Fraction(1) + c_lo)
    b_trans_sq = g_norm * qp_Ginv_qp * (s * s)
    b_trans_upper = rational_sqrt_upper(b_trans_sq, bits=60)

    budget_pass: bool | None = None
    if budget_d is not None:
        d = to_exact_fraction(budget_d)
        if d < 0:
            raise ValueError("budget_d must be non-negative")
        rem = d - b_long
        budget_pass = bool(rem >= 0 and rem * rem >= b_trans_sq)
    return {
        "exact_fraction_zero_sqrt": True,
        "longitudinal_bound_exact": b_long,
        "transverse_bound_sq_exact": b_trans_sq,
        "transverse_bound_upper": b_trans_upper,
        "total_drift_upper": b_long + b_trans_upper,
        "budget_pass": budget_pass,
    }


def certify_angle_cone_anchor_upper_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    q_anchor: list[Any],
    sin_upper: Any,
    anchor_freq_upper: Any | None = None,
) -> dict[str, Any]:
    """Exact angle-cone check for max_{sin theta <= s} |q_*^T w| (#4089/#4110)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    q_star = _normalize_exact_vector(q_anchor, expected_len=n, name="q_anchor")
    s = to_exact_fraction(sin_upper)
    if s < 0 or s > 1:
        raise ValueError("Require 0 <= sin_upper <= 1")

    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    A = abs(_vec_dot(q_star, v))
    A2 = A * A
    total_sq = g_norm * _vec_dot(q_star, rational_solve(G, q_star))
    B2 = total_sq - A2
    if B2 < 0:
        B2 = Fraction(0)
    s2 = s * s
    interior_max = B2 <= s2 * total_sq

    if interior_max:
        derived_upper = rational_sqrt_upper(total_sq, bits=60)
    else:
        derived_upper = rational_sqrt_upper(A2 * (Fraction(1) - s2), bits=60) + rational_sqrt_upper(B2 * s2, bits=60)

    certified: bool | None = None
    if anchor_freq_upper is not None:
        w_hi = to_exact_fraction(anchor_freq_upper)
        if w_hi < 0:
            raise ValueError("anchor_freq_upper must be non-negative")
        if interior_max:
            certified = bool(w_hi * w_hi >= total_sq)
        else:
            certified = exact_sum_sqrt_le(A2 * (Fraction(1) - s2), B2 * s2, w_hi)
    return {
        "exact_fraction_zero_sqrt": True,
        "A_exact": A,
        "B_sq_exact": B2,
        "interior_maximizer": interior_max,
        "derived_anchor_upper_rational": derived_upper,
        "anchor_upper_certified": certified,
    }


def certify_angle_cone_dc_lower_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    q_covec: list[Any],
    sin_upper: Any,
    d_lower: Any,
) -> dict[str, Any]:
    """Exact sqrt-free angle-cone lower bound |q^T w| >= d > 0 via R = A^2(1-s^2)-d^2-B^2 s^2 >= 0 & R^2 >= 4 d^2 B^2 s^2 (#4131)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    q = _normalize_exact_vector(q_covec, expected_len=n, name="q_covec")
    s = to_exact_fraction(sin_upper)
    d = to_exact_fraction(d_lower)
    if s < 0 or s > 1 or d <= 0:
        raise ValueError("Require 0 <= sin_upper <= 1 and d_lower > 0")

    Gv = _mat_vec(G, v)
    g_norm = _vec_dot(v, Gv)
    A = abs(_vec_dot(q, v))
    A2 = A * A
    total_sq = g_norm * _vec_dot(q, rational_solve(G, q))
    B2 = max(Fraction(0), total_sq - A2)
    s2 = s * s
    d2 = d * d
    R = A2 * (Fraction(1) - s2) - d2 - B2 * s2
    certified = bool(R >= 0 and R * R >= 4 * d2 * B2 * s2)
    return {
        "exact_fraction_zero_sqrt": True,
        "A_exact": A,
        "B_sq_exact": B2,
        "R_exact": R,
        "dc_lower_bound_certified": certified,
    }


def certify_folded_real_harmonic_gap_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    q1: list[Any],
    q2: list[Any],
    sin_upper: Any,
    d_lower: Any,
) -> dict[str, Any]:
    """Certify folded real harmonic gap ||q1^T w| - |q2^T w|| >= d_lower on the angle cone via both q1-q2 and q1+q2 (#4145)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    q1_f = _normalize_exact_vector(q1, expected_len=n, name="q1")
    q2_f = _normalize_exact_vector(q2, expected_len=n, name="q2")
    q_diff = [q1_f[i] - q2_f[i] for i in range(n)]
    q_sum = [q1_f[i] + q2_f[i] for i in range(n)]
    c_diff = certify_angle_cone_dc_lower_exact(G, v_approx, q_diff, sin_upper, d_lower)
    c_sum = certify_angle_cone_dc_lower_exact(G, v_approx, q_sum, sin_upper, d_lower)
    return {
        "exact_fraction_zero_sqrt": True,
        "diff_gap_certified": c_diff["dc_lower_bound_certified"],
        "sum_gap_certified": c_sum["dc_lower_bound_certified"],
        "folded_gap_certified": bool(c_diff["dc_lower_bound_certified"] and c_sum["dc_lower_bound_certified"]),
    }


def fold_real_harmonic_sign(
    q_covec: list[Any], C_coeff: Any, S_coeff: Any, sign_sigma: int
) -> tuple[list[Fraction], Fraction, Fraction]:
    """Fixed-sign real harmonic folding (q, C, S) -> (sigma*q, C, sigma*S) valid across q^T w = 0 (#4160)."""
    if sign_sigma not in (-1, 1) or type(sign_sigma) is not int:
        raise ValueError(f"sign_sigma must be native int +1 or -1, got {sign_sigma!r}")
    q_f = _normalize_exact_vector(q_covec, name="q_covec")
    C_f = to_exact_fraction(C_coeff)
    S_f = to_exact_fraction(S_coeff)
    return ([sign_sigma * x for x in q_f], C_f, sign_sigma * S_f)


def certify_relative_phase_bucket_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    bucket_terms: list[tuple[list[Any], Any]],
    q_anchor: list[Any],
    L_max: Any,
    sin_upper: Any,
    cos_lower: Any,
    anchor_freq_upper: Any | None = None,
) -> dict[str, Any]:
    """Relative phase grouping for bucket norm, variation, & Hessian derivative with checked angle-cone anchor (#3915/#3925/#4089/#4110)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    q_star = _normalize_exact_vector(q_anchor, expected_len=n, name="q_anchor")
    L = to_exact_fraction(L_max)
    if L < 0:
        raise ValueError("Require L_max >= 0")

    # Certify or derive anchor_freq_upper on the angle cone (#4089/#4110) — never accept an unchecked lower value!
    cone_anchor = certify_angle_cone_anchor_upper_exact(G, v, q_star, sin_upper, anchor_freq_upper)
    if anchor_freq_upper is None:
        w_star_hi = cone_anchor["derived_anchor_upper_rational"]
    else:
        if cone_anchor["anchor_upper_certified"] is not True:
            raise ValueError(
                f"Supplied anchor_freq_upper={anchor_freq_upper!r} fails exact angle-cone upper bound (#4089/#4110)"
            )
        w_star_hi = to_exact_fraction(anchor_freq_upper)

    B_sum = Fraction(0)
    E_phase = Fraction(0)
    sum_Bj_dj = Fraction(0)
    term_drifts: list[Fraction] = []
    for q_raw, B_raw in bucket_terms:
        qj = _normalize_exact_vector(q_raw, expected_len=n, name="bucket_q")
        Bj = to_exact_fraction(B_raw)
        B_sum += Bj
        dq = [qj[i] - q_star[i] for i in range(n)]
        drift_info = certify_directional_frequency_drift_exact(G, v, dq, sin_upper, cos_lower)
        dj = abs(_vec_dot(dq, v)) + drift_info["total_drift_upper"]
        term_drifts.append(dj)
        E_phase += abs(Bj) * min(Fraction(2), L * dj)
        sum_Bj_dj += abs(Bj) * dj

    abs_B = abs(B_sum)
    bucket_norm_upper = abs_B + E_phase
    variation_upper = min(Fraction(2), L * w_star_hi) * abs_B + E_phase
    derivative_upper = w_star_hi * bucket_norm_upper + sum_Bj_dj
    return {
        "exact_fraction_zero_sqrt": True,
        "certified_anchor_freq_upper": w_star_hi,
        "B_sum_exact": B_sum,
        "term_relative_freq_uppers": term_drifts,
        "E_phase_exact": E_phase,
        "bucket_norm_upper": bucket_norm_upper,
        "variation_upper": variation_upper,
        "derivative_upper": derivative_upper,
    }


def certify_charge_lattice_bucket_second_order_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    bucket_terms: list[tuple[list[Any], Any]],
    q_anchor: list[Any],
    L_max: Any,
    sin_upper: Any,
    cos_lower: Any,
    anchor_freq_upper: Any | None = None,
) -> dict[str, Any]:
    """2nd-order charge-lattice bucket certificate with exact T_1 = sum B_j (q_j - q_*) & checked cone anchor (#3933/#3957/#3958/#4089/#4110)."""
    G = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    n = len(G)
    if not mat_is_exact_spd(G):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=n, require_nonzero=True, name="v_approx")
    q_star = _normalize_exact_vector(q_anchor, expected_len=n, name="q_anchor")
    L = to_exact_fraction(L_max)
    if L < 0:
        raise ValueError("Require L_max >= 0")

    first_order = certify_relative_phase_bucket_exact(
        G, v, bucket_terms, q_star, L, sin_upper, cos_lower, anchor_freq_upper
    )
    w_star_hi = first_order["certified_anchor_freq_upper"]
    B_sum = first_order["B_sum_exact"]
    term_drifts = first_order["term_relative_freq_uppers"]

    # Exact divisor-coordinate signed first-moment tensor BEFORE substituting any eigenvector (#3957/#3958)
    T1 = [Fraction(0)] * n
    D2 = Fraction(0)
    for (q_raw, B_raw), dj in zip(bucket_terms, term_drifts):
        qj = _normalize_exact_vector(q_raw, expected_len=n, name="bucket_q")
        Bj = to_exact_fraction(B_raw)
        for k in range(n):
            T1[k] += Bj * (qj[k] - q_star[k])
        D2 += abs(Bj) * (dj * dj)

    t1_zero = all(x == 0 for x in T1)
    if t1_zero:
        S1_upper = Fraction(0)
    else:
        t1_drift = certify_directional_frequency_drift_exact(G, v, T1, sin_upper, cos_lower)
        S1_upper = abs(_vec_dot(T1, v)) + t1_drift["total_drift_upper"]

    E2 = L * S1_upper + (L * L * D2) / 2
    abs_B = abs(B_sum)
    var_2nd = min(Fraction(2), L * w_star_hi) * abs_B + E2
    deriv_2nd = w_star_hi * (abs_B + E2) + S1_upper + L * D2
    return {
        "exact_fraction_zero_sqrt": True,
        "certified_anchor_freq_upper": w_star_hi,
        "B_sum_exact": B_sum,
        "T1_divisor_coords_exact": T1,
        "T1_identically_zero": t1_zero,
        "S1_upper_exact": S1_upper,
        "D2_exact": D2,
        "E2_exact": E2,
        "variation_1st_upper": first_order["variation_upper"],
        "variation_2nd_upper": var_2nd,
        "variation_upper": min(first_order["variation_upper"], var_2nd),
        "derivative_1st_upper": first_order["derivative_upper"],
        "derivative_2nd_upper": deriv_2nd,
        "derivative_upper": min(first_order["derivative_upper"], deriv_2nd),
    }


def certify_centered_binomial_bucket_quadrature_exact(
    order_n: int,
    B_norm_upper: Any,
    omega_star_upper: Any,
    spacing_d_upper: Any,
    L_max: Any,
) -> dict[str, Any]:
    """Exact rational squared quadrature bound for centered binomial buckets B exp(i w* s) (2i sin(ds/2))^n (#3995/#4002/#4014)."""
    if type(order_n) is not int or order_n < 1:
        raise ValueError(f"order_n must be native int >= 1, got {order_n!r}")
    B = to_exact_fraction(B_norm_upper)
    w = to_exact_fraction(omega_star_upper)
    d = to_exact_fraction(spacing_d_upper)
    L = to_exact_fraction(L_max)
    if B < 0 or w < 0 or d < 0 or L < 0:
        raise ValueError("Require non-negative B_norm_upper, omega_star_upper, spacing_d_upper, L_max")

    u_max = min(Fraction(1), (d * d * L * L) / 4)
    var_sq = (B * B) * ((4 * u_max) ** order_n)
    a = (Fraction(order_n * order_n) * d * d) / 4
    w2 = w * w

    cand_u = [Fraction(0), u_max]
    if order_n >= 2 and a > w2:
        u_stat = (Fraction(order_n - 1) * a) / (Fraction(order_n) * (a - w2))
        if 0 < u_stat < u_max:
            cand_u.append(u_stat)

    pow4 = Fraction(4) ** order_n
    b2 = B * B

    def _f(u: Fraction) -> Fraction:
        return pow4 * b2 * (u ** (order_n - 1)) * (a + (w2 - a) * u)

    deriv_sq = max(_f(u) for u in cand_u)
    return {
        "exact_fraction_zero_sqrt": True,
        "conditional_on_certified_anchor_and_spacing": True,
        "decisive_certificate": False,
        "order_n": order_n,
        "u_max_exact": u_max,
        "variation_sq_upper_exact": var_sq,
        "variation_upper_rational": rational_sqrt_upper(var_sq, bits=60),
        "derivative_sq_upper_exact": deriv_sq,
        "derivative_upper_rational": rational_sqrt_upper(deriv_sq, bits=60),
    }


def certify_binomial_bucket_from_terms_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    bucket_terms: list[tuple[list[Any], Any]],
    q_anchor: list[Any],
    dq_step: list[Any],
    order_n: int,
    L_max: Any,
    sin_upper: Any,
    cos_lower: Any,
    anchor_freq_upper: Any | None = None,
    spacing_d_upper: Any | None = None,
) -> dict[str, Any]:
    """Verify exact merged signed centered-binomial progression + angle-cone anchor before quadrature (#4328/#4330)."""
    if type(order_n) is not int or order_n < 1:
        raise ValueError(f"order_n must be native int >= 1, got {order_n!r}")
    G_f = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    dim = len(G_f)
    if not mat_is_exact_spd(G_f):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=dim, require_nonzero=True, name="v_approx")
    q_star = _normalize_exact_vector(q_anchor, expected_len=dim, name="q_anchor")
    dq = _normalize_exact_vector(dq_step, expected_len=dim, require_nonzero=True, name="dq_step")
    L = to_exact_fraction(L_max)
    if L < 0:
        raise ValueError("Require L_max >= 0")

    # Certify or derive anchor_freq_upper on angle cone (#4110/#4330)
    cone_anchor = certify_angle_cone_anchor_upper_exact(G_f, v, q_star, sin_upper, anchor_freq_upper)
    if anchor_freq_upper is None:
        w_star_hi = cone_anchor["derived_anchor_upper_rational"]
    else:
        if cone_anchor["anchor_upper_certified"] is not True:
            raise ValueError(
                f"Supplied anchor_freq_upper={anchor_freq_upper!r} fails exact angle-cone upper bound (#4330)"
            )
        w_star_hi = to_exact_fraction(anchor_freq_upper)

    # Merge duplicate charges in divisor coordinates
    merged: dict[tuple[Fraction, ...], Fraction] = defaultdict(Fraction)
    for q_raw, B_raw in bucket_terms:
        qj = tuple(_normalize_exact_vector(q_raw, expected_len=dim, name="bucket_q"))
        merged[qj] += to_exact_fraction(B_raw)
    merged_nz = {q: b for q, b in merged.items() if b != 0}
    if not merged_nz:
        return {
            "exact_fraction_zero_sqrt": True,
            "binomial_pattern_verified": True,
            "order_n": order_n,
            "variation_sq_upper_exact": Fraction(0),
            "derivative_sq_upper_exact": Fraction(0),
            "certified_anchor_freq_upper": w_star_hi,
        }

    # Check exact centered arithmetic progression q_k = q_star + (k - n/2) * dq & signed binomial weights (-1)^(n-k) C(n,k) B
    expected_qs = [
        tuple(q_star[i] + Fraction(2 * k - order_n, 2) * dq[i] for i in range(dim))
        for k in range(order_n + 1)
    ]
    if set(merged_nz.keys()) != set(expected_qs):
        raise ValueError("Bucket charges do not match exact centered arithmetic progression (#4328)")
    B_base = merged_nz[expected_qs[order_n]]
    for k, qk in enumerate(expected_qs):
        expected_bk = ((-1) ** (order_n - k)) * math.comb(order_n, k) * B_base
        if merged_nz[qk] != expected_bk:
            raise ValueError(
                f"Bucket coefficient at progression step {k} fails exact signed binomial match (#4328)"
            )

    d_cone = certify_angle_cone_anchor_upper_exact(G_f, v, dq, sin_upper, spacing_d_upper)
    if spacing_d_upper is None:
        d_hi = d_cone["derived_anchor_upper_rational"]
    else:
        if d_cone["anchor_upper_certified"] is not True:
            raise ValueError(
                f"Supplied spacing_d_upper={spacing_d_upper!r} fails exact angle-cone upper bound (#4485)"
            )
        d_hi = to_exact_fraction(spacing_d_upper)
    quad = certify_centered_binomial_bucket_quadrature_exact(order_n, abs(B_base), w_star_hi, d_hi, L)
    quad["conditional_on_certified_anchor_and_spacing"] = False
    quad["decisive_certificate"] = True
    quad["binomial_pattern_verified"] = True
    quad["certified_anchor_freq_upper"] = w_star_hi
    quad["certified_spacing_upper"] = d_hi
    return quad


def certify_nonuniform_higher_order_bucket_exact(
    G: list[list[Any]],
    v_approx: list[Any],
    bucket_terms: list[tuple[list[Any], Any]],
    q_anchor: list[Any],
    order_n: int,
    L_max: Any,
    sin_upper: Any,
    cos_lower: Any,
    anchor_freq_upper: Any | None = None,
) -> dict[str, Any]:
    """Nonuniform order-n Taylor integral bucket fallback when sum B_j (q_j - q_*)^(otimes k) == 0 for k < n (#4351)."""
    from itertools import combinations_with_replacement

    if type(order_n) is not int or order_n < 1:
        raise ValueError(f"order_n must be native int >= 1, got {order_n!r}")
    G_f = _normalize_exact_matrix(G, require_square=True, require_symmetric=True, name="G")
    dim = len(G_f)
    if not mat_is_exact_spd(G_f):
        raise ValueError("G must be exact SPD")
    v = _normalize_exact_vector(v_approx, expected_len=dim, require_nonzero=True, name="v_approx")
    q_star = _normalize_exact_vector(q_anchor, expected_len=dim, name="q_anchor")
    L = to_exact_fraction(L_max)
    if L < 0:
        raise ValueError("Require L_max >= 0")

    cone_anchor = certify_angle_cone_anchor_upper_exact(G_f, v, q_star, sin_upper, anchor_freq_upper)
    if anchor_freq_upper is None:
        w_star_hi = cone_anchor["derived_anchor_upper_rational"]
    else:
        if cone_anchor["anchor_upper_certified"] is not True:
            raise ValueError(
                f"Supplied anchor_freq_upper={anchor_freq_upper!r} fails exact angle-cone upper bound (#4351)"
            )
        w_star_hi = to_exact_fraction(anchor_freq_upper)

    merged: dict[tuple[Fraction, ...], Fraction] = defaultdict(Fraction)
    for q_raw, B_raw in bucket_terms:
        qj = tuple(_normalize_exact_vector(q_raw, expected_len=dim, name="bucket_q"))
        merged[qj] += to_exact_fraction(B_raw)
    entries = [(list(q), b) for q, b in merged.items() if b != 0]

    # Verify exact divisor-coordinate moments T_k = sum B_j (q_j - q_*)^{otimes k} == 0 for k = 0..order_n-1
    offsets = [([q[i] - q_star[i] for i in range(dim)], b) for q, b in entries]
    for k in range(order_n):
        if k == 0:
            if sum((b for _, b in offsets), Fraction(0)) != 0:
                raise ValueError("Nonzero 0-th moment tensor T_0 (#4351)")
        else:
            for idx_tup in combinations_with_replacement(range(dim), k):
                acc = Fraction(0)
                for dq, b in offsets:
                    prod = b
                    for idx in idx_tup:
                        prod *= dq[idx]
                    acc += prod
                if acc != 0:
                    raise ValueError(f"Nonzero divisor-coordinate moment tensor T_{k} at {idx_tup} (#4351)")

    D_n = Fraction(0)
    for dq, b in offsets:
        dj = certify_angle_cone_anchor_upper_exact(G_f, v, dq, sin_upper)["derived_anchor_upper_rational"]
        D_n += abs(b) * (dj**order_n)

    fact_n = Fraction(math.factorial(order_n))
    fact_nm1 = Fraction(math.factorial(order_n - 1))
    norm_upper = (L**order_n) * D_n / fact_n
    deriv_upper = w_star_hi * norm_upper + (L ** (order_n - 1)) * D_n / fact_nm1
    return {
        "exact_fraction_zero_sqrt": True,
        "order_n": order_n,
        "moments_0_to_n_minus_1_zero": True,
        "certified_anchor_freq_upper": w_star_hi,
        "D_n_exact": D_n,
        "bucket_norm_upper": norm_upper,
        "derivative_upper": deriv_upper,
    }


def certify_cosine_even_moment_and_chebyshev_tube_exact(
    cosine_terms: list[tuple[list[Any], Any]],
    H0_spec: list[list[Any]],
    d_radius: Any,
    max_even_m: int = 3,
) -> dict[str, Any]:
    """Exact sqrt-free even-moment T_4=...=T_{2m}=0 cosine tube bound + 1D Chebyshev-u factorization (#4288/#4337/#4363).

    Models V(y) = sum_j C_j cos(p_j^T y), so H(y) = sum_j (-C_j) p_j p_j^T cos(p_j^T y).
    """
    from itertools import combinations_with_replacement

    if type(max_even_m) is not int or max_even_m < 2:
        raise ValueError("max_even_m must be native int >= 2")
    H0_f = _normalize_exact_matrix(H0_spec, require_square=True, require_symmetric=True, name="H0_spec")
    dim = len(H0_f)
    if not mat_is_exact_spd(H0_f):
        raise ValueError("H0_spec must be exact SPD")
    d = to_exact_fraction(d_radius)
    if d < 0:
        raise ValueError("d_radius must be non-negative")
    d2 = d * d

    norm_terms: list[tuple[list[Fraction], Fraction, Fraction]] = []
    for p_raw, c_raw in cosine_terms:
        p = _normalize_exact_vector(p_raw, expected_len=dim, name="p_spec")
        c = to_exact_fraction(c_raw)
        ell = _vec_dot(p, rational_solve(H0_f, p))
        norm_terms.append((p, c, ell))

    # Check consecutive vanishing even moment tensors T_4, T_6, ..., T_{2m}
    vanishing_m = 1
    for m_ord in range(2, max_even_m + 1):
        deg = 2 * m_ord
        all_zero = True
        for idx_tup in combinations_with_replacement(range(dim), deg):
            acc = Fraction(0)
            for p, c, _ in norm_terms:
                prod = c
                for idx in idx_tup:
                    prod *= p[idx]
                acc += prod
            if acc != 0:
                all_zero = False
                break
        if all_zero:
            vanishing_m = m_ord
        else:
            break

    # Exact sqrt-free relative shift bound: (d^(2m)/(2m)!) sum |C_j| ell_j^(m+1) (#4288/#4337)
    even_moment_rel_bound: Fraction | None = None
    if vanishing_m >= 2:
        fact_2m = Fraction(math.factorial(2 * vanishing_m))
        even_moment_rel_bound = (
            (d ** (2 * vanishing_m))
            * sum((abs(c) * (ell ** (vanishing_m + 1)) for _, c, ell in norm_terms), Fraction(0))
            / fact_2m
        )

    # 1D commensurate Chebyshev-u factorization H(y) = sum (-C_j k_j^2) T_{k_j}(1 - u), u = 1 - cos y (#4363)
    cheb_poly_u: list[Fraction] | None = None
    cheb_abs_bound: Fraction | None = None
    cheb_rel_bound: Fraction | None = None
    if dim == 1 and all(p[0].denominator == 1 and p[0] >= 0 for p, _, _ in norm_terms):
        max_k = max((int(p[0]) for p, _, _ in norm_terms), default=0)
        # Build exact Chebyshev T_k(1 - u) polynomials in u
        T_u: list[list[Fraction]] = [[Fraction(1)]]
        if max_k >= 1:
            T_u.append([Fraction(1), Fraction(-1)])
        for k in range(2, max_k + 1):
            prev1 = T_u[k - 1]
            prev2 = T_u[k - 2]
            cur = [Fraction(0)] * (k + 1)
            for deg_i, val in enumerate(prev1):
                cur[deg_i] += 2 * val
                cur[deg_i + 1] -= 2 * val
            for deg_i, val in enumerate(prev2):
                cur[deg_i] -= val
            T_u.append(cur)

        poly = [Fraction(0)] * (max_k + 1)
        for p, c, _ in norm_terms:
            k_int = int(p[0])
            weight = (-c) * (k_int * k_int)
            for deg_i, val in enumerate(T_u[k_int]):
                poly[deg_i] += weight * val
        while len(poly) > 1 and poly[-1] == 0:
            poly.pop()
        cheb_poly_u = poly
        # u = 1 - cos(y) <= min(2, y^2 / 2), where y^2 = d^2 / H0_spec[0][0]
        y_sq_max = d2 / H0_f[0][0]
        u_max = min(Fraction(2), y_sq_max / 2)
        cheb_abs_bound = sum((abs(poly[r]) * (u_max**r) for r in range(1, len(poly))), Fraction(0))
        cheb_rel_bound = cheb_abs_bound / H0_f[0][0]

    return {
        "exact_fraction_zero_sqrt": True,
        "highest_consecutive_vanishing_even_m": vanishing_m,
        "even_moment_rel_bound_exact": even_moment_rel_bound,
        "chebyshev_poly_u_exact": cheb_poly_u,
        "chebyshev_abs_bound_exact": cheb_abs_bound,
        "chebyshev_rel_bound_exact": cheb_rel_bound,
    }


def certify_nonlinear_spectator_tube_bootstrap_exact(
    d_radius: Any,
    kappa_lo: Any,
    L_tube: Any,
    s_variation_L1: Any,
    T_duration: Any,
    R_force_sq_upper: Any,
    y0_H0_sq: Any,
    ydot0_G_sq: Any,
    *,
    kappa_hi: Any | None = None,
    exp_terms: int = 10,
) -> dict[str, Any]:
    """100% Exact-Fraction, Sqrt-Free Nonlinear Spectator Tube Bootstrap (#4220/#4256).

    Enforces explicit initial containment y0_H0_sq < d^2 (blocking periodic-well false passes),
    exact rational exp(B_tube/2) via rational_exp_upper_exact (#4193/#4256), and strict sqrt-free
    first-exit test r := t^2 - a - b > 0 and r^2 > 4 a b where t^2 = kappa_lo d^2 / (E^+)^2,
    a = u_{0,hi}^2, b = T^2 R_force^2.
    """
    d = to_exact_fraction(d_radius)
    kap = to_exact_fraction(kappa_lo)
    L_val = to_exact_fraction(L_tube)
    s_var = to_exact_fraction(s_variation_L1)
    T = to_exact_fraction(T_duration)
    R2 = to_exact_fraction(R_force_sq_upper)
    y0_sq = to_exact_fraction(y0_H0_sq)
    ydot0_sq = to_exact_fraction(ydot0_G_sq)
    if d <= 0 or kap <= 0 or L_val < 0 or s_var < 0 or T < 0 or R2 < 0 or y0_sq < 0 or ydot0_sq < 0:
        raise ValueError("Invalid parameter sign in nonlinear spectator tube bootstrap")

    d2 = d * d
    initially_contained = y0_sq < d2
    if not initially_contained:
        return {
            "exact_fraction_zero_sqrt": True,
            "initially_contained": False,
            "no_exit_certified": False,
            "failure_reason": "initial_state_outside_tube_y0_H0_sq_ge_d_sq",
        }

    if y0_sq == 0:
        u0_sq_hi = ydot0_sq
    else:
        if kappa_hi is None:
            raise ValueError("kappa_hi required when y0_H0_sq > 0 to upper-bound initial tube potential 2U(0) <= kappa_hi*y0_H0_sq")
        kap_hi = to_exact_fraction(kappa_hi)
        if kap_hi < kap:
            raise ValueError("kappa_hi must satisfy kappa_hi >= kappa_lo")
        u0_sq_hi = ydot0_sq + kap_hi * y0_sq

    B_half = (L_val * s_var) / (2 * kap)
    E_plus = rational_exp_upper_exact(B_half, n_terms=exp_terms)
    t_sq = (kap * d2) / (E_plus * E_plus)
    a = u0_sq_hi
    b = (T * T) * R2
    r = t_sq - a - b
    no_exit = bool(r > 0 and (r * r > 4 * a * b))
    return {
        "exact_fraction_zero_sqrt": True,
        "initially_contained": True,
        "u0_sq_hi_exact": a,
        "T_sq_R_sq_exact": b,
        "E_plus_exact": E_plus,
        "t_sq_threshold_exact": t_sq,
        "margin_r_exact": r,
        "no_exit_certified": no_exit,
        "failure_reason": None if no_exit else "tube_first_exit_budget_exceeded",
    }


def certify_fourier_tube_curvature_bounds_exact(
    H0_spec: list[list[Any]],
    d_radius: Any,
    harmonic_terms: list[tuple[Any, ...]],
    *,
    axis_delta_H0: Any = Fraction(0),
    axis_deriv_L0: Any = Fraction(0),
    axis_deriv_terms: list[tuple[Any, ...]] | None = None,
) -> dict[str, Any]:
    """Certify tube curvature floor kappa_lo & axis-derivative bound L_tube on ||y||_{H0} <= d (#4238/#4258).

    Each harmonic term is (p_spec, U_C_nonneg, U_S_or_signed[, is_signed_constant_bool]).
    When all signed sine terms satisfy sum_p S_p p^{otimes 3} == 0 identically (#4258),
    uses the tighter cubic remainder (d^3/6) sum |S_p| ell_p^{5/2} instead of termwise linear bounds.
    """
    H0_f = _normalize_exact_matrix(H0_spec, require_square=True, require_symmetric=True, name="H0_spec")
    m = len(H0_f)
    if not mat_is_exact_spd(H0_f):
        raise ValueError("H0_spec must be exact SPD")
    d = to_exact_fraction(d_radius)
    if d < 0:
        raise ValueError("d_radius must be non-negative")
    d2 = d * d
    d3 = d2 * d
    delta0 = to_exact_fraction(axis_delta_H0)
    L0 = to_exact_fraction(axis_deriv_L0)
    if delta0 < 0 or L0 < 0:
        raise ValueError("axis_delta_H0 and axis_deriv_L0 must be non-negative")

    def _eval_term_list(term_list: list[tuple[Any, ...]]) -> dict[str, Any]:
        cos_change = Fraction(0)
        sin_unsigned_change = Fraction(0)
        signed_sin_entries: list[tuple[list[Fraction], Fraction, Fraction]] = []
        for entry in term_list:
            if len(entry) == 3:
                p_raw, uc_raw, us_raw = entry
                is_signed = False
            elif len(entry) == 4:
                p_raw, uc_raw, us_raw, is_signed = entry
                if type(is_signed) is not bool:
                    raise TypeError("is_signed_constant flag must be strictly bool")
            else:
                raise ValueError("Each harmonic term must be a 3-tuple or 4-tuple")
            p = _normalize_exact_vector(p_raw, expected_len=m, name="p_spec")
            uc = to_exact_fraction(uc_raw)
            us = to_exact_fraction(us_raw)
            if uc < 0:
                raise ValueError("U_C bound must be non-negative")
            ell = _vec_dot(p, rational_solve(H0_f, p))
            cos_change += ell * uc * min(Fraction(2), (d2 * ell) / 2)
            if is_signed:
                signed_sin_entries.append((p, us, ell))
            else:
                if us < 0:
                    raise ValueError("Unsigned U_S bound must be non-negative")
                d_sqrt_ell = rational_sqrt_upper(d2 * ell, bits=60)
                sin_unsigned_change += ell * us * min(Fraction(1), d_sqrt_ell)

        sin_signed_linear = Fraction(0)
        for _, us_s, ell in signed_sin_entries:
            d_sqrt_ell = rational_sqrt_upper(d2 * ell, bits=60)
            sin_signed_linear += ell * abs(us_s) * min(Fraction(1), d_sqrt_ell)

        t3_vanishes = False
        sin_signed_cubic: Fraction | None = None
        if signed_sin_entries:
            t3_zero = True
            for i in range(m):
                for j in range(i, m):
                    for k in range(j, m):
                        acc = sum((us_s * p[i] * p[j] * p[k] for p, us_s, _ in signed_sin_entries), Fraction(0))
                        if acc != 0:
                            t3_zero = False
                            break
                    if not t3_zero:
                        break
                if not t3_zero:
                    break
            t3_vanishes = t3_zero
            if t3_vanishes:
                sin_signed_cubic = Fraction(0)
                for _, us_s, ell in signed_sin_entries:
                    sqrt_ell = rational_sqrt_upper(ell, bits=60)
                    sin_signed_cubic += (d3 * abs(us_s) * ell * ell * sqrt_ell) / 6

        sin_signed_best = (
            min(sin_signed_linear, sin_signed_cubic) if sin_signed_cubic is not None else sin_signed_linear
        )
        return {
            "cos_change": cos_change,
            "sin_unsigned_change": sin_unsigned_change,
            "sin_signed_linear": sin_signed_linear,
            "sin_signed_cubic": sin_signed_cubic,
            "t3_tensor_vanishes": t3_vanishes,
            "total_tube_change": cos_change + sin_unsigned_change + sin_signed_best,
        }

    curv = _eval_term_list(harmonic_terms)
    kappa_lo_cert = Fraction(1) - delta0 - curv["total_tube_change"]

    L_tube_cert: Fraction | None = None
    deriv_info: dict[str, Any] | None = None
    if axis_deriv_terms is not None:
        deriv_info = _eval_term_list(axis_deriv_terms)
        L_tube_cert = L0 + deriv_info["total_tube_change"]

    return {
        "exact_fraction_zero_sqrt": True,
        "curvature_tube_change_exact": curv["total_tube_change"],
        "curvature_t3_tensor_vanishes": curv["t3_tensor_vanishes"],
        "curvature_sin_signed_linear_exact": curv["sin_signed_linear"],
        "curvature_sin_signed_cubic_exact": curv["sin_signed_cubic"],
        "kappa_lo_exact": kappa_lo_cert,
        "kappa_positive": bool(kappa_lo_cert > 0),
        "L_tube_exact": L_tube_cert,
        "deriv_tube_info": deriv_info,
    }


def certify_conservative_tube_energy_barriers_exact(
    V0: Any,
    E0: Any,
    d_radius: Any,
    *,
    K_mat: list[list[Any]] | None = None,
    H0_spec: list[list[Any]] | None = None,
    F_vec: list[Any] | None = None,
    s_proc_lambda: Any | None = None,
    boundary_type: str = "axial_disk",
    kappa_iso: Any | None = None,
    Q_iso: Any | None = None,
) -> dict[str, Any]:
    """Exact-Fraction, Sqrt-Free Conservative Tube Face & Radial Energy Barriers (#4613/#4616/#4625/#4651/#4666/#4668).

    Supports BOTH:
      1) Anisotropic S-procedure Schur check on quadratic minorant V0 + F^T y + y^T K y / 2:
         - boundary_type == "axial_disk" (y^T H0 y <= d^2): requires s_proc_lambda >= 0 AND K + lam*H0 exact SPD!
         - boundary_type == "radial_sphere" (y^T H0 y == d^2): allows signed s_proc_lambda (any sign, since
           lam*(y^T H0 y - d^2)/2 == 0 on the sphere!) AND K + lam*H0 exact SPD!
         Certifies V0 - (lam*d^2)/2 - (F^T (K + lam*H0)^{-1} F)/2 > E0.
      2) Isotropic closed-form face/radial witness (#4616/#4625): given kappa_iso > 0, Q_iso = F^T H0^{-1} F >= 0,
         uses exact sqrt-free boundary test a = V0 + kappa d^2 / 2 - E0 > 0 and a^2 > d^2 Q (when Q > kappa^2 d^2),
         emitting explicit rational S-procedure multiplier lam = a/d^2 - kappa > 0 and exact margin (a^2 - d^2 Q)/(2a).
    """
    if boundary_type not in ("axial_disk", "radial_sphere"):
        raise ValueError(f"boundary_type must be 'axial_disk' or 'radial_sphere', got {boundary_type!r}")
    v0 = to_exact_fraction(V0)
    e0 = to_exact_fraction(E0)
    d = to_exact_fraction(d_radius)
    if d <= 0:
        raise ValueError("d_radius must be strictly positive")
    d2 = d * d

    if K_mat is not None or H0_spec is not None or F_vec is not None:
        if K_mat is None or H0_spec is None or F_vec is None or s_proc_lambda is None:
            raise ValueError("Anisotropic Schur check requires K_mat, H0_spec, F_vec, and s_proc_lambda")
        K_f = _normalize_exact_matrix(K_mat, require_square=True, require_symmetric=True, name="K_mat")
        H0_f = _normalize_exact_matrix(H0_spec, require_square=True, require_symmetric=True, name="H0_spec")
        dim = len(K_f)
        if len(H0_f) != dim:
            raise ValueError("K_mat and H0_spec dimension mismatch")
        if not mat_is_exact_spd(H0_f):
            raise ValueError("H0_spec must be exact SPD")
        F_f = _normalize_exact_vector(F_vec, expected_len=dim, name="F_vec")
        lam = to_exact_fraction(s_proc_lambda)
        if boundary_type == "axial_disk" and lam < 0:
            raise ValueError("axial_disk S-procedure requires s_proc_lambda >= 0 (#4666/#4668)")
        M_mat = [[K_f[i][j] + lam * H0_f[i][j] for j in range(dim)] for i in range(dim)]
        if mat_is_exact_spd(M_mat):
            quad_pen = _vec_dot(F_f, rational_solve(M_mat, F_f))
            margin = v0 - (lam * d2) / 2 - quad_pen / 2 - e0
            return {
                "exact_fraction_zero_sqrt": True,
                "mode": "anisotropic_schur",
                "boundary_type": boundary_type,
                "s_proc_lambda_exact": lam,
                "shifted_matrix_spd": True,
                "shifted_matrix_psd": True,
                "rhs_in_range": True,
                "margin_exact": margin,
                "barrier_certified": bool(margin > 0),
            }
        if not mat_is_exact_psd(M_mat):
            return {
                "exact_fraction_zero_sqrt": True,
                "mode": "anisotropic_schur",
                "boundary_type": boundary_type,
                "s_proc_lambda_exact": lam,
                "shifted_matrix_spd": False,
                "shifted_matrix_psd": False,
                "rhs_in_range": False,
                "barrier_certified": False,
                "margin_exact": None,
            }
        # Singular PSD generalized Schur complement (#4992 / #4679 / #4693):
        # inf_y (F^T y + y^T M y / 2) = -F^T z / 2 iff F in range(M) (exact M z = F), else -infinity!
        z_sol = _rational_solve_consistent(M_mat, F_f)
        if z_sol is None:
            return {
                "exact_fraction_zero_sqrt": True,
                "mode": "anisotropic_schur",
                "boundary_type": boundary_type,
                "s_proc_lambda_exact": lam,
                "shifted_matrix_spd": False,
                "shifted_matrix_psd": True,
                "rhs_in_range": False,
                "barrier_certified": False,
                "margin_exact": None,
            }
        quad_pen = _vec_dot(F_f, z_sol)
        margin = v0 - (lam * d2) / 2 - quad_pen / 2 - e0
        return {
            "exact_fraction_zero_sqrt": True,
            "mode": "anisotropic_schur",
            "boundary_type": boundary_type,
            "s_proc_lambda_exact": lam,
            "shifted_matrix_spd": False,
            "shifted_matrix_psd": True,
            "rhs_in_range": True,
            "margin_exact": margin,
            "barrier_certified": bool(margin > 0),
        }

    # Isotropic closed-form branch (#4616 / #4625 / #4936 / #4970)
    if kappa_iso is None or Q_iso is None:
        raise ValueError("Provide either (K_mat, H0_spec, F_vec, s_proc_lambda) or (kappa_iso, Q_iso)")
    kap = to_exact_fraction(kappa_iso)
    Q = to_exact_fraction(Q_iso)
    if kap <= 0 or Q < 0:
        raise ValueError("Require kappa_iso > 0 and Q_iso >= 0")
    if boundary_type == "axial_disk" and Q <= (kap * kap) * d2:
        margin = v0 - Q / (2 * kap) - e0
        return {
            "exact_fraction_zero_sqrt": True,
            "mode": "isotropic_interior",
            "boundary_type": boundary_type,
            "s_proc_lambda_exact": Fraction(0),
            "margin_exact": margin,
            "barrier_certified": bool(margin > 0),
        }
    a = v0 + (kap * d2) / 2 - e0
    strict_ok = bool(a > 0 and (a * a > d2 * Q))
    lam_witness = (a / d2) - kap if strict_ok else None
    s_proc_margin = (a * a - d2 * Q) / (2 * a) if strict_ok else None
    return {
        "exact_fraction_zero_sqrt": True,
        "mode": "isotropic_boundary",
        "boundary_type": boundary_type,
        "a_exact": a,
        "a_sq_minus_d2_Q_exact": a * a - d2 * Q,
        "s_proc_lambda_exact": lam_witness,
        "margin_exact": s_proc_margin,
        "barrier_certified": strict_ok,
    }


# ---------------------------------------------------------------------------
# Exact-Rational Direct BHSR Replay (#3637, matching E-Schema a30762c1)
# ---------------------------------------------------------------------------

def load_pinned_bhsr_gate_exact(owner_dir: Path | None = None) -> dict[str, Any]:
    """Load and SHA-256-verify pinned 7887dd4 E-Axiverse-fa design_gate.json via exact Decimal parsing."""
    candidates: list[Path] = []
    if owner_dir is not None:
        candidates.append(Path(owner_dir))
    else:
        candidates.append(DEFAULT_SCRATCH_ROOT / "wave25-E-axiverse-fa-superradiance-2026-12-04")
        candidates.append(Path(__file__).resolve().parents[1] / "wave25_E_axiverse_fa_superradiance")
    resolved_dir = next(
        (c.resolve() for c in candidates if (c / "design_gate.json").exists() and (c / "verdict.py").exists()),
        None,
    )
    if resolved_dir is None:
        raise FileNotFoundError("Unable to locate pinned 7887dd4 E-Axiverse-fa design_gate.json & verdict.py")
    key = str(resolved_dir)
    if key in _EXACT_BHSR_GATE_CACHE:
        return _EXACT_BHSR_GATE_CACHE[key]
    g_bytes = (resolved_dir / "design_gate.json").read_bytes()
    v_bytes = (resolved_dir / "verdict.py").read_bytes()
    g_sha = hashlib.sha256(g_bytes).hexdigest()
    v_sha = hashlib.sha256(v_bytes).hexdigest()
    if g_sha != PINNED_BHSR_DESIGN_GATE_SHA256:
        raise ValueError(f"Pinned 7887dd4 design_gate.json SHA mismatch: {g_sha} != {PINNED_BHSR_DESIGN_GATE_SHA256}")
    if v_sha != PINNED_BHSR_VERDICT_PY_SHA256:
        raise ValueError(f"Pinned 7887dd4 verdict.py SHA mismatch: {v_sha} != {PINNED_BHSR_VERDICT_PY_SHA256}")
    gate = loads_strict_json_decimal(g_bytes.decode("utf-8"))
    _EXACT_BHSR_GATE_CACHE[key] = gate
    return gate


def _efold_corner_exceeds_exact(alpha: Fraction, spin: Fraction, amplitude: Fraction, requirement: Fraction) -> bool:
    if not (0 < alpha and 0 < spin < 1 and 0 < amplitude and requirement >= 0):
        return False
    b = amplitude * (spin - 2 * alpha) - requirement
    k = 2 * amplitude * alpha
    return b > 0 and b * b > k * k * (1 - spin * spin)


def _alpha_strict_lt_kerr_omega(alpha: Fraction, spin: Fraction) -> bool:
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) < rhs * rhs


def _alpha_le_kerr_omega(alpha: Fraction, spin: Fraction) -> bool:
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) <= rhs * rhs


def _parse_exact_positive_interval(val: Any, name: str) -> tuple[Fraction, Fraction]:
    if isinstance(val, list):
        if len(val) != 2:
            raise ValueError(f"{name} interval must have length 2")
        lo = to_exact_fraction(val[0])
        hi = to_exact_fraction(val[1])
        if lo <= 0 or hi < lo:
            raise ValueError(f"{name} interval invalid: [{lo}, {hi}]")
        return (lo, hi)
    s = to_exact_fraction(val)
    if s <= 0:
        raise ValueError(f"{name} must be strictly positive, got {s}")
    return (s, s)


def evaluate_bhsr_exact_rational(
    m_a_eV: Any,
    f_pert_GeV: Any,
    gate: dict[str, Any] | None = None,
    owner_dir: Path | None = None,
) -> dict[str, Any]:
    """100% Exact-Fraction direct BHSR classifier (zero binary64 collapse, closing #3637 / #3175 / #3248 / #3267)."""
    if gate is None:
        gate = load_pinned_bhsr_gate_exact(owner_dir)
    m_lo, m_hi = _parse_exact_positive_interval(m_a_eV, "m_a_eV")
    f_lo, f_hi = _parse_exact_positive_interval(f_pert_GeV, "f_pert_GeV")

    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    catalog = gate["primary_sources"]["bhsr_stellar_catalog"]

    e_sun = to_exact_fraction(constants["solar_gravitational_energy_eV"])
    hbar = to_exact_fraction(constants["hbar_eV_s"])
    sec_yr = to_exact_fraction(constants["sec_per_julian_year"])
    t_sal = to_exact_fraction(constants["salpeter_timescale_yr"])

    alpha_m1_cap = to_exact_fraction(rules["m1_perturbative_alpha_max"])
    alpha_ext_cap = to_exact_fraction(rules["extended_alpha_max"])
    efold_req = to_exact_fraction(rules["efold_requirement"])
    bin_pref = to_exact_fraction(rules["binary_disruption_prefactor"])
    safety_hi = to_exact_fraction(rules["f_CD_safety_margin_factor"])
    quench_lo = to_exact_fraction(rules["quenched_safety_factor_below_f_CD"])
    a_max_cap = to_exact_fraction(rules["a_max_physical_cap"])
    f_ref = to_exact_fraction(rules["f_CD_reference_GeV"])
    t_ref = to_exact_fraction(rules["f_CD_t_ref_yr"])
    mu_ref = to_exact_fraction(rules["f_CD_mu_ref_eV"])
    alpha_ref = to_exact_fraction(rules["f_CD_alpha_ref"])
    a_ref = to_exact_fraction(rules["f_CD_a_ref"])
    ext_f_floor = to_exact_fraction(rules["stellar_extended_f_pert_sensitivity_floor_GeV"])

    conservative_bhs = sorted(
        (k, v) for k, v in catalog.items() if isinstance(v, dict) and v.get("role") == "conservative_day0_screen"
    )

    excluding_bhs: list[str] = []
    straddling_bhs: list[str] = []
    extended_m_bhs: list[str] = []
    all_quenched = True

    for bh_name, bh in conservative_bhs:
        m_c = to_exact_fraction(bh["mass_Msun"])
        m_bh_lo = m_c - to_exact_fraction(bh["mass_err_minus"])
        m_bh_hi = m_c + to_exact_fraction(bh["mass_err_plus"])
        a_lo = to_exact_fraction(bh.get("spin_lower_2sigma", bh.get("spin_lower_3sigma")))
        t_eff = min(to_exact_fraction(bh["age_low_yr"]), t_sal)
        t_hi = min(to_exact_fraction(bh["age_high_yr"]), t_sal)
        p_orb = to_exact_fraction(bh["P_orb_days"])
        m_comp_hi = to_exact_fraction(bh["M_comp_Msun"]) + to_exact_fraction(bh.get("M_comp_err_plus", 0))

        alpha_box_lo = m_lo * m_bh_lo / e_sun
        alpha_box_hi = m_hi * m_bh_hi / e_sun

        # Binary tidal 9th-power exact thresholds
        bin_lo_p9 = (bin_pref**9) * (m_bh_lo**2) / (p_orb**2) / a_lo * (1 + m_comp_hi / m_bh_lo)
        bin_hi_any_p9 = (bin_pref**9) * (m_bh_hi**2) / (p_orb**2) / a_max_cap

        # Exact 4-corner e-fold checks
        corner_ok = []
        for m_ax in (m_lo, m_hi):
            for m_bh in (m_bh_lo, m_bh_hi):
                al = m_ax * m_bh / e_sun
                amp = (al**8) * m_ax * t_eff * sec_yr / (24 * hbar)
                corner_ok.append(_efold_corner_exceeds_exact(al, a_lo, amp, efold_req))

        # Exact f_CD^4 worst (exclusion) & best (quenching)
        fcd_worst_p4 = (
            (f_ref**4)
            * ((t_ref / t_eff) ** 2)
            * ((mu_ref / m_lo) ** 2)
            * ((alpha_ref / alpha_box_lo) ** 10)
            * ((a_ref / a_lo) ** 3)
        )
        fcd_best_p4 = (
            (f_ref**4)
            * ((t_ref / t_hi) ** 2)
            * ((mu_ref / m_hi) ** 2)
            * ((alpha_ref / alpha_box_hi) ** 10)
            * ((a_ref / a_max_cap) ** 3)
        )

        # Quenching check: f_hi < quench_lo * f_CD_best_lo  <=>  f_hi^4 < quench_lo^4 * f_CD_best_p4
        if not ((f_hi**4) < (quench_lo**4) * fcd_best_p4):
            all_quenched = False

        # Exclusion check (exact match to E-Schema a30762c1 _direct_bhsr_exclusion_certified)
        in_full_m1 = (
            alpha_box_hi <= alpha_m1_cap
            and _alpha_strict_lt_kerr_omega(alpha_box_hi, a_lo)
            and (alpha_box_lo**9 >= bin_lo_p9)
            and all(corner_ok)
        )
        if in_full_m1 and ((f_lo**4) > (safety_hi**4) * fcd_worst_p4):
            excluding_bhs.append(bh_name)

        # Straddle check
        mass_overlaps_m1 = (
            (alpha_box_hi**9 >= bin_hi_any_p9)
            and (alpha_box_lo <= alpha_m1_cap)
            and _alpha_le_kerr_omega(alpha_box_lo, a_lo)
        )
        if mass_overlaps_m1 and any(corner_ok) and ((f_hi**4) >= (quench_lo**4) * fcd_best_p4):
            if bh_name not in excluding_bhs:
                straddling_bhs.append(bh_name)

        # Extended higher-m check
        if alpha_box_lo > alpha_m1_cap and alpha_box_hi <= alpha_ext_cap and f_lo >= ext_f_floor:
            extended_m_bhs.append(bh_name)

    if excluding_bhs:
        return {
            "status": "EXCLUDED_95",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": sorted(excluding_bhs),
        }

    smbh_lo, smbh_hi = (to_exact_fraction(x) for x in rules["smbh_reference_band_eV"])
    st_lo, st_hi = (to_exact_fraction(x) for x in rules["stellar_full_sensitivity_band_eV"])
    smbh_f_floor = to_exact_fraction(rules["smbh_f_pert_sensitivity_floor_GeV"])

    disjoint_smbh = m_hi < smbh_lo or m_lo > smbh_hi
    disjoint_stellar = m_hi < st_lo or m_lo > st_hi

    if disjoint_smbh and disjoint_stellar:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if disjoint_smbh and conservative_bhs and all_quenched:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if disjoint_stellar and f_hi < smbh_f_floor:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if straddling_bhs:
        return {
            "status": "OPEN",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": [],
            "straddling_bhs": sorted(straddling_bhs),
        }
    if m_lo >= smbh_lo and m_hi <= smbh_hi and f_lo >= smbh_f_floor:
        return {"status": "FLAGGED_SENSITIVITY", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if extended_m_bhs:
        return {
            "status": "FLAGGED_SENSITIVITY",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": [],
            "extended_bhs": sorted(extended_m_bhs),
        }
    return {"status": "OPEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}


# ---------------------------------------------------------------------------
# Acyclic 3-Layer Byte-Bound Manifest & Ledger Reducer (#3643/#3666/#3719/#3722/#3760/#3774)
# ---------------------------------------------------------------------------

def load_pinned_upstream_geometry_registry(
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
) -> dict[tuple[str, str, str], dict[str, Any]]:
    """Load & SHA-256-verify code-pinned upstream B1b/B1c geometry registry keyed by (mark_id, primal_fan_sha256, S_type) (#4067/#4176/#4273)."""
    key = str(Path(scratch_root).resolve())
    if key in _GEOMETRY_REGISTRY_CACHE:
        return _GEOMETRY_REGISTRY_CACHE[key]

    registry: dict[tuple[str, str, str], dict[str, Any]] = {}

    b1b_path = Path(scratch_root) / PINNED_B1B_CASE1_MARKS_RELPATH
    b1b_raw = b1b_path.read_bytes()
    if hashlib.sha256(b1b_raw).hexdigest() != PINNED_B1B_CASE1_MARKS_SHA256:
        raise ValueError("Pinned B1b case1_p2_marks.json SHA-256 mismatch")
    b1b_doc = loads_strict_json_decimal(b1b_raw.decode("utf-8"))
    for mark in b1b_doc["case1_marks"]:
        mid = str(mark["id"])
        fsha = str(mark["primal_fan_sha256"])
        stype = str(mark["S_type"])
        h11 = mark["h11"]
        if type(h11) is not int or h11 <= 1:
            raise ValueError(f"Invalid upstream B1b h11 for {mid}: {h11!r}")
        registry[(mid, fsha, stype)] = {
            "mark_id": mid,
            "primal_fan_sha256": fsha,
            "S_type": stype,
            "h11": h11,
            "source_lane": "B1b_2ed764ad",
            "source_handoff_sha256": PINNED_B1B_CASE1_MARKS_SHA256,
        }

    b1c_path = Path(scratch_root) / PINNED_B1C_RESULTS_RELPATH
    b1c_raw = b1c_path.read_bytes()
    if hashlib.sha256(b1c_raw).hexdigest() != PINNED_B1C_RESULTS_SHA256:
        raise ValueError("Pinned B1c b1c_results.json SHA-256 mismatch")
    b1c_doc = loads_strict_json_decimal(b1c_raw.decode("utf-8"))
    for mark in b1c_doc["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]:
        mid = str(mark["mark_id"])
        fsha = str(mark["primal_fan_sha256"])
        stype = str(mark["S_type"])
        h11 = mark["h11"]
        if type(h11) is not int or h11 <= 1:
            raise ValueError(f"Invalid upstream B1c h11 for {mid}: {h11!r}")
        registry[(mid, fsha, stype)] = {
            "mark_id": mid,
            "primal_fan_sha256": fsha,
            "S_type": stype,
            "h11": h11,
            "source_lane": "B1c_8509785a",
            "source_handoff_sha256": PINNED_B1C_RESULTS_SHA256,
        }

    _GEOMETRY_REGISTRY_CACHE[key] = registry
    return registry


def _is_valid_commit_ref(val: Any) -> bool:
    return isinstance(val, str) and bool(re.fullmatch(r"[0-9a-f]{7,40}", val))


def _find_banned_physical_token(text: str, token_set: frozenset[str] = BANNED_PHYSICAL_TOKENS) -> str | None:
    tokens = [tok for tok in re.split(r"[^A-Z0-9]+", text.upper()) if tok]
    for tok in tokens:
        if tok in token_set:
            return tok
    return None


def _require_physical_classification(doc: dict[str, Any], label: str) -> None:
    """Enforce strict physical-vacuum classification and zero synthetic/mock/proxy markers (#9100)."""
    cc = doc.get("control_classification")
    if cc != PHYSICAL_VACUUM_CLASSIFICATION:
        raise ValueError(
            f"Production reducer rejected {label}: control_classification must be "
            f"{PHYSICAL_VACUUM_CLASSIFICATION!r}, got {cc!r} (#9100)"
        )
    for field, tset in (("classification", BANNED_PHYSICAL_TOKENS), ("schema", BANNED_SCHEMA_TOKENS)):
        if field in doc:
            val = doc[field]
            if not isinstance(val, str) or not val:
                raise ValueError(f"Production reducer rejected {label}: invalid {field}={val!r}")
            bad = _find_banned_physical_token(val, tset)
            if bad is not None:
                raise ValueError(
                    f"Production reducer rejected {label}: banned non-physical token {bad!r} in {field}={val!r} (#9100)"
                )
    if "fabricated_proxy_spectrum_used" in doc and doc["fabricated_proxy_spectrum_used"] is not False:
        raise ValueError(
            f"Production reducer rejected {label}: fabricated_proxy_spectrum_used must be False (#9100)"
        )


def _reject_banned_markers_in_artifact(doc: dict[str, Any], label: str) -> None:
    """Reject any non-physical/synthetic/mock classification markers on digest-bound evidence artifacts (#9100)."""
    for field, tset in (
        ("control_classification", BANNED_PHYSICAL_TOKENS),
        ("classification", BANNED_PHYSICAL_TOKENS),
        ("schema", BANNED_SCHEMA_TOKENS),
        ("schema_version", BANNED_SCHEMA_TOKENS),
    ):
        if field in doc:
            val = doc[field]
            if not isinstance(val, str):
                raise ValueError(f"Invalid {field} type in {label}: {val!r}")
            bad = _find_banned_physical_token(val, tset)
            if bad is not None:
                raise ValueError(
                    f"Production reducer rejected {label}: banned non-physical token {bad!r} in {field}={val!r} (#9100)"
                )


def _verify_physical_base_gates_against_evidence(
    candidate_id: str,
    bound_fan_sha: str,
    manifest: dict[str, Any],
    base_physics_gates: dict[str, Any],
    physical_evidence_blobs: dict[str, bytes] | None,
    *,
    pinned_physical_shas: dict[str, str] | None = None,
) -> dict[str, str]:
    """Verify digest-bound H1/H2/H3/B8a/B8c physical evidence blobs against the frozen AMD-06 trust root."""
    exp_phys = manifest.get("expected_physical_evidence_sha256")
    if not isinstance(exp_phys, dict) or set(exp_phys.keys()) != REQUIRED_PHYSICAL_EVIDENCE_SLOTS:
        raise ValueError(
            "Production reducer requires manifest expected_physical_evidence_sha256 covering exactly "
            f"{sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS)} (#9100/#9223)"
        )
    if not isinstance(physical_evidence_blobs, dict) or set(physical_evidence_blobs.keys()) != REQUIRED_PHYSICAL_EVIDENCE_SLOTS:
        raise ValueError(
            "Production reducer requires digest-bound physical_evidence_blobs covering exactly "
            f"{sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS)} (#9100/#9223)"
        )
    trusted_phys = (
        pinned_physical_shas
        if pinned_physical_shas is not None
        else load_trusted_production_root()["physical_evidence_sha256"]
    )

    parsed_docs: dict[str, dict[str, Any]] = {}
    verified_shas: dict[str, str] = {}
    for slot in sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS):
        pinned_sha = trusted_phys[slot]
        exp_sha = exp_phys[slot]
        if not _is_valid_sha256(exp_sha):
            raise ValueError(f"Invalid expected_physical_evidence_sha256 for {slot!r}: {exp_sha!r}")
        if exp_sha != pinned_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged physical evidence SHA-256 on {slot!r}: "
                f"manifest declares {exp_sha} != trusted {pinned_sha} (#11420/#11439)"
            )
        blob = physical_evidence_blobs[slot]
        if not isinstance(blob, (bytes, bytearray)):
            raise TypeError(f"physical_evidence_blobs[{slot!r}] must be bytes")
        actual_sha = hashlib.sha256(bytes(blob)).hexdigest()
        if actual_sha != pinned_sha:
            raise ValueError(f"Physical evidence SHA mismatch for {slot!r}: {actual_sha} != {pinned_sha}")
        doc = loads_strict_json_decimal(bytes(blob).decode("utf-8"))
        if not isinstance(doc, dict):
            raise ValueError(f"Physical evidence {slot!r} must be a JSON object")
        _reject_banned_markers_in_artifact(doc, f"physical evidence {slot}")
        parsed_docs[slot] = doc
        verified_shas[slot] = actual_sha

    non_link4_gates = [k for k in REQUIRED_GATES if not k.startswith("link4_")]
    for g in non_link4_gates:
        if g not in base_physics_gates or type(base_physics_gates[g]) is not bool:
            raise TypeError(f"base_physics_gates[{g!r}] must be strictly bool")

    h1_doc = parsed_docs["h1_calibration"]
    h2_doc = parsed_docs["h2_nullspace_and_farkas"]
    h3_doc = parsed_docs["h3_kklt_hessian_and_obstruction"]
    b8a_doc = parsed_docs["b8a_chambers_for_b8b"]
    b8c_doc = parsed_docs["b8c_c3_bbhl_control"]

    h1_certified = bool(
        h1_doc.get("h1_calibration_pass") is True
        and isinstance(h1_doc.get("pairing_result"), dict)
        and h1_doc["pairing_result"].get("all_x_strictly_gt_2") is True
    )
    h2_certified = bool(
        h2_doc.get("h2_task_verdict") == "CERTIFIED_EXACT_H2_COMPLETE"
        and isinstance(h2_doc.get("part_c_r11_contracted_bulk_farkas_16of16"), dict)
        and h2_doc["part_c_r11_contracted_bulk_farkas_16of16"].get("all_16_farkas_duals_exact_zero_residual") is True
        and isinstance(h2_doc.get("part_d_triangulation_independent_spread_duals_13of13"), dict)
        and h2_doc["part_d_triangulation_independent_spread_duals_13of13"].get("all_13_exact_match") is True
    )

    # Derive B8a stretched aligned chamber feasibility directly from digest-bound b8a_chambers_for_b8b (#9223/#9239)
    b8a_chambers = b8a_doc.get("chambers")
    if not isinstance(b8a_chambers, dict) or not b8a_chambers:
        raise ValueError("Digest-bound b8a_chambers_for_b8b missing non-empty 'chambers' dict")
    poly_prefix = "_".join(candidate_id.split("_")[:4])
    # Match B8a chamber EXCLUSIVELY by exact primal_fan_sha256 == bound_fan_sha (#11469/#11501/#11509)
    matched_b8a_chambers = [
        rec
        for rec in b8a_chambers.values()
        if isinstance(rec, dict) and rec.get("primal_fan_sha256") == bound_fan_sha
    ]
    b8a_certified = bool(
        matched_b8a_chambers
        and any(rec.get("stretched_aligned_feasible") is True for rec in matched_b8a_chambers)
    )

    # Derive B8c alpha'/GV control directly from digest-bound c3_bbhl_alpha_prime_control (#9223/#9239)
    b8c_prev = b8c_doc.get("chamber_verdicts_preview")
    if not isinstance(b8c_prev, dict):
        raise ValueError("Digest-bound b8c_c3_bbhl_control missing 'chamber_verdicts_preview' dict")
    b8c_poly_rec = b8c_prev.get(poly_prefix)
    b8c_certified = bool(
        isinstance(b8c_poly_rec, dict) and b8c_poly_rec.get("alpha_prime_gv_control_certified") is True
    )
    if candidate_id.startswith("KS_74_4_"):
        ks74_rows = b8c_doc.get("expects_from_B8c_ks74_04")
        if not isinstance(ks74_rows, list) or not any(
            isinstance(r, dict) and r.get("alpha_prime_gv_control_certified") is True for r in ks74_rows
        ):
            b8c_certified = False

    h3_summary = h3_doc.get("h3_summary") if isinstance(h3_doc.get("h3_summary"), dict) else {}
    vac_cert = h3_doc.get("physical_vacuum_gate_cert")
    vac_cert_valid = bool(
        b8a_certified
        and b8c_certified
        and isinstance(vac_cert, dict)
        and vac_cert.get("control_classification") == PHYSICAL_VACUUM_CLASSIFICATION
        and vac_cert.get("candidate_id") == candidate_id
        and vac_cert.get("primal_fan_sha256") == bound_fan_sha
        and vac_cert.get("physical_bulk_kklt_vacuum_found") is True
        and (not candidate_id.startswith("KS_74_4_") or h3_summary.get("physical_bulk_kklt_vacuum_found_on_74_4") is True)
    )

    certified: dict[str, bool] = {
        "h1_ckm94_pairing_calibration_pass": h1_certified,
        "h2_ker_q_nullspace_control_pass": h2_certified,
        "b8a_stretched_aligned_chamber_available": b8a_certified,
        "b8c_alpha_prime_and_gv_control_certified": b8c_certified,
    }
    for g in non_link4_gates:
        if g not in certified:
            certified[g] = bool(vac_cert_valid and isinstance(vac_cert, dict) and vac_cert.get(g) is True)

    for g in non_link4_gates:
        if base_physics_gates[g] is True and not certified[g]:
            raise ValueError(
                f"Production reducer rejected unproven base_physics_gates[{g!r}]=True: "
                f"contradicts digest-bound physical evidence for {candidate_id!r} (#9100/#9223)"
            )
    return verified_shas


def _reduce_b8b_acyclic_manifest_core(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    synthetic_control_mode: bool,
    physical_evidence_blobs: dict[str, bytes] | None = None,
    scope_certificate_blobs: dict[str, bytes] | None = None,
    corridor_owner_blobs: dict[str, bytes] | None = None,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    geometry_registry: dict[tuple[str, str, str], dict[str, Any]] | None = None,
    allow_synthetic_expected_h11: int | None = None,
    bhsr_owner_dir: Path | None = None,
    _trusted_root: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if not synthetic_control_mode and allow_synthetic_expected_h11 is not None:
        raise ValueError("Production reduce_b8b_from_acyclic_manifest does not permit allow_synthetic_expected_h11 (#9100)")

    if not _is_valid_sha256(expected_manifest_sha256):
        raise ValueError(f"Invalid expected_manifest_sha256: {expected_manifest_sha256!r}")
    actual_manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    if actual_manifest_sha != expected_manifest_sha256:
        raise ValueError(f"Manifest SHA mismatch: {actual_manifest_sha} != {expected_manifest_sha256}")

    manifest = loads_strict_json_decimal(manifest_bytes.decode("utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Manifest JSON must be an object")

    if synthetic_control_mode:
        if manifest.get("control_classification") != SYNTHETIC_CONTROL_CLASSIFICATION:
            raise ValueError(
                "Synthetic control reducer requires manifest control_classification == "
                f"{SYNTHETIC_CONTROL_CLASSIFICATION!r}, got {manifest.get('control_classification')!r}"
            )
    else:
        _require_physical_classification(manifest, "manifest")

    candidate_id = manifest.get("candidate_id")
    if not _is_valid_candidate_id(candidate_id):
        raise ValueError(f"Invalid or placeholder manifest candidate_id: {candidate_id!r}")
    if not synthetic_control_mode:
        bad_cid = _find_banned_physical_token(candidate_id)
        if bad_cid is not None:
            raise ValueError(f"Production reducer rejected candidate_id containing non-physical token {bad_cid!r}: {candidate_id!r}")

    if "h11" not in manifest:
        raise ValueError("Manifest missing mandatory native-int h11 (#4066/#4067)")
    h11_manifest = manifest["h11"]
    if type(h11_manifest) is not int or h11_manifest <= 1:
        raise ValueError(f"Manifest h11 must be native int > 1, got {h11_manifest!r}")

    upstream_bound = False
    bound_fan_sha: str | None = None
    bound_s_type: str | None = None
    bound_source_handoff_sha: str | None = None

    if allow_synthetic_expected_h11 is None:
        # Bind (candidate_id, primal_fan_sha256, S_type, source_handoff_sha256) to code-pinned upstream geometry!
        fan_sha = manifest.get("primal_fan_sha256")
        s_type = manifest.get("S_type")
        src_sha = manifest.get("source_handoff_sha256")
        if not _is_valid_sha256(fan_sha):
            raise ValueError(f"Manifest missing valid 64-hex primal_fan_sha256 for upstream geometry binding: {fan_sha!r}")
        if not isinstance(s_type, str) or not s_type:
            raise ValueError(f"Manifest missing valid S_type for upstream geometry binding: {s_type!r}")
        if not _is_valid_sha256(src_sha):
            raise ValueError(f"Manifest missing valid 64-hex source_handoff_sha256: {src_sha!r}")

        reg = geometry_registry if geometry_registry is not None else load_pinned_upstream_geometry_registry(scratch_root)
        reg_key = (candidate_id, fan_sha, s_type)
        if reg_key not in reg:
            raise ValueError(
                f"Candidate geometry key {reg_key!r} not found in code-pinned upstream geometry registry (#4067/#4176/#4273)"
            )
        reg_entry = reg[reg_key]
        if src_sha != reg_entry["source_handoff_sha256"]:
            raise ValueError(
                f"Manifest source_handoff_sha256 ({src_sha}) != pinned upstream ({reg_entry['source_handoff_sha256']})"
            )
        h11 = int(reg_entry["h11"])
        if h11_manifest != h11:
            raise ValueError(
                f"Manifest h11 ({h11_manifest}) disagrees with pinned upstream geometry h11 ({h11}) for {candidate_id!r}"
            )
        upstream_bound = True
        bound_fan_sha = fan_sha
        bound_s_type = s_type
        bound_source_handoff_sha = src_sha
    else:
        if type(allow_synthetic_expected_h11) is not int or allow_synthetic_expected_h11 <= 1:
            raise ValueError(f"allow_synthetic_expected_h11 must be native int > 1, got {allow_synthetic_expected_h11!r}")
        if h11_manifest != allow_synthetic_expected_h11:
            raise ValueError(
                f"Manifest h11 ({h11_manifest}) != allow_synthetic_expected_h11 ({allow_synthetic_expected_h11})"
            )
        h11 = allow_synthetic_expected_h11

    trusted_root: dict[str, Any] | None = None
    verified_phys_evidence_shas: dict[str, str] | None = None
    if not synthetic_control_mode:
        trusted_root = _trusted_root if _trusted_root is not None else load_trusted_production_root()
        assert bound_fan_sha is not None
        verified_phys_evidence_shas = _verify_physical_base_gates_against_evidence(
            candidate_id=candidate_id,
            bound_fan_sha=bound_fan_sha,
            manifest=manifest,
            base_physics_gates=base_physics_gates,
            physical_evidence_blobs=physical_evidence_blobs,
            pinned_physical_shas=trusted_root["physical_evidence_sha256"],
        )

    derived_bulk_modes = h11 - 1
    expected_bulk_modes = manifest.get("expected_bulk_modes")
    if type(expected_bulk_modes) is not int or expected_bulk_modes != derived_bulk_modes:
        raise ValueError(
            f"Manifest expected_bulk_modes ({expected_bulk_modes!r}) != upstream h11 - 1 ({derived_bulk_modes})"
        )

    expected_sol_sha = manifest.get("solution_sha256")
    if not _is_valid_sha256(expected_sol_sha):
        raise ValueError(f"Invalid manifest solution_sha256: {expected_sol_sha!r}")
    actual_sol_sha = hashlib.sha256(solution_bytes).hexdigest()
    if actual_sol_sha != expected_sol_sha:
        raise ValueError(f"Solution bytes SHA mismatch: {actual_sol_sha} != {expected_sol_sha}")

    exp_corr_shas = manifest.get("expected_corridor_evidence_sha256")
    if not isinstance(exp_corr_shas, dict):
        raise ValueError("Manifest expected_corridor_evidence_sha256 must be a dict")
    for cid, csha in exp_corr_shas.items():
        if cid not in REQUIRED_NON_AXION_CORRIDORS:
            raise ValueError(f"Unknown corridor_id in manifest expected_corridor_evidence_sha256: {cid!r}")
        if not _is_valid_sha256(csha):
            raise ValueError(f"Invalid corridor SHA for {cid!r}: {csha!r}")

    solution = loads_strict_json_decimal(solution_bytes.decode("utf-8"))
    if not isinstance(solution, dict):
        raise ValueError("Solution JSON must be an object")
    if synthetic_control_mode:
        if solution.get("control_classification") != SYNTHETIC_CONTROL_CLASSIFICATION:
            raise ValueError(
                "Synthetic control reducer requires solution control_classification == "
                f"{SYNTHETIC_CONTROL_CLASSIFICATION!r}, got {solution.get('control_classification')!r}"
            )
    else:
        _require_physical_classification(solution, "solution")
    if solution.get("candidate_id") != candidate_id:
        raise ValueError("Solution candidate_id does not match manifest candidate_id")
    if solution.get("expected_bulk_modes") != expected_bulk_modes:
        raise ValueError("Solution expected_bulk_modes does not match manifest expected_bulk_modes")

    mode_certs = solution.get("mode_certificates")
    if not isinstance(mode_certs, list):
        raise ValueError("Solution mode_certificates must be a list")

    bhsr_gate = load_pinned_bhsr_gate_exact(bhsr_owner_dir)

    seen_ids: set[int] = set()
    decisive_excluded_modes: list[dict[str, Any]] = []
    unverified_modes_held_open: list[int] = []
    verified_surviving_modes: list[int] = []
    flagged_sensitivity_modes: list[int] = []

    for rec in mode_certs:
        if not isinstance(rec, dict):
            raise TypeError("Every mode_certificates entry must be a dict")
        mid = rec.get("mode_id")
        if type(mid) is not int or not (0 <= mid < expected_bulk_modes):
            raise ValueError(f"Invalid mode_id (expected int in 0..{expected_bulk_modes - 1}): {mid!r}")
        if mid in seen_ids:
            raise ValueError(f"Duplicate mode_id in solution mode_certificates: {mid}")
        seen_ids.add(mid)

        sv = rec.get("scope_verified")
        if type(sv) is not bool:
            raise TypeError(f"mode {mid} scope_verified must be strictly bool")
        ev = rec.get("scope_evidence")
        scope_ev_ok = isinstance(ev, dict) and all(ev.get(flag) is True for flag in REQUIRED_SCOPE_EVIDENCE_FLAGS)

        if sv is not True or not scope_ev_ok:
            unverified_modes_held_open.append(mid)
            continue

        if not synthetic_control_mode:
            # Production path (#9100): scope_verified=True MUST bind a digest-verified physical certificate blob!
            assert isinstance(ev, dict)
            cert_sha = ev.get("certificate_sha256")
            prov_ref = ev.get("provenance_commit_ref")
            if not _is_valid_sha256(cert_sha):
                raise ValueError(
                    f"Production mode {mid} scope_evidence missing valid 64-hex certificate_sha256 (#9100)"
                )
            if not _is_valid_commit_ref(prov_ref):
                raise ValueError(
                    f"Production mode {mid} scope_evidence missing valid provenance_commit_ref (#9100)"
                )
            if not isinstance(scope_certificate_blobs, dict) or cert_sha not in scope_certificate_blobs:
                raise ValueError(
                    f"Production mode {mid} missing digest-bound scope_certificate_blobs[{cert_sha!r}] (#9100)"
                )
            cblob = scope_certificate_blobs[cert_sha]
            if not isinstance(cblob, (bytes, bytearray)):
                raise TypeError(f"scope_certificate_blobs[{cert_sha!r}] must be bytes")
            actual_csha = hashlib.sha256(bytes(cblob)).hexdigest()
            if actual_csha != cert_sha:
                raise ValueError(f"Mode {mid} scope certificate SHA mismatch: {actual_csha} != {cert_sha}")
            cdoc_scope = loads_strict_json_decimal(bytes(cblob).decode("utf-8"))
            if not isinstance(cdoc_scope, dict):
                raise ValueError(f"Mode {mid} scope certificate must be a JSON object")
            _require_physical_classification(cdoc_scope, f"mode {mid} scope certificate")
            if cdoc_scope.get("candidate_id") != candidate_id or cdoc_scope.get("mode_id") != mid:
                raise ValueError(f"Mode {mid} scope certificate candidate_id/mode_id mismatch (#9100)")
            if cdoc_scope.get("provenance_commit_ref") != prov_ref:
                raise ValueError(f"Mode {mid} scope certificate provenance_commit_ref mismatch (#9100)")
            if not all(cdoc_scope.get(flag) is True for flag in REQUIRED_SCOPE_EVIDENCE_FLAGS):
                raise ValueError(f"Mode {mid} scope certificate does not certify all required scope flags (#9100)")

        replayed = evaluate_bhsr_exact_rational(rec["m_a_eV"], rec["f_pert_GeV"], gate=bhsr_gate)
        rep_status = replayed["status"]
        if "bhsr_status" in rec:
            claimed = rec["bhsr_status"]
            if claimed not in VALID_BHSR_MODE_STATUSES:
                raise ValueError(f"mode {mid} invalid bhsr_status: {claimed!r}")
            if claimed != rep_status:
                raise ValueError(
                    f"mode {mid} claimed bhsr_status={claimed!r} disagrees with exact-rational replay={rep_status!r}"
                )

        if rep_status == "EXCLUDED_95":
            decisive_excluded_modes.append(
                {"mode_id": mid, "exact_excluding_bhs": replayed["exact_excluding_bhs"]}
            )
        elif rep_status == "WITHIN_SCREEN":
            verified_surviving_modes.append(mid)
        elif rep_status == "FLAGGED_SENSITIVITY":
            flagged_sensitivity_modes.append(mid)
        else:
            unverified_modes_held_open.append(mid)

    # Verify Layer-2 corridor evidence blobs against Layer-3 manifest SHA pins & Layer-1 solution_sha256
    if not isinstance(corridor_evidence_blobs, dict):
        raise TypeError("corridor_evidence_blobs must be a dict[str, bytes]")
    decisive_excluded_corridors: list[str] = []
    verified_surviving_corridors: set[str] = set()
    corridors_held_open: list[str] = []
    verified_corridor_owner_shas: dict[str, str] = {}

    for cid, blob in corridor_evidence_blobs.items():
        if cid not in REQUIRED_NON_AXION_CORRIDORS:
            raise ValueError(f"Anonymous or unknown corridor blob rejected: {cid!r}")
        if cid not in exp_corr_shas:
            raise ValueError(f"Corridor {cid!r} not pinned in manifest expected_corridor_evidence_sha256")
        if not isinstance(blob, (bytes, bytearray)):
            raise TypeError(f"Corridor {cid!r} blob must be bytes")
        blob_sha = hashlib.sha256(bytes(blob)).hexdigest()
        if blob_sha != exp_corr_shas[cid]:
            raise ValueError(f"Corridor {cid!r} evidence SHA mismatch: {blob_sha} != {exp_corr_shas[cid]}")
        cdoc = loads_strict_json_decimal(bytes(blob).decode("utf-8"))
        if not isinstance(cdoc, dict):
            raise ValueError(f"Corridor {cid!r} evidence JSON must be an object")
        if not synthetic_control_mode:
            _require_physical_classification(cdoc, f"corridor {cid}")
        if cdoc.get("corridor_id") != cid:
            raise ValueError(f"Corridor evidence corridor_id mismatch: {cdoc.get('corridor_id')!r} != {cid!r}")
        if cdoc.get("candidate_id") != candidate_id:
            raise ValueError(f"Corridor {cid!r} candidate_id mismatch")
        if cdoc.get("solution_sha256") != actual_sol_sha:
            raise ValueError(f"Corridor {cid!r} solution_sha256 does not bind Layer-1 solution_sha256")
        ver = cdoc.get("verified")
        if type(ver) is not bool:
            raise TypeError(f"Corridor {cid!r} verified must be strictly bool")
        cst = cdoc.get("status")
        if cst not in ("EXCLUDED", "SURVIVES_DAY0", "OPEN", "NOT_APPLICABLE"):
            raise ValueError(f"Corridor {cid!r} invalid status: {cst!r}")
        if ver is not True:
            corridors_held_open.append(cid)
            continue
        if not synthetic_control_mode:
            # Production path (#9100): verified=True corridor MUST bind digest-verified physical owner evidence!
            own_sha = cdoc.get("owner_evidence_sha256")
            own_ref = cdoc.get("owner_commit_ref")
            own_lane = cdoc.get("owner_lane")
            if not _is_valid_sha256(own_sha):
                raise ValueError(f"Production corridor {cid!r} missing valid 64-hex owner_evidence_sha256 (#9100)")
            if not _is_valid_commit_ref(own_ref):
                raise ValueError(f"Production corridor {cid!r} missing valid owner_commit_ref (#9100)")
            if not isinstance(own_lane, str) or not own_lane or _find_banned_physical_token(own_lane) is not None:
                raise ValueError(f"Production corridor {cid!r} missing valid physical owner_lane: {own_lane!r} (#9100)")
            if not isinstance(corridor_owner_blobs, dict) or cid not in corridor_owner_blobs:
                raise ValueError(f"Production corridor {cid!r} missing digest-bound corridor_owner_blobs[{cid!r}] (#9100)")
            oblob = corridor_owner_blobs[cid]
            if not isinstance(oblob, (bytes, bytearray)):
                raise TypeError(f"corridor_owner_blobs[{cid!r}] must be bytes")
            actual_osha = hashlib.sha256(bytes(oblob)).hexdigest()
            if actual_osha != own_sha:
                raise ValueError(f"Corridor {cid!r} owner evidence SHA mismatch: {actual_osha} != {own_sha}")
            odoc = loads_strict_json_decimal(bytes(oblob).decode("utf-8"))
            if not isinstance(odoc, dict):
                raise ValueError(f"Corridor {cid!r} owner evidence must be a JSON object")
            _reject_banned_markers_in_artifact(odoc, f"corridor {cid} owner evidence")
            verified_corridor_owner_shas[cid] = actual_osha
        if cst == "EXCLUDED":
            decisive_excluded_corridors.append(cid)
        elif cst == "SURVIVES_DAY0":
            verified_surviving_corridors.add(cid)
        else:
            corridors_held_open.append(cid)

    # Production trust-root closure (#11469/#11480/#11504/#11509): bind manifest, solution, corridor,
    # and corridor-owner digests to the frozen AMD-06 trusted governance layer before computing Link-4 gates.
    if not synthetic_control_mode:
        assert trusted_root is not None
        pinned_sol_sha = trusted_root["solution_sha256"]
        pinned_corr_shas = trusted_root["expected_corridor_evidence_sha256"]
        pinned_owner_shas = trusted_root["expected_corridor_owner_evidence_sha256"]
        pinned_man_sha = trusted_root["expected_manifest_sha256"]
        if actual_sol_sha != pinned_sol_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged solution SHA-256: "
                f"{actual_sol_sha} != trusted {pinned_sol_sha} (#11469/#11480/#11504)"
            )
        if exp_corr_shas != pinned_corr_shas:
            raise ValueError(
                "Production reducer rejected unpinned/forged corridor evidence SHA-256 map (#11469/#11480/#11504)"
            )
        for cid, actual_osha in verified_corridor_owner_shas.items():
            if pinned_owner_shas.get(cid) != actual_osha:
                raise ValueError(
                    f"Production reducer rejected unpinned/forged corridor {cid!r} owner SHA-256: "
                    f"{actual_osha} != trusted {pinned_owner_shas.get(cid)!r} (#11480)"
                )
        if actual_manifest_sha != pinned_man_sha or expected_manifest_sha256 != pinned_man_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged manifest SHA-256: "
                f"{actual_manifest_sha} != trusted {pinned_man_sha} (#11469/#11480/#11504)"
            )

    # Check if any manifest-pinned corridor blob was omitted
    missing_pinned_blobs = sorted(set(exp_corr_shas.keys()) - set(corridor_evidence_blobs.keys()))
    corridor_excluded = len(decisive_excluded_corridors) > 0
    corridors_all_survive = (
        verified_surviving_corridors == REQUIRED_NON_AXION_CORRIDORS
        and len(corridors_held_open) == 0
        and len(missing_pinned_blobs) == 0
    )

    any_excluded = bool(len(decisive_excluded_modes) > 0 or corridor_excluded)
    full_mode_ledger = len(mode_certs) == expected_bulk_modes and len(seen_ids) == expected_bulk_modes
    all_modes_and_corridors_survive = bool(
        (not any_excluded)
        and full_mode_ledger
        and len(verified_surviving_modes) == expected_bulk_modes
        and len(flagged_sensitivity_modes) == 0
        and len(unverified_modes_held_open) == 0
        and corridors_all_survive
    )

    gates = {k: base_physics_gates[k] for k in REQUIRED_GATES if not k.startswith("link4_")}
    gates["link4_any_mode_or_corridor_excluded"] = any_excluded
    gates["link4_all_73_modes_and_corridors_survives_day0"] = all_modes_and_corridors_survive

    out = reduce_b8b_verdict(task_status, gates)
    audit_block: dict[str, Any] = {
        "control_only": synthetic_control_mode,
        "candidate_id": candidate_id,
        "upstream_geometry_registry_bound": upstream_bound,
        "primal_fan_sha256": bound_fan_sha,
        "S_type": bound_s_type,
        "source_handoff_sha256": bound_source_handoff_sha,
        "h11_derived": h11,
        "expected_bulk_modes": expected_bulk_modes,
        "frozen_73mod_scope_match": expected_bulk_modes == 73,
        "manifest_sha256": actual_manifest_sha,
        "solution_sha256": actual_sol_sha,
        "bhsr_owner_gate_sha256": PINNED_BHSR_DESIGN_GATE_SHA256,
        "bhsr_owner_verdict_sha256": PINNED_BHSR_VERDICT_PY_SHA256,
        "bhsr_evaluation_method": "exact_rational_direct_bhsr_v1",
        "n_mode_rows": len(mode_certs),
        "full_mode_ledger": full_mode_ledger,
        "decisive_excluded_modes": sorted(decisive_excluded_modes, key=lambda x: x["mode_id"]),
        "unverified_modes_held_open": sorted(unverified_modes_held_open),
        "flagged_sensitivity_mode_ids": sorted(flagged_sensitivity_modes),
        "verified_surviving_mode_count": len(verified_surviving_modes),
        "decisive_excluded_corridor_ids": sorted(decisive_excluded_corridors),
        "corridors_all_survive": corridors_all_survive,
        "missing_surviving_corridor_ids": sorted(REQUIRED_NON_AXION_CORRIDORS - verified_surviving_corridors),
        "missing_pinned_corridor_blobs": missing_pinned_blobs,
    }
    if verified_phys_evidence_shas is not None:
        audit_block["verified_physical_evidence_sha256"] = verified_phys_evidence_shas
        audit_block["trusted_governance_amendment_sha256"] = (
            PINNED_AMD06_TRUST_ROOT_SHA256 if _trusted_root is None else None
        )
        audit_block["trusted_root_override"] = _trusted_root is not None

    if synthetic_control_mode:
        return {
            "control_only": True,
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "production_verdict_claimed": False,
            "synthetic_control_verdict": out["verdict"],
            "synthetic_gate_5_credit": out["gate_5_credit"],
            "synthetic_link3_full_pass_flag": out["link3_full_pass_claimed"],
            "synthetic_link4_day0_pass_flag": out["link4_day0_pass_claimed"],
            "synthetic_verdict_reason": out["reason"],
            "acyclic_manifest_audit": audit_block,
        }

    out["control_only"] = False
    out["control_classification"] = PHYSICAL_VACUUM_CLASSIFICATION
    out["acyclic_manifest_audit"] = audit_block
    return out


def reduce_b8b_from_acyclic_manifest(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    physical_evidence_blobs: dict[str, bytes] | None = None,
    scope_certificate_blobs: dict[str, bytes] | None = None,
    corridor_owner_blobs: dict[str, bytes] | None = None,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    geometry_registry: dict[tuple[str, str, str], dict[str, Any]] | None = None,
    bhsr_owner_dir: Path | None = None,
) -> dict[str, Any]:
    """Production fail-closed acyclic 3-layer byte-bound Link 4 ledger reducer (#3637-#4273, #9100).

    Strictly enforces PHYSICAL_VACUUM_CANDIDATE classification across manifest, solution, scope
    certificates, and corridor blobs; rejects all synthetic/control/mock/proxy markers; binds
    `(candidate_id, primal_fan_sha256, S_type, source_handoff_sha256)` to the SHA-256-verified
    code-pinned upstream geometry registry; cross-checks `base_physics_gates` against digest-bound
    `physical_evidence_blobs` (H1/H2/H3); and requires digest-bound physical provenance blobs for
    every `scope_verified=True` mode and every `verified=True` corridor.
    """
    return _reduce_b8b_acyclic_manifest_core(
        task_status=task_status,
        base_physics_gates=base_physics_gates,
        manifest_bytes=manifest_bytes,
        expected_manifest_sha256=expected_manifest_sha256,
        solution_bytes=solution_bytes,
        corridor_evidence_blobs=corridor_evidence_blobs,
        synthetic_control_mode=False,
        physical_evidence_blobs=physical_evidence_blobs,
        scope_certificate_blobs=scope_certificate_blobs,
        corridor_owner_blobs=corridor_owner_blobs,
        scratch_root=scratch_root,
        geometry_registry=geometry_registry,
        allow_synthetic_expected_h11=None,
        bhsr_owner_dir=bhsr_owner_dir,
    )


def reduce_b8b_synthetic_control_from_acyclic_manifest(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    geometry_registry: dict[tuple[str, str, str], dict[str, Any]] | None = None,
    allow_synthetic_expected_h11: int | None = None,
    bhsr_owner_dir: Path | None = None,
) -> dict[str, Any]:
    """Explicitly separated non-production synthetic pipeline verification entry point (#9100).

    Requires `control_classification == SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM` on
    both manifest and solution, exercises the full cryptographic SHA-256 / upstream-geometry /
    exact-rational BHSR pipeline, and NEVER emits untagged production `verdict` or `gate_5_credit`
    keys (`control_only=True`, `production_verdict_claimed=False`).
    """
    return _reduce_b8b_acyclic_manifest_core(
        task_status=task_status,
        base_physics_gates=base_physics_gates,
        manifest_bytes=manifest_bytes,
        expected_manifest_sha256=expected_manifest_sha256,
        solution_bytes=solution_bytes,
        corridor_evidence_blobs=corridor_evidence_blobs,
        synthetic_control_mode=True,
        scratch_root=scratch_root,
        geometry_registry=geometry_registry,
        allow_synthetic_expected_h11=allow_synthetic_expected_h11,
        bhsr_owner_dir=bhsr_owner_dir,
    )
