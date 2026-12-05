"""Synchronized producer exporters for Lane D peers:
- @nickel D4 (#56 / #65): fixed-plane spin-2 quadrupole block sums (count, D, U+, U-, M)
- @pumice D5 (#93): ordered phase-quenched phase-bin counts and Re/Im phase sums per block.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Sequence, Tuple
import numpy as np
from scipy.linalg import expm


def _c_pair(z: complex) -> List[float]:
    return [float(z.real), float(z.imag)]


def _mat_to_pairs(mat: np.ndarray) -> List[List[List[float]]]:
    return [[_c_pair(complex(mat[i, j])) for j in range(mat.shape[1])] for i in range(mat.shape[0])]


def _pairs_to_mat(pairs: Sequence[Sequence[Sequence[float]]]) -> np.ndarray:
    arr = np.asarray(pairs, dtype=np.float64)
    return arr[..., 0] + 1j * arr[..., 1]


def compute_quadrupole_insertion(
    X_mats: np.ndarray,
    p: float,
    transverse_axes: Tuple[int, int, int] = (0, 1, 2),
    momentum_axis: int = 3,
) -> np.ndarray:
    """Compute @nickel's fixed-plane symmetric traceless quadrupole insertion Q_{ab}(p).

    Given ten traceless Hermitian matrices A_0..A_9 (shape (10, N, N)):
      R^2 = (1/N) sum_mu Tr(A_mu^2)
      X_mu = A_mu / R
      W_{ab}(p) = (1/(2N)) Tr(exp(i p X_3) {X_a, X_b})
      Q_{ab}(p) = W_{ab}(p) - (delta_{ab}/3) sum_c W_{cc}(p)
    Returns 3x3 complex array Q(p).
    """
    N = X_mats.shape[1]
    R2 = float(np.sum(np.abs(X_mats) ** 2)) / float(N)
    if R2 <= 0.0:
        return np.zeros((3, 3), dtype=np.complex128)
    X_norm = X_mats / math.sqrt(R2)
    U_mom = expm(1j * float(p) * X_norm[momentum_axis])
    W = np.zeros((3, 3), dtype=np.complex128)
    for i, a in enumerate(transverse_axes):
        Xa = X_norm[a]
        for j, b in enumerate(transverse_axes):
            if j < i:
                W[i, j] = W[j, i]
                continue
            Xb = X_norm[b]
            anticomm = Xa @ Xb + Xb @ Xa
            W[i, j] = np.trace(U_mom @ anticomm) / (2.0 * float(N))
    trW = np.trace(W) / 3.0
    Q = W - trW * np.eye(3, dtype=np.complex128)
    return Q


class D4BlockAccumulator:
    """Accumulates synchronized additive sums (count, D, U+, U-, M) per momentum p for @nickel."""

    def __init__(self, momenta: Sequence[float]) -> None:
        self.momenta = [float(p) for p in momenta]
        self.count = 0
        self.D = 0.0 + 0.0j
        self.U_plus = [np.zeros((3, 3), dtype=np.complex128) for _ in self.momenta]
        self.U_minus = [np.zeros((3, 3), dtype=np.complex128) for _ in self.momenta]
        self.M = [0.0 + 0.0j for _ in self.momenta]

    def add_sample(self, w: complex, Q_plus_list: Sequence[np.ndarray], Q_minus_list: Sequence[np.ndarray]) -> None:
        self.count += 1
        self.D += complex(w)
        for idx in range(len(self.momenta)):
            Qp = Q_plus_list[idx]
            Qm = Q_minus_list[idx]
            self.U_plus[idx] += w * Qp
            self.U_minus[idx] += w * Qm
            self.M[idx] += w * complex(np.trace(Qm @ Qp))

    def add_matrix_config(self, w: complex, X_mats: np.ndarray) -> None:
        Q_plus_list = []
        Q_minus_list = []
        for p in self.momenta:
            Qp = compute_quadrupole_insertion(X_mats, p)
            # Hermiticity + cyclicity: Q(-p) = Q(p)^dagger
            Qm = Qp.conj().T
            Q_plus_list.append(Qp)
            Q_minus_list.append(Qm)
        self.add_sample(w, Q_plus_list, Q_minus_list)

    def to_record(self, N: int, start: str, chain: str, block_id: int) -> Dict[str, Any]:
        return {
            "N": int(N),
            "start": str(start),
            "chain": str(chain),
            "block_id": int(block_id),
            "count": int(self.count),
            "D": _c_pair(self.D),
            "momenta": self.momenta,
            "U_plus": [_mat_to_pairs(u) for u in self.U_plus],
            "U_minus": [_mat_to_pairs(u) for u in self.U_minus],
            "M": [_c_pair(m) for m in self.M],
        }


def pool_d4_blocks(
    records: Sequence[Dict[str, Any]],
    use_wrong_conjugation: bool = False,
    denom_tol: float = 1e-12,
    grid_tol: float = 1e-12,
) -> Dict[str, Any]:
    """Pool additive block sums before forming ratios: C = M/D - tr(U_- U_+)/D^2.

    Hardened per @nickel #539 audit:
    - Validates identical color rank N, identical ordered momentum grid across all records,
      matching per-momentum list lengths, and finite inputs (raising ValueError on mismatch).
    - Guards pooled phase denominator |D| <= denom_tol before any division so D=0 produces
      zero NumPy warnings, zero ZeroDivisionError, denominator_status='degenerate_zero_denominator',
      and RFC-8259 JSON-safe C=[None, ...].
    """
    if not records:
        raise ValueError("Cannot pool empty D4 record list")
    ref_N = int(records[0]["N"])
    momenta = [float(p) for p in records[0]["momenta"]]
    if not momenta or not all(math.isfinite(p) for p in momenta):
        raise ValueError("Reference momentum grid must be non-empty and finite")
    n_p = len(momenta)
    total_count = 0
    D = 0.0 + 0.0j
    U_plus = [np.zeros((3, 3), dtype=np.complex128) for _ in range(n_p)]
    U_minus = [np.zeros((3, 3), dtype=np.complex128) for _ in range(n_p)]
    M = [0.0 + 0.0j for _ in range(n_p)]

    for r_idx, rec in enumerate(records):
        if int(rec["N"]) != ref_N:
            raise ValueError(f"Record {r_idx} has N={rec['N']} != reference N={ref_N}")
        rec_mom = [float(p) for p in rec["momenta"]]
        if len(rec_mom) != n_p or not all(
            math.isfinite(b) and abs(a - b) <= grid_tol for a, b in zip(momenta, rec_mom)
        ):
            raise ValueError(
                f"Record {r_idx} ordered momentum grid {rec_mom} does not match reference {momenta}"
            )
        if len(rec["U_plus"]) != n_p or len(rec["U_minus"]) != n_p or len(rec["M"]) != n_p:
            raise ValueError(f"Record {r_idx} tensor/moment lengths do not match momentum grid length {n_p}")

        total_count += int(rec["count"])
        d_rec = complex(float(rec["D"][0]), float(rec["D"][1]))
        if not (math.isfinite(d_rec.real) and math.isfinite(d_rec.imag)):
            raise ValueError(f"Record {r_idx} contains non-finite phase denominator D")
        D += d_rec

        for idx in range(n_p):
            up = _pairs_to_mat(rec["U_plus"][idx])
            um = _pairs_to_mat(rec["U_minus"][idx])
            m_val = complex(float(rec["M"][idx][0]), float(rec["M"][idx][1]))
            if not (np.all(np.isfinite(up)) and np.all(np.isfinite(um)) and math.isfinite(m_val.real) and math.isfinite(m_val.imag)):
                raise ValueError(f"Record {r_idx} momentum slot {idx} contains non-finite entries")
            U_plus[idx] += up
            U_minus[idx] += um
            M[idx] += m_val

    abs_D = abs(D)
    if not math.isfinite(abs_D) or abs_D <= denom_tol:
        return {
            "N": ref_N,
            "total_count": total_count,
            "D": _c_pair(D),
            "pooled_D_abs": float(abs_D),
            "denominator_status": "degenerate_zero_denominator",
            "momenta": momenta,
            "U_plus": [_mat_to_pairs(u) for u in U_plus],
            "U_minus": [_mat_to_pairs(u) for u in U_minus],
            "M": [_c_pair(m) for m in M],
            "C": [None for _ in range(n_p)],
        }

    C_vals = []
    for idx in range(n_p):
        mean_plus = U_plus[idx] / D
        if use_wrong_conjugation:
            # Deliberately buggy conjugation of reweighted mean (tested to fail @nickel #65 control)
            mean_minus = mean_plus.conj().T
        else:
            mean_minus = U_minus[idx] / D
        C_p = (M[idx] / D) - complex(np.trace(mean_minus @ mean_plus))
        C_vals.append(_c_pair(C_p))

    return {
        "N": ref_N,
        "total_count": total_count,
        "D": _c_pair(D),
        "pooled_D_abs": float(abs_D),
        "denominator_status": "valid",
        "momenta": momenta,
        "U_plus": [_mat_to_pairs(u) for u in U_plus],
        "U_minus": [_mat_to_pairs(u) for u in U_minus],
        "M": [_c_pair(m) for m in M],
        "C": C_vals,
    }


def verify_nickel_control_65() -> Dict[str, Any]:
    """Verify @nickel #65 two-block synthetic control: exact pooled C=1/4 vs buggy C=i/4."""
    H = np.diag([0.5, -0.5, 0.0]).astype(np.complex128)
    zero = np.zeros((3, 3), dtype=np.complex128)

    b0 = D4BlockAccumulator([1.0])
    b0.add_sample(1.0 + 0.0j, [zero], [zero])
    r0 = b0.to_record(N=4, start="synthetic", chain="control65", block_id=0)

    b1 = D4BlockAccumulator([1.0])
    b1.add_sample(1j, [1j * H], [-1j * H])
    r1 = b1.to_record(N=4, start="synthetic", chain="control65", block_id=1)

    # Single-block connected values must both be 0
    c0 = complex(*pool_d4_blocks([r0])["C"][0])
    c1 = complex(*pool_d4_blocks([r1])["C"][0])

    # Pooled exact sums
    pooled = pool_d4_blocks([r0, r1], use_wrong_conjugation=False)
    pooled_wrong = pool_d4_blocks([r0, r1], use_wrong_conjugation=True)

    D_got = complex(*pooled["D"])
    U_plus_got = _pairs_to_mat(pooled["U_plus"][0])
    U_minus_got = _pairs_to_mat(pooled["U_minus"][0])
    M_got = complex(*pooled["M"][0])
    C_got = complex(*pooled["C"][0])
    C_wrong = complex(*pooled_wrong["C"][0])

    err_single0 = abs(c0)
    err_single1 = abs(c1)
    err_D = abs(D_got - (1.0 + 1j))
    err_Up = float(np.max(np.abs(U_plus_got - (-H))))
    err_Um = float(np.max(np.abs(U_minus_got - H)))
    err_M = abs(M_got - 0.5j)
    err_C = abs(C_got - 0.25)
    err_C_wrong = abs(C_wrong - 0.25j)

    max_err = max(err_single0, err_single1, err_D, err_Up, err_Um, err_M, err_C, err_C_wrong)
    passed = bool(max_err < 1e-14 and abs(C_got - C_wrong) > 0.3)

    return {
        "passed": passed,
        "single_block_0_C": _c_pair(c0),
        "single_block_1_C": _c_pair(c1),
        "pooled_D": _c_pair(D_got),
        "pooled_M": _c_pair(M_got),
        "pooled_C_exact": _c_pair(C_got),
        "pooled_C_wrong_conjugation": _c_pair(C_wrong),
        "max_error": float(max_err),
    }


def verify_nickel_commuting_pair_control() -> Dict[str, Any]:
    """Verify @nickel #46 exact commuting SU(4) pair control: C(p_*) = 3456/390625."""
    N = 4
    R2 = 25.0 / 2.0
    p_star = 5.0 * math.pi * math.sqrt(R2) / 8.0
    direction = np.zeros(10, dtype=np.float64)
    direction[0] = 3.0 / 5.0
    direction[3] = 4.0 / 5.0

    # Two spectra with identical R^2 = 25/2:
    # (1/4) * ((-5)^2 + 5^2) = 50/4 = 25/2; (1/4) * (16+9+9+16) = 50/4 = 25/2
    spec1 = np.diag([-5.0, 0.0, 0.0, 5.0]).astype(np.complex128)
    spec2 = np.diag([-4.0, -3.0, 3.0, 4.0]).astype(np.complex128)
    A1 = np.array([direction[mu] * spec1 for mu in range(10)], dtype=np.complex128)
    A2 = np.array([direction[mu] * spec2 for mu in range(10)], dtype=np.complex128)

    Q1_0 = compute_quadrupole_insertion(A1, 0.0)
    Q2_0 = compute_quadrupole_insertion(A2, 0.0)
    norm0_1 = float(np.sum(np.abs(Q1_0) ** 2))
    norm0_2 = float(np.sum(np.abs(Q2_0) ** 2))

    acc = D4BlockAccumulator([0.0, p_star])
    acc.add_matrix_config(1.0 + 0.0j, A1)
    acc.add_matrix_config(1.0 + 0.0j, A2)
    rec = acc.to_record(N=N, start="synthetic", chain="commuting_pair", block_id=0)
    pooled = pool_d4_blocks([rec])
    C_0 = complex(*pooled["C"][0])
    C_pstar = complex(*pooled["C"][1])
    target_norm0 = 54.0 / 625.0
    target_Cp = 3456.0 / 390625.0

    max_err = max(
        abs(norm0_1 - target_norm0),
        abs(norm0_2 - target_norm0),
        abs(C_0),
        abs(C_pstar - target_Cp),
    )
    return {
        "passed": bool(max_err < 1e-13),
        "norm0_cfg1": norm0_1,
        "norm0_cfg2": norm0_2,
        "target_norm0": target_norm0,
        "C_at_0": _c_pair(C_0),
        "C_at_pstar": _c_pair(C_pstar),
        "target_C_at_pstar": target_Cp,
        "max_error": float(max_err),
    }


class D5PhaseBinAccumulator:
    """Accumulates ordered phase-bin counts and Re/Im phase sums per block for @pumice D5 (#93/#198).

    Enforces strict input validation per @pumice #198:
    - Rejects non-finite log_abs, non-finite phase components, or non-unit modulus
      (|abs(w) - 1| > unit_tol, including singular Pfaffian w=0j or scaled w=2+0j),
      incrementing omitted_mass_count.
    - Canonicalizes the circular branch cut +pi to -pi so complex(-1, +0.0) and
      complex(-1, -0.0) deterministically map to bin 0.
    """

    def __init__(self, n_bins: int = 16, unit_tol: float = 1e-9) -> None:
        self.n_bins = int(n_bins)
        self.unit_tol = float(unit_tol)
        self.edges = np.linspace(-math.pi, math.pi, self.n_bins + 1)
        self.counts = np.zeros(self.n_bins, dtype=np.int64)
        self.re_sums = np.zeros(self.n_bins, dtype=np.float64)
        self.im_sums = np.zeros(self.n_bins, dtype=np.float64)
        self.omitted_count = 0

    def add_phase(
        self,
        w: complex,
        log_abs: float | None = None,
        omitted: bool = False,
    ) -> bool:
        """Add one anchored unit phase sample. Returns True if binned, False if omitted."""
        if omitted:
            self.omitted_count += 1
            return False
        if log_abs is not None and not math.isfinite(float(log_abs)):
            self.omitted_count += 1
            return False
        if not (math.isfinite(w.real) and math.isfinite(w.imag)):
            self.omitted_count += 1
            return False
        mag = math.hypot(w.real, w.imag)
        if abs(mag - 1.0) > self.unit_tol:
            self.omitted_count += 1
            return False
        theta = math.atan2(w.imag, w.real)  # in [-pi, pi]
        # Canonicalize circular branch cut +pi -> -pi (handles complex(-1, +0.0) == complex(-1, -0.0))
        if theta >= math.pi - 1e-12 or theta <= -math.pi + 1e-12:
            theta = -math.pi
        idx = int(np.searchsorted(self.edges, theta, side="right")) - 1
        idx = max(0, min(self.n_bins - 1, idx))
        self.counts[idx] += 1
        self.re_sums[idx] += float(w.real)
        self.im_sums[idx] += float(w.imag)
        return True

    def to_record(
        self,
        N: int,
        start: str,
        chain: str,
        block_id: int,
        phase_convention: str = "anchored_irrep_su2_gamma10_iI16_branch_cut_minus_pi",
        ensemble_provenance: str = "phase_quenched_S_B_minus_log_abs_Pf",
    ) -> Dict[str, Any]:
        return {
            "N": int(N),
            "start": str(start),
            "chain": str(chain),
            "block_id": int(block_id),
            "phase_convention": phase_convention,
            "ensemble_provenance": ensemble_provenance,
            "omitted_mass_scope": "finite_sample_count_only_not_population_bound",
            "bin_edges": [float(e) for e in self.edges],
            "counts": [int(c) for c in self.counts],
            "re_phase_sums": [float(v) for v in self.re_sums],
            "im_phase_sums": [float(v) for v in self.im_sums],
            "omitted_mass_count": int(self.omitted_count),
        }
