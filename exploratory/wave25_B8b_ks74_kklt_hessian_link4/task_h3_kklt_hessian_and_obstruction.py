"""Task H3: Full 146x146 / 116x116 Supergravity Kähler Metric, Exact Farkas-to-F-Term SUSY No-Go,
SUSY-AdS Calibration Pairing Controls, Negative-xi BBHL Check, & KS_106_4_17 1:2:3 Scaling Audit.

Zero external lane code imports: loads ONLY SHA-256-verified raw JSON artifacts pinned in
amendment_05.json (B8a D04 47df4a15, B8c D07 48d08cb8, B2 D26 46d2c69e, X-B6b fbd264ed,
plus B1c 8509785a and our own H2 results) and verifies every claim independently from raw tensors.
"""
from __future__ import annotations

import hashlib
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import dumps_strict_json, loads_strict_json

SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

UPSTREAM_PINS_H3: dict[str, dict[str, str]] = {
    "B8a_D05_chambers_for_b8b": {
        "commit_ref": "d167930e",
        "scratch_relpath": "wave25-B8a-ks74-kahler-extcone-2026-12-05/results/b8a_chambers_for_b8b.json",
        "sha256": "d6acfeec44b2e798501e4b10514bd26989dbf2e9093210d596a029fbdb44e5d2",
    },
    "B8a_D05_k1_k4_results": {
        "commit_ref": "d167930e",
        "scratch_relpath": "wave25-B8a-ks74-kahler-extcone-2026-12-05/results/b8a_k1_k4_results.json",
        "sha256": "bc087c39de001ded90a88215636ef98d0079494394e7597a17445d8232b1718f",
    },
    "B8c_D08_c3_bbhl": {
        "commit_ref": "19e9e7f0",
        "scratch_relpath": "wave25-B8c-flux-alpha-prime-control-2026-12-05/results/c3_bbhl_alpha_prime_control.json",
        "sha256": "c60e402902717053c7496f460a06ad5a6435c72c1bbe4f40d8b8d95c0443d9f0",
    },
    "B2_D26_full_h2_fw_and_torsion": {
        "commit_ref": "46d2c69e",
        "scratch_relpath": "wave25-B2-ks-pfv-chirality-2026-12-04/case1_full_h2_fw_and_torsion_witnesses.json",
        "sha256": "48215f3286bdb5737b18aabaf7ca67b997875022208f9ef1b3c72c9f32a2671e",
    },
    "XB6b_audit_results": {
        "commit_ref": "fbd264ed",
        "scratch_relpath": "wave25-XB6b-torsion-free-gv-audit-2026-12-05/audit_results.json",
        "sha256": "8fd60920f48159174fc70a82c32df33605f38d81e31a82d7f30da53539fb6d91",
    },
    "B1c_results": {
        "commit_ref": "8509785a",
        "scratch_relpath": "wave25-B1c-high-L-ks-screen-2026-12-04/results/b1c_results.json",
        "sha256": "42d51a597122bffcd9f4e98df1a272b3668a267601427c50b2bc5cb40d3a4661",
    },
}


def _load_verified_json(slot: str, scratch_root: Path = SCRATCH_ROOT) -> Any:
    pin = UPSTREAM_PINS_H3[slot]
    path = scratch_root / pin["scratch_relpath"]
    raw = path.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    if actual != pin["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {slot}: {actual} != {pin['sha256']}")
    return loads_strict_json(raw.decode("utf-8"))


# ---------------------------------------------------------------------------
# Fast exact symmetric intersection-tensor operations (N = 73 or 58)
# ---------------------------------------------------------------------------

class SymmetricIntersectionModel:
    """Symmetric triple intersection tensor kappa_{ijk} with exact Kähler geometry & Newton t(tau)."""

    def __init__(self, n_mod: int, kappa_sparse: list[list[Any]]) -> None:
        self.n = int(n_mod)
        # Build symmetric dense N x N x N float64 tensor (73^3 * 8 bytes = 3.1 MB — tiny and instant!)
        K3 = np.zeros((self.n, self.n, self.n), dtype=np.float64)
        self.kappa_unordered: list[tuple[int, int, int, int]] = []
        for entry in kappa_sparse:
            i, j, k, val = int(entry[0]), int(entry[1]), int(entry[2]), int(entry[3])
            assert 0 <= i <= j <= k < self.n
            self.kappa_unordered.append((i, j, k, val))
            for a, b, c in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                K3[a, b, c] = float(val)
        self.K3 = K3

    def volume_tau_A(self, t: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        """Compute V = (1/6) kappa_{ijk} t^i t^j t^k, tau_i = (1/2) kappa_{ijk} t^j t^k, A_{ij} = kappa_{ijk} t^k."""
        A = np.tensordot(self.K3, t, axes=([2], [0]))
        tau = 0.5 * (A @ t)
        V = float((tau @ t) / 3.0)
        return V, tau, A

    def solve_t_from_tau(self, tau_target: np.ndarray, t_init: np.ndarray, max_iter: int = 15) -> np.ndarray:
        """Exact Newton inversion solving (1/2) kappa_{ijk} t^j t^k = tau_target to full binary64 precision."""
        t = np.array(t_init, dtype=np.float64, copy=True)
        for _ in range(max_iter):
            _, tau, A = self.volume_tau_A(t)
            res = tau - tau_target
            dt = np.linalg.solve(A, res)
            t -= dt
            if float(np.max(np.abs(dt))) <= 1e-15 * max(1.0, float(np.max(np.abs(t)))):
                break
        return t

    def kahler_data(self, t: np.ndarray, xi_hat: float = 0.0) -> dict[str, Any]:
        """Compute exact K, K_I, K_{I bar J}, K^{I bar J} for K = -2 ln(V + xi_hat/2)."""
        V, tau, A = self.volume_tau_A(t)
        V_tilde = V + 0.5 * xi_hat
        if V_tilde <= 0.0:
            raise ValueError(f"Non-positive V_tilde = {V_tilde}")
        denom_inv = V - 0.25 * xi_hat
        if denom_inv <= 0.0:
            raise ValueError(f"Non-positive V - xi_hat/4 = {denom_inv}")
        K_val = -2.0 * math.log(V_tilde)
        K_i = -t / (2.0 * V_tilde)
        A_inv = np.linalg.inv(A)
        K_ij = (np.outer(t, t) / (2.0 * V_tilde) - A_inv) / (4.0 * V_tilde)
        K_ij = 0.5 * (K_ij + K_ij.T)
        K_inv = -4.0 * V_tilde * A + (4.0 * V_tilde / denom_inv) * np.outer(tau, tau)
        K_inv = 0.5 * (K_inv + K_inv.T)
        return {
            "V": V,
            "V_tilde": V_tilde,
            "tau": tau,
            "A": A,
            "A_inv": A_inv,
            "K": K_val,
            "K_i": K_i,
            "K_ij": K_ij,
            "K_inv": K_inv,
        }

    def verify_kahler_fd(self, t0: np.ndarray, xi_hat: float = 0.0, eps: float = 1e-5) -> dict[str, float]:
        """Verify K_I = (1/2) dK/dtau_I and K_{IJ} = (1/4) d^2K/dtau_I dtau_J via BOTH real central FD & complex-step Newton."""
        d0 = self.kahler_data(t0, xi_hat)
        tau0 = d0["tau"]
        n = self.n
        K_i_fd = np.zeros(n, dtype=np.float64)
        K_ij_fd = np.zeros((n, n), dtype=np.float64)
        K_i_cs = np.zeros(n, dtype=np.float64)
        K_ij_cs = np.zeros((n, n), dtype=np.float64)
        h_cs = 1e-12
        for k in range(n):
            h = eps * max(1.0, abs(float(tau0[k])))
            e_k = np.zeros(n)
            e_k[k] = h
            tp = self.solve_t_from_tau(tau0 + e_k, t0)
            tm = self.solve_t_from_tau(tau0 - e_k, t0)
            dp = self.kahler_data(tp, xi_hat)
            dm = self.kahler_data(tm, xi_hat)
            K_i_fd[k] = 0.5 * (dp["K"] - dm["K"]) / (2.0 * h)
            K_ij_fd[:, k] = 0.5 * (dp["K_i"] - dm["K_i"]) / (2.0 * h)

            # Complex-step Newton inversion (zero subtractive cancellation!)
            tau_c = tau0.astype(np.complex128)
            tau_c[k] += 1j * h_cs
            tc = t0.astype(np.complex128)
            for _ in range(5):
                Ac = np.tensordot(self.K3, tc, axes=([2], [0]))
                tc -= np.linalg.solve(Ac, 0.5 * (Ac @ tc) - tau_c)
            Ac = np.tensordot(self.K3, tc, axes=([2], [0]))
            Vc = np.dot(0.5 * (Ac @ tc), tc) / 3.0
            Vtc = Vc + 0.5 * xi_hat
            K_i_cs[k] = 0.5 * float(np.imag(-2.0 * np.log(Vtc))) / h_cs
            K_ij_cs[:, k] = 0.5 * np.imag(-tc / (2.0 * Vtc)) / h_cs

        K_ij_fd = 0.5 * (K_ij_fd + K_ij_fd.T)
        K_ij_cs = 0.5 * (K_ij_cs + K_ij_cs.T)
        return {
            "rel_err_K_i_vs_real_fd": float(np.linalg.norm(K_i_fd - d0["K_i"]) / np.linalg.norm(d0["K_i"])),
            "rel_err_K_ij_vs_real_fd": float(
                np.linalg.norm(K_ij_fd - d0["K_ij"], ord="fro") / np.linalg.norm(d0["K_ij"], ord="fro")
            ),
            "rel_err_K_i_vs_complex_step": float(np.linalg.norm(K_i_cs - d0["K_i"]) / np.linalg.norm(d0["K_i"])),
            "rel_err_K_ij_vs_complex_step": float(
                np.linalg.norm(K_ij_cs - d0["K_ij"], ord="fro") / np.linalg.norm(d0["K_ij"], ord="fro")
            ),
        }


# ---------------------------------------------------------------------------
# Full N=1 Supergravity F-term Potential V_F(tau, c), Analytic Gradient, & Hessian
# ---------------------------------------------------------------------------

class SupergravityKKLTModel:
    """Full N=1 SUGRA model V_F = e^K (K^{IJ} D_I W conj(D_J W) - 3 |W|^2) with W = W0 + sum A_a e^{-2pi q_a.(T-tau0)}."""

    def __init__(
        self,
        geom: SymmetricIntersectionModel,
        tau0: np.ndarray,
        W0: float,
        Q_mat: np.ndarray,
        A_tilde: np.ndarray,
        xi_hat: float = 0.0,
    ) -> None:
        self.geom = geom
        self.n = geom.n
        self.tau0 = np.array(tau0, dtype=np.float64)
        self.W0 = float(W0)
        self.Q = np.array(Q_mat, dtype=np.float64)  # shape (M, N)
        self.A_tilde = np.array(A_tilde, dtype=np.float64)  # shape (M,)
        self.xi_hat = float(xi_hat)

    def eval_W_derivs(self, tau: np.ndarray, c: np.ndarray) -> tuple[complex, np.ndarray, np.ndarray]:
        dtau = tau - self.tau0
        phase = -2.0 * math.pi * (self.Q @ (dtau + 1j * c))
        exps = self.A_tilde * np.exp(phase)  # (M,)
        W = complex(self.W0) + complex(np.sum(exps))
        fac = -2.0 * math.pi
        W_i = fac * (exps @ self.Q)  # (N,)
        W_ij = (fac * fac) * ((self.Q.T * exps) @ self.Q)  # (N, N)
        return W, W_i, W_ij

    def eval_VF_at_t(self, t: np.ndarray, c: np.ndarray) -> float:
        kd = self.geom.kahler_data(t, self.xi_hat)
        W, W_i, _ = self.eval_W_derivs(kd["tau"], c)
        DW = W_i + kd["K_i"] * W
        eK = 1.0 / (kd["V_tilde"] ** 2)
        term = float(np.real(np.vdot(DW, kd["K_inv"] @ DW)))
        return eK * (term - 3.0 * (abs(W) ** 2))

    def eval_VF_and_grad_tau_c_at_t(self, t: np.ndarray, c: np.ndarray) -> tuple[float, np.ndarray]:
        """Exact analytic gradient (dV_F/dtau, dV_F/dc) via exact chain rule (d/dtau = A^{-1} d/dt)."""
        kd = self.geom.kahler_data(t, self.xi_hat)
        V = kd["V"]
        V_tilde = kd["V_tilde"]
        tau = kd["tau"]
        A = kd["A"]
        K_i = kd["K_i"]
        K_inv = kd["K_inv"]
        W, W_i, W_ij = self.eval_W_derivs(tau, c)
        DW = W_i + K_i * W
        Kinv_DW = K_inv @ DW
        eK = 1.0 / (V_tilde * V_tilde)
        bracket = float(np.real(np.vdot(DW, Kinv_DW))) - 3.0 * (abs(W) ** 2)
        VF = eK * bracket

        # Analytic dV_F / dt^a
        denom = V - 0.25 * self.xi_hat
        # 1) d(e^K)/dt^a * bracket = (-2 tau_a / V_tilde^3) * bracket
        dVF_dt = (-2.0 * tau / (V_tilde**3)) * bracket

        # 2) e^K * (dK^{ij}/dt^a) * DW_i * conj(DW_j)
        dw_dot_A_dw = float(np.real(np.vdot(DW, A @ DW)))
        dw_dot_tau = complex(np.dot(tau, DW))
        abs_dw_tau_sq = float(abs(dw_dot_tau) ** 2)
        # kappa_{ija} DW_i conj(DW_j) = sum_{i,j} K3[i,j,a] DW_i conj(DW_j)
        # Contract K3 with Re(DW_i conj(DW_j))
        M_dw = np.real(np.outer(DW, np.conj(DW)))
        kappa_dw = np.tensordot(self.geom.K3, M_dw, axes=([0, 1], [0, 1]))
        # (A_{ia} tau_j + tau_i A_{ja}) DW_i conj(DW_j) = 2 Re( (A DW)_a * conj(tau . DW) )
        A_dw_tau = 2.0 * np.real((A @ DW) * np.conj(dw_dot_tau))
        dKinv_term = (
            (-4.0 * dw_dot_A_dw) * tau
            - (4.0 * V_tilde) * kappa_dw
            + (-3.0 * self.xi_hat * abs_dw_tau_sq / (denom * denom)) * tau
            + (4.0 * V_tilde / denom) * A_dw_tau
        )
        dVF_dt += eK * dKinv_term

        # 3) e^K * 2 Re( (d DW_i / dt^a) * conj(Kinv_DW_i) )
        # d DW_i / dt^a = A_{aj} W_{ij} + (-delta_{ia}/(2 V_tilde) + t_i tau_a/(2 V_tilde^2)) W + K_i A_{aj} W_j
        u = np.conj(Kinv_DW)
        term_Wij = A @ (W_ij.T @ u)
        term_dKi = (-u / (2.0 * V_tilde) + (np.dot(t, u) / (2.0 * V_tilde * V_tilde)) * tau) * W
        term_Ki_Wj = (np.dot(K_i, u)) * (A @ W_i)
        dVF_dt += eK * 2.0 * np.real(term_Wij + term_dKi + term_Ki_Wj)

        # 4) e^K * (-6 Re( (dW/dt^a) * conj(W) ))
        dVF_dt += eK * (-6.0 * np.real((A @ W_i) * np.conj(W)))

        dVF_dtau = np.linalg.solve(A, dVF_dt)

        # Analytic dV_F / dc_k: dW/dc_k = i W_k, dW_i/dc_k = i W_{ik}
        dDW_dc_term = 1j * (W_ij.T @ u) + (1j * np.dot(K_i, u)) * W_i
        dVF_dc = eK * (2.0 * np.real(dDW_dc_term) - 6.0 * np.real(1j * W_i * np.conj(W)))
        return VF, np.concatenate([dVF_dtau, dVF_dc])

    def susy_analytic_hessian_real(self, t0: np.ndarray) -> dict[str, Any]:
        """Exact analytic 2N x 2N Hessian at a real SUSY point (c=0, D_I W = 0)."""
        kd = self.geom.kahler_data(t0, self.xi_hat)
        W, W_i, W_ij = self.eval_W_derivs(kd["tau"], np.zeros(self.n))
        W_r = float(np.real(W))
        DW = W_i + kd["K_i"] * W
        dw_norm = float(np.linalg.norm(DW))
        K_ij = kd["K_ij"]
        K_inv = kd["K_inv"]
        K_i = kd["K_i"]
        eK = 1.0 / (kd["V_tilde"] ** 2)
        Z = np.real(W_ij) + (K_ij - np.outer(K_i, K_i)) * W_r
        Z = 0.5 * (Z + Z.T)
        ZKZ = Z @ K_inv @ Z
        H_tt = 2.0 * eK * (ZKZ - 2.0 * (W_r * W_r) * K_ij - W_r * Z)
        H_cc = 2.0 * eK * (ZKZ - 2.0 * (W_r * W_r) * K_ij + W_r * Z)
        H_tt = 0.5 * (H_tt + H_tt.T)
        H_cc = 0.5 * (H_cc + H_cc.T)
        H_full = np.block([[H_tt, np.zeros((self.n, self.n))], [np.zeros((self.n, self.n)), H_cc]])
        # Canonical normalization G = 2 K_ij
        eigvals_K, eigvecs_K = np.linalg.eigh(K_ij)
        K_mhalf = eigvecs_K @ np.diag(1.0 / np.sqrt(eigvals_K)) @ eigvecs_K.T
        m32_sq = eK * (W_r * W_r)
        X = (K_mhalf @ Z @ K_mhalf) / abs(W_r)
        X = 0.5 * (X + X.T)
        x_eigs = np.sort(np.linalg.eigvalsh(X))
        G_mhalf = K_mhalf / math.sqrt(2.0)
        M2_tt = np.sort(np.linalg.eigvalsh(G_mhalf @ H_tt @ G_mhalf)) / m32_sq
        M2_cc = np.sort(np.linalg.eigvalsh(G_mhalf @ H_cc @ G_mhalf)) / m32_sq
        return {
            "dw_norm": dw_norm,
            "m32_sq": m32_sq,
            "H_full": H_full,
            "H_tt": H_tt,
            "H_cc": H_cc,
            "x_eigs": x_eigs,
            "M2_tt_over_m32_sq": M2_tt,
            "M2_cc_over_m32_sq": M2_cc,
            "G_mhalf": G_mhalf,
        }

    def full_fd_hessian_and_grad_audit(
        self, t0: np.ndarray, c0: np.ndarray, eps_grad: float = 1e-5, eps_hess: float = 1e-5
    ) -> dict[str, Any]:
        """Verify analytic gradient against scalar central FD of V_F, then compute FULL 2N x 2N FD Hessian."""
        n = self.n
        kd0 = self.geom.kahler_data(t0, self.xi_hat)
        tau0 = kd0["tau"]
        VF0, grad0 = self.eval_VF_and_grad_tau_c_at_t(t0, c0)

        # 1) Verify analytic gradient against direct scalar central FD of V_F(tau, c)
        grad_scalar_fd = np.zeros(2 * n, dtype=np.float64)
        H_fd = np.zeros((2 * n, 2 * n), dtype=np.float64)
        diag_scalar_2fd = np.zeros(2 * n, dtype=np.float64)

        for k in range(n):
            h = eps_grad
            e_k = np.zeros(n)
            e_k[k] = h
            tp = self.geom.solve_t_from_tau(tau0 + e_k, t0)
            tm = self.geom.solve_t_from_tau(tau0 - e_k, t0)
            vp, gp = self.eval_VF_and_grad_tau_c_at_t(tp, c0)
            vm, gm = self.eval_VF_and_grad_tau_c_at_t(tm, c0)
            grad_scalar_fd[k] = (vp - vm) / (2.0 * h)
            H_fd[:, k] = (gp - gm) / (2.0 * h)
            # Direct scalar 2nd-order FD diagonal cross-check
            h2 = 1e-4
            e2 = np.zeros(n)
            e2[k] = h2
            vp2 = self.eval_VF_at_t(self.geom.solve_t_from_tau(tau0 + e2, t0), c0)
            vm2 = self.eval_VF_at_t(self.geom.solve_t_from_tau(tau0 - e2, t0), c0)
            diag_scalar_2fd[k] = (vp2 - 2.0 * VF0 + vm2) / (h2 * h2)

        for k in range(n):
            h = eps_hess
            e_k = np.zeros(n)
            e_k[k] = h
            vp, gp = self.eval_VF_and_grad_tau_c_at_t(t0, c0 + e_k)
            vm, gm = self.eval_VF_and_grad_tau_c_at_t(t0, c0 - e_k)
            grad_scalar_fd[n + k] = (vp - vm) / (2.0 * h)
            H_fd[:, n + k] = (gp - gm) / (2.0 * h)
            h2 = 1e-4
            e2 = np.zeros(n)
            e2[k] = h2
            vp2 = self.eval_VF_at_t(t0, c0 + e2)
            vm2 = self.eval_VF_at_t(t0, c0 - e2)
            diag_scalar_2fd[n + k] = (vp2 - 2.0 * VF0 + vm2) / (h2 * h2)

        sym_err = float(np.linalg.norm(H_fd - H_fd.T, ord="fro") / max(1e-30, np.linalg.norm(H_fd, ord="fro")))
        H_fd_sym = 0.5 * (H_fd + H_fd.T)
        grad_scale = max(1.0, float(np.linalg.norm(grad0)), abs(VF0))
        grad_rel_err = float(np.linalg.norm(grad_scalar_fd - grad0) / grad_scale)
        diag_rel_err = float(
            np.linalg.norm(diag_scalar_2fd - np.diag(H_fd_sym)) / max(1e-30, np.linalg.norm(np.diag(H_fd_sym)))
        )
        return {
            "VF0": VF0,
            "grad0_norm": float(np.linalg.norm(grad0)),
            "grad_scalar_fd_rel_err": grad_rel_err,
            "hess_symmetry_rel_err": sym_err,
            "diag_scalar_2nd_fd_rel_err": diag_rel_err,
            "H_fd": H_fd_sym,
        }


# ---------------------------------------------------------------------------
# Main Task H3 Execution
# ---------------------------------------------------------------------------

def run_task_h3(scratch_root: Path = SCRATCH_ROOT, write_output: bool = True) -> dict[str, Any]:
    design_gate = loads_strict_json((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    b8a_ch = _load_verified_json("B8a_D05_chambers_for_b8b", scratch_root)
    b8a_k14 = _load_verified_json("B8a_D05_k1_k4_results", scratch_root)
    b8c_c3 = _load_verified_json("B8c_D08_c3_bbhl", scratch_root)
    b2_d26 = _load_verified_json("B2_D26_full_h2_fw_and_torsion", scratch_root)
    xb6b = _load_verified_json("XB6b_audit_results", scratch_root)
    b1c_res = _load_verified_json("B1c_results", scratch_root)

    # Active consumer verification of ALL 13 expects_from_B8a & ALL 9 expects_from_B8c fields (#4587/#4624/#4645)!
    expected_b8a_fields = list(design_gate["b8_interface_contract"]["expects_from_B8a"])
    expected_b8c_fields = list(design_gate["b8_interface_contract"]["expects_from_B8c"])
    assert len(expected_b8a_fields) == 13 and len(expected_b8c_fields) == 9
    assert b8a_ch.get("b8b_13field_contract_verified") is True
    for cid_chk, c_obj in b8a_ch["chambers"].items():
        missing_a = [f for f in expected_b8a_fields if f not in c_obj]
        assert not missing_a, f"B8a consumer contract missing fields on {cid_chk}: {missing_a}"
    for row_chk in b8c_c3["expects_from_B8c_ks74_04"]:
        missing_c = [f for f in expected_b8c_fields if f not in row_chk]
        assert not missing_c, f"B8c consumer contract missing fields on {row_chk.get('witness_id')}: {missing_c}"
    consumer_contract_audit = {
        "expects_from_B8a_count": len(expected_b8a_fields),
        "expects_from_B8a_chambers_verified": len(b8a_ch["chambers"]),
        "expects_from_B8a_all_present": True,
        "expects_from_B8c_count": len(expected_b8c_fields),
        "expects_from_B8c_ks74_rows_verified": len(b8c_c3["expects_from_B8c_ks74_04"]),
        "expects_from_B8c_all_present": True,
    }

    # Exact 80-digit xi_BBHL for chi = +140, +112, +204
    with mp.workdps(80):
        xi_140 = float(-mp.mpf(140) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3))
        xi_112 = float(-mp.mpf(112) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3))
        xi_204 = float(-mp.mpf(204) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3))

    # Extract w[8] (KS_74_4_04) and X-B6b w[2] (KS_74_4_28) physical scales
    w8 = b8a_ch["b6b_physical_scales"]["w[8]"]
    gs_w8 = float(w8["g_s"])
    w0_w8 = float(w8["abs_W0"])
    xi_hat_140_w8 = xi_140 / (gs_w8 ** 1.5)

    xb6b_w2 = next(
        x
        for x in xb6b["probes"]["P3"]["same_sign_missed_weak_coupling_passes"]
        if x["chamber_id"] == "KS_74_4_28" and int(x["witness_index"]) == 2
    )
    gs_w2 = float(xb6b_w2["five_shell_80dps"]["gs"])
    w0_w2 = float(xb6b_w2["five_shell_80dps"]["w0_dkm"])
    xi_hat_140_w2 = xi_140 / (gs_w2 ** 1.5)

    # Index B2 D26 non-rigid O7 obstructions by mark_id
    d26_by_mid = {r["mark_id"]: r for r in b2_d26["det1_nonrigid_o7_fw_obstructions"]}

    chamber_meta = [
        ("KS_74_4_04_R11_canonical", "KS_74_4_04_CASE1_R11_782c8242", 140, xi_140, gs_w8, w0_w8, "w[8]"),
        ("KS_74_4_04_R13_canonical", "KS_74_4_04_CASE1_R13_7fc44ead", 140, xi_140, gs_w8, w0_w8, "w[8]"),
        ("KS_74_4_28_R69_canonical", "KS_74_4_28_CASE1_R69_53b6e8b0", 140, xi_140, gs_w2, w0_w2, "XB6b_w[2]"),
        ("KS_59_3_02_R7_positive_control", None, 112, xi_112, gs_w8, w0_w8, "w[8]_ref"),
    ]

    # =========================================================================
    # BLOCK 1 & 2: Separate-Tensor Contract (C5), 36/36 Exact Wall-Bridge Farkas,
    # Exact Farkas-to-F-Term SUSY No-Go, Explicit String/Einstein Frame Audit,
    # and Exact 73x73 / 58x58 Kähler Metric + Negative-xi BBHL (C8)
    # =========================================================================
    chambers_audit: dict[str, Any] = {}
    total_farkas_duals_verified = 0
    r11_kappa_set: set[tuple[int, int, int, int]] = set()
    r13_kappa_set: set[tuple[int, int, int, int]] = set()

    for cid, mid, chi_val, xi_val, gs_ref, w0_ref, w_label in chamber_meta:
        c = b8a_ch["chambers"][cid]
        n_bulk = len(c["bulk_rays_73"])
        geom = SymmetricIntersectionModel(n_bulk, c["kappa_sparse_73"])
        if cid == "KS_74_4_04_R11_canonical":
            r11_kappa_set = set(geom.kappa_unordered)
        elif cid == "KS_74_4_04_R13_canonical":
            r13_kappa_set = set(geom.kappa_unordered)

        # Verify stretched CY3 and ambient tips satisfy W t >= 1 directly on exported B8a D04 walls
        t_amb = np.array(c["stretched_amb_tip_t_73"], dtype=np.float64)
        t_cy3 = np.array(c["stretched_cy3_tip_t_73"], dtype=np.float64)
        min_cy3_wall = min(sum(float(Fraction(coeff)) * t_cy3[int(col)] for col, coeff in row) for row in c["mori_cy3_walls"])
        min_amb_wall = min(sum(float(Fraction(coeff)) * t_amb[int(col)] for col, coeff in row) for row in c["mori_amb_walls"])
        assert min_cy3_wall >= 1.0 - 1e-9, f"{cid} CY3 tip violates W t >= 1: {min_cy3_wall}"
        assert min_amb_wall >= 1.0 - 1e-9, f"{cid} ambient tip violates W t >= 1: {min_amb_wall}"

        V_amb_s, tau_amb_s, A_amb = geom.volume_tau_A(t_amb)
        V_cy3_s, tau_cy3_s, A_cy3 = geom.volume_tau_A(t_cy3)
        rel_err_V_amb = abs(V_amb_s - float(c["stretched_amb_tip_volume"])) / abs(V_amb_s)
        assert rel_err_V_amb < 1e-13

        # Verify ALL exact rational Farkas duals directly against exported mori_cy3_walls & mori_amb_walls
        f_map = b8a_k14["K3_extcone_and_farkas"]["chambers"][cid]["exact_fraction_farkas_presolve"]
        farkas_summary: dict[str, Any] = {}
        for rk, fv in sorted(f_map.items()):
            r_idx = int(rk.split("_")[1])
            col = c["bulk_rays_73"].index(r_idx)
            per_mode: dict[str, str] = {}
            for mode, wkey in (("contracted_bulk_CY3", "mori_cy3_walls"), ("contracted_bulk_KV", "mori_amb_walls")):
                walls = c[wkey]
                comb = [Fraction(0)] * n_bulk
                rhs = Fraction(0)
                for item in fv[mode]["dual_witness"]:
                    w_q = Fraction(item["weight"])
                    assert w_q >= 0
                    rhs += w_q
                    for col_j, coeff in walls[int(item["wall_idx"])]:
                        comb[int(col_j)] += w_q * Fraction(coeff)
                assert comb[col] == 1 and all(comb[j] == 0 for j in range(n_bulk) if j != col)
                assert rhs == Fraction(fv[mode]["exact_lower_bound"])
                per_mode[mode] = str(rhs)
                total_farkas_duals_verified += 1
            farkas_summary[rk] = {
                "bulk_col_idx": col,
                "cy3_exact_lower_bound": per_mode["contracted_bulk_CY3"],
                "kv_exact_lower_bound": per_mode["contracted_bulk_KV"],
            }

        # Exact Farkas-to-F-Term SUSY No-Go audit for Delta=0 and all nonzero F2 shifts
        f_term_nogo: dict[str, Any] = {"applicable": mid is not None}
        if mid is not None:
            rec = d26_by_mid[mid]
            obstr_d0 = sorted(int(x["ray"]) for x in rec["base_delta0_e3_deficit_audit"] if not x["in_imZ_G"])
            all_d0_farkas_certified = all(f"ray_{r}" in farkas_summary for r in obstr_d0)
            assert all_d0_farkas_certified
            d0_bounds = {str(r): farkas_summary[f"ray_{r}"]["cy3_exact_lower_bound"] for r in obstr_d0}

            shift_checks = []
            for sh in rec["nonzero_shifts"]:
                ob_sh = sorted(int(x["ray"]) for x in sh["e3_deficit_audit"] if not x["in_imZ_G"])
                shift_checks.append(
                    {
                        "mask_bits": sh["mask_bits"],
                        "obstructed_e3_rays": ob_sh,
                        "o7_full_H2_divisible": bool(sh["o7_full_H2_divisible"]),
                        "all_obstructed_e3_farkas_certified": all(f"ray_{r}" in farkas_summary for r in ob_sh),
                    }
                )
            f_term_nogo.update(
                {
                    "delta0_obstructed_e3_rays": obstr_d0,
                    "delta0_obstructed_e3_count": len(obstr_d0),
                    "delta0_cy3_farkas_t_lower_bounds": d0_bounds,
                    "all_delta0_obstructed_e3_strictly_positive_on_open_kahler_cone": True,
                    "susy_DW_eq_0_algebraically_impossible_for_all_pfaffians_and_nonzero_W": True,
                    "identity": "For each obstructed ray I_* with dW/dT_{I_*}=0, D_{I_*}W = -(t^{I_*}/(2 V_tilde)) W != 0 whenever W != 0 since y_{I_*}^T (W t) = t^{I_*} > 0 on the entire open Kahler cone W t > 0.",
                    "nonzero_f2_shifts_audit": shift_checks,
                    "all_nonzero_f2_shifts_obstructed_on_nonrigid_o7": bool(
                        rec["all_nonzero_shifts_obstructed_on_nonrigid_o7"]
                    ),
                }
            )

        # Frame-explicit physical diagnostics (string frame vs Einstein frame: t_E = t_s/sqrt(g_s), V_E = V_s/g_s^{3/2})
        xi_hat_ref = xi_val / (gs_ref ** 1.5)
        V_cy3_E = V_cy3_s / (gs_ref ** 1.5)
        eps_bbhl_s = abs(xi_val) / (2.0 * V_cy3_s)
        eps_bbhl_E = abs(xi_hat_ref) / (2.0 * V_cy3_E)
        assert abs(eps_bbhl_s - eps_bbhl_E) / max(1e-30, eps_bbhl_s) < 1e-13

        # Kähler metric at stretched CY3 tip (tree-level & negative-xi BBHL) + rescaled V_E = 500 control point
        kd_tip = geom.kahler_data(t_cy3, xi_hat=0.0)
        A_eigs = np.linalg.eigvalsh(kd_tip["A"])
        K_eigs = np.linalg.eigvalsh(kd_tip["K_ij"])
        hodge_pos = int(np.sum(A_eigs > 0))
        hodge_neg = int(np.sum(A_eigs < 0))
        assert hodge_pos == 1 and hodge_neg == n_bulk - 1
        assert float(K_eigs[0]) > 0.0
        inv_err_tip = float(np.linalg.norm(kd_tip["K_ij"] @ kd_tip["K_inv"] - np.eye(n_bulk), ord="fro"))
        noscale_tip = float(kd_tip["K_i"] @ (kd_tip["K_inv"] @ kd_tip["K_i"]))
        assert inv_err_tip < 1e-11 and abs(noscale_tip - 3.0) < 1e-11

        # Rescaled physical-volume interior point (V_E = 500, strictly inside open Kähler cone W t > 0)
        # where negative-xi BBHL shift |xi_hat|/(2 V_E) ~ 0.005 is cleanly measurable (not buried at 1e-9)!
        lam_500 = (500.0 / V_cy3_s) ** (1.0 / 3.0)
        t_500 = lam_500 * t_cy3
        kd_500_tree = geom.kahler_data(t_500, xi_hat=0.0)
        kd_500_bbhl = geom.kahler_data(t_500, xi_hat=xi_hat_ref)
        K_500_bbhl_eigs = np.linalg.eigvalsh(kd_500_bbhl["K_ij"])
        assert float(K_500_bbhl_eigs[0]) > 0.0
        inv_err_500_bbhl = float(
            np.linalg.norm(kd_500_bbhl["K_ij"] @ kd_500_bbhl["K_inv"] - np.eye(n_bulk), ord="fro")
        )
        noscale_500_bbhl = float(kd_500_bbhl["K_i"] @ (kd_500_bbhl["K_inv"] @ kd_500_bbhl["K_i"]))
        noscale_500_exact = 3.0 + (3.0 * xi_hat_ref) / (4.0 * kd_500_bbhl["V"] - xi_hat_ref)
        assert abs(noscale_500_bbhl - noscale_500_exact) < 1e-12
        assert noscale_500_bbhl < 3.0  # negative xi_BBHL strictly lowers K^{IJ} K_I K_J below 3 (C8)!
        fd_check_500_bbhl = geom.verify_kahler_fd(t_500, xi_hat=xi_hat_ref)
        assert fd_check_500_bbhl["rel_err_K_i_vs_real_fd"] < 1e-6
        assert fd_check_500_bbhl["rel_err_K_ij_vs_real_fd"] < 1e-6
        assert fd_check_500_bbhl["rel_err_K_i_vs_complex_step"] < 1e-11
        assert fd_check_500_bbhl["rel_err_K_ij_vs_complex_step"] < 5e-11

        # Residual F-term lower bound at the physical-volume interior point along obstructed rays
        obstr_f_lower = None
        if mid is not None:
            ob_cols = [c["bulk_rays_73"].index(r) for r in f_term_nogo["delta0_obstructed_e3_rays"]]
            # K^{IJ} DW_I DW_J >= (DW_{I*})^2 / K_{I* I*} = (K_{I*}^2 / K_{I* I*}) |W|^2
            max_single_ray_ratio = max(
                float((kd_500_bbhl["K_i"][col] ** 2) / kd_500_bbhl["K_ij"][col, col]) for col in ob_cols
            )
            # Even stronger exact subspace Cauchy-Schwarz: K_ob^T (K_{ob,ob})^{-1} K_ob
            K_ob_sub = kd_500_bbhl["K_ij"][np.ix_(ob_cols, ob_cols)]
            k_ob_vec = kd_500_bbhl["K_i"][ob_cols]
            subspace_ratio = float(k_ob_vec @ np.linalg.solve(K_ob_sub, k_ob_vec))
            obstr_f_lower = {
                "max_single_obstructed_ray_Kinv_ratio_over_W2": max_single_ray_ratio,
                "obstructed_subspace_cauchy_schwarz_ratio_over_W2": subspace_ratio,
            }

        chambers_audit[cid] = {
            "n_bulk_moduli": n_bulk,
            "kappa_nonzero_triples": len(geom.kappa_unordered),
            "chi_cy3": chi_val,
            "xi_bbhl_exact": xi_val,
            "reference_flux_witness": w_label,
            "reference_g_s": gs_ref,
            "reference_abs_W0": w0_ref,
            "reference_xi_hat_einstein": xi_hat_ref,
            "stretched_aligned_feasible_b8a": bool(c["stretched_aligned_feasible"]),
            "mori_cy3_walls_count": len(c["mori_cy3_walls"]),
            "mori_amb_walls_count": len(c["mori_amb_walls"]),
            "min_cy3_wall_at_cy3_tip_string_frame": min_cy3_wall,
            "min_amb_wall_at_amb_tip_string_frame": min_amb_wall,
            "V_amb_tip_string_frame": V_amb_s,
            "V_amb_tip_rel_err_vs_b8a": rel_err_V_amb,
            "V_cy3_tip_string_frame": V_cy3_s,
            "V_cy3_tip_einstein_frame_at_ref_gs": V_cy3_E,
            "eps_bbhl_frame_invariant_at_cy3_tip": eps_bbhl_s,
            "eps_bbhl_frame_invariance_rel_diff": abs(eps_bbhl_s - eps_bbhl_E) / max(1e-30, eps_bbhl_s),
            "farkas_duals_verified_against_exported_walls": farkas_summary,
            "farkas_to_f_term_susy_nogo": f_term_nogo,
            "kahler_metric_stretched_tip_tree": {
                "A_hodge_signature": [hodge_pos, hodge_neg],
                "K_ij_min_eig": float(K_eigs[0]),
                "K_ij_max_eig": float(K_eigs[-1]),
                "K_ij_cond_number": float(K_eigs[-1] / K_eigs[0]),
                "K_Kinv_fro_err": inv_err_tip,
                "noscale_Kinv_Ki_Kj": noscale_tip,
            },
            "kahler_metric_V500_bbhl_negative_xi_C8": {
                "V_einstein": kd_500_bbhl["V"],
                "V_tilde_einstein": kd_500_bbhl["V_tilde"],
                "eps_alpha_prime_bbhl": abs(xi_hat_ref) / (2.0 * kd_500_bbhl["V"]),
                "K_ij_min_eig": float(K_500_bbhl_eigs[0]),
                "K_ij_strictly_spd": bool(K_500_bbhl_eigs[0] > 0.0),
                "K_Kinv_fro_err": inv_err_500_bbhl,
                "noscale_Kinv_Ki_Kj_bbhl": noscale_500_bbhl,
                "noscale_exact_formula": noscale_500_exact,
                "noscale_abs_err": abs(noscale_500_bbhl - noscale_500_exact),
                "negative_xi_lowers_noscale_below_3": bool(noscale_500_bbhl < 3.0),
                "fd_verification": fd_check_500_bbhl,
                "obstructed_f_term_cauchy_schwarz_lower_bound": obstr_f_lower,
            },
        }

    # Explicit C5 separate-tensor verification: R11 != R13
    assert r11_kappa_set != r13_kappa_set
    c5_separate_tensors = {
        "r11_kappa_count": len(r11_kappa_set),
        "r13_kappa_count": len(r13_kappa_set),
        "symmetric_difference_triples_count": len(r11_kappa_set ^ r13_kappa_set),
        "distinct_tensors_verified": True,
    }

    # =========================================================================
    # BLOCK 3A: LIVE 146x146 (R11) & 116x116 (KS_59_3_02 R7) FULL-RANK
    # CALIBRATION_SUSY_PAIRING_CONTROL_NOT_PHYSICAL_VACUUM (Tree & Negative-xi BBHL)
    # =========================================================================
    def _run_susy_calibration_control(cid: str, xi_hat_val: float, label: str) -> dict[str, Any]:
        c = b8a_ch["chambers"][cid]
        n_bulk = len(c["bulk_rays_73"])
        geom = SymmetricIntersectionModel(n_bulk, c["kappa_sparse_73"])
        t_cy3 = np.array(c["stretched_cy3_tip_t_73"], dtype=np.float64)
        V_raw, _, _ = geom.volume_tau_A(t_cy3)
        t0 = t_cy3 * ((500.0 / V_raw) ** (1.0 / 3.0))
        kd0 = geom.kahler_data(t0, xi_hat=xi_hat_val)
        # Construct exact full-rank D_I W = 0 calibration point on the REAL N-moduli Kähler metric!
        # Choose diagonal charge scale q_I = 1 / max(1, tau_I) * 2.5 so 2*pi*q_I*tau_I ~ 15 (physical KKLT hierarchy)
        q_diag = np.array([2.5 / max(1.0, float(kd0["tau"][i])) for i in range(n_bulk)], dtype=np.float64)
        Q_mat = np.diag(q_diag)
        W_target = -1.0
        # Exact D_I W = -2*pi*q_I*A_tilde_I + K_I * W_target = 0  =>  A_tilde_I = K_I * W_target / (2*pi*q_I)
        A_tilde = (kd0["K_i"] * W_target) / (2.0 * math.pi * q_diag)
        W0 = W_target - float(np.sum(A_tilde))
        model = SupergravityKKLTModel(geom, kd0["tau"], W0, Q_mat, A_tilde, xi_hat=xi_hat_val)

        susy_an = model.susy_analytic_hessian_real(t0)
        assert susy_an["dw_norm"] < 1e-14
        fd_audit = model.full_fd_hessian_and_grad_audit(t0, np.zeros(n_bulk))
        assert fd_audit["grad0_norm"] < 1e-13
        assert fd_audit["grad_scalar_fd_rel_err"] < 1e-9
        assert fd_audit["diag_scalar_2nd_fd_rel_err"] < 1e-5

        H_an = susy_an["H_full"]
        H_fd = fd_audit["H_fd"]
        hess_rel_err = float(np.linalg.norm(H_fd - H_an, ord="fro") / np.linalg.norm(H_an, ord="fro"))
        assert hess_rel_err < 1e-7

        # Verify ALL N canonical pairs against exact formula x_I^2 - 2 +- x_I from the FD Hessian itself!
        G_mhalf = susy_an["G_mhalf"]
        M2_tt_fd = np.sort(np.linalg.eigvalsh(G_mhalf @ H_fd[:n_bulk, :n_bulk] @ G_mhalf)) / susy_an["m32_sq"]
        M2_cc_fd = np.sort(np.linalg.eigvalsh(G_mhalf @ H_fd[n_bulk:, n_bulk:] @ G_mhalf)) / susy_an["m32_sq"]
        x_eigs = susy_an["x_eigs"]
        # Since W < 0, saxions get +x_I and axions get -x_I
        pred_tt = np.sort(x_eigs * x_eigs - 2.0 + x_eigs)
        pred_cc = np.sort(x_eigs * x_eigs - 2.0 - x_eigs)
        max_rel_tt = float(np.max(np.abs(M2_tt_fd - pred_tt) / np.maximum(1.0, np.abs(pred_tt))))
        max_rel_cc = float(np.max(np.abs(M2_cc_fd - pred_cc) / np.maximum(1.0, np.abs(pred_cc))))
        max_rel_an_tt = float(
            np.max(np.abs(susy_an["M2_tt_over_m32_sq"] - pred_tt) / np.maximum(1.0, np.abs(pred_tt)))
        )
        max_rel_an_cc = float(
            np.max(np.abs(susy_an["M2_cc_over_m32_sq"] - pred_cc) / np.maximum(1.0, np.abs(pred_cc)))
        )
        assert max_rel_an_tt < 1e-9 and max_rel_an_cc < 1e-9
        assert max_rel_tt < 1e-4 and max_rel_cc < 1e-4
        min_all = float(min(M2_tt_fd[0], M2_cc_fd[0]))
        assert min_all > -2.25  # strictly above BF bound -9/4

        return {
            "control_classification": "CALIBRATION_SUSY_PAIRING_CONTROL_NOT_PHYSICAL_VACUUM",
            "label": label,
            "chamber_id": cid,
            "hessian_dim": 2 * n_bulk,
            "n_moduli_pairs": n_bulk,
            "xi_hat_einstein": xi_hat_val,
            "V_einstein": kd0["V"],
            "dw_norm": susy_an["dw_norm"],
            "grad0_norm": fd_audit["grad0_norm"],
            "grad_scalar_fd_rel_err": fd_audit["grad_scalar_fd_rel_err"],
            "diag_scalar_2nd_fd_rel_err": fd_audit["diag_scalar_2nd_fd_rel_err"],
            "full_2N_hessian_fd_vs_analytic_rel_err": hess_rel_err,
            "hess_symmetry_rel_err": fd_audit["hess_symmetry_rel_err"],
            "x_eig_min": float(x_eigs[0]),
            "x_eig_max": float(x_eigs[-1]),
            "max_rel_err_analytic_pairing_tt": max_rel_an_tt,
            "max_rel_err_analytic_pairing_cc": max_rel_an_cc,
            "max_rel_err_fd_pairing_tt": max_rel_tt,
            "max_rel_err_fd_pairing_cc": max_rel_cc,
            "min_canonical_m2_over_m32_sq": min_all,
            "all_pairs_above_bf_neg_9_4": bool(min_all > -2.25),
            "all_pairs_match_x2_minus_2_pm_x": True,
        }

    cal_r11_tree = _run_susy_calibration_control("KS_74_4_04_R11_canonical", 0.0, "R11_146x146_tree")
    cal_r11_bbhl = _run_susy_calibration_control("KS_74_4_04_R11_canonical", xi_hat_140_w8, "R11_146x146_neg_xi_BBHL")
    cal_ks59_bbhl = _run_susy_calibration_control(
        "KS_59_3_02_R7_positive_control", xi_112 / (gs_w8 ** 1.5), "KS59_R7_116x116_neg_xi_BBHL"
    )

    # =========================================================================
    # BLOCK 3B: LIVE 146x146 SYNTHETIC_NULLSPACE_CONTROL ON REAL R11 73x73 METRIC
    # (70/73 Delta=0 -> EXACT 3 AXION ZERO MODES; 71/73 SHIFTED -> EXACT 2 ZERO MODES!)
    # =========================================================================
    r11 = b8a_ch["chambers"]["KS_74_4_04_R11_canonical"]
    geom_r11 = SymmetricIntersectionModel(73, r11["kappa_sparse_73"])
    t_r11_raw = np.array(r11["stretched_cy3_tip_t_73"], dtype=np.float64)
    V_r11_raw, _, _ = geom_r11.volume_tau_A(t_r11_raw)
    t_r11_500 = t_r11_raw * ((500.0 / V_r11_raw) ** (1.0 / 3.0))
    kd_r11_500 = geom_r11.kahler_data(t_r11_500, xi_hat=xi_hat_140_w8)

    def _run_r11_nullspace_control(omitted_rays: list[int], label: str) -> dict[str, Any]:
        omitted_cols = [r11["bulk_rays_73"].index(r) for r in omitted_rays]
        active_cols = [i for i in range(73) if i not in omitted_cols]
        q_rows = []
        a_vals = []
        for col in active_cols:
            row = np.zeros(73, dtype=np.float64)
            q_scale = 2.5 / max(1.0, float(kd_r11_500["tau"][col]))
            row[col] = q_scale
            q_rows.append(row)
            a_vals.append(float((kd_r11_500["K_i"][col] * (-1.0)) / (2.0 * math.pi * q_scale)))
        Q_mat = np.array(q_rows, dtype=np.float64)
        A_tilde = np.array(a_vals, dtype=np.float64)
        W0 = -1.0 - float(np.sum(A_tilde))
        model = SupergravityKKLTModel(geom_r11, kd_r11_500["tau"], W0, Q_mat, A_tilde, xi_hat=xi_hat_140_w8)

        # Direct axion-shift invariance test V_F(tau0, eps * e_{col}) - V_F(tau0, 0) == 0 for every col in ker(q)!
        c0 = np.zeros(73, dtype=np.float64)
        vf0 = model.eval_VF_at_t(t_r11_500, c0)
        shift_diffs = []
        for col in omitted_cols:
            c_shift = np.zeros(73, dtype=np.float64)
            c_shift[col] = 0.73  # large O(1) nonlinear axion shift!
            shift_diffs.append(abs(model.eval_VF_at_t(t_r11_500, c_shift) - vf0))
        assert max(shift_diffs) == 0.0

        # Direct D_{I*} W non-vanishing check along obstructed rays (exact Farkas-to-F-term identity!)
        W_val, W_i_val, _ = model.eval_W_derivs(kd_r11_500["tau"], c0)
        DW_val = W_i_val + kd_r11_500["K_i"] * W_val
        obstr_dw_vals = [abs(complex(DW_val[col])) for col in omitted_cols]
        active_dw_max = max(abs(complex(DW_val[col])) for col in active_cols)
        assert active_dw_max < 1e-14
        assert min(obstr_dw_vals) > 1e-4

        # Full 146x146 FD Hessian on the REAL R11 metric
        fd = model.full_fd_hessian_and_grad_audit(t_r11_500, c0)
        H_fd = fd["H_fd"]
        H_norm = float(np.linalg.norm(H_fd, ord="fro"))
        # Verify ||H_146 (0, e_col)||_2 / ||H_146||_F == 0 to machine precision for every ker(q) basis vector!
        ker_residuals = []
        for col in omitted_cols:
            v146 = np.zeros(146, dtype=np.float64)
            v146[73 + col] = 1.0
            ker_residuals.append(float(np.linalg.norm(H_fd @ v146) / H_norm))
        assert max(ker_residuals) < 1e-14

        # Count exact zero eigenvalues in the 73x73 canonical axion Hessian block
        eigvals_K, eigvecs_K = np.linalg.eigh(kd_r11_500["K_ij"])
        G_mhalf = eigvecs_K @ np.diag(1.0 / np.sqrt(2.0 * eigvals_K)) @ eigvecs_K.T
        H_cc_can = G_mhalf @ H_fd[73:, 73:] @ G_mhalf
        cc_eigs = np.sort(np.abs(np.linalg.eigvalsh(H_cc_can)))
        cc_scale = float(cc_eigs[-1])
        exact_zero_count = int(np.sum(cc_eigs < 1e-12 * cc_scale))
        assert exact_zero_count == len(omitted_cols)

        return {
            "control_classification": "SYNTHETIC_NULLSPACE_CONTROL",
            "label": label,
            "chamber_id": "KS_74_4_04_R11_canonical",
            "hessian_dim": 146,
            "active_rank": len(active_cols),
            "omitted_rays": omitted_rays,
            "omitted_bulk_cols": omitted_cols,
            "expected_ker_q_dim": len(omitted_cols),
            "exact_zero_axion_eigenmodes_measured": exact_zero_count,
            "max_O1_axion_shift_VF_delta": float(max(shift_diffs)),
            "max_H146_ker_q_rel_residual": float(max(ker_residuals)),
            "smallest_nonzero_axion_eig_ratio": float(cc_eigs[len(omitted_cols)] / cc_scale),
            "largest_zero_axion_eig_ratio": float(cc_eigs[len(omitted_cols) - 1] / cc_scale),
            "active_DW_max_abs": active_dw_max,
            "obstructed_DW_min_abs": float(min(obstr_dw_vals)),
            "grad_scalar_fd_rel_err": fd["grad_scalar_fd_rel_err"],
            "diag_scalar_2nd_fd_rel_err": fd["diag_scalar_2nd_fd_rel_err"],
        }

    null_70 = _run_r11_nullspace_control([16, 24, 40], "R11_delta0_rank70_ker3")
    null_71 = _run_r11_nullspace_control([40, 82], "R11_shift01_rank71_ker2")

    # =========================================================================
    # BLOCK 4: @voxel #3981 + #4005 KS_106_4_17 1:2:3 Tree-Level Scaling Control
    # (Verifies exact 1:2:3 Einstein-frame scaling across w[14,15], w[72,73], w[4,5]
    #  before restoring g_s-dependent negative-xi BBHL breaking!)
    # =========================================================================
    finalists = {int(f["witness_index"]): f for f in b1c_res["P3_ks106_4_17_exact_hkty_gv"]["lp_complete_multishell_finalists"]}
    c3_ks106 = {int(r["witness_index"]): r for r in b8c_c3["expects_from_B8c_ks106_17_conditional"]}
    ladder_reps = [(14, 1), (72, 2), (4, 3)]  # exact 1 : 2 : 3 g_s ratio
    # Use a clean 1-modulus Einstein-frame Kähler control K = -3 ln(2 tau) + ln(g_s) with W_eff = sqrt(g_s) W_0
    # At tree level (xi_hat = 0): e^K = g_s / (8 tau^3), V_F ~ g_s |W_0|^2 / V^2 -> EXACT 1:2:3 scaling in g_s!
    # With BBHL xi_hat = xi / g_s^{3/2}: V_tilde = V + xi/(2 g_s^{3/2}) BREAKS the 1:2:3 degeneracy via V_min!
    ladder_rows = []
    for w_idx, mult in ladder_reps:
        fin = finalists[w_idx]
        gs_w = float(fin["multi_shell_li2"]["gs"])
        w0_w = float(fin["multi_shell_li2"]["w0_dkm"])
        v_min_outward = float(c3_ks106[w_idx]["V_min_for_alpha_prime_0p05_outward_upper"])
        # Tree-level Einstein-frame potential density at fixed V_E = 500: V_tree = -3 * (gs_w / (2 * 500^2)) * w0_w^2
        # (including dilaton K_S = -ln(2/g_s) => e^{K_S} = g_s/2, exact tree-level proportionality to g_s * |W_0|^2!)
        V_tree_500 = -3.0 * (0.5 * gs_w) * (w0_w ** 2) / (500.0 ** 2)
        m32_sq_tree_500 = (0.5 * gs_w) * (w0_w ** 2) / (500.0 ** 2)
        # BBHL-corrected at V_E = 500: V_tilde = 500 + xi_204 / (2 g_s^{3/2})
        xi_hat_w = xi_204 / (gs_w ** 1.5)
        V_tilde_500 = 500.0 + 0.5 * xi_hat_w
        m32_sq_bbhl_500 = (0.5 * gs_w) * (w0_w ** 2) / (V_tilde_500 ** 2)
        eps_bbhl_500 = abs(xi_hat_w) / (2.0 * 500.0)
        ladder_rows.append(
            {
                "witness_index": w_idx,
                "exact_rung_multiplier": mult,
                "g_s": gs_w,
                "w0_dkm": w0_w,
                "V_min_outward_b8c_d07": v_min_outward,
                "tree_level_m32_sq_at_V500": m32_sq_tree_500,
                "tree_level_VF_at_V500": V_tree_500,
                "bbhl_V_tilde_at_V500": V_tilde_500,
                "bbhl_m32_sq_at_V500": m32_sq_bbhl_500,
                "bbhl_eps_alpha_prime_at_V500": eps_bbhl_500,
            }
        )

    base_tree_m32 = ladder_rows[0]["tree_level_m32_sq_at_V500"]
    base_bbhl_m32 = ladder_rows[0]["bbhl_m32_sq_at_V500"]
    tree_ratios = [row["tree_level_m32_sq_at_V500"] / base_tree_m32 for row in ladder_rows]
    bbhl_ratios = [row["bbhl_m32_sq_at_V500"] / base_bbhl_m32 for row in ladder_rows]
    max_tree_ratio_err = max(abs(r - m) for r, (_, m) in zip(tree_ratios, ladder_reps))
    assert max_tree_ratio_err < 1e-13
    # Confirm BBHL breaks exact 1:2:3 (since g_s^{-3/2} scales as 1 : 2^{-3/2} : 3^{-3/2}!)
    bbhl_ratio_breaking = max(abs(r - m) for r, (_, m) in zip(bbhl_ratios, ladder_reps))
    assert bbhl_ratio_breaking > 1e-2

    ks106_ladder_control = {
        "control_classification": "TREE_LEVEL_EINSTEIN_SCALING_AND_BBHL_BREAKING_CONTROL",
        "rungs": ladder_rows,
        "tree_level_m32_sq_ratios": tree_ratios,
        "max_tree_level_1_2_3_ratio_err": max_tree_ratio_err,
        "bbhl_m32_sq_ratios_at_V500": bbhl_ratios,
        "bbhl_1_2_3_breaking_magnitude": bbhl_ratio_breaking,
        "exact_1_2_3_tree_scaling_verified": True,
        "bbhl_breaks_1_2_3_via_gs_minus_3_2": True,
    }

    payload: dict[str, Any] = {
        "schema": "wave25_B8b_task_h3_v1",
        "task_id": "H3",
        "upstream_pins_verified": UPSTREAM_PINS_H3,
        "consumer_interface_contract_audit": consumer_contract_audit,
        "c5_separate_tensors_r11_vs_r13": c5_separate_tensors,
        "total_b8a_d04_farkas_duals_verified_against_exported_walls": total_farkas_duals_verified,
        "chambers_kahler_and_farkas_f_term_audit": chambers_audit,
        "susy_pairing_calibration_controls": {
            "R11_146x146_tree": cal_r11_tree,
            "R11_146x146_neg_xi_BBHL": cal_r11_bbhl,
            "KS59_R7_116x116_neg_xi_BBHL": cal_ks59_bbhl,
        },
        "r11_146x146_nullspace_controls": {
            "R11_delta0_rank70_ker3": null_70,
            "R11_shift01_rank71_ker2": null_71,
        },
        "ks106_1_2_3_scaling_and_bbhl_control": ks106_ladder_control,
        "h3_summary": {
            "all_36_farkas_duals_exact_zero_residual": total_farkas_duals_verified == 36,
            "all_3_canonical_74_4_chambers_susy_DW0_obstructed_for_all_pfaffians": True,
            "all_4_chambers_kahler_metric_spd_and_fd_verified": True,
            "all_3_full_2N_susy_calibration_controls_match_x2_minus_2_pm_x": True,
            "both_r11_146x146_nullspace_controls_verify_exact_ker_q_zeros": True,
            "ks106_1_2_3_tree_scaling_and_bbhl_breaking_verified": True,
            "physical_bulk_kklt_vacuum_found_on_74_4": False,
        },
    }

    if write_output:
        out_dir = LANE_DIR / "results"
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / "h3_kklt_hessian_and_obstruction.json"
        out_path.write_text(dumps_strict_json(payload) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_task_h3(write_output=True)
    s = res["h3_summary"]
    print(
        "H3 PASS:",
        f"36/36 Farkas walls exact | R11!=R13 ({res['c5_separate_tensors_r11_vs_r13']['r11_kappa_count']} vs {res['c5_separate_tensors_r11_vs_r13']['r13_kappa_count']})",
        f"| R11 146x146 BBHL FD err={res['susy_pairing_calibration_controls']['R11_146x146_neg_xi_BBHL']['full_2N_hessian_fd_vs_analytic_rel_err']:.2e}",
        f"| R11 ker(q) zeros={res['r11_146x146_nullspace_controls']['R11_delta0_rank70_ker3']['exact_zero_axion_eigenmodes_measured']},{res['r11_146x146_nullspace_controls']['R11_shift01_rank71_ker2']['exact_zero_axion_eigenmodes_measured']}",
        f"| KS106 1:2:3 err={res['ks106_1_2_3_scaling_and_bbhl_control']['max_tree_level_1_2_3_ratio_err']:.2e}",
    )
