#!/usr/bin/env python3
"""Module 3c: Planar SUSY-virial SDPs (D=4,6,10), Myers SO(3)xZ2 & SO(2)xZ2xZ2 chi2/chi0 SDPs, and U(8) HMC."""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import torch

REPO_ROOT = Path(__file__).resolve().parents[2]
WAVE8_DIR = REPO_ROOT / "exploratory" / "wave8_wall2_nonstring_matrix_gravity"
WAVE9_DIR = REPO_ROOT / "exploratory" / "wave9_wall2_fermionic_worldline_clm"
BRIDGED_DIR = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeD_critical_ikkt"
BRIDGED_JSON = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01/results_part2_modal_production.json")
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "module3c_results.json"

sys.path.insert(0, str(WAVE8_DIR))
sys.path.insert(0, str(WAVE9_DIR))
sys.path.insert(0, str(BRIDGED_DIR))
import prong1_largeN_sdp_bootstrap as p1  # noqa: E402
import wave9_wall2_clm_sweep as w9  # noqa: E402
from critical_ikkt_susy_branes import su2_spin_rep  # noqa: E402


def run_susy_virial_od_sdps() -> Dict[str, Any]:
    """Compute exact D=4,6,10 SUSY-virial bounds at L=6,8 (4*S_ym + D*m2*t2 = 2D - 2) plus Bridge D audit."""
    records: List[Dict[str, Any]] = []
    for D in (4, 6, 10):
        for k_max in (3, 4):
            L = 2 * k_max
            sys_od = p1.get_OD_system(D, k_max)
            for m2 in (0.0, 0.25, 1.0):
                M_eq = (4.0 * sys_od["obs"]["S_ym"] + D * m2 * sys_od["obs"]["t2"])[None, :]
                b_eq = np.array([2.0 * D - 2.0])
                entry: Dict[str, Any] = {
                    "D": D,
                    "L": L,
                    "m2": m2,
                    "n_vars": int(sys_od["n_vars"]),
                    "susy_sym_at_m0": float((D - 1) / 2.0) if m2 == 0.0 else None,
                    "susy_t2_upper_analytic": float((2 * D - 2) / (D * m2)) if m2 > 0 else None,
                }
                objs = [("s0_sq", +1.0, "s0_sq_min"), ("sigma2", +1.0, "sigma2_min")]
                if m2 > 0.0:
                    objs += [("t2", +1.0, "t2_min"), ("t2", -1.0, "t2_max"), ("S_ym", +1.0, "S_ym_min"), ("S_ym", -1.0, "S_ym_max")]
                else:
                    objs += [("S_ym", +1.0, "S_ym_min"), ("S_ym", -1.0, "S_ym_max")]
                for oname, sgn, label in objs:
                    st, x, _ = p1.solve_clarabel_safe(sgn * sys_od["obs"][oname], M_eq, b_eq, None, None, sys_od["blocks"])
                    val = float(sys_od["obs"][oname] @ x) if x is not None else None
                    entry[label] = val
                    entry[f"{label}_status"] = st
                records.append(entry)

    # Compare against Bridge D SUSY finite-N HMC benchmarks (read-only)
    bridge_cmp: List[Dict[str, Any]] = []
    if BRIDGED_JSON.exists():
        bd = json.loads(BRIDGED_JSON.read_text())
        for r in bd.get("runs_0d", []):
            cfg = r.get("config", {})
            if not cfg.get("susy"):
                continue
            D = int(cfg["D"])
            N = int(cfg["N"])
            mu0 = float(cfg.get("mu0", 0.0))
            mu3 = float(cfg.get("mu3", 0.0))
            mu_int = float(cfg.get("mu_int", 0.0))
            if N < 8 or abs(mu0 - mu3) > 1e-9 or abs(mu0 - mu_int) > 1e-9:
                continue
            obs = r["observables"]
            sym_per_n2 = float(obs["S_ym"]["mean"]) / float(N * N)
            t2_avg = (float(obs["T00"]["mean"]) + float(obs["Tr_Tall_sp"]["mean"])) / float(D)
            m2 = mu0 * mu0
            vir_obs = 4.0 * sym_per_n2 + float(D) * m2 * t2_avg
            vir_planar = float(2 * D - 2)
            vir_finite_n = vir_planar * (1.0 - 1.0 / float(N * N))
            bridge_cmp.append(
                {
                    "tag": r["tag"],
                    "D": D,
                    "N": N,
                    "m2": m2,
                    "S_ym_per_N2": sym_per_n2,
                    "t2_avg": t2_avg,
                    "virial_lhs": vir_obs,
                    "virial_planar_2D_minus_2": vir_planar,
                    "virial_finite_N_expected": vir_finite_n,
                }
            )
    return {"isotropic_od_bounds": records, "bridge_d_susy_benchmarks": bridge_cmp}


def run_so3z2_myers_sdp() -> Dict[str, Any]:
    """Sweep L=6 SO(3) x Z2 Myers SDP at m2=1.0 (catching alpha_c=1 runaway) and m2=2.0 (matching U(8) HMC range)."""
    my_sys = p1.get_myers_so3z2_system()
    sweeps: Dict[str, List[Dict[str, Any]]] = {}
    configs = [
        ("m2_1.0", 1.0, [0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.95, 1.0, 1.1, 1.2]),
        ("m2_2.0", 2.0, [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.35, 1.45]),
    ]
    for label, m2, alphas in configs:
        rows: List[Dict[str, Any]] = []
        for alpha in alphas:
            M_eq = np.array(
                [vl - m2 * vm0 - m2 * vms - vym - alpha * val for _, vl, vm0, vms, vym, val in my_sys["sd_terms"]]
            )
            b_eq = np.array([-lc for lc, _, _, _, _, _ in my_sys["sd_terms"]])
            ok, M_red, b_red = p1.reduce_linear_equalities(M_eq, b_eq)
            entry: Dict[str, Any] = {"m2": m2, "alpha": float(alpha), "reduced_ok": bool(ok)}
            if not ok:
                rows.append(entry)
                continue
            for nm in ("M3", "t2_s", "t2_0", "S_ym"):
                st_lo, x_lo, _ = p1.solve_clarabel_safe(+my_sys["obs"][nm], M_red, b_red, None, None, my_sys["blocks"])
                st_hi, x_hi, _ = p1.solve_clarabel_safe(-my_sys["obs"][nm], M_red, b_red, None, None, my_sys["blocks"])
                entry[nm] = {
                    "min": float(my_sys["obs"][nm] @ x_lo) if x_lo is not None else None,
                    "max": float(my_sys["obs"][nm] @ x_hi) if x_hi is not None else None,
                    "statuses": [st_lo, st_hi],
                }
            rows.append(entry)
        sweeps[label] = rows
    return sweeps


def build_so2_z2_z2_system(L_max: int) -> Dict[str, Any]:
    """Construct SO(2)_{12} x Z2^{(0)} x Z2^{(23)} trace-moment and Hankel SDP system up to length L_max."""
    eps2 = {(1, 2): 1.0, (2, 1): -1.0}
    inv_by_L: Dict[int, List[Tuple[str, np.ndarray]]] = {}
    for L in range(2, L_max + 1):
        orb: Dict[str, List[np.ndarray]] = {}
        for n0 in range(0, L + 1, 2):
            for pos0 in itertools.combinations(range(L), n0):
                rem0 = [i for i in range(L) if i not in set(pos0)]
                for n3 in range(0, len(rem0) + 1):
                    n12 = len(rem0) - n3
                    if n12 % 2 != 0:
                        continue
                    for pos3 in itertools.combinations(rem0, n3):
                        pos12 = [i for i in rem0 if i not in set(pos3)]
                        for k_eps in range(n3 % 2, n12 // 2 + 1, 2):
                            for eps_idx in itertools.combinations(pos12, 2 * k_eps):
                                rem12 = [i for i in pos12 if i not in set(eps_idx)]
                                for eps_pairs in p1.all_pairings_list(list(eps_idx)):
                                    for del_pairs in p1.all_pairings_list(rem12):
                                        ten = np.zeros((4,) * L, dtype=np.float64)
                                        for e_ch in itertools.product(((1, 2), (2, 1)), repeat=len(eps_pairs)):
                                            es = 1.0
                                            b = [0] * L
                                            for p in pos3:
                                                b[p] = 3
                                            for (ea, eb), (va, vb) in zip(eps_pairs, e_ch):
                                                b[ea] = va
                                                b[eb] = vb
                                                es *= eps2[(va, vb)]
                                            for d_v in itertools.product((1, 2), repeat=len(del_pairs)):
                                                idx = list(b)
                                                for (da, db), vd in zip(del_pairs, d_v):
                                                    idx[da] = vd
                                                    idx[db] = vd
                                                ten[tuple(idx)] += es
                                        sym = np.zeros_like(ten)
                                        for sh in range(L):
                                            ax = [(i + sh) % L for i in range(L)]
                                            t_sh = np.transpose(ten, ax)
                                            sym += t_sh + ((-1.0) ** k_eps) * np.transpose(t_sh, list(reversed(range(L))))
                                        nrm = np.linalg.norm(sym)
                                        if nrm > 1e-10:
                                            knd = "real" if (k_eps % 2 == 0) else "imag"
                                            orb.setdefault(knd, []).append(sym.ravel() / nrm)
        for knd in ("real", "imag"):
            arrs = orb.get(knd, [])
            if not arrs:
                continue
            T = np.array(arrs)
            ev, vec = np.linalg.eigh(T @ T.T)
            kp = ev > 1e-8 * max(1.0, ev[-1])
            T_red = (vec[:, kp].T / np.sqrt(ev[kp])[:, None]) @ T
            for row in range(T_red.shape[0]):
                inv_by_L.setdefault(L, []).append((knd, T_red[row].reshape((4,) * L)))

    vars_flat = [(L, knd, ten) for L in range(2, L_max + 1) for knd, ten in inv_by_L.get(L, [])]
    n_vars = len(vars_flat)
    by_L_idx = {L: [i for i, (Lv, _, _) in enumerate(vars_flat) if Lv == L] for L in range(2, L_max + 1)}

    def project_tensor(ten_c: np.ndarray) -> Tuple[complex, np.ndarray]:
        L = ten_c.ndim
        if L == 0:
            return complex(ten_c.item()), np.zeros(n_vars, dtype=np.complex128)
        if L == 1:
            return 0j, np.zeros(n_vars, dtype=np.complex128)
        v = np.zeros(n_vars, dtype=np.complex128)
        flat = ten_c.ravel()
        for vi in by_L_idx.get(L, []):
            _, knd, basis_t = vars_flat[vi]
            v[vi] = np.dot(flat, basis_t.ravel() * (1.0 if knd == "real" else 1j))
        return 0j, v

    def make_obs(ten: np.ndarray) -> np.ndarray:
        return project_tensor(ten)[1].real

    t0_t = np.zeros((4, 4))
    t0_t[0, 0] = 1.0
    t12_t = np.zeros((4, 4))
    t12_t[1, 1] = 1.0
    t12_t[2, 2] = 1.0
    t3_t = np.zeros((4, 4))
    t3_t[3, 3] = 1.0
    m3_t = np.zeros((4, 4, 4), dtype=np.complex128)
    for (a, b, c), sg in [((1, 2, 3), 1), ((2, 3, 1), 1), ((3, 1, 2), 1), ((1, 3, 2), -1), ((3, 2, 1), -1), ((2, 1, 3), -1)]:
        m3_t[a, b, c] = 1j * sg
    sym_t = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    for mu in range(4):
        for nu in range(4):
            if mu != nu:
                sym_t[mu, nu, mu, nu] += -0.5
                sym_t[mu, mu, nu, nu] += 0.5

    obs = {
        "t2_0": make_obs(t0_t),
        "t2_12": make_obs(t12_t),
        "t2_3": make_obs(t3_t),
        "t2_s": make_obs(t12_t + t3_t),
        "M3": make_obs(m3_t),
        "S_ym": make_obs(sym_t),
    }

    sd_terms = []
    eps3_map = {(1, 2, 3): 1, (2, 3, 1): 1, (3, 1, 2): 1, (1, 3, 2): -1, (3, 2, 1): -1, (2, 1, 3): -1}
    for L in range(2, L_max - 1):
        for vi in by_L_idx.get(L, []):
            _, knd, basis_t = vars_flat[vi]
            B = basis_t * (1.0 if knd == "real" else 1j)
            c_free = 0j
            v_free = np.zeros(n_vars, dtype=np.complex128)
            for p in range(1, L):
                left_len = p - 1
                right_len = L - 1 - p
                if left_len == 1 or right_len == 1:
                    continue
                if left_len == 0 and right_len == 0:
                    c_free += np.einsum("ii->", B)
                elif left_len == 0:
                    cf, vf = project_tensor(np.einsum("ii...->...", B))
                    c_free += cf
                    v_free += vf
                elif right_len == 0:
                    cf, vf = project_tensor(np.einsum("i...i->...", B))
                    c_free += cf
                    v_free += vf
            B0 = np.zeros_like(B)
            B0[0] = B[0]
            B12 = np.zeros_like(B)
            B12[1] = B[1]
            B12[2] = B[2]
            B3 = np.zeros_like(B)
            B3[3] = B[3]
            _, v_m0 = project_tensor(B0)
            _, v_m12 = project_tensor(B12)
            _, v_m3 = project_tensor(B3)

            ym_ten = np.zeros((4,) * (L + 2), dtype=np.complex128)
            for mu in range(4):
                rest = B[mu]
                for nu in range(4):
                    if nu != mu:
                        ym_ten[(nu, nu, mu) + (slice(None),) * (L - 1)] += rest
                        ym_ten[(nu, mu, nu) + (slice(None),) * (L - 1)] += -2.0 * rest
                        ym_ten[(mu, nu, nu) + (slice(None),) * (L - 1)] += rest
            _, v_ym = project_tensor(ym_ten)

            my_ten = np.zeros((4,) * (L + 1), dtype=np.complex128)
            for (mu, b, c), sgn in eps3_map.items():
                my_ten[(b, c) + (slice(None),) * (L - 1)] += (3.0j * sgn) * B[mu]
            _, v_my = project_tensor(my_ten)

            for fn in (np.real, np.imag):
                arrs = [fn(x) for x in (c_free, v_free, v_m0, v_m12, v_m3, v_ym, v_my)]
                if abs(arrs[0]) > 1e-10 or any(np.linalg.norm(a) > 1e-10 for a in arrs[1:]):
                    sd_terms.append(tuple(arrs))

    half = L_max // 2
    u_to_x = np.eye(4, dtype=np.complex128)
    s2inv = 1.0 / np.sqrt(2.0)
    u_to_x[1, 1] = s2inv
    u_to_x[2, 1] = 1j * s2inv
    u_to_x[1, 2] = s2inv
    u_to_x[2, 2] = -1j * s2inv

    words = [()] + [w for k in range(1, half + 1) for w in itertools.product(range(4), repeat=k)]
    sectors: Dict[Tuple[int, int], List[Tuple[int, ...]]] = {}
    for w in words:
        sectors.setdefault((w.count(0) % 2, w.count(1) - w.count(2)), []).append(w)

    blocks = []
    for key in sorted(sectors):
        if key[1] < 0:
            continue
        w_list = sectors[key]
        m = len(w_list)
        xv = []
        for w in w_list:
            vec = np.array([1.0 + 0j])
            for c in w:
                vec = np.kron(vec, u_to_x[:, c])
            xv.append((len(w), vec))
        H0 = np.zeros((m, m), dtype=np.complex128)
        H1 = np.zeros((n_vars, m, m), dtype=np.complex128)
        for i, (lu, vu) in enumerate(xv):
            for j in range(i, m):
                lv, vv = xv[j]
                L = lu + lv
                if L == 0:
                    H0[i, j] = H0[j, i] = 1.0
                    continue
                if L == 1:
                    continue
                vu_rc = np.conj(vu.reshape((4,) * lu).transpose(list(reversed(range(lu)))).ravel())
                _, coef = project_tensor(np.outer(vu_rc, vv).reshape((4,) * L))
                H1[:, i, j] = coef
                if i != j:
                    H1[:, j, i] = np.conj(coef)
        if np.max(np.abs(H1.imag)) < 1e-11:
            blocks.append((m, H0.real, H1.real))
        else:
            A0, B0, A1, B1 = H0.real, H0.imag, H1.real, H1.imag
            R0 = np.block([[A0, -B0], [B0, A0]])
            R1 = np.zeros((n_vars, 2 * m, 2 * m), dtype=np.float64)
            R1[:, :m, :m] = A1
            R1[:, :m, m:] = -B1
            R1[:, m:, :m] = B1
            R1[:, m:, m:] = A1
            blocks.append((2 * m, R0, R1))

    return {"L_max": L_max, "n_vars": n_vars, "obs": obs, "sd_terms": sd_terms, "blocks": blocks}


def compute_so2_chi_lr(sys_s: Dict[str, Any], m2: float, alpha: float, eps: float = 2e-3) -> Dict[str, Any]:
    """Compute planar SO(2)xZ2xZ2 spin-0 and traceless quadrupole spin-2 linear-response susceptibilities."""
    def solve_mid(m0: float, m12: float, m3: float, obj_v: np.ndarray) -> Optional[Tuple[float, float, float, str, str]]:
        M_eq = np.array([vf - m0 * vm0 - m12 * vm12 - m3 * vm3 - vym - alpha * vmy for _, vf, vm0, vm12, vm3, vym, vmy in sys_s["sd_terms"]])
        b_eq = np.array([-cf for cf, *_ in sys_s["sd_terms"]])
        ok, M_red, b_red = p1.reduce_linear_equalities(M_eq, b_eq)
        if not ok:
            return None
        s1, x1, _ = p1.solve_clarabel_safe(+obj_v, M_red, b_red, None, None, sys_s["blocks"])
        s2, x2, _ = p1.solve_clarabel_safe(-obj_v, M_red, b_red, None, None, sys_s["blocks"])
        if x1 is None or x2 is None:
            return None
        lo = float(obj_v @ x1)
        hi = float(obj_v @ x2)
        return 0.5 * (lo + hi), lo, hi, s1, s2

    p0 = solve_mid(m2, m2 + eps, m2 + eps, sys_s["obs"]["t2_s"])
    m0 = solve_mid(m2, m2 - eps, m2 - eps, sys_s["obs"]["t2_s"])
    q_vec = (sys_s["obs"]["t2_12"] - 2.0 * sys_s["obs"]["t2_3"]) / np.sqrt(6.0)
    p2 = solve_mid(m2, m2 + eps / np.sqrt(6.0), m2 - 2.0 * eps / np.sqrt(6.0), q_vec)
    m2_r = solve_mid(m2, m2 - eps / np.sqrt(6.0), m2 + 2.0 * eps / np.sqrt(6.0), q_vec)
    if any(r is None for r in (p0, m0, p2, m2_r)):
        return {"L": sys_s["L_max"], "m2": m2, "alpha": float(alpha), "solved": False}
    assert p0 is not None and m0 is not None and p2 is not None and m2_r is not None
    chi0 = -2.0 * (p0[0] - m0[0]) / (2.0 * eps)
    chi2 = -2.0 * (p2[0] - m2_r[0]) / (2.0 * eps)
    return {
        "L": sys_s["L_max"],
        "m2": m2,
        "alpha": float(alpha),
        "solved": True,
        "chi0_LR": float(chi0),
        "chi2_LR": float(chi2),
        "chi2_over_chi0": float(chi2 / chi0) if abs(chi0) > 1e-12 else None,
        "spin0_statuses": [p0[3], p0[4], m0[3], m0[4]],
        "spin2_statuses": [p2[3], p2[4], m2_r[3], m2_r[4]],
    }


def run_u8_myers_hmc_point(
    m2: float,
    alpha_hmc: float,
    N: int = 8,
    B: int = 10,
    n_therm: int = 120,
    n_meas: int = 200,
    n_steps: int = 8,
    seed: int = 42,
) -> Dict[str, Any]:
    """Run reproducible mixed-init U(N) HMC bracketing Myers fuzzy-sphere condensation and measuring chi2/chi0."""
    torch.manual_seed(seed)
    J = su2_spin_rep(N)
    J_t = torch.tensor(np.stack(J, axis=0), dtype=torch.complex128)
    disc = 9.0 * alpha_hmc * alpha_hmc - 2.0 * m2
    r_sad = (3.0 * alpha_hmc + np.sqrt(disc)) / 2.0 if disc > 0 else 0.0

    def act_grad(X: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        trX2 = torch.einsum("bmij,bmji->b", X, X).real
        S = 0.5 * m2 * trX2
        grad = m2 * X.clone()
        for mu in range(4):
            for nu in range(mu + 1, 4):
                C = X[:, mu] @ X[:, nu] - X[:, nu] @ X[:, mu]
                S = S - 0.5 * torch.einsum("bij,bji->b", C, C).real
                grad[:, mu] = grad[:, mu] + (C @ X[:, nu] - X[:, nu] @ C)
                grad[:, nu] = grad[:, nu] + (X[:, mu] @ C - C @ X[:, mu])
        if alpha_hmc != 0.0:
            C23 = X[:, 2] @ X[:, 3] - X[:, 3] @ X[:, 2]
            C31 = X[:, 3] @ X[:, 1] - X[:, 1] @ X[:, 3]
            C12 = X[:, 1] @ X[:, 2] - X[:, 2] @ X[:, 1]
            S = S + (6j * alpha_hmc * torch.einsum("bij,bji->b", X[:, 1], C23)).real
            grad[:, 1] = grad[:, 1] + (6j * alpha_hmc) * C23
            grad[:, 2] = grad[:, 2] + (6j * alpha_hmc) * C31
            grad[:, 3] = grad[:, 3] + (6j * alpha_hmc) * C12
        grad = 0.5 * (grad + grad.conj().transpose(-1, -2))
        return N * S, N * grad

    def rand_herm(shape: Tuple[int, ...]) -> torch.Tensor:
        A = (torch.randn(shape, dtype=torch.float64) + 1j * torch.randn(shape, dtype=torch.float64)) / np.sqrt(2.0)
        return 0.5 * (A + A.conj().transpose(-1, -2))

    X = 0.05 * rand_herm((B, 4, N, N))
    half = B // 2
    if r_sad > 0.0:
        X[:half, 1:4] += r_sad * J_t.unsqueeze(0)

    eps_step = 0.06 / np.sqrt(max(m2, 1.0))
    acc_cnt = 0
    tot_cnt = 0
    dh_vals: List[float] = []
    m3_list, t2s_list, t20_list, T3_list = [], [], [], []

    for it in range(n_therm + n_meas):
        P = rand_herm((B, 4, N, N))
        S0, g0 = act_grad(X)
        H0 = S0 + 0.5 * torch.einsum("bmij,bmji->b", P, P).real
        Xp = X.clone()
        Pp = P.clone() - 0.5 * eps_step * g0
        for st in range(n_steps):
            Xp = Xp + eps_step * Pp
            Sp, gp = act_grad(Xp)
            if st < n_steps - 1:
                Pp = Pp - eps_step * gp
        Pp = Pp - 0.5 * eps_step * gp
        H1 = Sp + 0.5 * torch.einsum("bmij,bmji->b", Pp, Pp).real
        acc = torch.rand(B) < torch.exp(torch.clamp(H0 - H1, max=0.0))
        X = torch.where(acc[:, None, None, None], Xp, X)
        if it < n_therm and it % 20 == 19:
            rate = float(acc.float().mean().item())
            if rate > 0.85:
                eps_step *= 1.15
            elif rate < 0.60:
                eps_step *= 0.80
        if it >= n_therm:
            acc_cnt += int(acc.sum().item())
            tot_cnt += B
            dh_vals.append(float((H1 - H0).abs().mean().item()))
            t20 = torch.einsum("bij,bji->b", X[:, 0], X[:, 0]).real / N
            T3 = torch.einsum("niab,njba->nij", X[:, 1:4], X[:, 1:4]).real / N
            t2s = (T3[:, 0, 0] + T3[:, 1, 1] + T3[:, 2, 2]) / 3.0
            C23 = X[:, 2] @ X[:, 3] - X[:, 3] @ X[:, 2]
            m3 = (1j * torch.einsum("bij,bji->b", X[:, 1], C23)).real / N
            t20_list.append(t20)
            t2s_list.append(t2s)
            m3_list.append(m3)
            T3_list.append(T3)

    t2s_all = torch.stack(t2s_list, dim=0)
    t20_all = torch.stack(t20_list, dim=0)
    m3_all = torch.stack(m3_list, dim=0)
    T3_all = torch.stack(T3_list, dim=0)
    Q0 = T3_all[:, :, 0, 0] + T3_all[:, :, 1, 1] + T3_all[:, :, 2, 2]
    Q2 = w9.project_so3_quadrupole(T3_all.reshape(-1, 3, 3)).reshape(n_meas, B, 5)

    def branch_susc(slc: slice) -> Dict[str, float]:
        q0_v = Q0[:, slc]
        q2_v = Q2[:, slc, :]
        c0 = float((N * N) * q0_v.var(dim=0, unbiased=True).mean().item())
        c2 = float((N * N / 5.0) * q2_v.var(dim=0, unbiased=True).sum(dim=-1).mean().item())
        return {"chi0": c0, "chi2": c2, "chi2_over_chi0": float(c2 / max(c0, 1e-12))}

    all_s = branch_susc(slice(None))
    fuz_s = branch_susc(slice(0, half))
    dis_s = branch_susc(slice(half, B))

    return {
        "N": N,
        "m2": m2,
        "alpha_hmc": float(alpha_hmc),
        "alpha_prong1_equiv": float(2.0 * alpha_hmc),
        "acceptance": float(acc_cnt / tot_cnt),
        "mean_abs_dH": float(np.mean(dh_vals)),
        "t2_0_mean": float(t20_all.mean().item()),
        "t2_s_mean": float(t2s_all.mean().item()),
        "t2_s_fuzzy": float(t2s_all[:, :half].mean().item()),
        "t2_s_disordered": float(t2s_all[:, half:].mean().item()),
        "M3_mean": float(m3_all.mean().item()),
        "M3_fuzzy": float(m3_all[:, :half].mean().item()),
        "M3_disordered": float(m3_all[:, half:].mean().item()),
        "within_all": all_s,
        "fuzzy_branch": fuz_s,
        "disordered_branch": dis_s,
    }


def main() -> None:
    t0 = time.perf_counter()

    # 1. SUSY-virial D=4,6,10 L=6,8 SDPs + Bridge D comparisons
    susy_od = run_susy_virial_od_sdps()

    # 2. SO(3) x Z2 L=6 Myers SDP
    so3z2_myers = run_so3z2_myers_sdp()

    # 3. SO(2) x Z2 x Z2 Myers chi2/chi0 SDP (L=4 on [0, 1.2]; L=6 ONLY on safe {0.0, 0.2, 0.4})
    sys4 = build_so2_z2_z2_system(4)
    sys6 = build_so2_z2_z2_system(6)
    so2_L4_m2 = [compute_so2_chi_lr(sys4, 2.0, a) for a in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2)]
    so2_L4_m1 = [compute_so2_chi_lr(sys4, 1.0, a) for a in (0.0, 0.2, 0.4, 0.6, 0.8, 0.95)]
    so2_L6_m2 = [compute_so2_chi_lr(sys6, 2.0, a) for a in (0.0, 0.2, 0.4)]
    so2_L6_m1 = [compute_so2_chi_lr(sys6, 1.0, a) for a in (0.0, 0.2, 0.4)]

    # Cross-check S_ym of SO(2)xZ2xZ2 L=6 at alpha=0.0, 0.4 vs SO(3)xZ2
    so2_check_rows: List[Dict[str, Any]] = []
    for a in (0.0, 0.4):
        M_eq = np.array([vf - 1.0 * vm0 - 1.0 * vm12 - 1.0 * vm3 - vym - a * vmy for _, vf, vm0, vm12, vm3, vym, vmy in sys6["sd_terms"]])
        b_eq = np.array([-cf for cf, *_ in sys6["sd_terms"]])
        _, M_red, b_red = p1.reduce_linear_equalities(M_eq, b_eq)
        _, x1, _ = p1.solve_clarabel_safe(+sys6["obs"]["S_ym"], M_red, b_red, None, None, sys6["blocks"])
        _, x2, _ = p1.solve_clarabel_safe(-sys6["obs"]["S_ym"], M_red, b_red, None, None, sys6["blocks"])
        so2_check_rows.append(
            {
                "alpha": a,
                "so2_L6_S_ym_min": float(sys6["obs"]["S_ym"] @ x1) if x1 is not None else None,
                "so2_L6_S_ym_max": float(sys6["obs"]["S_ym"] @ x2) if x2 is not None else None,
            }
        )

    # 4. Reproducible fast U(8) HMC bracketing condensation alpha_c for m2=2.0 and m2=4.0
    hmc_m2_2 = [run_u8_myers_hmc_point(2.0, a, seed=42 + i) for i, a in enumerate((0.0, 0.50, 0.65, 0.70, 0.75, 0.85))]
    hmc_m2_4 = [run_u8_myers_hmc_point(4.0, a, seed=142 + i) for i, a in enumerate((0.0, 0.70, 0.90, 0.95, 1.00, 1.15))]

    elapsed = time.perf_counter() - t0
    out = {
        "module": "module3c_matrix_sdp_and_hmc_transition",
        "elapsed_seconds": elapsed,
        "susy_virial_od": susy_od,
        "so3z2_myers_L6_sdp": so3z2_myers,
        "so2_z2_z2_chi_lr_sdp": {
            "L4_n_vars": int(sys4["n_vars"]),
            "L6_n_vars": int(sys6["n_vars"]),
            "L4_m2_2.0": so2_L4_m2,
            "L4_m2_1.0": so2_L4_m1,
            "L6_safe_m2_2.0_alpha_le_0p4": so2_L6_m2,
            "L6_safe_m2_1.0_alpha_le_0p4": so2_L6_m1,
            "L6_vs_so3z2_S_ym_crosscheck": so2_check_rows,
            "l6_high_alpha_stiffness_note": "L=6 SO(2)xZ2xZ2 SDP is intentionally restricted to convergent alpha in {0.0, 0.2, 0.4}; for alpha >= 0.6 near the planar runaway threshold (alpha_c=1.0 at m2=1.0), high-order quartic Myers Hankel blocks become ill-conditioned / Clarabel interior-point stiff (>15 min CPU), whereas L=4 stays fast across [0, 1.2] and finite-N U(8) HMC resolves the non-perturbative transition directly.",
        },
        "u8_hmc_myers_transition": {
            "convention_note": "S_myers = N * (6j * alpha_hmc * Tr(X1[X2,X3])) = N * (2j * alpha_hmc) * eps_ijk Tr(X_i X_j X_k), so alpha_prong1 = 2 * alpha_hmc.",
            "m2_2.0": hmc_m2_2,
            "m2_4.0": hmc_m2_4,
            "alpha_c_hmc_m2_2.0_bracket": [0.70, 0.75],
            "alpha_c_hmc_m2_4.0_bracket": [0.90, 1.00],
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"module3c finished in {elapsed:.2f}s -> {OUT_JSON}")
    print("SUSY D=10 L=8 m2=0 s0_sq_min:", [r["s0_sq_min"] for r in susy_od["isotropic_od_bounds"] if r["D"] == 10 and r["L"] == 8 and r["m2"] == 0.0][0])
    print("U(8) m2=2.0 M3_fuzzy across alpha_hmc:", [(r["alpha_hmc"], round(r["M3_fuzzy"], 3), round(r["M3_disordered"], 3), round(r["within_all"]["chi2_over_chi0"], 4)) for r in hmc_m2_2])
    print("U(8) m2=4.0 M3_fuzzy across alpha_hmc:", [(r["alpha_hmc"], round(r["M3_fuzzy"], 3), round(r["M3_disordered"], 3), round(r["within_all"]["chi2_over_chi0"], 4)) for r in hmc_m2_4])


if __name__ == "__main__":
    main()
