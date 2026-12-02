#!/usr/bin/env python3
"""Wave 13 Track 1, Module 2: fixed-kinematics four-graviton helicity amplitudes under an angular
cutoff L and a finite-k U_q(sl_2)_k weight deformation; optical positivity, Lehmann-ellipse
convergence, crossing, and dispersive positivity with Wave 12's R = 8 Clarabel system.

Sectors (centre-of-mass helicities lambda_1 = lambda_2, so d^J_00 = P_J and only even J occur):
* "++--" (all-outgoing 1-2-3+4+, physical ++ -> ++): screened MHV tree
  M = 8 pi G s^3 / ((t - mu^2)(u - mu^2)) = 32 pi G s / (z0^2 - z^2),  z0 = 1 + 2 mu^2 / s,
  partial waves T_J = 2 G s Q_J(z0) / z0 (even J) with M = 16 pi sum (2J+1) T_J P_J(z) and
  one-loop absorptive part Im T_J = |T_J|^2 / 2 (elastic two-graviton cut; flip tree vanishes).
* "++++" (all-plus, physical ++ -> --): one-loop rational
  M = c_ap (s^2 + t^2 + u^2) = c_ap s^2 (5/3 P_0 + 1/3 P_2), c_ap = N_eff G^2 / 480 (N_eff = 2),
  i.e. the standard per-state 1/1920 one-loop coefficient times (kappa/2)^4/(4 pi)^2.

IR: massless partial waves are Coulomb-divergent; mu is an explicit screening scale and the
mu -> 0 limit is a separate limit that this module does not take.
"""

from __future__ import annotations

import math
import time
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre
import sympy as sp

import track1_common as tc

OUT_JSON = tc.PKG_DIR / "module2_results.json"
mp.mp.dps = 40

G_S = 0.05          # dimensionless G s at the reference energy (perturbative)
S_REF = 1.0
N_EFF_GR = 2
C_AP = N_EFF_GR / 480.0  # coefficient of G^2 (s^2 + t^2 + u^2)


# ----------------------------------------------------------------------------------------------
# Partial waves
# ----------------------------------------------------------------------------------------------
def legendre_Q(J: int, z0: float) -> float:
    """Q_J(z0) for z0 > 1 via the convergent hypergeometric series in 1/z0^2."""
    z = mp.mpf(z0)
    val = (mp.sqrt(mp.pi) * mp.gamma(J + 1) / (mp.gamma(J + mp.mpf(3) / 2) * (2 * z) ** (J + 1))
           * mp.hyp2f1(mp.mpf(J + 1) / 2, mp.mpf(J + 2) / 2, J + mp.mpf(3) / 2, 1 / (z * z)))
    return float(val)


def tree_partial_waves(Jmax: int, mu2_over_s: float, gs: float = G_S) -> np.ndarray:
    z0 = 1.0 + 2.0 * mu2_over_s
    T = np.zeros(Jmax + 1)
    for J in range(0, Jmax + 1, 2):
        T[J] = 2.0 * gs * legendre_Q(J, z0) / z0
    return T


def tree_amplitude(z: np.ndarray, mu2_over_s: float, gs: float = G_S) -> np.ndarray:
    z0 = 1.0 + 2.0 * mu2_over_s
    return 32.0 * math.pi * gs / (z0 ** 2 - z ** 2)


def pw_sum(T: np.ndarray, z: np.ndarray, L: int, weights: Optional[np.ndarray] = None) -> np.ndarray:
    out = np.zeros_like(z, dtype=float)
    for J in range(0, min(L, len(T) - 1) + 1):
        if T[J] == 0.0:
            continue
        w = (2 * J + 1) if weights is None else weights[J]
        out += 16.0 * math.pi * w * T[J] * eval_legendre(J, z)
    return out


def quantum_weights(Jmax: int, k: Optional[int]) -> np.ndarray:
    return np.array([tc.q_number(2 * J + 1, k) if k else float(2 * J + 1) for J in range(Jmax + 1)])


def partial_wave_quadrature_check(mu2_over_s: float, Js: Sequence[int]) -> float:
    """Independent route: T_J by Gauss-Legendre projection of the closed-form tree."""
    x, w = leggauss(4000)
    M = tree_amplitude(x, mu2_over_s)
    T = tree_partial_waves(max(Js), mu2_over_s)
    err = 0.0
    for J in Js:
        tj = (1.0 / (16.0 * math.pi)) * 0.5 * float(np.sum(w * M * eval_legendre(J, x)))
        err = max(err, abs(tj - T[J]) / abs(T[0]))
    return err


# ----------------------------------------------------------------------------------------------
# A. Optical theorem, q-deformation and wrong-sign controls
# ----------------------------------------------------------------------------------------------
def optical_theorem_scan(mu2_over_s: float = 0.05, L_values: Sequence[int] = (0, 2, 4, 8, 16, 32, 64),
                         k_values: Sequence[int] = (4, 8, 16, 32, 64, 256)) -> Dict[str, Any]:
    Jmax = max(L_values) + 2
    T = tree_partial_waves(Jmax, mu2_over_s)
    x, w = leggauss(3000)
    rows = []
    for L in L_values:
        ML = pw_sum(T, x, L)
        sigma_like = float(np.sum(w * ML ** 2)) / (64.0 * math.pi)
        imM0 = sum(16.0 * math.pi * (2 * J + 1) * T[J] ** 2 / 2.0 for J in range(0, L + 1))
        rows.append({"L": L, "ImM1_forward": imM0, "angular_integral_over_64pi": sigma_like,
                     "rel_identity_err": abs(imM0 - sigma_like) / max(imM0, 1e-300),
                     "min_partial_wave_ImT": float(min(T[J] ** 2 / 2.0 for J in range(0, L + 1, 2)))})
    full = float(np.sum(w * tree_amplitude(x, mu2_over_s) ** 2)) / (64.0 * math.pi)
    qrows = []
    for k in k_values:
        Lq = max(L_values)
        wq = quantum_weights(Jmax, k)
        imq = sum(16.0 * math.pi * wq[J] * T[J] ** 2 / 2.0 for J in range(0, Lq + 1))
        Mq = pw_sum(T, x, Lq, weights=wq)
        sigq = float(np.sum(w * Mq ** 2)) / (64.0 * math.pi)
        neg_J = [J for J in range(0, Lq + 1, 2) if wq[J] < 0]
        Lu = int(k // 2)
        wq_trunc = quantum_weights(Jmax, k)
        im_trunc = sum(16.0 * math.pi * wq_trunc[J] * T[J] ** 2 / 2.0 for J in range(0, min(Lu, Lq) + 1))
        Mt = pw_sum(T, x, min(Lu, Lq), weights=wq_trunc)
        sig_t = float(np.sum(w * Mt ** 2)) / (64.0 * math.pi)
        qrows.append({"k": k, "L": Lq, "ImM1_forward_qweights": imq, "angular_integral_over_64pi": sigq,
                      "optical_identity_rel_defect": abs(imq - sigq) / max(abs(sigq), 1e-300),
                      "negative_weight_even_J": neg_J[:12], "n_negative_weight_even_J": len(neg_J),
                      "min_effective_ImT": float(min(wq[J] / (2 * J + 1) * T[J] ** 2 / 2.0 for J in range(0, Lq + 1, 2))),
                      "unitary_truncation_L": Lu, "ImM1_forward_unitary_truncation": im_trunc,
                      "unitary_truncation_identity_rel_defect": abs(im_trunc - sig_t) / max(abs(sig_t), 1e-300),
                      "max_rel_weight_deformation_J_le_Lu": float(max(abs(wq[J] / (2 * J + 1) - 1.0)
                                                                     for J in range(0, min(Lu, Lq) + 1)))})
    # wrong-sign (Pauli-Villars-like) spectral weight W(s) = 1 - 2 theta(s - s_PV)
    s_grid = np.geomspace(0.05, 20.0, 40)
    s_pv = 4.0
    pv_rows = []
    for s in s_grid:
        Ts = tree_partial_waves(24, mu2_over_s, gs=G_S * s / S_REF)
        im = sum(16.0 * math.pi * (2 * J + 1) * Ts[J] ** 2 / 2.0 for J in range(0, 25))
        W = 1.0 - 2.0 * (1.0 if s > s_pv else 0.0)
        pv_rows.append({"s": float(s), "ImM1_forward": im, "ImM1_forward_wrong_sign": W * im})
    return {"mu2_over_s": mu2_over_s, "G_s": G_S, "rows": rows, "L_infinity_angular_integral_over_64pi": full,
            "max_rel_identity_err": max(r["rel_identity_err"] for r in rows), "q_deformed": qrows,
            "wrong_sign_s_pv": s_pv, "wrong_sign_rows": pv_rows,
            "wrong_sign_min_ImM": min(r["ImM1_forward_wrong_sign"] for r in pv_rows),
            "partial_wave_quadrature_rel_err": partial_wave_quadrature_check(mu2_over_s, [0, 2, 4, 10, 20, 40])}


# ----------------------------------------------------------------------------------------------
# B. Lehmann ellipse, crossing and the all-plus sector
# ----------------------------------------------------------------------------------------------
def lehmann_convergence(mu2_values: Sequence[float] = (0.02, 0.05, 0.2), Lmax: int = 80) -> Dict[str, Any]:
    out = []
    z_phys = np.linspace(-1.0, 1.0, 801)
    for mu2 in mu2_values:
        z0 = 1.0 + 2.0 * mu2
        rho0 = z0 + math.sqrt(z0 * z0 - 1.0)
        T = tree_partial_waves(Lmax + 2, mu2)
        Mex = tree_amplitude(z_phys, mu2)
        errs, Ls = [], list(range(0, Lmax + 1, 2))
        for L in Ls:
            errs.append(float(np.max(np.abs(pw_sum(T, z_phys, L) - Mex)) / np.max(np.abs(Mex))))
        fit = [(L, e) for L, e in zip(Ls, errs) if L >= 6 and e > 1e-11]
        sl = float(np.polyfit([f[0] for f in fit], np.log([f[1] for f in fit]), 1)[0])
        z_out = 1.25 * z0
        rho_out = z_out + math.sqrt(z_out * z_out - 1.0)
        part = [abs(float(pw_sum(T, np.array([z_out]), L)[0])) for L in Ls]
        growth = float(np.polyfit(Ls[len(Ls) // 3:], np.log(np.maximum(part[len(Ls) // 3:], 1e-300)), 1)[0])
        tu_err = max(float(np.max(np.abs(pw_sum(T, z_phys, L) - pw_sum(T, -z_phys, L)))) for L in (2, 10, 40, Lmax))
        floor = 1e-13
        mono = all(max(errs[i + 1], floor) <= max(errs[i], floor) * (1 + 1e-9) for i in range(len(errs) - 1))
        out.append({"mu2_over_s": mu2, "z0": z0, "rho0": rho0, "predicted_dlog_err_dL": -math.log(rho0),
                    "fitted_dlog_err_dL": sl, "errors_by_L": dict(zip([str(L) for L in Ls], errs)),
                    "monotone_in_L": mono, "z_outside": z_out,
                    "predicted_outside_growth_per_L": math.log(rho_out / rho0), "fitted_outside_growth_per_L": growth,
                    "t_u_symmetry_max_abs_err": tu_err})
    return {"rows": out}


def t_channel_form_factor_control(mu2: float = 0.05, lam2_values: Sequence[float] = (4.0, 1.0, 0.25),
                                  Jmax: int = 21) -> Dict[str, Any]:
    """Negative control: a regulator acting only on the t-channel pole, exp(t/Lambda^2)/(t - mu^2),
    produces odd-J partial waves and breaks t <-> u (Bose) symmetry at every L; even-J band
    truncation of the same amplitude restores it."""
    z0 = 1.0 + 2.0 * mu2
    x, w = leggauss(3000)
    rows = []
    for lam2 in lam2_values:
        tv = -(1.0 - x) / 2.0
        M = (16.0 * math.pi * G_S / z0) * (np.exp(tv / lam2) / (z0 - x) + 1.0 / (z0 + x))
        T = np.array([(1.0 / (16.0 * math.pi)) * 0.5 * float(np.sum(w * M * eval_legendre(J, x))) for J in range(Jmax + 1)])
        odd = float(max(abs(T[J]) for J in range(1, Jmax + 1, 2)))
        zt = np.array([0.5])
        asym_full = float(abs(pw_sum(T, zt, Jmax)[0] - pw_sum(T, -zt, Jmax)[0]))
        Te = T.copy()
        Te[1::2] = 0.0
        asym_even = float(abs(pw_sum(Te, zt, Jmax)[0] - pw_sum(Te, -zt, Jmax)[0]))
        rows.append({"Lambda2_over_s": lam2, "max_abs_odd_J_partial_wave": odd,
                     "t_u_asymmetry_at_z=0.5_L=21": asym_full, "after_even_J_projection": asym_even})
    return {"rows": rows,
            "note": ("Band truncation in J with even J only keeps t<->u exact; a t-channel-only form factor breaks it "
                     "(odd J appear). Taylor truncation in t is not used: its radius |t| < mu^2 excludes the u-channel.")}


def all_plus_sector() -> Dict[str, Any]:
    s, t, z = sp.symbols("s t z")
    u = -s - t
    poly = sp.expand(s ** 2 + t ** 2 + u ** 2)
    pz = sp.expand(poly.subs(t, -s * (1 - z) / 2) / s ** 2)
    coeffs = {J: sp.nsimplify(sp.Rational(2 * J + 1, 2) * sp.integrate(pz * sp.legendre(J, z), (z, -1, 1)))
              for J in range(0, 5)}
    assert coeffs[0] == sp.Rational(5, 3) and coeffs[2] == sp.Rational(1, 3)
    assert all(coeffs[J] == 0 for J in (1, 3, 4))
    rows = []
    for L in (0, 1, 2, 4):
        trunc = sum(coeffs[J] * sp.legendre(J, z) for J in range(0, L + 1))
        f = sp.expand(s ** 2 * trunc.subs(z, 1 + 2 * t / s))
        st_err = sp.simplify(f - f.subs({s: t, t: s}, simultaneous=True))
        tu_err = sp.simplify(f - f.subs(t, u))
        rows.append({"L": L, "truncated_amplitude_over_c_ap": str(sp.factor(f)),
                     "s_t_crossing_residual": str(sp.factor(st_err)), "t_u_crossing_residual": str(sp.factor(tu_err)),
                     "fully_crossing_symmetric": bool(st_err == 0 and tu_err == 0)})
    return {"legendre_coefficients_over_c_ap_s2": {str(k): str(v) for k, v in coeffs.items()},
            "c_ap_over_G2": C_AP, "rows": rows,
            "conclusion": "all-plus one-loop amplitude is a J<=2 polynomial: band truncation restores full crossing exactly at L>=2"}


def helicity_matrix_soc(mu2: float = 0.05, k_values: Sequence[int] = (None, 64, 16, 8, 6, 4),
                        s_grid: Sequence[float] = tuple(np.geomspace(0.2, 5.0, 24)), Jmax: int = 40) -> Dict[str, Any]:
    """Amplitude-level a3^2 <= a3sq: helicity 2x2 spectral matrices rho_J = T_J^T T_J / 2 with
    T_J = [[T_mhv, T_ap], [T_ap, T_mhv]] summed with weights w_J; a3 = S_12, a3sq = S_11 S_22,
    third moment (ds / s^4)."""
    out = []
    ds = np.gradient(np.array(s_grid))
    for k in k_values:
        wq = quantum_weights(Jmax, k)
        S = np.zeros((2, 2))
        for s_val, dsv in zip(s_grid, ds):
            gs = G_S * s_val / S_REF
            T = tree_partial_waves(Jmax, mu2, gs=gs)
            Tap = np.zeros(Jmax + 1)
            Tap[0] = C_AP * gs ** 2 * (5.0 / 3.0) / (16.0 * math.pi)
            Tap[2] = C_AP * gs ** 2 * (1.0 / 3.0) / (16.0 * math.pi * 5.0)
            for J in range(0, Jmax + 1, 2):
                TJ = np.array([[T[J], Tap[J]], [Tap[J], T[J]]])
                S += wq[J] * (TJ.T @ TJ) / 2.0 * dsv / s_val ** 4
        a3 = S[0, 1]
        a3sq = S[0, 0] * S[1, 1]
        ev = np.linalg.eigvalsh(S)
        out.append({"k": "classical" if k is None else int(k), "a3": float(a3), "a3sq": float(a3sq),
                    "soc_satisfied": bool(a3 * a3 <= a3sq + 1e-30), "S11": float(S[0, 0]),
                    "min_eig_S": float(ev[0]), "psd": bool(ev[0] >= -1e-30)})
    # uniform wrong sign: S -> -S keeps a3^2 <= S11 S22 but violates S11 >= 0 (optical theorem)
    cl = out[0]
    return {"rows": out, "uniform_wrong_sign": {"a3sq": cl["a3sq"], "a3": -cl["a3"], "S11": -cl["S11"],
                                                "soc_satisfied": True, "optical_positivity_S11_ge_0": False},
            "note": "SOC alone is blind to an overall sign flip; the optical theorem (S11 >= 0) is not."}


# ----------------------------------------------------------------------------------------------
# C. Dispersive positivity with Wave 12's R = 8 IR-smeared Clarabel system
# ----------------------------------------------------------------------------------------------
def _w12():
    return tc.import_isolated(tc.WAVE12_DIR / "module2c_2loop_goroff_sagnotti_and_1loop_sdp.py", "w12_module2c")


def _filtered(sd: Dict[str, Any], sc_sign: np.ndarray, cp_sign: np.ndarray) -> Dict[str, Any]:
    """Keep columns with nonzero sign and multiply by it (sign -1 = ghost / negative-norm column)."""
    new = dict(sd)
    ks = np.nonzero(sc_sign)[0]
    kc = np.nonzero(cp_sign)[0]
    new["C_sc"] = sd["C_sc"][:, ks] * sc_sign[ks][None, :]
    new["sc_meta"] = [sd["sc_meta"][i] for i in ks]
    for key in ("C_0p", "C_4p", "C_04"):
        new[key] = sd[key][:, kc] * cp_sign[kc][None, :]
    new["cp_meta"] = [sd["cp_meta"][i] for i in kc]
    return new


def _feasibility(m2c: Any, sd: Dict[str, Any], rhs: np.ndarray) -> Dict[str, Any]:
    """Feasibility via the bounded problem min a3sq (a3sq >= 0): Solved => feasible,
    PrimalInfeasible => infeasible with a checked Farkas certificate."""
    r = m2c._solve_sdp_case(sd, rhs, 2, maximize=False, corner="std")
    out = {"feasible": bool(r["feasible"]), "status": r["status"]}
    if not r["feasible"] and r.get("farkas"):
        out["farkas_certified"] = bool(r["farkas"]["certified_infeasible"])
        out["farkas_b_dot_z"] = r["farkas"]["b_dot_z"]
    return out


def _bound(m2c: Any, sd: Dict[str, Any], idx: int) -> Dict[str, Any]:
    r = m2c._solve_sdp_case(sd, sd["v_pole"], idx, maximize=True, corner="std")
    if r["feasible"]:
        return {"status": r["status"], "value": r["obj_phys"], "rel_dual_gap": r.get("rel_dual_gap", 0.0)}
    return {"status": r["status"], "value": None,
            "interpretation": "unbounded (positivity bound lost)" if r["status"] == "DualInfeasible" else r["status"]}


def _solve_case(m2c: Any, sd: Dict[str, Any]) -> Dict[str, Any]:
    pole = _feasibility(m2c, sd, sd["v_pole"])
    neg = _feasibility(m2c, sd, -sd["v_pole"])
    row: Dict[str, Any] = {"pole": pole, "inverted_pole": neg}
    if pole["feasible"]:
        b2 = _bound(m2c, sd, 2)
        b3 = _bound(m2c, sd, 3)
        row["a3sq_max"] = b2
        row["a3_max"] = b3
        if b2["value"] is not None and b3["value"] is not None:
            row["soc_a3_le_sqrt_a3sq"] = bool(b3["value"] <= math.sqrt(max(b2["value"], 0.0)) + 2e-3)
    return row


def dispersive_sdp_scans(fast: bool = False) -> Dict[str, Any]:
    m2c = _w12()
    sd = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    scJ = np.array([meta[2] for meta in sd["sc_meta"]])
    scm2 = np.array([meta[1] for meta in sd["sc_meta"]])
    cpJ = np.array([meta[2] if meta[0] == "2x2" else np.inf for meta in sd["cp_meta"]])
    cpm2 = np.array([meta[1] for meta in sd["cp_meta"]])
    is_b = np.array([meta[0] == "b_2x2" for meta in sd["cp_meta"]])
    t0 = time.time()
    base = _solve_case(m2c, sd)
    ref = tc.load_json_strict(tc.WAVE12_DIR / "module2c_results.json")["ir_smeared_1loop_clarabel_sdp"]["tree_level_baseline"]["std"]
    base["wave12_recorded_a3sq_max"] = ref["a3sq_max"]
    base["wave12_recorded_a3_max_soc"] = ref["a3_max_soc"]
    base["reproduction_abs_diff_a3sq"] = abs(base["a3sq_max"]["value"] - ref["a3sq_max"])
    base["reproduction_abs_diff_a3"] = abs(base["a3_max"]["value"] - ref["a3_max_soc"])
    # L-scan: heavy spins J <= L, impact-parameter (J -> infinity) tail removed
    L_list = [8, 16, 24, 40] if fast else [4, 8, 12, 16, 20, 24, 28, 32, 36, 40]
    Lrows = []
    for L in L_list:
        sub = _filtered(sd, (scJ <= L).astype(float), ((cpJ <= L) & ~is_b).astype(float))
        row = _solve_case(m2c, sub)
        row["L"] = L
        Lrows.append(row)
    no_tail = _solve_case(m2c, _filtered(sd, np.ones_like(scJ, dtype=float), (~is_b).astype(float)))
    # q-deformed weights: sign([2J+1]_q) on every finite-J column; b-tail dropped (weights oscillate)
    k_list = [8, 16, 40] if fast else [6, 10, 16, 24, 40, 80]
    qrows = []
    for k in k_list:
        sc_s = np.sign([tc.q_number(2 * J + 1, k) for J in scJ])
        sc_s[np.abs([tc.q_number(2 * J + 1, k) for J in scJ]) < 1e-12] = 0.0
        cp_s = np.array([0.0 if b else np.sign(tc.q_number(2 * J + 1, k)) for J, b in zip(np.where(np.isinf(cpJ), 0, cpJ), is_b)])
        row = _solve_case(m2c, _filtered(sd, sc_s, cp_s))
        row.update({"k": k, "n_ghost_scalar_columns": int(np.sum(sc_s < 0)), "n_ghost_2x2_blocks": int(np.sum(cp_s < 0))})
        Lu = k // 2
        rowu = _solve_case(m2c, _filtered(sd, (scJ <= Lu).astype(float), ((cpJ <= Lu) & ~is_b).astype(float)))
        row["unitary_truncation_L"] = Lu
        row["unitary_truncation"] = rowu
        qrows.append(row)
    # wrong-sign (Pauli-Villars ghost) heavy columns above m^2_PV
    pv_list = [60.0] if fast else [4.0, 60.0, 500.0]
    pvrows = []
    for m2pv in pv_list:
        sc_s = np.where(scm2 >= m2pv, -1.0, 1.0)
        cp_s = np.where(is_b, 1.0, np.where(cpm2 >= m2pv, -1.0, 1.0))
        row = _solve_case(m2c, _filtered(sd, sc_s, cp_s))
        row["m2_PV"] = m2pv
        pvrows.append(row)
    feas_L = [r["L"] for r in Lrows if r["pole"]["feasible"]]
    a3sq_L = [r["a3sq_max"]["value"] for r in Lrows if r["pole"]["feasible"] and r["a3sq_max"]["value"] is not None]
    nest_ok = all(a3sq_L[i + 1] >= a3sq_L[i] - 1e-4 * max(1.0, abs(a3sq_L[i])) for i in range(len(a3sq_L) - 1))
    # IR-resolution scan: smallest heavy-spin cutoff that reproduces the smeared pole without the J -> infinity tail
    pir_rows = []
    for p_ir in ([0.01, 0.04] if fast else [0.01, 0.02, 0.03, 0.04, 0.045]):
        sdp_ = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=p_ir)
        scJ_ = np.array([meta[2] for meta in sdp_["sc_meta"]])
        cpJ_ = np.array([meta[2] if meta[0] == "2x2" else np.inf for meta in sdp_["cp_meta"]])
        isb_ = np.array([meta[0] == "b_2x2" for meta in sdp_["cp_meta"]])
        feas = {}
        for L in ([16, 40] if fast else [8, 16, 24, 32, 40]):
            f = _feasibility(m2c, _filtered(sdp_, (scJ_ <= L).astype(float), ((cpJ_ <= L) & ~isb_).astype(float)), sdp_["v_pole"])
            feas[str(L)] = f
        Lmin = min([int(L) for L, f in feas.items() if f["feasible"]], default=None)
        pir_rows.append({"p_ir": p_ir, "feasible_by_L_no_tail": feas, "L_min_no_tail": Lmin,
                         "impact_parameter_estimate_J_needed_at_m=1": 1.0 / (2.0 * p_ir)})
    return {"system": {"R": 8, "p_ir": 0.01, "p_max": 0.995, "n_eq": int(sd["n_eq"]),
                       "n_scalar_columns": int(sd["C_sc"].shape[1]), "n_2x2_blocks": int(sd["C_0p"].shape[1])},
            "baseline_full_system": base, "no_impact_parameter_tail": no_tail, "L_scan": Lrows,
            "L_min_feasible": (min(feas_L) if feas_L else None), "a3sq_max_monotone_in_L": bool(nest_ok),
            "q_deformed": qrows, "wrong_sign_pv": pvrows, "ir_resolution_scan": pir_rows,
            "elapsed_sec": time.time() - t0}


def run_module2(write_outputs: bool = True, log_decision: bool = False, fast: bool = False) -> Dict[str, Any]:
    t0 = time.time()
    payload = {
        "module": "module2_helicity_amplitudes_crossing_positivity",
        "conventions": {"M": "16 pi sum_J (2J+1) T_J(s) P_J(z)", "unitarity": "Im T_J = |T_J|^2 / 2",
                        "G_s": G_S, "screening": "mu^2 in both t and u channels; IR limit not taken",
                        "all_plus_coefficient": "c_ap = N_eff G^2 / 480 with N_eff = 2"},
        "optical": optical_theorem_scan(L_values=(0, 2, 4, 8, 16) if fast else (0, 2, 4, 8, 16, 32, 64),
                                        k_values=(8, 32) if fast else (4, 8, 16, 32, 64, 256)),
        "lehmann": lehmann_convergence(Lmax=40 if fast else 80),
        "t_channel_form_factor_negative_control": t_channel_form_factor_control(),
        "all_plus": all_plus_sector(),
        "helicity_soc": helicity_matrix_soc(k_values=(None, 8, 4) if fast else (None, 64, 16, 8, 6, 4)),
        "dispersive_sdp": dispersive_sdp_scans(fast=fast),
    }
    payload["runtime_seconds"] = time.time() - t0
    if write_outputs:
        tc.save_json_strict(OUT_JSON, payload)
    if log_decision:
        d = payload["dispersive_sdp"]
        tc.append_decision(
            "module2",
            "Tested angular cutoff L, U_q weights and wrong-sign columns on helicity amplitudes and Wave 12's R=8 SDP",
            "Brief item 2: optical positivity, a3^2 <= a3sq and where L-truncation breaks or restores crossing",
            f"optical identity err {payload['optical']['max_rel_identity_err']:.1e}; L_min feasible {d['L_min_feasible']}; "
            f"baseline a3sq {d['baseline_full_system']['a3sq_max']['value']}",
            "t<->u exact at every L; s<->t restored only for polynomial (all-plus) sector; ghosts open the cone",
        )
    return payload


if __name__ == "__main__":
    res = run_module2(write_outputs=True, log_decision=True)
    o = res["optical"]
    print("optical max rel err", o["max_rel_identity_err"], "pw quad err", o["partial_wave_quadrature_rel_err"])
    for q in o["q_deformed"]:
        print("q", q["k"], q["optical_identity_rel_defect"], q["n_negative_weight_even_J"], q["min_effective_ImT"],
              q["unitary_truncation_identity_rel_defect"], q["max_rel_weight_deformation_J_le_Lu"])
    print("wrong-sign min ImM", o["wrong_sign_min_ImM"])
    for r in res["lehmann"]["rows"]:
        print("lehmann", r["mu2_over_s"], r["predicted_dlog_err_dL"], r["fitted_dlog_err_dL"], r["monotone_in_L"],
              r["predicted_outside_growth_per_L"], r["fitted_outside_growth_per_L"], r["t_u_symmetry_max_abs_err"])
    print("formfactor", res["t_channel_form_factor_negative_control"]["rows"])
    print("allplus", [(r["L"], r["fully_crossing_symmetric"]) for r in res["all_plus"]["rows"]])
    print("soc", res["helicity_soc"]["rows"])
    d = res["dispersive_sdp"]
    print("base", d["baseline_full_system"])
    print("no tail", d["no_impact_parameter_tail"])
    for r in d["ir_resolution_scan"]:
        print("p_ir", r["p_ir"], r["L_min_no_tail"], {k: v["feasible"] for k, v in r["feasible_by_L_no_tail"].items()})
    for r in d["L_scan"]:
        print("L", r)
    for r in d["q_deformed"]:
        print("q", r)
    for r in d["wrong_sign_pv"]:
        print("pv", r)
    print("runtime", res["runtime_seconds"])
