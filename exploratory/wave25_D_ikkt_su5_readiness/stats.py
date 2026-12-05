"""Blocked jackknife, Geyer IAT, mobility, and radial-cutoff statistics for massless IKKT chains."""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple
import numpy as np


def geyer_iat(series: np.ndarray, const_tol: float = 1e-12) -> float:
    """Compute Geyer initial-positive-sequence integrated autocorrelation time (half-convention >= 0.5).

    For a numerically constant series (std <= const_tol), returns 0.5.
    """
    x = np.asarray(series, dtype=np.float64)
    n = len(x)
    if n < 4:
        return 0.5
    mean = float(np.mean(x))
    y = x - mean
    var = float(np.dot(y, y) / n)
    if not math.isfinite(var) or var <= const_tol * const_tol:
        return 0.5

    # FFT-based unbiased/biased autocovariance (standard circular zero-padded FFT)
    m = 1 << (2 * n - 1).bit_length()
    fy = np.fft.rfft(y, n=m)
    acov = np.fft.irfft(fy * np.conj(fy), n=m)[:n] / n
    rho = acov / acov[0]

    # Sum initial positive monotone pairs Gamma_k = rho[2k] + rho[2k+1]
    # Half-convention: tau_int = 0.5 + sum_{t=1}^{2K+1} rho[t] = -0.5 + sum_{k=0}^K Gamma_k
    max_k = (n // 2) - 1
    if max_k < 1:
        return 0.5
    gamma_prev = float(rho[0] + rho[1])
    if gamma_prev <= 0.0:
        return 0.5
    total = gamma_prev
    for k in range(1, max_k):
        gk = float(rho[2 * k] + rho[2 * k + 1])
        if gk <= 0.0:
            break
        if gk > gamma_prev:
            gk = gamma_prev
        total += gk
        gamma_prev = gk
    tau = -0.5 + total
    return max(0.5, float(tau))


def count_radial_traversals(radii: np.ndarray, q25: float, q75: float) -> int:
    """Count low-to-high and high-to-low transitions across [q25, q75]."""
    state = 0  # -1 low, +1 high, 0 unassigned
    traversals = 0
    for r in radii:
        if r <= q25:
            if state == 1:
                traversals += 1
            state = -1
        elif r >= q75:
            if state == -1:
                traversals += 1
            state = 1
    return traversals


def _block_means(arr: np.ndarray, block_size: int, n_blocks: int) -> np.ndarray:
    trimmed = arr[: n_blocks * block_size]
    return trimmed.reshape(n_blocks, block_size).mean(axis=1)


def jackknife_mean_se(block_vals: np.ndarray) -> Tuple[float, float]:
    """Delete-one-block jackknife estimate and SE for a scalar mean."""
    k = len(block_vals)
    if k < 2:
        return float(np.mean(block_vals)), float("nan")
    mean = float(np.mean(block_vals))
    var = float(np.var(block_vals, ddof=1) / k)
    return mean, math.sqrt(max(0.0, var))


def jackknife_ratio(
    num_blocks: np.ndarray, den_blocks: np.ndarray
) -> Tuple[float, float, bool]:
    """Delete-one-block jackknife for ratio sum(num)/sum(den).

    Returns (estimate, se, stable_sign) where stable_sign requires every leave-one-out
    denominator to share the same nonzero sign as the full denominator.
    """
    k = len(num_blocks)
    full_num = float(np.sum(num_blocks))
    full_den = float(np.sum(den_blocks))
    if k < 2 or full_den == 0.0:
        return float("nan"), float("nan"), False
    full_est = full_num / full_den
    loo_dens = full_den - den_blocks
    loo_nums = full_num - num_blocks
    stable = bool(np.all(loo_dens * full_den > 0.0))
    if not stable:
        return float(full_est), float("nan"), False
    loo_ests = loo_nums / loo_dens
    j_mean = float(np.mean(loo_ests))
    j_var = ((k - 1.0) / k) * float(np.sum((loo_ests - j_mean) ** 2))
    return float(full_est), math.sqrt(max(0.0, j_var)), True


def analyze_chain(
    N: int,
    obs_rows: Dict[str, np.ndarray],
    w_re: np.ndarray,
    w_im: np.ndarray,
    acceptance: float,
    numeric_error_rate: float,
    min_block_size: int = 40,
    ward_sigma_max: float = 3.5,
) -> Dict[str, Any]:
    """Run full Geyer IAT, blocked jackknife, Ward, mobility, and cutoff diagnostics."""
    n_rows = len(w_re)
    ward_target = 18.0 * (N * N - 1)
    obs_names = list(obs_rows.keys())

    # 1. Compute Geyer IAT across phase components and observables
    taus: Dict[str, float] = {
        "phase_re": geyer_iat(w_re),
        "phase_im": geyer_iat(w_im),
    }
    for name in obs_names:
        taus[name] = geyer_iat(obs_rows[name])
        taus[f"reweighted_num_{name}"] = geyer_iat(obs_rows[name] * w_re)

    tau_max = max(taus.values())
    B = max(int(min_block_size), int(math.ceil(20.0 * tau_max)))
    n_blocks_B = n_rows // B
    n_blocks_2B = n_rows // (2 * B)
    prefix_len = n_blocks_2B * (2 * B)
    qualified_blocks = bool(n_blocks_B >= 8 and n_blocks_2B >= 4)

    # 2. Split-half radial mobility
    radii = obs_rows["radius"]
    q25 = float(np.quantile(radii, 0.25))
    q75 = float(np.quantile(radii, 0.75))
    mid = n_rows // 2
    trav_first = count_radial_traversals(radii[:mid], q25, q75)
    trav_second = count_radial_traversals(radii[mid:], q25, q75)
    mobility_pass = bool(
        qualified_blocks
        and acceptance >= 0.50
        and numeric_error_rate <= 0.01
        and trav_first >= 2
        and trav_second >= 2
    )

    # Use common complete 2B prefix when qualified, else fall back to n_blocks_B >= 2
    if qualified_blocks:
        k_nom = 2 * n_blocks_2B
        k_dbl = n_blocks_2B
        b_nom = B
        b_dbl = 2 * B
    elif n_rows >= 4:
        k_nom = max(2, min(8, n_rows // 2))
        b_nom = n_rows // k_nom
        k_dbl = max(2, k_nom // 2)
        b_dbl = n_rows // k_dbl
    else:
        return {
            "N": N,
            "n_rows": n_rows,
            "qualified_blocks": False,
            "mobility_pass": False,
            "tau_max": tau_max,
            "block_size_B": B,
            "n_blocks_B": n_blocks_B,
            "n_blocks_2B": n_blocks_2B,
        }

    # 3. Phase statistics at nominal B and doubled 2B blocks
    def _phase_stats(b_sz: int, k_bl: int) -> Dict[str, Any]:
        re_b = _block_means(w_re, b_sz, k_bl)
        im_b = _block_means(w_im, b_sz, k_bl)
        m_re, se_re = jackknife_mean_se(re_b)
        m_im, se_im = jackknife_mean_se(im_b)
        se_complex = math.sqrt(se_re * se_re + se_im * se_im)
        mag = math.hypot(m_re, m_im)
        is_exact_const = bool(se_complex <= 1e-13 and abs(mag - 1.0) <= 1e-11)
        if is_exact_const:
            snr_val: Optional[float] = None
            snr_status = "exact_constant_unit_phase"
        elif se_complex > 0.0 and math.isfinite(se_complex):
            snr_val = float(mag / se_complex)
            snr_status = "finite"
        else:
            snr_val = None
            snr_status = "degenerate"
        return {
            "mean_re": m_re,
            "mean_im": m_im,
            "mean_abs": mag,
            "se_re": se_re,
            "se_im": se_im,
            "se_complex": se_complex,
            "snr": snr_val,
            "snr_status": snr_status,
        }

    phase_nom = _phase_stats(b_nom, k_nom)
    phase_dbl = _phase_stats(b_dbl, k_dbl)
    if phase_nom["snr"] is not None and phase_dbl["snr"] is not None:
        conservative_snr: Optional[float] = min(phase_nom["snr"], phase_dbl["snr"])
    else:
        conservative_snr = phase_nom["snr"] if phase_nom["snr"] is not None else phase_dbl["snr"]

    # 4. Observable estimates (pq and reflection-improved real reweighted) + block stability
    obs_summary: Dict[str, Any] = {}
    block_stability_pass = True
    den_nom = _block_means(w_re, b_nom, k_nom)
    den_dbl = _block_means(w_re, b_dbl, k_dbl)

    for name in obs_names:
        arr = obs_rows[name]
        pq_b_nom = _block_means(arr, b_nom, k_nom)
        pq_b_dbl = _block_means(arr, b_dbl, k_dbl)
        pq_m, pq_se = jackknife_mean_se(pq_b_nom)
        _, pq_se_dbl = jackknife_mean_se(pq_b_dbl)

        num_nom = _block_means(arr * w_re, b_nom, k_nom)
        num_dbl = _block_means(arr * w_re, b_dbl, k_dbl)
        rw_m, rw_se, rw_stable = jackknife_ratio(num_nom, den_nom)
        _, rw_se_dbl, rw_stable_dbl = jackknife_ratio(num_dbl, den_dbl)

        # Complex ratio diagnostic
        trim_len = k_nom * b_nom
        w_c = w_re[:trim_len] + 1j * w_im[:trim_len]
        c_den = complex(np.sum(w_c))
        c_num = complex(np.sum(arr[:trim_len] * w_c))
        c_ratio = c_num / c_den if abs(c_den) > 0.0 else complex(float("nan"), float("nan"))

        if rw_se > 1e-13 and math.isfinite(rw_se) and math.isfinite(rw_se_dbl):
            se_ratio = rw_se_dbl / rw_se
            if not (0.5 <= se_ratio <= 2.0):
                block_stability_pass = False
        else:
            se_ratio = 1.0

        obs_summary[name] = {
            "pq_mean": pq_m,
            "pq_se": pq_se,
            "pq_se_2B": pq_se_dbl,
            "rw_mean": rw_m if math.isfinite(rw_m) else None,
            "rw_se": rw_se if math.isfinite(rw_se) else None,
            "rw_se_2B": rw_se_dbl if math.isfinite(rw_se_dbl) else None,
            "rw_stable": bool(rw_stable and rw_stable_dbl),
            "complex_ratio_re": float(c_ratio.real) if math.isfinite(c_ratio.real) else None,
            "complex_ratio_im": float(c_ratio.imag) if math.isfinite(c_ratio.imag) else None,
            "se_ratio_2B_over_B": float(se_ratio),
        }

    # Check phase block stability too
    if phase_nom["se_complex"] > 1e-13:
        ph_ratio = phase_dbl["se_complex"] / phase_nom["se_complex"]
        if not (0.5 <= ph_ratio <= 2.0):
            block_stability_pass = False
    else:
        ph_ratio = 1.0

    # 5. Ward identity test: 4 <S_B> == 18 (N^2 - 1) within ward_sigma_max SE
    w_obs = obs_summary["ward"]
    pq_ward_z = abs(w_obs["pq_mean"] - ward_target) / max(1e-12, w_obs["pq_se"])
    if w_obs["rw_mean"] is not None and w_obs["rw_se"] is not None and w_obs["rw_se"] > 0.0:
        rw_ward_z: Optional[float] = abs(w_obs["rw_mean"] - ward_target) / w_obs["rw_se"]
    else:
        rw_ward_z = None
    ward_pass = bool(
        pq_ward_z <= ward_sigma_max and (rw_ward_z is not None and rw_ward_z <= ward_sigma_max)
    )

    # 6. Paired radial-cutoff sensitivity at 99% and 99.5% on the nominal prefix
    cutoff_results: Dict[str, Any] = {}
    cutoff_pass = True
    trim_len = k_nom * b_nom
    r_trim = radii[:trim_len]
    wr_trim = w_re[:trim_len]
    for q in (0.99, 0.995):
        r_cut = float(np.quantile(r_trim, q))
        mask = r_trim <= r_cut
        dropped = int(np.sum(~mask))
        # Synchronized delete-block paired difference on phase_re and key observables
        shifts: Dict[str, Any] = {}
        q_ok = True
        if q == 0.99 and dropped < 10:
            q_ok = False
        # Evaluate phase_re shift
        full_b = wr_trim.reshape(k_nom, b_nom)
        mask_b = mask.reshape(k_nom, b_nom)
        full_den_b = full_b.sum(axis=1)
        cut_den_b = (full_b * mask_b).sum(axis=1)
        cut_cnt_b = mask_b.sum(axis=1)
        full_cnt_b = np.full(k_nom, b_nom, dtype=np.float64)
        # Paired jackknife for phase_re difference
        full_ph = float(np.sum(full_den_b) / np.sum(full_cnt_b))
        cut_ph = float(np.sum(cut_den_b) / max(1.0, np.sum(cut_cnt_b)))
        diffs_ph = []
        for idx in range(k_nom):
            f_i = (np.sum(full_den_b) - full_den_b[idx]) / (np.sum(full_cnt_b) - full_cnt_b[idx])
            c_i = (np.sum(cut_den_b) - cut_den_b[idx]) / max(1.0, np.sum(cut_cnt_b) - cut_cnt_b[idx])
            diffs_ph.append(c_i - f_i)
        d_arr = np.array(diffs_ph, dtype=np.float64)
        se_d_ph = math.sqrt(max(0.0, ((k_nom - 1.0) / k_nom) * float(np.sum((d_arr - np.mean(d_arr)) ** 2))))
        shift_ph = cut_ph - full_ph
        tol_ph = max(3.5 * se_d_ph, 0.05 * abs(full_ph), 0.005)
        if abs(shift_ph) > tol_ph:
            q_ok = False
        shifts["phase_re"] = {"shift": shift_ph, "paired_se": se_d_ph, "tol": tol_ph, "ok": abs(shift_ph) <= tol_ph}

        for name in ("ward", "radius", "gap3", "gap4"):
            vals_b = obs_rows[name][:trim_len].reshape(k_nom, b_nom)
            f_num_b = (vals_b * full_b).sum(axis=1)
            c_num_b = (vals_b * full_b * mask_b).sum(axis=1)
            f_tot_d = float(np.sum(full_den_b))
            c_tot_d = float(np.sum(cut_den_b))
            if f_tot_d == 0.0 or c_tot_d == 0.0:
                q_ok = False
                continue
            f_est = float(np.sum(f_num_b) / f_tot_d)
            c_est = float(np.sum(c_num_b) / c_tot_d)
            d_list = []
            valid_loo = True
            for idx in range(k_nom):
                fd = f_tot_d - full_den_b[idx]
                cd = c_tot_d - cut_den_b[idx]
                if fd * f_tot_d <= 0.0 or cd * c_tot_d <= 0.0:
                    valid_loo = False
                    break
                d_list.append((float(np.sum(c_num_b) - c_num_b[idx]) / cd) - (float(np.sum(f_num_b) - f_num_b[idx]) / fd))
            if not valid_loo:
                q_ok = False
                shifts[name] = {"shift": c_est - f_est, "paired_se": None, "tol": None, "ok": False}
                continue
            da = np.array(d_list, dtype=np.float64)
            se_d = math.sqrt(max(0.0, ((k_nom - 1.0) / k_nom) * float(np.sum((da - np.mean(da)) ** 2))))
            sh = c_est - f_est
            tol = max(3.5 * se_d, 0.05 * abs(f_est), 0.005)
            if abs(sh) > tol:
                q_ok = False
            shifts[name] = {"shift": sh, "paired_se": se_d, "tol": tol, "ok": abs(sh) <= tol}
        if not q_ok:
            cutoff_pass = False
        cutoff_results[str(q)] = {"r_cut": r_cut, "dropped_rows": dropped, "ok": q_ok, "shifts": shifts}

    return {
        "N": N,
        "n_rows": n_rows,
        "acceptance": float(acceptance),
        "numeric_error_rate": float(numeric_error_rate),
        "tau_max": float(tau_max),
        "taus": taus,
        "block_size_B": int(B),
        "n_blocks_B": int(n_blocks_B),
        "n_blocks_2B": int(n_blocks_2B),
        "common_2B_prefix_len": int(prefix_len),
        "qualified_blocks": qualified_blocks,
        "radial_q25": q25,
        "radial_q75": q75,
        "radial_traversals_halves": [int(trav_first), int(trav_second)],
        "mobility_pass": mobility_pass,
        "phase_nominal_B": phase_nom,
        "phase_doubled_2B": phase_dbl,
        "conservative_phase_snr": conservative_snr,
        "phase_se_ratio_2B_over_B": float(ph_ratio),
        "ward_target": ward_target,
        "pq_ward_z": float(pq_ward_z),
        "rw_ward_z": float(rw_ward_z) if rw_ward_z is not None else None,
        "ward_pass": ward_pass,
        "block_stability_pass": block_stability_pass,
        "cutoff_sensitivity": cutoff_results,
        "cutoff_pass": cutoff_pass,
        "observables": obs_summary,
        "radius_quantiles": {
            "median": float(np.median(radii)),
            "q99": float(np.quantile(radii, 0.99)),
            "max": float(np.max(radii)),
        },
    }
