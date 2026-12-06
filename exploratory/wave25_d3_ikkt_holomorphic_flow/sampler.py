"""Exact T=0 HMC, Tempered Holomorphic-Flow MCMC, block jackknife, and D4 real-axis exports."""
from __future__ import annotations

import bisect
import math
import time

import numpy as np

from flow import integrate_flow, populate_flow_phase
from kernel_fast import HolomorphicIKKT

PHASE_BIN_EDGES_16: tuple[float, ...] = tuple(
    -math.pi + (2.0 * math.pi * k) / 16.0 for k in range(17)
)


def assign_phase_bin_16(w: complex) -> int:
    """Assign a unit-modulus phase to one of 16 bins on [-pi, pi) with exact branch-cut handling.

    Fixes signed-zero splitting at -1 +- 0j (krypton #327/#350, pumice #353):
    exact negative real axis (w.real < 0, w.imag == 0) maps to bin 0;
    tiny positive imaginary values whose atan2 rounds to +pi map to bin 15;
    all other angles use bisect_right over PHASE_BIN_EDGES_16.
    """
    if w.real < 0.0 and w.imag == 0.0:
        return 0
    ang = float(math.atan2(w.imag, w.real))
    if w.real < 0.0 and w.imag > 0.0 and ang >= math.pi:
        return 15
    idx = bisect.bisect_right(PHASE_BIN_EDGES_16, ang) - 1
    return min(15, max(0, idx))


def check_d4_denominator(
    counts: list[int],
    d_sums: list[complex],
    eps: float = 0.05,
    zero_var_policy: str = "EMPIRICAL_ZERO_VARIANCE_UNMIXED",
) -> dict[str, object]:
    """Phase-rotation-invariant denominator stability & complex phase-SNR guard (nickel #351/#359, krypton #368).

    Checks:
      1. Pooled |D|/n >= eps
      2. Every delete-one-block magnitude |D - D_b| / (n - n_b) >= eps
      3. Every delete-one-block aligned projection Re(conj(D/|D|) * (D - D_b)) / (n - n_b) >= eps
      4. Explicit zero-variance policy ('CONSTANT_EXACT' vs 'EMPIRICAL_ZERO_VARIANCE_UNMIXED' -> HOLD)

    Separately reports d4b_snr_ge_5 so denominator stability is never conflated with D4b uncertainty calibration (#374).
    """
    if len(counts) != len(d_sums) or len(counts) < 2:
        raise ValueError("check_d4_denominator requires >= 2 matched blocks")
    if any(isinstance(c, bool) or not isinstance(c, int) or c <= 0 for c in counts):
        raise ValueError("Block counts must be strictly positive integers")
    for d in d_sums:
        if not (math.isfinite(d.real) and math.isfinite(d.imag)):
            raise ValueError("Non-finite phase sum D_b")
    if zero_var_policy not in ("CONSTANT_EXACT", "EMPIRICAL_ZERO_VARIANCE_UNMIXED"):
        raise ValueError(f"Unsupported zero_var_policy: {zero_var_policy!r}")

    k_blocks = len(counts)
    n_tot = sum(counts)
    d_tot = sum(d_sums, 0.0 + 0.0j)
    w_bar = d_tot / float(n_tot)
    pooled_mag = float(abs(w_bar))

    v_blocks = [d / float(n) for d, n in zip(d_sums, counts)]
    v_mean = sum(v_blocks, 0.0 + 0.0j) / float(k_blocks)
    se2 = sum(abs(v - v_mean) ** 2 for v in v_blocks) / float(k_blocks * (k_blocks - 1))
    se_complex = float(math.sqrt(se2))
    if se_complex == 0.0:
        snr_val = None
        zero_var_status = zero_var_policy
    else:
        snr_val = float(abs(w_bar) / se_complex)
        zero_var_status = "NONZERO_VARIANCE"

    loo_mags: list[float] = []
    loo_projs: list[float] = []
    if pooled_mag < eps:
        return {
            "status": "HOLD",
            "reason": "pooled_mag_below_floor",
            "eps": float(eps),
            "pooled_mag": pooled_mag,
            "w_bar": [float(w_bar.real), float(w_bar.imag)],
            "se_complex": se_complex,
            "snr": snr_val,
            "zero_var_status": zero_var_status,
            "d4b_snr_ge_5": bool(snr_val is not None and snr_val >= 5.0),
            "loo_mags": loo_mags,
            "loo_projs": loo_projs,
        }

    u_hat = d_tot / abs(d_tot)
    for b in range(k_blocks):
        n_rem = n_tot - counts[b]
        d_rem = d_tot - d_sums[b]
        loo_mags.append(float(abs(d_rem) / float(n_rem)))
        loo_projs.append(float((u_hat.conjugate() * d_rem).real / float(n_rem)))

    for b, mag in enumerate(loo_mags):
        if mag < eps:
            return {
                "status": "HOLD",
                "reason": f"loo_mag_below_floor:{b}",
                "eps": float(eps),
                "pooled_mag": pooled_mag,
                "w_bar": [float(w_bar.real), float(w_bar.imag)],
                "se_complex": se_complex,
                "snr": snr_val,
                "zero_var_status": zero_var_status,
                "d4b_snr_ge_5": bool(snr_val is not None and snr_val >= 5.0),
                "loo_mags": loo_mags,
                "loo_projs": loo_projs,
            }

    for b, proj in enumerate(loo_projs):
        if proj < eps:
            return {
                "status": "HOLD",
                "reason": f"loo_direction_reversal:{b}",
                "eps": float(eps),
                "pooled_mag": pooled_mag,
                "w_bar": [float(w_bar.real), float(w_bar.imag)],
                "se_complex": se_complex,
                "snr": snr_val,
                "zero_var_status": zero_var_status,
                "d4b_snr_ge_5": bool(snr_val is not None and snr_val >= 5.0),
                "loo_mags": loo_mags,
                "loo_projs": loo_projs,
            }

    if se_complex == 0.0 and zero_var_policy == "EMPIRICAL_ZERO_VARIANCE_UNMIXED":
        return {
            "status": "HOLD",
            "reason": "empirical_zero_variance_unmixed",
            "eps": float(eps),
            "pooled_mag": pooled_mag,
            "w_bar": [float(w_bar.real), float(w_bar.imag)],
            "se_complex": se_complex,
            "snr": snr_val,
            "zero_var_status": zero_var_status,
            "d4b_snr_ge_5": False,
            "loo_mags": loo_mags,
            "loo_projs": loo_projs,
        }

    return {
        "status": "OK",
        "reason": "pass",
        "eps": float(eps),
        "pooled_mag": pooled_mag,
        "w_bar": [float(w_bar.real), float(w_bar.imag)],
        "se_complex": se_complex,
        "snr": snr_val,
        "zero_var_status": zero_var_status,
        "d4b_snr_ge_5": bool(snr_val is not None and snr_val >= 5.0),
        "loo_mags": loo_mags,
        "loo_projs": loo_projs,
    }


def initial_config(model: HolomorphicIKKT, init_kind: str, rng: np.random.Generator) -> np.ndarray:
    """Disjoint start distributions matching Link 2 protocol (spread vs near-commuting)."""
    if init_kind == "spread":
        return rng.normal(0.0, 0.45, size=(10, model.d))
    if init_kind == "near_commuting":
        x = rng.normal(0.0, 0.18, size=(10, model.d))
        # Cartan diagonal generators sit at the last (N - 1) columns.
        cartan_start = model.d - (model.n - 1)
        x[:, cartan_start:] += rng.normal(0.0, 0.85, size=(10, model.n - 1))
        return x
    raise ValueError(f"Unknown init_kind: {init_kind!r}")


def hmc_step(
    model: HolomorphicIKKT,
    x: np.ndarray,
    state: tuple[float, np.ndarray, np.ndarray, float, float],
    h: float,
    steps_range: tuple[int, int],
    rng: np.random.Generator,
) -> tuple[np.ndarray, tuple[float, np.ndarray, np.ndarray, float, float], bool]:
    """Cartesian leapfrog HMC step on real-axis phase-quenched action S_B - log|Pf M|."""
    action0, grad0, _, _, _ = state
    p0 = rng.normal(0.0, 1.0, size=x.shape)
    h_jit = h * float(rng.uniform(0.9, 1.1))
    n_steps = int(rng.integers(steps_range[0], steps_range[1] + 1))

    xp = x.copy()
    pp = p0 - 0.5 * h_jit * grad0
    try:
        for s in range(n_steps):
            xp = xp + h_jit * pp
            st_p = model.evaluate_real_pq(xp)
            pp = pp - (0.5 if s == n_steps - 1 else 1.0) * h_jit * st_p[1]
    except FloatingPointError:
        return x, state, False

    d_h = (st_p[0] + 0.5 * float(np.sum(pp * pp))) - (action0 + 0.5 * float(np.sum(p0 * p0)))
    if np.isfinite(d_h) and (d_h <= 0.0 or math.log(float(rng.random())) < -d_h):
        return xp, st_p, True
    return x, state, False


def radial_refresh(
    model: HolomorphicIKKT,
    x: np.ndarray,
    state: tuple[float, np.ndarray, np.ndarray, float, float],
    rng: np.random.Generator,
) -> tuple[np.ndarray, tuple[float, np.ndarray, np.ndarray, float, float]]:
    """Exact conditional radial refresh at fixed angle: S_B' ~ Gamma(18d/4, 1)."""
    sb = state[3]
    if sb <= 0.0:
        return x, state
    shape = 4.5 * float(model.d)
    sb_new = float(rng.gamma(shape, 1.0))
    scale = (sb_new / sb) ** 0.25
    x_new = x * scale
    try:
        return x_new, model.evaluate_real_pq(x_new)
    except FloatingPointError:
        return x, state


def d4_quadrupole_sample(model: HolomorphicIKKT, x_real: np.ndarray, p_grid: list[float]) -> dict[str, np.ndarray]:
    """Compute nickel #56 fixed-plane quadrupole Q(+-p) on a real-Hermitian T=0 configuration.

    Uses axes 0-3, momentum p along axis 3, transverse a,b in {0,1,2},
    R^2 = (1/N) sum_I Tr(A_I^2), X_I = A_I / R.
    """
    r2 = float(np.sum(x_real * x_real)) / float(model.n)
    r = math.sqrt(max(r2, 1e-30))
    x_norm = x_real / r
    mats = np.einsum("ia,abc->ibc", x_norm[:4], model.basis)
    x0, x1, x2, x3 = mats[0], mats[1], mats[2], mats[3]
    trans = (x0, x1, x2)
    anticomm = [[trans[a] @ trans[b] + trans[b] @ trans[a] for b in range(3)] for a in range(3)]

    q_plus = np.empty((len(p_grid), 3, 3), dtype=np.complex128)
    q_minus = np.empty((len(p_grid), 3, 3), dtype=np.complex128)
    inv_2n = 0.5 / float(model.n)
    eye3 = np.eye(3, dtype=np.complex128)
    # Exact unitary exp(i p X_3) via Hermitian eigendecomposition (zero scipy dependency).
    evals, evecs = np.linalg.eigh(x3)
    for pi, pval in enumerate(p_grid):
        ep = (evecs * np.exp(1j * float(pval) * evals)) @ evecs.conj().T
        em = ep.conj().T
        wp = np.empty((3, 3), dtype=np.complex128)
        wm = np.empty((3, 3), dtype=np.complex128)
        for a in range(3):
            for b in range(a, 3):
                vp = inv_2n * complex(np.trace(ep @ anticomm[a][b]))
                vm = inv_2n * complex(np.trace(em @ anticomm[a][b]))
                wp[a, b] = wp[b, a] = vp
                wm[a, b] = wm[b, a] = vm
        q_plus[pi] = wp - (np.trace(wp) / 3.0) * eye3
        q_minus[pi] = wm - (np.trace(wm) / 3.0) * eye3
    return {"q_plus": q_plus, "q_minus": q_minus}


def block_jackknife_complex_mean(arr: np.ndarray, n_blocks: int) -> dict[str, object]:
    """Delete-one-block jackknife for a complex 1D array."""
    arr = np.asarray(arr, dtype=np.complex128)
    n_use = (len(arr) // n_blocks) * n_blocks
    b_size = n_use // n_blocks
    blocks = arr[:n_use].reshape(n_blocks, b_size).mean(axis=1)
    full = complex(blocks.mean())
    total = blocks.sum()
    loo = (total - blocks) / float(n_blocks - 1)
    var_re = float(np.sum((loo.real - full.real) ** 2) * (n_blocks - 1) / n_blocks)
    var_im = float(np.sum((loo.imag - full.imag) ** 2) * (n_blocks - 1) / n_blocks)
    se_re = math.sqrt(var_re)
    se_im = math.sqrt(var_im)
    se_c = math.sqrt(var_re + var_im)
    snr = float(abs(full) / se_c) if se_c > 0.0 else None
    return {
        "n_used": int(n_use),
        "n_blocks": int(n_blocks),
        "block_size": int(b_size),
        "mean_re": float(full.real),
        "mean_im": float(full.imag),
        "mean_abs": float(abs(full)),
        "se_re": se_re,
        "se_im": se_im,
        "se_complex": se_c,
        "snr": snr,
    }


def block_jackknife_ratio(
    num: np.ndarray, den: np.ndarray, n_blocks: int
) -> dict[str, object]:
    """Delete-one-block jackknife for reflection-improved real ratio Re(num)/Re(den) and full complex ratio."""
    num = np.asarray(num, dtype=np.complex128)
    den = np.asarray(den, dtype=np.complex128)
    n_use = (len(num) // n_blocks) * n_blocks
    b_size = n_use // n_blocks
    nb = num[:n_use].reshape(n_blocks, b_size).mean(axis=1)
    db = den[:n_use].reshape(n_blocks, b_size).mean(axis=1)

    num_sum = nb.sum()
    den_sum = db.sum()
    full_re_den = float(den_sum.real)
    full_re_ratio = float(num_sum.real / full_re_den) if abs(full_re_den) > 1e-15 else None
    full_c_ratio = complex(num_sum / den_sum) if abs(den_sum) > 1e-15 else None

    loo_re = []
    loo_c = []
    den_sign_stable = True
    for k in range(n_blocks):
        nk = num_sum - nb[k]
        dk = den_sum - db[k]
        if full_re_den * float(dk.real) <= 0.0:
            den_sign_stable = False
        if abs(dk.real) > 1e-15:
            loo_re.append(float(nk.real / dk.real))
        if abs(dk) > 1e-15:
            loo_c.append(complex(nk / dk))

    se_re = None
    if full_re_ratio is not None and len(loo_re) == n_blocks:
        arr_re = np.asarray(loo_re, dtype=np.float64)
        se_re = math.sqrt(float(np.sum((arr_re - full_re_ratio) ** 2) * (n_blocks - 1) / n_blocks))
    se_c = None
    if full_c_ratio is not None and len(loo_c) == n_blocks:
        arr_c = np.asarray(loo_c, dtype=np.complex128)
        se_c = math.sqrt(float(np.sum(np.abs(arr_c - full_c_ratio) ** 2) * (n_blocks - 1) / n_blocks))

    return {
        "n_used": int(n_use),
        "n_blocks": int(n_blocks),
        "real_ratio": full_re_ratio,
        "real_se": se_re,
        "complex_re": float(full_c_ratio.real) if full_c_ratio is not None else None,
        "complex_im": float(full_c_ratio.imag) if full_c_ratio is not None else None,
        "complex_se": se_c,
        "den_sign_stable": bool(den_sign_stable),
    }


def run_t0_reference_hmc(
    model: HolomorphicIKKT,
    seed: int,
    init_kind: str,
    warmup: int,
    sweeps: int,
    h_init: float,
    steps_range: tuple[int, int],
    radial_every: int,
    d4_p_grid: list[float] | None = None,
    n_blocks: int = 8,
    progress_cb=None,
) -> dict[str, object]:
    """Run real-axis T=0 HMC reference chain with optional nickel D4 four-sum block export."""
    t0 = time.process_time()
    rng = np.random.default_rng(seed)
    x = initial_config(model, init_kind, rng)
    state = model.evaluate_real_pq(x)
    h = float(h_init)
    acc_win = 0
    for step in range(1, warmup + 1):
        x, state, acc = hmc_step(model, x, state, h, steps_range, rng)
        acc_win += int(acc)
        if step % 40 == 0:
            rate = acc_win / 40.0
            h = float(np.clip(h * math.exp(0.5 * (rate - 0.78)), 0.012, 0.14))
            acc_win = 0
        if step % radial_every == 0:
            x, state = radial_refresh(model, x, state, rng)

    phases = np.empty(sweeps, dtype=np.complex128)
    ward_pre = np.empty(sweeps, dtype=np.float64)
    radii = np.empty(sweeps, dtype=np.float64)
    acc_total = 0

    b_size = sweeps // n_blocks
    d5_blocks = [
        {
            "block_id": b,
            "count": 0,
            "n_pos": 0,
            "n_neg": 0,
            "n_invalid": 0,
            "max_abs_im_w": 0.0,
            "phase_bin_counts_16": [0] * 16,
            "phase_bin_sum_re_w_16": [0.0] * 16,
        }
        for b in range(n_blocks)
    ]
    d4_blocks = None
    if d4_p_grid is not None:
        np_g = len(d4_p_grid)
        d4_blocks = [
            {
                "block_id": b,
                "count": 0,
                "D": 0.0 + 0.0j,
                "U_plus": np.zeros((np_g, 3, 3), dtype=np.complex128),
                "U_minus": np.zeros((np_g, 3, 3), dtype=np.complex128),
                "M": np.zeros(np_g, dtype=np.complex128),
            }
            for b in range(n_blocks)
        ]

    for s in range(sweeps):
        x, state, acc = hmc_step(model, x, state, h, steps_range, rng)
        acc_total += int(acc)
        # Pre-refresh Ward and phase measurement.
        ward_pre[s] = 4.0 * state[3]
        w = model.pfaffian_unit_phase(state[2])
        phases[s] = w
        radii[s] = math.sqrt(float(np.sum(x * x)) / float(model.n))

        if s < n_blocks * b_size:
            b_idx = s // b_size
            d5b = d5_blocks[b_idx]
            d5b["count"] += 1
            im_abs = float(abs(w.imag))
            if im_abs > d5b["max_abs_im_w"]:
                d5b["max_abs_im_w"] = im_abs
            if not (np.isfinite(w.real) and np.isfinite(w.imag) and abs(abs(w) - 1.0) < 1e-8):
                d5b["n_invalid"] += 1
            else:
                is_valid = True
                if model.n <= 3:
                    if im_abs > 1e-8:
                        d5b["n_invalid"] += 1
                        is_valid = False
                    elif w.real >= 0.0:
                        d5b["n_pos"] += 1
                    else:
                        d5b["n_neg"] += 1
                else:
                    if w.real >= 0.0:
                        d5b["n_pos"] += 1
                    else:
                        d5b["n_neg"] += 1
                if is_valid:
                    bin_id = assign_phase_bin_16(complex(w))
                    d5b["phase_bin_counts_16"][bin_id] += 1
                    d5b["phase_bin_sum_re_w_16"][bin_id] += float(w.real)

        if d4_blocks is not None and s < n_blocks * b_size:
            b_idx = s // b_size
            q_data = d4_quadrupole_sample(model, x, d4_p_grid)
            qp = q_data["q_plus"]
            qm = q_data["q_minus"]
            blk = d4_blocks[b_idx]
            blk["count"] += 1
            blk["D"] += w
            blk["U_plus"] += w * qp
            blk["U_minus"] += w * qm
            blk["M"] += w * np.einsum("pab,pba->p", qm, qp)

        if (s + 1) % radial_every == 0:
            x, state = radial_refresh(model, x, state, rng)
        if progress_cb is not None and ((s + 1) % 200 == 0 or s + 1 == sweeps):
            progress_cb(s + 1, sweeps)

    cpu_sec = time.process_time() - t0
    phase_stat = block_jackknife_complex_mean(phases, n_blocks)
    ward_pq = block_jackknife_complex_mean(ward_pre, n_blocks)
    ward_rw = block_jackknife_ratio(phases * ward_pre, phases, n_blocks)

    d4_export = None
    if d4_blocks is not None:
        # Serialize in nickel #56 additive complex-sum format [Re, Im].
        ser_blocks = []
        d_tot = 0.0 + 0.0j
        up_tot = np.zeros((len(d4_p_grid), 3, 3), dtype=np.complex128)
        um_tot = np.zeros((len(d4_p_grid), 3, 3), dtype=np.complex128)
        m_tot = np.zeros(len(d4_p_grid), dtype=np.complex128)
        for blk in d4_blocks:
            d_tot += blk["D"]
            up_tot += blk["U_plus"]
            um_tot += blk["U_minus"]
            m_tot += blk["M"]
            ser_blocks.append(
                {
                    "block_id": blk["block_id"],
                    "count": blk["count"],
                    "D": [float(blk["D"].real), float(blk["D"].imag)],
                    "M": [[float(v.real), float(v.imag)] for v in blk["M"]],
                    "U_plus": [
                        [[[float(v.real), float(v.imag)] for v in row] for row in mat]
                        for mat in blk["U_plus"]
                    ],
                    "U_minus": [
                        [[[float(v.real), float(v.imag)] for v in row] for row in mat]
                        for mat in blk["U_minus"]
                    ],
                }
            )
        denom_guard = check_d4_denominator(
            [int(blk["count"]) for blk in d4_blocks],
            [complex(blk["D"]) for blk in d4_blocks],
            eps=0.05,
            zero_var_policy="CONSTANT_EXACT" if model.n == 2 else "EMPIRICAL_ZERO_VARIANCE_UNMIXED",
        )
        if denom_guard["status"] == "OK":
            c_pooled: list[list[float]] | None = []
            for pi in range(len(d4_p_grid)):
                cval = m_tot[pi] / d_tot - np.trace(um_tot[pi] @ up_tot[pi]) / (d_tot * d_tot)
                c_pooled.append([float(cval.real), float(cval.imag)])
        else:
            c_pooled = None
        d4_export = {
            "scope": "real_hermitian_t0_reference_only",
            "plane_axes": [0, 1, 2, 3],
            "momentum_axis": 3,
            "p_grid": [float(p) for p in d4_p_grid],
            "status": denom_guard["status"],
            "denominator_check": denom_guard,
            "pooled_C_p": c_pooled,
            "blocks": ser_blocks,
        }

    r2_vals = radii * radii
    return {
        "N": model.n,
        "seed": seed,
        "init": init_kind,
        "sweeps": sweeps,
        "h_final": h,
        "accept_rate": float(acc_total / sweeps),
        "cpu_seconds": float(cpu_sec),
        "sec_per_sweep": float(cpu_sec / sweeps),
        "radius_median": float(np.median(radii)),
        "radius_p99": float(np.quantile(radii, 0.99)),
        "min_r2": float(np.min(r2_vals)),
        "n_radius_clipped": int(np.sum(r2_vals < 1e-30)),
        "phase": phase_stat,
        "ward_pq": ward_pq,
        "ward_rw": ward_rw,
        "d4_export": d4_export,
        "d5_export": {
            "scope": "real_hermitian_t0_phase_quenched_blocks",
            "N": model.n,
            "is_two_sign_real_sector": bool(model.n <= 3),
            "invalid_im_tol": 1e-8 if model.n <= 3 else None,
            "blocks": d5_blocks,
        },
    }


def run_tempered_holomorphic_flow(
    model: HolomorphicIKKT,
    seed: int,
    init_kind: str,
    t_ladder: list[float],
    warmup: int,
    sweeps: int,
    hmc_h: float,
    hmc_steps_range: tuple[int, int],
    rwm_sigma: float,
    radial_every: int,
    g0: float,
    rk_steps: int,
    n_blocks: int = 8,
    progress_cb=None,
) -> dict[str, object]:
    """Run exact parallel-tempered holomorphic flow MCMC across T_0=0 < T_1 < ... < T_{K-1}."""
    t_start = time.process_time()
    rng = np.random.default_rng(seed)
    n_rep = len(t_ladder)
    assert t_ladder[0] == 0.0, "Replica 0 must be real-axis T=0"

    xs = [initial_config(model, init_kind, rng) for _ in range(n_rep)]
    state0 = model.evaluate_real_pq(xs[0])
    flow_states: list[dict[str, object] | None] = [None] * n_rep
    for k in range(1, n_rep):
        flow_states[k] = integrate_flow(
            model, xs[k], t_ladder[k], g0=g0, rk_steps=rk_steps, need_jacobian=True, need_phase=False
        )

    h = float(hmc_h)
    sigmas = [0.0] + [float(rwm_sigma) for _ in range(1, n_rep)]
    acc_win = [0] * n_rep
    num_errors = 0

    def _eval_seff(x_cfg: np.ndarray, k_idx: int) -> tuple[float, dict[str, object] | None]:
        if k_idx == 0:
            st = model.evaluate_real_pq(x_cfg)
            return st[0], {"pq_state": st}
        fs = integrate_flow(
            model,
            x_cfg,
            t_ladder[k_idx],
            g0=g0,
            rk_steps=rk_steps,
            need_jacobian=True,
            need_phase=False,
        )
        return float(fs["s_eff"]), fs

    # Warmup phase (adapt step sizes only during warmup).
    for w_step in range(1, warmup + 1):
        xs[0], state0, acc0 = hmc_step(model, xs[0], state0, h, hmc_steps_range, rng)
        acc_win[0] += int(acc0)
        if w_step % radial_every == 0:
            xs[0], state0 = radial_refresh(model, xs[0], state0, rng)

        for k in range(1, n_rep):
            prop = xs[k] + rng.normal(0.0, sigmas[k], size=xs[k].shape)
            try:
                fs_p = integrate_flow(
                    model, prop, t_ladder[k], g0=g0, rk_steps=rk_steps, need_jacobian=True, need_phase=False
                )
                d_s = float(fs_p["s_eff"]) - float(flow_states[k]["s_eff"])
                if np.isfinite(d_s) and (d_s <= 0.0 or math.log(float(rng.random())) < -d_s):
                    xs[k] = prop
                    flow_states[k] = fs_p
                    acc_win[k] += 1
            except FloatingPointError:
                num_errors += 1

        # Adjacent swaps during warmup.
        parity = w_step % 2
        for k in range(parity, n_rep - 1, 2):
            try:
                s_k_at_k = state0[0] if k == 0 else float(flow_states[k]["s_eff"])
                s_kp_at_kp = float(flow_states[k + 1]["s_eff"])
                s_k_at_kp, fs_k_at_kp = _eval_seff(xs[k], k + 1)
                s_kp_at_k, fs_kp_at_k = _eval_seff(xs[k + 1], k)
                d_swap = (s_k_at_kp + s_kp_at_k) - (s_k_at_k + s_kp_at_kp)
                if np.isfinite(d_swap) and (d_swap <= 0.0 or math.log(float(rng.random())) < -d_swap):
                    xs[k], xs[k + 1] = xs[k + 1], xs[k]
                    if k == 0:
                        state0 = fs_kp_at_k["pq_state"]
                    else:
                        flow_states[k] = fs_kp_at_k
                    flow_states[k + 1] = fs_k_at_kp
            except FloatingPointError:
                num_errors += 1

        if w_step % 30 == 0:
            rate0 = acc_win[0] / 30.0
            h = float(np.clip(h * math.exp(0.5 * (rate0 - 0.78)), 0.012, 0.14))
            acc_win[0] = 0
            for k in range(1, n_rep):
                rk = acc_win[k] / 30.0
                sigmas[k] = float(np.clip(sigmas[k] * math.exp(0.45 * (rk - 0.42)), 0.005, 0.30))
                acc_win[k] = 0

    # Production arrays (frozen step sizes).
    total_phase = np.empty((n_rep, sweeps), dtype=np.complex128)
    action_phase = np.empty((n_rep, sweeps), dtype=np.complex128)
    jac_phase = np.empty((n_rep, sweeps), dtype=np.complex128)
    ward_obs = np.empty((n_rep, sweeps), dtype=np.complex128)
    logdet_j = np.empty((n_rep, sweeps), dtype=np.float64)
    delta_s_re = np.empty((n_rep, sweeps), dtype=np.float64)
    im_drift = np.empty((n_rep, sweeps), dtype=np.float64)
    disp_norm = np.empty((n_rep, sweeps), dtype=np.float64)
    sv_min_m = np.full((n_rep, sweeps), np.nan, dtype=np.float64)
    sv_min_j = np.full((n_rep, sweeps), np.nan, dtype=np.float64)

    local_acc = [0] * n_rep
    swap_att = [0] * (n_rep - 1)
    swap_acc = [0] * (n_rep - 1)
    # Track replica label permutation for round-trip mobility count.
    rep_labels = list(range(n_rep))
    rep_dir = [0] * n_rep  # +1 heading up from 0, -1 heading down from top
    rep_dir[0] = 1
    rep_dir[-1] = -1
    round_trips = 0

    for s in range(sweeps):
        # 1. Local updates
        xs[0], state0, acc0 = hmc_step(model, xs[0], state0, h, hmc_steps_range, rng)
        local_acc[0] += int(acc0)

        for k in range(1, n_rep):
            prop = xs[k] + rng.normal(0.0, sigmas[k], size=xs[k].shape)
            try:
                fs_p = integrate_flow(
                    model, prop, t_ladder[k], g0=g0, rk_steps=rk_steps, need_jacobian=True, need_phase=False
                )
                d_s = float(fs_p["s_eff"]) - float(flow_states[k]["s_eff"])
                if np.isfinite(d_s) and (d_s <= 0.0 or math.log(float(rng.random())) < -d_s):
                    xs[k] = prop
                    flow_states[k] = fs_p
                    local_acc[k] += 1
            except FloatingPointError:
                num_errors += 1

        # 2. Record pre-refresh measurements at T=0 and exact flowed observables at T_k > 0.
        w0 = model.pfaffian_unit_phase(state0[2])
        total_phase[0, s] = w0
        action_phase[0, s] = w0
        jac_phase[0, s] = 1.0 + 0.0j
        ward_obs[0, s] = complex(4.0 * state0[3], 0.0)
        logdet_j[0, s] = 0.0
        delta_s_re[0, s] = 0.0
        im_drift[0, s] = 0.0
        disp_norm[0, s] = 0.0

        do_sv = (s % 8 == 0)
        for k in range(1, n_rep):
            # Populate phase/drift directly from cached flow_states[k] without re-running RK4!
            fs_m = populate_flow_phase(model, flow_states[k], need_sv=do_sv)
            total_phase[k, s] = fs_m["total_phase"]
            action_phase[k, s] = fs_m["action_phase"]
            jac_phase[k, s] = fs_m["jac_phase"]
            ward_obs[k, s] = 4.0 * fs_m["sb"]
            logdet_j[k, s] = fs_m["logabs_det_j"]
            delta_s_re[k, s] = fs_m["delta_s_re"]
            im_drift[k, s] = fs_m["im_drift"]
            disp_norm[k, s] = fs_m["displacement_norm"]
            if do_sv:
                sv_min_m[k, s] = fs_m["sv_min_M"]
                sv_min_j[k, s] = fs_m["sv_min_J"]

        # Radial refresh at T=0 AFTER pre-refresh Ward measurement.
        if (s + 1) % radial_every == 0:
            xs[0], state0 = radial_refresh(model, xs[0], state0, rng)

        # 3. Adjacent replica swaps (alternating even/odd).
        parity = s % 2
        for k in range(parity, n_rep - 1, 2):
            swap_att[k] += 1
            try:
                s_k_at_k = state0[0] if k == 0 else float(flow_states[k]["s_eff"])
                s_kp_at_kp = float(flow_states[k + 1]["s_eff"])
                s_k_at_kp, fs_k_at_kp = _eval_seff(xs[k], k + 1)
                s_kp_at_k, fs_kp_at_k = _eval_seff(xs[k + 1], k)
                d_swap = (s_k_at_kp + s_kp_at_k) - (s_k_at_k + s_kp_at_kp)
                if np.isfinite(d_swap) and (d_swap <= 0.0 or math.log(float(rng.random())) < -d_swap):
                    xs[k], xs[k + 1] = xs[k + 1], xs[k]
                    if k == 0:
                        state0 = fs_kp_at_k["pq_state"]
                    else:
                        flow_states[k] = fs_kp_at_k
                    flow_states[k + 1] = fs_k_at_kp
                    swap_acc[k] += 1
                    rep_labels[k], rep_labels[k + 1] = rep_labels[k + 1], rep_labels[k]
            except FloatingPointError:
                num_errors += 1

        # Update round-trip counter.
        bot_lbl = rep_labels[0]
        top_lbl = rep_labels[-1]
        if rep_dir[bot_lbl] == -1:
            round_trips += 1
            rep_dir[bot_lbl] = 1
        elif rep_dir[bot_lbl] == 0:
            rep_dir[bot_lbl] = 1
        if rep_dir[top_lbl] == 1:
            rep_dir[top_lbl] = -1

        if progress_cb is not None and ((s + 1) % max(1, min(20, sweeps // 4)) == 0 or s + 1 == sweeps):
            progress_cb(s + 1, sweeps)

    cpu_sec = time.process_time() - t_start

    # Summarize per-replica statistics.
    replicas = []
    for k in range(n_rep):
        tp = block_jackknife_complex_mean(total_phase[k], n_blocks)
        ap = block_jackknife_complex_mean(action_phase[k], n_blocks)
        jp = block_jackknife_complex_mean(jac_phase[k], n_blocks)
        w_pq = block_jackknife_complex_mean(ward_obs[k], n_blocks)
        w_rw = block_jackknife_ratio(total_phase[k] * ward_obs[k], total_phase[k], n_blocks)
        # Paired phase difference vs T=0 within the same run.
        diff_arr = total_phase[k].real - total_phase[0].real
        diff_stat = block_jackknife_complex_mean(diff_arr, n_blocks)

        valid_svm = sv_min_m[k][np.isfinite(sv_min_m[k])]
        valid_svj = sv_min_j[k][np.isfinite(sv_min_j[k])]

        replicas.append(
            {
                "index": k,
                "T": float(t_ladder[k]),
                "local_accept": float(local_acc[k] / sweeps),
                "step_param": float(h if k == 0 else sigmas[k]),
                "total_phase": tp,
                "action_phase": ap,
                "jac_phase": jp,
                "phase_diff_re_vs_t0": {
                    "mean": diff_stat["mean_re"],
                    "se": diff_stat["se_re"],
                    "z": float(diff_stat["mean_re"] / diff_stat["se_re"])
                    if diff_stat["se_re"] > 0.0
                    else 0.0,
                },
                "ward_pq": w_pq,
                "ward_rw": w_rw,
                "logdet_j_mean": float(np.mean(logdet_j[k])),
                "logdet_j_std": float(np.std(logdet_j[k])),
                "delta_s_re_mean": float(np.mean(delta_s_re[k])),
                "delta_s_re_p95": float(np.quantile(delta_s_re[k], 0.95)),
                "im_drift_median": float(np.median(im_drift[k])),
                "im_drift_p95": float(np.quantile(im_drift[k], 0.95)),
                "im_drift_max": float(np.max(im_drift[k])),
                "displacement_mean": float(np.mean(disp_norm[k])),
                "displacement_max": float(np.max(disp_norm[k])),
                "sv_min_M_min": float(np.min(valid_svm)) if len(valid_svm) else None,
                "sv_min_J_min": float(np.min(valid_svj)) if len(valid_svj) else None,
            }
        )

    swap_rates = [
        float(swap_acc[k] / swap_att[k]) if swap_att[k] > 0 else 0.0 for k in range(n_rep - 1)
    ]
    return {
        "N": model.n,
        "seed": seed,
        "init": init_kind,
        "T_ladder": [float(t) for t in t_ladder],
        "warmup": warmup,
        "sweeps": sweeps,
        "cpu_seconds": float(cpu_sec),
        "num_errors": int(num_errors),
        "swap_rates": swap_rates,
        "min_swap_rate": float(min(swap_rates)) if swap_rates else 0.0,
        "round_trips": int(round_trips),
        "replicas": replicas,
        "raw_total_phase_re": [total_phase[k].real.tolist() for k in range(n_rep)],
        "raw_im_drift": [im_drift[k].tolist() for k in range(n_rep)],
    }
