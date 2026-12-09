"""Pillar E1 Spark computations: C-infinity kernel, dense linear partial waves, Regge, SM48 species."""
from concurrent.futures import ProcessPoolExecutor
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_jacobi, gammaln

from cinf_kernel import (
    A_LO,
    B_HI,
    C_4PSI_INF,
    C_EH_INF,
    HALF,
    MID,
    S_uv_inf,
    UV,
    W,
    Z_INF,
    decimal_moments_and_couplings,
    hilbert_rho_inf,
    linear_blocks,
    raw_bump,
    rho_inf,
    smear_cinf,
    waves_cinf,
)
from verdict import DESIGN, MP_GEV


def _eval_pw_alpha(alpha):
    """Evaluate all linear partial-wave blocks at one alpha for level=1 and level=2."""
    c1 = waves_cinf(alpha, level=1, limit=120)
    c2 = waves_cinf(alpha, level=2, limit=120)
    b1 = {(name, spin): mat for name, spin, mat in linear_blocks(c1)}
    entries = 0
    resolved_negs = []
    min_lam_plus_10err = float("inf")
    min_raw_lam = float("inf")
    gg_j2 = None
    for name, spin, m2 in linear_blocks(c2):
        m1 = b1[(name, spin)]
        im2 = (m2 - m2.conj().T) / 2j
        im1 = (m1 - m1.conj().T) / 2j
        e2 = float(np.linalg.eigvalsh(0.5 * (im2 + im2.conj().T))[0])
        e1 = float(np.linalg.eigvalsh(0.5 * (im1 + im1.conj().T))[0])
        scale = float(np.linalg.norm(m2, 2))
        err = abs(e2 - e1) + 1e-14 * max(1.0, scale)
        margin = e2 + 10.0 * err
        entries += 1
        if margin < min_lam_plus_10err:
            min_lam_plus_10err = margin
        if e2 < min_raw_lam:
            min_raw_lam = e2
        if e2 < -10.0 * err:
            resolved_negs.append([float(alpha), name, int(spin), e2, err])
        if name == "gg_pp" and spin == 4:
            gg_j2 = [e2, err]
    return {
        "alpha": float(alpha),
        "entries": entries,
        "resolved_negs": resolved_negs,
        "min_lam_plus_10err": min_lam_plus_10err,
        "min_raw_lam": min_raw_lam,
        "gg_pp_J2": gg_j2,
    }


def linear_pw_alphas():
    dense_thr = np.linspace(0.85, 2.65, 91)
    low = np.geomspace(1e-4, 0.80, 18)
    mid = np.linspace(2.8, 35.0, 28)
    high = np.linspace(36.0, 100.5, 30)
    return np.unique(np.round(np.r_[low, dense_thr, mid, high, 1.0, 2.5, 25.0, 32.0, 100.5], 8))


def c2_numeric_all(n_max=250):
    """Exact-strip Gauss-Legendre evaluation of c_2[n] for n = 1..n_max (matches flint < 1e-12)."""
    gx, gw = np.polynomial.legendre.leggauss(16)
    out = np.zeros(n_max + 1)
    for n in range(1, n_max + 1):
        ks = list(range(n)) if n <= 80 else (list(range(60)) + list(range(n - 12, n)))
        a = np.array(ks, dtype=float)[:, None] / n
        th = (a + (gx[None, :] + 1.0) / (2.0 * n)).ravel()
        w = np.tile(gw / (2.0 * n), len(ks))
        x = n * th
        lg = gammaln(n - x) + gammaln(x) - gammaln(n + 1.0) - math.log(math.pi)
        sq = np.exp(lg) * np.sin(math.pi * x)
        d = (1.0 - th) * eval_jacobi(1, 0, 2, 1.0 - 2.0 * th)
        out[n] = 2.0 * float(np.sum(w * d * ((1.0 - th) ** 4) * (sq * sq)))
    return out


def compute_regge():
    """Fit Regge exponents across all 12 diagonal channels + contact at fixed t = -0.5."""
    channels = DESIGN["e2"]["channels"]
    alphas = np.array([200.0, 400.0, 600.0, 800.0, 1000.0])
    t_fix = -0.5
    amps = {ch: [] for ch in channels}
    contacts = []
    for alpha in alphas:
        at = -t_fix
        theta = np.array([at / alpha])
        omt = np.array([1.0 - at / alpha])
        dv = smear_cinf(alpha, theta, omt, n=20)[0]
        s, u = alpha, -(alpha - at)
        common = 1.0 / ((s - W.MU2) * (t_fix - W.MU2) * (u - W.MU2)) + dv / (s * at * (-u))
        us = S_uv_inf(s)[0]
        ut = S_uv_inf(t_fix)[0]
        uu = S_uv_inf(u)[0]
        cont = us * (ut + uu) + ut * uu
        contacts.append(abs(s * s * cont))
        for ch in channels:
            p = W.polynomial(ch, s, at, -u)
            val = p * common
            if ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
                inv = s if ch.endswith("pp") else u
                val += (inv * inv) * (C_EH_INF if ch.startswith("gg") else C_4PSI_INF) * cont
            amps[ch].append(abs(val))
    log_a = np.log(alphas)
    slopes = {ch: float(np.polyfit(log_a, np.log(amps[ch]), 1)[0]) for ch in channels}
    c_slope = float(np.polyfit(log_a, np.log(contacts), 1)[0])
    return {
        "t_fixed": t_fix,
        "alphas": alphas.tolist(),
        "regge_exponents_by_channel": slopes,
        "contact_regge_exponent": c_slope,
    }


def _species_alpha_worker(args):
    alpha, tau125, tau250 = args
    cols = waves_cinf(alpha, level=1, limit=12, include_scalar=True)
    v = np.array([0.0, math.sqrt(144.0 / 120.0), -math.sqrt(144.0 / 120.0), math.sqrt(4.0 / 120.0)])
    cw = float(v @ v)
    c_grav = 53.0 / 30.0
    ms = np.geomspace(1e-4, 1.0, 64)

    def solve_tau(tau):
        def f(m):
            x = m * m
            opt = (cw + c_grav) * ((x * tau.real) ** 2)
            mat = (x * tau + 1j * opt) * np.outer(v, v)
            for i, ch in enumerate(("hh_pp", "gg_pm", "psipsi_pm", "scalar")):
                a0, b0 = cols[ch][4]
                mat[i, i] += x * a0 + x * x * b0
            return float(np.linalg.eigvalsh(W.unitarity(mat) / (x * x))[0])

        prev = ms[0]
        if f(prev) <= 0:
            return {"root": 0.0, "lower_sign": 0, "upper_sign": 1}
        for m in ms[1:]:
            if f(m) < 0:
                root = float(brentq(f, prev, m, xtol=2e-15))
                return {
                    "root": root * MP_GEV,
                    "lower_sign": int(f(root * (1.0 - 1e-6)) > 0),
                    "upper_sign": int(f(root * (1.0 + 1e-6)) < 0),
                }
            prev = m
        return {"root": None, "lower_sign": 0, "upper_sign": 0}

    return float(alpha), solve_tau(tau125), solve_tau(tau250)


def compute_species(progress, max_workers=3):
    horizons = [float(h) for h in DESIGN["e1"]["species_horizons"]]
    primary = (1e-4, 0.5, 1.15, 1.5, 2.5, 3.5, 5.5, 10.5, 15.5, 20.5)
    alphas = sorted(set(primary) | set(horizons) | {n + 0.5 for n in range(101)})
    c2 = c2_numeric_all(250)

    def tau2(alpha, n_sum):
        re, im = 0.0, 0.0
        for n in range(1, n_sum + 1):
            y = alpha / n
            if A_LO < y < B_HI:
                im += n * c2[n] * float(rho_inf(y))
            re += n * c2[n] * hilbert_rho_inf(y)
        return complex(-alpha / (8.0 * math.pi) + 1.25 / math.pi * alpha * alpha * re, 1.25 * alpha * alpha * im)

    tasks = [(a, tau2(a, 125), tau2(a, 250)) for a in alphas]
    rows = []
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        for idx, res in enumerate(pool.map(_species_alpha_worker, tasks), 1):
            rows.append(res)
            if idx % 20 == 0 or idx == len(tasks):
                progress("e1_species", idx, of=len(tasks), unit="alphas")

    out_h = {}
    for h in horizons:
        cand250 = [(a, r250) for a, _, r250 in rows if a <= h and r250["root"] is not None]
        cand125 = [(a, r125) for a, r125, _ in rows if a <= h and r125["root"] is not None]
        a250, best250 = min(cand250, key=lambda kv: kv[1]["root"])
        a125, best125 = min(cand125, key=lambda kv: kv[1]["root"])
        shift = abs(best250["root"] - best125["root"]) / best250["root"]
        out_h[str(h)] = {
            "root_gev_250": best250["root"],
            "root_over_mp_250": best250["root"] / MP_GEV,
            "binding_alpha_250": a250,
            "lower_sign": best250["lower_sign"],
            "upper_sign": best250["upper_sign"],
            "root_gev_125": best125["root"],
            "binding_alpha_125": a125,
            "rel_truncation_shift": shift,
        }
    return {
        "horizons": out_h,
        "alpha_count": len(alphas),
        "c2_sample": {str(n): float(c2[n]) for n in (1, 2, 3, 4, 10, 50, 100, 250)},
    }


def run(progress, max_workers=3):
    dec = decimal_moments_and_couplings()
    gx, gw = UV.gl(128)
    u128 = MID + HALF * gx
    w128 = HALF * gw
    norm_128 = float(w128 @ rho_inf(u128))
    interior = np.linspace(A_LO + 0.05, B_HI - 0.05, 200)
    off = DESIGN["e1"]["endpoint_probe_offset"]
    kernel_float = {
        "support": [A_LO, B_HI],
        "Z_inf": Z_INF,
        "norm_error": abs(norm_128 - 1.0),
        "interior_min": float(np.min(rho_inf(interior))),
        "endpoint_left_val": float(rho_inf(A_LO + off)),
        "endpoint_right_val": float(rho_inf(B_HI - off)),
        "a2d_g0_R4": float(dec["g0_R4"]),
        "a2d_g2_over_g0": float(dec["g2_D4R4"] / dec["g0_R4"]),
        "a2d_g3_over_g0": float(dec["g3_D6R4"] / dec["g0_R4"]),
        "moments_float": {str(k): float(v) for k, v in dec["moments"].items()},
        "trapz_rel_diff_256_512": dec["trapz_rel_diff_256_512"],
    }

    alphas = linear_pw_alphas()
    pw_rows = []
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        for idx, row in enumerate(pool.map(_eval_pw_alpha, alphas.tolist()), 1):
            pw_rows.append(row)
            if idx % 15 == 0 or idx == len(alphas):
                progress(
                    "e1_linear_pw",
                    idx,
                    of=len(alphas),
                    unit="alphas",
                    m={"resolved_negatives": sum(len(r["resolved_negs"]) for r in pw_rows)},
                )
    all_negs = [neg for r in pw_rows for neg in r["resolved_negs"]]
    linear_pw = {
        "alpha_count": len(pw_rows),
        "alpha_min": float(alphas[0]),
        "alpha_max": float(alphas[-1]),
        "max_integer_j": 60,
        "max_half_two_j": 79,
        "entries_checked": sum(r["entries"] for r in pw_rows),
        "resolved_linear_negatives": len(all_negs),
        "negatives_sample": all_negs[:16],
        "min_eigenvalue_plus_10err": min(r["min_lam_plus_10err"] for r in pw_rows),
        "min_raw_eigenvalue": min(r["min_raw_lam"] for r in pw_rows),
        "gg_pp_J2_profile": [[r["alpha"], r["gg_pp_J2"][0], r["gg_pp_J2"][1]] for r in pw_rows if r["gg_pp_J2"]],
    }

    regge = compute_regge()
    species = compute_species(progress, max_workers=max_workers)
    return {
        "kernel_float": kernel_float,
        "linear_pw": linear_pw,
        "regge": regge,
        "species": species,
    }
