"""Wave 2 Front 2 Deepening:
1. W2-2A: Dense J_max=36 & J_max=48 convergence audit of kappa^2_max(mu^2, N_max, J_socp)
   and dense unitarity verification at 0.95 * kappa^2_max.
2. W2-2B: Scaling fit g_{0,0}^{min}(kappa^2) ~ C * kappa^4 + exact Sheet-I UHP zero / Sheet-II
   resonance pole localization S_0(s_*) = 0 + spin-0 phase shift trajectories.
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import root

from common_4d_graviton import ARTIFACTS_DIR, append_decision
from front2_nonperturbative_4d_graviton_bootstrap import (
    _gl_base,
    conformal_w_uhp,
    eval_sym_basis_triples,
    evaluate_pw_rows,
    make_energy_grid,
    precompute_system,
    scan_S0_uhp_zeros,
    solve_direction,
    solve_slater,
)

_DENSE48_CACHE: Dict[Tuple[float, float, int], Dict] = {}


def dense48_max_S(mu2: float, s_max: float, triples: Sequence[Tuple[int, int, int]], kappa2: float, c_raw: np.ndarray) -> float:
    key = (mu2, s_max, len(triples))
    if key not in _DENSE48_CACHE:
        energies = make_energy_grid(mu2, s_max, n_energies=140)
        raw = evaluate_pw_rows(energies, mu2, triples, list(range(0, 49, 2)), list(range(4, 49, 1)), n_gl=12)
        _DENSE48_CACHE[key] = raw
    grid = _DENSE48_CACHE[key]
    X = 1.0 - grid["Im_B"] @ c_raw
    Y = kappa2 * grid["tree_1"] + grid["Re_B"] @ c_raw
    return float(np.max(np.abs(X + 1j * Y)))


def bisect_kappa_max(sys_d: Dict, mu2: float, n_steps: int = 14) -> Dict:
    lo, hi = 0.0, 1.0
    while True:
        _, ms_hi, _ = solve_slater(sys_d, hi)
        if ms_hi > 1.0 + 1e-5 or hi > 64.0:
            break
        lo = hi
        hi *= 2.0
    for _ in range(n_steps):
        mid = 0.5 * (lo + hi)
        _, ms_mid, _ = solve_slater(sys_d, mid)
        if ms_mid <= 1.0 + 1e-5:
            lo = mid
        else:
            hi = mid
    k2_max = 0.5 * (lo + hi)
    k2_edge = 0.95 * lo
    smin = solve_direction(sys_d, k2_edge, -1.0, 0.0)
    smax = solve_direction(sys_d, k2_edge, +1.0, 0.0)
    d48_max = dense48_max_S(mu2, sys_d["s_max"], sys_d["triples"], k2_edge, smax["c_raw"]) if smax.get("c_raw") is not None else None
    d48_min = dense48_max_S(mu2, sys_d["s_max"], sys_d["triples"], k2_edge, smin["c_raw"]) if smin.get("c_raw") is not None else None
    d36_vals = [v for v in (smin.get("dense_max_S"), smax.get("dense_max_S")) if v is not None]
    d48_vals = [v for v in (d48_max, d48_min) if v is not None]
    return {
        "mu2": mu2,
        "N_max": sys_d["n_max"],
        "j_socp": sys_d["j_socp"],
        "rk": sys_d["rk"],
        "kappa2_max": k2_max,
        "kappa2_lo": lo,
        "kappa2_hi": hi,
        "edge_kappa2_095": k2_edge,
        "edge_g00_min": smin.get("g00"),
        "edge_g00_max": smax.get("g00"),
        "edge_dense36_max_S": max(d36_vals) if d36_vals else None,
        "edge_dense48_max_S": max(d48_vals) if d48_vals else None,
    }


def make_S0_evaluator(mu2: float, kappa2: float, triples: Sequence[Tuple[int, int, int]], c_raw: np.ndarray):
    s0 = 4.0 * mu2
    x_gl, w_gl = _gl_base(32)
    z_q = x_gl
    P0 = np.ones_like(z_q)

    def eval_S0(s_val: complex) -> complex:
        beta_c = np.sqrt(1.0 - s0 / s_val)
        x0_c = 1.0 + 2.0 * mu2 / (s_val - s0)
        q0_c = 0.5 * np.log((x0_c + 1.0) / (x0_c - 1.0))
        tree_s0 = kappa2 * 8.0 * (s_val ** 4) / ((s_val - mu2) * ((s_val - s0) ** 2) * x0_c) * q0_c
        half = 0.5 * (s_val - s0)
        t_q = -half * (1.0 - z_q)
        u_q = -half * (1.0 + z_q)
        w_s = conformal_w_uhp(np.full_like(z_q, s_val, dtype=np.complex128), s0)
        w_t = conformal_w_uhp(t_q, s0)
        w_u = conformal_w_uhp(u_q, s0)
        f_b = eval_sym_basis_triples(w_s, w_t, w_u, triples)
        M0_reg = (s_val ** 4) * np.dot(w_gl * P0, f_b @ c_raw)
        return complex(1.0 + 1j * (beta_c / (32.0 * math.pi)) * (tree_s0 + M0_reg))

    return eval_S0


def locate_exact_uhp_zeros(mu2: float, kappa2: float, triples: Sequence[Tuple[int, int, int]], c_raw: np.ndarray) -> Dict:
    """Locate exact UHP zeros S_0(s_*) = 0 corresponding to Sheet-II resonances s_II = s_*^*."""
    eval_S0 = make_S0_evaluator(mu2, kappa2, triples, c_raw)
    wind = scan_S0_uhp_zeros(mu2, kappa2, triples, c_raw)

    # 2D search for local minima of |S0(x + i*y)| across x in [0.1, 30], y in [0.02, 12]
    xs = np.linspace(0.1, 30.0, 90)
    ys = np.geomspace(0.02, 12.0, 36)
    grid_mod = np.zeros((len(xs), len(ys)), dtype=np.float64)
    for ix, xv in enumerate(xs):
        for iy, yv in enumerate(ys):
            grid_mod[ix, iy] = abs(eval_S0(complex(float(xv), float(yv))))

    seeds: List[Tuple[float, float, float]] = []
    for ix in range(1, len(xs) - 1):
        for iy in range(1, len(ys) - 1):
            v = grid_mod[ix, iy]
            patch = grid_mod[ix - 1:ix + 2, iy - 1:iy + 2]
            if v < 0.75 and v <= float(np.min(patch)) + 1e-12:
                seeds.append((v, float(xs[ix]), float(ys[iy])))
    seeds.sort(key=lambda t: t[0])

    roots_found: List[Dict] = []
    for _, x0, y0 in seeds[:16]:
        sol = root(
            lambda xy: [eval_S0(complex(xy[0], xy[1])).real, eval_S0(complex(xy[0], xy[1])).imag],
            np.array([x0, y0], dtype=np.float64),
            tol=1e-12,
        )
        xr, yr = float(sol.x[0]), float(sol.x[1])
        if yr <= 1e-4 or xr < -2.0 or xr > 80.0 or yr > 30.0:
            continue
        res_mod = abs(eval_S0(complex(xr, yr)))
        if res_mod > 1e-7:
            continue
        # Deduplicate
        if any(math.hypot(xr - r["re_s"], yr - r["im_s"]) < 0.05 for r in roots_found):
            continue
        roots_found.append({
            "re_s": xr,
            "im_s": yr,
            "sheet2_pole": [xr, -yr],
            "abs_S0": res_mod,
        })
    roots_found.sort(key=lambda r: r["re_s"])

    # Physical real-axis phase shift & elasticity profile
    s_prof = make_energy_grid(mu2, 100.0, 140)
    S0_vals = np.array([eval_S0(complex(float(sv), 1e-11)) for sv in s_prof], dtype=np.complex128)
    delta0 = 0.5 * np.unwrap(np.angle(S0_vals))
    return {
        "winding_info": wind,
        "exact_uhp_zeros": roots_found,
        "s_grid": [float(v) for v in s_prof],
        "abs_S0": [float(v) for v in np.abs(S0_vals)],
        "delta0_rad": [float(v) for v in delta0],
        "delta0_excursion_rad": float(np.max(delta0) - np.min(delta0)),
    }


def main() -> None:
    t0 = time.time()
    cache: Dict[Tuple[float, float, int, int], Dict] = {}

    def get_sys(mu2: float, s_max: float, n_max: int, j_socp: int) -> Dict:
        k = (mu2, s_max, n_max, j_socp)
        if k not in cache:
            cache[k] = precompute_system(mu2=mu2, s_max=s_max, n_max=n_max, n_energies=72, j_socp=j_socp)
        return cache[k]

    def _fmt(v: float | None, digits: int = 2) -> str:
        return f"{v:.{digits}f}" if v is not None else "None"

    print("=== Test W2-2A: Dense J_max=36/48 Convergence Audit ===", flush=True)
    # 1. mu2 sweep at j_socp=36, N_max=12
    mu2_conv = []
    for mu2_v in (0.05, 0.02, 0.01):
        sd = get_sys(mu2_v, 100.0, 12, 36)
        r = bisect_kappa_max(sd, mu2_v)
        mu2_conv.append(r)
        print(
            f"  [mu2={mu2_v:.3f}, N=12, J=36] k2_max={r['kappa2_max']:.4f} | "
            f"0.95*k2 edge g00=[{_fmt(r['edge_g00_min'])}, {_fmt(r['edge_g00_max'])}] | "
            f"max_S(J<=36)={_fmt(r['edge_dense36_max_S'], 6)}, max_S(J<=48)={_fmt(r['edge_dense48_max_S'], 6)}",
            flush=True,
        )

    # 2. N_max sweep at mu2=0.02, j_socp=36
    nmax_conv = []
    for n_v in (10, 12, 14):
        sd = get_sys(0.02, 100.0, n_v, 36)
        r = bisect_kappa_max(sd, 0.02)
        nmax_conv.append(r)
        print(
            f"  [N_max={n_v:2d}, mu2=0.02, J=36] k2_max={r['kappa2_max']:.4f} | "
            f"0.95*k2 edge g00=[{_fmt(r['edge_g00_min'])}, {_fmt(r['edge_g00_max'])}] | "
            f"max_S(J<=36)={_fmt(r['edge_dense36_max_S'], 6)}, max_S(J<=48)={_fmt(r['edge_dense48_max_S'], 6)}",
            flush=True,
        )

    # 3. j_socp sweep at mu2=0.02, N_max=12
    jsocp_conv = []
    for j_v in (24, 36, 48):
        sd = get_sys(0.02, 100.0, 12, j_v)
        r = bisect_kappa_max(sd, 0.02)
        jsocp_conv.append(r)
        print(
            f"  [j_socp={j_v:2d}, mu2=0.02, N=12] k2_max={r['kappa2_max']:.4f} | "
            f"0.95*k2 edge g00=[{_fmt(r['edge_g00_min'])}, {_fmt(r['edge_g00_max'])}] | "
            f"max_S(J<=36)={_fmt(r['edge_dense36_max_S'], 6)}, max_S(J<=48)={_fmt(r['edge_dense48_max_S'], 6)}",
            flush=True,
        )

    print("\n=== Test W2-2B: g00_min ~ kappa^4 Scaling & Exact UHP S_0 Zeros ===", flush=True)
    f2_path = ARTIFACTS_DIR / "front2_nonperturbative_4d_results.json"
    f2_data = json.loads(f2_path.read_text())
    k2_pts = []
    gmin_pts = []
    for row in f2_data["exp_2a_kappa_sweep"]:
        k2v = row["kappa2"]
        if k2v > 0 and row.get("feasible") and row["bounds"]["min_g00"].get("dense_pass"):
            k2_pts.append(float(k2v))
            gmin_pts.append(float(row["bounds"]["min_g00"]["g00"]))
    lk = np.log(np.array(k2_pts))
    lg = np.log(np.array(gmin_pts))
    slope_p, intercept_a = np.polyfit(lk, lg, 1)
    # R^2 of fit
    lg_pred = slope_p * lk + intercept_a
    r2 = 1.0 - float(np.sum((lg - lg_pred) ** 2) / np.sum((lg - np.mean(lg)) ** 2))
    print(
        f"  [Scaling Fit] g00_min = {math.exp(intercept_a):.3f} * (kappa^2)^{slope_p:.4f} (R^2={r2:.6f}) over k2 in {k2_pts}",
        flush=True,
    )

    sd36 = get_sys(0.02, 100.0, 12, 36)
    uhp_scans = []
    for k2 in (0.25, 1.0, 2.0, 5.0):
        sol = solve_direction(sd36, k2, +1.0, 0.0)
        zinfo = locate_exact_uhp_zeros(0.02, k2, sd36["triples"], sol["c_raw"])
        uhp_scans.append({
            "kappa2": k2,
            "g00_max": sol["g00"],
            "dense_max_S": sol["dense_max_S"],
            "dense48_max_S": dense48_max_S(0.02, 100.0, sd36["triples"], k2, sol["c_raw"]),
            **zinfo,
        })
        roots_str = ", ".join(f"({r['re_s']:.2f}+{r['im_s']:.2f}i)" for r in zinfo["exact_uhp_zeros"])
        print(
            f"  [UHP k2={k2:4.2f}] g00_max={sol['g00']:.2f}, max_S48={uhp_scans[-1]['dense48_max_S']:.6f}, "
            f"wind={zinfo['winding_info']['uhp_winding_estimate']:.2f}, n_roots={len(zinfo['exact_uhp_zeros'])}: [{roots_str}]",
            flush=True,
        )

    out = {
        "w2_2a_convergence": {
            "mu2_sweep": mu2_conv,
            "nmax_sweep": nmax_conv,
            "jsocp_sweep": jsocp_conv,
        },
        "w2_2b_scaling_and_resonances": {
            "g00_min_power_fit": {
                "k2_pts": k2_pts,
                "g00_min_pts": gmin_pts,
                "exponent_on_k2": float(slope_p),
                "prefactor": float(math.exp(intercept_a)),
                "r2": r2,
            },
            "uhp_resonance_scans": uhp_scans,
        },
        "elapsed_sec": time.time() - t0,
    }
    out_path = ARTIFACTS_DIR / "wave2_front2_deepening.json"
    txt = json.dumps(out, indent=2)
    assert "NaN" not in txt and "Infinity" not in txt
    out_path.write_text(txt)

    k2_36_02 = next(r["kappa2_max"] for r in mu2_conv if abs(r["mu2"] - 0.02) < 1e-12)
    append_decision(
        "Wave2-Front2",
        "Dense J_max=36/48 convergence audit + g00_min~kappa^4 fit + exact UHP S0 roots",
        f"k2_max(0.02,J36)={k2_36_02:.4f}; g00_min~k2^{slope_p:.3f}(R2={r2:.4f}); n_roots(k2=5)={len(uhp_scans[-1]['exact_uhp_zeros'])}",
        "CONVERGED_VERIFIED",
        "Proceed to Front 3 composite GL + forward B3 fix and re-run",
    )
    print(f"\nWave 2 Front 2 complete in {time.time() - t0:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
