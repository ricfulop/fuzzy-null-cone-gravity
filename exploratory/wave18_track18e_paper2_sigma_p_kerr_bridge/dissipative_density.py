"""Task 3 (and the toy part of Task 5): the dissipative density of Sigma_P and its limits.

Exact structure used throughout (checked numerically, proved in report.md Sec. 3):
  P = 1[Q_N <= B], H0 = Q_N, V couples only probe <-> pair, so Q H Q = diag(E_q) with
  E_q > B, and Sigma_P(z) = |probe><probe| sum_{q in Q} |V_q|^2 / (z - E_q).
  Hence -Im Sigma_P(nu + i0) is the positive measure pi sum_q |V_q|^2 delta(nu - E_q),
  supported in [min_Q E_q, B_ext] subset of (B, B_ext].

Computed here, in cost units, for the "paper" and "full" channel rules:
  * -Im Sigma_P(nu + i eps) on a port grid nu in [-4, 7.5] for eps = 1e-1 .. 1e-10,
    with implementations A (sparse LU), B (Lanczos CF) and C (pole sum) on a subgrid;
  * the slope -Im Sigma / eps -> S2(nu) = sum |V|^2/(E - nu)^2 (finite at fixed B_ext);
  * box- and Gaussian-kernel coarse-grained densities (port grid and above-budget grid);
  * B_ext -> infinity: Re Sigma_P(E0), sum_Q |V|^2, S2 and the Lorentzian tail at fixed eps;
  * N -> infinity at fixed B_ext;
  * the toy (B, B_ext) sweep: support edge min_Q E_q and port-band density.
Output: data/dissipative_density.json
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model  # noqa: E402
import sigma_impls as si  # noqa: E402

EPS_GRID = [10.0 ** (-p) for p in range(1, 11)]
PORT_NU = np.round(np.arange(-4.0, 7.5 + 1e-9, 0.05), 10)
SUBGRID = np.array([-4.0, -2.0, -0.4, 0.0, 0.13, 0.4, 1.0, 2.0, 3.0, 4.0, 5.5, 6.4])
WIDTHS = [1.0, 0.5, 0.2, 0.1, 0.05, 0.02]
B_LIST = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 18.0, 24.0]
BEXT_LIST = [26.0, 40.0, 60.0, 80.0, 120.0, 160.0]
N_LIST = [32, 64, 128]
G_LIST = [0.02, 0.08, 0.32]
G0 = 0.08


def port_scan(mA: dict, mC: dict, B: float, impl_check: bool) -> dict:
    E, W = mC["E"], mC["V2"]
    edge = float(E[1:][E[1:] > B + 1e-12].min()) if np.any(E[1:] > B + 1e-12) else None
    res = {"B": B, "support_edge": edge, "n_Q": int(np.sum(E[1:] > B + 1e-12))}
    top = edge if edge is not None else np.inf
    below = PORT_NU[PORT_NU < top - 1e-9]
    res["port_nu_max_below_edge"] = float(below.max()) if len(below) else None
    # Lorentzian -Im Sigma on the port grid below the support edge, every eps (implementation C)
    res["port_max_negIm_below_edge_by_eps"] = [
        float(si.neg_im_pole_sum_np(E, W, B, below, eps).max()) for eps in EPS_GRID]
    # slope S2 = sum |V|^2/(E - nu)^2 on the same points
    if edge is not None and len(below):
        mask = E[1:] > B + 1e-12
        Eq, Wq = E[1:][mask], W[1:][mask]
        S2 = np.array([float(np.sum(Wq / (Eq - x) ** 2)) for x in below])
        res["S2_max_port_below_edge"] = float(S2.max())
        res["eps_slope_rel_err_at_1e-6"] = float(
            np.max(np.abs(si.neg_im_pole_sum_np(E, W, B, below, 1e-6) / 1e-6 - S2) / S2))
    # coarse-grained densities: box kernel strictly below edge - w (must be exactly 0),
    # Gaussian kernel at distance >= 5 w below the edge
    res["box_max_below_edge_minus_w"] = {
        str(w): float(si.kernel_density(E, W, B, PORT_NU[PORT_NU < top - w - 1e-9], w, "box").max())
        if np.any(PORT_NU < top - w - 1e-9) else 0.0 for w in WIDTHS}
    res["gauss_max_below_edge_minus_5w"] = {
        str(w): float(si.kernel_density(E, W, B, PORT_NU[PORT_NU < top - 5 * w - 1e-9], w, "gauss").max())
        if np.any(PORT_NU < top - 5 * w - 1e-9) else 0.0 for w in WIDTHS}
    # coarse-grained density on the whole port grid (nonzero only where the grid reaches the edge)
    res["box_port_max_full_grid"] = {str(w): float(si.kernel_density(E, W, B, PORT_NU, w, "box").max()) for w in WIDTHS}
    if impl_check:
        rA = si.ResolventA(mA, B)
        lb = si.LanczosB(mA, B, m=200)
        rows = []
        for eps in (1e-1, 1e-3, 1e-6, 1e-8):
            for x in SUBGRID:
                z = complex(x, eps)
                c = complex(si.pole_sum_np(E, W, B, np.array([z]))[0])
                a = rA.sigma00(z)
                b = lb.sigma00(z)
                negim_c = float(si.neg_im_pole_sum_np(E, W, B, np.array([x]), eps)[0])
                rows.append({
                    "nu": float(x), "eps": eps,
                    "re_C": c.real, "re_A": a.real, "re_B": b.real,
                    "negim_C": negim_c, "negim_A": -a.imag, "negim_B": -b.imag,
                })
        def rel(u, v):
            return abs(u - v) / max(abs(v), 1e-300)
        res["impl_rows"] = rows
        res["impl_max_rel_re_A_C"] = max(rel(r["re_A"], r["re_C"]) for r in rows)
        res["impl_max_rel_re_B_C"] = max(rel(r["re_B"], r["re_C"]) for r in rows)
        res["impl_max_rel_negim_A_C"] = max(rel(r["negim_A"], r["negim_C"]) for r in rows)
        # B's imaginary part is formed by cancellation in complex arithmetic; compare it where
        # it exceeds 1e-9 |Sigma| and report the rest in absolute units of |Sigma|
        big = [r for r in rows if r["negim_C"] > 1e-9 * abs(r["re_C"])]
        res["impl_max_rel_negim_B_C_resolved"] = max(rel(r["negim_B"], r["negim_C"]) for r in big) if big else 0.0
        res["impl_max_abs_negim_B_C_over_sigma_unresolved"] = max(
            [abs(r["negim_B"] - r["negim_C"]) / abs(r["re_C"]) for r in rows if r not in big] or [0.0])
        res["lanczos_steps"] = int(len(lb.alpha))
        res["lanczos_reorth"] = bool(getattr(lb, "reorth", False))
    return res


def above_budget_density(mC: dict, B: float, nu_hi: float) -> dict:
    E, W = mC["E"], mC["V2"]
    grid = np.round(np.arange(B, nu_hi + 1e-9, 0.01), 10)
    out = {"B": B, "nu": grid.tolist()}
    for w in (0.5, 0.2, 0.1, 0.05):
        out["box_" + str(w)] = si.kernel_density(E, W, B, grid, w, "box").tolist()
        out["gauss_" + str(w)] = si.kernel_density(E, W, B, grid, w, "gauss").tolist()
    # local spread at fixed nu window as w -> 0 (failure of pointwise convergence)
    spread = {}
    for w in (0.5, 0.2, 0.1, 0.05, 0.02):
        vals = si.kernel_density(E, W, B, grid[(grid > B + 2.0) & (grid < nu_hi - 2.0)], w, "gauss")
        spread[str(w)] = {"max": float(vals.max()), "min": float(vals.min()),
                          "max_over_min": float(vals.max() / max(vals.min(), 1e-300))}
    out["gauss_spread_by_w"] = spread
    return out


def main() -> dict:
    t0 = time.time()
    out = {"schema": "wave18_track18e_dissipative_density_v1", "eps_grid": EPS_GRID,
           "port_nu_range": [float(PORT_NU[0]), float(PORT_NU[-1])], "port_nu_step": 0.05,
           "widths": WIDTHS}
    # ---------------- paper rule (published object), B sweep --------------------
    mA = model.build_A(32, 26.0, G0, "paper")
    mC = model.build_C(32, 26, str(G0), "paper")
    out["paper_rule"] = {"N": 32, "B_ext": 26.0, "g": G0, "n_ext": len(mC["E"]),
                         "by_B": [port_scan(mA, mC, B, impl_check=(B in (6.0, 14.0, 24.0))) for B in B_LIST]}
    out["paper_rule"]["above_budget_B6"] = above_budget_density(mC, 6.0, 26.0)
    out["paper_rule"]["port_curves_B6"] = {
        "nu": PORT_NU.tolist(),
        **{"negIm_eps_" + str(e): si.neg_im_pole_sum_np(mC["E"], mC["V2"], 6.0, PORT_NU, e).tolist()
           for e in (1e-2, 1e-4, 1e-6)}}
    # ---------------- full rule: B_ext -> infinity at N = 32 --------------------
    bext_rows = []
    for Bx in BEXT_LIST:
        mA = model.build_A(32, Bx, G0, "full")
        mC = model.build_C(32, int(Bx), str(G0), "full")
        assert len(mA["E"]) == len(mC["E"])
        E, W = mC["E"], mC["V2"]
        row = {"B_ext": Bx, "n_ext": len(E),
               "channels": len({(l[0], l[2]) for l in mC["labels"][1:]})}
        per_B = []
        for B in (6.0, 14.0, 24.0):
            r = port_scan(mA, mC, B, impl_check=(Bx in (26.0, 80.0) and B in (6.0, 24.0)))
            mask = E[1:] > B + 1e-12
            r["re_sigma_E0"] = float(np.sum(W[1:][mask] / (3.0 - E[1:][mask])))
            r["sum_Q_V2"] = float(np.sum(W[1:][mask]))
            r["S2_E0"] = float(np.sum(W[1:][mask] / (E[1:][mask] - 3.0) ** 2))
            r["lorentz_E0_eps1e-2"] = float(si.neg_im_pole_sum_np(E, W, B, np.array([3.0]), 1e-2)[0])
            per_B.append(r)
        row["by_B"] = per_B
        bext_rows.append(row)
        print(f"B_ext={Bx} n={len(E)} done {time.time() - t0:.1f}s", flush=True)
    out["full_rule_Bext"] = bext_rows
    # power-law exponents in B_ext (B = 6): Re Sigma(E0), sum_Q |V|^2, S2(E0), Lorentz tail
    Bx = np.array(BEXT_LIST)
    def fit(key):
        y = np.array([abs(r["by_B"][0][key]) for r in bext_rows])
        sl = np.polyfit(np.log(Bx[2:]), np.log(y[2:]), 1)[0]
        return float(sl)
    out["full_rule_Bext_exponents_B6"] = {
        "re_sigma_E0": fit("re_sigma_E0"), "sum_Q_V2": fit("sum_Q_V2"),
        "S2_E0": fit("S2_E0"), "lorentz_E0_eps1e-2": fit("lorentz_E0_eps1e-2")}
    # above-budget density for the largest B_ext (B = 6): B_ext-stability of the box density
    mC_small = model.build_C(32, 60, str(G0), "full")
    mC_big = model.build_C(32, 120, str(G0), "full")
    grid = np.round(np.arange(6.0, 54.0 + 1e-9, 0.01), 10)
    d_small = si.kernel_density(mC_small["E"], mC_small["V2"], 6.0, grid, 0.1, "box")
    d_big = si.kernel_density(mC_big["E"], mC_big["V2"], 6.0, grid, 0.1, "box")
    out["box_density_Bext_stability"] = {"grid": [6.0, 54.0], "w": 0.1,
                                         "max_abs_diff_Bext60_vs_120": float(np.max(np.abs(d_small - d_big)))}
    out["full_rule_above_budget_B6_Bext120"] = above_budget_density(mC_big, 6.0, 60.0)
    # ---------------- N -> infinity at B_ext = 60 --------------------------------
    n_rows = []
    for N in N_LIST + [256]:
        mC = model.build_C(N, 60, str(G0), "full")
        E, W = mC["E"], mC["V2"]
        mask = E[1:] > 6.0 + 1e-12
        edge = float(E[1:][mask].min())
        below = PORT_NU[PORT_NU < edge - 0.1]
        n_rows.append({"N": N, "n_ext": len(E), "re_sigma_E0_B6": float(np.sum(W[1:][mask] / (3.0 - E[1:][mask]))),
                       "support_edge_B6": edge,
                       "box_max_below_edge_minus_w_B6_w0.1": float(si.kernel_density(E, W, 6.0, below, 0.1, "box").max()),
                       "box_max_port_grid_incl_above_edge_B6_w0.1": float(si.kernel_density(E, W, 6.0, PORT_NU, 0.1, "box").max())})
    ref = n_rows[-1]["re_sigma_E0_B6"]
    for r in n_rows:
        r["rel_diff_vs_N256"] = abs(r["re_sigma_E0_B6"] - ref) / abs(ref)
    out["full_rule_N"] = n_rows
    # ---------------- g scaling ---------------------------------------------------
    g_rows = []
    for g in G_LIST:
        mC = model.build_C(32, 26, str(g), "paper")
        E, W = mC["E"], mC["V2"]
        mask = E[1:] > 6.0 + 1e-12
        edge = float(E[1:][mask].min())
        below = PORT_NU[PORT_NU < edge - 0.1]
        g_rows.append({"g": g, "re_sigma_E0_B6": float(np.sum(W[1:][mask] / (3.0 - E[1:][mask]))),
                       "support_edge_B6": edge,
                       "box_max_below_edge_minus_w_B6_w0.1": float(si.kernel_density(E, W, 6.0, below, 0.1, "box").max()),
                       "box_max_port_grid_incl_above_edge_B6_w0.1": float(si.kernel_density(E, W, 6.0, PORT_NU, 0.1, "box").max()),
                       "lorentz_port_max_B6_eps1e-8": float(si.neg_im_pole_sum_np(E, W, 6.0, PORT_NU[PORT_NU < 6.0], 1e-8).max())})
    out["g_scan"] = g_rows
    out["runtime_s"] = time.time() - t0
    with open(os.path.join(HERE, "data", "dissipative_density.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    return out


if __name__ == "__main__":
    res = main()
    pr = res["paper_rule"]["by_B"]
    for r in pr:
        print(r["B"], r["support_edge"], r["n_Q"], r["port_max_negIm_below_edge_by_eps"][0],
              r["port_max_negIm_below_edge_by_eps"][-1], r["box_max_below_edge_minus_w"]["0.1"],
              r["gauss_max_below_edge_minus_5w"]["0.1"], r.get("impl_max_rel_re_A_C"))
    print(res["full_rule_Bext_exponents_B6"])
    print("runtime", res["runtime_s"])
