"""Track 21E independent-implementation cross-check (erratum 20).

What is independent of the production path (emu21e.sim_*, emu21e.minima):
* DR3 BAO data are built in raw data space from the DESI DR2 mean and covariance files: the DR3 vector is
  d3 = f d2 + (1 - f) d_new (inverse-variance combination; d_new ~ N(m_T, f/(1-f) C2)), with symmetric matrix
  square roots from eigh, and whitened with an explicit Cholesky factor of C3 = f C2.
* Every node's nuisance profile is an SVD least-squares solve on the full rows (no QR projector, no reduced basis).
* Q and Q_Lambda come from continuous constrained minimization (SLSQP, multi-start) of the bicubic surface,
  not from the fine evaluation grid.
Shared with production (audited upstream): 17F's grid arrays and row selection (cosmo_grid.py/cosmo_like.py
layout, X17F-audited), and the truth vectors (the 17F null convention).

Checks: (1) DR3 map and conditional-variance algebra; (2) draw-by-draw mode-C and mode-U agreement of Q and
Q_Lambda; (3) at f = 1 the production kernel reproduces 17F's own DR2 Lambda-corner null quantiles and the
DR2 sup p of C4|Union3 and C4|DES-SN5YR (17F simulated with its own code).
"""
import json
import resource
import sys
import time

import emu21e as E  # thread caps first

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.linalg import cholesky, eigh, solve_triangular
from scipy.optimize import minimize

SEED = 2026120471
BAO_MEAN = E.SCRATCH / "observational_datasets_cache" / "bao" / "desi_dr2_bao_mean.txt"
BAO_COV = E.SCRATCH / "observational_datasets_cache" / "bao" / "desi_dr2_bao_cov.txt"
BAO_SHA = {"mean": "9ac154ab", "cov": "252a1432"}


def cpu_now():
    a = resource.getrusage(resource.RUSAGE_SELF)
    return a.ru_utime + a.ru_stime


def dr2_files():
    if not E.sha256(BAO_MEAN).startswith(BAO_SHA["mean"]) or not E.sha256(BAO_COV).startswith(BAO_SHA["cov"]):
        raise ValueError("DR2 BAO file hash")
    rows = [ln.split() for ln in BAO_MEAN.read_text().splitlines() if ln and not ln.startswith("#")]
    d2 = np.array([float(r[1]) for r in rows])
    c2 = np.loadtxt(BAO_COV)
    return d2, 0.5 * (c2 + c2.T)


def sym_sqrt(c):
    val, vec = eigh(c)
    return (vec * np.sqrt(val)) @ vec.T


def node_chi2_lstsq(x, jac):
    """x: (NN, R) residuals, jac: (NN, R, p). Full-row least-squares profile per node."""
    out = np.empty(E.NN)
    for k in range(E.NN):
        theta = np.linalg.lstsq(jac[k], x[k], rcond=None)[0]
        v = x[k] - jac[k] @ theta
        out[k] = v @ v
    return out


def continuous_q(nodes):
    """Q and Q_Lambda by SLSQP on the bicubic surface, multi-start from the best nodes of each region."""
    surf = RectBivariateSpline(E.W0, E.WA, nodes.reshape(len(E.W0), len(E.WA)), kx=3, ky=3, s=0)
    fun = lambda x: float(surf.ev(x[0], x[1]))
    grad = lambda x: np.array([float(surf.ev(x[0], x[1], dx=1)), float(surf.ev(x[0], x[1], dy=1))])
    bounds = [(E.W0[0], E.W0[-1]), (E.WA[0], E.WA[-1])]
    g0, ga = np.meshgrid(E.W0, E.WA, indexing="ij")
    g0, ga = g0.ravel(), ga.ravel()
    box_ok = g0 + ga <= E.WSUM_MAX + 1e-12
    np_ok = box_ok & (g0 >= -1 - 1e-12) & (g0 + ga >= -1 - 1e-12)
    cons_box = [{"type": "ineq", "fun": lambda x: E.WSUM_MAX - x[0] - x[1], "jac": lambda x: np.array([-1.0, -1.0])}]
    cons_np = cons_box + [{"type": "ineq", "fun": lambda x: x[0] + 1.0, "jac": lambda x: np.array([1.0, 0.0])},
                          {"type": "ineq", "fun": lambda x: x[0] + x[1] + 1.0, "jac": lambda x: np.array([1.0, 1.0])}]

    def best(mask, cons, extra=()):
        idx = np.where(mask)[0]
        starts = [np.array([g0[i], ga[i]]) for i in idx[np.argsort(nodes[idx])[:6]]] + [np.array(e) for e in extra]
        vals = [nodes[idx].min()]
        for s in starts:
            r = minimize(fun, s, jac=grad, bounds=bounds, constraints=cons, method="SLSQP",
                         options={"ftol": 1e-12, "maxiter": 300})
            x = r.x
            if x[0] + x[1] <= E.WSUM_MAX + 1e-7 and (cons is cons_box or (x[0] >= -1 - 1e-7 and x[0] + x[1] >= -1 - 1e-7)):
                vals.append(fun(x))
        return min(vals)

    m_np = best(np_ok, cons_np, extra=[(-1.0, 0.0), (-0.9, -0.05), (-0.8, -0.15)])
    m_box = min(best(box_ok, cons_box), m_np)
    return m_np - m_box, nodes[E.K0] - min(m_box, nodes[E.K0])


def check_map(cell, d2, c2, rT, rng, f):
    """(1) DR3 map: explicit raw-space DR3 BAO residuals equal the production u/sqrt(f) form."""
    L2 = cholesky(c2, lower=True)
    L3 = cholesky(f * c2, lower=True)
    b = cell.bao
    m_nodes = d2[None, :] + (L2 @ cell.r0[:, b].T).T            # BAO model predictions at the nodes
    mT = d2 + L2 @ rT[b]
    s_new = sym_sqrt(f / (1 - f) * c2)
    d_new = mT + s_new @ rng.standard_normal(13)
    d3 = f * d2 + (1 - f) * d_new
    explicit = solve_triangular(L3, (m_nodes - d3[None, :]).T, lower=True).T
    eps = solve_triangular(L2, (1 - f) * (d_new - mT), lower=True) / np.sqrt(f * (1 - f))
    prod = (cell.r0[:, b] - (1 - f) * rT[b][None, :]) / np.sqrt(f) - np.sqrt(1 - f) * eps[None, :]
    # conditional and marginal covariances by simulation (independent of the algebra)
    z = rng.standard_normal((13, 200_000))
    d3c = (f * d2 + (1 - f) * mT)[:, None] + (1 - f) * (s_new @ z)
    cond = np.cov(d3c)
    d2s = mT[:, None] + L2 @ rng.standard_normal((13, 200_000))
    d3m = f * d2s + (1 - f) * (mT[:, None] + s_new @ rng.standard_normal((13, 200_000)))
    marg = np.cov(d3m)
    rel = lambda a, t: float(np.max(np.abs(a - t)) / np.max(np.abs(t)))
    return {"max_abs_residual_difference": float(np.max(np.abs(explicit - prod))),
            "conditional_cov_rel_error_vs_f(1-f)C2": rel(cond, f * (1 - f) * c2),
            "marginal_cov_rel_error_vs_fC2": rel(marg, f * c2), "n_cov_draws": 200_000}, eps


def draw_by_draw(cell, rT, d2, c2, f, n, rng, mode):
    L2 = cholesky(c2, lower=True)
    L3 = cholesky(f * c2, lower=True)
    b = cell.bao
    m_nodes = d2[None, :] + (L2 @ cell.r0[:, b].T).T
    mT = d2 + L2 @ rT[b]
    jac3 = cell.jac * cell.sc[None, :, None]
    out = []
    if mode == "C":
        ker = cell.bao_kernel(rT, 1 - f, np.sqrt(1 - f))
        s_new = sym_sqrt(f / (1 - f) * c2)
    else:
        ker = cell.u_kernel(rT)
        s3 = sym_sqrt(f * c2)
    for _ in range(n):
        x = cell.r0.copy()
        if mode == "C":
            d_new = mT + s_new @ rng.standard_normal(13)
            d3 = f * d2 + (1 - f) * d_new
            x[:, b] = solve_triangular(L3, (m_nodes - d3[None, :]).T, lower=True).T
            eps = solve_triangular(L2, (1 - f) * (d_new - mT), lower=True) / np.sqrt(f * (1 - f))
            prod_nodes = E.sim_bao(ker, eps[:, None])[:, 0]
        else:
            e = rng.standard_normal(x.shape[1])
            d3 = mT + s3 @ rng.standard_normal(13)
            x = x - rT[None, :] - e[None, :]
            x[:, b] = solve_triangular(L3, (m_nodes - d3[None, :]).T, lower=True).T
            e[b] = solve_triangular(L3, d3 - mT, lower=True)          # the same draw, DR3-whitened
            prod_nodes = E.sim_u(cell, ker, cell.red(-e)[:, None])[:, 0]  # production convention: residual + e
        ind_nodes = node_chi2_lstsq(x, jac3)
        qi, qli = continuous_q(ind_nodes)
        qp, qlp, _ = E.minima(prod_nodes[:, None])
        qg, qlg, _ = E.minima(ind_nodes[:, None])
        out.append([qi, qli, float(qp[0]), float(qlp[0]), float(qg[0]), float(qlg[0]),
                    float(np.ptp((ind_nodes - ind_nodes[E.K0]) - (prod_nodes - prod_nodes[E.K0])))])
    a = np.array(out)
    return {"n": n, "mode": mode,
            "max_abs_node_chi2_difference_after_common_offset": float(a[:, 6].max()),
            "Q_fine_grid_independent_minus_production_max_abs": float(np.max(np.abs(a[:, 4] - a[:, 2]))),
            "Q_Lambda_fine_grid_independent_minus_production_max_abs": float(np.max(np.abs(a[:, 5] - a[:, 3]))),
            "Q_continuous_minus_production": {"max_abs": float(np.max(np.abs(a[:, 0] - a[:, 2]))),
                                              "mean": float(np.mean(a[:, 0] - a[:, 2])),
                                              "max": float(np.max(a[:, 0] - a[:, 2])),
                                              "min": float(np.min(a[:, 0] - a[:, 2]))},
            "Q_Lambda_continuous_minus_production": {"max_abs": float(np.max(np.abs(a[:, 1] - a[:, 3]))),
                                                     "mean": float(np.mean(a[:, 1] - a[:, 3]))},
            "Q_production_median": float(np.median(a[:, 2])), "Q_continuous_median": float(np.median(a[:, 0]))}


def dr2_reproduction(combo, sn, n, rng):
    """(3) f = 1: production mode-U kernel vs 17F's own Lambda-corner null and DR2 sup p."""
    c17 = json.loads((E.T17F / "cosmo_calibration_results.json").read_text())[f"{combo}|{sn}"]
    cell = E.Cell(combo, sn, f=1.0)
    names = dict(E.NULLS)
    rts = {k: cell.truth(v) for k, v in names.items()}
    cell.reduced(list(rts.values()))
    ker = cell.u_kernel(rts["Lambda_corner"])
    qs = np.empty(n)
    for s0 in range(0, n, E.CHUNK):
        m = min(E.CHUNK, n - s0)
        q, _, _ = E.minima(E.sim_u(cell, ker, rng.standard_normal((cell.m, m))))
        qs[s0:s0 + m] = q
    nulls17 = c17["nulls"]
    if isinstance(nulls17, str):
        raise ValueError("unexpected 17F nulls format")
    ref = nulls17["Lambda_corner"]
    k = int(np.sum(qs >= c17["Q_emulator"]))
    return {"cell": f"{combo}|{sn}", "n": n,
            "Q_quantiles_90_95_99_999_21e": [float(np.quantile(qs, p)) for p in (0.9, 0.95, 0.99, 0.999)],
            "Q_quantiles_90_95_99_999_17f": ref["Q_quantiles_90_95_99_999"],
            "Q_median_21e": float(np.median(qs)), "Q_median_17f": ref["Q_median"],
            "frac_Q_zero_21e": float(np.mean(qs <= 1e-12)), "frac_Q_zero_17f": ref.get("frac_Q_zero"),
            "p_at_Q_obs_21e": (k + 1) / (n + 1), "p_at_Q_obs_17f_sup": c17["sup_p"]["p"],
            "p95_17f": c17["sup_p"]["p95"]}


def main():
    t0, c0 = time.time(), cpu_now()
    rng = np.random.default_rng(SEED)
    d2, c2 = dr2_files()
    f = 0.6
    out = {"settings": {"seed": SEED, "f": f, "bao_mean_sha256": E.sha256(BAO_MEAN), "bao_cov_sha256": E.sha256(BAO_COV)}}
    tr = {"T_Union3": tuple(E.fits17f()["C4|Union3|AL_free=True"]["CPL"]["w0_wa"]), "N_Lambda": (-1.0, 0.0)}
    cell = E.Cell("C4", "Union3", f=f)
    rts = {k: cell.truth(v) for k, v in tr.items()}
    out["map_check"], _ = check_map(cell, d2, c2, rts["T_Union3"], rng, f)
    print("map", out["map_check"], flush=True)
    cell.reduced(list(rts.values()))
    out["draw_by_draw"] = {}
    for combo, sn in (("C4", "Union3"), ("C4", "DES-SN5YR")):
        cell = E.Cell(combo, sn, f=f)
        rts = {k: cell.truth(v) for k, v in tr.items()}
        cell.reduced(list(rts.values()))
        for name in tr:
            for mode, n in (("C", 150), ("U", 60)):
                r = draw_by_draw(cell, rts[name], d2, c2, f, n, rng, mode)
                out["draw_by_draw"][f"{combo}|{sn}|{name}|{mode}"] = r
                print(combo, sn, name, mode, r["max_abs_node_chi2_difference_after_common_offset"],
                      r["Q_continuous_minus_production"], flush=True)
                E.save("crosscheck_results.json", out)
    out["dr2_reproduction"] = [dr2_reproduction("C4", "Union3", 200_000, rng),
                               dr2_reproduction("C4", "DES-SN5YR", 200_000, rng)]
    print(out["dr2_reproduction"], flush=True)
    out["cpu_s"] = cpu_now() - c0
    out["wall_s"] = time.time() - t0
    E.save("crosscheck_results.json", out)
    sys.path.insert(0, str(E.HERE))
    import power21e
    power21e.ledger("crosscheck", out["cpu_s"], out["wall_s"])


if __name__ == "__main__":
    main()
