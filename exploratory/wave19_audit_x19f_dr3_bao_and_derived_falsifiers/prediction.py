"""Audit X19F task 2: independent Planck-only D_M/r_d prediction at z = 0.934 and its error.

Three routes, none reusing Track 19F code:
  (i)  chain path   - official Planck 2018 TT,TE,EE+lowE+lensing MCMC samples (25,225 rows, 4 chains):
                      own D_M integrator on each sample's H0, Omega_m, omega_nu, divided by the chain's r_drag.
                      Non-linear, all parameter correlations, no Jacobian.
  (ii) analytic path - own theta_MC -> H0 inversion, Aubourg et al. r_d fit, own distances; finite-difference
                      Jacobian; full 3x3 chain covariance.
  (iii) CAMB path    - camb_path.py (fresh code) -> prediction_camb.json (read here).
Also decomposes the 17F -> 19F error change (0.10697 -> 0.11520). Writes prediction_independent.json.
"""
import json
import sys
from math import sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import bao_core as bc  # noqa: E402

PARAMS = ("ombh2", "omch2", "theta100")
TABLE2_ROUNDED_SIGMA = (0.00015, 0.0012, 0.00031)  # what 17F used (Planck 2018 Table 2, rounded)
X17F_SIGMA = 0.1069703362699396  # 17F bao_frozen_prediction.json sigma_pred DM_over_rd
X19F_SIGMA = 0.1152004533  # 19F dr3_preregistration.json references.LCDM.sigma_planck (rounded)
X19F_CENTER = 21.99839503170221


def chain_path():
    ch = bc.load_chain()
    w = ch["weight"]
    out = {"n_rows": int(len(w)), "n_chains": int(len(set(ch["chain"].tolist()))), "nnu": 3.046}
    validation = {}
    for z, key in ((0.51, "DM051"), (0.61, "DM061"), (2.33, "DM233")):
        rel = bc.chain_dm_over_rd(ch, z=z) / ch[key] - 1.0
        validation[key] = {"weighted_mean_rel": float(np.average(rel, weights=w)),
                           "max_abs_rel": float(np.abs(rel).max())}
    ratio = bc.chain_dm_over_rd(ch) / ch["rdrag"]
    mean, sd = bc.weighted_stats(ratio, w)
    per_chain = {}
    for c in sorted(set(ch["chain"].tolist())):
        m = ch["chain"] == c
        per_chain[str(int(c))] = list(bc.weighted_stats(ratio[m], w[m]))
    # linear-Gaussian projection from the chain's own sample covariance, as a non-linearity check
    X = np.column_stack([ch["omegabh2"], ch["omegach2"], ch["theta"]])
    xm = np.average(X, axis=0, weights=w)
    C = np.cov((X - xm).T, aweights=w, bias=True)
    beta = np.linalg.solve(C, np.cov(np.column_stack([X, ratio]).T, aweights=w, bias=True)[:3, 3])
    resid = ratio - mean - (X - xm) @ beta
    out.update({
        "DM_over_rd_mean": mean, "DM_over_rd_sd": sd, "per_chain_mean_sd": per_chain,
        "linear_regression_sd": float(sqrt(beta @ C @ beta)),
        "nonlinear_residual_sd": float(sqrt(np.average(resid**2, weights=w))),
        "validation_vs_chain_CAMB_distances": validation,
        "parameter_means": dict(zip(PARAMS, xm.tolist())),
        "parameter_sd": dict(zip(PARAMS, np.sqrt(np.diag(C)).tolist())),
    })
    rng = np.random.default_rng(20261203)
    idx = rng.choice(len(w), 24, replace=False)
    th, rs = [], []
    for k in idx:
        bg = bc.Background(ch["H0"][k], ch["omegabh2"][k], ch["omegach2"][k], ch["omeganuh2"][k], 3.046)
        th.append(bg.theta_mc() * 100.0 - ch["theta"][k])
        rs.append(bg.sound_horizon_to(ch["zdrag"][k]) / ch["rdrag"][k] - 1.0)
    out["theta_mc_validation_100theta"] = {"mean": float(np.mean(th)), "max_abs": float(np.max(np.abs(th)))}
    out["sound_horizon_validation_rel"] = {"mean": float(np.mean(rs)), "max_abs": float(np.max(np.abs(rs)))}
    return out


def analytic_path(z, kind, i, cov, omnuh2):
    center = dict(bc.PLANCK_TABLE2_MEANS)
    base = bc.analytic_point(center, z, kind, omnuh2=omnuh2)
    sig = np.sqrt(np.diag(cov))
    jac = {}
    for step in (0.1, 0.2):
        cols = []
        for name, s in zip(PARAMS, sig):
            vp = bc.analytic_point({**center, name: center[name] + step * s}, z, kind, omnuh2=omnuh2)["vector"]
            vm = bc.analytic_point({**center, name: center[name] - step * s}, z, kind, omnuh2=omnuh2)["vector"]
            cols.append((vp - vm) / (2 * step * s))
        jac[step] = np.column_stack(cols)
    jr = (4 * jac[0.1] - jac[0.2]) / 3
    return {"H0": base["H0"], "rd_aubourg": base["rd"], "vector": base["vector"].tolist(),
            "DM_over_rd": float(base["vector"][i]), "target_gradient": jr[i].tolist(),
            "target_sigma_full_cov": float(sqrt(jr[i] @ cov @ jr[i])),
            "target_sigma_step_0p1": float(sqrt(jac[0.1][i] @ cov @ jac[0.1][i]))}


def decomposition(grad, cov):
    grad = np.asarray(grad)
    s_chain = np.sqrt(np.diag(cov))
    s_tab = np.array(TABLE2_ROUNDED_SIGMA)
    var_full = float(grad @ cov @ grad)
    terms = {}
    for a in range(3):
        for b in range(a, 3):
            k = PARAMS[a] if a == b else f"{PARAMS[a]}x{PARAMS[b]}"
            terms[k] = float((1 if a == b else 2) * grad[a] * grad[b] * cov[a, b])
    corr = cov / np.outer(s_chain, s_chain)
    return {
        "sigma_17F_rounded_table_diagonal": float(sqrt(np.sum(grad**2 * s_tab**2))),
        "sigma_chain_marginal_diagonal": float(sqrt(np.sum(grad**2 * s_chain**2))),
        "sigma_full_covariance": float(sqrt(var_full)),
        "variance_terms": terms,
        "correlations": {"ombh2xomch2": float(corr[0, 1]), "ombh2xtheta100": float(corr[0, 2]),
                         "omch2xtheta100": float(corr[1, 2])},
        "step1_unrounding_change": float(sqrt(np.sum(grad**2 * s_chain**2)) - sqrt(np.sum(grad**2 * s_tab**2))),
        "step2_correlation_change": float(sqrt(var_full) - sqrt(np.sum(grad**2 * s_chain**2))),
    }


def main():
    z, y2, kind, c2 = bc.load_dr2()
    i = bc.target_index(z, kind)
    cov = bc.planck_covmat()
    camb = json.loads((ROOT / "prediction_camb.json").read_text())
    omnuh2 = camb["lcdm_planck"]["omnuh2"]
    chain = chain_path()
    analytic = analytic_path(z, kind, i, cov, omnuh2)
    camb_grad = np.array(camb["lcdm_planck"]["jacobian_richardson"])[i]
    cpl_analytic = {}
    for sn, pt in camb["cpl_c4"].items():
        sl = pt["slow"]
        ap = bc.analytic_point({"ombh2": sl["ombh2"], "omch2": sl["omch2"], "theta100": sl["theta100"],
                                "w0": pt["w0_wa"][0], "wa": pt["w0_wa"][1]}, z, kind, omnuh2=omnuh2)
        cpl_analytic[sn] = {"DM_over_rd": float(ap["vector"][i]), "H0": ap["H0"], "rd_aubourg": ap["rd"],
                            "camb_DM_over_rd": pt["vector"][i],
                            "rel_diff_analytic_vs_camb": float(ap["vector"][i] / pt["vector"][i] - 1.0)}
    mu_camb = camb["lcdm_planck"]["vector"][i]
    sig_camb = camb["lcdm_planck"]["target_sigma_full_cov"]
    out = {
        "schema": "x19f_prediction_v1",
        "target": {"tracer": "LRG3+ELG1", "z_range": [0.8, 1.1], "z_eff": 0.934, "dr2_row": i},
        "planck_covariance_params": list(PARAMS),
        "chain_path": chain,
        "analytic_path": analytic,
        "camb_path": {"DM_over_rd": mu_camb, "sigma_richardson": sig_camb,
                      "sigma_by_step": camb["lcdm_planck"]["target_sigma_by_step"],
                      "H0": camb["lcdm_planck"]["H0"], "rdrag": camb["lcdm_planck"]["rdrag"]},
        "decomposition_camb_gradient": decomposition(camb_grad, cov),
        "decomposition_analytic_gradient": decomposition(analytic["target_gradient"], cov),
        "x17f_sigma": X17F_SIGMA,
        "x19f": {"DM_over_rd": X19F_CENTER, "sigma": X19F_SIGMA},
        "agreement": {
            "center_camb_minus_19F": mu_camb - X19F_CENTER,
            "sigma_camb_rel_19F": sig_camb / X19F_SIGMA - 1.0,
            "sigma_chain_rel_19F": chain["DM_over_rd_sd"] / X19F_SIGMA - 1.0,
            "sigma_analytic_rel_19F": analytic["target_sigma_full_cov"] / X19F_SIGMA - 1.0,
            "center_analytic_rel_camb": analytic["DM_over_rd"] / mu_camb - 1.0,
            "chain_mean_minus_camb_center_in_sigma": (chain["DM_over_rd_mean"] - mu_camb) / sig_camb,
        },
        "dr2": {"DM_over_rd": float(y2[i]), "sigma_likelihood": float(sqrt(c2[i, i])),
                "sigma_table4_v3": 0.152, "DM_over_rd_table4_v3": 21.576,
                "residual_sigma_likelihood": float((y2[i] - mu_camb) / sqrt(c2[i, i] + sig_camb**2)),
                "residual_sigma_table4": float((21.576 - mu_camb) / sqrt(0.152**2 + sig_camb**2))},
        "cpl_c4": cpl_analytic,
    }
    (ROOT / "prediction_independent.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("agreement", "dr2")}, indent=1))
    print("chain", chain["DM_over_rd_mean"], chain["DM_over_rd_sd"], "lin", chain["linear_regression_sd"],
          "nl", chain["nonlinear_residual_sd"])
    print("analytic", analytic["DM_over_rd"], analytic["target_sigma_full_cov"], analytic["H0"])
    print(json.dumps(out["decomposition_camb_gradient"], indent=1))
    print(json.dumps(cpl_analytic, indent=1))


if __name__ == "__main__":
    main()
