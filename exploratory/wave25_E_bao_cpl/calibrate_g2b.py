"""G2b calibration: flat LCDM with the BBN prior, on the DESI DR2 13-point Gaussian (E-BAO gate).

Free parameters are (Omega_m, h, omega_b). The chi2 is the 13-point BAO chi2 with h r_d = h rd_fit(omega_b,
Omega_m h^2 - omega_nu, N_eff) at r_d bracket factor 1.00, Omega_r = omega_gamma_h2 (1 + 0.2271 N_eff) / h^2 at the
sampled h (amendment A07), plus the BBN term on omega_b. The MAP is the best of the Nelder-Mead starts frozen in
design_gate.json. The Hessian of chi2 is taken by central differences, and Cov = 2 H^-1. verdict.g2b_checks grades
the stored numbers against the frozen G2b rule and the A07 solver checks. Running this file rewrites
calibration_g2b_status.json.
"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bao_model as bm  # noqa: E402
import verdict as gate  # noqa: E402

MEAN_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
COV_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
N_PARAMETERS = 3  # (Omega_m, h, omega_b)
OUTSIDE = 1.0e30  # value returned outside the frozen box, so that such a point is never the MAP


def _objective(rows, data, cov_inv, design):
    """BAO chi2 on the 13 DR2 points plus the BBN term, at (Omega_m, h, omega_b)."""
    nr = design["neutrino_radiation"]
    rd_fit = design["rd_fit"]
    prior = design["prior_bbn"]
    (om_lo, om_hi), (h_lo, h_hi) = design["nuisance"]["omega_m_box"], design["nuisance"]["h_box"]
    omega_nu = nr["sigma_m_nu_ev"] / nr["omega_nu_per_ev"]

    def objective(x):
        om, h, omega_b = float(x[0]), float(x[1]), float(x[2])
        if not (om_lo <= om <= om_hi and h_lo <= h <= h_hi) or not (omega_b > 0.0):
            return OUTSIDE
        omega_bc = om * h * h - omega_nu
        if not (omega_bc > 0.0):
            return OUTSIDE
        r_d = gate.rd_fit_mpc(omega_b, omega_bc, nr["n_eff"], rd_fit)
        orr = bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])
        model = bm.bao_vector(rows, om, h * r_d, orr)
        pull = (omega_b - prior["omega_b_mean"]) / prior["omega_b_sd"]
        return bm.chi2(model, data, cov_inv) + pull * pull

    return objective


def _unit(index, step):
    vector = np.zeros(N_PARAMETERS)
    vector[index] = step
    return vector


def _gradient(f, x, steps):
    grad = np.empty(N_PARAMETERS)
    for i in range(N_PARAMETERS):
        e = _unit(i, steps[i])
        grad[i] = (f(x + e) - f(x - e)) / (2.0 * steps[i])
    return grad


def _hessian(f, x, steps):
    f0 = f(x)
    hess = np.empty((N_PARAMETERS, N_PARAMETERS))
    for i in range(N_PARAMETERS):
        e = _unit(i, steps[i])
        hess[i, i] = (f(x + e) - 2.0 * f0 + f(x - e)) / steps[i] ** 2
    for i in range(N_PARAMETERS):
        for j in range(i + 1, N_PARAMETERS):
            ei, ej = _unit(i, steps[i]), _unit(j, steps[j])
            value = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4.0 * steps[i] * steps[j])
            hess[i, j] = value
            hess[j, i] = value
    return hess


def fit_lcdm_bbn(rows, data, cov_inv, design):
    """Multi-start MAP, Hessian covariance and A07 solver quantities for flat LCDM with the BBN prior."""
    pre = design["calibration_targets"]["G2b"]["numerical_preconditions"]
    starts = [np.array(s, dtype=float) for s in pre["nelder_mead_starts"]]
    simplex_steps = [float(s) for s in pre["nelder_mead_simplex_steps"]]
    steps = [float(s) for s in pre["hessian_steps"]]
    objective = _objective(rows, data, cov_inv, design)
    runs = []
    for x0 in starts:
        simplex = np.array([x0] + [x0 + _unit(i, simplex_steps[i]) for i in range(N_PARAMETERS)])
        res = minimize(
            objective,
            x0,
            method="Nelder-Mead",
            options={"initial_simplex": simplex, "xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000},
        )
        runs.append(
            {
                "start": [float(v) for v in x0],
                "x": [float(v) for v in res.x],
                "chi2": float(res.fun),
                "success": bool(res.success),
            }
        )
    best = min(runs, key=lambda run: run["chi2"])
    x_hat = np.array(best["x"], dtype=float)
    hess = _hessian(objective, x_hat, steps)
    if not np.all(np.linalg.eigvalsh(hess) > 0.0):
        raise RuntimeError("Hessian of chi2 is not positive definite at the MAP")
    cov = 2.0 * np.linalg.inv(hess)
    cov = 0.5 * (cov + cov.T)  # exactly symmetric; equal to 2 H^-1 to rounding
    sigma = np.sqrt(np.diag(cov))
    grad = _gradient(objective, x_hat, steps)
    newton = -np.linalg.solve(hess, grad)
    hess_double = _hessian(objective, x_hat, [2.0 * s for s in steps])
    sigma_double = np.sqrt(np.diag(2.0 * np.linalg.inv(hess_double)))
    return {
        "omega_m_map": float(x_hat[0]),
        "h_map": float(x_hat[1]),
        "omega_b_map": float(x_hat[2]),
        "chi2_min": float(best["chi2"]),
        "sigma_omega_m": float(sigma[0]),
        "sigma_h": float(sigma[1]),
        "sigma_omega_b": float(sigma[2]),
        "cov": cov.tolist(),
        "hessian": hess.tolist(),
        "gradient": grad.tolist(),
        "newton_step": newton.tolist(),
        "starts": runs,
        "steps": steps,
        "simplex_steps": simplex_steps,
        "sigma_at_double_step": sigma_double.tolist(),
    }


def build_record(design):
    rows = gate.read_mean_rows(MEAN_PATH)
    data = np.array([row[1] for row in rows], dtype=float)
    cov_inv = bm.inverse_covariance(gate.read_covariance(COV_PATH))
    fit = fit_lcdm_bbn(rows, data, cov_inv, design)
    checks = gate.g2b_checks(fit, design)
    return {
        "schema": gate.CALIBRATION_G2B_SCHEMA,
        "lane": "E-BAO",
        "stage": "G2b",
        "model": "flat LCDM with the BBN prior: (Omega_m, h, omega_b) free, h r_d = h rd_fit(omega_b, Omega_m h^2 - omega_nu, N_eff) at bracket factor 1.00, Omega_r at the sampled h (A07), BBN term on omega_b, DESI DR2 13-point Gaussian mean and covariance",
        "inputs": {name: gate.sha256_of(HERE / name) for name in gate.G2B_INPUTS},
        "grade": "PASS" if checks["all"] else "FAIL",
        "checks": checks,
        "fit": fit,
    }


def main():
    design = gate.load_json_strict(gate.DESIGN_PATH)
    g0, _ = gate.grade_g0(design)
    if g0 != "PASS":
        print("G0 is not PASS; G2b is not run")
        return 1
    record = build_record(design)
    gate.dump_json_strict(record, gate.CALIBRATION_G2B_PATH)
    fit = record["fit"]
    print(
        record["grade"],
        "| Omega_m", round(fit["omega_m_map"], 6), "+/-", round(fit["sigma_omega_m"], 6),
        "| H0", round(100.0 * fit["h_map"], 4), "+/-", round(100.0 * fit["sigma_h"], 4),
        "| omega_b", round(fit["omega_b_map"], 7), "+/-", round(fit["sigma_omega_b"], 7),
        "| chi2_min", round(fit["chi2_min"], 4),
    )
    failing = [name for name, ok in record["checks"].items() if name != "all" and ok is not True]
    if failing:
        print("failing checks:", ", ".join(failing))
    return 0


if __name__ == "__main__":
    sys.exit(main())
