"""G2c calibration: flat w0waCDM, BAO-only, on the DESI DR2 13-point Gaussian (E-BAO gate).

The free parameters are (Omega_m, P = h r_d, w0, wa), with Omega_r at h_fid (amendment A05), the prior box of
design_gate.json (model.prior_box) and w0 + wa < 0. The MAP is the best of the four Nelder-Mead starts frozen in the design
(A08). The Hessian of chi2 is taken by central differences. The record follows A15 to A19: H is serialized exactly with
Decimal.from_float, Cov = 2 H^-1 is computed exactly and rounded once per entry at p digits, and sigma and rho are Decimal
values at p digits. The Newton step is -H^-1 times the binary64 gradient, computed exactly from the stored H and then
rounded once to binary64. verdict.g2c_checks grades the stored numbers, and verdict.grade_g2c reads the record. Running
this file rewrites calibration_g2c_status.json, locally and at no cost.
The field correlation_omega_m_p is the p-digit quotient of the stored sigmas (A16 (c)): one correctly rounded
division of Cov_12 by the product of the two stored sigmas. It is not the correctly rounded correlation of Cov,
c_12 / sqrt(c_11 c_22), and the two can differ in the last digit. For Cov = [[2, 1], [1, 3]] at p = 40 the quotient
ends in ...986609, and the correctly rounded value ends in ...986610.
"""

import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bao_model as bm  # noqa: E402
import verdict as gate  # noqa: E402

MEAN_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
COV_PATH = HERE / "data" / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
N_PARAMETERS = 4
OUTSIDE = 1.0e30  # the A08 objective outside its region, so never the MAP


def _objective(rows, data, cov_inv, orr, design):
    om_lo, om_hi = design["nuisance"]["omega_m_box"]
    w0_lo, w0_hi = design["model"]["prior_box"]["w0"]
    wa_lo, wa_hi = design["model"]["prior_box"]["wa"]

    def objective(x):
        om, p, w0, wa = float(x[0]), float(x[1]), float(x[2]), float(x[3])
        inside = om_lo <= om <= om_hi and p > 0.0 and w0_lo <= w0 <= w0_hi and wa_lo <= wa <= wa_hi and w0 + wa < 0.0
        if not inside:
            return OUTSIDE
        return bm.chi2(bm.bao_vector(rows, om, p, orr, w0, wa), data, cov_inv)

    return objective


def _unit(index, step):
    e = np.zeros(N_PARAMETERS)
    e[index] = step
    return e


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


def fit_wcdm_bao_only(rows, data, cov_inv, orr, design):
    """Multi-start MAP, and the A15 to A17 quantities of the G2c record: the exact decimal H, Cov, sigma and rho, and the
    solver quantities of A08. Returns the fit and the recorded, ungraded diagnostics."""
    pre = design["calibration_targets"]["G2c"]["numerical_preconditions"]
    starts = [np.array(s, dtype=float) for s in pre["nelder_mead_starts"]]
    simplex_steps = [float(s) for s in pre["nelder_mead_simplex_steps"]]
    steps = [float(s) for s in pre["hessian_steps"]]
    objective = _objective(rows, data, cov_inv, orr, design)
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
    h_text = [[str(Decimal.from_float(float(v))) for v in row] for row in hess]
    h_exact = [[Fraction(Decimal(text)) for text in row] for row in h_text]
    factor = gate._exact_ldl(h_exact)
    if factor is None or not gate._exact_symmetric(h_exact) or not np.all(np.linalg.eigvalsh(hess) > 0.0):
        raise RuntimeError("G2c Hessian is not exactly symmetric and positive definite at the MAP")
    p, k, inverse = gate.g2c_precision(h_exact, factor)
    cov_text = [
        [str(gate.round_fraction(2 * inverse[i][j], p)) for j in range(N_PARAMETERS)] for i in range(N_PARAMETERS)
    ]
    sigma_text = [str(gate.decimal_sqrt(cov_text[i][i], p)) for i in range(N_PARAMETERS)]
    rho = Fraction(Decimal(cov_text[0][1])) / (Fraction(Decimal(sigma_text[0])) * Fraction(Decimal(sigma_text[1])))
    rho_text = str(gate.round_fraction(rho, p))
    grad = _gradient(objective, x_hat, steps)
    grad_exact = [Fraction(float(v)) for v in grad]
    newton = [
        float(-sum((inverse[i][j] * grad_exact[j] for j in range(N_PARAMETERS)), Fraction(0)))
        for i in range(N_PARAMETERS)
    ]
    hess_double = _hessian(objective, x_hat, [2.0 * s for s in steps])
    sigma_double = np.sqrt(np.diag(2.0 * np.linalg.inv(hess_double)))
    diagnostics = gate.g2c_diagnostics(h_exact, k, p, inverse, np.linalg.eigvalsh(hess))
    fit = {
        "omega_m_map": float(x_hat[0]),
        "p_map_mpc": float(x_hat[1]),
        "w0_map": float(x_hat[2]),
        "wa_map": float(x_hat[3]),
        "chi2_min": float(best["chi2"]),
        "p_digits": p,
        "hessian": h_text,
        "cov": cov_text,
        "sigma": sigma_text,
        "correlation_omega_m_p": rho_text,
        "gradient": [float(v) for v in grad],
        "newton_step": newton,
        "starts": runs,
        "steps": steps,
        "simplex_steps": simplex_steps,
        "sigma_at_double_step": [float(v) for v in sigma_double],
    }
    return fit, diagnostics


def build_record(design):
    rows = gate.read_mean_rows(MEAN_PATH)
    data = np.array([row[1] for row in rows], dtype=float)
    cov_inv = bm.inverse_covariance(gate.read_covariance(COV_PATH))
    nr = design["neutrino_radiation"]
    h_fid = float(design["nuisance"]["h_fid_bao_only"])
    orr = float(bm.omega_r(h_fid, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"]))
    fit, diagnostics = fit_wcdm_bao_only(rows, data, cov_inv, orr, design)
    fit["h_fid"] = h_fid
    fit["omega_r"] = orr
    chi2_g2a = float(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]["chi2_min"])
    checks = gate.g2c_checks(fit, design, chi2_g2a)
    return {
        "schema": gate.CALIBRATION_G2C_SCHEMA,
        "lane": "E-BAO",
        "stage": "G2c",
        "model": (
            "flat w0waCDM, BAO-only: (Omega_m, P = h r_d, w0, wa) free within the prior box of model.prior_box and w0 + wa < 0, "
            "Omega_r at h_fid (A05), DESI DR2 13-point Gaussian mean and covariance"
        ),
        "inputs": {name: gate.sha256_of(HERE / name) for name in gate.G2C_INPUTS},
        "grade": "PASS" if checks["all"] else "FAIL",
        "checks": checks,
        "fit": fit,
        "diagnostics": diagnostics,
    }


def main():
    design = gate.load_json_strict(gate.DESIGN_PATH)
    g0, _ = gate.grade_g0(design)
    if g0 != "PASS":
        print("G0 is not PASS; G2c is not run")
        return 1
    g2a, _ = gate.grade_g2a(design)
    if g2a != "PASS":
        print("G2a is not PASS; G2c is not run")
        return 1
    record = build_record(design)
    gate.dump_json_strict(record, gate.CALIBRATION_G2C_PATH)
    fit = record["fit"]
    chi2_g2a = float(gate.load_json_strict(gate.CALIBRATION_PATH)["fit"]["chi2_min"])
    print(
        record["grade"],
        "| Omega_m", round(fit["omega_m_map"], 6), "| P", round(fit["p_map_mpc"], 4),
        "| w0", round(fit["w0_map"], 6), "| wa", round(fit["wa_map"], 6),
        "| chi2_min", round(fit["chi2_min"], 4),
        "| delta chi2 vs G2a", round(chi2_g2a - fit["chi2_min"], 4),
        "| p", fit["p_digits"],
    )
    failing = [name for name, ok in record["checks"].items() if name != "all" and ok is not True]
    if failing:
        print("failing checks:", ", ".join(failing))
    return 0


if __name__ == "__main__":
    sys.exit(main())
