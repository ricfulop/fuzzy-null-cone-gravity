"""G2a calibration: flat LCDM, BAO-only, on the DESI DR2 13-point Gaussian (E-BAO gate).

Free parameters are (Omega_m, P = h r_d), with Omega_r at h_fid (amendment A05). The MAP is
the best of the Nelder-Mead starts frozen in design_gate.json. The Hessian of chi2 is taken by
central differences, and Cov = 2 H^-1. verdict.g2a_checks grades the stored numbers against
the frozen G2a rules and the A06 solver checks. Running this file rewrites calibration_status.json.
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


def _objective(rows, data, cov_inv, orr, omega_m_box):
    lo, hi = omega_m_box

    def objective(x):
        om, p = float(x[0]), float(x[1])
        if not (lo <= om <= hi) or not (p > 0.0):
            return 1.0e30  # outside the frozen nuisance box, so never the MAP
        return bm.chi2(bm.bao_vector(rows, om, p, orr), data, cov_inv)

    return objective


def _unit_steps(steps):
    return np.array([steps[0], 0.0]), np.array([0.0, steps[1]])


def _gradient(f, x, steps):
    e1, e2 = _unit_steps(steps)
    return np.array(
        [(f(x + e1) - f(x - e1)) / (2.0 * steps[0]), (f(x + e2) - f(x - e2)) / (2.0 * steps[1])]
    )


def _hessian(f, x, steps):
    e1, e2 = _unit_steps(steps)
    f0 = f(x)
    hxx = (f(x + e1) - 2.0 * f0 + f(x - e1)) / steps[0] ** 2
    hpp = (f(x + e2) - 2.0 * f0 + f(x - e2)) / steps[1] ** 2
    hxp = (f(x + e1 + e2) - f(x + e1 - e2) - f(x - e1 + e2) + f(x - e1 - e2)) / (4.0 * steps[0] * steps[1])
    return np.array([[hxx, hxp], [hxp, hpp]])


def fit_lcdm_bao_only(rows, data, cov_inv, orr, design):
    """Multi-start MAP, Hessian covariance and A06 solver quantities for one Omega_r value."""
    pre = design["calibration_targets"]["G2a"]["numerical_preconditions"]
    starts = [np.array(s, dtype=float) for s in pre["nelder_mead_starts"]]
    steps = (float(pre["hessian_steps"][0]), float(pre["hessian_steps"][1]))
    objective = _objective(rows, data, cov_inv, orr, design["nuisance"]["omega_m_box"])
    runs = []
    for x0 in starts:
        simplex = np.array([x0, x0 + np.array([0.02, 0.0]), x0 + np.array([0.0, 2.0])])
        res = minimize(
            objective,
            x0,
            method="Nelder-Mead",
            options={"initial_simplex": simplex, "xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000},
        )
        runs.append(
            {
                "start": [float(x0[0]), float(x0[1])],
                "x": [float(res.x[0]), float(res.x[1])],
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
    sigma = np.sqrt(np.diag(cov))
    grad = _gradient(objective, x_hat, steps)
    newton = -np.linalg.solve(hess, grad)
    hess_double = _hessian(objective, x_hat, (2.0 * steps[0], 2.0 * steps[1]))
    sigma_double = np.sqrt(np.diag(2.0 * np.linalg.inv(hess_double)))
    return {
        "omega_r": float(orr),
        "omega_m_map": float(x_hat[0]),
        "p_map_mpc": float(x_hat[1]),
        "chi2_min": float(best["chi2"]),
        "sigma_omega_m": float(sigma[0]),
        "sigma_p_mpc": float(sigma[1]),
        "correlation": float(cov[0, 1] / (sigma[0] * sigma[1])),
        "cov": cov.tolist(),
        "hessian": hess.tolist(),
        "gradient": grad.tolist(),
        "newton_step": newton.tolist(),
        "starts": runs,
        "steps": [steps[0], steps[1]],
        "sigma_at_double_step": sigma_double.tolist(),
    }


def build_record(design):
    rows = gate.read_mean_rows(MEAN_PATH)
    data = np.array([row[1] for row in rows], dtype=float)
    cov_inv = bm.inverse_covariance(gate.read_covariance(COV_PATH))
    nr = design["neutrino_radiation"]
    h_fid = float(design["nuisance"]["h_fid_bao_only"])

    def omega_r_at(h):
        return bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])

    fid = fit_lcdm_bao_only(rows, data, cov_inv, omega_r_at(h_fid), design)
    fid["h_fid"] = h_fid
    sensitivity = {}
    for label, orr in (("omega_r_zero", 0.0), ("h_0.60", omega_r_at(0.60)), ("h_0.75", omega_r_at(0.75))):
        var = fit_lcdm_bao_only(rows, data, cov_inv, orr, design)
        sensitivity[label] = {
            "omega_r": var["omega_r"],
            "omega_m_map": var["omega_m_map"],
            "p_map_mpc": var["p_map_mpc"],
            "sigma_omega_m": var["sigma_omega_m"],
            "sigma_p_mpc": var["sigma_p_mpc"],
            "shift_omega_m_in_fiducial_sigma": (var["omega_m_map"] - fid["omega_m_map"]) / fid["sigma_omega_m"],
            "shift_p_in_fiducial_sigma": (var["p_map_mpc"] - fid["p_map_mpc"]) / fid["sigma_p_mpc"],
        }
    checks = gate.g2a_checks(fid, design)
    return {
        "schema": gate.CALIBRATION_SCHEMA,
        "lane": "E-BAO",
        "stage": "G2a",
        "model": "flat LCDM, BAO-only, (Omega_m, P = h r_d) free, Omega_r at h_fid (A05), DESI DR2 13-point Gaussian mean and covariance",
        "inputs": {name: gate.sha256_of(HERE / name) for name in gate.G2A_INPUTS},
        "grade": "PASS" if checks["all"] else "FAIL",
        "checks": checks,
        "fit": fid,
        "sensitivity": sensitivity,
    }


def main():
    design = gate.load_json_strict(gate.DESIGN_PATH)
    g0, _ = gate.grade_g0(design)
    if g0 != "PASS":
        print("G0 is not PASS; G2a is not run")
        return 1
    record = build_record(design)
    gate.dump_json_strict(record, gate.CALIBRATION_PATH)
    fit = record["fit"]
    print(
        record["grade"],
        "Omega_m", round(fit["omega_m_map"], 6), "+/-", round(fit["sigma_omega_m"], 6),
        "| P", round(fit["p_map_mpc"], 4), "+/-", round(fit["sigma_p_mpc"], 4),
        "| corr", round(fit["correlation"], 4),
        "| chi2_min", round(fit["chi2_min"], 4),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
