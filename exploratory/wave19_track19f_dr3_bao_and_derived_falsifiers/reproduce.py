"""Computes the frozen forecasts from Planck, DESI DR2 and the Wave 17 C4 points."""
import hashlib
import json
from math import erfc, exp, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import camb
import numpy as np

ROOT = Path(__file__).resolve().parent
C_KMS = 299792.458
DISTANCE_PARAMS = ["ombh2", "omch2", "theta100"]
PLANCK_COLS = ["omegabh2", "omegach2", "theta"]
OUTCOMES = ["NEITHER_REJECTED", "LCDM_ONLY_REJECTED", "UNION3_C4_ONLY_REJECTED", "BOTH_REJECTED"]


def load(name):
    return json.loads((ROOT / name).read_text())


def write(name, value):
    (ROOT / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def input_paths():
    paths = {}
    for name, entry in load("input_manifest.json").items():
        path = ROOT / entry["path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError(f"Hash mismatch in {name}")
        paths[name] = path
    return paths


def background(p, w):
    params = camb.CAMBparams()
    params.set_dark_energy(w=w[0], wa=w[1], dark_energy_model="ppf")
    params.set_cosmology(
        ombh2=p["ombh2"], omch2=p["omch2"], cosmomc_theta=p["theta100"] / 100,
        mnu=0.06, nnu=3.044, tau=p["tau"], theta_H0_range=[30, 120],
    )
    params.InitPower.set_params(As=exp(p["logA"]) * 1e-10, ns=p["ns"])
    return camb.get_background(params)


def distances(result, z, kind):
    rd = result.get_derived_params()["rdrag"]
    dm = result.comoving_radial_distance(z) / rd
    dh = C_KMS / (result.hubble_parameter(z) * rd)
    dv = (z * dm**2 * dh)**(1 / 3)
    return np.select([kind == "DM_over_rs", kind == "DH_over_rs", kind == "DV_over_rs"],
                     [dm, dh, dv], default=np.nan)


def linearized_anchor(anchor, covariance_file, z, kind, step=0.1):
    columns = covariance_file.read_text().splitlines()[0].removeprefix("#").split()
    ix = [columns.index(k) for k in PLANCK_COLS]
    covariance = np.loadtxt(covariance_file)[np.ix_(ix, ix)]
    # The chain column theta is 100 theta_MC (the variance confirms the convention).
    p = {**anchor["parameters"], "tau": 0.0544, "logA": 3.044, "ns": 0.9649}
    w = [-1.0, 0.0]
    result = background(p, w)
    center = distances(result, z, kind)
    deriv = []
    for key, sigma in zip(DISTANCE_PARAMS, np.sqrt(covariance.diagonal()), strict=True):
        h = sigma * step
        plus = distances(background({**p, key: p[key] + h}, w), z, kind)
        minus = distances(background({**p, key: p[key] - h}, w), z, kind)
        deriv.append((plus - minus) / (2 * h))
    return p, result, center, np.column_stack(deriv), covariance


def planck_update(mu, pred_cov, y2, c2):
    """Gaussian update conditional on all 13 entries of the known DR2 vector."""
    weights = np.linalg.solve(c2 + pred_cov, pred_cov)
    return mu + weights.T @ (y2 - mu), pred_cov - weights.T @ pred_cov


def whitened_norm(residual, covariance):
    return float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(covariance), residual)))


def conditional(point, y2, sigma2, sigma, rho):
    """New data conditional on old data in the proportional-row overlap model."""
    b = rho * sigma / sigma2
    mean = point["conditioned_latent_mean"] * (1 - b) + b * y2
    variance = sigma**2 * (1 - rho**2) + (1 - b)**2 * point["conditioned_latent_variance"]
    return mean, sqrt(variance)


def acceptance(point, y2, sigma2, sigma, rho_range, critical_z, bias_bound, row_fraction):
    # Both route bands lie in |rho|<1 and posterior latent variance < sigma2^2.
    # The mean is affine and the variance is a concave quadratic in b.
    ends = [conditional(point, y2, sigma2, sigma, rho) for rho in rho_range]
    v = point["conditioned_latent_variance"]
    vertex = -v / (sigma2**2 - v) * sigma2 / sigma
    clamped = min(rho_range[1], max(rho_range[0], vertex))
    sigma_max = conditional(point, y2, sigma2, sigma, clamped)[1]
    row_bound = row_fraction * sigma
    max_abs_latent_weight = max(abs(1 - rho * sigma / sigma2) for rho in rho_range)
    robust_variance = sigma_max**2 + 2 * max_abs_latent_weight * sqrt(v) * row_bound
    mean_pad = row_bound * point["conditioned_dr2_whitened_residual_norm"]
    width = critical_z * sqrt(robust_variance) + bias_bound + mean_pad
    return [min(x[0] for x in ends) - width, max(x[0] for x in ends) + width]


def normal_mass(lo, hi, mean, sigma):
    a = (lo - mean) / (sqrt(2) * sigma)
    b = (hi - mean) / (sqrt(2) * sigma)
    if b <= 0:
        return 0.5 * (erfc(-b) - erfc(-a))
    return 0.5 * (erfc(a) - erfc(b))


def probabilities(intervals, mean, sigma):
    lcdm, union = (intervals[key] for key in ("LCDM", "Union3"))
    edges = [-float("inf"), *sorted({*lcdm, *union}), float("inf")]
    result = dict.fromkeys(OUTCOMES, 0.0)
    for lo, hi in zip(edges, edges[1:]):
        center = (lo + hi) / 2
        state = int(not lcdm[0] <= center <= lcdm[1]) + 2 * int(not union[0] <= center <= union[1])
        result[OUTCOMES[state]] += normal_mass(lo, hi, mean, sigma)
    return {
        "headline": result,
        "individual_rejection": {
            key: normal_mass(-float("inf"), bounds[0], mean, sigma)
            + normal_mass(bounds[1], float("inf"), mean, sigma)
            for key, bounds in intervals.items()
        },
    }


def forecast():
    paths = input_paths()
    protocol = load("protocol.json")
    anchor = json.loads(paths["wave17_anchor"].read_text())
    z_data, y2, kind = np.loadtxt(paths["dr2_mean"], dtype=str, unpack=True, skiprows=1)
    z_data, y2 = z_data.astype(float), y2.astype(float)
    z = protocol["observable"]["target_z_eff"]
    (i,) = np.flatnonzero((z_data == z) & (kind == "DM_over_rs"))
    c2 = np.loadtxt(paths["dr2_cov"])
    sigma2 = sqrt(c2[i, i])
    p, res, mu, jac, pcov = linearized_anchor(anchor, paths["planck2018"], z_data, kind)
    pred_cov = jac @ pcov @ jac.T
    posterior_mu, posterior_cov = planck_update(mu, pred_cov, y2, c2)
    points = {
        "LCDM": {
            "parameters": p,
            "w0_wa": [-1.0, 0.0],
            "DM_over_rd": float(mu[i]),
            "sigma_planck": sqrt(pred_cov[i, i]),
            "conditioned_latent_mean": float(posterior_mu[i]),
            "conditioned_latent_variance": float(posterior_cov[i, i]),
            "conditioned_dr2_whitened_residual_norm": whitened_norm(y2 - posterior_mu, c2),
            "H0": float(res.Params.H0),
            "rdrag_Mpc": res.get_derived_params()["rdrag"],
        }
    }
    for sample, fit in json.loads(paths["wave17_cpl"].read_text()).items():
        result = background(fit["slow"], fit["w0_wa"])
        vector = distances(result, z_data, kind)
        distance = float(vector[i])
        points[sample] = {
            "parameters": fit["slow"],
            "w0_wa": fit["w0_wa"],
            "DM_over_rd": distance,
            "conditioned_latent_mean": distance,
            "conditioned_latent_variance": 0.0,
            "conditioned_dr2_whitened_residual_norm": whitened_norm(y2 - vector, c2),
            "H0": float(result.Params.H0),
            "rdrag_Mpc": result.get_derived_params()["rdrag"],
        }
    decision = protocol["decision"]
    alpha = erfc(decision["global_two_sided_sigma"] / sqrt(2))
    local_alpha = alpha / decision["bonferroni_slots"]
    critical = NormalDist().inv_cdf(1 - local_alpha / 2)
    routes = {}
    volume = protocol["volume_forecast"]
    for name, ratio in [("A", volume["independent_increment_ratio_to_dr2"]),
                        ("B", volume["full_ratio_to_dr2"])]:
        sigma = sigma2 / sqrt(ratio)
        route = protocol["routes"][name]
        rho0 = route["forecast_central_rho"]
        band = route["rho_range"]
        intervals = {key: acceptance(point, y2[i], sigma2, sigma, band, critical, decision["kernel_bias_bound"],
                                    decision["weighted_cross_row_residual_fraction"])
                     for key, point in points.items()}
        anchor_intervals = {}
        for key, point in points.items():
            if name == "A":
                anchor_mean = point["DM_over_rd"]
                anchor_sigma = sqrt(sigma**2 + point.get("sigma_planck", 0.0)**2)
                width = critical * anchor_sigma + decision["kernel_bias_bound"]
                anchor_intervals[key] = [anchor_mean - width, anchor_mean + width]
        conditional_intervals = intervals.copy()
        for key, anchor_bounds in anchor_intervals.items():
            intervals[key] = [min(intervals[key][0], anchor_bounds[0]),
                              max(intervals[key][1], anchor_bounds[1])]
        scenarios = {}
        for label, rho in zip(("rho_low", "rho_central", "rho_high"), (band[0], rho0, band[1]), strict=True):
            point_forecasts = {}
            for key, point in points.items():
                mean, spread = conditional(point, y2[i], sigma2, sigma, rho)
                item = {"conditional_mean": mean, "conditional_sigma": spread}
                if key in ("LCDM", "Union3"):
                    item["outcome_probabilities"] = probabilities(intervals, mean, spread)
                point_forecasts[key] = item
            scenarios[label] = {"rho": rho, "points": point_forecasts}
        routes[name] = {
            "effective_volume_gpc3": volume["dr2_gpc3"] * ratio,
            "measurement_sigma": sigma,
            "measurement_variance": sigma**2,
            "cross_covariance_target_central": rho0 * sigma2 * sigma,
            "cross_covariance_target_bounds": [rho * sigma2 * sigma for rho in band],
            "cross_covariance_row_central": (rho0 * sigma / sigma2 * c2[i]).tolist(),
            "acceptance_intervals": intervals,
            "conditional_intervals": conditional_intervals,
            "independent_anchor_intervals": anchor_intervals,
            "scenarios": scenarios,
        }
    routes["A"]["pre_DR2_truth_forecast"] = {
        key: probabilities(
            routes["A"]["acceptance_intervals"], points[key]["DM_over_rd"],
            sqrt(routes["A"]["measurement_variance"] + points[key].get("sigma_planck", 0.0)**2)
        )
        for key in ("LCDM", "Union3")
    }
    return {
        "schema": "wave19f_blind_bao_freeze_v1",
        "verdict": "FROZEN",
        "protocol": protocol,
        "release_status": load("release_status.json"),
        "CAMB": camb.__version__,
        "dr2": {"target_row_zero_based": int(i), "DM_over_rd": float(y2[i]), "sigma": sigma2,
                "planck_reference_residual_sigma": float((y2[i] - mu[i]) / sqrt(c2[i, i] + pred_cov[i, i]))},
        "planck_propagation": {
            "parameter_order": DISTANCE_PARAMS,
            "marginal_covariance": pcov.tolist(),
            "target_gradient": jac[i].tolist(),
            "target_sigma_diagonal_same_chain": sqrt(np.sum(jac[i]**2 * pcov.diagonal())),
            "mean_DR2_vector": mu.tolist(),
            "jacobian_DR2_vector": jac.tolist(),
            "covariance_DR2_vector": pred_cov.tolist(),
        },
        "references": points,
        "familywise_alpha": alpha,
        "local_alpha": local_alpha,
        "critical_local_two_sided_sigma": critical,
        "routes": routes,
    }


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("This forecast executable accepts no measurement or arguments.")
    write("dr3_preregistration.json", forecast())
