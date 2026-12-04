"""Freeze joint posterior predictions from all walkers and both ensembles."""

import argparse
import json
from pathlib import Path

import numpy as np

from cosmology import C, MODELS, RADIATION, comoving_distance, early_distances, expansion, growth

REDSHIFTS = np.array([.9, 1.1, 1.3, 1.5, 1.7])
STRIDE = 32


def predict(chain_path, model):
    with np.load(chain_path, allow_pickle=False) as saved:
        raw = saved["chains"]
    draws = raw[:, ::STRIDE, :, :].reshape(-1, raw.shape[-1])
    z = REDSHIFTS
    n = len(z)
    values = np.empty((len(draws), 3*n))
    for i, theta in enumerate(draws):
        matter, h0, wb, s8 = theta[:4]
        p = theta[4] if len(theta) > 4 else 0.
        q = theta[5] if len(theta) > 5 else 0.
        h = h0/100
        params = matter, RADIATION/h**2, model, p, q
        _, _, rd = early_distances(h, matter, wb)
        values[i, :n] = (C/h0)*comoving_distance(z, *params)/rd
        values[i, n:2*n] = (C/h0)/np.sqrt(expansion(1/(1+z), *params)[0])/rd
        values[i, 2*n:] = s8*growth(z, *params, 192)
    cov = np.cov(values, rowvar=False)
    return {
        "draws": len(draws),
        "mean": values.mean(axis=0).tolist(),
        "covariance": cov.tolist(),
        "marginal_percentiles_2_5_50_97_5": np.percentile(values, [2.5, 50, 97.5], axis=0).tolist(),
    }


def export(chain_dir):
    result = {
        "z": REDSHIFTS.tolist(),
        "layout": ["D_M_over_rd", "D_H_over_rd", "f_sigma8"],
        "order": "All redshifts for the first observable, then all redshifts for the second, then the third",
        "stride_steps_each_walker": STRIDE,
        "scope": "Theory posterior only. Predictive residuals need published data covariance, survey window and any dependence on data already fitted.",
        "likelihood_cases": {},
    }
    for release in ("DR2", "DR1"):
        for sn in ("DES-SN5YR", "PantheonPlus"):
            for model, code in MODELS.items():
                key = f"{release}_{sn}_{model}"
                result["likelihood_cases"][key] = predict(chain_dir/f"{key}.npz", code)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chain_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(export(args.chain_dir), indent=2, allow_nan=False)+"\n")
