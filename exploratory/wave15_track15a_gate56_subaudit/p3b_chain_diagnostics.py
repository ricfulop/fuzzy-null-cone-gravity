#!/usr/bin/env python3
"""Probe 3b: convergence diagnostics recomputed from the archived Gate 6 emcee chains.

The audited fits saved chains to run_output/*.npz in the local run archive of
run d316c0e3 (the committed cosmology_results.json is byte-identical to the
one in that archive; this script checks that). Own implementations of
  * the audited 'split ensemble-mean R-hat' (to confirm the quoted 1.072),
  * the classical split R-hat with every walker half as a chain,
  * the rank-normalised split R-hat and bulk ESS proxy (Vehtari et al. 2021),
  * the between-ensemble shift of each posterior median in posterior-sigma units,
  * the integrated autocorrelation time (walker-averaged ACF, Sokal window c=5).
No audited module is imported.

Usage: python3 p3b_chain_diagnostics.py [--chains DIR]  (writes p3b_chain_diagnostics.json, about 30 s)
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm, rankdata

HERE = Path(__file__).resolve().parent
OUT = HERE / "p3b_chain_diagnostics.json"
RUN = Path("/Users/ricfulop/.local/share/openresearch/local-runs/d316c0e3-13bd-464a-8da2-c9b8db12d12d/repo/"
           "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/run_output")
COMMITTED_SHA = "f21fcbda52cd8db926bad90a77253c8fbfb80cf92860441ec2769ff9720a9bbc"
NAMES = {"LambdaCDM": ["Omega_m", "H0", "omega_b", "sigma8"],
         "CPL": ["Omega_m", "H0", "omega_b", "sigma8", "w0", "wa"],
         "thawing": ["Omega_m", "H0", "omega_b", "sigma8", "A"]}


def audited_style_rhat(chains):
    """Reimplementation from the audited description: 4 chains = 2 ensembles x 2 time halves of walker means."""
    series = [half.mean(axis=1) for ens in chains for half in np.split(ens, 2)]
    S = np.asarray(series)                      # (4, n, p)
    n = S.shape[1]
    W = np.var(S, axis=1, ddof=1).mean(axis=0)
    B = n * np.var(S.mean(axis=1), axis=0, ddof=1)
    return np.sqrt(((n - 1) * W + B) / (n * W))


def split_chains(chains):
    """Every walker of every ensemble, split in two halves: (m, n, p)."""
    E, T, Wk, P = chains.shape
    x = chains.transpose(0, 2, 1, 3).reshape(E * Wk, T, P)
    h = T // 2
    return np.concatenate([x[:, :h], x[:, h:2 * h]], axis=0)


def classical_rhat(x):
    m, n, _ = x.shape
    W = np.var(x, axis=1, ddof=1).mean(axis=0)
    B = n * np.var(x.mean(axis=1), axis=0, ddof=1)
    return np.sqrt(((n - 1) / n * W + B / n) / W)


def rank_normalised_rhat(x):
    m, n, p = x.shape
    out = []
    for k in range(p):
        r = rankdata(x[:, :, k].ravel()).reshape(m, n)
        z = norm.ppf((r - 3 / 8) / (m * n + 1 / 4))
        bulk = classical_rhat(z[:, :, None])[0]
        med = np.median(x[:, :, k])
        f = np.abs(x[:, :, k] - med)
        rf = rankdata(f.ravel()).reshape(m, n)
        zf = norm.ppf((rf - 3 / 8) / (m * n + 1 / 4))
        tail = classical_rhat(zf[:, :, None])[0]
        out.append(max(bulk, tail))
    return np.array(out)


def acf_walker_mean(y):
    """y: (walkers, T). Average normalised ACF over walkers via FFT."""
    T = y.shape[1]
    n = 1 << int(np.ceil(np.log2(2 * T)))
    yc = y - y.mean(axis=1, keepdims=True)
    f = np.fft.rfft(yc, n=n, axis=1)
    ac = np.fft.irfft(f * np.conj(f), n=n, axis=1)[:, :T]
    ac /= ac[:, :1]
    return ac.mean(axis=0)


def tau_int(y, c=5.0):
    rho = acf_walker_mean(y)
    taus = 2 * np.cumsum(rho) - 1
    window = np.arange(len(taus)) < c * taus
    M = int(np.argmin(window)) if not window.all() else len(taus) - 1
    return float(taus[M])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chains", type=Path, default=RUN)
    args = ap.parse_args()
    res = {"probe": "P3b MCMC diagnostics from archived chains", "imports_from_audited_code": 0,
           "chain_dir": str(args.chains)}
    committed = args.chains / "cosmology_results.json"
    res["archived_results_json_sha256_matches_committed"] = (
        committed.is_file() and hashlib.sha256(committed.read_bytes()).hexdigest() == COMMITTED_SHA)
    audited = json.loads(committed.read_text())
    rows = []
    for f in sorted(args.chains.glob("*.npz")):
        release, sn, model = f.stem.split("_")
        snname = sn.replace("PantheonPlus", "Pantheon+")
        a = audited["groups"][f"{release} {snname}"][model]
        d = np.load(f)
        ch = d["chains"]                              # (ensembles, steps, walkers, params)
        names = NAMES[model]
        aud_rhat = audited_style_rhat(ch)
        x = split_chains(ch)
        cl = classical_rhat(x)
        rn = rank_normalised_rhat(x)
        taus = np.array([[tau_int(ch[e, :, :, k].T) for k in range(ch.shape[3])] for e in range(ch.shape[0])])
        flat = ch.reshape(-1, ch.shape[3])
        sd = flat.std(axis=0)
        med_e = np.array([np.median(ch[e].reshape(-1, ch.shape[3]), axis=0) for e in range(ch.shape[0])])
        pct = np.percentile(flat, [2.5, 16, 50, 84, 97.5], axis=0)
        aud_pct = np.array([a["posterior_percentiles_2_5_16_50_84_97_5"][k] for k in names]).T
        rows.append({
            "fit": f"{release} {snname} {model}", "params": names, "shape": list(ch.shape),
            "audited_quoted_rhat": a["split_ensemble_mean_rhat"],
            "reimplemented_audited_rhat": aud_rhat.tolist(),
            "max_abs_diff_reimplemented_vs_quoted": float(np.max(np.abs(aud_rhat - np.array(a["split_ensemble_mean_rhat"])))),
            "classical_split_rhat_per_walker": cl.tolist(),
            "rank_normalised_split_rhat_per_walker": rn.tolist(),
            "tau_int_per_ensemble": taus.tolist(),
            "steps_over_max_tau": float(ch.shape[1] / taus.max()),
            "audited_min_steps_over_tau": a["min_steps_over_tau"],
            "ensemble_median_shift_over_posterior_sd": (np.abs(med_e[0] - med_e[1]) / sd).tolist(),
            "percentiles_recomputed_max_abs_diff": float(np.max(np.abs(pct - aud_pct))),
        })
    res["fits"] = rows
    res["max_reimplemented_audited_rhat"] = max(max(r["reimplemented_audited_rhat"]) for r in rows)
    res["max_rank_normalised_rhat"] = max(max(r["rank_normalised_split_rhat_per_walker"]) for r in rows)
    res["max_classical_split_rhat"] = max(max(r["classical_split_rhat_per_walker"]) for r in rows)
    res["n_params_rank_rhat_above_1p01"] = sum(sum(v > 1.01 for v in r["rank_normalised_split_rhat_per_walker"]) for r in rows)
    res["n_params_rank_rhat_above_1p05"] = sum(sum(v > 1.05 for v in r["rank_normalised_split_rhat_per_walker"]) for r in rows)
    res["n_params_total"] = sum(len(r["params"]) for r in rows)
    res["max_ensemble_median_shift_over_sd"] = max(max(r["ensemble_median_shift_over_posterior_sd"]) for r in rows)
    res["min_steps_over_tau"] = min(r["steps_over_max_tau"] for r in rows)
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    for r in rows:
        print(r["fit"], "audRhat", np.round(r["reimplemented_audited_rhat"], 4), "rankRhat",
              np.round(r["rank_normalised_split_rhat_per_walker"], 4), "N/tau", round(r["steps_over_max_tau"], 1),
              "aud", round(r["audited_min_steps_over_tau"], 1), "shift", np.round(r["ensemble_median_shift_over_posterior_sd"], 3),
              "pct", round(r["percentiles_recomputed_max_abs_diff"], 6))
    print({k: v for k, v in res.items() if k != "fits"})


if __name__ == "__main__":
    main()
