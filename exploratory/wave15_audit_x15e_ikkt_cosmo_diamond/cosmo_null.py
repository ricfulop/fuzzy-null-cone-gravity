"""Own parametric-bootstrap check of the nonphantom-vs-unrestricted CPL likelihood ratio.

Two null points per SN case: the plug-in nonphantom optimum (what Track 15E used) and the
LambdaCDM vertex (the least-favourable point of the convex nonphantom cone). Each replicate
redraws BAO, f sigma_8, SN and compressed-CMB data from the full covariances and refits both
models with multi-start bounded least squares (interior, both faces and the vertex).
"""

from __future__ import annotations

import argparse
import math
import multiprocessing as mp
import time

import numpy as np
from scipy.stats import chi2 as chi2dist, kstest

import cosmo_audit as ca
import cosmo_core as cc
from audit_common import merge_section, read_json, RESULTS

_DATA = {}


def _init(sn_name):
    _DATA["d"] = cc.Data(sn_name)
    _DATA["clean"] = {k: getattr(_DATA["d"], k).copy() for k in ("bao_mean", "rsd_mean", "sn_mu", "cmb_mean")}


def _fit_pair(data, theta_null, phantom_start):
    lo, hi = ca._box("CPL")
    starts = [theta_null[4:6], phantom_start, (-1.0, 0.0)]
    cpl = min((ca._ls("CPL", data, np.r_[theta_null[:4], s], lo, hi) for s in starts), key=lambda t: t[0])
    blo, bhi = ca._box("LCDM")
    wrapA = lambda v: np.r_[v[:4], v[4], -1 - v[4]]
    wrapB = lambda v: np.r_[v[:4], -1.0, v[4]]
    w0n = min(max(theta_null[4], -0.999), -0.36)
    pieces = [ca._ls("CPL", data, np.r_[theta_null[:4], w0n], blo + [-1.0], bhi + [-0.35], wrapA),
              ca._ls("CPL", data, np.r_[theta_null[:4], 0.05], blo + [0.0], bhi + [1.5], wrapB)]
    vt = ca._ls("LCDM", data, theta_null[:4], blo, bhi)
    pieces.append((vt[0], np.r_[vt[1], -1.0, 0.0], vt[2]))
    w0, wa = cpl[1][4:6]
    if w0 >= -1 and w0 + wa >= -1:
        pieces.append(cpl)
    npc = min(pieces, key=lambda t: t[0])
    return npc[0] - cpl[0], cpl, npc


def _replicate(args):
    seed, theta_null, phantom_start = args
    d = _DATA["d"]
    for k, v in _DATA["clean"].items():
        setattr(d, k, v.copy())
    rng = np.random.default_rng(seed)
    p = cc.predictions("CPL", theta_null, d)
    d.bao_mean = p["bao"] + d.bao_L @ rng.normal(size=len(p["bao"]))
    d.rsd_mean = p["rsd"] + d.rsd_L @ rng.normal(size=len(p["rsd"]))
    d.sn_mu = p["sn"] + d.sn_L @ rng.normal(size=len(p["sn"]))
    d.cmb_mean = p["cmb"] + d.cmb_L @ rng.normal(size=3)
    t, cpl, npc = _fit_pair(d, theta_null, phantom_start)
    ok = bool(cpl[2].status > 0 and npc[2].status > 0)
    return float(max(t, 0.0)), float(t), ok


def run(n_rep=160, workers=4):
    res = read_json(RESULTS)["cosmology"]
    out = {}
    for case_index, sn in enumerate(("DES-SN5YR", "Pantheon+")):
        fits = res[sn]["fits"]
        observed = res[sn]["phantom_nested_delta_chi2"]
        weights = res[sn]["chibar"]["weights_chi2_0_1_2"]
        phantom_start = tuple(fits["CPL"]["theta"][4:6])
        nulls = {"plugin_nonphantom": np.asarray(fits["CPL_nonphantom"]["theta"], float),
                 "lcdm_vertex": np.r_[np.asarray(fits["LambdaCDM"]["theta"], float), -1.0, 0.0]}
        out[sn] = {"observed_delta_chi2": observed}
        for null_index, (label, theta) in enumerate(nulls.items()):
            t0 = time.time()
            seeds = [91_000_000 + 100_000 * case_index + 10_000 * null_index + i for i in range(n_rep)]
            with mp.get_context("spawn").Pool(workers, initializer=_init, initargs=(sn,)) as pool:
                rows = pool.map(_replicate, [(s, theta, phantom_start) for s in seeds], chunksize=4)
            stats = np.array([r[0] for r in rows])
            raw_min = float(min(r[1] for r in rows))
            n_ok = int(sum(r[2] for r in rows))
            exceed = int(np.sum(stats >= observed))
            # empirical CDF vs mixtures
            def mix_cdf(x, w):
                x = np.asarray(x, float)
                return w[0] + w[1] * chi2dist.cdf(x, 1) + w[2] * chi2dist.cdf(x, 2)
            pos = stats[stats > 1e-6]
            frac_zero = float(np.mean(stats <= 1e-6))
            face_w = [0.5, 0.5, 0.0]
            ks = {}
            for name, w in (("vertex_chibar", weights), ("face_half_chi2_1", face_w)):
                # KS on the positive part, conditional on being positive
                cond = lambda x, w=w: (mix_cdf(x, w) - w[0]) / (1 - w[0])
                ks[name] = {"positive_part_ks_p": float(kstest(pos, cond).pvalue) if len(pos) > 5 else None,
                            "expected_zero_fraction": float(w[0])}
            out[sn][label] = {
                "replicates": n_rep, "optimizer_ok": n_ok, "most_negative_raw_delta": raw_min,
                "at_or_above_observed": exceed, "p_plus_one": (exceed + 1) / (n_rep + 1),
                "zero_fraction": frac_zero,
                "quantiles_50_90_95_99": np.quantile(stats, [0.5, 0.9, 0.95, 0.99]).tolist(),
                "max": float(stats.max()), "ks": ks,
                "null_w0_wa": theta[4:6].tolist(), "seconds": time.time() - t0,
                "distribution": stats.tolist()}
            print(sn, label, exceed, n_rep, round(frac_zero, 3), np.round(np.quantile(stats, [0.9, 0.95, 0.99]), 3),
                  round(time.time() - t0, 1), "s", flush=True)
    merge_section("cosmology_null_simulation", out)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates", type=int, default=160)
    parser.add_argument("--workers", type=int, default=4)
    a = parser.parse_args()
    run(a.replicates, a.workers)
