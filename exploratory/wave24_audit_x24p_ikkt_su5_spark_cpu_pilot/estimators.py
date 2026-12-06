"""Independent re-implementation of 24P's frozen statistics block (Probe C identity check).

Written from the frozen text (24P design_gate.json "statistics", restated in
audit_design.json probe_c.estimator_text) with these conventions:
  * integrated autocorrelation time: biased normalized autocorrelation rho(k) =
    sum_t v_t v_{t+k} / sum_t v_t^2 of the centered series, Geyer initial-positive
    pairs P_m = rho(2m) + rho(2m+1) cut at the first non-positive pair, made monotone
    by a running minimum, tau = max(1/2, sum P - 1/2); a numerically constant series has
    tau = 1/2.  Lags are summed directly here (24P used an FFT), so agreement tests the
    convention, not shared code;
  * tau_max over Re w, Im w, the 17 observables and the 17 real-reweighted influence
    functions Re(w) (O - <O>_rw); B = max(50, ceil(20 tau_max));
  * complete-block prefix, delete-one-block jackknife of ratio estimators
    <w> = sum w / n, PQ <O> = sum O / n, RW <O> = sum Re(w) O / sum Re(w);
    SE = sqrt((K - 1) mean |theta_(k) - mean theta|^2);
  * radial cuts keep radius <= cut on the same 2B blocks; paired SE from block-wise
    differences of the deleted-block estimates.
No 24P code is imported.
"""
from __future__ import annotations

import math

import numpy as np

OBS = ["S_B", "radius", "r2", "lambda1_over_lambda10", "gap3", "gap4", "commutator_ratio",
       "lambda1", "lambda2", "lambda3", "lambda4", "lambda5", "lambda6", "lambda7", "lambda8",
       "lambda9", "lambda10"]
NAMES = ["phase_modulus"] + ["pq_" + o for o in OBS] + ["rw_" + o for o in OBS]
FLOOR = 1e-12
B_FLOOR, B_FACTOR = 50, 20


def iat(series):
    v = np.asarray(series, float)
    v = v - v.mean()
    n = len(v)
    if n < 2 or np.max(np.abs(v)) < 1e-12:
        return 0.5
    c0 = float(v @ v)
    total, running = 0.0, math.inf
    for m in range(n // 2):
        k = 2 * m
        pair = float(v[:n - k] @ v[k:]) / c0 + float(v[:n - k - 1] @ v[k + 1:]) / c0
        if pair <= 0:
            break
        running = min(running, pair)
        total += running
    return max(0.5, total - 0.5)


def block_rule(phase, obs):
    taus = {"phase_real": iat(phase.real), "phase_imag": iat(phase.imag)}
    re = phase.real
    denom = re.sum()
    for j, name in enumerate(OBS):
        col = obs[:, j]
        taus[name] = iat(col)
        centre = float(re @ col / denom) if abs(denom) > FLOOR else float(col.mean())
        taus["influence_" + name] = iat(re * (col - centre))
    tmax = max(taus.values())
    return taus, tmax, max(B_FLOOR, math.ceil(B_FACTOR * tmax))


def _ratios(s):
    norm = s[:, 0].real
    w = s[:, 1] / norm
    k = len(OBS)
    pq = s[:, 2:2 + k].real / norm[:, None]
    rew = s[:, 1].real
    if np.all(np.abs(rew) > FLOOR * norm):
        rw = s[:, 2 + k:].real / rew[:, None]
    else:
        rw = np.full_like(pq, np.nan)
    return np.column_stack((w, np.abs(w), pq, rw))


def jack(loo):
    loo = np.asarray(loo)
    k = loo.shape[0]
    dev = loo - loo.mean(axis=0)
    return np.sqrt((k - 1) * np.mean(np.abs(dev) ** 2, axis=0))


def blocked(phase, obs, size, keep=None):
    """Complete-block prefix sums and the full and deleted-block ratio estimates."""
    K = len(phase) // size
    if K < 2:
        return None
    n = K * size
    w, o = phase[:n], obs[:n]
    sel = np.ones(n, bool) if keep is None else np.asarray(keep[:n], bool)
    cols = np.column_stack((np.ones(n), w, o, w.real[:, None] * o)) * sel[:, None]
    per = cols.reshape(K, size, -1).sum(axis=1)
    full = per.sum(axis=0)
    dele = full[None, :] - per
    if dele[:, 0].real.min() < 1:
        return None
    return {"n": n, "K": K, "removed": int(n - sel.sum()), "w_kept": w[sel],
            "point": _ratios(full[None, :])[0], "loo": _ratios(dele)}


def summarize(est, tau_phase):
    if est is None:
        return None
    point, loo = est["point"].copy(), est["loo"].copy()
    w = point[0]
    stable = bool(np.all(np.sign(loo[:, 0].real) == np.sign(w.real)))
    k = len(OBS)
    if not stable:
        point[2 + k:] = np.nan
        loo[:, 2 + k:] = np.nan
    se = float(jack(loo[:, 0]))
    mag = float(abs(w))
    bound = math.sqrt(max(0.0, 1 - mag * mag))
    n = est["n"] - est["removed"]
    bound_se = bound * math.sqrt(2 * tau_phase / n)
    errs = jack(loo[:, 1:])
    observables = {}
    for name, val, err in zip(NAMES, point[1:], errs):
        observables[name] = ([float(val.real), float(err)]
                             if np.isfinite(val) and np.isfinite(err) else None)
    return {"blocks": est["K"], "n": n, "removed": est["removed"],
            "phase": [float(w.real), float(w.imag)],
            "SD_meas": float(np.std(est["w_kept"], ddof=1)), "SD_blocks": se * math.sqrt(est["K"]),
            "SE_meas": se, "SE_real": float(jack(loo[:, 0].real)), "SE_imag": float(jack(loo[:, 0].imag)),
            "sigma_max": bound, "SE_bound": bound_se,
            "SNR_meas": mag / se if se > 0 else None,
            "SNR_bound": mag / bound_se if bound_se > 0 else None,
            "observables": observables,
            "rw_stable": stable and bool(np.all(np.isfinite(loo[:, -k:])))}


def paired_shift(full_est, cut_est, rel_tol=0.05, zmax=3.5):
    """Cut minus full for every named observable, with block-paired jackknife SE."""
    a, b = summarize(full_est, 0.5), summarize(cut_est, 0.5)
    rows = {}
    for i, name in enumerate(NAMES, 1):
        x, y = a["observables"][name], b["observables"][name]
        if x is None or y is None:
            rows[name] = None
            continue
        se = float(jack(cut_est["loo"][:, i] - full_est["loo"][:, i]))
        tol = max(rel_tol * abs(x[0]), zmax * se)
        rows[name] = {"shift": y[0] - x[0], "SE_paired": se, "tolerance": tol,
                      "z": (y[0] - x[0]) / se if se > 0 else None,
                      "passed": bool(abs(y[0] - x[0]) <= tol)}
    bad = [r for r in rows.values() if r is not None and not r["passed"]]
    grade = "FAIL" if bad else ("OPEN" if any(r is None for r in rows.values()) else "PASS")
    return {"grade": grade, "rows": rows}


def zdiff(x, y):
    """(x - y) / hypot(se_x, se_y) for [value, se] pairs."""
    se = math.hypot(x[1], y[1])
    if se > 0:
        return (x[0] - y[0]) / se
    return 0.0 if x[0] == y[0] else None


def pooled(points):
    v = np.array([p[0] for p in points])
    s = np.array([p[1] for p in points])
    wt = 1 / s ** 2
    return [float(v @ wt / wt.sum()), float(wt.sum() ** -0.5)]


def ratio_jack(num, den, size):
    """Blocked jackknife of sum(num)/sum(den) on a complete-block prefix."""
    K = len(num) // size
    n = K * size
    a = np.asarray(num[:n], float).reshape(K, size).sum(axis=1)
    b = np.asarray(den[:n], float).reshape(K, size).sum(axis=1)
    A, Bs = a.sum(), b.sum()
    if Bs <= 0:
        return None
    da, db = A - a, Bs - b
    ok = db > 0
    if ok.sum() < 2:
        return None
    loo = da[ok] / db[ok]
    return [float(A / Bs), float(jack(loo)), int(K)]
