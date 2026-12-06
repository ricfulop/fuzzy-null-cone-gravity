# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/blocked.py
"""Blocked phase and observable estimators for the frozen pilot."""
import math

import numpy as np

from storage import DESIGN

CONF = DESIGN["statistics"]
OBS = CONF["observables"]
N = DESIGN["model"]["N"]


def observe(x, action):
    gram = x @ x.T / N
    eigen = np.linalg.eigvalsh(gram)[::-1]
    r2 = np.trace(gram)
    return np.r_[action, np.sqrt(r2), r2, eigen[0] / eigen[-1],
                 (eigen[2] - eigen[3]) / r2, (eigen[3] - eigen[4]) / r2,
                 action / (N * r2)**2, eigen]


def tau(series):
    v = np.asarray(series, float)
    v = v - v.mean()
    if len(v) < 2 or np.max(np.abs(v)) < 1e-12:
        return .5
    size = 1 << (2 * len(v) - 1).bit_length()
    f = np.fft.rfft(v, n=size)
    acf = np.fft.irfft(f * f.conj(), n=size)[:len(v)]
    acf /= acf[0]
    pairs = acf[:len(v)//2*2].reshape(-1, 2).sum(axis=1)
    cutoff = next((i for i, val in enumerate(pairs) if val <= 0), len(pairs))
    return max(.5, float(np.minimum.accumulate(pairs[:cutoff]).sum() - .5))


def block_rule(phase, values):
    times = {"phase_real": tau(phase.real), "phase_imag": tau(phase.imag)}
    denom = phase.real.sum()
    for name, v in zip(OBS, values.T):
        times[name] = tau(v)
        center = (phase.real @ v / denom
                  if abs(denom) > CONF["ratio_denominator_floor"] else v.mean())
        times["influence_" + name] = tau(phase.real * (v - center))
    largest = max(times.values())
    return times, largest, max(CONF["B_floor"], math.ceil(CONF["B_tau_factor"] * largest))


def jack_error(loo):
    return np.sqrt((len(loo) - 1) * np.mean(np.abs(loo - loo.mean(axis=0))**2, axis=0))


def estimate(phase, values, size, mask=None):
    blocks = len(phase) // size
    if blocks < 2:
        return None
    n = blocks * size
    phase, values = phase[:n], values[:n]
    selected = np.ones(n, bool) if mask is None else mask[:n]
    data = np.column_stack((np.ones(n), phase, values, phase.real[:, None] * values))
    sums = (data * selected[:, None]).reshape(blocks, size, -1).sum(axis=1)
    full = sums.sum(axis=0)
    delete = full - sums
    if np.min(delete[:, 0].real) < 1:
        return None
    return dict(
        n=n, blocks=blocks, removed=n-int(selected.sum()),
        phase_sample=phase[selected],
        point=ratios(full[None, :])[0], leave=ratios(delete),
    )


def ratios(sums):
    norm, phase = sums[:, 0].real, sums[:, 1]
    pq = sums[:, 2:2 + len(OBS)].real / norm[:, None]
    real_phase = phase.real
    if np.all(np.abs(real_phase) > CONF["ratio_denominator_floor"] * norm):
        rw = sums[:, 2 + len(OBS):].real / real_phase[:, None]
    else:
        rw = np.full_like(pq, np.nan)
    return np.column_stack((phase/norm, np.abs(phase/norm), pq, rw))


def collect(point, leave):
    names = ["phase_modulus", *("pq_" + x for x in OBS), *("rw_" + x for x in OBS)]
    return {name: [float(value.real), float(se)] if np.isfinite(value) and np.isfinite(se) else None
            for name, value, se in zip(names, point[1:], jack_error(leave[:, 1:]))}


def summary(est, tau_phase):
    if est is None:
        return None
    point, leave = est["point"].copy(), est["leave"].copy()
    phase = point[0]
    stable = bool(np.all(np.sign(leave[:, 0].real) == np.sign(phase.real)))
    if not stable:
        point[2+len(OBS):] = np.nan
        leave[:, 2+len(OBS):] = np.nan
    se = float(jack_error(leave[:, 0]))
    magnitude = float(abs(phase))
    bound = math.sqrt(max(0., 1 - magnitude**2))
    n = est["n"] - est["removed"]
    bound_se = bound * math.sqrt(2 * tau_phase / n)
    return dict(
        blocks=est["blocks"], n=n, removed=est["removed"],
        phase=[float(phase.real), float(phase.imag)],
        SD_meas=float(np.std(est["phase_sample"], ddof=1)),
        SD_blocks=se * math.sqrt(est["blocks"]),
        SE_meas=se, SE_real=float(jack_error(leave[:, 0].real)),
        SE_imag=float(jack_error(leave[:, 0].imag)),
        sigma_max=bound, SE_bound=bound_se, SNR_meas=magnitude/se if se > 0 else None,
        SNR_bound=magnitude/bound_se if bound_se > 0 else None,
        bound_clears_5=bool(bound_se > 0 and magnitude/bound_se >= CONF["measured_snr_pass"]),
        observables=collect(point, leave),
        reweighted_denominator_stable=stable and bool(np.all(np.isfinite(leave[:, -len(OBS):]))),
    )
