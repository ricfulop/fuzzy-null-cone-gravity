"""Frozen blocked inference and shape distribution construction."""
import math

import numpy as np

from shape_diagnostics import NAMES
from storage import DESIGN


def tau(series):
    v = np.asarray(series, float)
    v = v - v.mean()
    if np.max(np.abs(v)) < 1e-12:
        return .5
    size = 1 << (2 * len(v) - 1).bit_length()
    f = np.fft.rfft(v, n=size)
    acf = np.fft.irfft(f * f.conj(), n=size)[:len(v)]
    acf /= acf[0]
    pairs = acf[:len(v)//2*2].reshape(-1, 2).sum(axis=1)
    pairs = pairs[:next((i for i, val in enumerate(pairs) if val <= 0), len(pairs))]
    return max(.5, float(np.minimum.accumulate(pairs).sum() - .5))


def block_size(raw):
    w = raw[:, :2]
    v = raw[:, 6:]
    columns = {"phase_real": tau(w[:, 0]), "phase_imag": tau(w[:, 1])}
    weights = w[:, 0]
    for i, name in enumerate(NAMES):
        columns[name] = tau(v[:, i])
        center = np.dot(weights, v[:, i]) / weights.sum() if abs(weights.mean()) > 1e-12 else v[:, i].mean()
        columns["influence_" + name] = tau(weights * (v[:, i] - center))
    return max(50, math.ceil(20 * max(columns.values()))), columns


def jack_error(values):
    values = np.asarray(values)
    centered = values - values.mean(axis=0)
    return np.sqrt((len(values) - 1) * np.mean(np.abs(centered)**2, axis=0))


def blocks(raw, size, mask=None):
    count = len(raw) // size
    if count < 4:
        return None
    n = count * size
    raw = raw[:n]
    chosen = np.ones(n, bool) if mask is None else mask[:n]
    v = raw[:, 6:]
    w = raw[:, 0] + 1j * raw[:, 1]
    data = np.column_stack((np.ones(n), w, v, w[:, None]*v)) * chosen[:, None]
    summed = data.reshape(count, size, -1).sum(axis=1)
    full = summed.sum(axis=0)
    delete = full - summed
    if full[0].real == 0 or (delete[:, 0].real == 0).any():
        return None
    m = len(NAMES)
    phase = full[1] / full[0]
    phase_del = delete[:, 1] / delete[:, 0]
    phase_err = jack_error(phase_del)
    pq = full[2:2 + m].real / full[0].real
    pq_del = delete[:, 2:2 + m].real / delete[:, [0]].real
    denom = full[1].real
    stable = (abs(denom) > 1e-12 and
              np.all(delete[:, 1].real * np.sign(denom) > 1e-12))
    rw = rw_del = complex_rw = complex_errors = None
    if stable:
        rw = full[2 + m:].real / denom
        rw_del = delete[:, 2 + m:].real / delete[:, [1]].real
        complex_rw = full[2 + m:] / full[1]
        complex_delete = delete[:, 2 + m:] / delete[:, [1]]
        complex_errors = np.column_stack((jack_error(complex_delete.real),
                                          jack_error(complex_delete.imag)))
    return {"n": n, "count": count, "used": int(chosen.sum()),
            "phase": phase, "phase_se": phase_err, "phase_real_se": jack_error(phase_del.real),
            "phase_imag_se": jack_error(phase_del.imag), "phase_del": phase_del,
            "phase_snr": (abs(phase) / phase_err if phase_err > 1e-14 else None),
            "pq": pq, "pq_del": pq_del, "pq_se": jack_error(pq_del), "rw": rw,
            "rw_del": rw_del, "rw_se": jack_error(rw_del) if stable else None,
            "complex_rw": complex_rw, "complex_errors": complex_errors}


def safe_z(value, error):
    return float(abs(value) / error) if error > 1e-14 else (0. if abs(value) < 1e-12 else None)


def summary(estimate, target):
    if estimate is None:
        return None
    e = estimate
    result = {k: e[k] for k in ("n", "count", "used", "phase_se", "phase_real_se",
                               "phase_imag_se", "phase_snr")}
    result["phase_zero_se"] = e["phase_snr"] is None
    result["phase"] = [e["phase"].real, e["phase"].imag]
    result["ward_target"] = target
    result["ward_pq_z"] = safe_z(e["pq"][0] - target, e["pq_se"][0])
    result["ward_rw_z"] = (safe_z(e["rw"][0] - target, e["rw_se"][0])
                           if e["rw"] is not None else None)
    obs = {}
    for j, name in enumerate(NAMES):
        row = {"pq": [e["pq"][j], e["pq_se"][j]], "rw": None, "complex_rw": None}
        if e["rw"] is not None:
            row["rw"] = [e["rw"][j], e["rw_se"][j]]
            row["complex_rw"] = [[e["complex_rw"][j].real, e["complex_errors"][j, 0]],
                                 [e["complex_rw"][j].imag, e["complex_errors"][j, 1]]]
        obs[name] = row
    return result | {"observables": obs}


def phase_projection(calibration, timing):
    n3 = calibration["su3"]
    primary = n3["double"]
    if not n3["ward_pass"] or primary is None:
        return {"grade": "OPEN", "reason": "qualified SU(3) Ward and blocking are required"}
    observed = float(np.linalg.norm(primary["phase"]))
    if not 0 < observed < 1:
        return {"grade": "OPEN", "reason": "SU(3) phase slope unresolved at measured precision"}
    observations = max(0, int(9000 / timing) - DESIGN["chains"]["su4_spread"]["burn"])
    t = max(1., 15 / 8 * max(n3["tau"]["phase_real"], n3["tau"]["phase_imag"]), 3.)
    vals = []
    for sigma in (0, -2, 2):
        m = np.clip(observed + sigma * primary["phase_se"], 0, 1)
        predicted = m**(12 / 5)
        snr = predicted * np.sqrt(observations / (2 * t * (1 - predicted**2))) if predicted < 1 else None
        vals.append(dict(sigma=sigma, m3=float(m), m4=float(predicted),
                         snr=float(snr) if snr is not None else None))
    return dict(grade="STOP" if vals[0]["snr"] < 2 else "PROCEED",
                per_start_measurements=observations, assumed_phase_tau=t, sensitivities=vals)
