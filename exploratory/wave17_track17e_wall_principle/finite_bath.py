"""Closed finite Lehmann bath and its exponentially windowed response."""

import math

import numpy as np
from scipy.special import digamma

STEP = 1 / 8192
ETA = 1 / 4096
CUTOFF = 512
N_MODES = int(CUTOFF / STEP)
RECURRENCE = 4 * math.pi / STEP


def unweighted_sum(z):
    """Paired midpoint sum of step/(z-nu) over the signed finite lattice."""
    minus, plus = 0.5 - z / STEP, 0.5 + z / STEP
    return digamma(N_MODES + plus) - digamma(plus) - digamma(N_MODES + minus) + digamma(minus)


def impedance(z, gamma, width):
    raw = unweighted_sum(z)
    if width is not None:
        raw = width**2 / (width**2 + z**2) * (raw + 1j * z / width * unweighted_sum(1j * width))
    return 1j * gamma / math.pi * raw


def target(z, gamma, width):
    return gamma if width is None else gamma * width / (width - 1j * z)


def bound(max_detuning, width):
    """Uniform error relative to the real-axis target, from alias, tail, and window."""
    zmax = math.hypot(max_detuning, ETA)
    ratio = 1 if width is None else math.hypot(1, max_detuning / width)
    image = math.exp(-2 * math.pi * ETA / STEP)
    alias = 2 * image / (1 - image)
    tail = 2 * zmax / (math.pi * CUTOFF * (1 - (zmax / CUTOFF)**2))
    shift = 0
    if width is not None:
        alias = width / (width - ETA) * (alias + 2 * zmax / width * math.exp(-2 * math.pi * width / STEP))
        tail *= ratio * (width / CUTOFF)**2
        shift = ETA / (width + ETA)
    return {"alias": alias, "cutoff": tail, "window": shift, "total": alias + tail + shift}


def evaluate(bank):
    payload = {
        "parameters": {
            "step_M": STEP, "eta_M": ETA, "cutoff_M": CUTOFF, "positive_transition_count": N_MODES,
            "star_states_per_channel": N_MODES + 1,
            "recurrence_M": RECURRENCE, "max_wall_passivity_violation_all_frequencies": 0,
        },
        "events": {},
    }
    for event, remnant in bank["remnants"].items():
        window = remnant["template_frequency_band"]
        detuning = [freq - remnant["m_Omega_H"] for freq in window]
        sec = remnant["sec_per_M_detector"]
        train_end = max(echo["delay_s_detector"] for row in bank["parameter_sets"]
                        if row["remnant"] == event and not row["stability"]["ergoregion_unstable"]
                        for echo in row["echoes"] if echo["delay_s_detector"] is not None)
        k = np.linspace(*detuning, 8193)
        families = {}
        for name, width in [("Ohmic", None), ("Drude_W0.1", .1), ("Drude_W1", 1.)]:
            reference = target(k, 1., width)
            sample = impedance(k + 1j*ETA, 1., width)
            families[name] = {
                "bound_relative": bound(max(map(abs, detuning)), width),
                "sampled_max_relative": float(np.max(abs(sample-reference)/abs(reference))),
            }
        payload["events"][event] = {
            "source_band_Momega": window, "band_Mdetuning_22": detuning,
            "band_Hz": [freq / (2 * math.pi * sec) for freq in window],
            "train_end_s": train_end, "recurrence_s": RECURRENCE * sec,
            "recurrence_over_train": RECURRENCE * sec / train_end, "families": families,
        }
    return payload
