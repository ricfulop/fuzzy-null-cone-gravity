"""Finite-chain and importance-sampling summaries."""

from __future__ import annotations

import numpy as np


def complex_record(value, error=None):
    row = {"re": float(value.real), "im": float(value.imag)}
    if error is not None:
        row.update(se_re=float(error.real), se_im=float(error.imag))
    return row


def ratio_summary(denominator_blocks, numerator_blocks):
    den = np.asarray(denominator_blocks)
    num = np.asarray(numerator_blocks)
    nblocks = len(den)
    den_total, num_total = den.sum(), num.sum()
    if nblocks < 2 or den_total == 0 or np.any(den_total == den):
        return None
    central = num_total / den_total
    jackknife = (num_total - num) / (den_total - den)
    error = np.sqrt(nblocks - 1) * (
        np.std(jackknife.real) + 1j * np.std(jackknife.imag)
    )
    return complex_record(central, error)


def weighted_summary(observations, weights, nblocks):
    """Use equal-length consecutive blocks and a common weight scale."""
    weights = np.asarray(weights).reshape(nblocks, -1)
    den = weights.sum(axis=1)
    return {
        name: ratio_summary(den, (np.asarray(value).reshape(weights.shape) * weights).sum(axis=1))
        for name, value in observations.items()
    }


def phase_summary(phase, nblocks, positive=None):
    phase = np.asarray(phase).reshape(nblocks, -1)
    positive = np.ones_like(phase.real) if positive is None else positive.reshape(phase.shape)
    projected = (phase * positive).sum(axis=1)
    norms = positive.sum(axis=1)
    stat = ratio_summary(norms, projected)
    squared_weight = np.sum(np.abs(phase * positive) ** 2)
    return {
        "mean": stat,
        "abs_mean": float(abs(projected.sum() / norms.sum())),
        "raw_weight_ess": float(abs(projected.sum()) ** 2 / squared_weight),
        "draws": int(phase.size),
        "denominator_z": (
            float(abs(projected.sum() / norms.sum()) / np.hypot(stat["se_re"], stat["se_im"]))
            if stat is not None and np.hypot(stat["se_re"], stat["se_im"]) > 1e-14 else None
        ),
    }


def interval_sign(row, multiple=3.0):
    if row is None:
        return "unresolved"
    low = row["re"] - multiple * row["se_re"]
    high = row["re"] + multiple * row["se_re"]
    if low > 0:
        return "positive"
    if high < 0:
        return "negative"
    return "unresolved"
