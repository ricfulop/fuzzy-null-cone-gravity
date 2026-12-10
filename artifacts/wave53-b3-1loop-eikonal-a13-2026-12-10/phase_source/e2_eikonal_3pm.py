"""Pillar E2: Splice-free C-infinity impact-parameter eikonal + 2PM + 2-loop ACV/DHRV 3PM."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math

import numpy as np
from scipy.linalg import expm
from scipy.special import jv, k0, k1

from .cinf_kernel import (
    C_4PSI_INF,
    C_EH_INF,
    S_uv_inf,
    UV,
    W,
    smear_cinf,
    smear_regge_cinf,
    waves_cinf,
)
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name('reference_design.json').read_text())

CHANNELS = DESIGN["e2"]["channels"]
PAIRS = ("hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm")
DIAGONAL = [CHANNELS.index(n) for n in ("hh_pm", "gg_pm", "psipsi_pm")]
ORDERS = [abs(W.CHANNELS[n][0] - W.CHANNELS[n][1]) // 2 for n in PAIRS]
GN = 1.0 / (8.0 * math.pi)
SUB_CEILING_MASSES = tuple(DESIGN["e2"]["sub_ceiling_masses_over_mp"])
HEAVY_MASSES = tuple(DESIGN["e2"]["heavy_masses_over_mp"])
ALL_MASSES = SUB_CEILING_MASSES + HEAVY_MASSES
M_REF = SUB_CEILING_MASSES[0]
SPECIES = SUB_CEILING_MASSES[1]


@lru_cache(maxsize=8)
def momentum_rule(order):
    """Fixed C-infinity forward window in r = q / sqrt(s) on [0, 1/sqrt(2))."""
    nodes, weights = UV.gl(order)
    rmax = 1.0 / math.sqrt(2.0)
    r = rmax * (nodes + 1.0) / 2.0
    theta = r * r
    taper = np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    return r, theta, rmax * weights * r * taper / 2.0


@lru_cache(maxsize=8)
def kernel_components(alpha, order=128, spectral_order=16, use_regge=False):
    """Hankel integrands for the C-infinity tree+UV+contact remainder after extracting 1PM pole."""
    r, theta, w = momentum_rule(order)
    at, au = alpha * theta, alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = smear_regge_cinf(alpha, theta) if use_regge else smear_cinf(alpha, theta, 1.0 - theta, spectral_order)
    fuv = dv / (s * at * au)
    us = S_uv_inf(s)[0]
    ut, uu = S_uv_inf(t), S_uv_inf(u)
    contact = us * (ut + uu) + ut * uu
    p = np.array([W.polynomial(name, s, at, au) for name in CHANNELS + list(PAIRS)])
    a = p * fuv
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        a[CHANNELS.index(ch)] += (inv * inv) * (C_EH_INF if ch.startswith("gg") else C_4PSI_INF) * contact
    return r, w, at, au, p, a


def kernel(alpha, order=128, spectral_order=16, use_regge=False):
    r, w, at, au, p, remainder = kernel_components(alpha, order, spectral_order, use_regge)
    s, t, u = alpha, -at, -au
    a = remainder.copy()
    pole = 1.0 / ((s - W.MU2) * (t - W.MU2) * (u - W.MU2))
    diagonal = s * s / (at + W.MU2)
    high = p[: len(CHANNELS)] / (s ** 4)
    correction = (high - 1.0) + (1.0 / (1.0 - W.MU2 / s) - 1.0) * high
    correction += high / (1.0 - W.MU2 / s) * (at - W.MU2) / (s + W.MU2 - at)
    a[: len(CHANNELS)] += diagonal * correction
    a[len(CHANNELS) :] += p[len(CHANNELS) :] * pole
    return r * math.sqrt(alpha), a * w / (8.0 * math.pi)


def phases(alpha, mass, b, order=128, spectral_order=16, integrands=None, use_regge=False, include_quantum_2pm=True):
    """Unified complex eikonal phase matrix delta_0^{C^inf} + delta_1^{2PM} + delta_2^{3PM,ACV}.

    Inputs: b in M_P^-1, mass in M_P.
    - 1PM + C^inf UV/contact: exact K_0(mu*b) + forward Hankel transform of non-pole remainder.
    - 2PM: massless classical 2PM = 0 (exact in 4D massless GR) + UV-regulated quantum 1-loop
      phase G_N^2 s / (pi (b^2 + M^-2)).
    - 3PM: exact 2-loop universal ACV/DHRV phase (2 G_N^3 s^2 / b^2) * [mu*b K_1(mu*b) - M*b K_1(M*b)],
      the exact 2D Hankel transform of G_N^3 s^2 ln((q^2 + M^2)/(q^2 + mu^2)).
    """
    q, a = kernel(alpha, order, spectral_order, use_regge=use_regge) if integrands is None else integrands
    b_arr = np.atleast_1d(np.asarray(b, dtype=float))
    b_m = b_arr * mass
    z = b_m[:, None] * q
    x = mass * mass
    s = alpha * x
    out = np.empty((len(b_arr), len(CHANNELS) + len(PAIRS)), dtype=complex)
    j0 = jv(0, z)
    out[:, : len(CHANNELS)] = x * (j0 @ a[: len(CHANNELS)].T)

    mu_b = math.sqrt(W.MU2) * b_m
    d_1pm = GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))
    d_2pm_q = (GN * GN * s) / (math.pi * (b_arr * b_arr + 1.0 / x)) if include_quantum_2pm else 0.0
    mub_k1 = np.where(mu_b > 700.0, 0.0, mu_b * k1(np.minimum(mu_b, 700.0)))
    mb_k1 = np.where(b_m > 700.0, 0.0, b_m * k1(np.minimum(b_m, 700.0)))
    d_3pm = (2.0 * (GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)
    out[:, : len(CHANNELS)] += (d_1pm + d_2pm_q + d_3pm)[:, None]

    for offset, nu in enumerate(ORDERS, len(CHANNELS)):
        out[:, offset] = x * (jv(nu, z) @ a[offset])
    return out


def coupled(values):
    block = np.zeros((len(values), 3, 3), dtype=values.dtype)
    for i, col in enumerate(DIAGONAL):
        block[:, i, i] = values[:, col]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(CHANNELS)):
        block[:, i, j] = block[:, j, i] = values[:, k]
    return block


def margin(values):
    return np.column_stack((values[:, : len(CHANNELS)], np.linalg.eigvalsh(coupled(values))[:, 0]))


def contraction(phase):
    blocks = coupled(phase)
    svals = np.array([np.linalg.svd(expm(2j * p), compute_uv=False)[0] for p in blocks])
    sing_excess = np.column_stack((np.expm1(-4.0 * phase[:, : len(CHANNELS)].imag), svals * svals - 1.0))
    scaled = margin(phase.imag) / np.maximum(1.0, np.max(np.abs(phase), axis=1))[:, None]
    return sing_excess, float(np.min(scaled))


def radius(e):
    return 2.0 * GN * e


def alpha_ladder():
    edges = np.array(DESIGN["e2"]["boundary_alphas"])
    offsets = np.array([-0.02, -0.01, -0.001, 0.0, 0.001, 0.01, 0.02])
    anchored = np.round((edges[:, None] * (1.0 + offsets)).ravel(), 12)
    geom = np.round(np.geomspace(1e-4, 1000.0, 82), 12)
    bump = np.round(np.linspace(0.9, 2.7, 19), 12)
    energy_pts = [round((0.01 / m) ** 2, 12) for m in ALL_MASSES if 1e-4 <= (0.01 / m) ** 2 <= 1000.0]
    return np.unique(np.r_[geom, bump, anchored, energy_pts, edges])


def impact_ladder():
    return np.unique(np.r_[np.geomspace(1.0, 10.0, 52), 1.0 + np.geomspace(1e-8, 0.01, 12)])
