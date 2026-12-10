"""Exact all-scale 5-field quartic copositivity & unit-sphere angular lower bound over all 32 quartics (R4)."""
from __future__ import annotations

import math
import numpy as np

import tensor_rge as tr
from verdict import PAIR_INDEX, check_five_field_copositivity

PORTAL_KEYS = tuple(k for _, _, k in PAIR_INDEX)
DIAG_NAMES = ("lH", "lS", "lPQ", "lP1", "lP2")
DIAG_IX = tuple(tr.IX[nm] for nm in DIAG_NAMES)

_I = tr.IX


def extract_five_field_bounds_vec(x: np.ndarray) -> tuple[list[float], dict[str, float]]:
    """Return conservative (diag5, portals10) lower-bound coefficients from a 67-state vector.

    Uses exact complex-Gram Cauchy-Schwarz overlap bounds on SU(2) doublet bilinears and Young's
    inequality on Phi1-Phi2 linear-in-overlap invariants (lP12_6, lP12_7, lHP12_{3,4}, lSP12, lPQP12).
    In the pinned operator basis, (H^dag Phi_i)^2 has zero coefficient; the certificate applies to
    this exact 32-quartic represented basis.
    """
    d0 = float(x[_I["lH"]])
    d1 = float(x[_I["lS"]])
    d2 = float(x[_I["lPQ"]])
    d3 = float(x[_I["lP1"]])
    d4 = float(x[_I["lP2"]])

    p_hs = float(x[_I["lHS"]])
    p_hpq = float(x[_I["lHPQ"]])
    p_spq = float(x[_I["lSPQ"]])

    p_hp1 = float(x[_I["lHP1_3"]]) + min(0.0, float(x[_I["lHP1_4"]]))
    p_sp1 = float(x[_I["lSP1"]])
    p_pqp1 = float(x[_I["lPQP1"]])

    p_hp2 = float(x[_I["lHP2_3"]]) + min(0.0, float(x[_I["lHP2_4"]]))
    p_sp2 = float(x[_I["lSP2"]])
    p_pqp2 = float(x[_I["lPQP2"]])

    l5_abs = math.hypot(float(x[_I["lP12_5r"]]), float(x[_I["lP12_5i"]]))
    p_p12 = float(x[_I["lP12_3"]]) + min(0.0, float(x[_I["lP12_4"]]) - l5_abs)

    b6 = math.hypot(float(x[_I["lP12_6r"]]), float(x[_I["lP12_6i"]]))
    b7 = math.hypot(float(x[_I["lP12_7r"]]), float(x[_I["lP12_7i"]]))
    d3 -= b6
    d4 -= b7
    p_p12 -= b6 + b7

    bh12 = (
        math.hypot(float(x[_I["lHP12_3r"]]), float(x[_I["lHP12_3i"]]))
        + math.hypot(float(x[_I["lHP12_4r"]]), float(x[_I["lHP12_4i"]]))
    )
    bs12 = math.hypot(float(x[_I["lSP12_r"]]), float(x[_I["lSP12_i"]]))
    bp12 = math.hypot(float(x[_I["lPQP12_r"]]), float(x[_I["lPQP12_i"]]))

    p_hp1 -= bh12
    p_hp2 -= bh12
    p_sp1 -= bs12
    p_sp2 -= bs12
    p_pqp1 -= bp12
    p_pqp2 -= bp12

    diag5 = [d0, d1, d2, d3, d4]
    portals10 = {
        "H_S": p_hs,
        "H_PQ": p_hpq,
        "S_PQ": p_spq,
        "H_Phi1": p_hp1,
        "S_Phi1": p_sp1,
        "PQ_Phi1": p_pqp1,
        "H_Phi2": p_hp2,
        "S_Phi2": p_sp2,
        "PQ_Phi2": p_pqp2,
        "Phi1_Phi2": p_p12,
    }
    return diag5, portals10


def active_phase_mask(phase_key: tuple) -> tuple[bool, bool, bool, bool, bool]:
    """Return active booleans for (H, S, PQ, Phi1, Phi2) from a tensor_rge phase key."""
    has_s, _nd, _nq, has_pq, has_p1, has_p2 = phase_key
    return (True, bool(has_s), bool(has_pq), bool(has_p1), bool(has_p2))


def certify_active_state(x: np.ndarray, phase_key: tuple) -> dict:
    """Certify strict copositivity and global unit-sphere V_4 lower bound on the active subspace."""
    mask = active_phase_mask(phase_key)
    d5, p10 = extract_five_field_bounds_vec(x)
    d_eff = [d5[i] if mask[i] else 1.0 for i in range(5)]
    p_eff = {
        key: (p10[key] if (mask[i] and mask[j]) else 0.0)
        for i, j, key in PAIR_INDEX
    }
    cert = check_five_field_copositivity(d_eff, p_eff)

    # Active-subspace-only Gershgorin row bounds and global unit-sphere bracket
    active_idx = [i for i in range(5) if mask[i]]
    active_diags = [d5[i] for i in active_idx]
    row_abs = {i: 0.0 for i in active_idx}
    for i, j, key in PAIR_INDEX:
        if mask[i] and mask[j] and p10[key] < 0.0:
            half = 0.5 * abs(p10[key])
            row_abs[i] += half
            row_abs[j] += half
    active_gersh_rows = [d5[i] - row_abs[i] for i in active_idx]
    if min(active_gersh_rows) > 0.0:
        unit_lb_active = 0.25 / sum(1.0 / b for b in active_gersh_rows)
    else:
        unit_lb_active = 0.25 * min(active_gersh_rows)
    unit_ub_active = 0.25 * min(active_diags)

    g_rat = cert["gershgorin_ratio"]
    active_margin = g_rat * (min(active_diags) if g_rat >= 0.0 else max(active_diags))
    cert["active_diagonals"] = active_diags
    cert["active_copositivity_margin"] = float(active_margin)
    cert["active_unit_sphere_V4_lower_bound"] = float(unit_lb_active)
    cert["active_unit_sphere_V4_upper_bound"] = float(unit_ub_active)
    cert["diag5_raw"] = d5
    cert["portals10_raw"] = p10
    cert["all_five_active"] = all(mask)
    return cert


def evaluate_exact_quartic_V4(x: np.ndarray, phi15: np.ndarray) -> float:
    """Evaluate exact 4th-order potential V_4(phi) in R^15 directly from tensor_rge basis."""
    h = phi15[0:4]
    s = float(phi15[4])
    p = phi15[5:7]
    p1 = phi15[7:11]
    p2 = phi15[11:15]

    rH = 0.5 * float(np.dot(h, h))
    rS = 0.5 * s * s
    rP = 0.5 * float(np.dot(p, p))
    r1 = 0.5 * float(np.dot(p1, p1))
    r2 = 0.5 * float(np.dot(p2, p2))

    def cdot(a, b):
        re = 0.5 * float(a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3])
        im = 0.5 * float(a[0] * b[2] - a[2] * b[0] + a[1] * b[3] - a[3] * b[1])
        return complex(re, im)

    h1 = cdot(h, p1)
    h2 = cdot(h, p2)
    z12 = cdot(p1, p2)

    val = (
        float(x[_I["lH"]]) * rH * rH
        + float(x[_I["lHS"]]) * rH * rS
        + float(x[_I["lS"]]) * rS * rS
        + float(x[_I["lPQ"]]) * rP * rP
        + float(x[_I["lHPQ"]]) * rH * rP
        + float(x[_I["lSPQ"]]) * rS * rP
        + float(x[_I["lP1"]]) * r1 * r1
        + float(x[_I["lHP1_3"]]) * rH * r1
        + float(x[_I["lHP1_4"]]) * (abs(h1) ** 2)
        + float(x[_I["lSP1"]]) * rS * r1
        + float(x[_I["lPQP1"]]) * rP * r1
        + float(x[_I["lP2"]]) * r2 * r2
        + float(x[_I["lHP2_3"]]) * rH * r2
        + float(x[_I["lHP2_4"]]) * (abs(h2) ** 2)
        + float(x[_I["lSP2"]]) * rS * r2
        + float(x[_I["lPQP2"]]) * rP * r2
        + float(x[_I["lP12_3"]]) * r1 * r2
        + float(x[_I["lP12_4"]]) * (abs(z12) ** 2)
        + float(x[_I["lP12_5r"]]) * (z12.real ** 2 - z12.imag ** 2)
        + float(x[_I["lP12_5i"]]) * (2.0 * z12.real * z12.imag)
        + 2.0 * r1 * (float(x[_I["lP12_6r"]]) * z12.real + float(x[_I["lP12_6i"]]) * z12.imag)
        + 2.0 * r2 * (float(x[_I["lP12_7r"]]) * z12.real + float(x[_I["lP12_7i"]]) * z12.imag)
        + 2.0 * rH * (float(x[_I["lHP12_3r"]]) * z12.real + float(x[_I["lHP12_3i"]]) * z12.imag)
        + 2.0 * float(x[_I["lHP12_4r"]]) * (h1.real * h2.real + h1.imag * h2.imag)
        + 2.0 * float(x[_I["lHP12_4i"]]) * (h1.real * h2.imag - h1.imag * h2.real)
        + 2.0 * rS * (float(x[_I["lSP12_r"]]) * z12.real + float(x[_I["lSP12_i"]]) * z12.imag)
        + 2.0 * rP * (float(x[_I["lPQP12_r"]]) * z12.real + float(x[_I["lPQP12_i"]]) * z12.imag)
    )
    return float(val)
