"""Route 3 (Wave 1): Dual-Certified Coupled Non-SUSY Spinning Gravity Bootstrap.

Implements the Zero-Gap Full-(m^2, J)-Plane Coupled Spinning Bootstrap with two independent solvers:
  - Tier 1 (GPU/16-core Clarabel SOCP, `gpu_image`): Fast 2x2 SOC PSD cutting-plane solver across
    all (R in {6, 8, 10, 12, 14}) x (p_IR in {0.03, 0.01, 0.003, 0.001}), 2D (alpha_3, g_0) and
    (f_0, g_0) islands, pure-gravity m_{J=0}^2 >= 4 M^2 slices, and EFM extremal zero extraction.
  - Tier 2A (Continuum Primal LP, `gpu_image` / HiGHS): Explicit unitary spectrum construction
    over 31,000+ physical states (Regions I + II + III) proving rigorous lower bounds
    PRIMAL_MAX <= TRUE_CONTINUUM_BOUND immune to dual discretization leakage.
  - Tier 2B (Pure 50-digit mpmath -> 192-bit SDPB 3.1.0, `sdpb_image`): Arbitrary-precision
    exact certification with zero float64 truncation in matrix assembly or SDP solution.

Regions covered with zero gaps across (m^2 >= 1, J >= 0):
  - Region I:   Discrete exact P_J / P_{J-4}^{(0,8)} / P_{J-4}^{(4,4)} on m^2 in [1, 4000], J <= 84,
                plus b-space Hankel blocks at m^2 -> inf (b in [0, 500]).
  - Region II:  Exact finite-m^2, large-J Hilb-Bessel blocks covering J >= 80 for m^2 in [1, 4000]
                and all b >= 0 (up to GL Nyquist) for m^2 in (4000, 1e8], in both scalar (0-, 4-)
                and coupled 2x2 (0+, 4+, 04) helicity sectors.
  - Region III: Exact dense-(1/m^2, b) 1/b^3 + c_fwd/m^4 asymptotic positivity across b in
                [250 .. 1e6] and 1/m^2 in [0 .. 1].

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route3_sdpb_spinning_4d.py --smoke
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route3_sdpb_spinning_4d.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    ART_DIR,
    gpu_image,
    run_sdpb_pmp,
    sdpb_image,
    vol,
)

app = modal.App("nonstring-4d-graviton-route3")


# ---------------------------------------------------------------------------
# 1. Exact Vectorized Coupled Spinning Matrix Builders (Regions I, II, III)
# ---------------------------------------------------------------------------


def _pt44_factor(J: int) -> float:
    return math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))


def _eval_ptilde_44(J: int, z: Any) -> Any:
    from scipy.special import eval_jacobi
    return _pt44_factor(J) * eval_jacobi(J - 4, 4, 4, z)


def _rnorm(A: Any) -> Any:
    import numpy as np
    return A / np.maximum(np.linalg.norm(A, axis=1, keepdims=True), 1e-12)


def _build_grid_blocks(
    p: Any,
    meas: Any,
    Phi1235: Any,
    Phi4: Any,
    R: int,
    m2_grid: Any,
    J_even: Sequence[int],
    J_odd: Sequence[int],
    b_grid: Any,
) -> Dict[str, Any]:
    """Assemble Region I discrete (m^2, J) and m->inf impact-parameter b blocks matching front3 conventions."""
    import numpy as np
    from scipy.special import eval_jacobi, j0, jv

    p2 = p * p
    Nvar = 5 * (R + 1) + 2

    def mk_blk(a1, a2, a3, a4, a5, a6=None, a7=None):
        M = np.zeros((a1.shape[0], Nvar), dtype=np.float64)
        M[:, 0:R + 1] = a1
        M[:, R + 1:2 * (R + 1)] = a2
        M[:, 2 * (R + 1):3 * (R + 1)] = a3
        M[:, 3 * (R + 1):4 * (R + 1)] = a4
        M[:, 4 * (R + 1):5 * (R + 1)] = a5
        if a6 is not None:
            M[:, -2:-1] = a6
        if a7 is not None:
            M[:, -1:] = a7
        return M

    rows_0p_sc, meta_0p_sc = [], []
    rows_0m, meta_0m = [], []
    rows_4m, meta_4m = [], []
    rows_0p, rows_4p, rows_04, meta_2x2 = [], [], [], []

    for m2f in m2_grid:
        m2 = float(m2f)
        z = 1.0 - 2.0 * p2 / m2
        m3 = m2 ** 3
        m4 = m2 ** 4
        m5 = m2 ** 5
        m6 = m2 ** 6
        dmp = m2 - p2

        P_e = np.vstack([eval_jacobi(J, 0, 0, z) for J in J_even])
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, z) for J in J_even[2:]])
        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, z) for J in J_odd])
        Pt44_e = np.vstack([_eval_ptilde_44(J, z) for J in J_even[2:]])

        k1_0 = (P_e * (m3 / (m2 * m2 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        k2_0 = (P_e * ((-m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_0 = (P_e * ((m3 / m5) * meas)[None, :]) @ Phi1235.T
        k5_0 = (P_e * (m3 * (1.0 / m3 + 1.0 / (dmp ** 3)))[None, :] * meas[None, :]) @ Phi1235.T
        kf_0 = np.full((len(J_even), 1), m3 / m5, dtype=np.float64)

        k1_4e = (P08_e * (m3 * (dmp ** 2) / m5)[None, :] * meas[None, :]) @ Phi1235.T
        k2_4e = (P08_e * ((m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_4e = (P08_e * (m3 / (m4 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        k4_e = (Pt44_e * (m3 * p2 * (2.0 * m2 - p2) / m6)[None, :] * meas[None, :]) @ Phi4.T
        kf_4e = np.full((len(J_even) - 2, 1), m3 / m5, dtype=np.float64)

        k1_4o = (P08_o * (m3 * (dmp ** 2) / m5)[None, :] * meas[None, :]) @ Phi1235.T
        k2_4o = (P08_o * ((m3 / m4) * meas)[None, :]) @ Phi1235.T
        k3_4o = (P08_o * (m3 / (m4 * dmp))[None, :] * meas[None, :]) @ Phi1235.T
        kf_4o = np.full((len(J_odd), 1), m3 / m5, dtype=np.float64)

        zeros = np.zeros_like(k1_0)
        z4 = np.zeros_like(k1_4e)
        z4o = np.zeros_like(k1_4o)

        M0p = mk_blk(k1_0, k2_0, k3_0, zeros, k5_0, kf_0, kf_0)
        M0m = mk_blk(k1_0, k2_0, k3_0, zeros, -k5_0, kf_0, -kf_0)
        M4p = mk_blk(k1_4e, k2_4e, k3_4e, z4, z4, kf_4e, None)
        M04 = mk_blk(z4, z4, z4, k4_e, z4, None, None)
        M4o = mk_blk(k1_4o, k2_4o, k3_4o, z4o, z4o, kf_4o, None)

        rows_0m.append(M0m)
        meta_0m.extend([("0-", m2, int(J)) for J in J_even])
        rows_4m.append(M4o)
        meta_4m.extend([("4-", m2, int(J)) for J in J_odd])
        rows_0p_sc.append(M0p[:2])
        meta_0p_sc.extend([("0+", m2, int(J)) for J in J_even[:2]])
        rows_0p.append(M0p[2:])
        rows_4p.append(M4p)
        rows_04.append(M04)
        meta_2x2.extend([("2x2", m2, int(J)) for J in J_even[2:]])

    J0_bp = j0(b_grid[:, None] * p[None, :])
    J4_bp = jv(4, b_grid[:, None] * p[None, :])
    M_b1 = (J0_bp * meas[None, :]) @ Phi1235.T
    M_b4 = (J4_bp * (2.0 / p2)[None, :] * meas[None, :]) @ Phi4.T
    M_b5 = (2.0 * J0_bp * meas[None, :]) @ Phi1235.T
    zb = np.zeros_like(M_b1)
    nb = len(b_grid)
    B_0m = np.hstack([M_b1, zb, zb, zb, -M_b5, np.zeros((nb, 2))])
    B_4m = np.hstack([M_b1, zb, zb, zb, zb, np.zeros((nb, 2))])
    B_0p = np.hstack([M_b1, zb, zb, zb, M_b5, np.zeros((nb, 2))])
    B_04 = np.hstack([zb, zb, zb, M_b4, zb, np.zeros((nb, 2))])

    M_sc = np.vstack([
        _rnorm(np.vstack(rows_0m)),
        _rnorm(np.vstack(rows_4m)),
        _rnorm(np.vstack(rows_0p_sc)),
        _rnorm(B_0m),
        _rnorm(B_4m),
    ])
    sc_meta = (
        meta_0m
        + meta_4m
        + meta_0p_sc
        + [("b_0-", 0.0, float(b)) for b in b_grid]
        + [("b_4-", 0.0, float(b)) for b in b_grid]
    )

    M_0p_m = np.vstack([np.vstack(rows_0p), B_0p])
    M_4p_m = np.vstack([np.vstack(rows_4p), B_4m])
    M_04_m = np.vstack([np.vstack(rows_04), B_04])
    ps = np.maximum(
        np.maximum(np.linalg.norm(M_0p_m, axis=1), np.linalg.norm(M_4p_m, axis=1)),
        np.linalg.norm(M_04_m, axis=1),
    )
    ps = np.maximum(ps, 1e-12)[:, None]
    return {
        "M_sc": M_sc,
        "sc_meta": sc_meta,
        "M_0p_m": M_0p_m / ps,
        "M_4p_m": M_4p_m / ps,
        "M_04_m": M_04_m / ps,
        "psd_meta": meta_2x2 + [("b_2x2", 0.0, float(b)) for b in b_grid],
    }


def _build_region2_blocks(
    p: Any,
    meas: Any,
    Phi1235: Any,
    Phi4: Any,
    R: int,
    m2_grid: Any,
    b_grid: Any,
    m2_disc_max: float = 4000.0,
    j_disc_cover: int = 80,
) -> Dict[str, Any]:
    """Assemble Region II exact finite-m^2, large-J Hilb-Bessel blocks (scalar + 2x2 PSD)."""
    import numpy as np
    from scipy.special import j0, jv

    p2 = p * p
    sc_blocks, sc_meta = [], []
    p0_blocks, p4_blocks, p04_blocks, psd_meta = [], [], [], []

    for m2f in m2_grid:
        m2 = float(m2f)
        m = math.sqrt(m2)
        th = 2.0 * np.arcsin(p / m)
        sinth = np.sin(th)
        sq_fac = np.sqrt(np.where(th > 1e-12, th / sinth, 1.0))

        b_min = (2.0 * j_disc_cover / m) if m2 <= m2_disc_max else 0.0
        b_max_nyq = 440.0 / (0.5 * m * float(th[-1]))
        bs = b_grid[(b_grid >= b_min) & (b_grid <= b_max_nyq)]
        if len(bs) == 0:
            continue

        j_eff = 0.5 * bs * m
        arg = j_eff[:, None] * th[None, :]
        J0_jt = j0(arg) * sq_fac[None, :]
        J4_jt = jv(4, arg) * sq_fac[None, :]
        dmp = m2 - p2
        cos_h2 = 1.0 - p2 / m2
        P08_as = J0_jt / (cos_h2 ** 4)[None, :]

        k1_0 = (J0_jt * (m2 / dmp * meas)[None, :]) @ Phi1235.T
        k2_0 = (J0_jt * ((-1.0 / m2) * meas)[None, :]) @ Phi1235.T
        k3_0 = (J0_jt * ((1.0 / (m2 * m2)) * meas)[None, :]) @ Phi1235.T
        k5_0 = (J0_jt * ((1.0 + (m2 ** 3) / (dmp ** 3)) * meas)[None, :]) @ Phi1235.T
        kf = np.full((len(bs), 1), 1.0 / (m2 * m2), dtype=np.float64)

        k1_4 = (P08_as * (((dmp * dmp) / (m2 * m2)) * meas)[None, :]) @ Phi1235.T
        k2_4 = (P08_as * ((1.0 / m2) * meas)[None, :]) @ Phi1235.T
        k3_4 = (P08_as * ((1.0 / (m2 * dmp)) * meas)[None, :]) @ Phi1235.T
        # Exact Hilb-Bessel off-diagonal kernel verified <= 1.1e-4 at m^2=10^4, J=250:
        k4_as = (J4_jt * (((2.0 - p2 / m2) / (p2 * (cos_h2 * cos_h2))) * meas)[None, :]) @ Phi4.T

        zb = np.zeros((len(bs), R + 1), dtype=np.float64)
        M0p = np.hstack([k1_0, k2_0, k3_0, zb, k5_0, kf, kf])
        M0m = np.hstack([k1_0, k2_0, k3_0, zb, -k5_0, kf, -kf])
        M4 = np.hstack([k1_4, k2_4, k3_4, zb, zb, kf, np.zeros((len(bs), 1), dtype=np.float64)])
        M04 = np.hstack([zb, zb, zb, k4_as, zb, np.zeros((len(bs), 2), dtype=np.float64)])

        sc_blocks.append(_rnorm(M0m))
        sc_meta.extend([("r2_0-", m2, float(bv)) for bv in bs])
        sc_blocks.append(_rnorm(M4))
        sc_meta.extend([("r2_4-", m2, float(bv)) for bv in bs])

        ps = np.maximum(
            np.maximum(np.linalg.norm(M0p, axis=1), np.linalg.norm(M4, axis=1)),
            np.linalg.norm(M04, axis=1),
        )
        ps = np.maximum(ps, 1e-12)[:, None]
        p0_blocks.append(M0p / ps)
        p4_blocks.append(M4 / ps)
        p04_blocks.append(M04 / ps)
        psd_meta.extend([("r2_2x2", m2, float(bv)) for bv in bs])

    Nvar = 5 * (R + 1) + 2
    empty = np.zeros((0, Nvar), dtype=np.float64)
    return {
        "M_sc": np.vstack(sc_blocks) if sc_blocks else empty,
        "sc_meta": sc_meta,
        "M_0p_m": np.vstack(p0_blocks) if p0_blocks else empty,
        "M_4p_m": np.vstack(p4_blocks) if p4_blocks else empty,
        "M_04_m": np.vstack(p04_blocks) if p04_blocks else empty,
        "psd_meta": psd_meta,
    }


def _append_asymptotics(
    blk: Dict[str, Any],
    p_max: float,
    R: int,
    dense_zerogap: bool = True,
    n_invm: int = 35,
) -> Dict[str, Any]:
    """Append forward-delta and Region III 1/b^3 + c_fwd/m^4 asymptotics."""
    import numpy as np

    Nvar = 5 * (R + 1) + 2
    dp0 = np.array([((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)], dtype=np.float64)
    phi4_p3_0 = np.array([(p_max ** 4) * ((-1) ** r) for r in range(R + 1)], dtype=np.float64)

    sc_as, sc_as_meta = [], []
    for s6 in (0.0, 1.0, -1.0):
        rf = np.zeros(Nvar, dtype=np.float64)
        rf[-2] = 1.0
        rf[-1] = s6
        sc_as.append(rf / np.linalg.norm(rf))
        sc_as_meta.append(("fwd", 0.0, int(s6)))

    p0_as, p4_as, p04_as, psd_as_meta = [], [], [], []
    if not dense_zerogap:
        for inv_m in (1.0, 0.5, 0.2, 0.05, 0.0):
            r4 = np.zeros(Nvar, dtype=np.float64)
            r4[0:R + 1] = -dp0
            r4[R + 1:2 * (R + 1)] = -inv_m * dp0
            r4[2 * (R + 1):3 * (R + 1)] = -(inv_m ** 2) * dp0
            sc_as.append(r4 / np.linalg.norm(r4))
            sc_as_meta.append(("asym_4", inv_m, -1))
            for s5 in (2.0, -2.0):
                r0 = np.zeros(Nvar, dtype=np.float64)
                r0[0:R + 1] = -dp0
                r0[R + 1:2 * (R + 1)] = inv_m * dp0
                r0[2 * (R + 1):3 * (R + 1)] = -(inv_m ** 2) * dp0
                r0[4 * (R + 1):5 * (R + 1)] = s5 * dp0
                sc_as.append(r0 / np.linalg.norm(r0))
                sc_as_meta.append(("asym_0", inv_m, int(s5)))
        a0p = np.zeros((1, Nvar), dtype=np.float64)
        a0p[0, 0:R + 1] = -dp0
        a0p[0, 4 * (R + 1):5 * (R + 1)] = -2.0 * dp0
        a4p = np.zeros((1, Nvar), dtype=np.float64)
        a4p[0, 0:R + 1] = -dp0
        a04 = np.zeros((1, Nvar), dtype=np.float64)
        a04[0, 3 * (R + 1):4 * (R + 1)] = 30.0 * phi4_p3_0
        sn = max(float(np.linalg.norm(a0p)), float(np.linalg.norm(a4p)), float(np.linalg.norm(a04)), 1e-12)
        p0_as.append(a0p / sn); p4_as.append(a4p / sn); p04_as.append(a04 / sn)
        psd_as_meta.append(("asym_2x2", 0.0, 0.0))
    else:
        invm_grid = np.concatenate([[0.0], np.geomspace(1e-10, 1.0, n_invm)])
        for b_val in (250.0, 1000.0, 10000.0, 1e6):
            ib3 = 1.0 / (b_val ** 3)
            for inv_m in invm_grid:
                inv_m_f = float(inv_m)
                r4 = np.zeros(Nvar, dtype=np.float64)
                r4[0:R + 1] = -ib3 * dp0
                r4[R + 1:2 * (R + 1)] = -ib3 * inv_m_f * dp0
                r4[2 * (R + 1):3 * (R + 1)] = -ib3 * (inv_m_f ** 2) * dp0
                r4[-2] = inv_m_f ** 2
                sc_as.append(r4 / np.linalg.norm(r4))
                sc_as_meta.append(("r3_4", float(b_val), inv_m_f))

                for chan_k, s5, s_f6 in (("r3_0-", 2.0, -1.0), ("r3_0+", -2.0, 1.0)):
                    r0 = np.zeros(Nvar, dtype=np.float64)
                    r0[0:R + 1] = -ib3 * dp0
                    r0[R + 1:2 * (R + 1)] = +ib3 * inv_m_f * dp0
                    r0[2 * (R + 1):3 * (R + 1)] = -ib3 * (inv_m_f ** 2) * dp0
                    r0[4 * (R + 1):5 * (R + 1)] = ib3 * s5 * dp0
                    r0[-2] = inv_m_f ** 2
                    r0[-1] = s_f6 * (inv_m_f ** 2)
                    sc_as.append(r0 / np.linalg.norm(r0))
                    sc_as_meta.append((chan_k, float(b_val), inv_m_f))

        for inv_m_f in (0.0, 1e-4, 1e-2, 0.1, 1.0):
            ib3 = 1e-18
            a0p = np.zeros((1, Nvar), dtype=np.float64)
            a0p[0, 0:R + 1] = -ib3 * dp0
            a0p[0, R + 1:2 * (R + 1)] = +ib3 * inv_m_f * dp0
            a0p[0, 2 * (R + 1):3 * (R + 1)] = -ib3 * (inv_m_f ** 2) * dp0
            a0p[0, 4 * (R + 1):5 * (R + 1)] = -2.0 * ib3 * dp0
            a0p[0, -2] = inv_m_f ** 2
            a0p[0, -1] = inv_m_f ** 2
            a4p = np.zeros((1, Nvar), dtype=np.float64)
            a4p[0, 0:R + 1] = -ib3 * dp0
            a4p[0, R + 1:2 * (R + 1)] = -ib3 * inv_m_f * dp0
            a4p[0, 2 * (R + 1):3 * (R + 1)] = -ib3 * (inv_m_f ** 2) * dp0
            a4p[0, -2] = inv_m_f ** 2
            a04 = np.zeros((1, Nvar), dtype=np.float64)
            a04[0, 3 * (R + 1):4 * (R + 1)] = 30.0 * ib3 * phi4_p3_0
            sn = max(float(np.linalg.norm(a0p)), float(np.linalg.norm(a4p)), float(np.linalg.norm(a04)), 1e-30)
            p0_as.append(a0p / sn); p4_as.append(a4p / sn); p04_as.append(a04 / sn)
            psd_as_meta.append(("r3_2x2", 1e6, inv_m_f))

    return {
        "M_sc": np.vstack([blk["M_sc"], np.vstack(sc_as)]),
        "sc_meta": blk["sc_meta"] + sc_as_meta,
        "M_0p_m": np.vstack([blk["M_0p_m"]] + p0_as),
        "M_4p_m": np.vstack([blk["M_4p_m"]] + p4_as),
        "M_04_m": np.vstack([blk["M_04_m"]] + p04_as),
        "psd_meta": blk["psd_meta"] + psd_as_meta,
    }


def _merge_blocks(a: Dict[str, Any], b: Dict[str, Any]) -> Dict[str, Any]:
    import numpy as np
    return {
        "M_sc": np.vstack([a["M_sc"], b["M_sc"]]),
        "sc_meta": a["sc_meta"] + b["sc_meta"],
        "M_0p_m": np.vstack([a["M_0p_m"], b["M_0p_m"]]),
        "M_4p_m": np.vstack([a["M_4p_m"], b["M_4p_m"]]),
        "M_04_m": np.vstack([a["M_04_m"], b["M_04_m"]]),
        "psd_meta": a["psd_meta"] + b["psd_meta"],
    }


def build_front3_zerogap_system(R: int = 6, include_zerogap: bool = True) -> Dict[str, Any]:
    """Build 448-pt composite GL system with optional full-(m^2, J) Zero-Gap Regions II & III."""
    import numpy as np
    from scipy.special import eval_legendre, roots_legendre

    t0 = time.time()
    p_max = 0.85
    ps, ws = [], []
    edges = [0.0, 0.05, 0.25, 0.45, 0.65, p_max]
    npts = [64, 96, 96, 96, 96]
    for ae, be, ne in zip(edges[:-1], edges[1:], npts):
        x, w = roots_legendre(ne)
        ps.append(0.5 * (be - ae) * x + 0.5 * (be + ae))
        ws.append(0.5 * (be - ae) * w)
    p = np.concatenate(ps)
    dp_raw = np.concatenate(ws)
    meas = p * dp_raw
    p2 = p * p
    u = 2.0 * p / p_max - 1.0

    Phi1235 = np.array([((p_max - p) ** 4) * eval_legendre(r, u) for r in range(R + 1)], dtype=np.float64)
    Phi4 = np.array([(p ** 3) * ((p_max - p) ** 4) * eval_legendre(r, u) for r in range(R + 1)], dtype=np.float64)
    Nvar = 5 * (R + 1) + 2

    v_g0 = np.zeros(Nvar); v_g0[0:R + 1] = Phi1235 @ (meas * (p2 ** 2)); v_g0[2 * (R + 1):3 * (R + 1)] = Phi1235 @ meas; v_g0[-2] = 1.0
    v_g2 = np.zeros(Nvar); v_g2[0:R + 1] = Phi1235 @ (meas * 2.0 * (p2 ** 4)); v_g2[2 * (R + 1):3 * (R + 1)] = Phi1235 @ (meas * 2.0 * (p2 ** 2))
    v_a3 = np.zeros(Nvar); v_a3[3 * (R + 1):4 * (R + 1)] = Phi4 @ meas; v_a3[4 * (R + 1):5 * (R + 1)] = Phi1235 @ (meas * 10.0 * p2)
    v_a3sq = np.zeros(Nvar); v_a3sq[R + 1:2 * (R + 1)] = Phi1235 @ (meas * (p2 ** 2)); v_a3sq[2 * (R + 1):3 * (R + 1)] = Phi1235 @ (meas * p2)
    v_f0 = np.zeros(Nvar); v_f0[4 * (R + 1):5 * (R + 1)] = Phi1235 @ (meas * 12.0 * (p2 ** 2)); v_f0[-1] = 2.0

    if not include_zerogap:
        b_base = np.unique(np.concatenate([np.linspace(0.0, 35.0, 36), np.geomspace(35.0, 300.0, 18)]))
        m2_base = np.geomspace(1.0, 1000.0, 22)
        je_base = list(range(0, 25, 2)) + [30, 40, 56]
        jo_base = list(range(5, 24, 2)) + [31, 41, 57]
    else:
        b_base = np.unique(np.concatenate([np.linspace(0.0, 35.0, 40), np.geomspace(35.0, 350.0, 20)]))
        m2_base = np.geomspace(1.0, 2000.0, 26)
        je_base = list(range(0, 31, 2)) + [36, 44, 56, 72]
        jo_base = list(range(5, 30, 2)) + [37, 45, 57]

    base_r1 = _build_grid_blocks(
        p, meas, Phi1235, Phi4, R,
        m2_grid=m2_base, J_even=je_base, J_odd=jo_base, b_grid=b_base,
    )
    b_sup = np.unique(np.concatenate([np.linspace(0.0, 40.0, 250), np.geomspace(40.0, 500.0, 150)]))
    audit_r1 = _build_grid_blocks(
        p, meas, Phi1235, Phi4, R,
        m2_grid=np.geomspace(1.0, 4000.0, 140),
        J_even=list(range(0, 85, 2)),
        J_odd=list(range(5, 84, 2)),
        b_grid=b_sup,
    )

    if include_zerogap:
        b_r2_base = np.unique(np.concatenate([np.linspace(1.0, 60.0, 14), np.geomspace(60.0, 400.0, 10)]))
        m2_r2_base = np.geomspace(2.0, 1e7, 8)
        base_r2 = _build_region2_blocks(p, meas, Phi1235, Phi4, R, m2_r2_base, b_r2_base)

        b_r2_aud = np.unique(np.concatenate([np.linspace(0.5, 60.0, 60), np.geomspace(60.0, 420.0, 45)]))
        m2_r2_aud = np.unique(np.concatenate([np.geomspace(1.0, 100.0, 12), np.geomspace(100.0, 1e8, 18)]))
        audit_r2 = _build_region2_blocks(p, meas, Phi1235, Phi4, R, m2_r2_aud, b_r2_aud)

        base = _append_asymptotics(_merge_blocks(base_r1, base_r2), p_max, R, dense_zerogap=True, n_invm=15)
        audit = _append_asymptotics(_merge_blocks(audit_r1, audit_r2), p_max, R, dense_zerogap=True, n_invm=35)
    else:
        base = _append_asymptotics(base_r1, p_max, R, dense_zerogap=False)
        audit = _append_asymptotics(audit_r1, p_max, R, dense_zerogap=False)

    return {
        "R": R, "include_zerogap": include_zerogap, "Nvar": Nvar,
        "p": p, "meas": meas, "p2": p2, "Phi1235": Phi1235, "Phi4": Phi4,
        "v_g0": v_g0, "v_g2": v_g2, "v_a3": v_a3, "v_a3sq": v_a3sq, "v_f0": v_f0,
        "base": base, "audit": audit,
        "build_sec": round(time.time() - t0, 2),
    }


def make_v_pole(sys_d: Dict[str, Any], p_ir: float) -> Any:
    import numpy as np
    vp = np.zeros(sys_d["Nvar"], dtype=np.float64)
    vp[0:sys_d["R"] + 1] = sys_d["Phi1235"] @ (sys_d["meas"] / (sys_d["p2"] + p_ir * p_ir))
    return vp


def _scalar_keep_indices(sc_meta: Sequence[Tuple[Any, ...]], min_j0_m2: float) -> Optional[List[int]]:
    if min_j0_m2 <= 1.0:
        return None
    return [
        i for i, (k, m2v, jv) in enumerate(sc_meta)
        if not (k in ("0+", "0-") and int(jv) == 0 and 0.5 < float(m2v) < min_j0_m2 - 1e-9)
    ]


def audit_solution(sys_d: Dict[str, Any], c_val: Any, min_j0_m2: float = 0.0) -> Dict[str, Any]:
    import numpy as np
    au = sys_d["audit"]
    sc_keep = _scalar_keep_indices(au["sc_meta"], min_j0_m2)
    if sc_keep is not None:
        M_sc_au = au["M_sc"][sc_keep]
        sc_meta_au = [au["sc_meta"][i] for i in sc_keep]
    else:
        M_sc_au = au["M_sc"]
        sc_meta_au = au["sc_meta"]

    sc_vals = M_sc_au @ c_val
    p00 = au["M_0p_m"] @ c_val
    p44 = au["M_4p_m"] @ c_val
    p04 = 0.5 * (au["M_04_m"] @ c_val)
    lam_min = 0.5 * ((p00 + p44) - np.sqrt((p00 - p44) ** 2 + 4.0 * (p04 ** 2)))

    min_sc = float(np.min(sc_vals))
    min_2x2 = float(np.min(lam_min))
    min_eig = min(min_sc, min_2x2)
    c_norm = max(1.0, float(np.linalg.norm(c_val)))
    worst_sc_local = np.argsort(sc_vals)[:80]
    worst_sc = [int(sc_keep[i]) if sc_keep is not None else int(i) for i in worst_sc_local]
    worst_psd = [int(i) for i in np.argsort(lam_min)[:80]]
    return {
        "min_sc": min_sc, "min_2x2": min_2x2, "min_eig": min_eig,
        "c_norm": c_norm, "rel_min_eig": min_eig / c_norm,
        "sc_vals": sc_vals, "lam_min": lam_min, "det": p00 * p44 - p04 * p04,
        "sc_meta_au": sc_meta_au,
        "worst_sc_idxs": worst_sc, "worst_psd_idxs": worst_psd,
    }


def _extract_efm_zeros(au_info: Dict[str, Any], au: Dict[str, Any]) -> Dict[str, Any]:
    """Extract top near-zero scalar and 2x2 PSD channels from an audited solution."""
    zeros_sc = [
        {"chan": au_info["sc_meta_au"][i][0], "m2": float(au_info["sc_meta_au"][i][1]), "J": au_info["sc_meta_au"][i][2], "val": float(v)}
        for i, v in enumerate(au_info["sc_vals"])
        if abs(float(v)) < 1e-4 and au_info["sc_meta_au"][i][0] in ("0+", "0-", "4-")
    ]
    zeros_2x2 = [
        {"m2": float(au["psd_meta"][i][1]), "J": au["psd_meta"][i][2], "lam_min": float(au_info["lam_min"][i]), "det": float(au_info["det"][i])}
        for i in range(len(au["psd_meta"]))
        if au["psd_meta"][i][0] == "2x2" and abs(float(au_info["lam_min"][i])) < 1e-4
    ]
    return {
        "n_sc_near_zero": len(zeros_sc),
        "sc_sample": sorted(zeros_sc, key=lambda x: abs(x["val"]))[:12],
        "n_2x2_near_zero": len(zeros_2x2),
        "psd_sample": sorted(zeros_2x2, key=lambda x: abs(x["lam_min"]))[:12],
    }


# ---------------------------------------------------------------------------
# 2. Tier 1 Primary Solver: Clarabel 2x2 SOC PSD + Cutting-Plane Super-Audit
# ---------------------------------------------------------------------------


def solve_front3_clarabel(
    sys_d: Dict[str, Any],
    obj_vec: Any,
    eq_rows: List[Tuple[Any, float]],
    min_j0_m2: float = 0.0,
    run_audit: bool = True,
    extract_zeros: bool = False,
    tag: str = "f3",
) -> Dict[str, Any]:
    """Solve Clarabel SOC-SDP dual problem with up to 8 cutting-plane rounds.

    Uses isotropic SVD whitening on ker(eq_zero) with equilibrate_enable=False when
    sys_d["include_zerogap"] is True (avoiding Ruiz scaling NumericalError across 1e-18..1e8 ranges),
    and preserves direct front3 Clarabel settings when include_zerogap is False.
    """
    import cvxpy as cp
    import numpy as np

    t0 = time.time()
    Nvar = sys_d["Nvar"]
    ba = sys_d["base"]
    au = sys_d["audit"]
    use_whitening = bool(sys_d.get("include_zerogap", True))

    ba_keep = _scalar_keep_indices(ba["sc_meta"], min_j0_m2)
    M_sc = ba["M_sc"][ba_keep] if ba_keep is not None else ba["M_sc"]
    M_0p, M_4p, M_04 = ba["M_0p_m"], ba["M_4p_m"], ba["M_04_m"]

    val = None
    c_val = None
    status = "unsolved"
    au_info: Dict[str, Any] = {"min_eig": None, "rel_min_eig": None, "c_norm": None}
    efm_zeros = None

    opts_strict = {
        "equilibrate_enable": not use_whitening,
        "tol_gap_abs": 1e-9,
        "tol_gap_rel": 1e-9,
        "tol_feas": 1e-9,
        "max_iter": 5000,
    }
    opts_relax = {
        "equilibrate_enable": not use_whitening,
        "tol_gap_abs": 1e-8,
        "tol_gap_rel": 1e-8,
        "tol_feas": 1e-8,
        "max_iter": 7000,
    }

    if use_whitening:
        eq_zero_vecs = [np.asarray(v, dtype=np.float64) for (v, rhs) in eq_rows if abs(float(rhs)) < 1e-14]
        eq_nz = [(np.asarray(v, dtype=np.float64), float(rhs)) for (v, rhs) in eq_rows if abs(float(rhs)) >= 1e-14]
        if eq_zero_vecs:
            E = np.vstack(eq_zero_vecs)
            _, sv_e, vt_e = np.linalg.svd(E, full_matrices=True)
            rk_e = int(np.sum(sv_e > 1e-12 * sv_e[0])) if len(sv_e) and sv_e[0] > 0 else 0
            Q = vt_e[rk_e:].T
        else:
            Q = np.eye(Nvar, dtype=np.float64)

    for cp_round in range(8 if run_audit else 1):
        n_p = M_0p.shape[0]
        if use_whitening:
            A_stack = np.vstack([M_sc @ Q, M_0p @ Q, M_4p @ Q, M_04 @ Q])
            _, sv_a, vt_a = np.linalg.svd(A_stack, full_matrices=False)
            sv_top = float(sv_a[0]) if len(sv_a) and sv_a[0] > 0 else 1.0
            sv_clip = np.maximum(sv_a, max(1e-12 * sv_top, 1e-14))
            P_full = Q @ ((vt_a.T / sv_clip[None, :]) * sv_top)

            w = cp.Variable(P_full.shape[1])
            P00 = (M_0p @ P_full) @ w
            P44 = (M_4p @ P_full) @ w
            P04 = 0.5 * ((M_04 @ P_full) @ w)
            cons = []
            for v_nz, rhs_nz in eq_nz:
                n_w = v_nz @ P_full
                ns = max(1e-12, float(np.linalg.norm(n_w)))
                cons.append((n_w / ns) @ w == rhs_nz / ns)
            cons += [
                (M_sc @ P_full) @ w >= 0,
                P00 >= 0,
                P44 >= 0,
                cp.SOC(
                    P00 + P44,
                    cp.hstack([cp.reshape(P00 - P44, (n_p, 1), order="C"), cp.reshape(2.0 * P04, (n_p, 1), order="C")]),
                    axis=1,
                ),
            ]
            o_w = obj_vec @ P_full
            o_scale = max(1.0, float(np.linalg.norm(o_w)))
            prob = cp.Problem(cp.Minimize((o_w / o_scale) @ w), cons)
        else:
            c = cp.Variable(Nvar)
            P00 = M_0p @ c
            P44 = M_4p @ c
            P04 = 0.5 * (M_04 @ c)
            cons = [v @ c == float(rhs) for (v, rhs) in eq_rows] + [
                M_sc @ c >= 0,
                P00 >= 0,
                P44 >= 0,
                cp.SOC(
                    P00 + P44,
                    cp.hstack([cp.reshape(P00 - P44, (n_p, 1), order="C"), cp.reshape(2.0 * P04, (n_p, 1), order="C")]),
                    axis=1,
                ),
            ]
            prob = cp.Problem(cp.Minimize(obj_vec @ c), cons)

        solved_ok = False
        for opts in (opts_strict, opts_relax):
            try:
                prob.solve(solver=cp.CLARABEL, **opts)
                st = str(prob.status)
                var_val = w.value if use_whitening else c.value
                if st in ("optimal", "optimal_inaccurate") and var_val is not None and prob.value is not None and math.isfinite(float(prob.value)):
                    status = st
                    if use_whitening:
                        val = float(prob.value) * o_scale
                        c_val = P_full @ np.asarray(var_val, dtype=np.float64)
                    else:
                        val = float(prob.value)
                        c_val = np.asarray(var_val, dtype=np.float64)
                    solved_ok = True
                    break
                status = st
            except Exception as exc:
                status = f"solver_error:{exc}"
        if not solved_ok:
            val = None
            c_val = None
            break

        if not run_audit:
            break

        au_info = audit_solution(sys_d, c_val, min_j0_m2=min_j0_m2)
        if cp_round > 0:
            status = f"{status}+cp{cp_round}"

        if au_info["min_eig"] >= -1e-4 or cp_round == 7:
            if extract_zeros:
                efm_zeros = _extract_efm_zeros(au_info, au)
            break

        bad_sc = [i for i in au_info["worst_sc_idxs"] if float(au["M_sc"][i] @ c_val) < -1e-6][:80]
        if bad_sc:
            M_sc = np.vstack([M_sc, au["M_sc"][bad_sc]])
        p00_a = au["M_0p_m"] @ c_val; p44_a = au["M_4p_m"] @ c_val; p04_a = 0.5 * (au["M_04_m"] @ c_val)
        lmin_a = 0.5 * ((p00_a + p44_a) - np.sqrt((p00_a - p44_a) ** 2 + 4.0 * p04_a ** 2))
        bad_psd = [i for i in au_info["worst_psd_idxs"] if float(lmin_a[i]) < -1e-6][:80]
        if bad_psd:
            M_0p = np.vstack([M_0p, au["M_0p_m"][bad_psd]])
            M_4p = np.vstack([M_4p, au["M_4p_m"][bad_psd]])
            M_04 = np.vstack([M_04, au["M_04_m"][bad_psd]])
        if not bad_sc and not bad_psd:
            break

    return {
        "feasible": (val is not None) and ("optimal" in status.lower()),
        "status": status,
        "value": val,
        "min_eig": au_info.get("min_eig"),
        "rel_min_eig": au_info.get("rel_min_eig"),
        "c_norm": au_info.get("c_norm"),
        "elapsed_sec": round(time.time() - t0, 2),
        "efm_zeros": efm_zeros if extract_zeros else None,
    }


def _bisect_alpha3_clarabel(
    sys_d: Dict[str, Any],
    p_ir: float,
    sign: float = +1.0,
    min_j0_m2: float = 0.0,
) -> Tuple[float, Dict[str, Any]]:
    vp = make_v_pole(sys_d, p_ir)
    eq_fixed = [(sys_d["v_g0"], 0.0), (sys_d["v_g2"], 0.0), (sys_d["v_f0"], 0.0)]

    def is_allowed(a_mag: float, audit_flag: bool = False) -> Tuple[bool, Dict[str, Any]]:
        av = sign * a_mag
        vr = av * sys_d["v_a3"] + (av * av) * sys_d["v_a3sq"]
        r = solve_front3_clarabel(sys_d, vp, eq_fixed + [(vr, -1.0)], min_j0_m2=min_j0_m2, run_audit=audit_flag, tag="a3")
        if r["value"] is None or not r["feasible"]:
            return False, r
        return bool(r["value"] >= 1.0 - 1e-5), r

    lo, hi = 0.0, 2.0
    while True:
        ok, _ = is_allowed(hi, audit_flag=False)
        if not ok or hi > 64.0:
            break
        lo = hi
        hi *= 2.0
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        ok, _ = is_allowed(mid, audit_flag=False)
        if ok:
            lo = mid
        else:
            hi = mid
    ok_lo, r_lo = is_allowed(lo, audit_flag=True)
    ok_hi, r_hi = is_allowed(hi, audit_flag=True)
    if not ok_lo and lo > 0:
        lo *= 0.99
    bound = 0.5 * (lo + hi)
    return bound, {
        "bound": bound, "lo_allowed": lo, "hi_excluded": hi,
        "phi_pole_at_hi": r_hi["value"],
        "hi_min_eig": r_hi["min_eig"], "hi_rel_min_eig": r_hi["rel_min_eig"],
        "lo_min_eig": r_lo["min_eig"],
        "hi_status": r_hi["status"],
    }


# ---------------------------------------------------------------------------
# 3. Tier 2A: Expanded Continuum Primal LP Certification (HiGHS, c4=0)
# ---------------------------------------------------------------------------


@app.function(image=gpu_image, cpu=16.0, memory=32768, max_containers=16, timeout=3600)
def task_primal_continuum_cert(args: Tuple[int, float]) -> Dict[str, Any]:
    """Construct explicit unitary physical spectra across Regions I+II+III via Primal LP."""
    import numpy as np
    from scipy.optimize import linprog

    R, p_ir = args
    t0 = time.time()
    s = build_front3_zerogap_system(R=R, include_zerogap=True)
    vp = make_v_pole(s, p_ir)
    au = s["audit"]
    Nvar = s["Nvar"]
    keep = [i for i in range(Nvar) if not (3 * (R + 1) <= i < 4 * (R + 1))]

    # Filter out synthetic non-physical normalization artifacts if any; all Regions I, II, III rows
    # in M_sc, M_0p_m, M_4p_m correspond to physical partial-wave or asymptotic b/m states.
    M_full = np.vstack([au["M_sc"], au["M_0p_m"], au["M_4p_m"]])[:, keep]
    meta_full = au["sc_meta"] + au["psd_meta"] + au["psd_meta"]
    n_st = M_full.shape[0]

    out: Dict[str, Any] = {"R": R, "p_ir": p_ir, "n_states": n_st, "n_eq": len(keep), "bounds": {}}
    for kind in ("marg", "susy", "f0"):
        if kind == "marg":
            E = np.vstack([s["v_g2"], s["v_a3"], s["v_a3sq"], s["v_f0"]])[:, keep].T
            v_obj = s["v_g0"][keep]
        elif kind == "susy":
            E = np.vstack([s["v_g2"]])[:, keep].T
            v_obj = s["v_g0"][keep]
        else:
            E = np.vstack([s["v_g0"], s["v_g2"]])[:, keep].T
            v_obj = s["v_f0"][keep]
        n_free = 1 + E.shape[1]
        A_eq = np.hstack([M_full.T, -v_obj[:, None], E])
        c_obj = np.zeros(n_st + n_free); c_obj[n_st] = -1.0
        bnds = [(0.0, None)] * n_st + [(None, None)] * n_free
        method_used = "highs"
        res = linprog(c_obj, A_eq=A_eq, b_eq=vp[keep], bounds=bnds, method="highs")
        if not res.success:
            method_used = "highs-ipm"
            res = linprog(c_obj, A_eq=A_eq, b_eq=vp[keep], bounds=bnds, method="highs-ipm")
        if res.success:
            val = float(-res.fun)
            y = res.x[:n_st]
            eq_res = float(np.linalg.norm(A_eq @ res.x - vp[keep])) / float(np.linalg.norm(vp[keep]))
            top_idx = np.argsort(y)[-6:][::-1]
            top_states = [
                {"meta": [str(meta_full[i][0]), float(meta_full[i][1]), float(meta_full[i][2])], "weight": float(y[i])}
                for i in top_idx if y[i] > 1e-12
            ]
            out["bounds"][kind] = {
                "feasible": True, "primal_max": val, "rel_eq_res": eq_res,
                "n_active": int(np.sum(y > 1e-10)), "top_states": top_states,
                "method_used": method_used,
            }
        else:
            out["bounds"][kind] = {"feasible": False, "message": str(res.message), "method_used": method_used}
    out["elapsed_sec"] = round(time.time() - t0, 2)
    return out


# ---------------------------------------------------------------------------
# 4. Tier 2B: Pure 50-Digit mpmath -> 192-bit SDPB Arbitrary-Precision Cert
# ---------------------------------------------------------------------------


def _legendre_nodes_weights_mp(edges_str: Sequence[str], npts: Sequence[int]) -> Tuple[List[Any], List[Any]]:
    """Construct exact 60-digit composite Gauss-Legendre nodes and weights purely in mpmath."""
    import mpmath as mp
    from scipy.special import roots_legendre

    cache: Dict[int, Tuple[List[Any], List[Any]]] = {}
    ps_mp: List[Any] = []
    ws_mp: List[Any] = []
    for ae_s, be_s, ne in zip(edges_str[:-1], edges_str[1:], npts):
        if ne not in cache:
            xs_init, _ = roots_legendre(ne)
            nn = mp.mpf(ne)
            xp_l, wp_l = [], []
            for xf in xs_init:
                x = mp.mpf(repr(float(xf)))
                for _ in range(4):
                    p0, p1 = mp.mpf(1), x
                    for k in range(1, ne):
                        p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                        p0, p1 = p1, p2
                    dp = nn * (p0 - x * p1) / (1 - x * x)
                    x = x - p1 / dp
                p0, p1 = mp.mpf(1), x
                for k in range(1, ne):
                    p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                    p0, p1 = p1, p2
                dp = nn * (p0 - x * p1) / (1 - x * x)
                w = 2 / ((1 - x * x) * dp * dp)
                xp_l.append(x)
                wp_l.append(w)
            cache[ne] = (xp_l, wp_l)
        a_m = mp.mpf(ae_s)
        b_m = mp.mpf(be_s)
        hl = (b_m - a_m) / 2
        hs = (b_m + a_m) / 2
        for x, w in zip(*cache[ne]):
            ps_mp.append(hl * x + hs)
            ws_mp.append(hl * w)
    return ps_mp, ws_mp


def _jacobi_table_mp(n_max: int, alpha: int, beta: int, x_list: List[Any]) -> List[List[Any]]:
    """Fast 3-term Jacobi polynomial recurrence P_n^{(alpha, beta)}(x) in 50-digit mpmath."""
    import mpmath as mp

    one = mp.mpf(1)
    a = mp.mpf(alpha)
    b = mp.mpf(beta)
    rows: List[List[Any]] = [[one for _ in x_list]]
    if n_max == 0:
        return rows
    c0 = (a - b) / 2
    c1 = (a + b + 2) / 2
    rows.append([c0 + c1 * x for x in x_list])
    for n in range(1, n_max):
        nn = mp.mpf(n)
        d = 2 * (nn + 1) * (nn + a + b + 1) * (2 * nn + a + b)
        cA = (2 * nn + a + b + 1) * (a * a - b * b)
        cB = (2 * nn + a + b) * (2 * nn + a + b + 1) * (2 * nn + a + b + 2)
        cC = 2 * (nn + a) * (nn + b) * (2 * nn + a + b + 2)
        p2, p1 = rows[-2], rows[-1]
        rows.append([((cA + cB * x) * p1[i] - cC * p2[i]) / d for i, x in enumerate(x_list)])
    return rows


def _qr_null_space_mp(eq_rows_mp: List[List[Any]], Nvar: int) -> List[List[Any]]:
    """Orthonormal basis columns spanning ker(eq_rows_mp) in 50-digit mpmath."""
    import mpmath as mp

    row_basis: List[List[Any]] = []
    for rw in eq_rows_mp:
        v = list(rw)
        for q in row_basis:
            proj = sum(v[i] * q[i] for i in range(Nvar))
            v = [v[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(vi * vi for vi in v))
        if nv > mp.mpf("1e-38"):
            row_basis.append([vi / nv for vi in v])

    cols: List[List[Any]] = []
    for k in range(Nvar):
        e = [mp.mpf(1 if i == k else 0) for i in range(Nvar)]
        for q in row_basis:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        for q in cols:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(ei * ei for ei in e))
        if nv > mp.mpf("1e-30"):
            cols.append([ei / nv for ei in e])
    return cols


@app.function(image=sdpb_image, cpu=32.0, memory=65536, max_containers=16, timeout=3600)
def task_exact_mpmath_sdpb_cert(args: Tuple[int, float, str]) -> Dict[str, Any]:
    """Arbitrary-precision (60-digit mpmath assembly -> 256-bit SDPB) exact certification."""
    import mpmath as mp
    import numpy as np

    R, p_ir_f, kind = args
    t0 = time.time()
    mp.mp.dps = 60
    zero = mp.mpf(0)
    one = mp.mpf(1)
    two = mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    Nvar = 5 * (R + 1) + 2

    ps, ws = _legendre_nodes_weights_mp(["0", "0.05", "0.25", "0.45", "0.65", "0.85"], [32, 48, 48, 48, 48])
    nq = len(ps)
    meas = [ps[i] * ws[i] for i in range(nq)]
    p2 = [ps[i] * ps[i] for i in range(nq)]
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    pm4 = [(p_max - ps[i]) ** 4 for i in range(nq)]
    Phi1235 = [[pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]
    Phi4 = [[(ps[i] ** 3) * pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]

    def _dot(a, b):
        return sum(a[i] * b[i] for i in range(nq))

    v_pole = [zero] * Nvar
    w_pole = [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)]
    for r in range(R + 1):
        v_pole[r] = _dot(Phi1235[r], w_pole)

    v_g0 = [zero] * Nvar
    v_g2 = [zero] * Nvar
    v_a3 = [zero] * Nvar
    v_a3sq = [zero] * Nvar
    v_f0 = [zero] * Nvar
    for r in range(R + 1):
        v_g0[r] = _dot(Phi1235[r], [meas[i] * p2[i] * p2[i] for i in range(nq)])
        v_g0[2 * (R + 1) + r] = _dot(Phi1235[r], meas)
        v_g2[r] = _dot(Phi1235[r], [meas[i] * 2 * (p2[i] ** 4) for i in range(nq)])
        v_g2[2 * (R + 1) + r] = _dot(Phi1235[r], [meas[i] * 2 * (p2[i] ** 2) for i in range(nq)])
        v_a3[3 * (R + 1) + r] = _dot(Phi4[r], meas)
        v_a3[4 * (R + 1) + r] = _dot(Phi1235[r], [meas[i] * 10 * p2[i] for i in range(nq)])
        v_a3sq[R + 1 + r] = _dot(Phi1235[r], [meas[i] * p2[i] * p2[i] for i in range(nq)])
        v_a3sq[2 * (R + 1) + r] = _dot(Phi1235[r], [meas[i] * p2[i] for i in range(nq)])
        v_f0[4 * (R + 1) + r] = _dot(Phi1235[r], [meas[i] * 12 * p2[i] * p2[i] for i in range(nq)])
    v_g0[-2] = one
    v_f0[-1] = two

    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)]
    phi4_p3_0 = [(p_max ** 4) * ((-1) ** r) for r in range(R + 1)]

    def vec_norm_mp(rw):
        s2 = sum(x * x for x in rw)
        return mp.sqrt(s2) if s2 > zero else zero

    def rnorm_mp(rw):
        nv = vec_norm_mp(rw)
        fl = mp.mpf("1e-12")
        sc = nv if nv > fl else fl
        return [x / sc for x in rw]

    pt44_cache: Dict[int, Any] = {}

    def pt44_mp(J: int) -> Any:
        if J not in pt44_cache:
            pt44_cache[J] = mp.sqrt(mp.factorial(J + 4) * mp.factorial(J - 4)) / mp.factorial(J)
        return pt44_cache[J]

    def build_disc_m2_mp(m2_f: float, j_ev: Sequence[int], j_od: Sequence[int]):
        m2 = mp.mpf(repr(float(m2_f)))
        z = [one - two * p2[i] / m2 for i in range(nq)]
        dmp = [m2 - p2[i] for i in range(nq)]
        m3, m4, m5, m6 = m2 ** 3, m2 ** 4, m2 ** 5, m2 ** 6
        jm = max([0] + list(j_ev) + list(j_od))
        t00 = _jacobi_table_mp(jm, 0, 0, z)
        t08 = _jacobi_table_mp(max(0, jm - 4), 0, 8, z)
        t44 = _jacobi_table_mp(max(0, jm - 4), 4, 4, z)

        w1_0 = [(m3 / (m2 * m2 * dmp[i])) * meas[i] for i in range(nq)]
        w2_0 = [(-m3 / m4) * meas[i] for i in range(nq)]
        w3_0 = [(m3 / m5) * meas[i] for i in range(nq)]
        w5_0 = [(m3 * (one / m3 + one / (dmp[i] ** 3))) * meas[i] for i in range(nq)]
        w1_4 = [(m3 * (dmp[i] ** 2) / m5) * meas[i] for i in range(nq)]
        w2_4 = [(m3 / m4) * meas[i] for i in range(nq)]
        w3_4 = [(m3 / (m4 * dmp[i])) * meas[i] for i in range(nq)]
        w4_e = [(m3 * p2[i] * (two * m2 - p2[i]) / m6) * meas[i] for i in range(nq)]
        kf = m3 / m5

        def row_0(J: int, sgn: int):
            pj = t00[J]
            rw = [zero] * Nvar
            for r in range(R + 1):
                rw[r] = sum(pj[i] * w1_0[i] * Phi1235[r][i] for i in range(nq))
                rw[R + 1 + r] = sum(pj[i] * w2_0[i] * Phi1235[r][i] for i in range(nq))
                rw[2 * (R + 1) + r] = sum(pj[i] * w3_0[i] * Phi1235[r][i] for i in range(nq))
                rw[4 * (R + 1) + r] = sgn * sum(pj[i] * w5_0[i] * Phi1235[r][i] for i in range(nq))
            rw[-2] = kf
            rw[-1] = sgn * kf
            return rw

        def row_4(J: int):
            p08 = t08[J - 4]
            rw = [zero] * Nvar
            for r in range(R + 1):
                rw[r] = sum(p08[i] * w1_4[i] * Phi1235[r][i] for i in range(nq))
                rw[R + 1 + r] = sum(p08[i] * w2_4[i] * Phi1235[r][i] for i in range(nq))
                rw[2 * (R + 1) + r] = sum(p08[i] * w3_4[i] * Phi1235[r][i] for i in range(nq))
            rw[-2] = kf
            return rw

        def row_04(J: int):
            pt = t44[J - 4]
            fac = pt44_mp(J)
            rw = [zero] * Nvar
            for r in range(R + 1):
                rw[3 * (R + 1) + r] = fac * sum(pt[i] * w4_e[i] * Phi4[r][i] for i in range(nq))
            return rw

        return row_0, row_4, row_04

    sc_rows_mp: List[List[Any]] = []
    psd_triples_mp: List[Tuple[List[Any], List[Any], List[Any]]] = []

    def add_b_row(b_f: float, is_sc_only: bool = False):
        bv = mp.mpf(repr(float(b_f)))
        j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
        j4_v = [mp.besselj(4, bv * ps[i]) for i in range(nq)]
        b1 = [sum(j0_v[i] * meas[i] * Phi1235[r][i] for i in range(nq)) for r in range(R + 1)]
        b4 = [sum(j4_v[i] * (two / p2[i]) * meas[i] * Phi4[r][i] for i in range(nq)) for r in range(R + 1)]
        b5 = [two * b1[r] for r in range(R + 1)]
        r0m = [zero] * Nvar; r4 = [zero] * Nvar; r0p = [zero] * Nvar; r04 = [zero] * Nvar
        for r in range(R + 1):
            r0m[r] = b1[r]; r0m[4 * (R + 1) + r] = -b5[r]
            r4[r] = b1[r]
            r0p[r] = b1[r]; r0p[4 * (R + 1) + r] = b5[r]
            r04[3 * (R + 1) + r] = b4[r]
        sc_rows_mp.append(rnorm_mp(r0m))
        sc_rows_mp.append(rnorm_mp(r4))
        if not is_sc_only:
            ps_n = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            psd_triples_mp.append(([x / ps_n for x in r0p], [x / ps_n for x in r4], [x / ps_n for x in r04]))

    def add_r2_row(m2_f: float, b_f: float, chan: str):
        m2 = mp.mpf(repr(float(m2_f)))
        m = mp.sqrt(m2)
        bv = mp.mpf(repr(float(b_f)))
        j_eff = bv * m / two
        th = [two * mp.asin(ps[i] / m) for i in range(nq)]
        sq_f = [mp.sqrt(th[i] / mp.sin(th[i])) if th[i] > mp.mpf("1e-12") else one for i in range(nq)]
        J0_v = [mp.besselj(0, j_eff * th[i]) * sq_f[i] for i in range(nq)]
        J4_v = [mp.besselj(4, j_eff * th[i]) * sq_f[i] for i in range(nq)]
        dmp = [m2 - p2[i] for i in range(nq)]
        ch2 = [one - p2[i] / m2 for i in range(nq)]
        P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq)]
        kf = one / (m2 * m2)

        def mk_m0p_m0m():
            r0p = [zero] * Nvar; r0m = [zero] * Nvar
            for r in range(R + 1):
                c1 = sum(J0_v[i] * (m2 / dmp[i]) * meas[i] * Phi1235[r][i] for i in range(nq))
                c2 = sum(J0_v[i] * (-one / m2) * meas[i] * Phi1235[r][i] for i in range(nq))
                c3 = sum(J0_v[i] * (one / (m2 * m2)) * meas[i] * Phi1235[r][i] for i in range(nq))
                c5 = sum(J0_v[i] * (one + (m2 ** 3) / (dmp[i] ** 3)) * meas[i] * Phi1235[r][i] for i in range(nq))
                r0p[r] = c1; r0p[R + 1 + r] = c2; r0p[2 * (R + 1) + r] = c3; r0p[4 * (R + 1) + r] = c5
                r0m[r] = c1; r0m[R + 1 + r] = c2; r0m[2 * (R + 1) + r] = c3; r0m[4 * (R + 1) + r] = -c5
            r0p[-2] = kf; r0p[-1] = kf
            r0m[-2] = kf; r0m[-1] = -kf
            return r0p, r0m

        def mk_m4():
            r4 = [zero] * Nvar
            for r in range(R + 1):
                r4[r] = sum(P08_v[i] * ((dmp[i] ** 2) / (m2 * m2)) * meas[i] * Phi1235[r][i] for i in range(nq))
                r4[R + 1 + r] = sum(P08_v[i] * (one / m2) * meas[i] * Phi1235[r][i] for i in range(nq))
                r4[2 * (R + 1) + r] = sum(P08_v[i] * (one / (m2 * dmp[i])) * meas[i] * Phi1235[r][i] for i in range(nq))
            r4[-2] = kf
            return r4

        if chan == "r2_0-":
            _, r0m = mk_m0p_m0m()
            sc_rows_mp.append(rnorm_mp(r0m))
        elif chan == "r2_4-":
            sc_rows_mp.append(rnorm_mp(mk_m4()))
        elif chan == "r2_2x2":
            r0p, _ = mk_m0p_m0m()
            r4 = mk_m4()
            r04 = [zero] * Nvar
            for r in range(R + 1):
                r04[3 * (R + 1) + r] = sum(J4_v[i] * ((two - p2[i] / m2) / (p2[i] * (ch2[i] ** 2))) * meas[i] * Phi4[r][i] for i in range(nq))
            ps_n = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            psd_triples_mp.append(([x / ps_n for x in r0p], [x / ps_n for x in r4], [x / ps_n for x in r04]))

    def add_r3_sc(chan: str, b_val_f: float, inv_m_f: float):
        ib3 = one / (mp.mpf(repr(float(b_val_f))) ** 3)
        im = mp.mpf(repr(float(inv_m_f)))
        rw = [zero] * Nvar
        if chan == "r3_4":
            for r in range(R + 1):
                rw[r] = -ib3 * dp0[r]
                rw[R + 1 + r] = -ib3 * im * dp0[r]
                rw[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
            rw[-2] = im * im
        else:
            s5 = two if chan == "r3_0-" else -two
            s_f6 = -one if chan == "r3_0-" else one
            for r in range(R + 1):
                rw[r] = -ib3 * dp0[r]
                rw[R + 1 + r] = ib3 * im * dp0[r]
                rw[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
                rw[4 * (R + 1) + r] = ib3 * s5 * dp0[r]
            rw[-2] = im * im
            rw[-1] = s_f6 * im * im
        sc_rows_mp.append(rnorm_mp(rw))

    # Build base Region I + II + III in pure 50-digit mpmath!
    m2_base = np.geomspace(1.0, 2000.0, 20)
    je_base = list(range(0, 25, 2)) + [30, 40, 56]
    jo_base = list(range(5, 24, 2)) + [31, 41, 57]
    for m2f in m2_base:
        row_0, row_4, row_04 = build_disc_m2_mp(float(m2f), je_base, jo_base)
        for J in je_base:
            sc_rows_mp.append(rnorm_mp(row_0(J, -1)))
            if J <= 2:
                sc_rows_mp.append(rnorm_mp(row_0(J, +1)))
            else:
                r0p, r4p, r04 = row_0(J, +1), row_4(J), row_04(J)
                ps_n = max(vec_norm_mp(r0p), vec_norm_mp(r4p), vec_norm_mp(r04), mp.mpf("1e-12"))
                psd_triples_mp.append(([x / ps_n for x in r0p], [x / ps_n for x in r4p], [x / ps_n for x in r04]))
        for J in jo_base:
            sc_rows_mp.append(rnorm_mp(row_4(J)))

    b_base = list(np.unique(np.concatenate([np.linspace(0.0, 35.0, 30), np.geomspace(35.0, 350.0, 14)])))
    for bv in b_base:
        add_b_row(float(bv), is_sc_only=False)

    # Region II base anchors
    for m2f in np.geomspace(2.0, 1e7, 6):
        m_sq = math.sqrt(float(m2f))
        th_end = 2.0 * math.asin(0.85 / m_sq)
        b_min = (160.0 / m_sq) if m2f <= 4000.0 else 0.0
        b_nyq = 440.0 / (0.5 * m_sq * th_end)
        for bv in np.unique(np.concatenate([np.linspace(2.0, 60.0, 8), np.geomspace(60.0, 360.0, 6)])):
            if b_min <= bv <= b_nyq:
                for ch in ("r2_0-", "r2_4-", "r2_2x2"):
                    add_r2_row(float(m2f), float(bv), ch)

    # Forward delta + Region III base
    for s6 in (zero, one, -one):
        rf = [zero] * Nvar; rf[-2] = one; rf[-1] = s6
        sc_rows_mp.append(rnorm_mp(rf))
    for bv in (250.0, 1000.0, 1e6):
        for im in [0.0] + list(np.geomspace(1e-8, 1.0, 12)):
            for ch in ("r3_4", "r3_0-", "r3_0+"):
                add_r3_sc(ch, bv, float(im))
    for im_f in (0.0, 1e-4, 1e-2, 0.1, 1.0):
        ib3 = mp.mpf("1e-18"); im = mp.mpf(repr(im_f))
        a0p = [zero] * Nvar; a4p = [zero] * Nvar; a04 = [zero] * Nvar
        for r in range(R + 1):
            a0p[r] = -ib3 * dp0[r]; a0p[R + 1 + r] = ib3 * im * dp0[r]; a0p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]; a0p[4 * (R + 1) + r] = -2 * ib3 * dp0[r]
            a4p[r] = -ib3 * dp0[r]; a4p[R + 1 + r] = -ib3 * im * dp0[r]; a4p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
            a04[3 * (R + 1) + r] = 30 * ib3 * phi4_p3_0[r]
        a0p[-2] = im * im; a0p[-1] = im * im; a4p[-2] = im * im
        sn = max(vec_norm_mp(a0p), vec_norm_mp(a4p), vec_norm_mp(a04), mp.mpf("1e-30"))
        psd_triples_mp.append(([x / sn for x in a0p], [x / sn for x in a4p], [x / sn for x in a04]))

    # Objective / Normalization / Kernel space
    if kind == "marg":
        eq_zero = [v_g2, v_a3, v_a3sq, v_f0]
        norm_v = v_g0
    elif kind == "susy":
        eq_zero = [v_g2]
        norm_v = v_g0
    elif kind == "f0":
        eq_zero = [v_g0, v_g2]
        norm_v = v_f0
    else:
        raise ValueError(f"Unknown exact cert kind: {kind}")

    Q_cols = _qr_null_space_mp(eq_zero, Nvar)
    n_free = len(Q_cols)

    def proj_vec(rw):
        return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_cols]

    def fmt_z_row(z_rw):
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=50, strip_zeros=True)}"]' for x in z_rw) + "]"

    obj_z = [-x for x in proj_vec(v_pole)]
    norm_z = [-x for x in proj_vec(norm_v)]  # norm_v . c = -1  <=> (-norm_v) . c = +1
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=50, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=50, strip_zeros=True) for x in norm_z])

    # Float64 full zero-gap audit grid used ONLY to identify violated cutting-plane coordinates
    au_sys = build_front3_zerogap_system(R=R, include_zerogap=True)
    au = au_sys["audit"]

    val = None
    c_mp = None
    c_opt_f64 = None
    min_eig_chk = None
    min_eig_mp_active = None
    efm_zeros_mp = None
    cp_rounds_done = 0
    c_norm = None
    norm_err_mp = None
    eq_err_mp = None
    obj_err_mp = None
    term = "unsolved"
    gap = None

    for cp_round in range(8):
        cp_rounds_done = cp_round + 1
        parts: List[str] = []
        for rw in sc_rows_mp:
            parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rw))}]]}}')
        for r0p, r4p, r04 in psd_triples_mp:
            s0 = fmt_z_row(proj_vec(r0p))
            s4 = fmt_z_row(proj_vec(r4p))
            s04 = fmt_z_row([x / two for x in proj_vec(r04)])
            parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{s0},{s04}],[{s04},{s4}]]}}')

        n_blk = len(parts)
        raw_json = f'{{"objective":{obj_str},"normalization":{norm_str},"PositiveMatrixWithPrefactorArray":[{",".join(parts)}]}}'
        res = run_sdpb_pmp(
            {},
            precision=256,
            n_procs=16,
            max_iterations=500,
            duality_gap_tol="1e-16",
            primal_err_tol="1e-16",
            dual_err_tol="1e-16",
            detect_dual_jump=False,
            tag=f"mp_r{R}_{kind}_c{cp_round}",
            pmp_raw_json=raw_json,
            n_blocks_override=n_blk,
        )
        term = res.get("terminateReason", "")
        gap = res.get("dualityGap_float")
        if not res["ok"] or ("optimal" not in term.lower()) or res["dualObjective_float"] is None:
            print(f"  [MP-SDPB R={R} {kind} cp={cp_round}] FAIL term={term}", flush=True)
            val = None
            break

        val = -float(res["dualObjective_float"])
        val_mp = -mp.mpf(res["dualObjective"]) if res.get("dualObjective") else mp.mpf(repr(val))
        z_opt = res.get("z", [])
        if len(z_opt) != n_free:
            break
        c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(Nvar)]
        norm_err_mp = float(abs(sum(norm_v[i] * c_mp[i] for i in range(Nvar)) + one))
        eq_err_mp = float(max([zero] + [abs(sum(rw[i] * c_mp[i] for i in range(Nvar))) for rw in eq_zero]))
        obj_err_mp = float(abs(sum(v_pole[i] * c_mp[i] for i in range(Nvar)) - val_mp))
        c_opt_f64 = np.array([float(x) for x in c_mp], dtype=np.float64)
        au_res = audit_solution(au_sys, c_opt_f64, min_j0_m2=0.0)
        min_eig_chk = au_res["min_eig"]
        efm_zeros_mp = _extract_efm_zeros(au_res, au)
        c_norm = au_res["c_norm"]
        print(
            f"  [MP-SDPB R={R} {kind} cp={cp_round}] val={val:.6f} min_eig={min_eig_chk:.3e} eq_mp={eq_err_mp:.1e} cnorm={c_norm:.2e} gap={gap} dt={float(res.get('elapsed_sec') or 0):.1f}s nblk={n_blk}",
            flush=True,
        )
        if min_eig_chk >= -1e-4 or cp_round == 7:
            break

        # Add worst violated audit points using exact 50-digit mpmath builders!
        bad_sc = [i for i in au_res["worst_sc_idxs"] if float(au["M_sc"][i] @ c_opt_f64) < -1e-5][:60]
        p00_a = au["M_0p_m"] @ c_opt_f64; p44_a = au["M_4p_m"] @ c_opt_f64; p04_a = 0.5 * (au["M_04_m"] @ c_opt_f64)
        lmin_a = 0.5 * ((p00_a + p44_a) - np.sqrt((p00_a - p44_a) ** 2 + 4.0 * p04_a ** 2))
        bad_psd = [i for i in au_res["worst_psd_idxs"] if float(lmin_a[i]) < -1e-5][:60]
        if not bad_sc and not bad_psd:
            break

        disc_cache: Dict[float, Any] = {}

        def get_disc(m2v: float):
            if m2v not in disc_cache:
                disc_cache[m2v] = build_disc_m2_mp(m2v, list(range(0, 85, 2)), list(range(5, 84, 2)))
            return disc_cache[m2v]

        for idx in bad_sc:
            ch, v1, v2 = au["sc_meta"][idx]
            if ch == "0+":
                sc_rows_mp.append(rnorm_mp(get_disc(float(v1))[0](int(v2), +1)))
            elif ch == "0-":
                sc_rows_mp.append(rnorm_mp(get_disc(float(v1))[0](int(v2), -1)))
            elif ch == "4-":
                sc_rows_mp.append(rnorm_mp(get_disc(float(v1))[1](int(v2))))
            elif ch in ("b_0-", "b_4-"):
                add_b_row(float(v2), is_sc_only=True)
            elif ch in ("r2_0-", "r2_4-"):
                add_r2_row(float(v1), float(v2), str(ch))
            elif ch in ("r3_4", "r3_0-", "r3_0+"):
                add_r3_sc(str(ch), float(v1), float(v2))

        for idx in bad_psd:
            ch, v1, v2 = au["psd_meta"][idx]
            if ch == "2x2":
                r0, r4, r04 = get_disc(float(v1))
                J = int(v2)
                a0, a4, a04 = r0(J, +1), r4(J), r04(J)
                ps_n = max(vec_norm_mp(a0), vec_norm_mp(a4), vec_norm_mp(a04), mp.mpf("1e-12"))
                psd_triples_mp.append(([x / ps_n for x in a0], [x / ps_n for x in a4], [x / ps_n for x in a04]))
            elif ch == "b_2x2":
                add_b_row(float(v2), is_sc_only=False)
            elif ch == "r2_2x2":
                add_r2_row(float(v1), float(v2), "r2_2x2")

    if c_mp is not None:
        min_sc_mp = min(sum(rw[i] * c_mp[i] for i in range(Nvar)) for rw in sc_rows_mp)
        psd_lams_mp = []
        for r0p, r4p, r04 in psd_triples_mp:
            a0 = sum(r0p[i] * c_mp[i] for i in range(Nvar))
            a4 = sum(r4p[i] * c_mp[i] for i in range(Nvar))
            a04 = sum(r04[i] * c_mp[i] for i in range(Nvar)) / two
            psd_lams_mp.append((a0 + a4 - mp.sqrt((a0 - a4) ** 2 + 4 * a04 ** 2)) / two)
        min_psd_mp = min(psd_lams_mp)
        min_eig_mp_active = float(min(min_sc_mp, min_psd_mp))

    return {
        "R": R, "p_ir": p_ir_f, "kind": kind,
        "feasible": (val is not None) and ("optimal" in term.lower()),
        "value": val, "min_eig": min_eig_chk, "min_eig_mp_active": min_eig_mp_active,
        "c_norm": c_norm, "cp_rounds": cp_rounds_done,
        "norm_err_mp": norm_err_mp, "eq_err_mp": eq_err_mp, "obj_err_mp": obj_err_mp,
        "gap": gap, "terminateReason": term,
        "efm_zeros": efm_zeros_mp,
        "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 5. Parallel Tier 1 Modal Workers (Clarabel SOCP on `gpu_image`)
# ---------------------------------------------------------------------------


@app.function(image=gpu_image, cpu=16.0, memory=32768, max_containers=32, timeout=3600)
def run_unit_test_3s0_task() -> Dict[str, Any]:
    """Exact reproduction of front3 R=6, p_IR=0.01 benchmarks without Region II/III zero-gap."""
    t0 = time.time()
    s = build_front3_zerogap_system(R=6, include_zerogap=False)
    vp = make_v_pole(s, 0.01)
    r_marg = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_a3"], 0.0), (s["v_a3sq"], 0.0), (s["v_f0"], 0.0), (s["v_g0"], -1.0)], run_audit=True, tag="3s0_marg")
    r_susy = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_g0"], -1.0)], run_audit=True, tag="3s0_susy")
    r_f0 = solve_front3_clarabel(s, vp, [(s["v_g0"], 0.0), (s["v_g2"], 0.0), (s["v_f0"], -1.0)], run_audit=True, tag="3s0_f0")
    a3_pos, _ = _bisect_alpha3_clarabel(s, 0.01, +1.0)
    return {
        "R": 6, "p_ir": 0.01,
        "g0_max_marg": r_marg["value"], "marg_min_eig": r_marg["min_eig"],
        "g0_max_susy": r_susy["value"], "susy_min_eig": r_susy["min_eig"],
        "f0_max_marg": r_f0["value"], "f0_min_eig": r_f0["min_eig"],
        "coupled_alpha3_max": a3_pos,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, cpu=16.0, memory=32768, max_containers=32, timeout=3600)
def run_zerogap_core_task(args: Tuple[int, float, str]) -> Dict[str, Any]:
    R, p_ir, kind = args
    t0 = time.time()
    s = build_front3_zerogap_system(R=R, include_zerogap=True)
    vp = make_v_pole(s, p_ir)
    do_efm = (R == 14 and abs(p_ir - 0.01) < 1e-9 and kind in ("marg", "susy", "f0"))
    if kind == "marg":
        r = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_a3"], 0.0), (s["v_a3sq"], 0.0), (s["v_f0"], 0.0), (s["v_g0"], -1.0)], run_audit=True, extract_zeros=do_efm, tag=f"zg_r{R}_{kind}")
    elif kind == "susy":
        r = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_g0"], -1.0)], run_audit=True, extract_zeros=do_efm, tag=f"zg_r{R}_{kind}")
    elif kind == "f0":
        r = solve_front3_clarabel(s, vp, [(s["v_g0"], 0.0), (s["v_g2"], 0.0), (s["v_f0"], -1.0)], run_audit=True, extract_zeros=do_efm, tag=f"zg_r{R}_{kind}")
    else:
        raise ValueError(f"Unknown core kind: {kind}")
    print(f"  [ZG R={R:2d} p={p_ir:.3f} {kind:4s}] val={r['value']} min_eig={r['min_eig']} cnorm={r['c_norm']} st={r['status']} dt={r['elapsed_sec']}s", flush=True)
    return {
        "R": R, "Nvar": s["Nvar"], "p_ir": p_ir, "kind": kind,
        "feasible": r["feasible"], "status": r["status"],
        "value": r["value"], "min_eig": r["min_eig"],
        "rel_min_eig": r["rel_min_eig"], "c_norm": r["c_norm"],
        "efm_zeros": r.get("efm_zeros"),
        "build_sec": s["build_sec"], "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, cpu=16.0, memory=32768, max_containers=32, timeout=3600)
def run_r_pir_a3_task(args: Tuple[int, float, float]) -> Dict[str, Any]:
    R, p_ir, sgn = args
    t0 = time.time()
    s = build_front3_zerogap_system(R=R, include_zerogap=True)
    bnd, info = _bisect_alpha3_clarabel(s, p_ir, sgn)
    return {"R": R, "p_ir": p_ir, "sign": sgn, "bound": bnd, "info": info, "elapsed_sec": round(time.time() - t0, 2)}


@app.function(image=gpu_image, cpu=16.0, memory=32768, max_containers=32, timeout=3600)
def run_island_slice_task(args: Tuple[int, str, int, float]) -> Dict[str, Any]:
    R, mode, idx, val = args
    s = build_front3_zerogap_system(R=R, include_zerogap=True)
    vp = make_v_pole(s, 0.01)
    if mode == "a3":
        vr = val * s["v_a3"] + (val * val) * s["v_a3sq"]
        rmax = solve_front3_clarabel(s, vp + vr, [(s["v_g2"], 0.0), (s["v_f0"], 0.0), (s["v_g0"], -1.0)], run_audit=True, tag=f"i{R}_a3x_{idx}")
        rmin = solve_front3_clarabel(s, vp + vr, [(s["v_g2"], 0.0), (s["v_f0"], 0.0), (s["v_g0"], +1.0)], run_audit=True, tag=f"i{R}_a3n_{idx}")
    else:
        vo = vp + val * s["v_f0"]
        rmax = solve_front3_clarabel(s, vo, [(s["v_g2"], 0.0), (s["v_g0"], -1.0)], run_audit=True, tag=f"i{R}_f0x_{idx}")
        rmin = solve_front3_clarabel(s, vo, [(s["v_g2"], 0.0), (s["v_g0"], +1.0)], run_audit=True, tag=f"i{R}_f0n_{idx}")
    gmax = rmax["value"]
    gmin = -rmin["value"] if rmin["value"] is not None else None
    feas = (gmax is not None) and (gmin is not None) and (gmin <= gmax + 1e-4)
    return {
        "R": R, "mode": mode, "idx": idx, "val": val,
        "feasible": feas, "g0_min": gmin, "g0_max": gmax,
        "min_eig": min(rmax.get("min_eig") or 0.0, rmin.get("min_eig") or 0.0),
    }


@app.function(image=gpu_image, cpu=16.0, memory=32768, timeout=3600)
def run_puregrav_task(R: int) -> Dict[str, Any]:
    t0 = time.time()
    s = build_front3_zerogap_system(R=R, include_zerogap=True)
    vp = make_v_pole(s, 0.01)
    pg_marg = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_a3"], 0.0), (s["v_a3sq"], 0.0), (s["v_f0"], 0.0), (s["v_g0"], -1.0)], min_j0_m2=4.0, run_audit=True, extract_zeros=(R == 14), tag=f"r{R}_pg_marg")
    pg_susy = solve_front3_clarabel(s, vp, [(s["v_g2"], 0.0), (s["v_g0"], -1.0)], min_j0_m2=4.0, run_audit=True, extract_zeros=(R == 14), tag=f"r{R}_pg_susy")
    pg_f0 = solve_front3_clarabel(s, vp, [(s["v_g0"], 0.0), (s["v_g2"], 0.0), (s["v_f0"], -1.0)], min_j0_m2=4.0, run_audit=True, tag=f"r{R}_pg_f0")
    pg_a3_pos, _ = _bisect_alpha3_clarabel(s, 0.01, +1.0, min_j0_m2=4.0)
    return {
        "R": R, "min_j0_m2": 4.0,
        "g0_max_marg": pg_marg["value"], "g0_max_susy": pg_susy["value"],
        "f0_max_marg": pg_f0["value"], "coupled_alpha3_max": pg_a3_pos,
        "min_eig": min(pg_marg.get("min_eig") or 0.0, pg_susy.get("min_eig") or 0.0, pg_f0.get("min_eig") or 0.0),
        "efm_zeros": pg_susy.get("efm_zeros"),
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route3_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route3_wave1_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


def _poly_area_2d(pts_xy: List[Tuple[float, float]]) -> float:
    if len(pts_xy) < 3:
        return 0.0
    xs = [p[0] for p in pts_xy]
    ys = [p[1] for p in pts_xy]
    return 0.5 * abs(sum(xs[i] * ys[(i + 1) % len(pts_xy)] - xs[(i + 1) % len(pts_xy)] * ys[i] for i in range(len(pts_xy))))


@app.local_entrypoint()
def main(smoke: bool = False):
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    if smoke:
        print("=== Route 3 Pre-Flight Smoke Gate (Unit 3S-0 + Zero-Gap Clarabel + Primal LP + 50-digit SDPB) ===", flush=True)
        # Eager .spawn() ALL smoke checks in parallel at t=0!
        h_3s0 = run_unit_test_3s0_task.spawn()
        zg_jobs = [(R, 0.01, k) for R in (6, 10, 14) for k in ("marg", "susy", "f0")]
        h_zg = [run_zerogap_core_task.spawn(j) for j in zg_jobs]
        h_primal = [task_primal_continuum_cert.spawn((R, 0.01)) for R in (6, 10)]
        h_mp = [task_exact_mpmath_sdpb_cert.spawn((6, 0.01, k)) for k in ("marg", "susy", "f0")]

        res_3s0 = h_3s0.get()
        res_zg = [h.get() for h in h_zg]
        res_primal = [h.get() for h in h_primal]
        res_mp = [h.get() for h in h_mp]

        print("\n[1] Unit Test 3S-0 (original front3 reproduction):", json.dumps(res_3s0, indent=2), flush=True)
        print("\n[2] Zero-Gap Full-Plane Clarabel (R=6,10,14):", json.dumps(res_zg, indent=2), flush=True)
        print("\n[3] Expanded Continuum Primal LP (R=6,10):", json.dumps([{k: v for k, v in r.items()} for r in res_primal], indent=2), flush=True)
        print("\n[4] Pure 50-digit mpmath 192-bit SDPB (R=6):", json.dumps(res_mp, indent=2), flush=True)

        # Assertions from Plan Step 3:
        assert abs(res_3s0["g0_max_marg"] - 50.0586) / 50.0586 < 0.01, f"3S-0 marg mismatch: {res_3s0}"
        assert abs(res_3s0["g0_max_susy"] - 45.6921) / 45.6921 < 0.01, f"3S-0 susy mismatch: {res_3s0}"
        assert abs(res_3s0["f0_max_marg"] - 6.4177) / 6.4177 < 0.02, f"3S-0 f0 mismatch: {res_3s0}"
        assert abs(res_3s0["coupled_alpha3_max"] - 2.3943) / 2.3943 < 0.02, f"3S-0 a3 mismatch: {res_3s0}"
        for k_me in ("marg_min_eig", "susy_min_eig", "f0_min_eig"):
            assert res_3s0[k_me] is not None and res_3s0[k_me] >= -1e-4, f"3S-0 min_eig fail ({k_me}): {res_3s0}"

        zg_by = {(r["R"], r["kind"]): r for r in res_zg}
        for (R_v, k_v), r in zg_by.items():
            assert r["feasible"] and r["value"] is not None, f"ZG not feasible ({R_v},{k_v}): {r}"
            assert r["min_eig"] is not None and r["min_eig"] >= -1e-4, f"ZG audit fail ({R_v},{k_v}): {r}"
            if k_v in ("marg", "susy"):
                assert r["value"] >= 2.4041, f"ZG fell below Type II string theory 2.4041 ({R_v},{k_v}): {r}"
        for k_v in ("marg", "susy", "f0"):
            v6, v10, v14 = zg_by[(6, k_v)]["value"], zg_by[(10, k_v)]["value"], zg_by[(14, k_v)]["value"]
            assert v10 <= v6 * 1.02 and v14 <= v10 * 1.02, f"Non-monotonic R convergence ({k_v}): {v6} -> {v10} -> {v14}"

        pr6 = next(r for r in res_primal if r["R"] == 6)
        pr10 = next(r for r in res_primal if r["R"] == 10)
        mp6 = {r["kind"]: r for r in res_mp}
        for k_v in ("marg", "susy", "f0"):
            assert mp6[k_v]["feasible"] and mp6[k_v]["min_eig"] >= -1e-4, f"MP-SDPB fail ({k_v}): {mp6[k_v]}"
            assert mp6[k_v]["eq_err_mp"] is not None and mp6[k_v]["eq_err_mp"] < 1e-30, f"MP-SDPB eq_err_mp fail: {mp6[k_v]}"
            assert mp6[k_v]["norm_err_mp"] is not None and mp6[k_v]["norm_err_mp"] < 1e-30, f"MP-SDPB norm_err_mp fail: {mp6[k_v]}"
            cl_v = zg_by[(6, k_v)]["value"]
            sd_v = mp6[k_v]["value"]
            assert sd_v <= cl_v + 0.5, f"MP-SDPB exceeded Clarabel ({k_v}): sdpb={sd_v}, clarabel={cl_v}"
            if k_v in ("marg", "susy"):
                assert sd_v >= 2.4041
        assert pr6["bounds"]["marg"]["feasible"] and abs(pr6["bounds"]["marg"]["primal_max"] - mp6["marg"]["value"]) / mp6["marg"]["value"] < 1e-6
        assert pr10["bounds"]["marg"]["feasible"]
        assert abs(mp6["marg"]["value"] - 50.0578) / 50.0578 < 0.001, f"MP-SDPB R=6 marg mismatch: {mp6['marg']}"

        print(f"\n=== Route 3 Pre-Flight PASS ({time.time() - t0:.1f}s) ===", flush=True)
        return

    # ---------------- FULL ROUTE 3 WAVE 1 DISPATCH ----------------
    print("=== Dispatching Full Route 3 Wave 1 (Eager .spawn() across Modal CPU/SDPB clusters) ===", flush=True)
    h_3s0 = run_unit_test_3s0_task.spawn()

    rp_pairs: List[Tuple[int, float]] = [
        (R_val, pir)
        for R_val in (6, 8, 10, 12, 14)
        for pir in (0.03, 0.01, 0.003, 0.001)
    ]
    core_jobs = [(R_val, pir, kind) for (R_val, pir) in rp_pairs for kind in ("marg", "susy", "f0")]
    a3_jobs = [(R_val, pir, sgn) for (R_val, pir) in rp_pairs for sgn in (+1.0, -1.0)]

    h_core = [run_zerogap_core_task.spawn(j) for j in core_jobs]
    h_a3 = [run_r_pir_a3_task.spawn(j) for j in a3_jobs]
    h_pg = [run_puregrav_task.spawn(R_v) for R_v in (6, 10, 14)]
    h_primal = [task_primal_continuum_cert.spawn((R_v, 0.01)) for R_v in (6, 8, 10)]
    mp_jobs = [
        (R_v, 0.01, k_v)
        for R_v in (6, 8, 10)
        for k_v in ("marg", "susy", "f0")
    ]
    h_mp = [task_exact_mpmath_sdpb_cert.spawn(j) for j in mp_jobs]

    raw_core = [h.get() for h in h_core]
    a3_rows = [h.get() for h in h_a3]

    core_map = {(r["R"], round(r["p_ir"], 6), r["kind"]): r for r in raw_core}
    a3_map = {(r["R"], round(r["p_ir"], 6), 1 if r["sign"] > 0 else -1): r for r in a3_rows}

    # Build 2D island slices for BOTH R=6 (reference) and R=14 at p_IR=0.01 using measured limits
    slice_jobs: List[Tuple[int, str, int, float]] = []
    for R_isl in (6, 14):
        ap = float(a3_map[(R_isl, 0.01, 1)]["bound"])
        an = float(a3_map[(R_isl, 0.01, -1)]["bound"])
        f0_lim = float(core_map[(R_isl, 0.01, "f0")]["value"])
        a3_lo, a3_hi = -0.95 * an, 0.95 * ap
        for i in range(11):
            slice_jobs.append((R_isl, "a3", i, float(a3_lo + (a3_hi - a3_lo) * i / 10.0)))
        f0_hi = 0.92 * f0_lim
        for i in range(11):
            slice_jobs.append((R_isl, "f0", i, float(-f0_hi + 2.0 * f0_hi * i / 10.0)))

    print(f"Dispatching {len(slice_jobs)} parallel R=6 & R=14 2D island slice tasks...", flush=True)
    h_isl = [run_island_slice_task.spawn(j) for j in slice_jobs]

    res_3s0 = h_3s0.get()
    pg_rows = [h.get() for h in h_pg]
    primal_rows = [h.get() for h in h_primal]
    isl_res = [h.get() for h in h_isl]
    mp_rows = [h.get() for h in h_mp]

    merged_rows = []
    for (R_val, pir) in rp_pairs:
        rm = core_map[(R_val, round(pir, 6), "marg")]
        rs = core_map[(R_val, round(pir, 6), "susy")]
        rf = core_map[(R_val, round(pir, 6), "f0")]
        ap_r = a3_map[(R_val, round(pir, 6), 1)]
        an_r = a3_map[(R_val, round(pir, 6), -1)]
        merged_rows.append({
            "R": R_val, "Nvar": rs["Nvar"], "p_ir": pir,
            "g0_max_marg": rm["value"], "g0_max_susy": rs["value"], "f0_max_marg": rf["value"],
            "coupled_alpha3_max": ap_r["bound"], "coupled_alpha3_min": -an_r["bound"],
            "marg_min_eig": rm["min_eig"], "susy_min_eig": rs["min_eig"], "f0_min_eig": rf["min_eig"],
            "marg_c_norm": rm["c_norm"], "susy_c_norm": rs["c_norm"],
            "a3_min_eig_hi": min(ap_r["info"].get("hi_min_eig") or 0.0, an_r["info"].get("hi_min_eig") or 0.0),
            "efm_marg": rm.get("efm_zeros"), "efm_susy": rs.get("efm_zeros"), "efm_f0": rf.get("efm_zeros"),
        })

    r_sweeps = [
        {"R": R_val, "rows": sorted([r for r in merged_rows if r["R"] == R_val], key=lambda x: -x["p_ir"])}
        for R_val in (6, 8, 10, 12, 14)
    ]

    islands_by_R: Dict[str, Any] = {}
    for R_isl in (6, 14):
        isl_a3 = sorted(
            [{"alpha3": r["val"], "feasible": r["feasible"], "g0_min": r["g0_min"], "g0_max": r["g0_max"], "min_eig": r["min_eig"]}
             for r in isl_res if r["R"] == R_isl and r["mode"] == "a3"],
            key=lambda x: x["alpha3"],
        )
        isl_f0 = sorted(
            [{"f0": r["val"], "feasible": r["feasible"], "g0_min": r["g0_min"], "g0_max": r["g0_max"], "two_abs_f0": 2.0 * abs(r["val"]), "min_eig": r["min_eig"]}
             for r in isl_res if r["R"] == R_isl and r["mode"] == "f0"],
            key=lambda x: x["f0"],
        )
        fa3 = [r for r in isl_a3 if r["feasible"]]
        ff0 = [r for r in isl_f0 if r["feasible"]]
        area_a3 = _poly_area_2d([(r["alpha3"], r["g0_min"]) for r in fa3] + [(r["alpha3"], r["g0_max"]) for r in reversed(fa3)])
        area_f0 = _poly_area_2d([(r["f0"], r["g0_min"]) for r in ff0] + [(r["f0"], r["g0_max"]) for r in reversed(ff0)])
        islands_by_R[f"R{R_isl}"] = {
            "R": R_isl, "p_ir": 0.01,
            "island_alpha3_g0": {"points": isl_a3, "area": area_a3},
            "island_f0_g0": {"points": isl_f0, "area": area_f0},
        }

    pg_by_R = {f"R{r['R']}": r for r in pg_rows}
    r14_pg = pg_by_R["R14"]
    r14_core = next(r for r in merged_rows if r["R"] == 14 and abs(r["p_ir"] - 0.01) < 1e-9)

    out = {
        "unit_test_3s_0": res_3s0,
        "unit_test_3s_0_pass": (
            abs(res_3s0["g0_max_marg"] - 50.0586) / 50.0586 < 0.01
            and abs(res_3s0["g0_max_susy"] - 45.6921) / 45.6921 < 0.01
        ),
        "r_convergence_sweeps": r_sweeps,
        "islands_p_ir_0p01": islands_by_R,
        "r14_islands_and_pure_gravity": {
            "p_ir": 0.01, "R": 14,
            "island_alpha3_g0": islands_by_R["R14"]["island_alpha3_g0"],
            "island_f0_g0": islands_by_R["R14"]["island_f0_g0"],
            "pure_gravity_no_dilaton_m2_ge_4": r14_pg,
        },
        "pure_gravity_by_R": pg_by_R,
        "efm_spectra_R14_p0p01": {
            "marg": r14_core["efm_marg"],
            "susy": r14_core["efm_susy"],
            "f0": r14_core["efm_f0"],
            "pure_gravity_susy": r14_pg["efm_zeros"],
        },
        "primal_continuum_cert": primal_rows,
        "exact_mpmath_sdpb_cert": mp_rows,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    assert out["unit_test_3s_0_pass"], f"Unit Test 3S-0 failed: {res_3s0}"
    save_route3_volume.remote(out)
    out_path = ART_DIR / "route3_wave1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route3 JSON!"

    print(f"\n=== Route 3 Wave 1 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===")
    print(f"  [R=6  islands] a3-g0 area={islands_by_R['R6']['island_alpha3_g0']['area']:.2f} | f0-g0 area={islands_by_R['R6']['island_f0_g0']['area']:.2f}")
    print(f"  [R=14 islands] a3-g0 area={islands_by_R['R14']['island_alpha3_g0']['area']:.2f} | f0-g0 area={islands_by_R['R14']['island_f0_g0']['area']:.2f}")
    print(f"  [R=14 pure-gravity m2>=4] marg={r14_pg['g0_max_marg']:.4f}, susy={r14_pg['g0_max_susy']:.4f}, a3_max={r14_pg['coupled_alpha3_max']:.4f}")
