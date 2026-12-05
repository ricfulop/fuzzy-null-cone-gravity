"""Wave 25 Lane A2c Task M2: Pure 80-bit Arb Ball Certification of 1D Large-s Blaschke Kernels.

Closes @pumice #1185 (directed rounding and Simpson node evaluation bounds) with zero ordinary-float
intermediate conversions in any bound or decision:
  - Exact ball parameters k_min = 3 * pi / Y0 and exact rational q_max / (2 k_min) in {8/5, 1}.
  - Outward-rounded 80-bit Arb enclosure of C4 = 2*(|F'''(0+)| + |F'''(Q)| + int_0^Q |F^{(4)}(q)| dq)
    using exact analytic recurrence for B^{(r)}(q) across 64 sub-balls partitioning [0, Q].
  - Exact integer tail cutoff b_cert satisfying lead*b^2 - c3*b - C4 > 0 and 2*lead*b - c3 > 0
    in outward Arb ball arithmetic (strictly proving h_S(b) > 0 for all |b| >= b_cert).
  - Exact outward composite Simpson Peano truncation error + exact global Lipschitz half-gap
    |h_S'(b)| <= Q / 5 + pure 80-bit acb Horner evaluation at every grid point in [-b_cert, b_cert].
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def _f_derivs_arb(q_ball: arb, q_max: arb, k_min: arb, S: int) -> list[acb]:
    """Exact analytic 0th..4th derivatives of F_S(q) = W(q) * ((2k + iq)/(2k - iq))^S in Arb balls."""
    u = arb(1) - q_ball / q_max
    W = [
        (arb(2) / q_max) * (u * u * u),
        (arb(-6) / (q_max * q_max)) * (u * u),
        (arb(12) / (q_max * q_max * q_max)) * u,
        arb(-12) / (q_max * q_max * q_max * q_max),
        arb(0),
    ]
    den = arb(4) * k_min * k_min + q_ball * q_ball
    B0 = (acb(arb(2) * k_min, q_ball) / acb(arb(2) * k_min, -q_ball)) ** S
    c4i = acb(arb(0), arb(4 * S) * k_min)
    B1 = (c4i * B0) / den
    B2 = ((c4i - arb(2) * q_ball) * B1) / den
    B3 = ((c4i - arb(4) * q_ball) * B2 - arb(2) * B1) / den
    B4 = ((c4i - arb(6) * q_ball) * B3 - arb(6) * B2) / den
    Bs = [B0, B1, B2, B3, B4]
    out: list[acb] = []
    for r in range(5):
        acc = acb(0)
        for i in range(r + 1):
            acc += arb(math.comb(r, i)) * W[i] * Bs[r - i]
        out.append(acc)
    return out


def certify_1d_blaschke_arb(
    channel: str,
    Y0_int: int,
    mode_min: int,
    q_ratio_frac: Fraction,
    S: int,
    prec_bits: int = 80,
    n_sub_c4: int = 64,
    lip_target_num: int = 1,
    lip_target_den: int = 2000,
    peano_target_num: int = 1,
    peano_target_den: int = 100000,
) -> dict[str, Any]:
    """Prove h_S(b) > 0 for all real b using pure outward-rounded Arb ball arithmetic."""
    t0 = time.monotonic()
    old_prec = ctx.prec
    ctx.prec = prec_bits
    try:
        k_min = arb(mode_min) * arb.pi() / arb(Y0_int)
        q_ratio = arb(q_ratio_frac.numerator) / arb(q_ratio_frac.denominator)
        q_max = arb(2) * k_min * q_ratio

        # 1. Outward C4 bound and max |F^{(0..4)}| bounds across n_sub_c4 covering balls
        dq = q_max / arb(n_sub_c4)
        half_dq_up = (dq / arb(2)).upper()
        der_max = [arb(0)] * 5
        int_f4 = arb(0)
        for j in range(n_sub_c4):
            q_mid = (arb(j) + arb(1) / arb(2)) * dq
            q_ball = arb(q_mid, half_dq_up)
            fs = _f_derivs_arb(q_ball, q_max, k_min, S)
            abs_up = [abs(f).upper() for f in fs]
            if not all(v.is_finite() for v in abs_up):
                raise RuntimeError(f"Non-finite ball enclosure in {channel} sub-ball {j}")
            int_f4 += abs_up[4] * dq
            for r in range(5):
                if abs_up[r] > der_max[r]:
                    der_max[r] = abs_up[r]

        f3_0_up = abs(_f_derivs_arb(arb(0), q_max, k_min, S)[3]).upper()
        f3_q_up = abs(_f_derivs_arb(q_max, q_max, k_min, S)[3]).upper()
        c4_up = (arb(2) * (f3_0_up + f3_q_up + int_f4)).upper()

        lead = arb(12) / (q_max * q_max)
        c3 = arb(24 * S) / (k_min * q_max * q_max)

        # Find exact integer b_cert strictly certifying tail for all |b| >= b_cert
        # (monotone increasing check: 2*lead*b - c3 > 0 and lead*b^2 - c3*b - c4_up > 0)
        b_cert = 1
        while not (
            (lead * arb(b_cert) * arb(b_cert) - c3 * arb(b_cert) - c4_up > arb(0))
            and (arb(2) * lead * arb(b_cert) - c3 > arb(0))
        ):
            b_cert += 1
            if b_cert > 2000:
                raise RuntimeError(f"Tail cutoff exceeded bound for {channel}")

        # 2. Outward Peano Simpson truncation bound on [0, q_max] for |b| <= b_cert
        d4_tot = arb(0)
        for r in range(5):
            d4_tot += arb(math.comb(4, r)) * (arb(b_cert) ** r) * der_max[4 - r]
        peano_target = arb(peano_target_num) / arb(peano_target_den)
        panels = 64
        while not (arb(2) * q_max * ((q_max / arb(panels)) ** 4) * d4_tot / arb(180) < peano_target):
            panels *= 2
            if panels > 16384:
                raise RuntimeError(f"Simpson panels exceeded cap for {channel}")
        dx = q_max / arb(panels)
        peano_err_up = (arb(2) * q_max * (dx ** 4) * d4_tot / arb(180)).upper()

        # 3. Exact global Lipschitz bound |h_S'(b)| <= Q/5 -> choose exact integer grid N_g
        # Grid points b_j = b_cert * (2*j - N_g) / N_g for j = 0..N_g have half-gap = (b_cert / N_g)
        lip_target = arb(lip_target_num) / arb(lip_target_den)
        n_g = 16
        while not ((arb(b_cert) / arb(n_g)) * (q_max / arb(5)) < lip_target):
            n_g = int(n_g * 2)
        # Tighten n_g to exact minimal integer satisfying the inequality (pure Arb check, zero float!)
        lo_g, hi_g = n_g // 2, n_g
        while lo_g < hi_g:
            mid_g = (lo_g + hi_g) // 2
            if (arb(b_cert) / arb(mid_g)) * (q_max / arb(5)) < lip_target:
                hi_g = mid_g
            else:
                lo_g = mid_g + 1
        n_g = lo_g
        lip_half_gap_up = ((arb(b_cert) / arb(n_g)) * (q_max / arb(5))).upper()
        total_margin_up = (peano_err_up + lip_half_gap_up).upper()

        # 4. Precompute exact Arb Simpson node weights and evaluate h_S(b_j) via exact acb Horner
        coeffs: list[acb] = []
        for j in range(panels + 1):
            u = arb(j) / arb(panels)
            q_j = q_max * u
            v0 = arb(1) - u
            w_j = (arb(2) / q_max) * (v0 * v0 * v0)
            b_j = (acb(arb(2) * k_min, q_j) / acb(arb(2) * k_min, -q_j)) ** S
            s_wt = arb(1 if j in (0, panels) else (4 if j % 2 == 1 else 2)) / arb(3)
            coeffs.append(w_j * b_j * dx * s_wt)
        coeffs_rev = list(reversed(coeffs))

        min_lower: arb | None = None
        b_at_min_num = 0
        all_pos = True
        for j in range(n_g + 1):
            b_val = arb(b_cert * (2 * j - n_g)) / arb(n_g)
            z = acb(arb(0), b_val * dx).exp()
            acc = acb(0)
            for c_item in coeffs_rev:
                acc = acc * z + c_item
            val_lower = (arb(2) * acc.real - total_margin_up).lower()
            if not (val_lower > arb(0)):
                all_pos = False
            if min_lower is None or val_lower < min_lower:
                min_lower = val_lower
                b_at_min_num = b_cert * (2 * j - n_g)

        assert min_lower is not None
        elapsed = time.monotonic() - t0

        def _dyadic_export(x_pt: arb, direction: str) -> tuple[float, dict[str, Any]]:
            m_val, e_val = x_pt.man_exp()
            mi, ei = int(m_val), int(e_val)
            f_exact = Fraction(mi) * (Fraction(1 << ei, 1) if ei >= 0 else Fraction(1, 1 << (-ei)))
            val_f = float(x_pt)
            if direction == "lower":
                while Fraction(val_f) > f_exact:
                    val_f = math.nextafter(val_f, -math.inf)
            elif direction == "upper":
                while Fraction(val_f) < f_exact:
                    val_f = math.nextafter(val_f, math.inf)
            else:
                raise ValueError(f"Unknown direction {direction!r}")
            return val_f, {"man": str(mi), "exp": ei}

        lead_f, lead_dy = _dyadic_export(lead.lower(), "lower")
        c3_f, c3_dy = _dyadic_export(c3.upper(), "upper")
        c4_f, c4_dy = _dyadic_export(c4_up, "upper")
        peano_f, peano_dy = _dyadic_export(peano_err_up, "upper")
        lip_f, lip_dy = _dyadic_export(lip_half_gap_up, "upper")
        min_f, min_dy = _dyadic_export(min_lower, "lower")

        return {
            "channel": channel,
            "S": S,
            "Y0_Lambda": Y0_int,
            "mode_min": mode_min,
            "q_over_2k_min_exact": f"{q_ratio_frac.numerator}/{q_ratio_frac.denominator}",
            "arb_prec_bits": prec_bits,
            "zero_float_intermediate_bounds": True,
            "lead_b2_lower": lead_f,
            "c3_abs_upper": c3_f,
            "c4_outward_upper": c4_f,
            "b_cert_integer": b_cert,
            "simpson_panels": panels,
            "peano_err_upper": peano_f,
            "compact_grid_intervals": n_g,
            "compact_grid_nodes": n_g + 1,
            "lip_half_gap_upper": lip_f,
            "certified_compact_lower_bound": min_f,
            "exact_dyadic_endpoints": {
                "lead_b2_lower": lead_dy,
                "c3_abs_upper": c3_dy,
                "c4_outward_upper": c4_dy,
                "peano_err_upper": peano_dy,
                "lip_half_gap_upper": lip_dy,
                "certified_compact_lower_bound": min_dy,
            },
            "b_at_min_exact": f"{b_at_min_num}/{n_g}",
            "certified_all_real_b": bool(all_pos),
            "elapsed_seconds": round(elapsed, 3),
        }
    finally:
        ctx.prec = old_prec


def run_task_m2(gate: dict[str, Any]) -> dict[str, Any]:
    """Run Task M2 across all 3 target spinning channels in pure 80-bit Arb ball arithmetic."""
    specs = [
        ("gamma_gamma_F4", 85, 3, Fraction(8, 5), 2),
        ("h_gamma_WF2", 110, 3, Fraction(1, 1), 3),
        ("h_h_B2_R3", 110, 3, Fraction(1, 1), 4),
    ]
    channels: dict[str, Any] = {}
    for ch, Y0, m_min, qr, S in specs:
        channels[ch] = certify_1d_blaschke_arb(ch, Y0, m_min, qr, S)
    all_ok = all(r["certified_all_real_b"] for r in channels.values())
    return {
        "grade": "PASS" if all_ok else "FAIL",
        "arb_prec_bits": 80,
        "zero_float_intermediate_bounds": True,
        "channels": channels,
    }


if __name__ == "__main__":
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    out = run_task_m2(gate)
    (ROOT / "stage_M2.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"grade": out["grade"], "b_cert": {k: v["b_cert_integer"] for k, v in out["channels"].items()}}, indent=2), flush=True)
