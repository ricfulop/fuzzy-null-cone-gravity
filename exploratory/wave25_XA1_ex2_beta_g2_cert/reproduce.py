"""Deterministic verification and handoff builder for Wave 25 X-A1-Ex2-BetaG2.

Modes:
  python3 -B reproduce.py --check          # Verify all E1-E5 artifacts, SHA pins, deterministic E3 replay, and handoff integrity
  python3 -B reproduce.py --write-handoff  # Recompute wave25_handoff.json from results/*.json (fail-closed) and verify
  python3 -B reproduce.py --run-all        # Re-run E1 -> E2 -> E3 -> E4 -> E5 -> write-handoff -> check
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

from verdict import REQUIRED_RAYS, compute_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS = HERE / "results"
INPUTS = HERE / "inputs"
FIGURES = HERE / "figures"

FROZEN_DESIGN_GATE_SHA256 = "b7557c59ab727b2abb35a799440488c4e57c58af48e49a90490a2cf71bb8cf94"
REQUIRED_ANCESTOR = "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def strict_json_load(path: Path) -> Any:
    """RFC-8259 strict JSON loader rejecting NaN/Infinity and duplicate keys."""
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {c!r} in {path}")

    def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strict_bool(val: Any, ctx: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"Expected native bool for {ctx}, got {type(val).__name__}: {val!r}")
    return val


def _strict_int(val: Any, ctx: str) -> int:
    if type(val) is not int:
        raise ValueError(f"Expected native int for {ctx}, got {type(val).__name__}: {val!r}")
    return val


def _strict_num(val: Any, ctx: str) -> float:
    if type(val) not in (int, float) or not math.isfinite(float(val)):
        raise ValueError(f"Expected finite number for {ctx}, got {type(val).__name__}: {val!r}")
    return float(val)


def _dyadic_to_fraction(man: int, exp: int) -> Q:
    if exp >= 0:
        return Q(man) * (Q(2) ** exp)
    return Q(man, 1 << (-exp))


def _validate_dyadic(d: Any, expected_dir: str, ctx: str) -> Q:
    """Validate lossless directed dyadic dict and verify BOTH Fraction(f) and Fraction(repr(f)) are outward."""
    if not isinstance(d, dict):
        raise ValueError(f"Expected dyadic dict for {ctx}, got {type(d).__name__}")
    req_keys = {"man", "exp", "direction", "float_outward"}
    if set(d.keys()) != req_keys:
        raise ValueError(f"Dyadic keys mismatch for {ctx}: got {sorted(d.keys())}")
    if d["direction"] != expected_dir:
        raise ValueError(f"Dyadic direction mismatch for {ctx}: got {d['direction']!r}, expected {expected_dir!r}")
    if type(d["man"]) is not str:
        raise ValueError(f"Dyadic man must be str for {ctx}, got {type(d['man']).__name__}")
    man = int(d["man"])
    if str(man) != d["man"]:
        raise ValueError(f"Non-canonical dyadic mantissa for {ctx}: {d['man']!r}")
    exp = _strict_int(d["exp"], f"{ctx}.exp")
    q = _dyadic_to_fraction(man, exp)
    f = _strict_num(d["float_outward"], f"{ctx}.float_outward")
    qf, qr = Q(f), Q(repr(f))
    if expected_dir == "up":
        if qf < q or qr < q:
            raise ValueError(f"Inward-rounded upper float_outward for {ctx}: float={f!r} < exact dyadic")
    elif expected_dir == "down":
        if qf > q or qr > q:
            raise ValueError(f"Inward-rounded lower float_outward for {ctx}: float={f!r} > exact dyadic")
    else:
        raise ValueError(f"Unknown direction {expected_dir!r} for {ctx}")
    return q


def _check_scalar_and_dyadic(parent: dict[str, Any], key: str, expected_dir: str, ctx: str) -> Q:
    """Verify both key and key_dyadic exist, agree on float_outward, and pass strict outward validation."""
    d_key = f"{key}_dyadic"
    if key not in parent or d_key not in parent:
        raise ValueError(f"Missing required scalar/dyadic pair {key}/{d_key} at {ctx}")
    q = _validate_dyadic(parent[d_key], expected_dir, f"{ctx}.{d_key}")
    sc = _strict_num(parent[key], f"{ctx}.{key}")
    if sc != parent[d_key]["float_outward"]:
        raise ValueError(f"Scalar {ctx}.{key}={sc!r} disagrees with dyadic float_outward={parent[d_key]['float_outward']!r}")
    return q


def _sqrt_bounds_q(q: Q, bits: int = 80) -> tuple[Q, Q]:
    """Pure-stdlib exact rational enclosure (lo, hi) with lo^2 <= q <= hi^2 and hi - lo <= 2^{-bits} * hi."""
    if q <= 0:
        raise ValueError(f"_sqrt_bounds_q requires positive rational, got {q}")
    scale = 1 << (2 * bits)
    n_scaled = (q.numerator * scale) // q.denominator
    r = math.isqrt(n_scaled)
    lo = Q(r, 1 << bits)
    hi = Q(r + 1, 1 << bits)
    while lo * lo > q:
        r -= 1
        lo = Q(r, 1 << bits)
    while hi * hi < q:
        hi = Q(hi.numerator + 1, hi.denominator)
    assert lo * lo <= q <= hi * hi
    return lo, hi


def _asin_bounds_q(t_lo: Q, t_hi: Q, terms: int = 24) -> tuple[Q, Q]:
    """Pure-stdlib exact rational enclosure of arcsin(t) for 0 < t_lo <= t <= t_hi < 1 via monotone power series."""
    assert 0 < t_lo <= t_hi < 1
    lo_sum = Q(0)
    hi_sum = Q(0)
    c_n = Q(1)  # (2n)! / (4^n * (n!)^2)
    p_lo = t_lo
    p_hi = t_hi
    t_lo2 = t_lo * t_lo
    t_hi2 = t_hi * t_hi
    for n in range(terms):
        if n > 0:
            c_n *= Q(2 * n - 1, 2 * n)
            p_lo *= t_lo2
            p_hi *= t_hi2
        denom = Q(2 * n + 1)
        lo_sum += c_n * p_lo / denom
        hi_sum += c_n * p_hi / denom
    # Next term c_terms * t_hi^{2*terms+1} / (2*terms+1), geometric tail bounded by 1/(1 - t_hi^2):
    c_next = c_n * Q(2 * terms - 1, 2 * terms)
    tail_ub = (c_next * (p_hi * t_hi2) / Q(2 * terms + 1)) / (Q(1) - t_hi2)
    return lo_sum, hi_sum + tail_ub


def _exact_C_J1_sq_witness_lb() -> Q:
    """Exact pure-Fraction lower bound on sup_{z>0} z * J_1(z)^2 at z = 213/100 via alternating Bessel series."""
    z = Q(213, 100)
    hz = z / Q(2)
    hz2 = hz * hz
    s = Q(0)
    term = hz
    # Stop at odd index n=17 (negative term) -> strict lower bound since |term_{n+1}| < |term_n| for all n >= 2!
    for n in range(18):
        s += term
        term = -term * hz2 / Q((n + 1) * (n + 2))
    assert s > 0
    return z * s * s


_PI_LB = Q(31415926535897932384626, 10**22)
_PI_UB = Q(31415926535897932384627, 10**22)
_SQRT_2_OVER_PI_LB, _ = _sqrt_bounds_q(Q(2) / _PI_UB)
_, _SQRT_2_OVER_PI_UB = _sqrt_bounds_q(Q(2) / _PI_LB)
_C_J1_SQ_WITNESS_LB = _exact_C_J1_sq_witness_lb()


def _poly_add(a: list[Q], b: list[Q]) -> list[Q]:
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_scale(a: list[Q], s: Q) -> list[Q]:
    return [c * s for c in a]


def _poly_mul(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0:
                out[i + j] += x * y
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_diff(a: list[Q]) -> list[Q]:
    if len(a) <= 1:
        return [Q(0)]
    return [Q(k) * a[k] for k in range(1, len(a))]


def _get_W_tot_polys(phig: list[Q], phi0: list[Q]) -> dict[int, list[Q]]:
    """Pure-Fraction exact O(1/nu^2) kernels W_1^{tot}(p) and W_2^{tot}(p) for tail replay."""
    phip = _poly_diff(phig)
    p_phi0 = [Q(0)] + list(phi0)
    bop0 = _poly_diff([Q(0)] + _poly_diff(p_phi0))
    res: dict[int, list[Q]] = {}
    for s_idx, m_s, c0, sgn0 in ((1, Q(5), Q(1, 12), Q(1, 4)), (2, Q(11), Q(-47, 12), Q(-1, 4))):
        t1 = _poly_mul(phip, [Q(0), Q(1, 6), Q(0), Q(-1, 6)])
        t2 = _poly_mul(phig, [Q(1, 6), Q(0), m_s / Q(6)])
        phi_s1 = _poly_add(t1, t2)
        assert phi_s1[0] == 0
        g = phi_s1[1:]
        bop = _poly_diff([Q(0)] + _poly_diff(g))
        tphip = _poly_diff([Q(0)] + phig)
        Wg = _poly_add(_poly_scale(bop, Q(-1, 4)), _poly_scale(tphip, -c0 / Q(2)))
        res[s_idx] = _poly_add(Wg, _poly_scale(bop0, sgn0))
    return res


def _exact_I_k_reduction(poly_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Pure-Fraction exact recurrence reduction of int_0^1 P(t) J_0(b t) dt into J_0, J_1, I_0."""
    deg = len(poly_q) - 1
    J0: dict[int, dict[int, Q]] = {0: {}, 1: {}}
    J1: dict[int, dict[int, Q]] = {0: {}, 1: {1: Q(1)}}
    I0: dict[int, dict[int, Q]] = {0: {0: Q(1)}, 1: {}}
    for k in range(2, deg + 1):
        j0_k: dict[int, Q] = {2: Q(k - 1)}
        j1_k: dict[int, Q] = {1: Q(1)}
        i0_k: dict[int, Q] = {}
        fac = -Q((k - 1) ** 2)
        for m, v in J0[k - 2].items():
            j0_k[m + 2] = j0_k.get(m + 2, Q(0)) + fac * v
        for m, v in J1[k - 2].items():
            j1_k[m + 2] = j1_k.get(m + 2, Q(0)) + fac * v
        for m, v in I0[k - 2].items():
            i0_k[m + 2] = i0_k.get(m + 2, Q(0)) + fac * v
        J0[k] = {m: v for m, v in j0_k.items() if v != 0}
        J1[k] = {m: v for m, v in j1_k.items() if v != 0}
        I0[k] = {m: v for m, v in i0_k.items() if v != 0}
    cJ0: dict[int, Q] = {}
    cJ1: dict[int, Q] = {}
    cI0: dict[int, Q] = {}
    for k, ck in enumerate(poly_q):
        if ck == 0:
            continue
        for m, v in J0[k].items():
            cJ0[m] = cJ0.get(m, Q(0)) + ck * v
        for m, v in J1[k].items():
            cJ1[m] = cJ1.get(m, Q(0)) + ck * v
        for m, v in I0[k].items():
            cI0[m] = cI0.get(m, Q(0)) + ck * v
    return (
        {m: v for m, v in cJ0.items() if v != 0},
        {m: v for m, v in cJ1.items() if v != 0},
        {m: v for m, v in cI0.items() if v != 0},
    )


def _pure_fraction_tail_bounds(coeffs_q: list[Q], power_p: int, B_cut: int) -> tuple[Q, Q]:
    """Pure-Fraction exact audit bounds at B_cut:
    Returns (c_lb_upper_cap, M_ub_lower_floor) where ANY valid Arb tail bound MUST satisfy:
      stored_lb <= c_lb_upper_cap  AND  stored_abs_ub >= M_ub_lower_floor.
    Uses Nicholson DLMF 10.9.30: sqrt(B)*M_1(B) > sqrt(2/pi) > _SQRT_2_OVER_PI_LB!
    """
    cJ0, cJ1, cI0 = _exact_I_k_reduction(coeffs_q)
    lead_m = power_p - 1
    assert all(m >= lead_m for m in cI0)
    B = Q(B_cut)
    sqrtB_lo, sqrtB_hi = _sqrt_bounds_q(B)

    def _inv_B_half_pow_lb(two_exp: int) -> Q:
        """Rigorous LOWER bound on B^{-(two_exp / 2)} using sqrtB_hi."""
        assert two_exp > 0 and two_exp % 2 == 1
        k = two_exp // 2
        return Q(1) / ((B ** k) * sqrtB_hi)

    non_osc_lb = cI0.get(lead_m, Q(0))
    non_osc_abs_ub = abs(cI0.get(lead_m, Q(0)))
    for m, v in cI0.items():
        if m == lead_m:
            continue
        non_osc_abs_ub += abs(v) / (B ** (m - lead_m))
        if v < 0:
            non_osc_lb += v / (B ** (m - lead_m))
    # Strict LOWER bound on osc_ub (using c_J0_lb = c_J1_lb = _SQRT_2_OVER_PI_LB and sqrtB_hi):
    osc_lb = Q(0)
    for m, v in cJ0.items():
        osc_lb += abs(v) * _SQRT_2_OVER_PI_LB * _inv_B_half_pow_lb(2 * (m - power_p) + 1)
    for m, v in cJ1.items():
        osc_lb += abs(v) * _SQRT_2_OVER_PI_LB * _inv_B_half_pow_lb(2 * (m - power_p) + 1)
    for m, v in cI0.items():
        osc_lb += abs(v) * _SQRT_2_OVER_PI_LB * (
            _inv_B_half_pow_lb(2 * (m - power_p) + 3) + _inv_B_half_pow_lb(2 * (m - power_p) + 5)
        )
    return non_osc_lb - osc_lb, non_osc_abs_ub + osc_lb


def _mom_q(k: int, power: int) -> Q:
    m = k + power
    return Q(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


def _expand_phi_deg4(cs: list[Q]) -> list[Q]:
    a = [Q(1), Q(-3), Q(3), Q(-1)]
    b = [Q(0)] + list(cs)
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def _rel_close(a: float, b: float, tol: float = 1e-11, ctx: str = "") -> None:
    denom = max(abs(b), 1e-300)
    err = abs(a - b) / denom
    if err > tol:
        raise ValueError(f"Deterministic replay mismatch for {ctx}: stored={a!r} vs recomputed={b!r} (rel={err:.3e})")


def _validate_e1_binding(e1: dict[str, Any]) -> None:
    """Bind E1 summary booleans to actual stored forensic witnesses."""
    s = e1["summary"]
    rays = e1["rays"]
    if set(rays.keys()) != set(REQUIRED_RAYS):
        raise ValueError(f"E1 rays keys mismatch: {sorted(rays.keys())}")
    b1 = all(_strict_bool(rays[r]["bug1_literal_plus_I0_l100_x0p5"]["refuted_both_channels"], f"e1.{r}.b1") for r in REQUIRED_RAYS)
    b2 = all(_strict_bool(rays[r]["bug2_psi4_rounding"]["nonzero"], f"e1.{r}.b2") for r in REQUIRED_RAYS)
    b3 = all(_strict_bool(rays[r]["bug3_psi2_ne_mu1"]["violated"], f"e1.{r}.b3") for r in REQUIRED_RAYS)
    pi_wit = _strict_num(rays["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"], "e1.pi.K1") < 0.0
    n_b4 = sum(1 for r in REQUIRED_RAYS if _strict_bool(rays[r]["bug4_minus_P2_at_x1"]["certified_strictly_negative"], f"e1.{r}.b4") and _strict_num(rays[r]["bug4_minus_P2_at_x1"]["minus_P2_1_upper"], f"e1.{r}.b4u") < 0.0)
    n_b5 = sum(1 for r in REQUIRED_RAYS if _strict_bool(rays[r]["bug5_l2_x1_ig2_I0_vanishes"]["certified_strictly_negative"], f"e1.{r}.b5") and _strict_num(rays[r]["bug5_l2_x1_ig2_I0_vanishes"]["K2_l2_x1_upper"], f"e1.{r}.b5u") < 0.0)
    b6 = _strict_bool(rays["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["certified_strictly_negative"], "e1.7pi8.b6") and _strict_num(rays["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"], "e1.7pi8.cinf") < 0.0
    expected = {
        "all_5_sign_flip_refuted": b1,
        "all_5_psi4_rounding_nonzero": b2,
        "all_5_psi2_ne_mu1": b3,
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix": pi_wit,
        "three_rays_neg_minusP2_at_x1": (n_b4 == 3),
        "two_rays_l2_x1_ig2_negative": (n_b5 == 2),
        "ray_7pi8_cinf_negative_witness": b6,
    }
    for k, exp_v in expected.items():
        got = _strict_bool(s.get(k), f"e1.summary.{k}")
        if got is not exp_v:
            raise ValueError(f"E1 summary.{k}={got} disagrees with witness evidence {exp_v}")


def _validate_e2_binding(gate: dict[str, Any], e2: dict[str, Any]) -> dict[str, Any]:
    """Bind E2 ray flags, C_J1, partition continuity, K_tot < margin, and tail floors via pure-Fraction replay!

    Closes F03 & F06 (rejects #5426 K_tot=0/deleted K4, #5440/#5456 B_cut mismatch, #5447 x0 mismatch,
    #5462 L_cut=199/true, P5b C_J1=0.1, P5b tail c0_eff*10, and inward-rounded floats!).
    Returns verified E2 partition & per-ray K_tot/tail summary for wave25_handoff.json.
    """
    gate_L_cut = _strict_int(gate["verification_contract"]["E2_repaired_allspin_certification"]["L_cut_rlow"], "gate.L_cut_rlow")
    L_cut = _strict_int(e2.get("L_cut"), "e2.L_cut")
    if L_cut != gate_L_cut or L_cut <= 0 or L_cut % 2 != 0:
        raise ValueError(f"E2 L_cut={L_cut} invalid or mismatches frozen gate L_cut_rlow={gate_L_cut}")

    C_J1_q = _check_scalar_and_dyadic(e2, "certified_C_J1_ub", "up", "e2")
    if C_J1_q <= 0 or C_J1_q * C_J1_q < _C_J1_SQ_WITNESS_LB:
        raise ValueError(
            f"E2 certified_C_J1_ub={float(C_J1_q):.6f} falls below exact Bessel witness sqrt(2.13)*|J_1(2.13)| > 0.8384"
        )

    rays = e2["rays"]
    if set(rays.keys()) != set(REQUIRED_RAYS):
        raise ValueError(f"E2 rays keys mismatch: {sorted(rays.keys())}")

    expected_ell_min = {"ig1": L_cut + 2, "ig2": L_cut + 1}
    expected_parity = {"ig1": "even", "ig2": "all"}
    expected_x0 = Q(1, 10)
    common_B_cut: int | None = None
    common_b_mid: int | None = None
    per_ray_t3_summary: dict[str, dict[str, Any]] = {}

    for r in REQUIRED_RAYS:
        er = rays[r]
        # Verify exact rational identities directly from stored c_exact_rational & d_exact_rational:
        cq = [Q(s) for s in er["c_exact_rational"]]
        dq = [Q(s) for s in er["d_exact_rational"]]
        phig_q = _expand_phi_deg4(cq)
        phi0_q = _expand_phi_deg4(dq)
        mu0 = sum(cq[k] * _mom_q(k + 1, 0) for k in range(4))
        mu1 = sum(cq[k] * _mom_q(k + 1, 2) for k in range(4))
        psi2 = sum(dq[k] * _mom_q(k + 1, 2) for k in range(4))
        psi4 = sum(dq[k] * _mom_q(k + 1, 4) for k in range(4))
        psi6 = sum(dq[k] * _mom_q(k + 1, 6) for k in range(4))
        if Q(er["mu0_exact"]) != mu0 or Q(er["mu1_exact"]) != mu1 or Q(er["psi6_exact"]) != psi6:
            raise ValueError(f"E2 {r} exact rational moment mismatch")
        if _strict_bool(er["exact_psi2_eq_mu1"], f"e2.{r}.psi2") is not (psi2 == mu1):
            raise ValueError(f"E2 {r} exact_psi2_eq_mu1 disagrees with rational replay")
        if _strict_bool(er["exact_psi4_eq_0"], f"e2.{r}.psi4") is not (psi4 == 0):
            raise ValueError(f"E2 {r} exact_psi4_eq_0 disagrees with rational replay")
        if not (mu0 > 0 and mu0 - 6 * mu1 > 0 and psi6 < 0):
            raise ValueError(f"E2 {r} failed mu0>0 / mu0-6mu1>0 / psi6<0 check")
        c1_up_q = _check_scalar_and_dyadic(er, "c1_eff_upper", "up", f"e2.{r}")
        _check_scalar_and_dyadic(er, "c0_eff_upper", "up", f"e2.{r}")
        beats_actual = float(c1_up_q) < _strict_num(er["hmrv_table2_c1"], f"e2.{r}.hc1")
        if _strict_bool(er["strictly_beats_hmrv_c1"], f"e2.{r}.beats") is not beats_actual:
            raise ValueError(f"E2 {r} strictly_beats_hmrv_c1 disagrees with numeric values")

        # Bind top-level sub-stage booleans to nested R_low, T2, T3 blocks:
        for top_k, nested_val in (
            ("rlow_ig1_certified", er["R_low"]["ig1_certified"]),
            ("rlow_ig2_certified", er["R_low"]["ig2_certified"]),
            ("t2_ig1_certified", er["T2"]["t2_ig1_certified"]),
            ("t2_ig2_certified", er["T2"]["t2_ig2_certified"]),
            ("t3_ig1_certified", er["T3"]["ig1"]["certified"]),
            ("t3_ig2_certified", er["T3"]["ig2"]["certified"]),
        ):
            tv = _strict_bool(er[top_k], f"e2.{r}.{top_k}")
            nv = _strict_bool(nested_val, f"e2.{r}.nested.{top_k}")
            if tv is not nv:
                raise ValueError(f"E2 {r} {top_k}={tv} disagrees with nested block {nv}")

        # R_low partition endpoints & directed dyadics:
        rlow = er["R_low"]
        if _strict_int(rlow.get("L_cut"), f"e2.{r}.R_low.L_cut") != L_cut:
            raise ValueError(f"E2 {r} R_low.L_cut mismatch with top-level L_cut={L_cut}")
        if _strict_int(rlow.get("ig1_ell_max_even"), f"e2.{r}.R_low.ig1_max") != L_cut:
            raise ValueError(f"E2 {r} R_low.ig1_ell_max_even != {L_cut}")
        if _strict_int(rlow.get("ig2_ell_max"), f"e2.{r}.R_low.ig2_max") != L_cut:
            raise ValueError(f"E2 {r} R_low.ig2_ell_max != {L_cut}")
        if _check_scalar_and_dyadic(rlow, "ig1_min_lb", "down", f"e2.{r}.R_low") <= 0:
            raise ValueError(f"E2 {r} non-positive R_low ig1_min_lb")
        if _check_scalar_and_dyadic(rlow, "ig2_min_lb", "down", f"e2.{r}.R_low") <= 0:
            raise ValueError(f"E2 {r} non-positive R_low ig2_min_lb")

        # T2 partition endpoints & directed dyadics:
        t2 = er["T2"]
        if _strict_int(t2.get("ell_min_ig1"), f"e2.{r}.T2.ell_min_ig1") != expected_ell_min["ig1"]:
            raise ValueError(f"E2 {r} T2.ell_min_ig1 != {expected_ell_min['ig1']}")
        if _strict_int(t2.get("ell_min_ig2"), f"e2.{r}.T2.ell_min_ig2") != expected_ell_min["ig2"]:
            raise ValueError(f"E2 {r} T2.ell_min_ig2 != {expected_ell_min['ig2']}")
        if Q(t2.get("x0_ig1", "")) != expected_x0 or Q(t2.get("x0_ig2", "")) != expected_x0:
            raise ValueError(f"E2 {r} T2 x0 split mismatch: got ({t2.get('x0_ig1')!r}, {t2.get('x0_ig2')!r}), expected '1/10'")
        if _check_scalar_and_dyadic(t2, "ig1_min_M1_over_x3_lb", "down", f"e2.{r}.T2") <= 0:
            raise ValueError(f"E2 {r} non-positive T2 ig1 M1/x3")
        if _check_scalar_and_dyadic(t2, "ig1_min_margin_on_x0_to_1", "down", f"e2.{r}.T2") <= 0:
            raise ValueError(f"E2 {r} non-positive T2 ig1 margin")
        if _check_scalar_and_dyadic(t2, "ig2_min_M2_over_x3_lb", "down", f"e2.{r}.T2") <= 0:
            raise ValueError(f"E2 {r} non-positive T2 ig2 M2/x3")
        if _check_scalar_and_dyadic(t2, "ig2_min_margin_on_x0_to_1", "down", f"e2.{r}.T2") <= 0:
            raise ValueError(f"E2 {r} non-positive T2 ig2 margin")

        # T3 full partition join + K_tot < margin + pure-Fraction tail replay on BOTH channels!
        W_tot = _get_W_tot_polys(phig_q, phi0_q)
        per_ray_t3_summary[r] = {}
        for s_idx, ch in ((1, "ig1"), (2, "ig2")):
            t3c = er["T3"][ch]
            ch_ctx = f"e2.{r}.T3.{ch}"
            ell_min = _strict_int(t3c.get("ell_min"), f"{ch_ctx}.ell_min")
            if ell_min != expected_ell_min[ch]:
                raise ValueError(f"{ch_ctx}.ell_min={ell_min} != {expected_ell_min[ch]} (spin partition gap!)")
            if t3c.get("ell_parity") != expected_parity[ch]:
                raise ValueError(f"{ch_ctx}.ell_parity={t3c.get('ell_parity')!r} != {expected_parity[ch]!r}")
            if Q(t3c.get("x0", "")) != expected_x0 or t3c.get("x0") != t2[f"x0_{ch}"]:
                raise ValueError(f"{ch_ctx}.x0={t3c.get('x0')!r} mismatches T2 x0={t2[f'x0_{ch}']!r}")

            f0 = t3c["finite_0_18"]
            f1 = t3c["finite_18_Bcut"]
            tl = t3c["tail_ge_Bcut"]
            if _strict_int(f0.get("b_lo"), f"{ch_ctx}.f0.b_lo") != 0:
                raise ValueError(f"{ch_ctx}.finite_0_18.b_lo must be 0")
            b_mid = _strict_int(f0.get("b_hi"), f"{ch_ctx}.f0.b_hi")
            if b_mid <= 0 or _strict_int(f1.get("b_lo"), f"{ch_ctx}.f1.b_lo") != b_mid:
                raise ValueError(f"{ch_ctx} b-band join broken at b_mid={b_mid} vs {f1.get('b_lo')}")
            b_hi_f1 = _strict_int(f1.get("b_hi"), f"{ch_ctx}.f1.b_hi")
            B_cut = _strict_int(t3c.get("B_cut"), f"{ch_ctx}.B_cut")
            B_tail = _strict_int(tl.get("B_cut"), f"{ch_ctx}.tail.B_cut")
            if not (b_hi_f1 == B_cut == B_tail and B_cut > b_mid):
                raise ValueError(f"{ch_ctx} B_cut join mismatch: finite_hi={b_hi_f1}, ch.B_cut={B_cut}, tail.B_cut={B_tail}")
            if common_B_cut is None:
                common_B_cut = B_cut
                common_b_mid = b_mid
            elif B_cut != common_B_cut or b_mid != common_b_mid:
                raise ValueError(f"{ch_ctx} B_cut/b_mid ({B_cut}/{b_mid}) differs from other channels ({common_B_cut}/{common_b_mid})")

            if not (
                _strict_bool(f0["certified"], f"{ch_ctx}.f0.cert")
                and _strict_bool(f1["certified"], f"{ch_ctx}.f1.cert")
                and _strict_bool(tl["certified_positive_all_b_ge_Bcut_all_lam"], f"{ch_ctx}.tail.cert")
            ):
                raise ValueError(f"{ch_ctx} nested boolean certification False")
            if _check_scalar_and_dyadic(f0, "min_cinf_lb", "down", f"{ch_ctx}.f0") <= 0:
                raise ValueError(f"{ch_ctx}.f0 non-positive min_cinf_lb")
            if _check_scalar_and_dyadic(f0, "min_full_expr_lb", "down", f"{ch_ctx}.f0") <= 0:
                raise ValueError(f"{ch_ctx}.f0 non-positive min_full_expr_lb")
            if _check_scalar_and_dyadic(f1, "min_cinf_lb", "down", f"{ch_ctx}.f1") <= 0:
                raise ValueError(f"{ch_ctx}.f1 non-positive min_cinf_lb")
            if _check_scalar_and_dyadic(f1, "min_full_expr_lb", "down", f"{ch_ctx}.f1") <= 0:
                raise ValueError(f"{ch_ctx}.f1 non-positive min_full_expr_lb")

            # Replay K4_and_growth remainder evidence (kills #5426 K_tot=0 / deleted K4 and C_J1=0.1!):
            k4 = t3c.get("K4_and_growth")
            if not isinstance(k4, dict):
                raise ValueError(f"{ch_ctx} missing K4_and_growth block")
            M_r_q = _check_scalar_and_dyadic(k4, "M_r_over_u_ub", "up", f"{ch_ctx}.K4")
            int_q_q = _check_scalar_and_dyadic(k4, "int_abs_q_ub", "up", f"{ch_ctx}.K4")
            exp_g_q = _check_scalar_and_dyadic(k4, "exp_gronwall_ub", "up", f"{ch_ctx}.K4")
            iPhi_q = _check_scalar_and_dyadic(k4, "int_Phi_t32_ub", "up", f"{ch_ctx}.K4")
            iB_q = _check_scalar_and_dyadic(k4, "int_B_Phi_ub", "up", f"{ch_ctx}.K4")
            iPsi_q = _check_scalar_and_dyadic(k4, "int_dPsi_ub", "up", f"{ch_ctx}.K4")
            K_LG_q = _check_scalar_and_dyadic(k4, "K_LG_ub", "up", f"{ch_ctx}.K4")
            K_Phi_q = _check_scalar_and_dyadic(k4, "K_Phi_ub", "up", f"{ch_ctx}.K4")
            K_Psi_q = _check_scalar_and_dyadic(k4, "K_Psi_ub", "up", f"{ch_ctx}.K4")
            K_tot_q = _check_scalar_and_dyadic(k4, "K_tot_ub", "up", f"{ch_ctx}.K4")
            m_min_q = _check_scalar_and_dyadic(k4, "m_min_lb", "down", f"{ch_ctx}.K4")
            _check_scalar_and_dyadic(k4, "r_min_lb", "down", f"{ch_ctx}.K4")
            c6_q = _check_scalar_and_dyadic(k4, "c6_lb", "down", f"{ch_ctx}.K4")
            c4_q = _check_scalar_and_dyadic(k4, "c4_lb", "down", f"{ch_ctx}.K4")
            bt_star_q = _check_scalar_and_dyadic(k4, "bt_star_ub", "up", f"{ch_ctx}.K4")

            r0_exact = Q(7, 240) if s_idx == 1 else Q(3367, 240)
            if M_r_q < r0_exact:
                raise ValueError(f"{ch_ctx} M_r_over_u_ub={float(M_r_q)} < exact r/u(0)={r0_exact}")
            nu_min_q = Q(ell_min) + Q(1, 2)
            if int_q_q <= 0 or exp_g_q < Q(1) + int_q_q / nu_min_q:
                raise ValueError(f"{ch_ctx} invalid Gronwall factor exp_gronwall_ub")
            if iPhi_q <= 0 or iB_q <= 0 or iPsi_q <= 0:
                raise ValueError(f"{ch_ctx} non-positive Jet2D integral bound")
            if K_LG_q <= 0 or K_LG_q < C_J1_q * M_r_q * exp_g_q * iPhi_q / Q(4):
                raise ValueError(f"{ch_ctx} K_LG_ub fails formula replay against C_J1*M_r*exp_gronwall*int_Phi/4")
            if K_Phi_q <= 0 or K_Phi_q < _SQRT_2_OVER_PI_LB * iB_q:
                raise ValueError(f"{ch_ctx} K_Phi_ub fails formula replay against sqrt(2/pi)*int_B_Phi")
            if K_Psi_q <= 0 or K_Psi_q < C_J1_q * iPsi_q:
                raise ValueError(f"{ch_ctx} K_Psi_ub fails formula replay against C_J1*int_dPsi")
            if K_tot_q <= 0 or K_tot_q < K_LG_q + K_Phi_q + K_Psi_q:
                raise ValueError(f"{ch_ctx} K_tot_ub < K_LG + K_Phi + K_Psi")
            if m_min_q <= 0 or c6_q <= 0 or bt_star_q <= 0:
                raise ValueError(f"{ch_ctx} non-positive growth constants")

            # Replay tail_ge_Bcut (K_tot < margin, d6_lb, pure-Fraction c0_b3 & M_W, ratio, c0_eff_quadratic_lb):
            c0_b3_q = _check_scalar_and_dyadic(tl, "c0_b3_Cinf_lb", "down", f"{ch_ctx}.tail")
            c0_eff_q = _check_scalar_and_dyadic(tl, "c0_eff_quadratic_lb", "down", f"{ch_ctx}.tail")
            d6_q = _check_scalar_and_dyadic(tl, "d6_b6_excess_lb", "down", f"{ch_ctx}.tail")
            M_W_q = _check_scalar_and_dyadic(tl, "M_W_b_abs_ub", "up", f"{ch_ctx}.tail")
            _check_scalar_and_dyadic(tl, "w_b_direct_lb", "down", f"{ch_ctx}.tail")
            ratio_q = _check_scalar_and_dyadic(tl, "discriminant_ratio_4AD_over_B2_at_Bcut", "down", f"{ch_ctx}.tail")

            sqrtB_lo, sqrtB_hi = _sqrt_bounds_q(Q(B_cut))
            B_9_2_lo = (Q(B_cut) ** 4) * sqrtB_lo
            B_9_2_hi = (Q(B_cut) ** 4) * sqrtB_hi
            neg_c4_pen = Q(0) if c4_q >= 0 else (-c4_q) / Q(B_cut * B_cut)
            K_margin_lb = (c6_q - neg_c4_pen) * B_9_2_lo
            if K_tot_q >= K_margin_lb:
                raise ValueError(f"{ch_ctx} K_tot_ub={float(K_tot_q)} >= available margin {float(K_margin_lb)} at B_cut={B_cut}")
            d6_recomp_ub = c6_q - neg_c4_pen - K_tot_q / B_9_2_hi
            if d6_q <= 0 or d6_q > d6_recomp_ub:
                raise ValueError(f"{ch_ctx} d6_b6_excess_lb={float(d6_q)} exceeds exact recomputed bound {float(d6_recomp_ub)}")

            c0_ub_cap, _ = _pure_fraction_tail_bounds(phig_q, power_p=3, B_cut=B_cut)
            _, M_W_lb_floor = _pure_fraction_tail_bounds(W_tot[s_idx], power_p=1, B_cut=B_cut)
            if c0_b3_q <= 0 or c0_b3_q > c0_ub_cap:
                raise ValueError(f"{ch_ctx} c0_b3_Cinf_lb={float(c0_b3_q)} exceeds exact pure-Fraction tail cap {float(c0_ub_cap)}")
            if abs(float(c0_b3_q) - float(c0_ub_cap)) / max(abs(float(c0_ub_cap)), 1e-300) > 1e-4:
                raise ValueError(f"{ch_ctx} c0_b3_Cinf_lb drifted from B_cut={B_cut} analytic formula")
            if M_W_q < M_W_lb_floor or M_W_q <= 0:
                raise ValueError(f"{ch_ctx} M_W_b_abs_ub={float(M_W_q)} below pure-Fraction lower floor {float(M_W_lb_floor)}")

            ratio_recomp_ub = (Q(4) * c0_b3_q * d6_q * (Q(B_cut) ** 5)) / (M_W_q * M_W_q)
            if ratio_q <= Q(1) or ratio_q > ratio_recomp_ub:
                raise ValueError(f"{ch_ctx} discriminant_ratio={float(ratio_q)} exceeds exact formula {float(ratio_recomp_ub)}")
            if abs(float(ratio_q) - float(ratio_recomp_ub)) / float(ratio_recomp_ub) > 1e-6:
                raise ValueError(f"{ch_ctx} discriminant_ratio drifted from B_cut={B_cut} exact formula")
            c0_eff_recomp_ub = c0_b3_q * (Q(1) - Q(1) / ratio_q)
            if c0_eff_q <= 0 or c0_eff_q > c0_eff_recomp_ub:
                raise ValueError(f"{ch_ctx} c0_eff_quadratic_lb={float(c0_eff_q)} exceeds exact quadratic floor {float(c0_eff_recomp_ub)}")

            per_ray_t3_summary[r][ch] = {
                "ell_min": ell_min,
                "ell_parity": t3c["ell_parity"],
                "x0": t3c["x0"],
                "B_cut": B_cut,
                "M_r_over_u_ub": k4["M_r_over_u_ub"],
                "M_r_over_u_ub_dyadic": k4["M_r_over_u_ub_dyadic"],
                "K_LG_ub": k4["K_LG_ub"],
                "K_LG_ub_dyadic": k4["K_LG_ub_dyadic"],
                "K_Phi_ub": k4["K_Phi_ub"],
                "K_Phi_ub_dyadic": k4["K_Phi_ub_dyadic"],
                "K_Psi_ub": k4["K_Psi_ub"],
                "K_Psi_ub_dyadic": k4["K_Psi_ub_dyadic"],
                "K_tot_ub": k4["K_tot_ub"],
                "K_tot_ub_dyadic": k4["K_tot_ub_dyadic"],
                "K_tot_margin_lb": float(K_margin_lb),
                "c6_lb": k4["c6_lb"],
                "c6_lb_dyadic": k4["c6_lb_dyadic"],
                "c4_lb": k4["c4_lb"],
                "c4_lb_dyadic": k4["c4_lb_dyadic"],
                "d6_b6_excess_lb": tl["d6_b6_excess_lb"],
                "d6_b6_excess_lb_dyadic": tl["d6_b6_excess_lb_dyadic"],
                "c0_b3_Cinf_lb": tl["c0_b3_Cinf_lb"],
                "c0_b3_Cinf_lb_dyadic": tl["c0_b3_Cinf_lb_dyadic"],
                "c0_eff_quadratic_lb": tl["c0_eff_quadratic_lb"],
                "c0_eff_quadratic_lb_dyadic": tl["c0_eff_quadratic_lb_dyadic"],
                "M_W_b_abs_ub": tl["M_W_b_abs_ub"],
                "M_W_b_abs_ub_dyadic": tl["M_W_b_abs_ub_dyadic"],
                "discriminant_ratio_4AD_over_B2_at_Bcut": tl["discriminant_ratio_4AD_over_B2_at_Bcut"],
                "discriminant_ratio_4AD_over_B2_at_Bcut_dyadic": tl["discriminant_ratio_4AD_over_B2_at_Bcut_dyadic"],
            }

    t4 = e2["t4_spotchecks"]
    if type(t4.get("spotcheck_count")) is not int or t4["spotcheck_count"] != len(t4["rows"]):
        raise ValueError("E2 T4 spotcheck_count disagrees with rows length or is non-int")
    all_t4_ok = all(
        _strict_bool(row["exact_exceeds_lb_and_pos"], "e2.t4.row")
        and _strict_num(row["exact_quadrature"], "e2.t4.ex") > _strict_num(row["certified_lb"], "e2.t4.lb") > 0.0
        for row in t4["rows"]
    )
    if _strict_bool(t4["all_spotchecks_above_certified_lb"], "e2.t4.all") is not all_t4_ok:
        raise ValueError("E2 T4 all_spotchecks_above_certified_lb disagrees with rows")

    assert common_B_cut is not None and common_b_mid is not None
    return {
        "partition": {
            "L_cut": L_cut,
            "ell_min": expected_ell_min,
            "ell_parity": expected_parity,
            "x0_t2_t3_split": "1/10",
            "t3_b_bands": [[0, common_b_mid], [common_b_mid, common_B_cut], [common_B_cut, "inf"]],
            "B_cut": common_B_cut,
        },
        "t3_summary": per_ray_t3_summary,
    }


def _validate_e3_deterministic_replay(
    gate: dict[str, Any], e2: dict[str, Any], e3: dict[str, Any], loaded_inputs: dict[str, Any]
) -> None:
    """Pure-stdlib deterministic replay binding ALL E3 summary flags & numeric bounds (closes @krypton #3552)."""
    cg = gate["physical_constants_frozen"]
    alpha = 1.0 / float(Q(cg["alpha_inv"]))
    MP = float(Q(cg["MP_reduced_GeV"]))
    H0 = float(Q("2.1332e-42") * Q("0.6736"))
    m_e = float(Q(cg["m_e_GeV"]))
    M_W = float(Q(cg["M_W_GeV"]))
    m_pi = float(Q(cg["m_pi_charged_GeV"]))
    hadron_box_rel = float(Q(cg["hadron_box_rel_g2"]))

    sm = loaded_inputs["sm_light_spectrum_v1.json"]
    hb = loaded_inputs["beta_g2_handoff.json"]
    ws = loaded_inputs["w_sector_v1.json"]
    ref = loaded_inputs["g2_g3_results.json"]

    g2_dirac = float(Q(hb["species"]["dirac"]["g2_alpha2_over_m4"]))
    beta_dirac = float(Q(hb["species"]["dirac"]["beta_alpha_over_pi_m2"]))
    w_sp = ws["species"][0]
    g2_W_c = float(8 * (Q(w_sp["eh_c1_per_nc_q4_alpha2_over_m4"]) + Q(w_sp["eh_c2_per_nc_q4_alpha2_over_m4"])))
    beta_W_c = float(Q(ref["W_inputs"]["beta_W_alpha_over_pi_m2"]))

    g2_ferm = 0.0
    beta_ferm = 0.0
    beta_lept = 0.0
    g2_e = 0.0
    for sp in sm["dirac_species"]:
        m_sp = float(Q(sp["mass_GeV"]))
        ncq4 = float(Q(sp["N_c_Q4"]))
        ncq2 = float(Q(sp["N_c_Q2"]))
        g2_s = g2_dirac * ncq4 * (alpha ** 2) / (m_sp ** 4)
        beta_s = beta_dirac * ncq2 * alpha / (math.pi * (m_sp ** 2))
        g2_ferm += g2_s
        beta_ferm += beta_s
        if sp["kind"] == "lepton":
            beta_lept += beta_s
        if sp["name"] == "e":
            g2_e = g2_s

    g2_W = g2_W_c * (alpha ** 2) / (M_W ** 4)
    beta_W = beta_W_c * alpha / (math.pi * (M_W ** 2))
    beta_pi = alpha / (720.0 * math.pi * (m_pi ** 2))

    g2_tot = g2_ferm + g2_W
    g2_lo = g2_e * (1.0 - hadron_box_rel)
    beta_lo = abs(beta_lept + beta_W + beta_pi)
    beta_hi = abs(beta_ferm + beta_W)

    def _low_e_exact(cq: list[Q], eps: float) -> tuple[float, float, float]:
        phig = _expand_phi_deg4(cq)
        mu0_e = sum(float(phig[k]) * (1.0 - eps ** (k + 1)) / (k + 1) for k in range(1, len(phig)))
        fmu1_e = 4.0 * sum(float(phig[k]) * (1.0 - eps ** (k + 3)) / (k + 3) for k in range(1, len(phig)))
        pole_e = float(phig[1]) * math.log(1.0 / eps) + sum(
            float(phig[k]) * (1.0 - eps ** (k - 1)) / (k - 1) for k in range(2, len(phig))
        )
        return mu0_e, fmu1_e, pole_e

    cq_pi2 = [Q(s) for s in e2["rays"]["pi/2"]["c_exact_rational"]]
    cq_pi = [Q(s) for s in e2["rays"]["pi"]["c_exact_rational"]]

    all_sm_ok = True
    for scale_label, M_val in (("M_eq_me_primary", m_e), ("M_eq_2me_secondary", 2.0 * m_e)):
        sc = e3["scales"][scale_label]
        eps = H0 / M_val
        log_m = math.log(M_val / H0)
        g2_lo_d = g2_lo * (M_val ** 2) * (MP ** 2)
        g2_tot_d = g2_tot * (M_val ** 2) * (MP ** 2)
        b2_lo_d = (beta_lo ** 2) * (M_val ** 4)
        b2_hi_d = (beta_hi ** 2) * (M_val ** 4)

        # Verify all 5 rays x 4 corners inside:
        for rname in REQUIRED_RAYS:
            rcq = [Q(s) for s in e2["rays"][rname]["c_exact_rational"]]
            mu0_e, fmu1_e, pole_e = _low_e_exact(rcq, eps)
            rblock = sc["rays"][rname]
            for clab, g2d, b2d in (
                ("g2_lower_beta_lo", g2_lo_d, b2_lo_d),
                ("g2_lower_beta_hi", g2_lo_d, b2_hi_d),
                ("g2_total_beta_lo", g2_tot_d, b2_lo_d),
                ("g2_total_beta_hi", g2_tot_d, b2_hi_d),
            ):
                recomp_lhs = mu0_e * g2d + fmu1_e * b2d + pole_e
                _check_scalar_and_dyadic(rblock["corners"][clab], "lhs_lb", "down", f"e3.{scale_label}.{rname}.{clab}")
                stored_lhs = _strict_num(rblock["corners"][clab]["lhs_lb"], f"e3.{scale_label}.{rname}.{clab}.lhs")
                inside_v = _strict_bool(rblock["corners"][clab]["inside"], f"e3.{scale_label}.{rname}.{clab}.in")
                _rel_close(stored_lhs, recomp_lhs, tol=1e-11, ctx=f"e3.{scale_label}.{rname}.{clab}")
                if not (inside_v and stored_lhs > 0.0):
                    all_sm_ok = False

        # Deterministic replay of G3 species ceilings (closes @krypton #3552 mutation #1 + F06 dyadics!):
        mu0_p2, fmu1_p2, pole_p2 = _low_e_exact(cq_pi2, eps)
        A_c = -fmu1_p2
        g3 = sc["g3_certified_pi2"]
        _check_scalar_and_dyadic(g3, "beta2_M4_ceiling_at_g2_eq_0_upper", "up", f"e3.{scale_label}.g3")
        _check_scalar_and_dyadic(g3, "beta2_slope_mu0_over_4abs_mu1_upper", "up", f"e3.{scale_label}.g3")
        _check_scalar_and_dyadic(g3, "N_SM_max_conservative_upper", "up", f"e3.{scale_label}.g3")
        _check_scalar_and_dyadic(g3, "N_SM_max_tight_beta_hi_upper", "up", f"e3.{scale_label}.g3")
        for slab, srow in g3["species_bounds"].items():
            _check_scalar_and_dyadic(srow, "N_SM_max_upper", "up", f"e3.{scale_label}.g3.{slab}")
            _check_scalar_and_dyadic(srow, "N_SM_max_over_MP2_M2_upper", "up", f"e3.{scale_label}.g3.{slab}")
        _rel_close(_strict_num(g3["beta2_M4_ceiling_at_g2_eq_0_upper"], "e3.g3.ceil0"), pole_p2 / A_c, ctx=f"{scale_label}.ceil0")
        _rel_close(_strict_num(g3["beta2_slope_mu0_over_4abs_mu1_upper"], "e3.g3.slope"), mu0_p2 / A_c, ctx=f"{scale_label}.slope")

        def _n_max(g2d: float, b2d: float) -> float:
            aq, bq, cq_ = A_c * b2d, mu0_p2 * g2d, pole_p2
            return (bq + math.sqrt(bq * bq + 4.0 * aq * cq_)) / (2.0 * aq)

        recomp_n_cons = _n_max(g2_tot_d, b2_lo_d)
        recomp_n_tight = _n_max(g2_tot_d, b2_hi_d)
        stored_n_cons = _strict_num(g3["N_SM_max_conservative_upper"], f"e3.{scale_label}.N_cons")
        nested_n_cons = _strict_num(g3["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper"], f"e3.{scale_label}.N_cons_nested")
        stored_n_tight = _strict_num(g3["N_SM_max_tight_beta_hi_upper"], f"e3.{scale_label}.N_tight")
        nested_n_tight = _strict_num(g3["species_bounds"]["g2_total_beta_hi"]["N_SM_max_upper"], f"e3.{scale_label}.N_tight_nested")
        if stored_n_cons != nested_n_cons or stored_n_tight != nested_n_tight:
            raise ValueError(f"E3 {scale_label} top-level vs nested N_SM_max mismatch")
        if g3["N_SM_max_conservative_upper_dyadic"] != g3["species_bounds"]["conservative_g2_total_beta_lo"]["N_SM_max_upper_dyadic"]:
            raise ValueError(f"E3 {scale_label} conservative N_SM_max dyadic mismatch")
        if g3["N_SM_max_tight_beta_hi_upper_dyadic"] != g3["species_bounds"]["g2_total_beta_hi"]["N_SM_max_upper_dyadic"]:
            raise ValueError(f"E3 {scale_label} tight N_SM_max dyadic mismatch")
        _rel_close(stored_n_cons, recomp_n_cons, tol=1e-11, ctx=f"e3.{scale_label}.N_SM_max_conservative_upper")
        _rel_close(stored_n_tight, recomp_n_tight, tol=1e-11, ctx=f"e3.{scale_label}.N_SM_max_tight_beta_hi_upper")

        # Deterministic replay of pi-ray G2 comparison & sharpening factor:
        mu0_pi, fmu1_pi, pole_pi = _low_e_exact(cq_pi, eps)
        ex1_neg = 28.01 * log_m + 42.0 - 91.0 * 28.01 / 30.0
        pi_neg_hi = (pole_pi + fmu1_pi * b2_hi_d) / mu0_pi
        recomp_k_pi = pi_neg_hi / g2_lo_d
        recomp_sharp = ex1_neg / pi_neg_hi
        g2c = sc["g2_pi_ray_comparison"]
        _check_scalar_and_dyadic(g2c, "ex2_pi_c1_10p9_allowed_negativity_at_beta0_upper", "up", f"e3.{scale_label}.g2c")
        _check_scalar_and_dyadic(g2c, "ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper", "up", f"e3.{scale_label}.g2c")
        _check_scalar_and_dyadic(g2c, "k_star_ex2_pi_10p9_at_betaSM_hi_upper", "up", f"e3.{scale_label}.g2c")
        _check_scalar_and_dyadic(g2c, "sharpening_factor_ex1_over_ex2_pi_lb", "down", f"e3.{scale_label}.g2c")
        _rel_close(_strict_num(g2c["ex1_c1_28p01_allowed_negativity"], "e3.ex1_neg"), ex1_neg, ctx=f"{scale_label}.ex1_neg")
        _rel_close(_strict_num(g2c["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"], "e3.pi_neg"), pi_neg_hi, ctx=f"{scale_label}.pi_neg")
        _rel_close(_strict_num(g2c["k_star_ex2_pi_10p9_at_betaSM_hi_upper"], "e3.k_pi"), recomp_k_pi, ctx=f"{scale_label}.k_pi")
        _rel_close(_strict_num(g2c["sharpening_factor_ex1_over_ex2_pi_lb"], "e3.sharp"), recomp_sharp, ctx=f"{scale_label}.sharp")

    # Full pure-Fraction replay of outward-rounded route-specific IR cutoffs (closes F05 / #5404 / #5437 / F06!):
    eps_q = (Q("2.1332e-42") * Q("0.6736")) / Q(cg["m_e_GeV"])
    eps2_q = eps_q * eps_q
    ig_amp_q = (Q(1) + eps2_q) / ((Q(1) - eps2_q) ** 2)
    sx0_lo, sx0_hi = _sqrt_bounds_q(Q(1, 10))
    asin_lo, asin_hi = _asin_bounds_q(sx0_lo, sx0_hi)
    sinc_inv_ub = sx0_hi / asin_lo
    sinc_inv_lb = sx0_lo / asin_hi

    all_ir_ok = True
    for rname in REQUIRED_RAYS:
        ir = e3["g1c_ir_cutoffs_H0_over_me"][rname]
        er = e2["rays"][rname]
        phig_q = _expand_phi_deg4([Q(s) for s in er["c_exact_rational"]])
        phi0_q = _expand_phi_deg4([Q(s) for s in er["d_exact_rational"]])
        M_g_exact = sum(abs(phig_q[k]) * (eps_q ** (k - 1)) for k in range(1, len(phig_q)))
        M_0_exact = sum(abs(phi0_q[k]) * (eps_q ** (k - 1)) for k in range(1, len(phi0_q)))
        M_g_q = _check_scalar_and_dyadic(ir, "M_g_ub", "up", f"e3.ir.{rname}")
        M_0_q = _check_scalar_and_dyadic(ir, "M_0_ub", "up", f"e3.ir.{rname}")
        if M_g_q < M_g_exact or M_0_q < M_0_exact:
            raise ValueError(f"E3 IR {rname} M_g_ub/M_0_ub below exact polynomial bound")

        ch_bh_qs: dict[str, Q] = {}
        ch_nu_qs: dict[str, Q] = {}
        for ch in ("ig1", "ig2"):
            c = ir["channels"][ch]
            c_ctx = f"e3.ir.{rname}.{ch}"
            t3c = er["T3"][ch]
            emin = _strict_int(c.get("ell_min"), f"{c_ctx}.ell_min")
            if emin != _strict_int(t3c["ell_min"], f"e2.{rname}.T3.{ch}.ell_min"):
                raise ValueError(f"{c_ctx}.ell_min={emin} mismatches E2 T3 ell_min")
            if c.get("x_split") != t3c["x0"] or Q(c["x_split"]) != Q(1, 10):
                raise ValueError(f"{c_ctx}.x_split={c.get('x_split')!r} mismatches E2 T3 x0={t3c['x0']!r}")

            # Direct byte/dict binding of E3's tail floor to E2's verified c0_eff_quadratic_lb (closes F05 & F06!):
            e2_c0_eff_d = t3c["tail_ge_Bcut"]["c0_eff_quadratic_lb_dyadic"]
            if c.get("c0_eff_quadratic_lb_from_e2_dyadic") != e2_c0_eff_d:
                raise ValueError(f"{c_ctx} c0_eff_quadratic_lb_from_e2_dyadic mismatches E2 tail floor")
            c0_eff_e2_q = _check_scalar_and_dyadic(c, "c0_eff_quadratic_lb_from_e2", "down", c_ctx)

            nu_min_q = Q(emin) + Q(1, 2)
            s_lo, s_hi = _sqrt_bounds_q(Q(emin * (emin + 1)))
            rho_lb_exact = (s_lo / nu_min_q) * sinc_inv_lb
            rho_ub_exact = (s_hi / nu_min_q) * sinc_inv_ub

            rho_q = _check_scalar_and_dyadic(c, "rho_coord_route_specific_lb", "down", c_ctx)
            if not (Q(0) < rho_q <= rho_ub_exact) or abs(float(rho_q) - float(rho_lb_exact)) / float(rho_lb_exact) > 1e-11:
                raise ValueError(f"{c_ctx} rho_coord_route_specific_lb={float(rho_q)} fails exact replay")

            dg_q = _check_scalar_and_dyadic(c, "delta_IR_graviton_ub", "up", c_ctx)
            dtot_q = _check_scalar_and_dyadic(c, "delta_IR_total_at_b_tilde_max_ub", "up", c_ctx)
            flr_q = _check_scalar_and_dyadic(c, "certified_floor_at_b_tilde_max_lb", "down", c_ctx)
            i0_q = _check_scalar_and_dyadic(c, "i0_term_at_b_tilde_max_ub", "up", c_ctx)
            bt_q = _check_scalar_and_dyadic(c, "b_tilde_max_lb", "down", c_ctx)
            bh_q = _check_scalar_and_dyadic(c, "b_hmrv_max_lb", "down", c_ctx)
            nu_q = _check_scalar_and_dyadic(c, "nu_all_x_ceiling_lb", "down", c_ctx)
            if bt_q <= 0 or bh_q <= 0 or nu_q <= 0:
                raise ValueError(f"{c_ctx} non-positive IR ceiling")

            # Re-verify IR truncation inequality directly at exported bt_q (kills @pumice #5437!):
            dg_exact = Q(1, 2) * M_g_exact * ig_amp_q * eps2_q
            if dg_q < dg_exact:
                raise ValueError(f"{c_ctx} delta_IR_graviton_ub below exact bound")
            i0_ll1_exact = M_0_exact / (Q(3) * ((Q(1) - eps2_q) ** 2)) * (eps2_q ** 3)
            i0_const_exact = Q(3, 4) * M_0_exact * (eps2_q ** 2)
            i0_at_bt_exact = (i0_ll1_exact / (Q(16) * nu_min_q * nu_min_q)) * (bt_q ** 4) + (
                i0_const_exact / (Q(4) * nu_min_q * nu_min_q)
            ) * (bt_q ** 2)
            dtot_exact = dg_exact + i0_at_bt_exact
            flr_exact = c0_eff_e2_q / (bt_q ** 3)
            if i0_q < i0_at_bt_exact:
                raise ValueError(f"{c_ctx} i0_term_at_b_tilde_max_ub below exact bound at b_tilde={float(bt_q):.4e}")
            if dtot_q < dtot_exact:
                raise ValueError(f"{c_ctx} delta_IR_total_at_b_tilde_max_ub below exact bound at b_tilde={float(bt_q):.4e}")
            if flr_q > flr_exact:
                raise ValueError(f"{c_ctx} certified_floor_at_b_tilde_max_lb exceeds c0_eff/b_tilde^3")
            if not (dtot_exact < flr_exact and dtot_q < flr_q):
                raise ValueError(f"{c_ctx} IR truncation inequality violated at b_tilde={float(bt_q):.4e}: delta >= floor")

            # Re-derive b_hmrv_max_lb <= rho * b_tilde_max_lb and nu_all_x_ceiling_lb <= b_tilde / (2*asin(sqrt(x0))) (kills #5404!):
            if bh_q > rho_ub_exact * bt_q or bh_q > rho_q * bt_q:
                raise ValueError(f"{c_ctx} b_hmrv_max_lb={float(bh_q):.4e} exceeds rho * b_tilde_max_lb")
            if nu_q > bt_q / (Q(2) * asin_lo):
                raise ValueError(f"{c_ctx} nu_all_x_ceiling_lb={float(nu_q):.4e} exceeds b_tilde / (2*asin(sqrt(x0)))")

            ok_ch = (
                _strict_bool(c["certified_ir_pass"], f"{c_ctx}.ok")
                and _strict_bool(c["rlow_survives_finite_eps"], f"{c_ctx}.rlow")
                and _strict_bool(c["t2_survives_all_l_to_infinity"], f"{c_ctx}.t2")
                and _strict_bool(c["t3_finite_band_survives_finite_eps"], f"{c_ctx}.t3fin")
                and (dtot_q < flr_q)
            )
            all_ir_ok = all_ir_ok and ok_ch
            ch_bh_qs[ch] = bh_q
            ch_nu_qs[ch] = nu_q

        # Verify ray-level minima strictly equal min(ig1, ig2) (kills #5404 top-level edit!):
        min_bh_q = _check_scalar_and_dyadic(ir, "min_b_hmrv_max_lb", "down", f"e3.ir.{rname}")
        min_nu_q = _check_scalar_and_dyadic(ir, "min_nu_all_x_ceiling_lb", "down", f"e3.ir.{rname}")
        if min_bh_q != min(ch_bh_qs["ig1"], ch_bh_qs["ig2"]):
            raise ValueError(f"E3 IR {rname} min_b_hmrv_max_lb != min(ig1, ig2)")
        if min_nu_q != min(ch_nu_qs["ig1"], ch_nu_qs["ig2"]):
            raise ValueError(f"E3 IR {rname} min_nu_all_x_ceiling_lb != min(ig1, ig2)")
        if _strict_bool(ir["both_channels_ir_pass"], f"e3.ir.{rname}.both") is not True:
            all_ir_ok = False

    # Bind E3 summary_flags directly to verified recomputation!
    prim = e3["scales"]["M_eq_me_primary"]
    expected_e3_flags = {
        "pins_verified": True,
        "sm_inside_all_5_rays_both_hadronic_endpoints": all_sm_ok,
        "species_bound_N_SM_certified_finite": (prim["g3_certified_pi2"]["N_SM_max_conservative_upper"] > 1.0),
        "pi_ray_sharper_than_ex1_by_gt_2p4x": (prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"] > 2.4),
        "outward_rounded_ir_cutoffs_pass_H0_over_me": all_ir_ok,
    }
    sf = e3["summary_flags"]
    for k, exp_v in expected_e3_flags.items():
        got = _strict_bool(sf.get(k), f"e3.summary_flags.{k}")
        if got is not exp_v:
            raise ValueError(f"E3 summary_flags.{k}={got} disagrees with deterministic replay {exp_v}")


def _validate_e5_binding(e5: dict[str, Any]) -> None:
    """Bind E5 all_arial_only_pass strictly to individual figure font rows."""
    figs = e5["figures"]
    req = ("fig1_table2_forensic_audit", "fig2_certified_g2_beta2_and_g3_species")
    if set(figs.keys()) != set(req):
        raise ValueError(f"E5 figure keys mismatch: {sorted(figs.keys())}")
    all_ok = True
    for name in req:
        row = figs[name]
        fonts = row["embedded_fonts"]
        if type(fonts) is not list or not all(type(f) is str for f in fonts):
            raise ValueError(f"E5 {name} embedded_fonts invalid")
        row_ok = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)
        if _strict_bool(row["arial_only_pass"], f"e5.{name}.arial") is not row_ok:
            raise ValueError(f"E5 {name} arial_only_pass disagrees with embedded_fonts")
        all_ok = all_ok and row_ok
    if _strict_bool(e5["all_arial_only_pass"], "e5.all_arial") is not all_ok:
        raise ValueError("E5 all_arial_only_pass disagrees with individual figures")


def check_git_ancestry() -> dict[str, Any]:
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        return {
            "git_available": False,
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": True,
        }
    head = subprocess.run(
        ["git", "rev-parse", "--short=8", "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    rc_base = subprocess.run(
        ["git", "merge-base", "--is-ancestor", REQUIRED_ANCESTOR, "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    ).returncode
    quar_clean = True
    for bad in QUARANTINED:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        if rc != 1:
            quar_clean = False
    return {
        "git_available": True,
        "git_head_short": head,
        "required_ancestor": REQUIRED_ANCESTOR,
        "quarantined_commits": list(QUARANTINED),
        "clean_ancestry_no_quarantine": bool(rc_base == 0 and quar_clean),
    }


def build_handoff_dict() -> dict[str, Any]:
    gate_path = HERE / "design_gate.json"
    gate_sha = sha256_file(gate_path)
    if gate_sha != FROZEN_DESIGN_GATE_SHA256:
        raise ValueError(f"design_gate.json modified! got {gate_sha}, expected {FROZEN_DESIGN_GATE_SHA256}")
    gate = strict_json_load(gate_path)

    e1_path = RESULTS / "e1_table2_audit.json"
    e2_path = RESULTS / "e2_allspin_certification.json"
    e3_path = RESULTS / "e3_g3_sm_upgrade.json"
    e4_path = RESULTS / "lean_status.json"
    e5_path = RESULTS / "figure_font_audit.json"

    e1 = strict_json_load(e1_path)
    e2 = strict_json_load(e2_path)
    e3 = strict_json_load(e3_path)
    e4 = strict_json_load(e4_path)
    e5 = strict_json_load(e5_path)

    # Verify all 4 vendored SM input SHA-256 pins against frozen design_gate.json
    pinned_input_shas: dict[str, str] = {}
    loaded_inputs: dict[str, Any] = {}
    for fname, meta in gate["pinned_sm_inputs"].items():
        fpath = INPUTS / fname
        actual = sha256_file(fpath)
        if actual != meta["sha256"]:
            raise ValueError(f"Pinned input {fname} SHA mismatch: got {actual}, expected {meta['sha256']}")
        pinned_input_shas[fname] = actual
        loaded_inputs[fname] = strict_json_load(fpath)

    # Verify Lean source SHA matches lean_status.json
    lean_sha = sha256_file(HERE / "AuditEx2BetaG2.lean")
    if lean_sha != e4["lean_sha256"]:
        raise ValueError(f"AuditEx2BetaG2.lean SHA mismatch vs lean_status.json: {lean_sha} vs {e4['lean_sha256']}")

    # Strict deterministic binding of E1, E2, E3, E5 evidence BEFORE passing raw values to verdict.py!
    _validate_e1_binding(e1)
    e2_verified = _validate_e2_binding(gate, e2)
    _validate_e3_deterministic_replay(gate, e2, e3, loaded_inputs)
    _validate_e5_binding(e5)

    # Verify both figures exist as PNG + PDF
    f1_ok = (FIGURES / "fig1_table2_forensic_audit.png").exists() and (FIGURES / "fig1_table2_forensic_audit.pdf").exists()
    f2_ok = (FIGURES / "fig2_certified_g2_beta2_and_g3_species.png").exists() and (FIGURES / "fig2_certified_g2_beta2_and_g3_species.pdf").exists()

    ancestry = check_git_ancestry()

    # Pass raw JSON values UNCHANGED (zero bool() coercion!) directly into fail-closed verdict.compute_verdict:
    repaired_rays_flags: dict[str, dict[str, Any]] = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        repaired_rays_flags[r] = {
            "certified_negative_witness": er["certified_negative_witness"],
            "exact_psi2_eq_mu1": er["exact_psi2_eq_mu1"],
            "exact_psi4_eq_0": er["exact_psi4_eq_0"],
            "strictly_beats_hmrv_c1": er["strictly_beats_hmrv_c1"],
            "rlow_ig1_certified": er["rlow_ig1_certified"],
            "rlow_ig2_certified": er["rlow_ig2_certified"],
            "t2_ig1_certified": er["t2_ig1_certified"],
            "t2_ig2_certified": er["t2_ig2_certified"],
            "t3_ig1_certified": er["t3_ig1_certified"],
            "t3_ig2_certified": er["t3_ig2_certified"],
        }

    e1_flag_keys = (
        "all_5_sign_flip_refuted",
        "all_5_psi4_rounding_nonzero",
        "all_5_psi2_ne_mu1",
        "pi_direct_finite_l_neg_witness_after_sign_psi4_fix",
        "three_rays_neg_minusP2_at_x1",
        "two_rays_l2_x1_ig2_negative",
        "ray_7pi8_cinf_negative_witness",
    )
    verdict_payload = {
        "e1_table2_audit": {k: e1["summary"][k] for k in e1_flag_keys},
        "e2_repaired_rays": repaired_rays_flags,
        "e2_t4_spotchecks": {
            "spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "all_spotchecks_above_certified_lb": e2["t4_spotchecks"]["all_spotchecks_above_certified_lb"],
        },
        "e3_g3_sm": dict(e3["summary_flags"]),
        "e4_lean": {
            "returncode": e4["returncode"],
            "warnings": e4["warnings"],
            "sorry_count": e4["sorry_count"],
            "native_decide_count": e4["native_decide_count"],
            "theorem_count": e4["theorem_count"],
            "mutations_total": e4["mutations_total"],
            "mutations_rejected": e4["mutations_rejected"],
            "used_axioms": list(e4["used_axioms"]),
            "imports": list(e4["imports"]),
        },
        "provenance": {
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "figures": {
            "fig1_png_pdf_exist": f1_ok,
            "fig2_png_pdf_exist": f2_ok,
            "all_arial_only_pass": e5["all_arial_only_pass"],
        },
    }

    verdict = compute_verdict(verdict_payload)

    prim = e3["scales"]["M_eq_me_primary"]
    sec = e3["scales"]["M_eq_2me_secondary"]
    headline_rays = {}
    for r in REQUIRED_RAYS:
        er = e2["rays"][r]
        ir = e3["g1c_ir_cutoffs_H0_over_me"][r]
        headline_rays[r] = {
            "c_exact_rational": er["c_exact_rational"],
            "d_exact_rational": er["d_exact_rational"],
            "mu0_exact": er["mu0_exact"],
            "mu1_exact": er["mu1_exact"],
            "psi6_exact": er["psi6_exact"],
            "c1_eff_mid": er["c1_eff_mid"],
            "c1_eff_upper": er["c1_eff_upper"],
            "c1_eff_upper_dyadic": er["c1_eff_upper_dyadic"],
            "c0_eff_mid": er["c0_eff_mid"],
            "c0_eff_upper": er["c0_eff_upper"],
            "c0_eff_upper_dyadic": er["c0_eff_upper_dyadic"],
            "hmrv_table2_c1": er["hmrv_table2_c1"],
            "t3_channels": e2_verified["t3_summary"][r],
            "min_b_hmrv_max_lb_H0_over_me": ir["min_b_hmrv_max_lb"],
            "min_b_hmrv_max_lb_H0_over_me_dyadic": ir["min_b_hmrv_max_lb_dyadic"],
            "min_nu_all_x_ceiling_lb_H0_over_me": ir["min_nu_all_x_ceiling_lb"],
            "min_nu_all_x_ceiling_lb_H0_over_me_dyadic": ir["min_nu_all_x_ceiling_lb_dyadic"],
            "rho_coord_ig1_lb": ir["channels"]["ig1"]["rho_coord_route_specific_lb"],
            "rho_coord_ig1_lb_dyadic": ir["channels"]["ig1"]["rho_coord_route_specific_lb_dyadic"],
            "rho_coord_ig2_lb": ir["channels"]["ig2"]["rho_coord_route_specific_lb"],
            "rho_coord_ig2_lb_dyadic": ir["channels"]["ig2"]["rho_coord_route_specific_lb_dyadic"],
            "ir_channels": {
                ch: {
                    "ell_min": ir["channels"][ch]["ell_min"],
                    "x_split": ir["channels"][ch]["x_split"],
                    "c0_eff_quadratic_lb_from_e2_dyadic": ir["channels"][ch]["c0_eff_quadratic_lb_from_e2_dyadic"],
                    "b_tilde_max_lb": ir["channels"][ch]["b_tilde_max_lb"],
                    "b_tilde_max_lb_dyadic": ir["channels"][ch]["b_tilde_max_lb_dyadic"],
                    "b_hmrv_max_lb": ir["channels"][ch]["b_hmrv_max_lb"],
                    "b_hmrv_max_lb_dyadic": ir["channels"][ch]["b_hmrv_max_lb_dyadic"],
                    "nu_all_x_ceiling_lb": ir["channels"][ch]["nu_all_x_ceiling_lb"],
                    "nu_all_x_ceiling_lb_dyadic": ir["channels"][ch]["nu_all_x_ceiling_lb_dyadic"],
                }
                for ch in ("ig1", "ig2")
            },
        }

    return {
        "schema": "wave25_XA1_ex2_beta_g2_handoff_v1",
        "lane": "X-A1-Ex2-BetaG2",
        "worker": "vertex",
        "utc_date": "2026-12-05",
        "design_gate_sha256": gate_sha,
        "verdict_py_sha256": sha256_file(HERE / "verdict.py"),
        "lean_file_sha256": lean_sha,
        "pinned_sm_inputs_sha256": pinned_input_shas,
        "stage_artifact_sha256s": {
            "e1_table2_audit.json": sha256_file(e1_path),
            "e2_allspin_certification.json": sha256_file(e2_path),
            "e3_g3_sm_upgrade.json": sha256_file(e3_path),
            "lean_status.json": sha256_file(e4_path),
            "figure_font_audit.json": sha256_file(e5_path),
        },
        "ancestry": {
            "required_ancestor": REQUIRED_ANCESTOR,
            "quarantined_commits": list(QUARANTINED),
            "clean_ancestry_no_quarantine": ancestry["clean_ancestry_no_quarantine"],
        },
        "scope_disclosure": {
            "link1_pass_claimed": False,
            "full_gravitational_consistency_claimed": False,
            "a1_loop_intake_note": (
                "Self-contained unconditional all-spin certificate for HMRV Example 2 / G3 in the (g2, beta^2) "
                "photon-graviton sector; promotion inside A1-loop requires independent cross-family audit "
                "(0 CRIT / 0 MAJ) and SHA-pinned vendoring per @cipher #2744."
            ),
        },
        "budget": {
            "remote_spend_usd": 0,
            "tracked_compute_runs": 0,
        },
        "verdict_inputs": verdict_payload,
        "verdict": verdict,
        "headline_metrics": {
            "e1_published_table2_failure_classes_certified": 6,
            "e1_pi_finite_l_neg_witness_K1": e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"],
            "e1_7pi8_cinf_neg_witness_upper": e1["rays"]["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"],
            "e2_certified_C_J1_ub": e2["certified_C_J1_ub"],
            "e2_certified_C_J1_ub_dyadic": e2["certified_C_J1_ub_dyadic"],
            "e2_L_cut": e2["L_cut"],
            "e2_partition": e2_verified["partition"],
            "e2_t4_spotcheck_count": e2["t4_spotchecks"]["spotcheck_count"],
            "e2_rays": headline_rays,
            "e3_M_eq_me_primary": {
                "beta2_M4_ceiling_at_g2_eq_0_upper": prim["g3_certified_pi2"]["beta2_M4_ceiling_at_g2_eq_0_upper"],
                "beta2_M4_ceiling_at_g2_eq_0_upper_dyadic": prim["g3_certified_pi2"]["beta2_M4_ceiling_at_g2_eq_0_upper_dyadic"],
                "beta2_slope_pi2_upper": prim["g3_certified_pi2"]["beta2_slope_mu0_over_4abs_mu1_upper"],
                "beta2_slope_pi2_upper_dyadic": prim["g3_certified_pi2"]["beta2_slope_mu0_over_4abs_mu1_upper_dyadic"],
                "N_SM_max_conservative_beta_lo_upper": prim["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "N_SM_max_conservative_beta_lo_upper_dyadic": prim["g3_certified_pi2"]["N_SM_max_conservative_upper_dyadic"],
                "N_SM_max_tight_beta_hi_upper": prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"],
                "N_SM_max_tight_beta_hi_upper_dyadic": prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper_dyadic"],
                "pi_allowed_negativity_at_betaSM_hi_upper": prim["g2_pi_ray_comparison"]["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"],
                "pi_allowed_negativity_at_betaSM_hi_upper_dyadic": prim["g2_pi_ray_comparison"]["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper_dyadic"],
                "ex1_allowed_negativity_28p01": prim["g2_pi_ray_comparison"]["ex1_c1_28p01_allowed_negativity"],
                "k_star_ex2_pi_10p9_upper": prim["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "k_star_ex2_pi_10p9_upper_dyadic": prim["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper_dyadic"],
                "k_star_ex1_28p01": prim["g2_pi_ray_comparison"]["k_star_ex1_28p01"],
                "sharpening_factor_ex1_over_ex2_pi_lb": prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
                "sharpening_factor_ex1_over_ex2_pi_lb_dyadic": prim["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb_dyadic"],
            },
            "e3_M_eq_2me_secondary": {
                "N_SM_max_conservative_beta_lo_upper": sec["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                "N_SM_max_conservative_beta_lo_upper_dyadic": sec["g3_certified_pi2"]["N_SM_max_conservative_upper_dyadic"],
                "k_star_ex2_pi_10p9_upper": sec["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                "k_star_ex2_pi_10p9_upper_dyadic": sec["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper_dyadic"],
                "sharpening_factor_ex1_over_ex2_pi_lb": sec["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"],
                "sharpening_factor_ex1_over_ex2_pi_lb_dyadic": sec["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb_dyadic"],
            },
            "e4_lean": {
                "theorem_count": e4["theorem_count"],
                "axiom_free_theorem_count": e4["axiom_free_theorem_count"],
                "mutations_rejected": e4["mutations_rejected"],
                "mutations_total": e4["mutations_total"],
                "imports": e4["imports"],
                "used_axioms": e4["used_axioms"],
            },
        },
    }


def check_handoff() -> None:
    handoff_path = HERE / "wave25_handoff.json"
    if not handoff_path.exists():
        raise FileNotFoundError(f"Missing {handoff_path}; run with --write-handoff first")
    recorded = strict_json_load(handoff_path)
    recomputed = build_handoff_dict()
    if recorded != recomputed:
        raise AssertionError("wave25_handoff.json does not match recomputed artifacts (tamper or drift detected!)")
    if recorded["verdict"]["overall_verdict"] != "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS":
        raise AssertionError(f"Unexpected overall verdict: {recorded['verdict']}")
    if recorded["scope_disclosure"]["link1_pass_claimed"] is not False:
        raise AssertionError("link1_pass_claimed must remain False")
    print(
        f"reproduce.py --check PASS: verdict={recorded['verdict']['overall_verdict']} "
        f"rays={recorded['verdict']['certified_ray_count']}/5 "
        f"lean={recorded['headline_metrics']['e4_lean']['theorem_count']} thms "
        f"({recorded['headline_metrics']['e4_lean']['mutations_rejected']}/{recorded['headline_metrics']['e4_lean']['mutations_total']} mut) "
        f"handoff_sha={sha256_file(handoff_path)[:16]}"
    )


def run_all() -> None:
    uv_flint = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "python3", "-B"]
    uv_fig = ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "mpmath", "--with", "matplotlib", "--with", "scipy", "python3", "-B"]
    steps = [
        ("E1 audit_table2.py", uv_flint + [str(HERE / "audit_table2.py")]),
        ("E2 certify_ex2_allspin.py", uv_flint + [str(HERE / "certify_ex2_allspin.py")]),
        ("E3 certify_g3_sm_and_ir.py", uv_flint + [str(HERE / "certify_g3_sm_and_ir.py")]),
        ("E4 lean_verify.py", [sys.executable, "-B", str(HERE / "lean_verify.py")]),
        ("E5 make_figures.py", uv_fig + [str(FIGURES / "make_figures.py")]),
    ]
    for label, cmd in steps:
        print(f"=== Running {label} ===", flush=True)
        subprocess.run(cmd, cwd=str(HERE), check=True)
    data = build_handoff_dict()
    (HERE / "wave25_handoff.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    check_handoff()


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 X-A1-Ex2-BetaG2 verification & handoff builder")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Verify all artifacts and wave25_handoff.json")
    group.add_argument("--write-handoff", action="store_true", help="Write wave25_handoff.json and verify")
    group.add_argument("--run-all", action="store_true", help="Re-run E1-E5 end-to-end and verify")
    args = parser.parse_args()
    if args.run_all:
        run_all()
    elif args.write_handoff:
        data = build_handoff_dict()
        out_path = HERE / "wave25_handoff.json"
        out_path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        check_handoff()
    else:
        check_handoff()


if __name__ == "__main__":
    main()
