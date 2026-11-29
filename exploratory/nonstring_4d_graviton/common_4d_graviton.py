"""Shared high-precision core for non-string 4D graviton amplitude investigations.

Conventions (matched across Fronts 1-4 and existing repository verification):
  - Mandelstam variables satisfy s + t + u = 0 (mostly-minus or unified kinematics).
  - Virasoro-Shapiro reduced amplitude:
      F_VS(s, t, u) = +(1/(s*t*u)) * Gamma(1-s)Gamma(1-t)Gamma(1-u) / (Gamma(1+s)Gamma(1+t)Gamma(1+u))
                    = -Gamma(-s)Gamma(-t)Gamma(-u) / (Gamma(1+s)Gamma(1+t)Gamma(1+u))
    so IR expansion is +1/(stu) + 2*zeta(3) + ..., and at s = n:
      lim_{s->n} (n - s) F_VS(s, t, -n - t) = +1/(n!)^2 * prod_{k=1}^{n-1} (t + k)^2 > 0.
  - 4D graviton MHV amplitude: M(--++)(s, t, u) = s^4 * f(s, t, u).
  - Partial-wave channels on s-channel residue R_f(z) at s = m^2 (t = -(m^2/2)(1-z)):
      * s-channel (h=0, identical helicities): a_J^{(0,0)} = ((2J+1)/2) * int_{-1}^1 P_J(z) R_f(z) dz (even J >= 0).
      * t-channel (h=4, distinct helicities, s = -(t/2)(1+z) at t = m^2):
        since M(--++) = t^4 ((1+z)/2)^4 f and d^J_{4,4}(z) = ((1+z)/2)^4 P^{(0,8)}_{J-4}(z) with
        int_{-1}^1 [d^J_{4,4}(z)]^2 dz = 2/(2J+1),
        a_J^{(0,8)} = ((2J+1)/2) * int_{-1}^1 ((1+z)/2)^8 P^{(0,8)}_{J-4}(z) R_f(z) dz (integer J >= 4).
"""

from __future__ import annotations

import math
import time
from pathlib import Path
from typing import Callable, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy import special

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-solve-2026-11-29"
)
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"

_QUAD_CACHE: Dict[Tuple[int, int, int, int], Tuple[List[mp.mpf], List[mp.mpf]]] = {}


def append_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    """Append a structured decision-trail row to $ART/decisions.tsv."""
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    header = "timestamp\tfront\thypothesis\tmetric\tverdict\tnext_action\n"
    if not DECISIONS_TSV.exists() or DECISIONS_TSV.stat().st_size == 0:
        DECISIONS_TSV.write_text(header)
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


def F_VS_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    """Evaluate exact Virasoro-Shapiro f(s, t, u) in current mpmath precision."""
    u = -s - t
    num = mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)
    den = s * t * u * mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u)
    return num / den


def poly_mul_mp(a: Sequence[mp.mpf], b: Sequence[mp.mpf]) -> List[mp.mpf]:
    """Multiply two polynomials represented as ascending monomial lists."""
    out = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return out


def eval_poly_mp(coeffs: Sequence[mp.mpf], x: mp.mpf) -> mp.mpf:
    """Evaluate ascending-degree polynomial at x via Horner's rule."""
    acc = mp.mpf(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def gegenbauer_monomial_basis_mp(max_deg: int, D: int) -> List[List[mp.mpf]]:
    """Build normalized Gegenbauer polynomials C~_J^(alpha_D)(x) with C~_J(1) = 1."""
    if D == 4:
        basis = [[mp.mpf(1)]]
        if max_deg >= 1:
            basis.append([mp.mpf(0), mp.mpf(1)])
        for j in range(1, max_deg):
            pj, pjm = basis[j], basis[j - 1]
            nxt = [mp.mpf(0)] * (j + 2)
            for k, val in enumerate(pj):
                nxt[k + 1] += mp.mpf(2 * j + 1) * val
            for k, val in enumerate(pjm):
                nxt[k] -= mp.mpf(j) * val
            basis.append([v / mp.mpf(j + 1) for v in nxt])
        return basis

    nu = mp.mpf(D - 3) / mp.mpf(2)
    raw = [[mp.mpf(1)]]
    if max_deg >= 1:
        raw.append([mp.mpf(0), 2 * nu])
    for j in range(1, max_deg):
        cj, cjm = raw[j], raw[j - 1]
        nxt = [mp.mpf(0)] * (j + 2)
        for k, val in enumerate(cj):
            nxt[k + 1] += 2 * (j + nu) * val
        for k, val in enumerate(cjm):
            nxt[k] -= (j + 2 * nu - 1) * val
        raw.append([v / mp.mpf(j + 1) for v in nxt])
    return [[v / sum(pj) for v in pj] for pj in raw]


def jacobi_monomial_basis_mp(max_deg: int, alpha: int, beta: int) -> List[List[mp.mpf]]:
    """Build standard Jacobi polynomials P_n^(alpha, beta)(x) as ascending monomial lists."""
    a, b = mp.mpf(alpha), mp.mpf(beta)
    basis = [[mp.mpf(1)]]
    if max_deg >= 1:
        basis.append([(a - b) / 2, (a + b + 2) / 2])
    for n in range(1, max_deg):
        pn, pnm = basis[n], basis[n - 1]
        nf = mp.mpf(n)
        c_den = 2 * (nf + 1) * (nf + a + b + 1) * (2 * nf + a + b)
        c_x = (2 * nf + a + b) * (2 * nf + a + b + 1) * (2 * nf + a + b + 2)
        c_0 = (2 * nf + a + b + 1) * (a * a - b * b)
        c_prev = 2 * (nf + a) * (nf + b) * (2 * nf + a + b + 2)
        nxt = [mp.mpf(0)] * (n + 2)
        for k, val in enumerate(pn):
            nxt[k] += c_0 * val
            nxt[k + 1] += c_x * val
        for k, val in enumerate(pnm):
            nxt[k] -= c_prev * val
        basis.append([v / c_den for v in nxt])
    return basis


def decompose_basis_synthetic_mp(poly: Sequence[mp.mpf], basis: Sequence[Sequence[mp.mpf]]) -> List[mp.mpf]:
    """Exact top-down synthetic division of poly into an ascending-degree polynomial basis."""
    deg = len(poly) - 1
    rem = list(poly)
    coeffs = [mp.mpf(0)] * (deg + 1)
    for J in range(deg, -1, -1):
        bj = basis[J]
        cj = rem[J] / bj[J]
        coeffs[J] = cj
        if cj != 0:
            for k in range(J + 1):
                rem[k] -= cj * bj[k]
    return coeffs


def _jacobi_eval_and_deriv_mp(n: int, alpha: int, beta: int, z: mp.mpf) -> Tuple[mp.mpf, mp.mpf]:
    """Evaluate (P_n^(alpha,beta)(z), d/dz P_n^(alpha,beta)(z)) using exact 3-term recurrence."""
    if n == 0:
        return mp.mpf(1), mp.mpf(0)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    p0 = mp.mpf(1)
    dp0 = mp.mpf(0)
    p1 = ((a - b) + (a + b + 2) * z) / 2
    dp1 = (a + b + 2) / 2
    if n == 1:
        return p1, dp1
    for k in range(1, n):
        kf = mp.mpf(k)
        c_den = 2 * (kf + 1) * (kf + a + b + 1) * (2 * kf + a + b)
        c_x = (2 * kf + a + b) * (2 * kf + a + b + 1) * (2 * kf + a + b + 2)
        c_0 = (2 * kf + a + b + 1) * (a * a - b * b)
        c_prev = 2 * (kf + a) * (kf + b) * (2 * kf + a + b + 2)
        p2 = ((c_0 + c_x * z) * p1 - c_prev * p0) / c_den
        dp2 = ((c_0 + c_x * z) * dp1 + c_x * p1 - c_prev * dp0) / c_den
        p0, dp0, p1, dp1 = p1, dp1, p2, dp2
    return p1, dp1


def get_gauss_jacobi_rule_mp(n_pts: int, alpha: int = 0, beta: int = 0) -> Tuple[List[mp.mpf], List[mp.mpf]]:
    """Return high-precision Gauss-Jacobi nodes and weights for int_{-1}^1 (1-z)^a (1+z)^b f(z) dz."""
    key = (int(mp.mp.dps), n_pts, alpha, beta)
    if key in _QUAD_CACHE:
        return _QUAD_CACHE[key]

    z_init, _ = special.roots_jacobi(n_pts, alpha, beta)
    nodes: List[mp.mpf] = []
    weights: List[mp.mpf] = []
    pref = (
        mp.power(2, alpha + beta + 1)
        * mp.gamma(n_pts + alpha + 1)
        * mp.gamma(n_pts + beta + 1)
        / (mp.factorial(n_pts) * mp.gamma(n_pts + alpha + beta + 1))
    )
    # Guard extra precision during Newton polishing of nodes
    with mp.workdps(mp.mp.dps + 20):
        pref_hi = (
            mp.power(2, alpha + beta + 1)
            * mp.gamma(n_pts + alpha + 1)
            * mp.gamma(n_pts + beta + 1)
            / (mp.factorial(n_pts) * mp.gamma(n_pts + alpha + beta + 1))
        )
        for z0 in z_init:
            z = mp.mpf(repr(float(z0)))
            for _ in range(7):
                p, dp = _jacobi_eval_and_deriv_mp(n_pts, alpha, beta, z)
                step = p / dp
                z -= step
                if abs(step) < mp.mp.eps * 4:
                    break
            _, dp = _jacobi_eval_and_deriv_mp(n_pts, alpha, beta, z)
            w = pref_hi / ((1 - z * z) * dp * dp)
            nodes.append(+z)
            weights.append(+w)
    nodes = [mp.mpf(x) for x in nodes]
    weights = [mp.mpf(w) for w in weights]
    _QUAD_CACHE[key] = (nodes, weights)
    return nodes, weights


def eval_jacobi_table_mp(max_deg: int, alpha: int, beta: int, zs: Sequence[mp.mpf]) -> List[List[mp.mpf]]:
    """Evaluate P_k^(alpha,beta)(z_i) for k=0..max_deg across grid zs using 3-term recurrence."""
    a, b = mp.mpf(alpha), mp.mpf(beta)
    m_pts = len(zs)
    table: List[List[mp.mpf]] = [[mp.mpf(1)] * m_pts]
    if max_deg >= 1:
        table.append([((a - b) + (a + b + 2) * z) / 2 for z in zs])
    for n in range(1, max_deg):
        nf = mp.mpf(n)
        c_den = 2 * (nf + 1) * (nf + a + b + 1) * (2 * nf + a + b)
        c_x = (2 * nf + a + b) * (2 * nf + a + b + 1) * (2 * nf + a + b + 2)
        c_0 = (2 * nf + a + b + 1) * (a * a - b * b)
        c_prev = 2 * (nf + a) * (nf + b) * (2 * nf + a + b + 2)
        pn, pnm = table[n], table[n - 1]
        table.append([((c_0 + c_x * zs[i]) * pn[i] - c_prev * pnm[i]) / c_den for i in range(m_pts)])
    return table


def eval_gegenbauer_table_mp(max_deg: int, D: int, zs: Sequence[mp.mpf]) -> List[List[mp.mpf]]:
    """Evaluate normalized Gegenbauer C~_J^(D)(z_i) across grid zs using 3-term recurrence."""
    if D == 4:
        return eval_jacobi_table_mp(max_deg, 0, 0, zs)
    nu = mp.mpf(D - 3) / mp.mpf(2)
    m_pts = len(zs)
    raw: List[List[mp.mpf]] = [[mp.mpf(1)] * m_pts]
    if max_deg >= 1:
        raw.append([2 * nu * z for z in zs])
    for j in range(1, max_deg):
        jf = mp.mpf(j)
        cj, cjm = raw[j], raw[j - 1]
        raw.append([(2 * (jf + nu) * zs[i] * cj[i] - (jf + 2 * nu - 1) * cjm[i]) / (jf + 1) for i in range(m_pts)])
    # Normalize by C_J^(nu)(1) = binom(J + 2*nu - 1, J)
    norms = [mp.mpf(1)]
    for j in range(1, max_deg + 1):
        norms.append(norms[-1] * (j + 2 * nu - 1) / j)
    return [[raw[j][i] / norms[j] for i in range(m_pts)] for j in range(max_deg + 1)]


def project_4d_channels_mp(
    residue_fn: Callable[[mp.mpf], mp.mpf],
    m2: mp.mpf,
    J_max_s: int,
    J_max_t: int,
    n_quad: int | None = None,
) -> Dict:
    """Project an s-channel residue R_f(t) at s = m2 onto 4D s-channel P_J and t-channel P^(0,8)_{J-4}.

    residue_fn receives t = -(m2/2)*(1 - z) and returns R_f(t).
    In t-channel, s = -(t_pole/2)*(1+z) with t_pole = m2; by S_3 symmetry of f, R_f at pole t=m2
    evaluated at s = -(m2/2)*(1+z), u = -(m2/2)*(1-z) equals R_f(t=-(m2/2)*(1+z)), i.e. z -> -z
    relative to s-channel, which for even functions is identical and for general functions uses R_f(t_arg).
    Wait: since we pass t_arg = -(m2/2)*(1-z) in s-channel, in t-channel with t_pole=m2 we evaluate at
    (t=m2, s=-(m2/2)*(1+z), u=-(m2/2)*(1-z)), which by crossing equals residue at s=m2 evaluated at
    t' = -(m2/2)*(1+z), u' = -(m2/2)*(1-z)!
    """
    nq = n_quad or max(64, max(J_max_s, J_max_t) + 28)
    z_leg, w_leg = get_gauss_jacobi_rule_mp(nq, 0, 0)
    z_jac, w_jac = get_gauss_jacobi_rule_mp(nq, 0, 8)

    # Evaluate R_f in s-channel (t = -(m2/2)*(1-z)) and t-channel (t' = -(m2/2)*(1+z))
    r_s = [residue_fn(-m2 * (1 - z) / 2) for z in z_leg]
    r_t = [residue_fn(-m2 * (1 + z) / 2) for z in z_jac]

    P_leg = eval_jacobi_table_mp(J_max_s, 0, 0, z_leg)
    P_jac = eval_jacobi_table_mp(max(0, J_max_t - 4), 0, 8, z_jac)

    s_coeffs: Dict[int, mp.mpf] = {}
    for J in range(0, J_max_s + 1):
        val = (mp.mpf(2 * J + 1) / 2) * sum(w_leg[i] * P_leg[J][i] * r_s[i] for i in range(nq))
        s_coeffs[J] = val

    t_coeffs: Dict[int, mp.mpf] = {}
    scale_jac = mp.mpf(1) / mp.power(2, 9)  # int_{-1}^1 ((1+z)/2)^8 ... = 1/2^8, times (2J+1)/2 -> (2J+1)/2^9
    for J in range(4, J_max_t + 1):
        val = mp.mpf(2 * J + 1) * scale_jac * sum(w_jac[i] * P_jac[J - 4][i] * r_t[i] for i in range(nq))
        t_coeffs[J] = val

    return {"s_coeffs": s_coeffs, "t_coeffs": t_coeffs}


def exact_vs_residue_poly_mp(n: int) -> List[mp.mpf]:
    """Exact polynomial R_n^VS(x) = 1/(n!)^2 * prod_{k=1}^{n-1}(t+k)^2 with t = -n/2 + (n/2)x."""
    half_n = mp.mpf(n) / 2
    fac = mp.factorial(n)
    poly = [mp.mpf(1) / (fac * fac)]
    for k in range(1, n):
        c0 = mp.mpf(k) - half_n
        c1 = half_n
        # Multiply twice for (t + k)^2
        for _ in range(2):
            nxt = [mp.mpf(0)] * (len(poly) + 1)
            for idx, pv in enumerate(poly):
                if pv != 0:
                    nxt[idx] += c0 * pv
                    nxt[idx + 1] += c1 * pv
            poly = nxt
    return poly


def _run_self_test() -> None:
    """Verify F_VS sign, IR value, Gauss-Jacobi (0,8) orthogonality, and n=1..12 positivity."""
    t0 = time.time()
    with mp.workdps(120):
        # 1. Sign and IR value of F_VS (at dps=120, s=1e-20 gives O(s^2)~1e-40 and 1/(stu)~1e60, leaving 60 digits)
        s_ir, t_ir = mp.mpf("1e-20"), mp.mpf("0.7e-20")
        u_ir = -s_ir - t_ir
        ir_err = float(abs((F_VS_mp(s_ir, t_ir) - 1 / (s_ir * t_ir * u_ir)) - 2 * mp.zeta(3)))
        assert ir_err < 1e-38, f"IR error {ir_err}"

    with mp.workdps(100):

        # 2. Gauss-Jacobi (0,8) normalization & orthogonality for degrees 0..12
        nq = 36
        z_j, w_j = get_gauss_jacobi_rule_mp(nq, 0, 8)
        P_j = eval_jacobi_table_mp(12, 0, 8, z_j)
        max_orth_err = mp.mpf(0)
        for k in range(13):
            for m in range(k, 13):
                got = sum(w_j[i] * P_j[k][i] * P_j[m][i] for i in range(nq)) / mp.mpf(256)
                expected = mp.mpf(2) / (2 * (k + 4) + 1) if k == m else mp.mpf(0)
                max_orth_err = max(max_orth_err, abs(got - expected))
        assert max_orth_err < mp.mpf("1e-65"), f"Jacobi (0,8) orth err {max_orth_err}"

        # 3. F_VS residues n=1..12: quadrature vs exact synthetic decomposition & positivity
        leg_basis = gegenbauer_monomial_basis_mp(24, 4)
        jac_basis = jacobi_monomial_basis_mp(24, 0, 8)
        max_res_err = mp.mpf(0)
        max_odd_err = mp.mpf(0)
        max_quad_vs_syn = mp.mpf(0)
        worst_s = mp.mpf(1)
        worst_t = mp.mpf(1)

        delta = mp.mpf("1e-50")
        for n in range(1, 13):
            m2 = mp.mpf(n)
            poly_ex = exact_vs_residue_poly_mp(n)

            def res_fn(t_arg: mp.mpf, _n=n) -> mp.mpf:
                return eval_poly_mp(poly_ex, 1 + 2 * t_arg / _n)

            # Compare closed-form poly against numerical limit at t = -0.37 * n
            t_chk = mp.mpf("-0.37") * m2
            num_lim = delta * F_VS_mp(m2 - delta, t_chk)
            max_res_err = max(max_res_err, abs(num_lim - res_fn(t_chk)))

            proj = project_4d_channels_mp(res_fn, m2, J_max_s=2 * n, J_max_t=max(4, 2 * n + 2), n_quad=48)
            syn_s = decompose_basis_synthetic_mp(poly_ex, leg_basis)
            # Compare s_channel quadrature vs synthetic
            for J in range(0, 2 * n + 1):
                if J % 2 == 1:
                    max_odd_err = max(max_odd_err, abs(proj["s_coeffs"][J]))
                else:
                    expected_s = syn_s[J] if J < len(syn_s) else mp.mpf(0)
                    max_quad_vs_syn = max(max_quad_vs_syn, abs(proj["s_coeffs"][J] - expected_s))
                    worst_s = min(worst_s, proj["s_coeffs"][J])
            # t-channel: ((1+z)/2)^8 * R(z) has degree <= 2n-2 + 8, compare directly against positivity
            for J in range(4, 2 * n + 3):
                worst_t = min(worst_t, proj["t_coeffs"][J])

        # Also check t-channel synthetic vs quadrature for n=6 where deg(poly) = 10
        p6 = exact_vs_residue_poly_mp(6)
        syn_t6 = decompose_basis_synthetic_mp(p6, jac_basis)
        proj_6 = project_4d_channels_mp(lambda t_arg: eval_poly_mp(p6, 1 + 2 * t_arg / 6), mp.mpf(6), 12, 22, n_quad=48)
        for J in range(4, 23):
            expected_t = syn_t6[J - 4] if (J - 4) < len(syn_t6) else mp.mpf(0)
            max_quad_vs_syn = max(max_quad_vs_syn, abs(proj_6["t_coeffs"][J] - expected_t))

        assert max_res_err < mp.mpf("1e-40"), f"res_err {max_res_err}"
        assert max_odd_err < mp.mpf("1e-65"), f"odd_err {max_odd_err}"
        assert max_quad_vs_syn < mp.mpf("1e-60"), f"quad_vs_syn {max_quad_vs_syn}"
        assert worst_s >= -mp.mpf("1e-65"), f"worst_s {worst_s}"
        assert worst_t >= -mp.mpf("1e-65"), f"worst_t {worst_t}"

    print(
        f"[common_4d_graviton PASS ({time.time() - t0:.2f}s)] "
        f"ir_err={ir_err:.2e}, orth_err={float(max_orth_err):.2e}, res_err={float(max_res_err):.2e}, "
        f"odd_err={float(max_odd_err):.2e}, quad_vs_syn={float(max_quad_vs_syn):.2e}, "
        f"min_s={float(worst_s):.2e}, min_t={float(worst_t):.2e}"
    )


if __name__ == "__main__":
    _run_self_test()
