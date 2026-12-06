"""Wave 25 A1-Rtail-AllSpin T4: 40/50-digit Arb uniform Region II (x in (0, 3/20], forall l > 200) positivity proof.

Closes F-OPEN-01 on the entire small-x region x = M^2/m^2 in (0, 3/20] (alpha = arcsin(sqrt(x)) in (0, alpha_max])
for BOTH Ig1 (even l >= 202, q = 1) and Ig2 (all l >= 201, q = 4 via the exact 5-term strictly-positive
convex Legendre combination with m = l + j >= 199) across all four frozen rungs c1 in {28.01, 28.1, 29, 30}.

Proof architecture (100% non-asymptotic, zero heuristic quadrature, zero finite-alpha differentiation):
  1. Phase-eliminating substitution p = sin(alpha v)/sin(alpha), b = 2 nu alpha (nu = m + 1/2), giving
     exact zero Bessel phase shift and r_{q,alpha}(0) = r_{q,alpha}''(0) = r_{q,alpha}(1) = r_{q,alpha}'(1) = r_{q,alpha}''(1) = 0.
  2. Exact M = 9 truncated rational power series in w = alpha^2 for:
     - Bessel residual polynomials r_{q,2k}(v) (exact 3-IBP bound B_{r,q,2k} / b^(7/2) using sqrt(z)|J_1(z)| <= 83/100),
     - Mehler-Dirichlet Fubini kernels G_{q,2k}(s) (exact 3-IBP cosine bound (2/pi)*B_{MD,q,2k} / b^3 using exact
       R = sqrt(1-s^2) pole cancellation to O(R^3) at s -> 1^-).
  3. Zero-IBP Cauchy integral remainder bounds O(alpha^20) on |zeta| = R (R = 0.95 for q=1, R = 0.85 for q=4),
     absorbed cleanly into c_{A,eff} = c_A - eps_r - eps_md > 0.
  4. Exhaustive coverage of ALL (nu, alpha) with nu >= nu_min and alpha in (0, alpha_max]:
     - Regime A (b in (0, 10]): zero-IBP direct bound against T2 min_{[0,10]} C_inf(b; c1) > 0.
     - Regime B (b in [10, inf)): exact AM-GM / constrained convexity minimum N_min(b) using T2's closed-form
       DLMF 10.9.10 Hankel lower bound on u = 1/b in [0, 1/10] (covering both finite b and b -> inf tail!).
  5. 12 direct 35-digit Arb finite-l spot checks across Ig1 and Ig2 at stressful points (b ~ 52, b ~ 300,
     x = 3/20, x = 1/2, x = 1), verifying 0 < certified_lower_bound <= true_value on every check.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
import math
from pathlib import Path
from flint import arb, acb, ctx

from t2_global_cinf_arb import C0_arb, hankel_env_params_arb

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
ctx.dps = 45

SERIES_ORDER_M = 9


def _arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def _floor_q(val: arb, scale: int) -> Q:
    n = int(math.floor(float((val * arb(scale)).lower().str(25, radius=False))))
    while arb(n) / arb(scale) > val:
        n -= 1
    assert arb(n) / arb(scale) <= val
    return Q(n, scale)


def _eval_poly_arb(coeffs: list[arb], u: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * u + c
    return acc


# ---------------------------------------------------------------------------
# Exact Fraction univariate/bivariate polynomial and power-series arithmetic
# ---------------------------------------------------------------------------
def _ps_mul(a: list[Q], b: list[Q], m: int = SERIES_ORDER_M) -> list[Q]:
    out = [Q(0)] * (m + 1)
    for i in range(m + 1):
        if a[i]:
            for j in range(m + 1 - i):
                if b[j]:
                    out[i + j] += a[i] * b[j]
    return out


def _ps_inv(a: list[Q], m: int = SERIES_ORDER_M) -> list[Q]:
    out = [Q(0)] * (m + 1)
    out[0] = Q(1) / a[0]
    for k in range(1, m + 1):
        out[k] = -sum(a[j] * out[k - j] for j in range(1, k + 1)) / a[0]
    return out


def _ps_inv_sqrt(a: list[Q], m: int = SERIES_ORDER_M) -> list[Q]:
    assert a[0] == 1
    out = [Q(0)] * (m + 1)
    out[0] = Q(1)
    for k in range(1, m + 1):
        out[k] = -sum((2 * k - j) * a[j] * out[k - j] for j in range(1, k + 1)) / Q(2 * k)
    return out


def _poly_trim(p: list[Q]) -> list[Q]:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def _poly_add(p: list[Q], q: list[Q]) -> list[Q]:
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Q(0)) + (q[i] if i < len(q) else Q(0)) for i in range(n)]


def _poly_sub(p: list[Q], q: list[Q]) -> list[Q]:
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Q(0)) - (q[i] if i < len(q) else Q(0)) for i in range(n)]


def _poly_scale(p: list[Q], c: Q) -> list[Q]:
    return [] if c == 0 else [x * c for x in p]


def _poly_mul(p: list[Q], q: list[Q]) -> list[Q]:
    if not p or not q:
        return []
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    out[i + j] += a * b
    return out


def _poly_deriv(p: list[Q]) -> list[Q]:
    return [Q(i) * p[i] for i in range(1, len(p))]


def _pps_mul(A: list[list[Q]], B: list[list[Q]], m: int = SERIES_ORDER_M) -> list[list[Q]]:
    out: list[list[Q]] = [[] for _ in range(m + 1)]
    for i in range(m + 1):
        if A[i]:
            for j in range(m + 1 - i):
                if B[j]:
                    out[i + j] = _poly_add(out[i + j], _poly_mul(A[i], B[j]))
    return out


def _pps_pow(A: list[list[Q]], e: int, m: int = SERIES_ORDER_M) -> list[list[Q]]:
    res: list[list[Q]] = [[Q(1)]] + [[] for _ in range(m)]
    base = A
    while e > 0:
        if e & 1:
            res = _pps_mul(res, base, m)
        e >>= 1
        if e:
            base = _pps_mul(base, base, m)
    return res


def _pps_inv_poly(A: list[list[Q]], m: int = SERIES_ORDER_M) -> list[list[Q]]:
    assert A[0] == [Q(1)]
    out: list[list[Q]] = [[Q(1)]] + [[] for _ in range(m)]
    for k in range(1, m + 1):
        s: list[Q] = []
        for j in range(1, k + 1):
            if A[j] and out[k - j]:
                s = _poly_add(s, _poly_mul(A[j], out[k - j]))
        out[k] = _poly_scale(s, Q(-1))
    return out


def _scalar_v2_to_pps(s: list[Q]) -> list[list[Q]]:
    return [[Q(0)] * (2 * k) + [c] for k, c in enumerate(s)]


def _biv_add(A: dict[tuple[int, int], Q], B: dict[tuple[int, int], Q]) -> dict[tuple[int, int], Q]:
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Q(0)) + v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def _biv_scale(A: dict[tuple[int, int], Q], c: Q) -> dict[tuple[int, int], Q]:
    return {} if c == 0 else {k: v * c for k, v in A.items()}


def _biv_mul(A: dict[tuple[int, int], Q], B: dict[tuple[int, int], Q]) -> dict[tuple[int, int], Q]:
    out: dict[tuple[int, int], Q] = {}
    for (a1, b1), v1 in A.items():
        for (a2, b2), v2 in B.items():
            key = (a1 + a2, b1 + b2)
            nv = out.get(key, Q(0)) + v1 * v2
            if nv:
                out[key] = nv
            elif key in out:
                del out[key]
    return out


def _s2poly_to_spoly(ps2: list[Q]) -> list[Q]:
    out = [Q(0)] * (2 * len(ps2))
    for i, c in enumerate(ps2):
        out[2 * i] = c
    return _poly_trim(out)


def _s2_to_r2(p_s2: list[Q]) -> list[Q]:
    res: list[Q] = []
    r_pow = [Q(1)]
    for c in p_s2:
        if c:
            res = _poly_add(res, _poly_scale(r_pow, c))
        r_pow = _poly_mul(r_pow, [Q(1), Q(-1)])
    return _poly_trim(res)


def _diff_RL(p_exp: int, A_s: list[Q], B_s: list[Q]) -> tuple[int, list[Q], list[Q]]:
    """Exact derivative of R^p_exp * A_s(s) + B_s(s) * ln((1+R)/s), R = sqrt(1-s^2)."""
    assert p_exp in (1, -1, -3)
    if B_s:
        assert B_s[0] == 0
        B_over_s = B_s[1:]
    else:
        B_over_s = []
    t1 = _poly_mul([Q(1), Q(0), Q(-1)], _poly_deriv(A_s))
    t2 = _poly_scale([Q(0)] + A_s, Q(-p_exp))
    fac = [Q(1)]
    for _ in range((1 - p_exp) // 2):
        fac = _poly_mul(fac, [Q(1), Q(0), Q(-1)])
    t3 = _poly_scale(_poly_mul(B_over_s, fac), Q(-1))
    return p_exp - 2, _poly_trim(_poly_add(_poly_add(t1, t2), t3)), _poly_trim(_poly_deriv(B_s))


def _sinc_acb(z: acb) -> acb:
    """Entire sinc(z) = sin(z)/z via 16-term Taylor + rigorous remainder for |z| < 2.5 (zero 0/0)."""
    z2 = z * z
    acc = acb(0)
    zp = acb(1)
    for n in range(16):
        acc += zp / acb(math.factorial(2 * n + 1))
        zp = -zp * z2
    az = abs(z).upper()
    assert az < arb("2.5")
    rem = (az**32) / arb(math.factorial(33)) / (arb(1) - (az**2) / arb(34 * 35))
    return acc + acb(arb(0, rem.upper()), arb(0, rem.upper()))


# ---------------------------------------------------------------------------
# Precompute rung-independent exact Fraction tables (Q_md, I_tab, sinc/cos)
# ---------------------------------------------------------------------------
def _build_universal_tables(m: int = SERIES_ORDER_M) -> dict:
    sinc_a = [Q((-1) ** k, math.factorial(2 * k + 1)) for k in range(m + 1)]
    inv_sinc_a = _ps_inv(sinc_a, m)
    inv_sinc_a3 = _ps_mul(inv_sinc_a, _ps_mul(inv_sinc_a, inv_sinc_a, m), m)
    sinc_2 = [Q((-1) ** k * (4**k), math.factorial(2 * k + 1)) for k in range(m + 1)]
    isqrt_sinc_2 = _ps_inv_sqrt(sinc_2, m)

    # Exact Q_md[k](v^2, s^2) = [sinc(2av)^(-1/2) - (sinc(a(v-s))sinc(a(v+s)))^(-1/2)]_k / (v^2 - s^2)
    prod_sinc = []
    for k in range(m + 1):
        c = Q((-1) ** k * (2 ** (2 * k + 1)), math.factorial(2 * k + 2))
        prod_sinc.append({(2 * (k - j), j): c for j in range(k + 1)})

    isqrt_prod: list[dict[tuple[int, int], Q]] = [{(0, 0): Q(1)}] + [{} for _ in range(m)]
    for k in range(1, m + 1):
        acc: dict[tuple[int, int], Q] = {}
        for j in range(1, k + 1):
            acc = _biv_add(acc, _biv_scale(_biv_mul(prod_sinc[j], isqrt_prod[k - j]), Q(2 * k - j)))
        isqrt_prod[k] = _biv_scale(acc, Q(-1, 2 * k))

    Q_md: list[dict[tuple[int, int], Q]] = [{}]
    for k in range(1, m + 1):
        diff = _biv_add({(2 * k, 0): isqrt_sinc_2[k]}, _biv_scale(isqrt_prod[k], Q(-1)))
        cs = [diff.get((2 * (k - j), j), Q(0)) for j in range(k + 1)]
        assert sum(cs) == 0, f"MD difference not divisible by v^2-s^2 at k={k}"
        quot: dict[tuple[int, int], Q] = {}
        running = Q(0)
        for j in range(k):
            running += cs[j]
            if running:
                quot[(2 * (k - 1 - j), j)] = running
        Q_md.append(quot)

    # Exact integrals I_n(s) = int_s^1 v^n sqrt(v^2 - s^2) dv = R * P_n(s^2) + Q_n(s^2) * L(s)
    I_tab: dict[int, tuple[list[Q], list[Q]]] = {
        1: ([Q(1, 3), Q(-1, 3)], []),
        2: ([Q(1, 4), Q(-1, 8)], [Q(0), Q(0), Q(-1, 8)]),
    }
    for n in range(3, 40):
        Pm, Qm = I_tab[n - 2]
        P_new = _poly_trim(_poly_scale(_poly_add([Q(1), Q(-1)], _poly_scale([Q(0)] + Pm, Q(n - 1))), Q(1, n + 2)))
        Q_new = _poly_trim(_poly_scale([Q(0)] + Qm, Q(n - 1, n + 2))) if Qm else []
        I_tab[n] = (P_new, Q_new)

    isqrt_sinc_2av = _scalar_v2_to_pps(isqrt_sinc_2)
    cos_av = _scalar_v2_to_pps([Q((-1) ** k, math.factorial(2 * k)) for k in range(m + 1)])
    inv_cos_av = _pps_inv_poly(cos_av, m)
    sinc_av = _scalar_v2_to_pps(sinc_a)
    p_pps: list[list[Q]] = []
    for k in range(m + 1):
        acc_p: list[Q] = []
        for j in range(k + 1):
            acc_p = _poly_add(acc_p, _poly_scale(sinc_av[j], inv_sinc_a[k - j]))
        p_pps.append([Q(0)] + _poly_trim(acc_p))

    return {
        "inv_sinc_a": inv_sinc_a,
        "inv_sinc_a3": inv_sinc_a3,
        "isqrt_sinc_2av": isqrt_sinc_2av,
        "inv_cos_av": inv_cos_av,
        "p_pps": p_pps,
        "Q_md": Q_md,
        "I_tab": I_tab,
    }


def _certify_channel_region2(
    c1_s: str,
    q_pow: int,
    nu_min: arb,
    c_A: arb,
    min_C0_0_10: arb,
    R_cauchy_str: str,
    tables: dict,
    collect_profile: bool = False,
) -> dict:
    """Certify uniform Region II positivity for channel q in {1 (Ig1), 4 (Ig2)} across ALL nu >= nu_min, alpha in (0, alpha_max]."""
    m = SERIES_ORDER_M
    c1_q = Q(c1_s)
    c1_a = _arb_q(c1_q)
    q1 = c1_q
    q2 = (Q(2100) - 51 * c1_q) / 8
    q3 = Q(63) * (c1_q - 60) / 8
    phi_p = _poly_mul([Q(1), Q(-3), Q(3), Q(-1)], [Q(0), q1, q2, q3])

    alpha_max = (arb(3) / arb(20)).sqrt().asin()
    w_max = alpha_max**2
    U_max4 = (alpha_max / (arb(3) / arb(20)).sqrt()) ** 4

    # 1. Exact M=9 power series for phi(p(v; w)), W_{q,w}(v), r_{q,w}(v)
    phi_pps: list[list[Q]] = [[] for _ in range(m + 1)]
    p_pow: list[list[Q]] = [[Q(1)]] + [[] for _ in range(m)]
    for d in range(1, len(phi_p)):
        p_pow = _pps_mul(p_pow, tables["p_pps"], m)
        if phi_p[d]:
            for k in range(m + 1):
                phi_pps[k] = _poly_add(phi_pps[k], _poly_scale(p_pow[k], phi_p[d]))

    inv_cos_q = _pps_pow(tables["inv_cos_av"], 2 * q_pow - 1, m)
    tmp = _pps_mul(inv_cos_q, phi_pps, m)
    W_pps: list[list[Q]] = []
    for k in range(m + 1):
        acc_w: list[Q] = []
        for j in range(k + 1):
            acc_w = _poly_add(acc_w, _poly_scale(tmp[j], tables["inv_sinc_a"][k - j]))
        W_pps.append(_poly_trim(acc_w))

    psi_pps = _pps_mul(tables["isqrt_sinc_2av"], W_pps, m)
    r_pps = [_poly_trim(_poly_sub(psi_pps[k], _poly_scale(phi_p, tables["inv_sinc_a3"][k]))) for k in range(m + 1)]
    assert not r_pps[0], "r_{q,0}(v) must vanish identically!"

    # 2. Exact 3-IBP Bessel constants B_{r,q,2k} and raw L1 norms J_{r,q,2k}^{raw}
    B_r: list[arb] = []
    J_r_raw: list[arb] = []
    for k in range(1, m + 1):
        rk = r_pps[k]
        # Verify all 5 boundary conditions exactly in Q!
        assert rk[0] == 0 and (len(rk) <= 2 or rk[2] == 0), f"r_{2*k}(0) or r''(0) nonzero!"
        assert sum(rk) == 0
        assert sum(n * c for n, c in enumerate(rk)) == 0
        assert sum(n * (n - 1) * c for n, c in enumerate(rk)) == 0

        D_poly = [_arb_q(-Q((n - 1) ** 2 * (n - 3)) * rk[n]) for n in range(4, len(rk))]
        rk_arb = [_arb_q(c) for c in rk]
        nv = 120 if k <= 2 else 60
        I_ub = arb(0)
        I_raw = arb(0)
        for iv in range(nv):
            va = arb(iv) / arb(nv)
            vb = arb(iv + 1) / arb(nv)
            V = arb.union(va, vb)
            w_int = (arb(2) / arb(3)) * (vb ** (arb(3) / arb(2)) - va ** (arb(3) / arb(2)))
            I_ub += abs(_eval_poly_arb(D_poly, V)).upper() * w_int.upper()
            I_raw += abs(_eval_poly_arb(rk_arb, V)).upper() / arb(nv)
        B_r.append((arb(83) / arb(100) * I_ub).upper())
        J_r_raw.append(I_raw.upper())

    # 3. Exact 3-IBP cosine MD constants B_{MD,q,2k} with exact R^3 cancellation at s -> 1^-
    B_md: list[arb] = []
    for k in range(1, m + 1):
        P_s2: list[Q] = []
        Q_s2: list[Q] = []
        for j in range(k):
            Wj, Qkj = W_pps[j], tables["Q_md"][k - j]
            for a_w, cw in enumerate(Wj):
                if not cw:
                    continue
                for (a_q, b_q), cq in Qkj.items():
                    In_P, In_Q = tables["I_tab"][a_w + a_q]
                    coeff = cw * cq
                    if In_P:
                        P_s2 = _poly_add(P_s2, _poly_scale([Q(0)] * b_q + In_P, coeff))
                    if In_Q:
                        Q_s2 = _poly_add(Q_s2, _poly_scale([Q(0)] * b_q + In_Q, coeff))
        p1, A1, B1 = _diff_RL(1, _s2poly_to_spoly(P_s2), _s2poly_to_spoly(Q_s2))
        p2, A2, B2 = _diff_RL(p1, A1, B1)
        p3, A3, B3 = _diff_RL(p2, A2, B2)
        assert p3 == -5
        assert all(A3[i] == 0 for i in range(0, len(A3), 2))
        assert all(B3[i] == 0 for i in range(0, len(B3), 2))

        At_s2 = [A3[i] for i in range(1, len(A3), 2)]
        Bt_s2 = [B3[i] for i in range(1, len(B3), 2)]
        At_r2, Bt_r2 = _s2_to_r2(At_s2), _s2_to_r2(Bt_s2)
        comb_r2 = _poly_add(At_r2, _poly_mul([Q(0), Q(0), Q(0)] + Bt_r2, [Q(1), Q(1, 3), Q(1, 5), Q(1, 7)]))
        assert all((i >= len(comb_r2) or comb_r2[i] == 0) for i in range(4)), f"R pole did not cancel at k={k}"

        Poly_r2_arb = [_arb_q(c) for c in comb_r2[4:]]
        Bt_r2_arb = [_arb_q(c) for c in Bt_r2]
        At_s2_arb = [_arb_q(c) for c in At_s2]
        Bt_s2_arb = [_arb_q(c) for c in Bt_s2]

        ns = 40 if k <= 2 else 20
        I_md_ub = arb(0)
        for i in range(ns):
            sa = arb(i) / arb(2 * ns)
            sb = arb(i + 1) / arb(2 * ns)
            S = arb.union(sa, sb)
            S2 = S * S
            R_box = arb.union((arb(1) - sb**2).sqrt(), (arb(1) - sa**2).sqrt())
            t_rat = S * _eval_poly_arb(At_s2_arb, S2) / (R_box**5)
            bt_val = _eval_poly_arb(Bt_s2_arb, S2)
            if i == 0:
                sL_ub = sb * (arb(2) / sb).log()
                g_ub = abs(t_rat).upper() + abs(bt_val).upper() * sL_ub.upper()
            else:
                L_box = ((arb(1) + R_box) / S).log()
                g_ub = abs(t_rat + S * bt_val * L_box).upper()
            I_md_ub += g_ub / arb(2 * ns)
        for i in range(ns):
            sa_q = Q(1, 2) + Q(i, 2 * ns)
            sb_q = Q(1, 2) + Q(i + 1, 2 * ns)
            sa, sb = _arb_q(sa_q), _arb_q(sb_q)
            S = arb.union(sa, sb)
            r2_lo = _arb_q(Q(1) - sb_q * sb_q)
            r2_hi = _arb_q(Q(1) - sa_q * sa_q)
            R2 = arb.union(r2_lo, r2_hi)
            R_box = arb.union(r2_lo.sqrt(), r2_hi.sqrt())
            tau4 = arb.union(arb(1) / arb(9), arb(1) / (arb(9) * (sa**2)))
            g_val = S * (
                (R_box**3) * _eval_poly_arb(Poly_r2_arb, R2) + _eval_poly_arb(Bt_r2_arb, R2) * (R_box**9) * tau4
            )
            I_md_ub += abs(g_val).upper() / arb(2 * ns)
        B_md.append(I_md_ub.upper())

    # 4. Zero-IBP Cauchy O(alpha^20) remainder bounds on |zeta| = R
    R = arb(R_cauchy_str)
    q1c, q2c, q3c = acb(_arb_q(q1)), acb(_arb_q(q2)), acb(_arb_q(q3))

    def eval_phi_acb(p_c: acb) -> acb:
        return ((acb(1) - p_c) ** 3) * (q1c * p_c + q2c * p_c**2 + q3c * p_c**3)

    # Verify strict holomorphicity on |zeta| <= R: Re(sinc(2R)) > 0, Re(cos(R)) > 0
    c_re2 = arb(2) - (arb(2) * R).sinh() / (arb(2) * R)
    c_re1 = arb(2) - R.sinh() / R
    c_cos = arb(2) - R.cosh()
    assert c_re2 > 0 and c_re1 > 0 and c_cos > 0

    n_ph, n_v = 32, 32
    Mr_max = arb(0)
    Mw_max = arb(0)
    for ip in range(n_ph):
        PH = arb.union(arb(ip) * arb.pi() / arb(2 * n_ph), arb(ip + 1) * arb.pi() / arb(2 * n_ph))
        Z = acb(R * PH.cos(), R * PH.sin())
        sZ_inv = acb(1) / _sinc_acb(Z)
        sZ_inv3 = sZ_inv**3
        ir_sum = arb(0)
        iw_sum = arb(0)
        for iv in range(n_v):
            V = acb(arb.union(arb(iv) / arb(n_v), arb(iv + 1) / arb(n_v)))
            ZV = Z * V
            pV = V * _sinc_acb(ZV) * sZ_inv
            W_val = sZ_inv * eval_phi_acb(pV) / (ZV.cos() ** (2 * q_pow - 1))
            psi_val = W_val / (_sinc_acb(acb(2) * ZV).sqrt())
            r_val = psi_val - sZ_inv3 * eval_phi_acb(V)
            ir_sum += abs(r_val).upper() / arb(n_v)
            iw_sum += abs(W_val).upper() / arb(n_v)
        if ir_sum > Mr_max:
            Mr_max = ir_sum
        if iw_sum > Mw_max:
            Mw_max = iw_sum

    M_diff_ub = (arb(1) / c_re2.sqrt() + arb(1) / (c_re1.sqrt() * c_re2.sqrt())).upper()
    cauchy_x2_fac = U_max4 * ((alpha_max ** (2 * m - 2)) / (R ** (2 * m + 2))) / (arb(1) - (alpha_max / R) ** 2)
    eps_r = (cauchy_x2_fac * Mr_max).upper()
    eps_md = (cauchy_x2_fac * M_diff_ub * Mw_max).upper()
    c_A_eff = (c_A - eps_r - eps_md).lower()
    assert c_A_eff > 0, f"Cauchy remainder exceeded c_A for c1={c1_s}, q={q_pow}"

    # 5. Regime A: b in (0, 10] (alpha <= alpha_10 = 10 / (2*nu_min)), ZERO-IBP direct bound!
    alpha_10 = arb(10) / (arb(2) * nu_min)
    assert alpha_10 < arb("0.03")
    err_r_small = arb(0)
    for k in range(1, m + 1):
        err_r_small += J_r_raw[k - 1] * (alpha_10 ** (2 * k))
    err_r_small += ((alpha_10 / R) ** (2 * m + 2)) / (arb(1) - (alpha_10 / R) ** 2) * Mr_max
    # Elementary MD bound on theta = 2*alpha*v <= 0.06:
    # tilde_h_theta(t) <= tilde_h_theta(0) <= theta / 10 (proved for all theta in (0, 1]),
    # so (2/pi) int_0^v 2*alpha*tilde_h ds <= (4/(5*pi)) * alpha^2 * v^2!
    # Also |W_{q,alpha}(v)| <= (alpha_10/sin(alpha_10)) * |phi(p)| / cos(alpha_10)^(2q-1);
    # compute int_0^1 |phi(p)| dp <= Mw_max (since on |zeta|=R we already bounded int |W| >= real int |W| by maximum modulus,
    # even tighter: bound |W_{q,alpha}(v)| directly on real alpha in [0, alpha_10]!).
    A_real = arb.union(arb(0), alpha_10)
    int_W_real_ub = arb(0)
    sA_inv = acb(1) / _sinc_acb(acb(A_real))
    for iv in range(40):
        V = acb(arb.union(arb(iv) / arb(40), arb(iv + 1) / arb(40)))
        ZV = acb(A_real) * V
        W_real = sA_inv * eval_phi_acb(V * _sinc_acb(ZV) * sA_inv) / (ZV.cos() ** (2 * q_pow - 1))
        int_W_real_ub += abs(W_real).upper() / arb(40)
    err_md_small = ((arb(4) / (arb(5) * arb.pi())) * (alpha_10**2) * int_W_real_ub).upper()
    ratio_small_b = (min_C0_0_10 / (err_r_small + err_md_small)).lower()
    assert ratio_small_b > arb(1), f"Regime A (b<=10) failed: ratio={ratio_small_b}"

    # 6. Regime B: ALL b in [10, inf) via exact T2 Hankel envelope on geometric b-grid [10, 2000] + [2000, inf) tail,
    #    with exact 5-band alpha-partition on (0, alpha_max] so nu-minima at small alpha are not paired with alpha_max errors!
    #    On any box where the coarse Hankel envelope gives ratio < 1.5, tighten a_lb via exact C0_arb + exact 4-IBP derivative bound
    #    |C_inf'(b)| <= |h'(0)|/b^3 + (83/100)*L4 / b^(9/2).
    A3, A5, A7, ad = hankel_env_params_arb(c1_a)
    sqrt_2_pi = (arb(2) / arb.pi()).sqrt()

    # Precompute exact 4-IBP derivative bound constants |h'(0)| and L4 for this rung:
    # g(p) = (p*phi(p))', h(p) = p*(g(p)/p)', h'(p) = c0 + p * th(p)
    p_phi = [Q(0)] + phi_p
    g_p = _poly_deriv(p_phi)
    assert g_p[0] == 0 and sum(g_p) == 0
    h_p = [Q(0)] + _poly_deriv(g_p[1:])
    assert h_p[0] == 0 and sum(h_p) == 0
    hp_p = _poly_deriv(h_p)
    c0_deriv_a = abs(_arb_q(hp_p[0]))
    th_p = hp_p[1:]
    th_at_1_a = abs(_arb_q(sum(th_p)))
    thp_arb = [_arb_q(c) for c in _poly_deriv(th_p)]
    L4_deriv_a = th_at_1_a
    for iv in range(100):
        va = arb(iv) / arb(100)
        vb = arb(iv + 1) / arb(100)
        V = arb.union(va, vb)
        w_int = (arb(2) / arb(3)) * (vb ** (arb(3) / arb(2)) - va ** (arb(3) / arb(2)))
        L4_deriv_a += abs(_eval_poly_arb(thp_arb, V)).upper() * w_int.upper()
    L4_deriv_a = L4_deriv_a.upper()

    def _certify_c0_on_box_lip(b_lo_a: arb, b_hi_a: arb, n_sub: int = 4) -> arb:
        step = (b_hi_a - b_lo_a) / arb(n_sub)
        best_lb = None
        for js in range(n_sub):
            s_lo = b_lo_a + arb(js) * step
            s_hi = b_lo_a + arb(js + 1) * step
            s_mid = (s_lo + s_hi) / arb(2)
            lip_s = c0_deriv_a / (s_lo**3) + (arb(83) / arb(100)) * L4_deriv_a / (s_lo ** (arb(9) / arb(2)))
            val_lb = (C0_arb(s_mid, c1_a) - lip_s * (step / arb(2))).lower()
            if best_lb is None or val_lb < best_lb:
                best_lb = val_lb
        assert best_lb is not None
        return best_lb

    def eval_Pr(w_ub: arb) -> arb:
        return sum((B_r[k] * (w_ub**k) for k in range(m)), arb(0)).upper()

    def eval_Pmd(w_ub: arb) -> arb:
        return sum((B_md[k] * (w_ub**k) for k in range(m)), arb(0)).upper()

    def hankel_f_lb(u_lo: arb, u_hi: arb) -> arb:
        return (
            A3
            + A5 * (u_lo**2)
            + A7 * (u_hi**4)
            - sqrt_2_pi
            * (
                ad[0] * arb(6) * (u_hi ** (arb(3) / arb(2)))
                + ad[1] * arb(24) * (u_hi ** (arb(5) / arb(2)))
                + ad[2] * arb(120) * (u_hi ** (arb(7) / arb(2)))
                + ad[3] * arb(720) * (u_hi ** (arb(9) / arb(2)))
            )
        ).lower()

    # Exact 5-band alpha partition covering (0, alpha_max]
    alpha_knots = [arb(0), arb("0.08"), arb("0.16"), arb("0.24"), arb("0.32"), alpha_max]

    min_ratio = ratio_small_b
    worst_regime = "b in (0, 10]"
    profile_rows = []

    # Build exact rational geometric b-grid covering [10, 2000] with ~0.5% step (b_{j+1}/b_j <= 201/200)
    b_edges: list[Q] = [Q(10)]
    while b_edges[-1] < Q(2000):
        nxt = min(Q(2000), b_edges[-1] * Q(201, 200))
        # Keep rational denominators compact by rounding up to 1/1000!
        nxt_c = Q(math.ceil(nxt * 1000), 1000)
        if nxt_c <= b_edges[-1]:
            nxt_c = b_edges[-1] + Q(1, 100)
        b_edges.append(min(Q(2000), nxt_c))

    # 6a. Infinite tail b in [2000, inf): u in [0, 1/2000]
    b_tail = arb(2000)
    f_tail = hankel_f_lb(arb(0), arb(1) / b_tail)
    assert f_tail > 0
    tilde_cA_tail = (c_A_eff / U_max4).lower()
    N_tail = (arb(1) / arb(2)) * (f_tail * tilde_cA_tail * b_tail).sqrt()
    D_tail = eval_Pr(w_max) / (arb(4) * (b_tail ** (arb(3) / arb(2)))) + eval_Pmd(w_max) / (arb(2) * arb.pi() * b_tail)
    ratio_tail = (N_tail / D_tail).lower()
    assert ratio_tail > arb(1), f"Region II infinite tail failed for c1={c1_s}, q={q_pow}: ratio={ratio_tail}"
    if ratio_tail < min_ratio:
        min_ratio = ratio_tail
        worst_regime = "b in [2000, inf)"

    # 6b. Finite b boxes covering [10, 2000]
    def _eval_box_ratio(b_lo: arb, b_hi: arb, a_lb: arb) -> tuple[arb, arb, arb]:
        box_min_r = None
        best_N = arb(0)
        best_D = arb(1)
        alpha_feasible_max = min(alpha_max, (b_hi / (arb(2) * nu_min)).upper())
        for ja in range(len(alpha_knots) - 1):
            a0 = alpha_knots[ja]
            a1 = min(alpha_knots[ja + 1], alpha_feasible_max)
            if (a1 - a0).upper() <= 0:
                continue
            w1 = (a1**2).upper()
            sinc4_lb = ((a1.sin() / a1) ** 4).lower()
            tilde_cA = (c_A_eff * sinc4_lb).lower()
            U0_3 = arb(1) if ja == 0 else ((a0 / a0.sin()) ** 3).lower()
            a_eff = (a_lb * U0_3).lower()
            d_lb = (tilde_cA * (b_lo**4) / arb(16)).lower()

            t_lo = max(nu_min**2, ((b_lo / (arb(2) * a1)) ** 2).lower())
            if ja == 0:
                if (t_lo * t_lo * a_eff - d_lb).lower() > 0:
                    N_lb = (a_eff * t_lo + d_lb / t_lo).lower()
                else:
                    N_lb = (arb(2) * (a_eff * d_lb).sqrt()).lower()
            else:
                t_hi = ((b_hi / (arb(2) * a0)) ** 2).upper()
                if (t_hi - t_lo).upper() < 0:
                    continue
                if (t_lo * t_lo * a_eff - d_lb).lower() > 0:
                    N_lb = (a_eff * t_lo + d_lb / t_lo).lower()
                elif (d_lb - t_hi * t_hi * a_eff).lower() > 0:
                    N_lb = (a_eff * t_hi + d_lb / t_hi).lower()
                else:
                    N_lb = (arb(2) * (a_eff * d_lb).sqrt()).lower()

            D_ub = eval_Pr(w1) / (arb(4) * (b_lo ** (arb(3) / arb(2)))) + eval_Pmd(w1) / (arb(2) * arb.pi() * b_lo)
            r_band = (N_lb / D_ub).lower()
            if box_min_r is None or r_band < box_min_r:
                box_min_r = r_band
                best_N = N_lb
                best_D = D_ub
        assert box_min_r is not None
        return box_min_r, best_N, best_D

    n_refined_boxes = 0
    for ib in range(len(b_edges) - 1):
        b_lo = _arb_q(b_edges[ib])
        b_hi = _arb_q(b_edges[ib + 1])
        u_lo = (arb(1) / b_hi).lower()
        u_hi = (arb(1) / b_lo).upper()
        f_lb = hankel_f_lb(u_lo, u_hi)
        assert f_lb > 0
        a_lb = (f_lb / (b_hi**3)).lower()
        box_min_ratio, box_best_N, box_best_D = _eval_box_ratio(b_lo, b_hi, a_lb)

        # Adaptive refinement via exact 45-digit C0_arb + exact 4-IBP Lipschitz bound when Hankel envelope is tight (< 1.5)
        if box_min_ratio < arb("1.5"):
            a_lb_ref = max(a_lb, _certify_c0_on_box_lip(b_lo, b_hi, n_sub=8))
            if a_lb_ref > a_lb:
                n_refined_boxes += 1
                box_min_ratio, box_best_N, box_best_D = _eval_box_ratio(b_lo, b_hi, a_lb_ref)

        label = f"b in [{float(b_lo):.2f}, {float(b_hi):.2f}]"
        assert box_min_ratio > arb(1), f"Region II failed for c1={c1_s}, q={q_pow} on {label}: ratio={box_min_ratio}"
        if box_min_ratio < min_ratio:
            min_ratio = box_min_ratio
            worst_regime = label

        if collect_profile and (ib % 8 == 0 or (40 <= float(b_lo) <= 75) or (135 <= float(b_lo) <= 185) or (260 <= float(b_lo) <= 340)):
            profile_rows.append(
                {
                    "b_mid": round(0.5 * (float(b_lo) + float(b_hi)), 4),
                    "ratio_lower": round(float(box_min_ratio), 6),
                    "N_min_lower": float(box_best_N),
                    "D_max_upper": float(box_best_D),
                }
            )

    min_ratio_q = _floor_q(min_ratio, 10**6)
    assert min_ratio_q > Q(1)
    out = {
        "certified": True,
        "min_margin_ratio_lower": str(min_ratio_q),
        "min_margin_ratio_float": float(min_ratio_q),
        "worst_b_box": worst_regime,
        "small_b_0_10_ratio_lower": float(ratio_small_b),
        "cauchy_R": R_cauchy_str,
        "cauchy_eps_r_upper": float(eps_r),
        "cauchy_eps_md_upper": float(eps_md),
        "c_A_eff_lower": float(c_A_eff),
        "B_r_over_4_at_alpha_0": float(B_r[0] / arb(4)),
        "B_r_over_4_at_alpha_max": float(eval_Pr(w_max) / arb(4)),
        "B_md_over_2pi_at_alpha_0": float(B_md[0] / (arb(2) * arb.pi())),
        "B_md_over_2pi_at_alpha_max": float(eval_Pmd(w_max) / (arb(2) * arb.pi())),
        "B_r_terms": [float(x) for x in B_r],
        "B_md_terms": [float(x) for x in B_md],
        "J_r_raw_terms": [float(x) for x in J_r_raw],
        "Mr_cauchy_upper": float(Mr_max),
        "Mw_cauchy_upper": float(Mw_max),
        "M_diff_cauchy_upper": float(M_diff_ub),
    }
    if collect_profile:
        out["b_margin_profile"] = sorted(profile_rows, key=lambda r: r["b_mid"])
    return out


# ---------------------------------------------------------------------------
# Direct 45-digit Arb finite-l spot checks using FLINT native z.legendre_p
# and exact reflection (-1)^n P_n^{(4,0)}(-z) near z = -1
# ---------------------------------------------------------------------------
def _ig2_jacobi_acb(ell: int, z: acb) -> acb:
    """Evaluate P_{ell-2}^{(0,4)}(z) to full Arb precision: 5-term Legendre for z >= -0.8, reflected P^{(4,0)}(-z) near z = -1."""
    if z.real.lower() > arb("-0.8"):
        y = (acb(1) - z) / acb(2)
        c_m2 = acb((ell + 1) * (ell + 2)) / acb(4 * (2 * ell - 1) * (2 * ell + 1))
        c_m1 = acb(ell + 2) / acb(2 * (2 * ell + 1))
        c_0 = acb(3 * (ell - 1) * (ell + 2)) / acb(2 * (2 * ell - 1) * (2 * ell + 3))
        c_p1 = acb(ell - 1) / acb(2 * (2 * ell + 1))
        c_p2 = acb(ell * (ell - 1)) / acb(4 * (2 * ell + 1) * (2 * ell + 3))
        num = (
            c_m2 * z.legendre_p(ell - 2, 0)
            + c_m1 * z.legendre_p(ell - 1, 0)
            + c_0 * z.legendre_p(ell, 0)
            + c_p1 * z.legendre_p(ell + 1, 0)
            + c_p2 * z.legendre_p(ell + 2, 0)
        )
        return num / ((acb(1) - y) ** 4)
    n = ell - 2
    sgn = acb(1) if (n % 2 == 0) else acb(-1)
    return sgn * (-z).jacobi_p(n, 4, 0)


def _direct_eval_ig_arb(kind: str, ell: int, x_q: Q, c1_q: Q) -> arb:
    """Direct 45-digit Arb certified quadrature of m^4 Lambda1[Ig1/Ig2](l, x; c1)."""
    old_dps = ctx.dps
    ctx.dps = 45
    try:
        q1 = acb(_arb_q(c1_q))
        q2 = acb(_arb_q((Q(2100) - 51 * c1_q) / 8))
        q3 = acb(_arb_q(Q(63) * (c1_q - 60) / 8))
        xc = acb(_arb_q(x_q))

        def integrand(p: acb, _) -> acb:
            phi_v = ((acb(1) - p) ** 3) * (q1 * p + q2 * p**2 + q3 * p**3)
            y = p * p * xc
            z = acb(1) - acb(2) * y
            if kind == "Ig1":
                return phi_v * (z.legendre_p(ell, 0) - y) / (acb(1) - y)
            return phi_v * (_ig2_jacobi_acb(ell, z) + y / (acb(1) + y))

        b_est = 2.0 * (ell + 0.5) * math.asin(math.sqrt(float(x_q)))
        n_panels = max(4, min(32, int(math.ceil(b_est / 20.0))))
        total = arb(0)
        for j in range(n_panels):
            pa = acb(arb(j) / arb(n_panels))
            pb = acb(arb(j + 1) / arb(n_panels))
            if kind == "Ig1" and x_q == Q(1) and j == n_panels - 1:
                def int_x1(p: acb, _) -> acb:
                    rem = ((acb(1) - p) ** 2) * (q1 * p + q2 * p**2 + q3 * p**3) / (acb(1) + p)
                    y = p * p
                    return rem * ((acb(1) - acb(2) * y).legendre_p(ell, 0) - y)
                val = acb.integral(int_x1, pa, pb, rel_tol=1e-16).real
            elif kind == "Ig2" and x_q == Q(1) and j == n_panels - 1:
                # Near p=1, z <= -0.8 so use reflected Jacobi (-1)^n P_n^{(4,0)}(-z) directly
                n = ell - 2
                sgn = acb(1) if (n % 2 == 0) else acb(-1)
                def int_ig2_x1(p: acb, _) -> acb:
                    phi_v = ((acb(1) - p) ** 3) * (q1 * p + q2 * p**2 + q3 * p**3)
                    y = p * p
                    z = acb(1) - acb(2) * y
                    return phi_v * (sgn * (-z).jacobi_p(n, 4, 0) + y / (acb(1) + y))
                val = acb.integral(int_ig2_x1, pa, pb, rel_tol=1e-16).real
            else:
                val = acb.integral(integrand, pa, pb, rel_tol=1e-16).real
            total += val
        return total
    finally:
        ctx.dps = old_dps


def _certified_lower_bound_at_point(
    kind: str, ell: int, x_q: Q, c1_s: str, t1_rung: dict, t2_rung: dict, t3_rung: dict, ch_reg2: dict
) -> arb:
    """Evaluate the certified analytic lower bound at a concrete (kind, l, x) to verify soundness <= true value."""
    x_a = _arb_q(x_q)
    if x_q >= Q(3, 20):
        # Region I: we certified A_i(x) / |osc_i| >= min_ratio > 1, so value >= A_i(x) * (1 - 1/min_ratio)
        # Wait: A_1(x) >= |mu_2| x^2, A_2(x) >= A2_global_c * x^2, and min_ratio holds at l_min (strictly better at higher l!).
        if kind == "Ig1":
            A_lb = _arb_q(Q(t1_rung["abs_mu2"])) * (x_a**2)
            r_lb = _arb_q(Q(t3_rung["ig1_min_margin_ratio_lower"]))
        else:
            A_lb = _arb_q(Q(t1_rung["a2_global_lower_coeff_K6"])) * (x_a**2)
            r_lb = _arb_q(Q(t3_rung["ig2_min_margin_ratio_lower"]))
        return (A_lb * (arb(1) - arb(1) / r_lb)).lower()

    # Region II: certified ratio >= ch_reg2["min_margin_ratio_lower"] > 1 => value > 0;
    # compute the explicit certified positive lower bound pos(b, nu) - err(b, nu) directly at (l, x)!
    alpha = x_a.sqrt().asin()
    w = alpha**2
    c1_a = _arb_q(Q(c1_s))
    A3, A5, A7, ad = hankel_env_params_arb(c1_a)
    sqrt_2_pi = (arb(2) / arb.pi()).sqrt()
    c_A_eff = arb(str(ch_reg2["c_A_eff_lower"]))
    B_r = [arb(str(v)) for v in ch_reg2["B_r_terms"]]
    B_md = [arb(str(v)) for v in ch_reg2["B_md_terms"]]

    # For Ig2, convex combination over m in {l-2..l+2}; worst lower bound is min over those 5 m's!
    ms = [ell] if kind == "Ig1" else [ell - 2, ell - 1, ell, ell + 1, ell + 2]
    lb_min = None
    for mv in ms:
        nu = arb(mv) + arb("0.5")
        b = arb(2) * nu * alpha
        if b <= arb(10):
            c_inf_lb = _arb_q(Q(t2_rung["min_C0_0_10_lower"]))
            r_sm = arb(str(ch_reg2["small_b_0_10_ratio_lower"]))
            lb_m = (c_inf_lb * (arb(1) - arb(1) / r_sm)).lower()
        else:
            u = arb(1) / b
            f_lb = (
                A3
                + A5 * (u**2)
                + A7 * (u**4)
                - sqrt_2_pi
                * (
                    ad[0] * arb(6) * (u ** (arb(3) / arb(2)))
                    + ad[1] * arb(24) * (u ** (arb(5) / arb(2)))
                    + ad[2] * arb(120) * (u ** (arb(7) / arb(2)))
                    + ad[3] * arb(720) * (u ** (arb(9) / arb(2)))
                )
            ).lower()
            c0_exact_lb = max((f_lb / (b**3)).lower(), C0_arb(b, c1_a).lower())
            U3 = ((alpha / alpha.sin()) ** 3).lower()
            pos_lb = U3 * c0_exact_lb + c_A_eff * (x_a**2)
            Pr_w = sum((B_r[k] * (w**k) for k in range(len(B_r))), arb(0))
            Pmd_w = sum((B_md[k] * (w**k) for k in range(len(B_md))), arb(0))
            err_ub = Pr_w / (arb(4) * (nu**2) * (b ** (arb(3) / arb(2)))) + Pmd_w / (arb(2) * arb.pi() * (nu**2) * b)
            lb_m = (pos_lb - err_ub).lower()
        if lb_min is None or lb_m < lb_min:
            lb_min = lb_m
    assert lb_min is not None
    return lb_min


def run_t4() -> dict:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    t1 = json.loads((RESULTS_DIR / "t1_results.json").read_text(encoding="utf-8"))
    t2 = json.loads((RESULTS_DIR / "t2_results.json").read_text(encoding="utf-8"))
    t3 = json.loads((RESULTS_DIR / "t3_results.json").read_text(encoding="utf-8"))
    rungs = gate["frozen_parameters"]["certified_rungs_c1"]

    tables = _build_universal_tables(SERIES_ORDER_M)
    per_rung = {}
    for r in rungs:
        t1_r = t1["mu_j_and_a1_a2"]["per_rung"][r]
        t2_r = t2["per_rung"][r]
        min_c0_0_10 = _arb_q(Q(t2_r["min_C0_0_10_lower"]))
        abs_mu2 = _arb_q(Q(t1_r["abs_mu2"]))
        a2_reg2 = _arb_q(Q(t1_r["a2_region2_lower_coeff"]))

        collect = r == "2801/100"
        ch1 = _certify_channel_region2(
            c1_s=r,
            q_pow=1,
            nu_min=arb("202.5"),
            c_A=abs_mu2,
            min_C0_0_10=min_c0_0_10,
            R_cauchy_str="0.95",
            tables=tables,
            collect_profile=collect,
        )
        ch2 = _certify_channel_region2(
            c1_s=r,
            q_pow=4,
            nu_min=arb("199.5"),
            c_A=a2_reg2,
            min_C0_0_10=min_c0_0_10,
            R_cauchy_str="0.85",
            tables=tables,
            collect_profile=collect,
        )
        per_rung[r] = {
            "ig1_region2_certified": ch1["certified"],
            "ig1_min_margin_ratio_lower": ch1["min_margin_ratio_lower"],
            "ig1_min_margin_ratio_float": ch1["min_margin_ratio_float"],
            "ig1_worst_b_box": ch1["worst_b_box"],
            "ig1_details": ch1,
            "ig2_region2_certified": ch2["certified"],
            "ig2_min_margin_ratio_lower": ch2["min_margin_ratio_lower"],
            "ig2_min_margin_ratio_float": ch2["min_margin_ratio_float"],
            "ig2_worst_b_box": ch2["worst_b_box"],
            "ig2_details": ch2,
        }

    # 12 direct 35-digit Arb finite-l spot checks on the tightest rung c1 = 2801/100!
    c1_tight = "2801/100"
    c1_tight_q = Q(c1_tight)
    spot_specs = [
        # (kind, ell, x_q, description)
        ("Ig1", 202, Q(1, 1000), "small b ~ 12.8 (Reg II)"),
        ("Ig1", 202, Q(168, 10000), "binding b ~ 52.7 (Reg II)"),
        ("Ig1", 202, Q(3, 20), "boundary x = 3/20 (Reg I/II)"),
        ("Ig1", 202, Q(1, 2), "mid Region I x = 1/2"),
        ("Ig1", 202, Q(1, 1), "endpoint Region I x = 1"),
        ("Ig1", 500, Q(27, 10000), "l=500 binding b ~ 52.0 (Reg II)"),
        ("Ig2", 201, Q(1, 1000), "small b ~ 12.7 (Reg II)"),
        ("Ig2", 201, Q(168, 10000), "binding b ~ 52.4 (Reg II)"),
        ("Ig2", 201, Q(3, 20), "boundary x = 3/20 (Reg I/II)"),
        ("Ig2", 201, Q(1, 2), "mid Region I x = 1/2"),
        ("Ig2", 201, Q(1, 1), "endpoint Region I x = 1"),
        ("Ig2", 500, Q(27, 10000), "l=500 binding b ~ 52.0 (Reg II)"),
    ]
    spot_rows = []
    spot_passed = 0
    bound_violated = False
    for kind, ell, x_q, desc in spot_specs:
        true_val = _direct_eval_ig_arb(kind, ell, x_q, c1_tight_q)
        ch_reg2 = per_rung[c1_tight]["ig1_details" if kind == "Ig1" else "ig2_details"]
        cert_lb = _certified_lower_bound_at_point(
            kind,
            ell,
            x_q,
            c1_tight,
            t1["mu_j_and_a1_a2"]["per_rung"][c1_tight],
            t2["per_rung"][c1_tight],
            t3["per_rung"][c1_tight],
            ch_reg2,
        )
        ok_pos = bool(true_val > 0)
        ok_lb = bool(cert_lb > 0 and cert_lb <= true_val)
        if not ok_lb:
            bound_violated = True
        if ok_pos and ok_lb:
            spot_passed += 1
        b_val = 2.0 * (ell + 0.5) * math.asin(math.sqrt(float(x_q)))
        spot_rows.append(
            {
                "kind": kind,
                "ell": ell,
                "x": str(x_q),
                "x_float": float(x_q),
                "b_float": round(b_val, 4),
                "description": desc,
                "true_value_mid": true_val.mid().str(14, radius=False),
                "true_value_lower": true_val.lower().str(14, radius=False),
                "certified_lower_bound": cert_lb.lower().str(14, radius=False),
                "true_over_bound_ratio": round(float((true_val / cert_lb).mid()), 4),
                "soundness_pass": ok_pos and ok_lb,
            }
        )

    assert not bound_violated, "A certified lower bound exceeded a direct 35-digit Arb evaluation!"
    assert spot_passed == len(spot_specs)

    result = {
        "schema": "wave25-a1-rtail-t4/v1",
        "series_order_M": SERIES_ORDER_M,
        "x_cut": gate["frozen_parameters"]["x_cut"],
        "spin_lower_bound_L": gate["frozen_parameters"]["spin_lower_bound_L"],
        "region2_counterexample_found": False,
        "spot_check_bound_violated": bound_violated,
        "direct_finite_l_spot_checks_passed": spot_passed,
        "direct_finite_l_spot_checks_total": len(spot_specs),
        "spot_checks": spot_rows,
        "per_rung": per_rung,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "t4_results.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return result


if __name__ == "__main__":
    res = run_t4()
    print(f"T4 REGION II COMPLETE (M={res['series_order_M']}, spot checks {res['direct_finite_l_spot_checks_passed']}/{res['direct_finite_l_spot_checks_total']} PASS):")
    for r, row in res["per_rung"].items():
        print(
            f"  c1={r:8s}: Ig1 min_ratio={row['ig1_min_margin_ratio_float']:.4f} ({row['ig1_worst_b_box']}) | "
            f"Ig2 min_ratio={row['ig2_min_margin_ratio_float']:.4f} ({row['ig2_worst_b_box']})"
        )
    for s in res["spot_checks"]:
        print(
            f"  spot {s['kind']} l={s['ell']:3d} x={s['x']:8s} (b={s['b_float']:6.1f}): "
            f"lb={s['certified_lower_bound']} <= true={s['true_value_mid']} (ratio={s['true_over_bound_ratio']:.2f}x) ok={s['soundness_pass']}"
        )
