"""Probe P4: Independent Bernstein-Basis Exact Rational Verification of @cipher G1 R_low (3d6501b).

Zero builder code imported. Uses Bernstein polynomial convex-hull positivity
(strictly distinct from @cipher's VCA/Descartes sign-variation algorithm):
  A(x) = sum_{j=0}^n A_j x^j = sum_{k=0}^n tilde_b_k x^k (1-x)^{n-k},
  where tilde_b_k = sum_{j=0}^k comb(n-j, k-j) A_j (exact Python ints).
If all tilde_b_k > 0, A(x) > 0 everywhere on [0, 1] by convex hull.
Also independently verifies Ig2's Jacobic/2F1 polynomial & K=60 remainder inequality psi >= |phi|.
"""
from __future__ import annotations

from fractions import Fraction as Fr
import json
from math import comb, lcm
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent


def phi_poly_coeffs(c1: Fr) -> list[Fr]:
    """phi(p) = (1-p)^3 (c1 p + (2100-51 c1)/8 p^2 + 63 (c1-60)/8 p^3)."""
    c1 = Fr(c1)
    a = [Fr(0), c1, (Fr(2100) - 51 * c1) / 8, Fr(63) * (c1 - 60) / 8]
    b = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    out = [Fr(0)] * 7
    for i, bi in enumerate(b):
        for j, aj in enumerate(a):
            out[i + j] += bi * aj
    return out


def psi_upper_coeffs(c1: Fr) -> list[Fr]:
    """psi(p) = (1-p)^3 (|a1| p + |a2| p^2 + |a3| p^3) >= |phi(p)| on p in [0, 1]."""
    c1 = Fr(c1)
    a = [Fr(0), abs(c1), abs((Fr(2100) - 51 * c1) / 8), abs(Fr(63) * (c1 - 60) / 8)]
    b = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    out = [Fr(0)] * 7
    for i, bi in enumerate(b):
        for j, aj in enumerate(a):
            out[i + j] += bi * aj
    return out


def phi_moments(c1: Fr, k_max: int) -> list[Fr]:
    ph = phi_poly_coeffs(c1)
    return [sum(coef / (deg + 2 * k + 1) for deg, coef in enumerate(ph)) for k in range(k_max + 1)]


def psi_moment(c1: Fr, power: int) -> Fr:
    ps = psi_upper_coeffs(c1)
    return sum(coef / (deg + power + 1) for deg, coef in enumerate(ps))


def ig1_kernel_poly(ell: int) -> list[Fr]:
    """Exact polynomial G_l(y) = (P_l(1-2y) - y) / (1 - y) for even ell >= 0.
    Computed via exact polynomial identity:
      P_l(1-2y) = sum_{k=0}^l (-1)^k C(l,k) C(l+k, k) y^k.
    Dividing (P_l(1-2y) - y) by (1-y) leaves zero remainder iff ell is even.
    """
    if ell == 0:
        return [Fr(1)]
    assert ell % 2 == 0
    num = [Fr((-1) ** k * comb(ell, k) * comb(ell + k, k)) for k in range(ell + 1)]
    num[1] -= 1
    # Polynomial long division by (1 - y) from lowest degree up:
    # sum_{k=0}^l num[k] y^k = (1 - y) * sum_{k=0}^{l-1} g[k] y^k
    # g[0] = num[0]; g[k] = num[k] + g[k-1]
    g = [Fr(0)] * ell
    g[0] = num[0]
    for k in range(1, ell):
        g[k] = num[k] + g[k - 1]
    rem = num[ell] + g[ell - 1]
    assert rem == 0, f"Nonzero remainder {rem} at ell={ell}"
    return g


def ig2_lower_poly(ell: int, c1: Fr, mu: list[Fr], K: int = 60) -> list[Fr]:
    """Lower bound polynomial in x for m^4 Lambda1[Ig2](l, x):
    m^4 Ig2 = 2F1(2-l, l+3; 1; y) + y/(1+y),  y = p^2 x.
    Since y/(1+y) = sum_{k=1}^K (-1)^(k+1) y^k + y^(K+1)/(1+y) for even K,
    and 0 <= y^(K+1)/(1+y) <= y^(K+1) on y in [0, 1],
      int_0^1 phi(p) y^(K+1)/(1+y) dp >= -x^(K+1) int_0^1 psi(p) p^(2K+2) dp.
    """
    assert K % 2 == 0
    # 2F1(2-l, l+3; 1; y) = sum_{k=0}^{l-2} (-1)^k C(l-2, k) C(l+2+k, k) / ... wait:
    # Rising Pochhammer (2-l)_k (l+3)_k / (k!)^2
    deg_hyp = max(ell - 2, 0)
    hyp = [Fr(1)]
    term = Fr(1)
    a, b = 2 - ell, ell + 3
    for k in range(deg_hyp):
        term = term * (a + k) * (b + k) / ((k + 1) ** 2)
        hyp.append(term)
    deg = max(len(hyp) - 1, K + 1)
    out = [Fr(0)] * (deg + 1)
    for k, hk in enumerate(hyp):
        out[k] += hk * mu[k]
    for k in range(1, K + 1):
        out[k] += ((-1) ** (k + 1)) * mu[k]
    out[K + 1] -= psi_moment(c1, 2 * K + 2)
    return out


def clear_denoms(coeffs: list[Fr]) -> list[int]:
    d = 1
    for c in coeffs:
        d = lcm(d, c.denominator)
    ints = [int(c * d) for c in coeffs]
    # Trim trailing zeros
    while len(ints) > 1 and ints[-1] == 0:
        ints.pop()
    return ints


def eval_int_poly(a: list[int], x: Fr) -> Fr:
    acc = Fr(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def shift_plus_one(a: list[int]) -> list[int]:
    """Coefficients of f(u + 1) using Horner/Ruffini shift."""
    b = list(a)
    n = len(b)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            b[j] += b[j + 1]
    return b


def bernstein_scaled_coeffs(a: list[int]) -> list[int]:
    """Compute tilde_b_k = sum_{j=0}^k C(n-j, k-j) a_j via O(n^2) Pascal recurrence!
    Wait: avoid comb() per pair! Notice:
    If we substitute x = t / (1 + t) and clear (1 + t)^n, then:
      (1 + t)^n A(t/(1+t)) = sum_{j=0}^n a_j t^j (1 + t)^{n-j} = sum_{k=0}^n tilde_b_k t^k!!
    BECAUSE t^j (1+t)^{n-j} = sum_{m=0}^{n-j} C(n-j, m) t^{j+m}!!
    So tilde_b_k IS LITERALLY THE k-TH COEFFICIENT OF:
      reverse(a) -> shift_plus_one -> reverse!!
    WAIT: verify that!
      u = 1/t => t^n A(1/(1+t)) -> wait:
      A(x) = sum_{j=0}^n a_j x^j. Let x = t/(1+t) (so x in [0,1) <-> t in [0, inf)):
      (1+t)^n A(t/(1+t)) = sum_{j=0}^n a_j t^j (1+t)^{n-j}.
      Now substitute s = 1/t => s^n * [sum_{j=0}^n a_j s^{-j} (1+1/s)^{n-j}] = sum_{j=0}^n a_j (s + 1)^{n-j}!
      Wait: evaluate P_rev(s) = sum_{j=0}^n a_j s^{n-j} (which is reverse(a)), then shift_plus_one(P_rev) gives
      sum_{j=0}^n a_j (s+1)^{n-j} = sum_{m=0}^n c_m s^m!
      Wait: the coeff of s^m in sum a_j (s+1)^{n-j} is sum_{j <= n-m} a_j C(n-j, m).
      Set k = n - m (so m = n - k): coeff of s^{n-k} is sum_{j=0}^k a_j C(n-j, n-k) = sum_{j=0}^k a_j C(n-j, k-j) = tilde_b_k!!
      THEREFORE: tilde_b = reversed(shift_plus_one(reversed(a)))!!
      O(n^2) additions ONLY, ZERO multiplications, ZERO comb() calls!!
    """
    return list(reversed(shift_plus_one(list(reversed(a)))))


def bernstein_certify_01(a: list[int], max_depth: int = 55) -> tuple[str, dict]:
    """Certify strict positivity of sum_j a_j x^j on [0, 1] via Bernstein convex hull + bisection."""
    if a[0] <= 0:
        return "NEG", {"witness": "0"}
    if sum(a) <= 0:
        return "NEG", {"witness": "1"}
    n = len(a) - 1
    stack = [(a, Fr(0), Fr(1), 0)]
    boxes = 0
    max_d = 0
    while stack:
        f, lo, hi, d = stack.pop()
        boxes += 1
        max_d = max(max_d, d)
        tb = bernstein_scaled_coeffs(f)
        if min(tb) > 0:
            continue
        if max(tb) <= 0:
            mid = (lo + hi) / 2
            return "NEG", {"witness": str(mid)}
        if f[0] <= 0:
            return "NEG", {"witness": str(lo)}
        if sum(f) <= 0:
            return "NEG", {"witness": str(hi)}
        if d >= max_depth:
            return "UNDECIDED", {"lo": str(lo), "hi": str(hi), "depth": d}
        # Split [0, 1] into [0, 1/2] and [1/2, 1]:
        # left(u) = 2^n f(u/2), right(u) = 2^n f((u+1)/2) = shift_plus_one(left)
        left = [f[j] << (n - j) for j in range(n + 1)]
        right = shift_plus_one(left)
        mid = (lo + hi) / 2
        if sum(left) <= 0:
            return "NEG", {"witness": str(mid)}
        stack.append((right, mid, hi, d + 1))
        stack.append((left, lo, mid, d + 1))
    return "POS", {"boxes": boxes, "max_depth": max_d}


def verify_psi_dominates_phi(c1: Fr):
    """Exact rational check that psi(p) >= |phi(p)| on [0, 1] via Bernstein upper bound on psi - phi and psi + phi."""
    ph = phi_poly_coeffs(c1)
    ps = psi_upper_coeffs(c1)
    diff_plus = clear_denoms([s - p for s, p in zip(ps, ph)])
    diff_minus = clear_denoms([s + p for s, p in zip(ps, ph)])
    # Endpoints p=0 and p=1 are 0 because of (1-p)^3 and p factor; check interior coefficients >= 0!
    tb1 = bernstein_scaled_coeffs(diff_plus)
    tb2 = bernstein_scaled_coeffs(diff_minus)
    assert min(tb1) >= 0 and min(tb2) >= 0


def run_ig1_and_ig2(L: int = 200, K: int = 60):
    t0 = time.time()
    ladder = ["28.0033", "28.01", "28.1", "29", "30"]
    neg_controls = [("27.5", 118, Fr(13, 512)), ("27", 66, None)]

    # Precompute Ig1 kernel polynomials (independent of c1)
    g_polys = {ell: ig1_kernel_poly(ell) for ell in range(0, L + 1, 2)}

    ig1_summary = {}
    ig2_summary = {}
    for s in ladder:
        c1 = Fr(s)
        verify_psi_dominates_phi(c1)
        mu = phi_moments(c1, max(L, K + 1) + 1)

        # Ig1 even ell <= L
        pos1 = 0
        max_boxes1 = 0
        max_depth1 = 0
        fails1 = []
        for ell in range(0, L + 1, 2):
            poly = [gk * mu[k] for k, gk in enumerate(g_polys[ell])]
            a = clear_denoms(poly)
            v, info = bernstein_certify_01(a)
            if v == "POS":
                pos1 += 1
                max_boxes1 = max(max_boxes1, info["boxes"])
                max_depth1 = max(max_depth1, info["max_depth"])
            else:
                fails1.append({"l": ell, "verdict": v, "info": info})
        ig1_summary[s] = {
            "n_spins": len(g_polys),
            "n_certified_positive": pos1,
            "max_bernstein_boxes": max_boxes1,
            "max_bernstein_depth": max_depth1,
            "failures": fails1,
        }

        # Ig2 ell = 2..L
        pos2 = 0
        max_boxes2 = 0
        max_depth2 = 0
        fails2 = []
        for ell in range(2, L + 1):
            poly = ig2_lower_poly(ell, c1, mu, K=K)
            a = clear_denoms(poly)
            v, info = bernstein_certify_01(a)
            if v == "POS":
                pos2 += 1
                max_boxes2 = max(max_boxes2, info["boxes"])
                max_depth2 = max(max_depth2, info["max_depth"])
            else:
                fails2.append({"l": ell, "verdict": v, "info": info})
        ig2_summary[s] = {
            "n_spins": L - 1,
            "n_certified_positive": pos2,
            "max_bernstein_boxes": max_boxes2,
            "max_bernstein_depth": max_depth2,
            "failures": fails2,
        }

    # Negative controls on Ig1
    neg_summary = {}
    for s, expected_fail_l, witness_x in neg_controls:
        c1 = Fr(s)
        mu = phi_moments(c1, L + 1)
        first_fail = None
        first_witness = None
        for ell in range(0, L + 1, 2):
            poly = [gk * mu[k] for k, gk in enumerate(g_polys[ell])]
            a = clear_denoms(poly)
            v, info = bernstein_certify_01(a)
            if v != "POS":
                first_fail = ell
                first_witness = info
                break
        w_val = None
        if witness_x is not None:
            poly = [gk * mu[k] for k, gk in enumerate(g_polys[expected_fail_l])]
            w_val = float(sum(c * (witness_x ** k) for k, c in enumerate(poly)))
        neg_summary[s] = {
            "first_failure_l": first_fail,
            "expected_failure_l": expected_fail_l,
            "bernstein_info": first_witness,
            "explicit_witness_x": str(witness_x) if witness_x is not None else None,
            "explicit_witness_value": w_val,
        }

    elapsed = time.time() - t0
    return {
        "L": L,
        "K_remainder": K,
        "method": "Independent exact Python-int Bernstein convex-hull bisection (distinct from @cipher VCA/Descartes)",
        "elapsed_sec": round(elapsed, 3),
        "Ig1": ig1_summary,
        "Ig2": ig2_summary,
        "negative_controls": neg_summary,
    }


def main():
    res = run_ig1_and_ig2(L=200, K=60)
    (HERE / "p4_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(f"P4 elapsed: {res['elapsed_sec']}s")
    for s, d in res["Ig1"].items():
        print(f"  Ig1 c1={s}: {d['n_certified_positive']}/{d['n_spins']} (max_boxes={d['max_bernstein_boxes']}, depth={d['max_bernstein_depth']})")
    for s, d in res["Ig2"].items():
        print(f"  Ig2 c1={s}: {d['n_certified_positive']}/{d['n_spins']} (max_boxes={d['max_bernstein_boxes']}, depth={d['max_bernstein_depth']})")
    print("  Neg controls:", res["negative_controls"])


if __name__ == "__main__":
    main()
