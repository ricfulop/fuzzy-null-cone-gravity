"""Middle-ray R_low slice of the X-A1-Ex2 audit (cipher assignment #3761): exact replay of K1 and K2.

Target pins: commit d8fe83d7, exploratory/wave25_XA1_ex2_beta_g2_cert/certify_ex2_allspin.py
(build_five_repaired_rays, lines 154-234; certify_R_low_for_ray, lines 702-896) and
results/e2_allspin_certification.json. No target code is imported; the ray data are transcribed
from the target's specs and checked against its pinned JSON in test_middle_rays.py.

Channels (repaired ray, phi_g with weights c_1..c_4, phi_0 with weights d_1..d_4, both (1-p)^3 p^k):
  mu_n = int phi_g p^n dp,  psi_n = int phi_0 p^n dp   (psi_2 = mu_1, psi_4 = 0 by construction)
  K1_l(x) = Ig1 - I01 = sum_k [qg_k mu_{2k} - q0_k psi_{2k}] x^k        (exact polynomial, even l)
  K2_l(x) = Ig2 - I02 = P_l(x) + x^2 F_A(x) + l(l+1) x^3 F_B(x)          (2 <= l)
      P_l(x) = sum_k J_l[k] (mu_{2k} x^k + psi_{2k+2} x^{k+1}),  J_l(y) = 2F1(2-l, l+3; 1; y)
      F_A = int P_A(p)/(1+x p^2) dp,  P_A = -p^4 (phi_g + 6 phi_0);  F_B = int P_B/(1+x p^2) dp, P_B = -p^6 phi_0

What this file certifies (exact Fraction arithmetic; the certifier is the lane's p4_core.certify_positive):
  - K1_l > 0 on [0, 1] for every even l in [2, 200], and K1_0 = mu_0 > 0.
  - K2_l >= Low_l on [0, 1] for every l in [2, 200], where
        Low_l(x) = P_l(x) + sum_{j<K} (-1)^j (a_j x^{j+2} + l(l+1) b_j x^{j+3}) - (M_A + l(l+1) M_B) x^{K+2},
    a_j = int P_A p^{2j}, b_j = int P_B p^{2j} (exact), K = 200, M_A >= int |P_A| p^{2K}, M_B >= int |P_B| p^{2K}.
    This holds because x^2 F_A and l(l+1) x^3 F_B equal their K-term alternating sums plus remainders bounded
    by x^{K+2} M_A and l(l+1) x^{K+2} M_B on [0, 1].
  - Low_l > 0 on [0, 1/2] and on [1/2, 1], both certified, so K2_l > 0 on [0, 1] for every l in [2, 200].

Run (on one thread; writes middle_rays_rlow_results.json):
  PYTHONDONTWRITEBYTECODE=1 nice -n 19 python3 -B middle_rays_rlow.py
"""
import json
import os
import sys
import time
from fractions import Fraction as F
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p4_core as core  # noqa: E402  (exact Bernstein certifier from this lane)

K_TAIL = 200
LMAX = 200
MAX_DEPTH = 40
RESULTS = os.path.join(HERE, "middle_rays_rlow_results.json")

# Target specs (d8fe83d7, build_five_repaired_rays). "c4_rule" marks the solved fourth weight.
RAYS = {
    "5pi/8": {"role": "middle", "c": ["47", "276/5", "-6051/10", "1756/5"], "d1d2": ["-1449", "7193"]},
    "3pi/4": {"role": "middle", "c": ["77/2", "973/10", "-349/5", "-2539/10"], "d1d2": ["674", "-3111"]},
    "7pi/8": {"role": "middle", "c": ["1629/100", "4487/100", "396/25", "-5173/100"], "d1d2": ["689", "-3194"]},
    "pi/2": {"role": "control", "c3": ["46", "6313/100", "-31131/50"], "c4_rule": ["mu1", "-1/4"],
             "d1d2": ["-1445", "7174"]},
    "pi": {"role": "control", "c3": ["109/10", "3031/100", "203/20"], "c4_rule": ["mu0", "1"],
           "d1d2": ["506", "-2384"]},
}


def mom(k, n):
    """int_0^1 (1-p)^3 p^(k+n) dp = 6 / ((m+1)(m+2)(m+3)(m+4)), m = k + n."""
    m = k + n
    return F(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


def weight_coeffs(c):
    """Monomial coefficients (p^0..p^7) of (1-p)^3 sum_{k=1}^{4} c_k p^k."""
    cube = [F(1), F(-3), F(3), F(-1)]
    inner = [F(0)] + list(c)
    out = [F(0)] * (len(cube) + len(inner) - 1)
    for i, a in enumerate(inner):
        for j, b in enumerate(cube):
            out[i + j] += a * b
    return out


def moment(phi, n):
    """int_0^1 phi(p) p^n dp from monomial coefficients, exact."""
    return sum((phi[i] / (i + n + 1) for i in range(len(phi))), F(0))


def ray_weights(name):
    """Return (c, d) as exact Fractions for a ray, solving the fourth weights from the sum rules."""
    spec = RAYS[name]
    if "c" in spec:
        c = [F(x) for x in spec["c"]]
    else:
        c3 = [F(x) for x in spec["c3"]]
        kind, target = spec["c4_rule"]
        if kind == "mu1":
            c4 = (F(target) - sum(c3[k] * mom(k + 1, 2) for k in range(3))) / mom(4, 2)
        else:
            c4 = (F(target) - sum(c3[k] * mom(k + 1, 0) for k in range(3))) / mom(4, 0)
        c = c3 + [c4]
    d1, d2 = (F(x) for x in spec["d1d2"])
    mu1 = sum(c[k] * mom(k + 1, 2) for k in range(4))
    a11, a12, a21, a22 = mom(3, 2), mom(4, 2), mom(3, 4), mom(4, 4)
    b1 = mu1 - d1 * mom(1, 2) - d2 * mom(2, 2)
    b2 = -d1 * mom(1, 4) - d2 * mom(2, 4)
    det = a11 * a22 - a12 * a21
    d3 = (b1 * a22 - a12 * b2) / det
    d4 = (a11 * b2 - a21 * b1) / det
    return c, [d1, d2, d3, d4]


def legendre_y(l):
    """Coefficients of P_l(1-2y) = sum_k (-l)_k (l+1)_k / (k!)^2 y^k, exact."""
    coeffs, num, den_fact = [], 1, 1
    for k in range(l + 1):
        if k > 0:
            num = num * (-l + k - 1) * (l + k)
            den_fact *= k
        coeffs.append(F(num, den_fact * den_fact))
    return coeffs


def divide_one_minus_y(a, times):
    """Exact division by (1-y)^times; raises ValueError if not divisible."""
    out = list(a)
    for _ in range(times):
        if sum(out, F(0)) != 0:
            raise ValueError("not divisible by (1-y)")
        q, acc = [], F(0)
        for k in range(len(out) - 1):
            acc += out[k]
            q.append(acc)
        out = q
    return out


def k1_coeffs(l, mu, psi):
    """Monomial coefficients of K1_l(x) = Ig1_l - I01_l. mu[k] = mu_{2k}, psi[k] = psi_{2k}."""
    P = legendre_y(l)
    num_g = list(P)
    num_g[1] -= 1                                  # P_l(y) - y
    qg = divide_one_minus_y(num_g, 1)
    L = l * (l + 1)
    num_0 = [F(0)] * (len(P) + 3)                  # L y^2 (1-y) + y (P_l(y) - 1)
    for k, x in enumerate(P):
        num_0[k + 1] += x
    num_0[1] -= 1
    num_0[2] += L
    num_0[3] -= L
    q0 = divide_one_minus_y(num_0, 2)
    coeffs = [F(0)] * max(len(qg), len(q0))
    for k, v in enumerate(qg):
        coeffs[k] += v * mu[k]
    for k, v in enumerate(q0):
        coeffs[k] -= v * psi[k]
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def jacobi_closed(l):
    """Coefficients of J_l(y) = 2F1(2-l, l+3; 1; y) = P_{l-2}^{(0,4)}(1-2y)/P(0), exact."""
    n = l - 2
    out, num, den = [], 1, 1
    for k in range(n + 1):
        if k > 0:
            num = num * (-n + k - 1) * (n + 4 + k)
            den *= k
        out.append(F(num, den * den))
    return out


def jacobi_target_recurrence(lmax):
    """The target's three-term recurrence (its lines 593-604), kept as a cross-check of jacobi_closed."""
    prev2, prev1 = [F(1)], [F(1), F(-6)]
    table = {2: prev2, 3: prev1}
    for n in range(1, lmax - 2):
        denom = F(2 * (n + 1) * (n + 5) * (2 * n + 4))
        c_const = F((2 * n + 5) * ((2 * n + 4) * (2 * n + 6) - 16)) / denom
        c_y = F((2 * n + 5) * (-2 * (2 * n + 4) * (2 * n + 6))) / denom
        c_prev = F(-2 * n * (n + 4) * (2 * n + 6)) / denom
        new = [F(0)] * max(len(prev1) + 1, len(prev2))
        for k, v in enumerate(prev1):
            new[k] += c_const * v
            new[k + 1] += c_y * v
        for k, v in enumerate(prev2):
            new[k] += c_prev * v
        while len(new) > 1 and new[-1] == 0:
            new.pop()
        table[n + 3] = new
        prev2, prev1 = prev1, new
    return table


def kernel_polys(phi_g, phi_0):
    """P_A = -p^4 (phi_g + 6 phi_0) and P_B = -p^6 phi_0 as monomial lists."""
    inner = [a + 6 * b for a, b in zip(phi_g, phi_0)]
    PA = [F(0)] * 4 + [-x for x in inner]
    PB = [F(0)] * 6 + [-x for x in phi_0]
    return PA, PB


def tail_bounds(c, d, K):
    """Rigorous bounds M_A >= int |P_A| p^{2K} and M_B >= int |P_B| p^{2K} on [0, 1]."""
    cg = sum((abs(x) for x in c), F(0))
    c0 = sum((abs(x) for x in d), F(0))
    MA = (cg + 6 * c0) * F(6, (2 * K + 6) * (2 * K + 7) * (2 * K + 8) * (2 * K + 9))
    MB = c0 * F(6, (2 * K + 8) * (2 * K + 9) * (2 * K + 10) * (2 * K + 11))
    return MA, MB


def k2_poly_part(l, mu, psi, J):
    """P_l(x) = sum_k J[k] (mu_{2k} x^k + psi_{2k+2} x^{k+1})."""
    out = [F(0)] * (len(J) + 1)
    for k, v in enumerate(J):
        out[k] += v * mu[k]
        out[k + 1] += v * psi[k + 1]
    return out


def k2_lower_poly(l, Pq, a, b, MA, MB, K):
    """Lower polynomial Low_l(x) in x (exact), with K2_l >= Low_l on [0, 1]."""
    L = l * (l + 1)
    deg = max(len(Pq), K + 3)
    low = [F(0)] * deg
    for k, v in enumerate(Pq):
        low[k] += v
    for j in range(K):
        sgn = 1 if j % 2 == 0 else -1
        low[j + 2] += sgn * a[j]
        low[j + 3] += sgn * L * b[j]
    low[K + 2] -= MA + L * MB
    while len(low) > 1 and low[-1] == 0:
        low.pop()
    return low


def rescale_to_half(coeffs):
    """Coefficients of low(t/2) in t, exact, so that positivity on [0, 1] in t is x in [0, 1/2]."""
    return [v * F(1, 2 ** k) for k, v in enumerate(coeffs)]


def shift_to_upper_half(coeffs):
    """Coefficients of low((1+t)/2) in t, exact, so that positivity on [0, 1] in t is x in [1/2, 1].

    Integer arithmetic: low = (1/D) sum_k C_k x^k with integer C_k, so
    low((1+t)/2) = (1/(D 2^n)) sum_k C_k 2^(n-k) (1+t)^k, expanded with exact binomial coefficients.
    """
    n = len(coeffs) - 1
    D = 1
    for v in coeffs:
        D = D * v.denominator // gcd(D, v.denominator)
    C = [int(v * D) for v in coeffs]
    out = [0] * (n + 1)
    for k in range(n + 1):
        w = C[k] << (n - k)
        if w == 0:
            continue
        binom = 1                                  # C(k, j), built by the exact recurrence
        for j in range(k + 1):
            out[j] += w * binom
            binom = binom * (k - j) // (j + 1)
    return [F(v, D << n) for v in out]


def ray_data(name):
    c, d = ray_weights(name)
    phi_g, phi_0 = weight_coeffs(c), weight_coeffs(d)
    mu0, mu1 = moment(phi_g, 0), moment(phi_g, 2)
    psi2, psi4, psi6 = moment(phi_0, 2), moment(phi_0, 4), moment(phi_0, 6)
    assert psi2 == mu1 and psi4 == 0 and mu0 > 0 and psi6 < 0, name
    assert mu0 == sum(c[k] * mom(k + 1, 0) for k in range(4)), name
    return {"c": c, "d": d, "phi_g": phi_g, "phi_0": phi_0, "mu0": mu0, "mu1": mu1, "psi6": psi6}


def _entry(cert, low):
    return {"verdict": cert["verdict"], "depth": cert["depth"], "pieces": cert["pieces"], "degree": len(low) - 1}


def certify_ray(name, lmax=LMAX):
    data = ray_data(name)
    Kn = lmax + 3
    mu = [moment(data["phi_g"], 2 * k) for k in range(Kn)]
    psi = [moment(data["phi_0"], 2 * k) for k in range(Kn)]
    PA, PB = kernel_polys(data["phi_g"], data["phi_0"])
    a = [sum((PA[i] / (i + 2 * j + 1) for i in range(len(PA))), F(0)) for j in range(K_TAIL)]
    b = [sum((PB[i] / (i + 2 * j + 1) for i in range(len(PB))), F(0)) for j in range(K_TAIL)]
    MA, MB = tail_bounds(data["c"], data["d"], K_TAIL)
    J = jacobi_closed_table(lmax)
    k1 = {"0": {"verdict": "CERTIFIED", "depth": 0, "pieces": 1, "degree": 0}}
    k2_lo, k2_up = {}, {}
    for l in range(2, lmax + 1):
        if l % 2 == 0:
            coeffs = k1_coeffs(l, mu, psi)
            assert coeffs[0] == data["mu0"], (name, l)
            cert = core.certify_positive(coeffs, max_depth=MAX_DEPTH)
            k1[str(l)] = _entry(cert, coeffs)
        low = k2_lower_poly(l, k2_poly_part(l, mu, psi, J[l]), a, b, MA, MB, K_TAIL)
        k2_lo[str(l)] = _entry(core.certify_positive(rescale_to_half(low), max_depth=MAX_DEPTH), low)
        k2_up[str(l)] = _entry(core.certify_positive(shift_to_upper_half(low), max_depth=MAX_DEPTH), low)
    return {"data": data, "K1": k1, "K2_low_half": k2_lo, "K2_low_upper_half": k2_up, "MA": MA, "MB": MB}


_JCACHE = {}


def jacobi_closed_table(lmax):
    if lmax not in _JCACHE:
        _JCACHE[lmax] = {l: jacobi_closed(l) for l in range(2, lmax + 1)}
    return _JCACHE[lmax]


def count(entries):
    return sum(1 for v in entries.values() if v["verdict"] == "CERTIFIED"), len(entries)


def main():
    out = {
        "scope": ("K1 on [0,1] for even l in [2,200] (plus K1_0 = mu_0 > 0). K2_l >= Low_l on [0,1] for l in "
                  "[2,200], with Low_l > 0 certified on [0,1/2] and on [1/2,1], so K2_l > 0 on [0,1]."),
        "target_commit": "d8fe83d7",
        "certifier": "p4_core.certify_positive (exact Bernstein subdivision, lane code)",
        "K_tail": K_TAIL, "L_max": LMAX, "max_depth": MAX_DEPTH,
        "rays": {},
    }
    t0 = time.time()
    for name in RAYS:
        res = certify_ray(name)
        d = res["data"]
        k1c, k1n = count(res["K1"])
        k2c, k2n = count(res["K2_low_half"])
        k2uc, k2un = count(res["K2_low_upper_half"])
        out["rays"][name] = {
            "role": RAYS[name]["role"],
            "c": [str(x) for x in d["c"]], "d": [str(x) for x in d["d"]],
            "mu0": str(d["mu0"]), "mu1": str(d["mu1"]), "psi6": str(d["psi6"]),
            "tail_MA": str(res["MA"]), "tail_MB": str(res["MB"]),
            "K1_certified": k1c, "K1_total": k1n, "K1": res["K1"],
            "K2_low_half_certified": k2c, "K2_low_half_total": k2n, "K2_low_half": res["K2_low_half"],
            "K2_low_upper_half_certified": k2uc, "K2_low_upper_half_total": k2un,
            "K2_low_upper_half": res["K2_low_upper_half"],
        }
        print(name, "K1", k1c, "/", k1n, " K2_low[0,1/2]", k2c, "/", k2n, " K2_low[1/2,1]", k2uc, "/", k2un,
              "elapsed", round(time.time() - t0, 1), flush=True)
    with open(RESULTS, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print("wrote", RESULTS)


if __name__ == "__main__":
    main()
