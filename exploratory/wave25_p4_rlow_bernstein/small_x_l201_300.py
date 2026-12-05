"""Small-x slice of the X-A1-Ex2 T3 region for l = 201..300 (cipher GO, #4893).

Exact certificates on x in [0, 1/10] for the five repaired rays, with the d8fe83d7 pins of middle_rays_rlow.py:
  - K1_l for every even l in [202, 300]: the exact polynomial from k1_coeffs is positive on [0, 1/10].
  - K2_l for every l in [201, 300]: the lower polynomial Low_l of middle_rays_rlow.py (K = 200 alternating
    terms plus the rigorous tails M_A and M_B) is positive on [0, 1/10]. Since K2_l >= Low_l on [0, 1],
    this gives K2_l > 0 on [0, 1/10].
Positivity is certified by the lane's exact Bernstein certifier p4_core.certify_positive on x = t/10, t in [0, 1].
All arithmetic is exact (fractions.Fraction). The output is deterministic: no timings are written.

Run (one thread, nice 19; writes small_x_l201_300_results.json):
  PYTHONDONTWRITEBYTECODE=1 nice -n 19 python3 -B small_x_l201_300.py
"""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p4_core as core  # noqa: E402  (exact Bernstein certifier of this lane)
import middle_rays_rlow as M  # noqa: E402  (ray pins, moments, kernels, lower polynomial)

LO, HI = 201, 300
BINOM_N = 320


def _binom_table(n_max):
    """Pascal table with the recurrence of p4_core, widened: p4_core's table stops at degree 260."""
    table = [[0] * (n_max + 1) for _ in range(n_max + 1)]
    for n in range(n_max + 1):
        table[n][0] = 1
        for k in range(1, n + 1):
            table[n][k] = table[n - 1][k - 1] + table[n - 1][k]
    return table


core._BINOM = _binom_table(BINOM_N)  # p4_core.py is unchanged; this slice needs degrees up to 299
KN = 304  # moments mu_{2k}, psi_{2k} for k < KN cover every index used for l <= 300
X_TOP = F(1, 10)
RESULTS = os.path.join(HERE, "small_x_l201_300_results.json")
RAY_ORDER = ["5pi/8", "3pi/4", "7pi/8", "pi/2", "pi"]


def ray_context(name):
    """Exact moments, kernel integrals and tail bounds for one ray (pins from middle_rays_rlow.RAYS)."""
    data = M.ray_data(name)
    mu = [M.moment(data["phi_g"], 2 * k) for k in range(KN)]
    psi = [M.moment(data["phi_0"], 2 * k) for k in range(KN)]
    PA, PB = M.kernel_polys(data["phi_g"], data["phi_0"])
    a = [sum((PA[i] / (i + 2 * j + 1) for i in range(len(PA))), F(0)) for j in range(M.K_TAIL)]
    b = [sum((PB[i] / (i + 2 * j + 1) for i in range(len(PB))), F(0)) for j in range(M.K_TAIL)]
    MA, MB = M.tail_bounds(data["c"], data["d"], M.K_TAIL)
    return {"data": data, "mu": mu, "psi": psi, "a": a, "b": b, "MA": MA, "MB": MB}


def k2_low(ctx, l):
    """Lower polynomial Low_l in x, exact: K2_l >= Low_l on [0, 1]."""
    Pq = M.k2_poly_part(l, ctx["mu"], ctx["psi"], M.jacobi_closed(l))
    return M.k2_lower_poly(l, Pq, ctx["a"], ctx["b"], ctx["MA"], ctx["MB"], M.K_TAIL)


def k1_poly(ctx, l):
    """Exact polynomial K1_l in x for even l; its constant term is mu_0, as in the lane."""
    coeffs = M.k1_coeffs(l, ctx["mu"], ctx["psi"])
    assert coeffs[0] == ctx["data"]["mu0"], l
    return coeffs


def scaled_on_t(coeffs):
    """Coefficients of q(t) = coeffs(X_TOP * t), so that positivity of q on [0, 1] is positivity on [0, X_TOP]."""
    return [c * X_TOP ** k for k, c in enumerate(coeffs)]


def certify_small_x(coeffs):
    cert = core.certify_positive(scaled_on_t(coeffs), max_depth=M.MAX_DEPTH)
    return {"verdict": cert["verdict"], "depth": cert["depth"], "pieces": cert["pieces"],
            "degree": len(coeffs) - 1}


def run_ray(name):
    ctx = ray_context(name)
    k1, k2 = {}, {}
    for l in range(LO, HI + 1):
        k2[str(l)] = certify_small_x(k2_low(ctx, l))
        if l % 2 == 0:
            k1[str(l)] = certify_small_x(k1_poly(ctx, l))
    return {"role": M.RAYS[name]["role"], "MA": str(ctx["MA"]), "MB": str(ctx["MB"]), "K1": k1, "K2_low": k2}


def tally(entries):
    return [sum(1 for v in entries.values() if v["verdict"] == "CERTIFIED"), len(entries)]


def main():
    assert HI + 4 <= KN
    t0 = time.time()
    rays = {}
    for name in RAY_ORDER:
        rays[name] = run_ray(name)
        print("%-6s K1 %s  K2_low %s  elapsed %.1f s" % (name, tally(rays[name]["K1"]),
              tally(rays[name]["K2_low"]), time.time() - t0), flush=True)
    out = {
        "scope": ("K1_l > 0 on [0, 1/10] for every even l in [202, 300] (exact polynomial), and K2_l > 0 on "
                  "[0, 1/10] for every l in [201, 300] (K2_l >= Low_l on [0, 1]). Five repaired rays. "
                  "Exact Bernstein certificates."),
        "target_commit": "d8fe83d7",
        "x_top": "1/10",
        "l_range": [LO, HI],
        "K_tail": M.K_TAIL,
        "rays": rays,
        "counts": {name: {"K1": tally(rays[name]["K1"]), "K2_low": tally(rays[name]["K2_low"])}
                   for name in RAY_ORDER},
    }
    with open(RESULTS, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("wrote", RESULTS, flush=True)


if __name__ == "__main__":
    main()
