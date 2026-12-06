"""X-A3f-U2 Q3: independent exact replay of the 112 half-integer spin certificates of quasar c47d25b6 (U2).

Zero target imports; the target's results JSON is read via git show + sha check only to compare.

Own route (different from the target's mpmath.iv Ruffini-Horner boxes):
  * G^{(N)}_{k,beta}(x) is built as a bivariate polynomial in (x, q = p^2) by multiplying its factors
    phi-weight, (2 - x q), P_k^{(0,beta)}(1 - 2 x q), and the truncated B_4 factor alpha x^2 (a0 + a1 q)(2-u) sum_{r<=N} u^r,
    then integrating q-powers against the Beta moments int_0^{1/2} p^{2n+1}(1-2p)^4 dp;
  * positivity of G^{(N)} - tail on x in [0, 1] is proved in EXACT rational arithmetic (python-flint fmpq) by
    Bernstein-coefficient subdivision: every leaf has all Bernstein coefficients > 0 (no floating point);
  * the polynomial is validated against direct 50-digit quadrature of the integrand definition, and the
    untruncated integrand (exact (2-u)/(1-u)) is checked to lie within +-tail of G^{(N)};
  * the true minimum of G^{(N)} - tail is located (grid + golden refinement, 110 digits) and compared with the
    target's min_iv_lb (which must be <= the true minimum);
  * mutation: alpha = 4/10 on the c1-free functional (beta = 5, k = 6) must fail, with an exact rational witness.
Run (single thread): uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath python q3_interval_replay.py
"""
import hashlib
import json
import subprocess
import time
from math import comb, factorial
from pathlib import Path

import flint
import mpmath as mp

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())
Q = flint.fmpq
N_GEOM = 16
K_MAX = 55
CONFIGS = {
    "pure_positive_alpha_7_10": (Q(7, 10), Q(1), Q(0)),
    "ortho_c1_free_alpha_3_10": (Q(3, 10), Q(56, 29), Q(-1008, 29)),
}
P_UB = {3: Q(16, 10), 5: Q(21, 10)}


def git_show(rel):
    tgt = GATE["target"]
    blob = subprocess.run(["git", "show", f"{tgt['commit']}:{tgt['path']}/{rel}"], check=True,
                          capture_output=True).stdout
    assert hashlib.sha256(blob).hexdigest() == tgt["files_sha256"][rel], f"target pin mismatch {rel}"
    return blob


MOM = [Q(factorial(2 * n + 1) * factorial(4), factorial(2 * n + 6) * 2 ** (2 * n + 2)) for n in range(140)]


def bmul(A, B):
    """Product of bivariate polys stored as {(deg_x, deg_q): fmpq}."""
    out = {}
    for (i, j), a in A.items():
        for (k, l), b in B.items():
            key = (i + k, j + l)
            out[key] = out.get(key, Q(0)) + a * b
    return {k: v for k, v in out.items() if v != 0}


def badd(A, B, sb=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, Q(0)) + sb * v
    return {k: v for k, v in out.items() if v != 0}


def kernel_poly(k, beta, alpha, a0, a1, N=N_GEOM):
    """Monomial coefficients (in x) of G^{(N)}_{k,beta}(x) = int_0^{1/2} p (1-2p)^4 [ ... ] dp."""
    jac = {(j, j): Q((-1) ** j * comb(k, j) * comb(k + beta + j, j)) for j in range(k + 1)}  # P(1 - 2 u), u = x q
    b2 = bmul({(0, 0): Q(2), (1, 1): Q(-1)}, jac)
    geo = {(r, r): Q(2) if r == 0 else Q(1) for r in range(N + 1)}
    geo = bmul({(0, 0): Q(1)}, geo)
    trunc = badd(bmul({(0, 0): Q(2), (1, 1): Q(-1)}, {(r, r): Q(1) for r in range(N + 1)}), {}, 1)
    assert trunc == badd(geo, {(N + 1, N + 1): Q(-1)})  # (2-u) sum_{r<=N} u^r = 2 + sum_{1..N} u^r - u^{N+1}
    b4 = bmul(bmul({(2, 0): alpha * a0, (2, 1): alpha * a1}, trunc), jac)
    integrand = badd(b2, b4, -1)
    deg = max(i for i, _ in integrand)
    c = [Q(0)] * (deg + 1)
    for (i, j), v in integrand.items():
        c[i] += v * MOM[j]
    return c


def tail_ub(alpha, a0, a1, beta, N=N_GEOM):
    return alpha * Q(8, 3) / Q(4 ** (N + 1)) * P_UB[beta] * (abs(a0) + abs(a1) / 4) * MOM[0]


def to_bernstein(c):
    n = len(c) - 1
    return [sum((Q(comb(i, j), comb(n, j)) * c[j] for j in range(i + 1)), Q(0)) for i in range(n + 1)]


def casteljau_split(b):
    left, right, cur = [b[0]], [b[-1]], list(b)
    half = Q(1, 2)
    while len(cur) > 1:
        cur = [(cur[i] + cur[i + 1]) * half for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[-1])
    return left, right[::-1]


def certify_exact(c, tail, max_leaves=4000):
    """Exact Bernstein subdivision proof that sum c_j x^j - tail > 0 on [0, 1]."""
    b0 = [v - tail for v in to_bernstein(c)]
    stack, leaves, lb, max_depth = [(b0, 0)], 0, None, 0
    while stack:
        b, d = stack.pop()
        if b[0] <= 0 or b[-1] <= 0:  # exact endpoint value
            return {"certified": False, "reason": "nonpositive_endpoint", "depth": d}
        m = min(b)
        if m > 0:
            leaves += 1
            max_depth = max(max_depth, d)
            lb = m if lb is None or m < lb else lb
            continue
        if leaves > max_leaves or d > 40:
            return {"certified": False, "reason": "budget"}
        L, R = casteljau_split(b)
        stack += [(L, d + 1), (R, d + 1)]
    return {"certified": True, "leaves": leaves, "max_depth": max_depth, "exact_lb": lb}


def horner_mp(c, x):
    acc = mp.mpf(0)
    for v in reversed(c):
        acc = acc * x + mp.mpf(int(v.p)) / int(v.q)
    return acc


def true_min(c, tail):
    mp.mp.dps = 110
    t = mp.mpf(int(tail.p)) / int(tail.q)
    f = lambda x: horner_mp(c, x) - t
    grid = [mp.mpf(i) / 400 for i in range(401)]
    vals = [f(x) for x in grid]
    i0 = min(range(401), key=lambda i: vals[i])
    if i0 in (0, 400):
        return vals[i0], grid[i0]
    lo, hi = grid[i0 - 1], grid[i0 + 1]
    g = (mp.sqrt(5) - 1) / 2
    for _ in range(120):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if f(a) < f(b):
            hi = b
        else:
            lo = a
    x = (lo + hi) / 2
    return f(x), x


def jacobi_rec(k, beta, z):
    if k == 0:
        return mp.mpf(1)
    p0, p1 = mp.mpf(1), (-beta + (beta + 2) * z) / 2
    for n in range(2, k + 1):
        s = 2 * n + beta
        p0, p1 = p1, ((s - 1) * (s * (s - 2) * z - beta * beta) * p1 - 2 * (n - 1) * (n + beta - 1) * s * p0) / (
            2 * n * (n + beta) * (s - 2))
    return p1


def quad_check(k, beta, alpha, a0, a1, x, c, tail):
    """Truncated integrand by quadrature must equal the polynomial; the untruncated one must be within tail."""
    mp.mp.dps = 50
    A, A0, A1 = (mp.mpf(int(v.p)) / int(v.q) for v in (alpha, a0, a1))
    x = mp.mpf(x)

    def integrand(p, exact):
        u = x * p * p
        geo = (2 - u) / (1 - u) if exact else (2 - u) * sum(u**r for r in range(N_GEOM + 1))
        P = jacobi_rec(k, beta, 1 - 2 * u)
        return p * (1 - 2 * p) ** 4 * ((2 - u) * P - A * x * x * (A0 + A1 * p * p) * geo * P)
    tr = mp.quad(lambda p: integrand(p, False), mp.linspace(0, mp.mpf(1) / 2, 9))
    ex = mp.quad(lambda p: integrand(p, True), mp.linspace(0, mp.mpf(1) / 2, 9))
    poly = horner_mp(c, x)
    t = mp.mpf(int(tail.p)) / int(tail.q)
    return {"poly_vs_quad_abs": float(abs(poly - tr)), "untruncated_minus_poly": float(ex - poly),
            "within_tail": bool(abs(ex - poly) <= t)}


def main():
    t0 = time.monotonic()
    res = json.loads(git_show("results/u2_dispersive_bounds.json"))["continuum_finite_spin_certification"]
    out = {"target_commit": GATE["target"]["commit"], "probe": "Q3", "N_geom": N_GEOM, "k_max": K_MAX}
    js = set()
    for name, (alpha, a0, a1) in CONFIGS.items():
        rec = {"all_certified": True, "channels": 0, "per_beta": {}}
        glob_lb, glob_min, glob_loc = None, None, None
        for beta in (3, 5):
            tail = tail_ub(alpha, a0, a1, beta)
            pb = {"tail_ub": str(tail), "tail_ub_float": float(tail.p) / float(tail.q), "certified": 0,
                  "max_leaves": 0, "max_depth": 0}
            bmin = None
            for k in range(K_MAX + 1):
                c = kernel_poly(k, beta, alpha, a0, a1)
                r = certify_exact(c, tail)
                if not r["certified"]:
                    rec["all_certified"] = False
                    pb.setdefault("failed_k", []).append(k)
                    continue
                pb["certified"] += 1
                rec["channels"] += 1
                js.add(Q(2 * k + beta, 2))
                pb["max_leaves"] = max(pb["max_leaves"], r["leaves"])
                pb["max_depth"] = max(pb["max_depth"], r["max_depth"])
                lbf = float(r["exact_lb"].p) / float(r["exact_lb"].q)
                if glob_lb is None or lbf < glob_lb:
                    glob_lb = lbf
                tm, tx = true_min(c, tail)
                if bmin is None or tm < bmin[0]:
                    bmin = (tm, tx, k)
            pb["true_min"] = mp.nstr(bmin[0], 12)
            pb["true_min_at"] = {"k": bmin[2], "x": mp.nstr(bmin[1], 10), "J": f"{2 * bmin[2] + beta}/2"}
            pb["target_min_iv_lb"] = res[name]["per_beta"][f"beta_{beta}"]["min_iv_lb"]
            pb["target_tail_ub"] = res[name]["per_beta"][f"beta_{beta}"]["tail_ub"]
            pb["target_lb_le_true_min"] = bool(pb["target_min_iv_lb"] <= float(bmin[0]))
            if glob_min is None or bmin[0] < glob_min:
                glob_min, glob_loc = bmin[0], pb["true_min_at"] | {"beta": beta}
            rec["per_beta"][f"beta_{beta}"] = pb
        rec["exact_bernstein_lb_min"] = glob_lb
        rec["true_min"] = mp.nstr(glob_min, 12)
        rec["true_min_location"] = glob_loc
        rec["target_min_iv_lb"] = res[name]["min_iv_lb"]
        rec["target_min_iv_lb_location"] = res[name]["min_iv_lb_location"]
        rec["target_lb_le_true_min"] = bool(res[name]["min_iv_lb"] <= float(glob_min))
        rec["target_all_certified"] = res[name]["all_certified"]
        out[name] = rec
    out["distinct_J_certified"] = len(js)
    out["J_range"] = [str(min(js)), str(max(js))]

    # quadrature validation of the construction at sample points
    qc = []
    for name, k, beta, x in (("pure_positive_alpha_7_10", 0, 3, "1"), ("pure_positive_alpha_7_10", 7, 5, "0.83"),
                             ("ortho_c1_free_alpha_3_10", 6, 5, "1"), ("ortho_c1_free_alpha_3_10", 30, 3, "0.41"),
                             ("ortho_c1_free_alpha_3_10", 55, 5, "0.97")):
        alpha, a0, a1 = CONFIGS[name]
        c = kernel_poly(k, beta, alpha, a0, a1)
        qc.append({"config": name, "k": k, "beta": beta, "x": x}
                  | quad_check(k, beta, alpha, a0, a1, x, c, tail_ub(alpha, a0, a1, beta)))
    out["quadrature_checks"] = qc
    out["construction_matches_quadrature"] = all(r["poly_vs_quad_abs"] < 1e-30 and r["within_tail"] for r in qc)

    # mutation: alpha = 4/10 on the c1-free functional, beta = 5, k = 6
    am, a0, a1 = Q(4, 10), *CONFIGS["ortho_c1_free_alpha_3_10"][1:]
    cm = kernel_poly(6, 5, am, a0, a1)
    tm = tail_ub(am, a0, a1, 5)
    rm = certify_exact(cm, tm)
    witness = None
    for i in range(1, 1001):
        x = Q(i, 1000)
        val = sum((cm[j] * x**j for j in range(len(cm))), Q(0)) - tm
        if val < 0:
            witness = {"x": str(x), "value_float": float(val.p) / float(val.q)}
            break
    out["mutation_alpha_4_10_k6_beta5"] = {"certified": rm["certified"], "reason": rm.get("reason"),
                                           "exact_negative_witness": witness}
    out["mutation_rejected"] = (rm["certified"] is False) and witness is not None

    out["Q3_pass"] = bool(all(out[n]["all_certified"] and out[n]["channels"] == 112 and out[n]["target_lb_le_true_min"]
                              and out[n]["target_all_certified"] for n in CONFIGS)
                          and out["distinct_J_certified"] == 57 and out["construction_matches_quadrature"]
                          and out["mutation_rejected"])
    (HERE / "q3_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))
    print("elapsed", round(time.monotonic() - t0, 1))


if __name__ == "__main__":
    main()
