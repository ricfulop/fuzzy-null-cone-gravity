"""X-A1-Ex2 audit P3e-1: T3 region x in (0, 1/10], part 1: all l with t := l x >= t0 (exact, zero target imports).

The P3c/P3d splits hold for every x in (0, 1] (boundary terms vanish for x > 0), so for K1 (even l) and K2 (all l):
  K1 >= l(l+1) x^3 M1(x) + x^2 a(x) - Hint1(x) / (4 x l(l+1)),        Hint1 = int |H| dp,  a = A1 / x^2,
  K2 >= l(l+1) x^3 S_B(x) + x^2 S_A(x) - Hint2(x) / (4 x lam),        Hint2 = int |K| / s^2 dp,  lam = (l-2)(l+3).
With l(l+1) >= l^2, lam >= l^2 (l >= 6) and t = l x, both are >= x * Q(t, x) with
  Q1 = t^2 M1 + x a - Hint1 / (4 t^2),    Q2 = t^2 S_B + x S_A - Hint2 / (4 t^2),
which increase with t once M1 > 0 and S_B > 0. Certifying Q(t0, x) > 0 on x in [0, 1/10] (exact Fraction enclosures:
P3c box sums for M1, a, H; P3b Taylor-110 for S_A, S_B; P3d region-I boxes for K) proves K > 0 on {l x >= t0} for every
l, with no l_min. The complement {l >= 201, x < t0 / l} is the Bessel regime b = 2 nu sin(theta/2) <~ 2 sqrt(t0 l),
handled in P3e-2.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy --with numpy python p3e1_t3_large_t.py
"""
import json
import math
import time
from fractions import Fraction as Fr
from pathlib import Path

import p2b_e1_exact_layer as P2B
import p3c_t2_k1_margin as P3C
import p3d_t2_k2_margin as P3D

HERE = Path(__file__).resolve().parent
NP, NXP, XTOP = 256, 40, Fr(1, 10)
RAYS = ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi")


def enclosures(name):
    """Per x-panel exact lower bounds (M1, x a, S_B, x S_A) and upper bounds (Hint1, Hint2) on [0, 1/10]."""
    M1, A1, H = P3C.terms(name)
    xa_terms = [(t, e - 1, k) for t, e, k in A1]            # x * a = A1 / x  (e >= 2 in A1)
    hp = Fr(1, NP)
    rng = {key: [[P3C.poly_range(t, j * hp, (j + 1) * hp) for t, _, _ in lst] for j in range(NP)]
           for key, lst in (("M1", M1), ("XA", xa_terms), ("H", H))}
    B_ = P3D.build(name)
    rK = [(P3D.ranges(t, hp), e) for t, e in B_["Kt"]]
    TA, EA = P3D.taylor_enclosure(B_["A"])
    TB, EB = P3D.taylor_enclosure(B_["B"])
    EAf, EBf = Fr(int(EA.p), int(EA.q)), Fr(int(EB.p), int(EB.q))
    rows = []
    for i in range(NXP):
        xa, xb = XTOP * Fr(i, NXP), XTOP * Fr(i + 1, NXP)
        m1 = xa1 = h1 = h2 = Fr(0)
        for j in range(NP):
            pa, pb = j * hp, (j + 1) * hp
            m1 += P3C.box_sum(M1, rng["M1"][j], pa, pb, xa, xb)[0] * hp
            xa1 += P3C.box_sum(xa_terms, rng["XA"][j], pa, pb, xa, xb)[0] * hp
            h = P3C.box_sum(H, rng["H"][j], pa, pb, xa, xb)
            h1 += max(abs(h[0]), abs(h[1])) * hp
            inv_s2 = (Fr(1) / (1 - xa * pa * pa) ** 2, Fr(1) / (1 - xb * pb * pb) ** 2)
            lo = hi = Fr(0)
            for r_, e in rK:
                v = P3C.imul(P3C.imul(r_[j], (xa**e, xb**e)), inv_s2)
                lo, hi = lo + v[0], hi + v[1]
            h2 += max(abs(lo), abs(hi)) * hp
        sa = P3D.T_min_on(TA, xa, xb) - EAf
        sb = P3D.T_min_on(TB, xa, xb) - EBf
        xsa = min(xa * sa, xb * sa)                          # x S_A lower bound on [xa, xb] (S_A >= sa)
        rows.append({"xa": xa, "xb": xb, "M1": m1, "XA": xa1, "H1": h1, "SB": sb, "XSA": xsa, "H2": h2})
    return rows


def t_required(m, c, h):
    """Smallest t with m t^2 + c - h/(4 t^2) > 0 (float, for choosing t0)."""
    tau = (-c + math.sqrt(c * c + m * h)) / (2 * m)
    return math.sqrt(tau)


def main():
    t0w = time.time()
    rays = {}
    for name in RAYS:
        tr = time.time()
        rows = enclosures(name)
        ok_pos = all(r["M1"] > 0 and r["SB"] > 0 for r in rows)
        need1 = max(t_required(float(r["M1"]), float(r["XA"]), float(r["H1"])) for r in rows)
        need2 = max(t_required(float(r["SB"]), float(r["XSA"]), float(r["H2"])) for r in rows)
        t1, t2 = Fr(math.ceil(need1 * 100) + 1, 100), Fr(math.ceil(need2 * 100) + 1, 100)
        q1 = min(t1**2 * r["M1"] + r["XA"] - r["H1"] / (4 * t1**2) for r in rows)
        q2 = min(t2**2 * r["SB"] + r["XSA"] - r["H2"] / (4 * t2**2) for r in rows)
        rays[name] = {"M1_min_lb": float(min(r["M1"] for r in rows)), "S_B_min_lb": float(min(r["SB"] for r in rows)),
                      "Hint1_max_ub": float(max(r["H1"] for r in rows)), "Hint2_max_ub": float(max(r["H2"] for r in rows)),
                      "t0_K1": str(t1), "t0_K2": str(t2), "Q1_min_at_t0": float(q1), "Q2_min_at_t0": float(q2),
                      "certified": bool(ok_pos and q1 > 0 and q2 > 0), "sec": round(time.time() - tr, 1)}
        print(name, rays[name], flush=True)
    out = {"schema": "wave25_XA1_ex2_audit_p3e1_v1", "target_commit": P2B.TCOMMIT, "x_range": ["0", str(XTOP)],
           "grid": {"p_panels": NP, "x_panels": NXP}, "rays": rays, "elapsed_sec": round(time.time() - t0w, 1),
           "P3e1_pass": bool(all(v["certified"] for v in rays.values()))}
    (HERE / "p3e1_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P3e1_pass", out["P3e1_pass"], out["elapsed_sec"])


if __name__ == "__main__":
    main()
