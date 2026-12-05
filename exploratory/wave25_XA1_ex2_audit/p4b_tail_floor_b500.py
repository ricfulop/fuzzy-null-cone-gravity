"""X-A1-Ex2 audit P4b: E2's b >= B_cut = 500 tail floor c0_b3_Cinf_lb (the cube-root input of E3's b_HMRV_max), replayed.

Zero target imports. Same exact Bessel-reduction route as P3e-2a (C_inf = G (1 - U) + (Bl + G) J1 + Al J0, Nicholson
sqrt(t)|J0| <= 399/500, sqrt(t)|J1| <= c1 from the t = 36 arb ball, valid for all t >= 36), now evaluated at B = 500:
  b^3 C_inf >= g_lo - (5/3) c0 g_hi B^-3/2 - c0 a_hi B^-3/2 - c1 bg_hi B^-5/2,
with rational over-bounds 500^-3/2 <= 1/11180 and 500^-5/2 <= 1/5590169 (asserted by squaring). Compared with E2's
c0_b3_Cinf_lb and c0_eff_quadratic_lb (results/e2_allspin_certification.json via the gate-checked git_show), and the
asymptote A = 3 c1 - c2. Also an mpmath spot quadrature of b^3 C_inf at b = 500, 1000.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p4b_tail_floor_b500.py
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A
import p3e2a_cinf_positive as P3E

HERE = Path(__file__).resolve().parent
B = 500
INV32, INV52 = Fr(1, 11180), Fr(1, 5590169)


def floor_at(c, c0, c1):
    a = P3A.phig_coeffs(c)
    I = P3E.reduction(len(a))
    Al, Bl, G = {}, {}, {}
    for n, an in enumerate(a):
        if not an:
            continue
        A_, B_, g = I[n]
        for pw, v in A_.items():
            Al[n + 1 - pw] = Al.get(n + 1 - pw, Fr(0)) + an * v
        for pw, v in B_.items():
            Bl[n + 1 - pw] = Bl.get(n + 1 - pw, Fr(0)) + an * v
        if g:
            G[n + 1] = G.get(n + 1, Fr(0)) + an * g
    BG = {k: Bl.get(k, Fr(0)) + G.get(k, Fr(0)) for k in set(Bl) | set(G)}
    assert all(v == 0 for k, v in BG.items() if k < 5) and all(k >= 4 for k, v in Al.items() if v)
    Bq = Fr(B)
    g_lo = G[3] + sum(min(Fr(0), v) * Bq ** (3 - k) for k, v in G.items() if k > 3)
    g_hi = sum(abs(v) * Bq ** (3 - k) for k, v in G.items())
    a_hi = sum(abs(v) * Bq ** (4 - k) for k, v in Al.items())
    bg_hi = sum(abs(v) * Bq ** (5 - k) for k, v in BG.items())
    lb = g_lo - Fr(5, 3) * c0 * g_hi * INV32 - c0 * a_hi * INV32 - c1 * bg_hi * INV52
    return lb, G[3]


def main():
    assert (1 / INV32) ** 2 <= Fr(B) ** 3 and (1 / INV52) ** 2 <= Fr(B) ** 5
    c0, c1, _ = P3E.bessel_constants()
    e2 = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    mp.mp.dps = 30
    rows, ok = {}, True
    for name in P3E.RAYS:
        c, _, _, _ = P3A.build(name)
        lb, A = floor_at(c, c0, c1)
        tl = e2[name]["T3"]
        e2_c = min(tl[ch]["tail_ge_Bcut"]["c0_b3_Cinf_lb"] for ch in ("ig1", "ig2"))
        e2_eff = min(tl[ch]["tail_ge_Bcut"]["c0_eff_quadratic_lb"] for ch in ("ig1", "ig2"))
        a = P3A.phig_coeffs(c)
        spot = {}
        for b in (500, 1000):
            f = lambda p: sum(mp.mpf(v.numerator) / v.denominator * p**k for k, v in enumerate(a)) * mp.besselj(0, b * p)
            spot[str(b)] = float(b**3 * mp.quad(f, mp.linspace(0, 1, 2 + b)))
        covers = Fr(e2_c) <= lb
        ok &= covers
        rows[name] = {"audit_b3_Cinf_lb_b_ge_500": float(lb), "asymptote_3c1_minus_c2": str(A),
                      "E2_c0_b3_Cinf_lb": e2_c, "E2_c0_eff_quadratic_lb": e2_eff, "E2_floor_le_audit_floor": covers,
                      "spot_b3_Cinf": spot}
        print(name, rows[name], flush=True)
    out = {"schema": "wave25_XA1_ex2_audit_p4b_v1", "target_commit": P2B.TCOMMIT, "B_cut": B,
           "inv_b32_ub": str(INV32), "inv_b52_ub": str(INV52), "c0": str(c0), "c1": str(c1), "rays": rows,
           "P4b_pass": bool(ok)}
    (HERE / "p4b_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P4b_pass", ok)


if __name__ == "__main__":
    main()
