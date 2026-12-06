"""X-A1-Ex2 audit P3d: independent T2 certificate for K2 (all l >= 201, x in [1/10, 1]) by a DIFFERENT route.

E2 uses a 4-step Jacobi beta-lowering ladder + Szego-type bound. This audit uses instead (zero target imports):
  J(u) = P_{l-2}^{(0,4)}(1-2u), u = x p^2. Sturm-Liouville form (sympy-checked, l <= 9):
      d/du[ u (1-u)^5 J' ] = -lam (1-u)^4 J,   lam = (l-2)(l+3);
  d-function bound: (1-u)^2 J = d^l_{22}(theta), cos(theta) = 1 - 2u, so |J| <= (1-u)^-2 = s^-2, s = 1 - x p^2.
  K2 = N2 + Osc2 with N2 = x^2 S_A + l(l+1) x^3 S_B (P3c-0 I4), Osc2 = int_0^1 Phi J dp, Phi = phi_g + x p^2 phi0.
  Region I (x in [1/10, 1/2]): two IBPs in p (boundary terms vanish, sympy-checked) give
      Osc2 = -(1/(4 x lam)) int_0^1 K J dp,  K = d/dp W,  W = p s (Phi/p)' + 8 x p Phi   (polynomial in p, x),
    so |Osc2| <= int |K|/s^2 dp / (4 x lam), and lam >= 199*204 for l >= 201.
  Region II (x in [1/2, 1]): crude |Osc2| <= int |Phi|/s^2 dp = int (1-p) |R| r^2 dp, r = (1-p)/s, Phi = (1-p)^3 R;
    R is linear in x, so its range on a box is the hull of the exact Bernstein ranges of R(., xa) and R(., xb).
  Margin: l(l+1) x^3 S_B + x^2 S_A - (Osc bound) at l = 201, valid for all l >= 201 because S_B > 0 is certified
  (the l(l+1) term grows and the Osc bounds do not grow with l).
Osc enclosures are exact Fraction intervals on p-panels (Bernstein ranges) x x-panels (monotone 1/s, r). S_A and S_B
(heavy cancellation in p) use the exact Taylor-110 enclosure of P3b (error <= 1e-25) and exact Bernstein ranges in x.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p3d_t2_k2_margin.py
"""
import json
import time
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import sympy as sp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A
import flint
import p3b_k2_rlow as P3B
from p3c_t2_k1_margin import coeffs, div1mp, imul, poly_range, r_at, to_sym

HERE = Path(__file__).resolve().parent
p, x, u = sp.symbols("p x u")
NP, NX, L_MIN, X0, XS = 256, 48, 201, Fr(1, 10), Fr(1, 2)
LAM_MIN = (L_MIN - 2) * (L_MIN + 3)


def identities():
    sl = all(sp.simplify(sp.diff(u * (1 - u) ** 5 * sp.diff(sp.jacobi(l - 2, 0, 4, 1 - 2 * u), u), u)
                         + (l - 2) * (l + 3) * (1 - u) ** 4 * sp.jacobi(l - 2, 0, 4, 1 - 2 * u)) == 0 for l in range(2, 10))
    # d^l_22 = cos(theta/2)^4 P^{(0,4)}_{l-2}(cos theta): check against sympy's Wigner d (Rotation.d) for small l
    from sympy.physics.quantum.spin import Rotation
    th = sp.Rational(7, 10)
    dchk = all(abs(sp.N(Rotation.d(l, 2, 2, th).doit() - sp.cos(th / 2) ** 4 * sp.jacobi(l - 2, 0, 4, sp.cos(th)), 30)) < 1e-25
               for l in range(2, 8))
    mp.mp.dps = 30
    dmax = max(abs((1 - mp.mpf(k) / 2000) ** 2 * mp.jacobi(199, 0, 4, 1 - 2 * mp.mpf(k) / 2000)) for k in range(2001))
    return {"sturm_liouville_l2to9": bool(sl), "d22_equals_cos4_jacobi_l2to7": bool(dchk),
            "max_abs_d22_l201_grid2001": float(dmax)}


def build(name):
    c, d, _, _ = P3A.build(name)
    phg, ph0 = to_sym(P3A.phig_coeffs(c)), to_sym(P3A.phig_coeffs(d))
    s = 1 - x * p**2
    Phi = phg + x * p**2 * ph0
    W = sp.expand(p * s * sp.diff(sp.cancel(Phi / p), p) + 8 * x * p * Phi)
    K = sp.expand(sp.diff(W, p))
    # two-IBP identity: int Phi J = -(1/(4 x lam)) int K J, via (p s^5 J_p)_p = -4 x lam p s^4 J
    G = sp.cancel(Phi / (p * s**4))
    bdy = {"W_at_0": sp.simplify(W.subs(p, 0)), "W_at_1": sp.simplify(W.subs(p, 1)),
           "Phi_at_0": sp.simplify(Phi.subs(p, 0)), "Phi_at_1": sp.simplify(Phi.subs(p, 1)),
           "W_equals_Gp_p_s5": sp.simplify(sp.diff(G, p) * p * s**5 - W)}
    ok_bdy = all(v == 0 for v in bdy.values())
    # numeric identity check at l = 205, x = 3/10 and l = 240, x = 1/2
    mp.mp.dps = 30
    rows = []
    for l, xs in ((205, sp.Rational(3, 10)), (240, sp.Rational(1, 2))):
        fP = sp.lambdify(p, Phi.subs(x, xs), "mpmath")
        fK = sp.lambdify(p, K.subs(x, xs), "mpmath")
        xv = mp.mpf(xs.p) / xs.q
        Jf = lambda q: mp.jacobi(l - 2, 0, 4, 1 - 2 * xv * q * q)
        a = mp.quad(lambda q: fP(q) * Jf(q), mp.linspace(0, 1, 33))
        b = -mp.quad(lambda q: fK(q) * Jf(q), mp.linspace(0, 1, 33)) / (4 * xv * (l - 2) * (l + 3))
        rows.append({"l": l, "x": str(xs), "lhs": float(a), "rhs": float(b), "rel": float(abs(a - b) / abs(a))})
    # x-expansions: K = sum_e x^e K_e(p); Phi/(1-p)^3 = sum_e x^e R_e(p); S_A, S_B numerators
    Kx = sp.Poly(K, x)
    Kt = [(coeffs(Kx.coeff_monomial(x**e)), e) for e in range(Kx.degree() + 1)]
    Rx = sp.Poly(sp.expand(div1mp(sp.expand(Phi), 3)), x)
    assert Rx.degree() <= 1  # R linear in x: its range over [xa, xb] is the hull of the endpoint ranges
    Rt = [(coeffs(sp.expand((1 - p) * Rx.coeff_monomial(x**e))), e) for e in range(Rx.degree() + 1)]
    A, B = coeffs(sp.expand(p**4 * (-phg - 6 * ph0))), coeffs(sp.expand(-p**6 * ph0))
    return {"bdy": {k: str(v) for k, v in bdy.items()}, "bdy_ok": ok_bdy, "ibp_numeric": rows,
            "ibp_numeric_ok": all(r["rel"] < 1e-20 for r in rows), "Kt": Kt, "Rt": Rt, "A": A, "B": B}


def taylor_enclosure(w):
    """S(x) = int_0^1 w(p)/(1+xp^2) dp = T(x) + [-E, E] on [0, 1]: exact Taylor-110 at x = 1/2 (P3b machinery)."""
    N = P3B.N_TAYLOR
    H = P3B.H_table(len(w) + 2 * N + 2, N + 2)
    tc = P3B.taylor_coeffs(w, H, N)
    Liv, Aiv = P3B.iv_consts()
    T, rad = flint.fmpq_poly([0]), flint.fmpq(0)
    shift = flint.fmpq_poly([flint.fmpq(-1, 2), 1])
    tq = []
    for n, tr in enumerate(tc):
        val = flint.arb(P3B.fq(tr[0])) + flint.arb(P3B.fq(tr[1])) * Liv + flint.arb(P3B.fq(tr[2])) * Aiv
        qm, qr = P3B.to_dyadic(val)
        tq.append(qm)
        rad += qr * flint.fmpq(1, 2**n)
    for qm in reversed(tq):
        T = T * shift + qm
    rem = flint.fmpq(1, 2 ** (N + 1)) * sum((P3B.fq(abs(wk)) * flint.fmpq(1, k + 2 * N + 3) for k, wk in enumerate(w) if wk),
                                           flint.fmpq(0))
    return T, rem + rad


def T_min_on(T, xa, xb):
    """Exact lower bound of the fmpq polynomial T on [xa, xb] via Bernstein coefficients."""
    a, h = flint.fmpq(xa.numerator, xa.denominator), flint.fmpq((xb - xa).numerator, (xb - xa).denominator)
    m = min(P3A.bernstein(T(flint.fmpq_poly([a, h]))))
    return Fr(int(m.p), int(m.q))


def ranges(cs, hp):
    return [poly_range(cs, j * hp, (j + 1) * hp) for j in range(NP)]


def run_ray(name):
    B_ = build(name)
    hp = Fr(1, NP)
    rK = [(ranges(t, hp), e) for t, e in B_["Kt"]]
    Rt = B_["Rt"]

    def r_comb_ranges(xv):
        n = max(len(t) for t, _ in Rt)
        cs = [sum((t[k] * xv**e for t, e in Rt if k < len(t)), Fr(0)) for k in range(n)]
        return ranges(cs, hp)
    TA, EA = taylor_enclosure(B_["A"])
    TB, EB = taylor_enclosure(B_["B"])
    EAf, EBf = Fr(int(EA.p), int(EA.q)), Fr(int(EB.p), int(EB.q))
    LL = L_MIN * (L_MIN + 1)

    def panel(xa, xb):
        OSC = Fr(0)
        SA = T_min_on(TA, xa, xb) - EAf                                    # exact Taylor enclosure, not p-boxes
        SB = T_min_on(TB, xa, xb) - EBf
        if xb > XS:
            ra, rb = r_comb_ranges(xa), r_comb_ranges(xb)
        for j in range(NP):
            pa, pb = j * hp, (j + 1) * hp
            if xb <= XS:                                                   # region I: |K|/s^2
                inv_s2 = (1 / (1 - xa * pa * pa) ** 2, 1 / (1 - xb * pb * pb) ** 2)
                lo = hi = Fr(0)
                for rng, e in rK:
                    v = imul(imul(rng[j], (xa**e, xb**e)), inv_s2)
                    lo, hi = lo + v[0], hi + v[1]
                OSC += max(abs(lo), abs(hi)) * hp
            else:                                                          # region II: (1-p)|R| r^2
                r2 = (r_at(pb, xa) ** 2, r_at(pa, xb) ** 2)
                Rr = (min(ra[j][0], rb[j][0]), max(ra[j][1], rb[j][1]))   # hull over x (R linear in x)
                lo, hi = imul(Rr, r2)
                OSC += max(abs(lo), abs(hi)) * hp
        osc_ub = OSC / (4 * xa * LAM_MIN) if xb <= XS else OSC
        if SB <= 0:
            return None, SB
        n2_lb = LL * xa**3 * SB + (xa**2 if SA >= 0 else xb**2) * SA
        return n2_lb - osc_ub, SB

    stack = [(X0 + (XS - X0) * Fr(i, NX), X0 + (XS - X0) * Fr(i + 1, NX), 0) for i in range(NX)]
    stack += [(XS + (1 - XS) * Fr(i, NX), XS + (1 - XS) * Fr(i + 1, NX), 0) for i in range(NX)]
    done, minI, minII, minSB, failed, maxdep = 0, None, None, None, [], 0
    while stack:
        xa, xb, dep = stack.pop()
        m, sb = panel(xa, xb)
        if m is not None and m > 0:
            done += 1
            maxdep = max(maxdep, dep)
            minSB = sb if minSB is None else min(minSB, sb)
            if xb <= XS:
                minI = m if minI is None else min(minI, m)
            else:
                minII = m if minII is None else min(minII, m)
        elif dep < 6:
            mid = (xa + xb) / 2
            stack += [(xa, mid, dep + 1), (mid, xb, dep + 1)]
        else:
            failed.append([str(xa), str(xb)])
    return {"bdy_terms": B_["bdy"], "bdy_ok": B_["bdy_ok"], "ibp_numeric": B_["ibp_numeric"],
            "ibp_numeric_ok": B_["ibp_numeric_ok"], "x_panels_certified": done, "max_bisection_depth": maxdep,
            "failed_panels": failed, "min_margin_region_I": float(minI) if minI is not None else None,
            "min_margin_region_II": float(minII) if minII is not None else None,
            "min_S_B_lb": float(minSB) if minSB is not None else None,
            "certified": bool(not failed and B_["bdy_ok"] and B_["ibp_numeric_ok"] and minSB is not None and minSB > 0)}


def main():
    t0 = time.time()
    tgt = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    ids = identities()
    print(ids, flush=True)
    rays = {}
    for name in ("pi/2", "pi"):
        tr = time.time()
        r = run_ray(name)
        r["E2_ig2_min_margin"] = tgt[name]["T2"]["ig2_min_margin_on_x0_to_1"]
        r["sec"] = round(time.time() - tr, 1)
        rays[name] = r
        print(name, {k: v for k, v in r.items() if k not in ("bdy_terms", "ibp_numeric")}, flush=True)
    ok = ids["sturm_liouville_l2to9"] and ids["d22_equals_cos4_jacobi_l2to7"] and ids["max_abs_d22_l201_grid2001"] <= 1
    out = {"schema": "wave25_XA1_ex2_audit_p3d_v1", "target_commit": P2B.TCOMMIT, "route": "Sturm-Liouville 2-IBP + |d^l_22|<=1 + x-split; region II encloses R(p,x)=Phi/(1-p)^3 by the hull of its endpoint-x Bernstein ranges (R linear in x)",
           "l_min": L_MIN, "lam_min": LAM_MIN, "x0": str(X0), "x_split": str(XS), "grid": {"p_panels": NP, "x_panels_per_region": NX},
           "identities": ids, "rays": rays, "elapsed_sec": round(time.time() - t0, 1),
           "P3d_pass": bool(ok and all(v["certified"] for v in rays.values()))}
    (HERE / "p3d_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("P3d_pass", out["P3d_pass"], out["elapsed_sec"])


if __name__ == "__main__":
    main()
