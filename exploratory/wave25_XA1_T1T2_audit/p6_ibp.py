"""P6: independent re-derivation of @vertex's T2-Ig1 1-IBP bound (zero imports from the target).

Derivation (auditor's own):
  I(l,x) = int_0^1 phi(p) P_l(z) / (1 - x p^2) dp,  z = 1 - 2 x p^2,  phi = p P(p),  q = 1 - x p^2.
  dz = -4 x p dp  =>  I = int_{1-2x}^{1} G(z) P_l(z) dz,  G = P / (4 x q).
  Legendre operator L[f] = ((1 - z^2) f')' is self-adjoint; the boundary term (1-z^2)(G P_l' - G' P_l) vanishes
  at z = 1 (1 - z^2 = 4 x p^2 q kills the 1/p of dG/dz) and at z = 1 - 2x (P has a (1-p)^2 factor: P(1)=P'(1)=0).
  Hence I = -1/(l(l+1)) int L[G] P_l dz, and in p:
      L[G] = T / (16 x^2 p),  dz = 4 x p dp  (so L[G] dz = T dp / (4 x)),
      T = (p P')' + 2 x p (2 P + p P') / q + 4 x^2 p^3 P / q^2.
  Bernstein (Antonov-Kholshevnikov / Lorch sharp form): |P_l(cos t)| <= sqrt(2/(pi nu sin t)), nu = l + 1/2,
  sin t = sqrt(1 - z^2) = 2 sqrt(x) p sqrt(q).  With l(l+1) = nu^2 (1 - 1/(4 nu^2)):
      |I| <= [1/(4 sqrt(pi))] * int_0^1 |T| p^(-1/2) q^(-1/4) dp / (nu^(5/2) (1 - 1/(4 nu^2)) x^(5/4)).
  For 0 < x <= 1: q >= 1 - p^2, so |T| <= t0 + t1 + t2 (target's majorants) and q^(-1/4) <= (1-p^2)^(-1/4).

Checks:
  E1 exact (sympy, rational x): I == -1/(l(l+1)) int_0^1 T(p) P_l(z(p)) / (4 x) dp for l in {2,4,6,8,10}, x in {1/8,1/2,1}.
  E2 boundary terms vanish exactly (limit p -> 0 and p -> 1).
  E3 independent I_F = int_0^1 (t0 + t1 + t2) p^(-1/2) (1-p^2)^(-1/4) dp (mpmath tanh-sinh, split at sign changes)
     and target K_eff >= I_F / (4 sqrt pi) / (1 - 1/(4 nu_min^2)).
  E4 x_crit and the x0 = 1/8 margin recomputed from the auditor's own K; monotone in l (decreasing).
  E5 mutation: dropping the Bernstein factor 1/4 (i.e. 4 sqrt(pi) -> sqrt(pi)) or using nu^(3/2) must break E4.
"""
import hashlib
import json
import subprocess
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

from pathlib import Path
GATE = json.loads(Path("design_gate.json").read_text())
COMMIT = GATE["target"]["commit"]
RES_PATH = "exploratory/wave25_XA1_rtail_unconditional/results/rtail_unconditional_results.json"
CONT_PATH = "exploratory/wave25_XA1_rtail_unconditional/results/continuum_28p0034_to_30.json"
RUNGS = ["28.0034", "28.01", "28.1", "29", "30"]


def git_show(path):
    return subprocess.run(["git", "show", f"{COMMIT}:{path}"], check=True, capture_output=True).stdout


def target_T2():
    raw = git_show(RES_PATH)
    assert hashlib.sha256(raw).hexdigest() == GATE["target"]["files_sha256"][RES_PATH], "target pin mismatch"
    res = json.loads(raw)["ladder_rungs"]
    cont = json.loads(git_show(CONT_PATH))["endpoint_28p0034_details"]
    return {r: (cont if r == "28.0034" else res[r])["T2"] for r in RUNGS}


p, x = sp.symbols("p x", positive=True)


def phi_expr(c1):
    c1 = sp.Rational(c1)
    return (1 - p) ** 3 * (c1 * p + (2100 - 51 * c1) / 8 * p**2 + 63 * (c1 - 60) / 8 * p**3)


def mu2(c1):
    c1 = Fr(c1)
    j = 2
    return Fr(15 * (j - 1)) * ((c1 - 84) * j - 84) / (2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) * (2 * j + 5) * (2 * j + 7))


def T_expr(P):
    q = 1 - x * p**2
    Pp = sp.diff(P, p)
    return sp.diff(p * Pp, p) + 2 * x * p * (2 * P + p * Pp) / q + 4 * x**2 * p**3 * P / q**2


def e1_e2(c1="28.01"):
    ph = phi_expr(c1)
    P = sp.cancel(ph / p)
    T = T_expr(P)
    rows = []
    for l in (2, 4, 6, 8, 10):
        for xv in (sp.Rational(1, 8), sp.Rational(1, 2), sp.Integer(1)):
            z = 1 - 2 * xv * p**2
            lhs = sp.integrate(sp.cancel(ph * sp.legendre(l, z) / (1 - xv * p**2)), (p, 0, 1)) if xv != 1 else \
                sp.integrate(sp.cancel(ph * sp.legendre(l, z) / ((1 - p) * (1 + p))), (p, 0, 1))
            integrand = sp.cancel(T.subs(x, xv) * sp.legendre(l, z) / (4 * xv))
            rhs = -sp.integrate(integrand, (p, 0, 1)) / (l * (l + 1))
            rows.append({"l": l, "x": str(xv), "exact_equal": sp.simplify(lhs - rhs) == 0})
    # E2: boundary term B(p) = (1-z^2)(G dP_l/dz - dG/dz P_l) at both ends, symbolic l via generic P_l values
    q = 1 - x * p**2
    G = P / (4 * x * q)
    one_minus_z2 = 4 * x * p**2 * q
    dGdz = sp.diff(G, p) / (-4 * x * p)
    b0 = sp.limit(one_minus_z2 * G, p, 0), sp.limit(one_minus_z2 * dGdz, p, 0)
    b1 = sp.simplify((one_minus_z2 * G).subs(p, 1)), sp.simplify((one_minus_z2 * dGdz).subs(p, 1))
    return {"rows": rows, "all_exact": all(r["exact_equal"] for r in rows),
            "boundary_p0": [str(v) for v in b0], "boundary_p1": [str(v) for v in b1],
            "boundary_zero": all(v == 0 for v in b0 + b1)}


def e3_e4(tc, bern_den=4, nu_pow=2.5):
    mp.mp.dps = 30
    out = {}
    for c1s in RUNGS:
        ph = phi_expr(c1s)
        P = sp.cancel(ph / p)
        Pp = sp.diff(P, p)
        t0 = sp.diff(p * Pp, p)
        A = sp.cancel(P / (1 - p))
        B = sp.cancel(Pp / (1 - p))
        C = sp.cancel(P / (1 - p) ** 2)
        f0 = sp.lambdify(p, t0, "mpmath")
        fA, fB, fC = (sp.lambdify(p, e, "mpmath") for e in (A, B, C))

        def integrand(t):
            maj = abs(f0(t)) + 2 * t * (2 * abs(fA(t)) + t * abs(fB(t))) / (1 + t) + 4 * t**3 * abs(fC(t)) / (1 + t) ** 2
            return maj / (mp.sqrt(t) * ((1 - t) * (1 + t)) ** mp.mpf("0.25"))
        cuts = sorted({0.0, 1.0} | {float(r) for e in (t0, A, B, C) for r in sp.Poly(e, p).real_roots() if 0 < float(r) < 1})
        IF = mp.quad(integrand, [mp.mpf(c) for c in cuts])
        nu = mp.mpf(202) + mp.mpf("0.5")
        K = IF / (bern_den * mp.sqrt(mp.pi)) / (1 - 1 / (4 * nu**2))
        m2 = abs(mp.mpf(mu2(c1s).numerator) / mu2(c1s).denominator)
        def xc(n):  # root of m2 x^2 = K / (n^nu_pow x^(5/4))
            return (K / (m2 * n**nu_pow)) ** (1 / mp.mpf("3.25"))
        x0 = mp.mpf(1) / 8
        margin = m2 * x0**2 - K / (nu**nu_pow * x0 ** mp.mpf("1.25"))
        t = tc[c1s]
        out[c1s] = {"I_F_auditor": float(IF), "K_eff_auditor": float(K), "K_eff_target": t["ig1_K_ibp_ub"],
                    "target_K_is_upper": bool(t["ig1_K_ibp_ub"] >= float(K) * (1 - 1e-12)),
                    "K_rel_slack": float((t["ig1_K_ibp_ub"] - K) / K),
                    "x_crit_auditor_l202": float(xc(nu)), "x_crit_target": t["ig1_x_crit_at_ell_min"],
                    "x_crit_monotone_decreasing": bool(xc(nu) > xc(nu + 2) > xc(nu + 100) > xc(nu + 10000)),
                    "margin_x0_auditor": float(margin), "margin_x0_target": t["ig1_min_margin_on_x0_to_1"],
                    "certified_by_auditor_K": bool(margin > 0 and xc(nu) < x0)}
    return out


def main():
    tc = target_T2()
    res = {"target_commit": COMMIT, "label": "P6 independent 1-IBP re-derivation"}
    res["E1_E2"] = e1_e2()
    print("E1/E2", res["E1_E2"]["all_exact"], res["E1_E2"]["boundary_zero"], flush=True)
    res["E3_E4"] = e3_e4(tc)
    res["E5_mutation_no_quarter"] = {k: v["certified_by_auditor_K"] for k, v in e3_e4(tc, bern_den=1).items()}
    res["E5_mutation_nu_3_halves"] = {k: v["certified_by_auditor_K"] for k, v in e3_e4(tc, nu_pow=1.5).items()}
    res["summary"] = {
        "E1_pass": res["E1_E2"]["all_exact"],
        "E2_pass": res["E1_E2"]["boundary_zero"],
        "E3_pass": all(v["target_K_is_upper"] for v in res["E3_E4"].values()),
        "E4_pass": all(v["certified_by_auditor_K"] and v["x_crit_monotone_decreasing"] for v in res["E3_E4"].values()),
        "E5_mutations_break": (not all(res["E5_mutation_no_quarter"].values())) and
                              (not all(res["E5_mutation_nu_3_halves"].values())),
    }
    with open("p6_ibp_results.json", "w") as fh:
        json.dump(res, fh, indent=2, allow_nan=False)
    print(json.dumps(res["summary"]))
    print(json.dumps(res["E3_E4"], indent=1))
    print(json.dumps({"no_quarter": res["E5_mutation_no_quarter"], "nu15": res["E5_mutation_nu_3_halves"]}))


if __name__ == "__main__":
    main()
