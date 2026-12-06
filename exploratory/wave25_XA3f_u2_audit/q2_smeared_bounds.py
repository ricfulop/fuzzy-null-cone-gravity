"""X-A3f-U2 Q2: independent re-derivation of the two smeared upper bounds of quasar c47d25b6 (U2).

Zero target imports. The target's results JSON and report are read through `git show` with a sha check
against the frozen design_gate.json, only to compare numbers.

Own route:
  * moments I_n = int_0^{1/2} p^{2n+1} (1-2p)^4 dp from the Beta function, cross-checked by sympy integration;
  * c1-free coefficients (a0, a1) by solving the 2x2 moment system;
  * the exact IR-cut smeared B_2 graviton side L(eps) = int_eps^{1/2} (1-2p)^4 / p dp (sympy, exact);
  * the bound c_eff M_P^2 M^6 <= L(eps) / (alpha M1) from smearing B_2 - alpha M^4 B_4 with t = -p^2 M^2;
  * which EFT coefficients the "upper bound" actually constrains (c1, c2 leakage);
  * the Wigner-d and geometric-remainder constants of the target's tail bound.
Run: uv run --isolated --no-project --with sympy --with mpmath python q2_smeared_bounds.py
"""
import hashlib
import json
import subprocess
from fractions import Fraction as Fr
from math import comb, factorial
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_text())


def git_show(rel):
    tgt = GATE["target"]
    blob = subprocess.run(["git", "show", f"{tgt['commit']}:{tgt['path']}/{rel}"], check=True,
                          capture_output=True).stdout
    assert hashlib.sha256(blob).hexdigest() == tgt["files_sha256"][rel], f"target pin mismatch {rel}"
    return blob


def I(n):
    """int_0^{1/2} p^{2n+1}(1-2p)^4 dp = 2^{-(2n+2)} B(2n+2, 5)."""
    return Fr(factorial(2 * n + 1) * factorial(4), factorial(2 * n + 6) * 2 ** (2 * n + 2))


def L_exact(e):
    return sp.log(1 / (2 * e)) - sp.Rational(25, 12) + 8 * e - 12 * e**2 + sp.Rational(32, 3) * e**3 - 4 * e**4


def main():
    out = {"target_commit": GATE["target"]["commit"], "probe": "Q2"}
    p, e, uu = sp.symbols("p epsilon u", positive=True)
    phi = (1 - 2 * p) ** 4

    # 1. moments
    mom = {n: I(n) for n in range(6)}
    out["moments_beta_eq_sympy_n0_5"] = all(
        sp.Rational(mom[n].numerator, mom[n].denominator) == sp.integrate(p ** (2 * n + 1) * phi, (p, 0, sp.Rational(1, 2)))
        for n in range(6))
    M1, M3, M5, M7 = mom[0], mom[1], mom[2], mom[3]
    out["M1_M3_M5_M7"] = [str(M1), str(M3), str(M5), str(M7)]
    out["moments_match_target"] = (M1, M3, M5) == (Fr(1, 120), Fr(1, 4480), Fr(1, 80640))

    # 2. c1-free psi_4 = phi (a0 + a1 p^2): a0 M1 + a1 M3 = M1, a0 M3 + a1 M5 = 0
    det = M1 * M5 - M3 * M3
    a0, a1 = M1 * M5 / det, -M1 * M3 / det
    out["a0_a1"] = [str(a0), str(a1)]
    out["a0_a1_match_target"] = (a0, a1) == (Fr(56, 29), Fr(-1008, 29))
    out["orthogonality_exact"] = (a0 * M1 + a1 * M3 == M1) and (a0 * M3 + a1 * M5 == 0)

    # 3. IR-cut smeared B2 graviton side
    Lsym = sp.simplify(sp.integrate(phi / p, (p, e, sp.Rational(1, 2))))
    out["L_eps_closed_form"] = str(sp.expand(Lsym))
    out["L_eps_equals_log_minus_25_12_plus_poly"] = sp.simplify(sp.expand_log(Lsym - L_exact(e), force=True)) == 0
    out["H4_25_12_exact"] = sp.integrate(((1 - uu) ** 4 - 1) / uu, (uu, 0, 1)) == -sp.Rational(25, 12)
    # dropped polynomial is positive on (0, 1/2): 8e - 12e^2 + 32/3 e^3 - 4e^4 = L_exact - (log - 25/12)
    drop = 8 * e - 12 * e**2 + sp.Rational(32, 3) * e**3 - 4 * e**4
    out["dropped_poly_positive_on_0_half"] = bool(
        all(drop.subs(e, sp.Rational(k, 1000)) > 0 for k in range(1, 500))
        and sp.Poly(sp.diff(drop, e), e).count_roots(0, sp.Rational(1, 2)) == 0)  # monotone, drop(0)=0

    # 4. bound: smear B2 - alpha M^4 B4 against phi (B2 side) and psi (B4 side), t = -p^2 M^2, M = 1.
    #    low side B2 graviton: int p phi * (-2/(MP^2 t)) = (2/MP^2) L ;  B4 EFT: 2 c0 + 2 c1 t + 2 c2 t^2.
    c0, c1, c2, MP = sp.symbols("c0 c1 c2 M_P")
    t = -p**2
    pref = {}
    eff = {}
    for name, alpha, A0, A1 in (("pure_positive", Fr(7, 10), Fr(1), Fr(0)), ("ortho_c1_free", Fr(3, 10), a0, a1)):
        R = lambda f: sp.Rational(f.numerator, f.denominator)
        psi = phi * (R(A0) + R(A1) * p**2)
        b4 = sp.expand(sp.integrate(p * psi * (2 * c0 + 2 * c1 * t + 2 * c2 * t**2), (p, 0, sp.Rational(1, 2))))
        # positivity of the heavy side gives  alpha * b4 <= (2/MP^2) L  =>  (b4/(2 M1)) MP^2 <= L/(alpha M1)
        ceff = sp.expand(b4 / (2 * R(M1)))
        eff[name] = str(ceff)
        pref[name] = str(Fr(1) / (alpha * M1))
    out["upper_bound_prefactor_1_over_alpha_M1"] = pref
    out["prefactors_match_target_1200_7_and_400"] = pref == {"pure_positive": "1200/7", "ortho_c1_free": "400"}
    out["bounded_combination_M_eq_1"] = eff
    out["pure_bounds_c0_minus_3_112_c1_plus_c2_672"] = sp.simplify(
        sp.sympify(eff["pure_positive"]) - (c0 - sp.Rational(3, 112) * c1 + sp.Rational(1, 672) * c2)) == 0
    out["ortho_bounds_c0_minus_19_15312_c2"] = sp.simplify(
        sp.sympify(eff["ortho_c1_free"]) - (c0 - sp.Rational(19, 15312) * c2)) == 0
    out["mutation_alpha_4_10_prefactor"] = str(Fr(1) / (Fr(4, 10) * M1))

    # 5. target table vs exact L(eps); printed report formula (log - 25/12 only) vs exact
    res = json.loads(git_show("results/u2_dispersive_bounds.json"))
    rep = git_show("report.md").decode()
    table = res["bessel_large_j_and_m_ir"]["m_ir_sensitivity_table"]
    mp.mp.dps = 40
    rows, ok = [], True
    for row in table:
        ee = mp.mpf(row["m_ir_over_M"])
        Lx = mp.log(1 / (2 * ee)) - mp.mpf(25) / 12 + 8 * ee - 12 * ee**2 + mp.mpf(32) / 3 * ee**3 - 4 * ee**4
        Lp = mp.log(1 / (2 * ee)) - mp.mpf(25) / 12
        up, uo = mp.mpf(1200) / 7 * Lx, 400 * Lx
        r = {"eps": row["m_ir_over_M"], "ub_pure_exact": mp.nstr(up, 12), "ub_ortho_exact": mp.nstr(uo, 12),
             "ub_pure_printed_formula": mp.nstr(mp.mpf(1200) / 7 * Lp, 12),
             "printed_formula_shortfall_rel": float((Lx - Lp) / Lx),
             "target_rel_err_pure": float(abs(up - row["ub_pure_positive_alpha_7_10"]) / up),
             "target_rel_err_ortho": float(abs(uo - row["ub_ortho_c1_free_alpha_3_10"]) / uo)}
        ok &= r["target_rel_err_pure"] < 1e-14 and r["target_rel_err_ortho"] < 1e-14
        rows.append(r)
    out["ir_table_rows"] = rows
    out["target_table_uses_exact_L_eps"] = bool(ok)
    out["report_prints_1892.41_and_4415.62"] = ("1892.41" in rep) and ("4415.62" in rep)
    out["report_formula_omits_eps_terms"] = "ln(M/(2 m_IR)) - 25/12)" in rep and "8 eps" not in rep
    out["H0_over_me"] = mp.nstr(mp.mpf("1.43692352e-42") / mp.mpf("0.51099895e-3"), 8)

    # 6. tail-bound constants
    out["wigner_bound_beta3_lt_16_10"] = Fr(4, 3) ** 3 < Fr(16, 10) ** 2   # (4/3)^{3/2} < 1.6
    out["wigner_bound_beta5_lt_21_10"] = Fr(4, 3) ** 5 < Fr(21, 10) ** 2   # (4/3)^{5/2} < 2.1

    def jac(k, beta, z):
        """P_k^{(0,beta)}(z) by the standard DLMF 18.9.2 three-term recurrence (the explicit sum cancels badly)."""
        if k == 0:
            return mp.mpf(1)
        a = 0
        p0, p1 = mp.mpf(1), (a - beta) / mp.mpf(2) + (a + beta + 2) * z / 2
        for n in range(2, k + 1):
            s = 2 * n + a + beta
            p0, p1 = p1, ((s - 1) * (s * (s - 2) * z + a * a - beta * beta) * p1
                          - 2 * (n + a - 1) * (n + beta - 1) * s * p0) / (2 * n * (n + a + beta) * (s - 2))
        return p1
    # cross-check the recurrence against the exact explicit sum at small k (exact rationals)
    def jac_exact(k, beta, z):
        return sum(Fr((-1) ** j * comb(k, j) * comb(k + beta + j, j)) * ((1 - z) / 2) ** j for j in range(k + 1))

    mp.mp.dps = 40
    out["jacobi_recurrence_eq_explicit_sum_k_le_12"] = all(
        abs(jac(k, beta, mp.mpf(z.numerator) / z.denominator)
            - mp.mpf(jac_exact(k, beta, z).numerator) / jac_exact(k, beta, z).denominator) < mp.mpf("1e-30")
        for k in range(13) for beta in (3, 5) for z in (Fr(1, 2), Fr(3, 5), Fr(9, 10)))
    mp.mp.dps = 60
    worst = {}
    for beta in (3, 5):
        w = mp.mpf(0)
        for k in list(range(0, 61)) + [100, 150, 200]:
            for i in range(0, 401):
                z = mp.mpf(1) / 2 + mp.mpf(i) / 800
                w = max(w, abs(jac(k, beta, z)) * ((1 + z) / 2) ** (mp.mpf(beta) / 2))
        worst[f"beta_{beta}"] = mp.nstr(w, 15)
    out["max_abs_d_function_z_in_half_1_grid"] = worst  # |d^j_{mm}| = |P_k^{(0,2m)}(z)| ((1+z)/2)^m <= 1
    out["wigner_d_le_1_on_grid"] = all(mp.mpf(v) <= 1 + mp.mpf("1e-40") for v in worst.values())
    # (2-u)/(1-u) is increasing on [0, 1/4], max 7/3 <= 8/3 used by the target (loose but valid)
    out["remainder_factor_max_7_3_le_8_3"] = (2 - Fr(1, 4)) / (1 - Fr(1, 4)) == Fr(7, 3)
    tails, tok = {}, True
    cert = res["continuum_finite_spin_certification"]
    for name, alpha, A0, A1 in (("pure_positive_alpha_7_10", Fr(7, 10), Fr(1), Fr(0)),
                                ("ortho_c1_free_alpha_3_10", Fr(3, 10), a0, a1)):
        for beta, P in ((3, Fr(16, 10)), (5, Fr(21, 10))):
            tb = alpha * Fr(8, 3) / 4**17 * P * (abs(A0) + abs(A1) / 4) * M1
            tails[f"{name}_beta{beta}"] = float(tb)
            tok &= abs(float(tb) - cert[name]["per_beta"][f"beta_{beta}"]["tail_ub"]) <= 1e-15 * float(tb)
    out["tail_ub_N16"] = tails
    out["tail_ub_matches_target"] = bool(tok)
    out["min_iv_lb_target"] = {k: cert[k]["min_iv_lb"] for k in ("pure_positive_alpha_7_10", "ortho_c1_free_alpha_3_10")}

    # 7. INFO: Bessel large-b coefficient = -2 f'(0) for f = (1-2p)^4 -> 16 (docstring says 32)
    out["hankel_large_b_coeff"] = int(-2 * sp.diff(phi, p).subs(p, 0))
    src = git_show("a3f_dispersive_bounds.py").decode()
    out["target_docstring_says_32_over_b3"] = "+32 / b^3" in src
    out["target_hardcodes_5.469e-7_literal"] = 'mp.mpf("5.469e-7")' in src

    out["Q2_pass"] = bool(out["moments_beta_eq_sympy_n0_5"] and out["moments_match_target"] and out["a0_a1_match_target"]
                          and out["orthogonality_exact"] and out["L_eps_equals_log_minus_25_12_plus_poly"]
                          and out["H4_25_12_exact"] and out["prefactors_match_target_1200_7_and_400"]
                          and out["target_table_uses_exact_L_eps"] and out["wigner_bound_beta3_lt_16_10"]
                          and out["wigner_bound_beta5_lt_21_10"] and out["wigner_d_le_1_on_grid"]
                          and out["jacobi_recurrence_eq_explicit_sum_k_le_12"]
                          and out["tail_ub_matches_target"] and out["hankel_large_b_coeff"] == 16)
    (HERE / "q2_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
