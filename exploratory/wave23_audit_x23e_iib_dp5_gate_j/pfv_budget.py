"""Flux-budget estimate for a Model I perturbatively flat vacuum (PFV) under the covering cap.

Exact facts used: for a PFV, p = N^-1 K with N = kappa(M), Q = -M.K = -kappa(M, M, p), and the leading
slope r1 = q1.p. Under K -> lambda K, (p, r1, Q) all scale by lambda; under M -> mu M, p and r1 scale by
1/mu and Q by mu. So rho = r1/Q is a property of the flux direction, largest for primitive M.

Estimate (labelled, not a no-go): transfer the best published rho to Model I, r1 <= rho_max * Q_cap,
and compare with the slope the AdS branch needs for a moderate string-frame volume (control_audit).
"""
from fractions import Fraction
from math import log, pi

from solver_audit import KAP, N_MOD, pfv, solve

COVERING_CAP = 40          # published hidden sector (quotient 20)
COVERING_CAP_BPRIME = 36   # D-flat alternative B' = D5/2 (23E J08; replayed in report)
H21_MINUS = 45


def _pfv_generic(M, K, q):
    N = [[sum(KAP(a, b, c) * M[c] for c in range(N_MOD)) for b in range(N_MOD)] for a in range(N_MOD)]
    p = solve(N, K)
    return sum(Fraction(x) * y for x, y in zip(q, p)), -sum(Fraction(x) * y for x, y in zip(M, K)), \
        sum(Fraction(x) * y for x, y in zip(K, p))


def scaling_check():
    M, K, q = (0, 2, 4, 11, -8), (8, -15, 11, -2, 13), (0, -2, 1, 0, 1)
    r, Q, kp = _pfv_generic(M, K, q)
    r2, Q2, kp2 = _pfv_generic(M, tuple(2 * k for k in K), q)
    r3, Q3, kp3 = _pfv_generic(tuple(2 * m for m in M), K, q)
    return {"rho": str(r / Q), "K_doubled_rho": str(r2 / Q2), "M_doubled_rho": str(r3 / Q3),
            "K_scaling_invariant": r2 / Q2 == r / Q, "M_scaling_quarter": r3 / Q3 == r / Q / 4,
            "pfv_preserved": kp == kp2 == kp3 == 0}


def comparators():
    main, alt = pfv("main"), pfv("alternative")
    rows = {
        "2107.09064_main": {"r1": main["leading_actions"][0], "Q_covering": int(main["minus_M_dot_K_covering"]),
                            "provenance": "exact from printed kappa, M, K (Lean controlMain)"},
        "2107.09064_alternative": {"r1": alt["leading_actions"][0], "Q_covering": int(alt["minus_M_dot_K_covering"]),
                                   "provenance": "exact; paper prints -M.K/2 = 83/2, vectors give 85/2"},
        "1912.10047": {"r1": "3/10", "Q_covering": -((-16) * 3 + 50 * (-4)),
                       "provenance": "Q from printed M=(-16,50), K=(3,-4); r1 = smaller racetrack exponent as printed"},
        "2201.10581_eq_3_3": {"r1": "19/60", "Q_covering": -(39 * (-20) + (-10) * 19),
                              "provenance": "Q from printed F=(39,-10), H=(-20,19); r1 as printed"},
    }
    for row in rows.values():
        row["rho"] = float(Fraction(row["r1"]) / row["Q_covering"])
    return rows


def budget(control):
    comp = comparators()
    rho_max = max(r["rho"] for r in comp.values())
    out = {"comparators": comp, "rho_max": rho_max, "scaling": scaling_check()}
    for label, cap in (("cap40", COVERING_CAP), ("cap36_Bprime", COVERING_CAP_BPRIME)):
        r1 = rho_max * cap
        out[label] = {"r1_max": r1,
                      "log10_W0_unit_amplitude": {str(g): -2 * pi * r1 / (g * log(10)) for g in (0.1, 0.2, 0.3)}}
    needed = {}
    for chi_key in ("chi_hat_56", "chi_96"):
        for conv in ("dressed", "bare"):
            for g, r1 in control["ads"][chi_key]["required_r1_V_string_100"][conv].items():
                needed[f"{chi_key}_{conv}_gs{g}"] = r1
    within = {k: v for k, v in needed.items() if float(k.split("_gs")[1]) <= 0.3}
    least = min(within.values())
    window = [24 * 0.1 * log(10) / (2 * pi), 36 * 0.1 * log(10) / (2 * pi)]   # brief's -24..-36 at g_s = 0.1
    out["required"] = {"r1_for_V_string_100": needed, "min_r1_gs_le_0p3": least,
                       "r1_for_brief_window_gs_0p1": window,
                       "rho_needed_factor_over_best": {"most_favourable": least / (COVERING_CAP * rho_max),
                                                       "brief_window_low": window[0] / (COVERING_CAP * rho_max),
                                                       "brief_window_high": window[1] / (COVERING_CAP * rho_max)},
                       "decades_short_at_gs_0p1": [out["cap40"]["log10_W0_unit_amplitude"]["0.1"] + 24,
                                                   out["cap40"]["log10_W0_unit_amplitude"]["0.1"] + 36]}
    out["context"] = {"denef_douglas_L_over_K": 20 / (2 * H21_MINUS + 2),
                      "tadpole_conjecture_n_over_3": {"complex_46": 46 / 3, "real_92": 92 / 3},
                      "quotient_cap": 20}
    out["verdict"] = ("OPEN (no certified infeasibility); comparator estimate disfavours the needed slope "
                      "by a factor >= %.1f in rho" % out["required"]["rho_needed_factor_over_best"]["most_favourable"])
    return out
