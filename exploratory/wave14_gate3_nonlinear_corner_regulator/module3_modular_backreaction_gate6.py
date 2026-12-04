#!/usr/bin/env python3
"""Wave 14 Gate 3, Module 3: de Sitter causal-diamond modular backreaction, handed to Gate 6.

The brief asks Gate 3 to compare the regulated de Sitter diamond's modular backreaction with an
evolving w(z) and feed it to Gate 6, keeping Paper I's and Paper II's regulators apart. This module
uses only Paper II objects (Module 1's corner statistics and crossed-product shift, Module 2's
causal-diamond projector). It fits no data and quotes no survey numbers.

  A. Mean level. The horizon first law -dE = T dS (T = H/2 pi, S = A/4G, A = 4 pi/H^2) gives
     dH/dt = -4 pi G (rho + p) and H^2 = 8 pi G rho/3 + C: the Friedmann equation with Lambda an
     integration constant. The diamond area obeys A/A_Lambda = 1 - Omega_m(a). This is Lambda-CDM.
  B. Fluctuation level. Module 1's calibrated monopole variance Var(delta A) = Gamma G A, with
     Gamma = 12.85, gives delta A/A = sqrt(Gamma/4 pi) l_P H, about 1e-61 today.
  C. Monotone trace. If the dark sector is separately conserved and its effective de Sitter entropy
     S_DE = 3/(8 G^2 rho_DE) relaxes monotonically toward the maximal-entropy state (the
     crossed-product maximum of Module 1), then dS_DE/dt = 9 H (1 + w)/(8 G^2 rho_DE) >= 0 forces
     w >= -1 at every z. With energy exchange only the total null-energy bound dH/dt <= 0 survives.
  D. Reducibility warnings. Exchange Q = beta H rho_DE (Wave 11 Model C) and the running vacuum
     rho_vac = rho_0 + nu (rho_tot - rho_tot,0) both give power-law backgrounds: constant-w CDM,
     and Lambda plus a constant-w fluid. A relaxation with a fixed rate Gamma_r (not proportional to
     H) gives d ln(rho_DE - rho_inf)/dN = -Gamma_r/H(N), which is not constant, so it does not
     reduce. Its w(z) >= -1 is realised by a canonical scalar (c_s^2 = 1) with phi-dot^2 = (1 + w) rho.
  E. Gate 6 handoff JSON: what Gate 3 derives, what it does not, and the falsification rule.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import gate3_common as gc  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

OUT_JSON = PKG_DIR / "module3_results.json"
HANDOFF_JSON = PKG_DIR / "gate6_handoff.json"
M1_JSON = PKG_DIR / "module1_results.json"
M2_JSON = PKG_DIR / "module2_results.json"

# CODATA 2018 exact / recommended SI values (no survey data)
C_LIGHT = 299792458.0
HBAR = 1.054571817e-34
G_N = 6.67430e-11
MPC_M = 3.0856775814913673e22
H0_ILLUSTRATIVE_KM_S_MPC = (67.0, 70.0, 73.0)   # bracket for an order of magnitude only; not a fit


# ----------------------------------------------------------------------------------------------
# A. Mean level: horizon first law -> Friedmann (Lambda-CDM degenerate)
# ----------------------------------------------------------------------------------------------
def section_first_law() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    t = sp.symbols("t", real=True)
    G = sp.symbols("G", positive=True)
    H = sp.Function("H")(t)
    rho = sp.Function("rho")(t)
    p = sp.Function("p")(t)
    rA = 1 / H
    A = 4 * sp.pi * rA ** 2
    S = A / (4 * G)
    T = 1 / (2 * sp.pi * rA)
    # energy flux through the apparent horizon in dt: -dE/dt = A (rho + p) H rA
    flux = A * (rho + p) * H * rA
    first_law = sp.Eq(flux, T * sp.diff(S, t))
    Hdot = sp.solve(first_law, sp.diff(H, t))[0]
    ray = sp.simplify(Hdot + 4 * sp.pi * G * (rho + p))
    # with continuity d rho/dt = -3 H (rho + p): d/dt [H^2 - 8 pi G rho/3] = 0
    friedmann_dot = sp.simplify((2 * H * Hdot - sp.Rational(8, 3) * sp.pi * G * (-3 * H * (rho + p))))
    # diamond area ratio for flat matter + Lambda
    a, Om0 = sp.symbols("a Omega_m0", positive=True)
    H2 = Om0 * a ** -3 + (1 - Om0)              # units H0 = 1
    Om_a = Om0 * a ** -3 / H2
    A_ratio = (1 / H2) / (1 / (1 - Om0))       # A/A_Lambda = H_Lambda^2/H^2
    area_identity = sp.simplify(A_ratio - (1 - Om_a))
    # numeric sanity at a few epochs
    vals = []
    for om, av in ((0.3, 1.0), (0.3, 0.5), (0.3, 0.1), (0.25, 0.7)):
        r = float(A_ratio.subs({Om0: om, a: av}))
        vals.append({"Omega_m0": om, "a": av, "A_over_A_Lambda": r, "one_minus_Omega_m_a": float((1 - Om_a).subs({Om0: om, a: av}))})
    ck.flag("first_law_gives_raychaudhuri", ray == 0, f"dH/dt + 4 pi G (rho + p) = {ray}")
    ck.flag("friedmann_constant_of_motion", friedmann_dot == 0, "H^2 - 8 pi G rho/3 is conserved: Lambda is an integration constant")
    ck.flag("area_ratio_identity", area_identity == 0, "A/A_Lambda = 1 - Omega_m(a)")
    return {"derivation": {"apparent_horizon": "r_A = 1/H (flat), A = 4 pi r_A^2, S = A/4G, T = 1/(2 pi r_A)",
                           "first_law": "-dE = T dS with -dE/dt = A (rho + p) H r_A",
                           "result": "dH/dt = -4 pi G (rho + p); with continuity, H^2 - 8 pi G rho/3 = Lambda/3 (constant)",
                           "Hdot_solution": str(sp.simplify(Hdot))},
            "area_ratio_rows": vals,
            "statement": ("At the mean level the diamond first law is the Friedmann equation with Lambda as an integration "
                          "constant, and the diamond area tracks A/A_Lambda = 1 - Omega_m(a). It produces no w(z) of its "
                          "own: the mean-level backreaction is Lambda-CDM.")}, ck


# ----------------------------------------------------------------------------------------------
# B. Fluctuation level: Module 1's calibrated monopole variance on the cosmological horizon
# ----------------------------------------------------------------------------------------------
def section_fluctuations(m1: Dict[str, Any]) -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    gamma = float(m1["F_derived_gamma_analogue"]["Gamma_inf"])
    l_p = math.sqrt(HBAR * G_N / C_LIGHT ** 3)
    rows = []
    for h0 in H0_ILLUSTRATIVE_KM_S_MPC:
        H_inv_m = h0 * 1000.0 / MPC_M / C_LIGHT        # H0/c in 1/m
        lpH = l_p * H_inv_m
        frac = math.sqrt(gamma / (4.0 * math.pi)) * lpH
        n_modes = 4.0 * math.pi / (H_inv_m ** 2) / (4.0 * l_p ** 2)   # A/4G in Planck units ~ number of horizon cells
        rows.append({"H0_km_s_Mpc": h0, "l_P_H0": lpH, "delta_A_over_A": frac,
                     "delta_rho_over_rho": frac, "delta_w_order": frac,
                     "horizon_entropy_A_over_4G": n_modes})
    ck.le("fluctuation_backreaction_negligible", max(r["delta_A_over_A"] for r in rows), 1e-55)
    ck.ge("fluctuation_backreaction_positive", min(r["delta_A_over_A"] for r in rows), 0.0)
    ck.le("gamma_from_module1", abs(gamma - 12.850962269975126), 1e-9)
    return {"Gamma_from_module1": gamma,
            "relation": ("Var(delta A) = Gamma G A (Module 1 calibration S = A/4G, delta A^(2)/4G = K - <K>); with A = 4 pi/H^2 "
                         "this gives delta A/A = sqrt(Gamma/(4 pi)) l_P H, and delta rho_vac/rho_vac = delta A/A since "
                         "rho_vac ~ 1/A at fixed G."),
            "l_P_m": l_p, "rows": rows,
            "H0_note": "H0 values bracket the order of magnitude only; nothing is fitted",
            "extrapolation_warning": ("Module 1's corner statistics are for Track 1's linearized flat-space TT corner "
                                      "pullback; using them on the cosmological horizon is an extrapolation."),
            "statement": ("The derived fluctuation backreaction is of order l_P H0 ~ 1e-61: unobservable in w(z). Gate 3 "
                          "supplies no observable amplitude for an evolving w(z).")}, ck


# ----------------------------------------------------------------------------------------------
# C. Monotone trace (II_1 relaxation + GSL) -> w >= -1
# ----------------------------------------------------------------------------------------------
def section_monotone(m1: Dict[str, Any]) -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    t = sp.symbols("t", real=True)
    G = sp.symbols("G", positive=True)
    w = sp.symbols("w", real=True)
    Hs = sp.symbols("H", positive=True)
    rho = sp.Function("rho")(t)
    S_DE = 3 / (8 * G ** 2 * rho)                # pi/(G H_DE^2) with H_DE^2 = 8 pi G rho/3
    dS = sp.diff(S_DE, t).subs(sp.diff(rho, t), -3 * Hs * (1 + w) * rho)
    dS = sp.simplify(dS)
    expected = 9 * Hs * (1 + w) / (8 * G ** 2 * rho)
    ck.flag("entropy_rate_formula", sp.simplify(dS - expected) == 0, f"dS_DE/dt = {dS}")
    # interacting case: GSL on the apparent horizon only gives dH/dt <= 0 (total NEC)
    Om, Ode = sp.symbols("Omega_m Omega_DE", positive=True)
    w_min_interacting = sp.solve(sp.Eq(Om + Ode * (1 + w), 0), w)[0]
    # Module 1 crossed-product statement: maximum entropy at the corner vacuum
    g = m1["G_crossed_product_modular_shift"]
    shifts = [r["II1_entropy_change"] for r in g["rows"]]
    max_shift = max(shifts)
    ck.le("crossed_product_vacuum_is_maximum", max_shift, 1e-12)
    # random numeric check of the sign equivalence
    rng = np.random.default_rng(14)
    ok = True
    for _ in range(2000):
        wv, hv, rv, gv = rng.uniform(-2, 0.5), rng.uniform(0.1, 3), rng.uniform(0.1, 3), rng.uniform(0.1, 3)
        val = float(expected.subs({Hs: hv, w: wv, rho: rv, G: gv}))
        ok &= (val >= 0) == (wv >= -1)
    ck.flag("sign_equivalence_sampled", ok, "dS_DE/dt >= 0 iff w >= -1 on 2000 random points")
    return {"S_DE": "S_DE = pi/(G H_DE^2) = 3/(8 G^2 rho_DE)",
            "dS_DE_dt": str(dS),
            "noninteracting_bound": "w(z) >= -1 for all z (and rho_DE decreases monotonically toward rho_inf)",
            "interacting_bound": f"only dH/dt <= 0: w_DE >= {sp.simplify(w_min_interacting)}",
            "crossed_product_input": g.get("relation", ""),
            "crossed_product_max_shift": max_shift,
            "statement": ("Monotone relaxation of the regulated Type II_1 trace toward its maximum (the empty diamond), "
                          "applied to a separately conserved dark sector, forbids w < -1 at any redshift. This is a "
                          "conditional criterion, not a derivation of w(z): phantom behaviour (w < -1 at some z) would "
                          "falsify this branch; with energy exchange only the weaker total bound dH/dt <= 0 survives.")}, ck


# ----------------------------------------------------------------------------------------------
# D. Reducibility warnings and a non-reducible relaxation ansatz
# ----------------------------------------------------------------------------------------------
def section_reducibility() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    N = sp.symbols("N", real=True)                  # e-folds, N = ln a
    beta, w0, nu = sp.symbols("beta w0 nu", real=True)
    # (i) Wave 11 Model C: rho_DE' = -3(1 + w0) rho_DE - beta rho_DE, rho_m' = -3 rho_m + beta rho_DE
    rde = sp.Function("rde")(N)
    rm = sp.Function("rm")(N)
    sol_de = sp.dsolve(sp.Eq(rde.diff(N), -(3 * (1 + w0) + beta) * rde)).rhs
    sol_m = sp.dsolve(sp.Eq(rm.diff(N), -3 * rm + beta * sol_de)).rhs
    weff = sp.simplify(-1 - sp.diff(sp.log(sol_de), N) / 3)
    excess = sp.simplify(sol_m - sol_m.subs(beta, 0))
    ck.flag("model_c_constant_w", sp.simplify(sp.diff(weff, N)) == 0, f"w_eff = {weff}")
    # (ii) running vacuum: rho_vac = c + nu rho_tot, total conserved, rho_tot' = -3 rho_m = -3((1 - nu) rho_tot - c)
    rt = sp.Function("rt")(N)
    cc = sp.symbols("c", real=True)
    sol_rt = sp.dsolve(sp.Eq(rt.diff(N), -3 * ((1 - nu) * rt - cc))).rhs
    expo = sp.simplify(sp.diff(sp.log(sp.diff(sol_rt, N)), N))
    ck.flag("running_vacuum_power_law", sp.simplify(expo + 3 * (1 - nu)) == 0,
            f"rho_tot = const + K a^(-3(1 - nu)); d ln(rho_tot')/dN = {expo}")
    # (iii) fixed-rate relaxation: drho_DE/dt = -Gr (rho_DE - rho_inf); integrate in N
    rows = []
    Om0 = 0.3
    for eps in (0.02, 0.05, 0.10):
        for gr in (1.0, 3.0):
            rho_inf = (1.0 - Om0) * (1.0 - eps)     # units 3 H0^2/(8 pi G); rho_DE(0) = 1 - Om0
            H_inf = math.sqrt(rho_inf)
            Gr = gr * H_inf

            def rhs(n: float, y: np.ndarray) -> np.ndarray:
                H = math.sqrt(Om0 * math.exp(-3.0 * n) + y[0])
                return np.array([-(Gr / H) * (y[0] - rho_inf)])

            n_end = -math.log(1.0 + 1100.0)
            sol = solve_ivp(rhs, (0.0, n_end), [1.0 - Om0], rtol=1e-11, atol=1e-14, dense_output=True)
            z = np.concatenate([np.linspace(0.0, 3.0, 61), np.geomspace(3.2, 1100.0, 40)])
            n = -np.log1p(z)
            rde_v = sol.sol(n)[0]
            Hv = np.sqrt(Om0 * np.exp(-3.0 * n) + rde_v)
            wv = -1.0 + (Gr / (3.0 * Hv)) * (rde_v - rho_inf) / rde_v
            slope = -(Gr / Hv)                       # d ln(rho_DE - rho_inf)/dN
            wa = float((wv[1] - wv[0]) / (z[1] - z[0]))  # CPL wa = dw/dz at z = 0
            rows.append({"epsilon": eps, "Gamma_r_over_H_inf": gr, "w0": float(wv[0]), "wa_local": wa,
                         "w_min": float(np.min(wv)), "w_max": float(np.max(wv)), "z_at_w_max": float(z[int(np.argmax(wv))]),
                         "w_at_z1100": float(wv[-1]), "Omega_DE_at_z1100": float(rde_v[-1] / Hv[-1] ** 2),
                         "slope_spread": float(np.max(slope) / np.min(slope)),
                         "z_sample": [float(v) for v in z], "w_sample": [float(v) for v in wv]})
    ck.ge("relaxation_w_ge_minus_one", min(r["w_min"] for r in rows), -1.0 - 1e-12)
    ck.le("relaxation_not_power_law", max(r["slope_spread"] for r in rows), 0.5)
    ck.le("relaxation_early_DE_negligible", max(r["Omega_DE_at_z1100"] for r in rows), 1e-7)
    ck.ge("relaxation_freezing_quadrant_wa_ge_0", min(r["wa_local"] for r in rows), 0.0)
    # quintessence realisation: phi-dot^2 = (1 + w) rho >= 0, V = (1 - w) rho/2 >= 0, c_s^2 = 1
    q_ok = all((1.0 + r["w_min"]) >= -1e-12 and (1.0 - r["w_max"]) > 0 for r in rows)
    ck.flag("canonical_scalar_realisation", q_ok, "phi-dot^2 = (1 + w) rho_DE >= 0 and V = (1 - w) rho_DE/2 > 0")
    return {"model_c": {"rho_DE": str(sol_de), "rho_m": str(sol_m), "w_eff": str(weff), "matter_excess": str(excess),
                        "statement": "Q = beta H rho_DE: rho_DE and the matter excess share one power law, so the background is constant-w CDM"},
            "running_vacuum": {"rho_tot": str(sol_rt), "d_ln_rho_tot_prime_dN": str(expo),
                               "statement": "rho_vac = c + nu rho_tot (conserved total): Lambda plus a constant-w (w = -nu) fluid"},
            "fixed_rate_relaxation": {"equation": "d rho_DE/dt = -Gamma_r (rho_DE - rho_inf), Gamma_r constant (not proportional to H)",
                                      "w_of_z": "w = -1 + Gamma_r (rho_DE - rho_inf)/(3 H rho_DE)",
                                      "non_reducibility": "d ln(rho_DE - rho_inf)/dN = -Gamma_r/H(N) varies with z, so no constant-w power law",
                                      "parameters": ("epsilon = (rho_DE0 - rho_inf)/rho_DE0 and Gamma_r/H_inf are NOT derived here; "
                                                     "the values below are illustrative, Omega_m0 = 0.3"),
                                      "rows": rows},
            "statement": ("Exchange proportional to H and running vacua proportional to H^2 reduce to power-law backgrounds "
                          "(Wave 11's failure mode). A relaxation at a fixed rate does not reduce, keeps w >= -1, has a "
                          "canonical scalar realisation with c_s^2 = 1, and sits in the freezing quadrant (w0 >= -1, "
                          "wa >= 0 at z = 0). Its amplitude and rate are free parameters, not Gate 3 outputs.")}, ck


# ----------------------------------------------------------------------------------------------
# E. Driver and Gate 6 handoff
# ----------------------------------------------------------------------------------------------
def run_module3(write_outputs: bool = True) -> Dict[str, Any]:
    t0 = time.time()
    m1 = gc.load_json_strict(M1_JSON)
    m2 = gc.load_json_strict(M2_JSON)
    fl, c1 = section_first_law()
    fx, c2 = section_fluctuations(m1)
    mo, c3 = section_monotone(m1)
    rd, c4 = section_reducibility()
    checks = c1.rows + c2.rows + c3.rows + c4.rows
    sdp = m2["C_R8_positivity_system"]
    handoff = {
        "from": "Wave 14 Gate 3 (Paper II nonlinear corner and causal-diamond regulator)",
        "to": "Wave 14 Gate 6 (evolving w(z) dark energy)",
        "regulator": {"paper": "Paper II", "name": "causal-diamond impact-parameter projector b = 2J/m <= b_D",
                      "b_D_star_bracket_inverse_gap_units": sdp["b_D_star_bracket"],
                      "paper1_regulator_used": False,
                      "note": "Paper I's nonlinear regulator is not used and is not equated with this one (AGENTS.md)."},
        "derived": {
            "mean_level": "Friedmann with Lambda as integration constant; A/A_Lambda = 1 - Omega_m(a) (Lambda-CDM)",
            "fluctuation_amplitude_delta_w": fx["rows"][1]["delta_w_order"],
            "fluctuation_relation": "delta w ~ delta A/A = sqrt(Gamma/(4 pi)) l_P H, Gamma = %.4f" % fx["Gamma_from_module1"],
        },
        "falsification_rule": {
            "noninteracting_dark_sector": "w(z) >= -1 at every z; any phantom epoch (w < -1) falsifies the monotone II_1 relaxation branch",
            "interacting_dark_sector": "only dH/dt <= 0 (total NEC); an epoch with dH/dt > 0 falsifies the GSL version",
        },
        "candidate_for_gate6": {
            "form": "d rho_DE/dt = -Gamma_r (rho_DE - rho_inf), Gamma_r constant; w = -1 + Gamma_r (rho_DE - rho_inf)/(3 H rho_DE)",
            "status": "ansatz consistent with the monotone-trace rule; amplitude epsilon and rate Gamma_r/H_inf are free (not derived)",
            "stability": "canonical scalar realisation, c_s^2 = 1, no ghost (w >= -1)",
            "not_reducible": "d ln(rho_DE - rho_inf)/dN = -Gamma_r/H(N) is not constant",
            "quadrant": "freezing: w0 >= -1 and wa >= 0 at z = 0",
            "illustrative_rows": [{k: r[k] for k in ("epsilon", "Gamma_r_over_H_inf", "w0", "wa_local", "w_max", "z_at_w_max")}
                                  for r in rd["fixed_rate_relaxation"]["rows"]],
        },
        "reducibility_warnings": [rd["model_c"]["statement"], rd["running_vacuum"]["statement"]],
        "data_used": "none (no likelihood, no survey numbers)",
    }
    out = {"module": "wave14_gate3_module3_modular_backreaction_gate6", "base_commit": gc.BASE_COMMIT,
           "A_mean_first_law": fl, "B_fluctuation_backreaction": fx, "C_monotone_trace_bound": mo,
           "D_reducibility_and_relaxation": rd, "gate6_handoff": handoff,
           "checks": checks, "n_checks": len(checks), "all_checks_pass": all(r["pass"] for r in checks),
           "failed_checks": [r["name"] for r in checks if not r["pass"]], "runtime_seconds": time.time() - t0,
           "scope_note": ("Horizon thermodynamics of a flat FRW apparent horizon, Module 1's flat-space corner statistics "
                          "extrapolated to the cosmological horizon, and a conditional monotone-trace argument. No data "
                          "are used; Gate 6 owns every likelihood statement.")}
    if write_outputs:
        gc.save_json_strict(OUT_JSON, out)
        gc.save_json_strict(HANDOFF_JSON, handoff)
        gc.record_decision(
            "module3", "Hand Gate 6 a falsification rule (w >= -1) instead of a fitted w(z)",
            "The mean diamond first law is Lambda-CDM and the derived fluctuation amplitude is ~1e-61",
            "module3_results.json; gate6_handoff.json",
            "mean level Lambda-CDM; delta w ~ %.1e; monotone trace gives w >= -1 (non-interacting); fixed-rate relaxation "
            "ansatz non-reducible with free amplitude; all checks pass = %s" % (fx["rows"][1]["delta_w_order"], out["all_checks_pass"]))
    return out


if __name__ == "__main__":
    res = run_module3()
    print("module3 checks:", res["n_checks"], "all pass:", res["all_checks_pass"], "failed:", res["failed_checks"])
    print("delta w ~", res["B_fluctuation_backreaction"]["rows"][1]["delta_w_order"])
    for r in res["D_reducibility_and_relaxation"]["fixed_rate_relaxation"]["rows"]:
        print({k: r[k] for k in ("epsilon", "Gamma_r_over_H_inf", "w0", "wa_local", "w_max", "z_at_w_max", "slope_spread", "Omega_DE_at_z1100")})
    print("runtime: %.1f s" % res["runtime_seconds"])
