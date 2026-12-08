"""Declared threshold EFT controls, group traces, and the live UV interface."""
import hashlib
import importlib.util
import itertools
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar, root

from sm import (LOOP, MP, PAIRS, PI, RTOL, SMG, SM_B, TIGHT, integrate,
                sm_rhs, summarize)
from verdict import DESIGN

BASE_WEIGHT = 292
ANNIHILATION_ANCHOR = Q("3.92231443625155e17")
VERTEX_WEIGHT = 12
SM_ADJOINT = np.array([0., 2., 3.])
VL = {"Q": (3, 2, Q(1, 6)), "U": (3, 1, Q(2, 3)), "D": (3, 1, Q(-1, 3)),
      "L": (1, 2, Q(-1, 2)), "E": (1, 1, Q(-1)), "triplet0": (3, 1, Q(0))}
A_BENCH = (1e7, .04, .05)
REPO = next((p for p in Path(__file__).resolve().parents if (p/".git").exists()), None)
GATE_DIR = "exploratory/wave43_w26_1r2_uv_gate_patch"
FERM_DIR = "exploratory/wave45_fermionscat_sm48_chiral_w261r2"


def c_w(weight):
    return str(Q(weight, 120))


def species(weight):
    return float(ANNIHILATION_ANCHOR)*math.sqrt(BASE_WEIGHT/weight)


def species_cap(mu, weight, added_weight):
    cap = (ANNIHILATION_ANCHOR/Q(str(mu)))**2 * BASE_WEIGHT
    return max(-1, math.ceil((cap-weight)/added_weight)-1)


def portal_rhs(t, x, shift=None):
    """Two-loop SM core, one-loop real singlet and degenerate seesaw terms."""
    h, s, p, yn = x[6:]
    g1, g2, _ = x[:3]
    tr = (x[3:6]**2) @ [3, 3, 1]
    yd2 = yn*yn
    flow = sm_rhs(t, x[:7], shift)
    flow[3:6] += x[3:6] * np.array([3, 3, 1.5])*yd2/LOOP
    flow[6] += (2*p*p + 12*(h*yd2-yd2**2))/LOOP
    ds = (18*s*s+8*p*p)/LOOP
    dp = p*(8*p+12*h+6*s+2*(tr+3*yd2)-.9*g1*g1-4.5*g2*g2)/LOOP
    dn = yn*(4.5*yd2-1.5*x[5]**2+tr-.45*g1*g1-2.25*g2*g2)/LOOP
    return np.r_[flow, ds, dp, dn]


def portal_flow(base, ms, self_quartic, delta, mn=None, rtol=RTOL):
    portal = math.sqrt(self_quartic*delta)
    state = np.r_[base.sol(math.log(ms)), self_quartic, portal, 0.]
    below = float(state[6])
    state[6] += delta
    first = integrate(portal_rhs, ms, mn or MP, state, rtol, stop=True)
    stages = [(first, portal_rhs)]
    yn = 0.0
    if mn and first.status == 0:
        yn = math.sqrt(2*mn*5e-11)/246.22
        nxt = first.y[:, -1].copy()
        nxt[-1] = yn
        stages.append((integrate(portal_rhs, mn, MP, nxt, rtol, stop=True), portal_rhs))
    summaries = [summarize(sol, rhs) for sol, rhs in stages]
    grid = np.exp(np.linspace(base.t[0], math.log(ms), 128))
    min_below = float(np.min(base.sol(np.log(grid))[6]))
    above = min(row["quartic_min"] for row in summaries)
    end = summaries[-1]
    # p>0 and s>0 follow from the multiplicative p flow and ds/dt>0.
    return stages[-1][0], {
        "M_S_GeV": ms, "M_N_GeV": mn, "y_nu_threshold": yn,
        "lambda_HS": portal, "lambda_S": self_quartic, "delta_lambda": delta,
        "lambda_below_threshold": below, "lambda_above_threshold": below+delta,
        "lambda_min_below": min_below, "lambda_min_above": above,
        "stable_running_quartic": bool(min(min_below, above)>0 and end["perturbative_to_MP"]),
        "lambda_H_MP": end["quartic_at_endpoint"] if end["perturbative_to_MP"] else None,
        "perturbative_to_MP": end["perturbative_to_MP"],
        "quartic_zeroes_GeV": [q for row in summaries for q in row["quartic_zeroes_GeV"]],
    }


def architecture_a(base, sigma_flows):
    scan = [portal_flow(base, ms, s, delta, mn)[1]
            for ms, s, delta, mn in itertools.product(
                [1e7, 1e8, 1e9, 1e10, 1e11], [.02, .04, .10],
                [.01, .025, .05], [None, 1e10, 1e12, 1e14])]
    scalar_sol, scalar = portal_flow(base, *A_BENCH, rtol=TIGHT)
    seesaw_sol, seesaw = portal_flow(base, *A_BENCH, 1e12, rtol=TIGHT)
    tgrid = np.linspace(seesaw_sol.t[0], seesaw_sol.t[-1], 121)
    nearest = gauge_gaps(seesaw_sol.sol(tgrid)[:3])
    return scalar_sol, {"scalar_only": scalar, "majorana_sensitivity": seesaw,
        "top_mass_stress_scalar_only": {str(k): portal_flow(v, *A_BENCH)[1]
                                       for k, v in sigma_flows.items()},
        "F_a_GeV": 1e12, "physical_axion_mass_eV_benchmark": 5.7e-6,
        "Majorana_Delta_L_mod3": 2, "Majorana_Delta_B_minus_L": -2,
        "proton_dim6_forbidden_when_native_triality_unbroken": True,
        "standard_thermal_leptogenesis_from_this_equal_real_yukawa_texture": False,
        "seesaw_yukawa_range_for_0p05eV": [math.sqrt(2*m*5e-11)/246.22 for m in (1e10, 1e14)],
        "seesaw_yukawa_control_is_flavor_degenerate": True,
        "mass_window_stress": scan, "sample_stable_count": sum(r["stable_running_quartic"] for r in scan),
        "cW_steps_dressed_spectator_only": [[173, c_w(284)], [A_BENCH[0], c_w(285)],
             [1e12, c_w(294)]],
        "cW_UV_minimal_dof": c_w(294), "species_GeV_minimal_dof": species(294),
        "gauge_inverse_alpha_at_SMG": (4*PI/seesaw_sol.sol(math.log(SMG))[:3]**2).tolist(),
        "largest_pair_gap_min_above_benchmark_MN_grid": float(min(nearest))}


def group_shifts(casimir, dynkin, adjoint, spin):
    """Two-loop pure-gauge matter contributions; indices include spectator dimension."""
    if spin == "Weyl":
        one, diag, mixed = 2/3, 10/3, 2
    elif spin == "real":
        one, diag, mixed = 1/6, 1/3, 2
    else:
        raise ValueError(spin)
    return one*dynkin, np.diag(diag*adjoint*dynkin)+mixed*np.outer(dynkin, casimir)


def vl_shift(name, count=1):
    color, weak, hyper = VL[name]
    casimir = np.array([float(Q(3, 5)*hyper**2), .75*(weak==2), (4/3)*(color==3)])
    dynkin = np.array([casimir[0]*color*weak, color*.5*(weak==2), weak*.5*(color==3)])
    db, db2 = group_shifts(casimir, 2*count*dynkin, SM_ADJOINT, "Weyl")
    return db, db2, 2*count*dynkin


def ps_gauge():
    """PS gauge orders (4, 2L, 2R), using a real 10_H and complex 126_H."""
    adj = np.array([4., 2., 2.])
    one = -11/3*adj
    two = np.diag(-34/3*adj**2)
    spectrum = [
        ("Weyl", 3, [15/8, 3/4, 0], [1, 2, 0]),
        ("Weyl", 3, [15/8, 0, 3/4], [1, 0, 2]),
        ("real", 1, [0, 3/4, 3/4], [0, 1, 1]),
        ("real", 2, [4, 3/4, 3/4], [16, 15, 15]),
        ("real", 2, [9/2, 0, 2], [9, 0, 20]),
    ]
    for spin, count, casimir, dynkin in spectrum:
        db, db2 = group_shifts(np.array(casimir), count*np.array(dynkin), adj, spin)
        one += db
        two += db2
    return one, two


def architecture_b(base):
    one, two = ps_gauge()

    def run_ps(log_mi, log_mu):
        a1, a2, a3 = 4*PI/base.sol(log_mi)[:3]**2
        inv = [a3, a2, (5*a1-2*a3)/3]
        return solve_ivp(lambda _t, x: -one/(2*PI)-two@(1/x)/(8*PI**2),
                         (log_mi, log_mu), inv, method="DOP853", rtol=TIGHT, atol=TIGHT/100,
                         max_step=.5, dense_output=True)

    def residual(log_scales):
        a4, al, ar = run_ps(*log_scales).y[:, -1]
        return np.array([a4-al, a4-ar])

    fixed = root(residual, np.log([6.6e10, 7.5e15]), tol=1e-10)
    mi, mu = np.exp(fixed.x)
    err = float(max(abs(residual(fixed.x))))
    if err > 1e-7:
        raise RuntimeError(fixed.message)
    a_inv = float(run_ps(*fixed.x).y[0, -1])
    ps_weight = 184+3*48+12*21
    alpha = 1/a_inv
    so10_weight = 210+2*126+10+3*48+12*45
    # Explicit illustrative X-boson benchmark, independent of the actual GUT matching.
    mass_floor = 1e16*(2.4*(alpha/.04)**2)**.25
    tau_if_equal = 1e34*(.04/alpha)**2*(mu/1e16)**4
    return {
        "one_loop_b_4_L_R": one.tolist(), "two_loop_gauge_B_4_L_R": two.tolist(),
        "M_PS_GeV": float(mi), "M_GUT_gauge_only_GeV": float(mu),
        "alpha_GUT": alpha, "max_inverse_alpha_residual": err,
        "lambda_H_below_M_PS": float(base.sol(fixed.x[0])[6]),
        "lambda_H_at_MP": None, "actual_proton_lifetime_years": None,
        "benchmark_M_X_floor_GeV": mass_floor, "benchmark_tau_if_M_X_equals_M_GUT_years": tau_if_equal,
        "within_threshold_window": bool(1e10 <= mi <= 1e14 and mi < mu),
        "cW_below_GUT_ps_only": c_w(ps_weight), "species_GeV_ps_only": species(ps_weight),
        "M_GUT_below_ps_only_species_ceiling": bool(mu<species(ps_weight)),
        "published_2HDM_threshold_M_PS_GeV": 6.6e10,
        "published_2HDM_threshold_M_GUT_GeV": 7.5e15,
        "degenerate_SO10_partonic_cW": c_w(so10_weight),
        "degenerate_SO10_partonic_species_GeV": species(so10_weight),
        "M_GUT_below_degenerate_SO10_species_ceiling": bool(mu<species(so10_weight)),
    }


def gauge_gaps(gauge):
    inv = 4*PI/gauge**2
    return np.max(inv, axis=0)-np.min(inv, axis=0)


def architecture_c(base):
    summary = {}
    for name, rep in VL.items():
        if name == "triplet0":
            continue
        shift = vl_shift(name)

        def rhs(t, x):
            return sm_rhs(t, x, shift)

        def run_at(logmass):
            return integrate(rhs, math.exp(logmass), MP, base.sol(logmass), stop=True)

        candidates = []
        min_lambda = []
        def closest(sol):
            grid = np.linspace(sol.t[0], sol.t[-1], 121)
            gap = gauge_gaps(sol.sol(grid)[:3])
            j = int(np.argmin(gap))
            lo, hi = grid[max(0, j-1)], grid[min(len(grid)-1, j+1)]
            fn = lambda t: float(gauge_gaps(sol.sol(t)[:3]))
            opt = minimize_scalar(fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
            return min([(fn(opt.x), opt.x), (fn(lo), lo), (fn(hi), hi)])
        masses = np.linspace(4, 13, 19)*math.log(10)
        for t in masses:
            sol = run_at(t)
            gap, scale = closest(sol)
            candidates.append((gap, t, scale))
            a = summarize(sol, rhs)
            min_lambda.append(min(float(base.sol(t)[6]), a["quartic_min"]))
        closest_index = min(range(len(candidates)), key=lambda i: candidates[i])
        lo, hi = masses[max(0, closest_index-1)], masses[min(len(masses)-1, closest_index+1)]
        opt = minimize_scalar(lambda t: closest(run_at(t))[0], bounds=(lo, hi), method="bounded",
                              options={"xatol": 1e-8})
        gapt, scalet = closest(run_at(opt.x))
        gap, thr, scale = min(candidates[closest_index], (gapt, opt.x, scalet))
        unification = None
        if gap < 1e-4:
            def differences(x):
                sol = run_at(x[0])
                inv = 4*PI/sol.sol(x[1])[:3]**2
                return inv[0]-inv[1], inv[0]-inv[2]
            fit = root(differences, [thr, scale], tol=1e-10)
            fit_err = float(max(abs(np.asarray(differences(fit.x)))))
            if (math.log(1e4) <= fit.x[0] <= math.log(1e13)
                    and fit.x[0] < fit.x[1] <= math.log(MP) and fit_err < 1e-7):
                sol = run_at(fit.x[0])
                stat = summarize(sol, rhs)
                unification = {"threshold_GeV": math.exp(fit.x[0]),
                               "unification_scale_GeV": math.exp(fit.x[1]),
                               "alpha_unified": float(sol.sol(fit.x[1])[0]**2/(4*PI)),
                               "inverse_alpha_residual": fit_err,
                               "quartic_at_unification": float(sol.sol(fit.x[1])[6]),
                               "quartic_min": stat["quartic_min"],
                               "perturbative_to_MP": stat["perturbative_to_MP"]}
        best_index = int(np.argmax(min_lambda))
        best_stability_sol = run_at(masses[best_index])
        best_stability_gap, _ = closest(best_stability_sol)
        weight = BASE_WEIGHT + 6*rep[0]*rep[1]
        summary[name] = {
            "best_scan_stability_threshold_GeV": math.exp(masses[best_index]),
            "best_scan_stability_min_inverse_alpha_gap": best_stability_gap,
            "unification_root": unification,
            "closest_threshold_GeV": math.exp(thr), "closest_scale_GeV": math.exp(scale),
            "closest_inverse_alpha_spread": gap, "best_scan_quartic_min": max(min_lambda),
            "fixed_grid_stable_cases": sum(v>0 for v in min_lambda),
            "scan_thresholds_GeV": [math.exp(ts) for ts in masses],
            "scan_minimum_quartic": min_lambda,
            "closest_threshold_RG_summary": summarize(run_at(thr), rhs),
            "cW_UV": c_w(weight), "species_GeV": species(weight),
        }
    ratio = math.exp(-2*PI/(11*.05))
    summary["dark_SU3"] = {
        "reference_GeV": 1e8, "alpha_dark_at_reference": .05,
        "formal_one_loop_confinement_GeV": 1e8*ratio,
        "visible_running_unchanged": True, "cW_partonic": c_w(388),
        "species_GeV_partonic": species(388), "relic_abundance": None,
    }
    return summary


def d_budget(base):
    scalar_only, _ = portal_flow(base, *A_BENCH, rtol=TIGHT)
    ms, s, delta = A_BENCH
    initial = np.r_[base.sol(math.log(ms)), s, math.sqrt(s*delta), 0.]
    initial[6] += delta
    rows = []
    ctx.prec = 200
    for mu in DESIGN["numerics"]["D_thresholds_GeV"]:
        max_trip = min(10, species_cap(mu, 293, 18))
        stable_color, two_loop_af, bare_stable_color = [], [], []
        if max_trip >= 0:
            for n in range(max_trip+1):
                shift = vl_shift("triplet0", n)
                visible = lambda t, y: sm_rhs(t, y, shift)
                dressed = lambda t, y: portal_rhs(t, y, shift)
                bare = integrate(visible, mu, MP, base.sol(math.log(mu)), stop=True)
                bare_s = summarize(bare, visible)
                bare_af = all(visible(t, bare.sol(t))[2] < 0
                              for t in np.linspace(bare.t[0], bare.t[-1], 161))
                if (bare_af and bare_s["perturbative_to_MP"]
                        and min(bare_s["quartic_min"], base.sol(math.log(mu))[6])>0):
                    bare_stable_color.append(n)
                at_threshold = (base if mu < ms else scalar_only).sol(math.log(mu))
                if mu < ms:
                    early = integrate(visible, mu, ms, at_threshold, stop=True)
                    prior_min = min(float(at_threshold[6]), summarize(early, visible)["quartic_min"])
                    state = np.r_[early.y[:, -1], initial[7:]]
                    state[6] += delta
                else:
                    prior_min = min(float(base.sol(math.log(ms))[6]),
                                    float(scalar_only.sol(math.log(mu))[6]))
                    state = at_threshold
                sol = integrate(dressed, max(mu, ms), MP, state, stop=True)
                stat = summarize(sol, dressed)
                start_sec = early if mu < ms else sol
                rhs_sec = visible if mu < ms else dressed
                flows = [(start_sec, rhs_sec), (sol, dressed)]
                max_b3 = max(float(rhs(t, trajectory.sol(t))[2]) for trajectory, rhs in flows
                             for t in np.linspace(trajectory.t[0], trajectory.t[-1], 161))
                if max_b3 < 0:
                    two_loop_af.append(n)
                    if stat["perturbative_to_MP"] and min(stat["quartic_min"], prior_min)>0:
                        stable_color.append(n)
        ns = species_cap(mu, 293, 1)
        cap = (ANNIHILATION_ANCHOR/Q(str(mu)))**2*BASE_WEIGHT
        # Cross-check immediate neighbors with 200-bit Arb independently of the integer floor.
        arb_cap = arb(str(cap.numerator))/arb(str(cap.denominator))
        assert arb(293+ns) < arb_cap <= arb(294+ns)
        rows.append({"threshold_GeV": mu, "triplet_cap_one_loop_AF_plus_species": max_trip,
                     "triplet_two_loop_AF_sampled_values": two_loop_af,
                     "triplet_joint_stable_portal_control_values": stable_color,
                     "triplet_joint_stable_bare_SM_values": bare_stable_color,
                     "neutral_scalar_cap_species_and_portal_control": ns,
                     "neutral_scalar_joint_bare_SM_cap": None,
                     "cW_at_neutral_cap": c_w(293+ns),
                     "neutral_cap_exact_weight_upper_exclusive": str(cap)})
    return rows


def gate_controls():
    if REPO is None:
        raise RuntimeError("Place the lane in the pinned repository for the live gate replay")
    gd = REPO/GATE_DIR
    acceptance = json.loads((REPO/"artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json").read_text())
    spec = importlib.util.spec_from_file_location("wave43_live_gate", gd/"uv_eft_gate.py")
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds(gd)
    assert acceptance["status"] == "ACCEPTED" and acceptance["accepted_verdict"] == "PATCH_VERIFIED"
    assert bounds["sha256"] == acceptance["bounds_sha256"]
    w45 = json.loads((REPO/FERM_DIR/"results/p3_live_w261r2_scoring.json").read_text())
    common = {"M_s": str(SMG), "M_KK": str(SMG), "M_P_GeV": str(MP),
              "units": "dimensionless_M", "m_IR_over_M": "1/1000000"}
    reports = {}
    for model, extraction in w45["extractions"].items():
        c = extraction["extracted_exact_decimal_20d"]
        params = {k: c[k] for k in ["g_2","f_2","g_3","beta","c_R2","c_hpsi","c_R2F2","c_4psi"]}
        reports[model] = {}
        for mode, c_hh in [("strict", "0"), ("R4_matched", c["g0_R4"])]:
            payload = {**common, **params, "c_hh": c_hh}
            result = gate.evaluate_uv_vacuum(payload, bounds=bounds)
            reports[model][mode] = {"status": result["status"], "admissible": result["admissible"],
                                    "params": payload, "min_coupled_margin": result.get("min_coupled_margin")}
    missing = gate.evaluate_uv_vacuum(common, bounds=bounds)
    return {"controls_inherited_not_matched_to_A_D": reports,
            "unmatched_architectures": {name: {"matching_supplied": False,
                 "gate_status_for_scale_only_request": missing["status"],
                 "validation_errors": missing["validation_errors"]} for name in "ABCD"},
            "bounds_sha256": bounds["sha256"],
            "gate_source_sha256": hashlib.sha256((gd/"uv_eft_gate.py").read_bytes()).hexdigest()}
