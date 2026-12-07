"""Recompute the scorecard from rational formulas and pinned inputs."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from exact import PHI, P, Q, Smearing, arb, bernstein, decimal, diagonal_polynomials
from exact import interval_sign, jacobi, unit_integral
from projections import helicity_audit
from scalar_cone import EPS, series_remainder, sweep, weight_moment
from verdict import DESIGN, classify

HERE = Path(__file__).resolve().parent
ARTIFACT = HERE.parent.parent / "artifacts/wave31-B1-constructive-4d-mps-smatrix-bootstrap-2026-12-06"
FREEZE = "f3b2c35ae4c30d33998b429bf47f25dcc6847e69"
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=HERE)


def provenance():
    frozen = {}
    for name in ("design_gate.json", "verdict.py", "test_gate.py"):
        path = HERE / name
        original = git("show", f"{FREEZE}:exploratory/{HERE.name}/{name}")
        if path.read_bytes() != original:
            raise ValueError(f"Changed frozen predicate: {name}")
        frozen[name] = sha256(original).hexdigest()
    exit_codes = {sha: subprocess.run(["git", "merge-base", "--is-ancestor", sha, "HEAD"],
                                      cwd=HERE, check=False).returncode for sha in QUARANTINE}
    if set(exit_codes.values()) != {1} or git("rev-parse", f"{FREEZE}^").decode().strip() != DESIGN["baseline"]:
        raise ValueError("Quarantine or baseline mismatch")
    return {"baseline": DESIGN["baseline"], "freeze_commit": FREEZE, "frozen_diff_bytes": 0,
            "frozen_sha256": frozen, "quarantine_exit_codes": exit_codes}


def calibration():
    inputs = {}

    def get(folder, filename):
        path = f"exploratory/wave25_{folder}/results/{filename}.json"
        blob = git("show", f"{DESIGN['baseline']}:{path}")
        inputs[path] = sha256(blob).hexdigest()
        return json.loads(blob)

    a5 = get("A5_common_cross_channel_cert", "c3_results")
    a1c = get("A1c_wgc_matrix_cert", "e2_wgc_matrix_allspin")["benchmarks"]
    a2d = get("A2d_hh_flatspace_b4_corridor", "stage_S4_ir_corridor")["functionals"]
    a3g = get("A3g_hpsi_allspin_bmax_corridor", "g2_bmax_corridor")
    corridors = {}
    for scheme, floor in a5["per_mir_scheme"].items():
        hpsi = a3g["schemes"][scheme]
        hd = a2d["F_g4_imp"]["per_mir_scheme"][scheme]
        hh = hd["b_lin_max_int"]
        if hh != Q(floor["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]):
            raise ValueError("Mismatch on graviton raw coordinate")
        if hpsi["b_raw_Mb_max_binding"] != hpsi["b_tilde_max_binding"] - 1:
            raise ValueError("Mismatch on fermion raw coordinate")
        corridors[scheme] = {"A5_binding_btilde": floor["common_bmax_tilde_dimless"],
                             "A5_raw_Mb": floor["common_bmax_Mb_linear_dimless"],
                             "A2d_hh_raw_Mb": hh, "A3g_hpsi_raw_Mb": hpsi["b_raw_Mb_max_binding"],
                             "A2d_g4_bound": hd["eft_bound"],
                             "A2d_g3_bound": a2d["F_g3_imp"]["per_mir_scheme"][scheme]["eft_bound"]}
    return {"input_sha256": inputs, "matching_M_GeV": a5["common_M_primary_GeV"],
            "A5_log_coefficient": a5["common_c1"],
            "A1c_pure_g2_log_coefficient": a1c["pure_g2_sharp"]["c1_eff_exact_rational"],
            "A1c_RN_WGC_log_coefficient": a1c["full_rn_wgc_matrix"]["c1_eff_exact_rational"],
            "corridors": corridors}


def moments_and_positivity():
    narrow = Smearing(Q(1, 1024))
    wide = Smearing(Q(1, 100))
    rows = []
    for spin in range(DESIGN["moment_audit_spins"][0], DESIGN["moment_audit_spins"][1] + 1):
        shared = {}
        for name, poly in diagonal_polynomials(spin, narrow.moment):
            if poly not in shared.values():
                floor, leaves, unclear = interval_sign(bernstein(poly))
                shared["scalar" if name == "scalar" else name] = poly
                certificate = {"floor": decimal(floor), "dyadic_cells": leaves,
                               "unresolved_cells": unclear, "certified": floor > 0}
            else:
                certificate = rows[-1]["channels"]["scalar"]
            if name == "scalar":
                rows.append({"J": spin, "channels": {}})
            rows[-1]["channels"][name] = certificate

    witnesses = {}
    point = Q(1, 2)
    for name, poly in diagonal_polynomials(128, wide.moment):
        if name.startswith("hgamma"):
            exact = poly(point)
            if exact >= 0:
                raise ValueError("Lost widened-regulator counterexample")
            witnesses[name] = {"value": decimal(exact), "exact": str(exact)}
    moments = [unit_integral(PHI * P**k) for k in (0, 2, 4)]
    for rule in (narrow, wide):
        if [rule.moment(k) for k in (0, 2, 4)] != moments:
            raise ValueError("Moment mismatch")
    # Set the coefficient of (1-x) in the heavy u-channel blend to 3/4.
    # Equating (1-alpha)(1-y)+alpha(1-x) to 1-y-x*a fixes a(p).
    alpha = Q(3, 4)
    a_of_p = alpha * (1 - P**2)
    beta = unit_integral(PHI * 4 * a_of_p)
    if beta != 4 * alpha * (moments[0] - moments[1]):
        raise ValueError("Compton residue moment mismatch")
    pole = []
    for eps in (Q(1, 100), Q(1, 1024), Q(1, 10**6), Q(1, 10**10)):
        constant, log_two, log_ir = Smearing(eps).pole()
        pole.append({"mu_over_M": str(eps), "constant": str(constant), "log_2": str(log_two),
                     "log_M_over_mu": str(log_ir),
                     "value": decimal(arb(constant) + arb(log_two)*arb(2).log() +
                                      arb(log_ir)*(1/arb(eps)).log())})

    return {"source_scope": "W26-1R_UNAUDITED_CANDIDATE", "moment_powers": [0, 2, 4],
            "moments": list(map(str, moments)), "beta_squared_multiplier": str(beta),
            "a_of_p_coefficients": list(map(str, a_of_p)),
            "residue_d3_at_J3_x1": str(moments[0]/4 - moments[1]/4),
            "constant_a_d3_at_J3_x1": str(moments[0]/4 - moments[1]),
            "normalized_log_slope": str(23 / beta), "pole_by_epsilon": pole,
            "fixed_t_legendre_J2_cos0": str(jacobi(2, 0)(Q(1, 2))),
            "fixed_t_legendre_J2_cos0_with_positive_midpoint_kernel": str(
                2 * jacobi(2, 0)(Q(1, 2)) / (1 - Q(1, 4))**3),
            "narrow_epsilon": str(narrow.eps), "x_domain": "0 <= x <= 1",
            "continuum_diagonal_certificates": rows, "wide_epsilon": str(wide.eps),
            "counterexample_J": 128, "counterexample_x": str(point),
            "counterexamples": witnesses}


def scalar_score():
    rows = sweep(DESIGN["J_max"], DESIGN["polynomial_degrees"], DESIGN["energy_nodes"])
    # This hypothesis sets the regular part of the smeared matching coefficient to zero.
    poles = []
    epsilons = (EPS, Q(1, 1000), Q(1, 10**6), Q(1, 10**10))
    targets = {}
    for eps in epsilons:
        pole = (1 / arb(eps)).log() - arb(Q(3, 4)) + arb(eps**2 - eps**4/4)
        targets[eps] = 4*pole
        poles.append({"mu_over_Q": str(eps), "Q_over_M": "1/2", "pole": decimal(pole),
                      "M_equal_reduced_Planck_born_matching_target": decimal(4*pole)})

    def grade(target, lo, hi):
        if target > arb(hi):
            return "dual_excluded"
        if target < arb(lo):
            return "primal_bracketed_by_scaling"
        return "unresolved"

    for row in rows:
        lo, hi = Q(row["lower"]), Q(row["upper"])
        row["lower_display"], row["upper_display"] = decimal(lo, 16), decimal(hi, 16)
        row["restricted_born_target"] = grade(targets[EPS], lo, hi)
        spin = row["spin_cap"]
        spin_weight = sum(2*j + 1 for j in range(0, spin + 1, 2))
        universal_factor = 32 * Q(8, 7)**3 * spin_weight
        row["analytic_absolute_cap"] = str(universal_factor * weight_moment(0))
        if row["degree"] != max(DESIGN["polynomial_degrees"]) or row["energy_cells"] != max(DESIGN["energy_nodes"]):
            continue
        row["IR_sensitivity"] = {}
        for eps in epsilons:
            shift = universal_factor * abs(weight_moment(0, eps) - weight_moment(0))
            row["IR_sensitivity"][str(eps)] = {
                "support_shift_error": str(shift),
                "restricted_born_target": grade(targets[eps], max(Q(0), lo-shift), hi+shift),
                "upper_margin_below_Born": decimal(targets[eps] - arb(hi+shift), 16),
            }
    remainders = {str(degree): str(series_remainder(degree) * weight_moment(0))
                  for degree in DESIGN["polynomial_degrees"]}
    return {"description": "continuum scalar B2 support with 0 <= Im a_J <= 1",
            "sharp_eps": str(EPS), "rows": rows, "pole_cutoff_sensitivity": poles,
            "per_spin_uniform_integrand_remainders": remainders,
            "unbounded_J": {"upper": None, "reason": "No summable spin envelope follows from the box bound"},
            "physical_2to2_SDPs": 0, "physical_primal": None, "physical_dual": None}


def scorecard():
    gate = {k: False for name in ("common", "primal", "dual") for k in DESIGN[name]}
    gate.update(no_proxy_spectrum=True, precision_at_least_80_digits_or_rational=True)
    return {"verdict": classify(gate), "L1_OPEN_03": "OPEN", "N6": "UNRESOLVED",
            "provenance": provenance(), "link1_calibration": calibration(),
            "moments_and_positivity": moments_and_positivity(),
            "scalar_relaxation": scalar_score(), "helicity": helicity_audit(),
            "unavailable_physical_bounds": dict.fromkeys(("a_GB", "c_R3", "(Dphi)^4", "M",
                                                        "g2", "g3", "g4", "alpha_R3", "c_Weyl2")),
            "frozen_predicates": gate, "fabricated_proxy_spectrum_used": False,
            "link3_full_pass_claimed": False, "link4_day0_pass_claimed": False,
            "gate5_credit": "OPEN", "cloud_spend_usd": 0, "tracked_cloud_runs": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = json.dumps(scorecard(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    path = ARTIFACT / "scorecard.json"
    if arguments.check:
        if path.read_text() != result:
            raise SystemExit("Scorecard reproduction mismatch")
        print("Scorecard byte-identical")
    else:
        ARTIFACT.mkdir(parents=True, exist_ok=True)
        path.write_text(result)
        print("Wrote scorecard")
