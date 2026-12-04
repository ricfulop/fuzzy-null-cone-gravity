"""Regenerate the authored JSON results against the frozen design."""
import argparse
from importlib.metadata import version
import time

from checks import fixed_family_traces, perturbative_matter_screen, scalar_yukawa_support
from fermions import target, transcribed_equal
from inputs import BASIS, NAMES, PHASES, ROOT, read_gate, write_json
from lattice import charge_tests
from partition import coefficient_integral, scan, theta_curved, theta_evaluator, NORMALIZATION
from representations import analyse
from theta_replay import cusp_replay

PRINTED_COEFFICIENTS = {
    (-4, 12): 10240, (0,-16): 2, (0,0): 296, (0,16): 183168,
    (8,-8): -32, (8,8): -45568, (12,12): -20480,
    (16,-16): 24, (16,0): 3552, (16,16): 2198016,
}
DESIGN_COMMIT = "af87cb7a8210716a199eacca15636dc258f7e5ee"
BRIEF_SHA = "1df366589ec984884de8c559a99c16beaa459ca32e9bc138052fff43e4b5762a"


def check_modularity(model):
    gate = read_gate()
    assert gate["basis"] == {n: sorted(b) for n, b in zip(NAMES, BASIS)}
    assert gate["ggso_row_strings"] == dict(zip(NAMES, PHASES))
    assert transcribed_equal()
    return {"basis_and_generator_errors": model.validate_input(),
            "extended_ST_errors": model.validate_extension(), "extended_S_unordered_pairs": model.size*(model.size-1)//2,
            "extended_T_rows": model.size, "fourfold_overlap_tests": 495}


def spectrum_results(model):
    cert = check_modularity(model)
    if cert["basis_and_generator_errors"] or cert["extended_ST_errors"]:
        raise ValueError(cert)
    spec = analyse(model)
    spec["modularity"] = cert
    spec["independent_family_weight_traces"] = fixed_family_traces(model)
    assert sum(p[0] for p in spec["independent_family_weight_traces"].values()) == spec["net_left_families"]
    assert sum(p[1] for p in spec["independent_family_weight_traces"].values()) == spec["net_right_families"]
    return spec


def vacuum_results(model, spec):
    coefs, cuts = scan(model)
    signed = spec["NF_minus_NB"]
    assert coefs[0,0] == -signed
    low = {k: n for k, n in coefs.items() if max(k) <= 16}
    assert low == PRINTED_COEFFICIENTS
    theta = []
    # The curved cell has no exponential growth with y and needs only
    # double precision. The cusp replay handles the growing proto-graviton.
    for curved_order, order, ymax in ((24, 24, 4.5), (40, 32, 5)):
        curved = theta_curved(model, curved_order)
        cusp = cusp_replay(model, -signed, order, ymax)
        theta.append({"order": order, "ymax": ymax, "curved": curved, "cusp": cusp, "raw": cusp+curved})
    raw = cuts[-1]["raw"]
    numerical_allowance = 2e-7
    assert all(abs(row["raw"]-raw) < numerical_allowance for row in theta)
    normal = raw*NORMALIZATION
    printed = read_gate()["compared_printed_values"]["Lambda_over_M4"]
    modular_sample = []
    fn = theta_evaluator(model)
    for tau in (complex(.19,1.11), complex(-.24,.87), complex(.37,1.01)):
        base = fn(tau.real,tau.imag)
        inversion = -1/tau
        modular_sample.append({"x":tau.real, "y":tau.imag,
                               "T_relative_error": float(abs(fn(tau.real+1,tau.imag)-base)/abs(base)),
                               "S_relative_error": float(abs(fn(inversion.real,inversion.imag)*abs(tau)**2-base)/abs(base))})
    assert max(max(row["T_relative_error"],row["S_relative_error"]) for row in modular_sample) < 1e-10
    low_cut = coefficient_integral(low)["raw"]
    return {"q_exponent_denominator": 16, "q_coefficients_through_each_exponent_1": [[*k,n] for k,n in sorted(low.items())],
            "massless_NB_minus_NF": -signed, "printed_coefficients_match": True,
            "normalization": "-1/(2(2pi)^4) times the raw integral, arXiv:2408.03928 Eq. (5.1)",
            "raw_integral": raw, "raw_integral_numerical_allowance": numerical_allowance,
            "Lambda_over_M4": normal, "Lambda_over_M4_numerical_allowance": -NORMALIZATION*numerical_allowance,
            "printed_Lambda_over_M4": printed, "rounding_comparison": "FAIL", "difference": normal-printed,
            "printed_series_only_Lambda_over_M4": low_cut*NORMALIZATION, "coefficient_integrations": cuts,
            "independent_theta_integrations": theta, "modular_covariance_sampling": modular_sample,
            "integration_note": "Integrate real part on half the cell times two. In the cusp Fourier average at fixed y precedes the improper y integral.",
            "dilaton": {"genus_one_Einstein_potential": "Lambda_1 exp(4 phi_4)",
                        "direction_of_decreasing_potential": "increasing phi_4, toward stronger coupling",
                        "status": "KILL in the torus-truncated origin patch; corrected potential OPEN",
                        "genus_two_positive_coefficient_needed_if_gs_at_most_0.1": 2*abs(normal)/.03,
                        "matter_screens": perturbative_matter_screen(spec)},
            "dependency_versions": {p:version(p) for p in ("numpy","scipy","mpmath","sympy")}}


def handoff(spec, vac, breaking):
    return {
        "track": "23B",
        "design_commit": DESIGN_COMMIT,
        "brief_sha256": BRIEF_SHA,
        "recommendation": "KILL marked first Table 14 row as three-family candidate; retain as non-SUSY control",
        "core_link": 3,
        "verdicts": {"task_0": "PASS", "modular_consistency": "PASS", "tree_tachyons": "PASS",
                     "C2": "FAIL", "printed_vacuum_energy_match": vac["rounding_comparison"],
                     "C1": "KILL in the one-loop origin patch; corrected potential OPEN",
                     "C4_tier_A": "OPEN", "C4_tier_B": "OPEN", "computed_yukawa_rank": "OPEN"},
        "spectrum": {"sectors": spec["sector_count"], "massless_sectors": spec["massless_sectors"],
                     "families": [spec["net_left_families"],spec["net_right_families"]],
                     "massless_NF_minus_NB": spec["NF_minus_NB"],
                     "tachyons_surviving": sum(row["survivors"] for row in spec["preprojection_tachyons"]),
                     "standard_geometric_moduli": spec["moduli"]["geometric_survivors"],
                     "additional_current_products": spec["moduli"]["additional_commuting_current_products"]},
        "vacuum_energy": {k:vac[k] for k in ("Lambda_over_M4", "Lambda_over_M4_numerical_allowance", "printed_Lambda_over_M4")},
        "breaking": {"candidate_smith_factors": breaking["candidate_vev_lattice_smith"],
                     "remaining_Cartan_rank": breaking["remaining_cartan_rank"],
                     "operators_passing_charge_test": sorted(breaking["dimension_six_charge_witnesses"]),
                     "dynamics": "OPEN"},
        "next_computation": {"description": "Independent charge-refined b_i character projection and neutral marginal-operator replay before selecting a replacement model.",
                             "local_cpu_core_hours_cap": .1, "remote_usd": 0},
        "deliverables": ["report.md", "design_gate.json", "spectrum.json", "vacuum_energy.json",
                         "breaking.json", "decisions.tsv", "Track23B.lean", "reproduce.py"],
        "open_limits": ["Genus-two and background-shifted dilaton potential and scalar Hessian",
                        "Physical SM Higgs branch, scalar masses and one light doublet pair",
                        "String selection rules and amplitudes for Yukawas and baryon violation",
                        "Thresholds and two-loop unification"],
    }


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true", help="overwrite the four generated result JSON files")
    args = cli.parse_args()
    start_cpu = time.process_time()
    model = target()
    spec = spectrum_results(model)
    vac = vacuum_results(model, spec)
    breaking = charge_tests(model, spec)
    breaking["scalar_yukawa_necessary_support"] = scalar_yukawa_support(spec)
    result = handoff(spec,vac,breaking)
    files = {"spectrum.json":spec, "vacuum_energy.json":vac, "breaking.json":breaking, "wave24_handoff.json":result}
    if args.write:
        for name, data in files.items():
            write_json(ROOT/name, data)
    else:
        import json
        for name, data in files.items():
            old = json.loads((ROOT/name).read_text())
            if json.loads(json.dumps(data, allow_nan=False)) != old:
                raise SystemExit(f"{name} differs from replay on this platform")
    print(f"one process used {time.process_time()-start_cpu:.3f} CPU seconds")
    print(f"families {spec['net_left_families']}; Lambda/M^4 {vac['Lambda_over_M4']:.12f}")


if __name__ == "__main__":
    main()
