"""Generate the frozen data and criteria once, before any target torus calculation."""
from itertools import combinations
from inputs import BASIS, NAMES, PHASES, ROOT, write_json
from fermions import reachability, transcribed_equal

CHECKS = {
    "modularity": ["PASS for independent order-two generators, supercurrent, all basis A.1 and A.3–A.6 congruences and extended S/T. Positive example: {1,S}.",
                   "FAIL on any exact congruence violation. The reachable control flips C[1,S].",
                   "OPEN if the basis or a needed real-fermion sign convention is unresolved."],
    "massless_spectrum": ["PASS if the complete direct projected weights decompose into gauge representations, with a separate torus count cross-check. Positive fixture: {1,S} with D22 roots and 16+8(946) states of each statistics.",
                          "FAIL for mismatched degrees of freedom or incompatible weight multiplicities.",
                          "OPEN if weight decomposition or independent check is missing."],
    "family_higgs_exotics": ["PASS on exactly three chiral PS families plus an SM-neutral heavy scalar direction, a bidoublet, and zero fractional color-singlet charges. Synthetic fixture: 3 × [(4,2,1)+(̅4,1,2)] plus a conjugate heavy pair and one (1,2,2).",
                             "FAIL for wrong chirality/family count or an unavoidable light exotic, with raw CFT content distinguished from post-breaking C2.",
                             "OPEN for uncomputed breaking, scalar masses, or exotic decoupling."],
    "tachyons": ["PASS for zero survivors after exact enumeration of every matching mass level below zero; positive fixture is {1,S}.",
                 "FAIL if an on-shell state at negative mass squared survives.",
                 "OPEN for any untested level or projector."],
    "geometric_moduli": ["PASS if every one of 36 untwisted geometric products is odd under at least one generator; report all extra current products separately.",
                         "FAIL if a geometric product is invariant.", "OPEN for general charged/twisted flatness without interactions."],
    "one_loop_integral": ["PASS for independent coefficient and theta computations agreeing within 2e-7 in the dimensionless raw integral, with absolute numerical allowance at most 2e-7; match the table within 5e-5 in its rounded normalization separately. Positive fixtures: the exactly integrable constant test and the identically cancelling {1,S} spin sum.",
                          "FAIL agreement/normalization when an interval clears the tolerance; retain the independently computed quantity.",
                          "OPEN if conventions, an infrared regulator or error control remain undetermined."],
    "dilaton": ["KILL the mechanism at the marked origin throughout a weak-coupling patch where the leading derivative is nonzero and corrections are strictly smaller. Synthetic fixture: V=-e^(4 phi) with no corrections.",
                "CONTROLLED for a derived stationary point with positive Hessian and guarded remainder in an overlapping regime. Synthetic fixture V=-e^(4 phi)+10000 e^(6 phi), with no remainder.",
                "OPEN for the corrected potential if no coefficient or derivative bound fixes the competing terms."],
    "breaking_lattice": ["PASS given an explicit primitive charge character lattice, a viable flat or stabilized VEV, complete broken generator rank and identified exact remnants. Synthetic lattice Z² with primitive hypercharge in the first factor and scalar (0,2) leaves U(1) and Z2.",
                         "FAIL scoped to a demonstrated obstruction to the specified Higgs phase.",
                         "OPEN when quotient, dynamics, Stueckelberg rank, or retained-doublet masses are unknown."],
    "yukawa": ["PASS for a computed nonzero three-family 3x3 determinant. Synthetic fixture is the identity matrix.",
               "FAIL rank-three at the tested order for a proven structural rank bound below three.",
               "OPEN when conservation rules only bound support or the family matrices and Higgs mixing lack amplitudes."],
    "proton_tier_A": ["PASS only for exact forbiddance in a viable phase with unified tree couplings and massless hypercharge. Synthetic arithmetic fixture Z2 with all matter odd, both Higgs even, effective hypercharge retained.",
                      "FAIL if the tested phase cannot remove unwanted vectors while keeping the required exact forbiddance.",
                      "OPEN when exact unbroken rules or a viable phase are unknown. Full target PASS is unreachable until an explicit viable phase is derived."],
    "proton_tier_B_and_dimension_six": ["PASS requires the seven erratum-32 conditions and complete matching for relevant scalar and vector exchange. Full target PASS is unreachable in this pre-flight without a stabilized phase and masses.",
                                        "FAIL for an explicit dangerous rate or incompatible frozen requirement.",
                                        "OPEN for allowed operator support without a coefficient, a mass, or lifetime. Gauge leptoquarks and scalar channels require separate treatment."],
}

gate = {
    "source": {"arxiv": "2604.07950v2", "basis": "Eq. (11.5), printed p. 46; reconfirm (11.1), (11.3), (11.4), p. 45",
               "ggso": "first matrix of Table 14, printed p. 49; rows and columns in the published order",
               "pdf_sha256": "dd4677045de5af991dcffd1cbae1db5fea5d333f79b3529fd5f09b2ed17786b7",
               "benchmark": "Detraux–Faraggi–Percival §3.1; Florakis–Rizos arXiv:2310.10438 §3, Eq. (3.5)."},
    "basis": {n: sorted(v) for n, v in zip(NAMES, BASIS)},
    "ggso_row_strings": dict(zip(NAMES, PHASES)),
    "basis_independent_reconstruction": transcribed_equal(),
    "compared_printed_values": {"Lambda_over_M4": -0.0280, "massless_NB_minus_NF": 296},
    "reachability": reachability(),
    "checks": CHECKS,
    "stop": ["A certified modular-invariance failure or on-shell tachyon kills this marked input.",
             "A strictly signed closed potential stops this mechanism within its certified patch. A missing corrective potential means HOLD.",
             "Close only a specified breaking phase on a proof that removing extra vectors forces dangerous violation."],
    "forking": {"model_candidates": ["Class 3 Model 3 Table 14 first matrix"],
                "balancing_candidates": ["genus two and anomalous U(1) FI", "hidden strong dynamics and Banks–Zaks", "nonperturbative dilaton effects", "flux"],
                "conditional_falsifiers_tested_here": 0, "program_total_conditional_falsifiers": None,
                "count_scope": "No conditional falsifier applied and no wave-wide count inferred from this single-track brief."},
    "cpu": {"budget_core_hours": 8, "planned_positive_core_hours": 6, "planned_replay_core_hours": 2,
            "single_job_max_core_minutes": 30, "one_minute_load_ceiling": 16, "threads": 2, "remote_usd": 0},
}
if __name__ == "__main__":
    path = ROOT / "design_gate.json"
    if path.exists():
        raise SystemExit("Design already frozen")
    write_json(path, gate)

