"""Audit X21D handoff: verdicts, findings and a consistency checker."""

VERDICT_LINE = ("STOP confirmed and the scoped KILL of the echo line supported, but STOP was "
                "predetermined (PASS unreachable) and P-FN converts to an exact energy "
                "reflectivity 1/2 that clears the gain gate yet sits 8.5x above the published "
                "GW250114 bound.")

VERDICTS = {
    "a_preregistration": "CLEAN",
    "a_reachability": "PASS classes unreachable by construction",
    "a_reclassification": "none",
    "b_candidate_list": "COMPLETE",
    "c_screen": "CONFIRMED",
    "d_probe4": "PASS-CONVERTED",
    "e_multiplicity": "VERIFIED, conservative by a factor 6",
    "e_testability_at_corrected_threshold": "NO with public event files; exclusion already published",
    "f_overall": "STOP",
    "f_echo_line_recommendation": "KILL (scoped)",
}

FINDINGS = [
    {"id": "F1", "label": "MAJOR", "claim": "outcome classes",
     "text": "PARAMETER-FIXED-PASS and FAMILY-PASS need a quantitative well-posedness theorem for "
             "the Kerr boundary problem at the 1e-80 Brown-York ratio, which no candidate can supply; "
             "21D's code emits only FAIL or UNDETERMINED. STOP was fixed before the look."},
    {"id": "F2", "label": "MAJOR", "claim": "testability",
     "text": "2610.12429 bounds a constant flux-normalized reflectivity |R_s| < 0.059 (90%) for "
             "GW250114 walls from 0.1 M_f to one Planck length (delay 12-300 ms). The 21D wall sits at "
             "1.00 Planck length with a 291-296 ms delay. 21D called the GW250114 floor open without it."},
    {"id": "F3", "label": "MINOR", "claim": "multiplicity",
     "text": "Charging all six postulates for a data-blind theory screen is conservative by a factor 6: "
             "one survivor gives floor 8,888, a joint three-event statistic 2,962."},
    {"id": "F4", "label": "MINOR", "claim": "candidate list",
     "text": "The FIDO tidal-response family (2012.10842), which contains P-FN, and Terashima's "
             "dissipation estimate (2506.20462) are not cited. Neither is parameter-free."},
    {"id": "V1", "label": "VERIFIED_PASS", "claim": "pre-registration integrity",
     "text": "prereg_21d.json is byte-identical at ef0db23 and 66f69d9; 66f69d9 only adds results."},
    {"id": "V2", "label": "VERIFIED_PASS", "claim": "screen",
     "text": "68 members x 168 samples, 8,064 rows and 9,072 aggregates reproduced with zero count "
             "differences and margin differences below 5e-16."},
    {"id": "V3", "label": "VERIFIED_PASS", "claim": "certificates",
     "text": "P-B bound and integrability, P-AQ Schur, P-II positive-real, |dR| <= 4 Lambda A with "
             "|Z_b| <= 1.503 A."},
    {"id": "V4", "label": "VERIFIED_PASS", "claim": "P-FN diagnostic",
     "text": "The FN condition psi4 = beta conj(psi0) has energy reflectivity |beta| exactly, so the "
             "21D diagnostic margin -0.49734 is the converted margin (auditor computation)."},
    {"id": "V5", "label": "VERIFIED_PASS", "claim": "multiplicity arithmetic",
     "text": "27/(10000*8*6*3) = 3/160000, floor 53,333, single-window floor 370."},
    {"id": "V6", "label": "VERIFIED_PASS", "claim": "hygiene",
     "text": "13 tests pass, fresh-archive rerun byte-identical, 3 field mutations caught, mirror "
             "identical, ancestry clean, no strain input, no control bytes."},
    {"id": "V7", "label": "VERIFIED_PASS", "claim": "input provenance",
     "text": "All nine inherited inputs match their source commits byte for byte."},
    {"id": "O1", "label": "OPEN", "claim": "well-posedness",
     "text": "No quantitative initial-boundary-value estimate exists for any candidate at the wall."},
    {"id": "O2", "label": "OPEN", "claim": "whole-band certification",
     "text": "Gains are archived only at sampled frequencies; whole-band passes need a certified "
             "Teukolsky gain enclosure."},
    {"id": "O3", "label": "OPEN", "claim": "Probe 4 promotion",
     "text": "The FN flux identity is the auditor's own derivation and needs a cross-family check."},
    {"id": "O4", "label": "OPEN", "claim": "GW250114 bound transfer",
     "text": "2610.12429 ignores l-mixing and uses a point-particle plunge template; transfer to the "
             "antilinear, l-mixing FN reflection is not checked."},
    {"id": "O5", "label": "OPEN", "claim": "bulk strain",
     "text": "Availability of hours of coincident strain around GW250114 was not checked."},
]

RETIREMENT = (
    "Retire the derived-echo line in this scope: (i) Paper II's present postulates do not determine "
    "a Kerr port response (X20E); (ii) of the six added boundary postulates frozen at ef0db23, none "
    "is certifiable as a pass, because the frozen well-posedness gate is open mathematics; the "
    "lossless members (P-D and |R| = 1 limits) fail the gain screen and P-M has no echo. This does "
    "not exclude dissipative walls: FN/FIDO walls with |beta| <= 0.9947 for these remnants "
    "(<= 0.648 for any Kerr spin) and the clearing P-AQ, P-II and P-B members pass the sampled gain "
    "screen. They stay unselected, since no principle fixes their parameters, and constant walls "
    "with |R| above about 0.06 at the Planck-length surface are disfavored by the published "
    "GW250114 analysis. The retirement is reopenable by a derived boundary law.")

HOLD = {
    "computation": "Upper-half-plane mode stability (small-gain) for Kerr with psi4 = beta conj(psi0) "
                   "at the 21D wall, |beta| <= 1/2, for the 21 draw/mode pairs",
    "cost": "about 1-3 CPU-days of local work (MST or Leaver QNM search with the antilinear coupling)",
    "chance_of_success": "high (about 70-80%) for linear mode stability, since |beta| G <= 0.77",
    "what_it_would_not_do": "meet the frozen quantitative well-posedness gate, select beta, or "
                            "earn derived Gate 5 credit; beta = 1/2 is already disfavored by GW250114",
}


def build(results):
    p4 = results["probe4_fn_conversion"]
    p5 = results["probe5_multiplicity"]
    sc = results["screen"]
    tally = {lab: sum(1 for f in FINDINGS if f["label"] == lab)
             for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    return {
        "schema": "wave21.audit_x21d.handoff.1",
        "label": "POSTULATED-extension",
        "audited_branch": "research/wave21-track21d-kerr-boundary-postulate-pilot-2026-12-03",
        "audited_commits": results["audited"],
        "verdict_line": VERDICT_LINE,
        "verdicts": VERDICTS,
        "numbers": {
            "P-D_margin": sc["P-D_sampled_margin"],
            "P-FN_converted_margin": p4["converted_max_margin"],
            "P-FN_converted_envelope_margin": p4["converted_envelope_margin"],
            "P-FN_energy_reflectivity": p4["converted_energy_reflectivity"],
            "FN_family_bound_these_draws": p4["family_pass_bound_these_draws"],
            "FN_family_bound_any_kerr": p4["family_pass_bound_any_kerr_spin"],
            "screen_count_differences": len(sc["field_differences_vs_21d"]),
            "surrogate_count_mismatches": sc["surrogate_count_mismatches"],
            "local_alpha": p5["local_alpha_exact"],
            "floors": p5["floors"],
            "one_sided_z": p5["one_sided_z"],
            "gw250114_bound": p5["gw250114_published_bound"]["R_s_90pct_upper"],
        },
        "severity_tally": tally,
        "findings": FINDINGS,
        "retirement_statement": RETIREMENT,
        "hold_alternative": HOLD,
        "gate5": "no movement; no derived credit",
        "strain_data_opened": False,
        "remote_spend_usd": 0,
        "pushed": False,
        "pr_opened": False,
    }


def check(handoff, results, report_text):
    """Return a list of inconsistencies between handoff, results and report."""
    problems = []
    expected = build(results)
    for key in sorted(set(expected) | set(handoff)):
        if handoff.get(key) != expected.get(key):
            problems.append(f"field {key} differs from the rebuilt handoff")
    if handoff["verdicts"].get("f_overall") != "STOP":
        problems.append("overall verdict must stay STOP under the frozen rule")
    if handoff["numbers"]["P-FN_converted_margin"] >= 0 and handoff["verdicts"]["d_probe4"] == "PASS-CONVERTED":
        problems.append("PASS-CONVERTED needs a negative converted margin")
    if handoff["verdict_line"] not in report_text:
        problems.append("report lacks the verdict line")
    for lab, n in handoff["severity_tally"].items():
        if report_text.count(f"| {lab} |") < n:
            problems.append(f"report findings table lists fewer {lab} rows than the tally")
    for key, val in handoff["verdicts"].items():
        if val not in report_text:
            problems.append(f"report lacks verdict text for {key}")
    return problems
