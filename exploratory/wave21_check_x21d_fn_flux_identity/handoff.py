"""Canonical check verdicts and scoped language for the Wave 22 handoff."""

from collections import Counter
import json

from reproduce import HERE, write_json


RETIREMENT = (
    "If the user elects to close this route, record that Paper II’s current postulates leave "
    "the Kerr wall response undetermined. The six added models in 21D produced no certified "
    "pass under the frozen criteria. The tested diagonal lossless wall fails the sampled gain "
    "screen, and the matched absorbing control gives no echo. The partially reflecting "
    "families remain open as added postulates. GW250114 constrains the specific constant-"
    "reflectivity equatorial-plunge first-echo template over 12–300 ms. FN reflection keeps a "
    "large overlap in the dominant angular channel in a simplified calculation. Its mixed-mode "
    "waveform and likelihood remain open. This closes only the current derivation route, if "
    "approved, and can be reopened by a derived Kerr wall response."
)

FINDINGS = {
    "flux": {"severity": "MAJOR", "verdict": "CORRECTED",
             "scope": "Exact total flux identity in the leading real-frequency model only. "
                      "Remove the spin phase from the Weyl-scalar equation. Retain its phase "
                      "in the Teukolsky master variable. Correct the rounded sampled ceiling."},
    "units": {"severity": "MINOR", "verdict": "CORRECTED",
              "scope": "In the leading flux model, amplitude 1/2 and energy fraction 1/4."},
    "transfer": {"severity": "MAJOR", "verdict": "PARTIAL",
                 "scope": "Conjugate channel included under the paper's equatorial symmetry. "
                          "Dominant-channel equivalent amplitude is a projection estimate only."},
    "reachability": {"severity": "VERIFIED_PASS", "verdict": "CONFIRMED",
                     "scope": "Both PASS branches absent in 21D code, quantitative gate open in the freeze."},
    "completeness": {"severity": "MAJOR", "verdict": "CONTESTED_AS_UNIVERSAL",
                     "scope": "No qualifying counterexample found in a bounded search. "
                              "Restrict the conclusion to screened complete Kerr responses."},
    "retirement": {"severity": "MAJOR", "verdict": "CORRECTED",
                   "scope": "Use the scoped replacement. HOLD pending a user decision."},
    "hygiene": {"severity": "VERIFIED_PASS", "verdict": "CONFIRMED",
                "scope": "Pinned audit rerun and mirrors are byte-identical."},
    "finite_wall": {"severity": "OPEN", "verdict": "OPEN",
                    "scope": "Exact finite-offset constrained curvature-to-flux map and "
                             "quantitative well-posedness."},
    "mixed_mode_likelihood": {"severity": "OPEN", "verdict": "OPEN",
                              "scope": "Phase, higher modes and detector covariance in the full "
                                       "FN waveform, including a matched limit at its delay."},
}


def build(summary, hygiene):
    counts = Counter(row["severity"] for row in FINDINGS.values())
    return {
        "schema": "wave21.check_x21d.handoff.1",
        "label": "POSTULATED-extension",
        "audit_verdict": "PROMOTABLE-WITH-CORRECTIONS",
        "echo_line": "HOLD_PENDING_USER_DECISION",
        "derived_gate_5_credit": False,
        "severity_tally": {key: counts[key] for key in
                           ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")},
        "findings": FINDINGS,
        "retirement_statement": RETIREMENT,
        "headline_numbers": summary,
        "audit_hygiene": hygiene,
        "statistical_scope": {
            "postulates_frozen_in_21D": 6,
            "program_slots_reserved": 8,
            "events": 3,
            "prior_added_postulate_protocols_at_21D_freeze": 1,
            "new_empirical_tests": 0,
            "local_alpha_exact": "3/160000",
            "independent_window_floor_at_zero_exceedances": 53333,
        },
        "remote_spend_usd": 0,
        "strain_data_opened": False,
        "pushed": False,
        "pr_opened": False,
    }


if __name__ == "__main__":
    inputs = [json.loads((HERE / filename).read_text())
              for filename in ("numerical_summary.json", "audit_hygiene.json")]
    write_json("wave22_check_handoff.json", build(*inputs))
