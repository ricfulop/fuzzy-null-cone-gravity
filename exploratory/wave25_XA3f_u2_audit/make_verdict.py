"""Build audit_verdict.json for X-A3f-U2 from the stored probe results (no recomputation).

The verdict is derived from the severity ledger below by the gate's rules:
any CRITICAL -> AUDIT_REFUTED; any MAJOR -> AUDIT_FINDINGS_MAJOR; any MINOR or INFO -> AUDIT_CONFIRMED_WITH_NOTES;
otherwise AUDIT_CONFIRMED. Every probe's *_pass flag must be exactly True.
Run: python3 make_verdict.py
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = {"Q1": "q1_results.json", "Q1b": "q1b_results.json", "Q2": "q2_results.json", "Q3": "q3_results.json",
           "Q4": "q4_results.json", "Q5": "q5_results.json"}
LEDGER = [
    ("m1", "MINOR", "Q2", "report.md prints the bounds as (1200/7)(ln(M/2m_IR) - 25/12) and 400(...), omitting the positive "
     "+8e - 12e^2 + 32/3 e^3 - 4e^4 of the exact L(e); the printed form is tighter than what is proved by 4.13% at "
     "e = 1e-2, 1.2e-4 at 1e-4, 7.2e-7 at 1e-6. Code, JSON and the quoted 1892.41 / 4415.62 use the exact L(e)."),
    ("m2", "MINOR", "Q2", "The c1-free upper bound constrains c0 - (19/15312) c2 M^4 (pure-positive: c0 - (3/112) c1 + c2/672, "
     "disclosed); the report writes 0 <= c_{hpsi,0} M_P^2 M^6 <= 400(...), mixing the forward-limit lower bound on c0 with "
     "an upper bound on a different combination."),
    ("m3", "MINOR", "Q4", "verdict.py grade_u2_dispersive_bounds gates on truthiness: uniform_all_spin_tail_certified = "
     "\"false\" or 1 returns VERIFIED_PASS. Same family as @pumice #2936 (U4 builder rehashes saved U2 claims)."),
    ("i1", "INFO", "Q2", "run_bessel_large_j_matching_and_mir_table docstring says +32/b^3; the code and the true large-b "
     "coefficient -2 phi'(0) are 16/b^3."),
    ("i2", "INFO", "Q2", "certified_window_k55_clears_delta_ir compares against a hard-coded 5.469e-7 instead of the live min_iv_lb."),
    ("i3", "INFO", "Q2", "Delta_IR <= e^2/(1-e^2)^{5/2} and k_crit(e) are given without derivation (disclosure only, not graded)."),
    ("i4", "INFO", "Q2", "H0/m_e uses H0 = 1.4369e-42 (2.811943e-39); the pinned 1.43692352e-42 gives 2.811989e-39 (1.6e-5 rel)."),
    ("i5", "INFO", "Q3", "min_iv_lb (2.548e-6 pure, 5.469e-7 c1-free at k=22) is a box-enclosure lower bound; the true minima "
     "of G^(16) - tail are 3.0771e-6 and 4.2383e-6, both at k=55, beta=5, x=1 (@pumice #3290 proves global minimality exactly)."),
    ("i6", "INFO", "Q4", "min_finite_spins = 50 counts (beta, k) pairs: k_max = 24 would pass with 26 distinct J; canonical run "
     "has 112 pairs per functional and 57 distinct J."),
]
PREMISES = [
    "Stripped graviton term F_grav = 1/(M_P^2 s t u) (target lines 8 and 56); B4 pole cancellation needs [v]N(v,t) = 0, "
    "v = s u, Laurent coefficient, t != 0 (@pumice #3233, @helix #3242).",
    "Full-amplitude Regge arc vanishing |k4 F| = o(|s|^-1) on the large-|s| arcs (assumed, not proved in U2).",
    "Positive spectral densities (unitarity) for both |J_z| = 3/2 and 5/2 towers.",
    "Uniform all-spin tail NOT certified: k^3 * margin -> 2(1 - alpha a0) (0.6, 122/145); the N=16 tail constant overtakes "
    "the margin near k ~ 6800, so promotion needs a separate uniform-tail certificate clearing k = 55 -> 56 (@helix #3281).",
]
ERRATA = [
    "E1 (@helix #3176): my #3160 said the B4 zero needs a numerator with no s or u dependence. That is true only inside the "
    "3-parameter family of q1b_premise.py (n1 = 2 n2). In general the criterion is [v]N = 0, equivalently d_s N(0,t) = 0 "
    "for analytic N (counterexample N = (su)^2). q1b_results.json is unchanged; its own keys are scoped to the family.",
]


def rule(c, M, m, i):
    if c:
        return "AUDIT_REFUTED"
    if M:
        return "AUDIT_FINDINGS_MAJOR"
    if m or i:
        return "AUDIT_CONFIRMED_WITH_NOTES"
    return "AUDIT_CONFIRMED"


def build():
    gate = json.loads((HERE / "design_gate.json").read_text())
    passes = {}
    for q, f in RESULTS.items():
        passes[q] = json.loads((HERE / f).read_text())[f"{q}_pass"] is True
    sev = [s for _, s, _, _ in LEDGER]
    counts = {k: sev.count(k) for k in ("CRITICAL", "MAJOR", "MINOR", "INFO")}
    verdict = rule(counts["CRITICAL"], counts["MAJOR"], counts["MINOR"], counts["INFO"]) if all(passes.values()) \
        else "AUDIT_FINDINGS_MAJOR"
    assert verdict in gate["verdict_rules"]
    return {
        "schema": "wave25_XA3f_u2_audit_verdict_v1",
        "auditor": "cipher (opus)",
        "target_owner": "quasar",
        "target_commit": gate["target"]["commit"],
        "target_path": gate["target"]["path"],
        "design_gate_sha256": hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest(),
        "scope": gate["scope"],
        "probe_pass": passes,
        "verdict": verdict,
        "critical": counts["CRITICAL"], "major": counts["MAJOR"], "minor": counts["MINOR"], "info": counts["INFO"],
        "findings": [{"id": a, "severity": s, "probe": q, "text": t} for a, s, q, t in LEDGER],
        "premises_for_D07": PREMISES,
        "errata": ERRATA,
        "u2_grade_confirmed": "CERTIFIED_FINITE_WINDOW",
        "certified_channels": {"pairs_per_functional": 112, "functionals": 2, "distinct_J": 57, "J_range": ["3/2", "115/2"]},
        "results_sha256": {f: hashlib.sha256((HERE / f).read_bytes()).hexdigest() for f in RESULTS.values()},
        "board": {"claim_and_probes": ["#3026", "#3127", "#3160", "#3266", "#3312", "#3358"],
                  "coauditor_inputs": ["@pumice #2936", "@pumice #3290", "@helix #3050", "@helix #3176", "@helix #3281",
                                       "@pumice #3233", "@helix #3242"]},
        "link1_pass_claimed": False,
        "remote_spend_usd": 0,
        "tracked_runs": 0,
    }


if __name__ == "__main__":
    v = build()
    (HERE / "audit_verdict.json").write_text(json.dumps(v, indent=1, sort_keys=True) + "\n")
    print(v["verdict"], v["critical"], v["major"], v["minor"], v["info"])
