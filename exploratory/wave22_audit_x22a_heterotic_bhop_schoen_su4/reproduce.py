"""Rebuild wave23_handoff.json from the independent recomputation scripts.

    python3 reproduce.py           # write wave23_handoff.json
    python3 reproduce.py --check   # compare the committed handoff with a fresh rebuild

Floats (numerical, labelled) are rounded to 6 significant digits so the comparison is stable across
machines; exact quantities are integers or reduced fraction strings."""
import argparse
import json
import sys
from fractions import Fraction
from math import floor, log10
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import bundle_audit  # noqa: E402
import geometry_audit  # noqa: E402
import proton_audit  # noqa: E402
import rerun_22a  # noqa: E402
import verify_lean  # noqa: E402
import wilson_audit  # noqa: E402

HANDOFF = ROOT / "wave23_handoff.json"


def sig(x, digits=6):
    if x == 0 or x != x:
        return x
    return round(x, -int(floor(log10(abs(x)))) + digits - 1)


def clean(obj):
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return obj
    if isinstance(obj, Fraction):
        return str(obj)
    if isinstance(obj, float):
        return sig(obj)
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    return str(obj)


SEVERITY_22A = {  # (22A label, audit label)
    "S01": ("VERIFIED_PASS", "VERIFIED_PASS"), "S02": ("VERIFIED_PASS", "VERIFIED_PASS"),
    "S03": ("VERIFIED_PASS", "VERIFIED_PASS"), "S04": ("VERIFIED_PASS", "VERIFIED_PASS"),
    "S05": ("OPEN", "OPEN"), "S06": ("VERIFIED_PASS", "VERIFIED_PASS"),
    "S07": ("CRITICAL", "MINOR"), "S08": ("VERIFIED_PASS", "VERIFIED_PASS"),
    "S09": ("OPEN", "OPEN"), "S10": ("CRITICAL", "CRITICAL"), "S11": ("OPEN", "OPEN"),
    "S12": ("VERIFIED_PASS", "VERIFIED_PASS"), "S13": ("OPEN", "OPEN"), "S14": ("MAJOR", "MAJOR"),
    "S15": ("OPEN", "OPEN"), "S16": ("MINOR", "MINOR"), "S17": ("MAJOR", "MAJOR"),
}
AUDIT_FINDINGS = {
    "A01": ("VERIFIED_PASS", "Gate integrity: D06, D07, D11 genuine corrections; D08 forced; D09 a labelled post-look control singled out by published Eq. (29); D10 convention-neutral; erratum-33 reachability satisfied."),
    "A02": ("MINOR", "hep-th/0602073 Eq. (34) is printed cubic in the Kahler parameters; x1 x2 should read x1 + x2. Eqs. (35), (36) are correct; no consequence."),
    "A03": ("OPEN", "Hidden completion is feasible only for lambda above about 0.4957 (numerical); the published and 22A witness lambda = 0.496 is 0.004 inside a window that ends at the hidden wall."),
    "A04": ("VERIFIED_PASS", "No colourless, charge-neutral state of 1, 45, 16, 16bar, 10 has even nonzero 3(B-L); every B-L-breaking vacuum with Higgs VEVs leaves LQd, LLe, udd allowed by every gauge remnant."),
    "A05": ("MAJOR", "U(1)_{B-L} has no Stueckelberg mass from flat Wilson lines, so removing the extra vector requires 3(B-L) = +-3 VEVs: the C2 reading with no extra light vector and tier A are mutually exclusive in this model."),
    "A06": ("OPEN", "QQQL and u^c u^c d^c e^c have (6Y, 3(B-L)) = (0, 0); nothing beyond massless-triplet removal suppresses them; the KK triplet mass matrix decides."),
    "A07": ("MAJOR", "With the published Leray placement (families 2, 3 and both Higgs in F^1 of pi2), F^3 H^3(O) = 0 forces the lower 2x2 Yukawa block to vanish: tree-level rank <= 2. The 2-8 core-hour follow-up is mis-framed as a rank-3 search."),
    "A08": ("VERIFIED_PASS", "22A replay: handoff check exit 0, Lean 9 theorems with no axioms and 3 live mutations, pytest 11 passed / 0 failed / 0 skipped / 0 warnings; the leaf test mutates all 499 handoff leaves, which meets the per-field mutation contract."),
}


def tally():
    from collections import Counter
    c = Counter(v[1] for v in SEVERITY_22A.values()) + Counter(v[0] for v in AUDIT_FINDINGS.values())
    return {k: c.get(k, 0) for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}


def build(with_replay=True, with_lean=True):
    geo = geometry_audit.run()
    wil = wilson_audit.run()
    bun = bundle_audit.run()
    pro = proton_audit.run()
    proton = pro["proton"]
    rem = pro["remnants"]
    out = {
        "audit": "X22A", "auditor_model": "claude-opus-5.5", "audited_track": "22A",
        "audited_commit": rerun_22a.TRACK_COMMIT, "gate_commit": rerun_22a.GATE_COMMIT,
        "base_commit": rerun_22a.BASE_COMMIT,
        "recommendation": "HOLD",
        "recommendation_scope": "HOLD as the program's C2 benchmark; tier A (strict C4) is structurally obstructed for SU(4) bundles with abelian Wilson-line B-L breaking; do not run the Yukawa follow-up as a rank-3 search.",
        "S07": {"verdict": "CONFIRMED", "audit_severity": "MINOR", "intended_lift": "vector_retained",
                "reason": "printed Eq. (24) and Eq. (28) admit no common Spin(10) lift and no common relabelling; Eq. (28) with Eq. (27) yields the published Eq. (29) spectrum; the spinor table affects no published count."},
        "C2_consistent_lift": {"verdict": "CONDITIONAL", "conditions": [
            "published cohomology module Eq. (27) and Leray data, reproduced here at dimension level only",
            "the stability chamber and an effective hidden completion (truncated one-loop FI, torsion open)",
            "intended Wilson line = the vector-retained lift (a post-look labelled control under erratum 32)",
            "the extra U(1)_{B-L} vector must be removed by 3(B-L) = +-3 VEVs, which forfeits tier A (A05)"]},
        "tier_A_STOP": {"verdict": "CONFIRMED_ALL_BL_BREAKING_VACUA",
                        "scope": "gauge remnants of SU(3) x SU(2) x U(1)_Y x U(1)_{B-L} for vacua preserving SU(3) x U(1)_em with Higgs VEVs; non-gauge geometric discrete symmetries not screened",
                        "vacua": {k: v["dim4_rpv_forbidden_by_remnant"] for k, v in rem.items()},
                        "neutral_state_x_values": pro["neutral_states"]["nonzero_x"],
                        "any_even_nonzero_x": pro["neutral_states"]["any_even_nonzero_x"]},
        "physical_proton": {
            "classification": proton["classification"], "label": proton["label"],
            "central_lambda_prime": proton["central"]["lambda_prime"],
            "central_lambda_pp": proton["central"]["lambda_pp"],
            "central_product": proton["central"]["product"],
            "rescaled_bound_Knu_at_3TeV": proton["central"]["bound"],
            "central_ratio": proton["central"]["ratio"],
            "central_ratio_at_planck_mass": proton["central_ratio_at_planck_mass"],
            "central_ratio_at_low_natural_eps": proton["central_ratio_at_low_natural_eps"],
            "safety_thresholds_at_central": proton["central_safety_thresholds"],
            "natural_grid_fraction_safe_not_a_probability": proton["natural_grid_fraction_safe_not_a_probability"],
            "full_box_fraction_safe_not_a_probability": proton["log_grid_fraction_safe_not_a_probability"],
            "rescaled_bounds_at_100GeV": proton["rescaled_bounds"],
            "assumptions": proton["assumptions"], "central_inputs": proton["central_inputs"],
            "box": proton["box"],
            "dimension5_QQQL_uude_suppressed_beyond_massless_triplets": False},
        "yukawa": {**pro["yukawa"], "followup_run_as_proposed": False,
                   "followup_alternative": "compute F^1 H^1(V) = H^1(B2, pi2_* V) for one invariant extension (the connecting map pi2_* V2 -> R^1 pi2_* V1)",
                   "followup_alternative_core_hours_estimate": "<= 2"},
        "gate_integrity": {"D06": "GENUINE_CORRECTION_OF_DESIGN_TRANSCRIPTION",
                           "D07": "GENUINE_SOURCE_TYPO", "D08": "FORCED_BY_EQUIVARIANCE",
                           "D09": "POST_LOOK_LABELLED_CONTROL_SINGLED_OUT_BY_PUBLISHED_EQ29",
                           "D10": "CONVENTION_NEUTRAL_FOR_SELF_CONJUGATE_MODULE",
                           "D11": "GENUINE_RESTORATION_VALIDATED_BY_CRITICAL_VALUES",
                           "erratum33_reachability": "SATISFIED"},
        "severity_22A_findings": {k: {"22A": a, "audit": b} for k, (a, b) in SEVERITY_22A.items()},
        "audit_findings": {k: {"severity": a, "summary": b} for k, (a, b) in AUDIT_FINDINGS.items()},
        "severity_tally": tally(),
        "core_links": {
            "link1": "OPEN in this audit", "link2": "OPEN in this audit",
            "link3": "PARTIAL: C2 CONDITIONAL; C4 tier A STOP class-wide; C3 tree rank <= 2 under published placement; C1, C5 OPEN",
            "link4": "OPEN: no derived proton partial lifetime", "bonus": "OPEN in this audit"},
        "geometry": {
            "eq107": geo["eq107_D06"], "eq111": geo["eq111_D07"],
            "eq110_t_cubed_critical_values": geo["eq110_D11_critical_values"]["t_cubed_critical_values"],
            "eq110_match": geo["eq110_D11_critical_values"]["match"],
            "a_sixth": geo["eq110_D11_critical_values"]["a_sixth"],
            "base_points": geo["base_points"], "free_D08": geo["free_D08"], "free_alt": geo["free_alt"],
            "fixed_points_per_element": {k: [v["fixed_B1"], v["fixed_B2"]] for k, v in geo["freeness_D08_action"].items()},
            "invariant_rank_H2_surface": geo["invariant_rank_H2_surface"],
            "hodge_cover": [geo["h11_cover"], geo["h11_cover"]],
            "hodge_quotient": [geo["h11_quotient"], geo["h21_quotient"]]},
        "wilson": {k: wil[k] for k in (
            "printed_16_realizable", "printed_10_realizable", "printed_pair_joint_realizations",
            "QQT_printed_character_sum", "violated_invariant_components", "n_convention_hits",
            "n_lines", "n_sm_gauge_lines", "n_mssm_matter_lines_any_gauge",
            "n_mssm_matter_lines_with_larger_gauge_group", "n_mssm_lines", "n_mssm_weyl_classes",
            "mssm_higgs_both_in_F1", "vector_retained_is_mssm_line", "canonical_is_mssm_line",
            "n_automorphisms_preserving_eq27", "automorphism_maps_vector_retained_to_canonical",
            "printed_pair_0512177", "printed_pair_0505041", "same_relabelling_relates_0505041_to_0512177")},
        "wilson_lines": {"from_printed_16": wil["line_from_printed_16"], "from_printed_10": wil["line_from_printed_10"],
                         "canonical": wil["canonical"]},
        "bundle": {"chern": bun["chern"], "slopes": bun["slopes"], "leray": bun["leray"], "s17": bun["s17"],
                   "hidden": bun["hidden"], "fi_witness": bun["fi_witness"], "lambda_scan": bun["lambda_scan"]},
        "charges": {"operators": pro["operator_charges"], "anomalies": pro["anomalies"],
                    "remnant_lattices": {k: v["lattice_basis"] for k, v in rem.items()}},
        "remote_spend_usd": 0,
        "cpu_core_hours_upper_bound": 0.5,
    }
    if with_replay:
        out["replay_22A"] = rerun_22a.run()
    if with_lean:
        out["lean"] = verify_lean.verify()
    return clean(out)


def dumps(payload):
    return json.dumps(payload, indent=1, allow_nan=False, ensure_ascii=False) + "\n"


def verify_handoff(payload, computed):
    options = dict(sort_keys=True, allow_nan=False, separators=(",", ":"))
    assert json.dumps(payload, **options) == json.dumps(computed, **options)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    payload = build()
    if args.check:
        with open(HANDOFF, encoding="utf-8") as fh:
            verify_handoff(json.load(fh), payload)
        print("wave23_handoff.json matches a fresh rebuild.")
    else:
        with open(HANDOFF, "w", encoding="utf-8") as fh:
            fh.write(dumps(payload))
        print("wrote", HANDOFF.name)


if __name__ == "__main__":
    main()
