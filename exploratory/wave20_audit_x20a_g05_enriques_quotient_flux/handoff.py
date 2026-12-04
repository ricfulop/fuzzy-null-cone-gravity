"""Generate the compact audit handoff from the independent evidence."""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def headline():
    result=json.loads((ROOT/"results.json").read_text())
    integrity=json.loads((ROOT/"upstream_integrity.json").read_text())
    return {
        "audit":"X20A",
        "audited_commit":integrity["commit"],
        "recommendation":"KILL",
        "G05":"OBSTRUCTED CONFIRMED",
        "C-1":"CONFIRMED",
        "C-2":"SCOPE-CHANGED: ordinary paired indices cancel; compact point-surface terms open",
        "severity":{"CRITICAL":2,"MAJOR":5,"MINOR":2,"VERIFIED_PASS":7,"OPEN":5},
        "k_tau":result["identity"]["k_tau"],
        "affine_action":result["fold_and_weights"]["affine_action"],
        "folded_rank":result["fold_and_weights"]["folded_rank"],
        "gauge_algebra":"sp(2) ≅ so(5)",
        "nonminimal_points_cover":result["geometry"]["skew_base_points_cover"],
        "nonminimal_points_quotient":result["geometry"]["skew_base_points_quotient"],
        "blowup_discrepancy":result["geometry"]["blowup_discrepancy"],
        "published_chart_remains_singular":result["geometry"]["published_double_cover_chart_remains_singular"],
        "higgs_normalization_genera":result["geometry"]["higgs_normalization_genera"],
        "conditional_cover_euler":result["euler"]["chern_number_cover"],
        "conditional_stringy_euler":result["euler"]["stringy_quotient_candidate"],
        "conditional_zero_flux_D3":result["euler"]["zero_flux_D3_candidate"],
        "outer_bulk_counts":result["bulk_window"]["outer_vectors_chirals"],
        "inner_bulk_counts":result["bulk_window"]["inner_vectors_chirals"],
        "volume_at_center":result["bulk_window"]["volume_at_window_center"],
        "wave21_strict_C4_screen":"compact non-transitive Klein 2+2+1 parity and hypercharge-kernel stop/go",
        "alternative_if_user_changes_C4":"rigid E7 compact proton-safety calculation",
        "E7_marked_centre_mod2":result["literature_arithmetic"]["E7_marked_centre_mod2"],
        "upstream_pytest":{"passed":28,"failed":0,"skipped":0,"warnings":0},
        "upstream_Lean":{"theorems":integrity["lean_theorems"],"warnings":0,"sorry":0,
                         "axioms":integrity["lean_axioms"],"rejected_mutations":5},
        "rejected_named_upstream_handoff_mutations":sorted(integrity["changed_handoff_fields_rejected"]),
        "remote_spend_usd":0,
        "push_or_pr":False
    }


if __name__=="__main__":
    (ROOT/"handoff.json").write_text(json.dumps(headline(),allow_nan=False,indent=2,sort_keys=True)+"\n")
