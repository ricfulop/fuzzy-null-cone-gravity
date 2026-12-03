"""Reclassify the pinned 16E bank under the candidate principles."""

from collections import Counter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = "7ae8031a5e100f925038c4944a8cf8ba3e92a8ed"


def dump(path, payload):
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")


def build_handoff():
    bank = json.loads((HERE / "input/echo_template.json").read_text())
    rows = []
    for row in bank["parameter_sets"]:
        family, gamma = row["family"], row["params"]["gamma"]
        ohmic = family == "A_ohmic"
        null = ohmic and gamma == 1
        flagged = row["stability"]["ergoregion_unstable"]
        if flagged:
            use = "exclude_gain_flagged"
        elif null:
            use = "null_control"
        elif family == "C_thermal_ohmic":
            use = "separate_threshold_sensitive"
        else:
            use = "conditional_injection"
        rows.append({
            "id": row["id"],
            "event": row["remnant"],
            "family": family,
            "params_M_units": row["params"],
            "gamma_lm": {"2,2": gamma, "2,1": 1 if null else None, "3,3": 1 if null else None},
            "epsilon": row["epsilon"],
            "gain_margin": 1 - row["stability"]["sup_absL"],
            "use": use,
            "principle_tags": {
                "dilatation": "compatible" if ohmic else "excluded_shape",
                "classical_ingoing_port_match": "matched_null" if null else "excluded",
                "kms_budget_only": "kinematically_unselected",
                "flat_prior_max_entropy_finite_band": "no_exact_catalog_match",
                "area_quantization": "external_comparison_only",
            },
        })
    return {
        "schema": "wave17_track17e_wall_principle_handoff_v1",
        "source_commit": SOURCE,
        "source_path": "exploratory/wave16_track16e_kerr_wall_response/echo_template.json",
        "status": "HOLD",
        "derived_echo": False,
        "offset_selected": False,
        "gamma_notes": (
            "Only the 2,2 inputs and gains were in the parent bank. For the null rows "
            "the other channels are conditional predictions of a matched ingoing port, "
            "not Kerr fits. Gamma is the catalog scale, rather than Z(0), for C and D."
        ),
        "gain_margin_notes": (
            "1 minus the inherited sampled maximum |L| on the 2,2 superradiant band at "
            "median remnant spins. Thermal rows approach unity at corotation. "
            "Gain flags are not mode counts."
        ),
        "classification_counts": dict(Counter(row["use"] for row in rows)),
        "new_rows": [],
        "new_rows_reason": (
            "The classical matched response is already present as the eight null controls. "
            "No candidate selects a non-null row and a matching surface."
        ),
        "search_contract": (
            "Use these as conditional injections only. Gate whitened or line-notched "
            "strain with the same geometry at each anchor relative to each detector's fitted IMR peak."
        ),
        "rows": rows,
    }


if __name__ == "__main__":
    dump(HERE / "wall_principle_handoff.json", build_handoff())
