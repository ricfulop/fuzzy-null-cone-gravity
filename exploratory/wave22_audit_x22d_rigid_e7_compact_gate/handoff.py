"""Serialize the audit conclusions and connect the arithmetic to its certificates."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    def checked_object(items):
        result = dict(items)
        if len(items) != len(result):
            raise ValueError("duplicate JSON key")
        return result

    def reject(value):
        raise ValueError(f"invalid JSON constant {value}")

    return json.loads((HERE / name).read_text(), object_pairs_hook=checked_object, parse_constant=reject)


def fit_handoff():
    geometry = load("geometry.json")
    spectrum = load("spectrum.json")
    integrals = load("integrals.json")
    corrections = load("c09_replay.json")
    archive = load("archive_audit.json")
    candidates = ("P0", "B45", "C45")
    return {
        "track": "X22D",
        "audited_commit": "da85b62b5a0ac2fb0f006e22fec8b226ade3729f",
        "scope": "Li–Taylor rigid E7, frozen L1–L3 and AMD001, P0/B45/C45",
        "core_link": 3,
        "recommendation": "KILL_SCOPED",
        "decision_owner": "user",
        "strike": {"literal": True, "amended_tier_A_rule": False},
        "base": {
            "literal_nodes": {k: max(s["nodes"] for s in geometry["lifts"][k]["bad"]) for k in ("L1","L2","L3")},
            "amd001": "ADMISSIBLE_POST_FREEZE",
            "projective": True,
            "amended_base_charts_pass": sum(geometry["lifts"][k]["charts"] for k in ("L1+","L2+","L3+")),
            "class_group_rank": 7,
        },
        "fourfold": {
            "prime": geometry["prime"], "seed": geometry["seed"],
            "sampled_jacobians_unit": sum(s["unit"] for s in geometry["fourfold_samples"]),
            "nonempty_sampled_slices": sum(s["incidence_dimension"] >= 0 for s in geometry["fourfold_samples"]),
            "euler": geometry["lifts"]["L1+"]["chi_EJK"],
            "D3_arithmetic": {c:spectrum[c]["D3_at_1176"] for c in candidates},
        },
        "C2": {c:{"status": "OPEN" if c=="P0" else "FAIL_IF_EXACT_Z4_IN_SCREENED_SPECTRUM",
                  "protected_exotics_lower_bound": spectrum[c]["protected_exotics"],
                  "one_loop_delta_b_at_lower_bound": list(map(int,spectrum[c]["delta_b"]))}
               for c in candidates},
        "C4": {"tier_A_literal": {c:"STOP" for c in candidates},
               "tier_A_amended": {"P0":"STOP","B45":"CONDITIONAL","C45":"CONDITIONAL"},
               "tier_B": "OPEN", "tree_fluxed_unification": "OPEN"},
        "flux": {
            "C08": "OPEN",
            "ambient_rank": integrals["membership"]["gram_rank"],
            "integral_added_marked_pairings": sum(
                "/" not in v for row in integrals["marked_matter"] for v in row["shifted"].values()),
            "C09_candidates": corrections["n_meeting_F003_F004_tadpole"],
            "C09_keeps_Z4": corrections["n_corrections_keep_Z4"],
            "C09_control": corrections["control_paper_parity"],
        },
        "symmetry": {
            "Z4": "CONDITIONAL",
            "smith": {c:spectrum[c]["smith"] for c in candidates},
            "character": {c:spectrum[c]["character"] for c in candidates},
            "fibral_classes": integrals["fibral_classes"],
            "rpv_after_class2": spectrum["B45"]["class_2_quotient_rpv"],
            "mass_dressing": "net class 2 for a direct exotic block bilinear",
        },
        "mu": {**integrals["mu_frozen"], "status": "BRACKET_OVERLAPS_WINDOW", "window": [22.39,41.70]},
        "comparison": "shared parity-breaking order parameter logic, distinct mass-generation mechanisms",
        "new_conditional_falsifier_tests": 0,
        "archive": {
            "pytest_passed": 42, "lean_theorems": 36, "lean_mutations": 6,
            "handoff_leaf_mutations_missed": len(archive["missed"]),
            "amendments": "append-only, same commit as verdicts",
        },
    }


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    dump(HERE / "wave23_handoff.json", fit_handoff())
