"""Rebuild the complete machine-readable handoff from the source inputs."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from exact import bundle_audit, charge_audit, topology
from gate import c2
from geometry import analyze

ROOT = Path(__file__).resolve().parent
HANDOFF = ROOT / "handoff.json"


def build():
    geometry = analyze()
    data = bundle_audit()
    cases = data["wilson_cases"]
    for case in cases.values():
        case["observable_projection_gate"] = c2(
            case["projected"],case["unique_common_spin_lift"]
        )
    multiplication = geometry["yukawa_quotient_multiplication"]
    assert multiplication["nonzero_constant_entries"] == multiplication["nonzero_linear_entries"] == 3
    gauge_gev = 2*10**16
    alpha_unified = Fraction(1,25)
    # 1 GeV^-1 in years, rounded for the illustrative order-of-magnitude only.
    gev_inverse_years = Fraction(209,10**34)
    lifetime = gev_inverse_years*gauge_gev**4/alpha_unified**2
    return {
        "core_link": 3,
        "verdict": {"0":"PASS","1":"PASS","2":"OPEN","3":"FAIL","4":"STOP_A_OPEN_B",
                    "5":"OPEN","6":"HOLD"},
        "C1":"OPEN","C2_literal":"FAIL","C2_consistent_observable_control":"PASS",
        "C3":"OPEN","C4_tier_B":"OPEN","C5":"OPEN",
        "geometry": geometry,"topology":topology(),"bundle":data,"charges":charge_audit(),
        "yukawa": {
            "graded_rank_up_down": [2,2], "nonsplit_rank_range_up_down": [[2,3],[2,3]],
            "nonsplit_lower_block": None,
        },
        "proton": {
            "renormalizable_accidental_perturbative_baryon_conservation": True,
            "full_vacuum_udd_exactly_forbidden": False,
            "leading_channel": None, "predicted_partial_lifetimes_years": None,
            "thresholds_years": {"e_pi": 24*10**33,"nu_K":59*10**32},
            "illustrative_dim6_only_years": int(lifetime),
        },
        "unification": {"tree_kY":"5/3","paper_RG_loop_order":1,"matched_two_loop":None},
        "remote_spend_usd":0,
    }


def verify_handoff(payload, computed):
    # Canonical serialization also rejects type substitutions such as 0 -> false.
    options = dict(sort_keys=True,allow_nan=False,separators=(",",":"))
    assert json.dumps(payload,**options) == json.dumps(computed,**options)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="compare to the committed handoff")
    args = parser.parse_args()
    payload = build()
    if args.check:
        verify_handoff(json.loads(HANDOFF.read_text()),payload)
        print("Handoff matches the exact reconstruction.")
    else:
        HANDOFF.write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
