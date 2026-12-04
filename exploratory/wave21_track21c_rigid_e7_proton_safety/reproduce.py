"""Regenerate every Track 21C output from the committed code.

  python3 -B reproduce.py            # tier B, cross-checks, Task 4, figures, handoff (about 4 CPU-minutes)
  python3 -B reproduce.py --tier-a   # also re-run the tier A scans (about 3 CPU-minutes more)

Local CPU only; one process; thread caps are set below before numpy/scipy load.
"""
from __future__ import annotations

import os
import sys

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "2")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

import json  # noqa: E402

HANDOFF = "handoff_21c.json"


def build_handoff():
    with open("tier_a.json") as f:
        a = json.load(f)
    with open("tier_b.json") as f:
        b = json.load(f)
    with open("task4.json") as f:
        t4 = json.load(f)
    with open("xcheck.json") as f:
        x = json.load(f)
    p0, b45 = b["cosets"]["P0"], b["cosets"]["B45"]
    h = {
        "track": "21C rigid E7 (2401.00040) exact remnant and proton safety",
        "tier_A": {"verdict": a["verdict"]["tier_A"], "recommendation": "PASS (CONDITIONAL on the listed conditions)",
                   "paper_coset_P0": "STOP", "P0_group_order": a["P0"]["order"],
                   "witness_cosets": a["verdict"]["witness_cosets"], "witness_group_order": a["B45"]["order"],
                   "witness_N_D3": a["B45"]["N_D3"], "conditions": a["verdict"]["conditions"]},
        "tier_B": {"verdict": b["tier_B_overall"], "recommendation": "HOLD",
                   "per_coset": {k: v["tier_B"] for k, v in b["cosets"].items()},
                   "missing_inputs": ["colour-triplet masses (S005) hence dimension 5 (R011)",
                                      "P0: dimension-4 least action is not bounded above S = 35.76 over R_P0 (rigorous LB 22.91)",
                                      "B45/C45: mu has no computed source (toric E3 action >= 311.97)",
                                      "Kahler moduli stabilization (R_P0 is CONDITIONAL; M002 CONTROL-FAIL)"]},
        "observable_map": {"verdict": b["observable_map_overall"], "prediction_json_frozen": False},
        "headline_numbers": {
            "tau_hi_epi_P0": p0["band"]["tau_hi"]["epi"], "tau_hi_nuk_P0": p0["band"]["tau_hi"]["nuk"],
            "tau_hi_epi_B45": b45["band"]["tau_hi"]["epi"], "tau_lo": 0.0,
            "BU_dim6_epi_band": b["dim6_BU"]["band"]["tau_epi"], "TD_dim6_epi_band_P0": p0["dim6_TD"]["band"]["tau_epi"],
            "kill_reach_HK_epi": b["kill_reach"]["HK_epi"], "kill_reach_HK_nuk": b["kill_reach"]["HK_nuk"],
            "kill_reach_DUNE_nuk": b["kill_reach"]["DUNE_nuk"], "alpha_local": b["alpha_local"],
            "P0_S_LB_min_QLd": p0["actions"]["QLd"]["S_LB_min"], "P0_S_UB_min_QLd": p0["actions"]["QLd"]["S_UB_min"],
            "P0_S_needed_dim4": p0["dim4"]["S_LB_needed_for_SK_safety"],
            "B45_S_LB_min_mu": b45["actions"]["mu_HuHd"]["S_LB_min"], "B45_S_UB_min_mu": b45["actions"]["mu_HuHd"]["S_UB_min"],
            "M_KK_range_P0": p0["region"]["M_KK_range"], "MKK_over_MGUT_P0": p0["MKK_over_MGUT_BU"],
            "BU_alpha_inv_outside_23_26_msusy_GeV": b["dim6_BU"]["alpha_inv_outside_band_msusy"],
            "BU_central_epi_below_SK_msusy_GeV": b["dim6_BU"]["central_below_SK_epi_msusy"],
            "vectorlike_pairs": {k: v["total_vectorlike_pairs"] for k, v in t4["spectrum"].items()},
            "vectorlike_delta_b1_minus_b2": {k: v["delta_b1_minus_b2"] for k, v in t4["spectrum"].items()},
            "xcheck_rates_max_rel": x["rates_max_rel_diff"], "xcheck_pass": x["pass"]},
        "lsp": {k: v["acts_as_matter_parity_on_checked_MSSM_operators"] for k, v in t4["lsp"].items()},
        "massless_hypercharge": "CERTIFIED (Lean hypercharge_massless)",
        "flagged_not_run": t4["flagged_not_run"],
        "next_inputs_that_would_move_tier_B": [
            "a triplet-mass mechanism with a number and an uncertainty (S005), then R011 dressing",
            "a cheaper-than-toric E3 analysis (zero modes, rigidity) for mu in B45/C45 and for RPV x S2^2 in P0",
            "Kahler moduli stabilization selecting rho and alpha_GUT^-1 (would collapse the TD band)",
            "resolving the BU versus TD scale mismatch (M_KK / M_GUT = 15 to 172)"],
    }
    with open(HANDOFF, "w") as f:
        json.dump(h, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    return h


def main():
    if "--tier-a" in sys.argv:
        import tier_a
        tier_a.main()
    import tierb
    tierb.main()
    import xcheck
    xcheck.main()
    import task4
    task4.main()
    import figures
    figures.main()
    build_handoff()


if __name__ == "__main__":
    main()
