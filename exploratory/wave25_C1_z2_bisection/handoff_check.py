"""Generate and validate handoff.json from the committed stage outputs.

python3 -B handoff_check.py --write   regenerates handoff.json
python3 -B handoff_check.py           exits 0 iff handoff.json equals the regenerated content
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HASHED = ["report.md", "decisions.tsv", "reproduce.py", "lean/C1Certificate.lean", "p5_local_charts_results.json",
          "p5_c1_flux_results.json", "p5_chirality_results.json", "p5_flux_lattice_results.json",
          "p5_euler_results.json"]


def strict_load(path):
    def bad(x):
        raise ValueError(f"non-RFC-8259 constant {x}")
    with open(os.path.join(HERE, path)) as fh:
        return json.loads(fh.read(), parse_constant=bad)


def sha(path):
    with open(os.path.join(HERE, path), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def expected():
    c1 = strict_load("p5_c1_flux_results.json")
    ch = strict_load("p5_chirality_results.json")
    eu = strict_load("p5_euler_results.json")
    fl = strict_load("p5_flux_lattice_results.json")
    return {
        "schema": "wave25_lane_handoff_v1",
        "lane": "C1",
        "link": 3,
        "author": "helix (opus)",
        "branch": "wave25/helix-lane",
        "base_commit": "70cee3f",
        "quarantine": {"c3c4dca_is_ancestor": False, "a0a5f68_is_ancestor": False,
                       "417c8be_is_ancestor": False},
        "gates": {"design_gate.json": "7e6953d", "design_gate_p5.json": "74971ed"},
        "verdict": "OBSTRUCTED_SCOPED",
        "verdict_stage": "P5",
        "prior_stage_verdict": "GO_GLOBAL_CANDIDATE",
        "scope": ("algebraic G4 flux (vertical + split-component matter-surface flux A(C1) + hypercharge) "
                  "on B = Bl_{Gamma~} Bl_p P^3 with the tau_{4,1} top and split C1 = E1 on S = dP2"),
        "tier_labels": {"dim4_rpv": "forbidden by exact Z2", "dim5_QQQL_udue": "allowed (Erratum 25)",
                        "C2_pass": False, "C4_pass": False},
        "numbers": {
            "chi_Y4": eu["chi_Y4"], "chi_over_24": eu["chi_over_24"],
            "h11_vertical": fl["h11_vertical_rank"], "h22_vertical_rank": fl["h22_vert_rank"],
            "allowed_vertical_fluxes": fl["allowed_flux_rank_mod_null"],
            "det_higgs_component_map": ch["det_higgs_component_map"],
            "E6_excess_points": 6 if ch["anomaly_holds_with_E6_excess_6"] else None,
            "A_C1_local": c1["local"],
            "solution_x_y_alpha": [c1["solution"]["x"], c1["solution"]["y"], c1["solution"]["alpha"]],
            "G4_squared_algebraic": c1["solution"]["G4_squared_algebraic"],
            "n_D3_denominators": c1["n_D3_denominators_over_hypercharge_scan"],
            "n_D3_integral_for_some_hypercharge": c1["n_D3_integral_for_some_hypercharge"],
        },
        "open": [
            "mixed vertical/horizontal integral classes in H^4(Y,Z)",
            "global engine computation of Ha(C1)^2 (node -6/5 verified in a local chart, p5_local_charts.py)",
            "other P3 witnesses (62 clean Option A, 177 Option B)",
            "vector-like triplet counts on C2 (genus 41), moduli stabilization, rank-3 Yukawa",
        ],
        "audits": {"X-C1 P1-P3": "CONFIRMED_WITH_CORRECTIONS (@pyrite cb517c5)",
                   "X-C1 P4/P4b": "VERIFIED_WITH_CORRECTIONS (@swift-pumice a3259b0)",
                   "X-C1 P5a": "VERIFIED_PASS (@swift-pumice fc3e145)",
                   "X-C1 P5 parts 3-4": "AUDIT_OBSTRUCTED_SCOPED (@swift-pumice dffb2de, #960)",
                   "X-C1 a203232 local-chart replay": "VERIFIED_PASS (@swift-pumice #1041; c1 = 0 at q_C0 in "
                                                      "subcase B is a removable 0/0, Check 3 is stated where c1 "
                                                      "is a unit)"},
        "link4_slots": {"gate5": "OPEN", "predictions": [], "reason": "no stabilized vacuum; P5 obstructed"},
        "compute": {"backend": "local CPU", "remote_spend_usd": 0, "gpu_runs": 0},
        "artifacts_sha256": {f: sha(f) for f in HASHED},
    }


def render(obj):
    return json.dumps(obj, indent=1, allow_nan=False) + "\n"


def validate(handoff_obj):
    return handoff_obj == expected()


def main():
    if "--write" in sys.argv:
        with open(os.path.join(HERE, "handoff.json"), "w") as fh:
            fh.write(render(expected()))
        return 0
    ok = validate(strict_load("handoff.json"))
    print("handoff OK" if ok else "handoff MISMATCH")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
