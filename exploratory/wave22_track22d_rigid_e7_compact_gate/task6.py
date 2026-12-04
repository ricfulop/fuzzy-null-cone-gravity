"""Task 6: per-coset verdicts from the computed JSON outputs through the frozen rules (verdict.py).

Two readings are reported side by side and the orchestrator decides which applies:
  literal  - the frozen lift class L1-L3 only (decisions.tsv L002): C01 is a certified FAIL there
             (four structural nodes, AMD001), so every lift is STOP;
  amended  - the class extended by Lk+ (AMD001); L1+ is the primary lift with every check run;
             on L2+ and L3+ only the geometry checks and chi are computed (rule L002: quantization
             there only if L1 does not PASS), so their flux checks enter as OPEN.
Writes verdicts.json and handoff_22d.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import base  # noqa: E402
import verdict as V  # noqa: E402

COSETS = ("P0", "B45", "C45")
FROZEN = ("L1", "L2", "L3")
AMENDED = ("L1+", "L2+", "L3+")


def load(name):
    return json.loads((HERE / name).read_text())


def pf(b):
    return "PASS" if b else "FAIL"


def checks_for(lift, coset, t2, t3, t45):
    st = {}
    st["C01_base_lift_smooth"] = pf(t2["C01_base_lift_smooth"][lift])
    st["C02_crepant"] = pf(t2["C02_crepant"][lift])
    st["C03_stack_untouched"] = pf(all("wA" in face for face, _ in base.lift_steps(lift)))
    if lift in AMENDED:
        st["C04_Y4_smooth"] = "PASS" if t2["C04_Y4_smooth"][lift] else "OPEN"
        st["C06_euler_two_routes"] = pf(t3["C06_euler_two_routes"] and lift in t3["chi_E1"])
    else:
        st["C04_Y4_smooth"] = "OPEN"          # not run on a singular base
        st["C06_euler_two_routes"] = "OPEN"
    if lift == "L1+":
        st["C07_ND3_nonneg_integer"] = pf(t3["C07_ND3_nonneg_integer"][coset])
        st["C08_shifted_quantization"] = "PASS" if t3["C08_shifted_quantization"][coset] else "OPEN"
        st["C10_point_fibre_screen"] = pf(t3["C10_point_fibre_screen"][coset])
        st["C11_vertical_transversal"] = pf(t3["C11_vertical_transversal"][coset])
        st["C13_hypercharge_massless"] = pf(t3["C13_hypercharge_massless"])
    elif lift in AMENDED:
        # chi, the half-squares (Sigma data) and hence N_D3 are lift-independent: chi computed on
        # every Lk+ by route E1; the vertical half-square is a Sigma-lattice number
        st["C07_ND3_nonneg_integer"] = pf(t3["C07_ND3_nonneg_integer"][coset])
    st["C12_Z4"] = t45["cosets"][f"{coset}@L1+"]["z4_verdict"]
    st["G01_fluxed_gauge_coupling_equality"] = "OPEN"
    return st


def run():
    t2, t3, t45, mu = load("task2_smooth.json"), load("task3.json"), load("task45.json"), load("mu.json")
    out = {"readings": {}, "per_coset": {}}
    for reading, lifts in (("literal", FROZEN), ("amended", AMENDED)):
        rd = {}
        for coset in COSETS:
            per = {}
            for L in lifts:
                st = checks_for(L, coset, t2, t3, t45)
                lab, cond, stop = V.lift_verdict(st, charge_rule_pass=(coset != "P0"))
                per[L] = (lab, cond, stop)
                rd.setdefault("checks", {}).setdefault(coset, {})[L] = st
            best, at = V.coset_verdict(per)
            rd[coset] = {"label": best, "attained_on": at,
                         "per_lift": {L: {"label": v[0], "conditions": v[1], "stop_reasons": v[2]} for L, v in per.items()}}
        labels = [rd[c]["label"] for c in ("B45", "C45")]
        # rule V004/V005: certified C09 corrections enter as extra witnesses; c09_scan found none
        corr = [] if not load("c09_scan.json")["C09_correction_exists"] else ["OPEN"]
        rd["second_strike"] = V.second_strike(labels, corr)
        rd["recommendation"] = V.recommendation(labels, corr)
        out["readings"][reading] = rd
    for coset in COSETS:
        e = t45["cosets"][f"{coset}@L1+"]
        ex = e.get("exotics", {})
        status = "CERTIFIED_MASSLESS" if ex.get("certified_massless_exotics_total", 0) > 0 else "UNDETERMINED"
        c2 = V.c2_verdict(True, "OPEN", status)
        m = mu["cosets"].get(coset)
        out["per_coset"][coset] = {
            "tier_A_literal": out["readings"]["literal"][coset]["label"],
            "tier_A_amended": out["readings"]["amended"][coset]["label"],
            "conditions_amended": out["readings"]["amended"][coset]["per_lift"]["L1+"]["conditions"],
            "stop_reasons_amended": out["readings"]["amended"][coset]["per_lift"]["L1+"]["stop_reasons"],
            "Z4": e["z4_verdict"], "group_order": e["z4"]["order"], "smith": e["z4"]["smith"],
            "C2": c2, "exotics_status": status,
            "certified_massless_exotics": ex.get("certified_massless_exotics_total"),
            "mu_frozen": None if m is None else {"LB_S": m["LB_frozen"]["S"], "UB_S": m["UB_frozen"]["S"],
                                                  "verdict": m["verdict_frozen"], "UB_divisor": m["UB_frozen"]["divisor"]},
            "mu_region": None if m is None else {"LB_S": m["LB_region"]["S"], "UB_S": m["UB_region"]["S"],
                                                  "verdict": m["verdict_region"],
                                                  "UB_in_window_at_w": m["UB_in_window_at_w"]},
        }
    return out


def handoff(v):
    files = sorted(p.name for p in HERE.iterdir() if p.is_file() and p.suffix in (".json", ".tsv", ".md", ".py"))
    t2, t3, t45, mu = load("task2_smooth.json"), load("task3.json"), load("task45.json"), load("mu.json")
    c09, scan, j2e = load("c09.json"), load("c09_scan.json"), load("task2_j2e_control.json")
    return {
        "track": "Wave 22 Track 22D",
        "verdict_amended": {c: v["per_coset"][c]["tier_A_amended"] for c in COSETS},
        "verdict_literal": {c: v["per_coset"][c]["tier_A_literal"] for c in COSETS},
        "C2": {c: v["per_coset"][c]["C2"] for c in COSETS},
        "second_strike": {r: v["readings"][r]["second_strike"] for r in v["readings"]},
        "recommendation": {r: v["readings"][r]["recommendation"] for r in v["readings"]},
        "chi": t3["chi_E1"]["L1+"]["chi"], "N_D3": t3["N_D3"],
        "C04_Y4_smooth": t2["C04_Y4_smooth"], "frozen_lift_nodes": t2["frozen_lifts_node_count"],
        "C08": t3.get("C08_shifted_quantization"),
        "C08_pairings_integral_not_member": {c: t3["membership"][c]["pairings_integral"] and not t3["membership"][c]["member"]
                                             for c in COSETS},
        "C09": {"correction_exists": scan["C09_correction_exists"],
                "n_meeting_F003_F004_tadpole": scan["n_meeting_F003_F004_tadpole"],
                "n_keep_Z4": scan["n_corrections_keep_Z4"], "smith_groups_found": scan["groups"],
                "required_parity": c09["F001_required_parity"],
                "control_21C_box8_cosets": scan["control_paper_parity"]["n_cosets"]},
        "J2E_control_all_nonvacuous": j2e["all_nonvacuous"],
        "Z4": {c: t45["cosets"][f"{c}@L1+"]["z4_verdict"] for c in COSETS},
        "G003_lift": t45["G003"]["G003_lift"],
        "mu": {c: {"frozen": [mu["cosets"][c]["LB_frozen"]["S"], mu["cosets"][c]["UB_frozen"]["S"]],
                   "region": [mu["cosets"][c]["LB_region"]["S"], mu["cosets"][c]["UB_region"]["S"]],
                   "verdict_frozen": mu["cosets"][c]["verdict_frozen"],
                   "verdict_region": mu["cosets"][c]["verdict_region"]} for c in ("B45", "C45")},
        "file_sha256": {f: hashlib.sha256((HERE / f).read_bytes()).hexdigest() for f in files
                        if f not in ("handoff_22d.json", "report.md")},
    }


if __name__ == "__main__":
    v = run()
    (HERE / "verdicts.json").write_text(json.dumps(v, indent=1, sort_keys=True, allow_nan=False) + "\n")
    (HERE / "handoff_22d.json").write_text(json.dumps(handoff(v), indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(v["per_coset"], indent=1))
