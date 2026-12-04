"""Reproduce every number of the X24C audit.

    python3 reproduce.py [--figures]

Writes results.json, wave24_handoff.json and findings.tsv.  inputs/frozen_inputs.json comes from
extract_inputs.py (git show of pinned commits) and inputs/replay_24c.json from replay_24c.py.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import common as C  # noqa: E402

C.env_guard()

import bhop_dflat  # noqa: E402
import findings as F  # noqa: E402
import higgs  # noqa: E402
import proton  # noqa: E402
import rge  # noqa: E402
import thresholds  # noqa: E402
import verdict as V  # noqa: E402
import yukawa_types  # noqa: E402

TARGETS = ("BHOP", "m2", "m4", "m5", "m7", "m8", "BCL-V0")
SHEETS_22B = ("m2", "m4", "m5", "m7", "m8", "BCL-V0")


def clean(o):
    """JSON-safe, rounded copy (numpy scalars, Fractions, tuples, non-finite floats)."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Fraction):
        return str(o)
    if isinstance(o, bool) or o is None or isinstance(o, str):
        return o
    if isinstance(o, int):
        return o
    try:
        x = float(o)
    except (TypeError, ValueError):
        return str(o)
    if not math.isfinite(x):
        return "inf" if x > 0 else "-inf"
    return C.rnd(x, 6)


def prereg(inp):
    g = inp["design_gate"]
    task0 = {"five_criteria": sorted(g["criteria"]) == sorted(V.GATES),
             "targets_and_primary_rule": bool(g["targets"]) and bool(g["primary_rule"]),
             "inputs": all(k in g["inputs"] for k in ("MZ_GeV", "alpha_s_MZ", "mt_GeV", "mh_GeV")),
             "running_and_matching": all(k in g["running"] for k in ("SM", "MSSM", "matching")),
             "string_formula": g["inputs"].get("string_prefactor_GeV") == 527000000000000000,
             "coefficient_ranges": bool(g["coefficient_ranges"]),
             "controls_positive_and_negative": all(k in g["controls"] for k in
                                                   ("high_loop2_GeV", "split_loop2_GeV", "gut4d_tau_years",
                                                    "negative_fit", "negative_rpv_product"))}
    return {"task0_items": task0, "task0_complete": all(task0.values()),
            "gate_unchanged_fdb499e_to_a52a69b": inp["gate_unchanged_fdb499e_to_a52a69b"],
            "sheets_unchanged_80df7b1_to_a52a69b": inp["sheets_unchanged_80df7b1_to_a52a69b"]}


def evidence(th, yk):
    limits = {"e_pi": C.SUPERK_EPI, "nu_K": C.SUPERK_NUK}
    lm = th["ell_max_table"]

    def lmax(q, lim="complex_1D", gs=1.0, kap="kappa_Kaplunovsky"):
        return [r["ell_max"] for r in lm if r["quotient"] == q and r["limit"] == lim
                and r["gs_max"] == gs and r["kappa"] == kap][0]
    cb = th["scans_1e11"]["c_fixed_point_bounds"]
    c22 = float(Fraction(cb["Z2_elliptic_4fix"]))
    cbh = float(Fraction(cb["Z3_elliptic_3fix"]))
    req22 = th["farkas_22B"]["ell_XY_lower_bound_float"]
    reqbh = th["scans_1e11"]["c_required"]["BHOP_minmax_min_over_envelope"]
    ev = {}
    for t in TARGETS:
        if t == "BHOP":
            ops = ["OPEN"]                       # D5 KK triplets, soft-B-L induced RPV
            gauge = {"required_lower": reqbh, "achievable_upper": cbh * lmax("Z3"), "certified": False,
                     "base_upper": lmax("Z3")}
        else:
            y = yk[t]
            ops = ["EXACT_ZERO" if y["order0_RPV_surviving_BBCL"][k] == 0 else "OPEN" for k in ("QLd", "udd", "LLe")]
            ops.append("OPEN")                   # D5 heavy tower and non-perturbative charge violation
            gauge = {"required_lower": req22, "achievable_upper": c22 * lmax("Z2"), "certified": True,
                     "base_upper": lmax("Z2")}
        ev[t] = {"freeze": {"complete": False}, "operators": ops,
                 "lifetimes": {"lower": {"e_pi": None, "nu_K": None}, "limits": limits},
                 "gauge": gauge, "higgs": {"spectrum_complete": False, "roots_in_band": None}}
    return ev


def run():
    inp = C.load_inputs()
    gp = rge.gauge_probe()
    val3 = rge.validate_buttazzo_planck(3)
    th = thresholds.probe()
    pr = proton.screen()
    yk = yukawa_types.screen_all()
    bd = bhop_dflat.probe()
    hg = higgs.probe()
    replay = json.loads((HERE / "inputs" / "replay_24c.json").read_text())
    ev = evidence(th, yk)
    vd = V.classify(ev)
    rec = V.recommendation(vd)
    tally = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "OPEN", "VERIFIED_PASS")}
    for row in F.GRADES_24C:
        tally[row[2]] += 1
    for row in F.AUDIT:
        tally[row[1]] += 1
    yk_small = {t: {"roots": v["roots"], "counts_24c": v["counts_24c"],
                    "order0_RPV_total": v["order0_RPV_total"],
                    "order0_RPV_surviving_BBCL": v["order0_RPV_surviving_BBCL"],
                    "ops": {op: {"allowed": d["n_allowed_perturbative"], "classes": d["n_sector_classes"],
                                 "min_vev_order": d["min_vev_order"],
                                 "order0": d["order0_classes"],
                                 "order1": d["order1_classes"]}
                            for op, d in v["ops"].items()}} for t, v in yk.items()}
    res = {
        "gauge": {"route_A": gp["route_A"], "route_B": gp["route_B"], "route_A_3loop_SM": gp["route_A_3loop_SM"],
                  "tan_beta_dependence_1e11": gp["tan_beta_dependence_1e11"],
                  "g_str_scan_1e11": gp["g_str_scan_1e11"], "g_str_self_consistent_1e11": gp["g_str_self_consistent_1e11"],
                  "alpha_s_pm1sigma_1e11": gp["alpha_s_pm1sigma_1e11"], "mt_pm1sigma_1e11": gp["mt_pm1sigma_1e11"],
                  "buttazzo_validation_3loop": val3,
                  "claims_24c": inp["claims_24c"]["gauge_rows"]},
        "thresholds": th,
        "proton": pr,
        "operators_22B": yk_small,
        "bhop_dflat": bd,
        "higgs": hg,
        "prereg": prereg(inp),
        "replay_24c": {k: v for k, v in replay.items() if k != "files"},
        "evidence": ev,
        "verdicts": vd,
        "recommendation": rec,
        "findings_24c": [{"label_24c": a, "name": b, "audit_label": c, "basis": d, "note": e}
                         for a, b, c, d, e in F.GRADES_24C],
        "findings_audit": [{"id": a, "label": b, "basis": c, "summary": d} for a, b, c, d in F.AUDIT],
        "severity_tally": tally,
        "next_step_ranking": F.NEXT_STEP_RANKING,
        "next_step": {"computation": "BHOP character-resolved log-scaling coefficients (equivariant fixed-point "
                                     "data of the Z3 x Z3 action) for the XY, U3 and W_R classes in each Kaehler "
                                     "degeneration of the Schoen quotient",
                      "cost": "<= 2 local CPU core-hours plus analysis, $0",
                      "decides": "c_max < 1.53 at g_s <= 1 gives BHOP gauge FAIL (scoped) and stops the M02 route "
                                 "on these vacua"},
    }
    return clean(res)


def build_handoff(r):
    v = r["verdicts"]
    th = r["thresholds"]
    return {
        "track": "Wave 24 Audit X24C",
        "audited_commit": "a52a69b8a7e3fded14c5124961e6089502ddfe5e",
        "base": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "per_target": {t: {"grades": v[t]["grades"], "M02": v[t]["M02"], "gauge_feasibility": v[t]["gauge_feasibility"]}
                       for t in TARGETS},
        "gauge_gate": {"22B": v["m2"]["gauge_feasibility"], "BHOP": v["BHOP"]["gauge_feasibility"],
                       "22B_ell_XY_lower_bound": th["farkas_22B"]["ell_XY_lower_bound_float"],
                       "BHOP_minmax_ell_central_1e11": th["rows"][1]["BHOP_b-3T"]["window_split"]["minmax"]["objective"],
                       "BHOP_minmax_ell_envelope_min": th["scans_1e11"]["c_required"]["BHOP_minmax_min_over_envelope"],
                       "ell_max_Z3_complex1D_gs1": th["ell_max_headline"]["Z3_complex1D_gs1"],
                       "ell_max_Z2_complex1D_gs1": th["ell_max_headline"]["Z2_complex1D_gs1"],
                       "D6_ell_XY_max": r["proton"]["D6_XY"]["ell_XY_max_from_D6"]},
        "offsets_relative_SU2": {f"{row['MS_GeV']:.0e}": [row["relative_SU2"][0], row["relative_SU2"][2]]
                                 for row in r["gauge"]["route_A"]},
        "higgs_MS_max_tb1_3loop_GeV": r["higgs"]["central_3loop"]["MS_max_at_tb1_GeV"],
        "proton_amplitude_bounds": r["proton"]["amplitude_bounds"],
        "D5_max_c5_epi_latticeMax": {f"{row['MS_GeV']:.0e}": row["D5"]["Mstr"]["max_c5_times_Mstr_over_MT"]["max"]["e_pi"]
                                     for row in r["proton"]["rows"]},
        "m7_order0_RPV_surviving": r["operators_22B"]["m7"]["order0_RPV_surviving_BBCL"],
        "severity_tally": r["severity_tally"],
        "recommendation": r["recommendation"],
        "next_step": r["next_step"],
        "core_link_3_C4_M02": "not passed; 22B scoped FAIL recommended, BHOP OPEN",
        "remote_spend_USD": 0, "pushed": False, "pull_request_opened": False,
    }


def write_findings_tsv(r, path):
    lines = ["id\tscope\taudit_label\tlabel_24c\tbasis\tsummary"]
    for i, f in enumerate(r["findings_24c"], 1):
        lines.append(f"F{i:02d}\t24C:{f['name']}\t{f['audit_label']}\t{f['label_24c']}\t{f['basis']}\t{f['note']}")
    for f in r["findings_audit"]:
        lines.append(f"{f['id']}\taudit\t{f['label']}\t-\t{f['basis']}\t{f['summary']}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def main():
    r = run()
    C.dump_json(r, HERE / "results.json")
    C.dump_json(build_handoff(r), HERE / "wave24_handoff.json")
    write_findings_tsv(r, HERE / "findings.tsv")
    if "--figures" in sys.argv:
        import figure
        figure.main(r)
    print(json.dumps({t: r["verdicts"][t]["M02"] for t in TARGETS}, indent=1))
    print(r["recommendation"], r["severity_tally"])


if __name__ == "__main__":
    main()
