"""Build track17f_handoff.json: every headline number recomputed from the result files, plus the verdicts.

The test suite recomputes `build()` and requires equality with the serialized file, leaf by leaf, so a changed
headline in the handoff (or in a result file) fails the tests.
usage: python3 -s make_handoff.py
"""
from common import HERE, load, save, sha256

THRESH = 0.0027
P_PREF, P_FALSIFY = 0.00135, 0.0228            # dossier v2 wz entry thresholds (one-sided 3 sigma, 2 sigma)
EVENTS = ("GW150914", "GW190519_153544")
ANALYSES = ("primary", "secondary_transient_vetoed")
COMBOS = ("C1", "C2", "C3", "C4", "C5", "C6")
INDEPENDENT = ("C2", "C3", "C4", "C5", "C6")   # dossier v2: independent of the plik high-l reference (C1)
SNS = ("DES-SN5YR", "Pantheon+", "Union3")
DOSSIERS = ("falsifier_dossier_v2.json", "falsifier_dossier_v2_1_addendum.json", "falsifier_dossier_v2_2_addendum.json")


def r6(x):
    return None if x is None else float(f"{x:.6g}")


def echo_headlines():
    res, on = load("echo_results.json"), load("echo_onsource.json")
    inj, nul, bg = load("echo_injections.json"), load("echo_null_controls.json"), load("echo_background.json")
    out = {"background_windows": {ev: bg[ev]["n_windows"] for ev in EVENTS}, "analyses": {}}
    for an in ANALYSES:
        a = {"events": {}, "combined": {}}
        for ev in EVENTS:
            o = on[ev][an]
            if o.get("vetoed"):
                a["events"][ev] = {"vetoed": True}
                continue
            fam = o["families"]["primary"]
            fl = o["attainable_floor"]["primary"]
            rows = inj[ev][an]["rows"]
            prim = [r for r in rows if r["family_for_P"] == "primary"]
            a["events"][ev] = {
                "vetoed": False, "calibration_windows": o["calibration_windows"],
                "P_primary": r6(fam["P"]), "P_primary_CI95": [r6(v) for v in fam["P_CI95"]],
                "count": fam["count"], "n_pool": fam["n_pool"], "searchable_primary_rows": fam["n_rows"],
                "min_row_p": r6(fam["min_row_p"]), "best_row": fam["best_row"],
                "bonferroni_bound": r6(fam["bonferroni"]), "sidak_bound": r6(fam["sidak"]),
                "P_thermal": r6(o["families"]["thermal"]["P"]) if "thermal" in o["families"] else None,
                "familywise_floor_one_row": r6(fl["P_if_onsource_wins_one_row"]),
                "familywise_floor_every_row": r6(fl["P_if_onsource_wins_every_row"]),
                "distinct_row_maximizers": fl["distinct_row_maximizers"],
                "floor_reaches_0p0027": bool(fl["P_if_onsource_wins_one_row"] <= THRESH),
                "null_controls_ks_p": r6(nul[ev][an]["ks_one_sided_p"]), "null_controls_pass": nul[ev][an]["pass"],
                "primary_rows_alpha50_reached": sum(r["alpha_50"] is not None for r in prim),
                "primary_rows_alpha50_le_1": sum(r["alpha_50"] is not None and r["alpha_50"] <= 1.0 for r in prim),
                "min_alpha50_primary": r6(min([r["alpha_50"] for r in prim if r["alpha_50"] is not None], default=None)),
                "false_positive_rate_alpha0_max": r6(max(r["false_positive_rate_alpha0"] for r in rows)),
                "sensitivity_floor_per_row": {r["id"]: [r6(r["alpha_50"]), r6(r["alpha_90"])] for r in rows},
            }
        for fam, c in res["analyses"][an]["combined"].items():
            a["combined"][fam] = {"sidak_two_event": r6(c["sidak_two_event"]), "fisher_p": r6(c["fisher_p"])}
        a["echo_claim"] = res["analyses"][an]["echo_claim"]
        out["analyses"][an] = a
    return out


def cosmo_headlines():
    fits, cal = load("cosmo_fit_results.json"), load("cosmo_calibration_results.json")
    val = load("cosmo_validation_results.json")
    out = {"nuisance_treatment": cal["_settings"]["nuisance_treatment"], "nsim_per_null": cal["_settings"]["nsim"],
           "combinations": {}, "validation_max_abs_chi2_difference": {}}
    for c in COMBOS:
        for sn in SNS:
            k = f"{c}|{sn}"
            f = fits.get(f"{k}|AL_free=True")
            ce = cal.get(k)
            if f is None or "summary" not in f or ce is None:
                continue
            s = f["summary"]
            nulls = ce["nulls"]
            cons = max(max(v["Q_exact"]["p"], v["Q_emulator"]["p"]) for v in nulls.values())
            sp = ce["sup_p"]
            out["combinations"][k] = {
                "Q": r6(s["Q"]), "Q_emulator": r6(ce["Q_emulator"]),
                "sup_p": r6(sp["p"]), "sup_p_95": [r6(v) for v in sp["p95"]], "sup_p_null": ce["sup_p_null"],
                "z_one_sided": r6(sp["z_one_sided"]), "z_95": [r6(v) for v in sp["z_one_sided_95_interval"]],
                "sup_p_conservative": r6(cons), "n_null_points": len(nulls),
                "chibar2_corner_p_approximate": r6(ce["chibar2_corner_approximate"]["p"]),
                "dchi2_LCDM_minus_CPL": r6(s["dchi2_vs_CPL"]["LCDM"]),
                "dchi2_freezing_minus_CPL": r6(s["dchi2_vs_CPL"]["freezing"]),
                "dchi2_thawing_minus_CPL": r6(s["dchi2_vs_CPL"]["thawing"]),
                "dchi2_freezing_minus_thawing": r6(s["dchi2_vs_CPL"]["freezing"] - s["dchi2_vs_CPL"]["thawing"]),
                "w0_wa_CPL": [r6(v) for v in f["CPL"]["w0_wa"]],
                "w0_wa_nonphantom": [r6(v) for v in f["nonphantom"]["w0_wa"]],
                "A_L": {m: r6(f[m]["A_L"]) for m in ("LCDM", "CPL", "nonphantom", "freezing", "thawing")},
            }
    sup = load("cosmo_calibration_supplement.json") if (HERE / "cosmo_calibration_supplement.json").exists() else {}
    for k, row in out["combinations"].items():
        e = sup.get(k)
        if e is None:
            row["supplement_200k"] = None
            continue
        corner = e["full_box"]["Q_exact"]
        others = {n: v["Q_exact"] for n, v in cal[k]["nulls"].items() if n != "Lambda_corner"}
        top = max(others, key=lambda n: others[n]["p"])
        is_sup = bool(corner["p"] >= others[top]["p"])
        best = corner if is_sup else others[top]
        row["supplement_200k"] = {
            "nsim": sup["_settings"]["nsim"], "corner_p": r6(corner["p"]), "corner_p95": [r6(v) for v in corner["p95"]],
            "corner_z": r6(corner["z_one_sided"]), "corner_is_sup": is_sup,
            "sup_p": r6(best["p"]), "sup_p95": [r6(v) for v in best["p95"]],
            "inner_box_corner_p": r6(e["inner_box"]["Q_exact"]["p"]),
            "fraction_cpl_min_on_grid_edge": r6(e["fraction_cpl_min_on_grid_edge"]),
            "exceedances_with_cpl_min_on_grid_edge": e["exceedances_with_cpl_min_on_grid_edge"],
            "p_extrapolated_one_box_step_outward": r6(e["p_extrapolated_one_box_step_outward"])}
    for c, v in (val or {}).items():
        out["validation_max_abs_chi2_difference"][c] = r6(v["max_abs_difference"])
    rob = load("cosmo_robustness_results.json") if (HERE / "cosmo_robustness_results.json").exists() else {}
    out["robustness_dQ_first_order"] = {k: {n: r6(x["dQ_first_order"]) for n, x in v["variants"].items()}
                                        for k, v in rob.items() if not k.startswith("_")}
    return out


def decide(ps):
    """Registered dossier v2 rule for one SN sample, given p per independent combination."""
    if any(p <= P_PREF for p in ps.values()):
        return "A_L-robust preference for phantom crossing (phenomenological; not a detection)"
    if all(p > P_FALSIFY for p in ps.values()):
        return "A_L-robust preference falsified"
    return "undetermined (between 2 and 3 sigma one-sided)"


def cosmo_decisions(cos):
    """Registered rule per SN sample (dossier v2): preference holds A_L-robustly if sup p <= 0.00135 under at least
    one independent combination; falsified if sup p > 0.0228 under every one. Applied to the registered sup p
    (exact-fit Q), to the conservative p (D32), to both 95% Monte Carlo interval ends, and to the 200,000-simulation
    supplement (sup over nulls with the Lambda corner replaced by its supplementary p)."""
    out = {}
    for sn in SNS:
        rows = {c: cos["combinations"][f"{c}|{sn}"] for c in INDEPENDENT if f"{c}|{sn}" in cos["combinations"]}
        if not rows:
            continue
        reg = decide({c: r["sup_p"] for c, r in rows.items()})
        lo = decide({c: r["sup_p_95"][0] for c, r in rows.items()})
        hi = decide({c: r["sup_p_95"][1] for c, r in rows.items()})
        d = {"independent_combinations": sorted(rows), "sup_p": {c: r["sup_p"] for c, r in rows.items()},
             "conservative_sup_p": {c: r["sup_p_conservative"] for c, r in rows.items()},
             "decision": reg,
             "decision_conservative": decide({c: r["sup_p_conservative"] for c, r in rows.items()}),
             "decision_at_95_lower_ends": lo, "decision_at_95_upper_ends": hi,
             "resolved_by_registered_monte_carlo": lo == hi}
        sup = {c: r["supplement_200k"]["sup_p"] for c, r in rows.items() if r.get("supplement_200k")}
        if len(sup) == len(rows):
            d["supplement_sup_p"] = sup
            d["decision_supplement_200k"] = decide(sup)
            lo2 = decide({c: r["supplement_200k"]["sup_p95"][0] for c, r in rows.items()})
            hi2 = decide({c: r["supplement_200k"]["sup_p95"][1] for c, r in rows.items()})
            d["decision_supplement_at_95_lower_ends"] = lo2
            d["decision_supplement_at_95_upper_ends"] = hi2
            d["resolved_by_supplement_monte_carlo"] = lo2 == hi2
        out[sn] = d
    return out


def build():
    ech, cos = echo_headlines(), cosmo_headlines()
    bao = next(e for e in load("falsifier_dossier_v2.json")["entries"] if e["id"] == "bao_desi_z0p934_frozen_lcdm_v2")
    lean = load("lean_verification.json")
    ref, per = load("cosmo_reference.json"), load("cosmo_reference_period_camb.json")
    pe = ech["analyses"]["primary"]["events"]
    holds = [ev for ev in EVENTS if not pe[ev].get("vetoed") and not pe[ev]["floor_reaches_0p0027"]]
    echo_verdict = "PASS" if not holds else "PASS with event HOLD"
    calibrated_indep = sorted({k.split("|")[0] for k in cos["combinations"] if k.split("|")[0] in INDEPENDENT})
    out = {
        "schema": "wave17_track17f_handoff_v1",
        "label": "phenomenological",
        "branch": "research/wave17-track17f-calibrated-echo-cosmo-2026-12-03",
        "dossier_sha256": {d: sha256(HERE / d) for d in DOSSIERS},
        "wording": {
            "echo": "No derived nonzero echo exists within the tested hypothesis class (17E; X17E). The claim is "
                    "conditional: Paper II's projected self-energy Sigma_P has not been computed at a Kerr port. Every "
                    "bank row is a conditional phenomenological injection; the classical matched-port null is "
                    "theory-preferred.",
            "cosmology": "Every phantom statement names its SN sample and carries the A_L treatment (A_L free, flat "
                         "0.6-1.8, profiled). Removing all CMB information is a separate test; it is not run here.",
        },
        "echo": ech,
        "cosmology": cos,
        "cosmology_registered_decisions": cosmo_decisions(cos),
        "bao_z0p934": {"frozen_LCDM_DM_over_rd": r6(bao["frozen_prediction"]["DM_over_rd"]),
                       "sigma_pred": r6(bao["frozen_prediction"]["sigma_pred"]),
                       "desi_dr2_DM_over_rd": r6(bao["current"]["desi_dr2"]["DM_over_rd"]),
                       "desi_dr2_sigma": r6(bao["current"]["desi_dr2"]["DM_over_rd_sigma"]),
                       "residual_sigma": r6(bao["current"]["residual_sigma"]),
                       "falsifier_threshold_abs": r6(bao["falsifier"]["forecast_threshold_abs"])},
        "runnable": runnable(ref, per),
        "lean": {"theorems": lean["theorems"], "warnings": lean["warnings"], "mutations": len(lean["mutations"]),
                 "mutations_killed": lean["mutations_killed"], "axioms_ok": lean["axioms_ok"], "pass": lean["pass"]},
        "verdicts": {
            "task1_long_strain": "PASS",
            "task2_echo": echo_verdict,
            "task2_echo_event_holds": holds,
            "task3_cosmology": "PASS" if calibrated_indep else "HOLD",
            "task3_calibrated_independent_combinations": calibrated_indep,
            "task4_dossier": "PASS",
        },
    }
    return out


def runnable(ref, per):
    """Package reference tests reproduced (value, reference, pass) for every likelihood used in C1-C6."""
    picks = {"plik_lite_TTTEEE": ref["plik_lite"]["TTTEEE"],
             "planck_pr4_lensing": ref["pr4_lensing"]["PlanckPR4Lensing"],
             "camspec_pr4_TTTEEE": ref["camspec_npipe"]["CamSpec_NPIPE_TTTEEE"],
             "act_dr6_lensing_act_baseline_period_camb": per["act_dr6_lensing"]["act_baseline_with_corrections"],
             "act_dr6_lensing_actplanck_baseline_period_camb": per["act_dr6_lensing"]["actplanck_baseline_with_corrections"],
             "act_dr6_lite_TTTEEE_period_camb": per["act_dr6_cmbonly"]["ACT_TTTEEE_lnL"],
             "act_dr6_lite_plus_planck_cut_period_camb": per["act_dr6_cmbonly"]["ACT_plus_PlanckActCut_lnL"],
             "union3": ref["supernovae"]["Union3"]}
    out = {k: {"value": r6(v["value"]), "reference": v["reference"], "pass": v["pass"]} for k, v in picks.items()}
    out["hillipop_lollipop"] = "not attempted"
    return out


if __name__ == "__main__":
    save("track17f_handoff.json", build())
    print("wrote track17f_handoff.json")
