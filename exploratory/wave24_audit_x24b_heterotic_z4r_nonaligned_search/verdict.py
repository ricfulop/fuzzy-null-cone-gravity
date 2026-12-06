"""Audit X24B verdict, computed from grades only (erratum 51: flipping a grade flips the verdict).

Grades are PASS / FAIL / OPEN.  The frozen 24B witness criteria are leading-order D-flatness with
rank eight (D1), the exact parity (PARITY), the stabiliser protection of the marked pair (ODD),
and perturbative C2 on the full SM-charged spectrum (C2), on an engine independent of X23F
(SPECTRUM).  F-flatness, small-VEV control, C1, C3, C4 tier B and Link 4 are reported as open
robustness items; they do not enter the frozen witness grade.
"""

WITNESS_KEYS = ("SPECTRUM", "D1", "PARITY", "ODD", "C2")


def grades_from(out):
    sp = out["spectrum"]
    vac = out["vacuum"]
    fi = out["fi_sign"]
    par = out["phases"]["parity"]
    odd = out["phases"]["odd"]
    mas = out["masses"]
    rob = out["robust"]
    g = {}
    g["SPECTRUM"] = "PASS" if (sp["identical_to_x23d"] and sp["identical_to_x23f24b"]
                               and sp["n_states"] == 178 and sp["partner_tori_identical"]) else "FAIL"
    g["D1"] = "PASS" if (fi["witness"]["minus_T_residual_zero"] and vac["abelian_rank"] == 8
                         and vac["unbroken_u1_is_hypercharge"] and vac["stabiliser_complex_dim"] == 15
                         and not vac["sm_charged_vev_fields"]
                         and rob["aligned"]["hidden_offdiag_zero"]) else "FAIL"
    rpv = all(not out["masses"]["operators"][k]["allowed_all_orders_pert"]
              and out["masses"]["operators"][k]["allowed_with_instanton"] == 0
              for k in ("LQD", "LLE", "UDD", "LHu"))
    g["PARITY"] = "PASS" if (par["squares_to_one"] and par["fixes_every_vev_component"]
                             and par["matter_odd"] and par["theta_phase"] in ("0", "1")
                             and all(v == "0" for v in par["anomaly_phases"].values())
                             and all(par["commutes_with"].values())
                             and par["field_phases"]["hb1"] == ["0"] and par["field_phases"]["h1"] == ["0"]
                             and rpv) else "FAIL"
    ops = odd["ops"]["operators"]
    universal = len(set(odd["anomaly_phases"].values())) == 1
    g["ODD"] = "PASS" if (odd["fixes_every_vev_component"] and odd["theta_phase"] == "1/4"
                          and universal and not ops["mu_Hu_Hd"]["allowed_vs_W"]
                          and not ops["QQQL"]["allowed_vs_W"] and not ops["UUDE"]["allowed_vs_W"]
                          and "hb1/h1" not in mas["L_upper"]) else "FAIL"
    r = mas["ranks"]
    exp_sm = 33
    sm = rob["sm_spectrum"]
    g["C2"] = "PASS" if (r["L_upper"] == r["L_lower"] == 5 and r["D_upper"] == r["D_lower"] == 3
                         and mas["numeric"]["L"]["d4_tied_ranks"] == [5]
                         and mas["numeric"]["D"]["d4_tied_ranks"] == [3]
                         and len(sm) == exp_sm and not any(v["hidden_charged"] for v in sm.values())
                         and not mas["L_lower_missing"] and not mas["D_lower_missing"]) else "FAIL"
    g["TIER_A_OPERATORS"] = "PASS" if (g["PARITY"] == "PASS" and rob["T_dot_Y"] == "0"
                                       and rob["kY"] == "5/3") else "FAIL"
    g["FI_SIGN_ROBUST"] = "PASS" if all(rob["support_sign"].values()) else "OPEN"
    g["F_FLAT"] = "OPEN"
    g["SMALL_VEV"] = "OPEN"
    g["C4_TIER_B"] = "OPEN"
    # corrections: Higgs-type fields that are parity odd (the brief expected +1 on all of them)
    odd_higgs = sorted(n for n in ("hb1", "hb2", "hb3", "hb4", "hb5", "hb6", "h1", "h2", "h3", "h4",
                                   "h5", "h6", "deltab1", "deltab2", "deltab3", "delta1", "delta2",
                                   "delta3") if par["field_phases"][n] != ["0"])
    g["corrections"] = odd_higgs
    return g


def compute(g):
    if any(g[k] == "FAIL" for k in WITNESS_KEYS):
        witness = "REFUTED"
    elif any(g[k] == "OPEN" for k in WITNESS_KEYS):
        witness = "OPEN"
    else:
        witness = "CONFIRMED-WITH-CORRECTIONS" if g.get("corrections") else "CONFIRMED"
    model = "REOPEN" if witness.startswith("CONFIRMED") and g["TIER_A_OPERATORS"] == "PASS" else "CLOSED"
    return {"witness": witness,
            "parity": "CONFIRMED" if g["PARITY"] == "PASS" else "REFUTED",
            "auxiliary_lift": "CONFIRMED" if g["ODD"] == "PASS" else "REFUTED",
            "C2_completeness": g["C2"],
            "strict_tier_A_operator_level": g["TIER_A_OPERATORS"],
            "model": model}
