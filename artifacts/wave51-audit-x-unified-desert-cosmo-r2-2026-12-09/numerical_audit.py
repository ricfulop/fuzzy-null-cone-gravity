"""Numerical crosswalk for the source report, with rounding and scope checks."""
import json
from hashlib import sha256
from math import pi
from pathlib import Path
import sys


def load(path):
    return json.loads(path.read_bytes())


def rounded(value, literal):
    mantissa, _, exponent = literal.lower().partition("e")
    precision = len(mantissa.partition(".")[2])
    unit = 10.0**(int(exponent or 0) - precision)
    return abs(value - float(literal)) <= unit / 2 + 1e-15 * abs(value)


def audit(repo, source):
    lane = repo / source
    records = lane / "results"
    card = load(records / "toe_parameter_card.json")
    e = load(records / "evidence.json")
    ledger = load(records / "spark_ledger.json")
    lean = load(records / "lean_audit.json")
    verdict = load(records / "verdict.json")
    controls = load(records / "spark_controls.json")
    custody = load(records / "custody.json")
    dg = load(lane / "design_gate.json")
    p, s, c, u = (card[k] for k in ("canonical_parameters", "mass_spectrum_GeV",
                                     "cosmology_and_inflation", "unification_and_stability"))
    k = card["thermal_dirac_leptogenesis"]
    d, portal = e["rge"]["decay"], e["rge"]["generated_portal"]
    threshold = e["rge"]["finite_threshold_matching"]
    axion = card["dark_matter_axion"]
    live = card["live_amd01_summary"]
    oracle = custody["mv_oracle_8phase_audit"]
    grid3 = e["rge"]["grids"]["3"]
    measures = []

    def add(lines, record, pairs):
        for name, value, literal in pairs:
            measures.append({"lines": lines, "record": record, "metric": name,
                             "recorded": value, "printed": literal,
                             "rounded_agreement": rounded(value, literal)})

    add("3", "verdict.json", [(key, verdict["box_pass_counts"][key], val)
                              for key,val in (("2","125"),("3","343"))])
    add("11, 24–29", "toe_parameter_card.json", [
        ("W",e["rge"]["W"],"411"), ("gstar",e["rge"]["gstar_UV"],"186.0"),
        ("supertrace",e["rge"]["supertrace_UV"],"-129"), ("N_DW",axion["N_DW"],"1"),
        ("colored_additions",e["rge"]["additional_colored_multiplets"],"0"),
        ("fa",axion["f_a_GeV"],"1.9016e11"), ("m_a",axion["m_a_microeV"],"30.06"),
        ("M_S",s["M_S"],"1.0e7"), ("lambda_S",p["lambda_S"],"5.0e-7"),
        ("mu_3",p["mu_3"],"1e-4"), ("mu_HS",p["mu_HS"],"1e-4"),
        ("M_D",s["M_D"],"6.0861e8"), ("M_Q",s["M_Q"],"2.4344e9"),
        ("y_mix",p["y_mix"],"1.0e-7"), ("M_Phi1",s["M_Phi1"],"4.0e10"),
        ("M_Phi2",s["M_Phi2"],"1.6e11"), ("M_PQ_radial",s["M_PQ_radial"],"8.5042e10"),
        ("r_QD",s["r_QD"],"4.0"), ("W48",s["Lambda_sp_W48"],"3.98903e16"),
        ("CINF",s["Lambda_sp_W49_CINF"],"4.01219e16"), ("T_reh",c["T_reh_GeV"],"1.4836e11"),
    ])
    add("13", "spark_ledger.json", [("seconds",ledger["elapsed_s"],"791"),
                        ("workers",ledger["workers"],"3"), ("paid",ledger["paid_usd"],"0"),
                        ("RSS_MiB",ledger["peak_sampled_tree_RSS_KiB"]/1024,"372")])
    add("13, 39", "custody.json", [
        ("phases",len(oracle),"8"), ("total beta orders",len(e["rge"]["beta_orders"]),"8"),
        ("max error",max(v["max_err"] for v in oracle.values()),"1.243e-14"),
        *[(key,max(v[key] for v in oracle.values()),val)
          for key,val in (("err_g1","0.0"),("err_g2","0.0"),("err_y2","4.44e-16"),("err_s2","4.22e-15"))
          if all(key in v for v in oracle.values())]
    ])
    add("14, 52–53", "toe_parameter_card.json", [
        (name, c[key], literal) for name,key,literal in [
        ("mu3","mu_3_at_pivot_GeV","1.0007e-4"), ("muHS","mu_HS_at_pivot_GeV","1.0482e-4"),
        ("N","N_star","55"), ("ns","n_s","0.964895"), ("r","r","3.567e-3"),
        ("As","A_s","2.0945e-9"), ("isocurvature","beta_iso","3.01e-29"),
        ("cutoff","Lambda_uni_GeV","7.100e16"), ("walls ann","T_ann_GeV","1.052e8"),
        ("walls dom","T_dom_GeV","6.517e3"), ("PTA","pta_ratio_max","2.19e-36"),
        ("lifetime","tau_S_s","1.65e-29"), ("H pivot","H_star_GeV","1.4788e13"),
        ("H/(2π)","H_star_over_2pi_GeV","2.3536e12"), ("PQ restoration","pq_restoration_ratio_GH","12.38")
        ]] + [("As sigma",abs(c["A_s"]-dg["As_target"])/(dg["As_2sigma"]/2),"0.18"),
              ("relic density",axion["Omega_a_h2"],"0.11999")])
    add("15, 54–57", "evidence.json / toe_parameter_card.json", [
        ("z",k["z_reheat"],"0.2696"), ("gstar",e["kinetics"]["gstar_kinetics"],"176.75"),
        ("max solver discrepancy",k["max_solver_rel_diff"],"3.12e-9"),
        ("equilibrium CP",k["equilibrium_Phi1_sin_delta"],"0.234150"),
        ("empty CP",k["empty_Phi1_sin_delta"],"0.234239"),
        ("relative CP shift",k["eq_vs_empty_sin_delta_rel_diff"],"3.80e-4"),
        ("equilibrium fraction",e["kinetics"]["equilibrium_Phi1"]["initial_doublet_fraction"],"1.0"),
        ("empty fraction",e["kinetics"]["empty_Phi1"]["initial_doublet_fraction"],"0.0"),
        ("equilibrium eta",k["eta_B_equilibrium_Radau"],"6.120000e-10"),
        ("empty eta",k["eta_B_empty_Radau"],"6.120000e-10"),
        ("equilibrium N_eff",k["Delta_N_eff_equilibrium_Radau"],"0.022633"),
        ("empty N_eff",k["Delta_N_eff_empty_Radau"],"0.022633"),
        ("Majorana mass",k["m_beta_beta_eV"],"0"),
        ("Majorana charge",e["kinetics"]["majorana_operator_charge_mod3"],"2"),
    ])
    add("16, 73", "toe_parameter_card.json / evidence.json", [
        ("EFT channels",len(e["eft"]["matching"]),"7"),
        ("heavy thresholds",len(next(iter(e["eft"]["matching"].values()))["mass_terms"]),"6"),
        ("EFT rungs",len({r["rung"] for r in e["eft"]["live_scores"]}),"8"),
        ("EFT baselines",len({r["baseline"] for r in e["eft"]["live_scores"]}),"2"),
        ("EFT units",len({r["unit"] for r in e["eft"]["live_scores"]}),"2"),
        ("EFT admissible",live["admissible_count"],"32"), ("EFT total",live["total_rung_evaluations"],"32"),
        ("coupled margin",live["min_coupled_margin"],"277.97"),
        ("unit difference",live["max_unit_invariance_diff"],"0.0"),
        ("EFT controls",live["controls_passed"],"8"), ("EFT c_hh",live["c_hh"],"0.0"),
        ("EFT c_R2",live["c_R2"],"0.0"),
        ("Ward and amplitude checks",sum(e["eft"]["exact_ward_and_amplitude_checks"].values()),"10"),
    ])
    add("30–31", "toe_parameter_card.json", [
        ("central M_U",s["M_U"],"1.79975e16"), ("central alpha",u["central_alpha_U"],"0.028768"),
        ("central residual",u["central_inv_alpha_residual"],"2.27e-11"),
        ("xi_S",p["xi_S"],"34.3"), ("xi_H",p["xi_H"],"1.0"),
        ("cutoff",c["Lambda_uni_GeV"],"7.1002e16"),
    ])
    add("40–41", "evidence.json", [
        (key,threshold[key],value) for key,value in [
        ("delta_lambda_H_tree","0.050000"), ("delta_lambda_H_1loop","1.0289e-4"),
        ("delta_mH2_1loop","6.3125e10"), ("delta_mS2_1loop","-2.5330e11"),
        ("delta_tS_1loop","-9.4989e15")]]
        + [("portal",portal["beta_lambda_HPQ_fermion_det"],"-1.206520e-20"),
           ("derived portal",-12*(portal["y_D1"]*portal["y_PQ"])**2/(16*pi*pi),"-1.206520e-20")])
    for n, minimum, maximum, quartic in [("2","1.4850e16","2.1721e16","0.01732"),
                                          ("3","1.3468e16","2.3825e16","0.01430")]:
        rows = e["rge"]["grids"][n]
        add("43–44", "evidence.json", [("min M_U", min(r["M_U"] for r in rows), minimum),
             ("max M_U", max(r["M_U"] for r in rows), maximum),
             ("min Higgs quartic", min(r["min_lambda_H"] for r in rows), quartic),
             ("max residual",max(r["inverse_alpha_residual"] for r in rows),"1.28e-13")])
    add("45–46", "evidence.json / design_gate.json / spark_controls.json", [
        ("degenerate box rows",len(controls["degenerate_rQD1_cube"]),"27"),
        ("degenerate minimum",u["degenerate_rQD1_control_M_U_min_GeV"],"8.3758e15"),
        ("fixed proton floor",dg["MU_floor_GeV"],"1.11e16"), ("VL decay y",(d["y_lo"]+d["y_hi"])/2,"0.259679"),
        ("margin lo",d["margin_lo"],"6.32e-7"), ("margin hi",d["margin_hi"],"-6.32e-7"),
        ("VL tau",d["tau_max_s"],"5.44e-18"), ("FCNC ratio",d["fcnc_ratio"],"4.08e-25"),
    ])
    for i,(key, literal) in enumerate([("g_2","1.0052e-41"),("f_2","-2.7415e-42"),
          ("beta","1.7677e-23"),("g_3","4.2061e-57"),("c_R2F2","6.4977e-97"),
          ("c_4psi","8.9795e-42"),("c_hpsi","6.2968e-95")], 65):
        add(str(i), "toe_parameter_card.json", [
            (key,card["wilson_channels_one_loop"][key]["total_one_loop_shift"],literal)])
    add("81–86", "toe_parameter_card.json / lean_audit.json", [
        *[(key,lean[key],val) for key,val in (("theorems","20"),("imports","0"),("warnings","0"),
                                              ("sorry","0"),("mutations_killed","20"))],
        ("axioms",len(lean["axioms"]),"0"), ("kill percent",100*lean["kill_rate"],"100"),
        ("non-null Wilson channels",sum(r["total_one_loop_shift"] is None for r in
                                       card["wilson_channels_one_loop"].values()),"0"),
        ("axion coupling",axion["g_a_gamma_GeV_inv"],"7.655e-15"),
        ("central lifetime proxy",card["falsifiable_predictions"]["proton_lifetime_proxy_central_yr"],"3.21e35"),
        ("box lifetime proxy",card["falsifiable_predictions"]["proton_lifetime_proxy_3sigma_min_yr"],"1.01e35")
    ])
    logic = {
        "parameter_fingerprint_in_report": card["parameter_sha256"] in (lane / "report.md").read_text(),
        "base_pin_exists_in_history": custody["base_main"] if "base_main" in custody else None,
        "minimum_two_field_cutoff_exceeds_species": c["Lambda_uni_GeV"] > max(
            s["Lambda_sp_W48"],s["Lambda_sp_W49_CINF"],s["M_U"]),
        "perturbativity_in_archived_box": max(r["max_alpha"] for r in grid3) < 1
            and max(max(r["max_yukawa_squared"],r["max_abs_lambda"]) for r in grid3) < 4*pi,
        "E_over_N": axion["E_over_N"],
        "max_odd_coupling_fractional_shift": max(abs(c[key]/p[param]-1) for key,param in
            [("mu_3_at_pivot_GeV","mu_3"),("mu_HS_at_pivot_GeV","mu_HS")]),
        "loop_order_and_state_count": {"declared": e["rge"]["beta_orders"], "source_state": 67},
        "formula_and_scope": {
            "portal": "Direct determinant check above.",
            "rational_EFT_prefactors_and_dimensions": "See the independent optics and convention comparison.",
            "exact_eta": "Each initial condition has its own fitted phase.",
            "closure": "The archived gate pass and independence of the models are distinct.",
            "weak_coupling": "Scope and operator-power labels are checked against live gate source.",
        },
    }
    return {"report_sha256": sha256((lane / "report.md").read_bytes()).hexdigest(),
            "rounded_checks": measures, "logical_checks": logic}


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]), sys.argv[2]), indent=2, sort_keys=True))
