"""Rebuild the numerical tables and optional figures from the pre-amplitude inputs."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from evidence import freeze_grade, higgs_grade, operator_grade
from proton import LIMITS, OBS, proton_diagnostics
from rge.diagnostics import MSTR, SM_INPUTS, controls, higgs_diagnostics, visible_gauge
from selection import (FAMILIES, bhop_broken_roots, bhop_gauge_trace, bhop_rules,
                       check_hypercharge, tetra_gauge_trace, tetra_rules)
from verdict import DESIGN, gauge_grade, lifetime_grade, m02

ROOT = Path(__file__).resolve().parent
FROZEN = json.loads((ROOT / "vacuum_sheets.json").read_text())
FINDINGS = {
    "VERIFIED_PASS": ["design_control_reachability", "historical_rge_and_gut_controls",
                      "primitive_level_one_hypercharge", "marked_operator_charge_arithmetic",
                      "superk_limits_and_lattice", "synthetic_negative_controls"],
    "MAJOR": ["bhop_no_massless_Dflat_singlet_direction",
              "m8_remnant_forbids_both_quark_yukawas",
              "M12_residual_is_not_the_string_scale_threshold"],
    "MINOR": ["historical_top_derivative_is_a_regression_slope",
              "preliminary_365_kt_SK_kaon_update_separate"],
    "OPEN": ["broken_phase_and_complete_spectra", "vacuum_higgs_boundary",
             "two_loop_matching_with_physical_thresholds", "matched_operator_tensors",
             "both_physical_lifetime_envelopes", "derived_falsifier"],
    "CRITICAL": [],
}
OPEN_COMPUTATIONS = {
    "freeze": "Verify Y-preserving broken-phase mass and soft matrices, hidden and five-brane spectrum, and M_c. Estimate 2–8 core-hours for a finite visible-sector matrix pilot once the boundary data exist. Full visible and hidden tower cost unscoped.",
    "higgs": "Determine the matched Higgs mass matrix, tan beta, X_t, ino, heavy Higgs and singlet thresholds. Estimate ≤1 core-hour for the EFT scan once masses and couplings are supplied.",
    "gauge": "Compute charged threshold masses, extra Abelian kinetic matrices and smooth-CY string thresholds. Estimate ≤1 core-hour for EFT running after data. Worldsheet/one-loop determinant or spectral matching computation unscoped and external to this pilot budget.",
    "operators": "Compute normalized N-direction Yukawa and Higgs/lepton soft misalignment, four-field correlators, triplet Green function, X/Y and other broken root propagators, and sfermion/ino mixing. Estimate ≤2 core-hours for a holomorphic map pilot on a marked extension, excluding normalization and towers. Spectral and correlator cost unscoped.",
    "lifetimes": "Match the full flavor, chirality and CP tensors and evolve SMEFT/LEFT with thresholds and matched lattice basis. Estimate ≤2 core-hours for the perturbative translation after the tensors are available.",
}
OPERATOR_SOURCES = {
    "QLd": ("direct quartic or bilinear rotation", "c′ v_N/(√2 M*) plus (ε/μ)Y_d at small mixing"),
    "LLe": ("direct quartic or bilinear rotation", "c v_N/(√2 M*) plus antisymmetrized (ε/μ)Y_e"),
    "udd": ("direct quartic", "c″ v_N/(√2 M*) and antisymmetric down flavors"),
    "LHu": ("Dirac neutrino Yukawa", "ε_i=Yν_iN v_N/√2; soft B_i and H_d–L_i mass² also needed"),
    "QQQL": ("massive triplet, UV contact and VEV dressings", "Σ Y_QQT M_T^−1 Y_TbarQL + UV; gaugino dressing"),
    "uude": ("massive triplet, UV contact and VEV dressings", "Σ Y_ueT M_T^−1 Y_Tbarud + UV; charged higgsino and gaugino dressing"),
    "QQQHd": ("holomorphic or nonholomorphic SUSY-breaking spurions", "requires a negative B−L holomorphic insertion in BHOP"),
    "QueHd": ("holomorphic or nonholomorphic SUSY-breaking spurions", "requires a negative B−L holomorphic insertion in BHOP"),
    "LH_uLH_u": ("Weinberg operator or heavy neutral mixing", "neutrino masses and flavor projection"),
    "LHuHdHu": ("Higgs–lepton effective interactions", "feeds effective bilinear or higher-order Higgs/lepton vertices"),
    "NN": ("Majorana sector", "no holomorphic N-only source in BHOP; N–gaugino mixing independent"),
    "udK": ("Kähler and SUSY-breaking operators", "lepton violation, chirality/spurion dependent"),
    "HH_eK": ("Kähler and SUSY-breaking operators", "lepton violation, chirality/spurion dependent"),
    "QQdK": ("Kähler and SUSY-breaking operators", "baryon violation, chirality/spurion dependent"),
    "duql": ("X/Y and other vector KK modes, RPV squark", "Σ g_L g_R/M_Xn² or λ′ λ″*/m_dR²; basis and flavor required"),
    "qque": ("X/Y and other vector KK modes", "Σ g_L g_R/M_Xn²; kinetic terms and flavor required"),
    "qqql": ("dressed QQQL, vector/contact heavy modes where allowed", "wino/bino/gluino loops and allowed flavor permutations"),
    "duue": ("dressed uude or contact heavy modes where allowed", "match flavor and chirality at sfermion and ino masses"),
    "qqdN": ("heavy vector exchange, sterile-neutrino rotation", "include only after neutral mixing is derived"),
    "uddN": ("heavy vector/other UV exchange and neutral mixing", "include only after neutral mixing is derived"),
    "Yu": ("quark Yukawa control", "flavor basis required"), "Yd": ("quark Yukawa control", "flavor basis required"),
}


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def list_inventory():
    rows = {}
    for name, sheet in FROZEN["sheets"].items():
        if name == "BHOP":
            rules = bhop_rules(sheet)
        elif "representative" in sheet:
            rules = tetra_rules(sheet)
        else:
            continue
        rows[name] = rules
    return rows


def primary_results_status(controls_result, primary):
    scales = DESIGN["controls"]
    reproduced = all(abs(controls_result[k] / scales[k] - 1) <= scales["relative_scale_tolerance"]
                     for k in ("high_loop2_GeV", "high_legacy_pdg_GeV", "split_loop2_GeV"))
    rejected = all(controls_result[k] == "FAIL" for k in
                   ("gut4d_proton_grade", "unsuppressed_proton_grade", "fitted_threshold_grade"))
    grade = primary["grades"]
    proton_grades = (grade["operators"], grade["lifetimes"])
    proton = "FAIL" if "FAIL" in proton_grades else "OPEN" if "OPEN" in proton_grades else "PASS"
    return {"0 design": "PASS" if reproduced and rejected else "FAIL",
            "1 physical vacuum sheets": grade["freeze"], "2 Higgs": grade["higgs"],
            "3 gauge matching": grade["gauge"], "4 operators and lifetimes": proton,
            "5 consequences": "FLAGGED", "6 Link 4 reach": "OPEN", "7 M02": m02(grade)}


def write_operators(rules):
    with (ROOT / "operators.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["vacuum", "operator", "dimension", "holomorphic_or_Fierz_basis",
                         "exact_selection", "min_perturbative_vev_insertions", "sources",
                         "matching_dependence", "compact_coefficient"])
        for name, operators in rules.items():
            for operator, (legs, dimension) in FAMILIES.items():
                rule = operators.get(operator)
                if rule is None:
                    writer.writerow([name, operator, dimension, legs,
                                     "SM singlet zero modes present but heavy N identification OPEN",
                                     "OPEN", *OPERATOR_SOURCES[operator], "OPEN"])
                    continue
                is_bhop = name == "BHOP"
                allowed = rule.get("allowed_by_BminusL_remnant") if is_bhop else rule["allowed_by_full_lattice"]
                if is_bhop:
                    condition = f"(6Y, 3BL)=(0,{rule['3BL']}), B−L charge-3 Higgsing"
                else:
                    condition = ("theta=" + str(rule["theta_charges"]) + " and allowed/total charge classes "
                                 + str(len(allowed)) + "/" + str(len(rule["charge_vectors"])))
                    if name == "m8":
                        condition += ", effective Z3"
                count = rule["min_vev_insertions"]
                order = count if count is not None else ("none in marked VEV expansion" if allowed else "forbidden")
                source, dependence = OPERATOR_SOURCES[operator]
                if not is_bhop:
                    dependence = "Model-specific root/axion-dressed tensor and broken-phase mass matrices"
                writer.writerow([name, operator, dimension, legs, condition, order, source, dependence,
                                 "OPEN" if allowed else "0 by exact remnant"])


def aggregate():
    sheets = FROZEN["sheets"]
    assert check_hypercharge(FROZEN["hypercharge"]["integer_cocharacter"])
    selection = list_inventory()
    gauge_ms = [1e10, 1e11, 1e12]
    gauge_records = [visible_gauge(ms, 1)[0] for ms in gauge_ms]
    alternate_ew = visible_gauge(1e11, 1, sin2=0.23129)[0]
    gauge_replay = visible_gauge(1e11, 1, method="Radau")[0]
    gauge_central = gauge_records[1]
    gauges = {
        "common_visible_only": gauge_records,
        "max_Radau_DOP853_delta_alpha_inverse_at_Mstr":
            max(abs(a-b) for a,b in zip(gauge_replay["alpha_inverse_Mstr"], gauge_central["alpha_inverse_Mstr"])),
        "alternate_PDG_global_sin2_central": alternate_ew["required_delta_relative_SU2"],
        "mixed_tr_6Y_theta": {name: tetra_gauge_trace(sheet) for name,sheet in sheets.items()
                               if "representative" in sheet},
        "BHOP_tr_6Y_3BL": bhop_gauge_trace(sheets["BHOP"]),
        "BHOP_broken_root_classes": bhop_broken_roots(sheets["BHOP"]),
    }
    masses = higgs_diagnostics()
    pd = proton_diagnostics(gauge_ms, MSTR, prefactor_max=3)
    ctrl = controls()
    ctrl["gut4d_proton_grade"] = lifetime_grade(LIMITS, {"e_pi": max(ctrl["gut4d_tau_years"])})
    ctrl["unsuppressed_proton_grade"] = lifetime_grade(LIMITS, pd["rows"][0]["unit_product_years"])
    ctrl["fitted_threshold_grade"] = gauge_grade("fitted", 0, 0.1)
    supported = {}
    for name, sheet in sheets.items():
        if name in DESIGN["comparators"]:
            continue
        # The sheets are incomplete and none of the isolated EFT controls
        # constitutes a demonstrated freeze, operator tensor or Higgs threshold.
        evidence = [
            "OPEN" if selection[name][family].get(
                "allowed_by_BminusL_remnant", selection[name][family].get("allowed_by_full_lattice")
            ) else "EXACT_ZERO"
            for family in selection[name] if family not in {"Yu", "Yd"}
        ]
        gate_grades = {
            "freeze": freeze_grade(sheet["complete"]),
            "operators": operator_grade([*evidence, "OPEN"]),  # uncomputed heavy and soft sources
            "lifetimes": lifetime_grade(LIMITS, pd["physical_lower_envelope_years"]),
            "gauge": gauge_grade("incomplete", None, None),
            "higgs": higgs_grade(None, DESIGN["inputs"]["MS_GeV"]),
        }
        supported[name] = {"grades": gate_grades, "M02": m02(gate_grades), "strict_tier_A": "FAIL",
                           "C2": sheet["C2"], "C3": sheet["C3"],
                           "gauge_diagnostic": "common_visible_only", "string_thresholds_supplied": None,
                           "physical_lower_envelope_years": pd["physical_lower_envelope_years"],
                           "physical_upper_envelope_years": pd["physical_upper_envelope_years"]}
    return {"controls": ctrl, "Higgs": masses, "gauge": gauges, "proton": pd, "operator_rules": selection,
            "per_vacuum": supported, "target_order": DESIGN["targets"], "findings": FINDINGS,
            "severity_tally": {severity: len(findings) for severity, findings in FINDINGS.items()},
            "task_grades": primary_results_status(ctrl, supported[FROZEN["primary"]]),
            "open_computations": OPEN_COMPUTATIONS}


def build_handoff(data):
    grades = Counter(v["M02"] for v in data["per_vacuum"].values())
    ms = data["gauge"]["common_visible_only"][1]
    return {
        "track": "24C", "primary": FROZEN["primary"], "target_order": data["target_order"],
        "design_commit": "fdb499e415e129f18c3b9bfbc77d1b0813d49898",
        "vacuum_sheet_commit": "80df7b164b5ec802da7a52bb38ad20c74d03b1df",
        "per_vacuum": data["per_vacuum"], "verdict_counts": dict(grades),
        "comparators": DESIGN["comparators"], "published_SK90_years": OBS["published_SK90_years"],
        "reinforced_screen_years": LIMITS, "severity_tally": data["severity_tally"],
        "controls": data["controls"], "task_grades": data["task_grades"],
        "gauge_central": ms, "Higgs_proxy_central": data["Higgs"]["3"][4],
        "one_entry_limits": data["proton"]["bounds"],
        "open_computations": data["open_computations"],
        "core_link_3_C4_M02": "PASS" if grades["M02-PASS"] else "OPEN",
        "core_link_4_gate_5": data["task_grades"]["6 Link 4 reach"],
        "conditional_falsifier_slots_added": 0,
        "recommendation": "HOLD BHOP and viable C2-conditional 22B phases pending physical phase and threshold data.",
        "next_computation": "BHOP marked L H_u N holomorphic map projected onto candidate N directions. Estimate ≤2 local CPU core-hours after supply of the marked extension. Metric normalization and soft direction selection are subsequent inputs.",
        "remote_spend_USD": 0, "pushed": False, "pull_request_opened": False,
        "files": ["report.md", "design_gate.json", "vacuum_sheets.json", "operators.tsv",
                  "results.json", "decisions.tsv", "wave24_handoff.json", "reproduce.py", "Certificates.lean",
                  "sources.tsv", "figures/m02_diagnostics.png", "figures/m02_diagnostics.pdf"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--figures", action="store_true")
    args = parser.parse_args()
    data = aggregate()
    write_json(ROOT / "results.json", data)
    write_json(ROOT / "wave24_handoff.json", build_handoff(data))
    write_operators(data["operator_rules"])
    if args.figures:
        from figure import plot
        plot(data)


if __name__ == "__main__":
    main()
