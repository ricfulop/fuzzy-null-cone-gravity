"""Map measured records onto the frozen W42-INV1 criteria. Every key is a conjunction of named checks."""

from fractions import Fraction

from custody import custody_ok, quarantine_ok
from verdict import CRITERIA_1A, CRITERIA_1B, GATE, decide

SPEC_A = GATE["mechanism_1A"]
SPEC_B = GATE["mechanism_1B"]
TH_A = SPEC_A["thresholds"]
TH_B = SPEC_B["thresholds"]
NOISE = 1e-10
LEAN_1A = {
    "A_triality_exact": ("dodecicTrialityNeutral", "quarkQuarticNeutral", "leptonQuarticNeutral"),
    "A_gauge_invariance_exact": ("dodecicHypercharge",),
    "A_B_minus_L_exact": ("dodecicBaryonLepton",),
    "A_proton_dim6_amplitudes_zero": ("protonQQQLForbidden", "protonUUDEForbidden", "fermionParityIsBminusL"),
    "A_certified_gap_positive": ("dodecicNormBound",),
    "A_minimal_order_theorem_certified": ("minimalDegreeTriality", "minimalDegreeBminusL",
                                          "lowDegreeConservesL", "sexticWitness", "dodecicWitness"),
}
LEAN_1B = {"B_analytic_floor_certified": ("stabilizedFloor", "baselineNearCritical", "stringEnergyBounded"),
           "B_gauss_law_exact": ("gaussDimensions",)}


def lean_holds(lean, names):
    return all(n in lean["theorems"] and n in lean["rejected_live_mutations"] for n in names)


def singlet(report):
    return (not any(report["nonzero_commutator_terms"].values())
            and all(c["6Y"] == 0 and c["2T3"] == 0 and len(set(c["colour_weight"])) == 1
                    for c in report["charges"]))


def checks_1a(a, lean):
    rows = {r["kappa"]: r for r in a["spectra"]}
    cert = [rows[k] for k in SPEC_A["kappa_certified"]]
    control = rows[SPEC_A["kappa_control"]]
    rules = a["selection_rules"]
    replay = a["single_family_replay"]
    norm = a["norm_certificate"]
    shifts = a["bilinear_label_shifts"]
    claims = SPEC_A["minimal_order_claims"]
    order = a["minimal_order_enumeration"]
    c = {
        "A_gauge_invariance_exact": {
            "dodecic_colour_weak_commutators_zero_and_neutral": singlet(a["dodecic_invariance"]),
            "quark_quartic_singlet": singlet(a["quartic_invariance"]["quark"]),
            "lepton_quartic_singlet": singlet(a["quartic_invariance"]["lepton"]),
            "sector_hypercharge_zero": a["sector_hypercharge_values"] == [0],
        },
        "A_triality_exact": {
            "H0_and_T_preserve_L_mod_3": all(r["triality_preserved"] for r in rules.values()),
            "T_delta_L_is_3": rules["T"]["delta_L_values"] == [3],
            "H0_delta_L_is_0": rules["H0"]["delta_L_values"] == [0],
            "ground_state_L_mod_3_zero": all(r["ground_L_mod3_weights"][1] == 0 == r["ground_L_mod3_weights"][2]
                                             for r in a["spectra"]),
        },
        "A_B_minus_L_exact": {
            "H0_and_T_preserve_B_minus_L": all(r["B_minus_L_preserved"] for r in rules.values()),
            "ground_state_B_minus_L_zero": all(r["ground_B_minus_L_spread"] == [0, 0] for r in a["spectra"]),
        },
        "A_proton_dim6_amplitudes_zero": {
            "QQQL_and_uude_leave_ground_sector": not any(p["any_monomial_preserves_sector"]
                                                         for p in a["proton_operator_sector_test"].values()),
            "H_commutes_with_Z3_lep": all(r["triality_preserved"] for r in rules.values()),
        },
        "A_U1_L_explicitly_broken": {
            "commutator_H_L_on_ground": all(r["commutator_H_L_on_ground_norm"] >= TH_A["commutator_norm_min"]
                                            for r in cert),
            "T_nonzero_in_sector": a["dodecic_nonzeros_in_sector"] > 0,
        },
        "A_U1_B_explicitly_broken": {
            "commutator_H_B_on_ground": all(r["commutator_H_B_on_ground_norm"] >= TH_A["commutator_norm_min"]
                                            for r in cert),
            "T_delta_3B_is_9": rules["T"]["delta_3B_values"] == [9],
        },
        "A_instanton_channel_nonzero": {
            "ground_expectation_of_T": all(abs(r["instanton_vertex_expectation"])
                                           >= TH_A["instanton_expectation_min_abs"] for r in cert),
            "T_has_the_unit_weak_instanton_charges": a["dodecic_invariance"]["charges"] == [
                {"2T3": 0, "3B": 9, "6Y": 0, "L": 3, "colour_weight": [3, 3, 3]}],
        },
        "A_unique_ground_state": {
            "sector_gap": all(r["sector_gap"] >= TH_A["sector_gap_min"] for r in a["spectra"]),
            "eigen_residual": all(r["ground_residual"] <= TH_A["eigen_residual_max"] for r in a["spectra"]),
            "full_space_gap_bound": all(r["certified_gap_lower_bound"] >= TH_A["certified_gap_min"]
                                        for r in cert),
        },
        "A_certified_gap_positive": {
            "frozen_certificate_bound": all(r["certified_gap_lower_bound"] >= TH_A["certified_gap_min"]
                                            for r in cert),
            "lanczos_free_bound": all(Fraction(r["rigorous_gap_lower_bound"]) >= Fraction(TH_A["certified_gap_min"])
                                      for r in cert),
            "variational_margin_nonnegative": all(r["variational_margin"] >= -NOISE for r in cert),
            "isovector_norms_exact": all(norm[k]["certified"] for k in ("V00", "V01", "V11")),
            "N_T_inequality": norm["N_T_inequality"]["holds"] is True,
            "single_family_gap_exact": (replay["negative_inertia_below_-17/2"] == 1
                                        and replay["negative_inertia_below_-15/2"] == 1
                                        and replay["lepton_gap"] == 1.0),
        },
        "A_zero_bilinear_condensates": {
            "all_bilinears_leave_sector": shifts["leaving_sector"] == shifts["normal_offdiagonal"] + shifts["anomalous"],
            "densities_half": all(r["max_abs_centered_density"] <= TH_A["bilinear_abs_tol"] for r in a["spectra"]),
        },
        "A_kappa0_control_reproduces_W35C1_ward_zero": {
            "instanton_vertex_zero": abs(control["instanton_vertex_expectation"]) <= NOISE,
            "commutators_zero": max(control["commutator_H_L_on_ground_norm"],
                                    control["commutator_H_B_on_ground_norm"]) <= NOISE,
            "ground_energy_three_families": abs(control["ground_energy"]
                                                - a["three_family_ground_energy_reference"]) <= NOISE,
        },
        "A_minimal_order_theorem_certified": {
            "enumeration_matches_claims": (order["Z3_parity_integerB"] == order["Z3_parity_integerB_hypercharge"]
                                           == claims["Z3_lep_fermion_parity_and_integer_B_only"]
                                           and order["plus_B_minus_L"] == order["plus_B_minus_L_hypercharge"]
                                           == claims["with_exact_U1_B_minus_L"]),
            "sextic_witness_gauge_singlet": singlet(a["sextic_invariance"]),
            "dodecic_witness_gauge_singlet": singlet(a["dodecic_invariance"]),
        },
    }
    for key, names in LEAN_1A.items():
        c[key]["lean"] = lean_holds(lean, names)
    return c


def stabilized(b):
    return {r["width"]: r for r in b["designs"]["stabilized"]}


def checks_1b(b, lean):
    stab = stabilized(b)
    widths = SPEC_B["widths"]
    every = [r for rows in b["designs"].values() for r in rows]
    gaps = [stab[w]["neutral_gap"] for w in widths]
    left = [stab[w]["left_chiral_occupation"] for w in widths]
    floor = Fraction(26, 25)
    c = {
        "B_gauss_law_exact": {
            "dimension_formula": all(r["dimension"] == r["gauss_dimension_formula"] for r in every),
            "flavour_blocks_closed": all(r["flavor_blocks"] == 9 for r in every),
        },
        "B_hermitian_exact": {"skew_part_has_no_entries": all(r["hermitian_skew_nonzeros"] == 0 for r in every)},
        "B_gauge_field_dynamical": {
            "electric_field_not_conserved": all(stab[w]["electric_commutator_max"] > 0.1 for w in widths),
            "loop_flux_fluctuates": all(0 < f < 1 for w in widths for f in stab[w]["loop_flux_per_slice"]),
        },
        "B_neutral_gap_floor": {"all_widths": min(gaps) >= TH_B["neutral_gap_floor"]},
        "B_no_monotonic_collapse": {
            "w5_over_w4": stab[5]["neutral_gap"] / stab[4]["neutral_gap"] >= TH_B["saturation_ratio_w5_over_w4_min"],
        },
        "B_charged_threshold_positive": {
            "all_widths": all(stab[w]["charged"]["threshold"] >= TH_B["charged_threshold_min"] for w in widths),
        },
        "B_unitarity": {"all_widths": all(stab[w]["unitarity_entry_max"] < TH_B["unitarity_entry_max"]
                                          for w in widths)},
        "B_transfer_positivity": {"all_widths": all(stab[w]["min_transfer_eigenvalue"] > 0 for w in widths)},
        "B_wall_decoupling": {
            "w4_w5_below_max": max(stab[4]["left_chiral_occupation"], stab[5]["left_chiral_occupation"])
            <= TH_B["left_chiral_occupation_max_w4_w5"],
            "strictly_decreasing": all(x > y for x, y in zip(left, left[1:])),
        },
        "B_analytic_floor_certified": {
            "uniform_bound_equals_26_over_25": all(abs(stab[w]["pure_gauge"]["uniform_lower_bound"] - float(floor))
                                                   <= 1e-12 for w in widths),
            "exact_pure_gauge_gap_above_bound": all(stab[w]["pure_gauge"]["pure_gauge_gap"] >= float(floor) - 1e-12
                                                    for w in widths),
        },
    }
    for key, names in LEAN_1B.items():
        c[key]["lean"] = lean_holds(lean, names)
    return c


def integrity(record, a, b, lean, archived_34, archived_35, flags_35):
    replay = a["single_family_replay"]
    inertia = archived_34["exact_inertia"]
    w34 = {
        "quark_ground_energy": abs(replay["quark_ground_energy"] - archived_34["quark_ground_energy"]) <= 1e-12,
        "inertia_components": (replay["quark_components"] == inertia["components"]
                               and replay["max_component_size"] == inertia["max_component_size"]),
        "negative_inertia": (replay["negative_inertia_below_-17/2"] == inertia["negative_inertia_by_threshold"]["-17/2"]
                             and replay["negative_inertia_below_-15/2"] == inertia["negative_inertia_by_threshold"]["-15/2"]),
        "lepton_and_product_gap": replay["lepton_gap"] == archived_34["lepton_gap"] == archived_34["product_gap"],
    }
    tol = SPEC_B["baseline_w35c1"]["replay_tolerance"]
    rows = []
    for profile, archived in archived_35.items():
        by_width = {r["width"]: r for r in b["designs"][profile]}
        for w, gap in archived["neutral_gap"].items():
            rec = by_width[int(w)]
            rows.append({"profile": profile, "width": int(w),
                         "neutral_gap_error": abs(rec["neutral_gap"] - gap),
                         "threshold_error": abs(rec["charged"]["threshold"] - archived["threshold"][w]),
                         "left_occupation_relative_error":
                             abs(rec["left_chiral_occupation"] - archived["left"][w]) / archived["left"][w]})
    dense = {d["profile"]: d for d in b["dense_check_replay"]}
    dense_ok = all(
        abs(dense[p]["minimum_transfer_eigenvalue"] - archived_35[p]["dense_check"]["minimum_transfer_eigenvalue"])
        <= 1e-12 and dense[p]["unitarity_entrywise_error"] < TH_B["unitarity_entry_max"]
        for p in archived_35)
    w35 = {
        "replay_rows": len(rows) == 6 and all(max(r["neutral_gap_error"], r["threshold_error"],
                                                   r["left_occupation_relative_error"]) <= tol for r in rows),
        "dense_check": dense_ok,
        "w35c1_quartics_conserve_L": flags_35["literal_kinetic_gauge_and_quartics_conserve_onsite_lepton_number"] is True,
    }
    proxy = {
        "policy_flag": GATE["policy"]["fabricated_proxy_spectrum_used"] is False,
        "sector_dimension_from_blocks": a["sector_dimension"] > 0 and a["h0_symmetric"] is True,
        "lanczos_residuals": all(r["ground_residual"] <= TH_A["eigen_residual_max"] for r in a["spectra"]),
        "slab_residuals": all(r["ground_residual"] <= TH_A["eigen_residual_max"]
                              for rows_ in b["designs"].values() for r in rows_),
        "lean_clean": lean["warnings"] == 0 and lean["sorry"] == 0,
    }
    detail = {
        "custody_task0_frozen": {"task0": custody_ok(record)},
        "quarantine_clean": {"not_ancestors": quarantine_ok(record)},
        "w34c_onsite_mirror_replayed": w34,
        "w35c1_slab_baseline_replayed": w35,
        "no_fabricated_proxy": proxy,
    }
    return detail, rows


def collapse(detail):
    return {key: all(v is True for v in checks.values()) for key, checks in detail.items()}


def assemble(record, a, b, lean, archived_34, archived_35, flags_35):
    detail_i, replay_rows = integrity(record, a, b, lean, archived_34, archived_35, flags_35)
    detail_a = checks_1a(a, lean)
    detail_b = checks_1b(b, lean)
    assert set(detail_a) == set(CRITERIA_1A) and set(detail_b) == set(CRITERIA_1B)
    evidence = collapse(detail_i) | collapse(detail_a) | collapse(detail_b)
    return {"evidence": evidence, "verdict": decide(evidence),
            "checks": {"integrity": detail_i, "1A": detail_a, "1B": detail_b},
            "w35c1_replay_rows": replay_rows}
