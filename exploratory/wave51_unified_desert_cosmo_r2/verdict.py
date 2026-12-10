"""Frozen Wave 51 Track 1 reducer for unified C1a-N1 evidence (schema v2).

Every pillar decision is computed strictly from numerical evidence and SHA-256
provenance bindings. Schema, model, fingerprint, grid-completeness, or channel
violations fail closed to INVALID_FAIL_CLOSED.
"""
from itertools import product
import json
from math import isclose, isfinite, sqrt
from pathlib import Path
import re

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
FULL, PARTIAL, OBSTRUCTED, INVALID = GATE["verdicts"]
HEX64 = re.compile(r"[0-9a-f]{64}")


def number(value):
    return type(value) in (float, int) and isfinite(value)


def eq(value, target):
    return number(value) and value == target


def between(value, low, high):
    return number(value) and low <= value <= high


def hex64(value):
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def relative_match(a, b, target):
    return (
        all(number(x) for x in (a, b, target))
        and target > 0
        and max(abs(a - b), abs(a - target)) < target * GATE["relative_kinetic_tolerance"]
    )


def evaluate_grid(rows, extent, species_ceiling, expected_r_qd):
    expected = set(product(range(-extent, extent + 1), repeat=3))
    seen = {tuple(row["offsets"]) for row in rows}
    if len(rows) != len(expected) or seen != expected:
        raise ValueError("incomplete or duplicate grid")
    passed = 0
    for row in rows:
        req = (
            "M_U", "M_D", "M_Q", "min_lambda_H", "min_lambda_S",
            "min_lambda_PQ", "max_alpha", "max_yukawa_squared",
            "max_abs_lambda", "inverse_alpha_residual",
        )
        if not all(number(row.get(k)) for k in req):
            continue
        ratio = row["M_Q"] / row["M_D"] if row["M_D"] > 0 else -1.0
        ok = (
            GATE["MU_floor_GeV"] < row["M_U"] < species_ceiling
            and row["M_D"] > 0 and row["M_Q"] > 0
            and isclose(ratio, expected_r_qd, rel_tol=1e-9, abs_tol=1e-12)
            and row["min_lambda_H"] > 0
            and row["min_lambda_S"] > 0
            and row["min_lambda_PQ"] > 0
            and 0 <= row["max_alpha"] < GATE["alpha_limit"]
            and 0 <= row["max_yukawa_squared"] < GATE["perturbative_limit"]
            and 0 <= row["max_abs_lambda"] < GATE["perturbative_limit"]
            and 0 <= row["inverse_alpha_residual"] <= GATE["inv_alpha_residual_max"]
        )
        if ok:
            passed += 1
    return passed


def check_kinetic_scenario(block, expected_fraction, expected_z):
    if not isinstance(block, dict):
        return False
    radau = block.get("Radau")
    lsoda = block.get("LSODA")
    if not isinstance(radau, dict) or not isinstance(lsoda, dict):
        return False
    z_init = block.get("z_initial")
    frac = block.get("initial_doublet_fraction")
    sin_d = block.get("sin_delta")
    sin_req = block.get("sin_delta_required")
    if not (
        number(z_init) and 0 < z_init < 1.0
        and isclose(z_init, expected_z, rel_tol=1e-6, abs_tol=1e-12)
        and number(frac) and isclose(frac, expected_fraction, rel_tol=0.0, abs_tol=1e-12)
        and number(sin_d) and number(sin_req)
        and 0 < sin_d < 1 and isclose(sin_d, sin_req, rel_tol=1e-9, abs_tol=1e-12)
    ):
        return False
    eta_ok = relative_match(radau.get("eta_B"), lsoda.get("eta_B"), GATE["eta_B"])
    neff_r = radau.get("Delta_N_eff")
    neff_l = lsoda.get("Delta_N_eff")
    neff_ok = (
        between(neff_r, *GATE["Neff_range"])
        and neff_r <= GATE["Neff_max"]
        and relative_match(neff_r, neff_l, neff_r)
    )
    return eta_ok and neff_ok


def reduce(evidence):
    try:
        return _reduce(evidence)
    except (TypeError, ValueError, KeyError, OverflowError, AttributeError, ZeroDivisionError):
        return {"verdict": INVALID}


def _reduce(evidence):
    if evidence["schema"] != GATE["schema"] or evidence["model"] != GATE["model"]:
        raise ValueError("wrong schema or model")
    model_hash = evidence["parameter_sha256"]
    if not hex64(model_hash):
        raise ValueError("invalid model fingerprint")
    blocks = [evidence[k] for k in ("rge", "cosmology", "kinetics", "eft")]
    if any(block["parameter_sha256"] != model_hash for block in blocks):
        raise ValueError("cross-model evidence")
    rge, cosmo, kinetic, eft = blocks

    # Species ceilings in BOTH W48 and W49-CINF normalizations
    anchors = GATE["Lambda_sp_anchors"]
    exp_w48 = anchors["W48"] * sqrt(anchors["base_W"] / GATE["W"])
    exp_cinf = anchors["W49_CINF"] * sqrt(anchors["base_W"] / GATE["W"])
    sp_w48 = rge["Lambda_sp_W48"]
    sp_cinf = rge["Lambda_sp_Cinf"]
    if not (number(sp_w48) and number(sp_cinf)
            and isclose(sp_w48, exp_w48, rel_tol=1e-6)
            and isclose(sp_cinf, exp_cinf, rel_tol=1e-6)):
        raise ValueError("species ceiling mismatch")
    tight_species = min(sp_w48, sp_cinf)

    # Check shared mass scales and ratios
    m_s = rge["M_S"]
    m_d = rge["M_D"]
    m_q = rge["M_Q"]
    m_pq = rge["M_PQ_radial"]
    m_phi1 = rge["M_Phi1"]
    m_phi2 = rge["M_Phi2"]
    if not all(number(x) and x > 0 for x in (m_s, m_d, m_q, m_pq, m_phi1, m_phi2)):
        raise ValueError("invalid physical masses")
    r_qd = m_q / m_d
    mass_hierarchy_ok = (
        between(r_qd, *GATE["r_QD_range"])
        and m_s < min(m_d, m_q) <= max(m_d, m_q) < m_pq
        and between(m_phi1, *GATE["M_Phi1_window_GeV"])
        and between(m_phi2 / m_phi1, *GATE["M_Phi2_over_M_Phi1_range"])
    )

    # Grids: verify consistency between nested 2-sigma and 3-sigma boxes
    rows_2 = rge["grids"]["2"]
    rows_3 = rge["grids"]["3"]
    counts = {
        2: evaluate_grid(rows_2, 2, tight_species, r_qd),
        3: evaluate_grid(rows_3, 3, tight_species, r_qd),
    }
    map_3 = {tuple(row["offsets"]): row for row in rows_3}
    if any(map_3[tuple(row["offsets"])] != row for row in rows_2):
        raise ValueError("nested box mismatch")

    # Complete consistent 2-loop RGE coverage + finite threshold matching
    loops = rge["beta_orders"]
    portal = rge["generated_portal"]
    thresh = rge["finite_threshold_matching"]
    portal_ok = (
        isinstance(portal, dict)
        and number(portal.get("beta_lambda_HPQ_fermion_det"))
        and number(portal.get("expected_minus_12_ypq2_yd12_over_16pi2"))
        and portal["beta_lambda_HPQ_fermion_det"] < 0
        and isclose(
            portal["beta_lambda_HPQ_fermion_det"],
            portal["expected_minus_12_ypq2_yd12_over_16pi2"],
            rel_tol=1e-9, abs_tol=1e-30,
        )
    )
    thresh_ok = (
        isinstance(thresh, dict)
        and all(number(thresh.get(k)) for k in (
            "delta_lambda_H_tree", "delta_lambda_H_1loop",
            "delta_mH2_1loop", "delta_mS2_1loop", "delta_tS_1loop",
        ))
        and abs(thresh["delta_lambda_H_1loop"]) > 0
        and abs(thresh["delta_mS2_1loop"]) > 0
    )
    full_running = (
        set(loops) == set(GATE["required_two_loop_sectors"])
        and all(eq(order, 2) for order in loops.values())
        and hex64(rge.get("two_loop_coverage_sha256"))
        and portal_ok
        and thresh_ok
    )

    spectrum_ok = (
        all(eq(rge[key], GATE[key]) for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "N_DW"))
        and rge["PQ"] == GATE["PQ"]
        and rge["E_over_N"] == GATE["E_over_N"]
        and eq(rge["additional_colored_multiplets"], 0)
    )

    axion = cosmo["axion"]
    relic_ok = (
        eq(axion["angle_min"], 0)
        and isclose(axion["angle_max"], GATE["perturbative_limit"] / 4.0, rel_tol=1e-12)
        and between(axion["Omega_h2"], 0.1176, 0.1224)
        and len(axion["scan"]) >= 3
        and axion["scan"][0]["fa_GeV"] <= 1e11
        and axion["scan"][-1]["fa_GeV"] >= 2.5e11
    )

    decay = rge["decay"]
    vl_decay_ok = (
        all(number(decay.get(k)) for k in (
            "y_mix", "y_lo", "y_hi", "margin_lo", "margin_hi", "tau_max_s", "fcnc_ratio"
        ))
        and 0 < decay["y_mix"] < decay["y_lo"] < decay["y_hi"] <= decay["y_lo"] + 1e-5
        and decay["margin_lo"] > 0 >= decay["margin_hi"]
        and 0 < decay["tau_max_s"] < 0.1
        and 0 <= decay["fcnc_ratio"] < 1
    )

    wall = cosmo["wall"]
    wall_keys = ("Delta_V", "T_ann", "T_dom", "T_reh", "tau_S", "pta_ratio_max", "cmb_ratio")
    wall_safe = (
        all(number(wall.get(k)) for k in wall_keys)
        and wall["Delta_V"] > 0
        and wall["T_ann"] > max(0.1, 10.0 * wall["T_dom"])
        and 0 < wall["tau_S"] < 0.1
        and 0 <= wall["pta_ratio_max"] < 1
        and 0 <= wall["cmb_ratio"] < 1
    )
    thermal_phi1_window = number(wall.get("T_reh")) and m_phi1 < wall["T_reh"]

    r1 = (
        full_running and spectrum_ok and mass_hierarchy_ok and thermal_phi1_window
        and counts == {2: 125, 3: 343} and relic_ok and vl_decay_ok
    )

    inf = cosmo["inflation"]
    pq_restoration_ok = (
        number(axion.get("H_star_over_2pi_GeV"))
        and axion["H_star_over_2pi_GeV"] > GATE["fa_GeV"]
    )
    inflation_window = (
        eq(inf["N_star"], GATE["inflation_N"])
        and between(inf["ns"], *GATE["ns_range"])
        and number(inf["r"]) and 0 <= inf["r"] < GATE["r_max"]
        and number(inf["As"]) and abs(inf["As"] - GATE["As_target"]) <= GATE["As_2sigma"]
        and between(inf["beta_iso"], 0, GATE["inflation_beta_iso_max"])
        and number(inf["Lambda_uni"]) and number(rge["M_U"])
        and inf["Lambda_uni"] > max(sp_w48, sp_cinf, rge["M_U"])
        and number(inf.get("mu_3_at_pivot_GeV")) and number(inf.get("mu_HS_at_pivot_GeV"))
    )
    r2 = (
        full_running and counts[2] == 125 and wall_safe
        and inflation_window and pq_restoration_ok and thermal_phi1_window
    )

    # Pillar R3: BOTH empty and equilibrium initial Phi_1 with BOTH Radau and LSODA
    z_reheat = m_phi1 / wall["T_reh"] if number(wall.get("T_reh")) and wall["T_reh"] > 0 else -1.0
    eq_ok = check_kinetic_scenario(kinetic.get("equilibrium_Phi1"), 1.0, z_reheat)
    empty_ok = check_kinetic_scenario(kinetic.get("empty_Phi1"), 0.0, z_reheat)
    r3 = (
        hex64(rge.get("phi1_state_sha256"))
        and kinetic.get("phi1_state_sha256") == rge["phi1_state_sha256"]
        and eq_ok and empty_ok
        and kinetic.get("symmetry") == "Z3_lep"
        and number(kinetic.get("majorana_operator_charge_mod3"))
        and kinetic["majorana_operator_charge_mod3"] != 0
        and eq(kinetic.get("m_beta_beta"), 0)
    )

    # Pillar R4: ALL 7 EFT channels derived cleanly + live AMD-01 gate
    channels = eft["matching"]
    if set(channels) != set(GATE["wilson_channels"]):
        raise ValueError("wrong Wilson schema")
    expected_fields = set(GATE["heavy_fields"])
    derived_channels = {}
    for ch, row in channels.items():
        if not isinstance(row, dict):
            derived_channels[ch] = False
            continue
        terms = row.get("mass_terms")
        if (
            not number(row.get("shift"))
            or not isinstance(row.get("source"), str) or not row["source"].strip()
            or row.get("unit") != GATE["wilson_physical_units"][ch]
            or not isinstance(terms, list) or len(terms) != len(expected_fields)
        ):
            derived_channels[ch] = False
            continue
        seen_fields = set()
        term_sum = 0.0
        terms_ok = True
        for item in terms:
            if not (isinstance(item, dict) and item.get("field") in expected_fields
                    and number(item.get("mass_GeV")) and item["mass_GeV"] > 0
                    and number(item.get("shift"))):
                terms_ok = False
                break
            seen_fields.add(item["field"])
            term_sum += item["shift"]
        derived_channels[ch] = (
            terms_ok
            and seen_fields == expected_fields
            and isclose(term_sum, row["shift"], rel_tol=1e-9, abs_tol=1e-100)
            and any(abs(item["shift"]) > 0 for item in terms)
        )
    all_7_derived = all(derived_channels.values())

    scores = eft["live_scores"]
    expected_scores = set(product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]))
    pairs = {(row["rung"], row["baseline"], row["unit"]): row for row in scores}
    if len(pairs) != len(scores) or not set(pairs) <= expected_scores:
        raise ValueError("duplicate or unexpected score")
    controls = {(row["control"], row["unit"]): row["status"] for row in eft["controls"]}
    expected_controls = {(k, unit): v for k, v in GATE["controls"].items() for unit in GATE["units"]}
    live_ok = (
        eft["bounds_sha256"] == GATE["amd_bounds_sha256"]
        and set(pairs) == expected_scores
        and controls == expected_controls
        and all(row["status"] == "ADMISSIBLE" and number(row["coupled_margin"])
                and row["coupled_margin"] >= 0 for row in scores)
        and all(abs(pairs[rung, base, GATE["units"][0]]["coupled_margin"]
                    - pairs[rung, base, GATE["units"][1]]["coupled_margin"]) < 1e-7
                for rung, base in product(GATE["rungs"], GATE["wilson_bases"]))
    )
    r4 = all_7_derived and live_ok and eq(eft["c_hh"], 0) and eq(eft["c_R2"], 0)

    pillars = {"R1": bool(r1), "R2": bool(r2), "R3": bool(r3), "R4": bool(r4)}
    if all(pillars.values()):
        verdict = FULL
    elif full_running and all_7_derived and (
        counts != {2: 125, 3: 343}
        or not inflation_window
        or not wall_safe
        or not (eq_ok and empty_ok)
        or not live_ok
    ):
        verdict = OBSTRUCTED
    else:
        verdict = PARTIAL

    return {
        "verdict": verdict,
        "pillars": pillars,
        "box_pass_counts": counts,
        "diagnostics": {
            "full_running": full_running,
            "portal_term": portal_ok,
            "finite_threshold_matching": thresh_ok,
            "spectrum": spectrum_ok,
            "mass_hierarchy": mass_hierarchy_ok,
            "thermal_phi1_window": thermal_phi1_window,
            "relic": relic_ok,
            "VL_decay": vl_decay_ok,
            "wall": wall_safe,
            "inflation": inflation_window,
            "pq_restoration_GH": pq_restoration_ok,
            "kinetics_equilibrium": eq_ok,
            "kinetics_empty": empty_ok,
            "all_7_wilson_derived": all_7_derived,
            "derived_channels": derived_channels,
            "live_EFT": live_ok,
        },
    }
