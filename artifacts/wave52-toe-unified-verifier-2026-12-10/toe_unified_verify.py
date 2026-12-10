"""Rebuild the Schema v4 card and cross-bind it to all registered evidence."""
from argparse import ArgumentParser
import gzip
import json
import math
from pathlib import Path
import subprocess

from verdict import DESIGN, HERE, PASS, canonical, close, digest, evaluate, finite_tree, parse, read_sources, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
MP = 2.43536e18
MATTER_PIN = "e1a5371acde35916647287d1f7bb888ba358bde7"
QCD_PIN = "7f5f462786a04225082089cbafa173549769e640"
QCD_LANE = "exploratory/wave46_desert_bridge_gluons_to_planck"
TRANSPORT = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"
REPAIR_SETS = {"F0", "F1", "F2", "F3", "F123"}


def blob(commit, path, repo=REPO):
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def payload(sources, archive, fresh=None):
    r5 = sources["desert"]
    r5_card = sources["desert_card"]
    horizon = sources["horizon"]
    h1, h2, h3, scale = (horizon[key] for key in ("h1", "h2", "h3", "scale"))
    rge, kinetics, eft = (r5[key] for key in ("rge", "kinetics", "eft"))
    species = r5_card["uv_spectrum"]
    provenance = {pr: {"commit": commit, "pr": int(pr),
                       "source_keys": sorted(k for k, v in DESIGN["sources"].items() if v["pr"] == int(pr))}
                  for pr, commit in DESIGN["prs"].items()}

    matter_path = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/results/eft.json"
    matter_raw = blob(MATTER_PIN, matter_path)
    proton = parse(matter_raw)["proton"]
    require(proton["Weyl_components"] == 48 and proton["tensor_count"] == 2*48**2
            and sum(proton["charge_histogram_6Y_3B_L"].values()) == 4608
            and all(v == 0 for v in proton["projection_nonzero_counts"].values())
            and all(v == 0 for v in proton["anomaly_traces"].values()), "SM48 exact proton and anomaly checks")
    require(kinetics["m_beta_beta"] == 0 and kinetics["majorana_operator_charge_mod3"] == 2 and
            r5_card["model_type"] == "pure Dirac", "Dirac selection")
    b, f, w = (species[k] for k in ("UV_bosonic_dof", "UV_fermionic_dof", "W"))
    charges = r5["parameters"]["PQ_charges"]
    require((w, b+7*f/8, b-f, abs(charges["D1L"]-charges["D1R"])) == (411, 186, -129, 1),
            "UV spectrum arithmetic")
    for key, expected in (("W", w), ("gstar_UV", b+7*f/8), ("supertrace_UV", b-f), ("N_DW", 1)):
        require(species[key] == rge[key] == expected, "shared spectrum " + key)
    require(scale["W"] == w and scale["g_uv"] == species["gstar_UV"], "Horizon spectrum")
    w48, cinf = species["Lambda_sp_W48"], species["Lambda_sp_Cinf"]
    close(scale["canonical"], w48, "Horizon W48 ceiling")
    close(scale["prior"], cinf, "Horizon C-infinity ceiling")
    close(scale["lambda_GeV"]["292"], w48*math.sqrt(411/292), "W292 to W411 ceiling")
    old_area = sources["horizon_design"]["h1"]["audit_area_min"][1]
    close(scale["A_min"]["411"], 32*math.pi**2*(MP/w48)**2, "W48 area floor")
    require(old_area == math.ceil(32*math.pi**2*(MP/cinf)**2) == 1163623 < scale["A_min"]["411"] < 2**21, "Horizon area floor hierarchy")

    rotations = sources["horizon_audit_page"]
    require(len(rotations) == 4 and all(len(x["rotated"]) == 32 for x in rotations), "Page rotation coverage")
    signals, signed_intervals = [], []
    for row in rotations:
        signed = []
        for trial in row["rotated"]:
            diffs = [a-b for a,b in zip(trial["full"], trial["control"], strict=True)]
            signal = max(map(abs, diffs))
            close(trial["signal"], signal, "Page ablation")
            close(trial["step7_delta"], diffs[7], "signed step 7")
            signals.append(signal)
            signed.append(diffs[7])
        require(min(signed) < 0 < max(signed), "Page step-7 sign variation")
        signed_intervals.append([min(signed), max(signed)])
    require(min(signals) > 1e-6, "Page rotation signal floor")
    count = next(row for row in h1["counting"] if row["W"] == w)
    close(count["c_log"], -1.500005, "entropy logarithm", rel=1e-6)

    regge_rows = h2["regge"]["rows"]
    slope = max(max(r["local_slopes"]) for r in regge_rows)
    require(len(regge_rows) == 24 and slope <= 1.998067, "registered Regge bounds")
    audit_regge = sources["horizon_audit_regge"]["rows"]
    mixed = {name: max(max(r["slopes"]) for r in audit_regge if r["sector"] == sector)
             for name, sector in (("central_photon", "hh_g_psipsi"),
                                  ("central_fermion", "hh_g_psipsi_central_fermion"))}
    require(mixed["central_photon"] <= 1.50058 and mixed["central_fermion"] < 1.252375,
            "omitted mixed Regge sectors")
    require(eft["bounds_sha256"] == h3["gate"]["bounds_sha256"] ==
            sources["cinf_eft"]["sha256"] == DESIGN["amd_bounds_sha256"], "shared AMD-01 bounds")
    require(eft["c_hh"] == eft["c_R2"] == 0, "protected Wilson coefficients")
    smooth = sources["e1"]
    pw = smooth["linear_pw"]
    require(smooth["kernel"]["c_hh_strict"] == smooth["kernel"]["c_R2"] == 0
            and pw["resolved_linear_negatives"] == 0 and pw["min_eigenvalue_plus_10err"] > 0
            and pw["entries_checked"] == 72846, "registered smooth 4-point partial waves")
    checks = {}
    for name, sectors in h2["five"]["checks"].items():
        checks[name] = max(value for sector in sectors.values() for series in sector.values() for value in series)
    require(set(checks) == {"bms_double_soft", "collinear", "permutation", "soft_cachazo_strominger",
                            "soft_low", "soft_weinberg", "ward_diffeo", "ward_u1"},
            "five-point check coverage")
    require(max(checks.values()) < 1e-6 and checks["ward_diffeo"] == checks["ward_u1"] == 0,
            "five-point residuals")
    psd_blocks = sum(len(r["blocks"]) for r in h2["four"]["fixed"])
    require(psd_blocks == 50, "registered KLT block count")

    horizons = {float(alpha): row["root_gev_250"] for alpha,row in sources["e1"]["species"]["horizons"].items()}
    horizons.update({row["result"]["alpha"]: row["result"]["roots"][-1]["root"]
                     for row in sources["species_roots"]["rows"]})
    root_rows = [{"alpha": a, "sector_W": 292, "mass_GeV": m, "mass_over_MP": m/MP,
                  "collision_energy_over_MP": m/MP*math.sqrt(a)} for a,m in sorted(horizons.items())]
    last = root_rows[-1]
    require(last["alpha"] == 1000.5 and abs(last["mass_over_MP"]-.00431) < 5e-6,
            "A13 extended horizon")
    trans = sources["cinf_delay"]["transplanckian_sub_ceiling"]
    close(trans["energy_max"], 20, "registered trans-Planckian endpoint")
    audit = sources["eikonal_audit"]["p2"]
    box = audit["box"]
    variants = audit["regulator"]["variants"]
    require(box["w48_anchor_min_delay_iter_sub_plus_err"] < 0 and
            box["remainder_vs_2pm_rel_max"] > .5 and box["im_remainder_scaled_max"] > 1e-9 and
            variants["nonuniversal"]["min_delay_plus_err"] < 0 and
            variants["ir_mu2_1e-4"]["min_delay_plus_err"] < 0, "registered eikonal amendments")

    def rge_pass(row):
        return (1.11e16 < row["M_U"] < w48 and row["min_lambda_H"] > 0 and
                row["min_unit_sphere_V4_lower_bound"] > 0 and row["max_yukawa_squared"] < 4*math.pi)

    grids = {}
    for sigma, total in (("2",125),("3",343)):
        rows = sources["desert_boxes"][sigma]
        coords = {tuple(r["offsets"]) for r in rows}
        step = int(sigma)
        require(len(rows) == len(coords) == total and
                all(len(x) == 3 and all(type(s) is int and abs(s) <= step for s in x) for x in coords),
                "RGE grid coverage")
        grids[sigma] = {"passes": sum(map(rge_pass, rows)), "total": total}
        require(grids[sigma]["passes"] == total, "RGE grid closure")
    controls = rge["controls"]["degenerate_rQD1_cube"]
    require(len(controls) == 27 == len({tuple(row["offsets"]) for row in controls}) and
            all(row["r_QD"] == 1 and row["M_U"] < 1.11e16 for row in controls), "r_QD degeneracy control")
    repairs = sources["desert_repairs"]["sets"]
    require(set(repairs) == REPAIR_SETS and all(r["physical_counterfactual_complete"] is True and
            r["verdict"] == r5_card["verdict"] for r in repairs.values()), "Desert F0 through F123")
    require(set(sources["horizon_audit"]["evidence"]["repairs"]) == REPAIR_SETS and
            set(sources["horizon_audit"]["evidence"]["repairs"].values()) == {"HORIZON_5PT_R3_VERIFIED"},
            "Horizon F0 through F123")
    require(len(eft["live_scores"])+len(eft["live_scores_2x"]) == 72 and len(eft["controls"]) == 8 and
            all(r["status"] == "ADMISSIBLE" for r in eft["live_scores"] + eft["live_scores_2x"]) and
            all(r["status"] in ("EXCLUDED", "INVALID") for r in eft["controls"]), "Desert AMD-01 controls")
    off = sources["audit_kinetics"]["RIS_crossed_CP_normalized"]
    axion = r5_card["dark_matter_axion"]
    inf = sources["audit_inflation"]["baseline"]
    sp = sources["audit_spurion"]
    fcnc = max(value for channel, row in sp["fcnc"].items()
               for value in row["bounds_ratios" if channel == "Z_mix" else "tree_C4_reference_ratios"].values())
    require(0 < off["sin_delta_fit"] <= 1 and 0 < off["three_gen"]["Delta_N_eff_FD"] < .17 and
            fcnc < 1.93e-23, "coupled audit phase, radiation, and flavour")
    require(axion["N_DW"] == species["N_DW"] and axion["f_a_GeV"] == r5["parameters"]["f_a"],
            "axion species-invariant binding")

    moon = sources["moonshot"]
    w4 = moon["mechanisms"]["w4"]["traps_fired"]
    require(moon["labels"]["w1"] == moon["labels"]["w2"] == "OBSTRUCTED" and
            all(w4[key] for key in ("graviton_loop", "eternal_inflation", "non_circularity")),
            "moonshot quarantine")
    edge = h1["theorem_a"]["uv_edge_norm_high"]
    require(h1["theorem_a"]["identity_residual_max"] < 1e-12 and edge > 100, "finite-shell UV edge")
    qcd_path = QCD_LANE + "/report.md"
    qcd = blob(QCD_PIN, qcd_path)
    require(b"0.25" in qcd, "QCD low-energy context")
    card = {
        "schema": 4, "track": DESIGN["track"], "baseline": DESIGN["baseline"],
        "model": r5_card["model"], "model_type": r5_card["model_type"],
        "canonical_parameters": r5["parameters"],
        "parameter_sha256": r5["parameter_sha256"],
        "uv_spectrum": species, "provenance": provenance,
        "calibration": {"MP_GeV": MP, "SM48_W": 292, "unified_W": 411, "W48_W411_GeV": w48,
                        "Cinf_W411_GeV": cinf, "W48_W292_GeV": scale["lambda_GeV"]["292"],
                        "Cinf_W292_GeV": cinf*math.sqrt(411/292)},
        "regulators": {"Paper I": "finite-matrix nonlinear product and dynamics",
                       "Paper II": "continuum/Gaunt projected nonlinear product and dynamics",
                       "RG k": "energy scale of the running couplings",
                       "cavity k(A)": "integer area-scaled quantum-group level",
                       "relation": "distinct definitions, no regulator identification"},
        "pillars": {
            "1_INV1": {"exact_proton": proton, "delta_B_nonzero_overlaps": 0,
                       "symmetry": "Z3_lep x U(1)_(B-L)", "m_beta_beta": kinetics["m_beta_beta"],
                       "matter_source": {"commit": MATTER_PIN, "pr": 83, "path": matter_path,
                                         "sha256": digest(matter_raw)},
                       "IR_gluon_context": {"energy_GeV": .25, "commit": QCD_PIN, "path": qcd_path,
                                            "sha256": digest(qcd), "scope": "Confining QCD context below the perturbative domain"}},
            "2_Horizon_Page": {"W": w, "inherited_A_min_ellP2": old_area,
                               "recalibrated_W48_A_min_ellP2": scale["A_min"]["411"],
                               "first_counting_area_ellP2": 2**21, "c_log": count["c_log"],
                               "rotation": h1["rotation"], "rotated_Page_signal_count": len(signals),
                               "min_rotated_Page_signal": min(signals), "step7_signed_intervals": signed_intervals,
                               "scope": "Projected compact defects scale as A^-2. Boost leakage persists. The raw cell eigenbasis affects the signed step-7 Page response."},
            "3_Scattering": {"Cinf_4pt_partial_wave_entries": pw["entries_checked"],
                             "Cinf_4pt_resolved_linear_negatives": pw["resolved_linear_negatives"],
                             "Cinf_4pt_error_enlarged_minimum": pw["min_eigenvalue_plus_10err"],
                             "KLT_det": "1/72", "exact_PSD_blocks": psd_blocks,
                             "five_point_residual_maxima": checks, "double_Regge_rows": len(regge_rows),
                             "double_Regge_max_local_slope": slope, "omitted_sector_max_slopes": mixed,
                             "c_hh": eft["c_hh"], "c_R2": eft["c_R2"],
                             "AMD01_bounds_sha256": DESIGN["amd_bounds_sha256"],
                             "scope": "Registered contours and finite samples. Alternative finite-energy prescriptions admit overshoot."},
            "4_Eikonal_3PM": {
                "registered_energy_max_over_MP": 20, "registered_positive_delay_over_MP_inverse": trans["min_delay_minus_fd_error"],
                "registered_mass_over_MP": trans["mass_over_mp"], "W292_finite_horizon_roots": root_rows,
                "A3": {"subtracted_box_anchor_delay_upper": box["w48_anchor_min_delay_iter_sub_plus_err"]},
                "A4": {"box_remainder_over_2PM_max_relative": box["remainder_vs_2pm_rel_max"]},
                "A5": {"scaled_absorptive_remainder_max": box["im_remainder_scaled_max"]},
                "A7": {"negative_without_universal_Shapiro": variants["nonuniversal"]["min_delay_plus_err"],
                       "negative_for_IR_variant": variants["ir_mu2_1e-4"]["min_delay_plus_err"]},
                "A13": {"classification": h3["a13"]["classification"], "root_at_1000p5": last,
                        "scope": "The W292 horizon root depends on the endpoint and criterion. W411 benchmark ceilings are separately calibrated perturbative mass scales."},
                "scope": "Reported W49 delays omit the one-loop box remainder and depend on universal Shapiro dominance. The 20 MP sweep uses a mass above the extended W292 horizon root."},
            "5_Desert_Cosmo": {"grids": grids, "degenerate": {"passes": 0, "total": len(controls)},
                              "rank2_VL_n_stable": rge["decay"]["n_stable_Q"]+rge["decay"]["n_stable_D"],
                              "rank2_VL_singular_values": {q: rge["decay"][q+"_singular_values"] for q in ("d","q")},
                              "M_U_GeV": rge["M_U"], "PQ_A": axion,
                              "AMD01_admitted": 72, "AMD01_negative_rejected": 8},
            "6_Coupled_Audit": {"repair_sets": sorted(repairs, key=lambda key: int(key[1:])), "verdict": sources["desert_audit"]["verdict"],
                               "CP_normalized_off_shell_Phi2": {"sin_delta": off["sin_delta_fit"],
                                                                **off["three_gen"]},
                               "covariant_two_field_inflation": {k: inf[k] for k in ("n_s","r","A_s")},
                               "spurion_relative_M_U_shift": sp["relative_shifts"]["M_U"],
                               "spurion_max_FCNC_ratio": fcnc},
        },
        "quarantine": {"moonshot": moon["labels"], "W4_structural_walls": w4,
                       "Theorem_A_finite_shell_UV_edge": edge,
                       "scope": "Finite-shell, cosmological-constant and dynamical obstructions stay outside Finish Line A."},
    }
    if fresh is not None:
        card["spark"] = fresh["ledger"]
        card["spark_replay_summary"] = {
            "points": len(fresh["payload"]["desert"]),
            "stages": sorted(fresh["payload"]),
            "AMD01_total": len(fresh["payload"]["amd"]),
            "horizon_roots": len(fresh["payload"]["species"]),
            "no_2to2_LSODA_fallback_calls": fresh["payload"]["reheating"][0]["reheat"]["no_2to2_LSODA_fallback_calls"],
        }
    outcome = evaluate(sources, archive, fresh=fresh["payload"]["reheating"][0] if fresh else None, card=card)
    require(outcome["verdict"] == PASS, outcome)
    finite_tree(card, no_null=True)
    evidence = {"schema": 4, "track": DESIGN["track"], "card_sha256": digest(canonical(card)),
                "parameter_sha256": card["parameter_sha256"], "canonical_parameters": r5["parameters"],
                "provenance": provenance, "sources": DESIGN["sources"], "verdict": outcome["verdict"]}
    if fresh is not None:
        evidence["spark_payload_sha256"] = digest(canonical(fresh["payload"]))
    return card, evidence


def read_transport():
    return gzip.decompress(blob(DESIGN["prs"]["96"], TRANSPORT))


def json_file(path, data, checking):
    pretty = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if checking:
        require(path.read_bytes() == pretty.encode(), f"artifact drift: {path.name}")
    else:
        path.write_text(pretty)


def main(checking=False):
    sources = read_sources(REPO)
    result = RESULTS / "spark_replay.json"
    if result.exists():
        from harvest import validate_saved
        fresh = validate_saved(parse(result.read_bytes()), sources, REPO)
    elif checking:
        raise ValueError("Spark replay evidence is missing")
    else:
        fresh = None
    card, evidence = payload(sources, read_transport(), fresh)
    json_file(RESULTS / "toe_parameter_card.json", card, checking)
    json_file(RESULTS / "evidence.json", evidence, checking)
    return card


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    main(parser.parse_args().check)
