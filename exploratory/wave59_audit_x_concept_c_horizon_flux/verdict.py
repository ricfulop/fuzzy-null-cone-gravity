"""Zero-import deterministic audit classifier for Wave 59 Track 1A."""

CONFIRMED = "CONFIRMED"
AMENDED = "AMENDED"
REFUTED = "REFUTED"

TRACK = "W59-XCONCEPT-C-HORIZON-FLUX"
BASELINE = "0a9f436c0fc95a47e1457c5ef081d0466b3b4a5b"
TARGET_VERDICT = "CONCEPT_C_PARTIALLY_VIABLE"
LEAN_VERSION = "4.36.0"

FORBIDDEN_ANCESTORS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)

FROZEN_FILES = ("design_gate.json", "verdict.py", "tests/test_gate.py")

CUSTODY_KEYS = (
    "base_anchored",
    "forbidden_ancestors_absent",
    "task0_freeze_immutable",
    "mirror_identical",
    "hygiene_clean",
    "regulators_distinct",
    "zero_import_verdict",
    "independent_solvers_clean",
)

BUDGET_KEYS = ("paid_usd", "spark_jobs", "cloud_gpu", "paid_api", "vbm_writes")

COUNTERFACTUAL_KEYS = (
    "F0_archived_replay",
    "F1_independent_likelihood",
    "F2_independent_perturbations",
    "F3_combined_independent",
)

AMENDMENT_KEYS = (
    "verifier_hardening_gap",
    "target_lean_signed_scope_gap",
    "c3_unboxed_box_truncation",
    "c2p_closes_cpl_gap",
    "perturbation_closure_scope",
)

EXPECTED_COUNTS = {
    "target_pytest_passed": 59,
    "target_mirror_files": 57,
    "tamper_cases_min": 30,
    "target_lean_theorems": 28,
    "audit_lean_theorems_min": 24,
    "gigalean_pins_expected": 5,
    "figures_min": 2,
}

EXPECTED_THRESHOLDS = {
    "max_chi2_abs_diff": 0.005,
    "max_aic_abs_diff": 0.005,
    "max_bic_abs_diff": 0.005,
    "desy5_bg_ci_dchi2_range": (-10.02, -9.99),
    "desy5_joint_ci_dchi2_range": (-3.67, -3.64),
    "desy5_joint_min_dchi2_vs_cpl_range": (11.9, 12.0),
    "desy5_joint_max_dchi2_vs_cpl_range": (13.93, 14.02),
    "desy5_pp_joint_dbic_min_range": (3.85, 3.9),
    "desy5_pp_joint_dbic_max_range": (7.01, 7.06),
    "all_joint_dbic_vs_lcdm_min_range": (2.25, 2.35),
    "c3_unboxed_beta_min_max": -2.0,
    "c3_unboxed_dchi2_upper": 0.001,
    "c3_unboxed_material_dchi2_min": 1.0,
    "c2p_closes_gap_max_dchi2": 6.0,
    "newtonian_constraint_max": 1e-6,
    "gauge_rel_diff_max": 1e-4,
    "phi_rel_diff_max": 1e-4,
    "doom_analytic_exponent_range": (194.5, 195.5),
    "doom_finite_k_exponent_range": (193.5, 195.0),
    "doom_metric_log_gain_min": 50.0,
    "doom_flipped_sign_log_gain_max": 5.0,
    "rsd_fsigma8_min_range": (0.37, 0.4),
    "rsd_fsigma8_max_range": (0.47, 0.5),
    "rsd_chi2_min_range": (5.9, 6.05),
    "rsd_chi2_max_range": (6.1, 6.25),
    "rsd_max_abs_diff_max": 1e-4,
    "isw_ratio_min_range": (0.91, 0.94),
    "isw_ratio_max_range": (0.97, 0.99),
    "isw_ratio_max_abs_diff_max": 1e-4,
    "cold_interior_tau_crit_range": (0.45, 0.65),
    "perturbation_scope_rel_shift_min": 0.01,
}

HEX_CHARS = "0123456789abcdef"
CASE_HEAD = "abcdefghijklmnopqrstuvwxyz"
CASE_BODY = "abcdefghijklmnopqrstuvwxyz0123456789_"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def mapping(obj, keys, label):
    require(type(obj) is dict and set(obj) == set(keys), label + "_keys")
    return obj


def strict_bool(value, label):
    require(type(value) is bool, label + "_bool")
    return value


def strict_int(value, lower, upper, label):
    require(type(value) is int and lower <= value <= upper, label + "_int")
    return value


def strict_num(value, label):
    require(type(value) in (int, float) and -1e100 < value < 1e100, label + "_num")
    return float(value)


def strict_nonneg(value, label):
    num = strict_num(value, label)
    require(num >= 0.0, label + "_neg")
    return num


def strict_str(value, label):
    require(type(value) is str, label + "_str")
    return value


def strict_hex64(value, label):
    text = strict_str(value, label)
    require(len(text) == 64 and all(ch in HEX_CHARS for ch in text), label + "_hex64")
    return text


def strict_case_name(value, label):
    text = strict_str(value, label)
    require(2 <= len(text) <= 80, label + "_len")
    require(text[0] in CASE_HEAD and all(ch in CASE_BODY for ch in text), label + "_chars")
    return text


def exact_number(actual, expected, label):
    require(type(actual) in (int, float) and -1e100 < actual < 1e100, label + "_type")
    require(float(actual) == float(expected), label + "_value")


def verify_design(design):
    mapping(
        design,
        (
            "schema",
            "track",
            "audit_model",
            "baseline",
            "target",
            "owned",
            "forbidden_ancestors",
            "regulators_distinct",
            "budget",
            "counts",
            "thresholds",
            "counterfactual_keys",
            "verdicts",
        ),
        "design",
    )
    require(strict_int(design["schema"], 1, 1, "design_schema") == 1, "design_schema_val")
    require(strict_str(design["track"], "design_track") == TRACK, "design_track_val")
    require(strict_str(design["audit_model"], "design_model") == "gemini-4-neon-xhigh", "design_model_val")
    require(strict_str(design["baseline"], "design_baseline") == BASELINE, "design_baseline_val")
    target = mapping(design["target"], ("pr", "lane", "mirror", "verdict"), "design_target")
    require(strict_int(target["pr"], 158, 158, "design_pr") == 158, "design_pr_val")
    require(strict_str(target["lane"], "target_lane") == "exploratory/wave59_concept_c_horizon_flux_de", "target_lane_val")
    require(strict_str(target["mirror"], "target_mirror") == "artifacts/wave59-concept-c-horizon-flux-de-2026-12-10", "target_mirror_val")
    require(strict_str(target["verdict"], "target_verdict") == TARGET_VERDICT, "target_verdict_val")
    owned = mapping(design["owned"], ("lane", "mirror", "frozen_files"), "design_owned")
    require(strict_str(owned["lane"], "owned_lane") == "exploratory/wave59_audit_x_concept_c_horizon_flux", "owned_lane_val")
    require(strict_str(owned["mirror"], "owned_mirror") == "artifacts/wave59-audit-x-concept-c-horizon-flux-2026-12-10", "owned_mirror_val")
    require(type(owned["frozen_files"]) is list and tuple(owned["frozen_files"]) == FROZEN_FILES, "owned_frozen_val")
    require(type(design["forbidden_ancestors"]) is list and tuple(design["forbidden_ancestors"]) == FORBIDDEN_ANCESTORS, "design_forbidden")
    regs = mapping(design["regulators_distinct"], ("R1", "R2", "R3", "R4"), "design_regs")
    for k, v in regs.items():
        require(len(strict_str(v, "reg_" + k)) >= 8, "reg_nonempty_" + k)
    budget = mapping(design["budget"], BUDGET_KEYS, "design_budget")
    for k in BUDGET_KEYS:
        strict_int(budget[k], 0, 0, "design_budget_" + k)
    counts = mapping(design["counts"], EXPECTED_COUNTS.keys(), "design_counts")
    for k, expected in EXPECTED_COUNTS.items():
        strict_int(counts[k], expected, expected, "design_count_" + k)
    thresholds = mapping(design["thresholds"], EXPECTED_THRESHOLDS.keys(), "design_thresholds")
    for k, expected in EXPECTED_THRESHOLDS.items():
        actual = thresholds[k]
        if type(expected) is tuple:
            require(type(actual) is list and len(actual) == 2, "design_range_" + k)
            exact_number(actual[0], expected[0], "design_lo_" + k)
            exact_number(actual[1], expected[1], "design_hi_" + k)
        else:
            exact_number(actual, expected, "design_thresh_" + k)
    require(type(design["counterfactual_keys"]) is list and tuple(design["counterfactual_keys"]) == COUNTERFACTUAL_KEYS, "design_cf_keys")
    verdicts = mapping(design["verdicts"], (CONFIRMED, AMENDED, REFUTED), "design_verdicts")
    for k, v in verdicts.items():
        require(len(strict_str(v, "verdict_" + k)) >= 12, "verdict_desc_" + k)
    return counts, thresholds


def in_range(val, bounds):
    return bounds[0] <= val <= bounds[1]


def evaluate(evidence, design):
    counts, t = verify_design(design)
    e = mapping(
        evidence,
        (
            "schema",
            "track",
            "baseline",
            "target_verdict",
            "custody",
            "budget",
            "probe1_replay",
            "probe2_likelihood",
            "probe3_perturbations",
            "probe4_formal",
            "probe5_repro",
            "amendments",
            "evidence_sha256",
        ),
        "evidence",
    )
    require(strict_int(e["schema"], 1, 1, "schema") == 1, "schema_val")
    require(strict_str(e["track"], "track") == TRACK, "track_val")
    require(strict_str(e["baseline"], "baseline") == BASELINE, "baseline_val")
    require(strict_str(e["target_verdict"], "target_verdict") == TARGET_VERDICT, "target_verdict_val")
    strict_hex64(e["evidence_sha256"], "evidence_sha256")

    custody = mapping(e["custody"], CUSTODY_KEYS, "custody")
    for k in CUSTODY_KEYS:
        require(strict_bool(custody[k], "custody_" + k) is True, "custody_fail_" + k)

    budget = mapping(e["budget"], BUDGET_KEYS, "budget")
    for k in BUDGET_KEYS:
        strict_int(budget[k], 0, 0, "budget_" + k)

    p1 = mapping(
        e["probe1_replay"],
        (
            "fresh_clone_passed",
            "clone_removed",
            "target_pytest_passed",
            "target_reproduce_passed",
            "target_mirror_files",
            "target_mirror_identical",
            "squash_clone_passed",
            "tamper_cases",
            "tamper_rejected",
            "tamper_bypasses",
            "tamper_records",
        ),
        "probe1",
    )
    p1_fresh = strict_bool(p1["fresh_clone_passed"], "p1_fresh")
    p1_removed = strict_bool(p1["clone_removed"], "p1_removed")
    p1_pytest = strict_int(p1["target_pytest_passed"], 0, 10000, "p1_pytest")
    p1_repro = strict_bool(p1["target_reproduce_passed"], "p1_repro")
    p1_files = strict_int(p1["target_mirror_files"], 0, 10000, "p1_files")
    p1_mirror = strict_bool(p1["target_mirror_identical"], "p1_mirror")
    p1_squash = strict_bool(p1["squash_clone_passed"], "p1_squash")
    t_cases = strict_int(p1["tamper_cases"], counts["tamper_cases_min"], 10000, "p1_tamper_cases")
    t_rej = strict_int(p1["tamper_rejected"], 0, t_cases, "p1_tamper_rejected")
    t_byp = strict_int(p1["tamper_bypasses"], 0, t_cases, "p1_tamper_bypasses")
    require(t_rej + t_byp == t_cases, "p1_tamper_sum")
    records = p1["tamper_records"]
    require(type(records) is list and len(records) == t_cases, "p1_tamper_records_len")
    seen_cases = set()
    bypass_count = 0
    for row in records:
        mapping(row, ("case", "bypassed"), "tamper_row")
        cname = strict_case_name(row["case"], "tamper_case")
        require(cname not in seen_cases, "tamper_case_dup")
        seen_cases.add(cname)
        if strict_bool(row["bypassed"], "tamper_bypassed"):
            bypass_count += 1
    require(bypass_count == t_byp, "p1_tamper_bypass_count")

    p2 = mapping(
        e["probe2_likelihood"],
        (
            "max_chi2_abs_diff",
            "max_aic_abs_diff",
            "max_bic_abs_diff",
            "desy5_bg_ci_dchi2_vs_lcdm",
            "desy5_joint_ci_dchi2_vs_lcdm",
            "desy5_joint_min_dchi2_vs_cpl",
            "desy5_joint_max_dchi2_vs_cpl",
            "desy5_pp_joint_dbic_min",
            "desy5_pp_joint_dbic_max",
            "all_joint_dbic_vs_lcdm_min",
            "c3_unboxed_scanned",
            "c3_unboxed_beta_min_tested",
            "c3_unboxed_desy5_joint_best_beta",
            "c3_unboxed_desy5_joint_dchi2_vs_boxed",
            "c3_unboxed_physical_ok",
            "c3_unboxed_material_improvement",
            "c2p_fitted",
            "c2p_desy5_joint_dchi2_vs_cpl",
            "c2p_pp_joint_dchi2_vs_cpl",
            "c2p_union3_joint_dchi2_vs_cpl",
            "c2p_desy5_joint_dbic_vs_lcdm",
            "c2p_physical_ok",
            "c2p_closes_desy5_cpl_gap",
        ),
        "probe2",
    )
    d_chi2 = strict_nonneg(p2["max_chi2_abs_diff"], "p2_dchi2")
    d_aic = strict_nonneg(p2["max_aic_abs_diff"], "p2_daic")
    d_bic = strict_nonneg(p2["max_bic_abs_diff"], "p2_dbic")
    d5_bg = strict_num(p2["desy5_bg_ci_dchi2_vs_lcdm"], "p2_d5_bg")
    d5_j = strict_num(p2["desy5_joint_ci_dchi2_vs_lcdm"], "p2_d5_j")
    d5_cpl_lo = strict_num(p2["desy5_joint_min_dchi2_vs_cpl"], "p2_d5_cpl_lo")
    d5_cpl_hi = strict_num(p2["desy5_joint_max_dchi2_vs_cpl"], "p2_d5_cpl_hi")
    require(d5_cpl_lo <= d5_cpl_hi, "p2_cpl_order")
    dbic_lo = strict_num(p2["desy5_pp_joint_dbic_min"], "p2_dbic_lo")
    dbic_hi = strict_num(p2["desy5_pp_joint_dbic_max"], "p2_dbic_hi")
    require(dbic_lo <= dbic_hi, "p2_dbic_order")
    all_dbic_min = strict_num(p2["all_joint_dbic_vs_lcdm_min"], "p2_all_dbic_min")
    require(all_dbic_min <= dbic_lo, "p2_all_dbic_order")
    c3_scanned = strict_bool(p2["c3_unboxed_scanned"], "p2_c3_scanned")
    c3_beta_min = strict_num(p2["c3_unboxed_beta_min_tested"], "p2_c3_bmin")
    c3_best_beta = strict_num(p2["c3_unboxed_desy5_joint_best_beta"], "p2_c3_bbest")
    require(c3_beta_min <= c3_best_beta <= 0.5, "p2_c3_beta_bounds")
    c3_dchi2 = strict_num(p2["c3_unboxed_desy5_joint_dchi2_vs_boxed"], "p2_c3_dchi2")
    c3_phys = strict_bool(p2["c3_unboxed_physical_ok"], "p2_c3_phys")
    c3_mat = strict_bool(p2["c3_unboxed_material_improvement"], "p2_c3_mat")
    require(
        c3_mat is ((c3_dchi2 <= -t["c3_unboxed_material_dchi2_min"]) and c3_phys),
        "p2_c3_flag_consistency",
    )
    c2p_fitted = strict_bool(p2["c2p_fitted"], "p2_c2p_fitted")
    c2p_d5 = strict_num(p2["c2p_desy5_joint_dchi2_vs_cpl"], "p2_c2p_d5")
    strict_num(p2["c2p_pp_joint_dchi2_vs_cpl"], "p2_c2p_pp")
    strict_num(p2["c2p_union3_joint_dchi2_vs_cpl"], "p2_c2p_u3")
    strict_num(p2["c2p_desy5_joint_dbic_vs_lcdm"], "p2_c2p_dbic")
    c2p_phys = strict_bool(p2["c2p_physical_ok"], "p2_c2p_phys")
    c2p_closes = strict_bool(p2["c2p_closes_desy5_cpl_gap"], "p2_c2p_closes")
    require(
        c2p_closes is ((c2p_d5 <= t["c2p_closes_gap_max_dchi2"]) and c2p_phys),
        "p2_c2p_flag_consistency",
    )

    p3 = mapping(
        e["probe3_perturbations"],
        (
            "independent_newtonian_max_constraint",
            "synchronous_vs_newtonian_max_rel_diff",
            "target_vs_independent_phi_max_rel_diff",
            "doom_analytic_exponent",
            "doom_finite_k_exponent",
            "doom_metric_log_gain",
            "doom_flipped_sign_log_gain",
            "rsd_fsigma8_min",
            "rsd_fsigma8_max",
            "rsd_chi2_min",
            "rsd_chi2_max",
            "rsd_max_abs_diff_vs_target",
            "isw_ratio_min",
            "isw_ratio_max",
            "isw_ratio_max_abs_diff_vs_target",
            "momentum_transfer_tested",
            "neutrino_shear_tested",
            "radiation_coupling_tested",
            "neutrino_shear_max_isw_rel_shift",
            "momentum_transfer_max_fs8_rel_shift",
            "cold_interior_tau_crit_max",
            "nongeodesic_or_shear_scope_note",
        ),
        "probe3",
    )
    p3_cons = strict_nonneg(p3["independent_newtonian_max_constraint"], "p3_cons")
    p3_gauge = strict_nonneg(p3["synchronous_vs_newtonian_max_rel_diff"], "p3_gauge")
    p3_phi = strict_nonneg(p3["target_vs_independent_phi_max_rel_diff"], "p3_phi")
    p3_da = strict_num(p3["doom_analytic_exponent"], "p3_da")
    p3_df = strict_num(p3["doom_finite_k_exponent"], "p3_df")
    p3_dmg = strict_num(p3["doom_metric_log_gain"], "p3_dmg")
    p3_dflip = strict_num(p3["doom_flipped_sign_log_gain"], "p3_dflip")
    p3_fs_lo = strict_nonneg(p3["rsd_fsigma8_min"], "p3_fs_lo")
    p3_fs_hi = strict_nonneg(p3["rsd_fsigma8_max"], "p3_fs_hi")
    require(p3_fs_lo <= p3_fs_hi, "p3_fs_order")
    p3_rc_lo = strict_nonneg(p3["rsd_chi2_min"], "p3_rc_lo")
    p3_rc_hi = strict_nonneg(p3["rsd_chi2_max"], "p3_rc_hi")
    require(p3_rc_lo <= p3_rc_hi, "p3_rc_order")
    p3_rdiff = strict_nonneg(p3["rsd_max_abs_diff_vs_target"], "p3_rdiff")
    p3_isw_lo = strict_nonneg(p3["isw_ratio_min"], "p3_isw_lo")
    p3_isw_hi = strict_nonneg(p3["isw_ratio_max"], "p3_isw_hi")
    require(p3_isw_lo <= p3_isw_hi, "p3_isw_order")
    p3_idiff = strict_nonneg(p3["isw_ratio_max_abs_diff_vs_target"], "p3_idiff")
    p3_mom_ok = strict_bool(p3["momentum_transfer_tested"], "p3_mom")
    p3_nu_ok = strict_bool(p3["neutrino_shear_tested"], "p3_nu")
    p3_rad_ok = strict_bool(p3["radiation_coupling_tested"], "p3_rad")
    p3_nu_shift = strict_nonneg(p3["neutrino_shear_max_isw_rel_shift"], "p3_nu_shift")
    p3_mom_shift = strict_nonneg(p3["momentum_transfer_max_fs8_rel_shift"], "p3_mom_shift")
    p3_tau = strict_nonneg(p3["cold_interior_tau_crit_max"], "p3_tau")
    p3_scope = strict_bool(p3["nongeodesic_or_shear_scope_note"], "p3_scope")
    require(
        p3_scope
        is (
            p3_nu_shift >= t["perturbation_scope_rel_shift_min"]
            or p3_mom_shift >= t["perturbation_scope_rel_shift_min"]
        ),
        "p3_scope_flag_consistency",
    )

    p4 = mapping(
        e["probe4_formal"],
        (
            "lean_version",
            "target_lean_theorems",
            "target_lean_mutations_killed",
            "target_lean_nat_only_gap",
            "audit_lean_theorems",
            "audit_lean_mutations_killed",
            "audit_lean_axioms",
            "audit_lean_imports",
            "audit_lean_sorries",
            "audit_lean_warnings",
            "gigalean_pins_checked",
            "gigalean_pins_verified",
        ),
        "probe4",
    )
    require(strict_str(p4["lean_version"], "p4_lean_ver") == LEAN_VERSION, "p4_lean_ver_val")
    t_lean = strict_int(p4["target_lean_theorems"], 0, 10000, "p4_t_lean")
    t_mut = strict_int(p4["target_lean_mutations_killed"], 0, t_lean, "p4_t_mut")
    t_nat_gap = strict_bool(p4["target_lean_nat_only_gap"], "p4_t_nat_gap")
    a_lean = strict_int(p4["audit_lean_theorems"], counts["audit_lean_theorems_min"], 10000, "p4_a_lean")
    a_mut = strict_int(p4["audit_lean_mutations_killed"], 0, a_lean, "p4_a_mut")
    require(a_mut == a_lean, "p4_audit_mutations_incomplete")
    strict_int(p4["audit_lean_axioms"], 0, 0, "p4_a_axioms")
    strict_int(p4["audit_lean_imports"], 0, 0, "p4_a_imports")
    strict_int(p4["audit_lean_sorries"], 0, 0, "p4_a_sorries")
    strict_int(p4["audit_lean_warnings"], 0, 0, "p4_a_warnings")
    pins_chk = strict_int(p4["gigalean_pins_checked"], 0, 1000, "p4_pins_chk")
    pins_ver = strict_int(p4["gigalean_pins_verified"], 0, pins_chk, "p4_pins_ver")

    p5 = mapping(
        e["probe5_repro"],
        (
            "counterfactuals",
            "audit_gate_controls_passed",
            "figures_count",
            "figures_arial_vector_only",
            "figures_png_300dpi",
            "triple_replay_passed",
            "portability_clone_passed",
        ),
        "probe5",
    )
    cfs = mapping(p5["counterfactuals"], COUNTERFACTUAL_KEYS, "p5_cfs")
    for k in COUNTERFACTUAL_KEYS:
        strict_str(cfs[k], "p5_cf_" + k)
    require(strict_bool(p5["audit_gate_controls_passed"], "p5_controls") is True, "p5_controls_fail")
    strict_int(p5["figures_count"], counts["figures_min"], 100, "p5_figs")
    require(strict_bool(p5["figures_arial_vector_only"], "p5_vector") is True, "p5_vector_fail")
    require(strict_bool(p5["figures_png_300dpi"], "p5_dpi") is True, "p5_dpi_fail")
    require(strict_bool(p5["triple_replay_passed"], "p5_triple") is True, "p5_triple_fail")
    require(strict_bool(p5["portability_clone_passed"], "p5_port") is True, "p5_port_fail")

    amend = mapping(e["amendments"], AMENDMENT_KEYS, "amendments")
    for k in AMENDMENT_KEYS:
        strict_bool(amend[k], "amend_" + k)
    require(amend["verifier_hardening_gap"] is (t_byp > 0), "amend_verifier_consistency")
    require(amend["target_lean_signed_scope_gap"] is t_nat_gap, "amend_lean_consistency")
    require(amend["c3_unboxed_box_truncation"] is c3_mat, "amend_c3_consistency")
    require(amend["c2p_closes_cpl_gap"] is c2p_closes, "amend_c2p_consistency")
    require(amend["perturbation_closure_scope"] is p3_scope, "amend_p3_consistency")

    failures = []
    if not (p1_fresh and p1_removed and p1_repro and p1_mirror and p1_squash):
        failures.append("probe1_replay_failed")
    if p1_pytest != counts["target_pytest_passed"]:
        failures.append("probe1_pytest_count")
    if p1_files != counts["target_mirror_files"]:
        failures.append("probe1_mirror_files")
    if d_chi2 > t["max_chi2_abs_diff"]:
        failures.append("probe2_chi2_drift")
    if d_aic > t["max_aic_abs_diff"]:
        failures.append("probe2_aic_drift")
    if d_bic > t["max_bic_abs_diff"]:
        failures.append("probe2_bic_drift")
    if not in_range(d5_bg, t["desy5_bg_ci_dchi2_range"]):
        failures.append("probe2_desy5_bg_ci")
    if not in_range(d5_j, t["desy5_joint_ci_dchi2_range"]):
        failures.append("probe2_desy5_joint_ci")
    if not in_range(d5_cpl_lo, t["desy5_joint_min_dchi2_vs_cpl_range"]):
        failures.append("probe2_desy5_cpl_min")
    if not in_range(d5_cpl_hi, t["desy5_joint_max_dchi2_vs_cpl_range"]):
        failures.append("probe2_desy5_cpl_max")
    if not in_range(dbic_lo, t["desy5_pp_joint_dbic_min_range"]):
        failures.append("probe2_desy5_pp_dbic_min")
    if not in_range(dbic_hi, t["desy5_pp_joint_dbic_max_range"]):
        failures.append("probe2_desy5_pp_dbic_max")
    if not in_range(all_dbic_min, t["all_joint_dbic_vs_lcdm_min_range"]):
        failures.append("probe2_all_dbic_min")
    if not (c3_scanned and c3_beta_min <= t["c3_unboxed_beta_min_max"] and c3_dchi2 <= t["c3_unboxed_dchi2_upper"]):
        failures.append("probe2_c3_unboxed")
    if not c2p_fitted:
        failures.append("probe2_c2p_missing")
    if p3_cons > t["newtonian_constraint_max"]:
        failures.append("probe3_constraint")
    if p3_gauge > t["gauge_rel_diff_max"]:
        failures.append("probe3_gauge_invariance")
    if p3_phi > t["phi_rel_diff_max"]:
        failures.append("probe3_phi_mismatch")
    if not in_range(p3_da, t["doom_analytic_exponent_range"]):
        failures.append("probe3_doom_analytic")
    if not in_range(p3_df, t["doom_finite_k_exponent_range"]):
        failures.append("probe3_doom_finite_k")
    if p3_dmg < t["doom_metric_log_gain_min"]:
        failures.append("probe3_doom_metric_gain")
    if p3_dflip > t["doom_flipped_sign_log_gain_max"]:
        failures.append("probe3_doom_flipped_sign")
    if not in_range(p3_fs_lo, t["rsd_fsigma8_min_range"]):
        failures.append("probe3_rsd_fs8_min")
    if not in_range(p3_fs_hi, t["rsd_fsigma8_max_range"]):
        failures.append("probe3_rsd_fs8_max")
    if not in_range(p3_rc_lo, t["rsd_chi2_min_range"]):
        failures.append("probe3_rsd_chi2_min")
    if not in_range(p3_rc_hi, t["rsd_chi2_max_range"]):
        failures.append("probe3_rsd_chi2_max")
    if p3_rdiff > t["rsd_max_abs_diff_max"]:
        failures.append("probe3_rsd_diff")
    if not in_range(p3_isw_lo, t["isw_ratio_min_range"]):
        failures.append("probe3_isw_min")
    if not in_range(p3_isw_hi, t["isw_ratio_max_range"]):
        failures.append("probe3_isw_max")
    if p3_idiff > t["isw_ratio_max_abs_diff_max"]:
        failures.append("probe3_isw_diff")
    if not (p3_mom_ok and p3_nu_ok and p3_rad_ok):
        failures.append("probe3_stress_incomplete")
    if not in_range(p3_tau, t["cold_interior_tau_crit_range"]):
        failures.append("probe3_cold_interior_tau")
    if t_lean != counts["target_lean_theorems"] or t_mut != counts["target_lean_theorems"]:
        failures.append("probe4_target_lean")
    if pins_chk != counts["gigalean_pins_expected"] or pins_ver != counts["gigalean_pins_expected"]:
        failures.append("probe4_gigalean_pins")
    for k in COUNTERFACTUAL_KEYS:
        if cfs[k] != TARGET_VERDICT:
            failures.append("probe5_cf_" + k)

    if failures:
        return {"verdict": REFUTED, "reason": "core_refutation", "details": sorted(failures)}

    active_amendments = sorted(k for k in AMENDMENT_KEYS if amend[k])
    if active_amendments:
        return {"verdict": AMENDED, "reason": "audit_amendment", "details": active_amendments}

    return {"verdict": CONFIRMED, "reason": "all_checks_confirmed", "details": []}


def classify(evidence, design):
    try:
        return evaluate(evidence, design)
    except (KeyError, ValueError, TypeError, OverflowError, ZeroDivisionError, AttributeError) as exc:
        return {"verdict": REFUTED, "reason": "invalid_evidence", "details": [str(exc)]}


def classify_label(evidence, design):
    return classify(evidence, design)["verdict"]
