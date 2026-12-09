"""Frozen W50-XCINF-EIKONAL reducer: audit evidence -> VERIFIED / AMENDED / REFUTED / INVALID_AUDIT_FAIL_CLOSED.

The reducer is pure: it validates the evidence against design_gate.json["evidence_schema"],
fails closed on any missing, mistyped or non-finite entry, evaluates the frozen controls,
refute triggers and amend triggers, and applies the frozen precedence.
"""
import json
from math import isfinite
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())

INVALID = "INVALID_AUDIT_FAIL_CLOSED"
REFUTED = "REFUTED"
AMENDED = "AMENDED"
VERIFIED = "VERIFIED"

BOUNDARY_KEYS = {
    "alpha": "num",
    "points": "int",
    "phase_gap_scaled": "num",
    "resolved_levels": "int",
    "gap1_finest_resolved": "num",
    "ratio_max_resolved": "num",
    "gap1_max_all_levels": "num",
    "gap2_max": "num",
}


def _is_num(x):
    return type(x) in (int, float) and isfinite(x)


def _is_int(x):
    return type(x) is int


def _check_leaf(kind, value, path, errors):
    if kind == "str":
        ok = type(value) is str
    elif kind == "bool":
        ok = type(value) is bool
    elif kind == "int":
        ok = _is_int(value)
    elif kind == "num":
        ok = _is_num(value)
    elif kind == "taut_list":
        ok = type(value) is list and all(
            type(r) is dict
            and set(r) >= {"file", "line", "field", "kind"}
            and type(r["file"]) is str
            and _is_int(r["line"]) and r["line"] >= 1
            and type(r["field"]) is str
            and r["kind"] in DESIGN["static_kinds"]
            for r in value
        )
    elif kind == "hit_list":
        ok = type(value) is list and all(
            type(r) is dict and set(r) >= {"line", "text"}
            and _is_int(r["line"]) and r["line"] >= 1 and type(r["text"]) is str
            for r in value
        )
    elif kind == "record_list":
        ok = type(value) is list and all(
            type(r) is dict and set(r) >= {"line", "printed"}
            and _is_int(r["line"]) and r["line"] >= 1 and type(r["printed"]) is str
            for r in value
        )
    elif kind == "variant_map":
        names = DESIGN["p2"]["regulator"]["variants"]
        ok = type(value) is dict and set(value) == set(names) and all(
            type(value[n]) is dict
            and _is_num(value[n].get("min_delay_plus_err"))
            and _is_int(value[n].get("points"))
            for n in names
        )
    elif kind == "boundary_list":
        ok = type(value) is list and len(value) > 0 and all(
            type(r) is dict and all(k in r for k in BOUNDARY_KEYS)
            and all(
                (_is_num(r[k]) if t == "num" else _is_int(r[k]))
                for k, t in BOUNDARY_KEYS.items()
            )
            for r in value
        )
    else:
        ok = False
    if not ok:
        errors.append(path)


def validate(spec, value, path="evidence", errors=None):
    """Return the list of schema paths that are missing, mistyped or non-finite."""
    errors = [] if errors is None else errors
    if type(spec) is dict:
        if type(value) is not dict:
            errors.append(path)
            return errors
        for key, sub in spec.items():
            if key not in value:
                errors.append(f"{path}.{key}")
            else:
                validate(sub, value[key], f"{path}.{key}", errors)
    else:
        _check_leaf(spec, value, path, errors)
    return errors


def _controls(ev):
    """Frozen fail-closed controls (I2-I11); schema (I1) is checked separately."""
    d = DESIGN
    w49 = d["audited"]
    cu, sp = ev["custody"], ev["spark"]
    p1, p2, p3 = ev["p1"], ev["p2"], ev["p3"]
    rs = ev["repair_sets"]
    fail = []

    if cu["origin_main_sha"] != w49["merged_main"]:
        fail.append("I2_origin_main")
    if not cu["audit_forbidden_ancestors_absent"]:
        fail.append("I3_audit_ancestry")
    if not cu["replay_environment_ok"]:
        fail.append("I4_replay_environment")

    s = d["spark"]
    if not (
        sp["host"].split(".")[0] == s["host"]
        and sp["arch"] == s["arch"]
        and sp["paid_usd"] == s["paid_usd"]
        and 1 <= sp["max_workers"] <= s["max_workers"]
        and sp["omp_threads"] == s["omp_threads"]
        and sp["openblas_threads"] == s["openblas_threads"]
        and sp["mem_available_kib"] >= s["min_mem_available_kib"]
        and 0 < sp["peak_rss_sum_mb"] <= s["max_peak_rss_sum_mb"]
        and sp["payload_sha_ok"]
    ):
        fail.append("I5_spark_custody")

    reg = p2["regulator"]
    if not (reg["v0_reproduces_w49"] and 0 <= reg["v0_rel_max"] <= d["p2"]["regulator"]["v0_rel_tol"]):
        fail.append("I6_v0_control")

    labels = set(w49["labels"])
    if any(rs[k] not in labels for k in ("F0", "F1", "F2", "F3", "F123")):
        fail.append("I10_labels")
    f0_ok = rs["F0"] == w49["label"] and rs["F0_matches_committed"]
    if not f0_ok and cu["reproduce_check_ok"]:
        fail.append("I7_f0_control")

    if not (cu["isolated_child_processes"] and rs["child_isolated"]):
        fail.append("I9_isolation")
    if not p2["box"]["iteration_imaginary_verified"]:
        fail.append("I11_iteration_identity")

    cov = []
    if ev["report_numbers"]["checked"] < d["report_numbers"]["min_checked"]:
        cov.append("report_numbers")
    dp, cdp = p1["dense_pw"], d["p1"]["dense_pw"]
    if not (
        dp["alpha_count"] >= cdp["min_alpha_count"]
        and dp["focus_min_count"] >= cdp["min_focus_count"]
        and dp["alpha_min"] >= cdp["alpha_range"][0] * (1 - 1e-9)
        and dp["alpha_max"] <= cdp["alpha_range"][1] * (1 + 1e-9)
        and dp["max_integer_j"] >= cdp["max_integer_j"]
        and dp["max_half_two_j"] >= cdp["max_half_two_j"]
        and dp["entries_checked"] >= cdp["min_entries"]
    ):
        cov.append("dense_pw")
    if p2["box"]["w48_anchors_resolved"] < len(d["p2"]["box"]["w48_anchors"]):
        cov.append("box_w48_anchors")
    if any(v["points"] < d["p2"]["regulator"]["min_points"] for v in reg["variants"].values()):
        cov.append("regulator_points")
    cb = d["p2"]["boundary"]
    bnd = p2["boundary"]
    if sorted(r["alpha"] for r in bnd) != sorted(cb["alphas"]) or any(r["points"] < cb["min_points"] for r in bnd):
        cov.append("boundary")
    de, cde = p2["dense_e2"], d["p2"]["dense_e2"]
    if not (
        de["points"] >= cde["min_points"]
        and de["quadrature_checks"] >= cde["min_quadrature_checks"]
        and de["alpha_min"] >= cde["alpha_range"][0] * (1 - 1e-12)
        and de["alpha_max"] <= cde["alpha_range"][1] * (1 + 1e-12)
        and de["b_over_rs_min"] >= cde["b_over_rs_range"][0] * (1 - 1e-12)
        and de["b_over_rs_max"] <= cde["b_over_rs_range"][1] * (1 + 1e-12)
        and de["masses_ok"]
    ):
        cov.append("dense_e2")
    tp, ctp = p2["tp"], d["p2"]["tp"]
    if not (
        tp["points"] >= ctp["min_points"]
        and tp["quadrature_checks"] >= ctp["min_quadrature_checks"]
        and tp["alpha_max"] >= ctp["alpha_target"] * (1 - 1e-9)
        and tp["energy_max"] >= ctp["energy_target"] * (1 - 1e-12)
    ):
        cov.append("tp")
    if p3["saddle"]["configs"] < d["p3"]["min_saddle_configs"]:
        cov.append("saddle")
    if p3["coupled"]["points"] < d["p3"]["min_coupled_points"]:
        cov.append("coupled")
    if cov:
        fail.append("I8_coverage:" + ",".join(cov))
    return fail


def _refute(ev):
    d = DESIGN
    w49 = d["audited"]
    cu = ev["custody"]
    p1, p2, p3 = ev["p1"], ev["p2"], ev["p3"]
    rs = ev["repair_sets"]
    out = []

    custody_ok = (
        cu["merged_tree_equals_lane_tree"]
        and cu["task0_freeze_parent_is_baseline"]
        and cu["task0_bytes_identical"]
        and cu["w49_forbidden_ancestors_absent"]
        and cu["integrity_manifest_ok"]
        and cu["mirror_identical"]
        and cu["reproduce_check_ok"]
        and cu["reproduce_label"] == w49["label"]
        and cu["pytest_ok"]
        and cu["pytest_passed"] == w49["pytest_count"]
        and cu["lean_ok"]
        and cu["lean_theorems"] == w49["lean_theorems"]
        and cu["lean_mutations_killed"] == cu["lean_theorems"]
        and rs["F0"] == w49["label"]
        and rs["F0_matches_committed"]
    )
    if not custody_ok:
        out.append("R1_custody")

    if any(rs[k] != w49["label"] for k in ("F1", "F2", "F3", "F123")):
        out.append("R2_repair_flip")

    dp = p1["dense_pw"]
    if dp["resolved_negatives"] > 0 or dp["min_eigenvalue_plus_10err"] < 0:
        out.append("R3_dense_pw")

    de, cde = p2["dense_e2"], d["p2"]["dense_e2"]
    if (
        de["sub_min_delay_minus_err"] <= 0
        or de["heavy_min_delay_minus_err"] <= 0
        or p2["regulator"]["v0_min_delay_minus_err"] <= 0
        or de["max_singular_excess"] > cde["contraction_abs_tol"]
        or de["min_absorption_scaled"] < -cde["absorption_scaled_tol"]
        or de["quadrature_errors_max"] > cde["quadrature_scaled_tol"]
    ):
        out.append("R4_dense_e2")

    cb = d["p2"]["boundary"]
    for r in p2["boundary"]:
        bad = r["phase_gap_scaled"] > cb["phase_gap_tol"] or r["gap2_max"] > cb["second_order_tol"]
        if r["resolved_levels"] >= 2:
            bad = bad or r["ratio_max_resolved"] > cb["ratio_max"] or r["gap1_finest_resolved"] > cb["slope_gap_tol"]
        else:
            bad = bad or r["gap1_max_all_levels"] > cb["slope_gap_tol"]
        if bad:
            out.append("R5_boundary")
            break

    tp, ctp = p2["tp"], d["p2"]["tp"]
    junction_resolved = tp["junction_slope_gap_scaled"] > ctp["junction_resolved_factor"] * tp["junction_slope_fd_err"]
    if (
        tp["min_delay_minus_err"] <= 0
        or tp["max_singular_excess"] > cde["contraction_abs_tol"]
        or tp["min_absorption_scaled"] < -cde["absorption_scaled_tol"]
        or tp["quadrature_errors_max"] > cde["quadrature_scaled_tol"]
        or tp["overlap_alpha1000"] > ctp["overlap_tol"]
        or tp["junction_phase_gap_scaled"] > ctp["junction_phase_gap_tol"]
        or (junction_resolved and tp["junction_slope_gap_scaled"] > ctp["junction_slope_gap_tol"])
    ):
        out.append("R6_tp")

    tol = d["p1"]["rebuild_tolerances"]
    am = p1["amd01"]
    if (
        any(p1["rebuild"][k] > tol[k]["refute"] for k in tol)
        or not p1["species_signs_ok"]
        or not am["bounds_sha_ok"]
        or not am["gate_sha_ok"]
        or not am["status_matches"]
        or am["margin_max_rel"] > d["p1"]["amd01"]["margin_refute_rel"]
    ):
        out.append("R7_rebuild")

    target, ttol = d["p3"]["theta_3pm_target_bJ"], d["p3"]["theta_3pm_tol"]
    if abs(p3["saddle"]["coeff_bJ"] - target) / target > ttol:
        out.append("R8_saddle")
    return out


def _amend(ev):
    d = DESIGN
    p1, p2, p3 = ev["p1"], ev["p2"], ev["p3"]
    out = []

    rn = ev["report_numbers"]
    if rn["mismatches"] or rn["unsourced"]:
        out.append("A1_report_numbers")
    if ev["static"]["tautological_fields"]:
        out.append("A2_tautology")

    box, cbox = p2["box"], d["p2"]["box"]
    if box["w48_anchor_min_delay_iter_sub_plus_err"] < 0:
        out.append("A3_box_rootcause")
    if box["remainder_vs_2pm_rel_max"] > cbox["remainder_vs_2pm_amend"]:
        out.append("A4_2pm_underived")
    if box["im_remainder_scaled_max"] > cbox["im_remainder_scaled_amend"]:
        out.append("A5_absorptive_dropped")

    reg, creg = p2["regulator"], d["p2"]["regulator"]
    v0_positive = reg["v0_min_delay_minus_err"] > 0

    def group_negative(name):
        return min(reg["variants"][n]["min_delay_plus_err"] for n in creg[name]) < 0

    if v0_positive and group_negative("inserted_group"):
        out.append("A6_inserted_dependence")
    if v0_positive and group_negative("ir_group"):
        out.append("A7_ir_dependence")
    if v0_positive and group_negative("regulator_group"):
        out.append("A8_regulator_dependence")

    if ev["static"]["proof_language_hits"]:
        out.append("A9_proof_language")

    co = p3["coupled"]
    if co["wigner_smith_min_plus_err"] < 0 and co["w49_def_min_minus_err"] > 0:
        out.append("A10_wigner_smith")
    if p3["pm_scope_max_ratio"] >= d["p3"]["pm_scope_ratio_amend"]:
        out.append("A11_pm_scope")

    tol = d["p1"]["rebuild_tolerances"]
    am = p1["amd01"]
    if any(tol[k]["amend"] < p1["rebuild"][k] <= tol[k]["refute"] for k in tol) or (
        d["p1"]["amd01"]["margin_amend_rel"] < am["margin_max_rel"] <= d["p1"]["amd01"]["margin_refute_rel"]
    ):
        out.append("A12_rebuild_precision")

    sh = p1["species_horizon"]
    if (sh["root_1000_resolved"] and sh["root_1000_over_mp"] < d["p1"]["species_horizon"]["tp_mass_over_mp"]) or (
        sh["binding_equals_horizon_all"] and sh["report_all_alpha_phrase"]
    ):
        out.append("A13_species_scope")

    if p2["lit"]["checked"] and not p2["lit"]["matches_w49"]:
        out.append("A14_literature")
    if not am["acceptance_ok"]:
        out.append("A15_amd01_acceptance")
    return out


def evaluate(evidence):
    """Reduce one consolidated evidence dict to the frozen audit label."""
    errors = validate(DESIGN["evidence_schema"], evidence)
    if errors:
        return {
            "verdict": INVALID,
            "invalid": ["I1_schema"],
            "schema_errors": errors,
            "refute": [],
            "amend": [],
        }
    invalid = _controls(evidence)
    refute = _refute(evidence)
    amend = _amend(evidence)
    if invalid:
        label = INVALID
    elif refute:
        label = REFUTED
    elif amend:
        label = AMENDED
    else:
        label = VERIFIED
    return {"verdict": label, "invalid": invalid, "schema_errors": [], "refute": refute, "amend": amend}


if __name__ == "__main__":
    import sys

    with open(sys.argv[1]) as fh:
        ev = json.load(fh)
    print(json.dumps(evaluate(ev), indent=2, sort_keys=True))
