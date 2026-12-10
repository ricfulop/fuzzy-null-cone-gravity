"""Repair sets F0, F1, F2, F3 and F123 (design_gate.json["repair_set_mapping"]).

This process builds the five versions of W49's result files (e1.json, e2.json, eft.json) from W49's
committed bytes at the audited merge commit plus the audit evidence, then hands all five to ONE child
process: a `python -I -B` interpreter (the pinned local.sh) running inside a fresh --no-hardlinks clone
checked out at the audited merge, which loads the UNCHANGED W49 verdict.py from the clone's lane path
and returns its labels. No W49 module is ever imported here.

Mapping choices that the frozen text leaves open are written down in MAPPING_NOTES and in the output.

Usage: python repair_sets.py            (writes results/repair_sets.json)
       python repair_sets.py --check    (recompute and byte-compare)
"""
import copy
from decimal import Decimal
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_common as AC  # noqa: E402

OUT = AC.RESULTS / "repair_sets.json"
LOCAL_SH = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh"
SCRATCH_ROOT = Path(os.environ.get("W50_SCRATCH_ROOT", tempfile.gettempdir()))

MAPPING_NOTES = {
    "kernel_errors": "each W49 error field takes max(W49 value, audit measurement of the same quantity): "
                     "norm_error <- rebuild z_inf; hilbert_max_rel_err <- rebuild hilbert; "
                     "residue_factorial_max_rel_err <- rebuild residues; taylor_max_scaled_err <- the audit's "
                     "high-precision Cauchy extraction error against the closed forms and the structural identities "
                     "(the float-storage difference of the committed g2/g0 value is a different quantity, gated by the "
                     "W50 rebuild tolerance instead)",
    "kernel_values": "Z_inf, both endpoint values (audit value at the binary64 probe inputs) and the three R^4 couplings "
                     "take the audit high-precision values; interior_min and moments keep W49 values (no audit counterpart)",
    "c_hh": "c_hh_strict -> 0.0 because the audit extraction is below c_hh_structural_zero_tol; c_R2 unchanged",
    "linear_pw": "counts summed, minima taken, alpha ranges unioned, spin caps = min(W49, audit min-over-alpha cap)",
    "species": "horizon records replaced by the audit independent roots (W49 record keys only)",
    "eft": "the audit live scoring reproduces every W49 status and margin (status_matches, margin_max_rel = 0), so the "
           "committed eft is kept, with the Lambda_sp_Cinf rung moved to the audit-rebuilt root and its audit scores",
    "boundary": "one_sided_slope_gap_1st_fine = gap at the finest resolved first-order step (largest gap over all "
                "levels when none resolves); one_sided_slope_gap_1st_coarse = gap one halving coarser than that step; "
                "slope_halving_ratio = worst ratio over consecutive resolved levels (0 when fewer than two resolve, as "
                "W49 does for an unresolved coarse gap); one_sided_slope_gap_2nd = worst second-order gap; "
                "phase_gap_scaled = max(W49, audit)",
    "coupled": "F3 merges the audit dense coupled-block W49-definition minima (ws task, 64 impact ratios on 330 "
               "interleaved energies) into the coupled entry (last mode) of the sub-ceiling and heavy by-mode minima",
}


# ---------------------------------------------------------------- builders
def _fdec(s):
    return float(Decimal(s))


def apply_f1(e1, eft, rebuild, amd, pw):
    e1, eft = copy.deepcopy(e1), copy.deepcopy(eft)
    k = e1["kernel"]
    rb, det = rebuild["rebuild"], rebuild["details"]
    tay = det["taylor"]
    extraction = max([tay["max_rel_err_closed_forms_vs_cauchy"]]
                     + list(tay["cauchy_extraction"]["checks_vs_closed_forms"].values()))
    k["norm_error"] = max(k["norm_error"], rb["z_inf"])
    k["hilbert_max_rel_err"] = max(k["hilbert_max_rel_err"], rb["hilbert"])
    k["residue_factorial_max_rel_err"] = max(k["residue_factorial_max_rel_err"], rb["residues"])
    k["taylor_max_scaled_err"] = max(k["taylor_max_scaled_err"], extraction)
    k["Z_inf"] = _fdec(det["z_inf"]["audit"])
    k["endpoint_left_val"] = _fdec(det["rho_endpoints"]["1.001"]["audit_at_binary64_input"])
    k["endpoint_right_val"] = _fdec(det["rho_endpoints"]["2.499"]["audit_at_binary64_input"])
    rows = tay["rows"]
    g0 = Decimal(rows["g0_R4"]["audit"])
    k["a2d_g0_R4"] = float(g0)
    k["a2d_g2_over_g0"] = float(Decimal(rows["g2_D4R4"]["audit"]) / g0)
    k["a2d_g3_over_g0"] = float(Decimal(rows["g3_D6R4"]["audit"]) / g0)
    tol = AC.DESIGN["p1"]["c_hh_structural_zero_tol"]
    k["c_hh_strict"] = 0.0 if rebuild["c_hh_extracted_abs"] <= tol else rebuild["c_hh_extracted_abs"]

    lpw = e1["linear_pw"]
    lpw["alpha_count"] += pw["alpha_count"]
    lpw["entries_checked"] += pw["entries_checked"]
    lpw["resolved_linear_negatives"] += pw["resolved_negatives"]
    lpw["min_eigenvalue_plus_10err"] = min(lpw["min_eigenvalue_plus_10err"], pw["min_eigenvalue_plus_10err"])
    lpw["alpha_min"] = min(lpw["alpha_min"], pw["alpha_min"])
    lpw["alpha_max"] = max(lpw["alpha_max"], pw["alpha_max"])
    lpw["max_integer_j"] = min(lpw["max_integer_j"], pw["max_integer_j"])
    lpw["max_half_two_j"] = min(lpw["max_half_two_j"], pw["max_half_two_j"])

    keys = ("binding_alpha_125", "binding_alpha_250", "lower_sign", "rel_truncation_shift",
            "root_gev_125", "root_gev_250", "root_over_mp_250", "upper_sign")
    e1["species"]["horizons"] = {h: {key: v[key] for key in keys} for h, v in det["species"]["horizons"].items()}

    if not (amd["status_matches"] and amd["margin_max_rel"] == 0.0):
        raise SystemExit("audit AMD-01 scoring differs from W49; the F1 eft rule needs the audit per-rung records")
    extra = amd["details"]["extra_rung_audit_species_root"]
    for rung in eft["admissible_rungs"]:
        if rung["label"] == "Lambda_sp_Cinf":
            rung["mass_gev"] = int(extra["mass_gev"])
            for unit, score in extra["scores"].items():
                rung["units"][unit]["status"] = score["status"]
                rung["units"][unit]["min_margin"] = score["min_margin"]
    return e1, eft


def _boundary_w49(rec, w49_rec):
    levels = rec["levels"]
    res_idx = [i for i, lv in enumerate(levels) if lv["resolved"]]
    if res_idx:
        fine_i = res_idx[-1]
        fine = levels[fine_i]["gap"]
        coarse = levels[fine_i - 1]["gap"] if fine_i > 0 else levels[fine_i]["gap"]
    else:
        fine = rec["gap1_max_all_levels"]
        coarse = fine
    return {
        "alpha": rec["alpha"],
        "points": rec["points"],
        "phase_gap_scaled": max(rec["phase_gap_scaled"], w49_rec["phase_gap_scaled"] if w49_rec else 0.0),
        "one_sided_slope_gap_1st_coarse": coarse,
        "one_sided_slope_gap_1st_fine": fine,
        "one_sided_slope_gap_2nd": rec["gap2_max"],
        "slope_halving_ratio": rec["ratio_max_resolved"],
    }


def apply_f2(e2, dense_aux, dense_ev, boundary, tp_ev, tp_aux):
    e2 = copy.deepcopy(e2)
    g = e2["grid"]
    g["size"] += dense_ev["points"]
    g["near_horizon"] += dense_aux["near_horizon"]
    g["alpha_min"] = min(g["alpha_min"], dense_ev["alpha_min"])
    g["alpha_max"] = max(g["alpha_max"], dense_ev["alpha_max"])
    g["energy_min"] = min(g["energy_min"], dense_aux["energy_min"])
    g["energy_max"] = max(g["energy_max"], dense_aux["energy_max"])
    g["min_b_over_rs"] = min(g["min_b_over_rs"], dense_ev["b_over_rs_min"])
    g["max_b_over_rs"] = max(g["max_b_over_rs"], dense_ev["b_over_rs_max"])
    g["max_singular_excess_by_mode"] = [max(a, b) for a, b in zip(g["max_singular_excess_by_mode"],
                                                                   dense_aux["max_singular_excess_by_mode"])]
    g["min_absorption_scaled"] = min(g["min_absorption_scaled"], dense_ev["min_absorption_scaled"])
    g["sub_ceiling_min_delay_by_mode"] = [min(a, b) for a, b in zip(g["sub_ceiling_min_delay_by_mode"],
                                                                     dense_aux["sub_min_delay_by_mode"])]
    g["heavy_rungs_min_delay_by_mode"] = [min(a, b) for a, b in zip(g["heavy_rungs_min_delay_by_mode"],
                                                                     dense_aux["heavy_min_delay_by_mode"])]
    g["sub_ceiling_min_delay_minus_fd_error"] = min(g["sub_ceiling_min_delay_minus_fd_error"],
                                                    dense_ev["sub_min_delay_minus_err"])
    g["heavy_rungs_min_delay_minus_fd_error"] = min(g["heavy_rungs_min_delay_minus_fd_error"],
                                                    dense_ev["heavy_min_delay_minus_err"])
    g["per_mass_min_delay"] = {key: min(v, dense_aux["per_mass_min_delay"][key])
                               for key, v in g["per_mass_min_delay"].items()}

    w49_b = {round(r["alpha"], 9): r for r in e2["boundary"]}
    e2["boundary"] = [_boundary_w49(rec, w49_b.get(round(rec["alpha"], 9))) for rec in boundary]

    t = e2["transplanckian_sub_ceiling"]
    t["alpha_max"] = max(t["alpha_max"], tp_ev["alpha_max"])
    t["alpha_min"] = min(t["alpha_min"], tp_aux["alpha_min"])
    t["energy_max"] = max(t["energy_max"], tp_ev["energy_max"])
    t["energy_min"] = min(t["energy_min"], tp_aux["energy_min"])
    t["points"] += tp_ev["points"]
    t["max_singular_excess_by_mode"] = [max(a, b) for a, b in zip(t["max_singular_excess_by_mode"],
                                                                   tp_aux["max_singular_excess_by_mode"])]
    t["min_absorption_scaled"] = min(t["min_absorption_scaled"], tp_ev["min_absorption_scaled"])
    t["min_delay_by_mode"] = [min(a, b) for a, b in zip(t["min_delay_by_mode"], tp_aux["min_delay_by_mode"])]
    t["min_delay_minus_fd_error"] = min(t["min_delay_minus_fd_error"], tp_ev["min_delay_minus_err"])
    t["voronoi_regge_overlap_alpha1000"] = max(t["voronoi_regge_overlap_alpha1000"], tp_ev["overlap_alpha1000"])

    e2["quadrature_errors"] = list(e2["quadrature_errors"]) + list(dense_aux["quad"]) + list(tp_aux["quad"])
    return e2


def apply_f3(e2, saddle_ev, coupled_aux):
    e2 = copy.deepcopy(e2)
    pm = e2["pm"]
    target = AC.DESIGN["p3"]["theta_3pm_target_bJ"]
    pm["theta_3pm_coeff"] = saddle_ev["coeff_bJ"]
    pm["theta_3pm_rel_err"] = abs(saddle_ev["coeff_bJ"] - target) / target
    g = e2["grid"]
    g["sub_ceiling_min_delay_by_mode"][-1] = min(g["sub_ceiling_min_delay_by_mode"][-1], coupled_aux["w49_min_sub"])
    g["heavy_rungs_min_delay_by_mode"][-1] = min(g["heavy_rungs_min_delay_by_mode"][-1], coupled_aux["w49_min_heavy"])
    return e2


def build_sets():
    e1 = AC.w49_json("results/e1.json")
    e2 = AC.w49_json("results/e2.json")
    eft = AC.w49_json("results/eft.json")
    rebuild = AC.local_json("p1_rebuild.json")
    amd = AC.local_json("p1_amd01.json")
    pw = AC.dense_pw_summary(AC.spark_rows("dense_pw"))
    dense_ev, dense_aux = AC.dense_e2_summary(AC.spark_rows("dense_e2"))
    boundary = AC.boundary_records(AC.spark_rows("boundary"))
    tp_ev, tp_aux = AC.tp_summary(AC.spark_rows("tp"), AC.spark_rows("tp_junction"))
    saddle_ev, _ = AC.saddle_summary(AC.spark_rows("saddle"))
    _, coupled_aux = AC.coupled_summary(AC.spark_rows("ws"))

    f1_e1, f1_eft = apply_f1(e1, eft, rebuild, amd, pw)
    f2_e2 = apply_f2(e2, dense_aux, dense_ev, boundary, tp_ev, tp_aux)
    f3_e2 = apply_f3(e2, saddle_ev, coupled_aux)
    f123_e2 = apply_f3(apply_f2(e2, dense_aux, dense_ev, boundary, tp_ev, tp_aux), saddle_ev, coupled_aux)
    return {
        "F0": {"e1": e1, "e2": e2, "eft": eft},
        "F1": {"e1": f1_e1, "e2": e2, "eft": f1_eft},
        "F2": {"e1": e1, "e2": f2_e2, "eft": eft},
        "F3": {"e1": e1, "e2": f3_e2, "eft": eft},
        "F123": {"e1": f1_e1, "e2": f123_e2, "eft": f1_eft},
    }


CHILD = '''import importlib.util, json, sys
lane, sets_path, out_path = sys.argv[1:4]
spec = importlib.util.spec_from_file_location("w49_verdict_isolated", lane + "/verdict.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
with open(sets_path) as fh:
    sets = json.load(fh)
out = {name: mod.evaluate(v["e1"], v["e2"], v["eft"]) for name, v in sets.items()}
out["_isolation"] = {"isolated_flag": bool(sys.flags.isolated), "dont_write_bytecode": bool(sys.dont_write_bytecode),
                     "w49_lane_on_sys_path": any(lane == p for p in sys.path)}
with open(out_path, "w") as fh:
    json.dump(out, fh, sort_keys=True)
'''


def run_child(sets):
    scratch = Path(tempfile.mkdtemp(prefix="w50_repair_sets_", dir=SCRATCH_ROOT))
    try:
        clone = scratch / "clone"
        subprocess.run(["git", "clone", "-q", "--no-hardlinks", str(AC.REPO), str(clone)], check=True)
        subprocess.run(["git", "-C", str(clone), "checkout", "-q", AC.MERGE], check=True)
        lane = clone / AC.W49_REL
        if (lane / "verdict.py").read_bytes() != AC.git_bytes(f"{AC.W49_REL}/verdict.py"):
            raise SystemExit("clone verdict.py differs from the audited merge")
        (scratch / "child.py").write_text(CHILD)
        (scratch / "sets.json").write_text(json.dumps(sets))
        cmd = ["nice", "-n", "10", str(clone / LOCAL_SH), "-I", "-B", str(scratch / "child.py"),
               str(lane), str(scratch / "sets.json"), str(scratch / "out.json")]
        proc = subprocess.run(cmd, cwd=str(clone), capture_output=True, text=True)
        if proc.returncode != 0:
            raise SystemExit(f"W49 verdict child failed: {proc.stderr[-2000:]}")
        return json.loads((scratch / "out.json").read_text())
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def main():
    check = "--check" in sys.argv[1:]
    sets = build_sets()
    out = run_child(sets)
    iso = out.pop("_isolation")
    committed = AC.w49_json("results/verdict.json")
    loaded_w49 = sorted(name for name, m in list(sys.modules.items())
                        if getattr(m, "__file__", None) and AC.W49_REL in str(getattr(m, "__file__", "")))
    result = {
        "F0": out["F0"]["verdict"],
        "F1": out["F1"]["verdict"],
        "F2": out["F2"]["verdict"],
        "F3": out["F3"]["verdict"],
        "F123": out["F123"]["verdict"],
        "F0_matches_committed": bool(out["F0"]["verdict"] == committed["verdict"]
                                     and out["F0"]["flags"] == committed["flags"]),
        "child_isolated": bool(iso["isolated_flag"] and iso["dont_write_bytecode"] and not iso["w49_lane_on_sys_path"]
                               and not loaded_w49),
        "failed": {name: out[name]["failed"] for name in ("F0", "F1", "F2", "F3", "F123")},
        "flags": {name: out[name]["flags"] for name in ("F0", "F1", "F2", "F3", "F123")},
        "isolation": dict(iso, parent_loaded_w49_modules=loaded_w49,
                          child="local.sh -I -B child.py inside a fresh --no-hardlinks clone at the audited merge"),
        "mapping_notes": MAPPING_NOTES,
        "inputs": {
            "F1_kernel": {k: sets["F1"]["e1"]["kernel"][k] for k in (
                "norm_error", "hilbert_max_rel_err", "residue_factorial_max_rel_err", "taylor_max_scaled_err",
                "endpoint_left_val", "endpoint_right_val", "Z_inf", "a2d_g0_R4", "a2d_g2_over_g0",
                "a2d_g3_over_g0", "c_hh_strict", "c_R2")},
            "F1_linear_pw": {k: v for k, v in sets["F1"]["e1"]["linear_pw"].items() if not isinstance(v, list)},
            "F2_boundary": sets["F2"]["e2"]["boundary"],
            "F2_grid_minima": {k: sets["F2"]["e2"]["grid"][k] for k in (
                "sub_ceiling_min_delay_minus_fd_error", "heavy_rungs_min_delay_minus_fd_error",
                "min_absorption_scaled", "size", "near_horizon")},
            "F2_quadrature_max": max(sets["F2"]["e2"]["quadrature_errors"]),
            "F2_tp": {k: v for k, v in sets["F2"]["e2"]["transplanckian_sub_ceiling"].items() if k != "rows"},
            "F3_pm": {k: sets["F3"]["e2"]["pm"][k] for k in ("theta_3pm_coeff", "theta_3pm_rel_err")},
            "F3_coupled_mode": {
                "sub": sets["F3"]["e2"]["grid"]["sub_ceiling_min_delay_by_mode"][-1],
                "heavy": sets["F3"]["e2"]["grid"]["heavy_rungs_min_delay_by_mode"][-1],
            },
        },
    }
    text = json.dumps(result, indent=1, sort_keys=True, allow_nan=False) + "\n"
    if check:
        if not OUT.is_file() or OUT.read_text() != text:
            raise SystemExit("repair_sets --check: differs from committed results/repair_sets.json")
        print("repair_sets --check ok:", {k: result[k] for k in ("F0", "F1", "F2", "F3", "F123")})
        return
    OUT.write_text(text)
    print(json.dumps({k: result[k] for k in ("F0", "F1", "F2", "F3", "F123", "F0_matches_committed",
                                             "child_isolated", "failed")}, indent=1))


if __name__ == "__main__":
    main()
