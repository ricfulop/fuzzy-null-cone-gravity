"""Completion conditions backed by the independent Phase 2 measurements."""
from math import isfinite, log

from coupled_flow import trajectory
from eft_running import evaluate as evaluate_eft, threshold_couplings
from harvest_coupled import verify_combined
from phase_vectors import evaluate as check_betas
from phase2_sets import coupled_thresholds
from phase2_sets import evaluate as check_repair
from probe_a import RESULTS, read


def amd_complete(eft):
    good = all(row["native_status"] == "ADMISSIBLE"
               for key in ("live_scores","live_scores_2x") for row in eft[key])
    if not good or len(eft["live_scores"])!=36 or len(eft["live_scores_2x"])!=36:
        return False
    expected = {"g_3":"REJECT_COUPLED_SDP","coupled_wall":"REJECT_COUPLED_SDP",
                "M_eff":"FAIL_CLOSED_INVALID","missing_coefficient":"FAIL_CLOSED_INVALID"}
    keys = {(r["control"],r["unit"]) for r in eft["controls"]}
    return (len(keys)==len(eft["controls"])==8
            and all(r["native_status"]==expected[r["control"]] for r in eft["controls"]))


def match_thresholds(target, references, amd):
    card, rge, old_eft = (target[k] for k in ("parameters","rge","eft"))
    row = read(RESULTS/"coupled_central.json")
    central_couplings = coupled_thresholds({"central_trajectory":row["trajectory"]},card,row["row"])
    pinned_flow = trajectory(card,(0,0,0),rge["M_D"],12,log(rge["M_PQ_radial"]*1.01),8e-10)
    pinned_couplings = threshold_couplings(card,rge,pinned_flow)
    return {
        "eft_running_independent":evaluate_eft(card,row["row"],central_couplings,old_eft,references,amd),
        "eft_running_target_anchors":evaluate_eft(card,rge,pinned_couplings,old_eft,references,amd),
    }


def collect(repo, target, records):
    # Import and compare the pinned vectors on every replay.
    cov = target["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]
    dense = check_betas(cov)
    records["dense_69_state"] = dense
    ext = dense["FULL_UV"]
    baseline_dof = (len(ext["1"]["vector"]),len(ext["2"]["vector"]))
    residual = max(max(*row["reference_residual"].values(),row["compressed_residual"],
                       row["out_of_basis_yukawa"],row["out_of_basis_scalar"])
                   for p in dense.values() for row in p.values())
    tests = {"dense_69_state": baseline_dof==(69,69) and len(dense)==8 and residual<1e-12}

    inflation = read(RESULTS/"covariant_inflation.json")
    v = inflation["baseline"]
    for k in ("r","A_s","n_s","H_star_GeV"):
        if not all(abs(x[k]/v[k]-1)<1e-5 for x in inflation.values()):
            raise ValueError(f"Inflation convergence check failed for {k}")
    tests["inflation_and_axion"] = (all(isfinite(value) for row in inflation.values() for value in row.values())
                                  and all(row["beta_iso"]<1e-18 for row in inflation.values())
                                  and 0.1176 < records["early_cosmology"]["axion"]["Omega_h2_at_mH_800"] < 0.1224)
    s = read(RESULTS/"spurion_flow.json")
    tests["spurions"] = (s["coupled_row"]["min_unit_sphere_V4_lower_bound"]>0
                        and s["coupled_row"]["min_lambda_H"]>0
                        and max(s["fcnc"]["Z_mix"]["bounds_ratios"].values())<1
                        and all(max(rec["tree_C4_reference_ratios"].values())<1
                                for key,rec in s["fcnc"].items() if key in ("A","B"))
                        and max(r["lH3B"] for r in s["spurion_probes"].values())>0)

    e = records["eft_running_target_anchors"]
    f = records["eft_running_independent"]
    spark_path = RESULTS/"spark_coupled.json"
    spark = read(spark_path) if spark_path.is_file() else None
    if spark:
        verify_combined(spark,read(RESULTS/"spark_shard_plan.json"),target["rge"])
    tests["spark_boxes"] = bool(spark and len(spark["grids"]["2"])==125
                                and len(spark["grids"]["3"])==343 and len(spark["degenerate"])==27)
    phase2 = check_repair(repo,spark,dense,e,inflation,records["early_cosmology"]["axion"],records["reheating"])
    records["phase2_repair_sets"] = phase2
    if phase2["eft_on_spark_anchors"]:
        tests["all_wilson_shifts_and_amd01"] = all(amd_complete(x)
                                for x in (e,f,phase2["eft_on_spark_anchors"]))
    else:
        tests["all_wilson_shifts_and_amd01"] = amd_complete(e) and amd_complete(f)
    return tests,phase2["sets"]
