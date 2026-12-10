"""Build the frozen audit decision from independently checked evidence."""
import json
import math
from pathlib import Path

from custody import FROZEN,GATE,W50,audit_git
from harvest import RUNS,decode
from lean_check import check as lean_check
from verdict import reduce


def load(root,name):
    return json.loads((root/"results"/(name+".json")).read_text())


def spark_record(root,repo,suffix=""):
    raw=(root/"results"/f"spark_transport{suffix}.txt").read_bytes()
    payload,receipt=decode(raw,repo)
    ledger=load(root,"spark_ledger"+suffix)
    return (payload==(root/"results"/f"spark_payload{suffix}.json").read_bytes()
            and all(v==ledger[k] for k,v in receipt.items() if k not in ("raw_log_sha256","raw_log_bytes"))
            and len(ledger["raw_log_sha256"])==64 and ledger["raw_log_bytes"]>=len(raw)
            and RUNS[ledger["runId"]][3]==suffix)


def evaluate(root,repo,live_lean=False):
    from hashlib import sha256
    got=audit_git(repo)
    numbers=load(root,"report_numbers")
    sc=load(root,"spark_payload")
    h1=load(root,"horizon")
    h3=load(root,"scale")
    r=load(root,"w50_replay")
    lean=load(root,"lean")
    matching=load(root,"matching")
    sensitivity=load(root,"reducer_sensitivity")
    mass=load(root,"massive_soft")
    base=W50+"/results/spark_ledger.json"
    replay_hash=json.loads((repo/base).read_text())["raw_log_sha256"]
    rng=sc["five_point"]
    from fractions import Fraction
    def momentum(row):
        l,t=row["spinors"]
        return all(sum(Fraction(x[i])*Fraction(y[j]) for x,y in zip(l,t))==0
                   for i in range(2) for j in range(2))
    def check(value,evidence):
        return {"passed":bool(value),"evidence":evidence}
    def claim(assessment,evidence):
        return {"assessment":assessment,"evidence":evidence}

    checks={
        "tree_and_frozen_blobs":check(
            got["tree_at_base"]==got["tree_at_author"] and got["freeze_parent"]==GATE["baseline"]
            and not got["freeze_is_ancestor_exit"]
            and all(len(set(hashes))==1 for hashes in got["wave50_task0"].values())
            and all(sha256((root/f).read_bytes()).hexdigest()==got["own_task0"][f] for f in FROZEN),
            "Pinned tree equality, freeze parent and original/current blob hashes"),
        "forbidden_ancestry":check(set(got["forbidden_exit_codes"].values())=={1},"Four Git ancestry probes"),
        "isolated_replay":check(
            r["reproduce"].startswith("HORIZON_PAGE_5PT_BRIDGE_VERIFIED") and not r["git_status"]
            and r["pytest_passed"]==GATE["replay_expected_pytest"]
            and r["lean"]["mutations_killed_count"]==GATE["replay_expected_lean_mutations"]
            and r["original_log_sha256"]==replay_hash,"results/w50_replay.json"),
        "report_numbers":check(
            numbers["comparison_count"]==len(numbers["checks"])>=200
            and all(math.isfinite(row["archive"]) for row in numbers["checks"]),"results/report_numbers.json"),
        "spark_transport_and_resources":check(
            spark_record(root,repo) and spark_record(root,repo,"_initial"),"results/spark_ledger.json and initial-run companion"),
        "fresh_exact_kinematics":check(len(rng["fresh"])==4 and all(momentum(row) for row in rng["fresh"])
            and all(len(row["channels"])==8 for row in rng["fresh"])
            and len(rng["single_soft"])==30 and len(rng["collinear"])==48,
            "Exact Fraction contractions, fresh four-sector rows and parity partners"),
        "live_lean_mutations":check(
            len(lean["killed"])==len(lean["theorems"]) and lean["theorems"]
            and all(lean[key]==0 for key in ("warnings","imports","sorry"))
            and (not live_lean or lean==lean_check()),"results/lean.json"),
    }
    max_proxy=max(row["tree_proxy_slopes"]["hhhhh/False"][1] for row in sc["regge"])
    dense_rows=h1["isolated_dense_and_ablation"]["dense_comparisons"]
    dense_missing=any(not compare for area,compare in numbers["semantic_checks"]["line_40_and_42_dense_comparison_schedule"]
                      if area in (2**21,2**22))
    below=all(row["fitted_max_area"] < row["area_min"] for row in h1["species"].values())
    soft=max(row.get("s1_rel",row["s0_rel"]) for row in rng["single_soft"])
    coll=max(row["relative"] for row in rng["collinear"] if row["eps"]=="1/1000000000000000")
    cert=GATE["tolerances"]
    claims={
        "h1_high_area":claim("contradicted" if dense_missing and all(row["sparse_vs_dense_max_err"]>0 for row in dense_rows) else "amend",
                             "Published five-rung comparison included two skipped rungs. Live errors and independent Principal3D ratios in results/horizon.json"),
        "h1_thermodynamics":claim("amend" if below else "supported","Published ladder was below both species minima. Independent above-threshold Verlinde slope and finite matrix controls in results/horizon.json"),
        "h1_dynamics":claim("amend","Constructed finite Hamiltonian passes an explicit cell cross-term ablation. No Lorentz intertwiner or derived evaporation map in report.md"),
        "h1_boundary_scope":claim("amend","Nonzero capped-edge norm and different staircase ladder in results/report_numbers.json and results/horizon.json"),
        "h2_single_soft":claim("supported" if soft<=cert["soft_relative"] else "undetermined",
                               "Converged fresh leading and subleading results at fixed amplitude convention in results/spark_payload.json"),
        "h2_double_soft":claim("amend","Two independent draws per helicity choice and two nonzero softness scales. Separate generic contact residues remain open"),
        "h2_collinear":claim("supported" if coll<=cert["collinear_relative"] else "undetermined",
                             "Fresh physical channel branch and disclosed orientation signs in results/spark_payload.json"),
        "h2_massive_1_to_3":claim("amend","Stable simple poles and convergent massive-soft magnitude ratios under finite tension. Projection is elastic"),
        "h2_massive_4_to_5":claim("amend" if all(row["min_active"]>0 for row in sc["thresholds"][-2:]) and len(mass)==5 else "undetermined",
                               "Exact elastic projections, finite-tension Laurent scans and independent soft test. Full five-point norm matrix remains open"),
        "h2_multiregge":claim("contradicted" if max_proxy>cert["growth_bound"] else "amend",
                             "Forward counterexample for the published product proxy in results/spark_payload.json"),
        "h2_four_point_matching":claim("contradicted" if matching["eh_shift"]>0 and matching["fermion_shift"]>0 else "undetermined",
                                       "Nonzero Wave 49 contact shifts absent from the declared Wave 50 four-point soft target"),
        "h3_ledger":claim("supported" if max(v for r in h3["rows"].values() for v in r["relative_errors"].values())<cert["scale_relative"] else "undetermined",
                          "Independent units, lifetimes, ratios, and optical threshold in results/scale.json"),
        "h3_cross_baseline":claim("amend","Different W=292 anchors explain the per-sector calibration shift"),
        "h3_reducer":claim("amend" if sensitivity["F123"]["evaluation"]["failed"] else "undetermined",
                           "Isolated repair-grid response and accepted false-data controls in results/reducer_sensitivity.json"),
    }
    record={"checks":checks,"claims":claims}
    return {"verdict":reduce(record),"record":record,"custody":got}


if __name__=="__main__":
    root=Path(__file__).resolve().parent
    print(json.dumps(evaluate(root,root.parents[1],live_lean=True),indent=2,sort_keys=True))
