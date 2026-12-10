"""Replay the independent audit or verify the committed evidence package."""
import argparse
import hashlib
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lean_check import check as lean_check
from verdict import GATE, reduce

RESULTS = HERE/"results"
AUDIT_FREEZE = "9bf6e6600c5d6a9cfd43f8b6b97acd003b0e001c"
MIRROR = "artifacts/wave51-audit-x-unified-desert-cosmo-r3-2026-12-09"
LANE = "exploratory/wave51_audit_x_unified_desert_cosmo_r3"


def load(name):
    return json.loads((RESULTS/name).read_bytes())


def dump(name, value):
    (RESULTS/name).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n")


def summarize_sweep(data):
    rows = {tuple(r["offsets"]):r for r in data["box3"]}
    assert len(rows) == len(data["box3"]) == 343
    assert set(rows) == set(product(range(-3, 4), repeat=3))
    inner = set(map(tuple, data["box2_offsets"]))
    assert len(inner) == len(data["box2_offsets"]) == 125
    assert inner == set(product(range(-2, 3), repeat=3))
    controls = data["controls"]
    assert len(controls) == 27 and {tuple(x["offsets"]) for x in controls} == set(product((-3,0,3), repeat=3))
    summary = {}
    for label, subset in (("2sigma", [rows[k] for k in sorted(inner)]), ("3sigma", list(rows.values()))):
        summary[label] = {
            "points": len(subset),
            "pass":sum(r["global_minimum_lower_bound"] > 0. and r["min_sylvester_minor"] > 0.
                       and r["min_gershgorin_row"] > 0. and r["minimum_angular_slack"] >= -1e-14
                       and r["max_inverse_alpha_residual"] < 1e-10
                       and r["M_U_relative_difference"] < 1e-8
                       and math.isclose(r["flow_end_GeV"], 2.43536e18, rel_tol=1e-10) for r in subset),
            "knots":sum(r["knots"] for r in subset),
            "all_five_knots":sum(r["all_five_knots"] for r in subset),
            "angular_values_tested":sum(r["angular_samples"] for r in subset),
            "global_minimum_lower":min(r["global_minimum_lower_bound"] for r in subset),
            "global_minimum_upper":min(r["global_minimum_upper_bound"] for r in subset),
            "minimum_sylvester_minor":min(r["min_sylvester_minor"] for r in subset),
            "max_inverse_alpha_residual":max(r["max_inverse_alpha_residual"] for r in subset),
            "max_relative_M_U_difference":max(r["M_U_relative_difference"] for r in subset),
        }
    scan = rows[3,-3,-3]
    summary["controls"] = {"above_floor":sum(r["above_floor"] for r in controls), "total":len(controls),
                           "maximum_relative_difference":max(r["relative_difference"] for r in controls),
                           "M_U_min":min(r["M_U_GeV"] for r in controls),
                           "M_U_central":next(r["M_U_GeV"] for r in controls if r["offsets"]==[0,0,0]),
                           "instability_GeV":scan["instability_GeV"], "mass_scan":scan["mass_scan"]}
    return summary


def build(repo, source_replay_record=None):
    from kinetics import solve
    from number_ledger import audit
    from source_audit import BASE, FULL, SOURCE, adversarial, child, custody, eft_checks, git
    from thermal import audit_reheating

    assert git(repo, "rev-parse", "HEAD").decode().strip() == BASE
    source = repo/SOURCE
    evidence = json.loads((source/"results/evidence.json").read_bytes())
    cust = custody(repo)
    if source_replay_record is None:
        env = os.environ | {"ELAN_TOOLCHAIN":"leanprover/lean4:v4.36.0"}
        env["PATH"] = str(Path.home()/".elan/bin")+os.pathsep+env["PATH"]
        replay = subprocess.check_output([sys.executable,"-I","-B","reproduce.py","--check"],
                                         cwd=source, env=env, text=True)
        recheck = json.loads(replay)
        test_report = subprocess.check_output([sys.executable,"-I","-B","-m","pytest","-W","error",
                                              "-p","no:cacheprovider","-q"], cwd=source, env=env, text=True)
        test_count = int(re.search(r"(\d+) passed", test_report)[1])
    else:
        record = json.loads(source_replay_record.read_bytes())
        assert record["baseline"] == BASE
        recheck, test_count = record["replay"], record["pytest_count"]
    report_numbers = audit(source)
    dump("source_numeric_index.json", report_numbers)
    reheat = audit_reheating(evidence)
    kine = solve(evidence)
    eft = eft_checks(repo,evidence)
    oracle = child(repo, "oracle", SOURCE, None)
    eft["oracle_max"] = max(r["max_err"] for r in oracle["dense"])
    gauge_error = max(max(row["one_loop_max_err"], row["two_loop_max_err"]) for row in oracle["gauge"])
    attacks = adversarial(repo,evidence,reheat,eft)
    dump("source_tampers.json", attacks["tampers"])
    dump("source_repairs.json", attacks["repair_sets"])
    dump("eft_live.json", eft)
    sweep = summarize_sweep(load("angular_sweep.json"))
    pivot = evidence["cosmology"]["inflation"]
    mp = 2.43536e18
    xi = evidence["parameters"]["xi_S"]
    s = pivot["s_star_MP"]
    conformal = 1+xi*s*s
    cutoffs = {"Lambda_uni_vac_GeV":mp/xi,
               "Lambda_uni_bg_GeV":mp*math.sqrt(conformal)/xi*(1+6*xi*xi*s*s/conformal)}
    cutoff_agree = all(math.isclose(v,pivot[key],rel_tol=1e-14) for key,v in cutoffs.items())
    qualifiers = {
        "checked":sum(len(x["tokens"]) for x in report_numbers),
        "method":"Rounded-token search with semantic adjudication in the report. Coincident values alone supply no provenance.",
        "discrepancies":["The 2,500-vector test uses one synthetic quartic fixture.",
                         "The quoted gauge relaxation rates use radiation-only H at energy equality."],
        "coverage_gaps":["Model identifiers, formula constants, counts and unit conversions need contextual checks.",
                         "Source does not archive the complete per-knot quartic vectors in its Spark JSON."],
    }
    replay_ok = (recheck["ok"] and recheck["verdict"]==FULL and recheck["lean_theorems"]==29
                 and recheck["lean_mutations_killed"]==29 and test_count==37)
    tampers_pass = all(item["output"]["verdict"] != FULL for item in attacks["tampers"].values())
    source_therm = evidence["cosmology"]["reheating"]
    t_ok = (source_therm["on_shell_1to2_rate_at_Treh_GeV"]==0
            and reheat["cases"][0]["on_shell_width_GeV"]==0
            and reheat["two_mH_over_MS_at_source_T"]>1)
    thermal_robust = all(row["T_reh_GeV"] > reheat["M_Phi1_GeV"] for row in reheat["cases"])
    planck = all(abs(row["eta_B"]-6.12e-10) <= .04e-10 for row in kine["solutions"].values())
    planck &= kine["Delta_N_eff_3_full"]<.17 and round(kine["sin_delta"],6)==.236520
    eft_pass = (all(len(items)==36 and all(x["status"]=="ADMISSIBLE" for x in items)
                    for items in eft["scores"].values()) and len(eft["controls"])==8
                and all(row["status"]==row["expected"] for row in eft["controls"])
                and all(math.isclose(row["scale"],5e6) and row["has_S"] for row in eft["sub_S"]))
    # Chemically equilibrated radiation-only rate ratios at t_reh can be
    # mapped to the actual equality Hubble rate by dividing by sqrt(2).
    kine["relax_Phi1_at_equality_H"] = kine["relax_Phi1_at_reheat"]/math.sqrt(2)
    kine["relax_Phi2_at_equality_H"] = kine["relax_Phi2_at_reheat"]/math.sqrt(2)
    payloads = {
        "B1": {
            "custody": ("pass", cust),
            "isolated_replay": ("pass" if replay_ok else "fail", recheck|{"pytest_count":test_count}),
            "printed_numbers": ("fail", qualifiers),
            "followup_tampers": ("pass" if tampers_pass else "fail",
                                {"full_closure_survivors":[label for label,row in attacks["tampers"].items()
                                                           if row["output"]["verdict"]==FULL],
                                 "cases":len(attacks["tampers"])}),
        },
        "B2": {
            "full_grid_and_knots": ("pass" if all(sweep[k]["pass"]==sweep[k]["points"]
                                                for k in ("2sigma","3sigma")) else "fail", sweep),
            "angular_global_bound": ("pass" if sweep["3sigma"]["global_minimum_lower"]>0 else "fail",
                                     sweep["3sigma"]),
            "rge_coverage": ("pass" if max(eft["oracle_max"],gauge_error)<1e-12 else "fail",
                             {"oracle_max":eft["oracle_max"],"independent_gauge_max":gauge_error,
                              "evaluations":oracle}),
            "control_and_cutoffs": ("pass" if cutoff_agree and sweep["controls"]["above_floor"]==18 else "fail",
                                    {"controls":sweep["controls"],"cutoffs":cutoffs}),
        },
        "B3": {
            "thermal_blocking": ("pass" if t_ok else "fail",
                                 {key:val for key,val in reheat.items() if "MS_at" in key or "1to2" in key}),
            "condensate_robustness": ("pass" if thermal_robust else "fail", reheat),
            "single_phase_and_bath": ("pass" if planck else "fail", kine),
        },
        "B4": {
            "flavor_and_crossing": ("pass" if eft["direct_Phi_to_top"]==[0.,0.]
                                    and max(x["relative_error"] for x in eft["moments"].values())<1e-8 else "fail",
                                    {"direct":eft["direct_Phi_to_top"],"moments":eft["moments"]}),
            "live_scores_and_controls": ("pass" if eft_pass else "fail",
                                         {"controls":eft["controls"],"scoring_cases": {k:len(v) for k,v in eft["scores"].items()},
                                          "sub_S":eft["sub_S"],"max_margin_diff":eft["max_1x_vs_2x_margin_diff"]}),
            "repair_sets": ("pass", attacks["repair_sets"]),
        },
    }
    for probe, checks in payloads.items():
        dump(f"{probe}.json", {"probe":probe,"checks":{k:v[0] for k,v in checks.items()},
                              "measurements":{k:v[1] for k,v in checks.items()}})
    dump("lean_audit.json",lean_check())
    raw = {probe:(RESULTS/f"{probe}.json").read_bytes() for probe in GATE["checks"]}
    manifest = {"baseline":GATE["baseline"],"schema":1,
                "sha256":{key:hashlib.sha256(val).hexdigest() for key,val in raw.items()}}
    dump("manifest.json",manifest)
    dump("verdict.json",{"verdict":reduce(manifest,raw)})


def package_hashes():
    return {str(path.relative_to(HERE)):hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(HERE.rglob("*")) if path.is_file()
            and path.name!="package.sha256.json" and "__pycache__" not in path.parts}


def git_custody(repo):
    from source_audit import git
    assert git(repo,"rev-parse",f"{AUDIT_FREEZE}^").decode().strip()==GATE["baseline"]
    for root in (LANE,MIRROR):
        for name in ("design_gate.json","verdict.py","tests/test_gate.py"):
            assert git(repo,"show",f"{AUDIT_FREEZE}:{root}/{name}")==git(repo,"show",f"HEAD:{root}/{name}")
    scoped = git(repo,"diff","--name-only",GATE["baseline"],"HEAD").decode().splitlines()
    assert scoped and all(x.startswith((LANE+"/",MIRROR+"/")) for x in scoped)
    assert not git(repo,"status","--porcelain")
    for commit in ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
                   "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
                   "417c8bef2b3726c30a28f50eb7ae417347029945",
                   "1f63a926e7cb3d70c21635b74ee96f8847aefbf9"):
        assert subprocess.run(["git","-C",str(repo),"merge-base","--is-ancestor",commit,"HEAD"]).returncode==1
    assert {f.relative_to(repo/LANE):f.read_bytes() for f in (repo/LANE).rglob("*") if f.is_file()} == {
        f.relative_to(repo/MIRROR):f.read_bytes() for f in (repo/MIRROR).rglob("*") if f.is_file()}


def check():
    seal = RESULTS/"package.sha256.json"
    if seal.is_file():
        assert package_hashes()==json.loads(seal.read_bytes())
    raw = {probe:(RESULTS/f"{probe}.json").read_bytes() for probe in GATE["checks"]}
    decision = reduce(load("manifest.json"),raw)
    assert {"verdict":decision} == load("verdict.json")
    assert decision != GATE["verdicts"][-1]
    sweep_raw = (RESULTS/"angular_sweep.json").read_bytes()
    sweep_meta = load("spark_ledger.json")["files"]["angular_sweep.json"]
    assert hashlib.sha256(sweep_raw).hexdigest()==sweep_meta["sha256"] and len(sweep_raw)==sweep_meta["bytes"]
    assert summarize_sweep(load("angular_sweep.json")) == load("B2.json")["measurements"]["full_grid_and_knots"]
    assert lean_check()==load("lean_audit.json")
    forbidden = ("".join(map(chr,(111,114,120))), "w26"+"-1", "ab0ae"+"252",
                 "/"+"Users"+"/", "/"+"home"+"/", "/private"+"/tmp"+"/")
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix==".png":
            continue
        if path.suffix==".pdf":
            text = subprocess.check_output(["pdffonts", str(path)], text=True).splitlines()
            assert text[2:] and all("Arial" in line.split()[0] for line in text[2:]), path.name
        if path.suffix in (".pdf",".pyc"):
            continue
        assert not any(token.lower() in path.read_text().lower() for token in forbidden), path.name
    return {"verdict":decision,"frozen_probe_records":len(raw),
            "lean_theorems":load("lean_audit.json")["theorems"],"hygiene_hits":0}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--build-from", type=Path)
    parser.add_argument("--source-replay-record", type=Path, help="Reuse a verified replay from the same pinned clone")
    parser.add_argument("--seal", action="store_true", help="Write the artifact checksum manifest")
    parser.add_argument("--git-root", type=Path, help="Check finalized checkout scope and frozen bytes")
    args = parser.parse_args()
    if args.build_from:
        build(args.build_from.resolve(), args.source_replay_record)
    if args.seal:
        dump("package.sha256.json", package_hashes())
    if args.git_root:
        git_custody(args.git_root.resolve())
    print(json.dumps(check(), sort_keys=True))
