"""Mutate the target verifier inputs in isolated subprocesses or disposable copies."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from target_replay import TARGET, MIRROR, REPO, run

G1 = "g1_global_intersection"
G2 = "g2_4d_anomaly_spectrum"
G3 = "g3_2030_forecast_scorecard"
LED = "verification_ledger"
INVALID = "INVALID_FAIL_CLOSED"


def schema_cases(clone):
    env_target = clone / TARGET
    sys.path.insert(0, str(env_target))
    from verdict import classify
    sys.path.pop(0)
    original = (env_target/"results/evidence.json").read_bytes()
    cases = []

    def test(name, blob):
        result = classify(blob, repo_root=clone)["verdict"]
        cases.append({"name":name,"surface":"verdict JSON","accepted": result!=INVALID,
                      "result":result})

    mutations = [
        (G1,"scan_points_total",10000), (G1,"scan_points_total",True),
        (G1,"scan_points_total",9999), (G1,"surviving_fraction_regge_core",.053052),
        (G1,"surviving_fraction_regge_core",1.1),
        (G1,"surviving_fraction_regge_core",1e-323),
        (G1,"surviving_fraction_regge_lcdm",0),
        (G1,"sum_m_nu_lcdm_upper_ev",.16), (G1,"sum_m_nu_no_floor_ev",.01),
        (G1,"lambda_sp_cinf_gev",9e20), (G1,"frg_b_tot_canonical",-9),
        (G1,"core_p1_horizon_pass",1), (G1,"regge_6pt_max_slope",2.0),
        (G1,"rg_grid_pass_fraction",2), (G1,"rg_mu_central_gev",1.25e16),
        (G1,"unknown_metric",True),
        (G2,"candidate_families_enumerated",60), (G2,"anomaly_free_families_count",20),
        (G2,"perturbative_stable_s3_families_count",10), (G2,"chiral_diophantine_solutions_checked",10),
        (G2,"veltman_quad_cancellation_achievable_1loop",False),
        (G2,"sm48_weyl_count",47), (G2,"anomaly_free_families_count",100),
        (G3,"desi_y5_lcdm_tension_sigma_2030",999),
        (G3,"legend_nexo_io_falsification_sigma_2030",999),
        (G3,"so_neff_3gen_sigma_2030",999),
        (G3,"observatories_count",8), (G3,"roman_2026_sigma_cosmology",1),
        (G3,"competitor_frameworks_count",3), (G3,"g3_forecast_pass",False),
        (LED,"lean_warnings",1), (LED,"lean_mutations_killed",25),
        (LED,"gigalean_declarations",1), (LED,"gigalean_vbm_writes",1),
        (LED,"tamper_kills",9999), (LED,"paid_usd",1), (LED,"slope_R3",-2),
    ]
    for section,key,value in mutations:
        doc = json.loads(original)
        doc[section][key] = value
        test(f"{key} <- {value}", json.dumps(doc).encode())
    for label, blob in {
        "UTF-8 BOM": b"\xef\xbb\xbf"+original,
        "duplicated primary key": b'{"schema_version": 1,'+original[1:],
        "unknown primary key": b'{"injected": 0,'+original[1:],
        "nonfinite float":original.replace(b"0.0530548095703125",b"NaN"),
        "overflow exponent":original.replace(b"0.0530548095703125",b"1e4000"),
        "exactly positive, underflows binary64": original.replace(
            b"0.0028839111328125",b"0").replace(b"0.0530548095703125",b"1e-4000"),
        "format-valid wrong baseline hash":original.replace(
            b"d12f394a5e7d2796d73cc9d4b361edf7f48d1ede961e3849263fd958cc434b14",b"0"*64),
    }.items():
        test(label,blob)
    return cases


def pin_cases(clone):
    root = clone / TARGET
    command = (sys.executable,"-B","-c","from lean_and_pins import check_cached_pins; check_cached_pins()")
    pinfile = root/"results/gigalean_pins.json"
    pinblob = pinfile.read_bytes()
    pin = json.loads(pinblob)
    cases=[]
    edits = {
        "empty declarations list": lambda d: d.update(pins=[]),
        "duplicate declaration pin": lambda d: d["pins"].__setitem__(1,d["pins"][0]),
        "wrong pin repo": lambda d: d["pins"][0].update(repo="example/wrong"),
        "wrong pin path": lambda d: d["pins"][0].update(path="wrong.lean"),
        "per-pin axiom count": lambda d: d["pins"][0].update(axiom_count=999),
        "HTTP error on all pins": lambda d: [r.update(http_status=403) for r in d["pins"]],
        "inflated declaration total": lambda d: d.update(total_declarations=99999),
        "boolean zero writes": lambda d: d.update(vbm_writes=False),
        "nonzero writes": lambda d: d.update(vbm_writes=1),
        "archive total axioms": lambda d: d.update(total_axioms=1),
        "wrong aggregate": lambda d: d.update(aggregate_sha256="0"*64),
        "unknown root field": lambda d: d.update(rogue=True),
    }
    for name, edit in edits.items():
        now = deepcopy(pin)
        edit(now)
        if name in {"empty declarations list","duplicate declaration pin"}:
            canon = (json.dumps([r["declarations_sha256"] for r in now["pins"]],
                                indent=2,sort_keys=True)+"\n").encode()
            now["aggregate_sha256"] = sha256(canon).hexdigest()
        pinfile.write_text(json.dumps(now))
        result = run(*command,cwd=root,check=False)
        cases.append({"name":name,"surface":"cached pins","accepted":result.returncode==0})
    pinfile.write_bytes(pinblob)
    return cases


def custody_cases(clone):
    root = clone / TARGET
    original_head = run("git","rev-parse","HEAD",cwd=clone).stdout.strip()
    step = (sys.executable,"-B","-c","import reproduce; reproduce.verify_custody(reproduce.REPO)")
    cases = []
    edits = [
        ("worktree drift",["report.md"],lambda x:x+"\nDrift.\n",False,True),
        ("committed mutable report",["report.md"],lambda x:x+"\nDrift.\n",True,True),
        ("committed frozen reducer",["verdict.py"],lambda x:x+"\n# Drift.\n",True,True),
        ("replaced Lean proof checker",["lean_and_pins.py"],
         lambda x:x.replace("lean_payload = run_lean_audit()", "lean_payload = parse(OUT_LEAN.read_bytes())"),True,True),
        ("committed one-sided edit",["report.md"],lambda x:x+"\nDrift.\n",True,False),
        ("offline dispatcher no-op",["reproduce.py"],
         lambda x:x.replace("subprocess.run([sys.executable, \"-B\", \"-W\", \"error\", *args]",
                            "return\n    subprocess.run([sys.executable, \"-B\", \"-W\", \"error\", *args]"),True,True),
    ]
    for name, rels, change, commit, mirror in edits:
        for folder in (TARGET,MIRROR) if mirror else (TARGET,):
            for rel in rels:
                p = clone/folder/rel
                before = p.read_text()
                after = change(before)
                if before==after:
                    raise ValueError("empty mutation "+name)
                p.write_text(after)
        if commit:
            run("git","add","--",TARGET,MIRROR,cwd=clone)
            run("git","commit","-qm","Apply target custody mutation",cwd=clone)
        observed = run(*step,cwd=root,check=False)
        case = {"name":name,"surface":"git custody","accepted":observed.returncode==0}
        if name=="offline dispatcher no-op" and case["accepted"]:
            lean = clone/TARGET/"lean/Wave59GlobalThreePillar.lean"
            invalid = "theorem invalid : False := by rfl\n"
            replacement_sha = sha256(invalid.encode()).hexdigest()
            for folder in (TARGET,MIRROR):
                tree = clone/folder
                (tree/lean.relative_to(clone/TARGET)).write_text(invalid)
                receipt = tree/"results/lean_audit.json"
                receipt_data = json.loads(receipt.read_text())
                receipt_data["source_sha256"] = replacement_sha
                receipt.write_text(json.dumps(receipt_data,indent=2,sort_keys=True)+"\n")
                manifest = tree/"results/provenance_manifest.json"
                manifest_data = json.loads(manifest.read_text())
                manifest_data["results_sha256"]["results/lean_audit.json"] = sha256(receipt.read_bytes()).hexdigest()
                manifest.write_text(json.dumps(manifest_data,indent=2,sort_keys=True)+"\n")
            run("git","add","--",TARGET,MIRROR,cwd=clone)
            run("git","commit","-qm","Replace the proof with a false theorem",cwd=clone)
            case["full_verifier_accepts_invalid_lean"] = run(
                sys.executable,"-B","reproduce.py","--check",cwd=root,check=False).returncode==0
        cases.append(case)
        if commit:
            run("git","switch","--quiet","--detach",original_head,cwd=clone)
        else:
            run("git","restore","--",TARGET,MIRROR,cwd=clone)
    return cases


def battery():
    with TemporaryDirectory(prefix="wave59-tamper-") as folder:
        clone = Path(folder)/"clone"
        run("git","clone","-q","--shared","--single-branch","--no-tags",
            str(REPO),str(clone),cwd=REPO)
        run("git","switch","-q","--detach","da887bc83992d6abdea8715dc00328cbd439f77b",cwd=clone)
        rows = schema_cases(clone)+pin_cases(clone)+custody_cases(clone)
    return {"cases":len(rows),"accepted":sum(r["accepted"] for r in rows),
            "rejected":sum(not r["accepted"] for r in rows),
            "clone_removed":not Path(folder).exists(),"rows":rows}


if __name__ == "__main__":
    print(json.dumps(battery(),indent=2,sort_keys=True))
