"""Verify custody, rerun the local audit, and classify canonical evidence offline."""
import argparse
from copy import deepcopy
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import re
import runpy
import subprocess
import sys

from target_replay import TARGET, ENV

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LANE = "exploratory/wave59_audit_x_global_3pillar"
MIRROR = "artifacts/wave59-audit-x-global-3pillar-2026-12-10"
BASE = "da887bc83992d6abdea8715dc00328cbd439f77b"
FREEZE = "3724d40f71b30ee784d5c8ec5b95427e52617694"
FROZEN_SHA256 = {
    "design_gate.json": "3012366228d7ef982d40052cde9588310ccb473ab61dd144dd423f4de717e88c",
    "verdict.py": "8c7fa4da4358e08226b243924358f580cb7090e0a4e75b77de706a3696101efe",
    "tests/test_gate.py": "38135261fd22886c8842dc9e55ad877db2dff00a95556a8b699ea70b4d9f1ea8",
}
PINNED_INPUTS = (
    TARGET+"/pillar_g1.py", TARGET+"/pillar_g2.py", TARGET+"/results/pillar_g3.json",
    TARGET+"/results/gigalean_pins.json", TARGET+"/lean_and_pins.py",
    TARGET+"/lean/Wave59GlobalThreePillar.lean", TARGET+"/verdict.py",
    TARGET+"/assemble.py", TARGET+"/reproduce.py",
    "exploratory/wave58_einstein_nonminimal_sequestered_de/results/evidence.json",
)
PRIVATE = re.compile(rb"/(?:users|home|private|mnt|volumes)/|\bchat_[0-9a-f-]{36}\b", re.I)
IPV4 = re.compile(rb"(?<![0-9.])(?:[0-9]{1,3}\.){3}[0-9]{1,3}(?![0-9.])")


def require(test, message):
    if not test:
        raise ValueError(message)


def parse(blob):
    def unique(items):
        out = {}
        for key,value in items:
            require(key not in out,"duplicate key: "+key)
            out[key] = value
        return out
    def bad_constant(token):
        raise ValueError("nonfinite constant: "+token)
    return json.loads(blob,object_pairs_hook=unique,parse_constant=bad_constant)


def write(path, item):
    path.write_text(json.dumps(item,indent=2,sort_keys=True,allow_nan=False)+"\n")


def git(repo, *args):
    return subprocess.check_output(["git",*args],cwd=repo)


def object_exists(repo, rev):
    return subprocess.run(["git","cat-file","-e",rev+"^{commit}"], cwd=repo,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode==0


def sha(blob):
    return sha256(blob).hexdigest()


def owned(repo, commit, tree):
    found = {}
    for row in git(repo,"ls-tree","-rz",commit,"--",tree).split(b"\0"):
        if row:
            metadata, path = row.decode().split("\t",1)
            mode,kind,blob = metadata.split()
            require(mode=="100644" and kind=="blob","owned path is not a regular file")
            found[path.removeprefix(tree+"/")] = blob
    return found


def paths(repo, rev):
    return {p.decode() for p in git(repo,"diff-tree","-r","--no-commit-id","--no-renames",
                                     "--name-only","-z",rev+"^",rev).split(b"\0") if p}


def hygiene(file):
    if file.suffix==".pdf":
        blob = subprocess.check_output(["pdftotext",str(file),"-"])
    elif file.suffix==".png":
        # PNG stream is compressed. There are no descriptive metadata chunks.
        data = file.read_bytes()
        require(not any(m in data for m in (b"tEXt",b"iTXt",b"zTXt")), "PNG text metadata")
        return
    else:
        blob = file.read_bytes()
    require(not PRIVATE.search(blob), "private host path or chat id: "+file.name)
    for ip in IPV4.findall(blob):
        require(not all(int(octet)<=255 for octet in ip.split(b".")), "IP address in "+file.name)
    require(bytes((111,114,120)) not in blob.lower(),"reserved token in "+file.name)
    require(not any(chr(c).encode() in blob for c in (0x2013,0x2014)),"en/em dash in "+file.name)


def custody(repo=REPO):
    require(git(repo,"rev-parse","--is-shallow-repository").strip()==b"false","shallow history")
    head = git(repo,"rev-parse","HEAD").decode().strip()
    history = set(git(repo,"rev-list",head).decode().splitlines())
    require(BASE in history,"baseline missing")
    design = parse((HERE/"design_gate.json").read_bytes())
    for bad in design["forbidden_ancestors"]:
        exists = object_exists(repo,bad)
        require(bad not in history and not (exists and bad in history),"forbidden ancestry")
    reachable = object_exists(repo,FREEZE) and FREEZE in history
    if reachable:
        require(git(repo,"rev-parse",FREEZE+"^").decode().strip()==BASE,"freeze parent drift")
        expected = {f"{tree}/{item}" for tree in (LANE,MIRROR) for item in FROZEN_SHA256}
        require(paths(repo,FREEZE)==expected,"freeze path drift")

    scoped = git(repo,"rev-list","--full-history",f"{BASE}..{head}","--",LANE,MIRROR).decode().splitlines()
    require(bool(scoped),"owned history missing")
    for rev in scoped:
        parents = git(repo,"rev-list","--parents","-n","1",rev).split()
        if len(parents)==2:
            require(all(p.startswith((LANE+"/",MIRROR+"/")) for p in paths(repo,rev)),
                    "unrelated files in owned commit")
        lane = owned(repo,rev,LANE)
        require(lane==owned(repo,rev,MIRROR),"owned tree mismatch in history")
        for file,digest in FROZEN_SHA256.items():
            require(file in lane and sha(git(repo,"cat-file","blob",lane[file]))==digest,
                    "frozen digest drift: "+file)
    subprocess.run(["diff","-rq",str(repo/LANE),str(repo/MIRROR)],check=True)
    for relative in (LANE,MIRROR):
        root = repo/relative
        saved = owned(repo,head,relative)
        disk = set()
        for file in root.rglob("*"):
            rel = file.relative_to(root).as_posix()
            require(not file.is_symlink() and "__pycache__" not in rel and not rel.endswith(".pyc"),
                    "disallowed path: "+rel)
            if file.is_file():
                disk.add(rel)
                hygiene(file)
                require(rel in saved and file.read_bytes()==git(repo,"cat-file","blob",saved[rel]),
                        "worktree drift: "+rel)
        require(disk==set(saved),"worktree payload mismatch")
    require(not git(repo,"status","--porcelain","--",LANE,MIRROR),"owned paths dirty")
    for path in PINNED_INPUTS:
        require((repo/path).read_bytes()==git(repo,"show",BASE+":"+path),"baseline input drift: "+path)
    print(f"Custody PASS | task0_reachable={reachable} | scoped_commits={len(scoped)} | files_each={len(saved)}",
          flush=True)
    return reachable


def counterfactuals(evidence, classify, intersection):
    result = {}
    tests = (
        ("F0_frozen", {}, "AMENDED"),
        ("F1_empty_core", {"core_reproduced":False}, "REFUTED"),
        ("F2_no_tensions", {"tensions_reproduced":False}, "REFUTED"),
        ("F3_all_audit_criteria", dict.fromkeys(evidence["criteria"],True),"CONFIRMED"),
        ("F4_forecast_repaired", {"forecast_supported":True},"AMENDED"),
        ("F5_verifier_repaired", {"verifier_sound":True},"AMENDED"),
        ("F6_central_unresolved", {"core_reproduced":None},"UNRESOLVED"),
    )
    for name,replacements,expected in tests:
        doc = deepcopy(evidence)
        doc["criteria"].update(replacements)
        try:
            observed = classify(doc)
        except ValueError:
            observed = "UNRESOLVED"
        require(observed==expected,"counterfactual mismatch: "+name)
        result[name]=observed
    result["F7_amplitude_floor"] = intersection["six_amplitude_floor"]["core"]
    result["F8_alternate_CMB_cap"] = intersection["six_alternate_cmb_lcdm"]["ratio"]
    result["F9_replace_monotonic_Holst_mask"] = {
        key:intersection[key]["pointwise_litim_as"] for key in ("six","seven")
    }
    return result


def calc_evidence(inputs):
    intersection,spectrum,forecast,proofs,tamper,replay,pins = (
        inputs[name] for name in ("intersection","spectrum","forecast","proofs",
                                  "tamper","target_replay","live_pins"))
    criteria = {
        "core_reproduced": (
            intersection["six"]["core"]==3477 and intersection["seven"]["core"]==190
            and intersection["six"]["lcdm"]==189 and intersection["corners_pass"]==27
            and intersection["corner_min_lambda"]>0 and intersection["six_amplitude_floor"]["core"]>0
            and isclose(intersection["M_U_GeV"],1.805170121835075e16,rel_tol=1e-7)
            and intersection["walls"]["six_counts"]==intersection["walls"]["seven_counts"]==[0,0,0]),
        "tensions_reproduced": (
            isclose(intersection["frg"]["B_tot_canonical"],234.8)
            and not any(intersection["frg"]["canonical_roots"].values())
            and all(gap>1 for gap in intersection["walls"]["unscreened_gaps"])
            and all(residual>1e-5 for residual in intersection["walls"]["lorentz_residuals"])),
        "census_reproduced": (
            [spectrum[key] for key in ("candidates","controls_rejected","anomaly_free",
                                      "stable_S3_label","zero","minus_129","parity_matches")]
            ==[65,6,59,45,8,2,65]
            and spectrum["mass_moments_example"]["Str4"]!=0),
        "forecast_supported": forecast["precise_joint_likelihoods_established"],
        "verifier_sound": not any(row.get("full_verifier_accepts_invalid_lean")
                                  for row in tamper["rows"]),
        "sensitivity_robust": (intersection["wide_alpha_min_lambda"]>0 and
                               intersection["six_alternate_cmb_lcdm"]["ratio"]>15 and
                               intersection["six"]["pointwise_litim_as"]==0),
    }
    doc = {"schema":1, "criteria":criteria, "probes":{
        "replay":{"target_tests": replay["pytest_summary"],"files":replay["files"],
                  "assembly_exit":replay["target_assembly_status"],
                  "full_replay_exit":replay["target_check_status"],
                  "tamper_cases":tamper["cases"],"accepted_tamper_cases":tamper["accepted"]},
        "intersection":{"six":intersection["six"],"seven":intersection["seven"],
                        "M_U_GeV":intersection["M_U_GeV"],"corners":intersection["corners_pass"],
                        "amp_cut":intersection["six_amplitude_floor"],"walls":intersection["walls"]},
        "spectrum_and_forecast":{"census":spectrum["candidates"],"survivors":spectrum["stable_S3_label"],
                                 "forecast_rows":forecast["observatory_rows"],
                                 "comparison_cells":forecast["comparison_cells"]},
        "proofs":{"new_mutations":proofs["new_kills"],"target_mutations":proofs["target_kills"],
                  "live_matches":pins["matches"],"live_declarations":pins["live_declarations"],
                  "vbm_writes":pins["vbm_writes"]},
        "counterfactuals":{"count":10,"figure_sets":2},
    }}
    return doc


def compare_tree(actual, expected):
    """Allow roundoff for numerical solvers while requiring exact discrete findings."""
    if type(actual) is float and type(expected) is float:
        return isclose(actual,expected,rel_tol=3e-7,abs_tol=2e-10)
    if type(actual) is dict and type(expected) is dict:
        return actual.keys()==expected.keys() and all(compare_tree(v,expected[k]) for k,v in actual.items())
    if type(actual) is list and type(expected) is list:
        return len(actual)==len(expected) and all(compare_tree(v,w) for v,w in zip(actual,expected))
    return type(actual) is type(expected) and actual==expected


def main():
    cli = argparse.ArgumentParser()
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--assemble",action="store_true")
    args = cli.parse_args()
    os.environ.update({key: ENV[key] for key in (
        "OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","PYTHONDONTWRITEBYTECODE")})
    if args.check:
        custody()
    results = HERE/"results"
    names = ("intersection","spectrum","forecast","proofs","tamper","target_replay","live_pins")
    inputs = {name:parse((results/(name+".json")).read_bytes()) for name in names}
    doc = calc_evidence(inputs)
    classify = runpy.run_path(str(HERE/"verdict.py"))["classify"]
    cf = counterfactuals(doc,classify,inputs["intersection"])
    expected = {"evidence":doc,"counterfactuals":cf,"verdict":{"verdict":classify(doc)}}
    if args.assemble:
        for name,value in expected.items():
            write(results/(name+".json"),value)
        return
    for name,value in expected.items():
        require(parse((results/(name+".json")).read_bytes())==value,"assembled evidence drift: "+name)
    for name in ("intersection","spectrum","forecast","proofs","tamper"):
        actual = parse(subprocess.check_output([sys.executable,"-B","-W","error",name+".py"],
                                               cwd=HERE,env=os.environ))
        require(compare_tree(actual,inputs[name]),"offline replay mismatch: "+name)
        print(name+" PASS",flush=True)
    subprocess.run([sys.executable,"-B","-W","error","figures.py"],cwd=HERE,env=os.environ,check=True)
    print("Verdict "+classify(parse((results/"evidence.json").read_bytes())),flush=True)


if __name__=="__main__":
    main()
