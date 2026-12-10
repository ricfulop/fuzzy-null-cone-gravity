"""Exercise the target's unchanged verifier in isolated subprocesses."""
from copy import deepcopy
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
TARGET = "exploratory/wave53_hardening_b4_page_6pt"
BASE = "09fb05bf13a8d0df4755512c61eb9338217d6476"
ENV = os.environ | {"PYTHONDONTWRITEBYTECODE":"1","PYTEST_DISABLE_PLUGIN_AUTOLOAD":"1"}
SCHEMA_CHILD = """
import gzip, json, pathlib, subprocess, sys
import verdict as v
root = pathlib.Path.cwd().parents[1]
fixture, target = sys.argv[1:]
raw = subprocess.check_output(['git','show',v.DESIGN['baseline_commit']+':exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz'],cwd=root)
result = pathlib.Path('results')
data = {k:v.parse((result/f).read_bytes()) for k,f in (
    ('card','toe_parameter_card_v5.json'),('gigalean','gigalean_pins_v5.json'),
    ('lean_audit','lean_audit.json'),('figure_data','figure_data.json'))}
data[target] = v.parse(pathlib.Path(fixture).read_bytes())
print(json.dumps(v.evaluate_schema_v5(v.read_sources(root),gzip.decompress(raw),**data)))
"""


def invoke(lane, *args):
    return subprocess.run([sys.executable,"-B",*map(str,args)],cwd=lane,env=ENV,
                          capture_output=True,text=True,check=False)


def load(lane, stem):
    return json.loads((lane/"results"/(stem+".json")).read_text())


def replay(repo):
    common = subprocess.check_output(
        ["git","rev-parse","--path-format=absolute","--git-common-dir"],cwd=repo,text=True
    ).strip()
    env = dict(ENV)
    if "LEAN_BIN" in env:
        env["PATH"] = str(Path(env["LEAN_BIN"]).parent)+os.pathsep+env["PATH"]
    with TemporaryDirectory() as temp:
        clone = Path(temp)/"target"
        subprocess.run(["git","clone","-q","--single-branch","-b","main",Path(common).as_uri(),clone],check=True)
        assert subprocess.check_output(["git","rev-parse","HEAD"],cwd=clone,text=True).strip()==BASE
        lane = clone/TARGET
        mirror = clone/json.loads((lane/"design_gate.json").read_text())["mirror"]
        subprocess.run(["diff","-rq",lane,mirror],check=True)
        counts = [sum(p.is_file() for p in root.rglob("*")) for root in (lane,mirror)]
        assert counts == [40,40]
        outputs = []
        for args in (("-m","pytest","-W","error","-p","no:cacheprovider","-q"),("reproduce.py","--check")):
            proc = subprocess.run([sys.executable,"-B",*args],cwd=lane,env=env,
                                  text=True,capture_output=True,check=True)
            outputs.append(proc.stdout)
        expected = ("13 passed","5/5 G02","Level-4=10/10","PR#103 tampers=38/38")
        assert all(s in "".join(outputs) for s in expected)
    return {"base":BASE,"mirror_counts":counts,"clone_removed":True,"stdout":outputs}


def level5(lane):
    record = load(lane,"wave53_record")
    pin = load(lane,"gigalean_pins_v5")
    lean = load(lane,"lean_audit")
    figs = load(lane,"figure_data")
    card = load(lane,"toe_parameter_card_v5")
    # These mutations only change local scientific evidence. Control fixtures
    # verify the targeted checks have a reachable reject path.
    vectors = [
        ("L01","record",record,("pillar_B4c","ward_diffeo_max"),-1),
        ("L02","record",record,("pillar_B4c","multi_regge_max_slope"),-1),
        ("L03","record",record,("pillar_B4a","unified_max_evr_vs_evx"),1e-4),
        ("L04","record",record,("pillar_B4b","min_trace_distance_ablation"),3),
        ("L05","record",record,("pillar_B4b","total_rotated_pairs"),0),
        ("L06","record",record,("spark_custody","runId"),"0"*36),
        ("L07","lean_audit",lean,("source_sha256",),"0"*64),
        ("L08","lean_audit",lean,("mutations",),{}),
        ("L09","figure_data",figs,("04_b4c_6pt_klt_multiregge","mrk_max_slope"),2.1),
        ("L10","pin",pin,("records",0,"declaration_count"),0),
        ("L11","pin",pin,("records",0,"role"),"unassigned"),
        ("L12","pin",pin,("records",0,"head_sha"),"0"*40),
        ("L13","record",record,("pillar_B4c","ward_u1_max"),1),
        ("L14","lean_audit",lean,("axioms",),["auditHypothesis"]),
        ("L15","pin",pin,("records",0,"declarations",0,"signature_sha256"),"0"*64),
        ("L16","figure_data",figs,("pr103_anchors","regge_primary_max"),2.1),
        ("L17","card",card,("provenance","103","commit"),"0"*40),
        ("L18","record",record,("pillar_B4a","unified_max_evr_vs_evd"),1e-4),
    ]
    rows = []
    with TemporaryDirectory() as td:
        payload = Path(td)/"fixture.json"
        for case,kind,original,path,new in vectors:
            data = deepcopy(original)
            branch = data
            for key in path[:-1]:
                branch = branch[key]
            key = path[-1]
            existed = (key in branch) if isinstance(branch,dict) else key < len(branch)
            old = branch.get(key) if isinstance(branch,dict) else branch[key]
            branch[key] = new
            payload.write_text(json.dumps(data))
            if kind == "record":
                proc = invoke(lane,"verdict.py",payload)
            elif kind == "pin":
                proc = invoke(lane,"gigalean_pin_verifier.py","--verify-file",payload)
            else:
                proc = invoke(lane,"-c",SCHEMA_CHILD,payload,kind)
            if kind == "pin":
                output = proc.stdout.strip() if proc.returncode==0 else proc.stderr.splitlines()[-1]
                survived = proc.returncode==0
                if not survived and not output.startswith("ValueError:"):
                    raise RuntimeError(output)
            else:
                if proc.returncode:
                    raise RuntimeError(proc.stderr)
                response = json.loads(proc.stdout)
                survived = response["verdict"] in {"BOUNDARY4_CLOSED_AND_HARDENED",
                                                     "SCHEMA_V5_HARDENED_VERIFIED"}
                output = response
            rows.append({"id":case,"entry":kind,"path":list(path),"existing_field":existed,
                         "old":old if not isinstance(old,dict) else "object","new":new,
                         "survived":survived,"output":output})
    return {"rows":rows,"survived":sum(r["survived"] for r in rows),
            "rejected":sum(not r["survived"] for r in rows)}


def save(name, data):
    (HERE/"results"/(name+".json")).write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    if sys.argv[1]=="replay":
        save("target_replay",replay(HERE.parents[1]))
    else:
        save("level5",level5(HERE.parents[1]/TARGET))
