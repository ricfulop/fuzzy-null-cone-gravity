"""Exercise the unchanged target's public checks from an isolated checkout."""
from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

BASE = "41e52ed21e5e949ef7a2788eb10a266f40375327"
TARGET = "exploratory/wave57_b5_master_holst_action_frg"
HERE = Path(__file__).resolve().parent
EVIDENCE = "evidence.json"
INVALID = "INVALID_FAIL_CLOSED"


def encoded(value):
    return (json.dumps(value,indent=2,sort_keys=True)+"\n").encode()


def replace(base, path, value):
    data = deepcopy(base)
    parent = data
    for key in path[:-1]:
        parent = parent[key]
    parent[path[-1]] = value
    return encoded(data)


def run(args,cwd):
    return subprocess.run(args,cwd=cwd,env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1"},
                          text=True,capture_output=True,timeout=120)


# This snippet is the adapter to the unchanged target verdict, not a rebuild.
CLASSIFIER = """
import json, sys
from pathlib import Path
from verdict import classify
print(json.dumps(classify(Path('results/evidence.json').read_bytes(),repo_root=Path.cwd().parents[1])))
"""
CUSTODY = """
from reproduce import REPO, verify_custody
try:
    verify_custody(REPO)
except (ValueError, OSError) as exc:
    print(str(exc))
    raise SystemExit(1)
"""


def trial(lane, changes, *, reassemble=False):
    results = lane/"results"
    touched = {results/name for name in changes}
    if reassemble:
        touched |= {results/name for name in ("verdict.json",EVIDENCE,"execution.json")}
    old = {p:p.read_bytes() for p in touched}
    try:
        for name, blob in changes.items():
            (results/name).write_bytes(blob)
        if reassemble:
            rebuilt = run([sys.executable,"-B","assemble.py"],lane)
            if rebuilt.returncode:
                raise ValueError(rebuilt.stderr)
        standalone = run([sys.executable,"-B","-c",CLASSIFIER],lane)
        assembled = run([sys.executable,"-B","assemble.py","--check"],lane)
        custody = run([sys.executable,"-B","-c",CUSTODY],lane)
        return {
            "standalone":json.loads(standalone.stdout),
            "assemble":assembled.returncode == 0,
            "assemble_error":assembled.stderr.splitlines()[-1] if assembled.stderr else None,
            "reproduce_custody":custody.returncode == 0,
            "custody_error":custody.stdout.strip() or None,
        }
    finally:
        for path, data in old.items():
            path.write_bytes(data)


def fixtures(doc, blobs):
    def row(name, source, path, value):
        return name, {source:replace(doc[source],path,value)}, False

    extra = b'{"undeclared":0,' + blobs[EVIDENCE][1:]
    duplicate = b'{"lane":"duplicate",' + blobs[EVIDENCE][1:]
    for name, value in [("undeclared",extra),("duplicate_key",duplicate)]:
        yield name, {EVIDENCE:value}, False
    for number in [b"NaN",b"Infinity",b"-Infinity",b"1e999",b"Inf"]:
        # Replace just the numeric field, leaving an otherwise valid document.
        blob = re.sub(rb'("gamma_0_SU2": )[^,\n]+',lambda m:m.group(1)+number,blobs[EVIDENCE],count=1)
        yield "numeric_"+number.decode(), {EVIDENCE:blob}, False

    m1, m2, m3, m4 = "m1_action_bridge","m2_frg_flow","m3_observational_bounds","m4_proofs_and_figures"
    yield row("bool_as_scalar_count",EVIDENCE,(m1,"N_S"),True)
    yield row("bool_as_real_gamma",EVIDENCE,(m1,"gamma_0_SU2"),True)
    yield row("numeric_as_boolean",EVIDENCE,(m1,"symbolic_bridge_exact"),1)
    yield row("float_as_integer_count",EVIDENCE,(m1,"N_S"),15.0)
    yield row("m1_summary_disagrees",EVIDENCE,(m1,"symbolic_bridge_exact"),False)
    yield row("m2_summary_disagrees",EVIDENCE,(m2,"any_c1a_n1_uv_fp_exists"),False)
    yield row("m2_submetric_Btot_wrong_sign",EVIDENCE,(m2,"schemes",5,"B_tot_uv"),234.8)
    yield row("m2_robust_flag_forged",EVIDENCE,(m2,"frg_finite_gamma_fp_scheme_robust"),True)
    yield row("m3_lhc_summary_disagrees",EVIDENCE,(m3,"lhc_minimal_canonical_pass"),False)
    yield row("m3_omega_submetric_inflation",EVIDENCE,(m3,"lvk_events",0,"omega_c_over_omega_220_natural"),1e100)
    yield row("m3_area_submetric_unit_value",EVIDENCE,(m3,"lvk_events",0,"area_ellP2"),1)
    yield row("inflated_tamper_kills",EVIDENCE,(m4,"tamper_kills"),900)
    yield row("invented_lean_theorem_name", "lean_audit.json",("mutations","planted"),{"killed":True})
    yield row("forged_lean_sha", "lean_audit.json",("source_sha256",),"f"*64)
    yield row("forged_lean_warn_count","lean_audit.json",("warnings",),1)
    yield row("forged_pin_signature","gigalean_pins.json",("records",0,"declarations",0,"signature_sha256"),"a"*64)
    yield row("forged_pin_declarations","gigalean_pins.json",("total_declarations",),111)
    yield row("forged_actual_spend","execution.json",("paid_spend_usd",),1)
    yield row("forged_spend_bool","execution.json",("paid_spend_usd",),False)
    yield row("forged_actual_gpu","execution.json",("cloud_gpu_launches",),1)
    yield row("execution_hash_drift","execution.json",("evidence_sha256",),"b"*64)
    yield row("lane_relative_path_traversal",EVIDENCE,("lane",),"../outside")
    digests = dict(doc[EVIDENCE]["source_digests"])
    first = next(iter(digests))
    digests["../outside"] = digests.pop(first)
    yield row("digest_path_traversal",EVIDENCE,("source_digests",),digests)
    yield row("m1_unpicked_contact", "pillar_m1.json",("symbolic_proofs","L_4psi_formula"),"0")
    yield row("m2_unpicked_holst", "pillar_m2.json",("detailed_holst","extra"),{"g_star":123})
    yield row("m3_unpicked_frequency", "pillar_m3.json",("lvk_ringdown","f_c_natural_Hz"),1)
    for i in range(1,4):
        yield row(f"m{i}_undeclared_top",f"pillar_m{i}.json",("extra",),42)
    yield row("r4_submetric_vs_summary","pillar_m2.json",
              ("trajectories","minimal_litim_hr","r4_slope_running_at_Lambda_sp"),-1.0)

    # Replace a selected quantity and regenerate evidence, execution hash and verdict.
    yield "rehashed_selected_Btot", {
        "pillar_m2.json": replace(doc["pillar_m2.json"],("schemes",5,"B_tot_uv"),234.8),
    }, True
    yield "rehashed_lean_counts", {
        "lean_audit.json":encoded({**doc["lean_audit.json"],"theorems":900,"mutations_killed":900}),
    }, True
    yield "rehashed_gigalean_count", {
        "gigalean_pins.json": replace(doc["gigalean_pins.json"],("total_declarations",),900),
    }, True
    forged = replace(doc[EVIDENCE],(m4,"paid_usd"),3)
    yield "rehashed_budget_forge", {
        EVIDENCE:forged,
        "execution.json":encoded({**doc["execution.json"],"paid_spend_usd":3,
                                  "evidence_sha256":sha256(forged).hexdigest()}),
    }, False


def counterfactuals(lane, original):
    f0 = original
    f1 = deepcopy(f0)
    m1 = f1["m1_action_bridge"]
    m1.update(holst_det_identity_zero=False,symbolic_bridge_exact=False)
    f2 = deepcopy(f0)
    m2 = f2["m2_frg_flow"]
    for scheme in m2["schemes"]:
        if scheme["matter_regime"] == "c1a_n1_nonminimal":
            scheme.update(uv_fp_exists=False,g_star=None,lambda_star=None,
                          gamma_fp_class="destabilized_none",gamma_star=None,beta_gamma_sign_at_gamma0=0)
    m2.update(nonminimal_c1a_n1_uv_fp_exists=False,any_c1a_n1_uv_fp_exists=False)
    f3 = deepcopy(f0)
    m3 = f3["m3_observational_bounds"]
    m3["min_lambda_aa_minimal_TeV"] = 1.0
    m3["lhc_minimal_canonical_pass"] = False
    all_bad = {**f0,"m1_action_bridge":m1,"m2_frg_flow":m2,"m3_observational_bounds":m3}
    bare_flip = {**f0,"m2_frg_flow":{**f0["m2_frg_flow"],"any_c1a_n1_uv_fp_exists":False}}
    physical = deepcopy(f2)
    for scheme in physical["m2_frg_flow"]["schemes"]:
        if scheme["matter_regime"] == "c1a_n1_nonminimal":
            scheme["B_tot_uv"] = 234.8
    cases = {"F0":f0,"F1":f1,"F2":f2,"F3":f3,"F123":all_bad,
             "physical_sign":physical,"flag_only_control":bare_flip}
    return {key:trial(lane,{EVIDENCE:encoded(value)})["standalone"] for key,value in cases.items()}


def audit():
    with TemporaryDirectory(prefix="holst_target_") as tmp:
        clone = Path(tmp)/"clone"
        repo = HERE.parents[1]
        result = run(["git","clone","--quiet","--single-branch","--revision",BASE,str(repo),str(clone)],repo)
        if result.returncode:
            raise ValueError(result.stderr)
        lane = clone/TARGET
        blobs = {p.name:p.read_bytes() for p in (lane/"results").glob("*.json")}
        docs = {name:json.loads(data) for name,data in blobs.items()}
        control = trial(lane,{})
        assert control["assemble"] and control["reproduce_custody"]
        records = {}
        for name, changes, reassemble in fixtures(docs,blobs):
            records[name] = trial(lane,changes,reassemble=reassemble)
        return {"baseline":control,"fixtures":records,"counterfactuals":counterfactuals(lane,docs[EVIDENCE])}


if __name__ == "__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2))
