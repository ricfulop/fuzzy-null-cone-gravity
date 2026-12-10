"""Use the unchanged target reducer on archived and independently substituted values."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_target import HERE, TARGET, invoke, load, save


def inputs():
    core = load(HERE,"spark_core")["data"]
    supplement = load(HERE,"spark_supplement")["data"]
    pins = load(HERE,"live_pins")
    target_lean = load(HERE,"target_lean")
    a = dict(core["horizon"],completed=True)
    b = dict(core["page"],completed=True,gigalean_entropy_pins_verified=pins["entropy_verified"])
    amp = supplement["components_and_limits"]
    regge = supplement["regge"]
    limits = amp["maxima"]
    c = {
        "completed":True,"sectors":amp["sectors"],"kinematic_points":amp["kinematic_points"],
        "exact_momentum_conservation_and_onshell":True,
        "ward_diffeo_max":limits["diffeo_ward"],"ward_u1_max":limits["u1_ward"],
        "klt_basis_max":max(limits["basis_h+"],limits["basis_h-"]),
        "soft_weinberg_max":limits["single_soft"],"soft_cs_max":limits["subleading_soft"],
        "soft_low_max":limits["low"],"double_soft_simul_pp_max":limits["simultaneous_+"],
        "double_soft_simul_mp_max":limits["simultaneous_-"],
        "double_soft_consec_pp_max":max(limits["consecutive_lead_+"],limits["consecutive_sub_+"]),
        "double_soft_consec_mp_max":max(limits["consecutive_lead_-"],limits["consecutive_sub_-"]),
        "collinear_2to1_max":limits["collinear_2to1"],
        "collinear_3to2_max":max(limits["collinear_3to2"],limits["collinear_3to1"]),
        "pole_3particle_max":limits["pole_3particle"],"multi_regge_rows":regge["multi_regge_rows"],
        "multi_regge_max_slope":regge["multi_regge_max_slope"],
    }
    # Target compiler observations are independent. Target mutation count is
    # measured by its own unchanged mutation runner inside the isolated replay.
    replay = "".join(load(HERE,"target_replay")["stdout"])
    if "36/36 live mutations killed" not in replay:
        raise RuntimeError("target mutation count unavailable")
    target_lean["semantic_mutations_killed"] = 36
    return {"1":a,"2":b,"3":c},pins,target_lean


def run():
    target = HERE.parents[1]/TARGET
    record = load(target,"wave53_record")
    replacements,pins,lean = inputs()
    cases = {"archived_control":(),"F0":(),"F1":("1",),"F2":("2",),"F3":("3",),
             "F123":("1","2","3"),"F123_signature_content_only":("1","2","3")}
    result = {}
    with TemporaryDirectory() as td:
        path = Path(td)/"record.json"
        for name,changes in cases.items():
            doc = deepcopy(record)
            if name!="archived_control":
                doc["lean_certificate"] = lean
                doc["pillar_H"]["gigalean_pins_verified"] = (
                    pins["declaration_digests_matching"] if name=="F123_signature_content_only"
                    else pins["verified"]
                )
                doc["pillar_H"]["gigalean_vbm_writes"] = pins["vbm_writes_performed"]
                doc["pillar_B4b"]["gigalean_entropy_pins_verified"] = pins["entropy_verified"]
            for change in changes:
                key = "pillar_B4"+"abc"[int(change)-1]
                doc[key] = replacements[change]
            path.write_text(json.dumps(doc))
            process = invoke(target,"verdict.py",path)
            if process.returncode:
                raise RuntimeError(process.stderr)
            result[name] = {"independent_pillars":list(changes),
                            "strict_live_heads":doc["pillar_H"]["gigalean_pins_verified"],
                            "output":json.loads(process.stdout)}
    return {"cases":result,"substituted_b4c":replacements["3"]}


if __name__=="__main__":
    save("counterfactuals",run())
