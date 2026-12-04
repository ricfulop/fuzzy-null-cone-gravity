from hashlib import sha256
import json
from pathlib import Path
import re

from rank_architectures import ranking

HERE = Path(__file__).resolve().parent
TASKS = [
    {"id":0,"verdict":"PASS","key":"Frozen rubric reaches 75 and −62 on synthetic extrema."},
    {"id":1,"verdict":"HOLD","key":"Heavy scalars suppress the fixed BHOP exchange; Tier A remains structurally obstructed."},
    {"id":2,"verdict":"HOLD","key":"Exact dP5 charge and heterotic index controls, with full stabilization open."},
    {"id":3,"verdict":"PASS_SPECIFICATION","key":"Three bounded plans with exact partial controls. No jobs launched."},
    {"id":4,"verdict":"HOLD","key":"No derived >5σ signal from a surviving compact vacuum."},
    {"id":5,"verdict":"PASS_BLUEPRINT","key":"Three ranked starts with audited 22B/22D decision branches."},
]
HANDOFF_FILES = ["report.md","rubric.json","architectures.tsv","wave23_blueprint.md",
                 "modal_pipelines.json","falsifier_map.json","literature.tsv","preflight_results.json",
                 "pillar1/rge_results.json","pillar1/proton_results.json","pillar1/sm_crosscheck.json",
                 "Certificates.lean","lean_status.json"]


def strict_load(path):
    def reject(value):
        raise ValueError(f"Non-JSON constant {value}")
    def unique(items):
        result = dict(items)
        if len(result) != len(items):
            raise ValueError("Repeated JSON object key")
        return result
    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique)


def severity():
    report = (HERE/"report.md").read_text()
    return {key: len(re.findall(r"\[" + key + r" [A-Za-z]\d+,?", report))
            for key in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN")}


def expected():
    ranked = ranking()
    pipes = strict_load(HERE/"modal_pipelines.json")["pipelines"]
    obs = strict_load(HERE/"falsifier_map.json")
    preflight = strict_load(HERE/"preflight_results.json")
    rge = strict_load(HERE/"pillar1/rge_results.json")
    lean = strict_load(HERE/"lean_status.json")
    return {
        "track":"22E",
        "verdict":"HOLD_VACUA_RECOMMEND_WAVE23_PREFLIGHTS",
        "base_sha":"35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "rubric_freeze_sha":"0f00834b268bed035e309dcc5d7013e9ff34c0b3",
        "brief_sha256":"e53fc65a1bd8629c843df6954cfef6c1c0c590ab1a11c856d7421d870af0cf55",
        "tasks":TASKS,
        "severity_tally":severity(),
        "gates":{"Core Link 3":"Gate 4 construction pre-flight only",
                 "Core Link 4":"Gate 5 power map only; open"},
        "candidates":len(ranked),
        "conditional":sum(r["verdict"]=="CONDITIONAL" for r in ranked),
        "viable":sum(r["verdict"]=="VIABLE" for r in ranked),
        "ranked":[{"architecture":row["id"],"score":row["score"],
                   "wave23_cpu_cap_core_hours":row["cpu_hours"],"gates":gates}
                  for row,gates in zip(ranked[:3],[["C2","C3","C4"],["C1","C2","C4"],["C1","C2","C4","Link4"]])],
        "branches":{"22B":{"GO":"Advance audited survivor instead of repeat search","HOLD":"Only independent gap repair","STOP":"Respect second strike and require distinct mechanism for any new GS search"},
                    "22D":{"GO":"Continue audited compact phase and stage independent IIB CPU option","HOLD":"Do not treat compactness or flux as established","STOP":"Stand down same mechanism after second strike"}},
        "reviewed_channels":sum(map(len,obs["by_architecture"].values())),
        "derived_falsifiers_5sigma":obs["above_5sigma"],
        "conditional_tests_added":0,"legacy_reserved_slots":8,
        "SM_quartic_zero_GeV":rge["SM_zero_GeV"][0],
        "finite_high_crossing_tb1_GeV":rge["models"]["high"][0]["degenerate_finite_crossings_GeV"][0],
        "finite_split_crossing_tb1_GeV":rge["models"]["split"][0]["degenerate_finite_crossings_GeV"][0],
        "BHOP_single_exchange_saturation_GeV":preflight["BHOP_only_single_exchange_saturation_squark_GeV"],
        "BHOP_tier_A":"STOP_WITHIN_AB_WILSON_B_MINUS_L_CLASS",
        "BHOP_tier_B":"OPEN",
        "IIB_dp5_partial_covering_capacity":preflight["dp5_SO8_capacity_after_visible_charge"]["1,0"],
        "proposed_modal_total_usd":round(sum(p["modal"]["aggregate_usd"] for p in pipes),2),
        "proposed_modal_peak_job_usd":max(p["modal"]["peak_job_usd"] for p in pipes),
        "remote_spend_usd":0,"remote_jobs_launched":0,"push":False,"pull_request":False,
        "lean":{"version":lean["version"],"theorems":lean["theorems"],"warnings":lean["warnings"],
                "sorry":lean["sorry"],"axioms":lean["axioms"],"mutations":len(lean["live_mutations"])},
        "user_decisions":["Change low-scale SUSY premise","Adopt high-scale EFT C4","Adopt inclusion-only C5"],
        "open_limits":["No complete compact C1–C5 row","Incomplete split-specific higher-loop matching",
                       "Partial geometry and charge controls","No derived significance",
                       "Full pipeline solvers and external audit pending"],
        "files":{name:sha256((HERE/name).read_bytes()).hexdigest() for name in HANDOFF_FILES},
    }


def validate(observed):
    reference = expected()
    assert canonical(observed) == canonical(reference)


def canonical(value):
    # JSON encoding distinguishes an integer from a Boolean and catches a missing key.
    return json.dumps(value, sort_keys=True, allow_nan=False)


if __name__ == "__main__":
    (HERE/"wave23_handoff.json").write_text(json.dumps(expected(),indent=2,allow_nan=False)+"\n")
