"""Exercise the pinned source reducer in independent isolated interpreters."""
from copy import deepcopy
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

SOURCE = "exploratory/wave51_unified_desert_cosmo_r2"
EXTENDED = 1.049e16
TARGET = 6.12e-10
REDUCER = r"""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
import verdict
print(json.dumps(verdict.reduce(json.load(sys.stdin)), sort_keys=True))
"""
GATE_SCORE = r"""
import importlib.util
import json
import sys
from pathlib import Path
name = "pinned_gate"
spec = importlib.util.spec_from_file_location(name, Path.cwd() / "uv_eft_gate.py")
module = importlib.util.module_from_spec(spec)
sys.modules[name] = module
spec.loader.exec_module(module)
bounds = module.load_bounds() if hasattr(module, "load_bounds") else None
rows = json.load(sys.stdin)
out = [module.evaluate_uv_vacuum(row, bounds=bounds) for row in rows]
print(json.dumps([{"status": value["status"],"coupled_margin":value.get("min_coupled_margin"), "errors":value.get("validation_errors", [])}
                  for value in out], sort_keys=True))
"""


def run_child(script, at, inputs):
    blob = json.dumps(inputs, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    result = subprocess.run([sys.executable, "-I", "-B", "-c", script], input=blob, cwd=at,
                            capture_output=True, check=True)
    return json.loads(result.stdout), sha256(blob).hexdigest(), result.returncode


def threshold_encode(row, canonical):
    # Equivalent inequality in the reducer's original numerical coordinates:
    # M_U < extended iff encoded_M_U < canonical. This is only a threshold
    # projection for a sensitivity test. The actual measured M_U is retained.
    row["M_U"] *= canonical / EXTENDED


def evaluate(repo):
    lane = repo / SOURCE
    evidence = json.loads((lane / "results/evidence.json").read_bytes())
    configs = {}
    extra = {}
    baseline = deepcopy(evidence)
    canonical = min(baseline["rge"][key] for key in ("Lambda_sp_W48", "Lambda_sp_Cinf"))
    outer = [row for row in baseline["rge"]["grids"]["3"]
             if max(map(abs, row["offsets"])) == 3]
    key = max(outer, key=lambda row: row["M_U"])["offsets"]
    actual_outer_mu = max(row["M_U"] for row in outer)
    extra["extended_ceiling_witness"] = {"offsets": key, "M_U_GeV": actual_outer_mu,
                                        "extended_ceiling_GeV": EXTENDED}
    configs["F0"] = baseline

    def replace_ceiling(obj):
        row = next(row for row in obj["rge"]["grids"]["3"] if row["offsets"] == key)
        threshold_encode(row, canonical)

    def fixed_phase(obj):
        kinetic = obj["kinetics"]
        sin = obj["parameters"]["cp_phase_sin_delta_seed"]
        for scenario in ("equilibrium_Phi1", "empty_Phi1"):
            row = kinetic[scenario]
            for method in ("Radau", "LSODA"):
                row[method]["eta_B"] *= sin / row["sin_delta"]
            row["sin_delta"] = sin
        extra["fixed_phase_eta_from_linear_source"] = {
            name: kinetic[name]["Radau"]["eta_B"] for name in ("equilibrium_Phi1", "empty_Phi1")}

    def correct_flavor(obj):
        channel = obj["eft"]["matching"]["c_hpsi"]
        removed = {}
        for term in channel["mass_terms"]:
            if term["field"] in ("Phi1", "Phi2"):
                removed[term["field"]] = term["shift"]
                term["shift"] = 0.0
        channel["shift"] = sum(term["shift"] for term in channel["mass_terms"])
        extra["zero_charm_vertices_for_top_probe"] = removed

    def retract_exact_matching(obj):
        correct_flavor(obj)
        # Empty provenance encodes withdrawing the unvalidated certificate.
        # Numerical correction alone is exercised separately.
        obj["eft"]["matching"]["c_hpsi"]["source"] = ""

    for name, operations in {"F1": (replace_ceiling,), "F2": (fixed_phase,),
                             "F3": (retract_exact_matching,),
                             "F123": (replace_ceiling, fixed_phase, retract_exact_matching)}.items():
        configs[name] = deepcopy(evidence)
        for operation in operations:
            operation(configs[name])
    results = {}
    for name, variant in configs.items():
        result, digest, code = run_child(REDUCER, lane, variant)
        results[name] = {"source_verdict": result["verdict"], "pillars": result.get("pillars"),
                         "input_sha256": digest, "isolated_exit": code,
                         "box_pass_counts": result.get("box_pass_counts")}

    raw = deepcopy(evidence)
    correct_flavor(raw)
    extra["flavor_only_reducer"] = run_child(REDUCER, lane, raw)[0]
    full_conditional = deepcopy(evidence)
    for rows in full_conditional["rge"]["grids"].values():
        for row in rows:
            threshold_encode(row, canonical)
    extra["inclusive_extended_ceiling_reducer"] = run_child(REDUCER, lane, full_conditional)[0]

    fake_hash = deepcopy(evidence)
    new_hash = "a"*64
    fake_hash["parameter_sha256"] = new_hash
    for block in ("rge", "kinetics", "cosmology", "eft"):
        fake_hash[block]["parameter_sha256"] = new_hash
    fake_hash["rge"]["two_loop_coverage_sha256"] = "b"*64
    fake_hash["eft"]["exact_ward_and_amplitude_checks"] = {"invented": False}
    extra["opaque_hash_and_ward_tamper"] = run_child(REDUCER, lane, fake_hash)[0]

    live = repo / "exploratory/wave43_w26_1r2_uv_gate_patch"
    scores = evidence["eft"]["live_scores"]
    result, _, _ = run_child(GATE_SCORE, live, [row["coefficient_payload"] for row in scores])
    extra["live_gate_replay"] = {
        "accepted": sum(row["status"] == "ADMISSIBLE" for row in result),
        "scores": len(result), "min_margin": min(row["coupled_margin"] for row in result),
        "max_margin_difference": max(abs(a["coupled_margin"]-b["coupled_margin"])
                                     for a,b in zip(scores, result, strict=True)),
        "rungs_with_integrated_S": sorted(set(row["rung"] for row in scores
                if any(field["field"] == "S" for field in row["integrated_masses"])))
    }
    corrected_payloads = []
    control_payloads = []
    with localcontext() as context:
        context.prec = 60
        for row in scores:
            params = row["coefficient_payload"].copy()
            m = Decimal(params["M_s"])
            mp = Decimal(params["M_P_GeV"])
            dimensionless = row["unit"] == "dimensionless_M"
            correction = sum(Decimal(str(extra["zero_charm_vertices_for_top_probe"][field["field"]]))
                             for field in row["integrated_masses"]
                             if field["field"] in extra["zero_charm_vertices_for_top_probe"])
            if correction:
                updated = Decimal(params["c_hpsi"]) - correction*(m**6*mp**2 if dimensionless else 1)
                params["c_hpsi"] = format(updated, ".34E")
            corrected_payloads.append(params)
            if row["rung"] == "SMG" and row["baseline"] == "W47-mech_b_r2":
                cases = {"g_3":params | {"g_3":format(Decimal(10**7)/(1 if dimensionless else m**4), ".34E")},
                         "coupled_wall":params | {"c_hpsi":format(Decimal(25000000)/
                                                              (1 if dimensionless else m**6*mp**2), ".34E")},
                         "M_eff":params | {"M_s":str(mp/2),"M_KK":str(mp/2)},
                         "missing_coefficient":{k:v for k,v in params.items() if k != "g_2"}}
                control_payloads.extend((name,row["unit"],payload) for name,payload in cases.items())
    corrected, _, _ = run_child(GATE_SCORE, live, corrected_payloads)
    replay_controls, _, _ = run_child(GATE_SCORE, live, [p for _,_,p in control_payloads])
    extra["corrected_flavor_live_gate"] = {
        "admissible":sum(row["status"] == "ADMISSIBLE" for row in corrected),
        "min_margin":min(row["coupled_margin"] for row in corrected if row["coupled_margin"] is not None),
        "validation_errors":[row["errors"] for row in corrected if row["errors"]],
    }
    extra["live_negative_controls"] = [
        {"case":name,"unit":unit,"status":score["status"]}
        for (name,unit,_),score in zip(control_payloads,replay_controls,strict=True)]
    return {"repairs": results, "additional_controls": extra}


if __name__ == "__main__":
    print(json.dumps(evaluate(Path(sys.argv[1])), indent=2, sort_keys=True))
