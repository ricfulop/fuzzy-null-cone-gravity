"""Compare the regenerated Track 21C archive with its pinned Git objects."""
import copy
import importlib
import json
from pathlib import Path
import subprocess
import sys

COMMIT = "f82aad1c1eaed7f9187083262bff6a35651192ac"
TRACK = "exploratory/wave21_track21c_rigid_e7_proton_safety"


def content_comparison(archive):
    paths = subprocess.check_output(["git","ls-tree","--full-tree","--name-only","-r",COMMIT,TRACK], text=True).splitlines()
    identical, runtime_only, changed, control_bytes = [], [], [], []
    for name in paths:
        path = archive / name.removeprefix(TRACK+"/")
        old = subprocess.check_output(["git","show",f"{COMMIT}:{name}"])
        new = path.read_bytes()
        if path.suffix not in {".pdf", ".png"} and any(
            (v<32 and v not in {9,10}) or v==127 for v in old
        ):
            control_bytes.append(path.name)
        if new==old:
            identical.append(path.name)
        elif path.suffix==".json":
            def without_times(d):
                if isinstance(d, dict):
                    return {k:without_times(v) for k,v in d.items()
                            if k not in {"cpu_seconds", "cpu_seconds_total", "wall_seconds"}}
                if isinstance(d, list):
                    return [without_times(v) for v in d]
                return d
            if without_times(json.loads(new))==without_times(json.loads(old)):
                runtime_only.append(path.name)
            else:
                changed.append(path.name)
        else:
            changed.append(path.name)
    return {"byte_identical_files":len(identical), "runtime_only":runtime_only, "other_differences":changed,
            "text_control_byte_files":control_bytes}


def source_mutations(archive):
    patient = "test_track21c"
    sys.path.insert(0,str(archive.resolve()))
    try:
        checks = importlib.import_module(patient)
        load = checks.load
        cases = [
            ("B45 verdict", "tier_a.json", ("B45","tier_a_pass"), False, checks.test_tier_a_headlines),
            ("P0 class(mu)", "tier_a.json", ("P0","classes","mu_HuHd",2), 3, checks.test_tier_a_headlines),
            ("P0 redundant mu_class", "tier_a.json", ("P0","mu_class",2), 3, checks.test_tier_a_headlines),
            ("P0 Smith form", "tier_a.json", ("P0","certificate","smith_D",2,2), 7, checks.test_tier_a_headlines),
            ("handoff witness list", "handoff_21c.json", ("tier_A","witness_cosets"), [],
             checks.test_handoff_fields_match_sources),
        ]
        result = {}
        for label, filename, path, value, test in cases:
            modified = copy.deepcopy(load(filename))
            cursor = modified
            for key in path[:-1]:
                cursor = cursor[key]
            cursor[path[-1]] = value
            checks.load = lambda fname: modified if fname==filename else load(fname)
            # Include all other tests that access this serialization directly.
            tests = [test, checks.test_lattice_live_and_order_two_rpv, checks.test_handoff_fields_match_sources]
            try:
                for inspect in tests:
                    inspect()
            except AssertionError:
                result[label] = "caught"
            else:
                result[label] = "escaped"
        checks.load = load
    finally:
        sys.path.pop(0)
    return result


def design_inputs():
    root = f"{TRACK}/"
    files = ("sources.tsv", "inputs/MANIFEST.tsv", "inputs/source_excerpt_2401_00040.tex")
    frozen = {}
    for name in (*files,"decisions.tsv"):
        a,b = [subprocess.check_output(["git","show",f"{ref}:{root}{name}"]) for ref in ("92fa997",COMMIT)]
        frozen[name] = b.startswith(a) if name=="decisions.tsv" else a==b
    return frozen


def run(archive):
    baseline_a = json.loads(subprocess.check_output(["git","show",f"{COMMIT}:{TRACK}/tier_a.json"]))
    baseline_b = json.loads(subprocess.check_output(["git","show",f"{COMMIT}:{TRACK}/tier_b.json"]))
    scans = baseline_a["scans"]
    passing_keys = lambda scan: {(r["copy"],tuple(r["n"]),tuple(r["phi5"]),tuple(r["phi6"])) for r in scan["passes"]}
    return {
        "design_gate_inputs":design_inputs(), "archive_reproduction":content_comparison(archive),
        "archive_mutations":source_mutations(archive),
        "scan_counts":{k:[v["n_cosets"],v["n_pass"]] for k,v in scans.items()},
        "pass_set_stable_from_box10": all(
            passing_keys(v)==passing_keys(scans["box10_frozen_stability"]) for k,v in scans.items()
            if k!="box8_frozen"
        ),
        "box8_categories": scans["box8_frozen"]["categories"],
        "dim6_BU":baseline_b["dim6_BU"]["band"],
        "dim6_TD":{k:c["dim6_TD"]["band"] for k,c in baseline_b["cosets"].items()},
        "KK_over_GUT":{k:c["MKK_over_MGUT_BU"] for k,c in baseline_b["cosets"].items()},
        "mu_needed":baseline_b["cosets"]["B45"]["mu"]["S_needed_for_mu_1_to_100_TeV"],
    }


if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1])),indent=2,allow_nan=False))
