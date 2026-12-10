"""Check deterministic audit evidence, pinned inputs, and live Lean mutations."""
import argparse
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lean_audit
from numerical_audit import audit
import repairs
import verdict

LANE = "exploratory/wave51_audit_x_unified_desert_cosmo_r2"
MIRROR = "artifacts/wave51-audit-x-unified-desert-cosmo-r2-2026-12-09"
ORIGINAL_MIRROR = "artifacts/wave51-unified-desert-cosmo-r2-2026-12-09"
LIVE_GATE = "exploratory/wave43_w26_1r2_uv_gate_patch"
BOUNDS_SHA = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
FREEZE = "f0fa7fb7328fe22289bdcbdb9c8956a807da659f"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
RESULTS = HERE / "results"


def git(repo, *args, checked=True):
    return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, check=checked)


def blob(repo, rev, path):
    return git(repo, "show", f"{rev}:{path}").stdout


def tree(repo, rev, subdir):
    return git(repo, "ls-tree", "-r", rev, "--", subdir).stdout.decode().splitlines()


def tracked_map(repo, rev, subdir):
    return {line.split("\t",1)[1].removeprefix(subdir+"/"): line.split()[2]
            for line in tree(repo,rev,subdir)}


def working_map(directory):
    return {str(path.relative_to(directory)): sha256(path.read_bytes()).hexdigest()
            for path in directory.rglob("*") if path.is_file()}


def custody(repo):
    gate = verdict.GATE
    source = repairs.SOURCE
    baseline, source_commit, source_freeze = [gate[key] for key in
                                              ("baseline","source_commit","source_freeze")]
    origin = git(repo,"rev-parse","origin/main").stdout.decode().strip()
    if origin != baseline:
        raise ValueError("The origin/main reference differs from the pinned baseline")
    current = tracked_map(repo,baseline,source)
    if not current:
        raise ValueError("Source lane is missing")
    source_record = json.loads(blob(repo,baseline,f"{source}/results/custody.json"))
    source_freeze_bytes = all(
        blob(repo,baseline,f"{source}/{path}") == blob(repo,source_freeze,f"{source}/{path}")
        and sha256(blob(repo,baseline,f"{source}/{path}")).hexdigest() == expected
        for path,expected in source_record["frozen_task0_sha256"].items())
    ledger = json.loads(blob(repo,baseline,f"{source}/results/spark_ledger.json"))
    expected_names = {"spark_boxes.json","spark_controls.json"}
    source_spark_checksums = set(ledger["files"]) == expected_names
    for name,info in ledger["files"].items():
        data = blob(repo,baseline,f"{source}/results/{name}")
        source_spark_checksums &= len(data) == info["bytes"] and sha256(data).hexdigest() == info["sha256"]
    ancestor_codes = [git(repo,"merge-base","--is-ancestor",sha,"HEAD",checked=False).returncode
                      for sha in FORBIDDEN]
    changes = git(repo,"diff","--name-only",baseline).stdout.decode().splitlines()
    changes += git(repo,"ls-files","--others","--exclude-standard").stdout.decode().splitlines()
    source_bounds = blob(repo,baseline,f"{source}/reference/gate/results/gate_bounds.json")
    live_bounds = blob(repo,baseline,f"{LIVE_GATE}/results/gate_bounds.json")
    checks = {
        "source_freeze_bytes": source_freeze_bytes
            and set(source_record["frozen_task0_sha256"]) == set(gate["frozen_files"]),
        "source_lane_commit_bytes": current == tracked_map(repo,source_commit,source)
            and tracked_map(repo,baseline,ORIGINAL_MIRROR) == tracked_map(repo,source_commit,ORIGINAL_MIRROR),
        "source_mirror_bytes": current == tracked_map(repo,baseline,ORIGINAL_MIRROR),
        "source_spark_checksums": source_spark_checksums,
        "own_freeze_bytes": git(repo,"rev-parse",f"{FREEZE}^").stdout.decode().strip() == baseline
            and all((repo/folder/path).read_bytes() == blob(repo,FREEZE,f"{folder}/{path}")
                    for folder in (LANE,MIRROR) for path in gate["frozen_files"]),
        "own_mirror_bytes": working_map(repo/LANE) == working_map(repo/MIRROR),
        "branch_scope": bool(changes) and all(name.startswith((LANE+"/", MIRROR+"/")) for name in changes),
        "bounds_sha256": sha256(source_bounds).hexdigest() == sha256(live_bounds).hexdigest() == BOUNDS_SHA
            and blob(repo,baseline,f"{source}/reference/gate/uv_eft_gate.py")
            == blob(repo,baseline,f"{LIVE_GATE}/uv_eft_gate.py"),
    }
    return {"baseline":origin,"source_commit":source_commit,"source_freeze":source_freeze,
            "ancestor_codes":ancestor_codes,"checks":checks}


def verify_grid(payload):
    data = json.loads(payload)
    grids = [(data["rows"],range(-3,4)), (data["controls"],(-3,0,3))]
    for rows,offsets in grids:
        expected = set(product(offsets,repeat=3))
        if len(rows) != len(expected) or {tuple(r["offsets"]) for r in rows} != expected:
            raise ValueError("Spark grid coverage mismatch")
    rows = data["rows"]
    return {
        "2": summarize([r for r in rows if max(map(abs,r["offsets"])) <= 2]),
        "3": summarize(rows),
        "degenerate": summarize(data["controls"]),
    }


def summarize(rows):
    return {
        "count":len(rows),
        "M_U_min":min(r["M_U"] for r in rows),
        "M_U_max":max(r["M_U"] for r in rows),
        "above_fixed_floor":sum(r["M_U"] > 1.11e16 for r in rows),
        "above_dynamic_proxy_floor":sum(r["M_U"] > r["proton_proxy_floor"] for r in rows),
        "below_tighter_canonical_species":sum(r["M_U"] < 3.98903e16 for r in rows),
        "below_looser_canonical_species":sum(r["M_U"] < 4.01219e16 for r in rows),
        "below_extended_ceiling":sum(r["M_U"] < repairs.EXTENDED for r in rows),
        "max_y_PQ_matching":max(r["y_PQ_at_matching"] for r in rows),
        "max_inverse_alpha_difference":max(r["max_inverse_alpha_difference"] for r in rows),
    }


def parse_source_check(replay_file, pytest_file, repo):
    check = json.loads(replay_file.read_text())
    if check["ok"] is not True or check["box_pass_counts"] != {"2":125,"3":343}:
        raise ValueError("Source replay rejected")
    tested = re.search(r"^31 passed in ",pytest_file.read_text(),re.M)
    if not tested:
        raise ValueError("Expected source pytest success for all 31 tests")
    lean = json.loads(blob(repo,verdict.GATE["baseline"],f"{repairs.SOURCE}/results/lean_audit.json"))
    return {"replay": {"check": 0, "pytest": 31, "theorems": check["lean_theorems"],
                       "mutations_killed":check["lean_mutations_killed"],"warnings":lean["warnings"]},
            "source_summary":check,"source_lean":lean}


def evidence(repo):
    source = json.loads((RESULTS/"source_replay.json").read_bytes())
    spark = json.loads((RESULTS/"spark_ledger.json").read_bytes())
    saved_repairs = json.loads((RESULTS/"repairs.json").read_bytes())
    calculated = repairs.evaluate(repo)
    if calculated != saved_repairs:
        raise ValueError("Reducer replay mismatch")
    live_report_audit = audit(repo,repairs.SOURCE)
    if live_report_audit != json.loads((RESULTS/"report_crosswalk.json").read_bytes()):
        raise ValueError("Source report crosswalk mismatch")
    if lean_audit.check() != json.loads((RESULTS/"lean_audit.json").read_bytes()):
        raise ValueError("Lean replay mismatch")
    # The source's q2 block has a second-generation up singlet. Its stated
    # direct top-quark heavy-doublet vertex is absent at this matching order.
    rge = (repo/repairs.SOURCE/"tensor_rge.py").read_text()
    eft = (repo/repairs.SOURCE/"eft.py").read_text()
    flavor_mismatch = ("u^c_R2" in rge and '"q2_phi"' in rge
                       and "Direct u_{R3}" in eft
                       and all(x > 0 for x in calculated["additional_controls"]
                                ["zero_charm_vertices_for_top_probe"].values()))
    obs = {
        "custody":custody(repo),"replay":source["replay"],"spark":spark,
        "repairs":calculated["repairs"],
        "coverage":{"complete_rge":False,"all_scale_bfb":False,"split_vl":False,
                    "covariant_inflation":False,"thermal_network":False,
                    "seven_operator_matches":False,"report_number_audit":True},
        "findings":{"canonical_counterexample":flavor_mismatch,
                    "scope_correction":calculated["additional_controls"]["flavor_only_reducer"]
                                      ["verdict"].endswith("_FULL_CLOSURE")},
    }
    payload = (RESULTS/"spark_sweep.json").read_bytes()
    archived = json.loads(blob(repo,verdict.GATE["baseline"],
                          f"{repairs.SOURCE}/results/spark_controls.json"))["degenerate_rQD1_cube"]
    summary = {"audit_verdict":verdict.reduce(obs,payload),"observations":obs,
               "gauge_summary":verify_grid(payload),
               "archived_degenerate_summary":{
                   "count":len(archived),"fixed_floor_passes":sum(row["M_U"]>1.11e16 for row in archived),
                   "central_M_U":next(row["M_U"] for row in archived if row["offsets"]==[0,0,0])}}
    return summary


def result_hashes():
    excluded = {"audit_summary.json", "result_hashes.json"}
    return {p.name:sha256(p.read_bytes()).hexdigest()
            for p in sorted(RESULTS.glob("*.json")) if p.name not in excluded}


def hygiene():
    banned = "".join(map(chr,(111,114,120)))
    refuted = "W26" + "-1"
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix == ".png":
            continue
        data = path.read_bytes().decode("latin1")
        if banned in data.lower() or banned in path.name.lower() or refuted in data:
            raise ValueError(f"Forbidden token in {path.name}")
        if any(token in data for token in ("/"+"Users/","/"+"tmp/","/"+"home/","file:"+"//")):
            raise ValueError(f"Local filesystem path in {path.name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--seal",action="store_true")
    parser.add_argument("--repo",type=Path)
    parser.add_argument("--source-replay",nargs=2,type=Path)
    args = parser.parse_args()
    repo = args.repo or HERE.parents[1]
    if args.source_replay:
        payload = parse_source_check(*args.source_replay,repo)
        (RESULTS/"source_replay.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n")
        return
    if args.seal:
        (RESULTS/"result_hashes.json").write_text(
            json.dumps(result_hashes(),indent=2,sort_keys=True)+"\n")
        return
    if result_hashes() != json.loads((RESULTS/"result_hashes.json").read_bytes()):
        raise ValueError("Committed result-file checksum mismatch")
    summary = evidence(repo)
    if summary["audit_verdict"] == verdict.INVALID:
        bad = [k for k,v in summary["observations"]["custody"]["checks"].items() if not v]
        raise ValueError(f"Frozen audit gate rejected: {bad}")
    if args.write:
        (RESULTS/"audit_summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    if args.check or not args.write:
        hygiene()
        if summary != json.loads((RESULTS/"audit_summary.json").read_bytes()):
            raise ValueError("Saved verdict differs from live verdict")
    print(json.dumps({key: value for key,value in summary.items() if key != "observations"},
                     indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
