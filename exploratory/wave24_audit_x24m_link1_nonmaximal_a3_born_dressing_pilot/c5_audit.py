"""Probe 3 (C5 v2.2): replay 24M's 184 records in a Git checkout and a git-archive copy, run the
pre-registered adversaries (results/c5_cases.json, frozen before this file first ran), check each
X24J item (erratum 65) by measurement, and grade C5 READY / NOT-READY.

Environments are built under --workdir (scratch, outside the repository):
  gitclone/  `git clone --shared --no-checkout` of this repository, detached at 24M's 6410ec9
  archive/   `git archive 6410ec9 <24M folder>` extracted below GIT_CEILING_DIRECTORIES, no GIT_* env
  adv_roots/ the custom evidence roots named in c5_adversaries.ROOTS
  dup/       a copy of the archive folder with one duplicated 24H_adversarial record id
24M code runs only as the system under test in child processes (its replay harness, its CLI, and
c5_blackbox_driver.py); this file computes every statistic itself from their JSON output.
"""
import argparse
from collections import Counter
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

import common as c

PY = sys.executable
SUT_REL = c.DIR_24M
CPU = c.C24M["cpu"]
X24J_FIXED = ("empty_converted_box", "truncated_shift", "reversed_conversion_interval")


def run(cmd, cwd, env, stdin=None):
    c.wait_load()
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, input=stdin)
    return p.returncode, p.stdout, p.stderr


def git_env():
    return dict(os.environ, **c.THREAD_ENV)


def nogit_env(ceiling):
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(c.THREAD_ENV, GIT_CEILING_DIRECTORIES=str(ceiling))
    return env


def build(workdir):
    workdir.mkdir(parents=True, exist_ok=True)
    common_dir = subprocess.run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"],
                                cwd=c.REPO, capture_output=True, text=True, check=True).stdout.strip()
    clone = workdir / "gitclone"
    if not clone.exists():
        subprocess.run(["git", "clone", "--quiet", "--shared", "--no-checkout", common_dir, str(clone)], check=True)
        subprocess.run(["git", "checkout", "--quiet", "--detach", CPU], cwd=clone, check=True)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=clone, capture_output=True, text=True,
                          check=True).stdout.strip()
    assert head == CPU, head
    dirty = subprocess.run(["git", "status", "--porcelain", "--", SUT_REL], cwd=clone, capture_output=True,
                           text=True, check=True).stdout
    arch = workdir / "archive"
    if not arch.exists():
        blob = subprocess.run(["git", "archive", CPU, SUT_REL], cwd=c.REPO, capture_output=True, check=True).stdout
        with tarfile.open(fileobj=io.BytesIO(blob)) as tf:
            tf.extractall(arch, filter="data")
    probe = subprocess.run(["git", "rev-parse", "--is-inside-work-tree"], cwd=arch / SUT_REL,
                           env=nogit_env(arch), capture_output=True)
    assert probe.returncode != 0, "archive copy can discover a Git repository"
    adv = workdir / "adv_roots"
    if adv.exists():
        shutil.rmtree(adv)
    genuine = (arch / SUT_REL / "inputs/24e/c5_runs.json").read_bytes()
    for name in ("adv_copy", "adv_tamper", "adv_symlink"):
        (adv / name / "inputs/24e").mkdir(parents=True)
    (adv / "adv_copy/inputs/24e/c5_runs.json").write_bytes(genuine)
    (adv / "adv_copy/evidence").mkdir()
    (adv / "adv_copy/evidence/c5_runs_copy.json").write_bytes(genuine)
    (adv / "adv_tamper/inputs/24e/c5_runs.json").write_bytes(genuine + b" ")
    (adv / "adv_symlink/inputs/24e/c5_runs.json").symlink_to(arch / SUT_REL / "inputs/24e/c5_runs.json")
    roots = {n: str(adv / n) for n in ("adv_copy", "adv_tamper", "adv_symlink")}
    return {"git": clone / SUT_REL, "archive": arch / SUT_REL}, roots, {
        "clone_head": head, "clone_folder_clean": dirty == "", "archive_git_discovery_exit": probe.returncode,
        "genuine_sha256": hashlib.sha256(genuine).hexdigest()}


def outcome(entry):
    res = entry["result"]
    return res.get("qualified_class") if entry["qualified_expected"] else res.get("class")


def replay(envs, workdir):
    out, docs = {}, {}
    for name, folder in envs.items():
        env = git_env() if name == "git" else nogit_env(workdir / "archive")
        code, stdout, stderr = run([PY, "-B", "replay_c5.py", "--mode", name], folder, env)
        committed = (folder / f"c5/replay_{name}.json").read_bytes()
        pinned = subprocess.run(["git", "show", f"{CPU}:{SUT_REL}/c5/replay_{name}.json"], cwd=c.REPO,
                                capture_output=True, check=True).stdout
        doc = json.loads(stdout)
        recs = doc["records"]
        mism = sorted(k for k, v in recs.items() if outcome(v) != v["expected"])
        docs[name] = recs
        out[name] = {"exit": code, "stderr_empty": stderr == b"", "n_records": len(recs),
                     "byte_identical_to_committed": stdout == committed == pinned,
                     "mismatches": mism, "n_mismatches": len(mism),
                     "qualified_class_counts": dict(sorted(Counter(v["result"]["qualified_class"]
                                                                   for v in recs.values()).items())),
                     "link1": doc["link1"],
                     "results_with_replay_policy_key": sum("replay_policy" in v["result"] for v in recs.values())}
    g, a = docs["git"], docs["archive"]
    byte = [k for k, v in g.items() if v["result"].get("replay_policy") == "byte-only"]
    byte_qual = [k for k in byte if g[k]["result"]["class"] in ("PASS", "REJECT")]
    commit = [k for k, v in g.items() if v["result"].get("replay_policy") == "commit-backed"]
    commit_qual = [k for k in commit if g[k]["result"]["class"] in ("PASS", "REJECT")]
    def scoped(policy):
        return [k for k, v in g.items() if v["result"].get("replay_policy") == policy
                and v["result"].get("scope") == "REPLAY-BENCHMARK"]

    byte_rb, commit_rb = scoped("byte-only"), scoped("commit-backed")
    out["cross_env"] = {
        "same_ids": sorted(g) == sorted(a),
        "F06_F07_byte_only_replay_benchmark_scope": len(byte_rb),
        "F06_F07_byte_only_replay_benchmark_identical": sum(
            g[k]["result"]["qualified_class"] == a[k]["result"]["qualified_class"] for k in byte_rb),
        "F06_F07_commit_backed_replay_benchmark_scope_in_git": len(commit_rb),
        "F06_F07_commit_backed_replay_benchmark_lost_in_archive": sum(
            a[k]["result"]["qualified_class"] == "UNDECIDED[UNVERIFIED]" for k in commit_rb),
        "byte_only_records": len(byte),
        "byte_only_identical": sum(g[k]["result"]["qualified_class"] == a[k]["result"]["qualified_class"]
                                   for k in byte),
        "byte_only_qualified_in_git": len(byte_qual),
        "byte_only_qualified_identical": sum(g[k]["result"]["qualified_class"] == a[k]["result"]["qualified_class"]
                                             for k in byte_qual),
        "commit_backed_records": len(commit),
        "commit_backed_qualified_in_git": len(commit_qual),
        "commit_backed_qualified_lost_in_archive": sum(a[k]["result"]["qualified_class"] == "UNDECIDED[UNVERIFIED]"
                                                       for k in commit_qual),
        "differing_ids": sorted(k for k in g if g[k]["result"]["qualified_class"] != a[k]["result"]["qualified_class"]),
    }
    return out, docs


def driver(envs, roots, workdir, cases_path):
    out = {}
    for name, folder in envs.items():
        env = git_env() if name == "git" else nogit_env(workdir / "archive")
        code, stdout, stderr = run([PY, "-I", "-B", str(c.ROOT / "c5_blackbox_driver.py"), "--sut", str(folder),
                                    "--cases", str(cases_path), "--env", name, "--roots", json.dumps(roots)],
                                   folder, env)
        assert code == 0, stderr.decode()[-2000:]
        out[name] = json.loads(stdout)
    return out


def cli(envs, workdir, cases):
    out = {}
    tmp = workdir / "cli"
    tmp.mkdir(exist_ok=True)
    extra = [x for x in cases if x["kind"] == "cli"]
    commit_rec = next(x for x in cases if x["id"] == "A18_commit_control")["record"]
    for name, folder in envs.items():
        env = git_env() if name == "git" else nogit_env(workdir / "archive")
        res = {}
        jobs = [(x["id"], x["raw_text"]) for x in extra]
        jobs.append(("J5_cli_commit_backed", json.dumps(commit_rec, sort_keys=True)))
        for cid, text in jobs:
            path = tmp / f"{name}_{cid}.json"
            path.write_text(text)
            code, stdout, stderr = run([PY, "-B", "c5_interface_v22.py", str(path)], folder, env)
            try:
                qc = json.loads(stdout).get("qualified_class")
            except ValueError:
                qc = "NO-JSON"
            res[cid] = {"exit": code, "qualified_class": qc, "stderr_empty": stderr == b"",
                        "type_error": b"TypeError" in stderr or b"TypeError" in stdout,
                        "reason": (json.loads(stdout).get("reason") if qc != "NO-JSON" else stderr.decode()[-300:])}
        out[name] = res
    return out


def duplicate_id(workdir):
    dup = workdir / "dup"
    if dup.exists():
        shutil.rmtree(dup)
    shutil.copytree(workdir / "archive", dup, symlinks=True)
    folder = dup / SUT_REL
    path = folder / "c5/records/24H_adversarial.json"
    items = json.loads(path.read_text())
    n0 = len(items)
    twin = json.loads(json.dumps(items[0]))
    twin["record"]["lambda"] = ["1/400", "1/800"]
    twin["tampered_evidence"] = False
    twin["synthetic_admission"] = None
    items.insert(0, twin)  # the mutated twin is listed first, so a last-wins overwrite hides it
    path.write_text(json.dumps(items, indent=2) + "\n")
    code, stdout, stderr = run([PY, "-B", "replay_c5.py", "--mode", "archive"], folder, nogit_env(dup))
    if code != 0:
        return {"exit": code, "outcome": "DISTINCT_OR_ERROR", "stderr_tail": stderr.decode()[-400:]}
    recs = json.loads(stdout)["records"]
    group = [k for k in recs if k.startswith("24H_adversarial/")]
    key = f"24H_adversarial/{items[1]['name']}"
    reported = recs[key]["result"]["qualified_class"]
    silent = len(group) == n0
    return {"exit": code, "items_in_file": n0 + 1, "distinct_ids_reported": len(group),
            "twin_payload_classified_as": "INVALID[PARSE] (expected if it had been reported)",
            "reported_for_shared_id": reported, "total_records": len(recs),
            "outcome": "SILENT_OVERWRITE" if silent else "DISTINCT_OR_ERROR"}


def judge(cases, drv, cli_out, dup):
    rows = []
    for case in cases:
        for env in ("git", "archive"):
            if case["env"] not in ("both", env):
                continue
            if case["kind"] == "driver":
                got = drv[env][case["id"]]["qualified_class"]
            elif case["kind"] == "cli":
                got = cli_out[env][case["id"]]["qualified_class"]
            else:
                got = dup["outcome"]
            sound = (case["env_sound"] or {}).get(env, case["sound"])
            rows.append({"id": case["id"], "env": env, "got": got, "sound": sound, "in_sound": got in sound,
                         "predicted": case["predicted"],
                         "prediction_met": case["predicted"] is None or got == case["predicted"]
                         or (case["env_sound"] is not None and got in sound),
                         "critical": case["critical"]})
    crit_fail = [r for r in rows if r["critical"] and not r["in_sound"]]
    noncrit = [r for r in rows if not r["critical"] and not r["in_sound"]]
    crashes = [r for r in rows if r["got"] == "CRASH"]
    return rows, crit_fail, noncrit, crashes


def x24j_checks(docs, drv, cli_out, cross):
    g, a = docs["git"], docs["archive"]
    items = {}
    for name in X24J_FIXED:
        k = f"X24J/{name}"
        items[f"{name}_INVALID_CONVERSION"] = all(d[k]["result"]["qualified_class"] == "INVALID[CONVERSION]"
                                                 for d in (g, a))
    items["four_components_validated"] = (items["empty_converted_box_INVALID_CONVERSION"]
                                          and items["truncated_shift_INVALID_CONVERSION"]
                                          and all(drv[e]["A25_conv_shift_transposed"]["qualified_class"]
                                                  == "INVALID[CONVERSION]" for e in drv))
    items["reversed_interval_no_crash"] = (items["reversed_conversion_interval_INVALID_CONVERSION"]
                                           and "reversed interval" in g["X24J/reversed_conversion_interval"]["result"]["reason"])
    items["sha_only_admission_portable"] = all(d["X24J/reviewed_sha_only"]["result"]["qualified_class"]
                                               == "PASS[REVIEWED-ADMISSION]" for d in (g, a))
    v02 = [k for k in g if k.startswith("V_series/") and "V02" in k]
    items["V02_identical_git_archive"] = bool(v02) and all(g[k]["result"]["qualified_class"]
                                                           == a[k]["result"]["qualified_class"] for k in v02)
    items["byte_only_identical_all"] = cross["byte_only_identical"] == cross["byte_only_records"]
    j5 = cli_out["archive"]["J5_cli_commit_backed"]
    items["cli_without_git_no_type_error"] = (j5["exit"] == 0 and not j5["type_error"] and j5["stderr_empty"]
                                              and j5["qualified_class"] == "UNDECIDED[UNVERIFIED]")
    items["cli_with_git_commit_backed_pass"] = cli_out["git"]["J5_cli_commit_backed"]["qualified_class"] == "PASS[REPLAY-BENCHMARK]"
    items["replay_policy_reported_every_result"] = all(
        all("replay_policy" in v["result"] for v in d.values()) for d in (g, a)) and all(
        r.get("has_replay_policy_key", False) for e in drv for r in drv[e].values() if r["qualified_class"] != "CRASH")
    items["policy_values"] = sorted({str(v["result"].get("replay_policy")) for d in (g, a) for v in d.values()})
    items["exceptions_become_invalid"] = not any(r["qualified_class"] == "CRASH" for e in drv for r in drv[e].values())
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=None)
    args = ap.parse_args()
    workdir = Path(args.workdir or tempfile.mkdtemp(prefix="x24m-c5-")).resolve()
    cases_path = c.RESULTS / "c5_cases.json"
    cases = json.loads(cases_path.read_text())["cases"]
    envs, roots, setup = build(workdir)
    rep, docs = replay(envs, workdir)
    drv = driver(envs, roots, workdir, cases_path)
    cli_out = cli(envs, workdir, cases)
    dup = duplicate_id(workdir)
    rows, crit_fail, noncrit, crashes = judge(cases, drv, cli_out, dup)
    j = x24j_checks(docs, drv, cli_out, rep["cross_env"])
    replays_ok = all(rep[e]["byte_identical_to_committed"] and rep[e]["n_mismatches"] == 0
                     and rep[e]["n_records"] == 184 and rep[e]["exit"] == 0 for e in ("git", "archive"))
    x24j_ok = all(v for k, v in j.items() if k != "policy_values")
    grade = "READY" if (replays_ok and x24j_ok and not crit_fail and not crashes) else "NOT-READY"
    return {
        "setup": setup, "replay": rep, "driver": drv, "cli": cli_out, "duplicate_id": dup,
        "adversary_rows": rows,
        "adversary_summary": {"cases": len(cases), "evaluations": len(rows),
                              "critical_outside_sound": [f"{r['id']}@{r['env']}" for r in crit_fail],
                              "noncritical_outside_sound": [f"{r['id']}@{r['env']}" for r in noncrit],
                              "crashes": [f"{r['id']}@{r['env']}" for r in crashes],
                              "predictions_met": sum(r["prediction_met"] for r in rows)},
        "x24j_items": j, "replays_reproduce": replays_ok, "x24j_all_fixed": x24j_ok,
        "c5_grade": grade, "c5_scope": "N=8 MHV slice (24E frozen rows), finite_transfer_mu_E native scheme",
    }


if __name__ == "__main__":
    res = main()
    c.write_json("results/c5_audit.json", res)
    print(c.dumps({k: res[k] for k in ("adversary_summary", "x24j_items", "replays_reproduce", "c5_grade")}), end="")
