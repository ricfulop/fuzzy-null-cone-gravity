"""Verify the committed audit offline in the lane or its repository mirror."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from target_probe import ENV, GATE, LANE as TARGET, PASS, process, read
from verdict import decide

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LANE = "exploratory/wave53_audit_x_schema_v5_r2"
MIRROR = "artifacts/wave53-audit-x-schema-v5-r2-2026-12-10"
FREEZE = "7f56a997af9024105bc526a5821b27d5abb41737"
FROZEN = {
    "design_gate.json": "7e70ab5e0702ef26642d2298a8a6d1bb9421e84eda6ad9019872a793d714054f",
    "verdict.py": "07860618afbf5578d4cf7a5c0b4c3f5a31edb724f3b5243d20d78fa4dae39c04",
    "tests/test_gate.py": "d75df3374050d2da114b85a7418b0be4d356b93b5249ee440e473e8ca62edf80",
}
EXCLUDED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FORBIDDEN = [
    bytes((111, 114, 120)),
    *(b"/" + part + b"/" for part in (b"users", b"home", b"private"+b"/tmp", b"volumes", b"mnt")),
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git(*args, repo=REPO):
    return subprocess.check_output(["git", *args], cwd=repo, env=ENV)


def ancestor(commit):
    has_object = process(["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=REPO)
    if has_object.returncode == 0:
        relation = process(["git", "merge-base", "--is-ancestor", commit, "HEAD"], cwd=REPO)
        require(relation.returncode in (0, 1), f"ancestry probe failed for {commit}")
        return relation.returncode == 0
    require(git("rev-parse", "--is-shallow-repository").strip() == b"false", "incomplete clone history")
    return commit.encode() in git("rev-list", "HEAD").splitlines()


def frozen(commit):
    for directory in (LANE, MIRROR):
        for path, expected in FROZEN.items():
            content = git("show", f"{commit}:{directory}/{path}")
            require(sha256(content).hexdigest() == expected, f"changed freeze file {directory}/{path}")


def custody():
    require(ancestor(GATE["baseline"]) and ancestor(GATE["target"]), "wrong baseline or target")
    require(not any(map(ancestor, EXCLUDED)), "excluded ancestor present")
    audit_paths = (LANE, MIRROR)
    commits = git("rev-list", "--full-history", "--reverse", GATE["baseline"]+"..HEAD",
                  "--", *audit_paths).decode().splitlines()
    require(bool(commits), "missing audit commit in history")
    for commit in commits:
        parents = git("rev-list", "--parents", "-1", commit).decode().split()[1:]
        if len(parents) != 1:
            continue
        changed = git("diff", "--name-only", parents[0], commit).decode().splitlines()
        require(all(p.startswith((LANE + "/", MIRROR + "/")) for p in changed),
                f"out-of-scope paths in audit commit {commit}")
        frozen(commit)
    if ancestor(FREEZE):
        require(commits[0] == FREEZE, "audit predates the freeze")
        require(git("rev-parse", FREEZE+"^").decode().strip() == GATE["baseline"], "wrong freeze parent")
        names = set(git("diff", "--name-only", FREEZE+"^", FREEZE).decode().splitlines())
        require(names == {f"{folder}/{path}" for folder in audit_paths for path in FROZEN}, "freeze scope")
    frozen("HEAD")

    snapshots = []
    for directory in audit_paths:
        folder = REPO / directory
        files = {}
        for path in sorted(folder.rglob("*")):
            require(path.name != "__pycache__" and path.suffix != ".pyc", "unexpected bytecode")
            require(not path.is_symlink(), f"unexpected symbolic link {path.name}")
            if path.is_file():
                rel = path.relative_to(folder).as_posix()
                content = path.read_bytes()
                require(not any(token in content.lower() for token in FORBIDDEN), f"forbidden bytes in {rel}")
                files[rel] = sha256(content).hexdigest()
        expected = git("ls-tree", "-r", "--name-only", "HEAD", "--", directory).decode().splitlines()
        require(set(files) == {p.removeprefix(directory + "/") for p in expected},
                f"untracked or missing file in {directory}")
        for path in expected:
            digest = sha256(git("show", f"HEAD:{path}")).hexdigest()
            require(files[path.removeprefix(directory + "/")] == digest, f"working tree drift: {path}")
        snapshots.append(files)
    require(snapshots[0] == snapshots[1], "lane and mirror differ")
    require(not git("diff", "--name-only", GATE["target"], "--", str(TARGET)),
            "working target differs from pinned target")
    return len(snapshots[0])


def run(*args):
    step = process([sys.executable, "-B", "-W", "error", *args], cwd=HERE, timeout=300)
    require(step.returncode == 0, step.stdout + step.stderr)
    return json.loads(step.stdout)


def reproduce():
    nfiles = custody()
    results = HERE / "results"
    replay = read(results / "regression.json")
    child = run("target_probe.py", "regress_clone", str(REPO))
    require(child == replay["isolated"], "isolated regression evidence drift")
    expected = GATE["expected"]
    matrix = child["matrix"]
    regression = (
        matrix["total_rejected"] == matrix["total_vectors"] == 71
        and all(matrix[key + "_rejected"] == matrix[key + "_total"] == expected[gate_key]
                for key, gate_key in (("level5", "level5"), ("level4", "level4"),
                                      ("g02", "g02"), ("pr103_tampers", "pr103")))
        and child["clean_pr107"] == child["clean_pr109"] == PASS
        and child["pin_bonus"]["rejected"] is True
        and child["separately_dispatched_verdict_counts"].get("INVALID_FAIL_CLOSED", 0) >= 48
        and all(replay[key]["returncode"] == 0 and replay[key]["tests_passed"] == expected["upstream_tests"]
                for key in ("reproduce", "pytest"))
    )

    level6 = run("target_probe.py", "level6")
    require(level6 == read(results / "level6.json"), "Level-6 evidence drift")
    rows, claims = level6["rows"], level6["live_lean_claims"]
    level6_done = len(rows) >= GATE["minimums"]["level6"] and set(level6["controls"].values()) == {PASS}
    findings = []
    for row in rows:
        if not row["accepted"]:
            continue
        invariant = row["invariant"]
        if invariant == "LEAN":
            require(claims["genuine_negative_control"]["killed"] and claims["flipped_claim"]["status"] == 0,
                    "live witness lacks a clean Lean control")
        if invariant:
            findings.append({"id": row["id"], "invariant": invariant,
                             "boundary": row["boundary"], "control_passed": True, "reproduced": True})

    live = read(results / "live_pins.json")
    pins = (
        live["method"] == "GET" and live["vbm_writes"] == 0
        and live["pins_matched"] == live["archived_heads_matched"] == live["archived_statuses_matched"] == expected["pins"]
        and live["declarations_matched"] == expected["declarations"] and live["own_identity_matched"] == 4
        and all(r.get("live_url_match") and r.get("content_match") for r in live["records"])
    )
    lean = run("lean_probe.py")
    require(lean == read(results / "lean.json"), "Lean evidence drift")
    cf = run("target_probe.py", "counterfactuals")
    require(cf == read(results / "counterfactuals.json"), "counterfactual evidence drift")
    lean_ok = (
        lean["upstream"]["theorems"] == expected["upstream_lean_theorems"]
        and lean["independent"]["theorems"] >= GATE["minimums"]["new_lean_theorems"]
        and all(d["mutations_killed"] == d["theorems"] and d["axioms"] == [] for d in lean.values())
        and len(cf["synthetic"]) == expected["counterfactuals"]
        and all(item["observed"]["verdict"] == item["expected"]
                for item in [*cf["documented"].values(), *cf["synthetic"]])
    )
    figures = run("figures/render.py", "--check")
    require(figures == read(results / "figures.json"), "figure output evidence drift")
    probes = {"regression": regression, "level6": level6_done, "live_pins": pins,
              "lean_and_counterfactuals": lean_ok, "figures": len(figures) >= GATE["minimums"]["figures"]}
    require(all(probes.values()), f"mandatory probe incomplete: {probes}")
    return {
        "verdict": decide(integrity={"custody": True, "freeze": True, "target_identity": True,
                                     "local_only": True, "evidence_integrity": True},
                          probes=probes, findings=findings),
        "files_per_copy": nfiles, "probes": probes, "invariant_witnesses": findings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    print(json.dumps(reproduce(), indent=2, sort_keys=True))
