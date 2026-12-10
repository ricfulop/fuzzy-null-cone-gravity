"""W50-XCINF-EIKONAL sub-task A: custody of the W49 lane and live replay in a fresh isolated clone.

Every W49 script is executed only as a child process inside a fresh `git clone --no-hardlinks`
of this repository checked out at the audited merge commit; this process never imports a W49
module. Git custody facts are read with plain git plumbing, and manifest hashes are recomputed
here from raw bytes. Output: results/custody.json (no timings, hostnames or absolute paths).
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "results" / "custody.json"
DESIGN = json.loads((HERE / "design_gate.json").read_text())
AUD = DESIGN["audited"]

LANE = AUD["lane"]
MIRROR = AUD["mirror"]
MERGED = AUD["merged_main"]
LANE_COMMIT = AUD["lane_commit"]
FREEZE = AUD["task0_freeze"]
BASELINE = AUD["baseline"]
LANE_TREE = AUD["lane_tree"]
TASK0 = AUD["task0_files"]
FORBIDDEN = DESIGN["forbidden_ancestors"]
LOCAL_SH = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh"
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SCRATCH_ROOT = Path(os.environ.get("W50_SCRATCH_ROOT", tempfile.gettempdir()))
TIMEOUT = 4 * 3600

COMMANDS = []
NOTES = []


def _scrub(text, clone=None):
    """Replace absolute paths with placeholders so the record holds repo-relative commands only."""
    out = str(text)
    if clone is not None:
        out = out.replace(str(clone) + "/", "").replace(str(clone), "<scratch>/w49_clone")
    out = out.replace(str(REPO), "<worktree>")
    out = out.replace(str(Path.home()), "~")
    return out


def run(args, cwd, label, clone=None, timeout=TIMEOUT, check_env=None):
    env = dict(os.environ)
    if check_env:
        env.update(check_env)
    proc = subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
    COMMANDS.append({
        "label": label,
        "cwd": "<scratch>/w49_clone" if clone is not None and Path(cwd) == clone else "<worktree>",
        "cmd": _scrub(" ".join(str(a) for a in args), clone),
        "exit": proc.returncode,
    })
    return proc


def git(*args, label=None):
    return run(["git", *args], REPO, label or "git " + args[0])


def git_out(*args, label=None):
    p = git(*args, label=label)
    if p.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed: {p.stderr.strip()}")
    return p.stdout.strip()


def git_bytes(rev_path):
    p = subprocess.run(["git", "show", rev_path], cwd=REPO, capture_output=True, timeout=600)
    if p.returncode != 0:
        raise RuntimeError(f"git show {rev_path} failed")
    return p.stdout


def digest(b):
    return sha256(b).hexdigest()


def custody_git():
    rec = {}
    fetch = git("fetch", "-q", "origin", "main", label="fetch origin main")
    if fetch.returncode != 0:
        NOTES.append("git fetch origin main failed; origin_main_sha read from the existing remote-tracking ref")
    rec["origin_main_sha"] = git_out("rev-parse", "origin/main", label="rev-parse origin/main")

    t_merged = git_out("rev-parse", f"{MERGED}:{LANE}", label="lane tree at merged main")
    t_lane = git_out("rev-parse", f"{LANE_COMMIT}:{LANE}", label="lane tree at lane harvest commit")
    rec["lane_tree"] = t_merged
    rec["lane_tree_at_lane_commit"] = t_lane
    rec["merged_tree_equals_lane_tree"] = t_merged == t_lane == LANE_TREE
    t_head = git_out("rev-parse", f"HEAD:{LANE}", label="lane tree at audit HEAD")
    rec["lane_tree_unchanged_at_audit_head"] = t_head == LANE_TREE

    parent = git_out("rev-parse", f"{FREEZE}^", label="Task-0 freeze parent")
    rec["task0_freeze_parent"] = parent
    rec["task0_freeze_parent_is_baseline"] = parent == BASELINE

    blobs = {}
    for fn in TASK0:
        blobs[fn] = {c[:8]: git_out("rev-parse", f"{c}:{LANE}/{fn}", label=f"Task-0 blob {fn}") for c in (FREEZE, LANE_COMMIT, MERGED)}
    rec["task0_blobs"] = blobs
    rec["task0_bytes_identical"] = all(len(set(v.values())) == 1 for v in blobs.values())

    anc = {}
    ok = True
    for bad in FORBIDDEN:
        for tip in (LANE_COMMIT, MERGED):
            rc = git("merge-base", "--is-ancestor", bad, tip, label="forbidden-ancestor test (W49)").returncode
            anc[f"{bad[:8]}_vs_{tip[:8]}"] = rc
            ok = ok and rc == 1
    rec["w49_forbidden_ancestor_exit_codes"] = anc
    rec["w49_forbidden_ancestors_absent"] = ok

    head = git_out("rev-parse", "HEAD", label="audit HEAD")
    aud = {}
    aok = True
    for bad in FORBIDDEN:
        rc = git("merge-base", "--is-ancestor", bad, "HEAD", label="forbidden-ancestor test (audit HEAD)").returncode
        aud[bad[:8]] = rc
        aok = aok and rc == 1
    rec["audit_head"] = head
    rec["audit_forbidden_ancestor_exit_codes"] = aud
    rec["audit_forbidden_ancestors_absent"] = aok
    rec["merged_is_ancestor_of_audit_head"] = git("merge-base", "--is-ancestor", MERGED, "HEAD", label="merged main ancestor of audit HEAD").returncode == 0
    return rec


def custody_manifest():
    """Recompute every W49 integrity.json hash from committed bytes (git show at the merged commit) and from the worktree."""
    raw = git_bytes(f"{MERGED}:{LANE}/integrity.json")
    man = json.loads(raw)
    bad = []
    n = 0
    for section, base in (("files", LANE + "/"), ("task0_blobs", LANE + "/"), ("pinned_inputs", "")):
        for rel, want in man[section].items():
            n += 1
            committed = digest(git_bytes(f"{MERGED}:{base}{rel}"))
            local = digest((REPO / (base + rel)).read_bytes())
            if committed != want or local != want:
                bad.append({"section": section, "path": rel, "committed_ok": committed == want, "worktree_ok": local == want})
    tree_files = set(git_out("ls-tree", "-r", "--name-only", f"{MERGED}:{LANE}", label="list lane files").splitlines())
    unlisted = sorted(tree_files - set(man["files"]) - {"integrity.json"})
    return {
        "integrity_manifest_ok": not bad and man["task0_freeze_sha"] == FREEZE and man["baseline_sha"] == BASELINE,
        "integrity_entries_checked": n,
        "integrity_failures": bad,
        "integrity_unlisted_lane_files": unlisted,
    }


def custody_mirror():
    def listing(rev_path):
        out = {}
        for line in git_out("ls-tree", "-r", rev_path, label="list tree " + rev_path.split(":")[1]).splitlines():
            meta, path = line.split("\t", 1)
            out[path] = meta.split()[2]
        return out

    lane = listing(f"{MERGED}:{LANE}")
    mirror = listing(f"{MERGED}:{MIRROR}")
    committed_equal = lane == mirror
    local_equal = True
    for rel in sorted(set(lane) | set(mirror)):
        a, b = REPO / LANE / rel, REPO / MIRROR / rel
        if not (a.is_file() and b.is_file() and a.read_bytes() == b.read_bytes()):
            local_equal = False
    disk_lane = sorted(str(p.relative_to(REPO / LANE)) for p in (REPO / LANE).rglob("*") if p.is_file())
    disk_mirror = sorted(str(p.relative_to(REPO / MIRROR)) for p in (REPO / MIRROR).rglob("*") if p.is_file())
    return {
        "mirror_identical": committed_equal and local_equal and disk_lane == disk_mirror,
        "mirror_file_count": len(mirror),
        "lane_file_count": len(lane),
    }


def replay(clone):
    rec = {}
    local_sh = clone / LOCAL_SH
    nice = ["nice", "-n", "10"]
    child = [*nice, str(local_sh), "-I"]

    head = run(["git", "rev-parse", "HEAD"], clone, "clone HEAD", clone)
    tree = run(["git", "rev-parse", f"HEAD:{LANE}"], clone, "clone lane tree", clone)
    clone_ok = head.stdout.strip() == MERGED and tree.stdout.strip() == LANE_TREE
    rec["clone_at_merged_main"] = clone_ok

    env_probe = run(
        [*child, "-c", "import numpy, scipy, mpmath, sympy, flint, pytest, matplotlib, PIL, sys; "
         "print(sys.version_info[:2], numpy.__version__, scipy.__version__, flint.__version__)"],
        clone, "toolchain probe", clone)
    lean_v = subprocess.run([str(LEAN), "--version"], capture_output=True, text=True) if LEAN.is_file() else None
    COMMANDS.append({"label": "lean version", "cwd": "<worktree>", "cmd": "~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean --version",
                     "exit": None if lean_v is None else lean_v.returncode})
    lean_ok_v = lean_v is not None and lean_v.stdout.startswith("Lean (version 4.36.0,")
    rec["toolchain_probe"] = env_probe.stdout.strip()
    rec["replay_environment_ok"] = clone_ok and env_probe.returncode == 0 and "(3, 12)" in env_probe.stdout and lean_ok_v

    # reproduce.py --check from the lane copy and from the mirror copy
    rep = {}
    for where in (LANE, MIRROR):
        p = run([*child, "-W", "error", f"{where}/reproduce.py", "--check"], clone, f"reproduce --check ({where.split('/')[0]})", clone)
        first = p.stdout.strip().split()[0] if p.stdout.strip() else ""
        rep[where] = {"exit": p.returncode, "label": first,
                      "stderr_tail": _scrub(p.stderr.strip()[-600:], clone) if p.returncode else ""}
    verdict_json = json.loads((clone / LANE / "results" / "verdict.json").read_text())
    rec["reproduce_runs"] = rep
    rec["reproduce_mirror_supported"] = rep[MIRROR]["exit"] == 0
    rec["reproduce_check_ok"] = rep[LANE]["exit"] == 0 and rep[LANE]["label"] == verdict_json["verdict"]
    rec["reproduce_label"] = rep[LANE]["label"] if rep[LANE]["exit"] == 0 else "NONE"
    rec["committed_verdict_json_label"] = verdict_json["verdict"]

    # pytest
    p = run([*child, "-W", "error", "-m", "pytest", "-q", "-p", "no:cacheprovider", f"{LANE}/tests"], clone, "pytest (W49 tests)", clone)
    m = re.search(r"(\d+) passed", p.stdout)
    fails = re.search(r"(\d+) (failed|error)", p.stdout)
    rec["pytest_passed"] = int(m.group(1)) if m else 0
    rec["pytest_ok"] = p.returncode == 0 and fails is None and "skipped" not in p.stdout
    summary = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ""
    rec["pytest_summary"] = re.sub(r"\s+in\s+[\d.]+s\b", "", summary)  # drop wall-clock timing

    # Lean via W49 lean_check.py
    p = run([*child, "-W", "error", f"{LANE}/lean_check.py"], clone, "lean_check.py", clone)
    try:
        lc = json.loads(p.stdout)
    except json.JSONDecodeError:
        lc = {}
    lean_src = (clone / LANE / "lean" / "Wave49.lean").read_text()
    direct = re.findall(r"^theorem (\w+)", lean_src, re.M)
    rec["lean_check_exit"] = p.returncode
    rec["lean_theorems"] = int(lc.get("theorem_count", 0))
    rec["lean_theorems_direct_count"] = len(direct)
    rec["lean_mutations_killed"] = int(lc.get("mutations_killed_count", 0))
    rec["lean_ok"] = (p.returncode == 0 and lc.get("theorem_count") == len(direct)
                      and lc.get("mutations_killed_count") == len(direct) and lc.get("warnings") == 0 and lc.get("sorry") == 0)
    lc_src = (clone / LANE / "lean_check.py").read_text()
    rec["lean_axioms_checked"] = "#print axioms" in lc_src or "#print axioms" in lean_src

    # Independent #print axioms on a scratch copy (outside the clone tree)
    with tempfile.TemporaryDirectory(dir=clone.parent) as tmp:
        probe = Path(tmp) / "Wave49Axioms.lean"
        probe.write_text(lean_src + "\n" + "".join(f"#print axioms {n}\n" for n in direct))
        ax = subprocess.run([*nice, str(LEAN), "-j1", str(probe)], capture_output=True, text=True, timeout=1800)
        COMMANDS.append({"label": "independent #print axioms", "cwd": "<scratch>",
                         "cmd": "nice -n 10 ~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean -j1 <scratch>/Wave49Axioms.lean",
                         "exit": ax.returncode})
    axioms = {}
    for n in direct:
        mm = re.search(rf"'{n}' depends on axioms: \[([^\]]*)\]", ax.stdout)
        if mm:
            axioms[n] = [a.strip() for a in mm.group(1).split(",") if a.strip()]
        elif f"'{n}' does not depend on any axioms" in ax.stdout:
            axioms[n] = []
        else:
            axioms[n] = None
    standard = {"propext", "Classical.choice", "Quot.sound"}
    rec["independent_axioms"] = axioms
    rec["independent_axioms_standard"] = ax.returncode == 0 and all(v is not None and set(v) <= standard for v in axioms.values())
    return rec


def main():
    rec = {}
    rec.update(custody_git())
    rec.update(custody_manifest())
    rec.update(custody_mirror())

    SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix="w50_xcinf_custody_", dir=SCRATCH_ROOT))
    clone = scratch / "w49_clone"
    try:
        p = run(["git", "clone", "-q", "--no-hardlinks", str(REPO), str(clone)], REPO, "fresh clone", clone)
        if p.returncode != 0:
            raise RuntimeError("clone failed: " + p.stderr)
        p = run(["git", "-C", str(clone), "checkout", "-q", MERGED], REPO, "checkout merged main in clone", clone)
        if p.returncode != 0:
            raise RuntimeError("checkout failed: " + p.stderr)
        rec.update(replay(clone))
    finally:
        shutil.rmtree(scratch, ignore_errors=True)

    rec["isolated_child_processes"] = all(
        c["cwd"] != "<worktree>" or not any(k in c["cmd"] for k in ("reproduce.py", "lean_check.py", "pytest", "local.sh"))
        for c in COMMANDS
    )
    rec["isolation_mode"] = ("python -I -B children via the pinned local.sh inside a fresh --no-hardlinks clone at the merged commit; "
                             "this process reads W49 bytes and git objects but never imports a W49 module")
    if rec["origin_main_sha"] != MERGED:
        NOTES.append("origin/main differs from the audited merge commit")
    if not rec["lean_axioms_checked"]:
        NOTES.append("W49 lean_check.py never runs #print axioms; it only rejects the keyword 'axiom' by regex. "
                     "The independent_axioms record is this audit's own #print axioms run on a scratch copy.")
    if rec["integrity_unlisted_lane_files"]:
        NOTES.append("lane files not covered by integrity.json: " + ", ".join(rec["integrity_unlisted_lane_files"]))
    rec["commands"] = COMMANDS
    rec["notes"] = NOTES
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(rec, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: rec[k] for k in (
        "origin_main_sha", "merged_tree_equals_lane_tree", "task0_freeze_parent_is_baseline", "task0_bytes_identical",
        "w49_forbidden_ancestors_absent", "integrity_manifest_ok", "mirror_identical", "replay_environment_ok",
        "reproduce_check_ok", "reproduce_label", "pytest_ok", "pytest_passed", "lean_ok", "lean_theorems",
        "lean_mutations_killed", "lean_axioms_checked", "isolated_child_processes")}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
