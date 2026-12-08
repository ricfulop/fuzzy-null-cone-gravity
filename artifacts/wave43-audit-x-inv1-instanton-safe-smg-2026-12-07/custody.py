"""Read-only pinned custody, hygiene, and subprocess replay of the audited lane."""
import ast
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

from verdict import GATE

HERE = Path(__file__).resolve().parent
ROOT = Path(subprocess.check_output(["git","rev-parse","--show-toplevel"],cwd=HERE,text=True).strip())
TARGET = "exploratory/wave42_inv1_instanton_safe_chiral_smg"
TARGET_MIRROR = "artifacts/wave42-inv1-instanton-safe-chiral-smg-2026-12-07"
AUDIT_PATH = "exploratory/wave43_audit_x_inv1_instanton_safe_smg"
FREEZE = "929c211dce48f8b9a0385783e59e09c004cf99a0"
COMMANDS = {
    "reproduce":[sys.executable,"-B","reproduce.py","--check"],
    "pytest":[sys.executable,"-B","-m","pytest","-p","no:cacheprovider","-W","error"],
    "lean":[sys.executable,"-B","verify_lean.py"],
}


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def tree(commit, path):
    names = git("ls-tree","-rz","--name-only",commit,"--",path).decode().strip("\0").split("\0")
    return {n.removeprefix(path+"/"):git("show",f"{commit}:{n}") for n in names if n}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def ancestor(older,newer):
    return subprocess.run(["git","merge-base","--is-ancestor",older,newer],cwd=ROOT,
                          capture_output=True).returncode


def forbidden_imports():
    bad = []
    for p in HERE.glob("*.py"):
        nodes = ast.walk(ast.parse(p.read_text()))
        for node in nodes:
            if isinstance(node,(ast.Import,ast.ImportFrom)):
                names = [s.name for s in node.names] + [getattr(node,"module",None) or ""]
                if any("wave42" in name or name in {"mirror1a","slab1b","algebra","evidence","verify_lean"}
                       for name in names):
                    bad.append(p.name)
    return sorted(set(bad))


def static():
    freeze, target, baseline = (GATE[k] for k in ("audited_freeze","audited_commit","baseline"))
    pinned = tree(target,TARGET)
    frozen = tree(freeze,TARGET)
    tracked_live = {name:(ROOT/TARGET/name).read_bytes() for name in pinned}
    mirror = tree(target,TARGET_MIRROR)
    manifest = {line.split("  ",1)[1]:line.split("  ",1)[0]
                for line in pinned["SHA256SUMS"].decode().splitlines()}
    changes = sorted(n for n,b in frozen.items() if pinned.get(n) != b)
    quarantined = {sha:ancestor(sha,baseline) for sha in GATE["quarantine"]}
    git_diffs = {
        "target_frozen":len(changes),
        "target_mirror":len(pinned.keys() ^ mirror.keys())+sum(pinned[n]!=mirror[n] for n in pinned.keys()&mirror.keys()),
        "target_live":sum(pinned[n]!=tracked_live[n] for n in pinned),
    }
    chain = [ancestor(freeze,target),ancestor(target,baseline),ancestor(baseline,FREEZE)]
    audit_frozen = [name for name in ("design_gate.json","verdict.py")
                    if (HERE/name).read_bytes() == git("show",f"{FREEZE}:{AUDIT_PATH}/{name}")]
    ownership = git("show","-s","--format=%an",target).decode().strip()
    manifest_ok = manifest == {name:digest(b) for name,b in pinned.items() if name != "SHA256SUMS"}
    # Scan publications/code narratives. Historical provenance names are present in receipts only.
    restricted = ("o"+"rx", "open"+"research", "ab0a"+"e252")
    banned = re.compile(r"\b(?:"+"|".join(restricted)+r")\b", re.I)
    hits = sorted(name for name,data in pinned.items()
                  if Path(name).suffix in {".md",".lean"}
                  and banned.search(data.decode(errors="replace")))
    imports = forbidden_imports()
    return {"pinned_target_commit":target,"pinned_target_freeze":freeze,"baseline":baseline,
            "audit_freeze":FREEZE,"local_git_target_author":ownership,
            "target_freeze_sha256":{n:digest(b) for n,b in frozen.items()},
            "target_differing_files":git_diffs,"target_files":len(pinned),
            "target_manifest_valid":manifest_ok,"target_quarantine_exit_codes":quarantined,
            "ancestor_exit_codes":chain,"audit_freeze_files_verified":audit_frozen,
            "target_hygiene_hits":hits,"forbidden_imports":imports,
            "pass":not any(git_diffs.values()) and len(frozen)==3 and len(audit_frozen)==2
                   and manifest_ok and not hits and not imports and chain==[0,0,0]
                   and set(quarantined.values())=={1}}


def target_live(directory, env):
    """Run target entry points strictly as subprocesses from the pinned checkout."""
    directory.mkdir(parents=True,exist_ok=True)
    status = {}
    for name,command in COMMANDS.items():
        completed = subprocess.run(command,cwd=ROOT/TARGET,env=env,text=True,
                                   stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (directory/f"target-{name}.txt").write_text(completed.stdout.replace(str(ROOT),"."))
        status[name] = completed.returncode
    (directory/"target-exit-codes.json").write_text(json.dumps(status,indent=2)+"\n")


def check_live(directory):
    files = {name:(directory/f"target-{name}.txt").read_text() for name in COMMANDS}
    codes = json.loads((directory/"target-exit-codes.json").read_text())
    match = re.search(r"Verified (\d+) regenerated files byte for byte",files["reproduce"])
    passed = re.search(r"\b(\d+) passed\b",files["pytest"])
    lean = json.loads(files["lean"]) if codes["lean"] == 0 else {}
    checked = {"reproduce":int(match[1]) if match else 0,"pytest":int(passed[1]) if passed else 0,
               "lean_theorems":len(lean.get("theorems",[])),
               "lean_mutations_killed":len(lean.get("rejected_live_mutations",[])),
               "lean_warnings":lean.get("warnings"),"lean_sorry":lean.get("sorry"),
               "lean_version":lean.get("version"),"lean_imports":lean.get("imports")}
    expected = {"reproduce":10,"pytest":153,"lean_theorems":18,"lean_mutations_killed":18,
                "lean_warnings":0,"lean_sorry":0,"lean_version":"Lean (version 4.36.0","lean_imports":["Init"]}
    return {**checked,"codes":codes,
            "stdout_sha256":{name:digest(s.encode()) for name,s in files.items()},
            "pass":checked==expected
                   and set(codes.values())=={0}}


def archived(name):
    return json.loads(git("show",f"{GATE['audited_commit']}:{TARGET}/results/{name}.json"))
