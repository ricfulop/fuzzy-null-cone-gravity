"""Source and mirror custody plus read-only replay in an isolated Git checkout."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from algebra import ACCEPTANCE, PATCH, ROOT

AUDIT = Path(__file__).resolve().parent
MIRROR = ROOT/"artifacts/wave45-audit-x-scatter-gap-ghost-and-spin2-2026-12-08"
W44 = Path("exploratory/wave44_scatter_gap_ghost_and_spin2_w261r2")
W44_MIRROR = Path("artifacts/wave44-scatter-gap-ghost-and-spin2-w261r2-2026-12-08")
QUARANTINE = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
              "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
              "417c8bef2b3726c30a28f50eb7ae417347029945")
BASE = "3241bf0a5cd758179e5495d98673a57e67ecb6e3"
FREEZE = "0d1b6f6d3e56fbc060a03d29aa56ad892b142e7d"
W44_FREEZE = "1d7dc02b96ed3d53a7f54e6ab1e402f7a68c266a"
W44_DELIVERY = "37538aae"
W44_BRANCH = "research/wave44-scatter-gap-ghost-and-spin2-w261r2-2026-12-08"


def git(*args, directory=ROOT, check=True):
    return subprocess.run(["git", *map(str,args)], cwd=directory, capture_output=True, check=check)


def hashes(folder):
    return {str(path.relative_to(folder)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in folder.rglob("*") if path.is_file() and
            not any(name.startswith(".") or name == "__pycache__" for name in path.relative_to(folder).parts)}


def source_custody():
    exit_codes = {sha: git("merge-base","--is-ancestor",sha,"HEAD",check=False).returncode for sha in QUARANTINE}
    assert set(exit_codes.values()) == {1}
    assert git("rev-parse",f"{FREEZE}^").stdout.decode().strip() == BASE
    git("merge-base","--is-ancestor",FREEZE,"HEAD")
    git("merge-base","--is-ancestor",W44_DELIVERY,BASE)
    git("merge-base","--is-ancestor",W44_FREEZE,W44_DELIVERY)
    frozen = [W44/p for p in ("design_gate.json","verdict.py","tests/test_gate.py")]
    diff = git("diff",W44_FREEZE,W44_DELIVERY,"--",*frozen).stdout
    assert not diff
    w44 = hashes(ROOT/W44)
    assert len(w44) == 27 and w44 == hashes(ROOT/W44_MIRROR)
    for rel, digest in w44.items():
        assert hashlib.sha256(git("show",f"{W44_DELIVERY}:{W44/rel}").stdout).hexdigest()==digest
    acceptance = json.loads(ACCEPTANCE.read_text())
    assert acceptance["lane_commit"].startswith("ef784e0c")
    gate = PATCH/"uv_eft_gate.py"
    assert gate.read_bytes() == git("show",f"{acceptance['lane_commit']}:{gate.relative_to(ROOT)}").stdout
    for name in ("design_gate.json","verdict.py"):
        current = AUDIT/name
        assert current.read_bytes() == git("show",f"{FREEZE}:{current.relative_to(ROOT)}").stdout
    changed = git("diff","--name-only",BASE).stdout.decode().splitlines()
    assert all(path.startswith((str(AUDIT.relative_to(ROOT))+"/",str(MIRROR.relative_to(ROOT))+"/"))
               for path in changed)
    return {"baseline": BASE, "task_0": FREEZE, "w44_freeze": W44_FREEZE,
            "w44_delivery": git("rev-parse",W44_DELIVERY).stdout.decode().strip(),
            "quarantined_ancestor_exit_codes": exit_codes, "w44_freeze_diff_bytes": len(diff),
            "w44_mirror_files": len(w44), "amd01_status": acceptance["status"],
            "amd01_verdict": acceptance["accepted_verdict"]}


def live_replay():
    with tempfile.TemporaryDirectory(prefix=".replay-",dir=AUDIT) as tmp:
        path = Path(tmp)
        cloned = path/"snapshot"
        cloned.mkdir()
        git("init","-q",directory=cloned)
        git_dir = git("rev-parse","--path-format=absolute","--git-common-dir").stdout.decode().strip()
        (cloned/".git/objects/info/alternates").write_text(git_dir+"/objects\n")
        inputs = json.loads((ROOT/W44/"design_gate.json").read_text())["pinned_read_only_inputs_sha256"]
        sparse = ["/"+str(W44)+"/", "/"+str(W44_MIRROR)+"/", *("/"+name for name in inputs)]
        # The inherited smearing import uses this source file's sibling dependencies.
        sparse += ["/exploratory/wave29_w26_1r_coupled_eft_sdp_repair/"]
        git("sparse-checkout","set","--no-cone",*sparse,directory=cloned)
        git("checkout","-b",W44_BRANCH,W44_DELIVERY,directory=cloned)
        env = dict(os.environ, TMPDIR=tmp, MPLCONFIGDIR=str(path/"mpl"),
                   PYTEST_ADDOPTS="-p no:cacheprovider")
        command = [sys.executable,"-B",str(W44/"reproduce.py"),"--check"]
        result = subprocess.run(command,cwd=cloned,env=env,check=True,capture_output=True,text=True)
        report = json.loads(result.stdout)
        pytest = subprocess.run([sys.executable,"-B","-m","pytest","-W","error","-q",str(W44/"tests")],
                                cwd=cloned,env=env,check=True,capture_output=True,text=True)
        lean_file = cloned/W44/"results/lean_status.json"
        lean = json.loads(lean_file.read_text())
        assert report["replay"]["files"][lean_file.name]["byte_identical"]
        return {"reproduce_exit": result.returncode, "replayed": report["replay"]["files"],
                "pytest_exit": pytest.returncode, "pytest_count": int(pytest.stdout.splitlines()[-1].split()[0]),
                "lean_theorems": lean["theorem_count"], "lean_warnings": lean["warnings"],
                "lean_sorry": lean["sorry_count"], "lean_mutations": lean["mutations_killed"],
                "w44_verdict": report["verdict"]}
