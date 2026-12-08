"""Pinned Git custody and isolated local target replay."""
from contextlib import contextmanager
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile

from audit_data import BASE, HERE, LANE, MIRROR, QUARANTINED, ROOT, TARGET, TARGET_FREEZE, git, read


def manifest(data):
    pairs=[record.split(b"\t",1) for record in data.rstrip(b"\0").split(b"\0")]
    return {os.fsdecode(path): metadata.split()[-1].decode() for metadata,path in pairs}


def check_custody():
    git("cat-file","-e",BASE+"^{commit}")
    assert git("rev-parse",BASE).decode().strip()==BASE
    def ancestor(a,b):
        p=subprocess.run(["git","-C",ROOT,"merge-base","--is-ancestor",a,b],check=False)
        assert p.returncode in (0,1)
        return p.returncode
    assert ancestor(BASE,TARGET)==0 and ancestor(TARGET_FREEZE,TARGET)==0
    ancestry={q:ancestor(q,TARGET) for q in QUARANTINED}
    assert set(ancestry.values())=={1}
    for name in ("design_gate.json","verdict.py"):
        assert read(name)==read(name,TARGET_FREEZE)
    mirror_base=Path(os.environ.get("AUDIT_ARTIFACTS_ROOT",
                                    Path.home()/".local/share/openresearch/files/scratch-db17dab4"))
    mirror=mirror_base/MIRROR
    files=manifest(git("ls-tree","-rz",TARGET,"--",LANE))
    expected={p.removeprefix(LANE+"/"):blob for p,blob in files.items()}
    actual={str(p.relative_to(mirror)):p for p in mirror.rglob("*") if p.is_file()}
    assert len(expected)==52 and set(actual)==set(expected)
    for name,path in actual.items():
        assert git("hash-object","--no-filters",str(path)).decode().strip()==expected[name]
    return {"baseline":BASE,"target":TARGET,"target_freeze":TARGET_FREEZE,
            "ancestor_exit_codes":ancestry,"frozen_bytes":2,"mirror_files":len(expected),"mirror_diff":0}


def environment():
    return os.environ | {k:"1" for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS","PYTHONDONTWRITEBYTECODE",
        "LEAN_NUM_THREADS","ELAN_OFFLINE","PYTEST_DISABLE_PLUGIN_AUTOLOAD")}


@contextmanager
def snapshot():
    with tempfile.TemporaryDirectory(prefix=".snapshot-",dir=HERE) as tmp:
        scratch=Path(tmp)
        repo=scratch/"repo"
        repo.mkdir()
        def command(*args, input=None):
            return subprocess.check_output(["git","-C",repo,*args],input=input)
        command("init","-q")
        obj=git("rev-parse","--path-format=absolute","--git-common-dir").decode().strip()+"/objects"
        (repo/".git/objects/info/alternates").write_text(obj+"\n")
        command("update-ref","--no-deref","HEAD",TARGET)
        archive=git("archive",TARGET,LANE,"exploratory/wave26_1_coupled_multichannel_eft_sdp",
                    "exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp",
                    "exploratory/wave25_a_hgamma_dispersive/a3b/g2_preflight.py")
        with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
            tar.extractall(repo,filter="data")
        command("read-tree","HEAD")
        paths=command("ls-files","-z").rstrip(b"\0").split(b"\0")
        missing=[p for p in paths if not os.path.lexists(repo/os.fsdecode(p))]
        if missing:
            command("update-index","--skip-worktree","-z","--stdin",input=b"\0".join(missing)+b"\0")
        assert not command("status","--porcelain")
        yield repo/LANE,scratch


def live_replay(target,scratch):
    env=environment() | {"MPLCONFIGDIR":str(scratch/"mpl")}
    def run(*args):
        proc=subprocess.run([sys.executable,"-B",*args],cwd=target,env=env,text=True,capture_output=True,
                            check=True,timeout=1000)
        return proc.stdout
    hygiene=run("hygiene.py")
    zero={m[1]:int(m[2]) for m in re.finditer(r"^([a-z_]+): (\d+)",hygiene,re.M)}
    assert len(zero)==7 and not any(zero.values())
    out=run("-m","pytest","-W","error","-p","no:cacheprovider","tests")
    assert re.search(r"\b47 passed\b",out)
    out=run("reproduce.py","--check")
    assert "PASS (15/15)" in out
    lean=run("lean_verify.py")
    status=json.loads((target/"results"/"lean_verify.json").read_text())
    assert all(status["checks"].values()) and status["theorems"]==53 and status["mutants_killed"]==25
    assert "Classical.choice" not in status["axioms_used"]
    return {"hygiene":zero,"pytest_passed":47,"reproduce_checks":15,"lean_theorems":53,
            "lean_mutants_killed":25,"lean_mutants_total":25,"lean_axioms":status["axioms_used"],
            "lean_warnings":0,"lean_sorry":0,"lean_stdout":lean.splitlines()}
