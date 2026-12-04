"""Run the producer's tests against a disposable copy of its immutable archive.

The producer's modules are confined to their own subprocess. Nothing from
that implementation is loaded by the independent sampler or reanalysis.
"""
from pathlib import Path
import ast
from io import BytesIO
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile

from reanalysis import HERE, SOURCE, TRACK, archived, blob, write_json
from lean_verify import LEAN, ALLOWED


def leaf_paths(value, path=()):
    if isinstance(value, dict) and value:
        for key, item in value.items():
            yield from leaf_paths(item, path+(key,))
    elif isinstance(value, list) and value:
        for key, item in enumerate(value):
            yield from leaf_paths(item, path+(key,))
    else:
        yield path


def official_checks(work):
    archive = subprocess.check_output(["git", "archive", TRACK, SOURCE], cwd=HERE.parents[1])
    with tempfile.TemporaryDirectory(dir=work) as temp:
        with tarfile.open(fileobj=BytesIO(archive)) as obj:
            obj.extractall(temp, filter="data")
        staged = Path(temp)/SOURCE
        # Point only the history query in the producer's tests at the
        # audited chain of commits. The disposable files came from git archive.
        gitdir = subprocess.check_output(["git", "rev-parse", "--path-format=absolute",
                                          "--git-common-dir"], text=True, cwd=HERE).strip()
        # An isolated HEAD makes the test's literal 'HEAD' refer to 18D.
        git_env = os.environ.copy()
        stub = Path(temp)/"git"
        stub.mkdir()
        (stub/"HEAD").write_text(TRACK+"\n")
        (stub/"commondir").write_text(gitdir+"\n")
        git_env.update(GIT_DIR=str(stub), GIT_WORK_TREE=temp, ELAN_OFFLINE="1",
                       PYTHONDONTWRITEBYTECODE="1")
        proc = subprocess.run([sys.executable,"-m","pytest","-p","no:cacheprovider",
                               "-W","error","-v","test_track18d.py"], cwd=staged,
                              env=git_env, capture_output=True, text=True)
        (HERE/"producer_pytest.txt").write_text(proc.stdout+proc.stderr)
        lean = subprocess.run([LEAN, staged/"Track18D.lean"], cwd=staged, env=git_env,
                              capture_output=True,text=True,check=True)
        transcript = lean.stdout + lean.stderr
        list_axioms = re.findall(r"depends on axioms: \[([^\]]*)\]", transcript)
        old = ast.parse(archived("lean_checks.py").decode())
        mutations = next(ast.literal_eval(node.value) for node in old.body
                         if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name)
                         and t.id=="MUTATIONS" for t in node.targets))
        source = (staged/"Track18D.lean").read_text()
        mutated = {}
        for name, candidate, replacement in mutations:
            assert source.count(candidate) == 1
            m = subprocess.run([LEAN,"--stdin"],input=source.replace(candidate,replacement),
                               cwd=staged,env=git_env,capture_output=True,text=True)
            mutated[name] = m.returncode != 0 and "error" in (m.stdout+m.stderr).lower()
    manual = ast.parse(archived("build_handoff.py").decode())
    freeze = ast.parse(blob("811583e:"+SOURCE+"build_handoff.py").decode())
    def recommendation_node(tree):
        return next(node for node in tree.body if isinstance(node,ast.FunctionDef)
                    and node.name=="recommendation")
    assert ast.dump(recommendation_node(freeze)) == ast.dump(recommendation_node(manual))
    assignment = next(node for node in ast.walk(manual) if isinstance(node,ast.Assign) and
                      any(isinstance(t,ast.Subscript) and isinstance(t.slice,ast.Constant) and
                          t.slice.value=="recommendation" for t in node.targets))
    h = json.loads(archived("track18d_handoff.json"))
    return {"pytest_exit":proc.returncode,
            "pytest_summary":re.findall(r"(?m)^=+ .* in [\d.]+s .*?=+$",proc.stdout)[-1],
            "lean_theorems":len(re.findall(r"^theorem ",source,re.M)),
            "lean_warnings":transcript.lower().count("warning"),
            "lean_sorry":len(re.findall(r"\bsorry\b",source)),
            "lean_axioms_allowed":all(set(a.split(", ")) <= ALLOWED for a in list_axioms),
            "lean_mutations":mutated, "handoff_serialized_leaves":len(list(leaf_paths(h))),
            "declared_verdict_expression":ast.unparse(assignment.value),
            "recommendation_function_unchanged_from_811583e":True}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=HERE) as scratch:
        write_json(HERE/"producer_checks.json",official_checks(scratch))
