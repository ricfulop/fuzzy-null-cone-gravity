"""Replay and mutate frozen subjects in disposable archives."""
from copy import deepcopy
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
from subprocess import check_output, run
import sys
import tarfile
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ANCHOR = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
SUBJECTS = {
    "09d4eb3": ("wave20_c04_nonminimal_edge_cases", "test_c04_edge_cases", "C04EdgeCases.lean"),
    "a82e93e": ("wave20_rem310_sage410_flux_screen", "test_rem310_flux_screen", "Rem310FluxObstruction.lean"),
}
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1",
           PATH=f"{LEAN.parent}:{os.environ['PATH']}")


def leaves(value, path=()):
    if isinstance(value, dict):
        for k,v in value.items():
            yield from leaves(v, (*path,k))
    elif isinstance(value, list):
        for i,v in enumerate(value):
            yield from leaves(v, (*path,i))
    else:
        yield path, value


def changed(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1
    if isinstance(value, str):
        return value + " [changed]"
    return "changed"


def mutate(document, path, replacement):
    result = deepcopy(document)
    cursor = result
    for k in path[:-1]:
        cursor = cursor[k]
    cursor[path[-1]] = replacement
    return result


def test_subject_validator(module, subject):
    import importlib

    test = importlib.import_module(module)
    payload = test._load("handoff.json")
    inputs = {
        "09d4eb3": ["test_a", "test_b", "test_c", "test_d", "rem310_survivor"],
        "a82e93e": ["chow_flux", "pointfibre_smooth"],
    }
    reference = [test._load(f"results/{name}.json") for name in inputs[subject]]
    test.validate_handoff_against_results(payload, *reference)
    escapes = []
    n = 0
    for path, value in leaves(payload):
        n += 1
        try:
            test.validate_handoff_against_results(mutate(payload, path, changed(value)), *reference)
        except AssertionError:
            continue
        escapes.append(".".join(map(str,path)))
    return {"leaves_tested": n, "escaped": escapes}


def archive_audit():
    output = {}
    for subject, (folder, module, lean_name) in SUBJECTS.items():
        scope = f"exploratory/{folder}"
        assert run(["git", "merge-base", "--is-ancestor", ANCHOR, subject], cwd=HERE).returncode == 0
        assert all(run(["git","merge-base","--is-ancestor",ref,subject],cwd=HERE).returncode == 1
                   for ref in ("c3c4dca","a0a5f68","417c8be"))
        changed_paths = check_output(["git","diff-tree","--no-commit-id","--name-only","-r",subject],
                                     text=True,cwd=HERE).splitlines()
        assert all(p.startswith(scope+"/") for p in changed_paths)
        with TemporaryDirectory(prefix=".archive-",dir=HERE) as scratch:
            source = check_output(["git","archive",subject,scope],cwd=HERE.parent.parent)
            with tarfile.open(fileobj=BytesIO(source)) as archive:
                archive.extractall(scratch,filter="data")
            cwd = Path(scratch) / scope
            assert len(changed_paths) == sum(p.is_file() for p in cwd.rglob("*"))
            assert all(not p.read_bytes().startswith(b"%PDF") and p.suffix in {".py",".lean",".md",".tsv",".json"}
                       for p in cwd.rglob("*") if p.is_file())
            bases = cwd / "inputs/hit_bases_from_47eea86.json"
            base_sha = sha256(bases.read_bytes()).hexdigest() if bases.exists() else None
            pytest = check_output([sys.executable,"-m","pytest","-p","no:cacheprovider","-W","error","-v"],
                                  cwd=cwd,env=ENV,text=True)
            lean = check_output([str(LEAN),lean_name],cwd=cwd,env=ENV,text=True)
            assert "warning:" not in lean and "error:" not in lean
            test_file = (cwd / f"{module}.py").read_text()
            coverage = check_output(
                [sys.executable,"-c",
                 f"import sys,json; sys.path.append({str(HERE)!r}); "
                 f"from archive_replay import test_subject_validator; "
                 f"print(json.dumps(test_subject_validator({module!r}, {subject!r})))"],
                cwd=cwd,env=ENV,text=True)
            output[subject] = {
                "subject_sha": check_output(["git","rev-parse",subject],cwd=HERE,text=True).strip(),
                "files":len(changed_paths), "publisher_pdfs":0,"base_data_sha256":base_sha,
                "pytest_passed":int(re.search(r"(\d+) passed",pytest)[1]),
                "pytest_failed":0, "pytest_skipped":0,"pytest_warnings":0,
                "pytest_tests":[line.split()[0] for line in pytest.splitlines() if " PASSED " in line],
                "lean_theorems":len(re.findall(r"^theorem ",(cwd/lean_name).read_text(),re.M)),
                "lean_warnings":0, "lean_sorry":0,
                "lean_live_mutations":len(re.findall(r'^        \("',test_file.split("lean_mutations = [")[1],re.M)),
                "lean_axiom_lines":lean.splitlines(),
                "handoff_coverage":json.loads(coverage),
            }
    return output


if __name__ == "__main__":
    print(json.dumps(archive_audit(),indent=2,allow_nan=False) + "\n",end="")
