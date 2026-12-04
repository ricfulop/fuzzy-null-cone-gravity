"""Replay unchanged Track 21E checks from a disposable Git archive.

This checkout exposes only the audited folder. Inputs and source Git objects are
read-only. The optional size replay runs only one frozen independent stream.
"""
import argparse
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

HERE = Path(__file__).resolve().parent
TRACK = "exploratory/wave21_track21e_conditional_dark_stress_bridge"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FREEZE = "366e2db1e02376aaad0ffcec3e2d5c3bc359c03d"
RESULT = "018489d9c82b6f265294919d7ab10dd60c76183e"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
CACHE = SCRATCH / "wave21-track21e-cache"
THREADS = {
    "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
    "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1", "VECLIB_MAXIMUM_THREADS": "1",
}


def git(repo, *args, **kwargs):
    return subprocess.run(["git", "-C", str(repo), *args], **kwargs)


def verify_ancestry(repo):
    for commit, parent in ((FREEZE, BASE), (RESULT, FREEZE)):
        assert git(repo, "rev-parse", f"{commit}^", check=True,
                   capture_output=True, text=True).stdout.strip() == parent
        for excluded in QUARANTINE:
            assert git(repo, "merge-base", "--is-ancestor", excluded, commit).returncode == 1


@contextmanager
def archived_track(repo, cache=CACHE):
    verify_ancestry(repo)
    objects = git(repo, "rev-parse", "--path-format=absolute", "--git-path", "objects",
                  check=True, capture_output=True, text=True).stdout.strip()
    with tempfile.TemporaryDirectory(dir=HERE) as name:
        root = Path(name)
        git(root, "init", "-q", check=True)
        env = dict(os.environ, **THREADS, GIT_ALTERNATE_OBJECT_DIRECTORIES=objects,
                   W21E_CACHE=str(cache), PYTEST_DISABLE_PLUGIN_AUTOLOAD="1")
        git(root, "update-ref", "HEAD", RESULT, check=True, env=env)
        data = git(repo, "archive", RESULT, "--", TRACK, check=True, capture_output=True).stdout
        with tarfile.open(fileobj=io.BytesIO(data)) as archive:
            archive.extractall(root, filter="data")
        yield root / TRACK, env


def leaf_paths(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from leaf_paths(child, path + (key,))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from leaf_paths(child, path + (index,))
    else:
        yield path


def mutate_leaf(value, path):
    parent = value
    for key in path[:-1]:
        parent = parent[key]
    original = parent[path[-1]]
    if isinstance(original, bool):
        new = not original
    elif isinstance(original, (int, float)):
        new = original + 1
    elif isinstance(original, str):
        new = original + " [mutated]"
    else:
        new = "mutated"
    parent[path[-1]] = new


def archived_mutation_check():
    """Run the three archived tests that consume handoff_21e.json on every leaf."""
    import test_21e as archived

    tests = (archived.test_handoff_consistency, archived.test_label_conditional_everywhere,
             archived.test_dr3_not_unblinded)
    for test in tests:
        test()
    load = archived.strict_load
    keys = list(leaf_paths(load("handoff_21e.json")))
    escaped = []
    for path in keys:
        def patched(name):
            value = load(name)
            if name == "handoff_21e.json":
                mutate_leaf(value, path)
            return value

        archived.strict_load = patched
        try:
            for test in tests:
                test()
        except AssertionError:
            pass
        else:
            escaped.append("/".join(map(str, path)))
        finally:
            archived.strict_load = load
    return {"leaves_tested": len(keys), "escaped": escaped}


def replay_size():
    """Use the original kernel and independent seed for one decision cell."""
    import numpy as np
    import power21e as original

    if os.getloadavg()[0] > 24:
        raise RuntimeError("1-minute load above 24. Retry the sample after it falls.")
    e = original.E
    key = ("C4", "Union3")
    idx = original.CELLS.index(key)
    cell = e.Cell(*key, f=original.CENTRAL_F)
    pts = dict(e.NULLS)
    pts["constrained_own"] = original.own_constrained(*key)
    pts.update(original.truths())
    rts = {name: cell.truth(parameters) for name, parameters in pts.items()}
    cell.reduced(list(rts.values()))
    cache = e.CACHE / "cells" / "cal_C4_Union3.npz"
    with np.load(cache, allow_pickle=False) as calibration:
        n_cal = int(calibration["n"])
        rank = (9 * (n_cal + 1)) // 400_000
        thresholds = [calibration[name][rank - 1] for name in ("top_q", "top_ql")]
    n_size = original.N_SIZE
    qs, qls, _ = original.run_u(cell, cell.u_kernel(rts["Lambda_corner"]), n_size,
                               original.seq("size", idx))
    reject_q, reject_lambda = qs > thresholds[0], qls > thresholds[1]
    observed = {
        "cell": "|".join(key), "draws": n_size, "seed": original.SEEDS["size"],
        "spawn_index": idx, "q_count": int(reject_q.sum()), "lambda_count": int(reject_lambda.sum()),
        "both_count": int((reject_q & reject_lambda).sum()),
    }
    records = e.load("cells_results.json")["cells"][observed["cell"]]["size_corner"]
    for stat, count in (("Q", "q_count"), ("Q_Lambda", "lambda_count"), ("both", "both_count")):
        assert observed[count] == records[stat]["K8"]["k"], (stat, observed, records[stat]["K8"])
    return observed


def replay_lean():
    import lean_check as original

    version = subprocess.check_output([original.LEAN, "--version"], text=True)
    assert "version 4.36.0" in version
    results = [original.check_file(name) for name in original.FILES]
    for row in results:
        assert row["exit_code"] == row["warnings"] == row["errors"] == 0, row
        assert row["axioms_ok"] and row["printed_axioms_for"] == row["n_public_theorems"], row
        assert not row["sorry"] and not row["native_decide"] and row["imports"] == ["Init"], row
    mutations = original.check_mutations()
    assert len(mutations) == 10 and all(row["live"] for row in mutations)
    witnesses = """
open Prereg21E
example : adjudicate true true true true true true = .killBridge := rfl
example : adjudicate true true false false true true = .killLambdaOnly := rfl
example : adjudicate true true false false false false = .notRejected := rfl
example : adjudicate true true true false false false = .hold := rfl
example : adjudicate false true true true true true = .dormant := rfl
"""
    freeze = Path("Prereg21E.lean").read_text()
    code, output = original.run(freeze + witnesses)
    assert code == 0 and "warning:" not in output
    axioms = sorted({a for row in results for ax in row["axioms"].values() for a in ax})
    return {"version": "4.36.0", "theorems": {r["file"]: r["n_theorems"] for r in results},
            "warnings": 0, "sorry": 0, "axioms": axioms, "native_decide": False,
            "live_mutations": len(mutations), "outcome_witnesses": 5}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("check", choices=("pytest", "mutations", "lean", "size"))
    args = parser.parse_args()
    with archived_track(args.repo, args.cache) as (source, env):
        command = [sys.executable, "-B"]
        if args.check == "pytest":
            command += ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_21e.py"]
        else:
            funcs = {"mutations": "archived_mutation_check", "lean": "replay_lean", "size": "replay_size"}
            command += ["-c", f"import sys; sys.path.insert(0, {str(HERE)!r}); "
                        f"from verify_archive import *; print(json.dumps({funcs[args.check]}(), allow_nan=False))"]
        timeout = 480 if args.check == "size" else 90
        subprocess.run(command, cwd=source, env=env, check=True, timeout=timeout)


if __name__ == "__main__":
    main()
