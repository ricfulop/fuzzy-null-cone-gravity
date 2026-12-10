"""Replay the target from its pinned tree in an isolated directory."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PIN = json.loads((HERE / "design_gate.json").read_text())["baseline"]
TARGET = Path("exploratory/wave51_unified_desert_cosmo_r5")
MIRROR = Path("artifacts/wave51-unified-desert-cosmo-r5-2026-12-10")
AMD = Path("exploratory/wave43_w26_1r2_uv_gate_patch")
RESULTS = HERE / "results"


def run(command, cwd, check=True):
    # Target error reporting visits sets of failing rows. Pin the child hash
    # seed to make the first reported row reproducible without changing the target.
    env = os.environ | {"PYTHONHASHSEED": "0", "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS": "1",
                        "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
    return subprocess.run(command, cwd=cwd, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, check=check)


def extract(repo, root, *paths):
    with subprocess.Popen(["git", "archive", PIN, *map(str, paths)],
                          cwd=repo, stdout=subprocess.PIPE) as source:
        subprocess.run(["tar", "-xf", "-", "-C", str(root)], stdin=source.stdout, check=True)
        if source.wait() != 0:
            raise RuntimeError("Pinned source archive failed")


def read(path):
    return json.loads(path.read_text())


def write(path, obj):
    path.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n")


def run_replay(repo):
    with TemporaryDirectory(prefix="w51-r5-replay-") as directory:
        root = Path(directory)
        extract(repo, root, TARGET, MIRROR, AMD)
        lane = root / TARGET
        pytest = run([sys.executable, "-B", "-m", "pytest", "-v", "-W", "error",
                      "-p", "no:cacheprovider"], lane, False)
        repro = run([sys.executable, "-B", "reproduce.py", "--check"], lane, False)
        if pytest.returncode or repro.returncode:
            raise RuntimeError(pytest.stdout[-4000:] + repro.stdout[-4000:])
        lean = read(lane / "results/lean_audit.json")
        legacy = re.findall(r"test_([te]\d{1,2})_[^ ]+ PASSED", pytest.stdout)
        task0 = ("design_gate.json", "verdict.py", "tests/test_gate.py")
        original = "e4e403000f8878b0ef53674be83e5eabec42e2ce"
        for file in task0:
            contents = subprocess.check_output(["git", "show", f"{original}:{TARGET / file}"], cwd=repo)
            if contents != (lane / file).read_bytes():
                raise ValueError(f"Target Task-0 mismatch for {file}")
        diff = run(["diff", "-rq", str(lane), str(root / MIRROR)], root)
        return {
            "baseline": PIN,
            "pytest_passed": int(re.search(r"(\d+) passed", pytest.stdout)[1]),
            "legacy_test_labels": [label.upper() for label in legacy],
            "reproduce_exit": repro.returncode,
            "lean_theorems": lean["theorems"],
            "lean_mutations_killed": lean["mutations_killed"],
            "mirror_diff_exit": diff.returncode,
            "target_task0": original,
            "target_reducer_sha256": hashlib.sha256((lane / "verdict.py").read_bytes()).hexdigest(),
        }


if __name__ == "__main__":
    write(RESULTS / "probe_a.json", run_replay(HERE.parents[1]))
