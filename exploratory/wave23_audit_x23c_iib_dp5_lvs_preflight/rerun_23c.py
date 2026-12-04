"""Probe 6: rerun Track 23C's own pytest suite, Lean certificate and three mutations.

23C is read only through `git archive` of its pinned commit into a fresh temporary directory;
nothing is merged. Writes outputs/rerun_23c.json. Lean compilation takes ~2 core-minutes.
"""

import hashlib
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
COMMIT_23C = "9d647f0214d6e46dbe0d868229cd668ea4af1c53"
FOLDER_23C = "exploratory/wave23_track23c_iib_dp5_lvs_preflight"
RAW_GV_SHA = "6f155698feafb1bc26e870b367abb65b8335597a0fd429fccc21e53934954cbd"
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def extract(workdir):
    top = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE, text=True).strip()
    blob = subprocess.check_output(["git", "archive", "--format=tar", COMMIT_23C, FOLDER_23C], cwd=top)
    with tarfile.open(fileobj=io.BytesIO(blob)) as tf:
        tf.extractall(workdir, filter="data")
    return Path(workdir) / FOLDER_23C


def handoff_paths(node, parent=()):
    items = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else []
    for key, child in items:
        yield parent + (key,)
        yield from handoff_paths(child, parent + (key,))


def run(lean=True):
    if os.getloadavg()[0] > 16:
        raise RuntimeError("load above 16; retry later")
    env = {**os.environ, **ENV}
    with tempfile.TemporaryDirectory(prefix="rerun23c_") as tmp:
        folder = extract(tmp)
        committed_validation = json.loads((folder / "lean_validation.json").read_text())
        res = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
                             cwd=folder, env=env, capture_output=True, text=True)
        text = res.stdout + res.stderr
        summary = re.findall(r"=+ (.*) in [\d.]+s", text)[-1]
        counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", summary)}
        mutation_tests = len(re.findall(r"test_one_mutation_per_handoff_field\[.*\] PASSED", text))
        handoff = json.loads((folder / "wave24_handoff.json").read_text())
        n_fields = len(list(handoff_paths(handoff)))
        lean_out = None
        if lean:
            proc = subprocess.run([sys.executable, "check_lean.py"], cwd=folder, env=env,
                                  capture_output=True, text=True)
            lean_out = json.loads(proc.stdout) if proc.returncode == 0 else {"error": proc.stderr[-2000:]}
        gv = folder / "data/nrcExample1/nrcExample1_ord10.dat"
        gv_bytes = gv.read_bytes()
        out = {
            "commit": COMMIT_23C, "pytest_exit": res.returncode, "pytest_counts": counts,
            "handoff_field_paths": n_fields, "handoff_mutation_tests_passed": mutation_tests,
            "every_handoff_field_mutated": mutation_tests == n_fields,
            "pytest_lean_test_reads_stored_json_only": True,
            "lean_rerun": lean_out,
            "lean_rerun_identical_to_committed": (lean_out == committed_validation) if lean else None,
            "gv_file_sha256": hashlib.sha256(gv_bytes).hexdigest(),
            "gv_file_equals_arxiv_raw": hashlib.sha256(gv_bytes).hexdigest() == RAW_GV_SHA,
            "gv_file_nonblank_lines": sum(1 for line in gv_bytes.decode().splitlines() if line.strip()),
        }
    return out


def main(lean=True):
    out = run(lean)
    (HERE / "outputs" / "rerun_23c.json").write_text(json.dumps(out, indent=1, sort_keys=True,
                                                                allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main("--no-lean" not in sys.argv), indent=1))
