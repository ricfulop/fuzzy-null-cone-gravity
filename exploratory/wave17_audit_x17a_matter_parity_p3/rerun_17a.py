"""Re-run Track 17A's own test suite from a clean checkout and probe it with JSON mutations.

Usage: python3 rerun_17a.py <clean checkout root at 25897e0>
The checkout is a throwaway local clone (git clone --shared) detached at the
audited commit; nothing from it is imported here.  Its pytest is launched as a
subprocess with the thread caps.  Each mutation edits one JSON entry in the
checkout, re-runs the suite, records whether it failed, and restores the exact
original bytes.  Writes rerun_17a.json in this folder.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMMIT = "25897e0b2ca6445727f8b26c80a321ac2c5ed3f4"
FOLDER = "exploratory/wave17_track17a_matter_parity_p3"
ENV = dict(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
MUTATIONS = (  # (file, json path, new value)
    ("p3_geometry_handoff.json", ("obstruction", "c2_pairing"), "3"),
    ("p3_geometry_handoff.json", ("ambient", "coefficients", "9", 0, 4), -30),
    ("p3_geometry_handoff.json", ("ambient", "coefficients", "10", 0, 4), 47),
    ("p3_geometry_handoff.json", ("flux", "x_squared"), "208"),
)


def run_suite(folder):
    env = {**os.environ, **ENV}
    proc = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error",
                           "-q"], cwd=folder, env=env, capture_output=True, text=True)
    tail = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail)}
    return proc.returncode, tail, counts


def main(root):
    root = Path(root).resolve()
    folder = root / FOLDER
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    assert head == COMMIT, head
    status = subprocess.check_output(["git", "status", "--porcelain"], cwd=root, text=True)
    assert status == "", status
    rc, tail, counts = run_suite(folder)
    result = {"commit": head, "baseline": {"returncode": rc, "summary": tail, "counts": counts},
              "mutations": []}
    for name, path, value in MUTATIONS:
        f = folder / name
        original = f.read_bytes()
        data = json.loads(original)
        node = data
        for k in path[:-1]:
            node = node[k]
        old = node[path[-1]]
        node[path[-1]] = value
        f.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        try:
            mrc, mtail, mcounts = run_suite(folder)
        finally:
            f.write_bytes(original)
        assert hashlib.sha256(f.read_bytes()).hexdigest() == hashlib.sha256(original).hexdigest()
        result["mutations"].append({"file": name, "path": [str(p) for p in path], "old": old,
                                    "new": value, "returncode": mrc, "summary": mtail,
                                    "caught": mrc != 0 and (mcounts.get("failed", 0) + mcounts.get("error", 0)
                                                              + mcounts.get("errors", 0)) > 0})
    status = subprocess.check_output(["git", "status", "--porcelain"], cwd=root, text=True)
    result["checkout_clean_after"] = status == ""
    (HERE / "rerun_17a.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
