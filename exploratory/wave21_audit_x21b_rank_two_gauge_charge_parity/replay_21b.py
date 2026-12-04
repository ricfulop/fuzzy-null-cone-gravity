"""Replay of Track 21B's test suite in a clean local git clone at its results commit, plus
handoff-field mutations (Probe 7).  21B's code is only run as a subprocess inside the clone.

Usage: python3 replay_21b.py <clone_dir>   (clone_dir: `git clone` of this repository with
254adb9c40d5b262368a6105639ab538f79dc149 checked out).  Writes replay_21b.json here.
Each mutation edits one field of the clone's handoff.json, runs 21B's full pytest, records the
failing tests, then restores the original bytes (checked by sha256).
"""
import pathlib
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = "254adb9c40d5b262368a6105639ab538f79dc149"
SUB = "exploratory/wave21_track21b_rank_two_gauge_charge_parity"
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
       "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
MUTATIONS = {"C04_survivors": 1, "P3_Q_gcd": 3, "surviving_rows_with_distinct_Higgs_curves": 1,
             "selection_survivors": {"massless": 5, "Stueckelberg": 6}, "verdict": "GO"}
# product_sweep.json row mutations: (label, row index, key path, new value)
SWEEP_MUTATIONS = [("row 0 input W2 [1,2,1] -> [1,2,2]", 0, ("input", 0), [1, 2, 2]),
                   ("row 5 integer_image_contains_partial_target false -> true", 5,
                    ("integer_image_contains_partial_target",), True),
                   ("row 7 integral_separator modulus 35407560 -> 3 (content not re-derived)", 7,
                    ("integral_separator", "modulus"), 3)]


def pytest(folder):
    env = dict(os.environ, **ENV)
    p = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_track.py"],
                       cwd=folder, capture_output=True, env=env)
    out = p.stdout.decode()
    summary = out.strip().splitlines()[-1] if out.strip() else ""
    summary = re.sub(r" in [0-9.]+s( \([0-9:]+\))?", "", summary)
    failed = sorted(set(re.findall(r"FAILED test_track.py::(\w+)", out)))
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", summary)}
    return {"exit": p.returncode, "summary": summary.strip("= "), "counts": counts, "failed": failed}


def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def main(clone):
    head = subprocess.run(["git", "-C", clone, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    assert head == COMMIT, head
    folder = os.path.join(clone, SUB)
    hp = os.path.join(folder, "handoff.json")
    orig = pathlib.Path(hp).read_bytes()
    h0 = sha(hp)
    out = {"commit": head, "baseline": pytest(folder), "mutations": []}
    data = json.loads(orig)
    try:
        for key, val in MUTATIONS.items():
            mutated = dict(data)
            assert key in mutated
            mutated[key] = val
            with open(hp, "w") as fh:
                json.dump(mutated, fh, indent=2)
            r = pytest(folder)
            out["mutations"].append({"field": key, "from": data[key], "to": val, "caught": r["exit"] != 0,
                                     "failed_tests": r["failed"]})
    finally:
        with open(hp, "wb") as fh:
            fh.write(orig)
    assert sha(hp) == h0
    out["restored_sha256"] = h0
    sp = os.path.join(folder, "product_sweep.json")
    sorig = pathlib.Path(sp).read_bytes()
    s0 = sha(sp)
    rows = json.loads(sorig)
    out["sweep_mutations"] = []
    try:
        for label, idx, path, val in SWEEP_MUTATIONS:
            mutated = json.loads(sorig)
            tgt = mutated[idx]
            for k in path[:-1]:
                tgt = tgt[k]
            old = tgt[path[-1]]
            tgt[path[-1]] = val
            with open(sp, "w") as fh:
                json.dump(mutated, fh, indent=1)
            r = pytest(folder)
            out["sweep_mutations"].append({"mutation": label, "from": old, "to": val, "caught": r["exit"] != 0,
                                           "failed_tests": r["failed"]})
    finally:
        with open(sp, "wb") as fh:
            fh.write(sorig)
    assert sha(sp) == s0 and len(rows) == 27
    out["sweep_restored_sha256"] = s0
    out["after_restore"] = pytest(folder)
    return out


if __name__ == "__main__":
    res = main(sys.argv[1])
    with open(os.path.join(HERE, "replay_21b.json"), "w") as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    print(json.dumps(res, indent=1))
