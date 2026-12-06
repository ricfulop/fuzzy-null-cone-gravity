"""X-A4b-M1 P0: provenance and isolated replay of the target (gate probe P0).

Extracts commit 1d3ac89's A4b folder into a fresh temporary directory with git archive, checks the
two SHA-256 pins and ancestry, runs the target's own pytest and M1 script there (the only place
target code is executed), and compares the regenerated m1_results.json byte for byte.
"""
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, HERE)
import strict_json  # noqa: E402
REPO = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                      check=True).stdout.strip()
LANE = "exploratory/wave25_A4b_sm_matching_enclosure"


def gate():
    return strict_json.load_path(HERE, "design_gate.json")


def git(*a, check=True):
    return subprocess.run(["git", *a], cwd=REPO, capture_output=True, check=check)


def run():
    g = gate()
    commit = g["target"]["commit"]
    out = {"commit": commit}
    out["ancestry"] = {c: git("merge-base", "--is-ancestor", c, commit, check=False).returncode == 0
                       for c in ("70cee3f", "c3c4dca", "a0a5f68", "417c8be")}
    tar = git("archive", commit, LANE).stdout
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(fileobj=io.BytesIO(tar)) as tf:
            tf.extractall(tmp, filter="data")
        d = os.path.join(tmp, LANE)
        pins = {}
        for rel, want in g["target"]["files"].items():
            with open(os.path.join(tmp, rel), "rb") as fh:
                pins[os.path.basename(rel)] = hashlib.sha256(fh.read()).hexdigest() == want
        out["sha256_pins_match"] = pins
        with open(os.path.join(d, "results", "m1_results.json"), "rb") as fh:
            committed = fh.read()
        env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "2"}
        t = subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q",
                            "test_wave25_a4b.py", "test_gate.py"], cwd=d, capture_output=True, text=True, env=env)
        out["target_pytest_summary"] = t.stdout.strip().splitlines()[-1].split(" in ")[0]
        out["target_pytest_ok"] = t.returncode == 0
        r = subprocess.run([sys.executable, "-B", "m1_w_and_dh_derivation.py"], cwd=d, capture_output=True, env=env)
        with open(os.path.join(d, "results", "m1_results.json"), "rb") as fh:
            regen = fh.read()
        out["m1_script_exit"] = r.returncode
        out["m1_regenerated_byte_identical"] = regen == committed
    out["grade"] = ("VERIFIED_PASS" if out["ancestry"] == {"70cee3f": True, "c3c4dca": False, "a0a5f68": False,
                                                            "417c8be": False}
                    and all(pins.values()) and out["target_pytest_ok"] and out["m1_script_exit"] == 0
                    and out["m1_regenerated_byte_identical"] else "MAJOR_DEFECT")
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
