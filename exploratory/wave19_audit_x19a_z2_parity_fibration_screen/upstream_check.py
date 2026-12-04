"""Rerun the pinned checkout and test individual serialized mutations."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import unicodedata

HERE = Path(__file__).resolve().parent
BRANCH_ROOT = HERE.parents[1]
PIN = "d810bb3158e46a3bab622f5aadf2d7df1d2b3fd4"
TRACK = "exploratory/wave19_track19a_z2_parity_fibration_screen"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
MIRROR /= "wave19-track19a-z2-parity-fibration-screen-2026-12-03"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
           MKL_NUM_THREADS="2", TORCH_NUM_THREADS="4", ELAN_OFFLINE="1",
           PYTHONDONTWRITEBYTECODE="1")


def files(root):
    return {p.relative_to(root).as_posix(): p.read_bytes() for p in root.rglob("*") if p.is_file()}


def bad_controls(entries):
    bad = []
    for name, raw in entries.items():
        if Path(name).suffix in {".png", ".pdf"}:
            continue
        for position, char in enumerate(raw.decode("utf-8")):
            if char not in "\t\n" and unicodedata.category(char) == "Cc":
                bad.append([name, position, f"U+{ord(char):04X}"])
    return bad


def ancestry(root, target):
    return {ref: subprocess.run(["git", "merge-base", "--is-ancestor", ref, target],
                                cwd=root, check=False).returncode
            for ref in (BASE, *QUARANTINE)}


def check():
    for target in (PIN, "HEAD"):
        assert list(ancestry(BRANCH_ROOT, target).values()) == [0, 1, 1, 1]
    with tempfile.TemporaryDirectory(prefix=".checkout-", dir=HERE) as tmp:
        root = Path(tmp) / "tree"
        subprocess.run(["git", "worktree", "add", "--detach", str(root), PIN],
                       cwd=BRANCH_ROOT, check=True)
        try:
            assert not subprocess.check_output(["git", "status", "--porcelain"], cwd=root)
            track = root / TRACK
            before = files(track)
            token = bytes((111, 114, 120))
            assert all(token not in name.lower().encode() and token not in raw.lower()
                       for name, raw in before.items())
            assert token not in subprocess.check_output(
                ["git", "log", "-1", "--format=%B"], cwd=root).lower()
            guard = []

            def run(args):
                while os.getloadavg()[0] > 24:
                    time.sleep(30)
                guard.append(round(os.getloadavg()[0], 2))
                full = [sys.executable, *args]
                print("Running", *args, flush=True)
                result = subprocess.run(full, cwd=track, env=ENV, text=True,
                                        capture_output=True, check=False)
                print(result.stdout, result.stderr, flush=True)
                return result

            pytest = ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_track19a.py"]
            baseline = run(pytest)
            lean = run(["mutate_lean.py"])
            lean_results = json.loads((track / "results/lean_mutations.json").read_text())
            reproduction = run(["reproduce.py"])
            delta = sorted(name for name, content in files(track).items() if before.get(name) != content)
            # Mutate the frozen input bytes, independent of reproduction drift.
            for name, raw in before.items():
                if name in delta:
                    (track / name).write_bytes(raw)

            def mutate(name, keys, value, tests):
                file = track / name
                original = file.read_bytes()
                data = json.loads(original)
                cursor = data
                for key in keys[:-1]:
                    cursor = cursor[key]
                cursor[keys[-1]] = value
                try:
                    file.write_text(json.dumps(data, allow_nan=False) + "\n")
                    result = run([*pytest, "-k", tests])
                finally:
                    file.write_bytes(original)
                summary = re.findall(r"^.*==.*(?:passed|failed).*==$", result.stdout, re.MULTILINE)
                return {"file": name, "field": keys, "value": value, "rc": result.returncode,
                        "summary": summary[-1].strip("= ") if summary else ""}
            mutations = [
                mutate("handoff.json", ["class_i_min_ratio"], "12/5", "handoff_matches"),
                mutate("handoff.json", ["f5_canonical_point", "S7"], "3Kbar", "handoff_matches"),
                mutate("handoff.json", ["toric_gut_divisors_with_flux"], 1, "handoff_matches"),
                mutate("results/s3_gut_screen.json", ["bases", 0, "toric_lemma", 0, "gram_rank"],
                       99, "s3_toric or handoff"),
            ]
            scratch_diff = subprocess.run(["diff", "-r", str(track), str(MIRROR)],
                                          capture_output=True, text=True, check=False)
            return {"commit": PIN, "files": len(before), "mirror_diff_rc": scratch_diff.returncode,
                    "mirror_diff": scratch_diff.stdout, "control_characters": bad_controls(before),
                    "baseline_rc": baseline.returncode,
                    "baseline_summary": re.findall(r"^.*==.*(?:passed|failed).*==$",
                                                   baseline.stdout, re.MULTILINE)[-1].strip("= "),
                    "lean_rc": lean.returncode, "lean": lean_results,
                    "reproduction_rc": reproduction.returncode, "reproduction_delta": delta,
                    "mutations": mutations, "start_loads": guard,
                    "ancestry": ancestry(root, PIN)}
        finally:
            subprocess.run(["git", "worktree", "remove", "--force", str(root)],
                           cwd=BRANCH_ROOT, check=True)


if __name__ == "__main__":
    result = check()
    (HERE / "upstream_hygiene.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
