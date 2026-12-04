"""Audit X18A probe 5: clean replay of Track 18A at its commit.

    python3 rerun_x18a.py <empty scratch dir>

Clones the repository (shared objects) into the scratch dir, detaches at the audited
commit, checks ancestry and quarantine, compares the 18A mirror byte-for-byte with
`diff -r`, scans for control characters and the banned token, runs 18A's pytest and
`reproduce.py --check`, replays its Lean file with three audit mutations via
`lean --stdin`, and mutates three committed JSON entries (x.T12, the flux square,
chi), confirming the tests fail and that the bytes are restored exactly.
Writes rerun_x18a.json next to this file.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDITED = "47eea863d50ee55289a53c71a212776c29d65aab"
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
SUB = "exploratory/wave18_track18a_matter_parity_sage410"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave18-track18a-matter-parity-sage410-2026-12-03")
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ENV = os.environ | {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                    "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
BANNED = "".join(map(chr, (111, 114, 120)))
MUTATIONS = (  # (file, exact text, replacement, what)
    ("probes.json", '"shift": "-75973/96456"', '"shift": "-75972/96456"', "x.T12 shifted pairing"),
    ("intersection_410_4_6.json", '"G_squared": "654253/64304"', '"G_squared": "654254/64304"', "flux square"),
    ("intersection_410_4_6.json", '"chi": 840', '"chi": 841', "Euler number"),
)
LEAN_MUTATIONS = (
    ("(1050333 : Int) ≠ 0", "(1050333 : Int) = 0"),
    ("578736 ≤ n := by", "578737 ≤ n := by"),
    ("35*128608 - 654253 = 3847027", "35*128608 - 654253 = 3847026"),
)


def sh(cmd, cwd=None, check=True):
    return subprocess.run(cmd, cwd=cwd, env=ENV, capture_output=True, text=True, check=check)


def wait_load():
    while os.getloadavg()[0] > 24:
        time.sleep(30)


def pytest_counts(text):
    tail = text.strip().splitlines()[-1] if text.strip() else ""
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail)}
    failed = sorted(set(re.findall(r"^FAILED \S+::(\w+)", text, re.M)))
    return counts, failed


def main(scratch):
    scratch = Path(scratch)
    out = {"audited_commit": AUDITED}
    repo = sh(["git", "rev-parse", "--show-toplevel"], cwd=HERE).stdout.strip()
    clone = scratch / "clone"
    if not clone.exists():
        sh(["git", "clone", "--shared", "--no-checkout", "--quiet", repo, str(clone)])
    sh(["git", "checkout", "--quiet", "--detach", AUDITED], cwd=clone)
    out["head"] = sh(["git", "rev-parse", "HEAD"], cwd=clone).stdout.strip()
    out["main_is_ancestor"] = sh(["git", "merge-base", "--is-ancestor", MAIN, "HEAD"], cwd=clone,
                                 check=False).returncode == 0
    out["quarantined_not_ancestors"] = all(
        sh(["git", "merge-base", "--is-ancestor", q, "HEAD"], cwd=clone, check=False).returncode == 1
        for q in QUARANTINE)
    out["commits_main_to_audited"] = sh(["git", "rev-list", "--count", f"{MAIN}..HEAD"], cwd=clone).stdout.strip()
    changed = sh(["git", "diff", "--name-only", MAIN, "HEAD"], cwd=clone).stdout.split()
    out["files_changed_outside_18A_folder"] = [p for p in changed if not p.startswith(SUB + "/")]
    msg = sh(["git", "log", "--format=%B", f"{MAIN}..HEAD"], cwd=clone).stdout
    out["banned_token_in_commit_messages"] = BANNED in msg.casefold()
    folder = clone / SUB
    d = subprocess.run(["diff", "-r", str(folder), str(MIRROR)], capture_output=True, text=True)
    out["mirror_diff_r_returncode"] = d.returncode
    out["mirror_diff_r_output"] = d.stdout[:2000]
    ctrl, banned = [], []
    for p in sorted(folder.rglob("*")):
        if not p.is_file():
            continue
        raw = p.read_bytes()
        if BANNED in p.name.casefold() or BANNED.encode() in raw.lower():
            banned.append(p.name)
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            continue
        if any((ord(ch) < 32 and ch not in "\n\t") or ord(ch) == 127 for ch in text):
            ctrl.append(p.name)
    out["files_with_control_characters"] = ctrl
    out["files_with_banned_token"] = banned
    # pytest and reproduce --check on the pristine clone
    wait_load()
    t0 = time.time()
    r = sh([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"], cwd=folder, check=False)
    out["pytest"] = {"returncode": r.returncode, "counts": pytest_counts(r.stdout)[0],
                     "seconds": round(time.time() - t0, 1),
                     "tests": re.findall(r"::(\w+(?:\[[^\]]*\])?) PASSED", r.stdout)}
    wait_load()
    r = sh([sys.executable, "reproduce.py", "--check"], cwd=folder, check=False)
    out["reproduce_check"] = {"returncode": r.returncode, "counts": pytest_counts(r.stdout)[0]}
    # Lean: own replay of Arithmetic.lean with three audit mutations
    code = (folder / "Arithmetic.lean").read_text()
    stripped = re.sub(r"--.*|/-.*?-/", "", code, flags=re.S)
    lr = subprocess.run([str(LEAN), "--stdin"], input=code, cwd=folder, env=ENV, capture_output=True, text=True)
    axioms = set()
    for group in re.findall(r"depends on axioms: \[(.*?)\]", lr.stdout):
        axioms.update(group.split(", "))
    lean = {"returncode": lr.returncode, "theorems": re.findall(r"^theorem (\w+)", code, re.M),
            "warnings": lr.stdout.count("warning"), "sorry": len(re.findall(r"\bsorry\b", stripped)),
            "native_decide": "native_decide" in stripped, "axioms": sorted(axioms),
            "axioms_standard": axioms <= {"propext", "Classical.choice", "Quot.sound"}, "mutations": {}}
    for before, after in LEAN_MUTATIONS:
        assert code.count(before) == 1, before
        m = subprocess.run([str(LEAN), "--stdin"], input=code.replace(before, after), cwd=folder, env=ENV,
                           capture_output=True, text=True)
        lean["mutations"][after] = "rejected" if m.returncode != 0 and "error" in m.stdout else "ACCEPTED"
    out["lean"] = lean
    # JSON mutations against 18A's tests
    muts = []
    for name, before, after, what in MUTATIONS:
        path = folder / name
        raw = path.read_bytes()
        h0 = hashlib.sha256(raw).hexdigest()
        text = raw.decode("utf-8")
        assert text.count(before) >= 1, (name, before)
        path.write_bytes(text.replace(before, after, 1).encode("utf-8"))
        wait_load()
        r = sh([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q", "-x"],
               cwd=folder, check=False)
        path.write_bytes(raw)
        counts, failed = pytest_counts(r.stdout)
        muts.append({"file": name, "what": what, "before": before, "after": after,
                     "pytest_returncode": r.returncode, "caught": r.returncode != 0, "failed_tests": failed,
                     "restored_byte_identical": hashlib.sha256(path.read_bytes()).hexdigest() == h0})
    out["json_mutations"] = muts
    out["clone_clean_after_mutations"] = sh(["git", "status", "--porcelain"], cwd=clone).stdout.strip() == ""
    (HERE / "rerun_x18a.json").write_text(json.dumps(out, indent=1, allow_nan=False, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "pytest"}, indent=1))
    print("pytest", out["pytest"]["counts"], out["pytest"]["seconds"])


if __name__ == "__main__":
    main(sys.argv[1])
