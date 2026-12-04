"""Hygiene replay of Track 24B in a scratch extraction (never imported into this folder).

    python3 -B replay_24b.py SCRATCH_DIR     # writes outputs/replay_24b.json

Extracts the 24B folder at the result commit with `git archive`, then runs, as subprocesses in
that scratch copy: pytest (-p no:cacheprovider -W error), lean_replay.py (Lean + mutations),
reproduce.py (exact replay) and reproduce.py --verify-witness.  Also records git facts about the
gate ordering, quarantine ancestry, frozen-rule stability and committed file types.
"""
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                      text=True, check=True).stdout.strip()
P = "exploratory/wave24_track24b_heterotic_z4r_nonaligned_search"
GATE = "a3a58637a959ccd7642ceeb7d218cfc58fe10602"
RESULT = "a629f322bcc12dcc50f5a15f42f97969387ea51c"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE = ("c3c4dca", "a0a5f68", "417c8be")
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True)


def timed(cmd, cwd):
    t0 = os.times()
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=ENV)
    t1 = os.times()
    cpu = (t1.children_user - t0.children_user) + (t1.children_system - t0.children_system)
    return r, round(cpu, 1)


def main(scratch):
    os.makedirs(scratch, exist_ok=True)
    arch = subprocess.run(["git", "archive", RESULT, P], cwd=REPO, capture_output=True, check=True)
    subprocess.run(["tar", "-x", "-C", scratch], input=arch.stdout, check=True)
    d = os.path.join(scratch, P)
    out = {"result_commit": RESULT, "gate_commit": GATE}
    out["gate_is_ancestor"] = git("merge-base", "--is-ancestor", GATE, RESULT).returncode == 0
    out["gate_parent_is_base"] = git("rev-parse", GATE + "^").stdout.strip() == BASE
    out["quarantine_free"] = all(git("merge-base", "--is-ancestor", q, RESULT).returncode == 1
                                 for q in QUARANTINE)
    out["frozen_files_unchanged"] = git("diff", "--quiet", GATE, RESULT, "--",
                                        P + "/design_gate.json", P + "/verdict.py",
                                        P + "/test_gate.py").returncode == 0
    files = git("ls-tree", "-r", "--name-only", RESULT, "--", P).stdout.split()
    out["n_files"] = len(files)
    out["pdf_files"] = [f for f in files if f.lower().endswith(".pdf")]
    r, cpu = timed([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"], d)
    m = re.search(r"(\d+) passed", r.stdout)
    out["pytest"] = {"passed": int(m.group(1)) if m else 0, "failed": "failed" in r.stdout,
                     "skipped": "skipped" in r.stdout, "returncode": r.returncode, "cpu_s": cpu}
    committed = git("show", "%s:%s/Checks.lean" % (RESULT, P)).stdout
    r, cpu = timed([sys.executable, "-B", "lean_replay.py"], d)
    st = json.loads(r.stdout) if r.returncode == 0 else {}
    with open(os.path.join(d, "Checks.lean"), encoding="utf-8") as fh:
        regenerated = fh.read()
    out["lean"] = {"returncode": r.returncode, "theorems": st.get("theorems"),
                   "warnings": st.get("warnings"), "sorry": st.get("sorry"),
                   "axioms": st.get("axioms"), "mutations_rejected": len(st.get("mutations", {})),
                   "regenerated_identical": regenerated == committed,
                   "native_decide": committed.count("native_decide"), "cpu_s": cpu}
    r, cpu = timed([sys.executable, "-B", "reproduce.py"], d)
    out["reproduce"] = {"returncode": r.returncode, "last_line": r.stdout.strip().splitlines()[-1]
                        if r.stdout.strip() else "", "cpu_s": cpu}
    r, cpu = timed([sys.executable, "-B", "reproduce.py", "--verify-witness"], d)
    out["verify_witness"] = {"returncode": r.returncode, "line": r.stdout.strip(), "cpu_s": cpu}
    out["total_cpu_s"] = round(sum(v["cpu_s"] for v in out.values() if isinstance(v, dict) and "cpu_s" in v), 1)
    out["date"] = time.strftime("%Y-%m-%d")
    with open(os.path.join(HERE, "outputs", "replay_24b.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
