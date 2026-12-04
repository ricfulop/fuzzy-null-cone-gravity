"""Hygiene probe of Track 23G's archived suite (auditor code; 23G code is run, never imported).

Usage:  python3 -I -B audit_23g_suite.py <extracted_23g_folder>
  <extracted_23g_folder> : output of
      git archive 54ba6d46c072718499b59d290d5a49b850dca0e8 \
          exploratory/wave23_track23g_iib_lvs_control_screen | tar -x -C <scratch>
Steps (all inside the scratch copy):
  1. run 23G's pytest suite once (expects 55 passed);
  2. for every leaf field of 23G's wave24_handoff.json, write a mutated copy, rerun the suite,
     record whether any test fails (caught) or all pass (escaped), and restore the file;
  3. flip the grade of the stretch-pass row's T3 in screen.json and recompute the verdict with
     23G's own family_verdict via a subprocess (grade-flip check of erratum 51).
Writes outputs/audit_23g_suite.json.
"""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="2",
           OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")


def run_suite(folder):
    r = subprocess.run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error",
                        "-q", "-x"], cwd=folder, capture_output=True, text=True, env=ENV)
    tail = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ""
    return r.returncode, tail


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list) and obj and all(not isinstance(x, (dict, list)) for x in obj):
        yield path, obj
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * (1 + 1e-6) + 1e-9
    if isinstance(value, str):
        return value + " (mutated)"
    if isinstance(value, list):
        return [mutate(value[0])] + value[1:] if value else ["mutated"]
    if value is None:
        return 0
    raise TypeError(type(value))


def set_path(obj, path, value):
    for k in path[:-1]:
        obj = obj[k]
    obj[path[-1]] = value


def main():
    folder = Path(sys.argv[1]).resolve()
    hpath = folder / "wave24_handoff.json"
    original = hpath.read_bytes()
    base_rc, base_tail = run_suite(folder)
    handoff = json.loads(original)
    results = []
    try:
        for path, value in leaves(handoff):
            mutated = json.loads(original)
            set_path(mutated, path, mutate(value))
            hpath.write_text(json.dumps(mutated, indent=2, allow_nan=False) + "\n")
            rc, _ = run_suite(folder)
            results.append({"field": "/".join(str(p) for p in path), "caught": rc != 0})
    finally:
        hpath.write_bytes(original)
    # grade flip via 23G's own verdict function, run in a subprocess inside the scratch copy
    probe = (
        "import json, sys; sys.dont_write_bytecode=True; sys.path.insert(0, '.');"
        "import reproduce as r; s = json.load(open('screen.json'));"
        "rows = s['rows'] if isinstance(s, dict) and 'rows' in s else s;"
        "base = r.family_verdict(rows, 'PASS'); nodb = r.family_verdict(rows, 'FAIL');"
        "flip = [dict(x) for x in rows];"
        "[x.update(T3='PASS') for x in flip if x.get('eligible') and x.get('T1') == 'PASS'];"
        "print(json.dumps([base, nodb, r.family_verdict(flip, 'FAIL')]))"
    )
    pr = subprocess.run([sys.executable, "-B", "-c", probe], cwd=folder, capture_output=True,
                        text=True, env=ENV)
    verdicts = json.loads(pr.stdout) if pr.returncode == 0 else {"error": pr.stderr[-400:]}
    out = {
        "source_commit": "54ba6d46c072718499b59d290d5a49b850dca0e8",
        "handoff_sha256": hashlib.sha256(original).hexdigest(),
        "baseline_suite": {"returncode": base_rc, "summary": base_tail.split(" in ")[0]},
        "handoff_leaf_fields": len(results),
        "handoff_mutations_caught": sum(r["caught"] for r in results),
        "handoff_mutations_escaped": [r["field"] for r in results if not r["caught"]],
        "verdict_probe": {
            "as_committed_database_PASS": verdicts[0] if isinstance(verdicts, list) else verdicts,
            "database_grade_FAIL": verdicts[1] if isinstance(verdicts, list) else None,
            "database_FAIL_and_stretch_row_T3_PASS": verdicts[2] if isinstance(verdicts, list) else None,
        },
    }
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "audit_23g_suite.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "handoff_mutations_escaped"},
                     sort_keys=True))
    print("escaped:", out["handoff_mutations_escaped"])


if __name__ == "__main__":
    main()
