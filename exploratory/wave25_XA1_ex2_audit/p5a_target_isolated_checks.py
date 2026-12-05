"""X-A1-Ex2 audit P5a: isolated target checks at 6503cf13 (gate amendment 01 scope for P5).

1. git archive 6503cf13 of the target folder into a scratch dir; sha256 of all files vs amendment_01 files_sha256_6503cf13.
2. Ancestry from the repo: 70cee3ff and d8fe83d7 ancestors of 6503cf13; c3c4dca/a0a5f68/417c8be not.
3. Target pytest in the .git-less copy: python -I -B -m pytest -p no:cacheprovider -W error (plugin autoload off).
4. reproduce.py --check in the copy (-B -E -s -W error); no file in the copy may change.
5. Handoff verdict string and sha.
Target code runs only inside the scratch copy, never imported here. Run (from this folder):
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project python p5a_target_isolated_checks.py <scratch_dir>
"""
import hashlib
import json
import os
import subprocess
import sys
import tarfile
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOP = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                          check=True).stdout.strip())
TC, TP = "6503cf13", "exploratory/wave25_XA1_ex2_beta_g2_cert"
UV = ["uv", "run", "-q", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "--with", "mpmath",
      "--with", "numpy"]


def snapshot(d):
    return {str(p.relative_to(d)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.rglob("*")) if p.is_file()}


def main():
    scratch = Path(sys.argv[1]).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    raw = subprocess.run(["git", "archive", TC, TP], cwd=TOP, capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        tf.extractall(scratch, filter="data")
    tdir = scratch / TP
    pins = json.loads((HERE / "design_gate_amendment_01.json").read_text())["files_sha256_6503cf13"]
    before = snapshot(tdir)
    mism = sorted(f for f, h in pins.items() if before.get(f) != h)
    unpinned = sorted(set(before) - set(pins))
    anc = {c: subprocess.run(["git", "merge-base", "--is-ancestor", c, TC], cwd=TOP).returncode
           for c in ("70cee3ff", "d8fe83d7", "c3c4dca", "a0a5f68", "417c8be")}
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1")
    pt = subprocess.run(UV + ["--with", "pytest", "python", "-I", "-B", "-m", "pytest", "-p", "no:cacheprovider",
                              "-W", "error", "-q", "-rs"], cwd=tdir, capture_output=True, text=True, env=env)
    rp = subprocess.run(UV + ["python", "-B", "-E", "-s", "-W", "error", "reproduce.py", "--check"], cwd=tdir,
                        capture_output=True, text=True, env=env)
    after = snapshot(tdir)
    ho = json.loads((tdir / "wave25_handoff.json").read_text())
    last = lambda s: [ln for ln in s.strip().splitlines() if ln.strip()][-1] if s.strip() else ""
    out = {"schema": "wave25_XA1_ex2_audit_p5a_v1", "target_commit": TC,
           "pins_checked": len(pins), "pin_mismatches": mism, "unpinned_files": unpinned,
           "ancestry_rc": anc, "ancestry_ok": anc["70cee3ff"] == 0 and anc["d8fe83d7"] == 0
           and all(anc[c] == 1 for c in ("c3c4dca", "a0a5f68", "417c8be")),
           "pytest_rc": pt.returncode, "pytest_summary": last(pt.stdout),
           "pytest_gitless_note": "test_frozen_design_gate... skips its git show and test_clean_ancestry... falls back "
                                  "to the handoff ancestry block when .git is absent; ancestry is checked from the repo here",
           "reproduce_check_rc": rp.returncode, "reproduce_check_line": last(rp.stdout)[:300],
           "copy_unchanged_after_runs": before == after,
           "handoff_sha256": hashlib.sha256((tdir / "wave25_handoff.json").read_bytes()).hexdigest(),
           "handoff_overall_verdict": ho["verdict"]["overall_verdict"],
           "handoff_records_T3_remainder_constants": "K_tot" in json.dumps(ho)}
    out["P5a_pass"] = bool(not mism and not unpinned and out["ancestry_ok"] and pt.returncode == 0
                           and "skipped" not in out["pytest_summary"] and rp.returncode == 0
                           and out["copy_unchanged_after_runs"])
    (HERE / "p5a_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
