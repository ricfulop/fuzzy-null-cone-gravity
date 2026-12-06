"""X-A1-Ex2 audit P5d: P5a-style isolated checks on the @vertex D07 remediation commit (default 8d28dc9d).

P5a pinned every file of 6503cf13 against amendment 01. D07 is meant to change files, so P5d instead checks:
1. Ancestry from the repo: 70cee3ff, d8fe83d7 and 6503cf13 are ancestors of the target; c3c4dca/a0a5f68/417c8be are not.
2. Frozen custody: design_gate.json and verdict.py are byte-identical to 6503cf13 (git blob ids), and design_gate.json
   has the amendment-01 sha256 recorded for 6503cf13.
3. Changed-file list 6503cf13..target inside the target folder, and no change outside it.
4. Target pytest in a .git-less git-archive copy (-I -B -W error, plugin autoload off); 0 skipped, 0 failed.
5. reproduce.py --check in the copy (-B -E -s -W error); no file in the copy may change.
6. Handoff verdict string, handoff sha256, and whether the handoff records the T3 remainder constants (F03).
Target code runs only inside the scratch copy, never imported here. Run (from this folder):
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 19 uv run --isolated --no-project python \
      p5d_d07_isolated_checks.py <scratch_dir> [TARGET_COMMIT]
"""
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOP = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                          check=True).stdout.strip())
BASE, TP = "6503cf13", "exploratory/wave25_XA1_ex2_beta_g2_cert"
UV = ["uv", "run", "-q", "--isolated", "--no-project", "--with", "python-flint==0.9.0", "--with", "mpmath",
      "--with", "numpy"]
PASS = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
FROZEN = ("design_gate.json", "verdict.py")


def git(*args):
    return subprocess.run(["git", *args], cwd=TOP, capture_output=True, text=True)


def snapshot(d):
    return {str(p.relative_to(d)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.rglob("*")) if p.is_file()}


def main():
    scratch = Path(sys.argv[1]).resolve()
    tc = sys.argv[2] if len(sys.argv) > 2 else "8d28dc9d"
    scratch.mkdir(parents=True, exist_ok=True)
    raw = subprocess.run(["git", "archive", tc, TP], cwd=TOP, capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        tf.extractall(scratch, filter="data")
    tdir = scratch / TP
    anc = {c: git("merge-base", "--is-ancestor", c, tc).returncode
           for c in ("70cee3ff", "d8fe83d7", BASE, "c3c4dca", "a0a5f68", "417c8be")}
    frozen = {f: git("rev-parse", f"{BASE}:{TP}/{f}").stdout.strip() == git("rev-parse", f"{tc}:{TP}/{f}").stdout.strip()
              for f in FROZEN}
    pins = json.loads((HERE / "design_gate_amendment_01.json").read_text())["files_sha256_6503cf13"]
    before = snapshot(tdir)
    gate_pin_ok = before.get("design_gate.json") == pins.get("design_gate.json")
    changed = [ln.split("\t") for ln in git("diff", "--name-status", BASE, tc).stdout.splitlines() if ln]
    outside = sorted(p for _, p in changed if not p.startswith(TP + "/"))
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1")
    pt = subprocess.run(UV + ["--with", "pytest", "python", "-I", "-B", "-m", "pytest", "-p", "no:cacheprovider",
                              "-W", "error", "-q", "-rs"], cwd=tdir, capture_output=True, text=True, env=env)
    rp = subprocess.run(UV + ["python", "-B", "-E", "-s", "-W", "error", "reproduce.py", "--check"], cwd=tdir,
                        capture_output=True, text=True, env=env)
    after = snapshot(tdir)
    ho_text = (tdir / "wave25_handoff.json").read_text()
    ho = json.loads(ho_text)
    last = lambda s: [ln for ln in s.strip().splitlines() if ln.strip()][-1] if s.strip() else ""
    summary = last(pt.stdout)
    out = {"schema": "wave25_XA1_ex2_audit_p5d_v1", "target_commit": tc, "base_commit": BASE,
           "ancestry_rc": anc,
           "ancestry_ok": all(anc[c] == 0 for c in ("70cee3ff", "d8fe83d7", BASE))
           and all(anc[c] == 1 for c in ("c3c4dca", "a0a5f68", "417c8be")),
           "frozen_byte_identical_to_base": frozen, "design_gate_amendment01_sha_ok": gate_pin_ok,
           "changed_files": sorted(f"{s} {p[len(TP) + 1:] if p.startswith(TP + '/') else p}" for s, p in changed),
           "changed_outside_target": outside,
           "files_in_copy": len(before),
           "pytest_rc": pt.returncode, "pytest_summary": summary,
           "reproduce_check_rc": rp.returncode, "reproduce_check_line": last(rp.stdout)[:300],
           "copy_unchanged_after_runs": before == after,
           "handoff_sha256": hashlib.sha256(ho_text.encode()).hexdigest(),
           "handoff_overall_verdict": ho["verdict"]["overall_verdict"],
           "handoff_records_T3_remainder_constants": all(k in ho_text for k in ("K_tot", "C_J1", "B_cut", "L_cut"))}
    out["P5d_pass"] = bool(out["ancestry_ok"] and all(frozen.values()) and gate_pin_ok and not outside
                           and pt.returncode == 0 and "skipped" not in summary and "failed" not in summary
                           and rp.returncode == 0 and out["copy_unchanged_after_runs"]
                           and out["handoff_overall_verdict"] == PASS)
    (HERE / f"p5d_results_{tc}.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
