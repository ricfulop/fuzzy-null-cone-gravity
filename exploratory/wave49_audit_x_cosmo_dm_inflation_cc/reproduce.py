"""W49-XCOSMO reproduce: verify every committed result of this lane on a local machine.

    python3 -B reproduce.py --check          standard check (a few minutes, one thread)
    python3 -B reproduce.py --check --full   adds the heavy replays: the W49 Lean check, the
                                             W48 custody replay, the two-field benchmark anchor
                                             and the full-grid axion relic recompute

It never launches remote compute and never writes a result file: every step recomputes in
memory (or runs a script's own --check mode) and compares.  Exit status 1 on any failure.

Steps
  spark     each results/spark/*.json matches its SHA-256 in results/spark_ledger.json; the
            ledger records spark-0808, aarch64, $0 paid, no GPU, status complete, 0 task errors
  local     byte-for-byte recompute of the local probe files: supertrace, w261r2_audit,
            static_flags, report_audit and negative_controls through their --check modes;
            pq_selection, singlet, the inflation2f validation and the reduced-grid axion relic
            recomputed in a child process; the replay_flip self-test
  anchors   cross-version replay of Spark numbers on this machine's numpy and scipy, within
            ANCHOR_TOL below
  analysis  analysis.py --check (analysis.json and verdict.json byte-identical; label AMENDED)
  figures   make_figures.py --check
  hygiene   hygiene.py --check (banned token, host paths, strict JSON, Arial, mirror bytes)

Portability: the byte-for-byte local steps were produced with Python 3.13.7, numpy 2.3.3 and
scipy 1.16.2; the floating-point ones (singlet, inflation2f, axion relic) can differ in the
last digits on another numpy or scipy, and the anchors step is the version-tolerant check.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_k] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
RES = LANE / "results"
SPARK = RES / "spark"
PY = sys.executable

# Cross-version anchor tolerances (relative).  Measured on 2026-12-09: the Spark stack
# (Python 3.12.3, numpy 1.26.4, scipy 1.11.4, aarch64 Linux) against a local run (Python
# 3.13.7, numpy 2.3.3, scipy 1.16.2, arm64 macOS) differed by at most 4.1e-16 in the
# two-loop flow, 8.4e-14 in the HF1-tuned xi_S and mu_*, 3.3e-13 in the HF1 observables,
# 4.7e-7 in the Mukhanov-Sasaki observables (solver tolerance) and 0 in the decay-Yukawa
# bisection.  Each tolerance sits at least 20x above the measured difference and far below
# the frozen trigger tolerances in design_gate.json.
ANCHOR_TOL = {"rge": 1e-12, "hf": 1e-10, "ms": 1e-5, "ceiling": 0.0}

SCRIPT_CHECKS = (
    ("supertrace", ["supertrace.py", "--check"]),
    ("w261r2_audit", ["w261r2_audit.py", "--check"]),
    ("static_flags", ["static_flags.py", "--check"]),
    ("report_audit", ["report_audit.py", "--check"]),
    ("negative_controls", ["negative_controls.py", "--check"]),
    ("replay_flip_self_test", ["replay_flip.py", "--check"]),
)

# child-process recomputes of files whose scripts have no --check mode; each snippet prints
# the exact text the script writes
CHILD_RECOMPUTES = (
    ("pq_selection", "pq_selection.json",
     "import pq_selection as m; sys.stdout.write(m.dump(m.run()))"),
    ("singlet", "singlet.json",
     "import singlet as m; sys.stdout.write(m.dump(m.run()))"),
    ("inflation2f_validation", "inflation2f_validation.json",
     "import inflation2f as m, json; r = m.run_validation(); "
     "sys.stdout.write(json.dumps(m._clean(r), allow_nan=False, sort_keys=True, indent=1) + '\\n')"),
    ("axion_relic_reduced_grid", "axion_relic_local.json",
     "import axion_relic as m, os; r = m.run_grid(smoke=True); "
     "c = m._compare_w48_grid(r, os.getcwd()); "
     "r.update({'w48_archived_grid_comparison': c} if c is not None else {}); sys.stdout.write(m._dump(r))"),
)

FULL_SCRIPT_CHECKS = (
    ("verify_lean", ["verify_lean.py", "--check"]),
    ("custody_replay", ["custody_replay.py", "--check"]),
)

FULL_CHILD_RECOMPUTES = (
    ("axion_relic_full_grid", "axion_relic_local_fullgrid.json",
     "import axion_relic as m, os; r = m.run_grid(smoke=False); "
     "c = m._compare_w48_grid(r, os.getcwd()); "
     "r.update({'w48_archived_grid_comparison': c} if c is not None else {}); sys.stdout.write(m._dump(r))"),
)


def rel(a: float, b: float) -> float:
    a, b = float(a), float(b)
    return 0.0 if a == b else abs(a - b) / max(abs(a), abs(b))


def child(args: list[str], extra_env: dict | None = None) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env.update(extra_env or {})
    return subprocess.run([PY, "-I", "-B", *args], cwd=LANE, env=env, capture_output=True, check=False)


def step_spark() -> dict:
    led = json.loads((RES / "spark_ledger.json").read_text(encoding="utf-8"))
    files = led.get("files") or {}
    on_disk = sorted(p.name for p in SPARK.glob("*.json"))
    sha_ok = {n: hashlib.sha256((SPARK / n).read_bytes()).hexdigest() == files.get(n, {}).get("sha256")
              for n in on_disk}
    ok = (sorted(files) == on_disk and all(sha_ok.values()) and led.get("host") == "spark-0808"
          and led.get("arch") == "aarch64" and led.get("paid_usd") == 0 and led.get("gpu_used") is False
          and led.get("summary") == "complete" and led.get("task_errors") == 0)
    return {"ok": bool(ok), "files": len(on_disk), "sha_mismatch": [n for n, v in sha_ok.items() if not v]}


def step_script(args: list[str], env: dict | None = None) -> dict:
    cp = child(args, env)
    tail = (cp.stdout + cp.stderr).decode("utf-8", "replace").strip().splitlines()[-3:]
    return {"ok": cp.returncode == 0, "returncode": cp.returncode, "tail": tail}


def step_child(target: str, code: str) -> dict:
    snippet = f"import sys; sys.path.insert(0, {str(LANE)!r}); {code}"
    cp = child(["-c", snippet])
    want = (RES / target).read_bytes()
    return {"ok": cp.returncode == 0 and cp.stdout == want, "returncode": cp.returncode,
            "bytes_equal": cp.stdout == want,
            "stderr_tail": cp.stderr.decode("utf-8", "replace").strip().splitlines()[-2:]}


ANCHOR_CODE = r"""
import json, sys
sys.path.insert(0, LANE)
import spark_sweep as ss, rge_corridor as rc
out = {}
for a in ("N1", "N2"):
    p = rc.corridor_point(a, 5e-7, 0.0, 2)
    out[f"p1a|{a}"] = {k: p[k] for k in ("lS_growth_MS_to_MP", "lH_min", "portal_margin_S_min")}
    b = ss.p1b_point(a, 5e-7, conventions=("hf",))["hf"]
    n55 = b["valley"]["N"]["55"]
    out[f"p1b|{a}"] = {"hf": {k: b[k] for k in ("xi_S", "mu_star_GeV", "lambda_S_at_mu_star_flow")}
                       | {k: n55[k] for k in ("n_s_hf1", "r_hf1", "H_star_GeV")},
                       "ms": {k: n55[k] for k in ("A_s_ms", "n_s_ms", "r_ms")}}
    c = rc.decay_ceiling(a, 2.0, "rotation_QD")
    out[f"p2e|{a}"] = {k: c[k] for k in ("y_max", "y_fail")}
    if FULL:
        t = ss.task_p1c((a, "w48_xi", ss.W48_XI_S[a]))["result"]["N"]["55"]
        out[f"p1c|{a}"] = {"hf": {k: t[k] for k in ("A_s_hf", "n_s_hf1", "r_hf1", "H_star_GeV")},
                           "ms": {k: t[k] for k in ("A_s_ms", "n_s_ms", "r_ms")}}
sys.stdout.write(json.dumps(out, sort_keys=True))
"""


def spark_anchor_values(full: bool) -> dict:
    p1a = json.loads((SPARK / "p1a_corridor.json").read_text(encoding="utf-8"))["records"]
    p1b = json.loads((SPARK / "p1b_corridor_inflation.json").read_text(encoding="utf-8"))["records"]
    p1c = json.loads((SPARK / "p1c_two_field.json").read_text(encoding="utf-8"))["records"]
    p2e = json.loads((SPARK / "p2e_vl_decay.json").read_text(encoding="utf-8"))["ceilings"]
    names = {"N1": "C1a_N1", "N2": "C1a_N2"}
    out = {}
    for a in ("N1", "N2"):
        r = [x for x in p1a if x.get("arch") == names[a] and x.get("lambda_S_MS") == 5e-7
             and x.get("kt") == 0.0 and x.get("loops") == 2 and x.get("mode") == "w47"]
        assert len(r) == 1, (a, len(r))
        out[f"p1a|{a}"] = {k: r[0][k] for k in ("lS_growth_MS_to_MP", "lH_min", "portal_margin_S_min")}
        b = [x for x in p1b if x.get("arch") == names[a] and x.get("lambda_S_MS") == 5e-7]
        assert len(b) == 1, (a, len(b))
        hb, n55 = b[0]["hf"], b[0]["hf"]["valley"]["N"]["55"]
        out[f"p1b|{a}"] = {"hf": {k: hb[k] for k in ("xi_S", "mu_star_GeV", "lambda_S_at_mu_star_flow")}
                           | {k: n55[k] for k in ("n_s_hf1", "r_hf1", "H_star_GeV")},
                           "ms": {k: n55[k] for k in ("A_s_ms", "n_s_ms", "r_ms")}}
        c = [x for x in p2e if x["arch"] == a and float(x["kt"]) == 2.0 and x["structure"] == "rotation_QD"]
        assert len(c) == 1, (a, len(c))
        out[f"p2e|{a}"] = {k: c[0][k] for k in ("y_max", "y_fail")}
        if full:
            t = [x for x in p1c if x["arch"] == a and x["variant"] == "w48_xi"]
            assert len(t) == 1, (a, len(t))
            n = t[0]["result"]["N"]["55"]
            out[f"p1c|{a}"] = {"hf": {k: n[k] for k in ("A_s_hf", "n_s_hf1", "r_hf1", "H_star_GeV")},
                               "ms": {k: n[k] for k in ("A_s_ms", "n_s_ms", "r_ms")}}
    return out


def step_anchors(full: bool) -> dict:
    code = f"LANE = {str(LANE)!r}; FULL = {bool(full)!r}\n" + ANCHOR_CODE
    cp = child(["-c", code])
    if cp.returncode != 0:
        return {"ok": False, "error": cp.stderr.decode("utf-8", "replace").strip().splitlines()[-3:]}
    local, spark = json.loads(cp.stdout), spark_anchor_values(full)
    worst: dict[str, float] = {}
    fails = []
    for key, blk in spark.items():
        kind = key.split("|")[0]
        groups = {"rge": blk} if kind == "p1a" else ({"ceiling": blk} if kind == "p2e" else blk)
        for tol_name, vals in groups.items():
            for name, want in vals.items():
                d = rel(local[key][tol_name][name] if kind in ("p1b", "p1c") else local[key][name], want)
                worst[tol_name] = max(worst.get(tol_name, 0.0), d)
                if d > ANCHOR_TOL[tol_name]:
                    fails.append(f"{key}:{name} rel {d:.3e} > {ANCHOR_TOL[tol_name]:.0e}")
    return {"ok": not fails, "max_rel_by_tolerance": worst, "fails": fails}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("--check", action="store_true", help="verify (the only mode; kept for the usual CLI)")
    ap.add_argument("--full", action="store_true", help="add the heavy replays")
    args = ap.parse_args()

    report: dict[str, Any] = {"spark": step_spark()}
    for name, cmd in SCRIPT_CHECKS:
        report[name] = step_script(cmd)
    for name, target, code in CHILD_RECOMPUTES:
        report[name] = step_child(target, code)
    report["anchors"] = step_anchors(args.full)
    if args.full:
        for name, cmd in FULL_SCRIPT_CHECKS:
            report[name] = step_script(cmd, {"ELAN_OFFLINE": "1"})
        for name, target, code in FULL_CHILD_RECOMPUTES:
            report[name] = step_child(target, code)
    report["analysis"] = step_script(["analysis.py", "--check"])
    verdict = json.loads((RES / "verdict.json").read_text(encoding="utf-8"))
    report["label"] = {"ok": verdict.get("label") == "AMENDED" and verdict.get("controls_resolved") is True,
                       "label": verdict.get("label"), "fired_refute": verdict.get("fired_refute")}
    if (LANE / "make_figures.py").is_file():
        report["figures"] = step_script(["make_figures.py", "--check"])
    else:
        report["figures"] = {"ok": False, "error": "make_figures.py missing"}
    report["hygiene"] = step_script(["hygiene.py", "--check"])

    ok = all(v.get("ok") for v in report.values())
    for name, v in report.items():
        line = {k: x for k, x in v.items() if k not in ("tail", "stderr_tail") or not v.get("ok")}
        print(f"{'PASS' if v.get('ok') else 'FAIL'}  {name}  {json.dumps(line, sort_keys=True)}")
    print("reproduce:", "ALL PASS" if ok else "FAILED", "(full)" if args.full else "(standard)")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
