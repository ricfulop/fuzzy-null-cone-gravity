"""W48-XDESERT reproduction check: archived Spark evidence, local replay, portability.

``python3 -B reproduce.py --check`` runs five stages, prints one line per check and exits
nonzero if any check fails.  It never contacts a remote host and never relaunches the sweep.

1. task0     design_gate.json, verdict.py and tests/test_gate.py still hash to their Task-0
             freeze values (commit 4f154ff0).
2. archive   results/spark_ledger.json describes a complete run on spark-0808 (aarch64, $0,
             no GPU, at most 4 workers, peak RSS below 4 GB, zero task errors); each of the 13
             files in results/spark/ matches the ledger's sha256 and byte count and parses as
             strict JSON; the code and lane hashes the Spark job recorded
             (snapshot_custody.json) equal this checkout's files.
3. probes    the --check modes of analysis.py (frozen W48 verdict, W47 reducer children),
             operator_scan.py, c3_audit.py, report_audit.py, custody_replay.py and
             verify_lean.py, each in a child process (--no-lean skips the Lean check).
4. replay    a fixed subset of the Spark tasks is re-run here with the same task functions
             (spark_sweep.py) and compared with the archived records field by field:
             two-loop RGE quantities to rel 1e-6 (solver rtol 1e-10), Boltzmann quantities to
             rel 1e-5 (LSODA rtol 1e-7), flags, labels, reasons and None values exactly.
5. portable  the lane, the Wave 47 and Wave 43 lanes and Wave 46 sm.py are copied into a
             temporary repository layout with no .git; stages 1, 2, the git-free probes
             (analysis.py, operator_scan.py) and a short replay run there in an isolated child
             (python -I, HOME set to the temporary directory), and the copy must be
             byte-unchanged afterwards.

Scope: limited perturbative EFT/RGE and Boltzmann checks of the Wave 47 benchmark family.
Nothing here bears on full nonperturbative 4D quantum-gravity consistency.

Usage:
    python3 -B reproduce.py --check [--no-lean] [--skip-portable]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_k, "4")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = HERE / "results"
SPARK = RES / "spark"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

LANE_REL = "exploratory/wave48_audit_x_desert_complete"
W47_REL = "exploratory/wave47_desert_complete_stability_unification_neutrinos"
W43_REL = "exploratory/wave43_w26_1r2_uv_gate_patch"
W46_SM_REL = "exploratory/wave46_desert_bridge_gluons_to_planck/sm.py"

TASK0_SHA256 = {
    "design_gate.json": "f73bfec85bbfe093082f97099dea16ad8068b3c53ef8ae9a9ff68f6d659853aa",
    "verdict.py": "1976fb2204edcbabce20eeae9e990304a4e67395aae57e6b7216037b4f1468bd",
    "tests/test_gate.py": "96114c3bf083842f7981276f55372999bc54604ec93f88132d314aa980e8e43e",
}
SPARK_FILES = ("admission.json", "f1_flags.json", "p1a_box.json", "p1a_fine.json", "p1a_full_n1.json",
               "p1b_portal.json", "p1c_decay.json", "p1d_pati_salam.json", "p1e_flavon.json",
               "p2_benchmarks.json", "p2a_corridor.json", "p2b_corridor.json", "snapshot_custody.json")
LEDGER_EXPECT = {"host": "spark-0808", "host_ip": "100.76.107.42", "arch": "aarch64", "summary": "complete",
                 "paid_usd": 0, "gpu_used": False, "task_errors": 0}
RSS_LIMIT_MB = 4096.0
MAX_WORKERS = 4

RTOL_RGE = 1e-6
RTOL_BOLTZ = 1e-5
ATOL_BOLTZ = 1e-15     # asymmetries of CP-conserving corridor points are numerical zeros (~1e-26)
# Keys that are themselves deviation measures (solver residuals, seesaw or orthogonality errors,
# relative differences): two runs must agree on them to the stage tolerance in absolute terms.
DEVIATION_KEY = re.compile(r"(err|resid|(^|_)rel($|_))")
SKIP_KEYS = frozenset({"rhs_evaluations"})   # solver bookkeeping, not a result

BOX_POINTS = ((0, 0, 0), (2, 2, 2), (-2, -2, -2), (2, -2, 0), (-2, 2, 0), (0, 2, 0), (0, -2, 0), (0, 3, 0), (0, -3, 0))
FULL_POINTS = ((0, 0, 0), (2, 2, 2), (-2, -2, -2))
FINE_POINTS = (("N1", 0.0, -3.0, 0.0), ("N1", 0.0, -2.5, 0.0), ("N2", 0.0, 1.5, 0.0), ("N2", 0.0, 2.0, 0.0))
PORTAL_STRIDE = 97
P2A_STRIDE = 60
P2B_STRIDE = 300


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def strict_json(text: str):
    def bad_constant(name):
        raise ValueError(f"non-finite constant {name}")
    return json.loads(text, parse_constant=bad_constant)


class Report:
    def __init__(self) -> None:
        self.failures: list[str] = []

    def check(self, ok: bool, label: str, detail: str = "") -> bool:
        print(("PASS " if ok else "FAIL ") + label + (f" :: {detail}" if detail else ""), flush=True)
        if not ok:
            self.failures.append(label)
        return ok


# ---------------------------------------------------------------------------
# 1. Task-0 freeze
# ---------------------------------------------------------------------------
def stage_task0(rep: Report) -> None:
    for rel, want in TASK0_SHA256.items():
        got = sha256(HERE / rel)
        rep.check(got == want, f"task0 {rel} unchanged", got[:16])


# ---------------------------------------------------------------------------
# 2. Spark archive
# ---------------------------------------------------------------------------
def stage_archive(rep: Report) -> None:
    ledger = strict_json((RES / "spark_ledger.json").read_text(encoding="utf-8"))
    for k, v in LEDGER_EXPECT.items():
        rep.check(ledger.get(k) == v, f"ledger {k} == {v!r}", repr(ledger.get(k)))
    rep.check(1 <= int(ledger.get("workers", 0)) <= MAX_WORKERS, "ledger workers <= 4", str(ledger.get("workers")))
    rss = float(ledger.get("peak_rss_mb", 1e9))
    rep.check(rss < RSS_LIMIT_MB, "ledger peak RSS bound < 4 GB", f"{rss} MB (parent + 4 x largest child)")
    adm = ledger.get("admission", {})
    rep.check(adm.get("admitted") is True and adm.get("python") == "3.12.3" and adm.get("numpy") == "1.26.4"
              and adm.get("scipy") == "1.11.4", "ledger admission and runtime",
              f"python {adm.get('python')} numpy {adm.get('numpy')} scipy {adm.get('scipy')}")
    caps = adm.get("thread_caps", {})
    rep.check(bool(caps) and all(v == "4" for v in caps.values()), "ledger thread caps 4", json.dumps(caps, sort_keys=True))
    rep.check(set(ledger.get("files", {})) == set(SPARK_FILES), "ledger lists the 13 result files")
    for name in SPARK_FILES:
        blob = (SPARK / name).read_bytes()
        ent = ledger["files"].get(name, {})
        ok = sha256_bytes(blob) == ent.get("sha256") and len(blob) == ent.get("bytes")
        try:
            strict_json(blob.decode("utf-8"))
            parsed = True
        except ValueError:
            parsed = False
        rep.check(ok and parsed, f"archive {name} sha256, bytes, strict JSON", f"{len(blob)} bytes")
    snap = strict_json((SPARK / "snapshot_custody.json").read_text(encoding="utf-8"))
    code_ok = all(sha256(HERE / n) == h for n, h in snap["w48_code"].items())
    rep.check(code_ok and len(snap["w48_code"]) == 6, "Spark-recorded lane code hashes equal this checkout",
              ", ".join(sorted(snap["w48_code"])))
    n, bad = 0, []
    for lane, rec in snap["lanes"].items():
        for rel, h in rec["files"].items():
            n += 1
            p = REPO / rel
            if not p.is_file() or sha256(p) != h:
                bad.append(rel)
    rep.check(not bad and n > 0, "Spark-recorded W43/W47 lane hashes equal this checkout", f"{n} files, {len(bad)} differ")


# ---------------------------------------------------------------------------
# 3. probe self-checks
# ---------------------------------------------------------------------------
def child_env(home: str | None = None) -> dict:
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "PYTHONDONTWRITEBYTECODE": "1", "PYTHONHASHSEED": "0",
           "OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "VECLIB_MAXIMUM_THREADS": "4"}
    if home is not None:
        env["HOME"] = home
    return env


def run_probe(rep: Report, script: str, env: dict, expect: str) -> None:
    proc = subprocess.run([sys.executable, "-B", script, "--check"], cwd=str(HERE), env=env, capture_output=True,
                          text=True, timeout=3600, check=False)
    tail = (proc.stdout.strip().splitlines() or [""])[-1]
    rep.check(proc.returncode == 0 and expect in proc.stdout, f"probe {script} --check", tail[:160])


def stage_probes(rep: Report, lean: bool, git_free_only: bool) -> None:
    env = child_env(os.environ.get("HOME"))
    run_probe(rep, "analysis.py", env, "CHECK OK: REFUTED")
    run_probe(rep, "operator_scan.py", env, "OK")
    if git_free_only:
        return
    run_probe(rep, "c3_audit.py", env, "CHECK OK")
    run_probe(rep, "report_audit.py", env, "report audit OK")
    run_probe(rep, "custody_replay.py", env, "custody OK")
    if lean:
        run_probe(rep, "verify_lean.py", dict(os.environ, PYTHONDONTWRITEBYTECODE="1"), "OK")


# ---------------------------------------------------------------------------
# 4. local replay
# ---------------------------------------------------------------------------
class Cmp:
    def __init__(self, rtol: float, atol: float = 0.0) -> None:
        self.rtol = rtol
        self.atol = atol
        self.floats = 0
        self.deviations = 0
        self.exact = 0
        self.max_rel = 0.0
        self.max_dev = 0.0
        self.bad: list[str] = []

    def __call__(self, a, b, path: str = "", keys: tuple = ()) -> None:
        if isinstance(a, dict) and isinstance(b, dict):
            ka, kb = set(a) - SKIP_KEYS, set(b) - SKIP_KEYS
            if ka != kb:
                self.bad.append(f"{path}: keys differ {sorted(ka ^ kb)[:6]}")
            for k in sorted(ka & kb):
                self(a[k], b[k], f"{path}.{k}", keys + (str(k),))
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                self.bad.append(f"{path}: length {len(a)} != {len(b)}")
                return
            for i, (x, y) in enumerate(zip(a, b)):
                self(x, y, f"{path}[{i}]", keys)
        elif isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
            self.exact += 1
            if a != b or type(a) is not type(b):
                self.bad.append(f"{path}: {a!r} != {b!r}")
        elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
            if any(DEVIATION_KEY.search(k) for k in keys):
                self.deviations += 1
                d = abs(a - b)
                self.max_dev = max(self.max_dev, d)
                if not d <= self.rtol:
                    self.bad.append(f"{path}: {a!r} vs {b!r} (abs {d:.2e})")
                return
            self.floats += 1
            if a == b:
                return
            m = max(abs(a), abs(b))
            if m <= self.atol:
                return
            d = abs(a - b) / m
            self.max_rel = max(self.max_rel, d)
            if not d <= self.rtol:
                self.bad.append(f"{path}: {a!r} vs {b!r} (rel {d:.2e})")
        else:
            self.bad.append(f"{path}: type {type(a).__name__} != {type(b).__name__}")


def _norm(obj):
    import spark_sweep as S

    return json.loads(S.dumps(obj).decode())


def _find(recs: list, **want):
    hits = [r for r in recs if all(r.get(k) == v for k, v in want.items())]
    if len(hits) != 1:
        raise LookupError(f"{len(hits)} archived records match {want}")
    return hits[0]


def replay_plan(quick: bool) -> list[tuple[str, float, list]]:
    """(stage, rtol, [(function name, args, archived record), ...]); Boltzmann stages use RTOL_BOLTZ."""
    load = lambda n: strict_json((SPARK / n).read_text(encoding="utf-8"))  # noqa: E731
    box = load("p1a_box.json")["records"]
    plan: list[tuple[str, float, list]] = []
    pts = ((0, 0, 0), (0, 2, 0)) if quick else BOX_POINTS
    items = [("task_box", (a, "w47", *p), _find(box, arch=a, mode="w47", kt=p[0], ks=p[1], kh=p[2]))
             for a in ("N1", "N2") for p in pts]
    plan.append(("p1a_box", RTOL_RGE, items))
    dec = load("p1c_decay.json")
    decs = dec["records"]
    if quick:
        decs = [r for r in decs if r["kt"] == 0 and r["y"] in (0.0, 1e-2)]
    plan.append(("p1c_decay", RTOL_RGE, [("task_decay", (r["arch"], r["kt"], r["y"]), r) for r in decs]))
    fla = load("p1e_flavon.json")["records"]
    if quick:
        fla = [r for r in fla if r["label"] != "grid"]
    plan.append(("p1e_flavon", RTOL_RGE, [("task_flavon", (r["vev_GeV"], r["lambda_sigma"], r["label"]), r) for r in fla]))
    f1 = load("f1_flags.json")
    keys = ("N2_w47",) if quick else tuple(sorted(f1))
    plan.append(("f1_flags", RTOL_RGE, [("task_c1", tuple(k.split("_")), f1[k]) for k in keys]))
    bench = load("p2_benchmarks.json")
    plan.append(("p2_benchmarks", RTOL_BOLTZ, [("task_call", ("boltz", "selftest"), bench["boltz_selftest"]),
                                               ("task_call", ("ps2l", "selftest"), bench["ps2l_selftest"])]))
    p2b = load("p2b_corridor.json")["records"][:: (P2B_STRIDE * 10 if quick else P2B_STRIDE)]
    plan.append(("p2b_corridor", RTOL_BOLTZ, [("task_n2_corridor", (r["M1"], r["m_lightest"], r["z13_re"], r["z13_im"],
                                                                   r["z12_im"], r["variant"]), r) for r in p2b]))
    if quick:
        return plan
    full = load("p1a_full_n1.json")["records"]
    plan.append(("p1a_full_n1", RTOL_RGE, [("task_box", ("N1", "full", *p),
                                            _find(full, arch="N1", mode="full", kt=p[0], ks=p[1], kh=p[2]))
                                           for p in FULL_POINTS]))
    fine = load("p1a_fine.json")["records"]
    plan.append(("p1a_fine", RTOL_RGE, [("task_box_compact", (a, "w47", kt, ks, kh),
                                         _find(fine, arch=a, kt=kt, ks=ks, kh=kh)) for a, kt, ks, kh in FINE_POINTS]))
    portal = load("p1b_portal.json")["records"][::PORTAL_STRIDE]
    plan.append(("p1b_portal", RTOL_RGE, [("task_portal", (r["arch"], r["kt"], r["M_S_GeV"], r["delta_lambda_H"],
                                                           r["lambda_S"]), r) for r in portal]))
    plan.append(("p1c_boundary", RTOL_RGE, [("task_boundary", (b["arch"], b["kt"], *_bracket(dec["records"], b["arch"], b["kt"]),
                                                               len(b["steps"])), b)
                                            for b in dec["boundaries"]]))
    plan.append(("p1d_pati_salam", RTOL_RGE, [("task_call", ("ps2l", "ps_audit"), load("p1d_pati_salam.json"))]))
    p2a = load("p2a_corridor.json")["records"][::P2A_STRIDE]
    plan.append(("p2a_corridor", RTOL_BOLTZ, [("task_n1_corridor", (r["y_nu1"], r["y_u1"], r["M1"], r["r21"], r["variant"]), r)
                                              for r in p2a]))
    return plan


def _bracket(decay: list, arch: str, kt: int) -> tuple[float, float]:
    """The bisection bracket exactly as spark_sweep.main derives it from the decay scan."""
    rs = sorted([r for r in decay if r["arch"] == arch and r["kt"] == kt and r["y"] > 0], key=lambda r: r["y"])
    last_pass, first_fail = None, None
    for r in rs:
        if r.get("pass"):
            last_pass = r["y"]
        elif last_pass is not None:
            first_fail = r["y"]
            break
    if last_pass is None or first_fail is None:
        raise LookupError(f"no pass-to-fail bracket for {arch} kt={kt}")
    return last_pass, first_fail


def stage_replay(rep: Report, quick: bool) -> None:
    import spark_sweep as S

    t0 = time.monotonic()
    print(f"replay runtime: python {platform.python_version()} on {platform.machine()}; "
          f"numpy {__import__('numpy').__version__}; scipy {__import__('scipy').__version__}", flush=True)
    total = 0
    for stage, rtol, items in replay_plan(quick):
        cmp = Cmp(rtol, ATOL_BOLTZ if rtol == RTOL_BOLTZ else 0.0)
        for fn, args, archived in items:
            got = _norm(getattr(S, fn)(args))
            cmp(got, archived, f"{stage}{list(args)}")
        total += len(items)
        rep.check(not cmp.bad, f"replay {stage}",
                  f"{len(items)} records, {cmp.floats} numbers (max rel {cmp.max_rel:.1e}, tol {rtol:.0e}), "
                  f"{cmp.deviations} deviation measures (max abs diff {cmp.max_dev:.1e}), {cmp.exact} exact fields")
        for line in cmp.bad[:8]:
            print("     mismatch " + line, flush=True)
    print(f"replay: {total} records in {time.monotonic() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------------------
# 5. portability
# ---------------------------------------------------------------------------
def _tree(root: Path) -> dict:
    return {str(p.relative_to(root)): sha256(p) for p in sorted(root.rglob("*")) if p.is_file()}


def stage_portable(rep: Report) -> None:
    ignore = shutil.ignore_patterns("__pycache__", ".pytest_cache", "*.pyc")
    with tempfile.TemporaryDirectory(prefix="w48xd_portable_") as td:
        root = Path(td) / "repo"
        for rel in (LANE_REL, W47_REL, W43_REL):
            shutil.copytree(REPO / rel, root / rel, ignore=ignore)
        (root / W46_SM_REL).parent.mkdir(parents=True)
        shutil.copy2(REPO / W46_SM_REL, root / W46_SM_REL)
        before = _tree(root)
        proc = subprocess.run([sys.executable, "-I", "-B", "reproduce.py", "--check", "--portable-child"],
                              cwd=str(root / LANE_REL), env=child_env(td), capture_output=True, text=True,
                              timeout=3600, check=False)
        after = _tree(root)
        for line in proc.stdout.splitlines():
            print("  [portable] " + line, flush=True)
        if proc.returncode != 0:
            print(proc.stderr[-2000:], flush=True)
        rep.check(proc.returncode == 0 and "PORTABLE CHILD OK" in proc.stdout,
                  "portable copy passes task0, archive, git-free probes and a short replay",
                  f"{len(before)} files copied, no .git")
        rep.check(before == after, "portable copy byte-unchanged after the check")


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="run every stage (the only mode)")
    ap.add_argument("--no-lean", action="store_true", help="skip verify_lean.py --check (needs Lean 4.36.0)")
    ap.add_argument("--skip-portable", action="store_true", help="skip the portability stage")
    ap.add_argument("--replay-only", action="store_true", help="run only the local replay (development aid)")
    ap.add_argument("--portable-child", action="store_true", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if not a.check:
        ap.print_help()
        return 2
    rep = Report()
    if a.replay_only:
        stage_replay(rep, quick=False)
        return 0 if not rep.failures else 1
    stage_task0(rep)
    stage_archive(rep)
    stage_probes(rep, lean=not a.no_lean, git_free_only=a.portable_child)
    stage_replay(rep, quick=a.portable_child)
    if a.portable_child:
        print("PORTABLE CHILD OK" if not rep.failures else "PORTABLE CHILD FAILED", flush=True)
        return 0 if not rep.failures else 1
    if not a.skip_portable:
        stage_portable(rep)
    if rep.failures:
        print(f"REPRODUCE FAILED: {len(rep.failures)} check(s): " + "; ".join(rep.failures), flush=True)
        return 1
    print("REPRODUCE OK", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
