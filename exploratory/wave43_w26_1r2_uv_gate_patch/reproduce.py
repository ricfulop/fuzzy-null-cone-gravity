"""Reproduce and check every record of the W43-W26-1R2 lane (single-threaded, local CPU only).

    python reproduce.py --check               every check below (a few CPU-minutes)
    python reproduce.py --check --pre-verdict  every check except the late files (verdict, manifest, mirror)
    python reproduce.py --full                --check, then a fresh fuzz run compared byte for byte with
                                              results/fuzz.json (about 15-30 CPU-minutes)

Run from the lane directory in the environment named in report.md (python-flint 0.9.0, sympy, mpmath,
numpy, scipy, matplotlib, pytest; Lean 4.36.0).  Checks:
  1. design_gate.json and verdict.py, in the lane and in the mirror, equal their bytes at the freeze commit;
  2. the frozen verdict.py self-test passes;
  3. each generator re-runs in --check mode and must reproduce its committed record byte for byte
     (static checks, boundary table, X26 replays, W26-1R rows, mutants, Lean source and verifier,
     figures, figure record, hygiene);
  4. the fuzz record has the frozen seeds and sizes and every check true (re-run only with --full);
  5. pytest -W error -p no:cacheprovider gives the counts in results/pytest.json;
  6. (not with --pre-verdict) the scope invariants, patch checks and deliverables recomputed now give
     the committed verdict_inputs.json, deliverables.json, verdict.json and amendment_01.json; the
     report states that verdict; every lane file matches results/manifest.json; diff -r between the
     lane and its mirror is empty.
"""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

GENERATORS = [
    ("static_checks", "static_checks.py"), ("boundary_table", "boundary_table.py"), ("replay_x26", "replay_x26.py"),
    ("w26_rows", "w26_rows.py"), ("mutants", "mutants.py"), ("make_lean", "make_lean.py"),
    ("lean_verify", "lean_verify.py"), ("make_figures", "make_figures.py"), ("figure_check", "figure_check.py"),
    ("hygiene", "hygiene.py"),
]


def run_py(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, "-B", *args], cwd=LANE, env=W.child_env(), capture_output=True, text=True,
                          timeout=7200)


def check_freeze() -> bool:
    ok = True
    for name in ("design_gate.json", "verdict.py"):
        frozen = W.blob(W.FREEZE_COMMIT, f"{W.LANE_REL}/{name}")
        ok &= (LANE / name).read_bytes() == frozen
        mirror = W.REPO / W.MIRROR_REL / name
        ok &= mirror.exists() and mirror.read_bytes() == W.blob(W.FREEZE_COMMIT, f"{W.MIRROR_REL}/{name}") == frozen
    return ok


def check_selftest() -> bool:
    proc = run_py(["verdict.py", "--selftest"])
    return proc.returncode == 0


def check_fuzz_record() -> bool:
    gate = W.load_strict_json(LANE / "design_gate.json")["fuzz"]["generators"]
    fz = W.load_strict_json(W.RESULTS / "fuzz.json")
    return (fz["seeds"] == {"w26_1r_replay": gate["w26_1r_replay"]["seed"], "boundary": gate["boundary"]["seed"],
                            "isolated": gate["isolated"]["seed"]}
            and fz["w26_1r_replay"]["cases"] == gate["w26_1r_replay"]["cases"]
            and fz["boundary"]["cases"] == gate["boundary"]["cases"]
            and fz["isolated"]["cases"] >= gate["isolated"]["cases"]
            and all(v is True for v in fz["checks"].values()))


def check_pytest() -> bool:
    import finalize as F  # noqa: PLC0415 - shares the pytest runner and parser
    return F.run_pytest() == W.load_strict_json(W.RESULTS / "pytest.json")


def check_late() -> dict[str, bool]:
    import finalize as F  # noqa: PLC0415
    late = F.compute(reproduce_pass=True)
    out = {}
    for name, doc in late.items():
        out[f"late:{name}"] = (W.RESULTS / name).read_text(encoding="utf-8") == W.dump_strict_json(doc)
    verdict = W.load_strict_json(W.RESULTS / "verdict.json")["verdict"]
    out["report_states_frozen_verdict"] = f"Frozen verdict: {verdict}" in (LANE / "report.md").read_text(encoding="utf-8")
    out["manifest"] = (W.RESULTS / "manifest.json").read_text(encoding="utf-8") == W.dump_strict_json(F.manifest())
    out["mirror_diff_empty"] = F.mirror_identical()
    return out


def main(argv: list[str]) -> int:
    if not ({"--check", "--full"} & set(argv)):
        print(__doc__)
        return 2
    results: dict[str, bool] = {"freeze_bytes": check_freeze(), "verdict_selftest": check_selftest()}
    for name, script in GENERATORS:
        proc = run_py([script, "--check"])
        results[name] = proc.returncode == 0
        if proc.returncode != 0:
            print(f"--- {name} ---\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}")
    results["fuzz_record"] = check_fuzz_record()
    results["pytest_counts"] = check_pytest()
    if "--pre-verdict" not in argv:
        results.update(check_late())
    if "--full" in argv:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "fuzz.json"
            proc = run_py(["fuzz_gate.py", "--out", str(out)])
            results["fuzz_rerun_byte_identical"] = (proc.returncode == 0 and out.exists()
                                                    and out.read_bytes() == (W.RESULTS / "fuzz.json").read_bytes())
    for k, v in results.items():
        print(f"{'PASS' if v else 'FAIL'}  {k}")
    passed = sum(results.values())
    print(f"reproduce {'--full' if '--full' in argv else '--check'}"
          f"{' --pre-verdict' if '--pre-verdict' in argv else ''}: {passed}/{len(results)} checks pass")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
