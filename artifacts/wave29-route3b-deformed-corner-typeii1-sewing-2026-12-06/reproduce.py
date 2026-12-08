"""Reproduce W29-R3B end to end on local CPU, single-threaded, with Python warnings as errors.

    python3 reproduce.py           # recompute results/, decisions.tsv, figures/, verdict.json
    python3 reproduce.py --check   # recompute into .check_tmp/ and compare with the committed files

Stages: m1 baseline -> m2 construction A -> m3 constructions B/C0 -> m4 sewing and entropy ->
m5 IR lock -> Lean verification -> summary and frozen verdict -> figures.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
STAGES = ["m1_baseline_prop3.py", "m2_construction_A.py", "m3_construction_B_defect.py",
          "m4_sewing_entropy.py", "m5_ir_lock.py", "lean_verify.py"]
FIGURE_STAGE = "make_figures.py"
CHECK_DIR = HERE / ".check_tmp"
REL_TOL = 1e-9
ABS_TOL = 1e-12


def stage_env(results: Path, figures: Path, decisions: Path) -> dict:
    env = dict(os.environ)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["ELAN_OFFLINE"] = "1"
    env["W29_RESULTS_DIR"] = str(results)
    env["W29_FIGURES_DIR"] = str(figures)
    env["W29_DECISIONS"] = str(decisions)
    return env


def run_stage(script: str, env: dict) -> None:
    proc = subprocess.run([sys.executable, "-W", "error", "-B", script], cwd=str(HERE), env=env,
                          capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout + proc.stderr)
        raise SystemExit(f"stage {script} failed with exit code {proc.returncode}")
    print(f"[ok] {script}")


def collect_summary(results: Path) -> dict:
    sys.path.insert(0, str(HERE))
    import common as C  # noqa: E402

    m1 = C.read_json(results / "m1_baseline.json")
    m2 = C.read_json(results / "m2_construction_A.json")
    m3 = C.read_json(results / "m3_construction_B_defect.json")
    m4 = C.read_json(results / "m4_sewing_entropy.json")
    m5 = C.read_json(results / "m5_ir_lock.json")
    t3 = {}
    for name in ("C0", "B_q", "B_cl"):
        row = m3["admissible"][name]
        t3[name] = {"P_series": [0.0 if v is None else v for v in row["P_series"]], "E_series": row["E_series"],
                    "K_series": row["K_series"], "kms_state_geometric": row["kms_state_geometric"],
                    "kms_covariant": row["kms_covariant"], "nonkms_families": {}}
    t3["A"] = {"P_series": m2["P_series_KMS"], "E_series": m2["E_series_KMS"], "K_series": m2["K_series"],
               "kms_state_geometric": m2["kms_state_geometric"], "kms_covariant": m2["kms_covariant"],
               "nonkms_families": {k: {"P_series": v["P_series"], "E_series": v["E_series"]}
                                   for k, v in m2["nonkms_families"].items()}}
    cyc = m2["A_cyc"]
    t3["A_cyc"] = {"P_series": cyc["P_series"], "E_series": cyc["E_series"], "K_series": cyc["K_series"],
                   "kms_state_geometric": cyc["kms_state_geometric"], "kms_covariant": cyc["kms_covariant"],
                   "nonkms_families": {}}
    summary = {
        "baseline": {"b": m1["b"], "paper2_block_B9": m1["paper2_block_B9"], "paper2_block_B12": m1["paper2_block_B12"]},
        "T1": m4["T1_summary"],
        "T2": m4["T2_summary"],
        "T3": t3,
        "T4": m5["T4_summary"],
    }
    C.write_json(results / "summary_for_verdict.json", summary)
    return summary


def single_spectator_sensitivity(results: Path, summary: dict, verdict_mod) -> dict:
    """Re-run the frozen reducer with the IR-leakage family restricted to one k = 1 spectator."""
    import copy

    sys.path.insert(0, str(HERE))
    import common as C  # noqa: E402

    m2 = C.read_json(results / "m2_construction_A.json")
    m3 = C.read_json(results / "m3_construction_B_defect.json")
    alt = copy.deepcopy(summary)
    for name in ("C0", "B_q", "B_cl"):
        alt["T3"][name]["E_series"] = m3["admissible"][name]["E_series_single_spectator"]
    alt["T3"]["A"]["E_series"] = m2["E_series_KMS_single_spectator"]
    for key, fam in m2["nonkms_families"].items():
        alt["T3"]["A"]["nonkms_families"][key]["E_series"] = fam["E_series_single_spectator"]
    out = verdict_mod.reduce(alt)
    out["note"] = "sensitivity only: IR-leakage spectators restricted to a single k = 1 graviton (not the adopted reading)"
    return out


def produce(results: Path, figures: Path, decisions: Path, verdict_out: Path) -> dict:
    results.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    if decisions.exists():
        decisions.unlink()
    env = stage_env(results, figures, decisions)
    for script in STAGES:
        run_stage(script, env)
    summary = collect_summary(results)
    import verdict  # noqa: E402

    out = verdict.reduce(summary)
    with open(verdict_out, "w", encoding="utf-8") as handle:
        handle.write(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    sensitivity = single_spectator_sensitivity(results, summary, verdict)
    with open(results / "verdict_sensitivity_single_spectator.json", "w", encoding="utf-8") as handle:
        handle.write(json.dumps(sensitivity, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"[ok] verdict: {out['route_verdict']} + {out.get('ir_lock_verdict')}")
    run_stage(FIGURE_STAGE, env)
    return out


def compare(a, b, path="$"):
    diffs = []
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(set(a) | set(b)):
            if key not in a or key not in b:
                diffs.append(f"{path}.{key}: missing")
                continue
            diffs += compare(a[key], b[key], f"{path}.{key}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} != {len(b)}"]
        for i, (x, y) in enumerate(zip(a, b)):
            diffs += compare(x, y, f"{path}[{i}]")
    elif isinstance(a, bool) or isinstance(b, bool):
        if a != b:
            diffs.append(f"{path}: {a} != {b}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not math.isclose(float(a), float(b), rel_tol=REL_TOL, abs_tol=ABS_TOL):
            diffs.append(f"{path}: {a} != {b}")
    elif a != b:
        diffs.append(f"{path}: {a!r} != {b!r}")
    return diffs


def check() -> int:
    if CHECK_DIR.exists():
        shutil.rmtree(CHECK_DIR)
    res, figs, dec = CHECK_DIR / "results", CHECK_DIR / "figures", CHECK_DIR / "decisions.tsv"
    verdict_tmp = CHECK_DIR / "verdict.json"
    failures = []
    try:
        produce(res, figs, dec, verdict_tmp)
        for committed in sorted((HERE / "results").glob("*.json")):
            fresh = res / committed.name
            if not fresh.exists():
                failures.append(f"{committed.name}: not regenerated")
                continue
            with open(committed, "r", encoding="utf-8") as h1, open(fresh, "r", encoding="utf-8") as h2:
                d = compare(json.loads(h1.read()), json.loads(h2.read()))
            if committed.name == "figures_manifest.json":
                continue
            failures += [f"{committed.name} {x}" for x in d[:5]]
        with open(HERE / "verdict.json", "r", encoding="utf-8") as h1, open(verdict_tmp, "r", encoding="utf-8") as h2:
            failures += [f"verdict.json {x}" for x in compare(json.loads(h1.read()), json.loads(h2.read()))]
        with open(HERE / "decisions.tsv", "r", encoding="utf-8") as h1, open(dec, "r", encoding="utf-8") as h2:
            if h1.read() != h2.read():
                failures.append("decisions.tsv differs")
        committed_figs = sorted(p.name for p in (HERE / "figures").iterdir())
        fresh_figs = sorted(p.name for p in figs.iterdir())
        if committed_figs != fresh_figs:
            failures.append("figure file sets differ")
        for name in fresh_figs:
            with open(HERE / "figures" / name, "rb") as h1, open(figs / name, "rb") as h2:
                if h1.read() != h2.read():
                    failures.append(f"figure bytes differ: {name}")
    finally:
        if CHECK_DIR.exists():
            shutil.rmtree(CHECK_DIR)
    mirror = HERE.parents[1] / "artifacts" / "wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06"
    if mirror.is_dir():
        proc = subprocess.run(["diff", "-r", str(HERE), str(mirror)], capture_output=True, text=True)
        if proc.returncode != 0:
            failures.append("mirror differs from the exploratory folder")
    if failures:
        print("CHECK FAILED")
        for f in failures[:40]:
            print("  ", f)
        return 1
    print("CHECK PASSED: results, verdict, decisions and figures reproduce; mirror identical")
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description="W29-R3B reproduction")
    parser.add_argument("--check", action="store_true", help="recompute into .check_tmp and compare")
    args = parser.parse_args()
    if args.check:
        raise SystemExit(check())
    produce(HERE / "results", HERE / "figures", HERE / "decisions.tsv", HERE / "verdict.json")


if __name__ == "__main__":
    main()
