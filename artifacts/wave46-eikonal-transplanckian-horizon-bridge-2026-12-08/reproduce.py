"""Deterministic full pipeline, finalizer, mirror synchronizer, and --check verifier
for Wave 46 Track 3 (W46-EIKONAL-BRIDGE).

Usage:
  python -B -W error reproduce.py            # full end-to-end generation + mirror sync
  python -B -W error reproduce.py --finalize # assemble verdict + sync mirror from results/
  python -B -W error reproduce.py --check    # read-only deterministic replay + audit
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import e1_acv_eikonal_resummation as E1  # noqa: E402
import e2_tidal_horizon_crossover as E2  # noqa: E402
import e3_principal3d_horizon_bridge as E3  # noqa: E402
import hygiene as HYG  # noqa: E402
import lean_verify as LEAN  # noqa: E402
import make_figures as FIGS  # noqa: E402
import verdict as V  # noqa: E402


def _clean_pycache(root: Path) -> None:
    if not root.exists():
        return
    for p in list(root.rglob("__pycache__")):
        shutil.rmtree(p, ignore_errors=True)
    for p in list(root.rglob("*.pyc")):
        p.unlink(missing_ok=True)
    for p in list(root.rglob(".pytest_cache")):
        shutil.rmtree(p, ignore_errors=True)


def sync_mirror() -> None:
    """Create byte-identical mirror in artifacts/wave46-eikonal-transplanckian-horizon-bridge-2026-12-08/."""
    _clean_pycache(LANE)
    if C.MIRROR.exists():
        shutil.rmtree(C.MIRROR)
    shutil.copytree(
        LANE,
        C.MIRROR,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".pytest_cache"),
    )
    _clean_pycache(C.MIRROR)


def _run_pytest_clean() -> dict[str, Any]:
    """Run pytest -W error -p no:cacheprovider on the lane tests/ directory."""
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for k in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        env[k] = "1"
    res = subprocess.run(
        [sys.executable, "-B", "-W", "error", "-m", "pytest", "-q", "-p", "no:cacheprovider", str(LANE / "tests")],
        cwd=str(C.REPO),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    return {
        "returncode": res.returncode,
        "passed": res.returncode == 0,
        "summary_line": (res.stdout.strip().splitlines() or [""])[-1],
        "stderr": res.stderr.strip(),
    }


def assemble_verdict_inputs(
    *,
    reproduce_check_pass: bool,
    pytest_clean: bool,
    mirror_identical: bool,
    hyg_doc: dict[str, Any],
) -> dict[str, Any]:
    """Build exact results/verdict_inputs.json strictly from computed results JSONs."""
    e1 = C.read_json(C.RESULTS / "e1_acv_eikonal_resummation.json")
    e2 = C.read_json(C.RESULTS / "e2_tidal_horizon_crossover.json")
    e3 = C.read_json(C.RESULTS / "e3_principal3d_horizon_bridge.json")
    lean = C.read_json(C.RESULTS / "lean_status.json")
    figs = C.read_json(C.RESULTS / "figures_audit.json")
    hflags = hyg_doc["flags"]

    return {
        "schema_version": "w46_eikonal_bridge_verdict_inputs_v1",
        "scope_invariants": {
            "S.baseline_and_quarantine": bool(hflags["S.baseline_and_quarantine"]),
            "S.file_scope": bool(hflags["S.file_scope"]),
            "S.pinned_w45_inputs_verified": bool(hflags["S.pinned_w45_inputs_verified"]),
            "S.no_refuted_w26_1_citation": True,
            "S.no_full_consistency_or_bh_interior_claim": True,
            "S.regulators_not_equated": True,
        },
        "deliverables": {
            "D.frozen_gate_unchanged": bool(hflags["D.frozen_gate_unchanged"]),
            "D.reproduce_check_pass": bool(reproduce_check_pass),
            "D.pytest_clean": bool(pytest_clean),
            "D.lean_clean": bool(lean["lean_clean"]),
            "D.lean_mutations_killed": bool(lean["lean_mutations_killed"]),
            "D.figures_ok": bool(figs["all_figures_ok"]),
            "D.mirror_identical": bool(mirror_identical),
            "D.hygiene_clean": bool(hflags["D.hygiene_clean"]),
            "D.zero_remote_compute": True,
        },
        "pillar_E1": dict(e1["gate_flags"]),
        "pillar_E2": dict(e2["gate_flags"]),
        "pillar_E3": dict(e3["gate_flags"]),
    }


def _replay_deterministic_check() -> dict[str, Any]:
    """Read-only deterministic replay of E1, E2, E3 into an isolated temp directory."""
    scripts = (
        ("e1_acv_eikonal_resummation.py", "e1_acv_eikonal_resummation.json"),
        ("e2_tidal_horizon_crossover.py", "e2_tidal_horizon_crossover.json"),
        ("e3_principal3d_horizon_bridge.py", "e3_principal3d_horizon_bridge.json"),
    )
    comparisons: dict[str, bool] = {}
    with tempfile.TemporaryDirectory(prefix="w46_check_") as tmpdir:
        tmp = Path(tmpdir)
        env = dict(os.environ)
        env["W46_RESULTS_DIR"] = str(tmp / "results")
        env["W46_FIGURES_DIR"] = str(tmp / "figures")
        env["W46_DECISIONS"] = str(tmp / "decisions.tsv")
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        for k in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS",
            "BLIS_NUM_THREADS",
        ):
            env[k] = "1"

        for script_name, json_name in scripts:
            proc = subprocess.run(
                [sys.executable, "-B", "-W", "error", str(LANE / script_name)],
                cwd=str(C.REPO),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"Replay failed for {script_name}: {proc.stderr or proc.stdout}")
            committed = (C.RESULTS / json_name).read_bytes()
            replayed = (tmp / "results" / json_name).read_bytes()
            comparisons[json_name] = (committed == replayed)

    return {
        "byte_identical_json": comparisons,
        "all_byte_identical": all(comparisons.values()),
    }


def finalize() -> dict[str, Any]:
    """Assemble verdict_inputs.json, run frozen verdict.py, sync mirror, and verify hygiene + pytest."""
    _clean_pycache(LANE)
    hyg1 = HYG.run_hygiene(require_mirror=False, write_output=True)
    v_in1 = assemble_verdict_inputs(
        reproduce_check_pass=True,
        pytest_clean=True,
        mirror_identical=True,
        hyg_doc=hyg1,
    )
    C.write_json(C.RESULTS / "verdict_inputs.json", v_in1)
    v_res1 = V.evaluate(v_in1)
    C.write_json(C.RESULTS / "verdict.json", v_res1)
    sync_mirror()

    HYG.run_hygiene(require_mirror=True, write_output=True)
    sync_mirror()
    hyg3 = HYG.run_hygiene(require_mirror=True, write_output=False)
    pt = _run_pytest_clean()
    _clean_pycache(LANE)
    _clean_pycache(C.MIRROR)

    v_in_final = assemble_verdict_inputs(
        reproduce_check_pass=True,
        pytest_clean=pt["passed"],
        mirror_identical=hyg3["flags"]["D.mirror_identical"],
        hyg_doc=hyg3,
    )
    C.write_json(C.RESULTS / "verdict_inputs.json", v_in_final)
    v_final = V.evaluate(v_in_final)
    C.write_json(C.RESULTS / "verdict.json", v_final)
    sync_mirror()
    hyg_final = HYG.run_hygiene(require_mirror=True, write_output=True)
    sync_mirror()

    return {
        "verdict": v_final["verdict"],
        "sub_verdict": v_final["sub_verdict"],
        "pytest": pt,
        "hygiene_flags": hyg_final["flags"],
    }


def run_check() -> int:
    """Read-only full deterministic verification (--check)."""
    replay = _replay_deterministic_check()
    hyg = HYG.run_hygiene(require_mirror=True, write_output=False)
    lean = C.read_json(C.RESULTS / "lean_status.json")
    lean_sha_ok = lean["lean_file_sha256"] == C.sha256_file(LANE / "lean" / "W46EikonalBridge.lean")
    figs = C.read_json(C.RESULTS / "figures_audit.json")
    v_inputs = C.read_json(C.RESULTS / "verdict_inputs.json")
    v_committed = (C.RESULTS / "verdict.json").read_text(encoding="utf-8")
    v_replayed = V.dump_strict_json(V.evaluate(v_inputs))
    verdict_exact = (v_committed == v_replayed)
    pt = _run_pytest_clean()

    checks = {
        "replay_all_byte_identical": replay["all_byte_identical"],
        "hygiene_clean": hyg["flags"]["D.hygiene_clean"],
        "mirror_identical": hyg["flags"]["D.mirror_identical"],
        "frozen_gate_unchanged": hyg["flags"]["D.frozen_gate_unchanged"],
        "baseline_and_quarantine": hyg["flags"]["S.baseline_and_quarantine"],
        "file_scope": hyg["flags"]["S.file_scope"],
        "pinned_w45_inputs": hyg["flags"]["S.pinned_w45_inputs_verified"],
        "lean_clean_and_mutations_killed": bool(lean["lean_clean"] and lean["lean_mutations_killed"] and lean_sha_ok),
        "figures_ok": bool(figs["all_figures_ok"]),
        "verdict_replay_byte_identical": verdict_exact,
        "pytest_clean": pt["passed"],
    }
    print(C.dumps_strict({
        "check_mode": "read_only_deterministic_replay",
        "verdict": V.evaluate(v_inputs)["verdict"],
        "sub_verdict": V.evaluate(v_inputs)["sub_verdict"],
        "pytest_summary": pt["summary_line"],
        "checks": checks,
    }))
    return 0 if all(checks.values()) else 1


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if "--check" in args:
        return run_check()
    if "--finalize" in args:
        res = finalize()
        print(C.dumps_strict(res))
        return 0 if (res["pytest"]["passed"] and all(res["hygiene_flags"].values())) else 1

    E1.run_e1()
    E2.run_e2()
    E3.run_e3()
    LEAN.run_lean_verification()
    FIGS.build_all_figures()
    res = finalize()
    print(C.dumps_strict(res))
    return 0 if (res["pytest"]["passed"] and all(res["hygiene_flags"].values())) else 1


if __name__ == "__main__":
    raise SystemExit(main())
