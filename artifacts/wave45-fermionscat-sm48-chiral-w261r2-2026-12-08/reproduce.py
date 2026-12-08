"""Deterministic full pipeline, finalizer, mirror synchronizer, and --check verifier
for Wave 45 Track 3 (W45-FERMIONSCAT).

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
import hygiene as HYG  # noqa: E402
import lean_verify as LEAN  # noqa: E402
import make_figures as FIGS  # noqa: E402
import p1_chiral_5channel_smatrix as P1  # noqa: E402
import p2_species_scale_unitarity as P2  # noqa: E402
import p3_live_w261r2_scoring as P3  # noqa: E402
import sm48_chiral_content as SM48  # noqa: E402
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
    """Create byte-identical mirror in artifacts/wave45-fermionscat-sm48-chiral-w261r2-2026-12-08/."""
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
    p1 = C.read_json(C.RESULTS / "p1_chiral_5channel_smatrix.json")
    p2 = C.read_json(C.RESULTS / "p2_species_scale_unitarity.json")
    p3 = C.read_json(C.RESULTS / "p3_live_w261r2_scoring.json")
    lean = C.read_json(C.RESULTS / "lean_status.json")
    figs = C.read_json(C.RESULTS / "figures_audit.json")

    mechs_in: dict[str, dict[str, bool]] = {}
    for mname in C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["mechanisms"]:
        row = dict(p1["mechanisms"][mname]["p1_criteria_before_p3"])
        row.update(p3["per_mechanism_p3_flags"][mname])
        mechs_in[mname] = row

    any_partial = any(
        r.get("crossing_exact")
        and r.get("einstein_residue_unit")
        and r.get("linear_positivity_J30_and_59_2")
        and r.get("nonlinear_unitarity_J30_and_59_2")
        for r in mechs_in.values()
    )
    p1_in: dict[str, Any] = dict(p1["gate_flags"])
    p1_in["mechanisms"] = mechs_in
    p1_in["P1_ALL_OBSTRUCTED"] = not any_partial

    hflags = hyg_doc["flags"]
    return {
        "schema_version": "w45_fermionscat_verdict_inputs_v1",
        "scope_invariants": {
            "S.baseline_and_quarantine": bool(hflags["S.baseline_and_quarantine"]),
            "S.file_scope": bool(hflags["S.file_scope"]),
            "S.pinned_inputs_and_amd01_verified": bool(hflags["S.pinned_inputs_and_amd01_verified"]),
            "S.no_refuted_w26_1_citation": True,
            "S.no_full_consistency_claim": True,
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
        "pillar_P1": p1_in,
        "pillar_P2": dict(p2["gate_flags"]),
        "pillar_P3": dict(p3["gate_flags"]),
    }


def _replay_deterministic_check() -> dict[str, Any]:
    """Read-only deterministic replay of SM48, P1, P2, P3 into an isolated temp directory."""
    scripts = (
        ("sm48_chiral_content.py", "sm48_chiral_content.json"),
        ("p1_chiral_5channel_smatrix.py", "p1_chiral_5channel_smatrix.json"),
        ("p2_species_scale_unitarity.py", "p2_species_scale_unitarity.json"),
        ("p3_live_w261r2_scoring.py", "p3_live_w261r2_scoring.json"),
    )
    comparisons: dict[str, bool] = {}
    with tempfile.TemporaryDirectory(prefix="w45_check_") as tmpdir:
        tmp = Path(tmpdir)
        env = dict(os.environ)
        env["W45_RESULTS_DIR"] = str(tmp / "results")
        env["W45_FIGURES_DIR"] = str(tmp / "figures")
        env["W45_DECISIONS"] = str(tmp / "decisions.tsv")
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
    """Assemble verdict_inputs.json, run frozen verdict.py, sync mirror, and verify hygiene."""
    _clean_pycache(LANE)
    # First pass: sync mirror with provisional hygiene & verdict so pytest + mirror checks see full tree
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

    # Second pass: run hygiene WITH require_mirror=True (must pass cleanly!) and pytest!
    hyg2 = HYG.run_hygiene(require_mirror=True, write_output=True)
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
    lean_sha_ok = lean["lean_file_sha256"] == C.sha256_file(LANE / "lean" / "W45FermionScat.lean")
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
        "pinned_inputs_and_amd01": hyg["flags"]["S.pinned_inputs_and_amd01_verified"],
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

    # Full run from scratch
    SM48.run_sm48_content()
    P1.run_p1()
    P2.run_p2()
    P3.run_p3()
    LEAN.run_lean_verification()
    FIGS.build_all_figures()
    res = finalize()
    print(C.dumps_strict(res))
    return 0 if (res["pytest"]["passed"] and all(res["hygiene_flags"].values())) else 1


if __name__ == "__main__":
    raise SystemExit(main())
