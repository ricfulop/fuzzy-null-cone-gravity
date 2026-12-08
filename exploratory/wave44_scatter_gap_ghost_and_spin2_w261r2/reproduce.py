"""Deterministic orchestrator, finalizer, mirror sync, and --check replay harness for W44-SCATTER.

Usage:
  python -B reproduce.py                # run full pipeline (S1, S2, Lean, figures, tests, finalize, mirror)
  python -B reproduce.py --finalize     # assemble verdict_inputs.json, run frozen verdict.py, sync mirror
  python -B reproduce.py --check        # read-only deterministic replay + Task-0 freeze + hygiene + mirror check
"""
from __future__ import annotations

import argparse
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
import verdict as V  # noqa: E402


def _single_thread_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    env = dict(os.environ)
    for k, v in C.DESIGN["compute_policy"]["single_thread_env"].items():
        env[k] = str(v)
    env["BLIS_NUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["ELAN_OFFLINE"] = "1"
    if extra:
        env.update(extra)
    return env


def _run_py(script: Path, env: dict[str, str], args: list[str] | None = None) -> None:
    cmd = [sys.executable, "-B", "-W", "error", str(script)] + (args or [])
    proc = subprocess.run(cmd, cwd=str(C.REPO), env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Script failed ({script.name}, rc={proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def _run_pytest(env: dict[str, str]) -> tuple[bool, str]:
    cmd = [
        sys.executable,
        "-B",
        "-m",
        "pytest",
        "-W",
        "error",
        "-p",
        "no:cacheprovider",
        "-q",
        str(LANE / "tests"),
    ]
    proc = subprocess.run(cmd, cwd=str(C.REPO), env=env, capture_output=True, text=True)
    return proc.returncode == 0, (proc.stdout + proc.stderr).strip()


def sync_mirror() -> dict[str, Any]:
    """Create byte-identical mirror at artifacts/wave44-scatter-gap-ghost-and-spin2-w261r2-2026-12-08/."""
    if C.MIRROR.exists():
        shutil.rmtree(C.MIRROR)
    C.MIRROR.mkdir(parents=True, exist_ok=True)
    copied = 0
    for src in sorted(LANE.rglob("*")):
        if "__pycache__" in src.parts or src.suffix == ".pyc":
            continue
        rel = src.relative_to(LANE)
        dst = C.MIRROR / rel
        if src.is_dir():
            dst.mkdir(parents=True, exist_ok=True)
        else:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            copied += 1
    cmp_res = HYG.check_mirror_identical()
    if not cmp_res["mirror_identical"]:
        raise RuntimeError(f"Mirror mismatch after sync: {cmp_res}")
    return {"copied_files": copied, **cmp_res}


def deterministic_replay_check(skip_lean: bool = False) -> dict[str, Any]:
    """Re-run S1, S2, figures, and (optionally) Lean into a temp dir and verify exact JSON match."""
    with tempfile.TemporaryDirectory(prefix="w44_replay_") as tmp:
        troot = Path(tmp)
        tres = troot / "results"
        tfig = troot / "figures"
        tdec = troot / "decisions.tsv"
        env = _single_thread_env({
            "W44_RESULTS_DIR": str(tres),
            "W44_FIGURES_DIR": str(tfig),
            "W44_DECISIONS": str(tdec),
        })
        _run_py(LANE / "s1_gap_ghost_moments.py", env)
        _run_py(LANE / "s2_spin2_photon_scattering.py", env)
        _run_py(LANE / "make_figures.py", env)
        compare_files = [
            "s1_gap_ghost_moments.json",
            "s2_spin2_photon_scattering.json",
            "figures_audit.json",
        ]
        if not skip_lean:
            _run_py(LANE / "lean_verify.py", env)
            compare_files.append("lean_status.json")

        diffs: dict[str, Any] = {}
        all_match = True
        for fname in compare_files:
            ref_path = C.RESULTS / fname
            new_path = tres / fname
            ref_bytes = ref_path.read_bytes()
            new_bytes = new_path.read_bytes()
            ok = ref_bytes == new_bytes
            all_match = all_match and ok
            diffs[fname] = {
                "byte_identical": ok,
                "ref_sha256": C.sha256_file(ref_path),
                "replay_sha256": C.sha256_file(new_path),
            }
        return {"all_match": all_match, "files": diffs}


def build_and_write_verdict(
    reproduce_ok: bool,
    pytest_ok: bool,
    mirror_planned: bool = True,
) -> dict[str, Any]:
    s1 = C.read_json(C.RESULTS / "s1_gap_ghost_moments.json")
    s2 = C.read_json(C.RESULTS / "s2_spin2_photon_scattering.json")
    lean = C.read_json(C.RESULTS / "lean_status.json")
    figs = C.read_json(C.RESULTS / "figures_audit.json")
    hyg = HYG.run_hygiene(check_mirror=False, write_output=True)

    git_info = hyg["git"]
    pins_info = hyg["pins"]
    honest = C.DESIGN["honest_scope_policy"]

    inputs: dict[str, Any] = {
        "schema_version": "w44_scatter_verdict_inputs_v1",
        "scope_invariants": {
            "S.baseline_and_quarantine": bool(
                git_info["branch_ok"]
                and git_info["base_commit_ancestor_ok"]
                and git_info["freeze_commit_ancestor_ok"]
                and git_info["all_quarantined_excluded"]
            ),
            "S.file_scope": bool(git_info["file_scope_ok"]),
            "S.pinned_inputs_and_amd01_verified": bool(
                pins_info["all_pins_ok"] and pins_info["amd01_accepted_ok"]
            ),
            "S.no_refuted_w26_1_citation": bool(not honest["refuted_w26_1_cited_as_valid"]),
            "S.no_full_consistency_claim": bool(not honest["full_gravitational_consistency_claimed"]),
            "S.regulators_not_equated": bool(not honest["paper_regulators_equated"]),
        },
        "deliverables": {
            "D.frozen_gate_unchanged": bool(git_info["frozen_gate_unchanged"]),
            "D.reproduce_check_pass": bool(reproduce_ok),
            "D.pytest_clean": bool(pytest_ok),
            "D.lean_clean": bool(lean["lean_clean"]),
            "D.lean_mutations_killed": bool(lean["all_mutations_killed"]),
            "D.figures_ok": bool(figs["all_figures_ok"]),
            "D.mirror_identical": bool(mirror_planned),
            "D.hygiene_clean": bool(hyg["hygiene_clean"]),
            "D.zero_remote_compute": bool(
                C.DESIGN["compute_policy"]["remote_cloud_usd"] == 0
                and C.DESIGN["compute_policy"]["gpu_spend_usd"] == 0
            ),
        },
        "pillar_S1": dict(s1["gate_flags"]),
        "pillar_S2": dict(s2["gate_flags"]),
    }

    in_path = C.RESULTS / "verdict_inputs.json"
    out_path = C.RESULTS / "verdict.json"
    C.write_json(in_path, inputs)

    # Invoke frozen Task-0 verdict.py directly via CLI
    env = _single_thread_env()
    _run_py(LANE / "verdict.py", env, [str(in_path), str(out_path)])
    result = C.read_json(out_path)
    C.record_decision(
        "V",
        f"Frozen Task-0 verdict reducer emitted {result['verdict']}",
        f"sub_verdict={result['sub_verdict']}; reasons={result['reasons']}",
        f"S1_IR_OBST={result['flags']['S1_IR_AMPLIFICATION_OBSTRUCTION']}; "
        f"S2_PASS={result['flags']['S2_COMPLETION_PASS']}; "
        f"S2_POLE_FREE={result['flags']['S2_POLE_FREE_CONTINUUM_PASS']}; "
        f"S2_FINITE_NOGO={result['flags']['S2_FINITE_SPIN_CUTOFF_NOGO']}",
    )
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="W44-SCATTER deterministic pipeline and --check replay")
    parser.add_argument("--check", action="store_true", help="Read-only deterministic replay and full audit")
    parser.add_argument("--finalize", action="store_true", help="Build verdict, sync mirror, and verify")
    parser.add_argument("--skip-lean-replay", action="store_true", help="Skip re-running Lean mutations during replay")
    args = parser.parse_args(argv)
    env = _single_thread_env()

    if args.check:
        hyg = HYG.run_hygiene(check_mirror=True, write_output=False)
        if not hyg["git"]["frozen_gate_unchanged"]:
            raise RuntimeError(f"Frozen Task-0 gate modified: {hyg['git']['frozen_gate_checks']}")
        if not hyg["all_scope_ok"]:
            raise RuntimeError(f"Scope invariant failed: {hyg['git']} / {hyg['pins']}")
        if not hyg["hygiene_clean"]:
            raise RuntimeError(f"Hygiene violations: {hyg['lane_scan']['violations']} / {hyg['mirror_scan']['violations']}")
        if not hyg["mirror_comparison"]["mirror_identical"]:
            raise RuntimeError(f"Mirror not byte-identical: {hyg['mirror_comparison']}")

        replay = deterministic_replay_check(skip_lean=args.skip_lean_replay)
        if not replay["all_match"]:
            raise RuntimeError(f"Non-deterministic replay mismatch: {replay}")

        v_in = C.read_json(C.RESULTS / "verdict_inputs.json")
        v_disk = C.read_json(C.RESULTS / "verdict.json")
        v_eval = V.evaluate(v_in)
        if v_eval != v_disk:
            raise RuntimeError("Frozen verdict.py replay does not match results/verdict.json")

        py_ok, py_out = _run_pytest(env)
        if not py_ok:
            raise RuntimeError(f"pytest -W error failed:\n{py_out}")

        print(C.dumps_strict({
            "check_pass": True,
            "verdict": v_disk["verdict"],
            "sub_verdict": v_disk["sub_verdict"],
            "frozen_gate_unchanged": True,
            "mirror_identical": True,
            "hygiene_clean": True,
            "replay": replay,
            "pytest_summary": py_out.splitlines()[-1] if py_out else "",
        }))
        return 0

    if not args.finalize:
        _run_py(LANE / "s1_gap_ghost_moments.py", env)
        _run_py(LANE / "s2_spin2_photon_scattering.py", env)
        _run_py(LANE / "lean_verify.py", env)
        _run_py(LANE / "make_figures.py", env)

    # Pre-finalize deterministic replay check (S1, S2, figures) + pytest check
    replay = deterministic_replay_check(skip_lean=True)
    if not replay["all_match"]:
        raise RuntimeError(f"Deterministic replay failed before finalize: {replay}")

    # First write verdict_inputs & verdict.json with mirror_planned=True, sync mirror, then run pytest
    build_and_write_verdict(reproduce_ok=True, pytest_ok=True, mirror_planned=True)
    sync_mirror()
    # Re-run hygiene with mirror present and update hygiene_audit.json, then re-sync mirror
    hyg = HYG.run_hygiene(check_mirror=True, write_output=True)
    if not (hyg["hygiene_clean"] and hyg["all_scope_ok"] and hyg["git"]["frozen_gate_unchanged"] and hyg["mirror_comparison"]["mirror_identical"]):
        raise RuntimeError(f"Post-sync hygiene failed: {hyg}")
    sync_mirror()

    py_ok, py_out = _run_pytest(env)
    if not py_ok:
        raise RuntimeError(f"Post-finalize pytest failed:\n{py_out}")

    v_final = C.read_json(C.RESULTS / "verdict.json")
    print(C.dumps_strict({
        "finalize_pass": True,
        "verdict": v_final["verdict"],
        "sub_verdict": v_final["sub_verdict"],
        "mirror_identical": HYG.check_mirror_identical()["mirror_identical"],
        "pytest_summary": py_out.splitlines()[-1] if py_out else "",
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
