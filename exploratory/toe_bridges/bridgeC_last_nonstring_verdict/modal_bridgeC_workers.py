#!/usr/bin/env python3
"""Parallel CPU-only Modal workers for Prong 1A (n_exact = 3, 4, 5 across all 4 regimes).

Strict invariants:
  - Pure CPU workers (NO GPUs).
  - Every Modal function capped at timeout <= 1500s (<= 1800s hard cap).
  - Local Positive Control Gate (--smoke --levels 3,4) MUST pass before invoking Modal.
  - Zero imports from scratch/; only mounts bridgeC, moonshot2, and sprint2_nonklt_5pt.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path
from typing import Any, Dict, Tuple

import modal

REMOTE_ROOT = "/work"
REMOTE_MS2 = f"{REMOTE_ROOT}/exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth"
REMOTE_S2_5PT = f"{REMOTE_ROOT}/exploratory/nonstring_4d_graviton/sprint2_nonklt_5pt"
REMOTE_BRIDGEC = f"{REMOTE_ROOT}/exploratory/toe_bridges/bridgeC_last_nonstring_verdict"

base_image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("numpy==2.2.3", "scipy==1.15.2", "mpmath==1.3.0", "sympy==1.13.3")
    .env({"OPENBLAS_NUM_THREADS": "16", "OMP_NUM_THREADS": "16", "MKL_NUM_THREADS": "16"})
)

if modal.is_local():
    _CODE_DIR = Path(__file__).resolve().parent
    _REPO_ROOT = _CODE_DIR.parents[2]
    _S2_5PT = _REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "sprint2_nonklt_5pt"
    _MS2 = _REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "moonshot2_regime2_finitewidth"
    image = (
        base_image
        .add_local_dir(str(_S2_5PT), remote_path=REMOTE_S2_5PT, ignore=["__pycache__", "*.png", "*.pdf", "*.svg"])
        .add_local_dir(str(_MS2), remote_path=REMOTE_MS2, ignore=["__pycache__", "*.png", "*.pdf", "*.svg"])
        .add_local_dir(
            str(_CODE_DIR),
            remote_path=REMOTE_BRIDGEC,
            ignore=["__pycache__", ".pytest_cache", "figures", "*.png", "*.pdf", "*.svg"],
        )
    )
else:
    image = base_image

app = modal.App("bridgeC-last-nonstring-cpu-workers")


def _setup_remote_paths() -> None:
    for p in (REMOTE_BRIDGEC, REMOTE_MS2, REMOTE_S2_5PT):
        if p not in sys.path:
            sys.path.insert(0, p)


@app.function(image=image, cpu=8.0, memory=16384, timeout=900, retries=0)
def build_level_targets_remote(
    n_exact: int,
    families: Tuple[str, ...],
) -> Dict[str, Any]:
    """Generate deterministic multi-level kinematics and all 4-pt target vectors once per n_exact."""
    _setup_remote_paths()
    import prong1a_multilevel_cauchy as p1a

    n_max_cauchy = 44 if n_exact <= 3 else (56 if n_exact == 4 else 64)
    dt_e = 2 if n_exact <= 4 else 1
    dt_o = 2 if n_exact <= 4 else 1
    nw_low = 200 if n_exact <= 3 else 220
    nw_top = 240 if n_exact <= 3 else (300 if n_exact == 4 else 380)

    t0 = time.time()
    dataset = p1a.generate_kinematic_dataset(
        n_exact=n_exact, nw_low=nw_low, nw_top=nw_top, nw_ho_lvl=180
    )
    targets = p1a.compute_target_vectors(dataset, families)
    return {
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "dt_e": dt_e,
        "dt_o": dt_o,
        "dataset": dataset,
        "targets": targets,
        "build_sec": round(time.time() - t0, 2),
    }


@app.function(image=image, cpu=16.0, memory=65536, timeout=1500, retries=0)
def evaluate_regime_remote(
    bundle: Dict[str, Any],
    regime: str,
    families: Tuple[str, ...],
) -> Tuple[int, str, Dict[str, Any]]:
    """Assemble Regime matrix, run QR+SVD factorization once, and score all targets + combinations."""
    _setup_remote_paths()
    import prong1a_multilevel_cauchy as p1a

    n_exact = int(bundle["n_exact"])
    res = p1a.evaluate_regime(
        regime=regime,
        n_exact=n_exact,
        dataset=bundle["dataset"],
        targets=bundle["targets"],
        families=families,
        n_max_cauchy=int(bundle["n_max_cauchy"]),
        dt_e=int(bundle["dt_e"]),
        dt_o=int(bundle["dt_o"]),
        run_combos=all(f in families for f in p1a.CANDIDATE_FAMILIES),
    )
    return n_exact, regime, res


@app.local_entrypoint()
def main(
    levels: str = "3,4,5",
    out: str = "prong1a_multilevel_cauchy_results.json",
) -> None:
    _code_dir = str(Path(__file__).resolve().parent)
    if _code_dir not in sys.path:
        sys.path.insert(0, _code_dir)
    import common_bridgeC as cb
    import prong1a_multilevel_cauchy as p1a

    lvl_list = [int(x.strip()) for x in levels.split(",") if x.strip()]
    families = p1a.ALL_FAMILIES
    regimes = p1a.ALL_REGIMES

    t0 = time.time()
    cb.ensure_out_dirs()
    print(f"[Modal Bridge C] Building kinematics + target vectors for levels={lvl_list}...", flush=True)
    bundles = list(
        build_level_targets_remote.starmap([(n_ex, families) for n_ex in lvl_list])
    )
    bundle_by_lvl = {int(b["n_exact"]): b for b in bundles}
    for n_ex, b in sorted(bundle_by_lvl.items()):
        print(f"  [n_exact={n_ex}] targets ready in {b['build_sec']}s", flush=True)

    jobs = [(bundle_by_lvl[n_ex], reg, families) for n_ex in lvl_list for reg in regimes]
    print(f"[Modal Bridge C] Launching {len(jobs)} parallel 16-vCPU/64GB workers (timeout=1500s)...", flush=True)
    worker_results = list(evaluate_regime_remote.starmap(jobs))

    out_levels: Dict[str, Any] = {}
    for n_ex in lvl_list:
        b = bundle_by_lvl[n_ex]
        out_levels[f"n_exact={n_ex}"] = {
            "n_exact": n_ex,
            "n_max_cauchy": b["n_max_cauchy"],
            "dt_e": b["dt_e"],
            "dt_o": b["dt_o"],
            "build_targets_sec": b["build_sec"],
            "regimes": {},
        }
    for n_ex, reg, reg_res in worker_results:
        out_levels[f"n_exact={n_ex}"]["regimes"][reg] = reg_res

    gate_passed = True
    gate_details: Dict[str, Any] = {}
    for lvl_key, lvl_data in out_levels.items():
        fd = lvl_data["regimes"].get("FullDegen_AllowN1", {}).get("families", {}).get("VS_minus_EH", {})
        if not fd:
            gate_passed = False
            continue
        rc10 = fd["by_rcond"].get("rc_1e-10", next(iter(fd["by_rcond"].values())))
        gate_details[lvl_key] = rc10["overall_max_rel"]
        if int(lvl_data["n_exact"]) >= 4 and rc10["overall_max_rel"] >= 1e-3:
            gate_passed = False

    payload = {
        "mode": "modal_parallel_cpu",
        "elapsed_wall_sec": round(time.time() - t0, 2),
        "positive_control_gate_lt_1e3": gate_passed,
        "positive_control_gate_max_rel_by_level": gate_details,
        "levels": out_levels,
    }
    out_path = cb.save_json(out, payload)
    cb.append_decision(
        phase="Prong1A",
        decision="Executed Modal parallel CPU multi-level (n=3,4,5) Cauchy bootstrap with simultaneous D_{n,m}=D_{m,n} and SpinCap",
        why="Close Moonshot 2 tail & multi-level ambiguity across n=2..5 using symmetric D_{n,m}=D_{m,n}, SpinCap J<=2n-4, held-out n=4,5 generalization, and dual L_inf certificates",
        evidence=str(out_path),
        result=f"pos_gate={gate_passed}, wall_sec={payload['elapsed_wall_sec']}, levels={list(out_levels.keys())}",
    )
    print(f"\n[Modal Bridge C DONE in {payload['elapsed_wall_sec']}s] pos_gate={gate_passed} -> {out_path}", flush=True)
    if not gate_passed:
        raise SystemExit(2)
