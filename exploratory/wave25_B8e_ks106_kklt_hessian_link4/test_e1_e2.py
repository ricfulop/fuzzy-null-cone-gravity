"""Deterministic reproducibility and exact-Q theorem verification suite for B8e Tasks E1 & E2."""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from task_e1_b8d_intake_and_farkas_nogo import run_task_e1
from task_e2_worldsheet_vs_pfaffian_frontier import run_task_e2
from verdict import dumps_strict_json, loads_strict_json


def test_frozen_d00_files_byte_identical_to_freeze_commit() -> None:
    if not (REPO_ROOT / ".git").exists():
        return
    for fn in ("design_gate.json", "verdict.py", "test_gate.py"):
        old = subprocess.check_output(
            ["git", "show", f"17381ceb:exploratory/wave25_B8e_ks106_kklt_hessian_link4/{fn}"],
            cwd=str(REPO_ROOT),
        )
        assert old == (HERE / fn).read_bytes(), f"Frozen D00 file mutated: {fn}"


def test_e1_reproducible_and_384_exact_Q_duals_and_19dim_ker_q() -> None:
    committed_raw = (HERE / "results" / "e1_b8d_intake_and_farkas_nogo.json").read_text(encoding="utf-8")
    live = run_task_e1(write_output=False)
    assert dumps_strict_json(live) == committed_raw

    doc = loads_strict_json(committed_raw)
    assert doc["upstream_pins_verified_count"] == 10
    assert doc["total_exact_Q_farkas_duals_verified_across_4_chambers"] == 384
    assert doc["shared_mandatory_positive_k3_e3_rays_all_4_chambers"] == [129, 131, 133, 134, 135, 136, 137, 138, 139]
    assert doc["e1_summary"]["e1_b8d_intake_and_farkas_nogo_verified"] is True
    for cname in ("KS_106_4_17_R19_canonical", "KS_106_4_17_R30_canonical"):
        ns = doc["live_86source_210x210_ker_q_nullspace_controls"][cname]
        assert ns["exact_zero_axion_eigenmodes_measured"] == 19
        assert ns["max_O1_axion_shift_delta_vf"] == 0.0
        assert ns["max_H210_ker_q_rel_residual"] == 0.0
        assert ns["nonzero_withheld_f_terms_verified"] is True
        assert ns["spot_check_5_active_fd_max_rel_err"] < 1e-6


def test_e2_reproducible_and_31_exact_Q_rank2_bounds_and_bbhl_metrics() -> None:
    committed_raw = (HERE / "results" / "e2_worldsheet_vs_pfaffian_frontier.json").read_text(encoding="utf-8")
    live = run_task_e2(write_output=False)
    assert dumps_strict_json(live) == committed_raw

    doc = loads_strict_json(committed_raw)
    assert doc["total_exact_Q_factored_rank2_e3_bounds_verified"] == 31
    s = doc["e2_summary"]
    assert s["e2_bbhl_metric_and_pareto_frontier_verified"] is True
    assert s["all_4_chambers_105x105_bbhl_metric_spd_and_verified"] is True
    assert s["all_4_chambers_exact_Q_stretched_action_lb_exceeds_20_decades_at_w72"] is True
    assert s["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] is False
    assert s["r19_can_exact_stretched_cmin1_decades_lb"] > 33.4
    assert s["r19_flop_exact_stretched_cmin1_decades_lb"] > 66.8
    assert s["r30_can_exact_stretched_cmin1_decades_lb"] > 312.0
    assert s["r30_flop_exact_stretched_cmin1_decades_lb"] > 312.0
    for ch in doc["chambers"].values():
        m = ch["bbhl_105x105_metric_w72_tip"]
        assert m["strictly_spd"] is True
        assert m["noscale_strictly_lt_3"] is True
        assert m["rel_cond_err_vs_b8d"] < 1e-11
        assert m["noscale_abs_err"] < 1e-11
        assert m["rel_err_dK_dt_complex_step"] < 1e-11
        assert m["rel_err_K_IJ_chain_rule_all105_complex_step"] < 1e-11
