"""Task F1 tests: universal tau_{4,1} Chow-ring invariants, B1 exact benchmark replay,
and h^{1,1}(B)=1 no-go proof."""
from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

import task_f1_universal_and_b1 as f1

LANE_DIR = Path(__file__).resolve().parent


def test_task_f1_universal_and_b1_exact():
    res = f1.run_task_f1()
    assert res["universal_chi_exact"] is True
    assert res["pi_c2_exact"] is True
    assert res["mod24_theorem_SB2_zero_coeffs_div24"] is True
    assert res["chi_x4_s0_control_b1"] == 4176
    assert res["h11_eq_1_nogo"]["proved"] is True
    assert all(res["b1_checks"].values()), f"Failed B1 checks: {res['b1_checks']}"

    b1 = res["b1_benchmark_eval"]
    assert b1["chi_y4"] == 3294
    assert b1["chi_y4_over_24"] == "549/4"
    assert b1["gram_sylvester_minors"] == ["26/5", "568/25", "20214/125"]
    assert b1["det_k3"] == "20214/125"
    assert b1["g4_sq_alg_min"] == "2340/1123"
    assert b1["n_d3_max_no_hypercharge"] == "611847/4492"
    assert b1["chi_5bar_m_at_sol"] == "3"
    assert b1["best_integral_Y_found"] is False

    # Verify results JSON was written cleanly and is strict RFC-8259
    out_path = LANE_DIR / "results" / "f1_universal_and_b1.json"
    loaded = json.loads(out_path.read_text(encoding="utf-8"))
    assert loaded["task_F1_summary"]["universal_chi_zero_residual"] is True
    assert Fraction(loaded["task_F1_summary"]["b1_n_d3"]) == Fraction(611847, 4492)
