"""Tests for Task C4: B1c (8509785a) KS_106_4_17 R19/R30 exact Fraction M-dual & finalist intake."""
from __future__ import annotations

from task_c4_high_l_intake import LANE_DIR, run_task_c4
from verdict import loads_strict_json


def test_c4_matches_disk_and_ks106_m_dual() -> None:
    out = run_task_c4(LANE_DIR)
    disk = loads_strict_json((LANE_DIR / "results" / "c4_high_l_intake.json").read_text(encoding="utf-8"))
    assert out == disk
    assert out["high_l_intake_evaluated"] is True
    assert len(out["ks106_4_17_verified_marks"]) == 2
    for m in out["ks106_4_17_verified_marks"]:
        assert m["exact_kklt_spread_R_star"] == "23/6"
        assert m["m_dual"] == [4, 2, 1, 1]
        assert m["complementary_det_picZ_index"] == 6
        assert m["e3_full_rank_zero_flux"] == "82/82"
        assert m["pos_e3_count"] + m["pos_so8_count"] > 0
        # Check pigeonhole on KS_106_4_17: 110 - 15 = 95 < 106!
        assert m["pigeonhole_forces_pos_ray_in_rank_h11"] is True

    assert len(out["ks106_4_17_finalists_summary"]) == 12
    evens = [w for w in out["ks106_4_17_finalists_summary"] if w["all_even_both"]]
    assert len(evens) == 2
    assert all(w["Q_PFV"] == "36" and w["headroom"] == "33/2" for w in evens)
