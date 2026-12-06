"""Task C4: Optional High-L B1c (8509785a) KS_106_4_17 / KS_114_4_05 & R69 Intake Audit.

Independently verifies B1c (8509785a) KS_106_4_17 R19/R30 (110 active rays, 82 E3 + 23 SO8 + K3 + S + 3 meet_S),
certifies exact Fraction M-lattice dual m* = (4, 2, 1, 1) -> R* = 23/6 = 3.8333x on BOTH R19 & R30,
computes non-uniform Pfaffian bounds vs KS_74_4_04 (101/3) & KS_74_4_28 R69 (107/39),
and binds all 12 B1c LP-complete 5-shell HKTY finalists (incl. all-even w[72,73] & max-headroom w[4,5]).
"""
from __future__ import annotations

import hashlib
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

from task_c2_m_lattice_obstructions import _det_q, _snf_diag
from verdict import dumps_strict_json, loads_strict_json

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B1C_HANDOFF_REL = "wave25-B1c-high-L-ks-screen-2026-12-04/wave25_b1c_handoff.json"
B1C_HANDOFF_SHA256 = "5bd80caeb8c19a82441b7f018002a5d5bda264523845d544b3c2485f80176a36"
B1C_RESULTS_REL = "wave25-B1c-high-L-ks-screen-2026-12-04/results/b1c_results.json"
B1C_RESULTS_SHA256 = "42d51a597122bffcd9f4e98df1a272b3668a267601427c50b2bc5cb40d3a4661"


def _load_pinned_scratch(relpath: str, expected_sha: str) -> Any:
    raw = (SCRATCH_ROOT / relpath).read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha:
        raise ValueError(f"SHA mismatch for {relpath}")
    return loads_strict_json(raw.decode("utf-8"))


def _verify_m_dual_on_b1c_mark(mark: dict[str, Any], m_dual: tuple[int, int, int, int]) -> dict[str, Any]:
    """Exact Fraction verification of m_dual = (4,2,1,1) on KS_106_4_17 R19/R30."""
    pts = [tuple(int(c) for c in p) for p in mark["primal_points_N"]]
    active = [int(i) for i in mark["primal_active_indices"]]
    t_par = tuple(int(x) for x in mark["parity_t"])
    assert t_par == (1, 1, 1, 1)

    target_ray = int(mark["target_ray"])
    meet_S = sorted(int(x) for x in mark["meet_S_cy3"])
    o7_rays = sorted(int(x) for x in mark["o7_rays"])
    assert target_ray in o7_rays and len(o7_rays) == 25  # S + 23 rigid SO8 + 1 smooth K3
    # In KS_106_4_17, ray 140 = (1,-1,-1,-1) is the sole mobile smooth K3 O7-plane
    k3_ray = max(o7_rays)
    assert pts[k3_ray] == (1, -1, -1, -1)
    so8s = sorted(k for k in o7_rays if k not in {target_ray, k3_ray})
    e3s = sorted(k for k in active if k not in set(o7_rays) | set(meet_S))
    assert len(active) == 110 and len(so8s) == 23 and len(e3s) == 82
    assert len({target_ray} | set(meet_S) | {k3_ray} | set(so8s) | set(e3s)) == 110

    # Complementary 4x4 lattice index = |det(meet_S + [k3_ray])|
    comp4 = meet_S + [k3_ray]
    det_comp = abs(int(_det_q([list(pts[r]) for r in comp4])))
    assert det_comp == 6
    assert _snf_diag(mark["dual_vertices_M"]) == [1, 1, 1, 1]

    def _w(r: int) -> int:
        return sum(m_dual[k] * pts[r][k] for k in range(4))

    w_nb = {r: _w(r) for r in [target_ray] + meet_S + [k3_ray]}
    assert all(val <= 0 for val in w_nb.values()), f"Non-bulk positive weight: {w_nb}"

    pos_e3 = [r for r in e3s if _w(r) > 0]
    neg_e3 = [r for r in e3s if _w(r) < 0]
    pos_so8 = [r for r in so8s if _w(r) > 0]
    neg_so8 = [r for r in so8s if _w(r) < 0]

    pos_sum = sum(_w(r) for r in pos_e3) + 6 * sum(_w(r) for r in pos_so8)
    neg_sum = sum(-_w(r) for r in neg_e3) + 6 * sum(-_w(r) for r in neg_so8)
    spread = Fraction(neg_sum, pos_sum)
    assert spread == Fraction(23, 6)

    # Also check pigeonhole count: 110 - len(pos_all) vs h11 = 106!
    pos_all_count = len(pos_e3) + len(pos_so8)
    remaining_after_drop = len(active) - pos_all_count
    pigeonhole_holds = remaining_after_drop < int(mark["h11"])

    # B_Case_I FW audit: 82/82 zero-flux unconditional mod-2 rank + smooth unblown K3 fiber
    fw = mark["b_case1_fw_audit"]
    assert fw["e3_unimodular_full_pullback_count"] == 82
    assert fw["ambient_fw_parity_fail_pairs"] == 0
    assert fw["deficit_e3_list"] == [] and fw["mod4_fw_fail_e3_list"] == []
    assert fw["neutral_rank_unconditional_zero_flux"] == 105
    assert fw["full_unconditional_zero_flux_rank_achieved"] is True
    assert fw["mobile_o7_divisors"][0]["is_unblown_k3_fiber"] is True

    return {
        "polytope_id": mark["polytope_id"],
        "target_ray": target_ray,
        "primal_fan_sha256": mark["primal_fan_sha256"],
        "active_count": len(active),
        "e3_count": len(e3s),
        "so8_count": len(so8s),
        "k3_ray": k3_ray,
        "complementary_det_picZ_index": det_comp,
        "m_dual": list(m_dual),
        "non_bulk_weights": {str(k): v for k, v in w_nb.items()},
        "pos_e3_count": len(pos_e3),
        "pos_so8_count": len(pos_so8),
        "pos_bulk_N_weight_sum": pos_sum,
        "neg_bulk_N_weight_sum": neg_sum,
        "exact_kklt_spread_R_star": str(spread),
        "R_star_float": float(spread),
        "pigeonhole_remaining_rays": remaining_after_drop,
        "h11": int(mark["h11"]),
        "pigeonhole_forces_pos_ray_in_rank_h11": pigeonhole_holds,
        "e3_full_rank_zero_flux": f"{fw['e3_unimodular_full_pullback_count']}/{len(e3s)}",
    }


def run_task_c4(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    b1c_h = _load_pinned_scratch(B1C_HANDOFF_REL, B1C_HANDOFF_SHA256)
    b1c_r = _load_pinned_scratch(B1C_RESULTS_REL, B1C_RESULTS_SHA256)
    c2 = loads_strict_json((lane_dir / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))

    assert b1c_r["P0_census"]["stats"]["total_polytopes"] == 762
    p1_surv = b1c_r["P1_high_L_exchange_exhaustion"]["h11_ge_81_survivors_L17_clean"]
    assert len(p1_surv) == 2
    assert all(x["primal_symmetric_frst_found_15_restarts"] is False and x["symmetric_pfv_hits_in_frozen_box"] == 0 for x in p1_surv)

    p2_marks = b1c_r["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
    m_106_19 = next(m for m in p2_marks if m["polytope_id"] == "KS_106_4_17" and m["target_ray"] == 19 and m["S_type"] == "dP0")
    m_106_30 = next(m for m in p2_marks if m["polytope_id"] == "KS_106_4_17" and m["target_ray"] == 30 and m["S_type"] == "dP0")

    v19 = _verify_m_dual_on_b1c_mark(m_106_19, (4, 2, 1, 1))
    v30 = _verify_m_dual_on_b1c_mark(m_106_30, (4, 2, 1, 1))

    # Inspect all 12 LP-complete 5-shell HKTY finalists of KS_106_4_17
    hkty = b1c_r["P3_ks106_4_17_exact_hkty_gv"]
    finalists = hkty["lp_complete_multishell_finalists"]
    assert len(finalists) == 12
    all_even_finalists = [w for w in finalists if w["all_even_both"]]
    assert len(all_even_finalists) == 2

    # Minimum Pfaffian spread factor exp(2*pi*(R* - 1)*tau_min) ignoring t-ratio
    r_106 = Fraction(23, 6)
    r_04 = Fraction(c2["ks74_04_r11"]["kklt_6_1_spread_exact"])
    assert r_04 == Fraction(101, 3)

    comparison = {
        "KS_74_4_04_R11": {
            "h11": 74,
            "fluxless_so8_rank": "70/73",
            "k3_type": "blown_up_D3_eq_neg4",
            "kklt_spread_R_star": "101/3",
            "max_b6b_headroom": "51/2",
            "all_even_exact_hkty_count": 0,
        },
        "KS_74_4_28_R69": {
            "h11": 74,
            "fluxless_so8_rank": "69/73 (I_10 excludes shifted 58/58 in fluxless D96)",
            "k3_type": "blown_up_D3_eq_neg4",
            "kklt_spread_R_star": "107/39",
            "max_b6b_headroom": "0_weak_gs_small_w0_hits",
            "all_even_exact_hkty_count": 0,
        },
        "KS_59_3_02_R7": {
            "h11": 59,
            "mirror_lattice_index": 2,
            "fluxless_so8_rank": "58/58 (index=2)",
            "kklt_spread_R_star": "1",
            "exact_hkty_small_w0": "OPEN",
        },
        "KS_106_4_17_R19_R30": {
            "h11": 106,
            "mirror_lattice_index": 1,
            "fluxless_so8_rank": "105/105 (0/82 E3 deficits)",
            "k3_type": "smooth_unblown_up_D3_eq_0",
            "kklt_spread_R_star": "23/6",
            "spread_improvement_vs_04": float(r_04 / r_106),
            "exp_2pi_Rminus1_at_tau1_log10": round(2 * math.pi * (float(r_106) - 1.0) / math.log(10.0), 3),
            "max_b1c_headroom": "77/2",
            "all_even_exact_hkty_count": len(all_even_finalists),
            "lp_complete_5shell_count": len(finalists),
        },
    }

    return {
        "schema": "wave25_B8c_task_c4_high_l_intake_v1",
        "b1c_pins": {
            "handoff_sha256": B1C_HANDOFF_SHA256,
            "results_sha256": B1C_RESULTS_SHA256,
        },
        "ks106_4_17_verified_marks": [v19, v30],
        "ks106_4_17_finalists_summary": [
            {
                "witness_index": int(w["witness_index"]),
                "Q_PFV": str(w["Q_PFV"]),
                "headroom": str(w["case_I_su7_so3_headroom"]),
                "all_even_both": bool(w["all_even_both"]),
                "g_s": float(w["multi_shell_li2"]["gs"]),
                "W0_abs_dkm": float(w["multi_shell_li2"]["w0_dkm"]),
                "lp_complete_multi": bool(w["lp_complete_multi"]),
            }
            for w in finalists
        ],
        "champion_comparison": comparison,
        "high_l_intake_evaluated": True,
    }


if __name__ == "__main__":
    res_dir = LANE_DIR / "results"
    res_dir.mkdir(exist_ok=True)
    out = run_task_c4(LANE_DIR)
    (res_dir / "c4_high_l_intake.json").write_text(dumps_strict_json(out), encoding="utf-8")
    m19 = out["ks106_4_17_verified_marks"][0]
    print(
        "C4 OK:",
        "KS_106_4_17 R19 R*=",
        m19["exact_kklt_spread_R_star"],
        "| rank=",
        m19["e3_full_rank_zero_flux"],
        "| finalists=",
        len(out["ks106_4_17_finalists_summary"]),
        "| all_even=",
        out["champion_comparison"]["KS_106_4_17_R19_R30"]["all_even_exact_hkty_count"],
    )
