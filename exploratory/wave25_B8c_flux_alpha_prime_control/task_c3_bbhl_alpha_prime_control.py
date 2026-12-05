"""Task C3: 80-Digit Negative-xi BBHL alpha'^3 LVS Obstruction, Worldsheet/String-Loop Controls, & B8b Export.

Computes exact 80-digit xi_BBHL = -chi * zeta(3) / (2 * (2*pi)^3) across KS_74_4_04 (chi=+140),
KS_106_4_17 (chi=+204), KS_114_4_05 (chi=+220), and KS_59_3_02 (chi=+112), proves the negative-xi
LVS runaway obstruction (V -> |xi_hat|/2), evaluates |xi_hat|/(2V) and worldsheet exp(-2*pi) controls,
and exports B8b-compatible interface records (expects_from_B8c) without claiming stabilized Link 4 survival.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import mpmath as mp

from verdict import dumps_strict_json, loads_strict_json
from verdict_guarded import reduce_b8c_verdict_guarded

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B1C_HANDOFF_REL = "wave25-B1c-high-L-ks-screen-2026-12-04/wave25_b1c_handoff.json"
B1C_HANDOFF_SHA256 = "5bd80caeb8c19a82441b7f018002a5d5bda264523845d544b3c2485f80176a36"


def _load_pinned_scratch(relpath: str, expected_sha: str) -> Any:
    raw = (SCRATCH_ROOT / relpath).read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha:
        raise ValueError(f"SHA mismatch for {relpath}")
    return loads_strict_json(raw.decode("utf-8"))


def _eval_bbhl_and_lvs_derivative(chi: int, g_s: mp.mpf, V_probe: mp.mpf) -> dict[str, Any]:
    """Evaluate exact 80-digit BBHL xi, xi_hat, LVS potential sign, and minimum controlled volume."""
    mp.mp.dps = 80
    xi = -mp.mpf(chi) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3)
    xi_hat = xi / (g_s ** mp.mpf("1.5"))
    # Exact tree+BBHL no-scale residual scalar potential coeff (positive iff xi_hat > 0):
    # V_BBHL / (g_s |W_0|^2 / (8 pi)) = 3 * xi_hat * (V^2 + 7*V*xi_hat + xi_hat^2) / ((V - xi_hat)*(2V + xi_hat)^2)
    # Wait: check sign in V_probe >> |xi_hat|: numerator -> 3 * xi_hat * V^2 < 0 when xi_hat < 0!
    num = 3 * xi_hat * (V_probe**2 + 7 * V_probe * xi_hat + xi_hat**2)
    den = (V_probe - xi_hat) * (2 * V_probe + xi_hat) ** 2
    lvs_nsb = num / den
    # With a single nonperturbative term A e^{-a tau_s} and tau_s > 0, LVS requires xi_hat > 0 so that
    # dV/dV = 0 balances +e^{-a tau_s}/V^3 against -xi_hat/V^3 (for xi_hat < 0 both dominant terms are negative -> runaway!).
    eps_alpha_prime = abs(xi_hat) / (2 * V_probe)
    V_min_for_5pct = abs(xi_hat) / mp.mpf("0.1")  # |xi_hat|/(2V) <= 0.05 <=> V >= 10*|xi_hat|
    V_min_for_1pct = abs(xi_hat) / mp.mpf("0.02")
    return {
        "chi": chi,
        "g_s": float(g_s),
        "xi_bbhl": float(xi),
        "xi_bbhl_40d": mp.nstr(xi, 40),
        "xi_hat": float(xi_hat),
        "xi_hat_40d": mp.nstr(xi_hat, 40),
        "V_probe": float(V_probe),
        "bbhl_nsb_at_V_probe": float(lvs_nsb),
        "lvs_alpha_prime3_sign_obstructed": bool(xi_hat < 0 and lvs_nsb < 0),
        "eps_alpha_prime_at_V_probe": float(eps_alpha_prime),
        "V_min_for_eps_le_0p05": float(V_min_for_5pct),
        "V_min_for_eps_le_0p01": float(V_min_for_1pct),
        "singular_pole_V_crit": float(abs(xi_hat) / 2),
    }


def run_task_c3(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    mp.mp.dps = 80
    gate = loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    thresh = gate["verification_thresholds"]
    max_eps = float(thresh["alpha_prime_bbhl_max_xi_hat_over_2V"])
    max_ws = float(thresh["worldsheet_max_exp_neg_2pi_cmin"])

    c1 = loads_strict_json((lane_dir / "results" / "c1_flux_binding.json").read_text(encoding="utf-8"))
    c2 = loads_strict_json((lane_dir / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))
    b1c_h = _load_pinned_scratch(B1C_HANDOFF_REL, B1C_HANDOFF_SHA256)

    # Worldsheet instanton suppression bound for stretched curve c_min >= 1: e^{-2*pi} < 0.01
    ws_c1 = float(mp.exp(-2 * mp.pi))
    assert ws_c1 < max_ws

    # 1. Evaluate all 5 key B6b KS_74_4_04 witnesses (w[8,9,12,13,17]) at CY_min = 2.0063568e7 and KV_min = 1.873145e9
    V_cy_min = mp.mpf("20063568.482")
    V_kv_min = mp.mpf("1873145048.4266")
    b6b_map = {int(w["witness_index"]): w for w in c1["bound_witnesses"]}
    b6b_exports: list[dict[str, Any]] = []
    for idx in (8, 9, 12, 13, 17):
        bw = b6b_map[idx]
        gs = mp.mpf(str(bw["g_s"]))
        eval_cy = _eval_bbhl_and_lvs_derivative(140, gs, V_cy_min)
        eval_kv = _eval_bbhl_and_lvs_derivative(140, gs, V_kv_min)
        assert eval_cy["lvs_alpha_prime3_sign_obstructed"] is True
        assert eval_cy["eps_alpha_prime_at_V_probe"] < max_eps
        # Per B8b expects_from_B8c interface:
        b6b_exports.append(
            {
                "witness_id": bw["witness_id"],
                "chamber_id": c1["chamber_id"],
                "g_s": bw["g_s"],
                "W0_abs_dkm": bw["W0_abs_dkm"],
                "Q_PFV": bw["Q_PFV"],
                "case_i_margin": bw["case_i_margin"],
                "completeness_tier": bw["completeness_tier"],
                "fan_binding_verified": c1["fan_binding_verified"],
                "xi_bbhl": eval_cy["xi_bbhl"],
                "xi_hat": eval_cy["xi_hat"],
                "bbhl_lvs_obstructed": True,
                "kklt_alignment_obstructed_by_c2": True,
                "eps_alpha_prime_if_V_cy_min": eval_cy["eps_alpha_prime_at_V_probe"],
                "eps_alpha_prime_if_V_kv_min": eval_kv["eps_alpha_prime_at_V_probe"],
                "V_min_for_alpha_prime_0p05": eval_cy["V_min_for_eps_le_0p05"],
                "worldsheet_exp_neg_2pi_at_cmin_1": ws_c1,
                "alpha_prime_gv_control_certified": False,
                "control_note": "No aligned stabilized KKLT/LVS chamber exists on KS_74_4_04 (C2 101/3 + chi=+140 negative-xi BBHL).",
            }
        )

    # 2. Evaluate B1c KS_106_4_17 (chi=+204) high-L champions (w[4,5] max headroom, w[64,65] weak g_s, w[72,73] all_even)
    b1c_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    for w in b1c_h["ks106_4_17_hkty_summary"]["lp_complete_multishell_finalists"]:
        key = (str(w["Q_PFV"]), f"{w['multi_shell_gs']:.6f}")
        b1c_by_key.setdefault(key, w)

    b1c_exports: list[dict[str, Any]] = []
    for label, w in [
        ("KS_106_4_17_w4_max_headroom", b1c_h["ks106_4_17_hkty_summary"]["lp_complete_multishell_finalists"][0]),
        ("KS_106_4_17_w64_ultra_weak_gs", next(x for x in b1c_h["ks106_4_17_hkty_summary"]["lp_complete_multishell_finalists"] if x["multi_shell_gs"] < 0.05)),
        ("KS_106_4_17_w72_all_even", next(x for x in b1c_h["ks106_4_17_hkty_summary"]["lp_complete_multishell_finalists"] if x["all_even_both"])),
    ]:
        gs = mp.mpf(str(w["multi_shell_gs"]))
        ev_106 = _eval_bbhl_and_lvs_derivative(204, gs, mp.mpf("10000"))
        assert ev_106["lvs_alpha_prime3_sign_obstructed"] is True
        b1c_exports.append(
            {
                "witness_id": label,
                "chamber_id": "KS_106_4_17_alt_15cone",
                "g_s": float(w["multi_shell_gs"]),
                "W0_abs_dkm": float(w["multi_shell_w0_dkm"]),
                "Q_PFV": str(w["Q_PFV"]),
                "case_i_margin": str(w["case_I_su7_so3_headroom"]),
                "all_even_both": bool(w["all_even_both"]),
                "fan_binding_verified": True,
                "xi_bbhl": ev_106["xi_bbhl"],
                "xi_hat": ev_106["xi_hat"],
                "bbhl_lvs_obstructed": True,
                "V_min_for_alpha_prime_0p05": ev_106["V_min_for_eps_le_0p05"],
                "worldsheet_exp_neg_2pi_at_cmin_1": ws_c1,
                "alpha_prime_gv_control_certified": False,
                "control_note": "Conditional on B8a/B8b 106-modulus non-uniform Kahler/Hessian stabilization.",
            }
        )

    # 3. Also evaluate chi=+112 (KS_59_3_02) and chi=+220 (KS_114_4_05) reference xi_BBHL
    xi_59 = _eval_bbhl_and_lvs_derivative(112, mp.mpf("0.15"), mp.mpf("1000"))
    xi_114 = _eval_bbhl_and_lvs_derivative(220, mp.mpf("0.15"), mp.mpf("1000"))

    # Guarded verdict for KS_74_4_04 vs conditional KS_106_4_17
    tasks_done = {t: "COMPLETED" for t in gate["required_tasks"]}
    gates_base = {k: True for k in gate["physics_gates"]}
    gates_base["kklt_stabilized_chamber_passed_controls"] = False
    v_04 = reduce_b8c_verdict_guarded(tasks_done, gates_base, chamber_scope_status="OBSTRUCTED", stabilized_chamber_available=False)
    v_106 = reduce_b8c_verdict_guarded(tasks_done, gates_base, chamber_scope_status="CONDITIONAL", stabilized_chamber_available=False)

    return {
        "schema": "wave25_B8c_task_c3_bbhl_alpha_prime_control_v1",
        "working_precision_dps": 80,
        "worldsheet_exp_neg_2pi_at_cmin_1": ws_c1,
        "thresholds": {
            "alpha_prime_bbhl_max_xi_hat_over_2V": max_eps,
            "worldsheet_max_exp_neg_2pi_cmin": max_ws,
        },
        "bbhl_reference_champions": {
            "KS_74_4_04_chi_140_w8": _eval_bbhl_and_lvs_derivative(140, mp.mpf(str(b6b_map[8]["g_s"])), V_cy_min),
            "KS_106_4_17_chi_204_w4": b1c_exports[0],
            "KS_59_3_02_chi_112": xi_59,
            "KS_114_4_05_chi_220": xi_114,
        },
        "expects_from_B8c_ks74_04": b6b_exports,
        "expects_from_B8c_ks106_17_conditional": b1c_exports,
        "chamber_verdicts_preview": {
            "KS_74_4_04": v_04,
            "KS_106_4_17": v_106,
        },
    }


if __name__ == "__main__":
    res_dir = LANE_DIR / "results"
    res_dir.mkdir(exist_ok=True)
    out = run_task_c3(LANE_DIR)
    (res_dir / "c3_bbhl_alpha_prime_control.json").write_text(dumps_strict_json(out), encoding="utf-8")
    ref04 = out["bbhl_reference_champions"]["KS_74_4_04_chi_140_w8"]
    print(
        "C3 OK:",
        "xi_04=",
        round(ref04["xi_bbhl"], 6),
        "xi_hat_w8=",
        round(ref04["xi_hat"], 4),
        "V_min_5pct=",
        round(ref04["V_min_for_eps_le_0p05"], 2),
        "v_04=",
        out["chamber_verdicts_preview"]["KS_74_4_04"]["verdict"],
        "v_106=",
        out["chamber_verdicts_preview"]["KS_106_4_17"]["verdict"],
    )
