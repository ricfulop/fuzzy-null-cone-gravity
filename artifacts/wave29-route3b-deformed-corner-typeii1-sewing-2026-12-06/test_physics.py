"""Physics tests: stored results plus fast live recomputations of every load-bearing claim."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import numpy as np  # noqa: E402

B = 5.0 * math.sqrt(109.0) / 7.0


def res(name):
    return C.read_json(HERE / "results" / f"{name}.json")


# ---------------------------------------------------------------- baseline
def test_baseline_exact_and_cross_checked():
    m1 = res("m1_baseline")
    assert abs(m1["b"] - B) <= 1e-12
    assert m1["top_singular_multiplicity"] == 2 and m1["probe_total_M"] == [-5.0, 5.0]
    profile = [r["d_sq"] for r in m1["exact_budget_profile_on_probe"]]
    assert profile == ["2725/49", "2725/49", "2725/49", "1296/49", "0/1", "0/1", "0/1"]
    assert m1["single_graviton_jcut2_defect_sq"] == "4/1"
    assert abs(m1["paper2_block_B9"] - 50 / 7) < 1e-12 and abs(m1["paper2_block_B12"] - 36 / 7) < 1e-12
    assert m1["paper2_generator_max_abs_diff"] == 0.0


def test_baseline_live():
    tg = C.TwoGraviton(5, 5)
    blk, p = C.defect_block(tg.K[0], tg.K[1], tg.cost <= 9)
    psi = tg.ket(2, 2, 3, 3)
    assert abs(np.linalg.norm(blk @ psi[p]) - B) < 1e-12


# ---------------------------------------------------------------- trace no-go (live)
def test_trace_nogo_identity_live():
    tg = C.TwoGraviton(4, 4)
    for budget in (9, 12, 16):
        mask = tg.cost <= budget
        p = np.where(mask)[0]
        ax = tg.K[0][np.ix_(p, p)]
        ay = tg.K[1][np.ix_(p, p)]
        lz = tg.L[2][np.ix_(p, p)]
        d = ax @ ay - ay @ ax + 1j * lz
        lhs = np.trace(lz @ (1j * d))
        rhs = -np.trace(ay @ ay) - np.trace(lz @ lz)
        assert abs(lhs - rhs) < 1e-9 * max(1.0, abs(rhs))
        assert np.linalg.norm(d) >= np.linalg.norm(lz) - 1e-12


def test_trace_bounds_respected():
    m2 = res("m2_construction_A")
    for row in m2["tracial"]:
        assert row["tracial_rms_defect"] >= row["trace_bound"]
    assert min(m2["K_series"]) >= m2["K_trace_bound_series"][-1] - 1e-12
    m3 = res("m3_construction_B_defect")
    for row in m3["tracial_C0"] + m3["B_q_window_only"]["tracial_small_k"]:
        assert row["tracial_rms_defect"] >= row["trace_bound"]


# ---------------------------------------------------------------- Construction A
def test_A_probe_pinned_in_geometric_kms_state():
    m2 = res("m2_construction_A")
    floor = B * math.sqrt(1.0 - math.exp(-3 * C.TWO_PI))
    for val in m2["P_series_KMS"]:
        assert floor - 1e-12 <= val <= B + 1e-12
    assert all(abs(e - 2.0) < 1e-12 for e in m2["E_series_KMS"])
    assert m2["kms_covariant"] is True and m2["kms_covariance_commutator_rel"] == 0.0
    assert max(c["abs_diff"] for c in m2["explicit_dressed_checks"]) < 1e-12


def test_A_offkms_families_and_entropy_cost():
    fams = res("m2_construction_A")["nonkms_families"]
    assert fams["gamma_h28"]["P_series"][-1] < 1e-6 and fams["gauss_c20_w2"]["P_series"][-1] < 1e-6
    for fam in fams.values():
        assert all(abs(e - 2.0) < 1e-12 for e in fam["E_series"])
        for srel, bound in zip(fam["entropy_deficit_nats"], fam["headroom_bound_nats"]):
            assert srel >= bound - 1e-9


def test_thermal_floor_theorem_numerics():
    m2 = res("m2_construction_A")
    assert m2["thermal_floor_random_chains"]["max_ratio_P_depth_ge_delta_over_exp_minus_beta_delta"] <= 1.0
    op = m2["thermal_floor_operator_identity"]
    assert op["detailed_balance_identity_max_rel_err"] < 1e-12 and op["max_ratio_to_bound"] <= 1.0 + 1e-12
    for row in m2["thermal_floor_extensive_reservoir"]:
        assert row["P_depth_ge_3"] <= row["bound_exp_minus_6pi"] * (1 + 1e-9)
        assert abs(row["probe_defect"] - m2["P_series_KMS"][-1]) < 1e-9


def test_detailed_balance_identity_live():
    g = [2, 3, 3, 4]
    offs = np.concatenate([[0], np.cumsum(g)])
    dim = int(offs[-1])
    w = np.zeros((dim, dim))
    for level in range(1, len(g)):
        for t in range(min(g[level - 1], g[level])):
            w[offs[level] + t, offs[level - 1] + t] = 1.0
    hdiag = np.concatenate([[lv] * g[lv] for lv in range(len(g))]).astype(float)
    beta = C.TWO_PI
    rho = np.diag(np.exp(-beta * hdiag))
    for delta in (1, 2, 3):
        wd = np.linalg.matrix_power(w, delta)
        lhs = np.trace(rho @ wd @ wd.T)
        rhs = math.exp(-beta * delta) * np.trace(rho @ wd.T @ wd)
        assert abs(lhs - rhs) < 1e-12 * max(1.0, abs(lhs))
        assert lhs <= math.exp(-beta * delta) * np.trace(rho) + 1e-15


def test_A_cyc_noncovariant_but_defect_free():
    cyc = res("m2_construction_A")["A_cyc"]
    assert max(cyc["P_series"]) == 0.0 and max(cyc["E_series"]) == 0.0
    assert cyc["kms_covariant"] is False
    assert all(abs(a - b) < 1e-9 for a, b in zip(cyc["covariance_commutator_rel"], [8.0, 16.0]))


# ---------------------------------------------------------------- Constructions B and the control
def test_B_equals_undeformed_control():
    m3 = res("m3_construction_B_defect")
    assert m3["B_q_minus_C0_max_abs"] < 1e-12
    for name in ("C0", "B_q", "B_cl"):
        row = m3["admissible"][name]
        assert abs(row["P_series"][0] - B) < 1e-12 and max(row["P_series"][1:]) == 0.0
        assert all(abs(e - 2.0) < 1e-12 for e in row["E_series"])
        assert row["K_series"][-1] < 0.01 * B
    singles = m3["admissible"]["C0"]["E_series_single_spectator"]
    assert singles[:4] == [2.0, 2.0, 2.0, 2.0] and max(singles[4:]) == 0.0


def test_window_diagnostics():
    m3 = res("m3_construction_B_defect")
    q = m3["B_q_window_only"]
    assert q["P_series"][0] is None and q["P_series"][1] is None
    assert q["P_series"][2] > 7 and q["P_series"][3] > 7 and max(q["P_series"][4:]) == 0.0
    assert min(q["E_series"][1:]) > 2.0
    assert max(m3["B_pp_noBY"]["E_series"]) < 1e-12
    for row in m3["ir_product_structure_checks"]:
        assert abs(row["ir_leak"] - 2.0) < 1e-12


# ---------------------------------------------------------------- sewing positivity and area law
def test_sewing_positivity_and_ghost_controls():
    t1 = res("m4_sewing_entropy")["T1_summary"]
    assert t1["B_q"]["ghosts"] == 0 and t1["B_q"]["rank_matches_verlinde"] is True
    assert t1["B_q"]["lambda_min_rel_min"] >= -1e-10 and t1["B_q"]["fmatrix_unitarity_max_dev"] <= 1e-12
    assert t1["B_cl"]["fmatrix_cutoff_truncation_max_dev"] > 0.5
    assert t1["ghost_control_max_ghosts"] > 0 and t1["generic_chain_lambda_min_rel"] < 0
    assert t1["A"]["lambda_min_rel_min"] >= 0 and t1["A_cyc"]["lambda_min_rel_min"] >= 0


def test_tl_gram_live_six_points():
    import m4_sewing_entropy as M
    states, lm = M.loop_matrix(6)
    assert len(states) == 5
    ghost = np.linalg.eigvalsh(1.2 ** lm.astype(float))
    jones = np.linalg.eigvalsh(np.sqrt(2.0) ** lm.astype(float))
    assert ghost[0] < -1e-3
    assert jones[0] > -1e-12 and int(np.sum(jones > 1e-10)) == M.verlinde_exact(2, 6)


def test_area_law_and_subdivision():
    m4 = res("m4_sewing_entropy")
    ex = m4["T2_exponents"]
    assert abs(ex["bulk_radiation"]["alpha_fit"] - 0.75) < 1e-9
    for name in ("A_nc1", "A_cyc_Z2", "B_q_k_of_A", "B_q_k2", "B_cl"):
        assert abs(ex[name]["alpha_loc"] - 1) <= 0.02 and abs(ex[name]["alpha_fit"] - 1) <= 0.03
    sub = m4["T2_subdivision_all_equal"]
    assert sub == {"A": False, "A_cyc": True, "B_cl": False, "B_q": True}
    assert m4["T2_closed_form_max_abs_err"] < 1e-9
    for row in m4["A_matching_enumeration"]:
        assert row["brute"] == row["formula"]


def test_verlinde_gluing_live():
    import m4_sewing_entropy as M
    for k in (2, 3, 4, 10):
        for n_out, n_d in ((16, 2), (16, 4), (24, 3)):
            assert M.chain_glued(k, n_out, n_d) == M.verlinde_exact(k, n_out)


# ---------------------------------------------------------------- IR lock and verdict
def test_ir_lock_tautological():
    m5 = res("m5_ir_lock")
    assert m5["symbolic_elasticity"] == "-1"
    assert m5["elasticity_max_abs_dev"] <= 1e-12 and m5["ablation_all_k_solvable"] is True
    assert abs(m5["log10_kdS_target"] - 123.0758) < 1e-3
    cand = m5["lambda_free_candidates"][0]
    assert cand["unique"] is True and abs(cand["log10_k"] - m5["log10_kdS_target"]) > 100


def test_verdict_matches_frozen_reducer():
    import verdict
    summary = C.read_json(HERE / "results" / "summary_for_verdict.json")
    out = verdict.reduce(summary)
    with open(HERE / "verdict.json", "r", encoding="utf-8") as handle:
        stored = json.loads(handle.read())
    assert out == stored
    assert stored["route_verdict"] == "ROUTE_III_B_PARTIAL"
    assert stored["ir_lock_verdict"] == "TAUTOLOGICAL_REENCODING"
