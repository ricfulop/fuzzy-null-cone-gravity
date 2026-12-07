"""Physics tests: stored stage records plus fast live recomputations of every load-bearing claim."""
from __future__ import annotations

import copy
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import numpy as np  # noqa: E402
import verdict  # noqa: E402

B = 5.0 * math.sqrt(109.0) / 7.0
MIRROR_FLOOR = math.sqrt((2725 / 49) * (1 - math.exp(-6 * math.pi))
                         + (1296 / 49) * (math.exp(-6 * math.pi) - math.exp(-8 * math.pi)))
EXPECTED_LABEL = "PARTIAL_BREAKTHROUGH + STRONGER_NOGO_PROVED"


def res(name):
    return C.read_json(HERE / "results" / f"{name}.json")


def two_sparse_model(j_hi):
    basis, _idx, g = C.gn_sparse(j_hi)
    tot = C.two_sparse(g)
    labels = C.pair_labels(basis, basis)
    cost = np.array([C.omega(a) + C.omega(c) for (a, _b, c, _d) in labels])
    return labels, cost, tot


def bw_moments(x, lz):
    """Theorem A quantities in rho = exp(-2 pi X)/Z (dense)."""
    vals, vecs = np.linalg.eigh(x)
    logw = -2 * math.pi * vals
    w = np.exp(logw - logw.max())
    w /= w.sum()
    rho = (vecs * w) @ vecs.conj().T
    y = -1j * (lz @ x - x @ lz)
    d = x @ y - y @ x + 1j * lz
    tr_ld = np.trace(rho @ lz @ d)
    tr_yy = np.trace(rho @ y @ y).real
    tr_ll = np.trace(rho @ lz @ lz).real
    tr_dd = np.trace(rho @ d.conj().T @ d).real
    return rho, tr_ld, tr_yy, tr_ll, tr_dd


# ---------------------------------------------------------------- baseline
def test_baseline_record():
    s0 = res("s0_baseline")
    assert s0["baseline_b_abs_err"] == 0.0 and s0["b_exact"] == "5*sqrt(109)/7"
    assert s0["exact_profile_matches_gate"] is True and s0["diag_matches_50_over_7"] is True
    assert s0["exact_depth_profile_d_sq"] == {"0": "2725/49", "1": "2725/49", "2": "2725/49", "3": "1296/49",
                                              "4": "0", "5": "0", "6": "0"}
    assert s0["paper2_crosscheck_max_abs"] <= 1e-12
    assert s0["ir_single_shell"]["defect_opnorm"] == 2.0
    assert s0["convention"]["standard_boost_closure_max_residual"] <= 1e-12


def test_baseline_live_static_compression():
    labels, cost, (lx, ly, lz, kx, ky, kz) = two_sparse_model(5)
    pos = {lab: i for i, lab in enumerate(labels)}
    mask = (cost <= 9).astype(float)
    for probe in ((2, 2, 3, 3), (2, -2, 3, -3)):
        v = np.zeros(len(labels), dtype=complex)
        v[pos[probe]] = 1.0
        pkp_y = mask * (ky @ v)
        pkp_x = mask * (kx @ v)
        dv = mask * (kx @ pkp_y) - mask * (ky @ pkp_x) + 1j * mask * (lz @ v)
        assert abs(np.linalg.norm(dv) - B) < 1e-12
        assert abs(abs(np.vdot(v, dv)) - 50 / 7) < 1e-12


# ---------------------------------------------------------------- Theorem A
def test_theorem_a_identity_and_floor_live_spin2():
    _basis, _idx, (lx, _ly, lz), (kx, _ky, _kz) = C.gn_generators(5)
    rho, tr_ld, tr_yy, tr_ll, tr_dd = bw_moments(kx, lz)
    assert abs(tr_ld - 1j * (tr_yy + tr_ll)) <= 1e-9 * (tr_yy + tr_ll)
    assert math.sqrt(tr_dd) >= math.sqrt(tr_ll) >= 1.0
    # the state also commutes with L_x, which pins ||L_z||_rho = ||L_y||_rho and gives the IR floor
    assert np.linalg.norm(rho @ lx - lx @ rho) < 1e-10


def test_theorem_a_needs_a_commuting_state():
    rng = np.random.default_rng(7)
    n = 6
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    b = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    x = (a + a.conj().T) / 2
    lz = (b + b.conj().T) / 2
    _rho, tr_ld, tr_yy, tr_ll, tr_dd = bw_moments(x, lz)
    assert abs(tr_ld - 1j * (tr_yy + tr_ll)) <= 1e-9 * (tr_yy + tr_ll)
    assert tr_dd >= tr_ll * (1 - 1e-12)
    # a state that does not commute with X breaks the identity
    vals, vecs = np.linalg.eigh(lz)
    w = np.exp(-vals)
    rho = (vecs * (w / w.sum())) @ vecs.conj().T
    y = -1j * (lz @ x - x @ lz)
    d = x @ y - y @ x + 1j * lz
    bad = np.trace(rho @ lz @ d) - 1j * (np.trace(rho @ y @ y) + np.trace(rho @ lz @ lz))
    assert abs(bad) > 1e-3


def test_theorem_a_floor_in_every_stage_record():
    for name in ("s1_inv2a", "s2_inv2b", "s3_inv2c"):
        g = res(name)["gate_fields"]
        assert g["theorem_a_identity_residual_max"] <= 1e-9
        for k, l in zip(g["k_bw_by_numeric_rung"], g["l_rms_bw_by_numeric_rung"]):
            assert k >= l * (1 - 1e-9) and k > 1.0
        assert min(g["ir_floor_l_rms_by_numeric_rung"]) >= 1.0
        assert g["k_bw_by_numeric_rung"][-1] > 1e-3


# ---------------------------------------------------------------- Invention 2A
def test_2a_records():
    s1 = res("s1_inv2a")
    g = s1["gate_fields"]
    assert abs(g["probe_op_by_rung"][0] - B) < 1e-12
    assert max(g["probe_op_by_rung"][1:]) <= 1e-12 and max(g["probe_diag_by_rung"][1:]) <= 1e-12
    assert all(abs(e - 2.0) < 1e-12 for e in g["ir_leak_by_rung"])
    assert all(abs(r["ir_leak_extracting_clock"] - 2.0) < 1e-12 for r in s1["rows"])
    assert all(abs(r["gamma2_ir_leak"] - 2.0) < 1e-12 for r in s1["rows"])
    for area, v, m in zip(C.AREAS, g["k_probe_stationary_by_rung"], g["k_probe_stationary_mirror_by_rung"]):
        if area >= 256:
            assert v >= 7.457 and abs(v - MIRROR_FLOOR) < 1e-9
        assert m >= 7.457 and abs(m - MIRROR_FLOOR) < 1e-9
    assert abs(s1["mirror_floor_prediction"] - MIRROR_FLOOR) < 1e-12
    assert s1["construction_validity_max_rel"] <= 1e-10
    for r in s1["bw_single"] + s1["bw_two"]:
        assert r["relocation_max_abs"] <= 1e-12 and r["cross_slack_max"] <= 1e-12
    assert g["kms_residual_max"] <= 1e-10 and g["stationarity_residual_max"] <= 1e-10
    assert g["signaling_max"] <= 1e-30


def test_2a_live_register_and_probe():
    import s1_inv2a as S1

    reg = S1.register_validity(10, 34)
    assert reg["commutator_rel_residual"] <= 1e-12 and reg["e_top_is_zero"] is True
    enlarged = S1.probe_patch(20, 9)
    assert enlarged["norm_sq"] <= 1e-24 and enlarged["delta"] == 0.0 and enlarged["eps"] == 0.0
    at_top = S1.probe_patch(9, 9)
    assert abs(math.sqrt(at_top["norm_sq"]) - B) < 1e-12
    assert abs(S1.closed_form_floor(81, 1) - MIRROR_FLOOR) < 1e-12
    assert abs(S1.closed_form_floor(81, -1) - MIRROR_FLOOR) < 1e-12


# ---------------------------------------------------------------- Invention 2B
def test_2b_records():
    s2 = res("s2_inv2b")
    g = s2["gate_fields"]
    probes = g["probe_op_by_rung"]
    assert all(b < a for a, b in zip(probes, probes[1:]))
    assert probes[-1] <= 1e-3 and g["ir_leak_by_rung"][-1] <= 1e-3 and g["delta_top"] <= 1e-3
    for r in s2["rows"]:
        assert r["probe_minus_analytic"] <= 1e-12 and r["ir_minus_analytic"] <= 1e-12
    top = s2["rows"][-1]
    assert abs(top["scaling_ratio_probe"] - 1) < 1e-5 and abs(top["scaling_ratio_ir"] - 1) < 1e-5
    assert s2["construction_validity_max_rel"] <= 1e-10
    assert all(h["top_closes"] for h in s2["hopf_su11"])
    assert g["signaling_max"] <= 1e-30


def test_2b_live_deformed_closure_and_structure_function():
    import s2_inv2b as S2

    for p in (8, 12):
        v = S2.validity_single(p)
        assert v["closure_rel"] <= 1e-12 and v["vector_relation_rel"] <= 1e-12
        assert v["chebyshev_structure_abs"] <= 1e-12 and v["w_p_minus_2"] <= 1e-12
    pr = S2.probe_patch(16)
    an_probe, an_ir = S2.analytic_probe(16)
    assert abs(pr["probe_op"] - an_probe) <= 1e-12 and abs(pr["ir_leak"] - an_ir) <= 1e-12


# ---------------------------------------------------------------- Invention 2C
def test_2c_records():
    s3 = res("s3_inv2c")
    g = s3["gate_fields"]
    assert max(g["probe_op_by_rung"]) <= 1e-12 and max(g["ir_leak_by_rung"]) <= 1e-12
    assert all(abs(r["ir_leak_fixed_code"] - 2.0) < 1e-12 for r in s3["rows"])
    assert g["signaling_max"] <= 1e-30
    for r in s3["signaling"]:
        assert r["branch_wise"]["max_abs"] > 1.0 and r["branch_wise"]["first_signaling_word_length"] in (4, 6)
    ss = s3["scalar_stress"]
    assert ss["modular_residual_max"] <= 1e-12 and ss["modular_same_stress_gap_nats"] <= 1e-12
    assert abs(ss["scalar_same_stress_gap_nats"] - 0.145839613919) < 1e-12
    assert s3["construction_validity_max_rel"] <= 1e-12
    assert s3["code_overlap"]["min_rel_eig"] >= -1e-12


def test_2c_live_code_probe_ir_and_signaling():
    import s3_inv2c as S3

    assert S3.probe_rung(1)["probe_op"] <= 1e-12
    assert S3.ir_rung(1, False) <= 1e-12
    assert abs(S3.ir_rung(1, True) - 2.0) < 1e-12
    assert S3.code_validity(1)["max_rel"] <= 1e-12
    sig = S3.signaling(1, "1/2")
    assert sig["reduced_state"]["max_abs"] <= 1e-30 and sig["branch_wise"]["max_abs"] > 1.0


# ---------------------------------------------------------------- corners and area
def test_corner_records():
    s4 = res("s4_corner")
    gc = s4["gate_common"]
    assert gc["sew_ghosts_total"] == 0 and gc["sew_min_rel_eig"] >= -1e-12
    assert gc["f_orth_max_dev"] <= 1e-10 and gc["subdivision_max_dev_nats"] <= 1e-9
    for inv in ("2A", "2B", "2C"):
        assert abs(s4["alpha_local_top"][inv] - 1.0) <= 0.01
    assert s4["float_vs_verlinde_max"] <= 1e-9
    for r in s4["area"]:
        if r["area"] <= 4096:
            assert r["exact_integer_glue_max_abs_diff"] == 0
    catalan = {2: 1, 3: 2, 6: 5, 7: 14, 10: 42, 11: 132, 14: 429}
    for row in s4["twisted_noncompact_2B_diagnostic"]:
        for n_text, ghosts in row["ghosts_by_points"].items():
            assert ghosts == catalan.get(int(n_text), 0)


def test_corner_live_gram_and_fblocks():
    import s4_corner as S4

    delta = C.qnum(2, 32)
    for n in range(2, 11):
        assert S4.gram(n, delta)["ghosts"] == 0
    assert S4.gram(6, -delta)["ghosts"] == 5 and S4.gram(8, -delta)["ghosts"] == 0
    assert S4.fblock_orthogonality(12)["max_dev"] <= 1e-10


# ---------------------------------------------------------------- summary and frozen verdict
def test_summary_matches_stage_records():
    summ = res("summary")
    s4 = res("s4_corner")
    for name, fname in (("2A", "s1_inv2a"), ("2B", "s2_inv2b"), ("2C", "s3_inv2c")):
        g = res(fname)["gate_fields"]
        inv = summ["inventions"][name]
        for key, val in g.items():
            assert inv[key] == val, (name, key)
        assert inv["alpha_local_top"] == s4["alpha_local_top"][name]
        assert inv["sew_ghosts_total"] == s4["gate_common"]["sew_ghosts_total"]
    lean = res("lean_status")
    assert summ["lean"]["theorems"] == lean["theorem_count"]
    assert summ["lean"]["mutations_killed"] == lean["mutations_killed"] == lean["mutations_total"]


def test_frozen_verdict_replays():
    summ = res("summary")
    out = verdict.reduce(summ)
    assert out == res("verdict")
    assert out["label"] == EXPECTED_LABEL
    flags = out["flags"]
    assert flags["2A"]["PROBE_BREAK"] and not flags["2A"]["IR_CLEAN"] and not flags["2A"]["PARTIAL"]
    assert flags["2B"]["PARTIAL"] and flags["2C"]["PARTIAL"]
    assert not any(f["KMS_DEFECT_OK"] or f["WALL"] for f in flags.values())


def test_verdict_sensitivity_controls():
    summ = res("summary")
    clean_ir = copy.deepcopy(summ)
    clean_ir["inventions"]["2A"]["ir_leak_by_rung"] = [0.0] * len(C.AREAS)
    assert verdict.reduce(clean_ir)["flags"]["2A"]["PARTIAL"] is True
    wall = copy.deepcopy(summ)
    wall["inventions"]["2B"]["k_bw_by_numeric_rung"][-1] = 0.0
    assert verdict.reduce(wall)["label"] == "WALL_BROKEN_CONSTRUCTIVE"
