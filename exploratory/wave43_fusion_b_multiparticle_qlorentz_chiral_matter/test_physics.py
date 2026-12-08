"""Physics tests: stored stage records plus fast live recomputations of every load-bearing claim."""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import numpy as np  # noqa: E402
import s1_b1_hopf as S1  # noqa: E402
import s2_b1_sewing_area as S2  # noqa: E402
import s3_b1_theorem_a as S3  # noqa: E402
import s4_b2_spectral as S4  # noqa: E402
import verdict as V  # noqa: E402

DESIGN = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
EXPECTED_LABEL = "PARTIAL_HOPF_ONLY + OBSTRUCTED_EXACT_NOGO"


def res(name):
    return C.read_json(HERE / "results" / f"{name}.json")


def closure(j0, jp, jm, p):
    target = np.diag(C.qnum_of_diag(2.0 * np.diag(j0).real, p))
    return C.opnorm(jp @ jm - jm @ jp + target) / max(1.0, C.opnorm(target))


def basis_index(m1, k1, m2, k2, p):
    """Index of |m1> (x) |m2> in D^+_(k1/2) (x) D^+_(k2/2) (weights kappa .. p - kappa)."""
    d2 = p - k2 + 1
    return int(round(m1 - k1 / 2.0)) * d2 + int(round(m2 - k2 / 2.0))


# ---------------------------------------------------------------- baselines
def test_baseline_record_and_inv3_ball():
    s0 = res("s0_baseline")
    thr = DESIGN["thresholds"]
    assert s0["inv2_probe_closed_form_max_abs"] <= thr["inv2_closed_form_abs"]
    assert s0["inv2_committed_max_abs_diff"] <= 1e-12
    assert s0["construction_validity_max_rel"] <= thr["construction_validity_rel"]
    inv3 = C.read_json(C.INV3_DIR / "results.json")
    text = json.dumps(inv3)
    match = re.search(r"\[21\.2372893605 \+/- ([0-9.e-]+)\]", text)
    assert match, "INV-3 Euclidean root ball not found"
    assert abs(float(s0["inv3_euclidean_root_40_digits"]) - 21.2372893605) <= float(match.group(1))
    assert s0["anomaly_sm48"] == "73/30" and s0["weyl_share"] == "144/292"


# ---------------------------------------------------------------- B1 Hopf coproduct
def test_hopf_closure_and_primitive_failure_live():
    for p in (7, 9, 10):
        for (k1, s1), (k2, s2) in (((4, 1), (1, 1)), ((4, -1), (1, 1)), ((4, 1), (4, 1))):
            m1, m2 = C.dj_module(k1, p, s1), C.dj_module(k2, p, s2)
            assert closure(*C.coproduct(m1, m2, p, "hopf"), p) < 1e-12
            assert closure(*C.coproduct(m1, m2, p, "hopf_op"), p) < 1e-12
            assert closure(*C.coproduct(m1, m2, p, "prim"), p) > 1.0


def test_defect_is_a_function_of_total_weight_live():
    p = 14
    for (k1, m1), (k2, m2), big_m in (((4, 2), (4, 3), 5.0), ((4, 2), (1, 0.5), 2.5), ((4, 2), (4, 2), 4.0)):
        j0, jp, jm = C.coproduct(C.dj_module(k1, p, 1), C.dj_module(k2, p, 1), p, "hopf")
        x, y, l = C.boosts(j0, jp, jm)
        d = x @ y - y @ x + 1j * l
        psi = np.zeros(d.shape[0], dtype=complex)
        psi[basis_index(m1, k1, m2, k2, p)] = 1.0
        expect = abs(big_m - C.qnum(2.0 * big_m, p) / 2.0)
        assert abs(np.linalg.norm(d @ psi) - expect) < 1e-12
        p_big = 16386
        approx = big_m * (4.0 * big_m ** 2 - 1.0) * math.pi ** 2 / (6.0 * p_big ** 2)
        assert abs(abs(big_m - C.qnum(2.0 * big_m, p_big) / 2.0) / approx - 1.0) < 1e-5


def test_r_matrix_intertwines_live():
    p = 8
    g, f = C.dj_module(4, p, 1), C.dj_module(1, p, 1)
    h = C.coproduct(g, f, p, "hopf")
    hop = C.coproduct(g, f, p, "hopf_op")
    rm = C.r_matrix(g, f, p)
    for x, y in zip(h, hop):
        assert C.opnorm(rm @ x - y @ rm) <= 1e-12 * C.opnorm(rm) * C.opnorm(x)


def test_hopf_defect_scaling_record():
    s1 = res("s1_b1_hopf")
    g = s1["gate_fields"]
    assert V.scaling_slope(g["probe_defect_by_rung"]) < -1.99
    assert V.scaling_slope(g["ir_defect_by_rung"]) < -1.99
    assert g["probe_defect_by_rung"][-1] < 3.1e-6 and g["ir_defect_by_rung"][-1] < 1.6e-6
    top = s1["rows"][-1]
    assert abs(top["scaling_ratio_probe"] - 1.0) < 1e-6 and abs(top["scaling_ratio_gf"] - 1.0) < 1e-6
    assert V.scaling_slope([r["H_probe_secondary"] for r in s1["rows"]]) > -1.05
    assert V.scaling_slope([r["first_action_delta"] for r in s1["rows"]]) > -1.01
    assert s1["diagnostics"]["unbraided_closure_min"] > 2.0
    assert min(g["nonclosure_rel"] for g in s1["g_nonclosure"]) > 2.0


def test_full_hopf_certificate_live():
    for p in (10, 11, 12):
        m_star = p // 2 + 1
        assert C.qnum(2.0 * m_star, p) < 0.0 and C.qnum(2.0 * (m_star - 1), p) > -1e-12
        d = p - 3
        count = [sum(1 for a in range(d) for b in range(d) if a + b == s) for s in range(2 * d - 1)]
        assert count[m_star - 4] == count[m_star - 5] + 1
        j0, jp, jm = C.coproduct(C.dj_module(4, p, 1), C.dj_module(4, p, 1), p, "hopf")
        lw = S1.lowest_weight_vectors(j0, jm, 2 * m_star)
        v = lw[:, 0]
        assert np.linalg.norm(jm @ v) < 1e-10 * np.linalg.norm(v)
        jmjp_v = jm @ (jp @ v)
        assert np.linalg.norm(jmjp_v - C.qnum(2.0 * m_star, p) * v) < 1e-10 * np.linalg.norm(v)
    s1 = res("s1_b1_hopf")
    assert all(s1["gate_fields"]["full_hopf_indefinite_by_rung"])
    assert all(r["physical_gg"]["shapovalov_positive"] and r["physical_gf"]["shapovalov_positive"]
               for r in s1["rows"])


def test_braiding_is_not_a_fermi_sign():
    for b in res("s1_b1_hopf")["braiding"]:
        lam_ff = complex(b["ff"][0]["lambda_re"], b["ff"][0]["lambda_im"])
        assert abs(lam_ff - 1.0) < 2.0 / b["p"] and abs(lam_ff + 1.0) > 1.9
        assert abs(b["ff"][0]["p_times_dev"] - math.pi / 2.0) < 0.01


# ---------------------------------------------------------------- B1 sewing and area
def test_koszul_identity_and_graded_positivity_live():
    delta = C.qnum(2.0, 34)
    for n in range(2, 12):
        states, _lm = S2.loop_matrix(n)
        gb = S2.gram_matrix(n, delta)
        gn = S2.gram_matrix(n, -delta)
        svec = np.array([S2.nest_sign(s) for s in states], dtype=float)
        assert np.max(np.abs(gn - (-1) ** (n // 2) * svec[:, None] * gb * svec[None, :])) == 0.0
        assert S2.koszul(n) == (-1) ** (n // 2)
        assert S2.inertia(S2.koszul(n) * gn)["ghosts"] == 0
        naive = S2.inertia(gn)["ghosts"]
        assert naive == (len(states) if (n // 2) % 2 else 0)


def test_mixed_graviton_fermion_live():
    delta = C.qnum(2.0, 34)
    for nf in range(0, 8):
        npts = 4 + nf
        states, _lm = S2.loop_matrix(npts)
        proj = S2.jones_wenzl(states, -delta)
        form = S2.koszul(nf) * S2.compressed_form(S2.gram_matrix(npts, -delta), proj)
        assert S2.inertia(form)["ghosts"] == 0
        assert ((nf + 4) // 2) % 2 == ((nf * (nf - 1)) // 2) % 2


def test_sewing_and_area_record():
    s2 = res("s2_b1_sewing_area")
    g = s2["gate_fields"]
    assert g["graded_ghosts_total"] == 0 and g["mixed_graded_ghosts_total"] == 0
    assert g["koszul_identity_residual_max"] == 0.0
    assert s2["diagnostics"]["naive_ghosts_per_area"] == [625] * 10
    assert s2["diagnostics"]["mixed_naive_ghosts_per_area"] == [101] * 10
    assert abs(g["alpha_local_top"] - 1.0) < 0.005
    assert g["subdivision_max_dev_nats"] < 1e-9
    assert s2["subdivision"]["fermion_graded_max_dev_nats"] == 0.0
    assert abs(s2["subdivision"]["fermion_ungraded_max_dev_nats"] - 2.0 * math.log(2.0)) < 1e-12
    exact = [row for row in s2["area"] if row["area"] <= S2.EXACT_AREA_MAX]
    assert len(exact) == 6 and all(row["exact_integer_glue_max_abs_diff"] == 0 for row in exact)


# ---------------------------------------------------------------- B1 Theorem A
def test_theorem_a_live_small_rung():
    p = 10
    for kt in (5, 8):
        st = C.bw_statistics(S3.physical_blocks(kt, p))
        assert st["identity_residual_rel"] < 1e-12
        assert st["k_bw"] >= st["l_rms"] >= kt / 2.0
        assert st["stationarity"] < 1e-12 and st["kms_residual"] < 1e-12


def test_theorem_a_record():
    s3 = res("s3_b1_theorem_a")
    assert len(s3["rungs"]) == 43
    for r in s3["rungs"]:
        assert r["k_bw"] >= r["l_rms"] >= r["floor"]
        assert r["identity_residual_rel"] < 1e-12 and r["kms_residual"] < 1e-12
    assert s3["diagnostics"]["H_min_l_minus_floor"] > 1.0
    assert s3["empty_sectors"] == [{"model": "H", "p": 8, "sector": "two_graviton_physical"}]


# ---------------------------------------------------------------- B2 spectral
def test_b2_interlacing_live():
    lat = S4.b2q_lattice(128)
    sol = S4.solve_gaps(lat)
    assert lat.n_max == 16 == sol["ghost_count"]
    assert np.all(sol["residues"] < 0.0) and sol["sum_rule_rel"] < 1e-9
    zeros, t = sol["zeros"], lat.t
    assert zeros[0] > 0.0 and np.all(zeros < t) and np.all(zeros[1:] > t[:-1])
    xs = -np.geomspace(1e-6, 1e3, 200)
    assert np.all(S4.f_literal(lat, xs) > 0.0)
    above = np.geomspace(t[-1] * (1 + 1e-9), t[-1] * 1e3, 200)
    assert np.all(S4.f_literal(lat, above) < 0.0)
    assert abs(t[-1] - 1.0 / C.level_primary(128)) < 1e-15


def test_b2_record():
    s4 = res("s4_b2_spectral")
    g = s4["gate_fields"]
    assert g["ghost_count_by_rung"] == g["n_levels_by_rung"] == [16 * 2 ** i for i in range(10)]
    assert g["max_ghost_residue"] < 0.0 and g["residue_sum_rule_rel_max"] < 1e-9
    assert abs(g["ir_log_slope_ratio_top"] - 1.0) < 0.02 and g["weight_above_edge"] == 0.0
    d = s4["diagnostics"]
    assert d["inv3_windings"] == [[0, 0]] and set(d["uhp_windings"]) == {0}
    assert max(d["task_W_prime"]) < 1e-3
    assert d["horizon_W_prime"][0] < 1.0 < d["horizon_W_prime"][1]
    for row in s4["rows"][1:]:
        u = row["unitary_horizon_map"]
        assert u["tachyon_expected"] and u["tachyon_residue"] < 0.0
    assert g["angular_channel_weight_dev_max"] > 0.1 and d["angular_bilinear_dev_max"] < 1e-12


def test_angular_bilinear_orthogonality_live():
    row = S4.channel_weights(2, 4, 12)
    assert row["bilinear_dev_max"] < 1e-12 and row["kernel_dim"] == 1


# ---------------------------------------------------------------- summary and verdict
def test_summary_and_verdict_consistency():
    summary = res("summary")
    out = V.reduce(summary)
    rec = res("verdict")
    assert out["label"] == rec["label"] == EXPECTED_LABEL
    assert rec["matches_preregistered"] is True
    assert rec["summary_sha256"] == C.sha256_file(HERE / "results" / "summary.json")
    flags = rec["flags"]
    assert flags["B1_PASS"] and not flags["B2_PASS"] and flags["O1_B2_INTERLACING"] and flags["O2_B1_FULL_HOPF"]
    assert not flags["O3_B2_ANGULAR"] and flags["LEAN_OK"] and flags["NOGO_EXACT"]
    assert summary["b1"]["hopf"] == res("s1_b1_hopf")["gate_fields"]
    assert summary["b2"] == res("s4_b2_spectral")["gate_fields"]
    assert summary["b1"]["theorem_a"] == res("s3_b1_theorem_a")["gate_fields"]
