"""Physics tests: the committed results against the frozen reducer and the Lean literals, plus small live
recomputations of the constructions (principal-series compression, UV edge, Curtright-Zachos map, Koszul
signs, charged gff norm, Theorem A, anomaly table)."""
from __future__ import annotations

import ast
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common as C  # noqa: E402
import verdict as V  # noqa: E402

RES = HERE / "results"
LEAN_FILE = HERE / "lean" / "Wave45Principal3D.lean"
LABEL = "PRINCIPAL3D_UNITARY_BREAKTHROUGH"
JSON_REL = 1e-11  # stored floats carry 12 significant digits


def load(name: str):
    return C.read_json(RES / name)


def lean_text() -> str:
    with open(LEAN_FILE, "r", encoding="utf-8") as handle:
        return handle.read()


def lean_literal(pattern: str):
    """Parse the Lean list literal that follows pattern (tuples written with parentheses)."""
    text = lean_text()
    start = text.index(pattern) + len(pattern)
    depth, end = 0, start
    while True:
        ch = text[end]
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
            if depth == 0:
                break
        end += 1
    body = text[text.index("[", start):end + 1]
    return ast.literal_eval(re.sub(r"\s+", " ", body))


def bools(flags: dict) -> dict:
    return {k: v for k, v in flags.items() if isinstance(v, bool)}


# ---------------------------------------------------------------------------
# Verdict and reducer
# ---------------------------------------------------------------------------
def test_frozen_reducer_reproduces_the_verdict():
    summary = load("summary.json")
    verdict = load("verdict.json")
    out = V.reduce(summary)
    assert out["label"] == verdict["label"] == LABEL == verdict["expected_label"]
    assert bools(out["flags"]) == bools(verdict["flags"])
    assert verdict["matches_preregistered"] is True
    assert verdict["summary_sha256"] == C.sha256_file(RES / "summary.json")
    assert verdict["predictions_check"]["all_hold"] is True
    flags = verdict["flags"]
    for key in ("COMMON", "LEAN_OK", "CORE_A", "CONTROL_B", "UV_EDGE_B", "NOGO_CERT", "SINGLE_A", "TWO_UNITARY_A",
                "HOPF_A", "DEFORMED_A", "CHIRAL_A", "SEW_A", "AREA_A", "THEOREM_A_A", "HERM_EXACT_ZERO_B"):
        assert flags[key] is True, key
    assert flags["HERM_EXACT_ZERO_A"] is False and flags["DEFORMED_B"] is False


def test_common_reproductions():
    s0 = load("s0_baseline.json")["common_summary"]
    assert s0["w44_floor_reproduction_max_abs"] == 0.0
    assert s0["audit_charged_reproduction_max_abs"] <= 1e-12
    assert s0["construction_validity_max_rel"] <= 1e-10


def test_summary_lean_block_matches_status():
    lean = load("summary.json")["lean"]
    st = load("lean_status.json")
    assert lean == {"errors": 0, "warnings": 0, "sorry": 0, "theorems": st["theorem_count"],
                    "mutations_total": st["mutations_total"], "mutations_killed": st["mutations_killed"],
                    "nogo_theorems": len(st["nogo_theorems"])}
    assert st["theorem_count"] == 124 and st["mutations_total"] == st["mutations_killed"] == 73


# ---------------------------------------------------------------------------
# Unitarity, 15 commutators, UV edge
# ---------------------------------------------------------------------------
def test_unitarity_A_rounding_B_exact():
    d = load("summary.json")["designs"]
    herm = ("single_herm_by_rung", "two_herm_by_rung", "ir_boost_single_by_rung", "ir_boost_two_by_rung")
    assert max(max(d["A"]["unitarity"][k]) for k in herm) <= 1e-13
    assert all(v == 0.0 for k in herm for v in d["B"]["unitarity"][k])
    for design in ("A", "B"):
        assert max(d[design]["unitarity"]["ir_spectral_lb_by_rung"]) <= 1e-13
    assert d["A"]["unitarity"]["herm_exact_zero"] is False and d["B"]["unitarity"]["herm_exact_zero"] is True


def test_comm15_scaling_and_exact_pairs():
    d = load("summary.json")["designs"]
    a, b = d["A"]["comm15"], d["B"]["comm15"]
    for key in ("single_worst_by_rung", "two_worst_by_rung"):
        slope = V.scaling_slope(a[key])
        assert abs(slope + 2.0) <= 0.05 and slope <= -0.99, (key, slope)
        assert all(x > y for x, y in zip(a[key], a[key][1:])), key
    assert max(a["asymptotic_single_rel_top"], a["asymptotic_two_rel_top"]) <= 1e-5
    top = V.DESIGN["thresholds"]["monotone_rungs"]
    for key in ("closed_form_single_by_rung", "closed_form_two_by_rung", "exact_pairs_single_by_rung",
                "exact_pairs_two_by_rung"):
        assert max(a[key][-top:]) <= 1e-13, key
        assert a[key][0] > a[key][-1], key  # leakage at the low rungs, rounding at the top
    assert max(max(b["exact_pairs_single_by_rung"]), max(b["exact_pairs_two_by_rung"])) <= 1e-13
    assert max(b["single_worst_by_rung"] + b["two_worst_by_rung"]) <= 1e-13


def test_uv_edge_norms_match_the_lean_rungs():
    rungs = lean_literal("def edgeRungs : List (Int × Int × Int) :=")
    edge = load("s1_unitarity_comm15.json")["uv_edge_B"]
    assert edge["edge_law_residual_max"] <= 1e-13
    norms = edge["edge_norm_by_rung"]
    assert len(rungs) == len(norms) == len(C.AREAS)
    for (j, num, den), value, area in zip(rungs, norms, C.AREAS):
        assert j == 2 + C.shells(area)
        jj = Fraction(j)
        exact = jj * (2 * jj + 3) * ((jj + 1) ** 2 - 4) * ((jj + 1) ** 2 + 1) / ((jj + 1) ** 2 * (4 * (jj + 1) ** 2 - 1))
        assert exact == Fraction(num, den)
        assert abs(value - num / den) <= JSON_REL * value
    assert all(x < y for x, y in zip(norms, norms[1:]))


def test_a1_diagnostic_is_order_one_over_p():
    a1 = load("s1_unitarity_comm15.json")["a1_diagnostic"]
    assert abs(a1["slope_top"] + 1.0) <= 0.05
    assert a1["single_herm_max"] <= 1e-13


# ---------------------------------------------------------------------------
# Hopf layer
# ---------------------------------------------------------------------------
def test_hopf_layer_records():
    d = load("summary.json")["designs"]
    a, b = d["A"]["hopf"], d["B"]["hopf"]
    assert max(a[k][-1] for k in ("closure_by_rung", "r_matrix_by_rung", "qybe_by_rung")) <= 1e-10
    assert a["coassociativity_max"] <= 1e-12 and max(a["star_compat_by_rung"]) <= 1e-12
    assert b["noncocommutative_min"] == 0.0 and a["noncocommutative_min"] >= 1e-8
    nonco = load("s2_hopf.json")["designs"]["A"]["noncocommutative_by_rung"]
    scaled = [v * C.p_of(area) for v, area in zip(nonco, C.AREAS)]
    assert max(scaled) / min(scaled) <= 1.01


# ---------------------------------------------------------------------------
# Chirality, sewing, area
# ---------------------------------------------------------------------------
def test_chirality_records():
    s3 = load("s3_chirality_sewing_area.json")["designs"]
    for design in ("A", "B"):
        g = s3[design]["chirality"]["gated"]
        assert g["mirror_components_total"] == 0 and g["weyl_intertwiner_dim"] == 0
        assert g["control_intertwiner_dim"] == 1 and g["anomaly_sums_zero"] is True
        assert g["centrality_residual_max"] <= 1e-11
    assert s3["B"]["chirality"]["gated"]["casimir_gap_min"] == 1.0
    gaps = s3["A"]["chirality"]["casimir_gap_by_rung"]
    assert all(0.0 < (1.0 - g) * C.p_of(area) ** 2 <= 10.0 for g, area in zip(gaps, C.AREAS))


def test_sewing_sectors_match_the_lean_counts():
    inherited = [list(s) for s in lean_literal("ghostSectors inherited =")]
    assert len(inherited) == 21
    for design in ("A", "B"):
        top = load("s3_chirality_sewing_area.json")["designs"][design]["sewing"]["rungs"][-1]
        f_rows, doubled, mixed = top["f_rows"], top["doubled_rows"], top["mixed_rows"]
        assert top["inherited_negative_definite_f_sectors"] == inherited
        assert (len(f_rows), sum(r["dim"] for r in f_rows)) == (48, 1911)
        neg = [r for r in f_rows if r["inherited_ghosts"] > 0]
        assert [[r["n"], r["t"]] for r in neg] == inherited
        assert all(r["inherited_ghosts"] == r["dim"] for r in neg) and sum(r["dim"] for r in neg) == 923
        assert all((r["t"] % 4 in (2, 3)) == (r["inherited_ghosts"] > 0) for r in f_rows)
        assert (len(doubled), sum(r["dim"] for r in doubled)) == (255, 1848)
        dneg = [r for r in doubled if r["inherited_ghosts"] > 0]
        assert len(dneg) == 120 and sum(r["inherited_ghosts"] for r in dneg) == 912
        assert all(r["inherited_ghosts"] == r["dim"] for r in dneg)
        assert sum(r.get("outgoing_ghosts", 0) for r in f_rows + doubled + mixed) == 0
        assert sum(r.get("bosonic_ghosts", 0) for r in f_rows + mixed) == 0
        assert min(r["outgoing_min_rel_eig"] for r in f_rows + mixed if "outgoing_min_rel_eig" in r) > 0.0


def test_charged_gff_norm_is_q5_over_q3():
    for design in ("A", "B"):
        rows = load("s3_chirality_sewing_area.json")["designs"][design]["sewing"]["rungs"]
        for row in rows:
            ch = row["charged_gff"]
            y = row["delta"] ** 2 - 4.0
            closed = (y * y + 5.0 * y + 5.0) / (y + 3.0)
            assert ch["rank"] == 1 and ch["outgoing_ghosts"] == 0 and ch["inherited_ghosts"] == 1
            assert ch["norm_rel_err"] <= 1e-12 and abs(ch["norm"] - closed) <= 1e-9 * closed
            if design == "B":
                assert row["delta"] == 2.0 and abs(ch["norm"] - 5.0 / 3.0) <= 5e-12
            else:
                assert ch["norm"] > 5.0 / 3.0
    p34 = load("s3_chirality_sewing_area.json")["designs"]["A"]["sewing"]["rungs"][0]
    assert p34["p"] == 34
    exact = float(C.qbr_mp(5, 34, "A") / C.qbr_mp(3, 34, "A"))
    assert abs(p34["charged_gff"]["norm"] - exact) <= JSON_REL * exact


def test_area_rows_match_the_lean_dimensions():
    for design in ("A", "B"):
        area = load("s3_chirality_sewing_area.json")["designs"][design]["area"]
        top = area["rows"][-1]
        assert (top["area"], top["dim_g"], top["D_gg"]) == (65536, 285, 81225)
        for row in area["rows"]:
            n = C.shells(row["area"])
            assert row["dim_g"] + 4 == (n + 3) ** 2 and row["D_gg"] == row["dim_g"] ** 2
            assert row["N_cell"] == C.n_cell_of_area(row["area"])
            assert all(v == 0 for v in row["subdivision_integer_diff"].values())
        assert area["integer_glue_max_abs_diff"] == 0
        assert abs(area["gated"]["alpha_local_top"] - 1.0) <= 0.01
        assert area["gated"]["subdivision_max_dev_nats"] <= 1e-9


def test_theorem_a_records():
    d = load("summary.json")["designs"]
    s4 = load("s4_theorem_a.json")["designs"]
    for design in ("A", "B"):
        g = d[design]["theorem_a"]
        assert g["identity_residual_max"] <= 1e-9
        assert s4[design]["min_d_over_l"] >= 1.0
        directions = {r["direction"] for r in s4[design]["single_rows"]}
        assert directions == {"xy", "xz", "yx", "yz", "zx", "zy"}
    assert d["B"]["theorem_a"]["direction_spread_max"] <= 1e-8
    assert s4["B"]["top_shell_weight_min_bw"] >= 0.99


# ---------------------------------------------------------------------------
# Live recomputations (small, fast)
# ---------------------------------------------------------------------------
def test_live_gn_compression_is_hermitian_with_central_casimir():
    for k02, rho in ((4, 1.0), (1, 1.0), (-1, 1.0)):
        cl = C.gn_classical(k02, rho, 4)
        gens = cl["L"] + cl["K"]
        assert all(float(np.max(np.abs(x - x.conj().T))) == 0.0 for x in gens)
        c2 = sum(cl["L"][i] @ cl["K"][i] for i in range(3))
        assert float(np.max(np.abs(c2 - (k02 / 2.0) * rho * np.eye(cl["dim"])))) <= 1e-12


def test_live_uv_edge_law():
    cl = C.gn_classical(4, 1.0, 4)
    lx, ly, lz = cl["L"]
    kx, ky, _kz = cl["K"]
    d = kx @ ky - ky @ kx + 1j * lz
    top = C.top_mask(cl)
    j = cl["shell2"].max() / 2.0
    _a, c_abs2, _c = C.gn_coeffs(2.0, 1.0)
    law = 1j * (2 * j + 3) * c_abs2(j + 1) * lz * np.outer(top, top)
    assert float(np.max(np.abs(d - law))) <= 1e-13 * C.opnorm(d)
    assert abs(C.opnorm(d) - j * (2 * j + 3) * c_abs2(j + 1)) <= 1e-12 * C.opnorm(d)
    assert float(np.max(np.abs(d[~top][:, ~top]))) <= 1e-13


def test_live_cz_star_closed_forms_and_cubic_law():
    p = 34
    for name in ("f", "g"):
        k02, rho = C.PARTICLES[name]
        cl = C.gn_classical(k02, rho, C.N_VALID)
        hop = C.cz_deform(cl, p, "A")
        assert max(C.star_residuals(hop).values()) <= 1e-13
        lops, kops = C.cartesian(hop)
        assert max(float(np.max(np.abs(x - x.conj().T))) for x in lops + kops) <= 1e-13
        assert float(np.max(np.abs(kops[2] - cl["K"][2]))) <= 1e-13
        dd = C.defects_dense(lops, kops)
        cf = C.closed_forms_dense(hop)
        ir = C.ir_mask(cl, C.IR_SINGLE)
        for pair in C.PAIR_NAMES:
            target = cf[pair] if pair in cf else np.zeros_like(dd[pair])
            assert C.opnorm((dd[pair] - target)[:, ir]) <= 1e-12, (name, pair)
        ll, lk = C.cubic_laws(lops[2], kops[2], np.eye(cl["dim"]))
        eps = (math.pi / p) ** 2
        worst = max(C.opnorm(dd[pair][:, ir]) for pair in C.DEFORMED)
        law = eps * max(C.opnorm(ll[:, ir]), C.opnorm(lk[:, ir]))
        assert abs(worst / law - 1.0) <= 0.05, (name, worst, law)


def test_live_koszul_identity_and_inherited_ghosts():
    delta = C.delta_loop(34, "A")
    for n in range(1, 9):
        for t in range(n % 2, n + 1, 2):
            g_plus = C.loop_gram(n, delta, t)
            g_minus = C.loop_gram(n, -delta, t)
            s = np.diag(C.loop_parity_signs(n, t))
            assert np.array_equal(C.outgoing_sign(n, t) * g_minus, s @ g_plus @ s), (n, t)
            assert C.outgoing_sign(n, t) == (-1) ** ((n - t) // 2)
            assert C.inertia(C.outgoing_sign(n, t) * g_minus)[0] == 0
            inherited_neg, _ = C.inertia(C.rev(n) * g_minus)
            assert (inherited_neg == len(g_plus)) == (t % 4 in (2, 3)), (n, t)
            assert inherited_neg in (0, len(g_plus))


def test_live_theorem_a_identity_three_directions():
    cl = C.gn_classical(4, 1.0, 5)
    lops, kops = cl["L"], cl["K"]
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            x = kops[a]
            y = -1j * (lops[b] @ x - x @ lops[b])
            assert float(np.max(np.abs(y - y.conj().T))) <= 1e-12
            stats = C.theorem_a_stats(x, y, lops[b], "bw")
            assert stats["identity_residual_rel"] <= 1e-9 and stats["d_norm"] >= stats["l_norm"]


def test_live_anomaly_table_matches_lean_family():
    sums = C.anomaly_sums()
    assert sums["components"] == 48
    assert all(v == 0 for k, v in sums.items() if k != "components")
    family = lean_literal("def family : List (Int × Int × Int × Int) :=")
    lean_rows = [((3 if c3 else 1) * d2, y6, bl3) for c3, d2, y6, bl3 in family]
    assert lean_rows == [(mult, y6, bl3) for _name, mult, y6, bl3 in C.SM16]
