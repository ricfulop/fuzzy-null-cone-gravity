"""Independent verification, mutation, handoff-tamper, and hygiene suite for X-C1-P4/P5."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import shutil
import struct
import subprocess

import pytest
import sympy as sp

import audit_b1_b4
import make_figures
import verdict

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for pycache in LANE_DIR.rglob("__pycache__"):
        if pycache.is_dir():
            shutil.rmtree(pycache)
    for pyc in LANE_DIR.rglob("*.pyc"):
        if pyc.is_file():
            pyc.unlink()


def _load_strict_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=audit_b1_b4._reject_nonfinite)


def _png_dpi(path: Path) -> tuple[float, float]:
    data = path.read_bytes()
    assert data.startswith(b"\x89PNG\r\n\x1a\n")
    pos = 8
    while pos + 8 <= len(data):
        length, ctype = struct.unpack(">I4s", data[pos : pos + 8])
        chunk_data = data[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs":
            ppux, ppuy, unit = struct.unpack(">IIB", chunk_data)
            assert unit == 1, f"Expected PNG metric unit=1, got {unit}"
            return (ppux * 0.0254, ppuy * 0.0254)
        pos += 12 + length
    raise AssertionError(f"No pHYs DPI chunk found in {path.name}")


def test_frozen_gate_and_verdict_unchanged():
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        pytest.skip("Git metadata absent in archive")  # pragma: no cover
    for fname in ("design_gate.json", "verdict.py"):
        res = subprocess.run(
            ["git", "show", f"d06e155:exploratory/wave25_XC1_P4_global_base_audit/{fname}"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        if res.returncode == 0:
            expected_sha = hashlib.sha256(res.stdout).hexdigest()
            actual_sha = hashlib.sha256((LANE_DIR / fname).read_bytes()).hexdigest()
            assert actual_sha == expected_sha, f"Frozen artifact {fname} was modified!"


def test_results_and_overall_verdict():
    gate, gate_sha = verdict.load_gate()
    results = _load_strict_json(LANE_DIR / "results.json")
    assert results["gate_sha256"] == gate_sha
    assert results["compute"]["remote_spend_usd"] == 0

    b1 = results["B1_blowup_ring_and_normal_bundle"]
    assert b1["grade"] == "VERIFIED_PASS"
    assert b1["gamma_node_unique_at_p"] is True
    assert b1["Kbar3"] == 38
    assert b1["normal_bundle"]["splitting"] == "O(5) + O(1)"
    assert b1["normal_bundle"]["exceptional_surface"] == "F_4"
    assert b1["cP_pairings"] == {"H": 3, "S": 2, "G": 5, "P": -4, "Kbar": 3}
    assert b1["hypercharge_c_squared"] == -2
    assert b1["pinned_p4_match"] is True

    b2 = results["B2_base_loci_and_restriction_surjectivity"]
    assert b2["grade"] == "CORRECTION_NEEDED"
    assert b2["gamma0_fixed_component_P"] is True
    assert b2["other_seven_surjective"] is True
    assert b2["gamma0_all_basis_w0_divisible_on_E1"] is True
    g0 = b2["coefficients"]["gamma0"]
    assert g0["ord_P"] == 1
    assert g0["ord_G"] == 0
    assert g0["ord_C0_on_S"] == 1
    assert g0["dim_h0_B"] == 244
    assert g0["dim_h0_S"] == 58
    assert g0["dim_im_rho"] == 54
    assert g0["dim_coker_rho"] == 4
    assert g0["x3_zero_chart_verified"] is True
    for name, entry in b2["coefficients"].items():
        if name != "gamma0":
            assert entry["ord_P"] == 0
            assert entry["ord_G"] == 0
            assert entry["dim_coker_rho"] == 0
            assert entry["surjective_to_S"] is True
            assert entry["x3_zero_chart_verified"] is True
    for sc in ("subcase_A", "subcase_B"):
        gw = b2["global_witnesses"][sc]
        assert gw["all_checks_pass"] is True
        assert gw["ord_q1_CH"] == 6
        assert gw["ord_q2_CH"] == 5
        assert gw["c0_divides_CH"] is False
        assert gw["six_distinct_C1_C2_nodes"] is True
        assert gw["SO12_transverse_detJ_nonzero"] is True

    b3 = results["B3_global_flatness_and_singularities"]
    assert b3["grade"] == "VERIFIED_PASS"
    assert b3["weierstrass_disc_identity_ok"] is True
    assert b3["delta5_factorization_verified"] is True
    ko = b3["kodaira_orders"]
    assert ko["S_GUT"] == [0, 0, 5]
    assert ko["T_10"] == [2, 3, 7]
    assert ko["C_H_5_0"] == [0, 0, 6]
    assert ko["M_5_1"] == [0, 0, 6]
    assert ko["E6_Yukawa"] == [3, 4, 8]
    assert ko["SO12_Yukawa"] == [2, 3, 8]
    assert ko["SU7_Yukawa"] == [0, 0, 7]
    assert ko["nonflat_trigger_b1_b2_0"] == [4, 6, 12]
    assert ko["along_P_generic"] == [0, 0, 0]
    assert ko["along_C0_P_cap_S"] == [0, 0, 5]
    assert ko["at_qC0_subcaseA"] == [0, 0, 6]
    assert ko["at_qC0_subcaseB"] == [0, 0, 6]
    assert b3["b2_meets_S"] is False
    assert b3["flat_S_Kbar_basis"] == [0, -2, 2]
    assert b3["flat_S_Kbar_b2"] == 0
    assert b3["gamma4_dim_h0_B"] == 6

    b4 = results["B4_p4b_yukawa_incidence"]
    assert b4["grade"] == "CORRECTION_NEEDED"
    iv = b4["intersections"]
    assert iv["n_E6"] == 6
    assert iv["n_SO12"] == 10
    assert iv["T_dot_CH"] == 16
    assert iv["T_dot_C1"] == 1
    assert iv["T_dot_C2"] == 15
    assert iv["C1_dot_C2"] == 6
    assert iv["CH_dot_M"] == 74
    assert iv["n_SU7_total"] == 64
    assert iv["Y3_SU7_on_C1"] == 3
    assert iv["Y3_SU7_on_C2"] == 61
    assert iv["g_C2"] == 41
    assert b4["jacobian_formula_verified"] is True
    assert b4["global_witnesses_SO12_transverse_proven"] is True
    assert b4["pinned_p4b_match"] is True

    b5 = results["B5_p5_g4_flux_and_tadpole"]
    assert b5["grade"] == "OBSTRUCTED_SCOPED"
    assert b5["B5a_p5_fourfold_ring_and_euler"]["grade"] == "VERIFIED_PASS"
    assert b5["B5b_vertical_flux_and_tadpole"]["grade"] == "OBSTRUCTED_SCOPED"

    b6 = results["B6_lean_certificates"]
    assert b6["grade"] == "VERIFIED_PASS"
    assert b6["returncode"] == 0
    assert b6["zero_warnings"] is True
    assert b6["theorem_count"] == 13
    assert all(b6["source_checks"].values())
    assert b6["axioms_allowed_only"] is True
    assert b6["mutations_killed_count"] == 5
    assert b6["mutations_total"] == 5

    recomputed_verdict = verdict.compute_verdict(results["verdict"]["grades"], gate=gate, gate_sha256=gate_sha)
    assert results["verdict"]["verdict"] == "AUDIT_OBSTRUCTED_SCOPED"
    assert results["verdict"] == recomputed_verdict


def test_mutation_b2_gamma0_degree_change():
    """Mutating gamma0 H-degree 14->15 clears fixed component P and cokernel."""
    base_g0 = audit_b1_b4.compute_global_sections(14, 11, 4, check_x3_zero=False)
    assert base_g0["ord_P"] == 1
    assert base_g0["dim_coker_rho"] == 4

    mut_g0 = audit_b1_b4.compute_global_sections(15, 11, 4, check_x3_zero=False)
    assert mut_g0["ord_P"] == 0
    assert mut_g0["dim_coker_rho"] == 0


def test_mutation_b2_perturbing_beta0_breaks_higgs_split():
    """Moving beta0 away from q_{C0} drops ord_{q1}(C_H) from 6 to 5 (C_H no longer splits E1)."""
    secs = {
        k: audit_b1_b4.compute_global_sections(v[0], -v[1], -v[2], check_x3_zero=False)
        for k, v in audit_b1_b4.DIVISOR_COEFFS.items()
    }
    x0, x1, x2, x3 = sp.symbols("X0 X1 X2 X3")
    v0, v1, v2 = sp.symbols("v0 v1 v2")
    w0, w2 = sp.symbols("w0 w2")
    vars_x, vars_v, vars_w = (x0, x1, x2, x3), (v0, v1, v2), (w0, w2)

    _, b1_s = audit_b1_b4._solve_section_for_target_leading_form(
        secs["b1"], w0 - w2, vars_x, vars_v, vars_w, extra_interior_shift=2
    )
    c_g1 = w2**3 + 2 * w0 * w2**2 + w0**3
    _, g1_s = audit_b1_b4._solve_section_for_target_leading_form(
        secs["gamma1"], c_g1, vars_x, vars_v, vars_w, extra_interior_shift=1
    )
    _, g0_s = audit_b1_b4._solve_section_for_target_leading_form(
        secs["gamma0"], w0 * c_g1, vars_x, vars_v, vars_w, extra_interior_shift=1
    )
    # Perturb beta0 at q_{C0}=[0:1] cleanly by adding w2^2 term
    _, beta0_mut_s = audit_b1_b4._solve_section_for_target_leading_form(
        secs["beta0"], w0 * (w0 - w2) + w2**2, vars_x, vars_v, vars_w, extra_interior_shift=2
    )
    ch_mut = sp.expand(b1_s * g0_s - beta0_mut_s * g1_s)
    assert audit_b1_b4._vanishing_order_at_point(ch_mut, vars_v, "q1") == 5


def test_mutation_b3_nonflat_trigger_and_b4_y2_collision():
    """Mutating b2->theta*b2 triggers (4,6,12) non-flat locus; E1|gamma1 breaks Y2_on_C1=0."""
    th, b1, b2, beta0, gam0, gamma1, gamma2, gamma3, gamma4 = sp.symbols(
        "th b1 b2 beta0 gam0 gamma1 gamma2 gamma3 gamma4"
    )
    # Non-flat mutation: set b2 = th * b2 on S, restrict to b1 = 0
    f_m, g_m, d_m = audit_b1_b4.weierstrass_p112_quartic(
        th * beta0,
        0,
        th * b2,
        th**3 * gam0,
        th**2 * gamma1,
        th**2 * gamma2,
        th**2 * gamma3,
        th**2 * gamma4,
    )
    assert audit_b1_b4._kodaira_orders(f_m, g_m, d_m, th) == (4, 6, 12)

    # B4 Y2 mutation: if E1 | gamma1 (gamma1_S gains one E1 vanishing, leaving 8h-4E1-3E2), C1 cap T hits SO(12)
    # Formally check intersection: (8h - 4E1 - 3E2) . E1 = 4 while generic (8h - 3E1 - 3E2) . C1 = 3.
    mut_gamma1_S = (8, 4, 3)
    E1_class = (0, -1, 0)
    assert audit_b1_b4.dp2_intersection(mut_gamma1_S, E1_class) != 3


def test_handoff_tamper_detection():
    """Changing any leaf metric inside handoff.json must break canonical_sha256."""
    doc = _load_strict_json(LANE_DIR / "handoff.json")
    payload = doc["payload"]
    expected = doc["canonical_sha256"]
    assert verdict.canonical_digest(payload) == expected

    for key, mut_val in (
        ("Kbar_B_cubed", 39),
        ("gamma0_dim_coker", 0),
        ("n_SO12", 9),
        ("g_C2", 42),
        ("lean_theorem_count", 12),
    ):
        tampered = copy.deepcopy(payload)
        tampered["headline_metrics"][key] = mut_val
        assert verdict.canonical_digest(tampered) != expected, f"Tamper missed on {key}"

    tampered_grade = copy.deepcopy(payload)
    tampered_grade["probe_grades"]["B3_global_flatness_and_singularities"] = "OBSTRUCTED_SCOPED"
    assert verdict.canonical_digest(tampered_grade) != expected


def test_figure_300dpi_and_arial_fonts():
    png_path = LANE_DIR / "fig_xc1_p4_audit.png"
    pdf_path = LANE_DIR / "fig_xc1_p4_audit.pdf"
    assert png_path.is_file()
    assert pdf_path.is_file()
    dx, dy = _png_dpi(png_path)
    assert abs(dx - 300.0) <= 1.0
    assert abs(dy - 300.0) <= 1.0
    fonts = make_figures.verify_pdffonts_arial(pdf_path)
    assert set(fonts).issubset({"ArialMT", "Arial-BoldMT"})


def test_report_md_structure_and_decisions_rows():
    report_txt = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    for required_token in (
        "AUDIT_OBSTRUCTED_SCOPED",
        "OBSTRUCTED_SCOPED",
        "VERIFIED_PASS",
        "MAJOR",
        "MINOR",
        "OPEN",
        "Certified",
        "Numerical",
        "## Honest Open Limits",
        "remote spend",
    ):
        assert required_token in report_txt
    lines = (LANE_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    ids = [row.split("\t")[0] for row in lines[1:]]
    assert len(ids) >= 10
    assert len(ids) == len(set(ids))
