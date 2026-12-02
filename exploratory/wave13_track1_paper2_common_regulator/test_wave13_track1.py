"""Wave 13 Track 1 regression suite.

Covers the four modules (fast modes, recomputed here without writing anything), the committed
full-run JSONs, the Lean certificate file, the figure font audit, the banned-token scan, the
decision log and the report. Run from this folder:

    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
    ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -v test_wave13_track1.py

Nothing is skipped: a missing Lean toolchain or pdffonts binary is a failure, not a skip.
"""

from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
for _k, _v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
               ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ.setdefault(_k, _v)

import csv  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import re  # noqa: E402
import struct  # noqa: E402
import subprocess  # noqa: E402
from fractions import Fraction  # noqa: E402
from pathlib import Path  # noqa: E402
from typing import Any, Dict, List  # noqa: E402

import pytest  # noqa: E402

PKG = Path(__file__).resolve().parent
if str(PKG) not in sys.path:
    sys.path.insert(0, str(PKG))

import track1_common as tc  # noqa: E402

FIG_STEMS = ("fig1_spin2_common_regulator", "fig2_amplitudes_crossing_positivity",
             "fig3_pulled_back_corner_states", "fig4_transfer_operator")
RESULT_FILES = ("module1_results.json", "module2_results.json", "module3_results.json",
                "module4_results.json")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
GRIND_THEOREMS = {"Wave13Track1.corner_nu_identity", "Wave13Track1.corner_nu_sq_gt_32_over_3"}


# ----------------------------------------------------------------------------------------------
# Session fixtures
# ----------------------------------------------------------------------------------------------
@pytest.fixture(scope="session", autouse=True)
def _leave_no_bytecode() -> Any:
    """pytest's assertion rewriter may cache this file's bytecode before the module body runs;
    remove any .pyc it left in this folder (and the folder itself once empty) at session end."""
    sys.dont_write_bytecode = True
    yield
    cache = PKG / "__pycache__"
    if cache.is_dir():
        for f in cache.glob("*.pyc"):
            f.unlink()
        if not any(cache.iterdir()):
            cache.rmdir()


def _load(name: str) -> Dict[str, Any]:
    return tc.load_json_strict(PKG / name)


@pytest.fixture(scope="session")
def m1_fast() -> Dict[str, Any]:
    import module1_spin2_gaunt_master_action as m1
    return tc.sanitize_json(m1.run_module1(write_outputs=False, log_decision=False, fast=True))


@pytest.fixture(scope="session")
def m2_fast() -> Dict[str, Any]:
    import module2_helicity_amplitudes_crossing_positivity as m2
    return tc.sanitize_json(m2.run_module2(write_outputs=False, log_decision=False, fast=True))


@pytest.fixture(scope="session")
def m3_fast() -> Dict[str, Any]:
    import module3_pulled_back_corner_states as m3
    return tc.sanitize_json(m3.run_module3(write_outputs=False, log_decision=False, fast=True))


@pytest.fixture(scope="session")
def m4_fast() -> Dict[str, Any]:
    import module4_euclidean_lorentzian_transfer as m4
    return tc.sanitize_json(m4.run_module4(write_outputs=False, log_decision=False, fast=True))


# ----------------------------------------------------------------------------------------------
# Data hygiene: strict JSON, banned token
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", RESULT_FILES)
def test_result_json_is_strict_rfc8259(name: str) -> None:
    raw = (PKG / name).read_text(encoding="utf-8")
    obj = tc.load_json_strict(PKG / name)  # rejects NaN / Infinity / -Infinity and the banned token
    again = json.loads(json.dumps(obj, allow_nan=False))
    assert again == obj
    for bad in ("NaN", "Infinity"):
        assert re.search(rf"(?<![A-Za-z_\"]){bad}(?![A-Za-z_\"])", raw) is None


def test_no_banned_token_in_any_file_or_name() -> None:
    files = [p for p in PKG.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    assert files, "empty package folder"
    text_like = [p for p in files if p.suffix.lower() in (".py", ".json", ".lean", ".md", ".tsv", ".svg", ".txt")]
    assert tc.scan_banned_tokens(text_like) == []
    banned = chr(111) + chr(114) + chr(120)
    assert all(banned not in p.name.lower() for p in files)


# ----------------------------------------------------------------------------------------------
# Module 1: spin-2 common Galerkin-Gaunt master action
# ----------------------------------------------------------------------------------------------
def test_module1_scalar_positive_controls(m1_fast: Dict[str, Any]) -> None:
    q = m1_fast["paper2_scalar_positive_controls"]["quartic_L2"]
    assert (q["full"], q["projected"], q["missing"], q["relative_missing"]) == ("3/35", "69/1225", "36/1225", "12/35")
    s = m1_fast["paper2_scalar_positive_controls"]["sextic_L4"]
    assert (s["full"], s["repeated_projected"], s["missing"]) == ("53/1001", "289/5929", "324/77077")


def test_module1_spin2_channel_fractions_are_exact(m1_fast: Dict[str, Any]) -> None:
    ex = m1_fast["spin2_exact_channel_examples"]
    assert [r["relative_missing_spin0"] for r in ex] == ["1/70", "16/1225", "269/4130"]
    assert [r["relative_missing_spin4"] for r in ex] == ["1", "1", "1"]
    assert all(r["channel_crossing_difference_exact"] == "0" for r in ex)
    full = _load("module1_results.json")["spin2_exact_channel_examples"]
    assert [r["relative_missing_spin0"] for r in full] == ["1/70", "16/1225", "269/4130", "0"]
    assert [r["relative_missing_spin4"] for r in full] == ["1", "1", "1", "0"]
    neg = m1_fast["spin2_exact_sextic_negative_control"]
    assert neg["relative_missing"] == "1/495" and neg["missing_equals_Q_tail_norm"] is True
    # the 625-tuple exact tensor crossing scan runs only in the committed full mode
    cr = _load("module1_results.json")["spin2_exact_tensor_crossing_L2"]
    assert cr["complete_channels_equal_exactly"] == cr["tuples"] == 625
    assert cr["truncated_channels_differ_count"] > 0


def _legendre_tail_fraction(coeffs: List[int], band: int) -> Fraction:
    """Share of int_{-1}^{1} f^2 dx above Legendre degree `band`, by exact Gram-Schmidt."""
    deg = len(coeffs) - 1

    def integ(p: List[Fraction]) -> Fraction:
        return sum((Fraction(2, n + 1) * c for n, c in enumerate(p) if n % 2 == 0), Fraction(0))

    def mul(p: List[Fraction], r: List[Fraction]) -> List[Fraction]:
        out = [Fraction(0)] * (len(p) + len(r) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(r):
                out[i + j] += a * b
        return out

    basis: List[List[Fraction]] = []
    for n in range(deg + 1):
        v = [Fraction(0)] * n + [Fraction(1)]
        for b in basis:
            c = integ(mul(v, b)) / integ(mul(b, b))
            v = [x - c * (b[i] if i < len(b) else 0) for i, x in enumerate(v)]
        basis.append(v)
    f = [Fraction(c) for c in coeffs]
    total = integ(mul(f, f))
    tail = sum((integ(mul(f, b)) ** 2 / integ(mul(b, b)) for b in basis[band + 1:]), Fraction(0))
    return tail / total


def test_module1_fractions_match_lean_legendre_certificates(m1_fast: Dict[str, Any]) -> None:
    """Lean section E recomputes the Module 1 channel fractions from (1-x^2)^2, (1+x)^4 and
    (1-x^2)^2 (1+7x^2); the same polynomials must reproduce the Module 1 values here."""
    ex = m1_fast["spin2_exact_channel_examples"]
    assert _legendre_tail_fraction([1, 0, -2, 0, 1], 2) == Fraction(ex[0]["relative_missing_spin0"])
    assert _legendre_tail_fraction([1, 4, 6, 4, 1], 2) == Fraction(ex[1]["relative_missing_spin0"])
    assert _legendre_tail_fraction([1, 0, 5, 0, -13, 0, 7], 3) == Fraction(ex[2]["relative_missing_spin0"])
    assert _legendre_tail_fraction([1, 0, -2, 0, 1], 4) == 0  # the closed L = 4 band of the committed run


def test_module1_diffeomorphism_closure_and_ward(m1_fast: Dict[str, Any]) -> None:
    ch = m1_fast["spin2_exact_diffeomorphism_checks"]
    assert ch["full_tensor_closure_max_abs"] == 0.0
    assert ch["rotation_closure_on_sigma_alone_max_abs"] == 0.0
    assert ch["projected_defect_plus_flux_max_abs"] == 0.0
    assert ch["tracefree_only_closure_obstruction_max_abs"] > 1.0  # negative control
    assert ch["full_tensor_closure_wrong_sign_max_abs"] > 1.0  # wrong-sign negative control
    for key in ("ward_hierarchy_generic_h", "ward_hierarchy_rotation_h"):
        w = ch[key]
        assert (w["continuum_W1"], w["continuum_W2"], w["continuum_W3"]) == ("0", "0", "0")
        assert (w["finite_L_W1"], w["finite_L_W2"]) == ("0", "0")
        assert w["W3_plus_flux3_exact"] == "0"
    assert ch["ward_hierarchy_generic_h"]["finite_L_W3"] != "0"


def test_module1_monotone_convergence_and_tower(m1_fast: Dict[str, Any]) -> None:
    sc = m1_fast["spin2_numeric_L_scan"]
    for key in ("rel_defect_spin0", "rel_defect_spin4", "complete_err_vs_ref", "projected_spin0_err_vs_ref"):
        assert sc["monotonicity"][key]["nonincreasing"] is True, key
    assert sc["max_abs_W3_plus_flux3"] < 1e-10
    assert sc["max_closure_defect_plus_flux"] < 1e-9
    tw = m1_fast["corner_area_functional_tower"]
    assert abs(tw["loglog_slope_complete_tower_err"] - 8.0) < 0.15
    assert abs(tw["loglog_slope_projected_tower_err"] - 4.0) < 0.15


def test_module1_committed_full_scan() -> None:
    d = _load("module1_results.json")
    sc = d["spin2_numeric_L_scan"]
    assert [r["L"] for r in sc["rows"]] == list(range(2, 17)) and sc["S4_reference_L"] == 26
    assert all(sc["monotonicity"][k]["nonincreasing"] for k in
               ("rel_defect_spin0", "complete_err_vs_ref", "abs_W3_flux_after_peak", "closure_defect_after_peak"))
    assert sc["rows"][-1]["rel_defect_spin0"] < 1e-12
    assert all(r["rel_defect_spin4"] == 1.0 for r in sc["rows"] if r["L"] < 4)
    assert sc["log_rates"]["dlog_complete_err_dL"] < -3.0


# ----------------------------------------------------------------------------------------------
# Module 2: helicity amplitudes, crossing, dispersive positivity
# ----------------------------------------------------------------------------------------------
def test_module2_optical_positivity_and_wrong_sign(m2_fast: Dict[str, Any]) -> None:
    op = m2_fast["optical"]
    assert op["max_rel_identity_err"] < 1e-10
    assert all(r["min_partial_wave_ImT"] >= 0.0 for r in op["rows"])
    assert all(r["ImM1_forward"] >= 0.0 for r in op["wrong_sign_rows"])
    assert op["wrong_sign_min_ImM"] < -1.0  # wrong-sign Pauli-Villars ghost: negative control
    qd = op["q_deformed"]
    assert all(r["optical_identity_rel_defect"] > 1e-6 for r in qd)
    defects = [r["optical_identity_rel_defect"] for r in sorted(qd, key=lambda r: r["k"])]
    assert defects[-1] < defects[0]


def test_module2_lehmann_rates(m2_fast: Dict[str, Any]) -> None:
    for r in m2_fast["lehmann"]["rows"]:
        assert r["monotone_in_L"] is True
        assert abs(r["fitted_dlog_err_dL"] - r["predicted_dlog_err_dL"]) < 0.1 * abs(r["predicted_dlog_err_dL"])
        assert r["t_u_symmetry_max_abs_err"] < 1e-10


def test_module2_crossing_by_cutoff(m2_fast: Dict[str, Any]) -> None:
    rows = {r["L"]: r for r in m2_fast["all_plus"]["rows"]}
    assert rows[0]["s_t_crossing_residual"] == rows[1]["s_t_crossing_residual"] == "5*(s - t)*(s + t)/3"
    assert rows[2]["s_t_crossing_residual"] == rows[4]["s_t_crossing_residual"] == "0"
    assert all(r["t_u_crossing_residual"] == "0" for r in rows.values())


def test_module2_helicity_soc_and_sdp(m2_fast: Dict[str, Any]) -> None:
    hs = m2_fast["helicity_soc"]
    assert all(r["soc_satisfied"] and r["psd"] for r in hs["rows"])
    assert all(r["a3"] ** 2 <= r["a3sq"] for r in hs["rows"])
    assert hs["uniform_wrong_sign"]["optical_positivity_S11_ge_0"] is False
    sdp = m2_fast["dispersive_sdp"]
    base = sdp["baseline_full_system"]
    assert base["pole"]["status"] == "Solved" and base["inverted_pole"]["status"] == "PrimalInfeasible"
    assert base["reproduction_abs_diff_a3sq"] < 1e-6 and base["soc_a3_le_sqrt_a3sq"] is True
    assert sdp["L_scan"], "no-tail L scan is empty"
    for r in sdp["L_scan"]:
        assert r["pole"]["feasible"] is False and r["pole"]["farkas_certified"] is True


def test_module2_committed_sdp_grid() -> None:
    sdp = _load("module2_results.json")["dispersive_sdp"]
    assert [r["L"] for r in sdp["L_scan"]][-1] == 40 and sdp["L_min_feasible"] is None
    assert all(r["pole"]["farkas_certified"] for r in sdp["L_scan"])
    assert {r["k"] for r in sdp["q_deformed"]} >= {6, 10, 16, 24, 40, 80}


# ----------------------------------------------------------------------------------------------
# Module 3: pulled-back corner states
# ----------------------------------------------------------------------------------------------
def test_module3_all_checks(m3_fast: Dict[str, Any]) -> None:
    assert m3_fast["all_checks_pass"] is True
    assert all(m3_fast["checks"].values()), [k for k, v in m3_fast["checks"].items() if not v]


def test_module3_area_spectrum_and_caps(m3_fast: Dict[str, Any]) -> None:
    sp_ = m3_fast["pulled_back_area_spectrum"]
    assert sp_["C_nn_times_R2_over_G"].startswith("4/3 for every l >= 2")
    assert sp_["position_space_max_abs_err"] < 1e-12
    assert abs(sp_["hemisphere_variance_over_GR2"] - math.pi / 3.0) < 1e-12
    assert abs(sp_["full_sphere_variance_over_GR2"]) < 1e-12


def test_module3_symplectic_spectrum_matches_lean_bound(m3_fast: Dict[str, Any]) -> None:
    sy = m3_fast["area_expansion_symplectic_spectrum"]
    assert abs(sy["nu_large_l"] - math.sqrt(32.0 / (3.0 * math.pi ** 2))) < 1e-12
    assert abs(sy["entropy_per_mode_large_l_nats"] - 0.0976433852953) < 1e-9
    nus = [r["nu"] for r in sy["rows"]]
    assert all(n > sy["nu_large_l"] > 1.0 for n in nus)
    assert all(a > b for a, b in zip(nus, nus[1:]))
    for r in sy["rows"]:
        l = r["l"]
        x = (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
        y = (l - 1) * l * l * (l + 1) * (l + 1) * (l + 2)
        # Lean corner_nu_identity, evaluated exactly
        assert 3 * x * x - 192 * y == 144 * l ** 4 + 288 * l ** 3 + 180 * l ** 2 + 36 * l + 27
        assert abs(r["nu"] ** 2 - x * x / (6 * math.pi ** 2 * y)) < 1e-12 * r["nu"] ** 2


def test_module3_corner_algebra(m3_fast: Dict[str, Any]) -> None:
    assert m3_fast["band_L_jacobiator_exact"]["pass"] is True
    assert m3_fast["shear_gauge_exact"]["pass"] is True
    assert m3_fast["coulomb_monopole_control"]["matches_8piGRM"] is True
    fz = m3_fast["fuzzy_sphere_bracket"]
    assert fz["max_matrix_jacobi_residual"] < 1e-12 and abs(fz["bracket_err_slope_vs_N"] + 2.0) < 0.25
    full = _load("module3_results.json")["fuzzy_sphere_bracket"]
    assert abs(full["bracket_err_slope_vs_N"] + 2.0) < 0.05
    uq = m3_fast["uq_corner_algebra"]
    assert uq["coproduct_homomorphism_max_err"] < 1e-12 and uq["all_within_level_semisimple"] is True
    assert uq["beyond_level_nonsemisimple_count"] > 0


def test_module3_wave10_comparison(m3_fast: Dict[str, Any]) -> None:
    w = m3_fast["wave10_comparison"]
    assert abs(w["monopole_variance_exponent_vs_R"] - 2.0) < 0.01
    assert 0.05 < w["mean_ratio_to_hemisphere"] < 0.1
    assert w["gamma_J_matching_monopole"].startswith("infinite")


# ----------------------------------------------------------------------------------------------
# Module 4: Euclidean-Lorentzian transfer operator
# ----------------------------------------------------------------------------------------------
def test_module4_all_checks(m4_fast: Dict[str, Any]) -> None:
    assert m4_fast["all_checks_pass"] is True
    for sec in ("single_hamiltonian_semigroup", "two_hamiltonian_bch", "constraint_slices",
                "ground_energy_scan", "krein_gupta_bleuler", "paper2_area_packet_control",
                "truncation_convergence"):
        assert m4_fast[sec]["section_pass"] is True and m4_fast[sec]["failed_checks"] == [], sec


def test_module4_bch_and_slices(m4_fast: Dict[str, Any]) -> None:
    b = m4_fast["two_hamiltonian_bch"]
    assert abs(b["slope_lie_trotter"] - 2.0) < 0.1 and abs(b["slope_strang"] - 3.0) < 0.1
    assert max(b["err_single_H_lie_trotter"] + b["err_single_H_strang"]) < 1e-13
    cs = m4_fast["constraint_slices"]
    assert max(abs(v) for v in cs["max_leak_matched"]) < 1e-12
    assert min(cs["max_leak_mismatched_E"]) > 0 and min(cs["max_leak_mismatched_free"]) > 1e-4
    assert abs(cs["leakage_slope_vs_g3_mismatched_E_small_g3"] - 2.0) < 0.05


def test_module4_ground_energy_and_krein(m4_fast: Dict[str, Any]) -> None:
    ge = m4_fast["ground_energy_scan"]
    assert abs(ge["E0_complete_minus_projected"] - 0.0157969) < 1e-6
    ws = ge["E0_wrong_sign_quartic"]
    assert all(a > b for a, b in zip(ws, ws[1:])) and ws[-1] < -100.0
    kg = m4_fast["krein_gupta_bleuler"]
    assert max(abs(v) for v in kg["krein_norm_positive_control"]) < 1e-12
    assert min(kg["krein_norm_constraint_violating"]) < -0.09
    res = [abs(a - b) for a, b in zip(kg["krein_norm_constraint_violating"], kg["krein_norm_constraint_violating_analytic"])]
    assert max(res) < 1e-12


def test_module4_committed_extended_scan() -> None:
    ext = _load("module4_results.json")["ground_energy_scan"]["extended_scan"]
    assert ext["cubic_only_onset_between"] == [320, 640]
    assert abs(ext["wrong_sign_edge_corrected_exponent_last4"] - 2.0) < 0.02
    assert abs(ext["cubic_only_edge_corrected_exponent_last4"] - 1.5) < 0.02
    assert len(set(ext["E0_complete_quartic"])) == 1 and len(set(ext["E0_projected_quartic"])) == 1


# ----------------------------------------------------------------------------------------------
# Lean certificates
# ----------------------------------------------------------------------------------------------
def test_lean_certificates_compile_clean() -> None:
    src = tc.LEAN_FILE.read_text(encoding="utf-8")
    for bad in ("sorry", "admit", "native_decide", "ofReduceBool"):
        assert bad not in src, bad
    assert re.search(r"^\s*(import|axiom)\b", src, flags=re.M) is None
    assert tc.LEAN_BIN.exists(), f"Lean toolchain missing: {tc.LEAN_BIN}"
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(tc.LEAN_BIN), str(tc.LEAN_FILE)], capture_output=True, text=True,
                          timeout=600, env=env, cwd=str(PKG))
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    for bad in ("warning", "error", "sorry"):
        assert bad not in out.lower(), out
    printed = re.findall(r"^#print axioms (\S+)", src, flags=re.M)
    lines = [ln for ln in out.splitlines() if "axioms" in ln]
    assert len(printed) == len(lines) == 36
    for ln in lines:
        name = ln.split("'")[1]
        if "does not depend on any axioms" in ln:
            continue
        axioms = set(re.search(r"\[(.*)\]", ln).group(1).replace(" ", "").split(","))
        assert axioms <= ALLOWED_AXIOMS, ln
        assert ("Classical.choice" in axioms) == (name in GRIND_THEOREMS), ln


# ----------------------------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------------------------
def _png_dpi(path: Path) -> float:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    i = 8
    while i < len(data):
        length = struct.unpack(">I", data[i:i + 4])[0]
        ctype = data[i + 4:i + 8]
        if ctype == b"pHYs":
            ppx, _ppy, unit = struct.unpack(">IIB", data[i + 8:i + 17])
            assert unit == 1
            return ppx * 0.0254
        i += 12 + length
    raise AssertionError("no pHYs chunk")


@pytest.mark.parametrize("stem", FIG_STEMS)
def test_figure_triplet_is_arial_only(stem: str) -> None:
    pdf, svg, png = (tc.FIG_DIR / f"{stem}.{ext}" for ext in ("pdf", "svg", "png"))
    assert pdf.exists() and svg.exists() and png.exists()
    assert tc.PDF_FONTS_BIN.exists(), f"pdffonts missing: {tc.PDF_FONTS_BIN}"
    assert set(tc.pdf_fonts(pdf)) == {"ArialMT", "Arial-BoldMT"}
    assert "$" not in svg.read_text(encoding="utf-8")
    assert abs(_png_dpi(png) - 300.0) < 0.5


# ----------------------------------------------------------------------------------------------
# Decision log and report
# ----------------------------------------------------------------------------------------------
def test_decisions_tsv_is_clean() -> None:
    rows = list(csv.reader((PKG / "decisions.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    body = rows[1:]
    assert body and all(len(r) == 6 and all(f.strip() for f in r) for r in body)
    assert len({(r[1], r[2]) for r in body}) == len(body), "duplicate decision rows"
    phases = {r[1] for r in body}
    assert {"module1", "module2", "module3", "module4", "lean", "figures", "tests"} <= phases
    assert all(re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", r[0]) for r in body)


def test_report_has_honest_open_limits_and_live_links() -> None:
    text = (PKG / "report.md").read_text(encoding="utf-8")
    assert re.search(r"^## Honest Open Limits\s*$", text, flags=re.M)
    for stem in FIG_STEMS:
        assert f"figures/{stem}.png" in text, stem
    for link in re.findall(r"\]\(([^)#]+)\)", text):
        if "://" not in link:
            assert (PKG / link).exists(), link
