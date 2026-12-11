"""Offline acceptance tests for the letter and its figures."""

from fractions import Fraction as F
from pathlib import Path
from math import comb, pi
import os
import re
import sys

import numpy as np
from PIL import Image
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reproduce import (
    BASE, CLOCK, CLOCK_AUDIT, GEOMETRY, PAPER, PRODUCT, PRODUCT_AUDIT, REFRESH_BASE, ROOT, STEMS, TRACE,
    archive, audit_figure, build, check_custody, hygiene_counts, numbers_tex, page_count,
    pdf_text, run, sharp_rows,
)


def test_all_reported_metrics_match_pinned_json():
    macros = numbers_tex()
    assert (ROOT / "numbers_ncqg.tex").read_text() == macros
    names = re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", macros)
    source = (ROOT / f"{PAPER}.tex").read_text()
    assert names and all(re.search(rf"\\{name}\b", source) for name in names)


def test_finite_shell_landmarks_and_fits():
    source = sharp_rows(archive(GEOMETRY, "sweep"), 24)
    audit = archive(TRACE, "probe2_" + "sp" + "ark_sweep")
    band = sharp_rows(archive(GEOMETRY, "supplement"), 24)[-1]["spectral_bands"]["g"]
    independent = sharp_rows(audit, 24)[-1]["spectral_bands"]["g"]
    assert band["spectral_rank"] == independent["spectral_rank"] == 52
    assert band["spectral_top_shell_overlap"] == independent["spectral_top_shell_overlap"] == 1
    assert band["cross_spectral_band"] == independent["cross_spectral_band"]
    assert source[-1]["algebra"]["g"]["cross"]["interior_inputs"] < 2e-12

    def boost(row):
        return row["algebra"]["g"]["boost"]["interior_inputs"]

    def pair(row):
        return row["exchange"]["gf"]["edge_block_lower_bound"]

    fits = archive(GEOMETRY, "summary")["finite_window_fits"]
    for key, reader in (("algebra", boost), ("exchange", pair)):
        statistic = "g/boost/interior_inputs" if key == "algebra" else "gf/edge_block_lower_bound"
        expected = fits[key][statistic]["area_at_fixed_depth"]["sharp/24"]
        sample = [row for row in source if row["area"] in expected["points"]]
        fit = np.polyfit(np.log([row["area"] for row in sample]),
                         np.log([reader(row) for row in sample]), 1)
        assert fit[0] == pytest.approx(expected["slope"], abs=1e-12)
    deep = sharp_rows(audit, 32)
    record = archive(TRACE, "probe2_analysis")["stress_test_n32"]
    slopes = record["profiles"]["sharp"]["slopes"]
    fit = np.polyfit(np.log([row["area"] for row in deep[1:]]),
                     np.log([boost(row) for row in deep[1:]]), 1)
    assert fit[0] == pytest.approx(slopes["boost_interior_last4"]["slope"], abs=1e-12)
    first, last = deep[2], deep[-1]
    for name in ("gf", "ggf"):
        y = [r["exchange"][name]["edge_block_lower_bound"] for r in (first, last)]
        slope = np.log(y[1] / y[0]) / np.log(last["area"] / first["area"])
        assert slope == pytest.approx(slopes[f"{name}_edge_secant_2p18_to_2p23"], abs=1e-12)
    for row, power in ((deep[0], 10), (first, 18)):
        h_j2 = pi * (row["depth"] + 1)**2 / (row["area"] / 4 + 2)
        assert h_j2 == pytest.approx(record["profiles"]["sharp"][f"A_2p{power}"]["h_J2"])
    for item in record["coarse_area_conditioning_diagnostic"].values():
        assert item["noise_amplification_factor"] == item["delta_gram_norm_from_1e15_noise"] / 1e-15


def test_matter_rows_and_complement_fits():
    raw = archive(TRACE, "probe4_inv1_deformation")
    assert raw["inv1_slab"]["dimension"] == 4 * comb(16, 2)
    assert raw["inv1_slab"]["commutator_h_stress_integer_max"] > 0
    norm = raw["inv1_slab"]["stress_norm"]
    assert norm == max(map(abs, raw["inv1_slab"]["stress_min_max_eigenvalues"]))
    scaling = raw["fixed_site_matter_scaling"]
    for word, expected in scaling["slopes"].items():
        rows = [r for r in scaling["rows"] if r["word"] == word]
        for row in rows:
            assert row["area_times_shift"] == pytest.approx(4 * pi * len(word) * norm, rel=1e-14)
            assert row["boost_correction"] == pytest.approx(row["area_times_shift"] / row["area"])
        fit = np.polyfit(np.log([r["area"] for r in rows]),
                         np.log([r["boost_correction"] for r in rows]), 1)
        assert fit[0] == pytest.approx(expected, abs=1e-13)
        assert f"{expected:.6f}" == "-1.000000"
    for row in raw["coordinated_deformation_obstruction"].values():
        fit = row["tier3_hermitian_interior_and_edge_amplification"]
        if fit is None:
            continue
        edge = row["geom_dim"] - row["interior_dim"]
        assert fit["edge_dim"] == edge
        assert fit["exact_edge_amplification_lower_bound"] == row["geom_dim"] / edge
        assert fit["complement_edge_Rxy_op_norm"] >= fit["exact_edge_amplification_lower_bound"]
        assert fit["max_interior_op_norm_all_15_relations"] < 1e-14


def test_projection_witnesses_and_certificate_counts():
    raw = archive(PRODUCT, "pillar_b5a")["counterexamples"]["L2_quartic_P2"]
    audit = archive(PRODUCT_AUDIT, "independent")["A"]
    independent_quartic = audit["counterexamples"]["L2_quartic_P2"]
    assert {key: raw[key] for key in independent_quartic} == independent_quartic
    assert F(raw["relative_missing_sq"]) == F(raw["missing"]) / F(raw["full"])
    assert F(raw["missing"]) == F(raw["full"]) - F(raw["projected"])
    assert F(audit["associator_L2_P2_P2_P1"].replace("*x", "")) == F(27, 175)
    base = archive(GEOMETRY, "lean")
    independent = archive(TRACE, "probe5_lean")
    assert base["axiom_free"] == independent["target_lean_replay"]["axiom_free"] == 27
    cert = independent["audit_lean_certificate"]
    assert cert["axioms_declared"] == 0 and cert["axiom_free"] == cert["theorems"] == 24
    source = archive(PRODUCT, "lean_audit")
    checked = archive(PRODUCT_AUDIT, "lean")
    assert source["axioms"] == [] and source["theorems"] == checked["upstream"]["theorems"] == 42
    assert checked["upstream"]["axioms"] == checked["audit"]["axioms"] == []
    assert checked["audit"]["theorems"] == 20


def test_edge_modes_and_covariant_matter():
    audit = archive(CLOCK_AUDIT, "physics", revision=REFRESH_BASE)
    slab = audit["slab"]
    assert slab["gauss"] == 0
    assert slab["flux"] == [4 * 8**2, 8 * comb(8, 2)]
    assert slab["dimension"] == sum(slab["flux"]) == 480
    corner = audit["e1"]
    assert all(row["normalized"] == 1 for row in corner["sectors"].values())
    assert corner["mixed9"] == [0] * 9
    defect_squared = F(*corner["boost_squared_rational"])
    assert defect_squared == 4 * F(2, 3)
    assert np.square(corner["boost3"]) == pytest.approx([float(defect_squared)] * 3)

    matter = audit["e2"]
    for case in matter["arbitrary"].values():
        assert case["full"]["operator"] == matter["traceless_scalar"]["normalized"] == 1
        fit = case["interior_all15"]
        assert fit["interior"] < 5e-15
        assert fit["edge"] == pytest.approx(2)
        assert fit["edge"] >= fit["trace_bound"] == F(6, 4)
    assert matter["nonhermitian_undeformed"] == 0
    assert matter["nonhermitian_coboundary"] == {"rotboost": 0, "boostboost": 0}
    assert matter["nonhermitian_vector"]["boostboost"] == 2


def test_observer_state_norms_and_certificates():
    primary = archive(CLOCK, "e3_observer_clock", revision=REFRESH_BASE)
    headline = primary["e3b_clock_3d_covariant"]["best_goldilocks_A8388608"]
    audit = archive(CLOCK_AUDIT, "physics", revision=REFRESH_BASE)["e3b"]
    low = audit["sweeps"]["128/3"]["baseline"]
    assert headline["K_cl"] == 128
    assert low["quadrature"] == pytest.approx(headline["combined_all15_max_rel"], rel=2e-3)
    assert low["joint"] == max(low["joint_by_relation"])
    assert len(low["joint_by_relation"]) == 15
    assert low["quadrature"] < low["joint"] < 1e-6
    for state in ("excited_omega4", "entangled_matter"):
        assert audit["stress"][state]["joint"] > 1e-6
    full = audit["sweeps"]["160/4"]["spike"]
    assert full["lanczos"] == pytest.approx(3.32e9, rel=2e-4)
    assert full["eigen_residual"] / full["lanczos"] < 1e-10
    shared = audit["stress"]["shared_headline"]
    assert shared["bb_cross"] == pytest.approx(1.013e5, rel=4e-4)
    assert len(shared["per_relation"]) == 15
    assert shared["joint"] == max(shared["per_relation"][12:])
    assert audit["fixed_axis_floor"] == 1

    cert = archive(CLOCK_AUDIT, "lean", revision=REFRESH_BASE)
    for name, count in (("target", 30), ("audit", 26)):
        row = cert[name]
        assert row["theorems"] == row["killed"] == count
        assert row["axioms"] == []
        assert row["warnings"] == row["sorry"] == 0


def comm(x, y):
    return x @ y - y @ x


def partial_trace(x, d, m):
    return np.trace(x.reshape(d, m, d, m), axis1=0, axis2=2)


def random_hermitian(rng, d):
    a = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    return (a + a.conj().T) / 2


@pytest.mark.parametrize("d,m", [(2, 3), (4, 2), (5, 3)])
def test_numpy_finite_and_entangling_first_variation(d, m):
    rng = np.random.default_rng(610)
    x, y = (random_hermitian(rng, d) for _ in range(2))
    t = random_hermitian(rng, m)
    shift = -.37
    delta = -1j * shift * np.kron(np.eye(d), t)
    dx, dy = (random_hermitian(rng, d * m) for _ in range(2))
    linear = comm(np.kron(x, np.eye(m)), dy) + comm(dx, np.kron(y, np.eye(m))) + delta
    z = -1j * comm(x, y)
    finite = np.kron(comm(x * 1.7, y * -.6) - 1j * z, np.eye(m)) + delta
    for residual in (linear, finite, delta):
        np.testing.assert_allclose(partial_trace(residual, d, m), -1j * d * shift * t,
                                   rtol=0, atol=1e-13)
        assert np.linalg.norm(residual, ord=2) + 1e-13 >= abs(shift) * np.linalg.norm(t, ord=2)
    assert np.linalg.norm(delta, ord=2) == pytest.approx(abs(shift) * np.linalg.norm(t, ord=2))


@pytest.mark.parametrize("d,inside", [(3, 1), (4, 3), (7, 2)])
def test_numpy_expulsion_amplification(d, inside):
    # The Fourier basis gives a zero diagonal for any traceless diagonal target.
    outside = d - inside
    target = np.diag(np.r_[np.ones(inside), np.full(outside, -inside / outside)])
    indices = np.arange(d)
    fourier = np.exp(2j * pi * np.outer(indices, indices) / d) / np.sqrt(d)
    gaps = indices[:, None] - indices
    in_fourier = fourier.conj().T @ target @ fourier
    y_fourier = np.divide(1j * in_fourier, gaps, out=np.zeros_like(in_fourier), where=gaps != 0)
    x = fourier @ np.diag(indices) @ fourier.conj().T
    y = fourier @ y_fourier @ fourier.conj().T
    t = np.array([[2., 1j], [-1j, -1.]])
    residual = np.kron(comm(x, y) - 1j * np.eye(d), t)
    np.testing.assert_allclose(residual[:2 * inside, :2 * inside], 0, atol=1e-13)
    np.testing.assert_allclose(partial_trace(residual, d, 2), -1j * d * t, atol=1e-13)
    edge = residual[2 * inside:, 2 * inside:]
    bound = d / outside * np.linalg.norm(t, ord=2)
    assert np.linalg.norm(edge, ord=2) == pytest.approx(bound)


def test_reconstructed_480_dimensional_matter_block():
    # The pinned primary implementation is separate from the independent audit.
    pinned = run("git", "show", f"{BASE}:exploratory/{GEOMETRY}/matter.py")
    module = {}
    exec(compile(pinned, "archived_matter.py", "exec"), module)
    fermion, electric, plaquette, violations = module["inv1"]()
    audit = archive(TRACE, "probe4_inv1_deformation")["inv1_slab"]
    assert violations == 0 and fermion.shape == (audit["dimension"],) * 2
    t = (fermion + 2 * electric + 3 * plaquette) / 100
    assert np.max(np.abs(np.linalg.eigvalsh(t))) == pytest.approx(audit["stress_norm"], abs=2e-12)
    x = np.array([[0., 1.], [1., 0.]])
    y = -.5j * np.array([[0., 1.], [-1., 0.]])
    shift = .125
    residual = shift * np.kron(comm(x, y) - 1j * np.eye(2), t)
    np.testing.assert_allclose(partial_trace(residual, 2, len(t)), -2j * shift * t, atol=1e-14)
    np.testing.assert_allclose(residual[:len(t), :len(t)], 0, atol=1e-14)
    np.testing.assert_allclose(residual[len(t):, len(t):], -2j * shift * t, atol=1e-14)


def test_fraction_trace_and_sharp_norms():
    # The rational matrices store i times the residual of a Hermitian model.
    t = np.array([[F(3, 5), F(4, 5)], [F(4, 5), F(-3, 5)]], dtype=object)
    ident = np.array([[F(1), F(0)], [F(0), F(1)]], dtype=object)
    x = np.array([[F(0), F(1)], [F(1), F(0)]], dtype=object)
    b = np.array([[F(0), F(-1, 2)], [F(1, 2), F(0)]], dtype=object)
    shift = F(5, 13)
    # [x, i b] supplies the canceling commutator on the first gravity block.
    full = shift * np.kron(ident, t)
    expelled = full - shift * np.kron(comm(x, b), t)
    np.testing.assert_array_equal(partial_trace(expelled, 2, 2), 2 * shift * t)
    np.testing.assert_array_equal(expelled[:2, :2], np.zeros((2, 2), dtype=int))
    # Scalar Gram matrices imply that every singular value equals the scalar norm.
    np.testing.assert_array_equal(t.T @ t, ident)
    np.testing.assert_array_equal(full.T @ full, shift**2 * np.kron(ident, ident))
    edge = expelled[2:, 2:]
    np.testing.assert_array_equal(edge.T @ edge, (2 * shift)**2 * ident)
    assert (2 * shift) / shift == F(2, 2 - 1)


@pytest.mark.parametrize("stem", STEMS)
def test_embedded_vector_fonts_and_png(stem):
    path = ROOT / "figures" / stem
    assert audit_figure(path.with_suffix(".pdf")) == {"ArialMT", "Arial-BoldMT"}
    vector = path.with_suffix(".svg").read_text()
    assert "<path" in vector and "<image" not in vector
    with Image.open(path.with_suffix(".png")) as png:
        assert png.info["dpi"] == pytest.approx((300, 300), abs=.01)


def test_figure_regeneration(tmp_path):
    env = os.environ | {"PYTHONWARNINGS": "error"}
    run(sys.executable, "-B", "figures/make_paper6_figures.py", "--output", str(tmp_path), env=env)
    for stem in STEMS:
        generated = tmp_path / f"{stem}.pdf"
        committed = ROOT / "figures" / generated.name
        assert audit_figure(generated) == audit_figure(committed)
        assert pdf_text(generated) == pdf_text(committed)
        rerendered = tmp_path / f"{stem}.png"
        with Image.open(rerendered) as latest, Image.open(committed.with_suffix(".png")) as saved:
            assert latest.size == saved.size


def test_hygiene():
    counts = hygiene_counts()
    assert counts == dict.fromkeys(counts, 0)


def test_clean_tex_rebuild(tmp_path):
    new = build(tmp_path)
    old = ROOT / f"{PAPER}.pdf"
    assert 6 <= page_count(new) == page_count(old) <= 8
    assert pdf_text(new) == pdf_text(old)


def test_pinned_ancestry_and_scope():
    check_custody()


def test_no_build_intermediates():
    suffixes = {".pyc", ".aux", ".bbl", ".blg", ".log", ".out"}
    assert not [p for p in ROOT.rglob("*") if p.suffix in suffixes or p.name == "__pycache__"]
