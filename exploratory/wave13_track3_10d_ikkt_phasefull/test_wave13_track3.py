"""Offline verification of the Track 3 CPU artifacts and finite-matrix identities."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from PIL import Image
import pytest

from exact_su2 import lorentzian_reference
from ikkt import Model, comm, determinant_phase_log, log_pfaffian
from phase_sdp import PhaseMomentCone
from preflight import cool, drift_tail, su2_reference

HERE = Path(__file__).resolve().parent
LIMIT = 1024*1024


def read(name):
    def reject_constant(token):
        raise ValueError(f"Invalid JSON constant {token}")

    return json.loads((HERE/name).read_text(), parse_constant=reject_constant)


def test_pivoted_pfaffian_and_det():
    skew = np.array([
        [0, 2, 3-1j, 17], [-2, 0, 5j, 7],
        [-3+1j, -5j, 0, 11], [-17, -7, -11, 0],
    ], dtype=complex)
    phase, logabs = log_pfaffian(skew)
    direct = skew[0, 1]*skew[2, 3] - skew[0, 2]*skew[1, 3] + skew[0, 3]*skew[1, 2]
    assert np.allclose(phase*np.exp(logabs), direct)
    assert log_pfaffian(np.zeros((4, 4))) == (0j, -np.inf)
    phase, logabs = determinant_phase_log(skew)
    assert np.allclose(phase*np.exp(logabs), direct**2)


@pytest.mark.parametrize("signature", ["E", "L"])
def test_su2_pfaffian_colour_gram(signature):
    rng = np.random.default_rng(42)
    model = Model(2, signature=signature)
    constants = []
    for _ in range(5):
        x = rng.normal(size=(10, 3))
        gram = x.T@x
        if signature == "L":
            gram -= 2*np.outer(x[0], x[0])
        phase, logabs = model.weight(model.fermion(x))
        gram_phase, gram_log = determinant_phase_log(gram)
        assert abs(phase-(gram_phase**4)) < 2e-11
        constants.append(logabs-4*gram_log)
    assert np.ptp(constants) < 2e-10


@pytest.mark.parametrize("dimension", [4, 6, 10])
def test_hessian_matches_dense_exact_trace(dimension):
    model = Model(3, dimension, split=2)
    x = np.random.default_rng(5433).normal(size=(model.dimension, model.rank))
    inverse, _ = model.inverse(model.fermion(x))
    contracted = model.trace_mk2(inverse)
    explicit = []
    for sigma in model.sigmas:
        terms = [inverse @ np.kron(sigma, adj) for adj in model.adj]
        explicit.append(sum(np.trace(term@term) for term in terms))
    assert np.allclose(contracted, explicit, rtol=1e-12, atol=1e-11)


@pytest.mark.parametrize("signature", ["E", "L"])
def test_mass_flux_holomorphic_drift(signature):
    model = Model(3, signature=signature, omega=0.35, temporal_source=0.02)
    rng = np.random.default_rng(2536)
    x = 0.31*(rng.normal(size=(10, 8))+0.27j*rng.normal(size=(10, 8)))
    direction = rng.normal(size=x.shape)/np.sqrt(x.size)

    def ratio_components(value):
        mass, quad, cubic, _ = model.boson(value)
        phase, logabs = model.weight(model.fermion(value))
        return mass+quad+cubic-logabs, phase

    step = 1e-6
    (plus, up), (minus, down) = [ratio_components(x+sign*step*direction) for sign in (1, -1)]
    finite_difference = (plus-minus-1j*np.angle(up/down))/(2*step)
    assert abs(finite_difference-np.sum(model.score(x)*direction)) < 2e-6


def test_lorentzian_susy_branch_has_no_real_temporal_classical_stationary_point():
    model = Model(4, signature="L", mass2=0, damping=0, omega=0.35)
    x = np.random.default_rng(571).normal(size=(10, 15))
    matrices = model.fields(x)
    _, gradient = model.boson(x, True)
    temporal = -np.sum(x[0]*gradient[0].imag)
    commutator = comm(matrices[0], matrices[1:])
    exact = -model.n*(np.sum(abs(commutator)**2) + model.omega**2/32*np.sum(x[0]**2))
    assert temporal < 0
    assert np.max(abs(gradient.real)) < 1e-12
    assert np.allclose(temporal, exact, rtol=2e-13)


def test_cooling_decreases_norm_without_modifying_holomorphic_observables():
    model = Model(4)
    field = model.fields(np.random.default_rng(12727).normal(size=(10, 15)))
    boost = np.diag(np.exp([-0.9, 0.4, 0.3, 0.2]))
    x = model.coordinates(boost @ field @ np.linalg.inv(boost))
    cooled, before, after = cool(model, x)
    assert 0 < after < before
    assert np.allclose(x@x.T, cooled@cooled.T, atol=2e-11)
    a = model.weight(model.fermion(x))
    b = model.weight(model.fermion(cooled))
    assert np.allclose(a, b, rtol=2e-10)


def test_power_law_cutoff_does_not_imply_exponential_tail():
    # Deterministic quantiles of a PDF with known density exponent 5.
    grid = (np.arange(12000)+0.5)/12000
    pareto = (1-grid)**(-1/4)
    answer = drift_tail(pareto, np.ones_like(pareto))
    assert answer["screen_p_gt_3"]
    assert not answer["exp_preferred_all_windows"]
    assert np.allclose([row["density_p"] for row in answer["fits"]], 5, atol=0.04)


def test_analytic_su2_quadrature_and_scale_identity():
    e = su2_reference(1, order=72)
    l = lorentzian_reference(order=72, top_cut=14)
    assert np.isclose(e["t2"], 0.222963, atol=1e-3)
    assert np.isclose(l["x0sq"], 0.0538363-0.0401134j, atol=7e-5)
    # Scaling the entire integral before rescaling x gives D*d+degree = 54.
    assert np.isclose(16*e["sym"]+40*e["t2"], 54, atol=3e-6)
    assert np.isclose(16*l["sym"]+40*l["t2"], 54, atol=5e-5)


def test_joint_phase_gram_is_positive_even_with_signed_full_moments():
    model = Model(4, signature="L", contrast=0.15)
    rng = np.random.default_rng(3972)
    weights = np.exp(1j*rng.uniform(-np.pi, np.pi, 64))
    obs = {
        "te": abs(rng.normal(size=64)), "ti": abs(rng.normal(size=64)),
        "cs045": rng.normal(size=64), "i3": rng.normal(size=64),
        "sym": abs(rng.normal(size=64))+1j*rng.normal(size=64),
    }
    cone = PhaseMomentCone(model, obs, weights, 8, 8)
    data = []
    for k in cone.channels:
        for powers in cone.monomials:
            monomial = np.prod([(s/cone.scale[n])**p for (n, s), p in zip(cone.series.items(), powers)], axis=0)
            phase = {"pq": 1, "cos": cone.rotation.real, "sin": cone.rotation.imag}[k]
            data.append(float(np.mean(monomial*phase)))
    assert all(np.linalg.eigvalsh(tensor @ data)[0] > -1e-10 for tensor in cone.gram)
    assert 2*0**2 - 1*1**2 < 0  # Two samples with normalized denominator 2 - 1.


def test_recorded_parity_and_saddle_scope():
    data = read("saddle_results.json")
    for row in data["algebra"]["points"]:
        assert row["space_parity_abs_log_error"] < 1e-10
        assert row["single_axis_conjugation_max_error"] < 1e-10
        assert row["pf_det_log_error"] < 1e-10
        assert row["pf_det_phase_error"] < 1e-10
        assert row["holomorphic_score_relative_error"] < 1e-7
        assert abs(row["phase_l"]["im"]) < 1e-12
        assert row["controls"]["static"]["abs_sin_phase"] < 1e-10
    witness = data["algebra"]["one_commuting_time_pair_witness"]
    assert witness["norm_time_commutator_x9"] < 1e-12
    assert witness["span_rank"] == 10 and abs(witness["phase_e"]["im"]) > 0.1
    for rows in data["projected_saddles"].values():
        assert all(r["slice_stationary"] and not r["full_stationary"] for r in rows.values())
    for row in data["pure_euclidean_polarised_bosonic_spheres"]:
        assert row["grad_norm"] < 1e-12 and row["coordinate_rank"] == 3


def test_complete_cpu_evidence_and_gpu_gate():
    pre = read("preflight_results.json")
    assert {(p["n"], p["signature"]) for p in pre["points"]} == {
        (n, sig) for n in (2, 3, 4) for sig in ("E", "L")
    }
    ens = read("ensemble_results.json")["points"]
    hessians = [p for p in ens if p["config"]["mode"] == "hessian"]
    assert {(p["config"]["n"], p["config"]["dimension"]) for p in hessians} == {
        (n, d) for n in (4, 6, 8) for d in (4, 6, 10)
    }
    for point in hessians:
        if not point["phase_full_denominator_resolved"]:
            assert set(point["trace_sign"].values()) == {"unresolved_denominator"}
    sdps = [p for p in ens if p["config"]["mode"] == "sdp"]
    assert len(sdps) == 2
    assert all(set(p["phase_sdp"]) == {"6", "8", "10"} for p in sdps)
    small = read("small_n_checks.json")
    assert len(small["reweighted_su3"]) == 4
    assert len(small["refined_lorentzian_langevin"]) == 2
    assert not pre["gate_pass"]
    gate = read("gate_decision.json")
    assert not gate["gate_pass"]
    assert gate["modal_gpu"] == {
        "status": "held_by_cpu_gate", "planned_usd": 0.0, "billed_usd": 0.0, "submitted_jobs": 0,
    }


def test_pure_init_offline_lean():
    executable = shutil.which("lean") or str(Path.home()/".elan/bin/lean")
    out = subprocess.run(
        [executable, "+leanprover/lean4:v4.36.0", str(HERE/"wave13_ikkt_phase.lean")],
        cwd=HERE, capture_output=True, text=True, check=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
    )
    assert not out.stderr
    assert "warning:" not in out.stdout and "sorryAx" not in out.stdout
    assert all(set(group.split(", ")) <= {"propext"} for group in re.findall(r"\[(.*?)\]", out.stdout))
    assert out.stdout.count("axioms") == 4
    assert "signed_square_can_be_negative' does not depend on any axioms" in out.stdout


def test_strict_files_and_publication_figures():
    banned = bytes((111, 114, 120))
    for file in HERE.rglob("*"):
        if not file.is_file():
            continue
        assert file.stat().st_size <= LIMIT, file.name
        assert banned not in file.read_bytes().lower(), file.name
        if file.suffix == ".json":
            read(file.relative_to(HERE))
    for stem in ("phase_and_drift", "overlap_and_trace"):
        path = HERE/"figures"/stem
        with Image.open(path.with_suffix(".png")) as image:
            assert np.allclose(image.info["dpi"], (300, 300), atol=0.05)
        pdf_fonts = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(path.with_suffix(".pdf"))], text=True)
        names = {line.split()[0].split("+")[-1] for line in pdf_fonts.splitlines()[2:]}
        assert names == {"ArialMT", "Arial-BoldMT"}
        svg = path.with_suffix(".svg").read_text()
        assert "Arial" in svg and "$" not in svg and "<image" not in svg
