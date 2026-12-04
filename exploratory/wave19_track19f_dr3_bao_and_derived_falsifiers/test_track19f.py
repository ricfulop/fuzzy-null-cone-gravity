import copy
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unicodedata

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import norm

import handoff
import reproduce as model

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
BANNED = "".join(map(chr, (111, 114, 120)))


@pytest.fixture(scope="session", autouse=True)
def clean_python_bytecode():
    yield
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        shutil.rmtree(path)
    for path in HERE.rglob("*.pyc"):
        path.unlink()


@pytest.fixture(scope="session")
def freeze():
    return model.load("dr3_preregistration.json")


def reject_bad_constant(value):
    raise ValueError(value)


def unique_keys(pairs):
    result = dict(pairs)
    assert len(result) == len(pairs)
    return result


def test_strict_hygiene():
    extensions = {".txt", ".json", ".lean", ".py", ".tsv", ".md", ".covmat"}
    for path in HERE.rglob("*"):
        if path.is_dir() or path.suffix == ".pyc":
            continue
        assert path.suffix in extensions, path
        content = path.read_text()
        assert BANNED not in content.lower() and BANNED not in path.name.lower(), path
        assert all(ch in "\n\t" or not unicodedata.category(ch).startswith("C") for ch in content), path
        if path.suffix == ".json":
            decoded = json.loads(content, parse_constant=reject_bad_constant, object_pairs_hook=unique_keys)
            json.dumps(decoded, allow_nan=False)
    report = (HERE / "report.md").read_text()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "FROZEN", "NONE READY"):
        assert label in report
    assert report.split("\n## ")[-1].startswith("Honest Open Limits\n")
    for key, val in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                     "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}.items():
        assert os.environ[key] == val
    assert not list(HERE.rglob("*.png")) and not list(HERE.rglob("*.pdf"))  # Figures not needed.


def test_decisions_and_inventory():
    for file, key in (("decisions.tsv", "id"), ("inventory.tsv", "id")):
        with (HERE / file).open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == len({row[key] for row in rows})
        assert len(rows) == len({tuple(row.values()) for row in rows})
        assert all(None not in row and all(row.values()) for row in rows)
    assert len(rows) == 17
    assert {row["ready"] for row in rows} == {"no"}


def test_source_and_freeze_history():
    def git(*args):
        return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True, check=True).stdout

    base = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
    assert git("rev-parse", handoff.FREEZE + "^").strip() == base
    for old in ("c3c4dca", "a0a5f68", "417c8be"):
        checked = subprocess.run(["git", "merge-base", "--is-ancestor", old, "HEAD"], cwd=HERE)
        assert checked.returncode == 1
    prefix = git("rev-parse", "--show-prefix").strip()
    assert all(p.startswith(prefix) for p in git("diff", "--name-only", base).splitlines())
    for entry in (handoff.FREEZE, "HEAD"):
        assert BANNED not in git("show", "-s", "--format=%B", entry).lower()
    for file in ("dr3_preregistration.json", "protocol.json", "Freeze.lean", "reproduce.py", "release_status.json"):
        assert git("show", f"{handoff.FREEZE}:{prefix}{file}") == (HERE / file).read_text()
    assert model.load("release_status.json")["status"] == "NO_MATCHING_DR3_OR_LATER_BAO_FOUND"
    model.input_paths()


@pytest.fixture(scope="session")
def recomputed():
    return model.forecast()


def test_numeric_rebuild(freeze, recomputed):
    assert recomputed == freeze


def test_background_distance_independent_quadrature(freeze):
    for key, data in freeze["references"].items():
        out = model.background(data["parameters"], data["w0_wa"])
        distance, estimated_error = quad(
            lambda redshift: 299792.458 / out.hubble_parameter(redshift), 0, 0.934, epsabs=1e-7
        )
        assert estimated_error < 1e-7
        assert distance / data["rdrag_Mpc"] == pytest.approx(data["DM_over_rd"], abs=2e-8), key
    assert freeze["references"]["LCDM"]["DM_over_rd"] == pytest.approx(21.99839503, abs=1e-8)
    assert freeze["references"]["LCDM"]["sigma_planck"] == pytest.approx(0.1152004533, abs=1e-9)


def test_planck_jacobian_refinement(freeze):
    paths = model.input_paths()
    old = model.load("inputs/wave17_bao_frozen_prediction.json")
    data = np.loadtxt(paths["dr2_mean"], dtype=str, skiprows=1)
    _, _, _, jac, cov = model.linearized_anchor(old, paths["planck2018"], data[:, 0].astype(float),
                                                data[:, 2], step=0.5)
    numerical_sigma = math.sqrt(jac[5] @ cov @ jac[5])
    # Step sensitivity includes CAMB's numerical theta inversion. Require the
    # effect to stay well below the DR2/DR3 forecast precision.
    step_change = abs(numerical_sigma - freeze["references"]["LCDM"]["sigma_planck"])
    assert step_change < 1e-4
    assert step_change == pytest.approx(0.00005135, abs=1e-7)


def test_conditional_via_parameter_space(freeze):
    paths = model.input_paths()
    c2 = np.loadtxt(paths["dr2_cov"])
    y2 = np.loadtxt(paths["dr2_mean"], skiprows=1, usecols=(1,))
    prop = freeze["planck_propagation"]
    mean = np.array(prop["mean_DR2_vector"])
    jac = np.array(prop["jacobian_DR2_vector"])
    cov = np.array(prop["marginal_covariance"])
    # Independent computation with a whitened parameter posterior.
    j = jac @ np.linalg.cholesky(cov)
    white = np.linalg.cholesky(c2)
    u = np.linalg.solve(white, j)
    delta = np.linalg.solve(white, y2 - mean)
    posterior = np.linalg.inv(np.eye(3) + u.T @ u)
    ix = freeze["dr2"]["target_row_zero_based"]
    pvar = j[ix] @ posterior @ j[ix]
    pmean = mean[ix] + j[ix] @ posterior @ u.T @ delta
    lcdm = freeze["references"]["LCDM"]
    assert pmean == pytest.approx(lcdm["conditioned_latent_mean"], abs=1e-12)
    assert pvar == pytest.approx(lcdm["conditioned_latent_variance"], abs=1e-12)
    for route in freeze["routes"].values():
        sigma = route["measurement_sigma"]
        rho = route["scenarios"]["rho_central"]["rho"]
        covariance = rho * sigma / math.sqrt(c2[ix, ix]) * c2[ix, :]
        joint = j @ j.T + c2
        cross = covariance + j[ix] @ j.T
        p = route["scenarios"]["rho_central"]["points"]["LCDM"]
        assert p["conditional_mean"] == pytest.approx(mean[ix] + cross @ np.linalg.solve(joint, y2-mean))
        measurement_plus_planck = sigma**2 + j[ix] @ j[ix]
        assert p["conditional_sigma"]**2 == pytest.approx(measurement_plus_planck - cross @ np.linalg.solve(joint, cross))


def test_registered_power_independent_tails(freeze):
    assert freeze["critical_local_two_sided_sigma"] == pytest.approx(3.5846933285)
    assert freeze["local_alpha"] * 8 == pytest.approx(2 * norm.sf(3), rel=1e-12)
    expected = {("A", "LCDM"): 0.9989044313, ("A", "Union3"): 0.9996255619,
                ("B", "LCDM"): 0.9999912563, ("B", "Union3"): 0.9999988548}
    for route, data in freeze["routes"].items():
        for case in data["scenarios"].values():
            for key in ("LCDM", "Union3"):
                p = case["points"][key]
                d = p["outcome_probabilities"]
                assert sum(d["headline"].values()) == pytest.approx(1.0)
                dist = norm(p["conditional_mean"], p["conditional_sigma"])
                for ref, (lo, hi) in data["acceptance_intervals"].items():
                    assert d["individual_rejection"][ref] == pytest.approx(dist.cdf(lo) + dist.sf(hi), rel=2e-12)
                if case is data["scenarios"]["rho_central"]:
                    assert d["headline"]["NEITHER_REJECTED"] == pytest.approx(expected[route, key], abs=1e-10)


def test_reference_mutation_rejected(freeze, recomputed):
    bad = copy.deepcopy(freeze)
    bad["references"]["LCDM"]["DM_over_rd"] += 0.1
    with pytest.raises(AssertionError):
        assert bad == recomputed


def leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for key, value in obj.items():
            yield from leaf_paths(value, prefix + (key,))
    elif isinstance(obj, list):
        for key, value in enumerate(obj):
            yield from leaf_paths(value, prefix + (key,))
    else:
        yield prefix


def test_every_handoff_leaf_mutation_rejected():
    value = handoff.read("wave20_handoff.json")
    handoff.check_handoff(value)
    paths = list(leaf_paths(value))
    assert len(paths) >= 60
    for path in paths:
        bad = copy.deepcopy(value)
        cursor = bad
        for key in path[:-1]:
            cursor = cursor[key]
        cursor[path[-1]] = "mutated"
        with pytest.raises(AssertionError):
            handoff.check_handoff(bad)


def test_pure_init_and_live_mutations():
    src = (HERE / "Freeze.lean").read_text()
    assert [line for line in src.splitlines() if line.startswith("import ")] == ["import Init"]
    assert "native_decide" not in src and "sorry" not in src
    assert "version 4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    clean = subprocess.run([LEAN, HERE / "Freeze.lean"], capture_output=True, text=True, check=True)
    assert clean.stdout.count("does not depend on any axioms") == 7
    assert not clean.stderr and "warning:" not in clean.stdout
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        destination = Path(tmp) / "FreezeMutation.lean"
        for original, changed in (("oldYears : Nat := 3", "oldYears : Nat := 4"),
                                  ("centralCrossNumerator : Nat := 3", "centralCrossNumerator : Nat := 2"),
                                  ("cosmologyCount : Nat := 4", "cosmologyCount : Nat := 3")):
            assert src.count(original) == 1
            destination.write_text(src.replace(original, changed))
            failure = subprocess.run([LEAN, destination], capture_output=True, text=True)
            assert failure.returncode != 0 and "is false" in failure.stdout


def test_covariance_envelope_covers_nonproportional_rows(freeze):
    paths = model.input_paths()
    c2 = np.loadtxt(paths["dr2_cov"])
    y2 = np.loadtxt(paths["dr2_mean"], skiprows=1, usecols=(1,))
    prop = freeze["planck_propagation"]
    mean = np.array(prop["mean_DR2_vector"])
    prior = np.array(prop["covariance_DR2_vector"])
    ix = freeze["dr2"]["target_row_zero_based"]
    sigma2 = math.sqrt(c2[ix, ix])
    joint = prior + c2
    wh = np.linalg.cholesky(c2)
    sn = np.random.default_rng(1934)
    options = freeze["protocol"]["decision"]
    for name, route in freeze["routes"].items():
        spread = route["measurement_sigma"]
        a, b = freeze["protocol"]["routes"][name]["rho_range"]
        lo, hi = route["conditional_intervals"]["LCDM"]
        for frac in np.linspace(a, b, 21):
            u = sn.normal(size=len(c2))
            u -= wh[ix] * (u @ wh[ix]) / c2[ix, ix]  # Zero residual on the target row.
            e = wh @ (u * spread * options["weighted_cross_row_residual_fraction"] / np.linalg.norm(u))
            cross = frac * spread / sigma2 * c2[ix] + e + prior[ix]
            conditional_mean = mean[ix] + cross @ np.linalg.solve(joint, y2 - mean)
            v = spread**2 + prior[ix, ix] - cross @ np.linalg.solve(joint, cross)
            radius = freeze["critical_local_two_sided_sigma"] * math.sqrt(v) + options["kernel_bias_bound"]
            assert lo <= conditional_mean - radius <= conditional_mean + radius <= hi


def test_echo_dossier_pin():
    echo = model.load("echo_preregistration.json")
    assert echo["event"] == "GW250114_082203-v2"
    assert not echo["data_or_echo_statistic_access"]
    assert echo["strain_seconds"] == 4096 and echo["sample_rate_hz"] == 4096
    assert echo["family"] == {"primary_conditional": 32, "separate_thermal": 8,
                              "null_controls": 4, "gain_flagged_excluded": 12}
    assert "background-adaptive" in echo["secondary_veto"]
