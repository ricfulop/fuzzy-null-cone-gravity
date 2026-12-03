"""Numerical, provenance, and release checks for Track 19E."""

import copy
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
from PIL import Image
import pytest
from scipy.integrate import quad

import bath
from racah import w6j_sq
import reproduce as run
import window

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
PDFFONTS = Path("/opt/homebrew/bin/pdffonts")
FORBIDDEN = bytes((111, 114, 120))


@pytest.fixture(scope="session", autouse=True)
def clean_after_session():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for path in sorted(ROOT.rglob("__pycache__"), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def reject_nonfinite(term):
    raise ValueError(f"Non-RFC number {term}")


def load(filename):
    return json.loads((ROOT / filename).read_text(), parse_constant=reject_nonfinite)


def test_frozen_target_and_posterior():
    json_path = ROOT / "posterior_summary.json"
    p = load("prereg_19e.json")
    posterior = load(json_path.name)
    event = p["events"]["GW250114_082203"]
    assert event["point_and_marginal_quantiles_sha256"] == hashlib.sha256(json_path.read_bytes()).hexdigest()
    assert posterior["count"] == 13969
    assert posterior["dataset"] == "C00:IMRPhenomXPHM-SpinTaylor/posterior_samples"
    for name in ("final_mass_source", "final_mass", "final_spin"):
        assert event[name] == posterior["fields"][name]
    assert 0.64 < event["final_spin"][0] < event["final_spin"][2] < 0.74
    assert p["g"]["c_g_slots"] == [0.5, 1.0, 2.0]
    assert p["renormalization"]["half_widths_cost"] == [0.2, 0.1, 0.05]
    assert p["modes"] == [[2, 2], [2, 1], [3, 3]]


def check_calibration(value):
    assert value["dimension"] == 2497
    assert value["independent"]["dimension"] == 2497
    samples = {entry["B"]: entry["norm"] for entry in value["budgets"]}
    for b, expected in ((6, 0.1604771169401506), (14, 0.13210156751001148),
                        (24, 0.025258858438230246)):
        assert samples[b] == pytest.approx(expected, abs=1e-13)
        assert samples[b] == pytest.approx(value["independent"]["norms"][str(b)], abs=1e-13)


def test_calibration_and_live_mutation():
    value = load("calibration.json")
    check_calibration(value)
    value["budgets"][0]["norm"] *= 1.01
    with pytest.raises(AssertionError):
        check_calibration(value)


def test_uv_and_edge():
    values = load("edge_and_uv.json")
    edges = values["rows"]
    assert [r["B_ext"] for r in edges] == [26, 40, 60, 80, 104, 112]
    assert all(left["edge"] > right["edge"] for left, right in zip(edges, edges[1:]))
    assert edges[0]["edge"] == pytest.approx(6.3768103818286, abs=5e-11)
    assert edges[-1]["edge"] == pytest.approx(2.1409256685907923, abs=5e-11)
    assert min(r["probe_residue"] for r in edges) > 5e-4
    assert values["direct"]["edge_error"] < 1e-11
    assert values["direct"]["residue_error"] < 1e-14
    # Exact nonzero 2,2,2 trace follows even when the two radicals oppose.
    sign1, sq1 = w6j_sq(4, 4, 4, 33, 29, 29)
    sign2, sq2 = w6j_sq(4, 4, 4, 29, 33, 33)
    assert sq1 > 0 and sq2 > 0 and (sign1 == sign2 or 30*sq1 != 34*sq2)
    pair = values["vacuum_pair_uv"]
    assert abs(pair[-1]["chi0"]/pair[0]["chi0"]) > 30
    assert abs(pair[-1]["subtracted_ImZ"]/pair[0]["subtracted_ImZ"]) < 4


def test_bosonic_lift_and_both_force_legs():
    d, h, f = bath.make_bath(32, 10, 2)
    # F(2,2)Z_p at cost 6.5 -> [F(2,2)]²Z_p at cost 10.
    near, far = np.flatnonzero(d == 6.5), np.flatnonzero(d == 10)
    g22 = bath.coefficient(32, 2, 2, 2) * np.sqrt(2/(3.5*3))
    assert np.any(np.isclose(h[np.ix_(near, far)], np.sqrt(2)*g22, atol=1e-14))
    # Incoming probe displacement: vacuum -> F(2,2)Z_p. Its adjoint
    # partnered shear displacement also gives Z_p -> F(2,2).
    assert np.any(np.isclose(f[np.ix_(d == 0, d == 6.5)], np.sqrt(1.5)*g22))
    assert np.any(np.isclose(f[np.ix_(d == 3, d == 3.5)], np.sqrt(1.5)*g22))
    assert np.array_equal(h, h.T) and np.array_equal(f, f.T)


def test_operator_space_kubo_check():
    one = load("independent_response.json")
    assert one["dimension"] == 191
    assert one["absolute_difference"] < 1e-12
    np.testing.assert_allclose(one["chi_spectral_per_g2"], one["chi_direct_per_g2"], atol=1e-12)


@pytest.mark.parametrize("x", [-1000.0, -0.25, -0.05, 0.0, 0.04, 0.5, 1e5])
def test_window_against_independent_quadrature(x):
    h = 0.1
    f = lambda t: (1 - abs(t)/h)/h
    if -h < x < h:
        # Subtract the pole first and split both the triangle cusp and x.
        breaks = sorted(set([0.0, x]))
        def regular(t):
            if t == x:
                return np.sign(x) / h**2
            return (f(t)-f(x))/(x-t)
        expected = quad(regular, -h, h, points=breaks, epsabs=1e-12, epsrel=1e-12)[0]
        expected += f(x)*np.log((x+h)/(h-x))
    else:
        expected = quad(lambda t: f(t)/(x-t), -h, h, points=[0], epsabs=1e-12)[0]
    actual = window._triangle_hilbert([x], h)[0]
    assert actual == pytest.approx(expected, rel=1e-11, abs=1e-12)


def test_finite_window_passive_pairing():
    frequency = np.linspace(-2, 2, 401)
    delta, w = np.array([0.2, 1.0]), np.array([0.01, 2.0])
    z = window.impedance(frequency, delta, w, 0.05)
    assert np.all(z.real >= 0)
    np.testing.assert_allclose(z, z[::-1].conj(), atol=3e-12)
    assert z[0].real == 0 and z[-1].real == 0
    assert np.all(abs((1-z)/(1+z)) <= 1+1e-15)


@pytest.fixture(scope="module")
def rows():
    ints = {"N", "B", "B_ext", "ell", "m", "dimension", "atoms_strictly_inside_count", "atoms_total_count"}
    strings = {"event", "draw", "map_slot", "atom_id", "coupling_regime",
               "passivity", "gain_status", "measurement_id"}
    with (ROOT / "response.csv").open(newline="") as handle:
        return [{key: value if key in strings else int(value) if key in ints
                 else float(value) if value else None
                 for key, value in row.items()} for row in csv.DictReader(handle)]


def test_rows_and_gain(rows):
    expected = 7 * 3 * 4 * 8 * 4 * 3
    assert len(rows) == expected
    assert len({(r["measurement_id"], r["B_ext"]) for r in rows}) == expected
    lead = [r for r in rows if r["coupling_regime"] == "lead_g2"]
    assert len(lead) == expected*3/4
    assert all(r["gain_status"] == "FAIL_EXACT_FINITE_G_BOUND" for r in lead)
    assert min(r["exact_finite_g_witness_gain_lower"] for r in lead) > 1+1e-8
    assert max(r["all_line_absorption_upper"] for r in lead) < 1e-10
    assert all(0 <= r["dissipative_peak"] <= r["all_line_absorption_upper"]*(1+1e-12) for r in rows)
    assert all(r["passivity"] == "POSITIVE_REAL_PAIRED_MEASURE" for r in rows)


def test_bext_identity_and_atom_archive(rows):
    with gzip.open(ROOT / "atoms.json.gz", "rt") as handle:
        atoms = json.load(handle, parse_constant=reject_nonfinite)
    d12 = {r["measurement_id"]: r for r in rows if r["B"] == 12 and r["B_ext"] == 26}
    assert set(atoms) == {r["atom_id"] for r in rows}
    for r in rows:
        if r["B"] == 12:
            previous = d12[r["measurement_id"]]
            assert {k: v for k, v in r.items() if k != "B_ext"} == {
                k: v for k, v in previous.items() if k != "B_ext"}
    for key, record in atoms.items():
        assert record["beta_cost"] > 0, key
        assert all(d > 0 for d in record["positive_delta"]), key
        assert all(w > 0 for w in record["w_per_g2"]), key
        assert len(record["positive_delta"]) == len(record["w_per_g2"]), key


def assert_full_handoff(observed, expected):
    assert json.dumps(observed, sort_keys=True, allow_nan=False) == json.dumps(
        expected, sort_keys=True, allow_nan=False
    )


def leaves(value, prefix=()):
    if isinstance(value, dict):
        for key, branch in value.items():
            yield from leaves(branch, prefix + (key,))
    elif isinstance(value, list):
        for index, branch in enumerate(value):
            yield from leaves(branch, prefix + (index,))
    else:
        yield prefix, value


def test_all_handoff_fields_recomputed_and_mutated(rows):
    exterior = load("kerr_and_gain.json")
    expected = run.summarize(rows, load("calibration.json"), load("edge_and_uv.json"),
                             load("independent_response.json"), exterior["witnesses"], exterior["events"])
    observed = load("wave20_handoff.json")
    assert_full_handoff(observed, expected)
    for path, val in leaves(observed):
        mutated = copy.deepcopy(observed)
        parent = mutated
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = "mutated" if val != "mutated" else "changed"
        with pytest.raises(AssertionError):
            assert_full_handoff(mutated, expected)


def test_source_pins_and_environment():
    copies = {
        "x18_spectrum.py": "c235d51d4ccf68077d3d2e2165d87d618d48824b4cefe53aaa1ee88f95f51386",
        "racah.py": "371f6a4d7f4b2bf4812764795155d05a1f9d0660b748b0f4bb1b4861d8abb09a",
        "kerr_exterior.py": "6d6221e1880418877ad455a3e854e3a4f81b9a7739d3182d3cb613160b1ad462",
        "prereg_19e.json": "4e64df40c5680e8e5849ea3293fe2b76bcc931da05a6dddc473732b5460b9142",
    }
    for name, expected in copies.items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == expected
    caps = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
            "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    assert all(os.environ[setting] == value for setting, value in caps.items())
    if (ROOT.parent.parent / ".git").exists():
        args = ["git", "-C", ROOT.parent.parent]
        base = run.PREREG["base"]
        assert subprocess.check_output([*args, "rev-parse", run.FREEZE_SHA + "^"], text=True).strip() == base
        for quarantine in ("c3c4dca", "a0a5f68", "417c8be"):
            assert subprocess.run([*args, "merge-base", "--is-ancestor", quarantine, "HEAD"],
                                  check=False).returncode == 1
        messages = subprocess.check_output([*args, "log", base + "..HEAD", "--format=%B"])
        assert FORBIDDEN not in messages.lower()
        paths = subprocess.check_output([*args, "diff", "--name-only", base, "HEAD"], text=True)
        assert all(path.startswith("exploratory/" + ROOT.name + "/") for path in paths.splitlines())


def test_strict_json_and_hygiene():
    assert not (ROOT / "downloads").exists()
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        assert FORBIDDEN not in raw.lower(), path
        if path.suffix == ".json":
            json.loads(raw, parse_constant=reject_nonfinite)
    with (ROOT / "decisions.tsv").open() as handle:
        data = list(csv.reader(handle, delimiter="\t"))
    assert len(data) > 1 and all(len(row) == 3 for row in data)
    assert len({row[0] for row in data}) == len(data)
    assert len({row[1] for row in data}) == len(data)
    assert (ROOT / "report.md").read_text().count("## Honest Open Limits") == 1


def test_text_files_have_no_control_bytes():
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix in (".pdf", ".png", ".pyc"):
            continue
        raw = path.read_bytes()
        if path.suffix == ".gz":
            raw = gzip.decompress(raw)
        bad = re.search(rb"[\x00-\x08\x0b\x0c\x0e-\x1f]", raw)
        if bad:
            pytest.fail(f"{path.relative_to(ROOT)}: byte 0x{bad[0].hex()} at offset {bad.start()}")


def test_figure_fonts_and_resolution():
    output = subprocess.check_output([PDFFONTS, ROOT / "cutoff_response.pdf"], text=True)
    fonts = {line.split()[0].split("+")[-1] for line in output.splitlines()[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    with Image.open(ROOT / "cutoff_response.png") as picture:
        assert picture.info["dpi"] == pytest.approx((300, 300), abs=0.01)
        picture.verify()


def test_lean_freeze_and_live_mutations():
    source = ROOT / "Freeze.lean"
    text = source.read_text()
    assert "sorry" not in text and "native_decide" not in text
    assert [line for line in text.splitlines() if line.startswith("import ")] == ["import Init"]
    assert "4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    output = subprocess.check_output([LEAN, source], text=True)
    assert output.count("does not depend on any axioms") == 7
    assert "warning:" not in output.lower()
    mutations = [("≤ 52", "≤ 12"), ("2*1", "2*2"), ("*371", "*370"), ("62867 ∧", "61803 ∧")]
    with tempfile.TemporaryDirectory(dir=ROOT) as directory:
        for original, replacement in mutations:
            assert text.count(original) == 1
            mutated = Path(directory) / "Mutation.lean"
            mutated.write_text(text.replace(original, replacement))
            result = subprocess.run([LEAN, mutated], capture_output=True, text=True, check=False)
            assert result.returncode != 0 and "is false" in result.stdout
