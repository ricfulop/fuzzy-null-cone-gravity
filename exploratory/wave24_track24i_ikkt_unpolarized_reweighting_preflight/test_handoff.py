"""Fail closed on altered claims, outputs, and scientific provenance."""
import copy
import json
import re
import subprocess

import numpy as np
from PIL import Image
import pytest

from analysis import read_chain
from kernel.model import Model
from reproduce import DESIGN_SHA, build_handoff, checksums, main_evidence, read
from storage import DESIGN, ROOT, TOKEN
from verdict import verdict


def field_paths(doc, path=()):
    if path:
        yield path
    if isinstance(doc, dict) and doc:
        for key, value in doc.items():
            yield from field_paths(value, path + (key,))
    elif isinstance(doc, list) and doc:
        for index, value in enumerate(doc):
            yield from field_paths(value, path + (index,))


PATHS = list(field_paths(read("wave24_handoff.json")))


@pytest.fixture(scope="session")
def evidence():
    return main_evidence()


@pytest.fixture(scope="session")
def expected(evidence):
    return build_handoff(*evidence, checksums())


def match(given, recomputed):
    # Canonical serialization distinguishes true from 1 and other Python equality surprises.
    assert json.dumps(given, sort_keys=True, allow_nan=False) == json.dumps(
        recomputed, sort_keys=True, allow_nan=False)


@pytest.mark.parametrize("path", PATHS, ids=["/".join(map(str, p)) for p in PATHS])
def test_reject_every_handoff_field_mutation(expected, path):
    handoff = read("wave24_handoff.json")
    mutated = copy.deepcopy(handoff)
    parent = mutated
    for item in path[:-1]:
        parent = parent[item]
    parent[path[-1]] = {"mutated": True}
    with pytest.raises(AssertionError):
        match(mutated, expected)


def test_replay_headlines(evidence, expected):
    cal, su4, results = evidence
    for name, doc in (("calibration", cal), ("su4", su4), ("results", results),
                      ("wave24_handoff", expected), ("chain_sha256", checksums())):
        match(read(name + ".json"), doc)
    assert results["verdict"] == verdict(results["grades"])
    assert cal["projection"] == read("runtime_projection.json")
    if results["verdict"] == "REWEIGHT-GO":
        assert verdict(results["grades"] | {"phase": "FAIL"}) == "REWEIGHT-NO-GO"
        assert verdict(results["grades"] | {"blocks": "FAIL"}) == "REWEIGHT-MARGINAL"
    assert results["budget"]["caps_pass"]
    if results["grades"]["shape"] == "PASS":
        shape = read("shape.json")
        for n in (3, 4):
            assert shape[f"polarized_su{n}"]["count"] == read("archive_log.json")[str(n)]["count"]


def test_measurement_data():
    all_files = checksums()
    assert all_files
    for name, cfg in DESIGN["chains"].items():
        raw, metas = read_chain(name, burn=False)
        assert len(raw) <= cfg["target"]
        if metas:
            for meta in metas:
                assert 0 < meta["cpu"] < 1800
                assert meta["load1"] <= 16
            np.testing.assert_allclose(np.linalg.norm(raw[:, :2], axis=1), 1, atol=1e-12, rtol=0)
            np.testing.assert_allclose(raw[:, 7]**2, raw[:, 8], atol=1e-12)
            np.testing.assert_allclose(raw[:, 12:].sum(axis=1), raw[:, 8], atol=1e-12)
            rank = min(10, cfg["N"]**2 - 1)
            np.testing.assert_allclose(raw[:, 12 + rank:], 0, atol=1e-12)
            # The stored commutator/radius recover the coincident action for the cutoff analysis.
            unchanged = np.arange(1, len(raw) + 1) % 8 != 0
            reconstructed = 4 * raw[:, 9] * (cfg["N"] * raw[:, 8])**2
            np.testing.assert_allclose(reconstructed[unchanged], raw[unchanged, 6], atol=1e-10, rtol=1e-12)


def test_independent_blocked_phase_and_ward(evidence):
    calibration, su4, _ = evidence
    records = {name: calibration[name] for name in ("su2", "su3")} | su4["chains"]
    for name, record in records.items():
        estimate = record["double"]
        if estimate is None:
            continue
        raw, _ = read_chain(name)
        n = estimate["n"]
        h = 2 * record["block_size"]
        assert h * estimate["count"] == n
        phase = raw[:n, 0] + 1j * raw[:n, 1]
        action = raw[:n, 6]
        phase_mean = phase.mean()
        omitted_means = [(phase.sum() - phase[k:k + h].sum()) / (n - h)
                         for k in range(0, n, h)]
        phase_error = np.sqrt(sum(abs(z - phase_mean)**2 for z in omitted_means)
                              * (estimate["count"] - 1) / estimate["count"])
        assert abs(phase_mean - complex(*estimate["phase"])) < 1e-12
        assert abs(phase_error - estimate["phase_se"]) < 1e-12
        ward = estimate["observables"]["ward"]
        assert abs(action.mean() - ward["pq"][0]) < 1e-10
        if ward["rw"] is not None:
            assert abs(np.dot(phase.real, action) / phase.real.sum() - ward["rw"][0]) < 1e-9


def test_distribution_normalizations():
    shape = read("shape.json")
    for entry in shape.values():
        for record in entry["distributions"].values():
            assert len(record["edges"]) == 65
            for name in ("pq_mass", "control_mass", "rw_mass"):
                mass = record[name]
                if mass is not None:
                    assert len(mass) == 64 and abs(sum(mass) - 1) < 1e-10
                    assert name == "rw_mass" or min(mass) >= 0
            for name in ("pq", "rw"):
                mass = record[name + "_mass"]
                if mass is not None:
                    distance = max(abs(x) for x in np.cumsum(
                        np.array(mass) - record["control_mass"]))
                    assert abs(distance - record["max_cumulative_difference_from_control"][name]) < 1e-12


def test_su2_analytic_phase_and_relative_modulus():
    model = Model(2)
    rng = np.random.default_rng(24077)
    ref = model.reference
    ref_gram = np.linalg.det(ref.T @ ref)
    for x in rng.normal(size=(4, 10, 3)):
        state = model.evaluate(x)
        expected = 4 * np.log(np.linalg.det(x.T @ x) / ref_gram)
        assert abs(state[4] - model.anchor_logabs - expected) < 2e-9
        assert abs(model.phase(state[2]) - 1) < 2e-9


def test_strict_serialization_and_bytes():
    def reject_constant(value):
        raise ValueError(value)

    for path in ROOT.rglob("*"):
        if path.is_file():
            assert TOKEN not in path.read_bytes().lower(), path
            if path.suffix == ".json":
                json.loads(path.read_text(), parse_constant=reject_constant)
    report = (ROOT / "report.md").read_bytes()
    assert re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", report) is None
    assert len(re.findall(rb"^## Honest Open Limits", report, re.M)) == 1
    decisions = (ROOT / "decisions.tsv").read_text().splitlines()[1:]
    assert len(decisions) == len(set(decisions)) == len({r.split("\t")[0] for r in decisions})


def test_frozen_blobs_if_git_available():
    if subprocess.run(["git", "rev-parse", "--git-dir"], cwd=ROOT, capture_output=True).returncode:
        assert read("wave24_handoff.json")["design_commit"] == DESIGN_SHA
        return
    prefix = subprocess.check_output(["git", "rev-parse", "--show-prefix"], cwd=ROOT, text=True).strip()
    for name in ("design_gate.json", "verdict.py", "test_verdict.py"):
        original = subprocess.check_output(["git", "show", f"{DESIGN_SHA}:{prefix}{name}"], cwd=ROOT)
        assert (ROOT / name).read_bytes() == original
    assert TOKEN not in subprocess.check_output(
        ["git", "log", "--format=%B", "35f67a9..HEAD"], cwd=ROOT).lower()


def test_figure_fonts():
    filenames = list((ROOT / "figures").glob("*.pdf"))
    assert filenames
    for pdf in filenames:
        text = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(pdf)], text=True)
        families = {line.split()[0].split("+")[-1] for line in text.splitlines()[2:] if line.strip()}
        assert families and families <= {"ArialMT", "Arial-BoldMT"}
        with Image.open(pdf.with_suffix(".png")) as image:
            assert all(abs(res - 300.) < .1 for res in image.info["dpi"])
    assert len(filenames) == len(list((ROOT / "figures").glob("*.png")))


def test_lean_results():
    status = read("lean_status.json")
    assert "version 4.36.0" in status["version"]
    assert status["theorems"] >= 8 and status["warnings"] == 0 and status["sorry"] == 0
    assert len(status["live_mutations"]) >= 3
    assert all(m["exit"] != 0 and "error:" in m["first_error"] for m in status["live_mutations"].values())
    assert set(status["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
