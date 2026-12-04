"""Numerical regressions, claim handoff integrity, and deliverable hygiene."""

from copy import deepcopy
import csv
import hashlib
import json
import os
from pathlib import Path
import re

import pytest

from handoff import RETIREMENT, build
from reproduce import HERE, flux_at_sample, results
from verify_archive import CAPS


EXPECTED_INPUT_HASHES = {
    "geometry.json": "8110cee64778994e81e36b0ab07bb6859b835c8b97080d13da5b8853e84a522a",
    "kerr_gains.json": "b94e73f4214ea01c243f5e96e917b41aa268454cecfb404be4ada2e1c42c2b28",
}


def no_constant(text):
    raise ValueError(text)


def unique_object(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return result


def load(name):
    return json.loads((HERE / name).read_text(), parse_constant=no_constant,
                      object_pairs_hook=unique_object)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        path.rmdir()


@pytest.fixture(scope="session")
def regenerated():
    return results()


def test_environment():
    assert {key: os.environ.get(key) for key in CAPS} == CAPS


def test_frozen_inputs():
    for name, sha in EXPECTED_INPUT_HASHES.items():
        assert hashlib.sha256((HERE / "inputs" / name).read_bytes()).hexdigest() == sha


def test_all_serialized_numbers(regenerated):
    for fname, expected in zip(("numerical_summary.json", "flux_rows.json", "frame_rows.json",
                                "gw250114_projection.json"), regenerated, strict=True):
        assert load(fname) == expected


def test_flux_and_gain_headlines(regenerated):
    summary, rows, frame, _ = regenerated
    assert len(rows) == summary["sample_count"] == 168 and len(frame) == 28
    assert len({(r["draw"], r["ell"], r["m"]) for r in rows}) == 21
    assert summary["max_flux_ratio_error"] < 5e-13
    assert summary["max_lambda_abs_error"] < 1e-11
    assert summary["max_refinement_diagonal_change"] < 1e-12
    assert summary["max_partner_flux_weight_relative_gap"] == 0
    assert summary["max_partner_TS_relative_gap"] == 0
    assert summary["diagonal_flux_ratio_range"] == pytest.approx([0.15832756, 0.21608283])
    assert summary["max_tangential_speed"] == pytest.approx(1.487666e-41, rel=1e-6, abs=0)
    assert summary["diagnostic_half_amplitude_margin"] == pytest.approx(-0.497340577962024, abs=1e-15)
    assert summary["diagnostic_half_amplitude_guarded_margin"] == pytest.approx(-0.497340577712024, abs=1e-15)
    assert summary["same_multipole_only_worst_sample_margin"] == pytest.approx(-0.5351528910315974)
    assert summary["tracked_mode_guarded_threshold"] == pytest.approx(0.9947092958570816, abs=1e-15)
    assert summary["guarded_margin_at_quoted_0_99471"] > 7e-7
    assert -5.75e-6 < summary["conditional_margin_at_0_6482"] < -5.74e-6


def test_key_input_mutation_fails_flux_certificate():
    def require_quarter(row):
        assert abs(row["flux_ratio"] - 0.25) < 1e-12

    require_quarter(flux_at_sample(0.67, 2, 2, 0.2))
    with pytest.raises(AssertionError):
        require_quarter(flux_at_sample(0.67, 2, 2, 0.2, beta=0.6))


def test_gw250114_channel(regenerated):
    summary, _, _, _ = regenerated
    assert all(291 <= delay <= 296.2 for delay in summary["GW250114_delays_ms"])
    narrow = summary["GW250114_projection_250_to_700_Hz"]
    broad = summary["GW250114_projection_50_to_2000_Hz"]
    assert narrow["scalar_fit_amplitude_estimate_range"] == pytest.approx([0.46545489, 0.47553226])
    assert broad["scalar_fit_amplitude_estimate_range"] == pytest.approx([0.45697624, 0.49080211])
    assert narrow["leakage_fraction_range"] == pytest.approx([0.09547626, 0.13205346])


def handoff_matches(value, expected):
    return json.dumps(value, sort_keys=True, allow_nan=False) == json.dumps(
        expected, sort_keys=True, allow_nan=False
    )


def mutate_each_leaf(value):
    if isinstance(value, dict):
        for key, child in value.items():
            for mutated_child in mutate_each_leaf(child):
                yield {**value, key: mutated_child}
    elif isinstance(value, list):
        for index, child in enumerate(value):
            for mutated_child in mutate_each_leaf(child):
                mutated = deepcopy(value)
                mutated[index] = mutated_child
                yield mutated
    else:
        yield None if value is not None else "changed"


def test_every_handoff_headline_is_checked(regenerated):
    summary, _, _, _ = regenerated
    canonical = build(summary, load("audit_hygiene.json"))
    value = load("wave22_check_handoff.json")
    assert handoff_matches(value, canonical)
    assert all(not handoff_matches(mutation, canonical) for mutation in mutate_each_leaf(value))
    assert RETIREMENT in (HERE / "report.md").read_text()
    assert canonical["statistical_scope"]["independent_window_floor_at_zero_exceedances"] == 53333


def test_archive_evidence():
    check = load("audit_hygiene.json")
    assert list(check["ancestor_exit_codes"].values()) == [0, 1, 1, 1]
    assert check["pytest"] == dict(passed=39, failed=0, skipped=0, warnings=0)
    assert check["archive_vs_audit_mirror_diff"] == check["reproduced_audit_vs_mirror_diff"] == {
        "exit": 0, "output": ""}
    assert check["reproduce_exit"] == 0
    lean = check["lean"]
    assert "4.36.0" in lean["version"]
    assert (lean["theorems"], lean["warnings"], lean["sorry"], lean["live_mutations_rejected"]) == (18, 0, 0, 5)
    assert set(lean["axioms"]) == {"Classical.choice", "Quot.sound", "propext"}
    assert len(check["byte_identical_regenerated_sha256"]) == 5


def test_folder_hygiene():
    banned = bytes([111, 114, 120])
    bad_controls = re.compile(rb"[\x00-\x08\x0b-\x1f\x7f]")
    for path in HERE.rglob("*"):
        if path.is_file():
            assert path.suffix in {".md", ".py", ".tsv", ".json"}, path
            data = path.read_bytes()
            assert banned not in data.lower() and banned not in path.name.lower().encode(), path
            assert not bad_controls.search(data), path
            if path.suffix == ".json":
                load(path.relative_to(HERE))
    with (HERE / "decisions.tsv").open() as source:
        rows = list(csv.reader(source, delimiter="\t"))
    assert len(rows) == len(set(map(tuple, rows)))
    assert len(rows) == len({r[0] for r in rows})
    assert all(len(row) == len(rows[0]) for row in rows)
    report = (HERE / "report.md").read_text()
    assert report.splitlines()[-1] and report.rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")
