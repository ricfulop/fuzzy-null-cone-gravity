from collections import Counter
from copy import deepcopy
import hashlib
import json
import os
import re
import shutil
import subprocess

import numpy as np
from PIL import Image
import pytest

from bank import HERE, build_handoff
import finite_bath
import lean_check
from reproduce import read
from winding import THRESHOLDS, gap_reflection


@pytest.fixture(scope="session", autouse=True)
def clean_cache():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in HERE.rglob("__pycache__"):
        shutil.rmtree(path)


def strict(path):
    def unique(pairs):
        result = dict(pairs)
        assert len(result) == len(pairs)
        return result

    def reject(token):
        raise ValueError(token)

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique)


def verify_handoff(document):
    # Canonical comparison includes all rows and every nested field, including types.
    encode = lambda payload: json.dumps(payload, allow_nan=False, sort_keys=True)
    assert encode(document) == encode(build_handoff())


def test_handoff_and_frozen_totals():
    handoff = strict(HERE / "wall_principle_handoff.json")
    verify_handoff(handoff)
    assert handoff["classification_counts"] == {
        "conditional_injection": 64, "separate_threshold_sensitive": 16,
        "null_control": 8, "exclude_gain_flagged": 24,
    }
    assert len({r["id"] for r in handoff["rows"]}) == 112
    ohmic_compatible = Counter(row["use"] for row in handoff["rows"]
                               if row["principle_tags"]["dilatation"] == "compatible")
    assert ohmic_compatible == {
        "conditional_injection": 32, "null_control": 8, "exclude_gain_flagged": 8,
    }
    margins = [row["gain_margin"] for row in handoff["rows"]
               if row["use"] == "conditional_injection"]
    assert min(margins) > .039
    assert handoff["new_rows"] == []


@pytest.mark.parametrize("keys,new_value", [
    (("schema",), "legacy"),
    (("source_commit",), "unknown"),
    (("derived_echo",), True),
    (("offset_selected",), True),
    (("status",), "PASS"),
    (("classification_counts", "null_control"), 9),
    (("new_rows",), ["fabricated"]),
    (("rows", 0, "id"), "unknown"),
    (("rows", 0, "gain_margin"), 1.),
    (("rows", 0, "epsilon"), .1),
    (("rows", 0, "gamma_lm", "2,2"), 1),
    (("rows", 0, "params_M_units", "gamma"), 1),
    (("rows", 0, "use"), "null_control"),
    (("rows", 0, "principle_tags", "dilatation"), "excluded_shape"),
])
def test_handoff_mutation_detected(keys, new_value):
    document = deepcopy(build_handoff())
    node = document
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = new_value
    with pytest.raises(AssertionError):
        verify_handoff(document)


def test_input_provenance():
    sha = {
        "bh_grid_a0p69.json": "c3701e11fecb063577b269ff3c365b171d882b476abd0216857da6ab75f66ad8",
        "bh_grid_a0p79.json": "545b426d3fa4d485356d1b39cb3de073d852e3e202b81273a71e6dff6cdf6d21",
        "echo_template.json": "d0c157a7792198c396bb3cea40b6a88bf7b0060c05975bb5816a9f54a2c3bf4f",
    }
    for filename, expected in sha.items():
        assert hashlib.sha256((HERE / "input" / filename).read_bytes()).hexdigest() == expected


def test_finite_bath_bounds_and_recurrence():
    answer = strict(HERE / "finite_bath_results.json")
    assert answer == finite_bath.evaluate(read("echo_template.json"))
    settings = answer["parameters"]
    assert settings["positive_transition_count"] == 4194304
    assert settings["star_states_per_channel"] == 4194305
    assert settings["max_wall_passivity_violation_all_frequencies"] == 0
    assert settings["recurrence_M"] == pytest.approx(102943.70807283)
    for event in answer["events"].values():
        assert event["recurrence_over_train"] > 34
        assert event["recurrence_over_train"] / 2 > 17
        for family in event["families"].values():
            assert family["sampled_max_relative"] <= family["bound_relative"]["total"] < .0026


def test_finite_bath_closed_form_replays_discrete_sum(monkeypatch):
    monkeypatch.setattr(finite_bath, "N_MODES", 256)
    nu = (np.arange(256) + .5) * finite_bath.STEP
    z = .017 + 1j * finite_bath.ETA
    for width in (None, .1, 1.):
        g = 1 if width is None else width**2 / (width**2 + nu**2)
        expectation = (1j * finite_bath.STEP / np.pi) * np.sum(g * (1/(z-nu) + 1/(z+nu)))
        assert finite_bath.impedance(z, 1., width) == pytest.approx(expectation, abs=1e-13)
        assert expectation.real > 0 and abs((1-expectation)/(1+expectation)) < 1


def test_passive_gap_circle_and_gain_exclusion_scope():
    assert abs(gap_reflection(complex(-.03, 1e-16), .05)) == pytest.approx(1., abs=1e-12)
    assert abs(gap_reflection(complex(-.03, .001), .05)) < 1.
    assert abs(gap_reflection(complex(-.08, 1e-16), .05)) < 1.


def test_windings_and_representative_growing_poles():
    document = strict(HERE / "winding_results.json")
    assert tuple(document["thresholds_M"]) == THRESHOLDS and THRESHOLDS[-1] == 1e-14
    assert document["certified_kerr_counts"] == 0
    expected_at_large = [[4, 7, 14, 28], [5, 9, 16, 32]]
    for index, event in enumerate(document["events"].values()):
        assert event["corotation_local_certificate"]["sufficiently_small_gap_local_uhp_count"] == index
        assert event["phase_interpolant_abs_difference_rad"] < 4e-11
        assert [r["counts"][0]["numerical_winding"] for r in event["by_offset"]] == expected_at_large[index]
        for offset in event["by_offset"]:
            for row in offset["counts"]:
                assert row["numerical_winding"] == row["alt_winding"]
                assert row["max_sampled_arc_gain"] < .545
                assert row["threshold_exceeds_resolution_floor"]
                assert (row["arc_method"] == "linear_corotation_jet") == (row["threshold_M"] < 1e-7)
                if row["threshold_M"] <= .002:
                    assert row["numerical_winding"] == index
                if pole := row.get("representative_pole"):
                    assert pole["residual"] < 2e-9
                    assert pole["M_omega"][1] > 5 * pole["refinement_change"]
        assert np.sign(event["small_gap_root_imag_over_h2"]) == -1 + 2 * index


def test_candidate_channel_gains():
    principles = strict(HERE / "principle_results.json")
    for name, channels in principles.items():
        assert set(channels) == {"2,2", "2,1", "3,3"}
        for channel, record in channels.items():
            assert record["max_loop_classical_match"] == 0.
            assert record["max_loop_entropy_example"] < .06
            assert record["max_sampled_flux_residual"] < 6e-10
            fails = name == "GW190519_153544" and channel == "2,2"
            assert (record["max_loop_area_example"] > 1.) == fails
            low, high = record["ohmic_open_interval_numerical"]
            assert 0 < low < 1 < high and low * high == pytest.approx(1.)


def test_lean_and_live_mutations():
    recorded = strict(HERE / "lean_results.json")
    assert recorded == lean_check.check()
    assert recorded["theorems"] == 10
    assert len(recorded["mutations"]) == 4
    assert recorded["warnings"] == recorded["sorry"] == 0


def test_hygiene():
    settings = {
        "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
        "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
    }
    assert {name: os.getenv(name) for name in settings} == settings
    for file in HERE.rglob("*.json"):
        strict(file)
    token = bytes([111, 114, 120])
    for file in HERE.rglob("*"):
        if file.is_file() and file.suffix != ".pyc":
            assert token not in str(file.relative_to(HERE)).lower().encode()
            assert token not in file.read_bytes().lower(), file
    rows = (HERE / "decisions.tsv").read_text().strip().splitlines()[1:]
    assert len(set(rows)) == len({row.split("\t")[0] for row in rows}) == len(rows)
    assert all(len(row.split("\t")) == 3 for row in rows)
    report = (HERE / "report.md").read_text()
    assert report.rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")
    counts = Counter(re.findall(r"^\| (CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) \|", report, re.MULTILINE))
    assert counts == {"MAJOR": 1, "MINOR": 1, "VERIFIED_PASS": 6, "OPEN": 2}
    assert "certified" in report.lower() and "numerical" in report.lower()
    with Image.open(HERE / "winding.png") as plot:
        assert plot.format == "PNG" and plot.info["dpi"] == pytest.approx((300, 300), abs=.01)
    result = subprocess.check_output(["/opt/homebrew/bin/pdffonts", HERE / "winding.pdf"], text=True)
    fonts = {line.split()[0].split("+")[-1] for line in result.splitlines()[2:]}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    assert "$" not in (HERE / "make_figure.py").read_text()
