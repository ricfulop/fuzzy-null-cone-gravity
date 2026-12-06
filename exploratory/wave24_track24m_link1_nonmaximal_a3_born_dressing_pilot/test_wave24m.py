from copy import deepcopy
import csv
import hashlib
import re
import subprocess

import pytest

from build_results import handoff, result
import c5_interface_v22 as c5
from pilot_checks import circular, n1, n2
from replay_c5 import link_checks, own_records
from row_model import ROOT, read_json
from verdict import c5_grade, grade_n1, pilot_grades, pilot_verdict


def fields(item, prefix=()):
    if isinstance(item, dict) and item:
        for key in item:
            yield from fields(item[key], prefix + (key,))
    elif isinstance(item, list) and item:
        for i in range(len(item)):
            yield from fields(item[i], prefix + (i,))
    else:
        yield prefix


SAVED = read_json("wave24_handoff.json")


def compare_handoff(candidate):
    assert candidate == handoff()


@pytest.mark.parametrize("field", list(fields(SAVED)), ids=lambda p: ".".join(map(str, p)))
def test_handoff_mutation(field):
    candidate = deepcopy(SAVED)
    container = candidate
    for key in field[:-1]:
        container = container[key]
    container[field[-1]] = {"planted_mutation": True}
    with pytest.raises(AssertionError):
        compare_handoff(candidate)


def test_handoff_untampered():
    compare_handoff(SAVED)
    assert result() == read_json("results.json")


def test_pilot_controls_and_stop():
    frozen = read_json("pilot/checks.json")
    assert frozen == {"N1": n1(), "N2": n2()}
    assert grade_n1(frozen["N1"])
    assert frozen["N2"]["source_residues_per_lambda_over_2pi"] == ["0", "0"]
    assert frozen["N2"]["tree_smearing_moments_degrees_0_to_2"] == ["0"] * 3
    assert frozen["N2"]["counts"] == {"base_contacts": 4, "additional_contacts": 9, "a3_coordinates": 2,
                                      "row_equations": 5, "a3_relation": 1, "free_dressing_parameters": 0}
    assert pilot_grades(frozen) == {"N1": "PASS", "N2": "FAIL-data"}
    assert all(row["profiled_linear"] is None and row["schur"] is None and row["abs_a3_bound"] is None
               for row in frozen["N2"]["pieces"].values())
    assert not circular(("independent_external_inequality",))


def test_grade_flip_and_reachability():
    frozen = read_json("pilot/checks.json")
    measured = deepcopy(frozen)
    measured["N1"]["quadratic_coefficient"] = measured["N1"]["factor_two_coefficient"]
    assert pilot_verdict(pilot_grades(measured)) == "PILOT-FAIL [N1-data]"
    measured = deepcopy(frozen)
    requirements = measured["N2"]["cut_requirements"]["remainder_checks"]
    for key in requirements:
        requirements[key] = True
    piece = measured["N2"]["pieces"]["P1"]
    piece.update(profiled_linear=["1/100", "1/50"], profiled_quadratic=["0", "0"], schur=["1/100", "1/50"],
                 all_contacts_profiled=True, common_targets_certified=True, no_null_family_certified=True,
                 abs_a3_bound="12", matched_f00="5", matched_tree_control=True)
    grades = pilot_grades(measured)
    assert pilot_verdict(grades) == "PILOT-PASS"
    grades["N5"] = "FAIL-loose"
    assert pilot_verdict(grades) == "PILOT-STOP-LOOSE"
    piece["abs_a3_bound"] = "300"
    assert pilot_verdict(pilot_grades(measured)) == "PILOT-STOP-LOOSE"
    piece["schur"] = ["-1", "1"]
    assert pilot_verdict(pilot_grades(measured)) == "PILOT-FAIL [N4-structural]"
    del measured["N2"]
    assert pilot_verdict(pilot_grades(measured)) == "INCOMPLETE"


def test_c5_verdict_flip_and_cases():
    git = read_json("c5/replay_git.json")
    archive = read_json("c5/replay_archive.json")
    audit = read_json("inputs/x24j/c5_adversaries.json")
    expected = audit["link1_definition"]
    assert link_checks() == git["link1"] == archive["link1"]
    assert c5_grade(git, archive, expected) == "READY"
    assert len(git["records"]) == len(archive["records"]) == 184
    assert len(own_records(audit)) == 10
    assert own_records(audit) == read_json("c5/records/24M_adversarial.json")
    assert all(git["records"][f"X24J/{key}"]["result"]["class"] == "INVALID"
               for key in ("empty_converted_box", "truncated_shift", "reversed_conversion_interval"))
    git["records"]["X24J/truncated_shift"]["result"]["qualified_class"] = "PASS[REVIEWED-CONVERSION]"
    assert c5_grade(git, archive, expected) == "NOT-READY"


def test_byte_policy_without_git_binary(monkeypatch):
    monkeypatch.setenv("PATH", "")
    classifier = c5.Classifier()
    records = read_json("c5/records/24E_and_X24E_raw_and_reviewed.json")
    case = next(item for item in records if item["name"] == "PC4_origin")
    commit = classifier.classify(case["reviewed"])
    byte = classifier.classify(dict(case["raw"], matching_provenance=c5.expected_provenance("24E", case["name"],
                                                                                             "sha256-only")))
    assert commit["qualified_class"] == "UNDECIDED[UNVERIFIED]"
    assert commit["replay_policy"] == "commit-backed"
    assert byte["qualified_class"] == "PASS[REPLAY-BENCHMARK]"
    assert byte["replay_policy"] == "byte-only"


def test_manifest_and_design():
    with (ROOT / "inputs/manifest.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            assert hashlib.sha256((ROOT / row["local_path"]).read_bytes()).hexdigest() == row["sha256"]
    gate = read_json("design_gate.json")
    assert gate["pre_gate_float_looks"] == []
    assert len(gate["candidates"]) == 1
    assert gate["channels"]["map"] == ["t", "s", "u"]
    assert gate["gates"]["N5"].startswith("First N3/N4 survivor only")


def test_hygiene_and_ledger():
    token = bytes((111, 114, 120))
    for path in ROOT.rglob("*"):
        if path.is_file():
            content = path.read_bytes()
            assert re.search(rb"\b" + token + rb"\b", content, re.I) is None, path
            if path.suffix == ".json":
                read_json(str(path.relative_to(ROOT)))
            elif path.suffix in (".md", ".py", ".lean", ".tsv", ".txt"):
                assert not set(content).intersection(set(range(32)) - {9, 10} | {127}), path
    decisions = (ROOT / "decisions.tsv").read_text().splitlines()[1:]
    assert len(decisions) == len(set(decisions)) == len({row.split("\t")[0] for row in decisions})
    ledger = read_json("cpu_ledger.json")
    assert all(r["load_1m"] <= 16 and 0 <= r["core_seconds"] <= 1800 for r in ledger)
    assert sum(r["core_seconds"] for r in ledger) <= 9000
    assert sum(r["core_seconds"] for r in ledger if r["part"] == "B") <= 7200
    assert sum(r["core_seconds"] for r in ledger if r["part"] == "C") <= 900
    fonts = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(ROOT / "figures/replay_policy.pdf")], text=True)
    assert {line.split()[0].rsplit("+", 1)[-1] for line in fonts.splitlines()[2:]} == {"ArialMT"}
    png = (ROOT / "figures/replay_policy.png").read_bytes()
    pixels = png.index(b"pHYs") + 4
    assert int.from_bytes(png[pixels:pixels+4], "big") == 11811  # 300 dpi
    lean = read_json("lean/status.json")
    assert lean["warnings"] == lean["sorry"] == 0 and lean["theorems"] == 12
    assert len(lean["mutations"]) >= 3 and all(item["exit"] == 1 for item in lean["mutations"].values())
