"""Check the handoff as an interface and replay key exact certificates."""

import copy
import csv
from fractions import Fraction
from pathlib import Path
import struct
import subprocess

import pytest

from geometry import contraction, restriction
from reproduce import handoff, read, summarize, validate_handoff
from verdict import mark, phase

HERE = Path(__file__).resolve().parent
GATE = read(HERE / "design_gate.json")
ROWS = read(HERE / "stage1_rows.json")
RESULTS = read(HERE / "results.json")
HANDOFF = read(HERE / "wave24_handoff.json")


def test_handoff_matches_grades():
    assert summarize(ROWS, GATE) == RESULTS
    validate_handoff(HANDOFF, RESULTS, GATE)


@pytest.mark.parametrize("key", sorted(handoff(RESULTS, GATE)))
def test_each_handoff_field_mutates(key):
    altered = copy.deepcopy(HANDOFF)
    value = altered[key]
    altered[key] = value+1 if isinstance(value, int) else f"{value} (changed)"
    with pytest.raises(ValueError, match=key):
        validate_handoff(altered, RESULTS, GATE)


def test_stage_reports_follow_grade_rules():
    for item in ROWS["phases"]:
        assert phase([m["grades"] for m in item["marks"]], item["coverage_grade"]) == item["phase_verdict"]
    assert len(GATE["nominal_slots"]) == 7
    assert GATE["catalog_expansion"]["cap_this_pilot"] == 0
    assert RESULTS["counts"].get("PASS", 0) == 0
    assert RESULTS["counts"]["named_phase_records"] == 15
    assert RESULTS["counts"]["reconstructed_phases"] == 14
    assert RESULTS["counts"]["marked_primes"] == 1804
    assert RESULTS["counts"]["STRUCTURAL-OBSTRUCTION"] == 1801
    assert RESULTS["counts"]["REJECTED"] == 3
    assert RESULTS["rank_one_point_walls"] == []
    assert RESULTS["stage2"] == "STOPPED-BY-STAGE-1"
    assert not (HERE / "stage2_pfv.json").exists()


def test_restriction_and_wall_certificates_replay():
    for item in ROWS["phases"]:
        for entry in item["marks"]:
            recorded = entry["restriction"]
            form = {(i, j): x for i, j, x in recorded["integral_pairing"]}
            r, witness = restriction(form)
            assert (r, witness) == (recorded["gram_rank"], recorded["minor"])
            if mark(entry["grades"]) == "STRUCTURAL-OBSTRUCTION":
                assert r >= 2 and entry["split_components"] == 1
            wall = entry["orientifold_contraction"]["wall"]
            if wall:
                rebuilt = contraction(form, entry["ray"], {i: Fraction(x) for i, x in wall["H_representative"]})
                assert all(wall[k] == v for k, v in rebuilt.items())
                assert r == 1 and Fraction(wall["step_on_S"]) > 0


def test_dp0_and_pfv_reference_numbers():
    control = ROWS["controls"]
    assert control["compact_dp0"]["rank"] == 1
    assert control["compact_dp0"]["Mori_pairings"] == [2, 2, 1, 3, 0, 0]
    assert control["compact_dp0"]["D4_cube"] == 9
    assert control["projective_bundle_control"]["minor"]["determinant"] == -1
    assert control["first_rank_obstruction"]["minor"]["rank_two_minor"]["determinant"] == 4
    assert control["K1_D51"]["ambient_support_rank"] == 48
    assert control["K1_D51"]["D51_split_count"] == 2
    assert control["pfv"]["p"] == ["7/58", "15/58", "101/116", "151/58", "-13/116"]
    assert control["pfv"]["K_dot_p"] == "0"
    assert control["pfv"]["flux_charge"] == "56"
    assert control["pfv"]["N_det"] == 107648
    assert control["pfv"]["integral_symplectic_monodromy_generators"] == [True]*5
    assert control["pfv"]["two_term_abs_W0"] == pytest.approx(6.458976e-62, rel=1e-5, abs=0)
    assert control["aule_mass"]["literal_mobile"] == -1
    assert control["aule_mass"]["m32_GeV_from_SUSY_V"] == pytest.approx(7.887483e10, rel=1e-6)


def test_orientifold_ordinary_strata_and_signed_budgets():
    references = dict(zip(("D1", "D2", "D3", "D4", "M1", "M2", "M3"),
                          ("60", "30", "44", "110", "50", "50", "80")))
    for item in ROWS["phases"]:
        candidate, = item["orientifold"]["candidate_torus_classes"]
        assert candidate["complete_smooth_fixed_locus_match"]
        assert candidate["curvature_from_these_strata_quotient"] == references[item["slot"]]
    aule = next(item for item in ROWS["phases"] if item["slot"] == "M1")
    locus, = aule["orientifold"]["candidate_torus_classes"]
    assert locus["o3_reference_comparison"] == {"missing": [], "extra": []}


def test_clean_json_and_text():
    forbidden = bytes([111, 114, 120])
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        data = path.read_bytes()
        assert not any((x < 32 and x not in {9, 10}) or x == 127 for x in data), path
        assert forbidden not in data.lower(), path
        if path.suffix == ".json":
            import json
            json.dumps(json.loads(data), allow_nan=False)
    assert "## Honest Open Limits" in (HERE / "report.md").read_text()
    with (HERE / "decisions.tsv").open() as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    assert len({r["id"] for r in rows}) == len(rows)
    assert len({r["choice"] for r in rows}) == len(rows)
    probe = subprocess.run(["git", "rev-parse", "--is-inside-work-tree"], cwd=HERE,
                           capture_output=True, check=False)
    if probe.returncode == 0:
        messages = subprocess.check_output(["git", "log", GATE["base"] + "..HEAD", "--format=%B"],
                                           cwd=HERE).lower()
        assert forbidden not in messages


def test_figure_hygiene():
    directory = HERE / "figures"
    for pdf in directory.glob("*.pdf"):
        output = subprocess.check_output(["/opt/homebrew/bin/pdffonts", pdf], text=True)
        fonts = {line.split()[0].split("+")[-1] for line in output.splitlines()[2:]}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
        png = pdf.with_suffix(".png").read_bytes()
        offset = png.index(b"pHYs")
        assert struct.unpack(">IIB", png[offset+4:offset+13]) == (11811, 11811, 1)
    assert (directory / "prime-inventory.pdf").exists()


def test_lean_record():
    data = read(HERE / "lean_status.json")
    assert "4.36.0" in data["version"]
    assert data["warnings"] == data["sorry"] == 0
    assert len(data["mutations_rejected"]) >= 3
    source = (HERE / "Certify.lean").read_text()
    assert "sorry" not in source and "native_decide" not in source
