"""Check independent replay, exact arithmetic, and the handoff contract."""
from copy import deepcopy
import csv
from fractions import Fraction as Q
import json
from math import log
from pathlib import Path
import re
import subprocess

from PIL import Image
import pytest

from reproduce import assess, gauge_screen, read, serial, validate_handoff, vacuum_evidence
from selection import screen

HERE = Path(__file__).resolve().parent
RESULTS = read("results.json")
EQUIVARIANT = read("equivariant_data.json")
THRESHOLDS = read("thresholds.json")
HANDOFF = read("wave24_handoff.json")


def test_full_replay():
    eq, ts, data = gauge_screen()
    assert EQUIVARIANT == serial(eq)
    assert THRESHOLDS == serial(ts)
    for key,value in serial(data).items():
        assert RESULTS[key] == value
    assert RESULTS["evidence"] == vacuum_evidence(eq,ts)
    design = read("design_gate.json")
    rg = design["matching"] | {"string_prefactor":design["control"]["M_str_over_g_str_GeV"]}
    assert RESULTS["D5"] == serial(screen(eq["Spin10"],read("vacuum_inputs.json"),rg))
    assert RESULTS["verdicts"] == assess(ts,RESULTS["D5"],RESULTS["evidence"])


def test_fixed_actions_and_phases():
    assert len(EQUIVARIANT["schoen"]["fixed"]) == 8
    for entry in EQUIVARIANT["schoen"]["fixed"]:
        assert len(entry["B1"]) == len(entry["B2"]) == 3
        assert entry["compatible_pairs"] == 0
        if entry["element"][0]:
            assert {row[0] for row in entry["B1"]} == {row[0] for row in entry["B2"]} == {"zero"}
        else:
            assert {row[0] for row in entry["B1"]+entry["B2"]} == {"finite"}
    g = EQUIVARIANT["Spin10"]
    assert list(map(Q,g["broken_T"])) == [8,6,5]
    assert g["unbroken_roots"] == 8
    assert g["classes"]["XY"]["characters"] == [[1,0],[2,0]]
    assert g["classes"]["XpYp"]["characters"] == [[1,2],[2,1]]
    assert g["classes"]["U3"]["characters"] == [[1,1],[2,2]]
    assert g["classes"]["WR"]["characters"] == [[0,1],[0,2]]
    assert [g["spinor"][x]["character"] for x in ("Q","u","d","L","e","N")] == [
        [2,2],[1,2],[1,0],[0,0],[0,2],[0,1]]


def test_exact_c_and_separator():
    powers = ["2/3","2/3","1/3","1","2/3","2/3","1"]
    assert [row["adjoint_KK_Dolbeault_torsion_c"]["XY"]
            for row in THRESHOLDS["scalar"].values()] == powers
    for row in THRESHOLDS["scalar"].values():
        assert len(set(row["adjoint_KK_Dolbeault_torsion_c"].values())) == 1
        assert all(v is None for v in row["full_string_effective_c"].values())
    assert Q(RESULTS["legacy_22B_exact_lower"]) == Q(107431,18000)
    assert Q(RESULTS["legacy_22B_no_split"]["margin"]) == Q(9333,500)
    assert all(Q(RESULTS[k]["margin"]) > 0 for k in
               ("legacy_uniform_cert","sample_box_uniform_cert","adjoint_growth_only_cert"))
    assert list(map(Q,THRESHOLDS["adjoint_KK_common_column"])) == [-6,3]


def test_running_and_positive_negative_controls():
    expected = [(-7.289,2.011),(-7.916,1.964),(-8.542,1.916)]
    for point,target in zip(RESULTS["central"],expected):
        assert point["relative"] == pytest.approx(target,abs=0.002)
    assert RESULTS["legacy_min"]["BHOP"]["objective"] == pytest.approx(3.171,abs=0.002)
    assert RESULTS["sample_min"]["BHOP"]["objective"] < RESULTS["legacy_min"]["BHOP"]["objective"]
    assert RESULTS["legacy_min"]["22B"]["objective"] > float(Q(107431,18000))
    assert RESULTS["uniform_grid_lp_matches"] == 0
    assert THRESHOLDS["flat_shift_supply"]["0.7"]["1"]["2"] == pytest.approx(2.0724,abs=0.0001)
    checks = THRESHOLDS["literature_controls"]
    assert abs(checks["DKL_modular_pair_difference"]) < 1e-13
    assert abs(checks["DKL_asymptotic_error_at_10"]) < 1e-13
    assert checks["Ross_R_doubling_with_lifted_mode"] == log(2)
    assert 0 < checks["Ross_exact"]-checks["Ross_one_unit_pair_product"] < checks["Ross_product_tail_bound"]


def test_d5():
    d5 = RESULTS["D5"]
    assert d5["harmonic_triplets"] == [0,0]
    assert d5["left_independent"] == 24
    assert d5["right_independent"] == 27
    assert d5["triplet_internal_chars"] == {"T":[1,1],"Tbar":[2,2]}
    assert all(row["e_pi"] == pytest.approx(row["X24C_reference"], rel=0.03)
               for row in d5["benchmarks"])


def test_actual_grade_flip():
    amended = deepcopy(THRESHOLDS)
    for row in amended["scalar"].values():
        row["physical_exclusion_certificate"] = {"scope":"physical","margin":"1"}
    verdict = assess(amended,None,RESULTS["evidence"])
    assert verdict["M02"] == "M02-FAIL (scoped)"
    assert RESULTS["verdicts"]["M02"] == "M02-CONDITIONAL"
    assert verdict["tier_A"] == "FAIL"


def positions(value,path=()):
    if path:
        yield path
    if isinstance(value,dict):
        for key,entry in value.items():
            yield from positions(entry,(*path,key))
    if isinstance(value,list):
        for key,entry in enumerate(value):
            yield from positions(entry,(*path,key))


HANDOFF_PATHS = list(positions(HANDOFF))


def test_handoff():
    validate_handoff(HANDOFF,EQUIVARIANT,THRESHOLDS,RESULTS)


@pytest.mark.parametrize("path",HANDOFF_PATHS,ids=lambda path:"/".join(map(str,path)))
def test_each_handoff_value_rejects_mutation(path):
    mutated = deepcopy(HANDOFF)
    p = mutated
    for step in path[:-1]:
        p = p[step]
    p[path[-1]] = {"deliberate_mutation":True}
    with pytest.raises(ValueError,match="Handoff differs"):
        validate_handoff(mutated,EQUIVARIANT,THRESHOLDS,RESULTS)


def strict_constant(text):
    raise ValueError(text)


def test_text_and_files():
    forbidden = bytes((111,114,112))
    for file in HERE.rglob("*"):
        if file.is_file() and file.suffix != ".pyc":
            assert forbidden not in file.relative_to(HERE).as_posix().encode().lower()
            assert forbidden not in file.read_bytes().lower()
            if file.suffix == ".json":
                json.loads(file.read_text(),parse_constant=strict_constant)
    commit = subprocess.run(["git","log","-1","--format=%B"],cwd=HERE,check=True,capture_output=True)
    assert forbidden not in commit.stdout.lower()
    reference = subprocess.run(["git","show","2b6128e:exploratory/wave24_track24d_bhop_threshold_log_coefficients/design_gate.json"],
                               cwd=HERE,check=True,capture_output=True)
    assert reference.stdout == (HERE/"design_gate.json").read_bytes()
    report = (HERE/"report.md").read_bytes()
    assert all(byte >= 32 or byte in (9,10) for byte in report)
    assert b"\x7f" not in report and b"## Honest Open Limits" in report
    with (HERE/"decisions.tsv").open() as file:
        decisions = list(csv.DictReader(file,delimiter="\t"))
    assert len(decisions) == len({row["id"] for row in decisions})
    assert len(decisions) == len({row["choice"] for row in decisions})
    source = (HERE/"Certificates.lean").read_text()
    assert source.startswith("import Init\n")
    assert not re.search(r"\b(sorry|native_decide)\b",source)
    lean = read("lean_results.json")
    assert lean["theorems"] >= 13 and lean["warnings"] == lean["sorry"] == 0
    assert set(lean["axioms"]) <= {"propext","Classical.choice","Quot.sound"}
    assert len(lean["mutations"]) >= 3
    images = list((HERE/"figures").glob("*.png"))
    assert len(images) == 1
    for image in images:
        with Image.open(image) as pic:
            assert pic.info["dpi"] == pytest.approx((300,300),abs=0.02)
        p = subprocess.run(["/opt/homebrew/bin/pdffonts",image.with_suffix(".pdf")],
                           check=True,text=True,capture_output=True)
        used = {line.split()[0].split("+")[-1] for line in p.stdout.splitlines()[2:] if line.strip()}
        assert used and used <= {"ArialMT","Arial-BoldMT"}
