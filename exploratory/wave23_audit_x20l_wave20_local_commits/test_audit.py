"""Verify the evidence bundle and reject one mutation per handoff leaf."""
import csv
import json
from pathlib import Path
import re
from subprocess import check_output, run

import pytest

from archive_replay import ENV, HERE, LEAN, changed, leaves, mutate
from closure import classify_polygon
from flux import P3, base_flux
from reproduce import dump, handoff, independent

EXPECTED_BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def read_json(path):
    def reject_nonfinite(value):
        raise ValueError(f"Nonfinite JSON value: {value}")

    def strict_object(pairs):
        result = dict(pairs)
        assert len(result) == len(pairs), "Duplicate JSON key"
        return result

    return json.loads(path.read_text(), parse_constant=reject_nonfinite, object_pairs_hook=strict_object)


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for folder in HERE.rglob("__pycache__"):
        folder.rmdir()


@pytest.fixture(scope="session")
def recomputed():
    return independent()


@pytest.fixture(scope="session")
def expected_handoff(recomputed):
    archived = read_json(HERE / "archive_results.json")
    return json.loads(dump(handoff(recomputed, archived)))


def validate_handoff(received, expected):
    assert dump(received) == dump(expected)


SOURCE_HANDOFF = read_json(HERE / "handoff.json")
LEAF_CASES = list(leaves(SOURCE_HANDOFF))


def test_replay_bundle(recomputed, expected_handoff):
    assert (HERE / "independent.json").read_text() == dump(recomputed)
    validate_handoff(SOURCE_HANDOFF, expected_handoff)


@pytest.mark.parametrize("path,value",LEAF_CASES,ids=[".".join(map(str,p)) for p,_ in LEAF_CASES])
def test_each_handoff_leaf_detects_change(path,value,expected_handoff):
    with pytest.raises(AssertionError):
        validate_handoff(mutate(SOURCE_HANDOFF, path, changed(value)),expected_handoff)


def test_handoff_schema_detects_changes(expected_handoff):
    for altered in [dict(SOURCE_HANDOFF, unexpected=True), {k:v for k,v in SOURCE_HANDOFF.items() if k!="audit"}]:
        with pytest.raises(AssertionError):
            validate_handoff(altered,expected_handoff)


def test_deletion_physics(recomputed):
    data = json.loads(dump(recomputed))
    deletions = data["deletions"]
    assert deletions["orbits"] == [4,4,8]
    assert deletions["stack_shifts"] == {"axial":"-1/2","diagonal":0,"triangle":"-2/3"}
    assert deletions["summary"] == {
        "1":{"rows":64,"inherited_equality":{"8":8},"polygon_counts":{"F5":64}},
        "2":{"rows":96,"inherited_equality":{"1,8":8,"3,8":8,"8,10":8,"3,10":8},
             "polygon_counts":{"F7":32,"F9":64}},
    }
    assert deletions["Y31_faces"]["3,10"]["d1_volume_at_minimum"] == [1]
    assert deletions["Y31_faces"]["1,8"]["d1_volume_at_minimum"] is None
    assert classify_polygon((3,10)) == data["deletions"]["Y31_faces"]["3,10"]["polygon"] == "F9"
    assert classify_polygon((3,8)) == "F7"
    assert data["charges"]["height_C04"] == [["5/6","1/3"],["1/3","4/3"]]
    assert data["charges"]["height_rem310"] == [["5/6","1/6"],["1/6","5/6"]]
    assert data["charges"]["rem310_support_at_stack_pairs"]["e1_f0"] == [1,5,6]
    assert data["charges"]["rem310_operators"]["UDD"] == 1
    assert data["charges"]["rem310_operators"]["QQQL"] == 0
    c04 = data["C04_operators"]
    assert c04["discrete_continuous"]["strict"] == 0
    assert c04["discrete_continuous"]["tuples"] == 13824
    assert sum(v["tuples"] for v in c04["FN"].values()) == 1728
    assert c04["FN"]["minus"]["LQD_free"] == 4
    assert all(v["UDD_free"]==0 for v in c04["FN"].values())


def test_flux_physics(recomputed):
    data = json.loads(dump(recomputed))
    assert data["point_fibre"]["c2_dot_S"] == 0
    assert data["point_fibre"]["S_self"] == 4
    assert len(data["p_jacobian"]["p_strata_checked_over_Q"]) == 23
    assert data["p_jacobian"]["relative_charts"] == 13
    assert data["rem310_anomalies"]["unit_indices"]["dB"] == 0
    assert data["rem310_anomalies"]["F_sigma_perp_indices_per_beta"]["dB"] == 4
    assert data["rem310_anomalies"]["F_sigma_perp_indices_per_beta"]["H"] == -4
    for name,row in data["bases"].items():
        p3 = name == "P3"
        assert (row["pairing"],row["tadpole_F0"]) == (("-3/16","1399/32") if p3 else ("-2/5","132/5"))
        assert row["dimensions_Y_anomaly_massless_P"] == ([2,1,1] if p3 else [7,6,1])
        assert (row["K3"],row["h0_K"],row["euler"],row["gram_rank"]) == (
            (64,35,1056,8) if p3 else (30,18,648,43))
        assert row["K_BPF"] and row["point_identity"] and row["G_unit_dot_S"]==-4
        assert row["nonintegral_quadratic_products_F0"] == row["c2_odd_products"] == []


def test_localization_parameter_independence(recomputed):
    alt = base_flux(P3,uv=(20011,50021),parameter=(23,109,701))
    assert recomputed["bases"]["P3"] == alt | {"jet_minor":recomputed["bases"]["P3"]["jet_minor"]}


def check_axioms(output,count):
    lines = output.splitlines()
    assert len(lines) == count
    for line in lines:
        if "does not depend on any axioms" not in line:
            assert "depends on axioms:" in line
            assert set(line.split("[")[1].rstrip("]").split(", ")) <= ALLOWED_AXIOMS


def test_lean(tmp_path):
    path = HERE / "Arithmetic.lean"
    src = path.read_text()
    assert not any(token in src for token in ("sorry","admit","native_decide","ofReduceBool","import "))
    result = run([str(LEAN),str(path)],env=ENV,capture_output=True,text=True,check=True)
    assert not result.stderr
    check_axioms(result.stdout,9)
    for old,new in [("oneCut.length = 64","oneCut.length = 65"),
                    ("twoCut.length = 96","twoCut.length = 95"),
                    ("30 * z ≠ -12","30 * z ≠ 0"),
                    ("64 * z ≠ -12","64 * z ≠ 0")]:
        assert src.count(old)==1
        mutation = tmp_path / "Mutant.lean"
        mutation.write_text(src.replace(old,new))
        changed_result = run([str(LEAN),str(mutation)],env=ENV,capture_output=True,text=True)
        assert changed_result.returncode != 0 and "error:" in changed_result.stdout


def test_subject_replay_and_hygiene():
    subjects = read_json(HERE / "archive_results.json")
    for sha, passed, theorems, axiom_lines, handoff_escape in [
        ("09d4eb3",6,18,10,4), ("a82e93e",4,10,10,6),
    ]:
        row = subjects[sha]
        assert row["pytest_passed"] == passed
        assert row["pytest_failed"] == row["pytest_skipped"] == row["pytest_warnings"] == 0
        assert row["lean_theorems"] == theorems and row["lean_live_mutations"] == 6
        assert row["lean_warnings"] == row["lean_sorry"] == row["publisher_pdfs"] == 0
        check_axioms("\n".join(row["lean_axiom_lines"]),axiom_lines)
        assert len(row["handoff_coverage"]["escaped"]) == handoff_escape
    assert run(["git","merge-base","--is-ancestor",EXPECTED_BASE,"HEAD"],cwd=HERE).returncode==0
    for ref in ("c3c4dca","a0a5f68","417c8be"):
        assert run(["git","merge-base","--is-ancestor",ref,"HEAD"],cwd=HERE).returncode==1
    banned = bytes([111,114,120])
    for path in HERE.iterdir():
        assert path.is_file() or path.name=="__pycache__"
        if not path.is_file():
            continue
        payload = path.read_bytes()
        assert not payload.startswith(b"%PDF")
        assert banned not in path.name.encode().lower() and banned not in payload.lower()
        assert all(c>=32 and c!=127 or c in (9,10) for c in payload)
        if path.suffix==".json":
            read_json(path)
    assert banned not in check_output(["git","log","-1","--format=%B"],cwd=HERE).lower()
    for name in ("decisions.tsv","findings.tsv"):
        sheet = list(csv.reader((HERE / name).read_text().splitlines(), delimiter="\t"))
        assert len(sheet)==len(set(map(tuple,sheet)))==len(set(r[0] for r in sheet))
        assert all(len(r)==len(sheet[0]) for r in sheet)
    report = (HERE / "report.md").read_text()
    assert report.splitlines()[-7] == "## Honest Open Limits" or re.search(
        r"^## Honest Open Limits\n[^#]*\Z",report,re.M)
