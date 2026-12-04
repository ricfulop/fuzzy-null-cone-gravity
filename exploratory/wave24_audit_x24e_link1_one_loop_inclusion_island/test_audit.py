from copy import deepcopy
import csv
import json
from pathlib import Path

import pytest

from verdict import assemble, verdict

ROOT = Path(__file__).parent


def read(name):
    def reject(s):
        raise ValueError(s)
    return json.loads((ROOT/name).read_text(), parse_constant=reject)


@pytest.fixture(scope="session", autouse=True)
def purge_bytecode():
    yield
    for folder in list(ROOT.rglob("__pycache__")):
        for file in folder.glob("*.pyc"):
            file.unlink()
        folder.rmdir()


def validate(doc):
    assert doc == assemble()


def test_handoff():
    validate(read("wave24_handoff.json"))


def fields(value, ancestors=()):
    if isinstance(value, dict):
        for k,v in value.items():
            yield from fields(v, ancestors+(k,))
    elif isinstance(value, list):
        for i,v in enumerate(value):
            yield from fields(v, ancestors+(i,))
    yield ancestors


@pytest.mark.parametrize("path",list(fields(read("wave24_handoff.json")))[:-1],
                         ids=lambda p:"/".join(map(str,p)))
def test_each_field_mutation(path):
    altered=read("wave24_handoff.json")
    parent=altered
    for key in path[:-1]:
        parent=parent[key]
    before=parent[path[-1]]
    parent[path[-1]] = False if before is None else None
    with pytest.raises(AssertionError):
        validate(altered)


def test_erratum_51_grade_flip():
    inputs = deepcopy(read("criteria.json")["criteria"])
    assert verdict(inputs)["track_verdict"]=="LINK1-CONDITIONAL"
    inputs["L1-e"]["grade"]="CERTIFIED"
    assert verdict(inputs)["c5_interface"]=="READY"
    for item in inputs.values():
        item["grade"]="CERTIFIED"
    assert verdict(inputs)["track_verdict"]=="LINK1-PASS"
    inputs["L1-g"]["grade"]="OPEN"
    assert verdict(inputs)["track_verdict"]=="LINK1-CONDITIONAL"
    inputs["L1-g"]["grade"]="OBSTRUCTED"
    assert verdict(inputs)["track_verdict"]=="LINK1-FAIL"


def test_expected_results():
    results = read("arithmetic.json")
    assert sum(p["random_count"] for p in results["boxes"]) >= 200
    assert sum(p["leaf_count"] for p in results["boxes"]) == 82234
    assert len(read("loops.json")) >= 20
    assert results["vertices"]==16
    assert all(results["frozen"][n][0]=="PASS" for n in
               ("PC1_T6","PC2_T6_box","PC3_string_tree_box","PC4_origin"))
    assert results["tolerance"]["64"][0]=="PASS" and results["tolerance"]["256"][0]=="UNDECIDED"
    assert results["adversarial"]["N8_Virasoro_Shapiro_tree"]["domain_and_matching_guard"][0]=="PASS"
    assert len(results["adversarial"])>=10
    assert [results["adversarial"][n]["frozen_logic"][0]
            for n in ("inner_equality","inner_above","outer_equality","outer_above")] == [
                "PASS","UNDECIDED","UNDECIDED","REJECT"]
    assert 7.1e-20 < max(results["dimensional_reach"]) < 7.3e-20
    assert read("lean_status.json")["theorems"]==8
    assert len(read("lean_status.json")["mutations"])==3


def test_hygiene():
    banned=bytes((111,114,120))
    for file in ROOT.iterdir():
        if file.name.startswith(".") or file.name=="__pycache__":
            continue
        assert file.is_file()
        data=file.read_bytes()
        assert banned not in data.lower() and banned not in file.name.lower().encode()
        assert all(c in (9,10) or (c>=32 and c!=127) for c in data)
        if file.suffix==".json":
            read(file.name)
    with (ROOT/"decisions.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    assert len({row["id"] for row in rows})==len(rows)
    assert len({(row["decision"],row["reason"]) for row in rows})==len(rows)
    report=(ROOT/"report.md").read_text()
    assert report.split("\n## ")[-1].startswith("Honest Open Limits")
    assert all(s in report for s in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"))
