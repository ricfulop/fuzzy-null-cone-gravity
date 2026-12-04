import csv
import json
from copy import deepcopy
from pathlib import Path
import re
import subprocess

import pytest

from fan import ROW33, fan
from graph import build_graph_member
from lean_check import lean_check
from reproduce import build_handoff, build_scientific, read, smooth_certificate
from tuning import tuned_member
from witness import geometric_certificate

HERE = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FORBIDDEN = "".join(map(chr,(111,114,120)))


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"),key=lambda p:len(p.parts),reverse=True):
        path.rmdir()


@pytest.fixture(scope="session")
def science():
    result = build_scientific()
    assert result == read("science.json")
    return result


def test_member_and_exact_lattice(science):
    h = science["row33"]
    assert h["row"] == [1,3,7,3]
    assert (h["chi"],h["G_squared"],h["N_D3"],h["x_square"]) == (864,"6","33","192")
    assert h["smith"] == [1]*5+[3]*3+[48,144]
    assert h["x_order"] == 4 and h["agrees_with_printed_flux"]
    assert h["six_family"] == {"order":1,"N_D3":"24"}
    assert science["ring_certificate"] == {
        "rank_upper_bound_from_geometric_relations":10,
        "rank_lower_bound_from_pairing":10,
        "published_flux_equals_solved_in_chow":True,
    }


def test_integral_surface(science):
    assert tuned_member() == read("witness_member.json")
    s = science["point_fibre"]
    assert s["point"] == [0,0,1,-1] and s["surface"] == "P1 x P1"
    assert (s["G"],s["c2"],s["x"],s["four_x_pairing"],s["marked_functional_mod4"]) == (
        "1/4","-1","-1/4",-1,3)
    records = read("rational_surfaces.json")["point_fibre"]
    assert len(records) == 8
    assert all(c["contained"] and c["linear"] and c["smooth"] and c["dimension"] == 2 for c in records)


def test_mutation_of_required_vanishing():
    data = tuned_member()
    data["coefficients"]["6"].append([0,0,4,0,1])
    with pytest.raises(AssertionError):
        geometric_certificate(data)


@pytest.mark.parametrize("name",("smoothness.json","witness_smoothness.json"))
def test_second_prime_chart_cover(name):
    cert = read(name)
    _,all_cones = fan(ROW33,True)
    retained = {c for c in all_cones if {"z","v"}.isdisjoint(c)}
    assert cert["prime"] == 32009 and smooth_certificate(cert,44)
    certified = set()
    for record in cert["charts"]:
        cone = tuple(record["cone"])
        assert cone in retained and cone not in certified
        assert all(any(set(cone)-set(good) == {v} for good in certified) for v in record["boundary"])
        certified.add(cone)
    assert certified == retained
    assert all(any(set(c)-{"v","z"} <= set(good) for good in retained) for c in all_cones)


def test_split_and_controls(science):
    cert = read("split_certificate.json")
    assert cert["saturation_exponent"] == 1 and cert["residual_dimension_cone"] == 2
    assert all(all(v) for k,v in cert.items() if k.endswith("_cover"))
    c = science["controls"]
    assert [c[f"split_{letter}_{part}"]["x"] for letter in ("x","y")
            for part in ("line","residual","total")] == ["3","60","63","4","80","84"]
    assert c["graph_t_1"]["x"] == "-3"
    assert all(x["dimension"] == 2 and x["contained"] and x["smooth"]
               for x in read("rational_surfaces.json")["t_y_graph"])


def test_row43_optional(science):
    assert smooth_certificate(read("row43_smoothness.json"),39)
    assert len(read("rational_surfaces.json")["row43_point_fibre"]) == 4
    s = science["row43"]
    assert (s["a"],s["N_D3"],s["U_square"],s["x_prime_pairing"],s["marked_functional_mod4"]) == (
        3,"2","82/9","-1/4",3)


def test_bisection_graph(science):
    assert build_graph_member() == read("graph_member.json")
    assert smooth_certificate(read("graph_smoothness.json"),44)
    charts = read("graph_surfaces.json")
    assert set(charts) == {"first","second"}
    assert all(len(records) == 12 and all(r["smooth"] for r in records) for records in charts.values())
    assert [science["controls"][f"graph_x_{i}"]["x"] for i in (1,2)] == ["10","1"]


def validate_handoff(candidate, expected):
    assert (json.dumps(candidate,sort_keys=True,allow_nan=False) ==
            json.dumps(expected,sort_keys=True,allow_nan=False))


def leaf_paths(obj):
    if isinstance(obj,(list,dict)) and obj:
        entries = obj.items() if isinstance(obj,dict) else enumerate(obj)
        for key,value in entries:
            for path in leaf_paths(value):
                yield (key,*path)
    else:
        yield ()


def test_handoff_and_all_serialized_leaf_mutations(science):
    expected = build_handoff(science,*(read(f) for f in (
        "smoothness.json","witness_smoothness.json","row43_smoothness.json",
        "split_certificate.json","rational_surfaces.json","graph_smoothness.json","graph_surfaces.json")), lean_check())
    candidate = read("handoff.json")
    validate_handoff(candidate, expected)
    for path in leaf_paths(candidate):
        mutant = deepcopy(candidate)
        cursor = mutant
        for key in path[:-1]:
            cursor = cursor[key]
        cursor[path[-1]] = "mutated serialized value"
        with pytest.raises(AssertionError):
            validate_handoff(mutant, expected)
    type_mutant = deepcopy(candidate)
    type_mutant["row33"]["x_order"] = float(candidate["row33"]["x_order"])
    with pytest.raises(AssertionError):
        validate_handoff(type_mutant, expected)


def reject_json_constant(name):
    raise AssertionError(f"Invalid JSON number: {name}")


def check_json_keys(entries):
    result = dict(entries)
    assert len(result) == len(entries)
    return result


def test_hygiene():
    for path in HERE.rglob("*"):
        assert FORBIDDEN not in path.name.lower()
        if path.is_file() and path.suffix != ".pyc":
            content = path.read_text()
            assert FORBIDDEN not in content.lower()
            if path.suffix == ".json":
                json.loads(content,parse_constant=reject_json_constant,object_pairs_hook=check_json_keys)
    with (HERE/"decisions.tsv").open() as file:
        rows = list(csv.DictReader(file,delimiter="\t"))
    assert len({r["id"] for r in rows}) == len(rows)
    assert len({r["decision"] for r in rows}) == len(rows)
    assert all(all(r.values()) for r in rows)
    report = (HERE/"report.md").read_text()
    assert re.findall(r"^## (.+)$",report,re.M)[-1] == "Honest Open Limits"
    assert re.findall(r"^### F\d+ · (\w+)$",report,re.M) == [
        "VERIFIED_PASS","CRITICAL","VERIFIED_PASS","VERIFIED_PASS","CRITICAL","MAJOR","OPEN"]
    assert not any(path.suffix.lower() in {".png",".pdf",".svg"} for path in HERE.iterdir())
    assert subprocess.run(["git","merge-base","--is-ancestor","c3c4dca","HEAD"],cwd=HERE).returncode == 1
    assert subprocess.run(["git","merge-base","--is-ancestor",BASE,"HEAD"],cwd=HERE).returncode == 0
    msgs = subprocess.check_output(["git","log",f"{BASE}..HEAD","--format=%B"],cwd=HERE,text=True)
    assert FORBIDDEN not in msgs.lower()
