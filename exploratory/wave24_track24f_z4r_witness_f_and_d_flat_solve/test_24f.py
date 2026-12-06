"""Check frozen evidence, controls, exhaustive handoff mutations and hygiene."""
from copy import deepcopy
import csv
import json
from pathlib import Path
import subprocess

import pytest

from algebra import generic_subset, load_terms
from controls import run
from model import Model, read
from reproduce import make_handoff
from solver import abelian_and_orbit, ward_check
from verdict import OBSTRUCTED, OPEN, WITNESS, variant


ROOT = Path(__file__).resolve().parent
HANDOFF = read("wave24_handoff.json")


def paths(value, parent=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield (*parent,key)
            yield from paths(child, (*parent,key))
    if isinstance(value, list):
        for i, child in enumerate(value):
            yield (*parent,i)
            yield from paths(child, (*parent,i))


ALL_PATHS = list(paths(HANDOFF))


def assert_handoff(actual):
    assert actual == make_handoff(read("results.json"))


def test_handoff_replayed():
    assert_handoff(HANDOFF)


@pytest.mark.parametrize("path",ALL_PATHS,ids=[".".join(map(str,p)) for p in ALL_PATHS])
def test_handoff_field_mutation(path):
    bad = deepcopy(HANDOFF)
    pointer = bad
    for key in path[:-1]:
        pointer = pointer[key]
    pointer[path[-1]] = {"changed": 1}
    with pytest.raises(AssertionError):
        assert_handoff(bad)


def test_grade_flip():
    draw = {k:"PASS" for k in ("interval","support","D","hypercharge","doublets","triplets")}
    witness = {"draws":[draw.copy() for _ in range(3)],"exact_elimination":"OPEN","genericity":"OPEN"}
    assert variant(witness) == WITNESS
    witness["draws"][1]["interval"] = "OPEN"
    assert variant(witness) == OPEN
    negative = {"draws":[],"exact_elimination":"PASS","genericity":"PASS"}
    assert variant(negative) == OBSTRUCTED
    negative["genericity"] = "OPEN"
    assert variant(negative) == OPEN


def test_replay_and_counts():
    m = Model()
    polys = load_terms(m)
    ward_check(m,polys)
    counts = abelian_and_orbit(m)
    r = read("results.json")
    assert counts == r["counts"]
    assert [counts[k] for k in ("r0","r2","orbit","ward_reductions","f_equations",
                               "v1_dimension","v2_dimension","u1_rank")] == [28,18,13,2,16,15,21,8]
    assert r["controls"]["replay"]["D_exact_zero"]
    assert not r["controls"]["replay"]["generic_F_flat"]
    assert [r["controls"][x] for x in ("positive","negative","residual_trap_rejected")] == [
        WITNESS,OBSTRUCTED,True]
    assert run()["negative_basis"] == ["1"]


def test_terms_and_genericity():
    from freeze_terms import tsv_text

    m = Model()
    t = read("inputs/truncation.json")
    results = read("results.json")
    rows = [(tuple(c),d) for c,d in t["rows"]]
    assert (ROOT/"superpotential_terms.tsv").read_text() == tsv_text(m,rows)
    assert len(rows) == results["term_count"]
    assert len({c for c,_ in rows}) == results["source_count"] == 22
    for name, nmoduli in (("V1",0),("V2",6)):
        incidence = generic_subset(m,load_terms(m),nmoduli)
        assert incidence == results["variants"][name]["incidence"]
        if results["verdict"]["variants"][name] == OBSTRUCTED:
            assert incidence["deficit"] > 0
            assert results["variants"][name]["exact_unit_bases"] >= 1
        assert results["variants"][name]["starts"] == 39


def test_hygiene():
    banned = (chr(111)+chr(114)+chr(120)).encode()
    for file in ROOT.rglob("*"):
        if file.is_dir() or file.suffix in (".png",".pdf",".pyc") or ".mpl-cache" in file.parts:
            continue
        payload = file.read_bytes()
        assert banned not in payload.lower(), file
        assert not any((b<32 and b not in (9,10)) or b==127 for b in payload), file
        if file.suffix == ".json":
            def invalid(x):
                raise ValueError(x)
            json.loads(payload,parse_constant=invalid)
    with (ROOT/"decisions.tsv").open() as f:
        rows = [tuple(row) for row in csv.reader(f,delimiter="\t")]
    assert len(rows)==len(set(rows)) == len({row[0] for row in rows})
    assert (ROOT/"report.md").read_text().count("## Honest Open Limits")==1
    assert (ROOT/"report.md").read_text().rfind("## ") == (
        ROOT/"report.md").read_text().index("## Honest Open Limits")
    status = read("solutions/lean_status.json")
    assert status["warning_count"] == status["sorry_count"] == 0
    assert len(status["theorems"]) == 60 and len(status["mutations"]) == 3
    fonts = subprocess.check_output(["/opt/homebrew/bin/pdffonts",
                                     str(ROOT/"figures/constraint_counts.pdf")], text=True)
    actual = {line.split()[0].split("+")[-1] for line in fonts.splitlines()[2:] if line.strip()}
    assert actual and actual <= {"ArialMT","Arial-BoldMT"}
    from PIL import Image
    with Image.open(ROOT/"figures/constraint_counts.png") as image:
        assert abs(image.info["dpi"][0]-300)<0.1


def test_archived_residuals_with_scalar_evaluation():
    from math import prod

    from algebra import coefficient_draw
    from solver import chart, system

    model = Model()
    polys = load_terms(model)
    _, quotient, reference = chart(model)
    operator_count = len(read("inputs/truncation.json")["rows"])
    for variant_name, num_moduli in (("V1", 0), ("V2", 6)):
        for draw_record in read(f"solutions/{variant_name}_search.json"):
            draw = coefficient_draw(draw_record["seed"], operator_count, num_moduli)
            rows, _ = system(model, polys, draw, num_moduli, quotient, reference, laurent=True)
            for candidate in draw_record["trials"]:
                point = [complex(*z) for z in candidate["z"]]
                f = [sum(complex(*c) * prod(z**k for z,k in zip(point,p))
                         for p,c in row.items()) for row in rows]
                residual = max(max(abs(v.real),abs(v.imag)) for v in f)
                assert residual == pytest.approx(candidate["residual"], rel=2e-8, abs=1e-9)


def test_v1_unit_ideal_replay():
    from algebra import coefficient_draw, eliminate

    model = Model()
    polys = load_terms(model)
    evidence = read("solutions/V1_elimination.json")
    noperators = len(read("inputs/truncation.json")["rows"])
    assert len(evidence["rational_draws"]) == 3
    for saved in evidence["rational_draws"]:
        sample = coefficient_draw(saved["seed"], noperators, 0, imaginary=False)
        fresh = eliminate(polys, saved["support_rows"], sample, 0)
        assert fresh == {key: value for key,value in saved.items() if key != "seed"}
        assert fresh["basis"] == ["1"]
