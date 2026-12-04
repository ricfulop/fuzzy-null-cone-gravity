"""Independent checks of the exact evidence and the shipped artifact contract."""

import csv
import json
import os
from pathlib import Path
import subprocess

import pytest
import sympy as s

from flux import IAChow, ia_ambient_constraints, product_flux
from geometry import canonical_singlets, canonical_s6_transversality
from product_scan import candidates, two_factor_candidates
from reproduce import charges, encode, handoff
from selection import accepts
from tops import classify, complementary_parent, parent_aliases

HERE = Path(__file__).resolve().parent
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FROZEN = "1679075"


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode():
    yield
    for cached in sorted(HERE.rglob("*.pyc")):
        cached.unlink()
    for cache in sorted(HERE.rglob("__pycache__"),key=lambda d:len(d.parts),reverse=True):
        cache.rmdir()


def reject_constant(value):
    raise ValueError(value)


def load(name):
    return json.loads((HERE/name).read_text(),parse_constant=reject_constant)


@pytest.fixture(scope="session")
def result():
    return load("evidence.json")


@pytest.fixture(scope="session")
def recomputed_charges():
    return charges()


def test_pre_registration_is_first():
    changed = subprocess.check_output(["git","diff","--name-only",BASE,FROZEN], cwd=HERE,text=True).splitlines()
    assert len(changed) == 1 and changed[0].endswith("/decisions.tsv")
    frozen = subprocess.check_output(["git","show",FROZEN+":"+changed[0]],cwd=HERE)
    assert (HERE/"decisions.tsv").read_bytes().startswith(frozen)
    for revision in ("c3c4dca","a0a5f68","417c8be"):
        assert subprocess.run(["git","merge-base","--is-ancestor",revision,"HEAD"],cwd=HERE).returncode == 1


def test_hygiene():
    token = bytes((111,114,120))
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix==".pyc":
            continue
        relative = str(path.relative_to(HERE)).encode()
        assert token not in relative.lower()
        assert token not in path.read_bytes().lower(),path
        if path.suffix==".json":
            load(path.name)
    for p in (*HERE.glob("*.md"),*HERE.glob("*.tsv")):
        assert not {b for b in p.read_bytes() if b < 32 and b not in (9,10) or b==127},p
    assert not list(HERE.rglob("*.pdf")) and not list(HERE.rglob("*.png"))
    log = subprocess.check_output(["git","log","--format=%B",BASE+"..HEAD"],cwd=HERE)
    assert token not in log.lower()
    report = (HERE/"report.md").read_text()
    assert report.rfind("## ")==report.rfind("## Honest Open Limits")
    assert all(f"Task {i}" in report for i in range(5))
    for label in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"):
        assert label in report
    with (HERE/"decisions.tsv").open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    assert len(rows)==len({row["id"] for row in rows})
    assert len(rows)==len({tuple(row.values()) for row in rows})
    for setting,value in {"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2","MKL_NUM_THREADS":"2",
                          "TORCH_NUM_THREADS":"4","ELAN_OFFLINE":"1","PYTHONDONTWRITEBYTECODE":"1"}.items():
        assert os.environ[setting]==value


def test_top_heights_and_lp(result):
    tops=classify()
    assert encode(tops)==result["tops"]
    assert len(tops)==5
    assert sum(len(t["embeddings"]) for t in tops.values())==17
    assert sum(bool(row["vertices"]) for top in tops.values() for row in top["embeddings"])==7
    assert tops["IA"]["height"] == ((2,0,0,-s.Rational(7,6)),(1,-1,1,s.Rational(1,3)),(4,-2,0,-s.Rational(2,3)))


def test_parent_aliases_and_complement(result):
    parents=parent_aliases()
    assert encode(parents)==result["parents"]
    assert parents["C04"]["model"]=="IA" and parents["C05"]["model"]=="IC"
    assert complementary_parent()["minimum_alpha1_over_alpha2"]==s.Rational(8,5)


def test_canonical_missing_singlet_and_split(result):
    record=canonical_singlets()
    assert encode(record)==result["canonical_C04"]["singlets"]
    assert "w2" not in record["S4"][0] and "w3" not in record["S4"][0]
    assert canonical_s6_transversality()["determinant"]==-3
    assert len(result["canonical_C04"]["splits"]["D3/e1"])==2
    assert len(result["canonical_C04"]["splits"]["T5/f2"])==2


def test_scan_reproduces_all_families_and_operator_rows(result,recomputed_charges):
    _,cases=recomputed_charges
    assert encode(cases)==result["selection"]
    assert cases["IA/1,0"]["assignments"]==900
    assert not cases["IA/1,0"]["survivors"]
    assert sum(row["assignments"] for row in cases.values())==2180
    assert sum(len(row["survivors"]) for row in cases.values())==10
    survivors = [p for row in cases.values() for p in row["survivors"]]
    assert all(not p["VEVs"] for p in survivors)
    for survivor in survivors:
        hu, hd = (survivor["assignment"][k][0] for k in ("Hu","Hd"))
        assert hu.rstrip("*")==hd.rstrip("*")


def test_mutating_forbidden_operator_fails_selection(recomputed_charges):
    _,cases=recomputed_charges
    survivor=cases["IA/0,-1/2"]["survivors"][0]
    original=survivor["operators"]
    def check(ops):
        assert accepts(ops,2)
    check(original)
    with pytest.raises(AssertionError):
        check({**original,"UDD":[-2,*original["UDD"][1:]]})


def test_mutating_a_height_input_invalidates_literature_crosscheck(monkeypatch):
    import tops
    actual=tops.stack_height
    def mutated(name):
        h=actual(name)
        return (*h[:2],h[2]+1) if name=="A" else h
    def validate():
        assert tops.heights("IA")[2][-1]==-s.Rational(2,3)
    validate()
    monkeypatch.setattr(tops,"stack_height",mutated)
    with pytest.raises(AssertionError):
        validate()


def test_p3_ambient_gcd_and_rank(result):
    out=ia_ambient_constraints(IAChow(3,2,0))
    assert encode(out)==result["P3_IxA"]["ambient_pairings"]
    assert out["matrix_rank"]==out["augmented_rank"]==10
    assert s.gcd_list(out["rows"]["Q"])==9


def test_product_separator_actually_annihilates_integral_image(result):
    marked=product_flux()
    assert encode(marked)==result["product_IxA"]["marked_example"]
    sep=marked["integral_separator"]
    assert sep["modulus"]==2 and sep["target_value"]%2
    left=s.Matrix([[sep["weights"].get(row,0) for row in marked["row_order"]]])
    assert all(v%2==0 for v in left*s.Matrix(marked["matrix"]))


def test_sweep_inputs_and_headline(result):
    rows=load("product_sweep.json")
    expected=[[list(cap),[list(part) for part in t]] for cap,seq in
              [((1,1,1),candidates()),((2,1),two_factor_candidates())] for t in seq]
    assert [[row["base_cap"],row["input"]] for row in rows]==expected
    assert len(rows)==result["product_IxA"]["sweep_rows"]==27
    assert not any(row["integer_image_contains_partial_target"] for row in rows)
    assert all(row["integral_separator"] for row in rows)


def test_every_serialized_handoff_field_is_covered(result):
    reference=handoff(result)
    actual=load("handoff.json")
    def check(value):
        assert value==reference
    check(actual)
    for key in actual:
        with pytest.raises(AssertionError):
            check({**actual,key:"mutated headline"})


def test_no_positive_flux_or_mssm_only_iiib_gauging(result):
    gs=result["compact_effectivity"]["gauging_necessity"]
    for key in ("IA/0,-1/2","IIIA/0,-1/2"):
        assert gs[key]["parent_MSSM_mixed_GS_test"]["solution"]==[0,0,0]
    for key in ("IIIB/0,-1/2","IIIB/-1/2,1/2"):
        exact=gs[key]["parent_MSSM_mixed_GS_test"]
        assert exact["rank"]==3 and exact["augmented_rank"]==4
        for row in exact["dual_separators"]:
            v=s.Matrix([[s.Rational(x) for x in row]])
            mat=s.Matrix([[s.Rational(x) for x in weights] for weights in exact["rows"]])
            b=s.Matrix([s.Rational(x) for x in exact["target"]])
            assert v*mat==s.zeros(1,3) and (v*b)[0]!=0


def test_independent_pushforward_agrees_with_relative_sr(result):
    from itertools import combinations_with_replacement
    from blowups import IAProducts
    h=s.Symbol("h")
    system=IAProducts((h,),(3,),4*h,3*h,3*h,2*h,0)
    D=system.D
    basis=combinations_with_replacement((h,D["u"],D["s0"],D["s1"],D["e1"],D["f1"],D["f2"]),2)
    q=system.cells()["Q"]
    expected=result["P3_IxA"]["ambient_pairings"]["rows"]["Q"]
    assert [system.integrate(q*a*b) for a,b in basis]==expected
