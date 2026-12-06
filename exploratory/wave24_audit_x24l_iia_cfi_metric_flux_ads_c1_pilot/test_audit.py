from collections import Counter
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
import shutil

import pytest

from reproduce import FINDINGS, calculate
from verdict import GATE, grades, handoff, verdict

ROOT=Path(__file__).resolve().parent


def strict_json(path):
    def reject(value):
        raise ValueError(value)
    def unique(pairs):
        result=dict(pairs)
        if len(pairs)!=len(result):
            raise ValueError("duplicate JSON key")
        return result
    return json.loads(path.read_text(),parse_constant=reject,object_pairs_hook=unique)


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode():
    yield
    for directory in ROOT.rglob("__pycache__"):
        shutil.rmtree(directory)
    for file in ROOT.rglob("*.pyc"):
        file.unlink()


@pytest.fixture(scope="module")
def independent():
    return calculate()


def test_outputs_match_recomputation(independent):
    measured=strict_json(ROOT/"independent_results.json")
    assert measured==independent
    assert strict_json(ROOT/"wave24_handoff.json")==handoff(independent,FINDINGS)
    with (ROOT/"findings.tsv").open() as file:
        assert list(csv.reader(file,delimiter="\t"))[1:]==[list(row) for row in FINDINGS]
    assert Counter(row[1] for row in FINDINGS)=={
        "CRITICAL":3,"MAJOR":4,"MINOR":3,"VERIFIED_PASS":2,"OPEN":1}


def leaves(value, path=()):
    if isinstance(value,dict):
        for key,child in value.items():
            yield from leaves(child,path+(key,))
    elif isinstance(value,list):
        for i,child in enumerate(value):
            yield from leaves(child,path+(i,))
    else:
        yield path


def corrupt(value, path):
    parent=value
    for key in path[:-1]:
        parent=parent[key]
    parent[path[-1]]=None


def assert_handoff(actual, expected):
    assert actual==expected


def test_every_handoff_leaf_rejects_mutation(independent):
    expected=handoff(independent,FINDINGS)
    source=strict_json(ROOT/"wave24_handoff.json")
    assert_handoff(source,expected)
    paths=list(leaves(source))
    assert len(paths)==len(set(paths))
    for path in paths:
        mutated=deepcopy(source)
        corrupt(mutated,path)
        with pytest.raises(AssertionError):
            assert_handoff(mutated,expected)


def test_erratum_51_grade_flip(independent):
    frozen=grades(independent)
    actual=verdict(frozen)
    assert actual["primary"]=="AXION-UNLIFTED"
    assert actual["kill_recommendation"]=="RECOMMEND-SCOPED-KILL"
    assert verdict(dict(frozen,kk="OPEN"))["kill_recommendation"]=="DO-NOT-KILL"
    assert verdict(dict(frozen,axion="PASS"))["primary"]=="CONTROL-FAIL"
    assert verdict(dict(frozen,axion="PASS",kk="PASS"))["primary"]=="CONSISTENCY-FAIL"
    assert verdict(dict(frozen,axion="PASS",kk="PASS",d6="PASS"))["primary"]=="C1-CANDIDATE"
    assert verdict(dict(frozen,axion="OPEN",kk="OPEN",d6="OPEN"))["primary"]=="INCOMPLETE"
    exact_scope=verdict(dict(frozen,physical_repair="CONFIRMED",quantized_supremum="CONFIRMED"))
    assert actual["track_verdict"]=="AMENDED" and exact_scope["track_verdict"]=="CONFIRMED"


def test_input_mutation_crosses_threshold(independent):
    altered=deepcopy(independent)
    altered["supersymmetry"]["spin2_continuous_supremum"]=GATE["kk_threshold"]
    assert grades(altered)["kk"]=="OPEN"
    assert verdict(grades(altered))["kill_recommendation"]=="DO-NOT-KILL"


def test_exact_geometry_and_brane_checks(independent):
    s=independent["supersymmetry"]
    g=independent["geometry"]
    assert (s["rank"],s["kernel"],s["f_terms_zero"])==(3,[1,-4,-4,-4],14)
    assert (s["curvature_conversion"],g["spin2_R_ratio"])==("-1/16","3/10")
    assert [g[k] for k in ("curvature_ttau","cover_spin2_128_units",
                           "central_quotient_spin2_128_units","binary_icosahedral_spin2_128_units")]==[
                               "640","3/2","4","84"]
    assert 4*int(g["binary_icosahedral_h8_to_cover_factor"])==224
    assert [g["table2"][k]["off_shell"] for k in ["a","h1","h2"]]==[
        [0,0,24,-24],[0,16,0,-16],[0,16,-16,0]]
    assert g["table3_signed"]["b:c"]==0
    assert g["M1_gauging"]==[-1,4,4,4]
    assert g["M1_calibrated_charge"]==[-8,-2,-2,-2]
    assert g["cover_orbit_max_intersection"]==1
    assert g["replacement_tadpole"]==[0]*4
    assert g["iwasawa"]=={"b3_cover":10,"complementary_calibrated_planes":True}


def test_positive_and_negative_controls(independent):
    c=independent["controls"]
    g=independent["geometry"]
    assert c["P1_masses"]==[10,10,10,18,18,18,70,88]
    p2=sorted([-2,0,4-math.sqrt(6),4+math.sqrt(6),
               (47-math.sqrt(159))/3,(47+math.sqrt(159))/3])
    assert c["P2_masses"]==pytest.approx(p2,abs=1e-9)
    assert g["P3"]=={"round_s3_R":6,"round_s3_first_scalar":3,"flat_t6_R":0}
    assert not g["N1_jacobi"] and g["N2_tadpole"]==[-48,4,4,4]
    assert c["N3_masses"][:6]==[-2,-2,-2,0,0,0]
    assert c["primary_masses"][:3]==pytest.approx([-2,-0.2465795345,0])
    assert c["direct_hessian_max_difference"]<1e-5
    assert c["lambda_h8"]==pytest.approx(.3309701342127664)
    assert c["discrete_kk_maximum"]==pytest.approx(3.998070691472788)
    assert c["rows_gs_curv_spin2"]["8"]==pytest.approx([.5277053392,.6151002536,3.9358083212])
    passing=[int(h) for h,(gs,curv,_) in c["rows_gs_curv_spin2"].items() if gs<=.3 and curv<=.1]
    assert min(passing)==96


def test_frozen_archive_and_figures():
    record=strict_json(ROOT/"archive_checks.json")
    assert record["gate_unchanged"] and record["source_results_at_gate"]==[]
    assert record["gate_files"]==["README.md","decisions.tsv","design_gate.json","sources.tsv"]
    assert all(status==1 for status in record["quarantine_checks"].values())
    for f in record["figures"].values():
        assert set(f["fonts"])=={"ArialMT"}
        assert abs(f["pixels_per_meter"]-11811)<=1
        assert len(f["pdf_sha256"])==len(f["png_sha256"])==64
    assert record["verified_arxiv_ids"]==[x["id"] for x in csv.DictReader(
        (ROOT/"sources.tsv").read_text().splitlines(),delimiter="\t")]
    assert "28 passed" in (ROOT/"archive_pytest.log").read_text()
    assert "AXION-UNLIFTED" in (ROOT/"archive_reproduce.log").read_text()
    assert "'live_mutations': 6" in (ROOT/"archive_lean.log").read_text()
    assert strict_json(ROOT/"lean_status.json")=={
        "theorems":11,"warnings":0,"sorry":0,
        "axioms":["Classical.choice","Quot.sound","propext"],"live_mutations":3}


def test_hygiene():
    banned=bytes((111,114,120))
    for file in ROOT.iterdir():
        if file.is_file():
            data=file.read_bytes()
            assert banned not in data.lower(), file.name
            assert not any(n in range(32) and n not in (9,10) or n==127 for n in data), file.name
            if file.suffix==".json":
                strict_json(file)
    with (ROOT/"decisions.tsv").open() as file:
        rows=list(csv.DictReader(file,delimiter="\t"))
    assert len({r["id"] for r in rows})==len({r["decision"] for r in rows})==len(rows)
    with (ROOT/"cpu_ledger.tsv").open() as file:
        ledger=list(csv.DictReader(file,delimiter="\t"))
    assert all(float(r["load_start"])<=16 for r in ledger)
    usage=[float(r["cpu_s"]) for r in ledger]
    assert max(usage)<30*60 and sum(usage)<3*3600
    assert (ROOT/"report.md").read_text().rfind("\n## Honest Open Limits\n")>0
