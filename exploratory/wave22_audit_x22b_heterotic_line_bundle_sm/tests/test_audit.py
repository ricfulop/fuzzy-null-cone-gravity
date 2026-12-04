"""Recomputation, arithmetic certificates and artifact contract."""
import copy
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

from handoff import build, seal, validate
from reproduce import PASS_MODELS, c2, polynomial, read, unit
from selection_audit import analyse

LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for pyc in HERE.rglob("*.pyc"):
        if ".work" not in pyc.parts:
            pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), reverse=True):
        if ".work" not in cache.parts:
            cache.rmdir()


@pytest.fixture(scope="module")
def rebuilt():
    fixtures = read(HERE/"inputs.json")
    return analyse(fixtures, polynomial(fixtures["polynomial"]))


def test_all_independent_outputs_rebuild(rebuilt):
    assert json.loads(json.dumps(rebuilt, allow_nan=False)) == read(HERE/"recomputed.json")
    assert rebuilt["n_rows"] == rebuilt["index_checks"] == 209
    assert rebuilt["active_blocks"] == rebuilt["maximal_blocks"] == 120
    assert rebuilt["mismatches"] == []


def test_reference_mutation_is_detected():
    d = read(HERE/"inputs.json")
    k = "0,0,0,0"
    d["reference"][k][0][0] += 1
    assert analyse(d, polynomial(d["polynomial"]))["mismatches"] == [k]


def test_smooth_and_free_certificate():
    data = read(HERE/"geometry.json")
    assert data["prime"] == 101 and data["jacobian_unit"] == [True]*16
    assert [len(values) for values in data["fixed_values"]] == [16]*3
    assert [min(abs(int(value)) for value in vals) for vals in data["fixed_values"]] == [8,44,4]


def test_topology_bundles_and_pass_counts(rebuilt):
    t = rebuilt["topology"]
    assert [t[k] for k in ("upstairs_h11","upstairs_h21","upstairs_chi",
                            "downstairs_h11","downstairs_h21","downstairs_chi")] == [4,68,-128,4,20,-32]
    assert t["c2_pairings_upstairs"] == [24]*4
    for name,row in rebuilt["models"].items():
        b = row["bundle"]
        assert b["c1"] == (0,0,0,0) and sum(b["indices"]) == -12 and b["slope_zero"]
        assert min(b["anomaly_gap_upstairs"]) >= 0
        assert row["matter_pass"] == (192 if name in PASS_MODELS else 0)
        if name in PASS_MODELS:
            assert row["orbits"]["single_orbit"] and row["selection"]["unique_full_spectra"] == 1
        else:
            assert row["triplet_free_nh2"] == 48


def test_c2_classifier_distinguishes_extra_triplet():
    f = {(role,unit(0)):n for role,n in [("Q",3),("u",3),("e",3),("d",3),("D",4),("Hu",1)]}
    assert c2(f)
    assert not c2({**f, ("T",unit(0)):1})


def test_remnants_higgsing_and_conditional_bounds(rebuilt):
    models = rebuilt["models"]
    assert models["m1"]["selection"]["enhanced_sm_weights"]
    for name in ("m4","m8"):
        assert not models[name]["selection"]["enhanced_sm_weights"]
        assert rebuilt["higgsing"][name]["perturbative_tadpoles_forbidden"]
    m8 = models["m8"]["selection"]["surviving_supports"]
    assert len(m8)==1 and m8[0][1:] == ((0,0,1,1,1),(15,))
    for name in set(PASS_MODELS)-{"m8"}:
        assert not models[name]["selection"]["surviving_supports"]
    bcl = rebuilt["bcl_na"]
    assert bcl["shared_with_both_dim5"] and bcl["ux_inst"] == [-5,0,5]
    for row in bcl["vev_cases"].values():
        assert row["remnant"] == {"u1":0,"finite":[5]}
        assert row["parity_witness_allowed"]
        for role in ("QLd","LLe","udd","Yd","QQQL","udue"):
            assert row["exact"][role]>0 and row["pert"][role]==0
    assert bcl["min_classes"]["1"]["lambda_dim5"] == pytest.approx(13.81551056)
    assert bcl["min_classes"]["-1"]["lambda_dim5"] == pytest.approx(4.60517019)


def paths(value, path=()):
    if path:
        yield path
    if isinstance(value,dict):
        for k,v in value.items():
            yield from paths(v,path+(k,))
    if isinstance(value,list):
        for k,v in enumerate(value):
            yield from paths(v,path+(k,))


def replacement(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int,float)):
        return value+1
    if isinstance(value, str):
        return value+" changed"
    if isinstance(value, (dict,list)):
        return None
    return "changed"


def test_handoff_matches_live_build():
    packet = read(HERE/"wave23_handoff.json")
    assert packet==build()
    validate(packet)


def test_mutation_per_handoff_field_even_after_resealing():
    packet = read(HERE/"wave23_handoff.json")
    fields = list(paths(packet))
    assert len(fields) > 150
    for path in fields:
        edited = copy.deepcopy(packet)
        owner = edited
        for token in path[:-1]:
            owner = owner[token]
        owner[path[-1]] = replacement(owner[path[-1]])
        with pytest.raises(AssertionError):
            validate(edited)
        if path != ("sha256",):
            edited["sha256"] = seal(edited)
            with pytest.raises(AssertionError):
                validate(edited)


def run_lean(source):
    return subprocess.run([str(LEAN),"--stdin"], input=source,
                          capture_output=True, text=True, cwd=HERE)


def test_lean_certificates():
    source = (HERE/"Certificates.lean").read_text()
    assert source.startswith("import Init\n") and not re.search(r"\b(sorry|admit|native_decide)\b",source)
    run = run_lean(source)
    assert run.returncode == 0 and not run.stderr and "warning:" not in run.stdout, run.stdout
    outputs = re.findall(r"depends on axioms: \[([^\]]*)\]",run.stdout)
    assert len(outputs) + run.stdout.count("does not depend on any axioms") == 11
    assert {a.strip() for x in outputs for a in x.split(",")} <= {"propext","Classical.choice","Quot.sound"}


@pytest.mark.parametrize(("old","new"),[
    ("[-12,-12,-12]", "[-11,-12,-12]"),
    ("[0,16,4,12],[0,12,4,16]", "[0,15,4,12],[0,12,4,16]"),
    ("rankWitness m8Rows = 15", "rankWitness m8Rows = 10"),
    ("[5,5,5,10,5] := by decide", "[5,5,5,5,5] := by decide"),
])
def test_lean_live_mutation(old,new):
    source = (HERE/"Certificates.lean").read_text()
    assert source.count(old)==1
    run = run_lean(source.replace(old,new))
    assert run.returncode!=0 and "error:" in run.stdout


def bad_number(token):
    raise ValueError(token)


def test_contract():
    banned = bytes([111,114,120])
    for f in sorted(HERE.rglob("*")):
        if not f.is_file() or ".work" in f.parts or "__pycache__" in f.parts:
            continue
        assert banned not in f.name.lower().encode()
        raw = f.read_bytes()
        assert banned not in raw.lower()
        assert all(byte not in (*range(9),*range(11,32),127) for byte in raw)
        if f.suffix==".json":
            json.loads(raw, parse_constant=bad_number)
    for name in ("decisions.tsv","findings.tsv"):
        with (HERE/name).open() as stream:
            rows = list(csv.DictReader(stream,delimiter="\t"))
        assert len({r["id"] for r in rows})==len(rows)
        assert all(None not in row and all(row.values()) for row in rows)
    report = (HERE/"report.md").read_text()
    assert re.findall(r"(?m)^## (.*)$",report)[-1]=="Honest Open Limits"
    assert "Core Link 3" in report and "HOLD" in report and "CERTIFIED" in report
    assert list(HERE.glob("*.png"))==list(HERE.glob("*.pdf"))==[]
