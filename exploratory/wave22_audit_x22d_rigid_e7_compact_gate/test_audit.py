import copy
import csv
import json
import re
import subprocess
from pathlib import Path

import pytest

from handoff import fit_handoff, load
from spectrum import run as spectrum

HERE = Path(__file__).resolve().parent
LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for f in HERE.rglob("*.pyc"):
        f.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if not any(d.iterdir()):
            d.rmdir()


def changed(value):
    if isinstance(value,bool):
        return not value
    if isinstance(value,(int,float)):
        return value+1
    if isinstance(value,str):
        return value+"-changed"
    if isinstance(value,(list,dict)):
        return None
    return "changed"


def field_paths(data, path=()):
    if path:
        yield path
    if isinstance(data,dict):
        for key,value in data.items():
            yield from field_paths(value, (*path,key))
    elif isinstance(data,list):
        for index,value in enumerate(data):
            yield from field_paths(value, (*path,index))


def replace(data,path):
    data = copy.deepcopy(data)
    ptr = data
    for key in path[:-1]:
        ptr = ptr[key]
    ptr[path[-1]] = changed(ptr[path[-1]])
    return data


def check_handoff(candidate, expected):
    assert json.dumps(candidate,sort_keys=True,allow_nan=False) == json.dumps(expected,sort_keys=True,allow_nan=False)


@pytest.fixture(scope="module")
def expected():
    return fit_handoff()


def test_handoff_reproduces(expected):
    check_handoff(load("wave23_handoff.json"),expected)
    altered = copy.deepcopy(expected)
    altered["base"]["projective"] = 1
    with pytest.raises(AssertionError):
        check_handoff(altered,expected)


@pytest.mark.parametrize("path", list(field_paths(load("wave23_handoff.json"))), ids=lambda path:".".join(map(str,path)))
def test_every_handoff_field_mutation(path,expected):
    with pytest.raises(AssertionError):
        check_handoff(replace(load("wave23_handoff.json"),path),expected)


@pytest.mark.parametrize("name", ("L1","L2","L3"))
def test_nodes_and_resolutions(name):
    geometry = load("geometry.json")
    lifts = geometry["lifts"]
    assert geometry["P_factors"]["u6"] == 3 and geometry["P_factors"]["u4"] == 2
    assert geometry["Q_and_R_basepoint_free"]
    assert sorted(row["nodes"] for row in lifts[name]["bad"]) == [1,1,1,2,2,4,4]
    assert {row["nodes"] for row in lifts[name+" after r4"]["bad"]} == {2}
    lift = lifts[name+"+"]
    assert lift == {"charts":43, "mult":[1]*5, "bad":[],
                    "base_intersections":[24,-16,-20,-20,-17],"chi_EJK":1176}


def test_fourfold_samples_and_negative_control():
    geo = load("geometry.json")
    assert (geo["prime"],geo["seed"]) == (31991,22173)
    checked = geo["fourfold_samples"]
    assert all(p["unit"] for p in checked)
    assert {p["slice"] for p in checked if p["incidence_dimension"]==3} == {"r1","r4","r5","total zA"}
    ctrl = geo["fourfold_negative_control"]
    assert ctrl["incidence_dimension"]==3 and not ctrl["unit"]


def test_spectrum_recomputed():
    computed = spectrum()
    assert load("spectrum.json") == computed
    for c, group in (("B45",(2,1,3)),("C45",(2,1,2))):
        data = computed[c]
        assert data["character"] == list(group) and data["smith"] == [1,1,4]
        assert data["protected_exotics"] == 40 and data["delta_b"] == ["16"]*3
        assert {k:row["bulk_pairs"] for k,row in data["by_rep"].items()} == {"Q":32,"u":37,"e":33,"d":80,"L":84}
        for row in data["by_rep"].values():
            assert (row["min_massless"],row["excess"]) == (11,8)
            assert sorted(row["bulk_indices"]) == [-4,0,0,4]
            assert sorted(row["curve_indices"]) == [0,0,0,3]
        assert data["class_2_quotient_rpv"] == [0,0,0,0]
        assert data["D3_at_1176"] == 0
    assert computed["P0"]["D3_at_1176"] == 13


def test_flux_and_mu():
    t = load("integrals.json")
    assert t["membership"]["gram_rank"] == 49
    for c in ("P0","B45","C45"):
        assert t["membership"][c] == {"half_integral_coefficients":96,"pairings_integral":True,"member":False}
    assert len(t["marked_matter"]) == 7
    assert all("/" not in value for row in t["marked_matter"] for value in row["shifted"].values())
    assert t["C09_parity"]["F001_span_rank_mod2"] == 12
    assert t["C09_parity"]["control_c2_dropped_reachable"] is True
    c09 = load("c09_replay.json")
    assert c09["n_meeting_F003_F004_tadpole"] == 194 and c09["n_corrections_keep_Z4"] == 0
    assert c09["control_paper_parity"] == {"contains_B45":True,"expected_21C_box8":339,"n_cosets":339,"n_keep_Z4":2}
    for label in ("mu_frozen","mu_frozen_C45"):
        m = t[label]
        assert (m["lower_tau"], m["upper_tau"], m["sigma_tau"]) == ("469/192","671/6","667/18")
        assert m["whole_interval_bracket_covers_window"]
        assert m["witness_charge"] == m["mu_charge"]
    assert t["G003"]["G003_lift"]
    assert all(not any(row) for v in t["new_divisor_charges"].values() for row in v.values())


def test_archive():
    a = load("archive_audit.json")
    assert a["tested_leaves"] == 105 and a["rejected"] == 49 and len(a["missed"]) == 56
    assert a["amendments_append_only"]
    assert a["amendments"] == ["AMD001","AMD002","AMD003","AMD004"]
    assert all(a["frozen_file_identity"].values())
    assert a["lean_theorems"] == 36
    assert "42 passed" in (HERE/"archive_pytest.txt").read_text()


def test_hygiene():
    files = [f for f in HERE.iterdir() if f.is_file() and f.suffix in {".py",".md",".json",".tsv",".lean",".txt"}]
    banned = bytes((111,114,120))
    for f in files:
        data = f.read_bytes()
        assert banned not in data.lower(),f
        assert all(c>=32 or c in (9,10) for c in data) and 127 not in data,f
        if f.suffix == ".json":
            load(f.name)
    assert not list(HERE.glob("*.pdf"))
    for table in ("findings.tsv","decisions.tsv"):
        with (HERE/table).open() as handle:
            rows = list(csv.DictReader(handle,delimiter="\t"))
        assert rows and len({row["id"] for row in rows}) == len(rows)
    report = (HERE/"report.md").read_text()
    assert re.findall(r"^## (.*)",report,re.M)[-1] == "Honest Open Limits"
    assert {x for x in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN") if x not in report} == set()


def lean(code):
    return subprocess.run([str(LEAN),"--stdin"],input=code,text=True,capture_output=True,timeout=90)


def test_lean_exact():
    source = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)",source,re.M)
    assert len(names) == 8
    assert not re.search(r"\b(sorry|native_decide|admit)\b",source)
    result = lean(source+"\n"+"\n".join(f"#print axioms X22D.{t}" for t in names)+"\n")
    assert result.returncode == 0 and not result.stderr and "warning" not in result.stdout.lower()
    discovered = set()
    for line in result.stdout.splitlines():
        if "depends on axioms" in line:
            discovered.update(line.split("[",1)[1].rstrip("]").replace(" ","").split(","))
        else:
            assert "does not depend on any axioms" in line
    assert discovered <= {"propext","Classical.choice","Quot.sound"}


@pytest.mark.parametrize("old,new", [
    ("(1,-4,2)","(1,-4,3)"),
    ("[-4,3,4,0]","[-3,3,4,0]"),
    ("euler 24 (-16)","euler 25 (-16)"),
    ("[32,45,45]","[31,45,45]"),
])
def test_lean_live_mutations(old,new):
    source = (HERE/"Audit.lean").read_text()
    mutant = source.replace(old,new,1)
    assert source != mutant
    result = lean(mutant)
    assert result.returncode != 0 and "error" in result.stdout
