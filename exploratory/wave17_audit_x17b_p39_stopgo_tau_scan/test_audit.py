"""Machine checks for the audit artifacts and handoff."""
import copy
from collections import Counter
import csv
from fractions import Fraction
import json
import re
import shutil

import pytest

from handoff import HERE, build, canonical, read


@pytest.fixture(scope="session", autouse=True)
def discard_bytecode():
    yield
    for directory in HERE.rglob("__pycache__"):
        if directory.is_dir():
            shutil.rmtree(directory)
    for path in HERE.rglob("*.pyc"):
        path.unlink(missing_ok=True)


def text_files():
    return sorted(p for p in HERE.iterdir()
                  if p.is_file() and p.suffix in {".py",".md",".json",".tsv",".log"})


def test_hygiene_and_report():
    forbidden = "".join(map(chr,(111,114,120)))
    controls = re.compile(r"[\x00-\x08\x0b-\x1f\x7f-\x9f]")
    for path in text_files():
        text = path.read_bytes().decode("utf-8")
        assert controls.search(text) is None, path
        assert forbidden not in text.casefold() and forbidden not in path.name.casefold(), path
    report = (HERE/"report.md").read_text()
    assert report.rsplit("\n## ",1)[1].startswith("Honest Open Limits\n")
    for label in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"):
        assert label in report
    tally = Counter(re.findall(r"^\| (CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) \|",report,re.M))
    assert all(tally[k]==v for k,v in read("handoff.json")["severity_tally"].items())
    assert "confidence" in report and "rational" in report
    with (HERE/"decisions.tsv").open(newline="") as f:
        decisions = list(csv.DictReader(f,delimiter="\t"))
    assert all(set(d)=={"id","choice","reason"} and all(d.values()) for d in decisions)
    assert len({d["id"] for d in decisions})==len({d["choice"] for d in decisions})==len(decisions)
    # This audit carries its exact tabular outputs, without new figures.
    assert not list(HERE.glob("*.pdf")) and not list(HERE.glob("*.png"))


def test_strict_json():
    def reject(value):
        raise ValueError(value)

    def unique(items):
        data = dict(items)
        assert len(data)==len(items)
        return data

    for p in HERE.glob("*.json"):
        json.loads(p.read_text(),parse_constant=reject,object_pairs_hook=unique)


def test_independent_headlines():
    d = read("independent.json")
    assert d["families"]=={"30":274,"18":373,"10":54,"6":7}
    p39 = d["cases"]["744"]
    lat = p39["lattice"]
    assert p39["facet_counts"]==[1,1,1,1]
    assert (p39["opt"]["tau"],p39["opt"]["vertices"],p39["opt"]["binding"])==("84",1,10)
    assert lat["smith"]==[2,2,2,2,6,6,30,30,90] and lat["disc"]==46_656_000
    assert (lat["rank"],lat["x_order"],lat["x_square"],lat["x_c2"],lat["tadpole"])==(33,3,"148","312","22")
    assert lat["x_in_dual"] and lat["x_minus_SQ_over_3"]
    assert set(lat["chiralities"].values())=={3} and len(lat["chiralities"])==5
    assert lat["K2Di"]==[3,0,3,0,0,6,0,0,0,0,6]
    assert d["p39_flatness"]["base_charts"]==d["p39_flatness"]["empty_six_section_charts"]==18
    for key in ("2","4","5","7","8","9","10"):
        checks = d["p39_flatness"]["D_i_disjoint_Q_charts"][key]
        assert checks[0]==checks[1]>0
    for key in ("1","3","6","11"):
        checks = d["p39_flatness"]["D_i_reduced_Q_charts"][key]
        assert checks[0]==checks[1]>0
    for idx,tau,mori in (("356","24",8),("410","21",11),("420","24",9)):
        row = d["cases"][idx]
        assert (row["h11"],row["K3"],row["c1c2"],row["K_section_count"])==(6,30,24,18)
        assert row["opt"]["tau"]==tau and len(row["opt"]["mori"])==mori
        lat = row["lattice"]
        assert (lat["rank"],lat["x_order"],lat["chi_Y"],lat["tadpole"],lat["lambda"])==(37,5,738,"30","3/5")
        assert lat["x_in_dual"] and lat["Q_chirality"]=="3"
        assert set(lat["chiralities"].values())=={3} and len(lat["chiralities"])==5
    assert d["links"]["edge_chain_Di"]==[6,8,10,11]
    assert d["links"]["edge_link_H1_order"]==3


def test_scan_scope_and_certificates():
    s = read("sampling.json")
    assert len({r["index"] for r in s["spot_replay"]})==20
    assert all(r["matched"] for r in s["spot_replay"])
    assert {356,410,420,744,4294}<={r["index"] for r in s["spot_replay"]}
    expanded = {r["index"]:r for r in s["extended_rows"]}
    assert list(expanded)==[768,769,770,2313,2336,1700,1822,2004,2698,1832]
    for row in expanded.values():
        if row["method"]=="seeded facet product":
            assert len(row["new"])>=10*row["prior"]
        assert len({canonical(r["cones"]) for r in row["new"]})==len(row["new"])
    new = [r for p in expanded.values() for r in p["new"]]
    assert len(new)==844 and min(Fraction(r["lb"]) for r in new)==68
    assert all(r["exact"] and r["lb"]==r["ub"] for r in new)
    b = read("all_bounds.json")
    assert b["projective_FRSTs"]=={"30":3713,"18":4413,"10":324,"6":42}
    assert b["family_verified_minimum_lower_bound"]=={"30":"21","18":"30","10":"161","6":"306"}
    assert b["brackets"]==[[4294,2,"7636/3","2548"]]


def test_subject_replay_and_lean():
    summary = (HERE/"replay_pytest.log").read_text().splitlines()[-1]
    assert "31 passed" in summary
    assert not any(word in summary for word in ("failed","skipped","warning","error"))
    no_scan = (HERE/"replay_no_scan.log").read_text()
    assert sum(line.endswith(": MATCH") for line in no_scan.splitlines())==8
    assert "all regenerated outputs match" in no_scan
    h = read("hygiene.json")
    assert h["text"]["subject_controls"]==[]
    assert len(h["mutations"])==3 and all(m["caught"] for m in h["mutations"])
    lean = h["lean"]
    assert lean["live_mutations"]==lean["total_mutations"]==8
    assert all(m["broke"] for m in lean["mutations"])
    b=lean["base"]
    assert b["theorem_count"]==37 and b["exit"]==b["warnings"]==b["sorry"]==b["native_decide"]==0
    assert b["imports"]==[] and "4.36.0" in b["version"]
    assert b["printed_axioms_for_all"]
    assert set(b["axioms_union"])<={"propext","Classical.choice","Quot.sound"}


def validate_handoff(data):
    assert canonical(data)==canonical(build())


def leaves(value,prefix=()):
    if isinstance(value,dict) and value:
        for key,child in value.items():
            yield from leaves(child,prefix+(key,))
    elif isinstance(value,list) and value:
        for i,child in enumerate(value):
            yield from leaves(child,prefix+(i,))
    else:
        yield prefix


def test_handoff_fields_and_live_mutations():
    saved = read("handoff.json")
    validate_handoff(saved)
    for path in leaves(saved):
        edited = copy.deepcopy(saved)
        node = edited
        for p in path[:-1]:
            node = node[p]
        node[path[-1]] = {"mutation":True}
        with pytest.raises(AssertionError):
            validate_handoff(edited)
