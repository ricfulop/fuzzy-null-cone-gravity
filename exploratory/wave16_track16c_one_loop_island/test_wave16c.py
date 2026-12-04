"""End-to-end replay of the headline certificates and artifact hygiene."""
import csv
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

from PIL import Image
import pytest

import boundary
import exact as ex
import matching
import reproduce as rp

D = Path(__file__).resolve().parent


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode():
    yield
    for path in D.rglob("*.pyc"):
        path.unlink()
    for path in reversed(sorted(D.rglob("__pycache__"))):
        path.rmdir()


def test_scope_and_clean_base():
    if (D.parents[1]/".git").exists():
        expected = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
        base = subprocess.check_output(["git","merge-base",expected,"HEAD"],cwd=D,text=True).strip()
        assert base == expected
        assert subprocess.run(["git","merge-base","--is-ancestor","c3c4dca","HEAD"],cwd=D).returncode == 1
        forbidden = ''.join(map(chr,(111,114,120)))
        log = subprocess.check_output(["git","log","--format=%B",f"{expected}..HEAD"],cwd=D,text=True)
        assert forbidden not in log.lower()
        changes = subprocess.check_output(["git","diff","--name-only",expected,"HEAD"],cwd=D,text=True)
        assert all(s.startswith("exploratory/wave16_track16c_one_loop_island/") for s in changes.splitlines())


def test_strict_json_and_banned_token():
    forbidden = ''.join(map(chr,(111,114,120)))
    def reject(v):
        raise AssertionError(v)
    for f in D.rglob("*"):
        if not f.is_file() or f.suffix in (".png",".pdf",".pyc"):
            continue
        content = f.read_text()
        assert forbidden not in str(f.relative_to(D)).lower()
        assert forbidden not in content.lower(),f.name
        if f.suffix == ".json":
            assert json.loads(content,parse_constant=reject) is not None


def test_decisions_and_report():
    with (D/"decisions.tsv").open() as file:
        rows = list(csv.reader(file,delimiter="\t"))
    assert all(len(row)==3 for row in rows)
    assert len(rows)==len(set(map(tuple,rows)))
    assert len({row[0] for row in rows}) == len(rows)
    report = (D/"report.md").read_text()
    assert report.count("## Honest Open Limits") == 1
    assert report.rsplit("## ",1)[-1].startswith("Honest Open Limits")
    assert all(s in report for s in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"))


def test_certificate_headlines_and_phase_scan():
    cases = {tuple(c[k] for k in ("r","q0","ratio")):rec
             for p in (D/"certificates").glob("scan_*.json")
             if (c := (rec := rp.read(p))["case"])}
    expected = {(r,q,k) for r in (8,10) for q in rp.Q_VALUES for k in rp.RATIOS}
    assert cases.keys() == expected
    for rec in cases.values():
        c = rec["case"]
        assert rec["weights"] and rec["phase1_distance"] == 0
        assert c["J"] == 600 and c["factor"] == 4 and not c.get("cut")
        assert math.isclose(c["q0"]/c["E"]**2,c["ratio"],abs_tol=1e-12)
        assert c["E"] <= c["p_min"] and c["q0"] >= 2*c["E"]**2 - 1e-18
        assert rec["attempts"][-1]["phase"] <= 1e-6
    record = rp.read("certificates/gate2_16.json")
    assert record["case"]["J"] == 192 and record["case"]["factor"] == 16
    assert F(record["fixed"]["0"]) == F("75.85")
    assert record["weights"]


def test_gate2_replay():
    for factor in (1,16):
        rec = rp.read(f"certificates/gate2_{factor}.json")
        model = rp.make(rec["case"])
        assert rp.check(model,rec)


def test_r10_witness_and_live_mutation():
    rec = rp.read("certificates/witness8x.json")
    case = rec["case"]
    assert (case["r"],case["factor"],case["q0"],case["J"]) == (10,8,.0004,600)
    assert F(rec["fixed"]["0"]) == 10
    m = rp.make(case)
    assert rp.check(m,rec)
    rec["fixed"]["0"] = "10001/1000"
    with pytest.raises(AssertionError,match="moment residual"):
        rp.check(m,rec)


def test_boundary_and_unitarity():
    d = rp.read("island_boundary.json")
    assert len(d["rays"]) == 24
    assert len({tuple(row["direction"]) for row in d["rays"]}) == 24
    assert {r["classification"] for r in d["tree_points"].values()} == {"undecided"}
    for row in d["rays"]:
        f = rp.read(row["inside_witness"])
        assert f["weights"] and 0 < F(row["inside"]) < F(row["outside"])
        assert F(row["outside_deficit"]) > 0
        assert 0 < F(row["inside"]) < F(row["screened_outside"])
        assert F(row["screened_outside_norm2"]) > F(1,16)
    boundary.verify(rp.make(d["case"]),d,count=1)
    u = rp.read("unitarity.json")
    assert u["J_star"] == 8 and u["shrink_fraction_free_real_part"] == 0
    assert u["inherited_exact_brackets"] == 24


def test_matching():
    d = rp.read("matching_map.json")
    assert d["powers"] == dict(g0=6,a3=4,f0=6,g2=10,g3=12)
    for spec in d["parametrized_controls"]:
        output = matching.evaluate(spec["input"])
        assert output["tree"]["g0"] == d["type_II_tree"]["g0"]*spec["MKK_over_Ms"]**6
        assert output["light"]["massless_supertrace"] == 0
        assert output["coordinates"]["g0"] is None and output["coordinates"]["a3"] == 0
    assert d["tower_test"]["g0"] == 2+3/64
    torus = d["torus_genus1"]
    assert torus["modular_finite_parts"]["E00"] == pytest.approx(.9413495278,abs=1e-9)
    for k,v in torus["modular_finite_parts"].items():
        assert v == pytest.approx(torus["refined"]["modular_finite_parts"][k],abs=1e-8)
    assert d["P39"]["evaluation"] is None
    assert d["P39"]["sha256"] == hashlib.sha256((D/"p39_moduli_snapshot.json").read_bytes()).hexdigest()
    with pytest.raises(ValueError):
        matching.Resolution(.02,.01,.0004)


def test_exact_cap_support_rounding():
    a,b,w = F(-3,7),F(9,5),F(1,3)
    upper = boundary.trace_upper(a,b,w)
    assert 2*upper-a-b >= 0
    assert (2*upper-a-b)**2 >= (a-b)**2+w*w
    assert ex.solve_exact([[F(0),F(2)],[F(3),F(4)]],[F(7),F(2)]) == [F(-4),F(7,2)]


def test_figure_contract():
    for png in D.glob("*.png"):
        with Image.open(png) as im:
            assert min(im.size)>700
            assert all(abs(x-300)<.1 for x in im.info["dpi"])
        pdf = png.with_suffix(".pdf")
        lines = subprocess.check_output(["/opt/homebrew/bin/pdffonts",str(pdf)],text=True).splitlines()[2:]
        assert lines
        assert {line.split()[0].split("+")[-1] for line in lines} <= {"ArialMT","Arial-BoldMT"}
    assert (D/"boundary.png").exists()
    assert chr(36) not in (D/"figure.py").read_text()


def test_lean_scope_and_mutations():
    src = (D/"Certificate.lean").read_text()
    assert src.startswith("import Init\n")
    assert not re.search(r"\b(sorry|native_decide)\b",src)
    assert "budget_append" in src and "#print axioms outside_support" in src
    result = rp.read("lean_status.json")
    assert result["exit_code"] == result["warnings"] == result["sorry"] == 0
    assert "version 4.36.0" in result["version"]
    assert set(result["axioms"]) <= {"propext","Classical.choice","Quot.sound"}
    assert len(result["mutations"]) >= 3
    assert all(m["errors"] and m["exit_code"] != 0 for m in result["mutations"])
