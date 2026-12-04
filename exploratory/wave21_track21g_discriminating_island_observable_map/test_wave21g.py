from copy import deepcopy
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

import pytest
import sympy as sp

from lean_check import source as lean_source
from n8_identity import identity
from observable import data as observable_data
from reachability import synthetic
from reproduce import ROOT, affine_interval, bare, handoff, input_points, numerical_rhs, read
from reproduce import ray, verdict, witness_interval
from support import PI_HIGH, Q_UP, grid, intervals, raw_upper


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for path in sorted(ROOT.rglob("__pycache__"), reverse=True):
        path.rmdir()


def test_design_and_reachability():
    design = read("design_gate.json")
    assert synthetic(Q(8)) == "PASS"
    assert synthetic(Q(0)) == "STOP"
    assert [m["id"] for m in design["families"]] == ["V224","S3-Beta22"]
    assert design["model"]["q_lower_over_E_squared"] == [2,4,8,16]
    base = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
    root = Path(git("rev-parse","--show-toplevel").decode().strip())
    track = ROOT.relative_to(root)
    commit = git("log","--format=%H",f"{base}..HEAD","--","design_gate.json").splitlines()
    assert len(commit) == 1
    assert git("rev-parse",f"{commit[0].decode()}^").decode().strip() == base
    first = json.loads(git("show",f"{commit[0].decode()}:{track/'controls.json'}"))
    now = read("controls.json")
    first["tree_reference"]["assumptions"] = first["tree_reference"]["assumptions"].replace(
        "1/[q s(q-s)]","-1/[q s(q-s)]")
    assert now == first
    assert git("show",f"{commit[0].decode()}:{track/'design_gate.json'}") == (ROOT/"design_gate.json").read_bytes()
    for exclusion in ("c3c4dca","a0a5f68","417c8be"):
        for head in ("HEAD", "3b8bac9","8fda276","0983877","33bf4aa"):
            status = subprocess.run(["git","merge-base","--is-ancestor",exclusion,head],
                                    cwd=ROOT,check=False,capture_output=True)
            assert status.returncode == 1


def test_vendored_bytes():
    with (ROOT/"vendor/MANIFEST.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    assert len(rows) == 17
    for row in rows:
        body = (ROOT/row["file"]).read_bytes()
        assert sha256(body).hexdigest() == row["sha256"]
        assert body == git("show",f'{row["commit"]}:{row["path"]}')


def test_hygiene():
    banned = "".join(map(chr,(111,114,120))).encode()
    forbidden = set(range(32)) - {9,10}
    forbidden.add(127)
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix==".pyc":
            continue
        body = path.read_bytes()
        assert banned not in body.lower(), path
        assert not forbidden.intersection(body), path
        if path.suffix == ".json":
            parsed = json.loads(body,parse_constant=lambda symbol: pytest.fail(symbol))
            json.dumps(parsed,allow_nan=False)
        assert path.suffix not in {".png",".pdf"}, "No figures were produced"
    with (ROOT/"decisions.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    assert len({r["id"] for r in rows}) == len({r["choice"] for r in rows}) == len(rows)
    report = (ROOT/"report.md").read_text()
    assert report.split("\n## ")[-1].startswith("Honest Open Limits")
    assert re.findall(r"\| F[0-9]+ \| (\w+) \|",report).count("VERIFIED_PASS") == 4
    assert all(x in report for x in ["MAJOR 2","MINOR 1","OPEN 2","CRITICAL 0"])
    assert banned not in git("log","-2","--format=%B").lower()


def test_symbolic_physics():
    s,q,q0 = sp.symbols("s q q0",nonzero=True)
    u = q-s
    K = s*s+q*q+u*u
    for P in (sp.Integer(1),K,-s*q*u,K*K):
        ref = P.subs(q,q0)
        imp = ref.subs(s,q)-ref.subs(s,0)
        b2 = q*q*(P.subs(s,q)-imp)
        b3 = P.subs(s,0)-imp
        assert sp.expand(b2-q*q*b3) == 0
    for power in (1,3):
        kernel = -1/(q*s**(1+power)*(q-s))
        assert sp.residue(kernel,s,0) + sp.residue(kernel,s,q) == 0
    assert identity() == (0,0,0)


def test_numerical_independent_rhs():
    for ratio,s in read("island.json")["scans"].items():
        q = Q(ratio)/10000
        assert s["bare"] == list(map(str,bare(q)))
        for (lo,hi), num in zip(s["one_loop_enclosures_per_lambda"],numerical_rhs(q)):
            avg = float((Q(lo)+Q(hi))/2)
            assert abs(avg-num) < 1e-6


def test_exact_all_separations_and_memberships():
    island = read("island.json")
    points = input_points()
    nodes = {k: grid(int(k)) for k in island["bins"]}
    assert [len(v) for v in nodes.values()] == [82,163]
    assert island["bins"] == {k:[[str(x),str(dx)] for x,dx in v] for k,v in nodes.items()}
    for qratio, scan in island["scans"].items():
        q = Q(qratio)/10000
        cells = [(Q(row["x"][0]), Q(row["x"][1]) if row["x"][1] is not None else None,
                  {k:v for k,v in row.items() if k != "x"}) for row in scan["mass_cells"]]
        if qratio == "4":
            from flint import ctx
            ctx.prec = 128
            assert cells == intervals(q)
        grid_map = {**nodes,"continuum":None}
        caps = {k:raw_upper(cells,v) for k,v in grid_map.items()}
        caps["continuum_to_X"] = raw_upper(cells[:-1])
        caps["continuum_from_X"] = raw_upper(cells[-1:])
        assert scan["support_bounds_times_lambda"] == {k:str(v) for k,v in caps.items()}
        feasibility = {k:witness_interval(q,v) for k,v in grid_map.items()}
        bases = list(map(Q,scan["bare"]))
        ranges = [tuple(map(Q,v)) for v in scan["one_loop_enclosures_per_lambda"]]
        for lam, modes in scan["lambda_scan"].items():
            for kind, data in modes.items():
                s = tuple(Q(lam)*a for a in ranges[0])
                cols = [(b+Q(lam)*lo,b+Q(lam)*hi) for b,(lo,hi) in zip(bases,ranges[1:])]
                assert list(map(str,s)) == data["target_source"]
                assert [list(map(str,c)) for c in cols] == data["target_columns"]
                support_hi = caps[kind]/Q(lam)
                inside = tuple(a/Q(lam) for a in feasibility[kind][0])
                assert Q(data["support_upper"]) == support_hi
                assert list(map(str,inside)) == data["inside_interval"]
                assert data["positive_T6_ray"] == list(ray(s,cols,points["T6"],inside,support_hi))
                for label,point in points.items():
                    assert data["points"][label] == verdict(point,s,cols,inside,support_hi)
                for label in ("T6",*read("controls.json")["nearby"]):
                    assert data["points"][label]["classification"] == "EXACT_INSIDE"
                for label in ["1000000_T6","-1000000_T6"]:
                    assert Q(data["points"][label]["margin"]) > Q("4811.63")
    nominal = island["scans"]["4"]["lambda_scan"]["1/800"]
    assert read("certs/nominal.json") == nominal
    assert [p["positive_T6_ray"] for p in nominal.values()] == [
        [19675,433576],[19490,432392],[18704,431798]]
    assert island["nominal_numerical"]["positive_T6_exit"] == pytest.approx(135770.7778,rel=1e-8)


def test_nominal_T6_exact_witness():
    for kind,w in read("certs/T6_witness.json").items():
        row = read("certs/nominal.json")[kind]
        assert w["J"] == 0 and w["all_other_channels_zero"] is True
        assert w["exact_weight"] == "b(T6)/moment"
        if kind == "continuum":
            lo,hi = map(Q,w["x_interval"])
            moment,cap = 1/lo-1/hi,1600/(PI_HIGH*hi**3)
        else:
            x,dx = map(Q,(w["x"],w["dx"]))
            moment,cap = 1/x**2,1600*dx/(PI_HIGH*x**3)
        assert Q(w["moment"]) == moment
        assert Q(w["safe_cap_lower"]) == cap
        ws = [Q(v)/moment for v in row["points"]["T6"]["target"]]
        assert [str(v) for v in ws] == w["weight_interval"]
        assert 0 <= ws[0] <= ws[1] <= cap


def test_farkas_live_input_mutation():
    target = input_points()["1000000_T6"]
    c = read("certs/nominal.json")["continuum"]
    src = tuple(map(Q,c["target_source"]))
    cols = [tuple(map(Q,v)) for v in c["target_columns"]]
    inner = tuple(map(Q,c["inside_interval"]))
    lo, _ = affine_interval(src,cols,target)
    assert verdict(target,src,cols,inner,Q(c["support_upper"]))["classification"] == "CERTIFIED_OUTSIDE"
    assert verdict(target,src,cols,inner,lo)["classification"] == "OPEN"


def test_observable_c5_and_lean():
    assert read("observable_map.json") == observable_data()
    c5 = read("c5_interface.json")
    assert c5["status"] == "NOT-READY"
    assert set(c5["required_vacuum_records"]) == {"gap","light","matching","scheme_conversion","error_set"}
    proof = (ROOT/"lean/Certificate.lean").read_text()
    assert proof == lean_source()
    assert proof.startswith("import Init\n")
    assert not re.search(r"\bsorry\b|native_decide",proof)
    status = read("lean/status.json")
    assert (status["theorems"],status["warnings"],status["sorry"]) == (8,0,0)
    assert len(status["mutations"]) == 4


def field_paths(obj, parent=()):
    if isinstance(obj, (dict,list)):
        items = obj.items() if isinstance(obj,dict) else enumerate(obj)
        for name,val in items:
            path = (*parent,name)
            yield path
            yield from field_paths(val,path)


HANDOFF = read("wave23_handoff.json")
EXPECTED_HANDOFF = handoff(read("island.json"))


def verify_handoff(x):
    assert x == EXPECTED_HANDOFF


def test_handoff_exact():
    verify_handoff(HANDOFF)


@pytest.mark.parametrize("path",list(field_paths(HANDOFF)),ids=lambda p: ".".join(map(str,p)))
def test_every_handoff_field_live_mutation(path):
    mutated = deepcopy(HANDOFF)
    leaf = mutated
    for k in path[:-1]:
        leaf = leaf[k]
    leaf[path[-1]] = {"altered": True}
    with pytest.raises(AssertionError):
        verify_handoff(mutated)
