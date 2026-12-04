"""Exact verification of the submitted certificates and every handoff field."""
import copy
import csv
import json
import subprocess
from fractions import Fraction as Q
from itertools import permutations
from math import prod

import pytest
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

from base import HERE, KS, fan, screen
from decisions import render
from explain_equal import equality
from geometry import Geometry
from handoff import build, hodge, read, verify
from lean_check import replay


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"),key=lambda p:len(p.parts),reverse=True):
        path.rmdir()


def test_base_and_equal_volume():
    data=read("base_screen.json")
    assert data==json.loads(json.dumps(screen(410),allow_nan=False))
    assert (data["h11"],data["Kbar3"],data["c1c2"],data["tau_star"],len(data["mori"]))==(6,30,24,"21",11)
    eq=equality()
    assert (eq["lower_and_upper"],eq["tau_K_at_J_equal"],eq["benchmark"]["minimum"])==("3/2","111/4","5")
    assert all(Q(v)>=1 for v in eq["curve_areas"])
    assert len(data["candidate_rows"])==42


def test_ks_input_mutation(monkeypatch):
    vertices=copy.deepcopy(KS["410"])
    vertices[0]=[8,9,10]
    fan.cache_clear()
    try:
        with monkeypatch.context() as m:
            m.setitem(KS,"410",vertices)
            with pytest.raises(AssertionError):
                fan(410)
    finally:
        fan.cache_clear()
    assert len(fan(410).rays)==9


def check_cover(slug,index,w2,w3,H,passed):
    geom=Geometry(index,w2,w3)
    expected=geom.data(geom.graph_coefficients(H))
    assert json.loads(json.dumps(expected,allow_nan=False))==read("geometry_"+slug+".json")
    result=read("charts_"+slug+".json")
    assert [p["prime"] for p in result]==[32003,1000003]
    for prime in result:
        covered=[]
        ids=set()
        for row in prime["charts"]:
            i=row["index"]
            assert i not in ids and set(row["cone"])==geom.cones[i]
            ids.add(i)
            current=geom.cones[i]
            forced=set().union(*(current-other for other in covered if len(current-other)==1))
            assert set(row["forced_zero"])==forced
            if row["unit"]:
                covered.append(current)
            else:
                assert row["groebner_basis"]!=["1"]
        assert ids==set(range(len(geom.cones)))
        assert len(covered)==prime["passed"]==passed


@pytest.mark.parametrize("args",[
    ("410_4_6_graph1",410,4,6,1,82),("410_4_6_graph5",410,4,6,5,82),
    ("410_2_3_graph1",410,2,3,1,94),("356_1_0_graph4",356,1,0,4,64),
])
def test_chart_certificates(args):
    check_cover(*args)


def test_euler_hodge_and_gram():
    d=read("intersection_410_4_6.json")
    from euler_formula import evaluate
    assert evaluate(410,4,6)==d["chi"]==840
    assert d["c2_squared"]==760 and d["todd_numerator"]==1440
    assert hodge(d["chi"])==[11,0,121,572]
    A=Matrix(d["gram"])
    smith=[abs(int(v)) for v in smith_normal_form(A,domain=ZZ).diagonal() if v]
    assert A==A.T and A.rank()==len(smith)==29
    assert smith==d["smith_L"]==[1]*16+[2]*10+[4,4,2314944]
    assert prod(smith)==d["abs_disc_L"]==37928042496
    assert d["localization_agrees"]


def test_flux_and_family():
    d=read("intersection_410_4_6.json")
    g=Matrix(d["G_pairings"])
    c=Matrix(d["c2_pairings"])
    P=Matrix(d["primitive_pairing_matrix"])
    assert P[:6,:]==Matrix.zeros(6,11) and P[8,9]==3 and P[10,9]==-3
    assert d["target_rank"]==d["target_augmented_rank"]==29 and d["vertical_target_kernel"]==0
    assert [int(i) for i in d["chiralities"].values()]==[-3,0,3,0,3,0,-3,0,3]
    assert d["x_nonintegral_toric_pairings"]==[]
    assert all(Q(x).denominator==1 for x in d["x_matter_pairings"].values())
    norm=Q(d["G_squared"])
    assert norm==Q(654253,64304)
    assert Q(d["chi"],24)-norm/2==Q(d["formal_N_D3"])==Q(3847027,128608)
    w=read("witness.json")
    for k,xvalue in [(1,Q(1121759,385824)),(5,Q(9895,128608))]:
        s=w["graphs"][str(k)]
        assert Q(s["G_pairing"])+Q(s["c2_pairing"],2)==Q(s["x_pairing"])==xvalue
        assert s["containment_identity"] and s["localization_agrees"]
        assert (s["c2_pairing"]-s["self_intersection"])%2==0
    for k,r in w["one_direction_remainders"].items():
        assert r["integer_pairing_range"]==({"1":[-13,19],"5":[-16,16]}[k])
        assert r["nonnegative_candidates"]==33 and r["integer_tadpoles"]==[]
    a=w["family"]
    n=a["smallest_positive_manifest_integral"]
    assert n==a["smallest_positive_with_graph_integrality"]==578736
    slope=Q(w["graphs"]["1"]["G_pairing"])/3
    assert slope.denominator==a["family_modulus"]==1157472
    assert Q(slope*n+Q(5,2)).denominator==1
    assert a["family_residue"]==n
    coefficients={tuple(pair):v for pair,v in a["integral_divisor_product_representative"]}
    preimage=Matrix([coefficients.get(tuple(p),0) for p in d["products"]])
    assert Matrix(d["gram"])*preimage==n*g/3+c/2
    assert Q(d["chi"],24)-n*n*norm/18==Q(a["formal_D3_at_smallest_graph_integral"])==-189319882069
    cap=a["max_n_from_nonnegative_vertical_tadpole"]
    assert cap==7 and cap*cap*norm/18<=35<(cap+1)**2*norm/18


def test_split_witness_and_selection_rule():
    a=read("probes.json")
    rows=a["410_4_6"]["split_singlets"]
    assert [s["base_wall"] for s in rows]==[[1,2],[2,8]]
    assert all(Q(s["G"])+Q(s["c2"])/2==Q(s["shift"])==Q(-75973,96456) for s in rows)
    for h in (1,5):
        result=read(f"multiplicity_410_4_6_{h}.json")
        assert all(Q(t["jacobian_det"]) for t in result)
        base=read(f"base_incidence_410_4_6_{h}.json")
        assert all(t["dimensions"]["t_boundary_after_removing_identified_split_curves"]<=0
                   for p in base for t in p["charts"])
        assert all(set(p["witnesses"])=={"x","y"} for p in read(f"bisections_410_4_6_{h}.json"))
    q={k:int(v["three_times_Z2_charge"])%2 for k,v in a["410_4_6"]["weights"].items()}
    assert [q[k] for k in ("2_1","2_2","3_1","3_2","3_3","3_4","32","1p","1m")]==[1,0,1,0,1,0,1,0,1]
    assert [sum(q[k] for k in f)%2 for f in [("2_1","32","3_3"),("2_1","2_1","1m"),("3_1","3_3","3_3")]]==[1,1,1]
    assert Q(a["410_2_3"]["graph_witness"]["x_pairing"])==Q(43346197,17331814)


def test_lean_replay():
    assert replay()==read("lean_result.json")


def test_handoff_all_fields():
    verify(read("handoff.json"))


def test_handoff_headline_mutations():
    actual=read("handoff.json")
    expected=build()
    # Change every scalar field at arbitrary depth. The production comparison
    # uses serialization so changing an integer into a boolean is caught too.
    def paths(node,prefix=()):
        if isinstance(node,dict):
            for key,value in node.items():
                yield from paths(value,prefix+(key,))
        elif isinstance(node,list):
            for i,value in enumerate(node):
                yield from paths(value,prefix+(i,))
        else:
            yield prefix
    caught=0
    for path in paths(actual):
        mutant=copy.deepcopy(actual)
        ptr=mutant
        for key in path[:-1]:
            ptr=ptr[key]
        ptr[path[-1]]="changed"
        with pytest.raises(AssertionError,match="handoff differs"):
            verify(mutant,expected)
        caught+=1
    assert caught>200


def test_hygiene():
    for p in HERE.rglob("*"):
        if not p.is_file() or p.suffix==".pyc":
            continue
        raw=p.read_bytes()
        banned="".join(map(chr,(111,114,120)))
        assert banned not in raw.decode("utf-8").casefold()
        assert banned not in p.name.casefold()
        if p.suffix==".json":
            def reject(constant):
                raise ValueError(constant)
            json.loads(raw,parse_constant=reject)
    decisions=(HERE/"decisions.tsv").read_text()
    assert decisions==render()
    r=list(csv.DictReader(decisions.splitlines(),delimiter="\t"))
    assert len({row["id"] for row in r})==len(r)
    assert len([t for t in r if t["scope"]=="ordered stacks"])==len(list(permutations(range(9),2)))
    report=(HERE/"report.md").read_text()
    assert "## Honest Open Limits" in report and report.rstrip().split("\n## ")[-1].startswith("Honest Open Limits")
    for severity in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"):
        assert severity in report
    assert not any(p.suffix in {".pdf",".png",".svg"} for p in HERE.rglob("*"))
    git=subprocess.run(["git","rev-parse","--show-toplevel"],cwd=HERE,capture_output=True,text=True)
    if git.returncode==0:
        base="35f67a9beda43ede9f3e26620517ffbb4a975e1b"
        for q in ("c3c4dca","a0a5f68","417c8be"):
            assert subprocess.run(["git","merge-base","--is-ancestor",q,"HEAD"],cwd=HERE).returncode==1
        msg=subprocess.check_output(["git","log","--format=%B",f"{base}..HEAD"],cwd=HERE,text=True)
        assert banned not in msg.casefold()
