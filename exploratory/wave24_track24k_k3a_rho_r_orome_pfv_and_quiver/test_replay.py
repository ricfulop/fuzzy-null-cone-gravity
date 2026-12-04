from copy import deepcopy
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import lcm
import subprocess

import pytest
from PIL import Image

from geometry import dot
from pfv import bulk_flatness, shifted_c2, monodromy, contract, shifts
from stage1 import ROOT, compile_enumerator, controls, kernel_input, open_frozen, read
from stage2 import calculate
from summarize import digest, handoff, summaries
from verdict import flux_grade, stage1_grade


def strict_json(name):
    def invalid(token):
        raise ValueError(token)
    return json.loads((ROOT/name).read_text(),parse_constant=invalid)


@pytest.fixture(scope="module")
def measured():
    design,seeds=open_frozen()
    s1=strict_json("pfv_stage1.json")
    s2=strict_json("quiver_stage2.json") if (ROOT/"quiver_stage2.json").exists() else None
    return design,seeds,s1,s2


def test_task0_exact_geometry(measured):
    design,seeds,_,_=measured
    assert sha256((ROOT/"inputs/period_geometry.json").read_bytes()).hexdigest()==design["geometry"]["record_sha256"]
    for seed,values in (("orome",(34,166)),("aule",(40,160))):
        for phase in seeds[seed]["phases"].values():
            assert (phase["o3_count"],phase["chi_o7"])==values
            assert phase["o3_count"]==sum(row[3] for row in phase["o3_rows"])
            assert phase["chi_o7"]==sum(row[1] for row in phase["o7_euler"])
            assert (sum(values)//4)==phase["L"]==50
    for phase in seeds["orome"]["phases"].values():
        assert [record["r"] for record in phase["marks"]]==[4,4,3]
        assert [record["neutral_rank"] for record in phase["marks"]]==[88,88,88]
        assert [record["native_neutral_rank"] for record in phase["marks"]]==[89,89,90]
        for mark in phase["marks"]:
            assert not {82,86,87}.intersection(mark["neutral_support"])


def test_controls_replayed(measured):
    design,seeds,s1,_=measured
    expected=s1["control"]
    actual=controls(design,seeds)
    assert actual["assessment"]==expected["assessment"]
    assert actual["passed"] is True
    assert all(monodromy(seeds["dkmmr"]))
    records=expected["records"]
    assert records["orome"]["strict"]["Q"]=="51"
    assert records["orome"]["strict"]["margin"]=="-1"
    assert records["orome"]["strict"]["checks"]["tadpole"] is False
    assert records["orome"]["relaxed"]["flux_grade"]=="PASS"
    assert records["dkmmr"]["det_N"]==107648 and records["dkmmr"]["Q"]=="56"
    assert records["dkmmr"]["checks"]["cone"]=="OPEN"


def test_kernel_against_independent_brute_force(measured):
    design,seeds,_,_=measured
    small=deepcopy(design)
    small["stage1"].update(M_max_abs=4,M_max_L1=12,K_max_abs=4,K_squared_L2_max=38)
    oracle_keys=set()
    raw,cone_rejects,throat_rejects=0,0,0
    data=seeds["orome"]
    # This small concentrated slice includes indefinite and singular N and
    # checks the full ordered scanner against an independent exact solve.
    for tail in product(range(-4,5,2),repeat=4):
        for m0 in (2,4):
            m=[m0,*tail]
            if sum(map(abs,m))>12 or dot(shifted_c2(data),m)%24:
                continue
            zero=[0]*5
            full,det_n,_,_=bulk_flatness(data,m,zero)
            if not det_n:
                continue
            # Inverse columns are obtained once using the exact rational solve.
            columns=[bulk_flatness(data,m,[int(j==i) for j in range(5)])[2]
                     for i in range(1,5)]
            den=lcm(*(v.denominator for column in columns for v in column))
            p_basis=[[int(v*den) for v in row] for row in zip(*columns)]
            for bulk in product(range(-4,5),repeat=4):
                norm=dot(bulk,bulk)
                if norm==0 or norm>38:
                    continue
                p=[dot(bulk,row) for row in p_basis]
                if dot(bulk,p[1:]):
                    continue
                geo=min(dot(row,p) for row in data["curve_normals"] if row!=[1,0,0,0,0])>0
                np_full=[dot(row,p) for row in full]
                for k0 in range(-4,5):
                    k=[k0,*bulk]
                    if norm+k0*k0>38 or not 0 < -dot(m,k) <=104:
                        continue
                    raw+=1
                    if not geo:
                        cone_rejects+=1
                    elif dot(m,np_full)>=0 or np_full[0]<=k0*den:
                        throat_rejects+=1
                    else:
                        oracle_keys.add(tuple(m+k))
    exe=compile_enumerator()
    result=subprocess.run([str(exe)],input=" ".join(map(str,kernel_input(small,data))),
                          capture_output=True,text=True,check=True)
    found=[tuple(map(int,line.split())) for line in result.stdout.splitlines()]
    assert len(found)==len(set(found)) and set(found)==oracle_keys
    assert list(map(int,result.stderr.split()))[-3:]==[raw,cone_rejects,throat_rejects]
    assert raw>0 and cone_rejects>0 and len(oracle_keys)>0 and throat_rejects>0


def verify_cone_certificate(data,row,p):
    fans=data["ambient_chambers"]
    effective=[r for r in data["curve_normals"]+data["cone_normals"] if r!=[1,0,0,0,0]]
    assert min(dot(r,p) for r in effective)==F(row["cone_margin"])>0
    witness=row["cone_witness"]
    if "fan_index" in witness:
        normals=fans[witness["fan_index"]]["normals"]
        gaps=[dot(n,p) for n in normals]
        assert min(gaps) == 0
        assert [n for n,gap in zip(normals,gaps) if gap==0]==[[1,0,0,0,0]]
        return
    components=witness["sum_of_inward_directions"]
    directions=[list(map(F,item["direction"])) for item in components]
    assert list(map(sum,zip(*directions)))==[1,0,0,0,0]
    for item,direction in zip(components,directions):
        normals=fans[item["fan_index"]]["normals"]
        on_face=[dot(n,p) for n in normals]
        assert min(on_face)==0
        assert min(dot(n,direction) for n,val in zip(normals,on_face) if val==0)==F(item["minimum_active_gap"])>0


def test_every_published_flux_and_stage2_rows(measured):
    design,seeds,s1,s2=measured
    assert s1["design_sha256"]==digest("design_gate.json")
    for seed in s1["seeds"]:
        records=seed["rows"]+seed["cone_open_rows"]
        assert len({r["id"] for r in records})==len(records)
        assert seed["through_L_plus_2"]==len(seed["rows"])
        assert seed["passes"]==sum(flux_grade(r["checks"])=="PASS" for r in seed["rows"])
        assert seed["algebraic_pairs"]==sum(seed["check_counts"].get(n,0) for n in
             ("effective_cone_rejects","nonpositive_bulk_or_throat","replayed"))
        input_data=seeds[seed["seed"]]
        for row in records:
            m,k=row["M"],row["K_published_sign"]
            p=list(map(F,row["p"]))
            assert F(row["Q"])==-F(dot(m,k),2)
            assert F(row["margin"])==50-F(row["Q"])
            assert dot(k,p)==0 and p[0]==0
            assert row["grade"]==flux_grade(row["checks"])
            np_full=[dot(slab,p) for slab in contract(input_data,m)]
            assert np_full[1:]==k[1:]
            assert F(row["bulk_Q"])==-dot(m,np_full)/2>0
            assert F(row["K_prime"])==np_full[0]-k[0]>0
            linear,constant=shifts(input_data,m)
            assert all(v.denominator==1 for v in [*linear,constant])
            if row["checks"]["cone"]=="PASS":
                verify_cone_certificate(input_data,row,p)
        assert any(F(row["Q"])==51 and row["M"]==input_data["M"]
                   and row["K_published_sign"]==input_data["K"] for row in seed["rows"])
    if s1["verdict"]=="A2-PFV-FOUND":
        assert s2==calculate(design,seeds,s1,digest("pfv_stage1.json"))
    else:
        assert s2 is None


def test_headlines_and_measured_grade_mutation(measured):
    design,seeds,s1,s2=measured
    assert s1["verdict"]=="A2-PFV-FOUND"
    assert [(s["passes"],s["through_L_plus_2"],s["cone_open"]) for s in s1["seeds"]]==[
        (2073,2259,0),(4277,4719,0)]
    assert len(s2["orome_flux_ray_rows"])==12438
    assert len(s2["aule_flux_rows"])==4277
    assert s2["verdict"]=="QUIVER-OBSTRUCTED"
    row=next(r for r in s1["seeds"][0]["rows"] if r["Q"]=="10")
    mutated=deepcopy(row["checks"])
    def aggregate(checks):
        item={"passes":int(flux_grade(checks)=="PASS"),"complete":True,"rigorous_obstruction":False}
        return stage1_grade([item],s1["control"]["passed"])
    assert aggregate(mutated)=="A2-PFV-FOUND"
    mutated["tadpole"]=False
    assert aggregate(mutated)=="SEARCH-EXHAUSTED"


def expected_handoff(measured):
    design,seeds,s1,s2=measured
    result=summaries(design,seeds,s1,s2)
    normalized=lambda value: json.loads(json.dumps(value,allow_nan=False))
    assert strict_json("results.json")==normalized(result)
    return normalized(handoff(result,s2 is not None))


def paths(record,prefix=()):
    if isinstance(record,dict):
        for key,val in record.items():
            yield prefix+(key,)
            yield from paths(val,prefix+(key,))
    elif isinstance(record,list):
        for idx,val in enumerate(record):
            yield prefix+(idx,)
            yield from paths(val,prefix+(idx,))


def assert_handoff(expected,actual):
    assert actual==expected


def test_handoff_every_field_mutation(measured):
    expected=expected_handoff(measured)
    actual=strict_json("wave24_handoff.json")
    assert_handoff(expected,actual)
    count=0
    for path in paths(actual):
        mutant=deepcopy(actual)
        cursor=mutant
        for part in path[:-1]:
            cursor=cursor[part]
        cursor[path[-1]]={"mutated":True}
        with pytest.raises(AssertionError):
            assert_handoff(expected,mutant)
        count+=1
    assert count==217


def test_figures_and_hygiene():
    banned=bytes((111,114,120))
    allowed_fonts={"ArialMT","Arial-BoldMT"}
    for png in sorted((ROOT/"figures").glob("*.png")):
        with Image.open(png) as im:
            assert all(abs(v-300)<0.01 for v in im.info["dpi"])
        pdf=png.with_suffix(".pdf")
        found=subprocess.check_output(["/opt/homebrew/bin/pdffonts",str(pdf)],text=True).splitlines()[2:]
        fonts={row.split()[0].split("+")[-1] for row in found}
        assert fonts and fonts<=allowed_fonts
    assert sorted(p.name for p in (ROOT/"figures").glob("*.png"))==[
        "pfv_charge_histogram.png","rank_deficit.png"]
    report=(ROOT/"report.md").read_text()
    assert report.rsplit("\n## ",1)[1].startswith("Honest Open Limits\n")
    text_files={".md",".json",".py",".cpp",".lean",".tsv",".gitignore"}
    for path in ROOT.rglob("*"):
        rel=path.relative_to(ROOT)
        if rel.parts[0] in {"scratch","downloads","__pycache__"} or not path.is_file():
            continue
        assert banned not in str(rel).lower().encode()
        if path.suffix in text_files or path.name==".gitignore":
            data=path.read_bytes()
            assert banned not in data.lower(),rel
            assert all(byte>=32 or byte in (9,10) for byte in data) and 127 not in data,rel
            if path.suffix==".json":
                strict_json(rel)
    with (ROOT/"decisions.tsv").open() as handle:
        data=list(csv.DictReader(handle,delimiter="\t"))
    assert len({row["id"] for row in data})==len(data)
    lean=strict_json("lean_status.json")
    assert len(lean["theorems"])>=10 and len(lean["mutations"])>=3
    assert lean["warnings"]==lean["sorry"]==0
    assert all(row["rejected"] for row in lean["mutations"])
    source=(ROOT/"Certify.lean").read_text()
    assert source.startswith("import Init\n")
    assert "sorry" not in source and "native_decide" not in source
    assert set(lean["axioms"])<={"propext","Classical.choice","Quot.sound"}
