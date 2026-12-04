import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest

from emit_lean_data import certificate
from reproduce import build_geometry_charges, handoff, validate_handoff
from solver_calc import PAPER_SEED, PAPER_TAU, Periods, describe, lvs_control
from verdicts import (e3_verdict, freed_witten_verdict, geometry_verdict, lattice_verdict,
                      solver_verdict, tadpole_verdict)

HERE = Path(__file__).resolve().parent


def strict_json(path):
    def reject(tok):
        raise ValueError(tok)

    def unique(pairs):
        result = dict(pairs)
        assert len(result) == len(pairs)
        return result

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique)


def read(file):
    return strict_json(HERE/file)


GATE = read("design_gate.json")
HANDOFF = read("wave24_handoff.json")


@pytest.fixture(scope="module")
def replay():
    g,c = build_geometry_charges(GATE["model"])
    return g,c,read("solver_control.json")


def test_geometry_and_charges_match_replay(replay):
    geometry, charges, _ = replay
    assert geometry == read("geometry.json")
    assert charges == read("charges.json")
    assert geometry["verdict"] == "CERTIFIED"
    assert geometry["h11_h21"] == [4,52]
    assert geometry["chi"] == -96
    assert geometry["c2_pairings"] == [40,4,4,4]
    assert len(geometry["fan"]["maximal_cones"]) == 20
    assert geometry["lvs"]["boundary_divisor_volumes"] == [8,0,2,2]
    for key in ("2","3","4"):
        s = geometry["dp5"][key]
        assert (s["cube"], s["chi_h"], s["h11"]) == (4,1,6)
    o = geometry["involution"]
    assert (o["o3_count"],o["o7_cube"],o["o7_euler"]) == (0,20,88)
    assert (o["h11_even_odd"],o["h21_even_odd"]) == ([4,0],[7,45])
    assert charges["charges_covering"]["hidden_total"] == -48
    assert charges["charges_covering"]["visible"]["covering_d3"] == 8
    assert charges["charges_covering"]["residual"] == 40
    assert charges["freed_witten_verdict"] == "PASS"
    assert charges["fw"]["marked_divisors"]["2"]["zero_gauge_invariant_flux_fw"] is False
    assert charges["e3"]["verdict"] == "FAIL"
    for key in ("3","4"):
        sector = charges["e3"]["divisors"][key]
        assert sector["split_h0_h1_per_cp_line"] == [1,1]
        assert sector["covering_ext1_ext2_any_fixed_bundle_tachyon"] == [8,8]
    assert charges["odd_flux_lattice"] == {"verdict":"OPEN","rational_rank":92}


def test_solver_replay(replay):
    _,_,s = replay
    assert s["D3"] == 18 and s["verdict"] == "NOT"
    for degree, frame, independent in [(0,"printed","polynomial"),
                                       (10,"normalized_gv","degree_10_normalized_gv")]:
        v = describe(PAPER_SEED,Periods(degree,frame),PAPER_TAU)
        saved = s["fixed_rounded_table_coordinates"][frame][str(degree)]
        independent = s["independent_fixed_point_check"][independent]
        for key in ("W0","period_norm","max_F_residual"):
            assert np.allclose(v[key],saved[key],atol=1e-10,rtol=1e-11)
        assert np.allclose(v["W0"],independent["W_fixed_tau"],atol=1e-10,rtol=1e-11)
        assert v["max_F_residual"] == pytest.approx(independent["max_F_residual_fixed_tau"],rel=1e-11)
        assert v["max_F_residual"] > 500
    lvs = lvs_control()
    tuned = lvs["tuned_minkowski_reduced"]
    reference = s["lvs_from_reported_flux_numbers"]["tuned_minkowski_reduced"]
    assert lvs["leading"]["tau_s"] == pytest.approx(2.4190573583)
    assert tuned["tau_s"] == pytest.approx(3.1544105548)
    assert tuned["volume"] == pytest.approx(reference["volume"],rel=1e-11)
    assert tuned["p"] == pytest.approx(reference["p"],rel=1e-11)
    assert np.allclose(tuned["scaled_hessian_eigenvalues"],reference["scaled_hessian_eigenvalues"],atol=1e-10)
    assert min(tuned["scaled_hessian_eigenvalues"]) > 0


@pytest.mark.parametrize(("gate","value"),[
    ("geometry",geometry_verdict(True,True,True,True,True,True)),
    ("tadpole",tadpole_verdict(True,True,40)),
    ("freed_witten",freed_witten_verdict([True,True,True,True,True])),
    ("e3",e3_verdict(True,True,[0,0])),
    ("lattice",lattice_verdict(True,True,True)),
    ("solver",solver_verdict(18,{"residual":1e-10,"g_s":.29,"W0":[-120.3,-38.86]},True,True)),
])
def test_production_pass_routes(gate,value):
    assert value == {"geometry":"CERTIFIED","solver":"REPRODUCED"}.get(gate,"PASS")


def node_paths(value, parent=()):
    if isinstance(value, dict):
        items = value.items()
    elif isinstance(value,list):
        items = enumerate(value)
    else:
        return
    for key, child in items:
        path = parent+(key,)
        yield path
        yield from node_paths(child,path)


def test_handoff_full_record(replay):
    validate_handoff(HANDOFF,handoff(GATE,*replay))


@pytest.mark.parametrize("path",list(node_paths(HANDOFF)),ids=lambda p:".".join(map(str,p)))
def test_one_mutation_per_handoff_field(replay,path):
    changed = copy.deepcopy(HANDOFF)
    parent = changed
    for part in path[:-1]:
        parent = parent[part]
    parent[path[-1]] = {"injected": "wrong value"}
    with pytest.raises(ValueError,match="Handoff differs"):
        validate_handoff(changed,handoff(GATE,*replay))


def test_report_hygiene():
    raw = (HERE/"report.md").read_bytes()
    assert all(byte >= 32 and byte != 127 or byte in (9,10) for byte in raw)
    assert re.findall(r"^## (.*?)$",raw.decode(),re.M)[-1] == "Honest Open Limits"
    findings = re.findall(r"(?m)^(?:### |\*\*)(F\d\d) · (\w+) ·",raw.decode())
    assert len(findings) == len(dict(findings)) == 10
    assert set(dict(findings).values()) <= {"CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"}


def test_hygiene():
    forbidden = "".join(map(chr,(111,114,120))).encode()
    for path in HERE.rglob("*"):
        if path.is_dir() or path.suffix == ".pyc":
            continue
        assert forbidden not in path.relative_to(HERE).as_posix().lower().encode(), path
        assert forbidden not in path.read_bytes().lower(), path
        assert path.suffix not in {".svg",".png",".pdf"}, "This deliverable contains no figures"
        if path.suffix == ".json":
            read(path.relative_to(HERE))
    if (HERE.parents[1]/".git").exists():
        log = subprocess.check_output(["git","log","--format=%B",GATE["base"]+"..HEAD"],cwd=HERE)
        assert forbidden not in log.lower()
    with (HERE/"decisions.tsv").open() as f:
        rows = list(csv.reader(f,delimiter="\t"))
    assert len(rows) == len(set(map(tuple,rows))) == len({row[0] for row in rows})
    assert all(len(row) == 4 and all(row) for row in rows)
    expected_env = {"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2","MKL_NUM_THREADS":"2",
                    "TORCH_NUM_THREADS":"4","ELAN_OFFLINE":"1","PYTHONDONTWRITEBYTECODE":"1"}
    assert all(os.getenv(key) == value for key,value in expected_env.items())
    assert hashlib.sha256((HERE/"data/nrcExample1/nrcExample1_ord10.dat").read_bytes()).hexdigest() == (
        "272fadcb2a6d357beff77eddd05c0278985b88094881decb8c6c0fdcb5adcc40"
    )


def test_lean_certificate_data_and_run():
    lean = (HERE/"Certificates.lean").read_text()
    assert lean.split("-- BEGIN GENERATED\n",1)[1].split("-- END GENERATED",1)[0] == certificate()
    assert lean.startswith("import Init\n")
    assert not re.search(r"\bsorry\b|\bnative_decide\b",lean)
    cert = read("lean_validation.json")
    assert cert["warnings"] == cert["sorry"] == 0
    assert "4.36.0" in cert["lean_version"]
    assert len(cert["theorems"]) == 5 and len(cert["mutations"]) == 3
    assert all(set(xs) <= {"propext","Classical.choice","Quot.sound"} for xs in cert["theorems"].values())
    assert all(x["exit_code"] == 1 and "decide" in x["first_error"] for x in cert["mutations"].values())
