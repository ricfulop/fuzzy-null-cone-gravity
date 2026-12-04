"""Check the audit certificates, handoff integrity and packaging."""
from copy import deepcopy
import csv
import json
from pathlib import Path

import pytest

from audit import base_fixed_locus, invariant_curves, surface_data
from fibre import point_fibre
from geometry import compact_geometry
from reproduce import encode, handoff_payload

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for file in HERE.rglob("*.pyc"):
        file.unlink()
    for folder in HERE.rglob("__pycache__"):
        if not any(folder.iterdir()):
            folder.rmdir()


def load(name):
    def fail(token):
        raise ValueError(token)
    return json.loads((HERE/name).read_text(),parse_constant=fail)


def normalized(payload):
    return json.loads(json.dumps(payload,default=encode,allow_nan=False))


def test_hygiene():
    forbidden = "".join(map(chr,(111,114,120))).encode()
    for file in HERE.iterdir():
        if file.name.startswith("."):
            continue
        assert file.is_file()
        contents = file.read_bytes()
        assert forbidden not in contents.lower()
        assert not any((v<32 and v not in (9,10)) or v==127 for v in contents)
        if file.suffix==".json":
            load(file.name)
    with (HERE/"decisions.tsv").open() as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    assert len({r["id"] for r in rows})==len(rows)
    assert len({r["choice"] for r in rows})==len(rows)
    report = (HERE/"report.md").read_text()
    assert report.split("\n## ")[-1].startswith("Honest Open Limits\n")
    for severity in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"):
        assert severity in report


def test_geometry_and_point_surface():
    data = load("certificate.json")
    assert normalized(compact_geometry())==data["geometry"]
    assert normalized(point_fibre())==data["fibre"]
    assert normalized(base_fixed_locus())==data["base"]
    assert normalized(surface_data())==data["divisor_marking"]
    assert normalized(invariant_curves())==data["curve_control"]
    assert data["base"]["minimum_forced_order"]==3
    assert data["base"]["forced_E1_order"]==2
    assert data["geometry"]["euler"]==1176
    assert data["geometry"]["nonminimal_points"]==25
    assert set(data["fibre"]["jacobian_first_polynomial"].values())=={"1"}
    assert data["fibre"]["point_surface_c2_local"]==0


@pytest.mark.parametrize("name,smith,vert,nd3,dirac_spurion",[
    ("P0",6,32,13,"LHu_nuc"), ("B45",4,45,0,"LHu_S2"), ("C45",4,45,0,"LHu_S1"),
])
def test_coset_headlines(name,smith,vert,nd3,dirac_spurion):
    data = load("certificate.json")["cosets"][name]
    assert data["smith"]==[1,1,smith]
    assert data["tadpole_vertical"]==vert and data["tadpole_remainder"]==4
    assert data["formal_N_D3"]==nd3 and data["point_shift"]==0
    assert data["classes"][dirac_spurion]==0 and data["classes"]["QLd"]==2
    assert not data["nonzero_transverse"]
    assert not data["nonzero_primitive_base_pairings"]
    assert not data["divisor_product_shift_failures"]


def test_actions_detectors_reproduction():
    certificate = load("certificate.json")
    actions = certificate["actions"]
    assert actions["P0"]["continuous_LB"]==pytest.approx(22.90965, abs=.0001)
    assert actions["P0"]["rechecked_toric_UB_min"]==pytest.approx(72.89249, abs=.0001)
    for name in ("B45","C45"):
        assert actions[name]["continuous_LB"]==pytest.approx(5.1521722, abs=.0001)
        assert actions[name]["rechecked_toric_UB_min"]==pytest.approx(311.97289, abs=.0001)
    assert certificate["rate_checks"]["alpha_local"]==pytest.approx(9e-5)
    recheck = certificate["track_recheck"]
    assert recheck["archive_reproduction"]=={
        "byte_identical_files":34, "runtime_only":["tier_a.json","tier_b.json"],
        "other_differences":[], "text_control_byte_files":[],
    }
    assert recheck["pass_set_stable_from_box10"] is True


def test_handoff_matches_every_serialized_field():
    certificate = load("certificate.json")
    assert load("handoff_x21c.json")==normalized(handoff_payload(certificate))


@pytest.mark.parametrize("path,mutation",[
    (("verdicts","B45","tier_A"),"PASS"),
    (("cosets","P0","classes","mu"),3),
    (("cosets","P0","smith",2),7),
    (("local_point_surface_c2",),1),
    (("actions","B45","continuous_LB"),312),
])
def test_handoff_mutation_is_detected(path,mutation):
    original = load("handoff_x21c.json")
    corrupted = deepcopy(original)
    cursor = corrupted
    for part in path[:-1]:
        cursor = cursor[part]
    cursor[path[-1]] = mutation
    assert corrupted!=normalized(handoff_payload(load("certificate.json")))
