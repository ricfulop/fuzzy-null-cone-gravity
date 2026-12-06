import copy
from fractions import Fraction as F
from shutil import rmtree
from types import SimpleNamespace
import pytest

from model24 import Model
from fixed import moment, factor_strata
from cones import Cone
from mass import Mass
from reproduce import ROOT, check_handoff, data, read, results
from verify import dual_face, verify_generic

HANDOFF = read("wave24_handoff.json")
WITNESS = read("certificates/witness.json")


@pytest.fixture(scope="session", autouse=True)
def cleanup():
    yield
    for path in sorted(ROOT.rglob("__pycache__"), reverse=True):
        if path.exists():
            rmtree(path)
    for path in ROOT.rglob("*.pyc"):
        path.unlink()


@pytest.fixture(scope="session")
def runs():
    return data()


@pytest.fixture(scope="session")
def model():
    return Model()


def leaves(obj, path=()):
    if isinstance(obj, (dict, list)) and obj:
        iterator = obj.items() if isinstance(obj, dict) else enumerate(obj)
        for k, x in iterator:
            yield from leaves(x, path + (k,))
    else:
        yield path


@pytest.mark.parametrize("path", list(leaves(HANDOFF)), ids=lambda x: ".".join(map(str, x)))
def test_each_handoff_value_is_checked(path, runs):
    good = results(runs, WITNESS)
    check_handoff(HANDOFF, good)
    mutant = copy.deepcopy(HANDOFF)
    branch = mutant
    for k in path[:-1]:
        branch = branch[k]
    branch[path[-1]] = {"mutated": True}
    with pytest.raises(AssertionError):
        check_handoff(mutant, good)


def test_figures_and_text_hygiene():
    banned = "".join(map(chr, (111, 114, 120)))
    for path in ROOT.rglob("*"):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        payload = path.read_bytes()
        assert path.suffix not in (".pdf", ".png")
        assert not any((b < 32 and b not in (9, 10)) or b == 127 for b in payload)
        assert banned not in payload.decode().casefold()
        if path.suffix == ".json":
            read(path.relative_to(ROOT))
    decisions = (ROOT / "decisions.tsv").read_text().splitlines()
    assert len(set(decisions)) == len(decisions)
    assert len({line.split("\t")[0] for line in decisions}) == len(decisions)
    report = (ROOT / "report.md").read_text()
    assert report.rfind("\n## ") == report.index("\n## Honest Open Limits")
    lean = (ROOT / "Checks.lean").read_text()
    assert "sorry" not in lean and "native_decide" not in lean


def test_controls_and_denominators(runs):
    out = results(runs, WITNESS)
    assert read("results.json") == out
    assert [r["summary"]["target_parts"] for r in runs] == [512, 1024]
    assert [r["summary"]["target_patterns"] for r in runs] == [1632, 25920]
    assert runs[0]["summary"]["grades"] == {"EXCLUDED-DFLAT": 512}
    assert runs[0]["summary"]["projected_lifts"] == 15360
    assert runs[1]["summary"]["projected_lifts"] == 36864
    generic = runs[1]["certificates"]["generic"]
    assert len(generic) == 112
    assert all(r["D1"] == "PASS" and r["upper"] == r["lower"] == [6, 3] for r in generic)
    assert out["controls"]["published"] == {
        "abelian_rank": 7, "higgs_bound": 5, "triplet_bound": 3, "unbroken_U1": 2,
    }
    assert out["controls"]["aligned_upper"] == [[4, 2]] * 7
    assert [t["grade"] for t in out["controls"]["T1_T2"]] == ["CERTIFIED_NULL"] * 2


def test_cone_mutation_and_generic_certificates(runs, model):
    cone = Cone(model)
    mass = Mass(model)
    row = next(r for r in runs[0]["certificates"]["projected_patterns"] if r["duals"])
    assert dual_face(cone, tuple(row["initial"]), row["duals"]) == tuple(row["face"])
    zero = {"dual": [0] * cone.n}
    with pytest.raises(ValueError):
        cone.check(tuple(row["initial"]), zero)
    for row in runs[1]["certificates"]["generic"]:
        verify_generic(cone, mass, row)


def test_nonaligned_off_diagonal_cancellation_and_fi_sign():
    toy = SimpleNamespace(trace=(2,), blocks=(("z", 2),),
                          q={"z1": (-1,), "z2": (-1,)}, block={"z1": ("z", 1), "z2": ("z", 1)})
    vectors = {"z1": (F(3, 5), F(4, 5)), "z2": (F(-4, 5), F(3, 5))}
    assert moment(toy, {"z1": vectors["z1"]})[1]["z"][0][1] != 0
    assert moment(toy, vectors) == ([0], {"z": [[0, 0], [0, 0]]})
    assert moment(toy, vectors, fi=-1)[0] == [-4]
    assert moment(toy, {"z1": vectors["z1"], "z2": vectors["z1"]})[1]["z"][0][1] != 0


def test_weyl_and_unused_slot_enumeration():
    classes = factor_strata(2, (F(0),))
    assert ((F(0), F(0)), (), ()) in classes
    assert ((), (2,), (F(1, 2),)) in classes
    assert ((), (1, 1), None) in classes
    assert not any(len(x[0]) == 1 for x in classes)


def test_joint_witness_and_frozen_grade_flip(runs, model):
    from witness import check
    from verify import normalize
    cone = Cone(model)
    mass = Mass(model)
    raw = read("certificates/odd_candidate_0.json")
    checked = normalize(check(model, cone, mass, raw, runs[1]["certificates"]))
    assert checked == WITNESS
    assert WITNESS["upper_marked_triplet_full"] == [5, 3, 5]
    assert WITNESS["parity"]["order_on_reconstructed_fields"] == 2
    assert WITNESS["rank_U1"] == 8
    assert results(runs, checked)["verdict"] == "WITNESS"
    mutant = copy.deepcopy(checked)
    mutant["grades"]["C2"] = "OPEN"
    assert results(runs, mutant)["verdict"] == "CLOSED-COVERAGE"
    raw["FI"][0] = str(int(raw["FI"][0]) + 1)
    with pytest.raises(AssertionError):
        check(model, cone, mass, raw, runs[1]["certificates"])
