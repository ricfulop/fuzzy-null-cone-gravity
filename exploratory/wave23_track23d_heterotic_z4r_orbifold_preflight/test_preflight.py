from copy import deepcopy
from hashlib import sha256
import re
from subprocess import run

import pytest

from lean_replay import lean_source, verify_lean
from marked_model import embedding, invariance
from mass_shell import benchmark, dot
from reproduce import ROOT, data_replay, encode, handoff, json_read


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for cache in ROOT.rglob("*.pyc"):
        cache.unlink()
    for directory in sorted(ROOT.rglob("__pycache__"), reverse=True):
        directory.rmdir()


@pytest.fixture(scope="session")
def calculated():
    return data_replay()


def test_frozen_design_and_provenance():
    spec = json_read(ROOT / "design_gate.json")
    payload = (ROOT / "design_gate.json").read_bytes()
    assert sha256(payload).hexdigest() == "c7d08f93f46407c6a5ab5236c6ec46e8b6bc6f209ab0e6c566181ef43c1ab4e8"
    if run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True).returncode:
        # The artifact mirror carries the frozen bytes without the Git worktree.
        return
    location = ROOT.relative_to(ROOT.parents[1]) / "design_gate.json"
    frozen = run(["git", "show", f"81fe2300f1c64d38ee3c547edf9feacc6c0a54e7:{location}"],
                 cwd=ROOT, capture_output=True, check=True).stdout
    assert frozen == payload
    for prefix in ("c3c4dca", "a0a5f68", "417c8be"):
        cmd = ["git", "merge-base", "--is-ancestor", prefix, "HEAD"]
        assert run(cmd, cwd=ROOT, check=False).returncode == 1
    assert run(["git", "merge-base", "--is-ancestor", spec["base"], "HEAD"],
               cwd=ROOT, check=False).returncode == 0


def test_spectrum_engine_controls():
    spec = json_read(ROOT / "design_gate.json")["controls"]["benchmark"]
    results = {"published_standard_embedding": benchmark(spec), "nonmodular_shift": benchmark(spec, bad=True)}
    assert [r["status"] for r in results.values()] == ["PASS", "FAIL"]
    assert (ROOT / "reachability.json").read_text() == encode(results)


def test_marked_wilson_mutation():
    spec = json_read(ROOT / "design_gate.json")["input"]
    spec["wilson_lines"]["W6"][0] += 1
    assert invariance(embedding(spec))["status"] == "FAIL"


def test_json_replays(calculated):
    d, s, z, v = calculated
    for name, data in (("spectrum", s), ("z4r_charges", z), ("vacuum", v), ("wave24_handoff", handoff(d, s, z, v))):
        parsed = json_read(ROOT / f"{name}.json")
        assert encode(parsed) == encode(data)


def test_marked_spectrum_and_anomalies(calculated):
    _, s, z, _ = calculated
    assert s["modular_invariance"]["status"] == "PASS"
    assert s["modular_invariance"]["free_embedding_order"] == 4
    assert s["modular_invariance"]["local_checks"] + s["modular_invariance"]["free_checks"] == 512
    assert s["modular_invariance"]["local_failures"] == s["modular_invariance"]["free_failures"] == 0
    assert s["free_cover_pairs_replayed"] == 24
    assert s["sectors"] == {"T01": 26, "T10": 32, "T11": 22, "U1": 4, "U2": 4, "U3": 4}
    assert s["representation_count"] == 92
    assert s["weight_count"] == 178
    assert str(s["k_Y"]) == "5/3"
    assert s["fractional_charge_exotics"] == []
    assert s["anomalies"]["Tr_Y"] == s["anomalies"]["Tr_Y_cubed"] == 0
    assert s["anomalies"]["Cartan_cubic_factorization_mismatches"] == []
    assert s["anomalies"]["Tr_Qanom_printed_units"] == 360
    assert list(s["anomalies"]["mixed_Qanom_printed_units_nonabelian"].values()) == [15] * 5
    assert list(z["anomalies"]["unlifted_nonabelian"].values()) == [3, 1, 7, 1, 3]
    assert z["anomalies"]["A_gravity_unlifted"] == 28
    assert z["anomalies"]["A_gravity_mod_2"] == z["anomalies"]["A_gravity_required_mod_2"] == 0


def test_vacuum_obstruction(calculated):
    d, s, _, v = calculated
    u = v["unbroken"]
    cartan = u["extra_generator"]
    assert cartan == (0, 0, 0, 2, 2, 2, 2, 2, 0, 0, 0, 0, 5, 5, 0, 0)
    assert len(u["massless_abelian"]) == 2
    assert u["invariant_composite_charge_rank"] == 7
    assert u["D_stratum_dimension_excluding_geometric_moduli"] == 19
    assert set(u["surviving_abelian_cubic_traces"].values()) == {0}
    assert u["extra_level"] == 140
    assert str(u["visible_B_minus_L_level"]) == "20/3"
    assert (u["charged_singlet_positive"], u["charged_singlet_negative"]) == (13, 10)
    assert u["charged_singlet_all_parity_odd"]
    fields = {f["label"]: f for f in s["matter"]}
    support = [(fields[n]["weights"][i - 1], fields[n]["R_components"][i - 1])
               for n, ii in d["input"]["vev_components"].items() for i in ii]
    assert all(dot(w, cartan) == 0 and r == 0 for w, r in support)
    spin = (1, *cartan[1:])
    assert any(dot(w, spin) != 0 for w, _ in support)
    assert v["D_flat"]["FI_witness_in_printed_charge_units"] == -30
    assert min(v["D_flat"]["component_norm_squared_witness"].values()) > 0
    assert v["F_flat"]["generic_independent_constraint_directions"] == 23
    assert v["F_flat"]["dimension_count_if_transverse_solutions_exist"] == 2
    assert v["F_flat"]["status"] == "OPEN"


def test_couplings_and_operators(calculated):
    _, _, _, v = calculated
    mass = v["couplings"]
    assert mass["Higgs"]["formal_rank"] == mass["Higgs"]["linear_formal_rank"] == 5
    assert mass["triplets"]["formal_rank"] == 3
    assert mass["triplets"]["linear_formal_rank"] == 2
    assert mass["triplets"]["entries"][0][0]["order"] == 5
    assert mass["hidden_z_doublets"]["formal_rank"] == 2
    assert [p["generic_structural_rank"] for p in mass["leading_Yukawas"].values()] == [3, 2, 2]
    assert [p["charge_mod_4"] for p in v["operator_selection"].values()] == [0, 1, 3, 3, 3, 0, 0, 2]
    assert not any(p["allowed_by_both_perturbatively"] for p in v["operator_selection"].values())
    assert v["operator_selection"]["Weinberg"]["extra_charge"] == -10


def iter_paths(value, prefix=()):
    if isinstance(value, dict):
        entries = value.items()
    elif isinstance(value, list):
        entries = enumerate(value)
    else:
        return
    for key, child in entries:
        path = (*prefix, key)
        yield path
        yield from iter_paths(child, path)


HANDOFF_PATHS = list(iter_paths(json_read(ROOT / "wave24_handoff.json")))


@pytest.mark.parametrize("path", HANDOFF_PATHS, ids=[".".join(map(str, p)) for p in HANDOFF_PATHS])
def test_every_handoff_field_rejects_mutation(calculated, path):
    expected = encode(handoff(*calculated))
    actual = json_read(ROOT / "wave24_handoff.json")

    def validate(value):
        assert encode(value) == expected

    validate(actual)
    altered = deepcopy(actual)
    parent = altered
    for key in path[:-1]:
        parent = parent[key]
    value = parent[path[-1]]
    parent[path[-1]] = False if value is True else True if value is False else "__mutation__"
    with pytest.raises(AssertionError):
        validate(altered)


def test_lean_matches_and_mutations_replay(calculated):
    d, s, _, v = calculated
    path = ROOT / "Checks.lean"
    assert path.read_text() == lean_source(d["input"], s, v)
    result = verify_lean(path)
    assert result == json_read(ROOT / "lean_status.json")
    assert result["theorems"] == 5
    assert sum(row["failed"] for row in result["mutations"]) == 4


def test_hygiene():
    forbidden = bytes((111, 114, 120))
    for path in ROOT.rglob("*"):
        assert forbidden not in path.name.encode().lower()
        if path.is_file() and path.suffix != ".pyc":
            payload = path.read_bytes()
            assert forbidden not in payload.lower(), path.name
            if path.suffix != ".pdf":
                assert re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", payload) is None, path.name
            if path.suffix == ".json":
                json_read(path)
    if not run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True).returncode:
        commit_msgs = run(["git", "log", "--format=%B",
                           "35f67a9beda43ede9f3e26620517ffbb4a975e1b..HEAD"],
                          cwd=ROOT, check=True, capture_output=True).stdout
        assert forbidden not in commit_msgs.lower()
    assert not list(ROOT.rglob("*.png"))
    assert list(ROOT.rglob("*.pdf")) == [ROOT / "sources" / "1012.4574v1" / "source.pdf"]
    decisions = (ROOT / "decisions.tsv").read_text().splitlines()[1:]
    assert len(decisions) == len(set(decisions))
    ids = [row.split("\t")[0] for row in decisions]
    assert len(ids) == len(set(ids))
    sources = (ROOT / "sources" / "manifest.tsv").read_text().splitlines()[1:]
    for row in sources:
        url, filename, digest = row.split("\t")
        assert url.startswith("https://")
        assert sha256((ROOT / "sources" / filename).read_bytes()).hexdigest() == digest
    doc = (ROOT / "report.md").read_text()
    assert doc.rindex("### Honest Open Limits") == doc.rindex("###")
    assert all(v in doc for v in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"))
