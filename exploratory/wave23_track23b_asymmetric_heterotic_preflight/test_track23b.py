"""Physics replay, mutation checks, and folder hygiene."""
from copy import deepcopy
from pathlib import Path
import hashlib
import json
from math import atanh
import re
import subprocess

import pytest

from fermions import Model, benchmark, reachability, target
from inputs import ROOT, read_gate
from lattice import charge_tests
from lean_cert import run_certificates
from partition import coefficient_integral, coefficients
from reproduce import DESIGN_COMMIT, handoff, spectrum_results, vacuum_results
from checks import scalar_yukawa_support

BANNED = chr(111)+chr(114)+chr(120)


def strict_load(name):
    def invalid(token):
        raise ValueError(token)

    def unique(pairs):
        row = dict(pairs)
        assert len(row) == len(pairs)
        return row

    return json.loads((ROOT/name).read_text(), parse_constant=invalid, object_pairs_hook=unique)


def equivalent(actual, expected):
    return json.dumps(actual, sort_keys=True, allow_nan=False) == json.dumps(expected, sort_keys=True, allow_nan=False)


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for folder in sorted(ROOT.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        folder.rmdir()


@pytest.fixture(scope="session")
def live():
    model = target()
    spec = spectrum_results(model)
    vac = vacuum_results(model, spec)
    breaking = charge_tests(model,spec)
    breaking["scalar_yukawa_necessary_support"] = scalar_yukawa_support(spec)
    return spec,vac,breaking


def test_archived_results(live):
    spec,vac,breaking = live
    assert equivalent(strict_load("spectrum.json"),spec)
    assert equivalent(strict_load("breaking.json"),breaking)
    archived = strict_load("vacuum_energy.json")
    # Physical tolerances, with exact matching of integer coefficient data.
    assert archived["q_coefficients_through_each_exponent_1"] == vac["q_coefficients_through_each_exponent_1"]
    for key in ("raw_integral", "Lambda_over_M4", "difference", "printed_series_only_Lambda_over_M4"):
        assert archived[key] == pytest.approx(vac[key], abs=2e-10)
    assert archived["dilaton"] == vac["dilaton"]


def test_controls():
    measured = json.loads(json.dumps(reachability()))
    assert measured == read_gate()["reachability"]
    assert measured["status"] == "PASS"
    assert measured["negative_control"] == "FAIL"
    assert measured["bosons"] == measured["fermions"] == 7584
    assert coefficients(benchmark(), 1) == {}
    assert coefficient_integral({(0,0): 1})["raw"] == pytest.approx(atanh(.5), abs=2e-10)
    m = target()
    phases = list(m.phases)
    phases[0] = phases[0][:1] + "-" + phases[0][2:]
    mutated = Model(m.basis_sets, phases, m.names)
    assert mutated.validate_input() == ["reciprocity:0,1"]
    with pytest.raises(ValueError, match="reciprocity"):
        mutated.spectrum()


def test_headlines(live):
    s,v,b = live
    assert s["modularity"]["fourfold_overlap_tests"] == 495
    assert s["modularity"]["extended_S_unordered_pairs"] == 130816
    assert not s["modularity"]["basis_and_generator_errors"]
    assert not s["modularity"]["extended_ST_errors"]
    assert s["sector_count"] == 512 and s["massless_sectors"] == 25
    assert s["net_left_families"] == s["net_right_families"] == 6
    assert s["independent_family_weight_traces"] == {f"b{i}":[2,2] for i in (1,2,3)}
    assert s["massless_fermions"] == 528 and s["massless_bosons"] == 824
    assert s["gauge_vectors_per_helicity"] == 51
    assert s["NF_minus_NB"] == -296
    assert len(s["preprojection_tachyons"]) == 3
    assert not any(t["survivors"] for t in s["preprojection_tachyons"])
    assert s["moduli"]["geometric_survivors"] == 0
    assert s["moduli"]["additional_commuting_current_products"] == 6
    assert not s["fractional_zero_color_weight_states"]
    assert v["raw_integral"] == pytest.approx(98.3722222190594, abs=2e-7)
    assert v["Lambda_over_M4"] == pytest.approx(-0.03155898398921, abs=6.5e-11)
    assert v["rounding_comparison"] == "FAIL"
    assert v["coefficient_integrations"][-1]["absolute_tail_bound"] < 3e-16
    assert v["dilaton"]["matter_screens"]["massless_weyl_trace_of_doubled_abelian_charges"] == [0]*6
    assert [r["b0"] for r in v["dilaton"]["matter_screens"]["hidden_SU2_beta"]] == ["-4"]*8
    assert b["realizable_sector_cosets"] == 512
    assert b["hypercharge_12Y_covector_divisor"] == 2
    assert b["remaining_cartan_rank"] == 12 and b["candidate_vev_lattice_smith"] == [1]*7
    assert not b["nontrivial_finite_factors"]
    assert all(sum(x*x for x in r["sum_times_2"]) == 0 for r in b["dimension_six_charge_witnesses"].values())
    assert [len(row["entries"]) for row in b["scalar_yukawa_necessary_support"]] == [1]*6


def test_handoff(live):
    spec,vac,breaking = live
    archived = strict_load("wave24_handoff.json")
    expected = handoff(spec, vac, breaking)
    # Exact handoff agreement with serialized source results, which are independently replayed.
    frozen_vac = strict_load("vacuum_energy.json")
    expected["vacuum_energy"] = {k:frozen_vac[k] for k in expected["vacuum_energy"]}
    assert equivalent(archived, expected)


def node_paths(node, prefix=()):
    if isinstance(node, dict):
        for key,val in node.items():
            path = (*prefix,key)
            yield path
            yield from node_paths(val, path)
    elif isinstance(node, list):
        for key,val in enumerate(node):
            path = (*prefix,key)
            yield path
            yield from node_paths(val, path)


HANDOFF = strict_load("wave24_handoff.json")


@pytest.mark.parametrize("path", list(node_paths(HANDOFF)), ids=lambda p: ".".join(str(x) for x in p))
def test_each_handoff_node_rejects_mutation(path, live):
    spec,vac,breaking = live
    expected = handoff(spec, strict_load("vacuum_energy.json"), breaking)
    bad = deepcopy(HANDOFF)
    current = bad
    for key in path[:-1]:
        current = current[key]
    value = current[path[-1]]
    if isinstance(value, str):
        replacement = value + " modified"
    elif isinstance(value, (float,int)):
        replacement = value + 1
    elif isinstance(value, list):
        replacement = value + ["extra"]
    elif isinstance(value, dict):
        replacement = dict(value, mutation=True)
    else:
        replacement = "modified type"
    current[path[-1]] = replacement
    assert not equivalent(bad,expected)


def test_lean():
    records = run_certificates()
    assert sum("depends on axioms:" in r for r in records) == 7
    assert sum("rejected by kernel check" in r for r in records) == 3


def test_artifact_hygiene():
    report = (ROOT/"report.md").read_text()
    severity = re.findall(r"^\*\*(CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN) ",report,flags=re.M)
    assert {k:severity.count(k) for k in set(severity)} == {
        "CRITICAL":1, "MAJOR":2, "MINOR":1, "VERIFIED_PASS":5, "OPEN":3}
    assert report.rfind("## ") == report.index("## Honest Open Limits")
    for path in ROOT.rglob("*"):
        if path.is_dir():
            continue
        assert path.suffix in (".py",".md",".lean",".json",".tsv")
        text = path.read_text()
        assert BANNED not in text.lower(), path.name
        assert not re.search(r"[\x00-\x08\x0b-\x1f\x7f]",text), path.name
        if path.suffix == ".json":
            strict_load(str(path.relative_to(ROOT)))
    tsv = (ROOT/"decisions.tsv").read_text().splitlines()
    assert all(len(row.split("\t"))==3 for row in tsv)
    assert len(tsv)==len(set(tsv))
    assert len({row.split("\t")[0] for row in tsv}) == len(tsv)
    lean = (ROOT/"Track23B.lean").read_text()
    assert not re.search(r"\b(?:sorry|native_decide)\b", lean)
    gate = ROOT/"design_gate.json"
    assert hashlib.sha256(gate.read_bytes()).hexdigest() == "a63a0b2b41a606bde62d236c1ef7cd663bb0bd0a22b1c153d920aa97a5524c24"
    repo = subprocess.run(["git","rev-parse","--show-toplevel"],cwd=ROOT,capture_output=True,text=True)
    if repo.returncode == 0 and (Path(repo.stdout.strip())/"exploratory") in ROOT.parents:
        log = subprocess.check_output(["git","log","--format=%s",DESIGN_COMMIT+"^..HEAD","--","."],cwd=ROOT,text=True)
        assert BANNED not in log.lower()
        assert log.count("Freeze Wave 23B asymmetric heterotic design and reachability controls") == 1
