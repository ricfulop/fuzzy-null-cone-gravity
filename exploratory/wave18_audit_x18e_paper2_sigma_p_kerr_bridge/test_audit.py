"""Check physics controls, serialized claims, and release hygiene."""
import copy
import csv
import json
from pathlib import Path
import unicodedata

import numpy as np
import pytest

from reproduce import headline, kerr
from spectrum import G, CondensedBudgetSix, Lift, pairs, published_replay

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_local_bytecode():
    yield
    for cache in HERE.rglob("__pycache__"):
        if not cache.relative_to(HERE).parts[0].startswith("."):
            for file in cache.glob("*.pyc"):
                file.unlink()
            if not any(cache.iterdir()):
                cache.rmdir()


@pytest.fixture(scope="session")
def data():
    return strict_json(HERE / "audit_results.json")


def strict_json(path):
    def reject(value):
        raise ValueError(value)

    def unique_fields(items):
        result = dict(items)
        assert len(result) == len(items)
        return result

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique_fields)


def test_paper_replay_and_cap_effect(data):
    independent = published_replay()
    assert independent["dimension"] == data["published"]["dimension"] == 2497
    assert np.allclose([r["norm"] for r in independent["budgets"]], [
        r["norm"] for r in data["published"]["budgets"]], atol=1e-14, rtol=0)
    rows = {r["B"]: r for r in independent["budgets"]}
    assert [rows[b]["norm"] for b in (6, 14, 24)] == pytest.approx(
        [0.1604771169, 0.1321015675, 0.0252588584], abs=1e-10)
    assert len(pairs(32, 26)[4]) > 2496


@pytest.mark.parametrize("rule", ("capped", "uncapped"))
def test_bare_support(rule, data):
    for row in data["pair_support"][rule]:
        assert row["edge"] > row["B"]
        assert row["box_mass_below_edge"] == 0.0
        q = row["lorentz_below_edge"]
        assert q[0] / q[1] == pytest.approx(1000, rel=1e-4)
    assert data["pair_support"][rule][0]["edge"] == 6.5


def test_sparse_lift_against_direct_matrix(data):
    sector = Lift(pairs(32, 14), 6, 14)
    eigenvalues = np.linalg.eigvalsh(sector.full_matrix(G).toarray())
    edge, _, weight = sector.edge(G)
    assert edge == pytest.approx(eigenvalues[0], abs=1e-10)
    assert weight > 0
    assert edge < 6.5
    assert data["lift"]["direct_check"]["edge"] == pytest.approx(edge, abs=1e-10)


def test_port_bright_counterexample(data):
    witness = data["lift"]["bright_signed_gain_example"]
    sector = Lift(pairs(32, witness["B_ext"]), witness["B"], witness["B_ext"])
    edge, _, residue = sector.edge(witness["g"])
    assert edge == pytest.approx(witness["pole"], abs=1e-9)
    assert residue == pytest.approx(witness["residue"], rel=1e-10)
    assert witness["carrier_band"][0] < edge < witness["carrier_band"][1]
    assert residue > 0


def test_lift_g_0p08_and_cutoff_margins(data):
    scans = {(r["B"], r["B_ext"]): r for r in data["lift"]["rows"] if r["g"] == G}
    for b in (6, 14, 24):
        series = [scans[b, cutoff]["edge"] for cutoff in (26, 40, 60, 80)]
        assert np.all(np.diff(series) <= 1e-9)
        assert series[0] > series[-1]
    assert scans[6, 80]["edge"] < 6.5
    assert scans[24, 80]["edge_minus_carrier_max"] > 0


def test_fixed_coupling_gain_crossing(data):
    results = {row["B_ext"]: row for row in data["lift"]["fixed_g_B6_extension"]}
    low, high = data["lift"]["bright_signed_gain_example"]["carrier_band"]
    solver = CondensedBudgetSix(pairs(32, 104), 104)
    edge, residue = solver.lowest_bright(G)
    assert edge == pytest.approx(2.7397263496277926, abs=1e-9)
    assert edge == pytest.approx(results[104]["edge"], abs=1e-9)
    assert residue == pytest.approx(results[104]["probe_residue"], abs=1e-12)
    assert low < results[112]["edge"] < edge < high
    assert residue > 0 and results[112]["probe_residue"] > 0


def test_maps_and_gain(data):
    values = kerr()
    assert values == data["kerr"]
    assert values["Q_c"]["geometric"]["Q_c_envelope"] == pytest.approx(3.743928202364384e-80, rel=1e-12, abs=0)
    assert values["Q_c"]["stress"]["Q_c_envelope"] == pytest.approx(3.1154128463014727e-40, rel=1e-12, abs=0)
    for event in values["events"].values():
        assert event["grid_b_22"] == pytest.approx(event["channels"]["2,2"]["b"], abs=1e-13)
        for channel in event["channels"].values():
            assert channel["margin"] < 0 and channel["gamma_min"] > 0


def test_track_replay_and_mutations():
    evidence = strict_json(HERE / "replay_evidence.json")
    assert evidence["pytest"] == {"passed": 38, "failed": 0, "skipped": 0, "warnings": 0}
    assert evidence["reproduce_completed"] and evidence["lean"]["n_mutations_rejected"] == 6
    mutants = evidence["original_handoff_mutations"]
    assert sum(mutant["rejected"] for mutant in mutants.values()) == 3
    assert not mutants["top-level operational template instruction"]["rejected"]


def leaves(document, prefix=()):
    if isinstance(document, dict):
        for key, value in document.items():
            yield from leaves(value, prefix + (key,))
    elif isinstance(document, list):
        for index, value in enumerate(document):
            yield from leaves(value, prefix + (index,))
    else:
        yield prefix, document


def test_all_serialized_headline_fields_and_mutations(data):
    expected = headline(data)
    handoff = strict_json(HERE / "wave19_handoff.json")
    assert handoff == expected
    for path, value in leaves(handoff):
        mutated = copy.deepcopy(handoff)
        item = mutated
        for key in path[:-1]:
            item = item[key]
        item[path[-1]] = "altered" if value != "altered" else None
        assert mutated != expected, path


def test_release_hygiene():
    banned = "".join(map(chr, (111, 114, 120)))
    for path in HERE.rglob("*"):
        relative = path.relative_to(HERE)
        if not path.is_file() or any(part.startswith(".") or part == "__pycache__" for part in relative.parts):
            continue
        content = path.read_text()
        assert banned not in content.lower(), path
        assert all(unicodedata.category(c) != "Cc" or c in "\n\t" for c in content), path
        if path.suffix == ".json":
            strict_json(path)
    with (HERE / "decisions.tsv").open() as handle:
        decisions = list(csv.DictReader(handle, delimiter="\t"))
    ids = [row["id"] for row in decisions]
    assert len(ids) == len(set(ids)) and ids
    assert (HERE / "report.md").read_text().rfind("## Honest Open Limits") != -1
