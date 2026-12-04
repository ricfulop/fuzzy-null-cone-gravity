"""Reproduction, negative controls and deliverable hygiene."""

import csv
import json
import shutil
import subprocess
from copy import deepcopy

import pytest

from reproduce import (
    CURVES, FLUX, N_TARGET, ROOT, build_handoff, effective_rows, parity_certificate, spectrum,
)


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for cache in ROOT.rglob("__pycache__"):
        if cache.is_dir():
            shutil.rmtree(cache)
    for bytecode in ROOT.rglob("*.pyc"):
        bytecode.unlink()


@pytest.fixture(scope="session")
def calculated():
    return build_handoff()


def invalid_constant(token):
    raise ValueError(f"Invalid JSON constant {token}")


def reject_duplicate_keys(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Repeated JSON key {key}")
        obj[key] = value
    return obj


def stored_handoff():
    return json.loads(
        (ROOT / "handoff.json").read_text(),
        parse_constant=invalid_constant,
        object_pairs_hook=reject_duplicate_keys,
    )


def verify_handoff(stored, expected):
    # Serialized comparison distinguishes booleans from integers.
    options = {"sort_keys": True, "allow_nan": False}
    assert json.dumps(stored, **options) == json.dumps(expected, **options)


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from leaves(child, (*path, key))
    elif isinstance(value, list):
        for key, child in enumerate(value):
            yield from leaves(child, (*path, key))
    else:
        yield path


def test_handoff_recomputes_all_fields(calculated):
    verify_handoff(stored_handoff(), calculated)


def test_every_serialized_leaf_mutation_is_caught(calculated):
    original = stored_handoff()
    for *parents, key in leaves(original):
        mutated = deepcopy(original)
        node = mutated
        for parent in parents:
            node = node[parent]
        node[key] = "MUTATED"
        with pytest.raises(AssertionError):
            verify_handoff(mutated, calculated)


def assert_family_total(tens):
    assert tuple(map(sum, zip(*tens, strict=True))) == (3, 3, 3)


def test_hypercharge_input_mutation_changes_expected_spectrum():
    assert_family_total(spectrum(N_TARGET)[0])
    wrong_pairings = (N_TARGET[0] + 1, *N_TARGET[1:])
    with pytest.raises(AssertionError):
        assert_family_total(spectrum(wrong_pairings)[0])


def test_kernel_and_effectivity(calculated):
    assert calculated["topology"]["smith"] == [[1, 0]]
    assert calculated["topology"]["kernel_square"] == -2
    assert effective_rows(FLUX) == [((8, 7), (4, 4))]
    assert effective_rows((1, -1)) == [((7, 8), (4, 4))]
    assert all(b["h0_and_eigenspace"][1] > 0 for b in calculated["bundles"].values())


def test_discriminants_and_tate(calculated):
    assert calculated["monodromy"]["specialized_degree"] == [8, 4]
    assert calculated["monodromy"]["gcd_degrees"] == [0, 0, 0]
    assert calculated["tate"]["vanishing_generic_on_S"] == [0, 0, 5]
    assert calculated["tate"]["generic_fibre"] == "split I5"


def test_point_loci(calculated):
    special = calculated["special_loci"]
    assert (special["a1_dot_c"], special["a7_dot_a8"]) == (6, 2)
    assert special["distinct_forced_nonminimal_points"] == 8
    assert special["5_13_certified_nodes_at_nonminimal_points"] == 6
    assert special["5_3_component_flux_degrees"] == [-1, -1, 1, 1]


def test_curve_and_parity_obstructions(calculated):
    parity = parity_certificate()
    assert (parity["printed_c"], parity["forced_c"]) == (1, -1)
    assert parity["odd_singlets_after_correction"] == [3, 6, 7]
    assert tuple(calculated["curve_data"][curve]["N"] for curve in CURVES) == N_TARGET
    assert calculated["families_Q_u_e_d_L"] == [3] * 5
    assert calculated["Higgs_index_pairs_before_lifting"] == 2
    assert calculated["net_Higgs_triplets"] == 0
    mode = calculated["equivariant_10_5"]["u_c_on_10_5"]
    assert mode["even_odd_multiplicity"] == [1, 1]
    assert mode["table10_even_odd_target"] == [0, 2]
    assert calculated["selection_rules"]["udd_with_even_u_c_and_mu_singlet"] == {
        "charge": [0, 0], "parity": 1,
    }
    assert calculated["selection_rules"]["mixed_Y_U1_U1_anomaly"] == [[-18, -12], [-12, -8]]
    assert calculated["verdict"]["repaired_diagonal_line_bundle"] == "STOP"


def test_report_and_decision_hygiene():
    banned = bytes((111, 114, 120))
    for path in ROOT.iterdir():
        assert path.is_file() or path.name == "__pycache__"
        if path.is_file():
            assert banned not in path.name.lower().encode()
            contents = path.read_bytes()
            assert banned not in contents.lower()
            assert not any((byte < 32 and byte not in (9, 10)) or byte == 127 for byte in contents)
    report = (ROOT / "report.md").read_text()
    assert "## Honest Open Limits" in report
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN", "CERTIFIED", "NUMERICAL"):
        assert label in report
    with (ROOT / "decisions.tsv").open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    assert all(len(row) == 4 for row in rows)
    assert len(rows) == len({tuple(row) for row in rows}) == len({row[0] for row in rows})
    messages = subprocess.check_output(
        ["git", "log", "--format=%B", "35f67a9beda43ede9f3e26620517ffbb4a975e1b..HEAD"],
        cwd=ROOT,
    )
    assert banned not in messages.lower()
