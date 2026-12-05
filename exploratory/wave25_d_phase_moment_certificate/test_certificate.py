from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random

import pytest

from reproduce import (
    FOLDER,
    GATE,
    HANDOFF,
    decode_json,
    encode_json,
    phase_interval,
    verify_handoff,
)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for file in FOLDER.rglob("*.pyc"):
        file.unlink()
    for directory in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        directory.rmdir()


GATE_CASES = decode_json(GATE.read_bytes())["frozen_cases"]


@pytest.mark.parametrize("case", GATE_CASES, ids=[case["id"] for case in GATE_CASES])
def test_frozen_case(case):
    assert phase_interval(case["bins"]) == case["expected"]


def exhaustive_interval(bins):
    """Small independent oracle that tries every mass endpoint vector."""
    rows = [tuple(map(Fraction, row)) for row in bins]
    masses = list(product(*(row[:2] for row in rows)))
    return tuple(
        extreme(
            sum(mass * row[column] for mass, row in zip(point, rows)) / sum(point)
            for point in masses
        )
        for extreme, column in ((min, 2), (max, 3))
    )


def test_endpoint_oracle():
    rng = Random(25025)
    for _ in range(128):
        bins = []
        for index in range(rng.randint(1, 6)):
            mass = Fraction(rng.randint(1 if index == 0 else 0, 9), rng.randint(1, 7))
            high = mass + Fraction(rng.randint(0, 9), rng.randint(1, 7))
            cosine = sorted(Fraction(rng.randint(-8, 8), 8) for _ in range(2))
            bins.append([str(value) for value in (mass, high, *cosine)])
        actual = phase_interval(bins)
        assert (Fraction(actual["lower"]), Fraction(actual["upper"])) == exhaustive_interval(bins)


def test_common_normalization_and_order_invariance():
    bins = GATE_CASES[0]["bins"]
    scaled = [
        [str(Fraction(low) * 3 / 11), str(Fraction(high) * 3 / 11), a, b]
        for low, high, a, b in reversed(bins)
    ]
    assert phase_interval(scaled) == phase_interval(bins)


def test_zero_width_exact_cancellation():
    assert phase_interval([[1, 1, -1, -1], [1, 1, 1, 1]]) == {
        "lower": "0",
        "upper": "0",
        "verdict": "UNRESOLVED",
    }


def test_frozen_claim_detects_omitted_mass_mutation():
    case = GATE_CASES[0]
    changed = case["bins"] + [[0, 2, -1, 1]]
    with pytest.raises(AssertionError):
        assert phase_interval(changed) == case["expected"]
    assert phase_interval(changed)["verdict"] == "UNRESOLVED"


@pytest.mark.parametrize(
    "bins",
    [
        [],
        [[1, 2, 0]],
        [[0, 1, 0, 1]],
        [[-1, 2, 0, 1]],
        [[2, 1, 0, 1]],
        [[1, 2, -2, 1]],
        [[1, 2, 1, 0]],
        [[True, 2, 0, 1]],
        [[1.0, 2, 0, 1]],
        [[1, 2, "-1/0", 1]],
    ],
)
def test_invalid_bounds(bins):
    with pytest.raises(ValueError):
        phase_interval(bins)


@pytest.mark.parametrize("payload", ["NaN", "Infinity", "-Infinity", '{"a": 1, "a": 2}'])
def test_non_interoperable_input_fails(payload):
    with pytest.raises(ValueError):
        decode_json(payload)


def test_committed_handoff_and_every_headline():
    payload = HANDOFF.read_text(encoding="utf-8")
    verify_handoff(payload)

    def check_tamper(container, key):
        original = container[key]
        container[key] = "tampered"
        with pytest.raises(ValueError, match="differs from exact replay"):
            verify_handoff(encode_json(data))
        container[key] = original

    data = decode_json(payload)
    for key in data:
        check_tamper(data, key)
    for case in data["cases"]:
        for key in case:
            check_tamper(case, key)


def test_artifact_hygiene():
    banned = "".join(map(chr, [111, 114, 120]))
    for file in FOLDER.iterdir():
        if file.is_file():
            assert banned not in file.read_text(encoding="utf-8").casefold(), file
            if file.suffix == ".json":
                decode_json(file.read_bytes())
    decisions = Path(FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(decisions) == len(set(decisions))
    assert all(line.count("\t") == 1 for line in decisions)
    assert "## Honest Open Limits\n" in (FOLDER / "report.md").read_text(encoding="utf-8")
