import pytest

from reproduce import (
    FOLDER, GATE, HANDOFF, certificate, chain_oracle, decode, encode, handoff,
    marginal_box, verify_handoff,
)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in FOLDER.rglob("*.pyc"):
        path.unlink()
    for path in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        path.rmdir()


DESIGN = decode(GATE.read_bytes())


@pytest.mark.parametrize("case", DESIGN["cases"], ids=[case["id"] for case in DESIGN["cases"]])
def test_frozen_intervals(case):
    assert certificate(case["ratios"], case["cosines"]) == case["expected"]
    assert chain_oracle(case["ratios"], case["cosines"]) == case["expected"]


def test_marginal_box():
    assert handoff()["marginal_box_control"] == DESIGN["marginal_box_control"]


def test_single_bin_marginal_box():
    cosines = [["-1/2", "1/2"]]
    assert marginal_box([], cosines) == certificate([], cosines) == {
        "lower": "-1/2",
        "upper": "1/2",
        "verdict": "UNRESOLVED",
    }


@pytest.mark.parametrize("payload", ["NaN", "Infinity", "-Infinity", '{"a": 1, "a": 2}'])
def test_reject_noninteroperable_json(payload):
    with pytest.raises(ValueError):
        decode(payload)


def test_key_bound_mutation():
    case = DESIGN["cases"][0]
    weakened = certificate([[1, 3], [1, 2]], case["cosines"])
    with pytest.raises(AssertionError):
        assert weakened == case["expected"]
    assert weakened["lower"] == "0"
    assert weakened["verdict"] == "UNRESOLVED"


@pytest.mark.parametrize(
    ("ratios", "cosines"),
    [([], []), ([[0, 1]], [[0, 1], [0, 1]]), ([], [[0, 2]]), ([], [[0.0, 1]])],
)
def test_invalid_inputs(ratios, cosines):
    with pytest.raises(ValueError):
        certificate(ratios, cosines)


def test_handoff_leaf_tampering():
    payload = HANDOFF.read_text(encoding="utf-8")
    verify_handoff(payload)
    data = decode(payload)
    items = [data, data["marginal_box_control"], *data["cases"]]
    for item in items:
        for key in item:
            old = item[key]
            item[key] = "biased"
            with pytest.raises(ValueError, match="differs"):
                verify_handoff(encode(data))
            item[key] = old


def test_hygiene():
    banned = bytes((111, 114, 120)).decode("ascii")
    for path in FOLDER.iterdir():
        if path.is_file():
            assert banned not in path.read_text(encoding="utf-8").casefold()
    rows = (FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows))
    assert "## Honest Open Limits" in (FOLDER / "report.md").read_text(encoding="utf-8")
