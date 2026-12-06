from fractions import Fraction

import pytest

from reproduce import (
    FOLDER, HANDOFF, chi_square_cap, decode, draw_floor, encode, handoff,
    mixture_chi_square, sharp_mixture, verify_handoff,
)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for path in FOLDER.rglob("*.pyc"):
        path.unlink()
    for path in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        path.rmdir()


@pytest.mark.parametrize("moment,width", [(Fraction(1, 32), 2), (Fraction(1, 256), Fraction(1, 8))])
def test_exact_endpoint_controls(moment, width):
    assert chi_square_cap(moment, width) == sharp_mixture(moment, width)


def test_stress_mutation():
    moment, error = Fraction(1, 162755), Fraction(1, 20)
    assert draw_floor(moment, Fraction(1, 8), error) > 100_000_000_000
    with pytest.raises(AssertionError):
        assert draw_floor(moment, Fraction(1), error) > 100_000_000_000


@pytest.mark.parametrize("moment,width", [(0, 1), (Fraction(1, 2), 1), (Fraction(1, 16), 0), (Fraction(1, 16), 3)])
def test_invalid_domain(moment, width):
    with pytest.raises(ValueError):
        chi_square_cap(moment, width)


def test_width_and_error_monotone():
    moment, error = Fraction(1, 256), Fraction(1, 20)
    assert draw_floor(moment, Fraction(1, 4), error) > draw_floor(moment, 2, error)
    assert draw_floor(moment, 1, Fraction(1, 100)) > draw_floor(moment, 1, error)


def test_boolean_query_is_invalid():
    moment = Fraction(1, 4)
    with pytest.raises(ValueError, match="cosine width"):
        chi_square_cap(moment, True)
    with pytest.raises(ValueError, match="rational error"):
        draw_floor(moment, 1, False)


@pytest.mark.parametrize("masses", [[1, 1], [2, -1], [True, 0], [1]])
def test_invalid_mixture(masses):
    with pytest.raises(ValueError, match="mass"):
        mixture_chi_square(Fraction(1, 4), [-1, 1], masses)


def test_mixture_zero_mass_is_allowed():
    assert mixture_chi_square(Fraction(1, 4), [-1, 1], [1, 0]) == 0


@pytest.mark.parametrize("payload", ["NaN", "Infinity", "-Infinity", '{"a": 1, "a": 2}'])
def test_reject_noninteroperable_json(payload):
    with pytest.raises(ValueError):
        decode(payload)


def test_every_handoff_field():
    payload = HANDOFF.read_text(encoding="utf-8")
    verify_handoff(payload)
    data = decode(payload)
    assert len(data["rows"]) == len(handoff()["rows"]) == 20
    for item in [data, *data["rows"]]:
        for key in item:
            original = item[key]
            item[key] = "tampered"
            with pytest.raises(ValueError, match="differs"):
                verify_handoff(encode(data))
            item[key] = original


def test_hygiene():
    banned = bytes((111, 114, 120)).decode("ascii")
    for path in FOLDER.iterdir():
        if path.is_file():
            assert banned not in path.read_text(encoding="utf-8").casefold()
    rows = (FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows))
    assert "## Honest Open Limits" in (FOLDER / "report.md").read_text(encoding="utf-8")
