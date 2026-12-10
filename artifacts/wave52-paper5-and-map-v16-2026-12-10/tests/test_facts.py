from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify_facts as v


def test_campaign_ledger():
    baseline, increments, helpers = v.theorem_ledger()
    assert sum(baseline) == 8288
    assert sum(increments) == 516
    assert sum(baseline) + sum(increments) == 8804
    assert helpers == 5


def test_primary_and_audit_values_are_distinct():
    f = v.facts()
    assert (f["box3"], f["box2"], f["degenerate"]) == ("343/343", "125/125", "0/27")
    assert (f["contact"], f["phase"]) == ("0.635518", "0.646933")
    assert (f["prior_area"], f["canon_area"]) == ("1.164e6", "1.177e6")
    assert (f["amd"], f["controls"], f["level3"]) == ("72/72", "8/8", "8/10")
    assert float(f["regge"]) == 1.99813


def test_pinned_pull_request_archive():
    rows = v.pull_requests()
    assert [row["pr"] for row in rows] == list(range(1, 102))
    assert rows[-1]["sha"] == v.BASE
    assert [row["pr"] for row in rows if not row["sha"]] == [69, 78]


def test_recorded_runs():
    rows = v.spark_runs()
    assert len(rows) == len({row[1] for row in rows}) == 10
    assert all(row[3] == 0 for row in rows)


@pytest.mark.parametrize("path", (
    v.SYNTHESIS, v.MAP, "paper5/paper5_preprint.tex", "lean/Wave52DocsLedger.lean",
    *(f"paper5/figures/{name}" for name in v.FIGURES),
))
def test_delivery_bytes(path):
    expected = v.expected_files()[path]
    assert (v.HERE / path).read_bytes() == expected


@pytest.mark.parametrize("source", (
    "LEAN @@lean_total@@", "SHA @@base@@", "RGE @@box3@@",
    "regge @@regge@@", "Tdec @@dec@@",
))
def test_template_substitution(source):
    assert "@@" not in v.fill(source, v.facts())


def test_template_rejects_unknown_fact():
    with pytest.raises(KeyError):
        v.fill("@@unknown_fact@@", v.facts())


def test_hygiene_expression():
    for token in ["anti" + "gravity", "open" + "research", "/Us" + "ers/example", "o" + "rx"]:
        assert v.banned_pattern().search(token)
    assert not v.banned_pattern().search("Friedrichs amplitude")


def test_html_parser_rejects_duplicate_id():
    with pytest.raises(ValueError, match="duplicate id"):
        v.DocumentParser().feed('<p id="repeat"></p><p id="repeat"></p>')
