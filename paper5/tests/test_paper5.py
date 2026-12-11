"""Check the canonical manuscript, its evidence and its publication files."""

from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import reproduce
import roman_s3_commissioning_audit as roman


def test_formal_reconciliation():
    reproduce.check_formal()


def test_scattering_and_regulator_reconciliation():
    reproduce.check_physics()


def test_sequestered_de_and_holst_frg_reconciliation():
    reproduce.check_sequestered_and_holst()


def test_roman_snapshot_and_manuscript_offline(monkeypatch):
    def unexpected_network(*args, **kwargs):
        pytest.fail("The offline check tried to create an HTTP client")

    monkeypatch.setattr(roman, "build_opener", unexpected_network)
    assert reproduce.check_roman()["object_body_bytes_read"] == 0


def test_roman_rejects_a_wrong_total():
    snapshot = roman.check()
    snapshot["programs"][0]["objects"] += 1
    with pytest.raises(ValueError, match="Program totals mismatch"):
        roman.validate(snapshot)


def test_roman_rejects_manuscript_count_drift(monkeypatch, tmp_path):
    values = tmp_path / "counts.tex"
    values.write_text(roman.TABLE_VALUES.read_text() + "\n")
    monkeypatch.setattr(roman, "TABLE_VALUES", values)
    with pytest.raises(ValueError, match="manuscript counts differ"):
        roman.check()


@pytest.mark.parametrize("figure", reproduce.FIGURES)
def test_publication_figure(figure):
    reproduce.check_figure(figure)


def test_hygiene():
    reproduce.check_hygiene()


def test_clean_pdf_rebuild():
    assert reproduce.check_pdf() > 0


def test_commit_custody():
    reproduce.check_custody()


def test_roman_listing_walks_continuation_pages(monkeypatch):
    from io import BytesIO
    from urllib.parse import parse_qs, urlparse

    prefix = "roman/public/1054/"
    token = "a+b/c="
    seen = []

    class Listing:
        def open(self, url, timeout):
            parsed = urlparse(url)
            params = parse_qs(parsed.query)
            assert parsed.scheme == "https"
            assert parsed.netloc == "stpubdata.s3.amazonaws.com"
            assert params["list-type"] == ["2"]
            assert params["prefix"] == [prefix]
            assert timeout == 30
            seen.append(params.get("continuation-token"))
            first = len(seen) == 1
            next_token = f"<NextContinuationToken>{token}</NextContinuationToken>" if first else ""
            body = f"""
<ListBucketResult xmlns="{roman.NS['s3']}">
<Name>stpubdata</Name><Prefix>{prefix}</Prefix><KeyCount>0</KeyCount>
<IsTruncated>{str(first).lower()}</IsTruncated>{next_token}
</ListBucketResult>"""
            return BytesIO(body.encode())

    monkeypatch.setattr(roman, "build_opener", lambda handler: Listing())
    assert len(list(roman.list_pages(prefix))) == 2
    assert seen == [None, [token]]
