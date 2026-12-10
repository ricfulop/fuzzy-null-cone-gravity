from pathlib import Path
import sys

import pytest

DIRECTORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DIRECTORY))

from audit_prose import findings, scan
from reproduce import PAPERS, build, check_evidence, custody, inventory, MIRROR, STAGING

REPO = DIRECTORY.parents[1]


@pytest.mark.parametrize(("content", "suffix", "category"), [
    ("DELVE into this", ".tex", "prose"),
    ("not just a shape,\nbut a prediction", ".tex", "prose"),
    ("Wave\n48", ".pdf", "jargon"),
    ("Track 2", ".md", "jargon"),
    ("Sprint 4", ".tex", "jargon"),
    ("Attack 3", ".tex", "jargon"),
    ("PR #107", ".tex", "jargon"),
    ("Finish Line B", ".tex", "jargon"),
    ("RAD", ".tex", "jargon"),
    (" ".join(["a", "".join(["O", "R", "X"])]), ".bib", "short_token"),
    ("a\u2013b", ".md", "markdown_dashes"),
    ("a\u2014b", ".md", "markdown_dashes"),
    ("a\u200bb", ".tex", "invisible"),
    (r"\begin{itemize}", ".tex", "tex_lists"),
])
def test_flagged_content(content, suffix, category):
    assert category in [name for name, _, _ in findings(content, suffix)]


def test_mathematics_and_stopwords_pass():
    content = r"Spin-2 positivity in the interval \(s=1\)--\(2\). Broad radiative modes."
    assert list(findings(content, ".tex")) == []


def test_prose_and_compiled_pages():
    counts, problems = scan(DIRECTORY)
    assert not problems
    assert all(count == 0 for count in counts.values())


@pytest.mark.parametrize("paper", PAPERS)
def test_clean_build_matches_reviewed_pdf(paper):
    assert build(DIRECTORY, paper) == PAPERS[paper]


def test_scope_history_and_mirror():
    custody(REPO)
    assert inventory(REPO / STAGING) == inventory(REPO / MIRROR)


def test_evidence_and_original_figures():
    check_evidence(REPO, DIRECTORY)


def test_blueprint_file_links():
    import re
    blueprint = DIRECTORY / "NCQG_SERIES_BLUEPRINT.md"
    for relative in re.findall(r"\]\((\.\./[^)]+)\)", blueprint.read_text()):
        assert (DIRECTORY / relative).is_file(), relative
