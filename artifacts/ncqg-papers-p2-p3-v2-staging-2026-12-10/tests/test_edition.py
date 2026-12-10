"""Checks for the staged manuscripts and their sources."""
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import reproduce as edition
from audit_prose import CATEGORIES, TOKEN, scan

ROOT = edition.DIRECTORY.parent.parent


def test_checkout_custody():
    edition.custody(ROOT)


def test_evidence_round_trip():
    edition.check_evidence(ROOT, edition.DIRECTORY)


def test_editorial_categories_zero():
    counts, errors = scan(edition.DIRECTORY)
    assert not errors
    assert dict(counts) == dict.fromkeys(CATEGORIES, 0)


def test_audit_rejects_private_path_and_embedded_token(tmp_path):
    (tmp_path / "fixture.bin").write_bytes(b"prefix" + TOKEN + b"suffix")
    (tmp_path / "fixture.md").write_bytes(b"/" + b"Users/" + b"fixture")
    counts, errors = scan(tmp_path)
    assert counts["short_token"] == 1
    assert len(errors) >= 2


def test_exact_projection_witnesses():
    audit = json.loads((edition.DIRECTORY / "evidence.json").read_bytes())["angular_audit"]["values"]["A"]
    scalar = audit["scalar_boundary_residuals"][0]
    assert Fraction(scalar["quartic"]["missing"]) == Fraction(36, 1225)
    assert Fraction(scalar["sextic"]["iterated_binary_r2"]) == Fraction(5741, 300125)
    assert audit["associator_L2_P2_P2_P1"] == "27*x/175"
    for row in audit["spin2_tensor_residuals"][:2]:
        assert Fraction(row["quartic_s4_channel"]["relative_missing_sq"]) == 1
    for row in audit["spin2_fixed_l2_residuals"][2:]:
        assert Fraction(row["quartic_s4_channel"]["relative_missing_sq"]) == 0


@pytest.mark.parametrize("paper", edition.PAPERS)
def test_reviewed_artifact_digests(paper):
    reviewed = json.loads((edition.DIRECTORY / "reviewed_pdfs.json").read_bytes())[paper]
    pdf = edition.DIRECTORY / f"{paper}_v2/{paper}_ncqg_v2.pdf"
    assert edition.sha(pdf.read_bytes()) == reviewed["sha256"]
    assert len(reviewed["previews"]) == reviewed["pages"]
    for name, digest in reviewed["previews"].items():
        assert edition.sha((edition.DIRECTORY / "page_previews" / name).read_bytes()) == digest


def test_reviewed_page_counts():
    reviewed = json.loads((edition.DIRECTORY / "reviewed_pdfs.json").read_bytes())
    for paper, entry in reviewed.items():
        pdf = edition.DIRECTORY / f"{paper}_v2/{paper}_ncqg_v2.pdf"
        pages = next(l.split()[1] for l in subprocess.check_output(
            ["pdfinfo", str(pdf)], text=True).splitlines() if l.startswith("Pages:"))
        assert 8 <= int(pages) == entry["pages"] <= 10


@pytest.fixture
def history(tmp_path, monkeypatch):
    root = tmp_path / "history"
    root.mkdir()

    def git(*args):
        return edition.git(root, *args)

    git("init", "-q", "-b", "main")
    def commit(message, paths):
        for name, content in paths.items():
            file = root / name
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(content)
            git("add", "--", name)
        git("-c", "user.name=Custody fixture", "-c", "user.email=fixture@example.invalid",
            "commit", "-qm", message)
        return git("rev-parse", "HEAD").decode().strip()

    monkeypatch.setattr(edition, "BASE", commit("base", {"base.txt": "base"}))
    return root, commit


def lane_fixture(value):
    return {f"{edition.STAGING}/edition.txt": value, f"{edition.MIRROR}/edition.txt": value}


def test_sibling_commits_before_and_after_lane_squash(history):
    root, commit = history
    commit("sibling before", {"sibling.txt": "before"})
    commit("edition squash", lane_fixture("edition"))
    commit("sibling after", {"sibling.txt": "after"})
    edition.custody(root)


def test_lane_commit_with_sibling_paths_fails(history):
    root, commit = history
    mixed = lane_fixture("edition")
    mixed["outside.txt"] = "outside"
    commit("mixed scope", mixed)
    with pytest.raises(ValueError, match="out-of-scope"):
        edition.custody(root)


def test_forbidden_ancestor_fails(history, monkeypatch):
    root, commit = history
    bad = commit("forbidden", {"outside.txt": "outside"})
    commit("edition squash", lane_fixture("edition"))
    monkeypatch.setattr(edition, "FORBIDDEN", (bad,))
    with pytest.raises(ValueError, match="forbidden ancestor"):
        edition.custody(root)


def test_byte_difference_fails(history):
    root, commit = history
    commit("edition squash", lane_fixture("edition"))
    (root / edition.MIRROR / "edition.txt").write_text("changed")
    with pytest.raises(ValueError, match="mirror differ"):
        edition.custody(root)


def test_subset_requires_exact_numeric_type_and_value():
    source = {"nested": {"a": 0.125, "b": 8}}
    assert edition.subset({"nested": {"a": 0.125}}, source)
    assert not edition.subset({"nested": {"a": 0.12}}, source)
    assert not edition.subset({"nested": {"b": 8.0}}, source)
