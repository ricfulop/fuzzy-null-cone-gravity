"""Regression checks for review custody, scientific scope, and PDF hygiene."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import reproduce


@pytest.mark.parametrize("filename", [
    "fig01_grand_panorama", "fig02_gluons_to_unification", "fig03_qg_comparison",
    "fig04_underground_dm_neutrinos", "fig05_cosmic_cmb_baryons_de",
    "fig06_quantum_to_eht_ligo_horizons",
])
def test_vector_figure(filename):
    path = ROOT / "paper5_v2/figures" / f"{filename}.pdf"
    assert reproduce.pdf_checks(path, True) == {"ArialMT", "Arial-BoldMT"}
    assert not reproduce.STRICT.search(reproduce.run(["pdftotext", str(path), "-"]).decode())


def test_editorial_scan():
    assert set(reproduce.editorial(ROOT).values()) == {0}


def test_custody_and_input_ledger():
    repo = Path(reproduce.run(["git", "rev-parse", "--show-toplevel"], ROOT).decode().strip())
    assert len(reproduce.ancestry(repo)) == 4
    assert reproduce.source_register(repo) >= 17


def test_strict_scan_rejects_no_space_and_punctuation(tmp_path):
    bad = tmp_path / "draft.md"
    bad.write_text("The W" + "39 note.", encoding="utf-8")
    with pytest.raises(ValueError, match="draft.md"):
        reproduce.editorial(tmp_path)


def test_audit_rejects_lists_and_invisible_characters(tmp_path):
    (tmp_path / "draft.tex").write_text("\\begin{itemize}\n\\item zero\u200b", encoding="utf-8")
    with pytest.raises(ValueError, match="(?s)invisible.*tex_lists"):
        reproduce.editorial(tmp_path)


def test_reviewed_boundaries():
    bounds = json.loads((ROOT / "paper5_v2/figures/boundary_evidence.json").read_bytes())
    assert bounds["vacuum"]["fractional_count"] == "-132096/7"
    assert bounds["vacuum"]["desy5_pass"] == 0
    assert bounds["lorentz"]["compact_cross_norm"] < bounds["lorentz"]["boost_cross_norm"]
    assert bounds["disk"]["S_interval"] == [625, 1600]
    assert max(bounds["disk"]["secants"]) < 2
    assert bounds["finite"]["audited_tree_multiplicity"] == 6
    assert bounds["regulators"] == 4


def test_no_unresolved_pdf_references():
    path = ROOT / "paper5_v2/paper5_ncqg_v2.pdf"
    output = subprocess.check_output(["pdftotext", str(path), "-"], text=True)
    assert "??" not in output
    assert "Data Availability & Formal Verification" in output
    assert "9,319" in output
    assert all(f"Figure {i}:" in output for i in range(1, 7))
