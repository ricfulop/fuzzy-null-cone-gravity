"""Deliverable hygiene: banned token, strict JSON, decisions, figures, report structure, provenance."""
import csv
import json
import re
import subprocess

import pytest

from conftest import FOLDER

BANNED = bytes([111, 114, 120])
SKIP_DIRS = {"__pycache__", ".pytest_cache"}
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def deliverables():
    return [p for p in FOLDER.rglob("*") if p.is_file() and not (set(p.relative_to(FOLDER).parts) & SKIP_DIRS)
            and not p.name.endswith((".pyc", ".pyo"))]


def test_no_banned_token_in_paths_or_bytes():
    for p in deliverables():
        rel = str(p.relative_to(FOLDER)).lower().encode()
        assert BANNED not in rel, rel
        with p.open("rb") as f:
            assert BANNED not in f.read().lower(), p.name


def test_all_json_strict():
    def no_const(x):
        raise ValueError(f"non-finite constant {x}")

    for p in FOLDER.rglob("*.json"):
        with p.open() as f:
            json.load(f, parse_constant=no_const)


def test_decisions_unique_and_well_formed():
    with (FOLDER / "decisions.tsv").open() as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert rows[0] == ["id", "decision", "rationale", "alternatives"]
    body = rows[1:]
    assert all(len(r) == 4 for r in body)
    ids = [r[0] for r in body]
    assert len(ids) == len(set(ids)) and len({tuple(r) for r in body}) == len(body)
    assert ids == [f"D{i:02d}" for i in range(1, len(ids) + 1)]


def test_compute_ledger_within_cap():
    with (FOLDER / "compute_ledger.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert sum(float(r["cpu_seconds"]) for r in rows) < 16 * 3600
    assert all(float(r["cpu_seconds"]) <= 30 * 60 for r in rows)
    assert all(int(r["threads"]) <= 2 for r in rows)


def test_sources_have_sha256_and_no_downloads_committed():
    with (FOLDER / "sources.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    dl = [r for r in rows if r["kind"] == "download"]
    assert len(dl) == 4 and all(re.fullmatch(r"[0-9a-f]{64}", r["sha256"]) for r in dl)
    for p in deliverables():
        assert p.suffix not in (".p", ".gz", ".tar", ".pdf") or p.parent.name == "figures", p


def test_report_structure():
    text = (FOLDER / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert heads[-1] == "Honest Open Limits"
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert f"### {label}" in text
    assert "## What is certified and what is numerical" in text and "## Verdict per task" in text
    assert "not a C1 witness" in text or "no C1 witness" in text


FIGS = ("fig1_heterotic_control", "fig2_gravitino_window", "fig3_scores")


@pytest.mark.parametrize("stem", FIGS)
def test_figures_exist_png_300dpi(stem):
    png = FOLDER / "figures" / f"{stem}.png"
    with png.open("rb") as f:
        head = f.read(4096)
    assert head[:8] == b"\x89PNG\r\n\x1a\n"
    i = head.find(b"pHYs")
    assert i > 0
    ppm = int.from_bytes(head[i + 4:i + 8], "big")
    assert abs(ppm * 0.0254 - 300) < 1


@pytest.mark.parametrize("stem", FIGS)
def test_figure_pdf_fonts_arial_only(stem):
    out = subprocess.run([PDFFONTS, str(FOLDER / "figures" / f"{stem}.pdf")], capture_output=True, text=True,
                         check=True).stdout.splitlines()[2:]
    names = {line.split()[0].split("+")[-1] for line in out if line.strip()}
    assert names and names <= {"ArialMT", "Arial-BoldMT"}, names


def test_figure_code_has_no_mathtext():
    text = (FOLDER / "figures.py").read_text()
    assert "$" not in text
