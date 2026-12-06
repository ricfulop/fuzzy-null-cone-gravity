"""Deliverable hygiene: freeze integrity, scope, figures, strict JSON, banned token, host paths, mirror."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import struct
import subprocess
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
REPO = HERE.parents[1]
MIRROR = REPO / "artifacts" / "wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06"
BANNED = (chr(111) + chr(114) + chr(120)).encode()
BASELINE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
HOST_MARKERS = ["/" + "Users/", "/" + "home/", "/" + "private/", "/" + "tmp/", "/" + "var/folders/"]


def deliverable_files(root: Path):
    return sorted(p for p in root.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def read_bytes(path: Path) -> bytes:
    with open(path, "rb") as handle:
        return handle.read()


def git(*args) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, check=True).stdout


def test_freeze_integrity():
    with open(HERE / "freeze_record.json", "r", encoding="utf-8") as handle:
        rec = json.loads(handle.read())
    freeze = rec["task0_freeze_commit"]
    for name, digest in rec["frozen_files"].items():
        current = read_bytes(HERE / name)
        assert hashlib.sha256(current).hexdigest() == digest, name
        frozen = subprocess.run(["git", "-C", str(REPO), "show",
                                 f"{freeze}:exploratory/wave29_route3b_deformed_corner_typeii1_sewing/{name}"],
                                capture_output=True, check=True).stdout
        assert frozen == current, name
    assert git("merge-base", "--is-ancestor", BASELINE, freeze) == ""


def test_scope_only_two_folders():
    changed = [line for line in git("diff", "--name-only", BASELINE, "HEAD").splitlines() if line]
    for path in changed:
        assert path.startswith("exploratory/wave29_route3b_deformed_corner_typeii1_sewing/") or \
            path.startswith("artifacts/wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06/"), path


def test_quarantined_commits_not_ancestors():
    for sha in ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
                "417c8bef2b3726c30a28f50eb7ae417347029945"):
        proc = subprocess.run(["git", "-C", str(REPO), "merge-base", "--is-ancestor", sha, "HEAD"], capture_output=True)
        assert proc.returncode != 0, sha


def test_pdf_fonts_arial_only():
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert len(pdfs) == 3
    for pdf in pdfs:
        data = read_bytes(pdf)
        names = {re.sub(rb"^[A-Z]{6}\+", b"", m) for m in re.findall(rb"/BaseFont\s*/([^\s/>\]]+)", data)}
        assert names and names <= {b"ArialMT", b"Arial-BoldMT"}, (pdf.name, names)


def test_png_300_dpi():
    pngs = sorted((HERE / "figures").glob("*.png"))
    assert len(pngs) == 3
    for png in pngs:
        data = read_bytes(png)
        pos = data.index(b"pHYs")
        xppu, yppu, unit = struct.unpack(">IIB", data[pos + 4:pos + 13])
        assert unit == 1 and abs(xppu - 11811) <= 1 and abs(yppu - 11811) <= 1, png.name


def test_no_mathtext_in_figures():
    for svg in sorted((HERE / "figures").glob("*.svg")):
        text = read_bytes(svg).decode("utf-8")
        assert "$" not in text and "font-family" in text and "DejaVu" not in text, svg.name
    with open(HERE / "make_figures.py", "r", encoding="utf-8") as handle:
        assert "$" not in handle.read()


def test_banned_token_absent_everywhere():
    for path in deliverable_files(HERE):
        rel = str(path.relative_to(HERE)).lower().encode()
        assert BANNED not in rel, rel
        assert BANNED not in read_bytes(path).lower(), path.name
        if path.suffix == ".pdf":
            for stream in re.findall(rb"stream\r?\n(.*?)\r?\nendstream", read_bytes(path), flags=re.S):
                try:
                    assert BANNED not in zlib.decompress(stream).lower(), path.name
                except zlib.error:
                    pass


def test_no_host_paths():
    for path in deliverable_files(HERE):
        if path.suffix in {".png", ".pdf"}:
            continue
        text = read_bytes(path).decode("utf-8", errors="ignore")
        for marker in HOST_MARKERS:
            assert marker not in text, (path.name, marker)


def test_strict_json_everywhere():
    def reject(token):
        raise ValueError(token)

    for path in deliverable_files(HERE):
        if path.suffix == ".json":
            json.loads(read_bytes(path).decode("utf-8"), parse_constant=reject)


def test_decisions_no_duplicates():
    with open(HERE / "decisions.tsv", "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["step", "decision", "reason", "evidence"]
    keys = [(r[0], r[1]) for r in rows[1:]]
    assert len(keys) == len(set(keys)) and len(keys) >= 8


def test_report_sections_and_language():
    with open(HERE / "report.md", "r", encoding="utf-8") as handle:
        text = handle.read()
    assert "## Honest Open Limits" in text
    assert "ROUTE_III_B_PARTIAL" in text and "TAUTOLOGICAL_REENCODING" in text
    lowered = text.lower()
    for word in ("openresearch", "swarm", "delegate", "orchestrat", "harness"):
        assert word not in lowered, word


def test_no_stray_artifacts():
    assert not (HERE / "__pycache__").exists()
    assert not (HERE / ".check_tmp").exists()


def test_mirror_byte_identical():
    assert MIRROR.is_dir()
    left = {str(p.relative_to(HERE)): read_bytes(p) for p in deliverable_files(HERE)}
    right = {str(p.relative_to(MIRROR)): read_bytes(p) for p in deliverable_files(MIRROR)}
    assert set(left) == set(right)
    for key, value in left.items():
        assert right[key] == value, key
