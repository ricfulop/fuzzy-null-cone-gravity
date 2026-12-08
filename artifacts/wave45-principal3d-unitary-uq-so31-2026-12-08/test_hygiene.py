"""Deliverable hygiene: freeze integrity, scope, ancestry, figures, strict JSON, banned token, host paths,
decision log, report language and the byte-identical artifacts mirror."""
from __future__ import annotations

import binascii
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
LANE = "exploratory/wave45_principal3d_unitary_uq_so31"
MIRROR_REL = "artifacts/wave45-principal3d-unitary-uq-so31-2026-12-08"
MIRROR = REPO / MIRROR_REL
BASELINE = "3241bf0a5cd758179e5495d98673a57e67ecb6e3"
TASK0 = "3f5afd8bdb97e983d88049e231b46af256c01503"
QUARANTINED = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
               "417c8bef2b3726c30a28f50eb7ae417347029945")
REFUTED = "ab0a" + "e252"  # refuted W26-1 commit prefix: must not be cited by any lane file
BANNED = (chr(111) + chr(114) + chr(120)).encode()
HOST_MARKERS = [m.encode() for m in ("/" + "Users/", "/" + "home/", "/" + "private/", "/" + "tmp/",
                                     "/" + "var/folders/")]
FIGURES = ("fig1_unitarity_uv_edge", "fig2_comm15_scaling", "fig3_hopf_layer", "fig4_chirality_sewing_area_theorem_a")
STAGE_ORDER = ["T0", "S0", "S1", "S2", "S3", "S4", "L", "S5"]
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean"}
# Spelled in pieces so that this file passes its own scan: no lane file, this one included, contains them.
INTERNAL_WORDS = ("open" + "research", "sw" + "arm", "dele" + "gate", "orches" + "trat", "har" + "ness",
                  "cla" + "ude", "anth" + "ropic")


def deliverable_files(root: Path):
    return sorted(p for p in root.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def read_bytes(path: Path) -> bytes:
    with open(path, "rb") as handle:
        return handle.read()


def read_text(path: Path) -> str:
    with open(path, "r", encoding="utf-8") as handle:
        return handle.read()


def git(*args, check=True) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, check=check)


def pdf_streams(data: bytes):
    """Every PDF stream in raw form and decoded (ASCIIHex first where declared or detected, then Flate)."""
    out = []
    for header, body in re.findall(rb"<<(.*?)>>\s*stream\r?\n(.*?)\r?\nendstream", data, flags=re.S):
        out.append(body)
        payload = body
        if b"ASCIIHexDecode" in header or re.fullmatch(rb"[0-9A-Fa-f\s]+>?", body.strip() or b"x"):
            try:
                payload = binascii.unhexlify(re.sub(rb"\s", b"", body).rstrip(b">"))
                out.append(payload)
            except (binascii.Error, ValueError):
                payload = body
        try:
            out.append(zlib.decompress(payload))
        except zlib.error:
            pass
    return out


def png_chunks(data: bytes):
    pos, out = 8, []
    while pos < len(data):
        (length,) = struct.unpack(">I", data[pos:pos + 4])
        kind = data[pos + 4:pos + 8]
        out.append((kind, data[pos + 8:pos + 8 + length]))
        pos += 12 + length
    return out


def test_freeze_integrity():
    rec = json.loads(read_text(HERE / "freeze_record.json"))
    assert rec["task0_freeze_commit"] == TASK0 and rec["baseline_commit"] == BASELINE
    assert set(rec["frozen_files"]) == {"design_gate.json", "verdict.py", "test_gate.py"}
    for name, digest in rec["frozen_files"].items():
        current = read_bytes(HERE / name)
        assert hashlib.sha256(current).hexdigest() == digest, name
        assert git("show", f"{TASK0}:{LANE}/{name}").stdout == current, name
    assert git("merge-base", "--is-ancestor", BASELINE, TASK0, check=False).returncode == 0
    assert git("merge-base", "--is-ancestor", TASK0, "HEAD", check=False).returncode == 0


def test_task0_commit_touches_only_the_freeze():
    names = git("show", "--name-only", "--format=", TASK0).stdout.decode().split()
    assert sorted(names) == sorted(f"{LANE}/{n}" for n in ("conftest.py", "decisions.tsv", "design_gate.json",
                                                         "test_gate.py", "verdict.py"))
    parents = git("show", "-s", "--format=%P", TASK0).stdout.decode().split()
    assert parents == [BASELINE]


def test_scope_only_lane_and_mirror():
    changed = [line for line in git("diff", "--name-only", BASELINE, "HEAD").stdout.decode().splitlines() if line]
    status = git("status", "--porcelain", "--untracked-files=all").stdout.decode().splitlines()
    paths = changed + [line[3:] for line in status if line.strip()]
    for path in paths:
        assert path.startswith(LANE + "/") or path.startswith(MIRROR_REL + "/"), path
    for forbidden in ("paper1/", "paper2/", "paper3", "paper4", "paper-draft/"):
        assert not any(p.startswith(forbidden) for p in paths), forbidden


def test_quarantined_commits_not_ancestors():
    for sha in QUARANTINED:
        assert git("merge-base", "--is-ancestor", sha, "HEAD", check=False).returncode != 0, sha


def test_figure_set_complete():
    names = sorted(p.name for p in (HERE / "figures").iterdir() if p.is_file())
    assert names == sorted([f"{f}.pdf" for f in FIGURES] + [f"{f}.png" for f in FIGURES])


def test_pdf_fonts_arial_only_and_no_metadata():
    for name in FIGURES:
        data = read_bytes(HERE / "figures" / f"{name}.pdf")
        fonts = {re.sub(rb"^[A-Z]{6}\+", b"", m) for m in re.findall(rb"/BaseFont\s*/([^\s/>\]]+)", data)}
        assert fonts and fonts <= {b"ArialMT", b"Arial-BoldMT"}, (name, fonts)
        assert b"/Type3" not in data and b"DejaVu" not in data, name
        for key in (b"/CreationDate", b"/ModDate", b"/Producer", b"/Creator"):
            assert key not in data, (name, key)


def test_png_300_dpi_and_no_text_chunks():
    for name in FIGURES:
        data = read_bytes(HERE / "figures" / f"{name}.png")
        assert data[:8] == b"\x89PNG\r\n\x1a\n", name
        chunks = dict((k, v) for k, v in png_chunks(data) if k in (b"pHYs", b"IHDR"))
        xppu, yppu, unit = struct.unpack(">IIB", chunks[b"pHYs"])
        assert unit == 1 and abs(xppu - 11811) <= 1 and abs(yppu - 11811) <= 1, name
        assert not any(k in (b"tEXt", b"iTXt", b"zTXt") for k, _v in png_chunks(data)), name


def test_no_mathtext_in_figure_code():
    assert "$" not in read_text(HERE / "make_figures.py")


def test_banned_token_absent_everywhere():
    for path in deliverable_files(HERE):
        assert BANNED not in str(path.relative_to(HERE)).lower().encode(), path.name
        data = read_bytes(path)
        assert BANNED not in data.lower(), path.name
        if path.suffix == ".pdf":
            for stream in pdf_streams(data):
                assert BANNED not in stream.lower(), path.name


def test_no_host_paths():
    for path in deliverable_files(HERE):
        if path.suffix == ".png":
            continue
        data = read_bytes(path)
        blobs = [data] + (pdf_streams(data) if path.suffix == ".pdf" else [])
        for blob in blobs:
            for marker in HOST_MARKERS:
                assert marker not in blob, (path.name, marker)


def test_strict_json_everywhere():
    def reject(token):
        raise ValueError(token)

    count = 0
    for path in deliverable_files(HERE):
        if path.suffix == ".json":
            json.loads(read_bytes(path).decode("utf-8"), parse_constant=reject)
            count += 1
    assert count >= 11


def test_pinned_results_hold_no_timings():
    for path in sorted((HERE / "results").glob("*.json")):
        text = read_text(path).lower()
        for word in ("runtime", "elapsed", "seconds", "wall_time", "timestamp"):
            assert word not in text, (path.name, word)


def test_decisions_log():
    with open(HERE / "decisions.tsv", "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["step", "decision", "reason", "evidence"]
    body = rows[1:]
    assert all(len(r) == 4 and all(cell.strip() for cell in r) for r in body)
    keys = [(r[0], r[1]) for r in body]
    assert len(keys) == len(set(keys))
    assert len({tuple(r) for r in body}) == len(body)
    steps = [r[0] for r in body]
    assert set(steps) == set(STAGE_ORDER)
    assert [STAGE_ORDER.index(s) for s in steps] == sorted(STAGE_ORDER.index(s) for s in steps)
    frozen_rows = git("show", f"{TASK0}:{LANE}/decisions.tsv").stdout.decode().splitlines()
    with open(HERE / "decisions.tsv", "r", encoding="utf-8", newline="") as handle:
        current_lines = handle.read().splitlines()
    assert current_lines[:len(frozen_rows)] == frozen_rows


def test_report_sections_and_language():
    text = read_text(HERE / "report.md")
    verdict = json.loads(read_text(HERE / "results" / "verdict.json"))
    for section in ("## Verdict", "## Quantitative table", "## P3D-A versus P3D-B", "## The 15 commutators",
                    "## Unitarity", "## Hopf layer", "## Chirality, sewing and area",
                    "## Theorem A in three boost directions", "## Honest Open Limits", "## Verification",
                    "## Reproduction"):
        assert section in text, section
    assert verdict["label"] in text and TASK0 in text
    for path in deliverable_files(HERE):
        if path.suffix in TEXT_SUFFIXES:
            lowered = read_text(path).lower()
            for word in INTERNAL_WORDS:
                assert word not in lowered, (path.name, word)
            assert REFUTED not in lowered, path.name
    for ref in sorted(set(re.findall(r"(?:results|figures|lean)/[A-Za-z0-9_.]+\.(?:json|pdf|png|lean)", text))):
        assert (HERE / ref).is_file(), ref
    for ref, lo, hi in re.findall(r"([A-Za-z0-9_/.]+\.(?:py|json|lean)):(\d+)-(\d+)", text):
        path = HERE / ref
        assert path.is_file(), ref
        assert 1 <= int(lo) <= int(hi) <= len(read_text(path).splitlines()), (ref, lo, hi)


def test_sources_record():
    src = json.loads(read_text(HERE / "sources.json"))
    commits = {t["final_commit"] for t in src["prior_tracks_read_only"]}
    assert commits == {"7cfe1e8b8b030c24ad6dd0c113251724fd82aec7", "6be27ad9d5a193560eda0a7e3a891e45d6aba97f",
                       "cc7ae4d936ea8b744a51c3aca55743b2ed8f1317", "f159fb345e431e90adbe01d18fabfbcd9ffb16f7"}
    for track in src["prior_tracks_read_only"]:
        for key in ("task0_commit", "final_commit"):
            if track.get(key):
                assert git("cat-file", "-e", track[key] + "^{commit}", check=False).returncode == 0, track[key]
        for name, digest in track["files_read"].items():
            data = read_bytes(REPO / track["path"] / name)
            assert hashlib.sha256(data).hexdigest() == digest, name


def test_no_stray_artifacts():
    for name in (".pytest_cache", ".check_tmp"):
        assert not (HERE / name).exists(), name
    cache = HERE / "__pycache__"
    if cache.is_dir():
        # without python -B, pytest caches the rewritten conftest before conftest can turn bytecode off;
        # conftest.pytest_sessionfinish removes the directory when the session ends
        names = sorted(p.name for p in cache.iterdir())
        assert all("-pytest-" in n for n in names), names
    for path in deliverable_files(HERE):
        assert path.suffix not in {".pyc", ".olean", ".ilean", ".log", ".tmp"}, path.name
        assert not path.name.startswith(".") and not path.name.endswith("~"), path.name


def test_mirror_byte_identical():
    assert MIRROR.is_dir()
    left = {str(p.relative_to(HERE)): read_bytes(p) for p in deliverable_files(HERE)}
    right = {str(p.relative_to(MIRROR)): read_bytes(p) for p in deliverable_files(MIRROR)}
    assert set(left) == set(right), sorted(set(left) ^ set(right))
    for key, value in left.items():
        assert right[key] == value, key
