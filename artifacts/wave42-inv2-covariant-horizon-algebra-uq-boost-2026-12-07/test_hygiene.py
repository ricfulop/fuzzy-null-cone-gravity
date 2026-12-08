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
LANE = "exploratory/wave42_inv2_covariant_horizon_algebra_uq_boost"
MIRROR_REL = "artifacts/wave42-inv2-covariant-horizon-algebra-uq-boost-2026-12-07"
MIRROR = REPO / MIRROR_REL
BASELINE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
TASK0 = "ecffb66bafb2f228d96361fc96e0b3e53bd8a639"
QUARANTINED = ("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
               "417c8bef2b3726c30a28f50eb7ae417347029945")
BANNED = (chr(111) + chr(114) + chr(120)).encode()
HOST_MARKERS = [m.encode() for m in ("/" + "Users/", "/" + "home/", "/" + "private/", "/" + "tmp/",
                                     "/" + "var/folders/")]
FIGURES = ("fig1_probe_ir_vs_area", "fig2_theorem_a_kms_floor", "fig3_corner_area_sewing",
           "fig4_2c_signaling_scalar_stress")
STAGE_ORDER = ["T0", "S0", "S1", "S2", "S3", "S4", "L", "S5"]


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
    assert sorted(names) == sorted(f"{LANE}/{n}" for n in ("decisions.tsv", "design_gate.json", "test_gate.py",
                                                         "verdict.py"))
    parents = git("show", "-s", "--format=%P", TASK0).stdout.decode().split()
    assert parents == [BASELINE]


def test_scope_only_lane_and_mirror():
    changed = [line for line in git("diff", "--name-only", BASELINE, "HEAD").stdout.decode().splitlines() if line]
    status = git("status", "--porcelain", "--untracked-files=all").stdout.decode().splitlines()
    paths = changed + [line[3:] for line in status if line.strip()]
    for path in paths:
        assert path.startswith(LANE + "/") or path.startswith(MIRROR_REL + "/"), path
    for forbidden in ("paper1/", "paper2/", "paper3_", "paper4_"):
        assert not any(p.startswith(forbidden) for p in paths), forbidden


def test_quarantined_commits_not_ancestors():
    for sha in QUARANTINED:
        assert git("merge-base", "--is-ancestor", sha, "HEAD", check=False).returncode != 0, sha


def test_figure_set_complete():
    names = sorted(p.name for p in (HERE / "figures").iterdir() if p.is_file())
    assert names == sorted([f"{f}.pdf" for f in FIGURES] + [f"{f}.png" for f in FIGURES])


def test_pdf_fonts_arial_only():
    for name in FIGURES:
        data = read_bytes(HERE / "figures" / f"{name}.pdf")
        fonts = {re.sub(rb"^[A-Z]{6}\+", b"", m) for m in re.findall(rb"/BaseFont\s*/([^\s/>\]]+)", data)}
        assert fonts and fonts <= {b"ArialMT", b"Arial-BoldMT"}, (name, fonts)
        assert b"/Type3" not in data and b"DejaVu" not in data, name


def test_png_300_dpi():
    for name in FIGURES:
        data = read_bytes(HERE / "figures" / f"{name}.png")
        assert data[:8] == b"\x89PNG\r\n\x1a\n", name
        pos = data.index(b"pHYs")
        xppu, yppu, unit = struct.unpack(">IIB", data[pos + 4:pos + 13])
        assert unit == 1 and abs(xppu - 11811) <= 1 and abs(yppu - 11811) <= 1, name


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


def test_decisions_log():
    with open(HERE / "decisions.tsv", "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["step", "decision", "reason", "evidence"]
    body = rows[1:]
    assert all(len(r) == 4 and all(cell.strip() for cell in r) for r in body)
    keys = [(r[0], r[1]) for r in body]
    assert len(keys) == len(set(keys))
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
    for section in ("## Verdict", "## Quantitative table", "## Theorem A", "## Honest Open Limits",
                    "## Verification", "## Reproduction"):
        assert section in text, section
    assert verdict["label"] in text and TASK0 in text
    lowered = text.lower()
    for word in ("openresearch", "swarm", "delegate", "orchestrat", "harness"):
        for path in (HERE / "report.md", HERE / "README.md", HERE / "sources.json"):
            assert word not in read_text(path).lower(), (path.name, word)
    assert "ab0ae252" not in lowered and "w26-1" not in lowered
    for ref in sorted(set(re.findall(r"(?:results|figures|lean)/[A-Za-z0-9_.]+\.(?:json|pdf|png|lean)", text))):
        assert (HERE / ref).is_file(), ref


def test_sources_record():
    src = json.loads(read_text(HERE / "sources.json"))
    commits = {t["final_commit"] for t in src["prior_tracks_read_only"]}
    assert commits == {"776c6af8b5c3852e230f3d367ad988594cadaf4e", "dd487c39791330cd8de13e47b55483d034e8fadf"}
    for track in src["prior_tracks_read_only"]:
        for key in ("task0_commit", "final_commit"):
            assert git("cat-file", "-e", track[key] + "^{commit}", check=False).returncode == 0, track[key]
    assert {p["arxiv"] for p in src["literature_read"]} == {"1512.06431", "hep-th/9705211", "1405.1995",
                                                            "2402.08176"}


def test_no_stray_artifacts():
    for name in ("__pycache__", ".pytest_cache", ".check_tmp"):
        assert not (HERE / name).exists(), name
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
