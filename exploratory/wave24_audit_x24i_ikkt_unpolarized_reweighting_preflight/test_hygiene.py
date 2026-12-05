"""Hygiene: banned token, strict JSON, control bytes, duplicate decision rows, figure fonts, ledger caps."""
import json
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOKEN = bytes((111, 114, 120))
TEXT = (".md", ".tsv", ".json", ".py", ".lean", ".sh", ".txt", ".jsonl")


def files():
    return [p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts]


def has_token(data: bytes) -> bool:
    return TOKEN in data.lower()


def test_banned_token_absent_everywhere():
    bad = [str(p.relative_to(HERE)) for p in files()
           if has_token(p.read_bytes()) or has_token(str(p.relative_to(HERE)).encode())]
    assert bad == []


def test_banned_token_detector_live():
    assert has_token(b"ab" + bytes((79, 82, 88)) + b"cd")
    assert has_token(b"ab" + bytes((111, 82, 120)))
    assert not has_token(b"o r x")


def test_strict_json():
    def reject(c):
        raise ValueError(c)
    for p in HERE.rglob("*.json"):
        json.loads(p.read_text(), parse_constant=reject)
    for line in (HERE / "results" / "cpu_ledger.jsonl").read_text().splitlines():
        json.loads(line, parse_constant=reject)


def test_no_control_bytes_in_text():
    bad = []
    for p in files():
        if p.suffix in TEXT:
            for b in p.read_bytes():
                if (b < 32 and b not in (9, 10)) or b == 127:
                    bad.append(str(p.relative_to(HERE)))
                    break
    assert bad == []


def test_decisions_no_duplicate_rows():
    rows = [r for r in (HERE / "decisions.tsv").read_text().splitlines() if r.strip()]
    assert len(rows) == len(set(rows))


def test_figures_arial_only():
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert pdfs
    for p in pdfs:
        assert p.with_suffix(".png").exists()
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(p)], capture_output=True, text=True,
                             check=True).stdout.splitlines()[2:]
        fonts = {line.split()[0].split("+")[-1] for line in out if line.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, (p.name, fonts)


def test_ledger_within_caps():
    tot = {}
    for line in (HERE / "results" / "cpu_ledger.jsonl").read_text().splitlines():
        e = json.loads(line)
        tot[e["stage"]] = tot.get(e["stage"], 0.0) + e["cpu_s"]
    assert tot.get("kernel", 0) <= 1800 and tot.get("su3", 0) <= 3600 and tot.get("su4", 0) <= 7200
    assert sum(tot.values()) <= 14400
    assert all(math.isfinite(v) for v in tot.values())
