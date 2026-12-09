"""Hygiene and mirror checks for the W49-XCOSMO lane (independent implementation).

Checks, for every file in the lane and in its artifacts mirror:
* the banned three-letter token (built at run time) never occurs, case-insensitively,
  in a path, in raw bytes, or in any decoded PDF stream (ASCIIHexDecode, ASCII85Decode
  and FlateDecode filter chains are unwrapped in order);
* no absolute host path (a slash-Users-slash prefix or the current home directory)
  occurs in text files or decoded PDF streams;
* every .json file is strict RFC 8259 JSON (NaN and Infinity rejected);
* no __pycache__ directory or .pyc file exists;
* every PDF embeds or references only Arial font names;
* the mirror is byte-identical to the lane (same relative paths, same bytes).

Usage:  python3 -I -B hygiene.py [--check]   (exit 1 on any finding)
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
import re
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MIRROR = ROOT / "artifacts" / "wave49-audit-x-cosmo-dm-inflation-cc-2026-12-09"
BANNED = bytes([111, 114, 120])
HOST_PREFIX = bytes([47, 85, 115, 101, 114, 115, 47])
TEXT_EXT = {".py", ".md", ".json", ".lean", ".sh", ".txt", ".csv", ".svg", ".toml", ".cfg"}
STREAM_RE = re.compile(rb"stream\r?\n(.*?)\r?\nendstream", re.S)


def _reject_constant(token: str):
    raise ValueError(f"non-finite JSON constant {token}")


def _decode_filters(head: bytes, data: bytes) -> list[bytes]:
    """Apply the filter chain named in a stream dictionary; return every stage."""
    filters = re.findall(rb"/(ASCIIHexDecode|AHx|ASCII85Decode|A85|FlateDecode|Fl)\b", head)
    stages = [data]
    cur = data
    for f in filters:
        try:
            if f in (b"ASCIIHexDecode", b"AHx"):
                hexdata = re.sub(rb"\s+", b"", cur).rstrip(b">")
                if len(hexdata) % 2:
                    hexdata += b"0"
                cur = bytes.fromhex(hexdata.decode("ascii"))
            elif f in (b"ASCII85Decode", b"A85"):
                body = cur.strip()
                if body.startswith(b"<~"):
                    body = body[2:]
                cur = base64.a85decode(body.rstrip(b"~>").rstrip(), adobe=False)
            else:
                cur = zlib.decompress(cur)
        except Exception:  # noqa: BLE001
            break
        stages.append(cur)
    return stages


def pdf_payloads(data: bytes) -> list[bytes]:
    out = []
    for m in STREAM_RE.finditer(data):
        start = m.start()
        head = data[max(0, start - 400):start]
        out.extend(_decode_filters(head, m.group(1)))
    return out


def pdf_fonts(data: bytes) -> list[str]:
    names = set()
    blobs = [data] + pdf_payloads(data)
    for b in blobs:
        for m in re.finditer(rb"/(?:BaseFont|FontName)\s*/([A-Za-z0-9+\-_,]+)", b):
            name = m.group(1).decode("ascii", "replace")
            names.add(name.split("+", 1)[-1])
    return sorted(names)


def file_findings(path: Path, rel: str) -> list[str]:
    out = []
    data = path.read_bytes()
    home = os.path.expanduser("~").encode("utf-8")
    if BANNED in rel.lower().encode("utf-8"):
        out.append(f"{rel}: banned token in path")
    if BANNED in data.lower():
        out.append(f"{rel}: banned token in raw bytes")
    ext = path.suffix.lower()
    if ext in TEXT_EXT:
        if HOST_PREFIX in data or (len(home) > 1 and home in data):
            out.append(f"{rel}: absolute host path")
    if ext == ".json":
        try:
            json.loads(data.decode("utf-8"), parse_constant=_reject_constant)
        except Exception as exc:  # noqa: BLE001
            out.append(f"{rel}: not strict JSON ({type(exc).__name__})")
    if ext == ".pdf":
        for i, payload in enumerate(pdf_payloads(data)):
            low = payload.lower()
            if BANNED in low:
                out.append(f"{rel}: banned token in decoded PDF stream {i}")
            if HOST_PREFIX in payload:
                out.append(f"{rel}: host path in decoded PDF stream {i}")
        fonts = pdf_fonts(data)
        bad = [f for f in fonts if not f.lower().startswith("arial")]
        if bad:
            out.append(f"{rel}: non-Arial fonts {bad}")
    if ext == ".pyc":
        out.append(f"{rel}: compiled bytecode")
    return out


def scan(root: Path) -> dict:
    findings = []
    files = {}
    if not root.exists():
        return {"present": False, "files": {}, "findings": [f"{root.name}: missing"]}
    for dirpath, dirnames, names in os.walk(root):
        for d in dirnames:
            if d == "__pycache__":
                findings.append(f"{os.path.relpath(os.path.join(dirpath, d), root)}: __pycache__ directory")
        for n in sorted(names):
            p = Path(dirpath) / n
            rel = p.relative_to(root).as_posix()
            files[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
            findings.extend(file_findings(p, rel))
    return {"present": True, "files": dict(sorted(files.items())), "findings": findings}


def run(check_mirror: bool = True) -> dict:
    lane = scan(HERE)
    out = {"lane_files": len(lane["files"]), "lane_findings": lane["findings"]}
    if check_mirror:
        mir = scan(MIRROR)
        out["mirror_files"] = len(mir["files"])
        out["mirror_findings"] = mir["findings"]
        out["mirror_identical"] = bool(mir["present"] and mir["files"] == lane["files"])
        if mir["present"] and mir["files"] != lane["files"]:
            a, b = set(lane["files"]), set(mir["files"])
            out["mirror_only_in_lane"] = sorted(a - b)
            out["mirror_only_in_mirror"] = sorted(b - a)
            out["mirror_differs"] = sorted(k for k in a & b if lane["files"][k] != mir["files"][k])
    out["ok"] = not out["lane_findings"] and (not check_mirror or (not out["mirror_findings"] and out["mirror_identical"]))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--no-mirror", action="store_true")
    a = ap.parse_args(argv)
    res = run(check_mirror=not a.no_mirror)
    print(json.dumps(res, sort_keys=True, indent=1))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
