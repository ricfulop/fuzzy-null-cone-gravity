"""Hygiene scan of the lane (and, when present, its mirror).

  * no banned token (three letters, built below from code points) in any relative path, directory
    names included, in any file's raw bytes, or in any decoded PDF stream (ASCIIHex and Flate
    layers unwrapped in a loop; a stream with an unknown filter is a finding), case-insensitive;
  * no host path prefix in any file;
  * every .json file parses as strict RFC 8259 JSON (no NaN or Infinity, no duplicate keys);
  * the prose (report.md, decisions.tsv) names no internal tooling;
  * no bytecode: no __pycache__ directory and no .pyc file in this lane, its mirror, or the two
    read-only lanes.

    python hygiene.py          write results/hygiene.json
    python hygiene.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import re
import sys
import zlib
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w43_common as W  # noqa: E402

OUT = W.RESULTS / "hygiene.json"
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
HOST_PREFIXES = tuple(("/" + p + "/").encode() for p in ("Users", "home", "private", "tmp", "var" + "/" + "folders"))
INTERNAL_NAMES = tuple(n.encode() for n in ("open" + "research", "scratch" + "pad", "sw" + "arm", "mcp" + "__",
                                             "claude" + " code", "chat" + "_"))
PROSE = ("report.md", "decisions.tsv")
# The stream keyword after a dictionary; the dictionary itself is everything between the last
# "N G obj" before it and the keyword, so it never spans an earlier object (an earlier font
# descriptor's /Flags once read as the /Fl filter and Flate ran twice).
STREAM_KW_RE = re.compile(rb">>\s*stream(?:\r\n|\n|\r)")
OBJ_RE = re.compile(rb"(?<![0-9])\d+\s+\d+\s+obj\b")
FILTER_RE = re.compile(rb"/Filter\s*(\[[^\]]*\]|/[A-Za-z0-9#]+)")
NAME_RE = re.compile(rb"/([A-Za-z0-9#]+)")
LENGTH_RE = re.compile(rb"/Length\s+(\d+)(\s+(\d+)\s+R)?(?![0-9A-Za-z])")


def _stream_length(data: bytes, header: bytes) -> int | None:
    """The /Length of a stream: direct, or through an indirect "N G R" object; None if absent."""
    m = LENGTH_RE.search(header)
    if m is None:
        return None
    if m.group(2) is None:
        return int(m.group(1))
    ref = re.search(rb"(?<![0-9])%d\s+%d\s+obj\s+(\d+)\s+endobj" % (int(m.group(1)), int(m.group(3))), data)
    return int(ref.group(1)) if ref else None


def _apply_filter(name: bytes, body: bytes) -> bytes:
    if name in (b"ASCIIHexDecode", b"AHx"):
        hexdata = re.sub(rb"\s", b"", body).split(b">", 1)[0]
        if len(hexdata) % 2:
            hexdata += b"0"
        return bytes.fromhex(hexdata.decode("ascii"))
    if name in (b"FlateDecode", b"Fl"):
        dec = zlib.decompressobj()
        out = dec.decompress(body) + dec.flush()
        if not dec.eof:
            raise ValueError("truncated Flate stream")
        return out
    raise ValueError(f"unknown filter {name.decode('ascii', 'replace')}")


def decode_pdf_streams(data: bytes) -> tuple[list[bytes], list[str]]:
    """Every stream of a PDF, decoded through its own /Filter chain; and the problems found.

    A stream that cannot be decoded (unknown filter, bad Flate or hex data, a /Length that does not
    end at "endstream") is a problem, so the scan fails closed instead of raising."""
    out, problems = [], []
    pos = 0
    while True:
        m = STREAM_KW_RE.search(data, pos)
        if m is None:
            break
        objs = list(OBJ_RE.finditer(data, pos, m.start()))
        if not objs:
            problems.append(f"stream at byte {m.start()} has no object header")
            break
        dict_start = data.find(b"<<", objs[-1].end(), m.start() + 2)
        header = data[dict_start:m.start() + 2]
        start = m.end()
        length = _stream_length(data, header)
        if length is not None and re.match(rb"\s*endstream", data[start + length:start + length + 32]):
            end = start + length
        else:
            end = data.find(b"endstream", start)
            if end < 0:
                problems.append(f"unterminated stream at byte {start}")
                break
            problems.append(f"stream at byte {start}: /Length does not end at endstream")
        body = data[start:end]
        fm = FILTER_RE.search(header)
        filters = NAME_RE.findall(fm.group(1)) if fm else []
        try:
            for f in filters:
                body = _apply_filter(f, body)
        except (ValueError, zlib.error) as exc:
            problems.append(f"stream at byte {start} not decoded: {exc}")
        out.append(body)
        pos = data.find(b"endstream", end) + len(b"endstream")
    return out, problems


def scan_tree(root: Path, rel_root: str) -> dict[str, Any]:
    findings: list[str] = []
    files = sorted(p for p in root.rglob("*") if p.is_file())
    pdf_streams = pdf_bytes = json_files = 0
    for p in files:
        rel = f"{rel_root}/{p.relative_to(root).as_posix()}"
        data = p.read_bytes()
        if TOKEN in rel.lower().encode():
            findings.append(f"token in path {rel}")
        if TOKEN in data.lower():
            findings.append(f"token in bytes {rel}")
        for h in HOST_PREFIXES:
            if h in data:
                findings.append(f"host path in {rel}")
        if p.suffix == ".pdf":
            streams, problems = decode_pdf_streams(data)
            findings += [f"{rel}: {x}" for x in problems]
            pdf_streams += len(streams)
            pdf_bytes += sum(len(s) for s in streams)
            if any(TOKEN in s.lower() for s in streams):
                findings.append(f"token in decoded PDF stream {rel}")
            if not streams:
                findings.append(f"no stream decoded in {rel}")
        if p.suffix == ".json":
            json_files += 1
            try:
                W.loads_strict_json(data.decode("utf-8"))
            except ValueError as exc:
                findings.append(f"not strict JSON {rel}: {type(exc).__name__}")
        if p.name in PROSE and p.parent == root:
            low = data.lower()
            for n in INTERNAL_NAMES:
                if n in low:
                    findings.append(f"internal tooling name in {rel}")
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            findings.append(f"bytecode {rel}")
    return {"files": len(files), "pdf_streams_decoded": pdf_streams, "pdf_decoded_bytes": pdf_bytes,
            "json_files_strict": json_files, "findings": findings}


def bytecode_in(root: Path) -> list[str]:
    if not root.exists():
        return []
    return sorted(p.relative_to(W.REPO).as_posix() for p in root.rglob("*")
                  if p.name == "__pycache__" or p.suffix == ".pyc")


def build() -> dict[str, Any]:
    lane = scan_tree(W.LANE, W.LANE_REL)
    mirror_root = W.REPO / W.MIRROR_REL
    mirror = scan_tree(mirror_root, W.MIRROR_REL) if mirror_root.exists() else None
    bytecode = {rel: bytecode_in(W.REPO / rel) for rel in (W.LANE_REL, W.MIRROR_REL, W.W29_REL, W.X26_REL)}
    clean = (not lane["findings"] and (mirror is None or not mirror["findings"])
             and not any(bytecode.values()))
    return {"lane": lane, "mirror": mirror, "bytecode": bytecode,
            "rules": ["banned token in paths, bytes and decoded PDF streams", "host path prefixes", "strict JSON",
                      "internal tooling names in report.md and decisions.tsv", "no bytecode"],
            "D.hygiene_clean": clean}


def main(argv: list[str]) -> int:
    doc = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("hygiene --check:", "identical" if same else "DIFFERS")
        return 0 if same and doc["D.hygiene_clean"] else 1
    W.write_json(OUT, doc)
    print(f"hygiene: lane {doc['lane']['files']} files, findings {doc['lane']['findings']}; "
          f"mirror {None if doc['mirror'] is None else doc['mirror']['findings']}; bytecode {doc['bytecode']}; "
          f"clean {doc['D.hygiene_clean']}")
    return 0 if doc["D.hygiene_clean"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
