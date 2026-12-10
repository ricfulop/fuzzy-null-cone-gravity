"""Deliverable hygiene for the W50-XCINF-EIKONAL lane (and its mirror).

Checks, for every file under the lane:
  * the banned three-letter token (built from chr() codes below) is absent, case-insensitively, from
    the relative path, the raw bytes, every decoded PDF stream (ASCIIHex and Flate unwrapped in the
    order the /Filter names them) and every PNG text chunk;
  * text files carry no host paths (user home, private, temporary or per-user cache folders);
  * JSON files parse under RFC 8259 (no NaN or Infinity);
  * figure PDFs embed Arial fonts only and PNGs declare 300 dpi;
  * no bytecode caches are present.

Usage: python hygiene.py [--root DIR]   (exit 1 and print the findings when any check fails)
"""
import argparse
import json
from pathlib import Path
import re
import struct
import sys
import zlib

HERE = Path(__file__).resolve().parent
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
HOST_PATHS = [("/" + s + "/").encode() for s in ("Users", "home", "private", "tmp", "var/folders")]
TEXT_SUFFIXES = {".py", ".json", ".md", ".lean", ".sh", ".txt", ".tsv", ".csv", ".svg", ".toml", ".cfg"}
ALLOWED_FONTS = {b"ArialMT", b"Arial-BoldMT", b"Arial-ItalicMT", b"Arial-BoldItalicMT"}
PNG_PPM_300DPI = 11811  # 300 dpi in pixels per metre (rounded)


def _has_token(data):
    return TOKEN in data.lower()


def _reject_constant(name):
    raise ValueError(f"non-finite JSON constant {name}")


# ---------------------------------------------------------------- PDF streams
_OBJ = re.compile(rb"(\d+)\s+(\d+)\s+obj\b")


def _resolve_length(pdf, value):
    m = re.fullmatch(rb"\s*(\d+)\s+(\d+)\s+R\s*", value)
    if not m:
        return int(value)
    target = re.search(rb"(?<!\d)" + m.group(1) + rb"\s+" + m.group(2) + rb"\s+obj\s*(\d+)", pdf)
    return int(target.group(1))


def pdf_streams(pdf):
    """Yield (filters, decoded_bytes or None) for every stream; None marks a decode failure."""
    for m in re.finditer(rb"stream\r?\n", pdf):
        start = m.end()
        head_start = None
        for o in _OBJ.finditer(pdf, 0, m.start()):
            head_start = o.end()
        if head_start is None:
            yield [], None
            continue
        head = pdf[head_start:m.start()]
        if not head.rstrip().endswith(b">>"):
            continue  # the word "stream" inside a string or a content stream, not a stream keyword
        lm = re.search(rb"/Length\s+(\d+\s+\d+\s+R|\d+)", head)
        if not lm:
            yield [], None
            continue
        body = pdf[start:start + _resolve_length(pdf, lm.group(1))]
        fm = re.search(rb"/Filter\s*(\[[^\]]*\]|/[A-Za-z0-9]+)", head)
        filters = re.findall(rb"/([A-Za-z0-9]+)", fm.group(1)) if fm else []
        data = body
        ok = True
        for f in filters:
            if f == b"ASCIIHexDecode":
                hexdata = re.sub(rb"\s+", b"", data).rstrip(b">")
                if len(hexdata) % 2:
                    hexdata += b"0"
                data = bytes.fromhex(hexdata.decode())
            elif f == b"FlateDecode":
                d = zlib.decompressobj()
                try:
                    data = d.decompress(data)
                except zlib.error:
                    ok = False
                    break
                if not d.eof:
                    ok = False
                    break
            else:
                ok = False
                break
        yield filters, (data if ok else None)


def pdf_fonts(pdf):
    return {re.sub(rb"^[A-Z]{6}\+", b"", f) for f in re.findall(rb"/BaseFont\s*/([^\s/>\]]+)", pdf)}


# ---------------------------------------------------------------- PNG chunks
def png_chunks(data):
    pos = 8
    while pos + 8 <= len(data):
        length, kind = struct.unpack(">I4s", data[pos:pos + 8])
        yield kind, data[pos + 8:pos + 8 + length]
        pos += 12 + length


def png_findings(data):
    out = []
    phys = None
    for kind, body in png_chunks(data):
        if kind == b"pHYs":
            phys = struct.unpack(">IIB", body)
        elif kind == b"tEXt" and _has_token(body):
            out.append("token in tEXt")
        elif kind == b"zTXt":
            key, _, rest = body.partition(b"\0")
            if _has_token(key) or _has_token(zlib.decompress(rest[1:])):
                out.append("token in zTXt")
        elif kind == b"iTXt" and _has_token(body):
            out.append("token in iTXt")
    if phys is None or phys[2] != 1 or abs(phys[0] - PNG_PPM_300DPI) > 1 or abs(phys[1] - PNG_PPM_300DPI) > 1:
        out.append(f"PNG resolution is not 300 dpi: {phys}")
    return out


# ---------------------------------------------------------------- scan
def scan(root):
    root = Path(root)
    findings = []
    files = sorted(p for p in root.rglob("*") if p.is_file())
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if _has_token(rel.encode()):
            findings.append(f"{rel}: token in path")
        if p.name == "__pycache__" or p.suffix == ".pyc" or p.name == ".pytest_cache":
            findings.append(f"{rel}: cache artifact")
    stats = {"files": len(files), "pdf_streams": 0, "pdf_decoded_bytes": 0, "png_files": 0}
    for p in files:
        rel = p.relative_to(root).as_posix()
        data = p.read_bytes()
        if _has_token(data):
            findings.append(f"{rel}: token in raw bytes")
        if p.suffix in TEXT_SUFFIXES:
            for hp in HOST_PATHS:
                if hp in data:
                    findings.append(f"{rel}: host path {hp.decode()}")
        if p.suffix == ".json":
            try:
                json.loads(data, parse_constant=_reject_constant)
            except ValueError as exc:
                findings.append(f"{rel}: not RFC 8259 JSON ({exc})")
        if p.suffix == ".pdf":
            for filters, decoded in pdf_streams(data):
                stats["pdf_streams"] += 1
                if decoded is None:
                    findings.append(f"{rel}: undecodable stream {filters}")
                    continue
                stats["pdf_decoded_bytes"] += len(decoded)
                if _has_token(decoded):
                    findings.append(f"{rel}: token in decoded stream")
            fonts = pdf_fonts(data)
            if not fonts or not fonts <= ALLOWED_FONTS:
                findings.append(f"{rel}: fonts {sorted(f.decode() for f in fonts)}")
        if p.suffix == ".png":
            stats["png_files"] += 1
            findings.extend(f"{rel}: {f}" for f in png_findings(data))
    return findings, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(HERE))
    a = ap.parse_args()
    findings, stats = scan(a.root)
    print(json.dumps({"findings": findings, "stats": stats}, indent=1))
    sys.exit(1 if findings else 0)


if __name__ == "__main__":
    main()
