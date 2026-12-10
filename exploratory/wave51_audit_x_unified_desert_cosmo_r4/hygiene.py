"""Deliverable hygiene scan for this lane (and its mirror).

Every file is scanned, case-insensitively, in its relative path and its bytes; PDF
streams are also scanned after ASCIIHex and Flate decoding.  Hits: the banned
three-letter token, the refuted W26 lane tag and hash prefix, local host paths,
user names and IPv4 addresses.  PDFs must embed Arial fonts only.
"""
import argparse
import re
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent

BANNED = "".join(map(chr, (111, 114, 120)))
TEXT_TOKENS = (
    BANNED,
    "w26" + "-1",
    "ab0ae" + "252",
    "/" + "Users" + "/",
    "/" + "home" + "/",
    "/" + "private" + "/",
    "/var" + "/folders",
    "/" + "tmp" + "/",
    "ric" + "fulop",
    "spark-" + "5da5",
)
IPV4 = re.compile(rb"(?<![\d.])(?:25[0-5]|2[0-4]\d|1?\d?\d)(?:\.(?:25[0-5]|2[0-4]\d|1?\d?\d)){3}(?![\d.])")
STREAM = re.compile(rb"stream\r?\n(.*?)\r?\nendstream", re.S)
SKIP_PARTS = {"__pycache__", ".pytest_cache"}


def _lower_hits(raw: bytes) -> list:
    low = raw.lower()
    hits = [tok for tok in TEXT_TOKENS if tok.lower().encode() in low]
    if IPV4.search(raw):
        hits.append("ipv4")
    return hits


def _pdf_streams(raw: bytes):
    for block in STREAM.findall(raw):
        yield block
        data = block
        stripped = re.sub(rb"\s", b"", data)
        if stripped.endswith(b">") and re.fullmatch(rb"[0-9A-Fa-f]*>", stripped):
            try:
                data = bytes.fromhex(stripped[:-1].decode())
                yield data
            except ValueError:
                pass
        try:
            yield zlib.decompress(data)
        except zlib.error:
            pass


def pdf_fonts(path: Path) -> list:
    exe = shutil.which("pdffonts")
    if exe is None:
        for cand in ("/opt/homebrew/bin/pdffonts", "/usr/local/bin/pdffonts", "/usr/bin/pdffonts"):
            if Path(cand).is_file():
                exe = cand
                break
    if exe is None:
        raise RuntimeError("pdffonts not found")
    out = subprocess.run([exe, str(path)], capture_output=True, text=True, check=True).stdout
    return [line.split()[0] for line in out.splitlines()[2:] if line.strip()]


def scan_file(path: Path, root: Path) -> list:
    rel = path.relative_to(root).as_posix()
    hits = [f"{rel}: path:{tok}" for tok in _lower_hits(rel.encode())]
    raw = path.read_bytes()
    hits += [f"{rel}: {tok}" for tok in _lower_hits(raw)]
    if path.suffix == ".pdf":
        for block in _pdf_streams(raw):
            hits += [f"{rel}: stream:{tok}" for tok in _lower_hits(block)]
        fonts = pdf_fonts(path)
        if not fonts or any(not f.split("+")[-1].startswith("Arial") for f in fonts):
            hits.append(f"{rel}: fonts:{','.join(fonts) or 'none'}")
    return sorted(set(hits))


def scan(root: Path) -> list:
    hits = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or SKIP_PARTS & set(path.relative_to(root).parts):
            continue
        hits += scan_file(path, root)
    return hits


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("roots", nargs="*", type=Path, help="directories to scan (default: this lane)")
    args = parser.parse_args(argv)
    roots = args.roots or [HERE]
    hits = []
    for root in roots:
        hits += scan(root.resolve())
    for hit in hits:
        print(hit)
    print(f"hygiene hits: {len(hits)}")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main())
