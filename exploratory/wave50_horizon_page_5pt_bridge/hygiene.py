"""Verify hygiene: zero banned 3-letter token, zero host paths, strict finite JSON, no cache files."""
import json
from pathlib import Path
import re
import zlib

HERE = Path(__file__).resolve().parent
BANNED = bytes((111, 114, 120))
TOKENS = (BANNED, bytes((47, 85, 115, 101, 114, 115, 47)), b"/var/" + b"folders/")
PDF_STREAM = re.compile(rb"([^\r\n]*?/FlateDecode[^\r\n]*?)>>\s*stream\r?\n(.*?)\r?\nendstream", re.S)


def _nonfinite(token):
    raise ValueError(f"Non-finite JSON constant: {token}")


def scan(root=HERE):
    problems = []
    for p in sorted(Path(root).rglob("*")):
        rel = p.relative_to(root)
        if any(part in ("__pycache__", ".pytest_cache") for part in rel.parts) or p.suffix == ".pyc":
            problems.append(f"cache:{rel}")
            continue
        if not p.is_file():
            continue
        raw = p.read_bytes()
        chunks = [raw, str(rel).encode("utf-8")]
        if p.suffix == ".pdf":
            for _, stream in PDF_STREAM.findall(raw):
                try:
                    chunks.append(zlib.decompress(stream))
                except zlib.error:
                    pass
        if any(tok.lower() in data.lower() for tok in TOKENS for data in chunks):
            problems.append(f"token:{rel}")
        if p.suffix == ".json":
            json.loads(raw, parse_constant=_nonfinite)
    return problems


if __name__ == "__main__":
    bad = scan(HERE)
    if bad:
        raise ValueError(f"Hygiene violations: {bad}")
    print(json.dumps({"hygiene_clean": True, "checked_dir": HERE.name}, sort_keys=True))
