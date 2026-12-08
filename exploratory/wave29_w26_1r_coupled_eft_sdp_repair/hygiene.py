"""Hygiene scans for this lane, shared by tests/test_w26_1r.py and finalize.py.

  * banned token: the three-letter token chr(111)+chr(114)+chr(120), case-insensitive, in every relative
    path (directories included), in every file's bytes and in the decoded streams of every PDF;
  * host paths: no absolute home, temp or private-folder prefix in any file;
  * strict JSON: every .json file parses under RFC 8259 (no NaN/Infinity, no duplicate keys);
  * prose: the reports name no internal tooling;
  * remote compute: no Python file imports a cloud, GPU-service or network client.

Patterns are assembled from pieces so that this file passes its own scans.
"""
from __future__ import annotations

import codecs
import re
import sys
import zlib
from pathlib import Path

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402

BANNED = bytes([111, 114, 120])
HOST_PREFIXES = [("/" + p + "/").encode() for p in ("Users", "home", "private", "tmp", "var/folders")]
# internal tooling names, rot13-encoded so that the scan does not match its own source
_INTERNAL_ROT13 = ("bepurfgengbe", "bcraerfrnepu", "fjnez", "unearff", "pynhqr", "qryrtngr", "qverpgbe")
INTERNAL_NAMES = tuple(codecs.decode(s, "rot13") for s in _INTERNAL_ROT13)
PROSE_FILES = ("report.md", "c2_nogo_theorem.md", "decisions.tsv")
REMOTE_MODULES = ("mo" + "dal", "hugging" + "face_hub", "bo" + "to3", "requ" + "ests", "para" + "miko", "soc" + "ket",
                  "ht" + "tp", "url" + "lib", "goo" + "gle", "s" + "sh")
SKIP_DIRS = {"__pycache__", ".pytest_cache"}


def lane_files(root: Path = LANE) -> list[Path]:
    out = []
    for p in sorted(root.rglob("*")):
        if p.is_file() and not (set(p.relative_to(root).parts) & SKIP_DIRS):
            out.append(p)
    return out


def bytecode_files(root: Path = LANE) -> list[str]:
    return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__")


def pdf_streams(data: bytes) -> bytes:
    """Decoded PDF streams: ASCIIHex first when declared, then Flate; raw bytes otherwise."""
    if not data.startswith(b"%PDF"):
        return b""
    out = []
    for m in re.finditer(rb"<<(.*?)>>\s*stream\r?\n(.*?)\r?\nendstream", data, flags=re.S):
        head, raw = m.group(1), m.group(2)
        if b"ASCIIHex" in head:
            raw = bytes.fromhex(re.sub(rb"[^0-9A-Fa-f]", b"", raw.split(b">")[0]).decode())
        if b"Flate" in head:
            try:
                raw = zlib.decompress(raw)
            except zlib.error:
                pass
        out.append(raw)
    return b"\n".join(out)


def scan(root: Path = LANE) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {"banned_path": [], "banned_bytes": [], "host_path": [], "json": [],
                                   "internal_name": [], "bytecode": bytecode_files(root)}
    for p in lane_files(root):
        rel = str(p.relative_to(root))
        if BANNED in rel.lower().encode():
            found["banned_path"].append(rel)
        data = p.read_bytes()
        low = data.lower()
        if BANNED in low or BANNED in pdf_streams(data).lower():
            found["banned_bytes"].append(rel)
        if any(h in data for h in HOST_PREFIXES):
            found["host_path"].append(rel)
        if p.suffix == ".json":
            try:
                V.load_strict_json(p)
            except Exception as exc:  # noqa: BLE001
                found["json"].append(f"{rel}: {exc}")
        if rel in PROSE_FILES:
            text = data.decode("utf-8").lower()
            found["internal_name"] += [f"{rel}: {n}" for n in INTERNAL_NAMES if n in text]
    return found


def remote_compute_imports(root: Path = LANE) -> list[str]:
    pat = re.compile(r"^\s*(?:import|from)\s+(" + "|".join(REMOTE_MODULES) + r")\b", re.M)
    hits = []
    for p in lane_files(root):
        if p.suffix == ".py":
            with p.open(encoding="utf-8") as fh:
                text = fh.read()
            hits += [f"{p.relative_to(root)}: {m.group(1)}" for m in pat.finditer(text)]
    return hits


def clean(found: dict[str, list[str]]) -> bool:
    return not any(found.values())


if __name__ == "__main__":
    res = scan()
    res["remote_compute_imports"] = remote_compute_imports()
    for k, v in res.items():
        print(f"{k}: {len(v)} {v[:5]}")
    raise SystemExit(0 if clean(res) else 1)
