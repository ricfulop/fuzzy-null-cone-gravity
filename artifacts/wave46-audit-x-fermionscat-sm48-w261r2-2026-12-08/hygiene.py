"""Hygiene scans for the W46-XFERMIONSCAT audit lane.

Used three ways:
  * CLI: ``python -B hygiene.py --check`` scans this lane and its mirror and exits non-zero on any finding;
  * s_static_evidence.py applies the same scans, read-only, to the audited lane's committed bytes;
  * a_assemble_verdict.py uses them for this lane's scope invariants.

Checks
  * banned token: the three bytes 111, 114, 120, case-insensitive, in every relative path and in every
    file's stored bytes; for PDFs also in every decoded stream (filters unwrapped in order, ASCIIHex and
    Flate; the stream dictionary is taken from the last 'N G obj' header before the stream keyword, the body
    is delimited by /Length, and a stream that cannot be decoded is a finding);
  * host paths in stored and decoded bytes;
  * the eight-hex prefix of the refuted W26-1 commit (assembled at run time, so this file does not hold it);
  * affirmative full-consistency claims and affirmative Paper I / Paper II regulator equations (regex);
  * network imports and remote commands in Python sources (AST);
  * strict JSON (NaN and Infinity rejected);
  * no bytecode caches or editor/system droppings.
"""
from __future__ import annotations

import ast
import bisect
import json
import re
import sys
import zlib
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
MIRROR = REPO / "artifacts" / "wave46-audit-x-fermionscat-sm48-w261r2-2026-12-08"

BANNED = bytes([111, 114, 120])
# Assembled from parts so that this file itself holds none of the host-path prefixes it scans for.
HOST_PATHS = tuple(b"/" + part + b"/" for part in (b"Us" b"ers", b"ho" b"me", b"pri" b"vate", b"t" b"mp",
                                                  b"var" b"/fol" b"ders"))
REFUTED_PREFIX = ("ab0a" + "e252").encode("ascii")
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean", ".txt"}
DROPPINGS = (".pyc", ".DS_Store", ".swp", "~")

NETWORK_MODULES = {
    "socket", "ssl", "urllib", "urllib2", "urllib3", "http", "httpx", "requests", "aiohttp", "ftplib",
    "smtplib", "telnetlib", "paramiko", "boto3", "botocore", "modal", "xmlrpc", "websocket", "websockets",
    "grpc", "google", "azure",
}
REMOTE_WORDS = {"push", "curl", "wget", "ssh", "scp", "rsync", "gh", "fetch", "pull"}
REMOTE_PREFIXES = ("http://", "https://", "ssh://", "git@")
SUBPROCESS_FUNCS = {"run", "Popen", "call", "check_call", "check_output"}

CONSISTENCY_PATTERNS = (
    re.compile(
        r"\b(?:prove[sd]?|proven|establish(?:es|ed)?|demonstrate[sd]?|certif(?:y|ies|ied))\s+(?:the\s+)?"
        r"full\s+(?:4d\s+)?(?:gravitational|quantum[- ]gravit\w*|qg)\s+consistency",
        re.IGNORECASE,
    ),
    re.compile(
        r"\bfull\s+(?:4d\s+)?(?:gravitational|quantum[- ]gravit\w*|qg)\s+consistency\s+(?:is|has\s+been|was)\s+"
        r"(?:proven|proved|established|certified|demonstrated)",
        re.IGNORECASE,
    ),
)
REGULATOR_PATTERNS = (
    re.compile(
        r"paper\s+i\s+(?:and|&)\s+paper\s+ii\s+(?:nonlinear\s+)?regulators?\s+(?:are|is)\s+"
        r"(?:equal|identical|the\s+same|equivalent)",
        re.IGNORECASE,
    ),
    re.compile(
        r"paper\s+i\s+(?:nonlinear\s+)?regulator\s+(?:is|equals)\s+(?:equal\s+to\s+|identical\s+to\s+|"
        r"the\s+same\s+as\s+)?(?:the\s+)?paper\s+ii\s+(?:nonlinear\s+)?regulator",
        re.IGNORECASE,
    ),
)

_OBJ_RE = re.compile(rb"(\d+)\s+(\d+)\s+obj\b")


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token!r}")


def _filters(head: bytes) -> list[str]:
    m = re.search(rb"/Filter\s*(\[[^\]]*\]|/[A-Za-z0-9]+)", head)
    if not m:
        return []
    return [n.decode("ascii") for n in re.findall(rb"/([A-Za-z0-9]+)", m.group(1))]


def _length(data: bytes, head: bytes) -> int | None:
    m = re.search(rb"/Length\s+(\d+)\s+(\d+)\s+R\b", head)
    if m:
        ref = re.search(rb"(?<!\d)" + m.group(1) + rb"\s+" + m.group(2) + rb"\s+obj\s*(\d+)", data)
        return int(ref.group(1)) if ref else None
    m = re.search(rb"/Length\s+(\d+)", head)
    return int(m.group(1)) if m else None


def pdf_streams(data: bytes) -> tuple[list[bytes], list[str]]:
    """Decode every stream of a PDF; return (decoded bodies, findings)."""
    heads = [m.start() for m in _OBJ_RE.finditer(data)]
    decoded: list[bytes] = []
    findings: list[str] = []
    pos = 0
    while True:
        k = data.find(b"stream", pos)
        if k < 0:
            break
        if data[max(0, k - 3):k] == b"end":
            pos = k + 6
            continue
        start = k + 6
        if data[start:start + 2] == b"\r\n":
            start += 2
        elif data[start:start + 1] in (b"\n", b"\r"):
            start += 1
        else:
            pos = k + 6
            continue
        i = bisect.bisect_right(heads, k) - 1
        if i < 0:
            findings.append(f"stream_without_object_header@{k}")
            pos = k + 6
            continue
        head = data[heads[i]:k]
        length = _length(data, head)
        if length is None:
            findings.append(f"stream_without_length@{k}")
            pos = k + 6
            continue
        body = data[start:start + length]
        ok = True
        for name in _filters(head):
            if name == "ASCIIHexDecode":
                hx = re.sub(rb"\s", b"", body).rstrip(b">")
                if len(hx) % 2:
                    hx += b"0"
                try:
                    body = bytes.fromhex(hx.decode("ascii"))
                except ValueError:
                    ok = False
                    break
            elif name == "FlateDecode":
                dec = zlib.decompressobj()
                try:
                    out = dec.decompress(body)
                except zlib.error:
                    ok = False
                    break
                if not dec.eof:
                    ok = False
                    break
                body = out
            else:
                ok = False
                break
        if ok:
            decoded.append(body)
        else:
            findings.append(f"stream_not_decoded@{k}:{'+'.join(_filters(head))}")
        pos = start + length
    return decoded, findings


def _content_findings(tag: str, data: bytes) -> list[str]:
    out = []
    if BANNED in data.lower():
        out.append(f"banned_token:{tag}")
    for hp in HOST_PATHS:
        if hp in data:
            out.append(f"host_path:{tag}:{hp.decode('ascii')}")
    return out


def scan_bytes(rel: str, data: bytes) -> dict[str, Any]:
    """Scan one file given its relative path and stored bytes."""
    findings: list[str] = []
    if BANNED in rel.lower().encode("utf-8"):
        findings.append("banned_token:path")
    if rel.endswith(DROPPINGS) or "__pycache__" in rel:
        findings.append("dropping")
    findings += _content_findings("bytes", data)
    if REFUTED_PREFIX in data.lower():
        findings.append("refuted_commit_prefix")
    n_streams = 0
    decoded_bytes = 0
    if rel.endswith(".pdf"):
        streams, sf = pdf_streams(data)
        findings += sf
        n_streams = len(streams)
        for j, body in enumerate(streams):
            decoded_bytes += len(body)
            findings += _content_findings(f"pdf_stream_{j}", body)
    if rel.endswith(".json"):
        try:
            json.loads(data.decode("utf-8"), parse_constant=_reject_constant)
        except (ValueError, UnicodeDecodeError) as exc:
            findings.append(f"json_not_strict:{type(exc).__name__}")
    return {"findings": findings, "pdf_streams": n_streams, "pdf_decoded_bytes": decoded_bytes}


def affirmative_claims(text: str) -> dict[str, list[str]]:
    flat = re.sub(r"\s+", " ", text)
    return {
        "full_consistency": [m.group(0) for p in CONSISTENCY_PATTERNS for m in p.finditer(flat)],
        "regulators_equated": [m.group(0) for p in REGULATOR_PATTERNS for m in p.finditer(flat)],
    }


def _call_name(node: ast.AST) -> str:
    if isinstance(node, ast.Attribute):
        return node.attr
    if isinstance(node, ast.Name):
        return node.id
    return ""


def network_findings(source: str, rel: str) -> list[str]:
    """AST scan: network modules imported, or remote commands passed to subprocess."""
    tree = ast.parse(source, filename=rel)
    out: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in NETWORK_MODULES:
                    out.append(f"network_import:{a.name}")
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            if node.module.split(".")[0] in NETWORK_MODULES:
                out.append(f"network_import:{node.module}")
        elif isinstance(node, ast.Call) and _call_name(node.func) in SUBPROCESS_FUNCS:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
                    v = sub.value.strip()
                    if v in REMOTE_WORDS or v.startswith(REMOTE_PREFIXES):
                        out.append(f"remote_command_word:{v}")
    return out


def list_files(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*") if p.is_file())


def scan_tree(root: Path, label: str) -> dict[str, Any]:
    if not root.exists():
        return {"label": label, "exists": False, "files": 0, "findings": {}}
    files = list_files(root)
    findings: dict[str, list[str]] = {}
    pdf_streams_total = 0
    pdf_decoded_total = 0
    for p in files:
        rel = p.relative_to(root).as_posix()
        data = p.read_bytes()
        res = scan_bytes(f"{label}/{rel}", data)
        f = list(res["findings"])
        pdf_streams_total += res["pdf_streams"]
        pdf_decoded_total += res["pdf_decoded_bytes"]
        if p.suffix in TEXT_SUFFIXES:
            text = data.decode("utf-8")
            claims = affirmative_claims(text)
            f += [f"affirmative_{k}:{v[:80]}" for k, vs in claims.items() for v in vs]
            if p.suffix == ".py":
                f += network_findings(text, rel)
        if f:
            findings[rel] = f
    return {
        "label": label,
        "exists": True,
        "files": len(files),
        "pdf_streams_decoded": pdf_streams_total,
        "pdf_decoded_bytes": pdf_decoded_total,
        "findings": findings,
    }


def run_check() -> dict[str, Any]:
    lane = scan_tree(LANE, "lane")
    mirror = scan_tree(MIRROR, "mirror")
    clean = not lane["findings"] and not mirror["findings"] and lane["files"] > 0
    return {"lane": lane, "mirror": mirror, "clean": clean}


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    res = run_check()
    if "--json" in args:
        print(json.dumps(res, indent=1, sort_keys=True, allow_nan=False))
    else:
        for side in ("lane", "mirror"):
            r = res[side]
            print(f"{side}: exists={r['exists']} files={r['files']} pdf_streams={r.get('pdf_streams_decoded', 0)} "
                  f"findings={sum(len(v) for v in r['findings'].values())}")
            for rel, f in sorted(r["findings"].items()):
                print(f"  {rel}: {f}")
        print(f"hygiene_clean={res['clean']}")
    if "--check" in args and not res["clean"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
