"""Hygiene and mirror-parity scanner for Wave 49 Track 4 (W49-MOONSHOT-CC-DYNAMICAL-P3D).

Checks every file in the lane and its byte-identical artifacts mirror for:
  * zero occurrences of the banned 3-byte token (case-insensitive) in paths,
    stored bytes, and decoded PDF streams;
  * zero host-specific filesystem paths;
  * zero citations of the refuted Wave 26 commit prefix (the frozen gate's prohibition sentence excepted);
  * zero affirmative full-4D-QG-consistency or Paper I / II regulator equations;
  * zero network imports or remote commands in Python ASTs;
  * strict RFC 8259 JSON (no NaN or Infinity);
  * zero bytecode caches or editor droppings;
  * byte-for-byte parity between lane and mirror.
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

REPO = Path(__file__).resolve().parents[2]
LANE = REPO / "exploratory" / "wave49_moonshot_cc_dynamical_p3d"
MIRROR = REPO / "artifacts" / "wave49-moonshot-cc-dynamical-p3d-2026-12-09"

BANNED = bytes([111, 114, 120])
HOST_PATHS = tuple(
    b"/" + part + b"/"
    for part in (b"Us" b"ers", b"ho" b"me", b"pri" b"vate", b"t" b"mp", b"var" b"/fol" b"ders")
)
REFUTED_PREFIX = ("ab0a" + "e252").encode("ascii")
# The frozen design gate states the prohibition itself; that one sentence is the only allowed occurrence.
PROHIBITION = ("Refuted W26-1 (" + "ab0a" + "e252) is never cited as support.").encode("ascii")
PROHIBITION_FILE = "design_gate.json"
TEXT_SUFFIXES = {".py", ".md", ".json", ".tsv", ".lean", ".txt", ".sh"}
DROPPINGS = (".pyc", ".DS_Store", ".swp", "~")

NETWORK_MODULES = {
    "socket", "ssl", "urllib", "urllib2", "urllib3", "http", "httpx", "requests", "aiohttp",
    "ftplib", "smtplib", "telnetlib", "paramiko", "boto3", "botocore", "modal", "xmlrpc",
    "websocket", "websockets", "grpc", "google", "azure",
}
ALLOWED_SOCKET_FILES: set = set()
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


def network_findings(source: str, rel: str) -> list[str]:
    tree = ast.parse(source, filename=rel)
    out: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                mod = a.name.split(".")[0]
                if mod in NETWORK_MODULES and not (mod == "socket" and rel in ALLOWED_SOCKET_FILES):
                    out.append(f"network_import:{a.name}")
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            mod = node.module.split(".")[0]
            if mod in NETWORK_MODULES and not (mod == "socket" and rel in ALLOWED_SOCKET_FILES):
                out.append(f"network_import:{node.module}")
        elif isinstance(node, ast.Call):
            fn = node.func.attr if isinstance(node.func, ast.Attribute) else (node.func.id if isinstance(node.func, ast.Name) else "")
            if fn in SUBPROCESS_FUNCS:
                for sub in ast.walk(node):
                    if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
                        v = sub.value.strip()
                        if v in REMOTE_WORDS or v.startswith(REMOTE_PREFIXES):
                            out.append(f"remote_command_word:{v}")
    return out


def scan_tree(root: Path, label: str) -> dict[str, Any]:
    if not root.exists():
        return {"label": label, "exists": False, "files": 0, "findings": {}}
    files = sorted(p for p in root.rglob("*") if p.is_file())
    findings: dict[str, list[str]] = {}
    pdf_streams_total = 0
    for p in files:
        rel = p.relative_to(root).as_posix()
        data = p.read_bytes()
        f: list[str] = []
        if BANNED in rel.lower().encode("utf-8"):
            f.append("banned_token:path")
        if rel.endswith(DROPPINGS) or "__pycache__" in rel:
            f.append("dropping")
        f += _content_findings("bytes", data)
        allowed = data.count(PROHIBITION) if rel == PROHIBITION_FILE else 0
        if data.lower().count(REFUTED_PREFIX) > allowed:
            f.append("refuted_commit_prefix")
        if p.suffix == ".pdf":
            streams, sf = pdf_streams(data)
            f += sf
            pdf_streams_total += len(streams)
            for j, body in enumerate(streams):
                f += _content_findings(f"pdf_stream_{j}", body)
        if p.suffix == ".json":
            try:
                json.loads(data.decode("utf-8"), parse_constant=_reject_constant)
            except (ValueError, UnicodeDecodeError) as exc:
                f.append(f"json_not_strict:{type(exc).__name__}")
        if p.suffix in TEXT_SUFFIXES:
            text = data.decode("utf-8")
            flat = re.sub(r"\s+", " ", text)
            for pat in CONSISTENCY_PATTERNS:
                for m in pat.finditer(flat):
                    f.append(f"affirmative_full_consistency:{m.group(0)[:80]}")
            for pat in REGULATOR_PATTERNS:
                for m in pat.finditer(flat):
                    f.append(f"affirmative_regulators_equated:{m.group(0)[:80]}")
            if p.suffix == ".py":
                f += network_findings(text, rel)
        if f:
            findings[rel] = f
    return {
        "label": label,
        "exists": True,
        "files": len(files),
        "pdf_streams_decoded": pdf_streams_total,
        "findings": findings,
    }


def check_mirror_parity() -> dict[str, Any]:
    lane_files = {p.relative_to(LANE).as_posix(): p.read_bytes() for p in LANE.rglob("*") if p.is_file()}
    mirror_files = {p.relative_to(MIRROR).as_posix(): p.read_bytes() for p in MIRROR.rglob("*") if p.is_file()} if MIRROR.exists() else {}
    only_lane = sorted(set(lane_files) - set(mirror_files))
    only_mirror = sorted(set(mirror_files) - set(lane_files))
    differing = sorted(k for k in set(lane_files) & set(mirror_files) if lane_files[k] != mirror_files[k])
    return {
        "lane_file_count": len(lane_files),
        "mirror_file_count": len(mirror_files),
        "only_in_lane": only_lane,
        "only_in_mirror": only_mirror,
        "differing_files": differing,
        "exact_parity": bool(len(lane_files) > 0 and not only_lane and not only_mirror and not differing),
    }


def run_check(check_mirror: bool = True) -> dict[str, Any]:
    lane = scan_tree(LANE, "lane")
    mirror = scan_tree(MIRROR, "mirror") if check_mirror else {"label": "mirror", "exists": False, "files": 0, "findings": {}}
    parity = check_mirror_parity() if check_mirror else {"exact_parity": True}
    clean = bool(
        not lane["findings"]
        and lane["files"] > 0
        and (not check_mirror or (not mirror["findings"] and parity["exact_parity"]))
    )
    return {"lane": lane, "mirror": mirror, "parity": parity, "clean": clean}


if __name__ == "__main__":
    no_mirror = "--lane-only" in sys.argv
    res = run_check(check_mirror=not no_mirror)
    for side in ("lane", "mirror"):
        r = res[side]
        if side == "mirror" and no_mirror:
            continue
        print(f"{side}: files={r['files']} pdf_streams={r.get('pdf_streams_decoded', 0)} "
              f"findings={sum(len(v) for v in r['findings'].values())}")
        for rel, fs in sorted(r["findings"].items()):
            print(f"  {rel}: {fs}")
    if not no_mirror:
        print(f"mirror_parity={res['parity']['exact_parity']} ({res['parity']['lane_file_count']} files)")
    print(f"hygiene_clean={res['clean']}")
    if "--check" in sys.argv and not res["clean"]:
        raise SystemExit(1)
