"""Rebuild the files a tracked X24P Spark run emitted into its log.

    python3 recover.py <run log> <output dir>

The job prints each file as numbered base64 parts ("X24PREC name i n data") followed by
"X24PSHA name sha256 size", ledger rows as "X24PLEDGER {json}" and admission checks as
"ADMISSION {json}".  Parts may arrive out of order or repeated; a repeated part must be
identical.  A file is written only when every part is present and its SHA-256 and size
match the digest line.  The manifest (recovered.json) lists every file, ledger row and
admission record found, with the source log's SHA-256.
"""
from __future__ import annotations

import base64
import hashlib
import json
import sys
from pathlib import Path


def parse(text):
    parts, digests, ledger, admission, summary = {}, {}, [], [], []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("X24PREC "):
            _, name, i, n, data = line.split(" ", 4)
            slot = parts.setdefault(name, {"n": int(n), "parts": {}})
            if slot["n"] != int(n):
                raise ValueError(f"{name}: inconsistent part count")
            prev = slot["parts"].get(int(i))
            if prev is not None and prev != data:
                raise ValueError(f"{name}: part {i} repeated with different data")
            slot["parts"][int(i)] = data
        elif line.startswith("X24PSHA "):
            _, name, digest, size = line.split(" ")
            if name in digests and digests[name] != (digest, int(size)):
                raise ValueError(f"{name}: conflicting digests")
            digests[name] = (digest, int(size))
        elif line.startswith("X24PLEDGER "):
            ledger.append(json.loads(line[len("X24PLEDGER "):]))
        elif line.startswith("ADMISSION {"):
            admission.append(json.loads(line[len("ADMISSION "):]))
        elif line.startswith("SUMMARY "):
            summary.append(line[len("SUMMARY "):])
    return parts, digests, ledger, admission, summary


def rebuild(parts, digests):
    files, problems = {}, []
    for name, slot in sorted(parts.items()):
        missing = [i for i in range(1, slot["n"] + 1) if i not in slot["parts"]]
        if missing:
            problems.append(f"{name}: missing parts {missing[:5]}")
            continue
        raw = base64.b64decode("".join(slot["parts"][i] for i in range(1, slot["n"] + 1)))
        if name not in digests:
            problems.append(f"{name}: no digest line")
            continue
        digest, size = digests[name]
        if hashlib.sha256(raw).hexdigest() != digest or len(raw) != size:
            problems.append(f"{name}: digest or size mismatch")
            continue
        files[name] = raw
    for name in digests:
        if name not in parts:
            problems.append(f"{name}: digest without parts")
    return files, problems


def main(argv):
    log, out = Path(argv[1]), Path(argv[2])
    with open(log, "rb") as fh:
        raw_log = fh.read()
    parts, digests, ledger, admission, summary = parse(raw_log.decode("utf-8", "replace"))
    files, problems = rebuild(parts, digests)
    out.mkdir(parents=True, exist_ok=True)
    for name, raw in files.items():
        with open(out / name, "wb") as fh:
            fh.write(raw)
    manifest = {"log_sha256": hashlib.sha256(raw_log).hexdigest(),
                "files": {n: {"sha256": hashlib.sha256(r).hexdigest(), "bytes": len(r)}
                          for n, r in files.items()},
                "ledger": ledger, "admission": admission, "summary": summary,
                "problems": problems}
    with open(out / "recovered.json", "w") as fh:
        fh.write(json.dumps(manifest, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"files": sorted(files), "problems": problems, "summary": summary}))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
