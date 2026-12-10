"""Harvest the W50-XCINF-EIKONAL Spark run log.

Decodes the chunked base64(zlib(json)) DATA lines, checks every payload against its HASH line
(SHA-256 and byte count) and against the LEDGER line, and writes
  results/spark/<kind>.json   the decoded payload bytes, unchanged
  results/spark_ledger.json   the run ledger, the raw-log digest and the check outcomes.
The raw log is not committed; its SHA-256 and byte count are recorded instead.

Usage: python harvest.py RUN_LOG --run-id RUN --exp-id EXP --commit SHA
       python harvest.py --verify          (re-check committed payloads against the ledger)
"""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "results" / "spark"
LEDGER = HERE / "results" / "spark_ledger.json"
KINDS = ("box", "boundary", "dense_e2", "dense_pw", "dense_pw_cross", "saddle", "species",
         "tp", "tp_junction", "v0_control", "variants", "ws")
KEYWORDS = ("DATA", "HASH", "LEDGER", "HARDWARE", "ADMISSION")


def _keyword(line):
    """Return (keyword, rest) for a transport line; tolerate a log prefix before the keyword."""
    tokens = line.split(" ")
    for i, tok in enumerate(tokens):
        if tok in KEYWORDS:
            return tok, " ".join(tokens[i + 1:])
    return None, None


def parse(text):
    chunks, hashes, ledger, hardware, problems = {}, {}, None, None, []
    for line in text.splitlines():
        key, rest = _keyword(line.rstrip("\r"))
        if key == "DATA":
            name, idx, total, data = rest.split(" ")
            slot = chunks.setdefault(name, {"total": int(total), "parts": {}})
            if slot["total"] != int(total):
                problems.append(f"{name}: inconsistent chunk totals")
            prev = slot["parts"].get(int(idx))
            if prev is not None and prev != data:
                problems.append(f"{name}: conflicting duplicate chunk {idx}")
            slot["parts"][int(idx)] = data
        elif key == "HASH":
            name, digest, size = rest.split(" ")
            if name in hashes and hashes[name] != (digest, int(size)):
                problems.append(f"{name}: conflicting HASH lines")
            hashes[name] = (digest, int(size))
        elif key == "LEDGER":
            if ledger is not None:
                problems.append("more than one LEDGER line")
            ledger = json.loads(rest)
        elif key == "HARDWARE":
            hardware = json.loads(rest)
    return chunks, hashes, ledger, hardware, problems


def decode(slot):
    missing = [i for i in range(1, slot["total"] + 1) if i not in slot["parts"]]
    if missing or len(slot["parts"]) != slot["total"]:
        raise ValueError(f"missing chunks {missing[:5]}")
    encoded = "".join(slot["parts"][i] for i in range(1, slot["total"] + 1))
    return zlib.decompress(base64.b64decode(encoded, validate=True))


def harvest(log_path, run_id, exp_id, commit):
    raw_log = Path(log_path).read_bytes()
    chunks, hashes, ledger, hardware, problems = parse(raw_log.decode("utf-8", errors="strict"))
    if ledger is None:
        raise SystemExit("no LEDGER line in the run log")
    checks = {}
    payloads = {}
    for name in sorted(set(chunks) | set(hashes) | set(ledger.get("sha256", {}))):
        try:
            raw = decode(chunks[name])
        except (KeyError, ValueError) as exc:
            problems.append(f"{name}: {exc!r}")
            continue
        digest = sha256(raw).hexdigest()
        ok = (
            hashes.get(name) == (digest, len(raw))
            and ledger["sha256"].get(name) == digest
            and ledger["bytes"].get(name) == len(raw)
        )
        json.loads(raw)
        checks[name] = {"sha256": digest, "bytes": len(raw), "ok": bool(ok)}
        payloads[name] = raw
    expected = {f"{k}.json" for k in KINDS}
    identity = {
        "run_id_matches": ledger.get("runId") == run_id,
        "exp_id_matches": ledger.get("expId") == exp_id,
        "commit_matches": ledger.get("commit") == commit,
    }
    payload_sha_ok = (
        not problems
        and set(checks) == expected
        and all(c["ok"] for c in checks.values())
        and not ledger.get("task_errors")
        and all(identity.values())
    )
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, raw in payloads.items():
        (OUT_DIR / name).write_bytes(raw)
    record = {
        "ledger": ledger,
        "hardware_line": hardware,
        "raw_log_sha256": sha256(raw_log).hexdigest(),
        "raw_log_bytes": len(raw_log),
        "payload_checks": checks,
        "identity": identity,
        "problems": problems,
        "payload_sha_ok": bool(payload_sha_ok),
    }
    LEDGER.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
    return record


def verify():
    """Re-hash the committed payloads against the committed ledger (used by reproduce.py)."""
    record = json.loads(LEDGER.read_text())
    ok = record["payload_sha_ok"]
    for name, chk in record["payload_checks"].items():
        raw = (OUT_DIR / name).read_bytes()
        ok = ok and sha256(raw).hexdigest() == chk["sha256"] == record["ledger"]["sha256"][name]
        ok = ok and len(raw) == chk["bytes"]
    return bool(ok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log", nargs="?")
    ap.add_argument("--run-id")
    ap.add_argument("--exp-id")
    ap.add_argument("--commit")
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    if a.verify:
        ok = verify()
        print(json.dumps({"payloads_verified": ok}))
        sys.exit(0 if ok else 1)
    rec = harvest(a.log, a.run_id, a.exp_id, a.commit)
    print(json.dumps({"payload_sha_ok": rec["payload_sha_ok"], "problems": rec["problems"],
                      "files": sorted(rec["payload_checks"])}, indent=1))
    sys.exit(0 if rec["payload_sha_ok"] else 1)


if __name__ == "__main__":
    main()
