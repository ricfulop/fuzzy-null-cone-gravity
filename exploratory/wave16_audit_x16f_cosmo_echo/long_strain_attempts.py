"""Summarize the 4,096 s strain retrieval attempts (curl probe log) into long_strain_attempts.json.

Usage: python long_strain_attempts.py <attempts.log>
Each log line: <UTC stamp> attempt=<n> key=<event_detector> probe=<HTTP code> url=<url>
(000 means no HTTP response within 30 s). A DONE line would carry sha256 and bytes.
"""
import re
import sys
from collections import Counter, defaultdict

from audit_common import save


def main(path):
    lines = open(path).read().splitlines()
    probes = [dict(re.findall(r"(\w+)=(\S+)", ln)) | {"utc": ln.split()[0]} for ln in lines if " probe=" in ln]
    done = [dict(re.findall(r"(\w+)=(\S+)", ln)) for ln in lines if " DONE " in ln]
    by_url = defaultdict(Counter)
    for p in probes:
        by_url[(p["key"], p["url"])][p["probe"]] += 1
    out = {"window_utc": [probes[0]["utc"], probes[-1]["utc"]] if probes else [],
           "probe_command": "curl -sS -L -r 0-1023 --max-time 30 (range probe before a full download)",
           "urls": [{"key": k, "url": u, "http_codes": dict(c)} for (k, u), c in sorted(by_url.items())],
           "total_probes": len(probes),
           "obtained": [{"key": d["key"], "url": d["url"], "sha256": d["sha256"], "bytes": int(d["bytes"])} for d in done]}
    save("long_strain_attempts.json", out)
    print(out["total_probes"], "probes;", len(out["obtained"]), "files obtained")


if __name__ == "__main__":
    main(sys.argv[1])
