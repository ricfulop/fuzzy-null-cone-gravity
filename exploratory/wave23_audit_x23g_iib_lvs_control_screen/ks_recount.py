"""Independent Kreuzer-Skarke recount for Audit X23G (auditor code).

Usage:  python3 -I -B ks_recount.py <download_dir> [--fetch]
  <download_dir>/alltoric.spec.gz  : the public Hodge list (sha256 pinned below)
  --fetch                          : query the public CGI once per selected pair (1 s spacing)
                                     and store each response body in <download_dir> (never
                                     in the repository); otherwise reuse stored bodies.
Writes outputs/ks_recount.json next to this file.  Response bodies are not committed.
"""
import gzip
import hashlib
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
HODGE_URL = "https://hep.itp.tuwien.ac.at/~kreuzer/pub/misc/alltoric.spec.gz"
HODGE_SHA = "5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038"
CGI = "https://quark.itp.tuwien.ac.at/cgi-bin/cy/cydata.cgi?h11={}&h12={}&L=100000"


def parse_hodge(raw):
    if hashlib.sha256(raw).hexdigest() != HODGE_SHA:
        raise SystemExit("Hodge list hash mismatch")
    rows = []
    for line in gzip.decompress(raw).decode().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        a, b, c = (int(x) for x in line.split())
        rows.append((a, b, c))
    return rows


def count_polytopes(body, h11, h21):
    """Count result headers 'H:h11,h21 [chi]' and cross-check the '#NF:' total."""
    text = body.decode("latin-1")
    heads = re.findall(r"H:(\d+),(\d+) \[(-?\d+)\]", text)
    nf = re.findall(r"#NF:\s*(\d+)", text)
    if len(nf) != 1:
        raise ValueError(f"no unique #NF line for {(h11, h21)}")
    if any((int(a), int(b)) != (h11, h21) for a, b, _ in heads):
        raise ValueError("foreign Hodge pair in response")
    if len(heads) != int(nf[0]):
        raise ValueError(f"header count {len(heads)} != #NF {nf[0]}")
    return len(heads)


def main():
    ddir = Path(sys.argv[1])
    fetch = "--fetch" in sys.argv
    rows = parse_hodge((ddir / "alltoric.spec.gz").read_bytes())
    pairs = sorted({(a, b) for a, b, _ in rows})
    euler_ok = all(c == 2 * (a - b) for a, b, c in rows)
    sel = [(a, b) for a, b in pairs if a >= 2 and b - a >= 275]
    out = {
        "hodge_url": HODGE_URL, "hodge_sha256": HODGE_SHA,
        "hodge_lines": len(rows), "distinct_pairs": len(pairs), "euler_relation_all": euler_ok,
        "selected_pairs": len(sel),
        "h11_range": [min(a for a, _ in sel), max(a for a, _ in sel)],
        "chi_range": [min(2 * (a - b) for a, b in sel), max(2 * (a - b) for a, b in sel)],
        "pairs_raw_abs_chi_ge_551": sum(2 * (b - a) >= 551 for a, b in sel),
        "pairs_raw_abs_chi_ge_1101": sum(2 * (b - a) >= 1101 for a, b in sel),
        "pairs_h11_ge_3": sum(a >= 3 for a, _ in sel),
        "max_h21_minus_h11": max(b - a for a, b in pairs),
    }
    counts = {}
    for a, b in sel:
        path = ddir / f"cgi_{a}_{b}.html"
        if fetch and not path.exists():
            with urllib.request.urlopen(CGI.format(a, b), timeout=60) as resp:
                path.write_bytes(resp.read())
            time.sleep(1.0)
        if path.exists():
            body = path.read_bytes()
            counts[f"{a},{b}"] = {"count": count_polytopes(body, a, b),
                                  "sha256": hashlib.sha256(body).hexdigest()}
    out["cgi_pairs_checked"] = len(counts)
    out["cgi_polytopes_total"] = sum(v["count"] for v in counts.values())
    out["cgi_counts"] = counts
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "ks_recount.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "cgi_counts"}, sort_keys=True))


if __name__ == "__main__":
    main()
