"""Verify the four frozen declaration sets using HTTPS GET only."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode

URL = "https://api.gigalean.org/api/v1/decls"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check(pin):
    query = urlencode({k: pin[k] for k in ("repo", "path")})
    info = json.loads(subprocess.check_output([
        "curl", "--proto", "=https", "-fsS", "--retry", "1", "--max-time", "30", f"{URL}?{query}"
    ]))
    records = [dict(kind=d["kind"], name=d["name"], line=d["line"],
                    signature_sha256=sha(d["signature"].encode())) for d in info["declarations"]]
    digest = sha(json.dumps(records, sort_keys=True, separators=(",", ":")).encode())
    return dict(repo=pin["repo"], path=pin["path"], head=info["head_sha"],
                count=len(records), sha256=digest, sorry=info["sorry_count"],
                axioms=info["axiom_count"], match=(
                    info["head_sha"] == pin["head_sha"] and digest == pin["declarations_sha256"]
                    and records == pin["declarations"] and info["axiom_count"] == pin["axiom_count"]
                    and info["sorry_count"] == pin["sorry_count"]))


def main():
    root = Path(__file__).resolve().parent
    pins = json.loads((root.parents[1] / "exploratory/wave56_b2_edge_mode_lorentz/results/gigalean_pins.json").read_text())
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(check, pins["records"]))
    result = dict(method="HTTPS GET", rows=rows, vbm_writes=0)
    (root / "results/pins.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
