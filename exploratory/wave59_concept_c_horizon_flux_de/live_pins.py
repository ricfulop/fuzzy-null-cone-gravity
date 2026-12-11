"""Read-only HTTPS declaration verification against Wave 54 signature pins."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def load(path):
    return json.loads(path.read_text())
import subprocess
from urllib.parse import urlencode


def run():
    pins = load(ROOT/"inputs/pins.json")
    def fetch(pin):
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode({k:pin[k] for k in ("repo","path")})
        response = subprocess.run(["curl","--proto","=https","--request","GET","-sS","--max-time","15","--retry","2","-w",
                                   "\n%{http_code}",url], capture_output=True)
        raw, _, status = response.stdout.rpartition(b"\n")
        result = {"url": url, "http_status": int(status or b"0"), "verified": False}
        if not response.returncode and status == b"200":
            data = json.loads(raw)
            declarations = [dict(kind=d["kind"], name=d["name"],
                                 signature_sha256=sha256(d["signature"].encode()).hexdigest())
                            for d in data["declarations"]]
            canonical = json.dumps(declarations, sort_keys=True, separators=(",",":"),
                                   ensure_ascii=False).encode()
            dig = sha256(canonical).hexdigest()
            result.update(live_head=data["head_sha"], frozen_head=pin["head_sha"],
                          response_sha256=sha256(raw).hexdigest(), signature_digest=dig,
                          frozen_digest=pin["declarations_sha256"], count=len(declarations),
                          theorem_count=sum(d["kind"] in ("lemma","theorem") for d in declarations),
                          sorries=data.get("sorry_count"), axioms=data.get("axiom_count"))
            result["verified"] = (type(result["sorries"]) is int and type(result["axioms"]) is int and
                                  result["sorries"] == result["axioms"] == 0 and
                                  dig == pin["declarations_sha256"] and
                                  len(declarations) == pin["declaration_count"] and
                                  result["theorem_count"] == pin["theorem_count"])
        return result
    with ThreadPoolExecutor(max_workers=5) as pool:
        records = list(pool.map(fetch,pins))
    return {"gets":len(records),"verified":sum(r["verified"] for r in records),
            "vbm_writes":0,"records":records}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
