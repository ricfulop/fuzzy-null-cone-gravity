"""Replay Lean exactly and verify declaration receipts via optional read-only HTTPS."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlencode


HERE = Path(__file__).resolve().parent
TARGET = HERE.parents[1] / "exploratory/wave59_global_3pillar_lock_2030_forecast"


def audit_proofs():
    # Alias the target tree only while obtaining its published mutation definitions.
    sys.path.insert(0, str(TARGET))
    import lean_and_pins
    sys.path.pop(0)
    cmd, version = lean_and_pins.lean_command()
    src = (HERE / "lean/Audit.lean").read_text()
    source_sha = sha256(src.encode()).hexdigest()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    mutations = json.loads((HERE / "lean/mutations.json").read_text())
    if set(names) != set(mutations) or len(names) != 24:
        raise ValueError("declared mutations do not cover the 24 public proofs")
    if re.search(r"^\s*(import|axiom)\b|\b(sorry|admit|native_decide|unsafe)\b",src,re.M):
        raise ValueError("disallowed Lean construct")

    def check(text):
        with TemporaryDirectory(prefix="wave59-audit-lean-") as folder:
            file = Path(folder) / "Probe.lean"
            file.write_text(text)
            result = subprocess.run(cmd+[file.name], cwd=folder, capture_output=True,
                                    text=True, timeout=60)
        if Path(folder).exists():
            raise ValueError("Lean temporary directory remains")
        return result

    base = check(src)
    if base.returncode or base.stderr or base.stdout:
        raise ValueError(base.stdout+base.stderr)
    ax = check(src + "\n".join(f"#print axioms Audit.{name}" for name in names))
    if ax.returncode or ax.stderr or ax.stdout.count("does not depend on any axioms") != len(names):
        raise ValueError(ax.stdout+ax.stderr)
    outcomes = {}
    for name in names:
        before,after = mutations[name]
        old = "    "+before+" :="
        if src.count(old) != 1:
            raise ValueError("ambiguous semantic mutation: "+name)
        killed = check(src.replace(old,"    "+after+" :=",1))
        if killed.returncode != 1 or "error:" not in (killed.stdout+killed.stderr):
            raise ValueError("semantic mutation survived: "+name)
        outcomes[name] = True

    # The reference verifier's default pool is parallel. Limit it to one process.
    lean_and_pins.ThreadPoolExecutor = lambda **kwargs: ThreadPoolExecutor(max_workers=1)
    target = lean_and_pins.run_lean_audit()
    return {"new_theorems": len(names), "new_kills": sum(outcomes.values()),
            "audit_mutations": outcomes, "axioms": 0, "imports": 0, "warnings": 0,
            "toolchain": version, "source_sha256": source_sha,
            "target_theorems": target["public_theorems"], "target_kills": target["mutations_killed"]}


def pin_receipts():
    pinned = json.loads((TARGET/"results/gigalean_pins.json").read_text())
    rows=[]
    for reference in pinned["pins"]:
        params = {"repo": reference["repo"], "path":reference["path"]}
        endpoint = "https://api.gigalean.org/api/v1/decls?" + urlencode(params)
        try:
            raw = subprocess.check_output(["curl", "--silent", "--show-error", "--max-time", "25",
                                           "--retry", "1", "--request", "GET",
                                           "--write-out", "\n%{http_code}", endpoint],
                                          stderr=subprocess.DEVNULL, timeout=55)
            body, code = raw.rsplit(b"\n", 1)
            status, data = int(code), json.loads(body)
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            rows.append(dict(params,error=type(error).__name__))
            continue
        declarations = [{key: record.get(key) for key in ("name","kind","signature")}
                        for record in data.get("declarations",[])]
        encoded = (json.dumps(declarations,indent=2,sort_keys=True,ensure_ascii=True)+"\n").encode()
        digest = sha256(encoded).hexdigest()
        row = dict(params, count=len(declarations), digest=digest, status=status,
                   sorry_count=data.get("sorry_count"), axiom_count=data.get("axiom_count"),
                   revision_url=data.get("url",""), revision=data.get("head_sha",""))
        row["exact_match"] = (status==200 and row["count"]==reference["declaration_count"]
                              and digest==reference["declarations_sha256"]
                              and row["sorry_count"]==0 and row["axiom_count"]==0)
        rows.append(row)
    return {"attempts":len(rows), "matches":sum(row.get("exact_match",False) for row in rows),
            "live_declarations":sum(row.get("count",0) for row in rows),
            "vbm_writes":0,"rows":rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--live-pins",action="store_true")
    args = parser.parse_args()
    print(json.dumps(pin_receipts() if args.live_pins else audit_proofs(),indent=2,sort_keys=True))
