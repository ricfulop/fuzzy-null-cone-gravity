"""Rerun 23G's own Lean check inside a scratch extraction of its commit (subprocess only).

  python3 -I -B audit_23g_lean.py <extracted 23G folder>
The folder comes from `git archive 54ba6d4 -- exploratory/wave23_track23g_iib_lvs_control_screen`.
23G's verify_lean.py rewrites its own lean_verification.json; the committed bytes are saved first,
compared after the rerun, and restored.  Writes outputs/audit_23g_lean.json here.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


def main():
    g = Path(sys.argv[1]).resolve()
    rec = g / "lean_verification.json"
    committed = rec.read_bytes()
    env = dict(os.environ, ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    try:
        r = subprocess.run([sys.executable, "-I", "-B", str(g / "verify_lean.py")], cwd=g,
                           capture_output=True, text=True, env=env)
        rerun = rec.read_bytes()
    finally:
        rec.write_bytes(committed)
    src = (g / "Threshold.lean").read_text()
    # independent axiom probe: append #print axioms for every theorem and compile from stdin
    names = re.findall(r"^theorem\s+(\S+)", src, flags=re.M)
    ns = re.findall(r"^namespace\s+(\S+)", src, flags=re.M)
    prefix = (ns[0] + ".") if ns else ""
    probe = src + "\n" + "\n".join(f"#print axioms {prefix}{n}" for n in names) + "\n"
    p = subprocess.run([LEAN, "--stdin"], input=probe, capture_output=True, text=True, env=env)
    out = p.stdout + p.stderr
    axioms = set()
    for m in re.finditer(r"depends on axioms: \[([^\]]*)\]", out):
        axioms |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    data = json.loads(rerun)
    res = {
        "verify_lean_returncode": r.returncode,
        "rerun_record_identical_to_committed": rerun == committed,
        "committed_record_sha256": hashlib.sha256(committed).hexdigest(),
        "theorems": data["theorems"], "warnings": data["warnings"], "sorry": data["sorry"],
        "axioms_recorded": data["axioms"],
        "mutation_returncodes": [m["returncode"] for m in data["mutations"]],
        "auditor_probe": {"theorems_found": len(names), "returncode": p.returncode,
                          "no_axiom_lines": len(re.findall(r"does not depend on any axioms", out)),
                          "axioms": sorted(axioms), "warnings": out.count("warning"),
                          "native_decide": src.count("native_decide"),
                          "sorry": len(re.findall(r"\bsorry\b", src))},
    }
    (HERE / "outputs" / "audit_23g_lean.json").write_text(
        json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()
