"""Compile the W49-XCOSMO Lean certificates (pure Init, Lean 4.36.0) and run their mutants.

For every module in MODULES, lean/<Module>.lean must compile with no error, no
warning and no sorry, every theorem's axioms are recorded with #print axioms, and
every mutant in lean/<Module>.mutations.json ({"label", "old", "new"}, each old
string occurring exactly once) must be rejected: piped to `lean --stdin`, a mutant
counts as killed when the exit code is nonzero and "error" appears in the output.

Usage:
  python3 -I -B verify_lean.py          # write results/lean_status.json
  python3 -I -B verify_lean.py --check  # recompute and compare byte-exactly

The binary is taken from $W49_LEAN, else ~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean,
else ~/.elan/bin/lean, else `lean` on PATH.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "lean_status.json"
MODULES = ("CorridorBeta", "PQSelection", "SupertraceAudit")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def find_lean() -> str:
    env = os.environ.get("W49_LEAN")
    if env and os.path.exists(env):
        return env
    home = os.path.expanduser("~")
    for cand in (
        os.path.join(home, ".elan", "toolchains", "leanprover--lean4---v4.36.0", "bin", "lean"),
        os.path.join(home, ".elan", "bin", "lean"),
    ):
        if os.path.exists(cand):
            return cand
    found = shutil.which("lean")
    if not found:
        raise SystemExit("lean binary not found")
    return found


def run_lean(binary: str, source: str) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run([binary, "-j1", "--stdin"], input=source, capture_output=True, text=True,
                          env=env, timeout=900)


def strip_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    return re.sub(r"--[^\n]*", "", src)


def theorem_names(src: str) -> list[str]:
    return re.findall(r"^\s*theorem\s+([A-Za-z0-9_'.]+)", strip_comments(src), flags=re.M)


def namespace_of(src: str) -> str | None:
    m = re.search(r"^namespace\s+([A-Za-z0-9_.]+)", strip_comments(src), flags=re.M)
    return m.group(1) if m else None


def check_module(binary: str, name: str) -> dict:
    lean_path = HERE / "lean" / f"{name}.lean"
    mut_path = HERE / "lean" / f"{name}.mutations.json"
    rec: dict = {"module": name, "present": lean_path.exists() and mut_path.exists()}
    if not rec["present"]:
        return rec
    src = lean_path.read_text(encoding="utf-8")
    rec["sha256"] = hashlib.sha256(src.encode("utf-8")).hexdigest()
    names = theorem_names(src)
    rec["theorems"] = len(names)
    rec["theorem_names"] = names
    rec["sorry_count"] = len(re.findall(r"\bsorry\b", strip_comments(src)))
    rec["imports"] = re.findall(r"^\s*import\s+(\S+)", src, flags=re.M)
    base = run_lean(binary, src)
    out = (base.stdout + base.stderr).strip()
    rec["compiles"] = base.returncode == 0 and "error" not in out
    rec["warnings"] = len(re.findall(r"warning", out))
    ns = namespace_of(src)
    probe = src + "\n" + "\n".join(f"#print axioms {(ns + '.') if ns else ''}{n}" for n in names) + "\n"
    ax = run_lean(binary, probe)
    ax_out = ax.stdout + ax.stderr
    used = sorted(set(re.findall(r"\b(propext|Classical\.choice|Quot\.sound|sorryAx|[A-Za-z_.]+\.axiom)\b", ax_out)))
    rec["axioms_used"] = used
    rec["axioms_ok"] = ax.returncode == 0 and set(used) <= ALLOWED_AXIOMS
    muts = json.loads(mut_path.read_text(encoding="utf-8"))
    results = []
    for m in muts:
        old, new = m["old"], m["new"]
        count = src.count(old)
        if count != 1:
            results.append({"label": m["label"], "applied": False, "occurrences": count, "killed": False})
            continue
        res = run_lean(binary, src.replace(old, new))
        text = res.stdout + res.stderr
        results.append({"label": m["label"], "applied": True, "occurrences": 1,
                        "killed": bool(res.returncode != 0 and "error" in text)})
    rec["mutants"] = results
    rec["mutants_total"] = len(results)
    rec["mutants_killed"] = sum(1 for r_ in results if r_["killed"])
    rec["ok"] = bool(
        rec["compiles"] and rec["warnings"] == 0 and rec["sorry_count"] == 0 and not rec["imports"]
        and rec["axioms_ok"] and rec["mutants_total"] >= rec["theorems"] and rec["mutants_killed"] == rec["mutants_total"]
    )
    return rec


def build() -> dict:
    binary = find_lean()
    ver = subprocess.run([binary, "--version"], capture_output=True, text=True, env={**os.environ, "ELAN_OFFLINE": "1"})
    mods = [check_module(binary, m) for m in MODULES]
    return {
        "lean_version": (re.search(r"version (\d+\.\d+\.\d+)", ver.stdout) or re.search(r"(.*)", ver.stdout)).group(1),
        "modules": mods,
        "theorems_total": sum(m.get("theorems", 0) for m in mods),
        "mutants_total": sum(m.get("mutants_total", 0) for m in mods),
        "mutants_killed": sum(m.get("mutants_killed", 0) for m in mods),
        "sorry_total": sum(m.get("sorry_count", 0) for m in mods),
        "all_present": all(m["present"] for m in mods),
        "all_ok": all(m.get("ok", False) for m in mods),
    }


def dumps(obj) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    text = dumps(build())
    if a.check:
        old = OUT.read_text(encoding="utf-8") if OUT.exists() else ""
        if old != text:
            print("lean_status.json differs from a fresh build")
            return 1
        print("lean_status.json reproduces")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(text, encoding="utf-8")
    d = json.loads(text)
    print(json.dumps({k: d[k] for k in ("theorems_total", "mutants_total", "mutants_killed", "sorry_total", "all_present", "all_ok")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
