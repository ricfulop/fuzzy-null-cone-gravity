"""Compile AuditCertificates.lean (Lean 4.36.0, pure Init) and replay live mutations through
`lean --stdin`, so no temporary files are written into the folder."""
import json
import os
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
SOURCE = ROOT / "AuditCertificates.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = [
    ("wedge_module_element", "def wedgeModule : List Ch := [(0,1), (0,2), (1,2), (2,1)]",
     "def wedgeModule : List Ch := [(0,1), (0,2), (1,1), (2,1)]"),
    ("i6_length_five", "def lenW2 : Int := 6", "def lenW2 : Int := 5"),
    ("sneutrino_even_charge", "def fN : Ch := (0, 3)", "def fN : Ch := (0, 6)"),
    ("fivebrane_off_hidden_wall", "def lamFI : Rat := 62 / 125", "def lamFI : Rat := 61 / 125"),
    ("published_pushdown_split", "List.replicate 3 0 ++ List.replicate 3 1",
     "List.replicate 3 0 ++ List.replicate 3 0"),
    ("printed_spinor_Q_consistent", "def printed16 : List Ch := [(1,2), (2,2),",
     "def printed16 : List Ch := [(2,2), (2,2),"),
]


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def compile_text(text):
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([str(LEAN), "--stdin"], input=text, cwd=ROOT, env=env, capture_output=True,
                          text=True, check=False)


def verify():
    with open(SOURCE, encoding="utf-8") as fh:
        source = fh.read()
    code = strip_comments(source)
    assert not re.search(r"\b(sorry|native_decide|admit)\b", code)
    assert not re.search(r"^\s*import\b", code, flags=re.M), "pure Init: no imports"
    base = compile_text(source)
    out = base.stdout + base.stderr
    assert base.returncode == 0, out
    assert "warning" not in out and "error" not in out, out
    version = subprocess.run([str(LEAN), "--version"], capture_output=True, text=True, check=True).stdout.strip()
    assert "4.36.0" in version
    theorems = re.findall(r"^theorem\s+(\w+)", code, flags=re.M)
    printed = re.findall(r"^#print axioms\s+(\w+)", code, flags=re.M)
    assert sorted(theorems) == sorted(printed)
    groups = re.findall(r"'(\w+)' depends on axioms: \[([^\]]*)\]", out)
    none = re.findall(r"'(\w+)' does not depend on any axioms", out)
    axioms = set()
    for _, group in groups:
        axioms.update(a.strip() for a in group.split(",") if a.strip())
    assert axioms <= ALLOWED, axioms
    assert len(groups) + len(none) == len(theorems)
    records = []
    for name, old, new in MUTATIONS:
        assert source.count(old) == 1, name
        run = compile_text(source.replace(old, new))
        live = run.returncode != 0 and "error" in run.stdout + run.stderr
        records.append({"mutation": name, "breaks_compilation": live})
    return {"lean_version": "4.36.0", "theorems": len(theorems), "warnings": 0, "sorry": 0,
            "axioms": sorted(axioms), "mutations": records,
            "live_mutations": sum(r["breaks_compilation"] for r in records)}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=1, allow_nan=False))
