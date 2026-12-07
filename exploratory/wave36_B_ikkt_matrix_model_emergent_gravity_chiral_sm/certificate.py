"""Run the pure-Init certificate and require substantive mutation failures."""
import os
import re
import subprocess
from pathlib import Path

TRACK = Path(__file__).resolve().parent
MUTATIONS = {
    "nonzero_trace_norm": ("traceH2 = 0 ∧ traceKstarK = 0", "traceH2 = 1 ∧ traceKstarK = 0"),
    "nonzero_spatial_norm": ("(hs : spatial + time = 0) : spatial = 0",
                             "(hs : spatial + time = 0) : spatial = 1"),
    "mismatched_chiral_ranks": ("(hm : m + rank = grade) : p = m",
                                "(hm : m + rank = grade) : p = m + 1"),
    "uncancelled_gaussian_weight": ("2 * 10 - 16 - 4 = (0 : Nat)", "2 * 10 - 16 - 3 = (0 : Nat)"),
    "missing_weyl_degrees": ("4 + 3 * 48 + 12 * 12", "4 + 3 * 45 + 12 * 12"),
    "remove_mirror": ("(hl : l = 3) : r = 3", "(hl : l = 3) : r = 0"),
    "promote_scoped_gate": ("grade true true true false false false = 1",
                             "grade true true true false false false = 2"),
    "ignore_missing_pins": ("grade false true true false false false = 0",
                            "grade false true true false false false = 1"),
}


def verify(temp):
    executable = os.environ.get("LEAN_BIN", str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"))
    version = subprocess.check_output([executable, "--version"], text=True)
    assert re.search(r"\bversion 4\.36\.0\b", version), version
    source = TRACK / "Certificate.lean"
    original = source.read_text()
    assert not re.search(r"(?m)^\s*import\s|\b(?:sorry|admit|axiom|native_decide)\b|Classical\.choice", original)
    theorems = re.findall(r"(?m)^theorem (\w+)", original)
    assert len(theorems) >= 8
    cmd = [executable, "-j", "1"]
    clean = subprocess.run([*cmd, source.name], cwd=TRACK, capture_output=True, text=True, check=True)
    assert clean.stdout == clean.stderr == ""
    rejected = []
    for name, (old, new) in MUTATIONS.items():
        assert original.count(old) == 1
        mutation_path = temp / "Mutation.lean"
        mutation_path.write_text(original.replace(old, new))
        out = subprocess.run([*cmd, mutation_path.name], cwd=temp, capture_output=True, text=True)
        diagnostics = out.stdout + out.stderr
        assert out.returncode == 1 and diagnostics.count("error:") == 1 and "warning:" not in diagnostics
        assert "omega could not prove the goal" in diagnostics or "proved that the proposition" in diagnostics, diagnostics
        rejected.append(name)
    return {"lean_version": "4.36.0", "theorems": theorems, "theorem_count": len(theorems),
            "warnings": 0, "external_imports": 0, "rejected_mutations": rejected,
            "rejected_mutation_count": len(rejected)}
