"""Run Lean against the live certificate and nine independent false variants."""

import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


PROOF = Path(__file__).parent / "lean/FiniteChecks.lean"
CHANGES = {
    "quarkHypercharge": ("yU + yD = 0", "yU + yD = 1"),
    "leptonHypercharge": ("yE + yN = 0", "yE + yN = 1"),
    "leptonQuarticCharge": ("lE + lN = 0", "lE + lN = 1"),
    "unitWeakLeptonIndex": ("3 * lL = 3", "3 * lL = 0"),
    "weakIndexAllowedByTriality": ("% 3 = 0", "% 3 = 1"),
    "protonOneForbidden": ("% 3 = 1", "% 3 = 0"),
    "protonTwoForbidden": ("% 3 = 2", "% 3 = 0"),
    "wilsonCornerMassSeparation": ("(-13 : Int) ≠ 0", "(0 : Int) ≠ 0"),
    "gaussLinkCancellation": ("b) b = a", "b) a = a"),
}


def verify():
    lean = os.environ.get("W35_LEAN", str(Path.home() / ".elan/bin/lean"))
    command = [lean, "+leanprover/lean4:v4.36.0"]
    version = subprocess.check_output([*command, "--version"], text=True).strip()
    assert "version 4.36.0," in version
    source = PROOF.read_text()
    assert re.findall(r"^import (.*)$", source, flags=re.MULTILINE) == ["Init"]
    assert not re.search(r"\b(?:sorry|admit|native_decide|axiom)\b", source)
    baseline = subprocess.check_output([*command, "-j1", PROOF.name], cwd=PROOF.parent, text=True)
    for name in CHANGES:
        assert f"'{name}' does not depend on any axioms" in baseline
    rejected = []
    with TemporaryDirectory(prefix="w35-lean-") as temporary:
        file = Path(temporary) / "Mutation.lean"
        rows = source.splitlines()
        for name, (old, new) in CHANGES.items():
            index = next(i for i, line in enumerate(rows) if line.startswith(f"theorem {name} "))
            assert old in rows[index]
            modified = rows.copy()
            modified[index] = modified[index].replace(old, new)
            file.write_text("\n".join(modified) + "\n")
            completed = subprocess.run([*command, "-j1", file.name], cwd=temporary,
                                       text=True, capture_output=True)
            assert completed.returncode != 0
            assert re.search(rf"Mutation\.lean:(?:{index+1}|{index+2}):\d+: error:", completed.stdout), completed
            rejected.append(name)
    return {"version": version, "imports": ["Init"], "axiom_free_declarations": list(CHANGES),
            "rejected_live_mutations": rejected,
            "scope": "Finite integer and Boolean statements. Ward matching and spectra are outside the proof."}
