"""Replay the pure-Init proof and three independent live falsifications."""
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from real_benchmarks import write_json

ROOT = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = (
    ("counts", "= (3, 5) := by decide", "= (3, 6) := by decide"),
    ("symmetry4", "= [1, 1, 2, 2, 24] := by decide", "= [1, 1, 2, 2, 23] := by decide"),
    ("sum4", "(21559315153, 280985600000)", "(21559315154, 280985600000)"),
)


def run():
    env = dict(os.environ, ELAN_OFFLINE="1")
    version = subprocess.check_output([LEAN, "--version"], text=True, env=env).strip()
    assert "version 4.36.0" in version
    source = ROOT/"Bookkeeping.lean"
    clean = subprocess.run([LEAN, source], text=True, capture_output=True, env=env, check=True)
    out = clean.stdout + clean.stderr
    axioms = sorted({axiom.strip() for line in re.findall(r"depends on axioms: \[(.*?)\]", out)
                     for axiom in line.split(",") if axiom.strip()})
    proofs = re.findall(r"^theorem (\w+)", source.read_text(), flags=re.M)
    assert set(axioms) <= ALLOWED and out.count("'PolarizedIKKT.") == len(proofs)
    assert "warning:" not in out and not re.search(r"\bsorry\b|\bnative_decide\b", source.read_text())
    mutations = []
    with TemporaryDirectory(prefix="wave17d-lean-") as tmp:
        path = Path(tmp)/"Bookkeeping.lean"
        for theorem, old, new in MUTATIONS:
            original = source.read_text()
            assert original.count(old) == 1
            line = original[:original.index(":= by decide", original.index(f"theorem {theorem} "))].count("\n")+1
            path.write_text(original.replace(old, new))
            result = subprocess.run([LEAN, path.name], cwd=tmp, text=True, capture_output=True, env=env)
            log = result.stdout + result.stderr
            assert result.returncode != 0 and "false" in log.lower(), log
            assert re.search(rf"Bookkeeping.lean:{line}:\d+: error:", log), log
            mutations.append(dict(theorem=theorem, replaced=old, replacement=new,
                                  compiler_exit=result.returncode, compiler_output=log))
    return dict(version=version, theorems=proofs, warnings=0, sorry=0, axioms=axioms,
                compiler_output=out, mutations=mutations)


if __name__ == "__main__":
    write_json(ROOT/"lean_results.json", run())
