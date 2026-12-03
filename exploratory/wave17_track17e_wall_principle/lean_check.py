"""Check the finite bookkeeping and compile one fault at a time."""

from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from bank import HERE, dump

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
MUTATIONS = [
    ("lattice_spacing", "1 / 8192", "1 / 8191", "lattice_parameters"),
    ("drude_weight", "67108864 / 67108889", "67108864 / 67108890", "first_drude_weights"),
    ("negative_line_factor", "(q⁻¹ : Rat) * ((q * p) * w)", "q * ((q * p) * w)", "kms_negative_line"),
    ("winding_sign", "if sign > 0 then 1 else 0", "if sign < 0 then 1 else 0", "surrogate_counts"),
]


def check():
    source = HERE / "FiniteWall.lean"
    content = source.read_text()
    results = subprocess.run([LEAN, source], capture_output=True, text=True, check=True)
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    assert "version 4.36.0" in version and not results.stderr
    assert "warning:" not in results.stdout and "sorryAx" not in results.stdout
    assert not re.search(r"\b(sorry|native_decide)\b", content)
    axioms = {a.strip() for line in results.stdout.splitlines()
              for group in re.findall(r"\[([^\]]+)\]", line) for a in group.split(",")}
    assert axioms <= {"propext", "Classical.choice", "Quot.sound"}
    with TemporaryDirectory(dir=HERE) as temporary:
        altered = Path(temporary) / source.name
        mutations = {}
        for name, old, new, theorem in MUTATIONS:
            assert content.count(old) == 1
            altered.write_text(content.replace(old, new))
            counterfactual = subprocess.run([LEAN, altered], capture_output=True, text=True)
            assert counterfactual.returncode == 1 and "error:" in counterfactual.stdout
            mutations[name] = {"rejected": True, "target_theorem": theorem}
    theorem_count = len(re.findall(r"^'[^']+' (?:depends on|does not depend on)", results.stdout, re.MULTILINE))
    return {"version": version, "theorems": theorem_count, "warnings": 0,
            "sorry": 0, "axioms": sorted(axioms), "mutations": mutations}


if __name__ == "__main__":
    dump(HERE / "lean_results.json", check())
