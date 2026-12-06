"""Run the exact Lean version and reject independent source mutations."""
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLCHAIN = "leanprover/lean4:v4.36.0"

MUTATIONS = {
    "reverse_lower_mode": ("d - a < 0 ↔ d < a", "d - a < 0 ↔ a < d"),
    "reverse_both_modes": ("↔ a ≤ d", "↔ d ≤ a"),
    "change_zero_cubic": ("0 ≤ d - 0", "0 ≤ d - 1"),
    "remove_cutoff_dominance": ("ha : a ≤ 1", "ha : a ≤ 8"),
    "suppress_advance": ("d - 400 < 0", "d - 400 > 0"),
    "flip_log_bound": ("< 3*2*(27+1)", "> 3*2*(27+1)"),
    "flip_residue": ("(-1 : Int) < 0", "(-1 : Int) > 0"),
    "flip_cubic_penalty": ("(3 : Int) < 26000", "(3 : Int) > 26000"),
}


def check(offsets, certificate_path):
    source = (HERE / "Eikonal.lean").read_text()
    if re.findall(r"^import\s+(.+)$", source, re.M) != ["Init"]:
        raise ValueError("only Init may be imported")
    if re.search(r"Classical\.choice|native_decide|\bsorry\b", source):
        raise ValueError("disallowed proof mechanism")

    from fractions import Fraction

    extra = []
    for index, row in enumerate(offsets.values()):
        bound = Fraction(row["strict_lower_offset"])
        # This proves the exact margin lower bound exceeds the maximal unit-g3
        # penalty (<1); rational signs and cross-multiplication stay in integers.
        extra.append(f"theorem witnessOffset{index} : "
                     f"({bound.denominator} : Int) < {bound.numerator} := by decide")
    source += "\n" + "\n".join(extra) + "\n"
    last = extra[-1]
    mutations = {**MUTATIONS, "flip_four_sector_offset": (last, last.replace(" < ", " > "))}

    lean = os.environ.get("LEAN", "lean")
    command = [lean, "+" + TOOLCHAIN]
    version = subprocess.check_output([*command, "--version"], text=True).strip()
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError(f"wrong toolchain: {version}")

    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "Certificate.lean"

        def run(content):
            path.write_text(content)
            return subprocess.run([*command, "--threads=1", str(path)],
                                  capture_output=True, text=True)

        base = run(source)
        if base.returncode:
            raise RuntimeError(base.stdout + base.stderr)
        for name, (original, mutant) in mutations.items():
            if source.count(original) != 1:
                raise ValueError(f"nonunique mutation target: {name}")
            result = run(source.replace(original, mutant))
            if result.returncode == 0 or "error:" not in result.stdout + result.stderr:
                raise RuntimeError(f"mutation was not rejected by Lean: {name}")

    certificate_path.write_text(source, encoding="utf-8")
    return {"version": "4.36.0", "imports": ["Init"], "offset_lemmas": extra,
            "mutations_rejected": list(mutations)}
