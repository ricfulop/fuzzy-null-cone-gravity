"""Build integer and rational certificates for scoped rollup invariants."""

from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean/Wave55Master.lean"
AUDIT = HERE / "results/lean_audit.json"

# Each row states a dimensionless integer equality or a directed comparison.
# Fixed point encodings are documented in the proof file; the physics inputs
# and rounding are checked independently by rollup.py.
ROWS = (
    ("regressionCount", "36 + 18 + 10 + 5 + 1 + 38 = 108", "36 + 18 + 10 + 5 + 1 + 37 = 108"),
    ("rotatedPagePairs", "4 * 128 = 512", "4 * 127 = 512"),
    ("dressedReggeGrid", "48 * 4 = 192", "48 * 3 = 192"),
    ("dressedReggeMargin", "1999090205 < 2000000000", "2000000005 < 2000000000"),
    ("entanglementSpreadBound", "74163 < 74200", "74201 < 74200"),
    ("wardBound", "0 < 1", "1 < 1"),
    ("gauntQuarticSplit", "69 + 36 = 105", "69 + 35 = 105"),
    ("gauntUnprojectedNorm", "3 * 1225 = 105 * 35", "3 * 1225 = 106 * 35"),
    ("quarticHalfProductFitsBand", "2 * 1 ≤ 2", "2 * 2 ≤ 2"),
    ("sexticHalfProductExceedsBand", "3 * 1 > 2", "3 * 0 > 2"),
    ("runningScaleSign", "(1 : Int) * (-2) < 0", "(1 : Int) * 2 < 0"),
    ("cavityInverseSquare", "8 ^ 2 * 4 = 4 ^ 2 * 16", "8 ^ 2 * 4 = 4 ^ 2 * 15"),
    ("auditAnchorGrid", "2 * 4 = 8", "2 * 3 = 8"),
    ("anchorResolutionBound", "167936 < 168000", "168001 < 168000"),
    ("diskUpperMargin", "18262 < 20000", "20001 < 20000"),
    ("diskLowerMargin", "0 < 11567", "0 < 0"),
    ("insideVsTopShell", "1400408 < 164949530126774000000", "164949530126774000001 < 164949530126774000000"),
    ("slabDimension", "48 * 10 = 480", "48 * 9 = 480"),
    ("rescaleGroundState", "(43 : Int) * (-2016) = (-129) * 672", "(43 : Int) * (-2016) = (-128) * 672"),
    ("rescaleHalfLevel", "(43 : Int) * (-294912) * 7 = (-132096) * 672", "(43 : Int) * (-294912) * 7 = (-132095) * 672"),
    ("rescaleHalfNonintegral", "132096 % 7 ≠ 0", "132097 % 7 ≠ 0"),
    ("barrowSign", "(-12831 : Int) < 0", "(12831 : Int) < 0"),
    ("properTimeOrdering", "3398 < 6135", "6135 < 3398"),
    ("desyThreshold", "618 < 2019", "2019 < 618"),
)


def render(mutate=False):
    lines = [
        "/- Integer checks for the Wave 55 pinned rollup.",
        "   Regge maximum uses 1e-9 units, Page spread 1e-18, anchor drift 1e-19.",
        "   Disk secants use 1e-4, Barrow w_a 1e-6, and cancellation dex 1e-2.",
        "   Ground arithmetic witnesses only. The physical claims have separate source pins. -/",
        "namespace Wave55Master",
    ]
    lean_lines = {}
    for name, proposition, mutation in ROWS:
        lean_lines[len(lines) + 1] = name
        lines.append(f"theorem {name} : {mutation if mutate else proposition} := by decide")
    if not mutate:
        lines.extend(f"#print axioms {name}" for name, _, _ in ROWS)
    lines.extend(("end Wave55Master", ""))
    return "\n".join(lines), lean_lines


def compile_certificate():
    lean = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    tool = [lean, "+leanprover/lean4:v4.36.0"]
    version = subprocess.check_output([*tool, "--version"], text=True).strip()
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError(f"unexpected Lean toolchain: {version}")
    clean, _ = render()
    mutated, expected_positions = render(mutate=True)
    if SOURCE.read_text() != clean:
        raise ValueError("Lean source does not match witness specification")
    if re.search(r"\b(import|axiom|sorry|admit|native_decide)\b", clean):
        raise ValueError("certificate contains a forbidden Lean construct")

    with TemporaryDirectory(prefix="wave55-lean-") as tmp:
        root = Path(tmp)
        outcomes = []
        for name, payload in (("Proof.lean", clean), ("Mutation.lean", mutated)):
            (root / name).write_text(payload)
            process = subprocess.run([*tool, "-j1", "-DwarningAsError=true", name], cwd=root,
                                     capture_output=True, text=True, timeout=90,
                                     env=os.environ.copy())
            outcomes.append((process.returncode, process.stdout + process.stderr))
    (clean_code, clean_output), (mut_code, mut_output) = outcomes
    expected = {f"'Wave55Master.{name}' does not depend on any axioms" for name, _, _ in ROWS}
    if clean_code or set(clean_output.splitlines()) != expected or len(clean_output.splitlines()) != len(expected):
        raise ValueError(clean_output)
    blocks = [block.strip() for block in re.split(r"(?=^Mutation\.lean:\d+:\d+: )", mut_output, flags=re.M)
              if block.strip()]
    killed = []
    for block in blocks:
        match = re.match(r"Mutation\.lean:(\d+):\d+: error: Tactic `decide` proved that the proposition", block)
        if not match or not block.endswith("is false"):
            raise ValueError(block)
        killed.append(int(match.group(1)))
    if not mut_code or sorted(killed) != sorted(expected_positions):
        raise ValueError("mutation attribution does not match the clean theorem set")
    return {
        "version": "4.36.0", "compiler_options": ["-j1", "-DwarningAsError=true"],
        "theorems": len(expected), "mutations_killed": len(killed), "imports": 0, "sorry": 0,
        "warnings": 0, "axioms": [], "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "verified_names": [expected_positions[i] for i in sorted(killed)],
    }


def main():
    check = sys.argv[1:] == ["--check"]
    if not check:
        SOURCE.parent.mkdir(exist_ok=True)
        SOURCE.write_text(render()[0])
    audit = compile_certificate()
    if check:
        if audit != json.loads(AUDIT.read_bytes()):
            raise ValueError("Lean audit evidence drift")
    else:
        AUDIT.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    print(f"Lean {audit['version']}: {audit['theorems']} theorems, {audit['mutations_killed']} semantic kills")


if __name__ == "__main__":
    main()
