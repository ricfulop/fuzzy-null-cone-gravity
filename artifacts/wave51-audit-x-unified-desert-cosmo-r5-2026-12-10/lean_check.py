"""Compile the pure-Init arithmetic checks and reject one semantic mutation per theorem."""
import re
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from probe_a import HERE, RESULTS, run, write

MUTATIONS = {
    "extendedCoordinates": ("366", "365"),
    "thresholdStripes": ("5 *", "4 *"),
    "reportedRows": ("495", "494"),
    "signedQuarkDegrees": ("-48", "-24"),
    "scalarAllPlusNormalization": ("40320", "40321"),
    "portalShiftBudget": ("297 <", "297 >"),
    "charmCharge": ("= -10", "= -9"),
    "spurionRestoresCharge": ("+ 10", "+ 9"),
    "portalHasMixedCharge": ("= 10", "= 0"),
    "stateCount": ("= 69", "= 68"),
    "centralGrid": ("= 125", "= 126"),
    "extendedGrid": ("= 343", "= 342"),
    "degenerateGrid": ("= 27", "= 26"),
    "scalarChirality": ("/ 3200", "/ 9600"),
    "quadraticChirality": ("6 *", "7 *"),
    "vacuumContactMoment": ("18 *", "15 *"),
    "crossedContactMoment": ("= 30", "= 24"),
    "asymmetryCeilingDisjoint": ("611 ≤", "512 ≤"),
    "sChannelPhaseWithinUnit": ("765 <", "765 >"),
    "doubleCountedPhaseAboveUnit": ("1193 >", "1193 <"),
    "normalizedCrossingsWithinUnit": ("647 <", "647 >"),
    "neffUnderGate": ("< 170", "> 170"),
}


def check():
    elan = shutil.which("elan") or str(Path.home()/".elan/bin/elan")
    lean = [elan, "run", "leanprover/lean4:v4.36.0", "lean"]
    source = HERE/"lean/Audit.lean"
    lines = source.read_text().splitlines()
    compiled = run([*lean, "-j1", str(source)], HERE)
    version = run([*lean, "--version"], HERE).stdout.strip()
    names = [line.split()[1] for line in lines if line.startswith("theorem ")]
    axiom_lines = [line for line in compiled.stdout.splitlines() if line.startswith("'")]
    allowed = {"Classical.choice", "Quot.sound", "propext"}
    axioms = {item.strip() for line in axiom_lines for block in re.findall(r"\[([^\]]*)\]", line)
              for item in block.split(",") if item.strip()}
    if (len(axiom_lines) != len(names) or not axioms <= allowed or set(names) != set(MUTATIONS)
            or any(re.search(r"\b(sorry|admit)\b|^import ", line) for line in lines)
            or "warning:" in compiled.stdout or "4.36.0" not in version):
        raise ValueError("Lean custody check failed")
    killed = []
    with TemporaryDirectory(prefix="w51-r5-lean-") as directory:
        root = Path(directory)
        mutant = root/"Mutant.lean"
        for name, (old, new) in MUTATIONS.items():
            altered = [
                line.replace(old, new, 1) if line.startswith(f"theorem {name} ") else line
                for line in lines
            ]
            assert altered != lines
            mutant.write_text("\n".join(altered)+"\n")
            proc = run([*lean, "-j1", mutant.name], root, False)
            if proc.returncode != 0 and "error:" in proc.stdout and "Mutant.lean:" in proc.stdout:
                killed.append(name)
    if len(killed) != len(names):
        raise ValueError(f"Lean mutations survived: {set(names)-set(killed)}")
    return {"version": "4.36.0", "theorems": len(names), "mutations_killed": killed,
            "imports": 0, "sorry": 0, "warnings": 0, "axioms": sorted(axioms)}


if __name__ == "__main__":
    write(RESULTS/"lean.json", check())
