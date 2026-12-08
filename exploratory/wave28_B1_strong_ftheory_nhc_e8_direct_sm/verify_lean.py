"""Check a pure-Init Lean certificate and rejected live arithmetic mutations."""

import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


LEAN = os.environ.get("LEAN", "lean")
SOURCE = Path(__file__).with_name("Certificate.lean")
MUTATIONS = {
    "volumeSix": ("= 12 *", "= 13 *"),
    "volumeTwelve": ("= 60 :=", "= 0 :="),
    "volumeEighteen": ("= 22 *", "= 23 *"),
    "volumeTwentyFour": ("= 12 :=", "= 0 :="),
    "throatThreshold": ("69 * 20", "70 * 20"),
    "e8BelowThreshold": ("30 * 20", "70 * 20"),
    "rigidRankCeiling": ("(24 - 6)", "(38 - 6)"),
    "repairedLineDet": ("= -1", "= 0"),
    "repairedLineNoExceptionalDelta": ("= 0", "= 1"),
    "blowupCube": ("= 658", "= 657"),
}


def main():
    version = subprocess.check_output([LEAN, "--version"], text=True)
    if not re.search(r"version 4\.36\.0\b", version):
        raise RuntimeError(version)
    original = SOURCE.read_text()
    if re.findall(r"^import .*$", original, re.MULTILINE) != ["import Init"]:
        raise RuntimeError("Unexpected Lean imports")
    if re.search(r"\b(sorry|admit|native_decide|axiom|unsafe)\b|Classical\.choice", original):
        raise RuntimeError("Forbidden Lean proof construct")
    subprocess.run([LEAN, "-j", "1", str(SOURCE)], check=True)
    with TemporaryDirectory() as directory:
        mutated_file = Path(directory) / SOURCE.name
        for theorem, (old, new) in MUTATIONS.items():
            pattern = rf"^theorem {theorem} .*?$"
            line = re.search(pattern, original, re.MULTILINE).group()
            if line.count(old) != 1:
                raise RuntimeError(f"Ambiguous mutation for {theorem}")
            mutated_file.write_text(original.replace(line, line.replace(old, new)))
            result = subprocess.run([LEAN, "-j", "1", str(mutated_file)],
                                    capture_output=True, text=True, check=False)
            if result.returncode == 0 or "rfl" not in (result.stdout + result.stderr):
                raise RuntimeError(f"Wrong rejection for {theorem}: {result.stdout}{result.stderr}")
    print(f"Lean 4.36.0 verified, {len(MUTATIONS)}/{len(MUTATIONS)} live mutations rejected")


if __name__ == "__main__":
    main()
