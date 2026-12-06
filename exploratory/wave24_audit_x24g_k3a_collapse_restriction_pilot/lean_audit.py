"""Compile Audit.lean (pure Init) and check that concrete input mutations break it.

Usage: python -I lean_audit.py LEDGER
Each compilation is one light-load job (jobguard). Writes outputs/lean_status.json.
Mutations are piped to `lean --stdin`, so no temporary files are written.
"""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from jobguard import ENV, job, limit_cpu, wait_for_light_load  # noqa: E402

LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PERMITTED = {"propext", "Classical.choice", "Quot.sound"}
# (label, exact text in Audit.lean, replacement); every replacement must fail to compile
MUTATIONS = (
    ("strict stencil needs r >= 2", "(hr : 2 ≤ r) : d + 2 ≤ h", "(hr : 1 ≤ r) : d + 2 ≤ h"),
    ("budget D1 60 -> 61", "2 + 113 + 5 = 2 * 60", "2 + 113 + 5 = 2 * 61"),
    ("first audit minor determinant", "MINOR_MUTATION_TARGET", None),
    ("Lefschetz main N_O3", "LEFSCHETZ_MUTATION_TARGET", None),
)


def mutation_list(text):
    out = []
    for label, before, after in MUTATIONS:
        if before == "MINOR_MUTATION_TARGET":
            line = next(x for x in text.splitlines() if x.startswith("theorem audit_minor_1 "))
            stmt = line.split(" := ", 1)[0]
            head, value = stmt.rsplit(" = ", 1)
            before, after = line, f"{head} = {int(value) + 1} := by decide"
        elif before == "LEFSCHETZ_MUTATION_TARGET":
            line = next(x for x in text.splitlines() if x.startswith("theorem lefschetz_main "))
            before, after = line, line.replace(" + ", " + 1 + ", 1)
        out.append((label, before, after))
    return out


def main(ledger):
    path = HERE / "Audit.lean"
    text = path.read_text()
    proc, cpu, load = job(ledger, "lean:Audit.lean", [str(LEAN), str(path)], HERE)
    lines = proc.stdout.strip().splitlines()
    axioms = [x for x in lines if "axioms" in x]
    bad = [x for x in lines if x not in axioms]
    used = set()
    for line in axioms:
        if "depends on axioms:" in line:
            used |= set(line.split("[", 1)[1].split("]", 1)[0].split(", "))
    status = {"lean": subprocess.check_output([str(LEAN), "--version"], text=True).strip(),
              "file": "Audit.lean", "sha256": hashlib.sha256(text.encode()).hexdigest(),
              "exit": proc.returncode, "cpu_s": cpu,
              "theorems": text.count("\ntheorem "), "axiom_reports": len(axioms),
              "print_axioms_lines": text.count("#print axioms "),
              "axioms_used": sorted(used), "axioms_permitted": used <= PERMITTED,
              "warnings": sum("warning" in x for x in lines) + ("warning" in proc.stderr),
              "other_output": bad + ([proc.stderr] if proc.stderr else []),
              "sorry": text.count("sorry"), "native_decide": text.count("native_decide"),
              "imports": [x for x in text.splitlines() if x.startswith("import")]}
    results = []
    for label, before, after in mutation_list(text):
        if text.count(before) != 1:
            raise ValueError(f"mutation anchor not unique: {label}")
        mutant = text.replace(before, after, 1)
        wait_for_light_load()
        res = subprocess.run([str(LEAN), "--stdin"], input=mutant, capture_output=True, text=True,
                             env={**os.environ, **ENV}, preexec_fn=limit_cpu)
        results.append({"mutation": label, "rejected": res.returncode != 0 and "error" in res.stdout + res.stderr})
    status["mutations"] = results
    status["mutations_rejected"] = sum(r["rejected"] for r in results)
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "lean_status.json").write_text(json.dumps(status, indent=1, allow_nan=False) + "\n")
    print(json.dumps(status, indent=1))
    ok = (proc.returncode == 0 and not bad and status["axioms_permitted"] and status["warnings"] == 0
          and status["mutations_rejected"] == len(results))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
