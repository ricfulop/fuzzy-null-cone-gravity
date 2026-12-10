"""Check proofs and mutations in Lean independently of the target runner."""
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
TARGET = ROOT.parents[1] / "exploratory/wave53_hardening_schema_v5_r2"
DECL = re.compile(r"^theorem (\w+) : (.+) = true := by decide$", re.M)


def compiler():
    lean = shutil.which("lean") or str(Path.home() / ".elan/bin/lean")
    version = subprocess.check_output([lean, "--version"], text=True)
    if not version.startswith("Lean (version 4.36.0,"):
        raise ValueError("Lean 4.36.0 is required")
    return lean


def compile_text(text):
    with TemporaryDirectory(prefix="w53-lean-") as temp:
        src = Path(temp) / "Probe.lean"
        src.write_text(text, encoding="utf-8")
        proc = subprocess.run(
            [compiler(), "-j1", "-DwarningAsError=true", src.name],
            cwd=temp, capture_output=True, text=True, timeout=90,
        )
    return proc.returncode, proc.stdout + proc.stderr


def trial_text(text, name, replacement):
    lines = text.splitlines()
    for index, line in enumerate(lines):
        match = DECL.fullmatch(line)
        if match and match[1] == name:
            lines[index] = f"theorem {name} : {replacement} = true := by decide"
            return "\n".join(lines) + "\n", index + 1
    raise ValueError(f"theorem missing: {name}")


def semantic_trial(text, name, replacement):
    trial, line = trial_text(text, name, replacement)
    code, log = compile_text(trial)
    errors = re.findall(r"^Probe\.lean:(\d+):\d+: error: ([^\n]*)", log, re.M)
    semantic = (
        code != 0 and len(errors) == 1 and int(errors[0][0]) == line
        and "decide" in errors[0][1] and "false" in log and "warning:" not in log
    )
    return {"status": code, "killed": semantic, "first_error": errors[0][1] if errors else ""}


def audit(path, mutations):
    raw = path.read_bytes()
    text = raw.decode()
    declared = dict(DECL.findall(text))
    if set(declared) != set(mutations):
        raise ValueError("source and mutation names differ")
    if re.search(r"(?m)^\s*(?:import|axiom)\b|\b(?:sorry|admit)\b", text):
        raise ValueError("unexpected dependency or unfinished proof")
    # Print each theorem's dependencies exactly once inside its namespace.
    program = re.sub(r"^#print axioms .*\n", "", text, flags=re.M)
    close = program.rfind("\nend ")
    if close < 0:
        raise ValueError("expected a named namespace")
    program = program[:close] + "\n" + "\n".join(
        f"#print axioms {name}" for name in declared
    ) + program[close:]
    code, log = compile_text(program)
    if code or "warning:" in log:
        raise ValueError(log)
    zero = re.findall(r"^'[^']+' does not depend on any axioms$", log, re.M)
    if len(zero) != len(declared) or len(zero) != len(log.splitlines()):
        raise ValueError("unexpected kernel axiom report")
    rows = {}
    for name, expression in mutations.items():
        rows[name] = semantic_trial(text, name, expression)
    return {
        "version": "4.36.0", "source_sha256": sha256(raw).hexdigest(), "theorems": len(declared),
        "mutations_killed": sum(item["killed"] for item in rows.values()),
        "explicit_imports": 0, "sorry": 0, "warnings": 0, "axioms": [], "rows": rows,
    }


def run():
    archived = json.loads((TARGET / "results/lean_audit.json").read_bytes())
    source = TARGET / "lean/Wave53SchemaV5R2.lean"
    originals = dict(DECL.findall(source.read_text(encoding="utf-8")))
    if any(row["original"] != originals.get(name) for name, row in archived["mutations"].items()):
        raise ValueError("target original statements do not bind")
    upstream = audit(source, {k: v["mutation"] for k, v in archived["mutations"].items()})
    if upstream["source_sha256"] != archived["source_sha256"]:
        raise ValueError("upstream source digest mismatch")
    new = audit(ROOT / "lean/IndependentSchemaAudit.lean",
                json.loads((ROOT / "lean/mutations.json").read_bytes()))
    return {"upstream": upstream, "independent": new}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
