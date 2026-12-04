import json
from pathlib import Path
import re
import subprocess

LEAN = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
MUTATIONS = [("= 18 ∧", "= 19 ∧"), ("= 45 ∧", "= 46 ∧"),
             ("= 536/35 := by decide", "= 537/35 := by decide")]
ALLOWED = {"Classical.choice", "Quot.sound", "propext"}


def check(path):
    source = path.read_text()
    out = subprocess.run([LEAN, path], check=True, capture_output=True, text=True)
    assertions = {}
    for name in re.findall(r"^theorem (\w+)", source, re.M):
        match = re.search(rf"'{name}' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", out.stdout)
        assert match, (name, out.stdout)
        values = set(match[1].split(", ")) if match[1] else set()
        assert values <= ALLOWED
        assertions[name] = sorted(values)
    rejections = []
    for a, b in MUTATIONS:
        assert a in source
        mutated = subprocess.run([LEAN, "--stdin"], input=source.replace(a,b,1),
                                 capture_output=True, text=True)
        assert mutated.returncode and "decide" in mutated.stdout
        rejections.append({"old":a, "replacement":b, "rejected":True})
    warnings = (out.stdout+out.stderr).lower().count("warning")
    return {"theorems":len(assertions), "warnings":warnings,
            "sorry":len(re.findall(r"\bsorry\b",source)), "axioms":assertions,
            "mutations":rejections}


if __name__ == "__main__":
    print(json.dumps(check(Path(__file__).with_name("Audit.lean")), indent=2, allow_nan=False))
