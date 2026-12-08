"""Compile the pure-Init audit and reject independent active mutations."""

import os
import re
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


MUTATIONS = {
    "su2_root_moment": ("2 * 2^4\n", "3 * 2^4\n", "su2Trace"),
    "su3_root_moment": ("2 * 2^4 + 4", "2 * 2^4 + 5", "su3Trace"),
    "so8_primitive": ("n-8", "n-7", "so8Trace"),
    "generation_count": ("3*4*(2*1 -", "2*4*(2*1 -", "oddColor"),
    "up_hypercharge": ("3*(-4)^4", "3*(-3)^4", "hyperchargeQuartic"),
    "mixed_color_quadratic": ("3*6*(2*1^2", "3*6*(1^2", "mixedColor"),
    "weak_hypercharge": ("3*1^2 + (-3)^2", "3*1^2 + (-2)^2", "mixedWeak"),
    "mixed_gravity_sign": (":= -(3*(6*1^2", ":= (3*(6*1^2", "mixedGravity"),
    "kinetic_off_diagonal": ("det2 0 1 1 0 =", "det2 0 1 0 0 =", "quarticKineticDet"),
    "quartic_massless_determinant": ("= (0, 0, -1)", "= (0, 0, 1)", "masslessDipoleDet"),
}


def verify(source):
    exe = os.environ.get("W31_LEAN") or shutil.which("lean") or Path.home()/".elan/bin/lean"
    version = subprocess.check_output([exe, "--version"], text=True).split(",")[0]
    original = source.read_text()
    assert re.findall(r"^import (.*)$", original, re.M) == ["Init"]
    assert not re.search(r"\b(sorry|admit|native_decide|axiom)\b", original)
    good = subprocess.run([exe, "-j", "1", str(source)], capture_output=True, text=True, check=False)
    if good.returncode or good.stdout or good.stderr:
        raise RuntimeError(good.stdout + good.stderr)
    rejected = {}
    with TemporaryDirectory(prefix="w31b2-lean-") as tmp:
        mutation = Path(tmp)/"Mutation.lean"
        for name, (old, new, theorem) in MUTATIONS.items():
            assert original.count(old) == 1
            mutated = original.replace(old, new)
            mutation.write_text(mutated)
            theorem_line = next(i for i, line in enumerate(mutated.splitlines(), 1)
                                if line.startswith(f"theorem {theorem} "))
            bad = subprocess.run([exe, "-j", "1", str(mutation)], capture_output=True, text=True, check=False)
            errors = [int(line) for line in re.findall(r"Mutation\.lean:(\d+):\d+: error:", bad.stdout)]
            assert bad.returncode and errors and all(theorem_line <= k <= theorem_line+3 for k in errors), (
                name, bad.stdout, bad.stderr
            )
            rejected[name] = theorem
    return {"version": version, "theorems_checked": len(re.findall(r"^theorem ", original, re.M)),
            "all_live_mutations_rejected": True, "mutations": rejected, "imports": ["Init"]}


if __name__ == "__main__":
    import json
    print(json.dumps(verify(Path(__file__).with_name("ExactAudit.lean")), indent=2, allow_nan=False))
