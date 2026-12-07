"""Build the rational algebra certificate and compile each adversarial mutation."""

import hashlib
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


LEAN = Path(__file__).resolve().parent / "lean"
MUTATIONS = {
    "photon_second_halfplane": ("2*c1+c2 > 0) := by", "2*c1+c2 < 0) := by"),
    "discriminant_sign": ("^2 - 3*(b-1)^2*(b-3)^2", "^2 + 3*(b-1)^2*(b-3)^2"),
    "pole_product_coefficient": ("disc a b = 4*a*(b-3)^2", "disc a b = 3*a*(b-3)^2"),
    "false_harmonic_line": ("polePoly a b 1 = 3*(b-1)^2", "polePoly a b 1 = 3*(b+1)^2"),
    "tt_shift_sign": ("+ 1275*x^2 - 2080*x + 1272", "+ 1275*x^2 + 2080*x + 1272"),
    "scalar_constant": ("+ 8279*x^2 - 9650*x + 5375", "+ 8279*x^2 - 9650*x + 5374"),
    "uv_wrap_maximum": ("215 = 983 - 12*(x-8)^2", "215 = 984 - 12*(x-8)^2"),
    "minimal_yukawa_gap": ("(28 : Int) - 2*13 = 2", "(28 : Int) - 2*13 = 1"),
    "regge_kernel_coefficient": ("= 6*s*(s+t) := by", "= 5*s*(s+t) := by"),
    "wrong_smearing_dimension": ("a ≤ (4 : Rat)-4", "a ≤ (5 : Rat)-4"),
    "a1c_slope_sign": ("(-3243 : Int) < -25*125", "(3243 : Int) < -25*125"),
}


def verify():
    source = (LEAN / "Wave41.lean").read_text()
    imports = re.findall(r"^import\s+(\S+)$", source, flags=re.M)
    assert imports == ["Init"]
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|Mathlib|unsafe)\b", source)
    theorem_names = re.findall(r"^theorem (\w+)", source, flags=re.M)
    assert len(theorem_names) >= 10
    lake = shutil.which("lake") or str(Path.home() / ".elan" / "bin" / "lake")
    env = dict(os.environ, LEAN_NUM_THREADS="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    with TemporaryDirectory(prefix="w41-lean-") as temp:
        work = Path(temp)
        for name in ("lakefile.toml", "lean-toolchain", "Wave41.lean"):
            shutil.copyfile(LEAN / name, work / name)

        def run(*arguments):
            return subprocess.run(["nice", "-n", "19", lake, *arguments], cwd=work,
                                  env=env, capture_output=True, text=True, timeout=60)

        version = run("env", "lean", "--version")
        assert version.returncode == 0 and "version 4.36.0," in version.stdout
        baseline = run("build")
        assert baseline.returncode == 0, baseline.stdout + baseline.stderr
        assert not re.search(r"^warning:", baseline.stdout + baseline.stderr, re.M)
        audit_file = work / "Audit.lean"
        audit_file.write_text("import Wave41\n" + "\n".join(
            f"#print axioms Wave41.{name}" for name in theorem_names) + "\n")
        audit = run("env", "lean", "-DwarningAsError=true", "-j1", audit_file.name)
        assert audit.returncode == 0, audit.stdout + audit.stderr
        dependencies = {}
        for line in audit.stdout.splitlines():
            match = re.fullmatch(r"'Wave41\.(\w+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)", line)
            if match:
                name, deps = match.groups()
                dependencies[name] = deps.split(", ") if deps else []
        assert set(dependencies) == set(theorem_names), audit.stdout
        assert {tag for deps in dependencies.values() for tag in deps} <= {"propext", "Quot.sound", "Classical.choice"}

        mutations = {}
        for label, (original, replacement) in MUTATIONS.items():
            assert source.count(original) == 1, label
            (work / "Wave41.lean").write_text(source.replace(original, replacement, 1))
            result = run("build")
            lines = {int(line) for line in re.findall(r"^error: Wave41\.lean:(\d+):", result.stdout + result.stderr, re.M)}
            assert result.returncode != 0 and lines, label
            mutations[label] = {"exit_code": result.returncode, "rejected_lines": sorted(lines)}

    return {"lean_version": "4.36.0", "imports": imports, "theorems": len(theorem_names),
            "baseline_warnings": 0, "custom_axiom_declarations": 0, "kernel_dependencies": dependencies,
            "source_sha256": hashlib.sha256(source.encode()).hexdigest(),
            "mutations_rejected": len(mutations), "mutations": mutations}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True, allow_nan=False))
