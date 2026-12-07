"""Build the original certificate, reject independent mutations and rebuild."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

SOURCE = Path(__file__).with_name("lean")
MUTATIONS = {
    "heavy_lcm": ("165 = 2145 := by decide", "165 = 2144 := by decide"),
    "w40_first_parity": ("- 2145*j - j) % 2 = 0", "- 2145*j - j) % 2 = 1"),
    "w40_second_parity": ("- j) % 2 = j % 2", "- j) % 2 = 0"),
    "w40_charge_index": ("det 2 1 1 1 = 1", "det 2 1 1 1 = 2"),
    "general_charge_index": ("det 4 0 0 4 = 16", "det 4 0 0 4 = 8"),
    "unit_character": ("(1:Nat) % 2 = 1", "(1:Nat) % 2 = 0"),
    "spin_relation": ("Bool.xor a b = true", "Bool.xor a b = false"),
    "spin_witness": ("c = true ∧ d = true", "c = true ∧ d = false"),
    "full_comparison_index": ("index = 1716", "index = 1715"),
    "second_character_order": ("augmented (-858, 3861) = 2", "augmented (-858, 3861) = 1"),
    "core_vs_ew": ("* 1000 > 5106", "* 1000 < 5106"),
    "ball_vs_gut": ("* 1000000 > 2860", "* 1000000 < 2860"),
    "reheat_threshold": ("(2770000:Nat) < 3000000", "(2770000:Nat) > 3000000"),
}


def audit():
    lake = shutil.which("lake") or str(Path.home() / ".elan" / "bin" / "lake")
    lean = str(Path(lake).with_name("lean"))
    source = (SOURCE / "DoorD1.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.MULTILINE)
    assert len(names) >= 10 and source.splitlines()[0] == "import Init"
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|Mathlib|native_decide)\b", source)
    env = dict(os.environ, LEAN_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="door-d1-lean-") as temporary:
        work = Path(temporary)
        for item in ("lean-toolchain", "lakefile.toml"):
            shutil.copyfile(SOURCE / item, work / item)
        active = work / "DoorD1.lean"

        def run(*args):
            return subprocess.run(["nice", "-n", "19", *args], cwd=work,
                                  env=env, text=True, capture_output=True, check=False)

        def build(content):
            active.write_text(content)
            proc = run(lake, "-KmaxJobs=1", "build")
            return proc.returncode, proc.stdout + proc.stderr

        version = run(lean, "--version")
        assert version.returncode == 0 and "version 4.36.0" in version.stdout, version
        audited = source + "".join(f"\n#print axioms DoorD1.{name}" for name in names) + "\n"
        code, output = build(audited)
        assert code == 0 and "warning:" not in output, output
        assert output.count("does not depend on any axioms") == len(names), output
        rejected = []
        for label, (original, replacement) in MUTATIONS.items():
            assert source.count(original) == 1, label
            code, output = build(source.replace(original, replacement))
            assert code != 0 and "error: DoorD1.lean:" in output and "warning:" not in output, output
            assert any(reason in output for reason in (
                "is false", "type mismatch", "Type mismatch", "unsolved goals",
                "is not definitionally equal"
            )), output
            rejected.append(label)
        code, output = build(audited)
        assert code == 0 and "warning:" not in output, output
        assert output.count("does not depend on any axioms") == len(names), output
    return {
        "lean_version": "4.36.0",
        "imports": ["Init"],
        "theorems": names,
        "axiom_dependencies": 0,
        "warnings": 0,
        "live_rejected_mutations": rejected,
        "clean_rebuild": True,
    }
