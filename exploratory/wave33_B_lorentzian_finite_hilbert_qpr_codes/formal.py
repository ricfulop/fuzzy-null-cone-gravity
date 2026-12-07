"""Run the pinned Lean checker and mutate only the theorem statements."""
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
MUTATIONS = {
    "wrong_order_xy": ("= J (x (y a))", "= J (y (x a))"),
    "wrong_order_yx": ("Y (X (J a)) = J (y (x a))", "Y (X (J a)) = J (x (y a))"),
    "allow_equal_energy": ("(h : b < e)", "(h : b ≤ e)"),
    "wrong_stretched_component": ("+ 15^2", "+ 14^2"),
    "wrong_next_budget": ("(36 : Int)^2", "(35 : Int)^2"),
    "wrong_edge_witness": ("(2 : Int)^2 = 4", "(2 : Int)^2 = 3"),
    "overstrong_thermal_bound": ("7457^2", "7458^2"),
    "wrong_spectator_cost": ("20 = 2*10", "20 = 2*9"),
    "wrong_fusion_rank": ("(paths 10).1 = 16", "(paths 10).1 = 17"),
}


def run():
    pinned = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    command = [os.environ.get("W33_LEAN") or (str(pinned) if pinned.exists() else shutil.which("lean") or "lean")]
    version = subprocess.check_output(command + ["--version"], text=True)
    if not version.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(f"Unexpected Lean version {version}")
    source = (HERE/"Bounded.lean").read_text()
    if re.findall(r"^import (.*)$", source, re.M) != ["Init"] or re.search(
        r"\b(sorry|admit|axiom|native_decide|implemented_by)\b", source
    ):
        raise RuntimeError("Formal source exceeded the Init trust boundary.")
    with TemporaryDirectory(prefix="w33b-lean-") as tmp:
        path = Path(tmp)/"Bounded.lean"

        def check(content):
            path.write_text(content)
            return subprocess.run(command + ["Bounded.lean"], cwd=tmp, text=True, capture_output=True)

        good = check(source)
        if good.returncode or "warning:" in (good.stdout + good.stderr) or "sorryAx" in good.stdout:
            raise RuntimeError(good.stdout + good.stderr)
        results = {}
        for label, (needle, altered) in MUTATIONS.items():
            if source.count(needle) != 1:
                raise RuntimeError(f"Mutation did not select one statement: {label}")
            bad = check(source.replace(needle, altered))
            diagnostics = (bad.stdout + bad.stderr).splitlines()
            errors = [line for line in diagnostics if ": error:" in line]
            results[label] = {"rejected": bool(bad.returncode and errors), "first_error": errors[0] if errors else ""}
    return {
        "version": "4.36.0", "imports": ["Init"],
        "axiom_report": good.stdout.splitlines(),
        "theorem_count": len(re.findall(r"^theorem ", source, re.M)),
        "mutations": results, "killed": sum(row["rejected"] for row in results.values()),
    }
