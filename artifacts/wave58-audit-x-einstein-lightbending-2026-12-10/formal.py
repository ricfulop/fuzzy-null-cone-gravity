"""Compile and mutate individual Pure Init declarations."""
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
CHANGES = {
    'crossing_twice': ('= (s,u)', '= (u,s)'),
    'crossing_conservation': ('.2 = q', '.2 = q+1'),
    'crossing_fixed': (': u = s', ': u = s+1'),
    'crossing_order': ('(cross (s,u)).2 < (cross (s,u)).1', '(cross (s,u)).1 < (cross (s,u)).2'),
    'crossing_offset': ('.2+a', '.2'),
    'crossing_positive_left': ('0 < (cross (s,u)).1', '(cross (s,u)).1 < 0'),
    'two_cuts_disjoint': ('q < q+gap', 'q+gap < q'),
    'threshold_touch': ('q + g = q', 'q + g = q+1'),
    'threshold_overlap': ('hi < gap+hi', 'gap+hi < hi'),
    'strip_symmetry': ('= (lo+b)+a', '= (lo+b)+b'),
    'midpoint_width': ('0 < g+g', 'g+g < 0'),
    'polynomial_parity': ('= (x*x)*c', '= x*c'),
    'gram_component_bound': ('x*x ≤ gram x y', 'gram x y ≤ x*x'),
    'gram_kernel_bound': ('x*x ≤ 0', 'x*x < 0'),
    'simultaneous_caps': ('accepted a b', 'accepted b a'),
    "doubled_positive_weight": ("0 < a*b", "a*b < 0"),
    "convex_weight_step": ("a*p ≤ b*p", "b*p ≤ a*p"),
    "projected_positive_shift": ("x ≤ positiveShift x a b", "positiveShift x a b ≤ x"),
    "support_zero_shift": (" x a 0 =", " x a 1 ="),
    "strict_flux_shift": ("x < positiveShift x a b", "positiveShift x a b < x"),
    "gram_exchange": ("= gram y x", "= gram y x + 1"),
    "cap_monotonic": ("accepted n next", "accepted next n"),
    "cap_rejects_successor": ("¬ accepted (n+1) cap", "accepted (n+1) cap"),
    "penalty_monotonic": ("accepted n cap", "accepted (n+penalty+1) cap"),
}


def command():
    binary = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    path = str(binary) if binary.is_file() else shutil.which("lean")
    if path is None:
        raise RuntimeError("Lean 4.36.0 required")
    version = subprocess.check_output([path, "--version"], text=True)
    if "version 4.36.0," not in version:
        raise RuntimeError(version)
    return [path, "-j1", "-DwarningAsError=true", "--stdin"]


def verify_file(path, namespace, changes):
    source = path.read_text()
    names = list(re.finditer(r"(?m)^(private )?theorem (\w+)", source))
    public = {m[2] for m in names if not m[1]}
    if public != changes.keys() or re.search(
        r"(?m)^\s*(import|axiom)\b|\b(sorry|admit|native_decide|unsafe)\b", source
    ):
        raise ValueError("Lean source or mutation coverage")
    cmd = command()
    with tempfile.TemporaryDirectory() as scratch:
        def check(text):
            return subprocess.run(cmd, input=text, text=True, capture_output=True,
                                  cwd=scratch, timeout=60)
        query = "".join(f"\n#print axioms {namespace}.{m[2]}" for m in names)
        p = check(source + query)
        reports = p.stdout.splitlines()
        if p.returncode or p.stderr or len(reports) != len(names) or not all(
            line.endswith("does not depend on any axioms") for line in reports
        ):
            raise ValueError(p.stdout + p.stderr)
        records = []
        for i, match in enumerate(names):
            if match[1]:
                continue
            stop = names[i + 1].start() if i + 1 < len(names) else source.index("end " + namespace)
            stmt, delim, proof = source[match.start():stop].partition(":= by")
            a, b = changes[match[2]]
            statement = stmt + delim
            if statement.count(a) != 1:
                raise ValueError("mutation anchor: " + match[2])
            p = check(source[:match.start()] + statement.replace(a, b) + proof + "\nend " + namespace)
            diag = p.stdout + p.stderr
            # Empty proof baseline above is required. Kills must reach elaboration.
            if p.returncode == 0 or "error:" not in diag or re.search(
                r"unknown identifier|unexpected token|unknown tactic", diag, re.I
            ):
                raise ValueError("mutation survived or did not elaborate: " + match[2] + "\n" + diag)
            records.append(match[2])
    return {"theorems": len(public), "mutations": len(records), "axioms": 0, "warnings": 0,
            "mutated": records, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def verify():
    return verify_file(ROOT / "lean/Wave58Independent.lean", "Wave58Independent", CHANGES)
