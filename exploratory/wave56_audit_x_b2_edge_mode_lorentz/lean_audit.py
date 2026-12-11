"""Live Pure-Init compilation, axiom queries and targeted semantic mutations."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
NAMESPACE = "Wave56XB2Audit"
TARGET = "exploratory/wave56_b2_edge_mode_lorentz"
MUTATIONS = {
    "transverse_tensor_count": ("gauge*(even+left+right)", "gauge*(even+left+right)+1"),
    "width_two_count": ("gauge*120", "gauge*121"),
    "width_two_with_four_gauges": ("(256, 224, 480)", "(240, 240, 480)"),
    "split_imbalance": ("gauge*8", "gauge*7"),
    "edge_double_coefficient": ("8*den", "7*den"),
    "edge_square_scaling": ("4*(c*c)", "2*(c*c)"),
    "edge_square_ratio": ("8*den", "9*den"),
    "quadrature_if_zero_overlap": ("(a+b) 0", "(a+b) 1"),
    "quadrature_forces_zero_overlap": ("crossPos = crossNeg", "crossPos = crossNeg+1"),
    "quadrature_upper": ("≤ a+b+2*bound", "≤ a+b+bound"),
    "quadrature_lower": ("≤ measured+2*bound", "≤ measured+bound"),
    "quadrature_triangle_upper": ("≤ (a+b)*(a+b)", "≤ a*a+b*b"),
    "per_relation_max_bound": ("a+b ≤ aMax+bMax", "a+b ≤ aMax"),
    "fixed_fiber_up_iff": ("q = qNext + step", "q = qNext + step + 1"),
    "floor_blocks_upward": ("¬ upAllowed q step", "upAllowed q step"),
    "ceiling_blocks_input": ("¬ budget cap omega q", "budget cap omega q"),
    "ceiling_monotone_in_clock": ("budget cap omega q", "budget cap omega (higher+1)"),
    "ceiling_headroom_iff": ("cap = slack+(omega+q)", "cap = slack+(omega+q+1)"),
    "clock_grid_blocks_downward": ("¬ downAllowed q step grid", "downAllowed q step grid"),
    "split_projection_paths": ("kept+(floorLeak+ceilingLeak)", "kept+floorLeak"),
    "projected_commutator_leakage": ("(fullNeg+xyLeak)", "fullNeg"),
    "two_boundary_commutator_leakage": ("(yx+yxCeil+yxFloor)", "(yx+yxFloor)"),
    "fixed_axis_trace": ("0 (dim*tau)", "0 0"),
    "complementary_trace_balance": ("interior*tau+edge*tau", "interior*tau"),
    "projected_zero_residual_forces_edge_balance": ("kept+traceEdge", "kept"),
    "fixed_axis_nonzero": ("traceAB ≠ traceBA+dim*tau", "traceAB = traceBA+dim*tau"),
}


def lean():
    elan = Path.home() / ".elan/bin/lean"
    override = os.environ.get("W56_LEAN")
    if override:
        return [override]
    if elan.is_file():
        return [str(elan), "+leanprover/lean4:v4.36.0"]
    return [shutil.which("lean") or "lean"]


def compile_lean(path):
    return subprocess.run([*lean(), "-j1", "-DwarningAsError=true", path.name],
                          cwd=path.parent, text=True, capture_output=True, check=False)


def declarations(source):
    return list(re.finditer(r"^theorem (\w+)\b.*?(?=^theorem |^end |\Z)", source, re.M | re.S))


def mutations(path):
    src = path.read_text()
    if re.search(r"^\s*(?:import|axiom)\b|\b(?:sorry|admit|native_decide|unsafe)\b", src, re.M):
        raise ValueError("Pure-Init source hygiene")
    decls = declarations(src)
    names = [d[1] for d in decls]
    if set(names) != set(MUTATIONS):
        raise ValueError("missing semantic mutations")
    live = compile_lean(path)
    expected = [f"'{NAMESPACE}.{name}' does not depend on any axioms" for name in names]
    if live.returncode or live.stderr or live.stdout.splitlines() != expected:
        raise ValueError(live.stdout + live.stderr)
    before = src.split("\n#print axioms", 1)[0]
    text = before + f"\nnamespace {NAMESPACE}\n"
    locations = {}
    for declaration in decls:
        name = declaration[1]
        head, sep, proof = declaration[0].partition(":=")
        original, mutated = MUTATIONS[name]
        pos = head.rfind(original)
        if pos < 0 or not sep:
            raise ValueError(f"missing mutation site: {name}")
        head = head[:pos] + mutated + head[pos+len(original):]
        altered = head.replace(f"theorem {name}", f"theorem {name}_mut", 1) + sep + proof
        start = text.count("\n") + 1
        text += altered.rstrip() + "\n\n"
        locations[name] = range(start, text.count("\n") + 1)
    text += f"end {NAMESPACE}\n"
    with tempfile.TemporaryDirectory(prefix="wave56-b2-lean-") as tmp:
        trial = Path(tmp) / "Mutations.lean"
        trial.write_text(text)
        mutant = compile_lean(trial)
    diagnostics = [(int(n), msg) for n, msg in re.findall(
        r"^Mutations\.lean:(\d+):\d+: error(?:\([^)]*\))?: (.*)$", mutant.stdout, re.M)]
    killed = {}
    for name, locations_for_one in locations.items():
        killed[name] = [msg for n, msg in diagnostics if n in locations_for_one
                        and re.match(r"Type mismatch|Application type mismatch|unsolved goals|Tactic .+ failed|'change' tactic failed|invalid 'calc' step", msg)]
    if not mutant.returncode or not all(killed.values()):
        raise ValueError(f"semantic mutation survived or failed to elaborate: {killed}\n{mutant.stdout}")
    return dict(names=names, theorems=len(names), killed=len(killed), axioms=[], imports=0,
                warnings=0, sorry=0, ground_arithmetic_filler=0, diagnostics=killed)


def target(repo):
    src = repo / TARGET / "lean/Wave56B2EdgeModeLorentz.lean"
    live = compile_lean(src)
    if live.returncode or live.stderr:
        raise ValueError(live.stdout + live.stderr)
    lines = live.stdout.splitlines()
    axiom_free = all(line.endswith(" does not depend on any axioms") for line in lines)
    test = subprocess.run([sys.executable, "-B", "-W", "error", "lean_cert.py", "--check"],
                          cwd=src.parents[1], capture_output=True, text=True, check=True)
    count = re.search(r"(\d+)/\d+ live semantic mutations killed", test.stdout)
    if count is None or not axiom_free or len(lines) != 30:
        raise ValueError("target proof or mutation check")
    return dict(theorems=len(lines), killed=int(count[1]), axioms=[], warnings=0,
                imports=0, sorry=0, ground_arithmetic_filler=0,
                scope="parametric algebraic lemmas, including trace, covariance, boundary and weight bounds")


def build():
    banner = subprocess.check_output([*lean(), "--version"], text=True).strip()
    if not banner.startswith("Lean (version 4.36.0,"):
        raise ValueError(banner)
    return dict(version=banner, target=target(ROOT.parents[1]),
                audit=mutations(ROOT / "lean/Wave56XB2Audit.lean"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = build()
    destination = ROOT / "results/lean.json"
    if args.check:
        if output != json.loads(destination.read_text()):
            raise ValueError("live Lean replay drift")
    else:
        destination.write_text(json.dumps(output, sort_keys=True, indent=2) + "\n")
    print(f"Lean live audit passed ({output['target']['killed']} target and {output['audit']['killed']} new mutations).")
