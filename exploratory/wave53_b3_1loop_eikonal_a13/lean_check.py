"""Audit the Wave 53 Lean certificate and emit a single JSON object to stdout."""

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

SOURCE = Path(__file__).resolve().parent / "lean" / "Wave53B3Eikonal.lean"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
COMMIT = "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9"
NAMESPACE = "Wave53"

# Each change is restricted to the theorem conclusion. Arguments instantiate the
# altered conclusion with a concrete counterexample satisfying the hypotheses.
MUTATIONS = {
    "natMulAssoc": ("a * (b * c)", "a * (b + c)", "2 2 3"),
    "scaledSquare": ("(g * g) *", "g *", "2 3"),
    "forward_imaginary_linear": ("(g + g)", "(g + g + g)", "1 1"),
    "elastic_probability_quadratic": ("(g * g) *", "g *", "2 1 2"),
    "tree_order_one_coefficient": ("im 1", "im 0", "1"),
    "elastic_order_one_coefficient": ("probability 1", "probability 2", "1"),
    "elastic_order_two_coefficient": ("probability 2", "probability 1", "1"),
    "tree_order_optical_obstruction": ("elasticCoefficient probability 1",
                                       "elasticCoefficient probability 2", "2 2 (by decide)"),
    "optical_linear_margin": ("< g * twiceIm", "> g * twiceIm",
                               "1 2 0 (by decide) (by decide)"),
    "negative_tree_imaginary_breaks_optical": ("0 < negative", "0 > negative",
                                                "1 1 0 (by decide) (by decide)"),
    "scalar_smatrix_norm": ("1 - 2 * 2", "1 + 2 * 2", ""),
    "partial_wave_smatrix_norm": ("1 - 4 * 2", "1 - 2 * 2", ""),
    "mandelstam_massless_sum": ("sPos + tPos +", "sPos + tNeg +", "5 0 0 2"),
    "crossed_u_involution": ("sPos + (tPos + tNeg)", "sNeg + (tPos + tNeg)", "5 0 0 2"),
    "crossed_threshold_shift": ("t + threshold", "t * threshold", "3 1 2"),
    "angular_numerators_sum_to_minus_s": ("x + y", "x * y", "2 1 3"),
    "cut_channel_excesses_sum": ("- 2 * 2", "- 2", ""),
    "massless_two_body_measure_denominator": ("* 2 = 32", "* 2 = 16", ""),
    "distinct_cut_imaginary_prefactor": ("= 64", "= 32", ""),
    "identical_cut_imaginary_prefactor": ("= 128", "= 64", ""),
    "polar_azimuth_denominator": ("* 16", "* 8", ""),
    "full_sphere_phase_space_denominator": ("* 8", "* 4", ""),
    "phase_normalized_elastic_iteration": ("2 * (2 *", "2 * (1 *", "1"),
    "rule_support_endpoints": ("- 3 = 4", "- 4 = 4", ""),
    "symmetric_rule_first_moment": ("= wt * mid + wt * mid", "= wt * mid", "1 2 1"),
    "deformation_fixes_endpoints": ("1 - (-1 : Int)^2", "1 + (-1 : Int)^2", "1"),
    "composite_rule_node_counts": ("10 + 96", "10 + 95", ""),
    "disk_strict_mesh_boundary": ("n < 10000000000", "n ≤ 10000000000", "1"),
    "disk_mesh_interior_witness": ("* 5 <", "* 10 <", ""),
    "disk_energy_spacing": ("100 : Nat) < 250", "100 : Nat) > 250", ""),
    "species_weights": ("= 411", "= 410", ""),
    "species_weight_ordering": ("< 411", "> 411", "1 (by decide)"),
    "a13_alpha_range_in_halves": ("(21 : Nat) < 2001", "(21 : Nat) > 2001", ""),
    "a13_threshold_order": ("(50 : Nat) < 100", "(50 : Nat) > 100", ""),
    "a13_threshold_monotone": ("low ≤ phaseNumerator", "low > phaseNumerator",
                               "2 1 2 (by decide) (by decide)"),
    "a13_squared_energy_at_half_integer": ("= 2001 *", "= 2000 *",
                                           "2 2001 2001 (by decide) (by decide)"),
}

SIGNATURE = re.compile(r"^theorem (\w+)\b", re.M)
STATEMENT = re.compile(r"^theorem (\w+)(.*?) :\n(.*?) := by$", re.M | re.S)
FORBIDDEN = re.compile(r"\b(import|sorry|admit|axiom|constant|native_decide|skipKernelTC)\b")
PROOF_FAILURE = re.compile(
    r"tactic |type mismatch|unsolved goals", re.IGNORECASE
)


def lean_command():
    override = os.getenv("W53_LEAN")
    if override:
        return [override]
    elan = shutil.which("elan") or Path.home() / ".elan" / "bin" / "elan"
    if Path(elan).is_file():
        return [str(elan), "run", TOOLCHAIN, "lean"]
    lean = shutil.which("lean")
    if lean:
        return [lean]
    raise RuntimeError("Set W53_LEAN to a Lean 4.36.0 executable")


def run_lean(command, source):
    run = subprocess.run(
        [*command, "-j1", "--stdin", "--json"], input=source, capture_output=True,
        text=True, timeout=45, check=False,
    )
    if run.stderr:
        raise RuntimeError(run.stderr)
    return run.returncode, [json.loads(line) for line in run.stdout.splitlines()]


def require_no_axioms(command, source, names):
    probes = "\n".join(f"#print axioms {name}" for name in names)
    status, messages = run_lean(command, f"{source}\n{probes}\n")
    expected = [f"'{name}' does not depend on any axioms" for name in names]
    if status or [m["data"] for m in messages] != expected or any(
        m["severity"] != "information" for m in messages
    ):
        raise RuntimeError(f"Lean certificate or dependency check failed: {messages}")


def parse_mutations(source):
    names = SIGNATURE.findall(source)
    statements = list(STATEMENT.finditer(source))
    if (
        names != [m[1] for m in statements]
        or len(statements) != len(MUTATIONS)
        or {m[1] for m in statements} != set(MUTATIONS)
    ):
        raise ValueError("Theorem signatures and mutation entries must agree exactly")

    counterparts = []
    edited = []
    for stmt in statements:
        name, parameters, conclusion = stmt.groups()
        before, after, arguments = MUTATIONS[name]
        if before == after or conclusion.count(before) != 1:
            raise ValueError(f"Mutation must change one occurrence in {name}")
        alternate = conclusion.replace(before, after, 1)
        target = f"mutated_{name}"
        witness = f"refutes_{name}"
        application = f"{target} {arguments}".rstrip()
        counterparts.append((
            "set_option linter.unusedVariables false in\n"
            f"def {target}{parameters} : Prop :=\n{alternate}\n"
            f"theorem {witness} : ¬ ({application}) := by\n"
            f"  unfold {target}\n  decide\n",
            f"{NAMESPACE}.{witness}",
        ))
        start, end = stmt.span(3)
        next_command = re.search(r"^\S", source[stmt.end():], re.M)
        if not next_command:
            raise ValueError(f"Cannot identify proof boundary for {name}")
        proof_end = stmt.end() + next_command.start()
        modified = source[:start] + alternate + source[end:proof_end] + f"end {NAMESPACE}\n"
        first_line = source.count("\n", 0, stmt.start()) + 1
        last_line = source.count("\n", 0, proof_end)
        edited.append((name, modified, first_line, last_line))
    return counterparts, edited


def mutation_diagnostics(command, case):
    name, modified, first_line, last_line = case
    status, messages = run_lean(command, modified)
    errors = [message for message in messages if message["severity"] == "error"]
    if status != 1 or not errors or any(
        not (
            message["severity"] in ("error", "warning")
            and message["fileName"] == "<stdin>"
            and first_line <= message["pos"]["line"] <= last_line
            and first_line <= message["endPos"]["line"] <= last_line
        )
        for message in messages
    ) or any(not PROOF_FAILURE.search(message["data"]) for message in errors):
        raise RuntimeError(f"Unexpected mutation diagnostics for {name}: {messages}")
    return {
        "theorem": name,
        "counterpart_elaborated": True,
        "counterexample_checked": True,
        "diagnostics": [
            {"line": message["pos"]["line"], "message": message["data"].splitlines()[0]}
            for message in errors
        ],
    }


def check():
    command = lean_command()
    version = subprocess.check_output([*command, "--version"], text=True, timeout=45).strip()
    if not version.startswith("Lean (version 4.36.0,") or f"commit {COMMIT}," not in version:
        raise RuntimeError(f"Unexpected Lean toolchain: {version}")
    source = SOURCE.read_text(encoding="utf-8")
    if FORBIDDEN.search(source):
        raise ValueError("Disallowed Lean declaration, tactic or source directive")
    counterparts, edited = parse_mutations(source)
    names = [case[0] for case in edited]
    require_no_axioms(command, source, [f"{NAMESPACE}.{name}" for name in names])

    counter_source = (
        f"{source}\nnamespace {NAMESPACE}\n"
        + "\n".join(code for code, _ in counterparts)
        + f"\nend {NAMESPACE}\n"
    )
    require_no_axioms(command, counter_source, [name for _, name in counterparts])
    with ThreadPoolExecutor(max_workers=4) as pool:
        mutations = list(pool.map(lambda case: mutation_diagnostics(command, case), edited))
    return {
        "version": "4.36.0",
        "lean_commit": COMMIT,
        "source_sha256": hashlib.sha256(source.encode("utf-8")).hexdigest(),
        "theorems": names,
        "theorem_count": len(names),
        "imports": 0,
        "sorry": 0,
        "axioms": 0,
        "warnings": 0,
        "mutations_killed_count": len(mutations),
        "mutations_killed": [case["theorem"] for case in mutations],
        "counterexamples_verified": len(counterparts),
        "mutation_diagnostics": mutations,
    }


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
