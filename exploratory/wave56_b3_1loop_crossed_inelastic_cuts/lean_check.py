"""Live Lean and semantic statement mutation checks."""
import os
from pathlib import Path
import re
import shutil
import subprocess

from verdict import HERE, require

SOURCE = HERE / "lean/Wave56B3CrossedInelastic.lean"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
MUTATIONS = {
    "crossed_kernel_common_numerator": ("(x + x) * (x + y)", "x * (x + y)"),
    "twice_subtracted_remainder": ("+ x * x =", "+ y * y ="),
    "even_denominator_positive": ("0 < y *", "0 > y *"),
    "paired_kernel_positive": ("0 < (x * x", "0 > (x * x"),
    "paired_kernel_nondecreasing": ("d * r1 ≤", "d * r1 ≥"),
    "subtraction_c2_shift": ("+ shift * (x * x)", "+ shift"),
    "crossing_odd_cancellation": ("equal (plus x (flip x))", "equal (plus x x)"),
    "crossing_even_projection": ("(plus e e) := by", "(plus odd odd) := by"),
    "crossing_odd_projection": ("(plus odd odd) := by", "(plus e e) := by"),
    "crossing_commutes_with_weight": ("cross (scale r e) (scale r odd)", "cross e (scale r odd)"),
    "cayley_left_unitary": ("(o.mul b ai)) (o.mul b ai)", "(o.mul b ai)) (o.mul ai a)"),
    "cayley_right_unitary": ("(o.mul b ai) (o.star", "(o.mul a ai) (o.star"),
    "cayley_orientations_coincide": ("o.mul ai b = o.mul b ai := by", "o.mul ai b = o.mul a ai := by"),
    "cayley_star_is_inverse": ("= o.mul bi a := by", "= o.mul a bi := by"),
    "cayley_product_left_isometry": ("(o.mul s t)) (o.mul s t)", "(o.mul s t)) (o.mul t s)"),
    "cayley_preserves_gram": ("= o.mul (o.star b) b := by", "= o.mul (o.star s) b := by"),
    "squared_norm_split": ("= squaredNorm v + squaredNorm w", "= squaredNorm v * squaredNorm w"),
    "optical_flux_identity": ("squaredNorm inel + squaredNorm el =", "squaredNorm inel * squaredNorm el ="),
    "elastic_contraction": ("squaredNorm el ≤ squaredNorm inc", "squaredNorm el ≥ squaredNorm inc"),
    "elastic_contraction_strict": ("squaredNorm el < squaredNorm inc", "squaredNorm el > squaredNorm inc"),
    "optical_T_bound": ("re * re + im * im ≤ im", "re * re + im * im < im"),
    "optical_T_strict": ("re * re + im * im < im", "re * re + im * im > im"),
    "horner_append": ("= hornerFrom x ys (hornerFrom x xs acc)", "= hornerFrom x xs (hornerFrom x ys acc)"),
    "horner_drop_zero_constant": ("= hornerFrom x highToLow acc * x", "= hornerFrom x highToLow acc"),
    "horner_double_zero_extra_factor": ("* (x * x) := by", "* x := by"),
    "horner_zero_extra_factor_strict": ("acc < hornerFrom", "acc > hornerFrom"),
}


def lean_command():
    located = shutil.which("lean")
    elan = Path.home() / ".elan/bin/lean"
    if elan.is_file():
        base = [str(elan), "+" + TOOLCHAIN]
    elif located:
        base = [located]
    else:
        raise ValueError("Lean 4.36.0 is required")
    version = subprocess.check_output(base + ["--version"], text=True)
    require("version 4.36.0," in version, f"wrong Lean version: {version.strip()}")
    return base + ["-j1", "-DwarningAsError=true", "--stdin"]


def run_lean(command, source):
    return subprocess.run(command, input=source, text=True, capture_output=True,
                          cwd=HERE, timeout=40, env=os.environ)


def check_lean():
    source = SOURCE.read_text()
    require(not re.search(r"(?m)^\s*(import|axiom)\b|\bsorry\b|\badmit\b", source), "invalid Lean source")
    decls = list(re.finditer(r"(?m)^(private )?theorem (\w+)\b", source))
    names = [d[2] for d in decls if not d[1]]
    require(set(names) == set(MUTATIONS) and len(names) == len(MUTATIONS), "mutation coverage gap")
    reports = "".join(f"\n#print axioms Wave56.{d[2]}" for d in decls)
    result = run_lean(lean_command(), source + reports + "\n")
    require(result.returncode == 0 and not result.stderr, result.stdout + result.stderr)
    facts = result.stdout.splitlines()
    require(len(facts) == len(decls) and all(line.endswith("does not depend on any axioms") for line in facts),
            result.stdout)
    command = lean_command()
    for d, following in zip(decls, decls[1:] + [None], strict=True):
        name = d[2]
        if name not in MUTATIONS:
            continue
        # Type-check the changed proposition plus its original proof, isolated
        # from downstream theorems which could fail for unrelated reasons.
        stop = following.start() if following else source.index("end Wave56")
        section = source[d.start():stop]
        before, sep, after = section.partition(":= by")
        old, new = MUTATIONS[name]
        # Some mutations include the statement/proof delimiter as an anchor.
        statement = before + sep
        require(statement.count(old) == 1, f"mutation target mismatch: {name}")
        mutated = source[:d.start()] + statement.replace(old, new) + after + "\nend Wave56\n"
        attempt = run_lean(command, mutated)
        diagnostic = attempt.stdout + attempt.stderr
        require(attempt.returncode != 0 and "error" in diagnostic and
                not any(s in diagnostic for s in ("unknownIdentifier", "unexpected token", "unknown tactic")),
                f"mutation did not reach a proof failure: {name}\n{diagnostic}")
    return {"theorems": len(names), "auxiliaries": len(decls) - len(names),
            "axioms": 0, "mutations_killed": len(names)}


if __name__ == "__main__":
    print(check_lean())
