"""Compile the W50 audit Lean certificate, audit its axioms and kill every mutant.

Writes results/lean_check.json. With --check, reruns everything and compares the
new record to the committed one byte for byte (exit 1 on any difference).
Exit 0 only when every gate passes.

Gates: Lean 4.36.0, pure Init (no import lines), 0 sorry, 0 warnings, exit 0;
`#print axioms` of every theorem within {propext, Classical.choice, Quot.sound};
at least one semantic mutation per theorem, each fed through `lean --stdin` and
required to fail (exit code != 0 and "error" in the output); an independent
Python Fraction evaluation of c2[1..4] equal to the Lean statements.
"""
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "lean" / "Wave50Audit.lean"
RECORD = HERE / "results" / "lean_check.json"
LEAN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
NAMESPACE = "Wave50Audit"
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
SELF_FILES = (SOURCE, Path(__file__).resolve(), HERE / "tests" / "test_lean.py")

FORBIDDEN = {
    "import": r"^\s*import\b",
    "sorry": r"\bsorry\b",
    "admit": r"\badmit\b",
    "native_decide": r"\bnative_decide\b",
    "axiom_decl": r"^\s*(private\s+)?axiom\b",
    "set_option": r"\bset_option\b",
    "implemented_by": r"\bimplemented_by\b",
    "extern": r"@\[\s*extern\b",
    "unsafe": r"\bunsafe\b",
}

# (theorem it targets, declaration whose block is edited, old text, new text, description).
# The old text must occur exactly once inside that declaration's block.
MUTATIONS = [
    ("iter_re", "iter_re", "= -2 * z.re * z.im", "= 2 * z.re * z.im",
     "flip the sign of Re(i z^2)"),
    ("iter_re", "Cx.mul", "z.re * w.re - z.im * w.im", "z.re * w.re + z.im * w.im",
     "Cx.mul: wrong sign of the im*im term"),
    ("iter_im", "iter_im", "z.re ^ 2 - z.im ^ 2", "z.re ^ 2 + z.im ^ 2",
     "Im(i z^2) as re^2 + im^2"),
    ("iter_real_input", "iter_real_input", ".re = 0 := by", ".im = 0 := by",
     "claim Im(i z^2) = 0 for real z (it equals z.re^2)"),
    ("cosForm_coeffs", "cosForm_coeffs", "-(k1 * a ^ 2) / 2 + k3)", "-(k1 * a ^ 2) / 3 + k3)",
     "x^3 coefficient of k1 x cos t with 1/3 instead of 1/2"),
    ("cosForm_coeffs", "sinSer", "(-1 / 6)", "(-1 / 3)",
     "sin series: t^3 coefficient -1/3 instead of -1/6"),
    ("cosForm_coeffs", "cosSer", "(-1 / 2)", "(1 / 2)",
     "cos series: wrong sign of the t^2 term"),
    ("tanForm_coeffs", "tanForm_coeffs", "(c + a ^ 3 / 3) - k3", "(c + a ^ 3 / 6) - k3",
     "tangent-form x^3 coefficient with a^3/6"),
    ("tanForm_coeffs", "tanSer", "(1 / 3)", "(1 / 6)",
     "tan series: t^3 coefficient 1/6 instead of 1/3"),
    ("beForm_coeffs", "beForm_coeffs", "(c - a ^ 3 / 6) - k3", "(c - a ^ 3 / 2) - k3",
     "b_e-form x^3 coefficient with a^3/2"),
    ("bJ_cos_cubic", "bJ_cos_cubic", "2 * k3 - 2 / 3 * k1 ^ 3", "2 * k3 - 1 / 3 * k1 ^ 3",
     "b_J cosine form: 2c with -(1/3) k1^3"),
    ("bJ_tan_cubic", "bJ_tan_cubic", "2 * k3 - 2 / 3 * k1 ^ 3", "2 * k3 + 2 / 3 * k1 ^ 3",
     "b_J tangent form: flip the sign of the k1^3 term"),
    ("bJ_forms_agree", "bJ_forms_agree", "↔ (c + a ^ 3 / 3 = k3)", "↔ (c + a ^ 3 / 6 = k3)",
     "tangent-form x^3 equation with a^3/6"),
    ("be_cubic", "be_cubic", "2 * k3 + 1 / 3 * k1 ^ 3", "2 * k3 - 2 / 3 * k1 ^ 3",
     "claim the b_e form gives the b_J value"),
    ("sinForm_cubic", "sinForm_cubic", "3 = 2 * k3", "3 = 2 * c",
     "read the sin-form x^3 coefficient as 2c"),
    ("unit_instances", "unit_instances", "2 * c = 7 / 3", "2 * c = 4 / 3",
     "b_e form at k1 = k3 = 1 equal to the b_J value 4/3"),
    ("unit_instances", "unit_instances", "(sinSer a c)) 3 = 2)", "(sinSer a c)) 3 = 7 / 3)",
     "sin form at k1 = k3 = 1 equal to the b_e value 7/3"),
    ("integFrom_monomial", "integFrom_monomial", "r / ((n + k + 1 : Nat) : Rat)",
     "r / ((n + k + 2 : Nat) : Rat)", "integral of th^m as 1/(m + 2)"),
    ("jacobi_factor", "jacobi_factor", "= [1, -4]", "= [1, -2]",
     "P_1^(0,2)(1 - 2 th) as 1 - 2 th"),
    ("jacobi_factor", "jacobiP1", "(al + be + 2) / 2", "(al + be + 1) / 2",
     "Jacobi P_1 slope (al + be + 1)/2"),
    ("c2_one", "c2_one", "1 / 7", "1 / 8", "c2[1] = 1/8"),
    ("c2_one", "integFrom", "a / ((n + 1 : Nat) : Rat)", "a / ((n + 2 : Nat) : Rat)",
     "integration rule th^m -> 1/(m + 2)"),
    ("c2_two", "c2_two", "2 / 63", "2 / 61", "c2[2] = 2/61"),
    ("c2_two", "weight", "ppow [1, -1] 5", "ppow [1, -1] 4", "weight (1 - th)^4 instead of ^5"),
    ("c2_three", "c2_three", "199 / 18480", "199 / 18481", "c2[3] = 199/18481"),
    ("c2_four", "c2_four", "1907 / 405405", "1907 / 405407", "c2[4] = 1907/405407"),
    ("c2_four", "lagr", "(prodK n (n - 1))", "(prodK n n)", "product runs to k = n"),
    ("energy_step", "energy_step", "M ^ 2 * (alpha * (1 + h) ^ 2) ∧",
     "M ^ 2 * (alpha * (1 + h) ^ 3) ∧", "energy step alpha (1 + h)^3"),
    ("energy_step", "energy_step", "0 ≤ E * (1 + h) ∧", "0 < E * (1 + h) ∧",
     "strict positivity of E (1 + h) (false at E = 0)"),
    ("energy_step_unique", "energy_step_unique", "F = E * (1 + h) := by",
     "F = E * (1 - h) := by", "scaling by (1 - h)"),
]


def lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def run_lean(args, stdin_text=None):
    proc = subprocess.run(
        [str(LEAN), *args], input=stdin_text, capture_output=True, text=True,
        check=False, env=lean_env(),
    )
    return proc.returncode, proc.stdout + proc.stderr


def decl_block(src, name):
    """Text of one declaration, from its keyword to the next blank line."""
    match = re.search(r"^(theorem|def|structure) " + re.escape(name) + r"\b", src, re.M)
    if match is None:
        raise ValueError("declaration not found: " + name)
    end = src.find("\n\n", match.start())
    if end < 0:
        end = len(src)
    return match.start(), end


def mutate(src, scope, old, new):
    start, end = decl_block(src, scope)
    block = src[start:end]
    if block.count(old) != 1:
        raise ValueError(f"mutation target not unique in {scope}: {old!r}")
    out = src[:start] + block.replace(old, new, 1) + src[end:]
    if out == src:
        raise ValueError("mutation left the source unchanged")
    return out


def c2_python():
    """Independent route: expand (1 - 4 th) L_n(th)^2 = sum_j b_j th^j and use
    Integral_0^1 th^j (1 - th)^5 d th = j! 5! / (j + 6)! (Beta function)."""
    def mul(p, q):
        out = [Fraction(0)] * (len(p) + len(q) - 1)
        for i, x in enumerate(p):
            for j, y in enumerate(q):
                out[i + j] += x * y
        return out

    values = {}
    for n in range(1, 5):
        lag = [Fraction(1)]
        for k in range(1, n):
            lag = mul(lag, [Fraction(k), Fraction(-n)])
        lag = [x / math.factorial(n) for x in lag]
        poly = mul([Fraction(1), Fraction(-4)], mul(lag, lag))
        total = sum(
            b * Fraction(math.factorial(j) * math.factorial(5), math.factorial(j + 6))
            for j, b in enumerate(poly)
        )
        values[n] = 2 * total
    return values


def banned_hits(texts):
    token = (chr(111) + chr(114) + chr(120)).lower()
    return sum(text.lower().count(token) for text in texts)


def build():
    if not LEAN.is_file():
        raise RuntimeError("Lean 4.36.0 toolchain binary not found")
    rc, version = run_lean(["--version"])
    version = version.strip()
    if rc != 0 or not version.startswith("Lean (version 4.36.0,"):
        raise RuntimeError("expected Lean 4.36.0, got: " + version)

    src = SOURCE.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    forbidden = {key: len(re.findall(pat, src, re.M)) for key, pat in FORBIDDEN.items()}

    t0 = time.monotonic()
    rc, out = run_lean(["-j1", str(SOURCE)])
    compile_seconds = time.monotonic() - t0
    warnings = sum(1 for line in out.splitlines() if "warning" in line.lower())
    errors = sum(1 for line in out.splitlines() if "error" in line.lower())
    sorry_count = forbidden["sorry"] + out.count("declaration uses 'sorry'")
    compile_clean = rc == 0 and out.strip() == ""

    driver = src.rstrip("\n") + "\n\n" + "".join(
        f"#print axioms {NAMESPACE}.{n}\n" for n in names
    )
    rc_ax, out_ax = run_lean(["-j1", "--stdin"], driver)
    axioms = {}
    for match in re.finditer(r"'" + NAMESPACE + r"\.(\w+)' depends on axioms: \[([^\]]*)\]", out_ax):
        axioms[match.group(1)] = sorted(a.strip() for a in match.group(2).split(",") if a.strip())
    for match in re.finditer(r"'" + NAMESPACE + r"\.(\w+)' does not depend on any axioms", out_ax):
        axioms[match.group(1)] = []
    axioms_complete = rc_ax == 0 and set(axioms) == set(names)
    standard_only = axioms_complete and all(set(v) <= STANDARD_AXIOMS for v in axioms.values())

    mutation_rows = []
    killed = 0
    t1 = time.monotonic()
    for theorem, scope, old, new, desc in MUTATIONS:
        rc_m, out_m = run_lean(["-j1", "--stdin"], mutate(src, scope, old, new))
        dead = rc_m != 0 and "error" in out_m
        killed += int(dead)
        mutation_rows.append({"theorem": theorem, "scope": scope, "description": desc, "killed": dead})
    mutation_seconds = time.monotonic() - t1
    covered = {row["theorem"] for row in mutation_rows}
    unknown_targets = sorted(covered - set(names))

    py_c2 = c2_python()
    lean_c2 = {
        int(m.group(1)): Fraction(int(m.group(2)), int(m.group(3)))
        for m in re.finditer(r"^theorem c2_\w+ : c2 (\d+) = (\d+) / (\d+) :=", src, re.M)
    }
    c2_match = set(lean_c2) == set(py_c2) and all(lean_c2[n] == py_c2[n] for n in py_c2)

    record = {
        "lean_version": version,
        "source": "lean/Wave50Audit.lean",
        "source_sha256": hashlib.sha256(src.encode()).hexdigest(),
        "pure_init": forbidden["import"] == 0,
        "forbidden_hits": forbidden,
        "compile_exit_code": rc,
        "compile_clean": compile_clean,
        "compile_errors": errors,
        "theorems": len(names),
        "theorem_names": names,
        "sorry_count": sorry_count,
        "warnings": warnings,
        "axioms_by_theorem": axioms,
        "axioms_complete": axioms_complete,
        "axioms_standard_only": standard_only,
        "mutations": mutation_rows,
        "mutations_total": len(mutation_rows),
        "mutations_killed": killed,
        "theorems_without_mutation": sorted(set(names) - covered),
        "mutation_targets_unknown": unknown_targets,
        "c2_python_check": {
            "method": "Fraction expansion with Beta(j + 1, 6) moments",
            "values": {str(n): f"{v.numerator}/{v.denominator}" for n, v in sorted(py_c2.items())},
            "lean_statements": {str(n): f"{v.numerator}/{v.denominator}" for n, v in sorted(lean_c2.items())},
            "matches_lean": c2_match,
        },
    }
    record["banned_token_hits"] = banned_hits(
        [p.read_text() for p in SELF_FILES if p.is_file()] + [json.dumps(record, sort_keys=True)]
    )
    record["ok"] = bool(
        compile_clean
        and warnings == 0
        and sorry_count == 0
        and all(v == 0 for v in forbidden.values())
        and len(names) >= 12
        and len(set(names)) == len(names)
        and standard_only
        and killed == len(mutation_rows)
        and not record["theorems_without_mutation"]
        and not unknown_targets
        and c2_match
        and record["banned_token_hits"] == 0
    )
    timing = {"compile_seconds": round(compile_seconds, 2), "mutation_seconds": round(mutation_seconds, 2)}
    return record, timing


def main(argv):
    check_mode = "--check" in argv[1:]
    record, timing = build()
    text = json.dumps(record, indent=1, sort_keys=True) + "\n"
    status = "ok" if record["ok"] else "FAILED"
    print(
        f"lean_check {status}: {record['theorems']} theorems, "
        f"{record['mutations_killed']}/{record['mutations_total']} mutants killed, "
        f"axioms standard only = {record['axioms_standard_only']}, "
        f"c2 match = {record['c2_python_check']['matches_lean']}"
    )
    print(f"timing (not recorded): {json.dumps(timing, sort_keys=True)}", file=sys.stderr)
    if check_mode:
        committed = RECORD.read_bytes() if RECORD.is_file() else b""
        if committed != text.encode():
            print("lean_check --check: record differs from results/lean_check.json", file=sys.stderr)
            return 1
        print("lean_check --check: record identical")
    else:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(text)
    return 0 if record["ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
