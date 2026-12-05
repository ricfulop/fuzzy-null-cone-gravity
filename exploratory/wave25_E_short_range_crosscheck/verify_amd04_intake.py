"""Audit the AMD-04 short-range intake at voxel's E-Matrix commit 8261930 (calcite #1007, #1021).

Read-only. The classifier, the matrix's manifest and its reproduce.py are read from git, and
the classifier is hashed before it runs. The sibling files are read from the scratch
artifacts and digested against the manifest. Four checks:

1. Decode calls. Every JSON decode call in the matrix folder at 8261930 is listed with its
   file, line and parse mode. The #1021 closure needs every decode inside build_all to be
   exact (loads_strict_json_decimal, or parse_float=Decimal).
2. Probes. Calcite's two inputs and an exact control go through the production decode
   (loads_strict_json_decimal) and the raw helper classify_short_range_gravity_json. The
   float decode is shown for reference: it still collapses, which is why the loader matters.
3. Intake. Each malformed or contradictory payload must fail closed as its name says:
   conflicting aliases raise, a non-single_yukawa model is TEMPLATE_CHECK_REQUIRED, and
   malformed numbers, NaN and duplicate keys raise. An absent model with explicit match flags
   is classified on those flags. That is recorded as a scope note, not a defect.
4. Siblings. The ingested files, named by reproduce.py at 8261930, are digested against the
   matrix manifest and scanned for float collapses under the production decode.

Usage: python3 -I -B verify_amd04_intake.py
Exit 0 when checks 1 to 4 all hold; exit 1 otherwise.
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
import types
from decimal import Decimal
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
COMMIT = "8261930"
MATRIX = "exploratory/wave25_E_link4_inverse_filter_matrix"
CLASSIFIER = f"{MATRIX}/classifier.py"
CLASSIFIER_SHA256 = "e18b9e9fbafd1da21d7cff85665ca66bda8b5eea07300df21871fd11d8583354"
REPRODUCE = f"{MATRIX}/reproduce.py"
SURVIVAL = f"{MATRIX}/results/survival_matrix.json"

EXCLUDED = "EXCLUDED"
UNRESOLVED = "UNRESOLVED"
OPEN = "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
TEMPLATE = "TEMPLATE_CHECK_REQUIRED"
RAISES = "ValueError"

DECODE_NAMES = {
    "loads_strict_json",
    "load_strict_json",
    "loads_strict_json_decimal",
    "load_strict_json_decimal",
}

# (id, JSON text, exact outcome, outcome the float decode gives as calcite reports it)
PROBES = (
    (
        "control_alpha_1_lambda_50",
        '{"model": "single_yukawa", "alpha": [1, 1], "range_um": [50, 50]}',
        EXCLUDED,
        EXCLUDED,
    ),
    (
        "calcite_alpha_just_below_1_at_50um",
        '{"model": "single_yukawa", "alpha": [0.999999999999999999999, 0.999999999999999999999], '
        '"range_um": [50, 50]}',
        OPEN,
        EXCLUDED,
    ),
    (
        "calcite_lambda_just_above_100_at_alpha_1",
        '{"model": "single_yukawa", "alpha": [1, 1], "range_um": [50, 100.0000000000000000001]}',
        UNRESOLVED,
        EXCLUDED,
    ),
)

# (id, JSON text, expected: an outcome string, or RAISES for a ValueError)
INTAKE = (
    (
        "conflicting_range_and_lambda_aliases",
        '{"model": "single_yukawa", "alpha": [1, 1], "range_um": [50, 50], "lambda_um": [50, 50]}',
        RAISES,
    ),
    (
        "non_single_yukawa_model_with_match_flags",
        '{"model": "flat_circle_full_tower", "matched_single_yukawa": true, '
        '"construction": "abs_alpha+gaussian_window_2sigma", "harmonics_complete": true, '
        '"alpha": [1, 1], "range_um": [50, 50]}',
        TEMPLATE,
    ),
    (
        "absent_model_with_explicit_match_flags",
        '{"matched_single_yukawa": true, "construction": "abs_alpha+gaussian_window_2sigma", '
        '"harmonics_complete": true, "alpha": [1, 1], "range_um": [50, 50]}',
        EXCLUDED,
    ),
    ("alpha_not_a_pair", '{"model": "single_yukawa", "alpha": 1, "range_um": [50, 50]}', RAISES),
    ("lambda_nonpositive", '{"model": "single_yukawa", "alpha": [1, 1], "range_um": [-50, -50]}', RAISES),
    ("nan_token", '{"model": "single_yukawa", "alpha": [NaN, 1], "range_um": [50, 50]}', RAISES),
    (
        "duplicate_key",
        '{"model": "single_yukawa", "model": "single_yukawa", "alpha": [1, 1], "range_um": [50, 50]}',
        RAISES,
    ),
)


def git_show(path: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{COMMIT}:{path}"],
        check=True,
        capture_output=True,
    ).stdout


def load_classifier():
    source = git_show(CLASSIFIER)
    if hashlib.sha256(source).hexdigest() != CLASSIFIER_SHA256:
        raise ValueError(f"{COMMIT}:{CLASSIFIER} differs from the pinned version")
    name = f"amd04_classifier_{COMMIT}"
    module = types.ModuleType(name)
    module.__file__ = f"{COMMIT}:{CLASSIFIER}"
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


def matrix_py_files() -> list[str]:
    listing = subprocess.run(
        ["git", "-C", str(LANE), "ls-tree", "-r", "--full-tree", "--name-only", COMMIT, "--", MATRIX],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.split()
    direct = [name for name in listing if name.endswith(".py") and name.count("/") == MATRIX.count("/") + 1]
    return sorted(direct)


def _call_name(call: ast.Call) -> str | None:
    if isinstance(call.func, ast.Attribute):
        return call.func.attr
    if isinstance(call.func, ast.Name):
        return call.func.id
    return None


def _parse_mode(call: ast.Call, name: str) -> str:
    if name.endswith("_decimal"):
        return "decimal"
    for keyword in call.keywords:
        if keyword.arg == "parse_float":
            if isinstance(keyword.value, ast.Name) and keyword.value.id == "Decimal":
                return "decimal"
            return "custom"
    return "float"


def decode_calls(path: str, source: str) -> list[tuple[str, int, str, str, str]]:
    """(file, line, enclosing function, call name, parse mode) for each decode call."""
    tree = ast.parse(source)
    found = []

    def visit(node: ast.AST, enclosing: str) -> None:
        for child in ast.iter_child_nodes(node):
            scope = child.name if isinstance(child, ast.FunctionDef) else enclosing
            if isinstance(child, ast.Call):
                name = _call_name(child)
                if name in DECODE_NAMES:
                    found.append((path, child.lineno, scope, name, _parse_mode(child, name)))
            visit(child, scope)

    visit(tree, "<module>")
    return found


def ingested_paths(reproduce_source: str) -> dict[str, str]:
    tree = ast.parse(reproduce_source)
    for node in tree.body:
        if (
            isinstance(node, ast.AnnAssign)
            and isinstance(node.target, ast.Name)
            and node.target.id == "INGESTED_REL_PATHS"
        ):
            return ast.literal_eval(node.value)
    raise ValueError("INGESTED_REL_PATHS not found in reproduce.py")


def _outcome(module, payload) -> str:
    alpha = payload.get("alpha")
    lam = payload.get("range_um", payload.get("lambda_um"))
    a_lo, a_hi = alpha
    l_lo, l_hi = lam
    return module.classify_short_range_gravity(
        a_lo, a_hi, l_lo, l_hi, True, module.LEE_CONSTRUCTION_ID, True
    )["status"]


def outcome_production(module, text: str) -> str:
    """The decode the matrix uses: exact Decimal, then the same classifier."""
    return _outcome(module, module.loads_strict_json_decimal(text))


def outcome_float(module, text: str) -> str:
    """Reference only: the binary64 decode that build_all used at 753a0aa."""
    return _outcome(module, module.loads_strict_json(text))


def outcome_raw(module, text: str) -> str:
    try:
        return module.classify_short_range_gravity_json(text)["status"]
    except ValueError:
        return RAISES


def walk_decimals(value, path: str = ""):
    if isinstance(value, Decimal):
        yield path, value
    elif isinstance(value, dict):
        for key, item in value.items():
            yield from walk_decimals(item, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from walk_decimals(item, f"{path}[{index}]")


def collapses(number: Decimal) -> bool:
    return Decimal(repr(float(number))) != number


def scan_sibling(module, rel: str) -> dict:
    raw = (ARTIFACTS / rel).read_bytes()
    data = module.loads_strict_json_decimal(raw.decode("utf-8"))
    literals = list(walk_decimals(data))
    hits = [(path, number) for path, number in literals if collapses(number)]
    return {
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "float_literals": len(literals),
        "collapsed": hits,
    }


def _apply_args(argv: list[str]) -> None:
    """Optional --commit and --classifier-sha re-point the audit at another matrix commit."""
    global COMMIT, CLASSIFIER_SHA256
    if "--commit" in argv:
        COMMIT = argv[argv.index("--commit") + 1]
    if "--classifier-sha" in argv:
        CLASSIFIER_SHA256 = argv[argv.index("--classifier-sha") + 1]


def main() -> int:
    _apply_args(sys.argv[1:])
    module = load_classifier()
    reproduce_source = git_show(REPRODUCE).decode("utf-8")

    # 1. Decode calls across the matrix folder.
    all_calls = []
    for name in matrix_py_files():
        all_calls.extend(decode_calls(name, git_show(name).decode("utf-8")))
    build_all_calls = [c for c in decode_calls(REPRODUCE, reproduce_source)
                       if c[2] == "build_all"]
    build_all_exact = bool(build_all_calls) and all(c[4] == "decimal" for c in build_all_calls)
    print(f"decode calls in the matrix folder at {COMMIT}:")
    for path, line, scope, name, mode in all_calls:
        print(f"  {path}:{line} in {scope}: {name} [{mode}]")
    print(f"build_all decode calls exact: {build_all_exact} ({len(build_all_calls)} calls)")
    print()

    # 2. Probes on the production decode, the raw helper, and the float reference.
    print(f"{'probe':42s} {'production decode':36s} {'raw helper':36s} {'float (ref)':12s} ok")
    probes_ok = True
    for probe_id, text, exact, float_reference in PROBES:
        got_prod = outcome_production(module, text)
        got_raw = outcome_raw(module, text)
        got_float = outcome_float(module, text)
        ok = got_prod == exact and got_raw == exact and got_float == float_reference
        probes_ok = probes_ok and ok
        print(f"{probe_id:42s} {got_prod:36s} {got_raw:36s} {got_float:12s} {'yes' if ok else 'NO'}")
    print()

    # 3. Intake: each payload fails closed as its name says.
    intake_ok = True
    print("intake (raw helper):")
    for case_id, text, expected in INTAKE:
        got = outcome_raw(module, text)
        ok = got == expected
        intake_ok = intake_ok and ok
        print(f"  {case_id:42s} got {got:36s} want {expected:36s} {'yes' if ok else 'NO'}")
    print()

    # 4. Siblings: digests against the manifest and float collapses under the production decode.
    manifest = json.loads(git_show(SURVIVAL))["ingested_artifacts"]
    rel_paths = ingested_paths(reproduce_source)
    digests_ok = set(manifest) == set(rel_paths)
    stale_pins: list[str] = []
    collapse_total = 0
    print("ingested sibling files:")
    for key, rel in rel_paths.items():
        entry = manifest.get(key, {})
        try:
            scan = scan_sibling(module, rel)
        except FileNotFoundError:
            print(f"  {key:28s} MISSING {rel}")
            digests_ok = False
            stale_pins.append(key)
            continue
        match = (
            entry.get("path") == rel
            and entry.get("bytes") == scan["bytes"]
            and entry.get("sha256") == scan["sha256"]
        )
        digests_ok = digests_ok and match
        if not match:
            stale_pins.append(key)
        collapse_total += len(scan["collapsed"])
        print(
            f"  {key:28s} bytes {scan['bytes']:7d} digest {'match' if match else 'MISMATCH'} "
            f"literals {scan['float_literals']:5d} collapsed {len(scan['collapsed'])}"
        )
    print(f"manifest keys equal the ingested keys: {set(manifest) == set(rel_paths)}")
    print(f"float collapses under the production decode: {collapse_total}")
    print()

    verdict_ok = build_all_exact and probes_ok and intake_ok and collapse_total == 0
    print(f"manifest pins that no longer match the scratch inputs: {stale_pins or 'none'}")
    if verdict_ok:
        print(f"AMD-04 INTAKE CHECKS PASS at {COMMIT}: #1021 and #1007 hold on this commit.")
    else:
        print(f"AMD-04 INTAKE CHECKS DO NOT ALL PASS at {COMMIT} (see rows above).")
    return 0 if verdict_ok else 1


if __name__ == "__main__":
    sys.exit(main())
