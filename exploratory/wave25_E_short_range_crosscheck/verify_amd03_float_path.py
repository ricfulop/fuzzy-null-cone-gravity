"""Check calcite's AMD-03 intake claim (#1021) at voxel's Link 4 matrix commit 753a0aa.

Read-only. The matrix's classifier and its survival-matrix manifest are read from git, and
the classifier is hashed before it runs. The sibling files are read from the scratch
artifacts and hashed against the manifest. Three checks:

1. Loader. The AST of reproduce.py at 753a0aa lists each strict-JSON call inside build_all
   with its keyword arguments. A call without parse_float=Decimal decodes every float
   literal as binary64.
2. Probes. Calcite's two inputs and one exact control are decoded three ways: the float
   default that build_all uses, an exact Decimal decode feeding the same classifier, and
   the raw helper classify_short_range_gravity_json. The float path passes the decoded
   coordinates with matched=True, the Lee construction and harmonics=True, as the
   gravity replays in reproduce.py do.
3. Scope. Every float literal in the ingested sibling files is compared with the value the
   classifier would read from it, Decimal(repr(float(x))), against the exact x. A mismatch
   is a float collapse. Collapses are listed by path, so the reader can see which of them
   sit on the short-range box inputs.

Usage: python3 -I -B verify_amd03_float_path.py
Exit 0 when the loader, the probe outcomes and the sibling digests all hold; exit 1 otherwise.
"""

from __future__ import annotations

import ast
import hashlib
import json
import re
import subprocess
import sys
import types
from decimal import Decimal
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
COMMIT = "753a0aa"
MATRIX = "exploratory/wave25_E_link4_inverse_filter_matrix"
CLASSIFIER = f"{MATRIX}/classifier.py"
CLASSIFIER_SHA256 = "c40e954aa320b9d4234e446411d5979b8127105580c5cf54ea6c764703e2fd55"
REPRODUCE = f"{MATRIX}/reproduce.py"
SURVIVAL = f"{MATRIX}/results/survival_matrix.json"

EXCLUDED = "EXCLUDED"
UNRESOLVED = "UNRESOLVED"
OPEN = "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"

# (id, JSON text, exact outcome, outcome the float path gives as calcite reports it)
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

# Box-input fields, matched anywhere in a path. A flag only; the reader decides the scope.
BOX_FIELD = re.compile(r"alpha|range_um|lambda_um|compton_wavelength_um|signed_strength_over_GN")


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
    name = f"amd03_classifier_{COMMIT}"
    module = types.ModuleType(name)
    module.__file__ = f"{COMMIT}:{CLASSIFIER}"
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


DECODE_CALLS = {
    "loads_strict_json",
    "load_strict_json",
    "loads_strict_json_decimal",
    "load_strict_json_decimal",
}


def loader_calls(reproduce_source: str) -> list[tuple[int, str, list[str]]]:
    """Every JSON decode call inside build_all: (line, function name, keyword names)."""
    tree = ast.parse(reproduce_source)
    build = next(
        node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "build_all"
    )
    calls = []
    for node in ast.walk(build):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if node.func.attr in DECODE_CALLS:
                calls.append((node.lineno, node.func.attr, sorted(k.arg for k in node.keywords)))
    return sorted(calls)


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


def _outcome(module, alpha, lam) -> str:
    a_lo, a_hi = alpha
    l_lo, l_hi = lam
    return module.classify_short_range_gravity(
        a_lo, a_hi, l_lo, l_hi, True, module.LEE_CONSTRUCTION_ID, True
    )["status"]


def outcome_float(module, text: str) -> str:
    """The float path: build_all's decode, then the exact classifier on the parsed coordinates."""
    payload = module.loads_strict_json(text)
    return _outcome(module, payload["alpha"], payload["range_um"])


def outcome_decimal_parse(module, text: str) -> str:
    """The same classifier, fed by an exact Decimal decode of the same text."""
    payload = module.loads_strict_json(text, parse_float=Decimal)
    return _outcome(module, payload["alpha"], payload["range_um"])


def outcome_raw(module, text: str) -> str:
    return module.classify_short_range_gravity_json(text)["status"]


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
    """True when the classifier would read a different number from this literal.

    classify_short_range_gravity converts a float with Decimal(str(value)), so the value it
    sees is Decimal(repr(float(x))).
    """
    return Decimal(repr(float(number))) != number


def scan_sibling(module, rel: str) -> dict:
    raw = (ARTIFACTS / rel).read_bytes()
    data = module.loads_strict_json(raw.decode("utf-8"), parse_float=Decimal)
    literals = list(walk_decimals(data))
    hits = [(path, number) for path, number in literals if collapses(number)]
    return {
        "path": rel,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "float_literals": len(literals),
        "collapsed": hits,
    }


def main() -> int:
    module = load_classifier()
    reproduce_source = git_show(REPRODUCE).decode("utf-8")
    manifest = json.loads(git_show(SURVIVAL))["ingested_artifacts"]
    rel_paths = ingested_paths(reproduce_source)

    calls = loader_calls(reproduce_source)
    float_default = bool(calls) and all(
        name == "loads_strict_json" and "parse_float" not in keywords for _, name, keywords in calls
    )
    print(f"build_all strict-JSON calls at {COMMIT}: {calls}")
    print(f"sibling loader is float-default: {float_default}")
    print()

    print(f"{'probe':42s} {'float (build_all)':20s} {'decimal parse':36s} {'raw helper':36s} ok")
    probes_ok = True
    for probe_id, text, exact, claimed_float in PROBES:
        got_float = outcome_float(module, text)
        got_decimal = outcome_decimal_parse(module, text)
        got_raw = outcome_raw(module, text)
        ok = got_float == claimed_float and got_decimal == exact and got_raw == exact
        probes_ok = probes_ok and ok
        print(f"{probe_id:42s} {got_float:20s} {got_decimal:36s} {got_raw:36s} {'yes' if ok else 'NO'}")
    print()

    digests_ok = True
    stale_pins: list[str] = []
    print("ingested sibling files (digest against the matrix manifest):")
    collapse_report = []
    for key, rel in rel_paths.items():
        scan = scan_sibling(module, rel)
        entry = manifest.get(key, {})
        match = (
            entry.get("path") == rel
            and entry.get("bytes") == scan["bytes"]
            and entry.get("sha256") == scan["sha256"]
        )
        digests_ok = digests_ok and match
        if not match:
            stale_pins.append(key)
        print(
            f"  {key:28s} bytes {scan['bytes']:7d} digest {'match' if match else 'MISMATCH'} "
            f"float literals {scan['float_literals']:5d} collapsed {len(scan['collapsed'])}"
        )
        collapse_report.extend((key, path, number) for path, number in scan["collapsed"])
    print(f"manifest keys equal the ingested keys: {set(manifest) == set(rel_paths)}")
    print()

    box_hits = [item for item in collapse_report if BOX_FIELD.search(item[1])]
    print(f"float collapses in ingested sibling files: {len(collapse_report)}")
    for key, path, number in collapse_report:
        flag = "BOX-FIELD" if BOX_FIELD.search(path) else "other"
        print(f"  [{flag}] {key}: {path} = {number} (classifier reads {repr(float(number))})")
    print(f"collapses on short-range box fields: {len(box_hits)}")
    print()

    claim_ok = float_default and probes_ok
    print(f"manifest pins that no longer match the scratch inputs: {stale_pins or 'none'}")
    if claim_ok:
        print(
            f"CLAIM #1021 REPRODUCES at {COMMIT}: the sibling loader is float-default, and the "
            "float path gives EXCLUDED on both probes while the decimal parse and raw helper give "
            "OPEN and UNRESOLVED."
        )
    else:
        print(f"CLAIM #1021 DOES NOT REPRODUCE as stated at {COMMIT} (see rows above).")
    return 0 if claim_ok else 1


if __name__ == "__main__":
    sys.exit(main())
