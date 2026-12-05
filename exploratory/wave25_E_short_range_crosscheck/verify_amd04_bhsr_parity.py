"""Independent check of the BHSR 7887dd4 parity claim in the E-Matrix at 8261930 (AMD-03/04).

Read-only. The classifier is read from git at 8261930 and hashed before it runs. The gate is the
E-Axiverse-fa design gate in the scratch artifacts, and its digest is compared with the git blob
at 7887dd4. Checks:

1. Gate identity. The scratch gate's SHA-256 equals the 7887dd4 blob.
2. Fixture parity. The nine synthetic_reachability_fixtures are decoded exactly and run through
   evaluate_axiverse_7887dd4_bundle. Each is compared on the fields the gate fixes: the three
   sub-verdicts, the overall status, and dmradio_gut_target where the gate sets it. The
   comparison here is written independently of reproduce.py.
3. Mutation control. One expectation flipped in memory must be reported as a failure.
4. Precision scope. The same fixtures decoded as binary64 are run too. Identical results mean
   these fixtures do not test precision. They sit far from every decision boundary.
5. Pinned constants. The classifier's AXIVERSE_7887DD4 tables are compared with the gate's
   values by exact Decimal equality. binary64 comparison is not used.

Usage: python3 -I -B verify_amd04_bhsr_parity.py
Exit 0 when checks 1, 2, 3 and 5 hold.
"""

from __future__ import annotations

import copy
import hashlib
import subprocess
import sys
import types
from decimal import Decimal
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
GATE_REL = "wave25-E-axiverse-fa-superradiance-2026-12-04/design_gate.json"
GATE_COMMIT = "7887dd4"
GATE_GIT = "exploratory/wave25_E_axiverse_fa_superradiance/design_gate.json"
COMMIT = "8261930"
MATRIX = "exploratory/wave25_E_link4_inverse_filter_matrix"
CLASSIFIER = f"{MATRIX}/classifier.py"
CLASSIFIER_SHA256 = "e18b9e9fbafd1da21d7cff85665ca66bda8b5eea07300df21871fd11d8583354"
EXPECTED_FIXTURES = 9


def git_show(commit: str, path: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{path}"],
        check=True,
        capture_output=True,
    ).stdout


def load_classifier():
    source = git_show(COMMIT, CLASSIFIER)
    if hashlib.sha256(source).hexdigest() != CLASSIFIER_SHA256:
        raise ValueError(f"{COMMIT}:{CLASSIFIER} differs from the pinned version")
    name = f"amd04_bhsr_classifier_{COMMIT}"
    module = types.ModuleType(name)
    module.__file__ = f"{COMMIT}:{CLASSIFIER}"
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


def _dec(value) -> Decimal:
    if isinstance(value, Decimal):
        return value
    if isinstance(value, int):
        return Decimal(value)
    return Decimal(repr(float(value)))  # the shortest decimal that round-trips binary64


def exact_equal(a, b) -> bool:
    """Exact comparison: numbers as Decimal, strings and bools by value and type."""
    if isinstance(a, bool) or isinstance(b, bool):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float, Decimal)) and isinstance(b, (int, float, Decimal)):
        return _dec(a) == _dec(b)
    if a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return a == b
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(exact_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(exact_equal(a[k], b[k]) for k in a)
    return False


def fixture_ok(out: dict, exp: dict) -> bool:
    ok = (
        out["sub_verdicts"]["bhsr"] == exp["bhsr"]
        and out["sub_verdicts"]["qcd_cooling"] == exp["qcd_cooling"]
        and out["sub_verdicts"]["ula_structure"] == exp["ula_structure"]
        and out["raw_7887dd4_overall_status"] == exp["overall_status"]
    )
    if "dmradio_gut_target" in exp:
        ok = ok and out["dmradio_gut_target"] is exp["dmradio_gut_target"]
    return ok


def run_fixtures(module, gate: dict) -> list[dict]:
    rows = []
    for fix in gate["synthetic_reachability_fixtures"]:
        out = module.evaluate_axiverse_7887dd4_bundle(fix["candidate"])
        rows.append(
            {
                "id": fix["id"],
                "ok": fixture_ok(out, fix["expected"]),
                "overall": out["raw_7887dd4_overall_status"],
                "sub": dict(out["sub_verdicts"]),
            }
        )
    return rows


def constant_mismatches(module, gate: dict) -> tuple[int, list[str]]:
    src = gate["primary_sources"]
    checks: list[tuple[str, bool]] = []
    for k, v in module.AXIVERSE_7887DD4_CONSTANTS.items():
        checks.append((f"physical_constants.{k}", exact_equal(gate["physical_constants"][k], v)))
    for k, v in module.AXIVERSE_7887DD4_BHSR_RULES.items():
        checks.append((f"bhsr_physics_rules.{k}", exact_equal(src["bhsr_physics_rules"][k], v)))
    for bh, vals in module.AXIVERSE_7887DD4_BH_CATALOG.items():
        for fk, fv in vals.items():
            checks.append(
                (f"bhsr_stellar_catalog.{bh}.{fk}", exact_equal(src["bhsr_stellar_catalog"][bh][fk], fv))
            )
    for k, v in module.AXIVERSE_7887DD4_QCD.items():
        checks.append((f"qcd_axion_corridor.{k}", exact_equal(src["qcd_axion_corridor"][k], v)))
    for k, v in module.AXIVERSE_7887DD4_ULA.items():
        checks.append((f"ula_structure_corridor.{k}", exact_equal(src["ula_structure_corridor"][k], v)))
    bad = [name for name, ok in checks if not ok]
    return len(checks), bad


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
    scratch_bytes = (ARTIFACTS / GATE_REL).read_bytes()
    blob_bytes = git_show(GATE_COMMIT, GATE_GIT)
    identity_ok = hashlib.sha256(scratch_bytes).hexdigest() == hashlib.sha256(blob_bytes).hexdigest()
    print(f"1. gate identity: scratch SHA-256 equals the {GATE_COMMIT} blob: {identity_ok}")

    gate = module.loads_strict_json_decimal(scratch_bytes.decode("utf-8"))
    rows = run_fixtures(module, gate)
    passed = sum(row["ok"] for row in rows)
    print(f"2. fixture parity (exact Decimal decode): {passed}/{len(rows)}")
    for row in rows:
        print(
            f"   {row['id']:40s} {'yes' if row['ok'] else 'NO':3s} "
            f"overall={row['overall']:24s} sub={row['sub']}"
        )
    parity_ok = passed == EXPECTED_FIXTURES and len(rows) == EXPECTED_FIXTURES

    mutant = copy.deepcopy(gate)
    flipped = mutant["synthetic_reachability_fixtures"][0]
    flipped["expected"]["overall_status"] = "OPEN"
    mutant_rows = run_fixtures(module, mutant)
    caught = sum(not row["ok"] for row in mutant_rows)
    mutation_ok = caught == 1
    print(f"3. mutation control (one expectation flipped in memory): failures reported {caught}")

    float_gate = module.loads_strict_json(scratch_bytes.decode("utf-8"))
    float_rows = run_fixtures(module, float_gate)
    same = [(a["ok"], a["overall"], a["sub"]) for a in rows] == [
        (b["ok"], b["overall"], b["sub"]) for b in float_rows
    ]
    print(f"4. precision scope: binary64 decode gives the same fixture results: {same}")

    total, bad = constant_mismatches(module, gate)
    constants_ok = not bad
    print(f"5. pinned constants (exact Decimal): {total - len(bad)}/{total} equal; mismatches: {bad or 'none'}")

    verdict_ok = identity_ok and parity_ok and mutation_ok and constants_ok
    if verdict_ok:
        print(f"BHSR 7887dd4 PARITY REPRODUCES at {COMMIT}: {passed}/{len(rows)} fixtures, independently compared.")
    else:
        print(f"BHSR 7887dd4 PARITY DOES NOT ALL REPRODUCE at {COMMIT} (see rows above).")
    return 0 if verdict_ok else 1


if __name__ == "__main__":
    sys.exit(main())
