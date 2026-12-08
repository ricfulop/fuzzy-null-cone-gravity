"""Reverted-fix mutants (design_gate.json, reverted_fix_mutants): is each one detected?

Each mutant is a copy of the patched gate with one textual change (every replaced text must occur
exactly the stated number of times), written with a copy of results/gate_bounds.json into a
temporary directory.  Detection follows the frozen rule literally:
  * M1-M4 must fail every listed X26-1R case under X26-1R's own probe (uv_probe.probe at 0d7f53e0,
    its pass flag, isolated `python -I -B` children);
  * M5 must fail every listed boundary-table row under boundary_table.evaluate_row.
For information each mutant also runs on all 75 boundary-table rows and on X26-1R's full case
list; the cases it fails there are recorded, but they do not enter the frozen check.

    python mutants.py          write results/mutants.json
    python mutants.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import ast
import shutil
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import boundary_table as BT  # noqa: E402
import replay_x26 as RX  # noqa: E402
import w43_common as W  # noqa: E402

OUT = W.RESULTS / "mutants.json"

PINNED_SHORT = '''def _short(value: Any) -> str:
    text = repr(value)
    return text if len(text) <= 40 else text[:37] + "..."
'''

WRAPPER = '''    try:
        return _evaluate(params, bounds, lane_dir)
    except Exception as exc:  # noqa: BLE001 - W43 patch: fail closed on anything unexpected
        reasons = [f"internal_error:{_type_name(exc)}"]
        try:
            return _invalid_response(reasons, bounds)
        except Exception:  # noqa: BLE001 - caller-supplied bounds without a usable sha256
            return _invalid_response(reasons)
'''

# name -> list of (old text, new text, expected occurrences)
EDITS: dict[str, list[tuple[str, str, int]]] = {
    "M1_term_comparator_gt": [
        ("abs(v) >= TERM_MAGNITUDE_MAX", "abs(v) > TERM_MAGNITUDE_MAX", 2),
    ],
    "M2_length_after_trim": [
        ('''        if len(value) > MAX_STRING_LENGTH:  # W43 patch: the raw length, before trimming
            return None, "string_too_long"
        text = value.strip()
        if not text:
            return None, "empty_string"
''', '''        text = value.strip()
        if not text:
            return None, "empty_string"
        if len(text) > MAX_STRING_LENGTH:
            return None, "string_too_long"
''', 1),
    ],
    "M3_plain_repr": [],          # the whole _short definition is replaced by the pinned one (below)
    "M4_input_comparator_ge": [
        ("    if abs(q) > INPUT_MAGNITUDE_MAX:\n", "    if abs(q) >= INPUT_MAGNITUDE_MAX:\n", 1),
    ],
    "M5_no_snapshot_no_wrapper": [
        ("    if not issubclass(type(params), dict):  # W43 patch: the real type, not a spoofed __class__\n",
         "    if not isinstance(params, dict):\n", 1),
        ("    for k, v in dict.items(params):  # W43 patch: stored items, read once, no overridden method\n",
         "    for k, v in params.items():\n", 1),
        (WRAPPER, "    return _evaluate(params, bounds, lane_dir)\n", 1),
    ],
}


def mutate(source: str, name: str) -> str:
    out = source
    for old, new, count in EDITS[name]:
        if out.count(old) != count:
            raise RuntimeError(f"{name}: expected {count} occurrence(s) of an edit anchor, found {out.count(old)}")
        out = out.replace(old, new)
    if name == "M3_plain_repr":
        tree = ast.parse(out)
        node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_short")
        lines = out.splitlines(keepends=True)
        out = "".join(lines[:node.lineno - 1]) + PINNED_SHORT + "".join(lines[node.end_lineno:])
    if out == source:
        raise RuntimeError(f"{name}: no change")
    ast.parse(out)
    return out


def run_mutant(name: str, spec: dict[str, Any], rows: list[dict[str, Any]], O: Any, M_P_default: Q,
               source: str) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as tmp:
        lane = Path(tmp)
        (lane / "results").mkdir()
        shutil.copyfile(W.RESULTS / "gate_bounds.json", lane / "results" / "gate_bounds.json")
        text = mutate(source, name)
        (lane / "uv_eft_gate.py").write_text(text, encoding="utf-8")
        probe = RX.run_x26_probe(lane)
        mod = W.load_patched_gate(lane / "uv_eft_gate.py", name=f"w43_mutant_{name}")
        table = [BT.evaluate_row(mod, O, row, M_P_default) for row in rows]
        sys.modules.pop(f"w43_mutant_{name}", None)
    x26 = {r["case"]: r["pass"] for r in probe["historical"] + probe["new"]}
    table_pass = {r["id"]: r["passed"] for r in table}
    listed_x26 = spec.get("must_fail_x26_1r", [])
    listed_rows = spec.get("must_fail_boundary_rows", [])
    listed = {**{c: (not x26[c]) for c in listed_x26}, **{c: (not table_pass[c]) for c in listed_rows}}
    return {
        "change": spec["change"],
        "mutant_sha256": W.sha256_bytes(text.encode("utf-8")),
        "listed_cases_failed": listed,
        "detected": bool(listed) and all(listed.values()),
        "harness": "X26-1R probe" if listed_x26 else "boundary table",
        "x26_probe_failed_cases": sorted(c for c, ok in x26.items() if not ok),
        "x26_probe_total": len(x26),
        "boundary_rows_failed": sorted(i for i, ok in table_pass.items() if not ok),
        "boundary_rows_total": len(table_pass),
        "detected_by_any_harness": bool([c for c, ok in x26.items() if not ok] + [i for i, ok in table_pass.items() if not ok]),
    }


def build() -> dict[str, Any]:
    gate = W.load_strict_json(W.LANE / "design_gate.json")
    specs = gate["reverted_fix_mutants"]["mutants"]
    rows = gate["case_sets"]["boundary_table"]["rows"]
    O = W.load_original_gate()
    M_P_default = Q(W.load_strict_json(W.RESULTS / "gate_bounds.json")["M_P_GeV_default"])
    source = W.PATCHED_GATE.read_text(encoding="utf-8")
    if sorted(specs) != sorted(EDITS):
        raise RuntimeError("mutant names differ from the design gate")
    results = {name: run_mutant(name, specs[name], rows, O, M_P_default, source) for name in sorted(specs)}
    return {
        "rule": gate["reverted_fix_mutants"]["rule"],
        "patched_gate_sha256": W.sha256_file(W.PATCHED_GATE),
        "mutants": results,
        "surviving_under_frozen_rule": [n for n, r in results.items() if not r["detected"]],
        "checks": {"P.reverted_fix_mutants_detected": all(r["detected"] for r in results.values())},
    }


def main(argv: list[str]) -> int:
    doc = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("mutants --check:", "identical" if same else "DIFFERS")
        return 0 if same else 1
    W.write_json(OUT, doc)
    for name, r in doc["mutants"].items():
        print(f"{name}: detected={r['detected']} listed={r['listed_cases_failed']} "
              f"x26_failed={r['x26_probe_failed_cases'][:6]} rows_failed={r['boundary_rows_failed'][:8]}")
    print("P.reverted_fix_mutants_detected:", doc["checks"]["P.reverted_fix_mutants_detected"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
