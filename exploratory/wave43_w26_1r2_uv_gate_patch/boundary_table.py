"""Run the pre-registered boundary table (design_gate.json, case_sets.boundary_table) on the patched gate.

For every row the patched gate must give the frozen expected status and error codes, a strict-JSON
response, a corridor evaluated iff the input is admitted, and no internal_error.  The independent
contract oracle must agree with the row's validity, and for an admitted row the patched response must
equal the pinned W26-1R gate's response on a plain-dict copy of the stored items.  The pinned gate's
own behaviour on every row is recorded for comparison.

    python boundary_table.py          write results/boundary_table.json
    python boundary_table.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import adversarial as A  # noqa: E402
import contract_oracle as CO  # noqa: E402
import w43_common as W  # noqa: E402

OUT = W.RESULTS / "boundary_table.json"
INV = "FAIL_CLOSED_INVALID"


def evaluate_row(P: Any, O: Any, row: dict[str, Any], M_P_default: Q) -> dict[str, Any]:
    """One row on gate module P (the patched gate, or a mutant in mutants.py); O is the pinned gate."""
    params = A.build(row["params"])
    try:
        resp = P.evaluate_uv_vacuum(params)
        escaped = None
    except Exception as exc:  # noqa: BLE001 - recorded as a failure
        resp, escaped = {}, A.type_name(exc)
    status = resp.get("status", "EXCEPTION")
    errors = resp.get("validation_errors", [])
    corridor = resp.get("finite_ir_corridor", {})
    verdict_oracle = CO.validate(params, M_P_default)
    try:
        orig = O.evaluate_uv_vacuum(params)
        orig_status = orig["status"]
    except Exception as exc:  # noqa: BLE001 - the pinned gate's crash is part of the record
        orig, orig_status = None, "EXCEPTION:" + A.type_name(exc)
    differential = None
    if verdict_oracle["valid"]:
        plain = O.evaluate_uv_vacuum(dict(verdict_oracle["snapshot"]))
        differential = W.canonical(plain) == W.canonical(resp) if escaped is None else False
    ok = {
        "status": status == row["expected_status"],
        "error_codes": all(any(s in e for e in errors) for s in row["expected_error_substrings"]),
        "strict_json": escaped is None and W.is_strict_json(resp),
        "corridor": (isinstance(corridor, dict) and bool(corridor.get("statement"))
                     and corridor.get("evaluated") is (status != INV)),
        "no_internal_error": escaped is None and not any(e.startswith("internal_error") for e in errors),
        "oracle_agrees": verdict_oracle["valid"] is (row["expected_status"] != INV),
        "differential": differential is not False,
    }
    return {
        "id": row["id"], "clause": row["clause"], "expected_status": row["expected_status"],
        "patched_status": status, "patched_errors": errors[:4], "pinned_gate_status": orig_status,
        "oracle_valid": verdict_oracle["valid"], "oracle_reasons": verdict_oracle["reasons"][:3],
        "differential_identical": differential, "exception": escaped, "checks": ok, "passed": all(ok.values()),
    }


def run_rows() -> dict[str, Any]:
    gate = W.load_strict_json(W.LANE / "design_gate.json")
    rows = gate["case_sets"]["boundary_table"]["rows"]
    P = W.load_patched_gate()
    O = W.load_original_gate()
    M_P_default = Q(W.load_strict_json(W.LANE / "results" / "gate_bounds.json")["M_P_GeV_default"])
    out = [evaluate_row(P, O, row, M_P_default) for row in rows]
    passed = sum(r["passed"] for r in out)
    changed = [r["id"] for r in out if r["pinned_gate_status"] != r["patched_status"]]
    by_clause: dict[str, list[int]] = {}
    for r in out:
        by_clause.setdefault(r["clause"], [0, 0])
        by_clause[r["clause"]][0] += 1
        by_clause[r["clause"]][1] += int(r["passed"])
    x_rows = [r for r in out if r["id"].startswith("X")]
    return {
        "rows": out, "total": len(out), "passed": passed,
        "by_clause_total_passed": by_clause,
        "rows_where_pinned_gate_differs": changed,
        "admitted_rows_differential_identical": sum(1 for r in out if r["differential_identical"] is True),
        "admitted_rows": sum(1 for r in out if r["oracle_valid"]),
        "checks": {
            "P.contract_boundary_table": passed == len(out) == gate["case_sets"]["boundary_table"]["count"],
            "x_rows_pass": len(x_rows) == 4 and all(r["passed"] for r in x_rows),
        },
    }


def main(argv: list[str]) -> int:
    doc = run_rows()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("boundary_table --check:", "identical" if same else "DIFFERS")
        return 0 if same and all(doc["checks"].values()) else 1
    W.write_json(OUT, doc)
    for r in doc["rows"]:
        if not r["passed"]:
            print("FAIL", r["id"], r["patched_status"], r["patched_errors"], r["checks"])
    print(f"boundary table {doc['passed']}/{doc['total']}; pinned gate differs on {len(doc['rows_where_pinned_gate_differs'])} "
          f"rows; admitted rows identical {doc['admitted_rows_differential_identical']}/{doc['admitted_rows']}")
    return 0 if all(doc["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
