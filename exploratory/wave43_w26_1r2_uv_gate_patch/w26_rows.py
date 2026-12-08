"""Replay W26-1R's own guard rows (21) and subnormal rows (8) against the patched gate.

The rows come from m1_gate_checks.guard_cases() and subnormal_checks() at 2d7ad976, imported
read-only from the W26-1R lane (python-flint, sympy and mpmath are needed for that import).  The
pass rule is W26-1R's without its timing condition: the status and the error code must match.  One
expectation changes, as pre-registered in design_gate.json: product_at_guard_edge (beta = g_3 = 1e150)
must now be FAIL_CLOSED_INVALID with term_magnitude_guard, because beta^2 = |beta g3| = 1e300.
The independent contract oracle must agree with every expected status, and every in-contract row (the
admitted guard rows and the eight subnormal inputs, rebuilt from the same literals) must give the
pinned W26-1R gate's response exactly.

    python w26_rows.py          write results/w26_rows.json
    python w26_rows.py --check  exit 1 if the record differs from the committed copy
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

import contract_oracle as CO  # noqa: E402
import w43_common as W  # noqa: E402

OUT = W.RESULTS / "w26_rows.json"
INV = "FAIL_CLOSED_INVALID"
SUBNORMAL_EPS = (5e-324, 1e-320, 2.2250738585072014e-308, 1e-300)   # m1_gate_checks.subnormal_checks literals
SUBNORMAL_G2 = ((0, "ADMISSIBLE"), (-1e6, "REJECT_SINGLE_CHANNEL"))


def build() -> dict[str, Any]:
    gate = W.load_strict_json(W.LANE / "design_gate.json")
    change = gate["case_sets"]["w26_1r_rows"]["pre_registered_expectation_change"]
    P = W.load_patched_gate()
    sys.path.insert(0, str(W.W29_LANE))
    import m1_gate_checks as M29  # noqa: PLC0415 - the W26-1R lane, read-only
    M_P_default = Q(W.load_strict_json(W.RESULTS / "gate_bounds.json")["M_P_GeV_default"])

    def differential(params: Any, resp: dict[str, Any]) -> bool | None:
        v = CO.validate(params, M_P_default)
        if not v["valid"]:
            return None
        return W.canonical(M29.G.evaluate_uv_vacuum(dict(v["snapshot"]))) == W.canonical(resp)

    rows = []
    for name, params, expected, code in M29.guard_cases():
        w26_expected = expected
        if name in change:
            expected, code = change[name]["patched_expected"], change[name]["patched_error_code"]
        resp = P.evaluate_uv_vacuum(params)
        errors = resp["validation_errors"]
        ok = (resp["status"] == expected and W.is_strict_json(resp) and "statement" in resp["finite_ir_corridor"]
              and (code is None or any(code in e for e in errors)) and not any(e.startswith("internal_error") for e in errors))
        oracle_valid = CO.validate(params, M_P_default)["valid"]
        rows.append({"case": name, "w26_1r_expected": w26_expected, "expected": expected, "status": resp["status"],
                     "errors": errors[:3], "oracle_valid": oracle_valid,
                     "oracle_agrees": oracle_valid is (expected != INV), "differential_identical": differential(params, resp),
                     "passed": bool(ok)})
    base = dict(M_s=10 ** 4, M_KK=10 ** 5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units="dimensionless_M")
    sub_diff = []
    for eps in SUBNORMAL_EPS:
        for g2, expected in SUBNORMAL_G2:
            params = base | {"m_IR_over_M": eps, "g_2": g2}
            resp = P.evaluate_uv_vacuum(params)
            sub_diff.append({"m_IR_over_M": repr(eps), "g_2": g2, "expected": expected, "status": resp["status"],
                             "differential_identical": differential(params, resp)})
    saved = M29.G
    M29.G = P
    try:
        sub = M29.subnormal_checks()
    finally:
        M29.G = saved
    changed = [r["case"] for r in rows if r["w26_1r_expected"] != r["expected"]]
    in_contract = [r["differential_identical"] for r in rows if r["differential_identical"] is not None] + \
        [r["differential_identical"] for r in sub_diff]
    checks = {
        "P.w26_1r_guard_and_subnormal_rows": (len(rows) == 21 and all(r["passed"] for r in rows)
                                              and len(sub["rows"]) == 8 and sub["all_passed"] is True
                                              and changed == sorted(change)),
        "w26_rows_oracle_agrees_with_expected": all(r["oracle_agrees"] for r in rows),
        "w26_rows_differential_identical": len(in_contract) == 3 + 8 and all(in_contract),
        "w26_rows_no_internal_error": all(not any(e.startswith("internal_error") for e in r["errors"]) for r in rows),
    }
    return {"source": f"{W.W29_REL}/m1_gate_checks.py at {W.TARGET_COMMIT}", "guard_rows": rows,
            "guard_rows_passed": sum(r["passed"] for r in rows), "expectation_changed": changed,
            "subnormal": sub, "subnormal_differential": sub_diff,
            "in_contract_rows": len(in_contract), "in_contract_identical": sum(in_contract), "checks": checks}


def main(argv: list[str]) -> int:
    doc = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("w26_rows --check:", "identical" if same else "DIFFERS")
        return 0 if same and all(doc["checks"].values()) else 1
    W.write_json(OUT, doc)
    print(f"W26-1R guard rows {doc['guard_rows_passed']}/21 (changed: {doc['expectation_changed']}); "
          f"subnormal {sum(r['passed'] for r in doc['subnormal']['rows'])}/8")
    for k, v in doc["checks"].items():
        print(f"{k}: {v}")
    return 0 if all(doc["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
