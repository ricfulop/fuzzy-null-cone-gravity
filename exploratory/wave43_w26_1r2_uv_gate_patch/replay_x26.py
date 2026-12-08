"""Replay the X26-1 and X26-1R audit cases against the patched gate with the audits' own code.

  1. X26-1R's probe (uv_probe.probe at 0d7f53e0, imported read-only from its lane in a child process)
     runs its 21 historical cases and its 216 adversarial cases, each batch in an isolated
     `python -I -B` child, with this lane as the target directory (uv_eft_gate.py and
     results/gate_bounds.json).  Its own pass flag decides each case.
  2. The expected status of all 237 cases must equal the 'expected' field of X26-1R's recorded
     results/uv.json, in order; that record also gives the pinned gate's statuses.
  3. W26-1R's probe_gate.probe (2d7ad976) runs the same 21 X26-1 cases in its own isolated child.
  4. Every case of X26-1R's own lists (uv_probe.historical() and new_cases()) is evaluated again
     in-process to read the full response: no exception and no internal_error may appear, the
     independent contract oracle must agree with the expected status, and every in-contract case must
     give the pinned W26-1R gate's response exactly (plain-dict copy of the stored items).

    python replay_x26.py          write results/x26_replay.json
    python replay_x26.py --check  exit 1 if the record differs from the committed copy
"""
from __future__ import annotations

import json
import subprocess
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

OUT = W.RESULTS / "x26_replay.json"
INV = "FAIL_CLOSED_INVALID"
DISCREPANCIES = ("limits_positive_exact", "beta_squared_exact", "guard_trim_length", "direct_oversize_units")

CHILD = """
import json, sys, tempfile
sys.dont_write_bytecode = True
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import uv_probe
with tempfile.TemporaryDirectory() as tmp:
    result = uv_probe.probe(Path(sys.argv[2]), Path(tmp))
print(json.dumps(result, allow_nan=False, sort_keys=True))
"""


def run_x26_probe(target: Path) -> dict[str, Any]:
    proc = subprocess.run([sys.executable, "-B", "-c", CHILD, str(W.X26_LANE), str(target)], cwd=W.LANE,
                          env=W.child_env(), capture_output=True, text=True, check=True, timeout=3600)
    return W.loads_strict_json(proc.stdout.strip().splitlines()[-1])


def run_w26_probe_gate(gate_path: Path) -> dict[str, Any]:
    PG = W.load_by_path("w29_probe_gate", W.W29_LANE / "probe_gate.py")
    return PG.probe(gate_path, require_corridor=True)


def x26_case_lists() -> list[tuple[str, str, str]]:
    """(label, raw JSON or marker, expected) from X26-1R's uv_probe.historical() and new_cases()."""
    if str(W.X26_LANE) not in sys.path:
        sys.path.append(str(W.X26_LANE))     # appended: this lane's modules keep precedence
    UP = W.load_by_path("x26_uv_probe", W.X26_LANE / "uv_probe.py")
    return list(UP.historical()) + list(UP.new_cases())


def _has_internal_error(resp: Any) -> bool:
    errors = resp.get("validation_errors", []) if isinstance(resp, dict) else []
    return any(type(e) is str and e.startswith("internal_error") for e in errors)


def full_response_pass() -> dict[str, Any]:
    P = W.load_patched_gate()
    O = W.load_original_gate()
    M_P_default = Q(W.load_strict_json(W.RESULTS / "gate_bounds.json")["M_P_GeV_default"])
    rows = []
    for label, raw, expected in x26_case_lists():
        if raw == "__huge_units__":            # built exactly as in X26-1R's child
            value: Any = dict(M_s=1, M_KK=1, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units=10 ** 5000)
        else:
            try:
                value = json.loads(raw)
            except (ValueError, RecursionError) as exc:
                rows.append({"case": label, "expected": expected, "parser_rejected": A.type_name(exc)})
                continue
        try:
            resp, escaped = P.evaluate_uv_vacuum(value), None
        except Exception as exc:  # noqa: BLE001 - recorded as a failure
            resp, escaped = {}, A.type_name(exc)
        v = CO.validate(value, M_P_default)
        diff = None
        if v["valid"]:
            diff = escaped is None and W.canonical(O.evaluate_uv_vacuum(dict(v["snapshot"]))) == W.canonical(resp)
        rows.append({"case": label, "expected": expected, "status": resp.get("status"), "exception": escaped,
                     "internal_error": _has_internal_error(resp), "strict_json": escaped is None and W.is_strict_json(resp),
                     "oracle_valid": v["valid"], "oracle_agrees": v["valid"] is (expected != INV),
                     "differential_identical": diff})
    evaluated = [r for r in rows if "parser_rejected" not in r]
    in_contract = [r for r in evaluated if r["oracle_valid"]]
    return {
        "cases": len(rows), "evaluated": len(evaluated),
        "parser_rejected": [r["case"] for r in rows if "parser_rejected" in r],
        "exceptions": sum(r["exception"] is not None for r in evaluated),
        "internal_errors": sum(r["internal_error"] for r in evaluated),
        "non_strict_json": sum(not r["strict_json"] for r in evaluated),
        "oracle_disagreements": [r["case"] for r in evaluated if not r["oracle_agrees"]],
        "in_contract": len(in_contract),
        "differential_identical": sum(r["differential_identical"] is True for r in in_contract),
        "rows": rows,
    }


def summarize(probe: dict[str, Any], record: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for section in ("historical", "new"):
        rows, rec = probe[section], record[section]
        out[section] = {
            "total": len(rows),
            "passed": sum(1 for r in rows if r["pass"]),
            "failed_cases": [r["case"] for r in rows if not r["pass"]],
            "expected_match_record": [r["case"] for r in rows] == [r["case"] for r in rec]
                                     and [r["expected"] for r in rows] == [r["expected"] for r in rec],
            "pinned_gate_passed_in_record": sum(1 for r in rec if r["pass"]),
            "pinned_gate_failed_cases_in_record": [r["case"] for r in rec if not r["pass"]],
            "status_counts": _counts(r["status"] for r in rows),
            "pinned_gate_status_counts_in_record": _counts(r["status"] for r in rec),
        }
    return out


def _counts(items: Any) -> dict[str, int]:
    c: dict[str, int] = {}
    for x in items:
        c[x] = c.get(x, 0) + 1
    return dict(sorted(c.items()))


def build() -> dict[str, Any]:
    record = W.load_strict_json(W.X26_LANE / "results" / "uv.json")
    probe = run_x26_probe(W.LANE)
    summary = summarize(probe, record)
    new = {r["case"]: r for r in probe["new"]}
    fixed = {k: {"expected": new[k]["expected"], "status": new[k]["status"], "pass": new[k]["pass"],
                 "pinned_gate_status_in_record": next(r["status"] for r in record["new"] if r["case"] == k)}
             for k in DISCREPANCIES}
    w26 = run_w26_probe_gate(W.PATCHED_GATE)
    w26_rows = [{"case": r["case"], "expected": r["expected"], "status": r.get("status"), "passed": r["passed"]}
                for r in w26["cases"]]
    h, n = summary["historical"], summary["new"]
    full = full_response_pass()
    probe_rows = probe["historical"] + probe["new"]
    checks = {
        "P.x26_1_historical_21_of_21": (h["total"] == h["passed"] == 21 and w26["total"] == w26["passed"] == 21),
        "P.x26_1r_216_of_216": n["total"] == n["passed"] == 216,
        "P.x26_1r_expectations_match_record": h["expected_match_record"] and n["expected_match_record"],
        "x26_1r_four_cases_pass": all(v["pass"] and v["status"] == "FAIL_CLOSED_INVALID" for v in fixed.values()),
        "x26_cases_no_internal_error_or_exception": (
            full["exceptions"] == 0 and full["internal_errors"] == 0
            and not any(r["status"] == "EXCEPTION" or _has_internal_error(r.get("details")) for r in probe_rows)),
        "x26_cases_strict_json": full["non_strict_json"] == 0,
        "x26_cases_oracle_agrees_with_expected": full["evaluated"] > 0 and not full["oracle_disagreements"],
        "x26_cases_differential_identical": full["in_contract"] > 0 and full["differential_identical"] == full["in_contract"],
        "x26_w26_probe_gate_no_exception": all(r["status"] not in (None, "EXCEPTION") for r in w26_rows),
    }
    return {
        "x26_1r_probe": {"source": f"{W.X26_REL}/uv_probe.py at {W.AUDIT_COMMIT}", "target": W.LANE_REL,
                         "summary": summary, "rows": probe},
        "x26_1r_discrepancies_now": fixed,
        "full_response_pass": full,
        "w26_1r_probe_gate": {"source": f"{W.W29_REL}/probe_gate.py at {W.TARGET_COMMIT}",
                              "total": w26["total"], "passed": w26["passed"], "rows": w26_rows},
        "checks": checks,
    }


def main(argv: list[str]) -> int:
    doc = build()
    if "--check" in argv:
        same = OUT.read_text(encoding="utf-8") == W.dump_strict_json(doc)
        print("replay_x26 --check:", "identical" if same else "DIFFERS")
        return 0 if same and all(doc["checks"].values()) else 1
    W.write_json(OUT, doc)
    s = doc["x26_1r_probe"]["summary"]
    print(f"X26-1 historical {s['historical']['passed']}/{s['historical']['total']} "
          f"(pinned gate in record {s['historical']['pinned_gate_passed_in_record']}); "
          f"X26-1R new {s['new']['passed']}/{s['new']['total']} (pinned gate in record "
          f"{s['new']['pinned_gate_passed_in_record']}); W26-1R probe_gate {doc['w26_1r_probe_gate']['passed']}/21")
    f = doc["full_response_pass"]
    print(f"full responses: {f['evaluated']} evaluated, {f['exceptions']} exceptions, {f['internal_errors']} internal_error, "
          f"in-contract differential {f['differential_identical']}/{f['in_contract']}, oracle disagreements "
          f"{f['oracle_disagreements']}, parser-rejected {f['parser_rejected']}")
    print(json.dumps(doc["x26_1r_discrepancies_now"], indent=1))
    for k, v in doc["checks"].items():
        print(f"{k}: {v}")
    return 0 if all(doc["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
