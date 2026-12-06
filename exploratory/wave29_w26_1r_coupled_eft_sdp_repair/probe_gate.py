"""Black-box checks of a public UV gate through a separate isolated process.

Adapted from the X26-1 audit probe (pinned by SHA-256 in design_gate.json).  The 21
cases and their inputs are unchanged; the expected statuses are read from the frozen
design_gate.json and must equal the audit's own list.  Two additions: every response
must disclose the finite-IR corridor, and the pinned refuted gate can be probed with
the same cases to show which of its failures the repair addresses.

    python probe_gate.py            probe this lane's gate (and the pinned refuted gate)
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
THIS_GATE = LANE / "uv_eft_gate.py"
REFUTED_GATE = REPO / "exploratory" / "wave26_1_coupled_multichannel_eft_sdp" / "uv_eft_gate.py"

CHILD = """
import json, runpy, sys
from pathlib import Path
p = Path(sys.argv[1])
sys.path.insert(0, str(p.parent))
gate = runpy.run_path(str(p))
for label, params in json.load(sys.stdin):
    try:
        response = gate['evaluate_uv_vacuum'](params)
        try:
            json.dumps(response, allow_nan=False)
        except ValueError:
            strict_json = False
        else:
            strict_json = True
        corridor = response.get('finite_ir_corridor')
        print(json.dumps({'case': label, 'status': response['status'], 'strict_json': strict_json,
                          'coupled_only': response['excluded_only_by_coupled_sdp'],
                          'failed_bounds': response['failed_bounds'],
                          'errors': response['validation_errors'],
                          'corridor_disclosed': isinstance(corridor, dict) and 'statement' in corridor,
                          'log_M_over_m_IR': response.get('log_M_over_m_IR')}, allow_nan=False))
    except Exception as e:
        print(json.dumps({'case': label, 'error': type(e).__name__, 'message': str(e)[:200]}))
"""


def cases() -> list[tuple[str, object, str]]:
    """The X26-1 audit cases, verbatim."""
    base = dict(M_s=10**4, M_KK=10**5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0,
                units="dimensionless_M")
    fail = "FAIL_CLOSED_INVALID"
    return [
        ("ordinary", base, "ADMISSIBLE"),
        ("planck_exact_threshold", base | {"M_s": 5, "M_KK": 5, "M_P_GeV": 10}, fail),
        ("planck_above", base | {"M_s": 6, "M_KK": 8, "M_P_GeV": 10}, fail),
        ("just_below_threshold", base | {"M_s": math.nextafter(5, 0), "M_KK": 5, "M_P_GeV": 10}, "ADMISSIBLE"),
        ("min_scale_binds", base | {"M_s": 3, "M_KK": 100, "M_P_GeV": 10}, "ADMISSIBLE"),
        ("not_mapping", [], fail),
        ("missing_key", {k: v for k, v in base.items() if k != "c_hpsi"}, fail),
        ("boolean", base | {"f_2": False}, fail),
        ("nan", base | {"g_2": "NaN"}, fail),
        ("infinite", base | {"c_R2": "Inf"}, fail),
        ("bad_rational", base | {"c_hh": "1/0"}, fail),
        ("invalid_unit", base | {"units": "hats"}, fail),
        ("negative_scale", base | {"M_KK": -1}, fail),
        ("zero_ir", base | {"m_IR_over_M": 0}, fail),
        ("invalid_c0_switch", base | {"include_ir_const_c0": 1}, fail),
        ("single_channel_rejection", base | {"g_2": -1000}, "REJECT_SINGLE_CHANNEL"),
        ("only_coupled_pure_g2", base | {"g_2": -23 * math.log(1e6), "include_ir_const_c0": False},
         "REJECT_COUPLED_SDP"),
        ("only_coupled_cross", base | {"c_hpsi": -1e9}, "REJECT_COUPLED_SDP"),
        ("float_conversion_overflow", base | {"g_2": 10**400}, fail),
        ("ratio_overflow_false_admission", base | {"m_IR_over_M": 5e-324, "g_2": -1e6},
         "REJECT_SINGLE_CHANNEL"),
        ("product_overflow", base | {"beta": 1e308, "g_3": 1e308}, fail),
    ]


def probe(gate_path: Path, require_corridor: bool) -> dict[str, object]:
    cs = cases()
    child = subprocess.run([sys.executable, "-I", "-B", "-c", CHILD, str(gate_path)],
                           input=json.dumps([(k, p) for k, p, _ in cs]), capture_output=True, text=True,
                           check=True, timeout=600)
    out = [json.loads(line) for line in child.stdout.splitlines()]
    assert len(out) == len(cs)
    for result, (name, _, expected) in zip(out, cs):
        assert result["case"] == name
        result["expected"] = expected
        ok = result.get("status") == expected and result.get("strict_json") is True
        if expected == "REJECT_COUPLED_SDP":
            ok &= result.get("coupled_only") is True
        if require_corridor:
            ok &= result.get("corridor_disclosed") is True
        result["passed"] = bool(ok)
    return {"cases": out, "total": len(out), "passed": sum(r["passed"] for r in out)}


def expected_statuses_match_frozen_gate() -> bool:
    sys.path.insert(0, str(LANE))
    import verdict as V  # noqa: PLC0415
    frozen = V.load_strict_json(LANE / "design_gate.json")["gate_cases_x26_1"]
    return frozen == {name: exp for name, _, exp in cases()}


def main() -> int:
    this = probe(THIS_GATE, require_corridor=True)
    refuted = probe(REFUTED_GATE, require_corridor=False)
    doc = {
        "expected_statuses_match_frozen_gate": expected_statuses_match_frozen_gate(),
        "repaired_gate": this,
        "pinned_refuted_gate": {"total": refuted["total"], "passed": refuted["passed"],
                                "failed_cases": [r["case"] for r in refuted["cases"] if not r["passed"]]},
    }
    print(json.dumps(doc, indent=2, allow_nan=False))
    return 0 if this["passed"] == this["total"] == 21 and doc["expected_statuses_match_frozen_gate"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
