"""Black-box checks of the pinned public evaluator through a separate process."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

LANE = "exploratory/wave26_1_coupled_multichannel_eft_sdp"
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
        print(json.dumps({'case': label, 'status': response['status'], 'strict_json': strict_json,
                          'coupled_only': response['excluded_only_by_coupled_sdp'],
                          'failed_bounds': response['failed_bounds'],
                          'errors': response['validation_errors']}, allow_nan=False))
    except Exception as e:
        print(json.dumps({'case': label, 'error': type(e).__name__, 'message': str(e)}))
"""


def probe(repo):
    base = dict(M_s=10**4, M_KK=10**5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0,
                units="dimensionless_M")
    fail = "FAIL_CLOSED_INVALID"
    cases = [
        ("ordinary", base, "ADMISSIBLE"),
        ("planck_exact_threshold", base | {"M_s": 5, "M_KK": 5, "M_P_GeV": 10}, fail),
        ("planck_above", base | {"M_s": 6, "M_KK": 8, "M_P_GeV": 10}, fail),
        ("just_below_threshold", base | {"M_s": math.nextafter(5,0), "M_KK": 5, "M_P_GeV": 10}, "ADMISSIBLE"),
        ("min_scale_binds", base | {"M_s": 3, "M_KK": 100, "M_P_GeV": 10}, "ADMISSIBLE"),
        ("not_mapping", [], fail),
        ("missing_key", {k: v for k,v in base.items() if k != "c_hpsi"}, fail),
        ("boolean", base | {"f_2": False}, fail),
        ("nan", base | {"g_2": "NaN"}, fail),
        ("infinite", base | {"c_R2": "Inf"}, fail),
        ("bad_rational", base | {"c_hh": "1/0"}, fail),
        ("invalid_unit", base | {"units": "hats"}, fail),
        ("negative_scale", base | {"M_KK": -1}, fail),
        ("zero_ir", base | {"m_IR_over_M": 0}, fail),
        ("invalid_c0_switch", base | {"include_ir_const_c0": 1}, fail),
        ("single_channel_rejection", base | {"g_2": -1000}, "REJECT_SINGLE_CHANNEL"),
        ("only_coupled_pure_g2", base | {"g_2": -23*math.log(1e6), "include_ir_const_c0": False},
         "REJECT_COUPLED_SDP"),
        ("only_coupled_cross", base | {"c_hpsi": -1e9}, "REJECT_COUPLED_SDP"),
        ("float_conversion_overflow", base | {"g_2": 10**400}, fail),
        ("ratio_overflow_false_admission", base | {"m_IR_over_M": 5e-324, "g_2": -1e6},
         "REJECT_SINGLE_CHANNEL"),
        ("product_overflow", base | {"beta": 1e308, "g_3": 1e308}, fail),
    ]
    child = subprocess.run([sys.executable, "-I", "-B", "-c", CHILD, str(repo / LANE / "uv_eft_gate.py")],
                           input=json.dumps([(k,p) for k,p,_ in cases]), capture_output=True, text=True, check=True)
    out = [json.loads(line) for line in child.stdout.splitlines()]
    assert len(out) == len(cases)
    for result, (name, _, expected) in zip(out, cases):
        assert result["case"] == name
        result["expected"] = expected
        result["passed"] = result.get("status") == expected and result.get("strict_json") is True
        if expected == "REJECT_COUPLED_SDP":
            result["passed"] &= result.get("coupled_only") is True
    return {"cases": out, "total": len(out), "passed": sum(r["passed"] for r in out)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    args = parser.parse_args()
    print(json.dumps(probe(args.repo.resolve()), indent=2, allow_nan=False))
