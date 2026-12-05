"""A3b G1 preflight (D30): engine-frame signs and phi winding of the six gamma h -> gamma h channels."""
import copy
import json
import os
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECT = {  # (order, phase at phi = 0 in degrees, phi winding = lambda_in)
    "elastic_-1": {"0": (0.0, -1), "2": (0.0, -1)},
    "elastic_3": {"0": (0.0, 3), "2": (0.0, 3)},
    "flip_-1_+1": {"1": (180.0, -1), "2": (180.0, -1)},
    "flip_-1_-3": {"1": (0.0, -1)},
}


def _load():
    with open(os.path.join(HERE, "results", "a3b_g1_phase_probe.json")) as f:
        return strict_json.load(f)


def grade(d):
    ch = d["channels"]
    if set(ch) != set(EXPECT) | {"flip_-1_3", "flip_3_-3"}:
        return "FAIL"
    for name, r in ch.items():
        lam_in = r["lambda_in_out"][0]
        for k, v in r["orders"].items():
            want = EXPECT.get(name, {}).get(k)
            if want is None:
                if v["closed_form"] is not None or v["max_abs"] > 1e-12:
                    return "FAIL"
                continue
            if v["closed_form"] is not True or v["modulus_max_rel_err"] > 1e-12:
                return "FAIL"
            if abs((v["phase_at_phi0_deg"] - want[0] + 180) % 360 - 180) > 1e-9 or v["phase_theta_spread_rad"] > 1e-12:
                return "FAIL"
            if abs(v["phi_winding_n"] - want[1]) > 1e-9 or want[1] != lam_in or v["phi_rotation_theta_spread"] > 1e-12:
                return "FAIL"
    return "PASS"


def test_serialized_signs_and_tamper():
    d = _load()
    assert grade(d) == "PASS"
    tampers = [("flip_-1_+1", "1", "phase_at_phi0_deg", 0.0), ("elastic_3", "0", "phi_winding_n", -3.0),
               ("flip_-1_-3", "1", "modulus_max_rel_err", 1e-6), ("flip_3_-3", "1", "max_abs", 1e-3),
               ("elastic_-1", "2", "phase_theta_spread_rad", 1e-3)]
    for name, k, key, val in tampers:
        bad = copy.deepcopy(d)
        bad["channels"][name]["orders"][k][key] = val
        assert grade(bad) == "FAIL", (name, k, key)
