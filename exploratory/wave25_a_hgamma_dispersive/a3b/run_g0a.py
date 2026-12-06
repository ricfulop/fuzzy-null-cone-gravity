"""A3b G0a entry point: writes results/a3b_g0a.json (about 10 CPU-min; 1 thread)."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402

import compton_feynman as C  # noqa: E402

P = ((1.1, 0.9, 0.4), (0.9, 2.6, 1.1))


def _with(attr, val):
    old = getattr(C, attr)
    setattr(C, attr, val)
    try:
        return C.sweep(points=P)["max_rel_err_modulus"]
    finally:
        setattr(C, attr, old)


def build():
    sw = C.sweep()
    out = {
        "unit": "A3b G0a: external-graviton Feynman engine from the actions vs spinor tree kit (modulus)",
        "channels": ["gamma h -> gamma h", "gamma gamma -> h h"],
        "sweep": sw,
        "gauge_xi_3p7_max_rel_err": _with("XI", 3.7),
        "eh_sign_flip_max_rel_err": _with("S_EH", 1.0),
        "mutation_no_contact_max_rel_err": _with("INCLUDE_CONTACT", False),
        "mutation_no_hhh_max_rel_err": _with("INCLUDE_HHH", False),
    }
    out["G0a_grade"] = grade_from(out)
    return out


def grade_from(out):
    """G0a grade recomputed from the measured fields (used by the writer and by the tamper tests)."""
    sw = out["sweep"]
    ints = all(isinstance(sw[k], int) and not isinstance(sw[k], bool) for k in ("n_points", "n_nonzero"))
    ok = (ints and sw["n_points"] >= 32 and sw["n_nonzero"] > 0 and sw["max_rel_err_modulus"] < 1e-12
          and out["gauge_xi_3p7_max_rel_err"] < 1e-12 and out["eh_sign_flip_max_rel_err"] < 1e-12
          and out["mutation_no_contact_max_rel_err"] > 1e-3 and out["mutation_no_hhh_max_rel_err"] > 1e-3)
    return "PASS" if ok else "FAIL"


if __name__ == "__main__":
    data = build()
    with open(os.path.join(HERE, "results", "a3b_g0a.json"), "w") as f:
        strict_json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps(data, indent=2, sort_keys=True))
