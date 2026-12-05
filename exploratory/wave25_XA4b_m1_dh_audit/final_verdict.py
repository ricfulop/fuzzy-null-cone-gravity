"""X-A4b-M1 final verdict and handoff: grades from the probe results, verdict from the frozen verdict.py.

Writes handoff.json content to stdout. Grades are read from each probe's committed result file; the one
amendment (P4) is a labelling issue in the target that leaves every number unchanged (see report.md).
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verdict as V  # noqa: E402

RESULTS = {"P0": "p0_results.json", "P1": "p1_results.json", "P2": "p2_results.json", "P3": "p3_results.json",
           "P4": "p4_results.json", "P5a": "p5_conventions_results.json", "P5": "p5_a6_results.json"}
AMENDMENTS = [
    {"id": "A1", "probe": "P4", "status": "OPEN_LABEL_ONLY",
     "finding": "target m1_results.json keys bds08_180_units_xi0 and control bds08_eq16_and_eq55_exact carry the "
                "Euclidean L_E sign, which is -1 x BDS08 Eqs. (1.6)/(5.5) (signature (-+++), tree -F^2/4); the "
                "numbers are right, the BDS08 label is not. Clarified in prose by @lumen 0c7b1ae report.md "
                "(L_MP = -L_E); the frozen M1 keys should be relabelled in the next M1 revision.",
     "numbers_changed": False},
    {"id": "A2", "probe": "P4", "status": "CLOSED",
     "finding": "@swift-quasar w5_handoff_v1.json labelled the L_E rows 'Lorentzian'; fixed (labels only) in fc969f9 "
                "(#1631).", "numbers_changed": False},
]


def load(name):
    def bad(x):
        raise ValueError(x)
    with open(os.path.join(HERE, name)) as fh:
        return json.loads(fh.read(), parse_constant=bad)


def sha(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def grades():
    r = {k: load(v) for k, v in RESULTS.items()}
    p5 = r["P5"]
    p5_ok = (all(p5["w_matches_claim"].values()) and all(p5["dirac_matches_drummond_hathrell"].values())
             and p5["susy_weyl_N1_N2_N4_zero"] and p5["xi_H_only_in_RF2"]
             and r["P5a"]["lichnerowicz_half_gg_Omega_equals_minus_R_over_4"])
    g = {p: r[p]["grade"] for p in ("P0", "P1", "P2", "P3", "P4")}
    g["P5"] = "VERIFIED_PASS" if p5_ok else "MAJOR_DEFECT"
    if g["P4"] == "VERIFIED_PASS" and any(a["probe"] == "P4" and a["status"] != "CLOSED" for a in AMENDMENTS):
        g["P4"] = "AMENDED"
    return g, all(p5["w_matches_claim"].values())


def verify(handoff, root=HERE):
    """Return the result files whose SHA-256 differs from the handoff."""
    bad = []
    for name, h in handoff["result_sha256"].items():
        with open(os.path.join(root, name), "rb") as fh:
            if hashlib.sha256(fh.read()).hexdigest() != h:
                bad.append(name)
    return bad


def run():
    g, w_exact = grades()
    gate = V.gate()
    return {
        "schema": "wave25_audit_handoff_v1",
        "audit": gate["audit"],
        "assigned_by": gate["assigned_by"],
        "target": {"commit": gate["target"]["commit"], "files": gate["target"]["files"],
                   "m1_files_unchanged_through": "0c7b1ae (@lumen #1565, #1581)"},
        "grades": g,
        "p5_w_exact": w_exact,
        "verdict": V.verdict(g, w_exact),
        "w_boson_alpha_over_pi_mW2": {
            "L_E_euclidean_target_standard": gate["target"]["claimed_w_coefficients_standard_sign_alpha_over_pi_mW2"],
            "bds08_mostly_plus_L_MP": load("p4_results.json")["w_in_bds08_sign"]},
        "beta_weyl_L_E": load("p3_results.json")["beta_weyl_L_E_alpha_over_pi_m2"],
        "amendments": AMENDMENTS,
        "out_of_scope": ["M1 Euler-Heisenberg (alpha1, alpha2) rows", "HMRV Eq. (3.60)-(3.61) factor-2 claim on beta_hat",
                         "on-shell g2' / f2' graviton-exchange rows", "M2-M6"],
        "signoff_effect": gate["signoff_effect"],
        "result_sha256": {v: sha(v) for v in RESULTS.values()},
        "compute": {"runs": 0, "remote_spend_usd": 0},
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
