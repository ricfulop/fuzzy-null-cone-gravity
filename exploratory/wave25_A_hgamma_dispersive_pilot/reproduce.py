"""Reproduce every result in this folder and write wave25_handoff.json.

Run:  uv run --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath --with pytest \
          python reproduce.py            (add --handoff-only to rebuild only wave25_handoff.json)
Total CPU ~1-2 minutes (single thread).  No network, no remote compute.
"""
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "2")

STEPS = [
    ["g0_exact_algebra.py"],
    ["g1_exact_ig1.py", "200"],
    ["g1_exact_ig2.py", "200"],
    ["cinf_cert.py"],
    ["tail_lemma_a.py"],
    ["g2_g3_sm.py"],
    ["g1_verdict_dump.py"],
]


def sha(p):
    return hashlib.sha256((HERE / p).read_bytes()).hexdigest()


def build_handoff():
    g0 = json.loads((HERE / "g0_results.json").read_text())
    i1 = json.loads((HERE / "g1_ig1_results_L200.json").read_text())
    i2 = json.loads((HERE / "g1_ig2_results_L200.json").read_text())
    ci = json.loads((HERE / "cinf_cert_results.json").read_text())
    la = json.loads((HERE / "tail_lemma_a.json").read_text())
    g2 = json.loads((HERE / "g2_g3_results.json").read_text())
    ladder = ["28.0033", "28.01", "28.1", "29", "30"]
    cinf = {r["c1"]: r for r in ci["results"]}
    per_c1 = {}
    for s in ladder:
        rlow = (i1["ladder"][s]["n_certified_positive"] == i1["ladder"][s]["n_spins"]
                and i2["ladder"][s]["n_certified_positive"] == i2["ladder"][s]["n_spins"])
        linf = bool(cinf[s]["certified"])
        linf_neg = cinf[s]["mid"]["status"] == "NEGATIVE" or cinf[s]["low"]["status"] == "NEGATIVE"
        rtail_rigorous = False  # finite l > 200 uniform remainder not yet certified
        if linf_neg:
            grade = "FAIL"
        elif rlow and linf and rtail_rigorous:
            grade = "CERTIFIED"
        elif rlow and linf:
            grade = "CERTIFIED-FINITE"
        else:
            grade = "OPEN"
        per_c1[s] = {"R_V0": True, "R_low_l_le_200_exact": rlow, "l_infinity_limit_certified": linf,
                     "l_infinity_negative_certified": linf_neg, "R_tail_finite_l_gt_200_rigorous": rtail_rigorous,
                     "G1_grade": grade}
    c1_star = next((s for s in ladder if per_c1[s]["G1_grade"] in ("CERTIFIED", "CERTIFIED-FINITE")), None)
    prim = g2["M_eq_me_primary"]
    g2_c1 = next((k for k in ladder if Fraction(k) == Fraction(g2["c1_star"])), None)
    g2_grade_c1 = per_c1.get(g2_c1, {}).get("G1_grade")
    if not (g2["G2_pass_primary"] and g2_c1 is not None and g2_c1 == c1_star):
        g2_grade = "FAIL"
    elif g2_grade_c1 == "CERTIFIED":
        g2_grade = "PASS"
    elif g2_grade_c1 == "CERTIFIED-FINITE":
        g2_grade = "PASS-CONDITIONAL-ON-R_TAIL"
    else:
        g2_grade = "FAIL"
    handoff = {
        "schema": "wave25_A1_loop_handoff_v1",
        "lane": "Wave 25 lane A1-loop (Link 1): HMRV Example-1 IR-regulated functional, SM positive control",
        "design_gate_sha256": sha("design_gate.json"),
        "G0_all_pass": bool(g0["G0a_pass"] and g0["G0b_pass"] and g0["G0c_pass"] and g0["G0d_pass"]),
        "G1_per_c1": per_c1,
        "c1_star": c1_star,
        "hmrv_delta_0p0033_refuted": per_c1["28.0033"]["G1_grade"] == "FAIL",
        "c1_28p0033_negative_at_b": cinf["28.0033"]["mid"].get("at"),
        "tail_lemma_A_all_ladder": all(r["lemma_holds"] for r in la),
        "G2": {"c1_used": g2_c1, "M_GeV": prim["M_GeV"], "log_M_over_mIR": prim["log_M_over_mIR"],
               "allowed_negativity_units_1_over_M2MP2": prim["allowed_negativity_units_1_over_M2MP2"],
               "g2_SM_lower_units_1_over_M2MP2": prim["g2_SM_lower_units_1_over_M2MP2"],
               "k_star": prim["k_star"], "SM_inside": g2["G2_pass_primary"],
               "reverse_SM_excluded": g2["G2_discriminates_sign"],
               "grade": g2_grade},
        "G3_beta_SM_GeV-2": g2["G3"]["beta_SM_fermions_plus_W_GeV-2"],
        "G3_beta_SM_interval_GeV-2": g2["G3"]["beta_SM_interval_GeV-2"],
        "G3_beta_SM_interval_HMRV_mostly_plus_GeV-2": g2["G3"]["beta_SM_interval_HMRV_mostly_plus_GeV-2"],
        "G3_sign_convention": g2["G3"]["sign_convention"],
        "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((HERE / "inputs").iterdir())},
        "link1_pass_claimed": False,
        "remote_spend_usd": 0,
    }
    return handoff


def main():
    steps = [] if "--handoff-only" in sys.argv else STEPS
    for step in steps:
        print(">>", " ".join(step), flush=True)
        subprocess.run([sys.executable, *step], cwd=HERE, check=True)
    h = build_handoff()
    with open(HERE / "wave25_handoff.json", "w") as fh:
        json.dump(h, fh, indent=2, allow_nan=False)
    print(json.dumps({k: h[k] for k in ("G0_all_pass", "c1_star", "hmrv_delta_0p0033_refuted", "G2")}, indent=1))


if __name__ == "__main__":
    main()
