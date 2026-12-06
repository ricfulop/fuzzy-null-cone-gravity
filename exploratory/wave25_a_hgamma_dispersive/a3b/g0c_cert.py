"""A3b G0c certificate producer (D59): exact slice ranks (src/contact_basis_cert.py) vs the sampled G0c record.

Closes @swift-basalt #1662/#1784: the sampled ranks were lower bounds; the slice ranks are exact global ranks, so the
basis dimension 6 = 2 + 2 + 1 + 1 is certified. Operator span: each operator amplitude is a polynomial in spinors
(field strengths F ~ lambda lambda or lt lt, linearized Riemann ~ lambda^4 or lt^4), Lorentz invariant, with the
sector's little-group weights and dimension, hence (first fundamental theorem for SL(2) x SL(2) plus the spinor count
6 brackets = sum 2|h_i|) a combination of the sector's bracket monomials, so operator rank <= basis rank exactly; the
sampled operator rank 6 is a valid lower bound (a nonzero minor at one point). Together: operator span = basis = 6.
Writes results/a3b_g0c_cert.json.
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import contact_basis_cert as C  # noqa: E402


def build():
    cert = C.certify()
    with open(os.path.join(HERE, "results", "a3b_g0c.json")) as f:
        sampled = strict_json.load(f)
    samp = {k: v["basis_rank"] for k, v in sampled["sectors"].items()}
    agree = samp == cert["sectors"]
    ok = (agree and cert["all_polynomial_on_slice"] and cert["momentum_conservation_on_slice"]
          and cert["total"] == sampled["total_basis_dimension"] == sampled["operator_span_rank"] == 6
          and cert["allminus_unsymmetrized"] == sampled["control_allminus_rank_without_bose"]
          and cert["basalt_beta2_allminus_in_span"])
    return {"unit": "A3b G0c certificate: exact global ranks on a Lorentz x little-group slice",
            "slice": "lam=(1,0),(0,1),(1,x),(1,y); lt1=(1,0), lt2=(0,z); lt3, lt4 by momentum conservation",
            "exact": cert, "sampled_sector_ranks": samp, "sampled_equal_exact": agree,
            "operator_span_argument": "operator rank <= basis rank (FFT + spinor count); sampled rank 6 is a lower bound",
            "certificate": "PASS" if ok else "FAIL"}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g0c_cert.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
