"""X17D Probe 5: re-derive the five Wave-16 (16D) N = 2 anchors with THIS audit's code, and record the
normalization-chain cross-checks.

Anchors (16D snapshot 1ae4a9d, exploratory/wave16_track16d_ikkt_d4_preflight/, read-only via git show):
  T1  direct moduli integral Eq. (4.2) = (4.43) (here: audit trapezoid on (1,1) + exact (2)) = erfc closed form Eq. (4.3)
  T2  argmin of log Z_SU(2)(Omega) ~ 4.2046(5) (Fig. 2 caption); here by golden section on log z AND as the
      zero of <Tr phi^2>_SU(2) (identity d log Z/d Omega = (3 Omega/32) <Tr phi^2>)
  T3  exact residues 35/128 + 125/128 = 5/4 = sum_{d|2} 1/d^2 (audit residue engine)
  T4  <Tr phi^2>_SU(2) -> 2 (3 Omega/16)^2 at large Omega (irreducible saddle)
  T5  <Tr phi^2>_SU(2) -> -2^6/(3 Omega^2) at small Omega
Writes results/anchors_n2.json.
"""
from __future__ import annotations

import json
import math
import os
import time

import mpmath as mp

import ikkt_core as c
import residues as R

HERE = os.path.dirname(os.path.abspath(__file__))


def z_su2(Om):
    """Audit value of Z_SU(2)/P_2 and <Tr phi^2>_SU(2)."""
    rows = [c.trapezoid_sector(p, Om) for p in c.partitions(2)]
    z = sum(r["z"] for r in rows)
    return z, sum(r["zins"] for r in rows) / z


def erfc_form_over_P2(Om):
    """Paper (v2) erfc closed form Eq. (4.3) divided by P_2 = (2 pi)^{31/2}/sqrt(2), 40 digits."""
    with mp.workdps(40):
        O = mp.mpf(Om)
        s3 = mp.sqrt(3)
        pi = mp.pi
        Z = (mp.mpf(2) ** 23 * pi ** 15 / (3 * s3 * O ** 2) - 5 * 9 * 8 * s3 * pi ** 15 * O ** 2
             + 27 * s3 * pi ** 15 * O ** 6 / 2 ** 9
             + pi ** mp.mpf(15.5) * mp.exp(3 * O ** 4 / 2 ** 14) * mp.erfc(s3 * O ** 2 / 2 ** 7)
             * (195 * 2 ** 7 + mp.mpf(81) / 16 * O ** 4 - mp.mpf(81) / 2 ** 16 * O ** 8)
             + 125 * 2 ** 8 * pi ** mp.mpf(15.5) * mp.exp(27 * O ** 4 / 2 ** 14)
             * (1 - mp.erfc(3 * s3 * O ** 2 / 2 ** 7) / 2))
        P2 = (2 * pi) ** mp.mpf(15.5) / mp.sqrt(2)
        return float(Z / P2)


def golden_min(f, a, b, tol=1e-10):
    g = (math.sqrt(5) - 1) / 2
    c1, d1 = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c1), f(d1)
    while b - a > tol:
        if fc < fd:
            b, d1, fd = d1, c1, fc
            c1 = b - g * (b - a)
            fc = f(c1)
        else:
            a, c1, fc = c1, d1, fd
            d1 = a + g * (b - a)
            fd = f(d1)
    return (a + b) / 2


def bisect_zero(f, a, b, tol=1e-12):
    fa = f(a)
    while b - a > tol:
        m = (a + b) / 2
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return (a + b) / 2


def main():
    t0 = time.process_time()
    out = {"T1": [], "normalization_chain": []}
    for Om in (0.3, 1.0, 2.0, 4.2, 8.0):
        z, _ = z_su2(Om)
        ref = erfc_form_over_P2(Om)
        out["T1"].append({"omega": Om, "audit_trapezoid": z, "eq_4_3_erfc_over_P2": ref, "rel_err": abs(z / ref - 1)})
    am = golden_min(lambda O: math.log(z_su2(O)[0]), 3.5, 5.0)
    zero = bisect_zero(lambda O: z_su2(O)[1], 3.5, 5.0)
    am_closed = golden_min(lambda O: math.log(erfc_form_over_P2(O)), 3.5, 5.0)
    out["T2"] = {"paper": "4.2046(5)", "argmin_logZ_audit_trapezoid": am, "zero_of_trphi2_audit": zero,
                 "argmin_logZ_eq_4_3_erfc": am_closed, "track17d_root": 4.204650425067124,
                 "abs_diff_zero_vs_17d": abs(zero - 4.204650425067124)}
    n2 = {R_label: R.sector_residue(p) for R_label, p in (("(1,1)", (1, 1)), ("(2)", (2,)))}
    n2 = {k: (v if isinstance(v, R.GQ) else R.GQ(v)) for k, v in n2.items()}
    assert all(v.im == 0 for v in n2.values())
    tot = sum((v.re for v in n2.values()), start=0)
    out["T3"] = {"sectors": {k: f"{v.re.numerator}/{v.re.denominator}" for k, v in n2.items()},
                 "total": f"{tot.numerator}/{tot.denominator}", "target": "5/4", "match": str(tot) == "5/4"}
    out["T4"] = []
    for Om in (8.0, 11.0):
        _, tr = z_su2(Om)
        law = 2 * (3 * Om / 16) ** 2
        out["T4"].append({"omega": Om, "trphi2": tr, "law": law, "rel_dev": abs(tr / law - 1)})
    out["T5"] = []
    for Om in (0.05, 0.02):
        _, tr = z_su2(Om)
        law = -2 ** 6 / (3 * Om ** 2)
        out["T5"].append({"omega": Om, "trphi2": tr, "law": law, "rel_dev": abs(tr / law - 1)})
    for N in (2, 3, 4, 5):
        for part in c.partitions(N):
            a = c.log_prefactor_from_chain(part)
            b = math.log(c.prefactor_float(part))
            out["normalization_chain"].append({"N": N, "sector": c.label(part), "C_R_eq362": c.log_C_R_eq362(part),
                                               "C_R_appendix": c.log_C_R_appendix(part),
                                               "chain_minus_direct_log": a - b})
    out["cpu_seconds"] = time.process_time() - t0
    with open(os.path.join(HERE, "results", "anchors_n2.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print(json.dumps({k: out[k] for k in ("T1", "T2", "T3", "T4", "T5")}, indent=1))
    print("max |chain - direct| =", max(abs(r["chain_minus_direct_log"]) for r in out["normalization_chain"]),
          " max |C_R eq362 - appendix| =", max(abs(r["C_R_eq362"] - r["C_R_appendix"]) for r in out["normalization_chain"]))


if __name__ == "__main__":
    main()
