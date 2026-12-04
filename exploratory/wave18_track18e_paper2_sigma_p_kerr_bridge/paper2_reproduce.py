"""Task 1: reproduce Paper II's published Proposition 2 (resolvent) numbers before anything else.

Two routes:
  (i)  Paper II's own function, run from the byte-identical copy in paper2_copy/
       (projection_and_constraint_defects.evaluate_prop2_occupation_budget_resolvent,
       main 35f67a9, sha256 recorded in provenance.md);
  (ii) this track's independent pipeline: builder C (exact rational costs, own Racah
       vertices), the exact pole sum, a secular-equation root finder for E_exact and
       E_PHP, and a dense resolvent-identity check, plus implementations A and B.

Published values (paper2_einstein_gravity.tex line 189, compiled PDF Proposition 2):
  B = 6:  n_P = 1,    d = 3.5,  ||Sigma_P(E0)|| = 0.1605, |E_exact - E_PHP| = 0.1587, bound 0.7334
  B = 14: n_P = 277,  d = 11.1, ||Sigma_P||     = 0.1321, |E_exact - E_PHP| = 0.1304, bound 0.2092
  B = 24: n_P = 2029, d = 21.0, ||Sigma_P||     = 0.0253,                              bound 0.0265
  n_ext = 2497, Eq. (resolvent) to < 1e-12 at every B in [6, 24].
Output: data/paper2_reproduction.json
"""

from __future__ import annotations

import json
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model  # noqa: E402
import sigma_impls as si  # noqa: E402

PUBLISHED = {
    "n_ext": 2497,
    "N": 32,
    "g": 0.08,
    "B_ext": 26.0,
    "E0": 3.0,
    "rows": {
        "6": {"n_P": 1, "gap_d": 3.5, "sigma_norm": 0.1605, "missed_energy_shift": 0.1587, "bound": 0.7334},
        "14": {"n_P": 277, "gap_d": 11.1, "sigma_norm": 0.1321, "missed_energy_shift": 0.1304, "bound": 0.2092},
        "24": {"n_P": 2029, "gap_d": 21.0, "sigma_norm": 0.0253, "bound": 0.0265},
    },
    "resolvent_identity_tol": 1e-12,
}
# a printed value with k decimals is reproduced if |x - printed| <= 0.5 * 10^-k (+ 1e-12 slack)
DECIMALS = {"gap_d": 1, "sigma_norm": 4, "missed_energy_shift": 4, "bound": 4}
B_SWEEP = (6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0)


def run_paper2_copy() -> dict:
    sys.path.insert(0, os.path.join(HERE, "paper2_copy"))
    import projection_and_constraint_defects as p2  # noqa: E402

    return p2.evaluate_prop2_occupation_budget_resolvent()


def secular_lowest_root(E: list, W: list, E0: float = 3.0, dps: int = 50) -> mp.mpf:
    """Lowest eigenvalue of the star Hamiltonian: root of z - E0 - sum W/(z - E) below min E."""
    with mp.workdps(dps):
        Em = [mp.mpf(e.numerator) / e.denominator for e in E]
        Wm = [mp.mpf(w) for w in W]

        def f(z):
            return z - E0 - mp.fsum(w / (z - e) for w, e in zip(Wm, Em))

        lo = mp.mpf(E0) - mp.fsum(Wm) - 1
        hi = (min(Em) if Em else mp.mpf(E0) + 10) - mp.mpf("1e-30")
        if not Em:
            return mp.mpf(E0)
        return mp.findroot(f, (lo, hi), solver="anderson") if f(lo) * f(hi) < 0 else mp.mpf("nan")


def independent_reproduction() -> dict:
    mC = model.build_C(32, 26, "0.08", "paper")
    mA = model.build_A(32, 26.0, 0.08, "paper")
    E_ex = mC["E_exact"]
    W = mC["V2"]
    n_ext = len(E_ex)
    # exact lowest eigenvalue of the full star Hamiltonian (secular equation, 50 digits)
    E_exact = secular_lowest_root(E_ex[1:], list(W[1:]))
    # dense cross-check of E_exact with numpy (builder C)
    H = np.diag(mC["E"])
    V = np.sqrt(W)
    H[0, 1:] = V[1:]
    H[1:, 0] = V[1:]
    E_exact_dense = float(np.linalg.eigvalsh(H)[0])
    zc = 3.0 + 0.2j
    G_full = np.linalg.inv(zc * np.eye(n_ext) - H)
    rows = []
    for B in B_SWEEP:
        Bq = mp.mpf(B)
        idx_P, idx_Q = model.split_PQ(mC["E"], B)
        inP = [i for i in range(1, n_ext) if (mp.mpf(E_ex[i].numerator) / E_ex[i].denominator) <= Bq]
        inQ = [i for i in range(1, n_ext) if (mp.mpf(E_ex[i].numerator) / E_ex[i].denominator) > Bq]
        assert len(inP) + 1 == len(idx_P) and len(inQ) == len(idx_Q)
        E_php = secular_lowest_root([E_ex[i] for i in inP], [W[i] for i in inP])
        with mp.workdps(50):
            sig_c = si.pole_sum_mp(mC, B, 3.0)
            gap = min(abs(mp.mpf(E_ex[i].numerator) / E_ex[i].denominator - 3) for i in inQ)
            normPHQ_sq = mp.fsum(mp.mpf(W[i]) for i in inQ)
        # implementation A (sparse LU) and B (Lanczos CF) at z = E0
        rA = si.ResolventA(mA, B)
        colA = rA.sigma_matrix_column(3.0 + 0.0j)
        sigA = complex(colA[0, 0])
        rank_one_defect = float(np.max(np.abs(colA[1:, :]))) if colA.shape[0] > 1 else 0.0
        lb = si.LanczosB(mA, B, m=120)
        sigB = lb.sigma00(3.0 + 0.0j)
        # resolvent identity, Eq. (resolvent), dense, at z = 3 + 0.2i
        H_PP = H[np.ix_(idx_P, idx_P)]
        sig_mat = np.zeros((len(idx_P), len(idx_P)), dtype=complex)
        sig_mat[0, 0] = complex(si.pole_sum_mp(mC, B, zc))
        rhs = np.linalg.inv(zc * np.eye(len(idx_P)) - H_PP - sig_mat)
        lhs = G_full[np.ix_(idx_P, idx_P)]
        res_err = float(np.linalg.norm(lhs - rhs))
        rows.append({
            "B": B,
            "n_P": int(len(idx_P)),
            "n_Q": int(len(idx_Q)),
            "gap_d": float(gap),
            "sigma_norm": float(abs(sig_c)),
            "sigma_00_signed": float(mp.re(sig_c)),
            "sigma_A": sigA.real,
            "sigma_B": sigB.real,
            "rank_one_defect_A": rank_one_defect,
            "rel_diff_A_vs_C": float(abs(sigA.real - float(mp.re(sig_c))) / abs(float(mp.re(sig_c)))),
            "rel_diff_B_vs_C": float(abs(sigB.real - float(mp.re(sig_c))) / abs(float(mp.re(sig_c)))),
            "E_PHP": float(E_php),
            "missed_energy_shift": float(abs(E_exact - E_php)),
            "bound": float(normPHQ_sq / gap),
            "resolvent_identity_err": res_err,
        })
    return {
        "n_ext": n_ext,
        "E_exact_secular": float(E_exact),
        "E_exact_dense": E_exact_dense,
        "rows": rows,
    }


def compare(rep: dict, published: dict) -> dict:
    checks = []
    ok = rep["n_ext"] == published["n_ext"]
    checks.append({"field": "n_ext", "value": rep["n_ext"], "published": published["n_ext"], "pass": ok})
    for Bs, pub in published["rows"].items():
        row = next(r for r in rep["rows"] if abs(r["B"] - float(Bs)) < 1e-9)
        for key, val in pub.items():
            if key == "n_P":
                passed = row["n_P"] == val
            else:
                tol = 0.5 * 10 ** (-DECIMALS[key]) + 1e-12
                passed = abs(row[key] - val) <= tol
            checks.append({"B": float(Bs), "field": key, "value": row[key], "published": val, "pass": bool(passed)})
    max_res = max(r["resolvent_identity_err"] for r in rep["rows"])
    checks.append({"field": "max_resolvent_identity_err", "value": max_res, "published": "< 1e-12",
                   "pass": bool(max_res < published["resolvent_identity_tol"])})
    return {"checks": checks, "all_pass": all(c["pass"] for c in checks)}


def main() -> dict:
    p2 = run_paper2_copy()
    p2_rows = []
    for r in p2["budget_scan"]:
        p2_rows.append({
            "B": r["B"], "n_P": r["n_P"], "n_Q": r["n_Q"], "gap_d": r["gap_d"], "sigma_norm": r["sigma_norm"],
            "missed_energy_shift": r["missed_energy_shift"], "bound": r["eq16_upper_bound"],
            "resolvent_identity_err": r["resolvent_identity_err"], "E_PHP": r["E_PHP"],
        })
    rep_copy = {"n_ext": p2["n_ext_states"], "rows": p2_rows, "E_exact": p2["exact_ext_1g_energy"]}
    rep_ind = independent_reproduction()
    cmp_copy = compare(rep_copy, PUBLISHED)
    cmp_ind = compare(rep_ind, PUBLISHED)
    # route agreement
    agree = []
    for a, b in zip(rep_copy["rows"], rep_ind["rows"]):
        agree.append({
            "B": a["B"],
            "sigma_norm_absdiff": abs(a["sigma_norm"] - b["sigma_norm"]),
            "shift_absdiff": abs(a["missed_energy_shift"] - b["missed_energy_shift"]),
            "bound_absdiff": abs(a["bound"] - b["bound"]),
            "gap_absdiff": abs(a["gap_d"] - b["gap_d"]),
            "nP_equal": a["n_P"] == b["n_P"],
        })
    out = {
        "schema": "wave18_track18e_paper2_reproduction_v1",
        "published": PUBLISHED,
        "paper2_copy_route": rep_copy,
        "independent_route": rep_ind,
        "comparison_paper2_copy": cmp_copy,
        "comparison_independent": cmp_ind,
        "route_agreement": agree,
        "max_route_absdiff": max(max(r["sigma_norm_absdiff"], r["shift_absdiff"], r["bound_absdiff"], r["gap_absdiff"])
                                 for r in agree),
        "max_impl_rel_diff_A_B_vs_C": max(max(r["rel_diff_A_vs_C"], r["rel_diff_B_vs_C"]) for r in rep_ind["rows"]),
        "max_rank_one_defect_A": max(r["rank_one_defect_A"] for r in rep_ind["rows"]),
        "verdict": "REPRODUCED" if (cmp_copy["all_pass"] and cmp_ind["all_pass"]) else "MISMATCH",
    }
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    with open(os.path.join(HERE, "data", "paper2_reproduction.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    return out


if __name__ == "__main__":
    res = main()
    print("verdict:", res["verdict"])
    for c in res["comparison_independent"]["checks"]:
        print(c)
    print("max route absdiff", res["max_route_absdiff"], "impl rel diff", res["max_impl_rel_diff_A_B_vs_C"],
          "rank-one defect", res["max_rank_one_defect_A"])
