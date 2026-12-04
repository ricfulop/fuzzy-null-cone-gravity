"""Audit X23F probe 4: exact re-check of Track 23F's D1 certificates with this audit's charges.

Reads only the certificate DATA (invariant lists and integer exponents) from
Track 23F's witnesses.json at aa6aabaeba29520d56e95413e45a57d36bdc1dc8.
Charges come from this audit's engine. Checks, for each run:
  (a) the invariant list equals the frozen support;
  (b) every exponent is a positive integer;
  (c) sum_i e_i q(I_i) = -c T exactly with c > 0 (T = trace of all chiral weights);
  (d) the rank of the listed invariant charges is 8 and every charge is Y-neutral.
The weight convention of 23F's engine is the negative of this audit's (both
sides of (c) flip together), so (c) is convention-independent.
"""
import json
import os
import subprocess
from fractions import Fraction as F

import exact as X
import spectrum as S
import s1_phases as P

HERE = os.path.dirname(os.path.abspath(__file__))
T23F = "aa6aabaeba29520d56e95413e45a57d36bdc1dc8"
WPATH = "exploratory/wave23_track23f_heterotic_z4r_revacuum/witnesses.json"


def load_23f():
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                         text=True, check=True).stdout.strip()
    blob = subprocess.run(["git", "show", "%s:%s" % (T23F, WPATH)], cwd=top, capture_output=True,
                          check=True).stdout
    import hashlib
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def check_all():
    data = S.build()
    fields = data["fields"]
    T = data["T"]
    fz = P.load_frozen()
    frozen = {w["id"]: w for w in fz["witnesses"]}
    w23, sha = load_23f()
    out = {"source_sha256": sha, "runs": {}}
    for wid, rec in w23.items():
        c = rec["D1_certificate"]
        invs = ["*".join(i) for i in c["invariants"]]
        exps = [int(x) for x in c["integer_exponents"]]
        same = sorted(invs) == sorted(frozen[wid]["support"])
        pos = all(e > 0 for e in exps)
        tot = [F(0)] * 16
        Q = []
        for nm, e in zip(invs, exps):
            q, _ = P.inv_data(fields, nm)
            Q.append(list(q))
            tot = [a + e * b for a, b in zip(tot, q)]
        # tot must be a negative multiple of T
        ratio = None
        ok = True
        for a, t in zip(tot, T):
            if t == 0:
                ok = ok and a == 0
            else:
                r = a / t
                ratio = r if ratio is None else ratio
                ok = ok and r == ratio
        neg_fi = ok and ratio is not None and ratio < 0
        rank = X.rank_q(Q)
        yneutral = all(sum(a * b for a, b in zip(q, S.YVEC)) == 0 for q in Q)
        out["runs"][wid] = {"same_support": same, "positive_integer_exponents": pos,
                            "sum_equals_negative_multiple_of_T": neg_fi,
                            "multiple": None if ratio is None else str(ratio),
                            "invariant_charge_rank": rank, "Y_neutral": yneutral,
                            "n_invariants": len(invs), "max_exponent": max(exps)}
    out["all_pass"] = all(r["same_support"] and r["positive_integer_exponents"] and
                          r["sum_equals_negative_multiple_of_T"] and r["invariant_charge_rank"] == 8
                          and r["Y_neutral"] for r in out["runs"].values())
    return out


def deletion_control(wid="z4r-8", field="n1"):
    """23F F05: drop every listed invariant containing `field` from a frozen support and
    test for an exact positive certificate sum e_i q(I_i) = -c T (c > 0) and rank 8.
    LP (scipy HiGHS) proposes an interior point; it is rounded and re-verified exactly."""
    import numpy as np
    from scipy.optimize import linprog
    data = S.build()
    fields = data["fields"]
    T = data["T"]
    fz = P.load_frozen()
    sup = [n for n in {w["id"]: w for w in fz["witnesses"]}[wid]["support"] if field not in n.split("*")]
    Q = [list(P.inv_data(fields, nm)[0]) for nm in sup]
    n = len(Q)
    A = np.array([[float(x) for x in q] for q in Q]).T
    tv = -np.array([float(x) for x in T])
    A_ub = np.hstack([-np.eye(n), np.ones((n, 1))])
    r = linprog(np.r_[np.zeros(n), -1.0], A_ub=A_ub, b_ub=np.zeros(n),
                A_eq=np.hstack([A, np.zeros((16, 1))]), b_eq=tv,
                bounds=[(0, 1e4)] * n + [(0, 1)], method="highs")
    out = {"support_size": len(sup), "rank": X.rank_q(Q), "lp_status": int(r.status)}
    exact_ok = False
    if r.status == 0 and r.x[-1] > 1e-9:
        # exact: solve for a rational point near the LP one on the affine set
        a0 = [F(x).limit_denominator(1000) for x in r.x[:n]]
        rows = []
        rhs = []
        for i in range(16):
            row = [Q[j][i] for j in range(n)]
            if X.rank_q(rows + [row]) > len(rows):
                rows.append(row)
                rhs.append(-T[i] - sum(row[j] * a0[j] for j in range(n)))
        G = [[sum(x * y for x, y in zip(ri, rj)) for rj in rows] for ri in rows]
        lam = S.exact_solve(G, rhs)
        if lam is not None:
            a = [a0[j] + sum(lam[k] * rows[k][j] for k in range(len(rows))) for j in range(n)]
            tot = [sum(a[j] * Q[j][i] for j in range(n)) for i in range(16)]
            exact_ok = all(t == -x for t, x in zip(tot, T)) and min(a) > 0
            out["min_coefficient"] = str(min(a))
    out["exact_positive_certificate"] = exact_ok
    return out


if __name__ == "__main__":
    print(json.dumps(check_all(), indent=1))
