"""Wave 25 lane C1, stages P2/P3: local split-Higgs screen of tau_{4,1} on a dP_n GUT divisor.

Restricted classes on S (N = S|_S, l = L|_S, c1 = -K_S; from p1_results.json):
  10 curve T = c1 + N;  beta0 = c1 + l;  b2 = c1 + N - l;  gamma0 = 2c1 + 2l - N;
  gamma_i = 2c1 + (2 - i) l (i = 1..4);  Higgs C_H = 3c1 + 2l;  matter 5bar = 5c1 + 3N - 2l.
Hypercharge flux c: c^2 = -2, c.c1 = 0, c orthogonal to N and l (c in ker iota_*).
Flatness (frozen gate): the 10 curve and {b2 = 0} must not meet on S:
  option A: b2|_S has class 0 (l = T);  option B: T = aF, b2 = bF for a conic class F.
Split: C_H = C1 + C2 with c.C1 = +1, both effective, dim|C2| >= p = T.beta0, so the
reducible curve can contain the forced points {b1 = beta0 = 0} (C1 a rigid (-1)-curve).
The 10 curve class T must be nef, so its generic member is reduced and shares no
component with {beta0 = 0} (this removes p < 0 cases such as T = 3(H - E1 - E2)).
Classes are tuples (a, b1..bn) meaning aH - sum b_i E_i. Exact integer arithmetic only.
"""
import itertools
import json


def dot(x, y):
    return x[0] * y[0] - sum(p * q for p, q in zip(x[1:], y[1:]))


def add(*xs):
    return tuple(sum(t) for t in zip(*xs))


def sc(k, x):
    return tuple(k * t for t in x)


def c1(n):
    return (3,) + (1,) * n


def minus_one_curves(n):
    out = []
    for a in range(0, 7):
        for bs in itertools.product(range(-1, 4), repeat=n):
            v = (a,) + bs
            if dot(v, v) == -1 and dot(v, c1(n)) == 1:
                if a == 0 and sorted(bs) != [-1] + [0] * (n - 1):
                    continue
                if a > 0 and min(bs) < 0:
                    continue
                out.append(v)
    return out


class DP:
    def __init__(self, n):
        self.n = n
        self.K = c1(n)
        self.E = minus_one_curves(n)
        self.zero = (0,) * (n + 1)

    def reduce(self, D):
        """Strip fixed (-1)-curve components; return (nef part or None if not effective)."""
        D = tuple(D)
        for _ in range(500):
            if dot(D, self.K) < 0:
                return None
            neg = [e for e in self.E if dot(D, e) < 0]
            if not neg:
                return D
            D = add(D, sc(-1, neg[0]))
        raise RuntimeError("reduction did not terminate")

    def eff(self, D):
        return self.reduce(D) is not None

    def h0(self, D):
        P = self.reduce(D)
        if P is None:
            return 0
        return 1 + (dot(P, P) + dot(P, self.K)) // 2

    def effective_up_to(self, deg):
        """All effective classes M with c1.M <= deg (sums of (-1)-curves; n = 8 adds -K)."""
        gens = list(self.E) + ([self.K] if self.n == 8 else [])
        seen = {self.zero}
        frontier = {self.zero}
        for _ in range(deg):
            new = set()
            for m in frontier:
                for g in gens:
                    v = add(m, g)
                    if dot(v, self.K) <= deg and v not in seen:
                        new.add(v)
            seen |= new
            frontier = new
        return seen


def roots(n):
    rs = [(0, 1, -1) + (0,) * (n - 2)]
    if n == 3:
        rs.append((1, 1, 1, 1))
    return rs


def classes(S, N, l):
    k = S.K
    return {
        "T_10": add(k, N), "beta0": add(k, l), "b2": add(k, N, sc(-1, l)),
        "gamma0": add(sc(2, k), sc(2, l), sc(-1, N)),
        "gamma1": add(sc(2, k), l), "gamma2": sc(2, k),
        "gamma3": add(sc(2, k), sc(-1, l)), "gamma4": add(sc(2, k), sc(-2, l)),
        "C_H": add(sc(3, k), sc(2, l)), "M_5bar": add(sc(5, k), sc(3, N), sc(-2, l)),
    }


def test_candidate(S, c, N, l, option):
    cl = classes(S, N, l)
    if dot(c, N) != 0 or dot(c, l) != 0:
        return None
    for key in ("beta0", "b2", "gamma0", "gamma1", "gamma2", "gamma3", "gamma4"):
        if not S.eff(cl[key]):
            return None
    for key in ("T_10", "M_5bar"):
        if cl[key] == S.zero or not S.eff(cl[key]):
            return None
    # reduced 10 curve sharing no component with {beta0 = 0}: require T nef (moving, bpf)
    if S.reduce(cl["T_10"]) != cl["T_10"]:
        return None
    p = dot(cl["T_10"], cl["beta0"])
    splits = []
    for e in S.E:
        if dot(c, e) != 1:
            continue
        C2 = add(cl["C_H"], sc(-1, e))
        if not S.eff(C2):
            continue
        h = S.h0(C2)
        if h - 1 >= p:
            splits.append({"C1": list(e), "C2": list(C2), "h0_C2": h})
    if not splits:
        return {"option": option, "N": list(N), "l": list(l), "points_p": p, "split": None}
    best = max(splits, key=lambda s: s["h0_C2"])
    return {"option": option, "N": list(N), "l": list(l), "points_p": p,
            "n_splits": len(splits), "split": best,
            "classes": {k: list(v) for k, v in cl.items()}}


def screen(n):
    S = DP(n)
    deg = dot(S.K, S.K)
    effs = S.effective_up_to(deg)
    out = {"n": n, "minus_one_curves": len(S.E), "roots": []}
    for c in roots(n):
        assert dot(c, c) == -2 and dot(c, S.K) == 0
        res = {"c": list(c), "A_tested": 0, "A_pass": [], "A_fail_split": 0,
               "B_tested": 0, "B_pass": [], "B_fail_split": 0}
        # Option A: l = T = c1 + N, N = -M with M and c1 - M effective (forced by gamma4, T).
        for M in sorted(effs):
            N = sc(-1, M)
            l = add(S.K, N)
            if dot(c, M) != 0 or not S.eff(add(S.K, sc(-1, M))):
                continue
            res["A_tested"] += 1
            r = test_candidate(S, c, N, l, "A")
            if r is None:
                continue
            if r["split"] is None:
                res["A_fail_split"] += 1
            else:
                res["A_pass"].append(r)
        # Option B: T = aF, b2 = bF, F a conic class orthogonal to c.
        conics = [F for F in effs if dot(F, F) == 0 and dot(F, S.K) == 2 and dot(F, c) == 0]
        for F in sorted(conics):
            for a in range(1, 7):
                for b in range(1, 7):
                    N = add(sc(a, F), sc(-1, S.K))
                    l = sc(a - b, F)
                    res["B_tested"] += 1
                    r = test_candidate(S, c, N, l, "B")
                    if r is None:
                        continue
                    if r["split"] is None:
                        res["B_fail_split"] += 1
                    else:
                        res["B_pass"].append(r)
        res["A_pass_count"] = len(res["A_pass"])
        res["B_pass_count"] = len(res["B_pass"])
        res["A_pass"] = res["A_pass"][:5]
        res["B_pass"] = res["B_pass"][:5]
        out["roots"].append(res)
    return out


if __name__ == "__main__":
    allres = [screen(n) for n in range(2, 9)]
    print(json.dumps(allres, indent=1, allow_nan=False))
