"""Audit X23F probe 3(a): component-level remnant search with exact elementary phases.

Group: Cartan torus u in R^16 x Z4^3 (plane R) x Z2^6 (k, l, n1, n3, n5, n2+n4+n6),
the group of Audit X23D's searches. A support is a set of field COMPONENTS
(16-dim weights), at most one per field, in one gauge frame.

Exact conditions for a witness (all certified by exact arithmetic):
  S1c  some (e, u) fixes every support component (e.geo + p.u = 0 mod 1), gives
       the prescribed phase on all 15 matter multiplets (parity 1/2, Z4R 1/4) and
       0 on (hb1, h1), with theta charge even (parity) or 1 mod 4 (Z4R);
  D1c  leading-order D-flatness with the FI term: sum_c a_c p_c = -T with all
       a_c > 0 (one component per field, so off-diagonal D-terms vanish);
       found by LP, then re-verified with an exact rational solution;
  B8   the only unbroken U(1) is hypercharge (unbroken Cartan dimension minus the
       rank of the unbroken root system equals 1; a root is unbroken when both
       E_a and E_-a annihilate every support component). Support components are
       SM singlets with Y = 0, so Y is always unbroken.
Randomised greedy construction; the seeds are recorded. Failed runs prove nothing.
"""
import json
import random
import sys
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.optimize import linprog

import engine as E
import exact as X
import spectrum as S
import s1_phases as P


def candidate_components(fields):
    out = []
    for name, f in fields.items():
        rep = f["rep"]
        if rep[0] != "1" or rep[1] != "1":
            continue
        if E.dot(f["pab"], S.YVEC) != 0:
            continue
        for w in f["weights"]:
            out.append((name, w))
    return out


class Searcher:
    def __init__(self, kind, pattern=()):
        self.data = S.build()
        self.fields = self.data["fields"]
        self.kind = kind
        self.T = self.data["T"]
        self.cands = candidate_components(self.fields)
        self.discrete = [e for e in product(range(4), range(4), range(4), range(2), range(2), range(2),
                                            range(2), range(2), range(2)) if P.theta_ok(kind, e)]
        # integer RHS (x4) for matter/Higgs rows, per discrete part
        self.base_rows = []
        self.base_rhs4 = []
        for m in S.MATTER:
            fd = self.fields[m]
            self.base_rows.append(list(fd["pab"]))
            self.base_rhs4.append((P.PRESCRIBED[kind], S.geo(fd)))
        for hgs in S.LIGHT_HIGGS:
            fd = self.fields[hgs]
            self.base_rows.append(list(fd["pab"]))
            self.base_rhs4.append((F(0), S.geo(fd)))
        # optional C2 target: the remnant must allow these mass entries a*b
        # (e.(geo_a + geo_b - W)/N + (pab_a + pab_b).u = 0 mod 1)
        import couplings as C
        self.pattern = list(pattern)
        for a, b in self.pattern:
            g = tuple(x + y - w for x, y, w in zip(S.geo(self.fields[a]), S.geo(self.fields[b]), C.W_CHARACTER))
            self.base_rows.append(list(C.ext_weight(self.fields, a, b)))
            self.base_rhs4.append((F(0), g))
        self.E = np.array(self.discrete, dtype=np.int64)          # (nE, 9)
        self.mult = np.array([1, 1, 1, 2, 2, 2, 2, 2, 2], dtype=np.int64)  # to units of 1/4

    def rhs_matrix(self, rows_meta):
        """4*b for every discrete part: shape (nE, m) integers mod 4."""
        cols = []
        for target, g in rows_meta:
            gv = np.array(g, dtype=np.int64) * self.mult
            col = (int(4 * target) - self.E.dot(gv)) % 4
            cols.append(col)
        return np.stack(cols, axis=1)

    def alive(self, comps, alive_mask=None):
        rows = self.base_rows + [list(w) for _, w in comps]
        meta = self.base_rhs4 + [(F(0), S.geo(self.fields[n])) for n, _ in comps]
        K = X.left_kernel(rows)
        if not K:
            m = np.ones(len(self.discrete), dtype=bool)
            return m if alive_mask is None else (m & alive_mask)
        Km = np.array([[y % 4 for y in row] for row in K], dtype=np.int64)  # (r, m)
        B = self.rhs_matrix(meta)                                          # (nE, m)
        ok = ((B.dot(Km.T)) % 4 == 0).all(axis=1)
        return ok if alive_mask is None else (ok & alive_mask)

    def dflat_support(self, comps):
        """Maximal D-flat sub-support (LP per component), then exact positive solution."""
        if not comps:
            return [], None
        P16 = np.array([[float(x) for x in w] for _, w in comps]).T  # 16 x n
        Tv = -np.array([float(x) for x in self.T])
        n = len(comps)
        keep = []
        for c in range(n):
            cvec = np.zeros(n)
            cvec[c] = -1.0
            r = linprog(cvec, A_eq=P16, b_eq=Tv, bounds=[(0, 1e6)] * n, method="highs")
            if r.status == 0 and -r.fun > 1e-9:
                keep.append(c)
        if not keep:
            return [], None
        sub = [comps[i] for i in keep]
        exact_sol = self.exact_positive(sub)
        return sub, exact_sol

    def exact_positive(self, sub):
        """Exact rational a > 0 with sum a_c p_c = -T, from an LP interior point."""
        n = len(sub)
        P16 = np.array([[float(x) for x in w] for _, w in sub]).T
        Tv = -np.array([float(x) for x in self.T])
        # maximise t with a_c >= t
        A_ub = np.hstack([-np.eye(n), np.ones((n, 1))])
        b_ub = np.zeros(n)
        A_eq = np.hstack([P16, np.zeros((16, 1))])
        cvec = np.zeros(n + 1)
        cvec[-1] = -1.0
        r = linprog(cvec, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=Tv,
                    bounds=[(0, 1e6)] * n + [(0, 1)], method="highs")
        if r.status != 0 or r.x[-1] <= 1e-9:
            return None
        a0 = [F(x).limit_denominator(10 ** 6) for x in r.x[:n]]
        # exact projection onto the affine space {a : P a = -T}
        Pq = [[w[i] for _, w in sub] for i in range(16)]
        rhs = [-t for t in self.T]
        resid = [rhs[i] - sum(Pq[i][j] * a0[j] for j in range(n)) for i in range(16)]
        # least-norm correction via normal equations on independent rows
        rows = []
        rr = []
        for i in range(16):
            cand = rows + [Pq[i]]
            if X.rank_q(cand) > len(rows):
                rows.append(Pq[i])
                rr.append(resid[i])
        G = [[sum(a * b for a, b in zip(ri, rj)) for rj in rows] for ri in rows]
        lam = S.exact_solve([g for g in G], rr)
        if lam is None:
            return None
        corr = [sum(lam[k] * rows[k][j] for k in range(len(rows))) for j in range(n)]
        a = [a0[j] + corr[j] for j in range(n)]
        for i in range(16):
            if sum(Pq[i][j] * a[j] for j in range(n)) != rhs[i]:
                return None
        if min(a) <= 0:
            return None
        return a

    def unbroken_u1(self, comps):
        """Unbroken Cartan dimension minus rank of unbroken roots."""
        W = [list(w) for _, w in comps]
        null = X.nullspace_q(W, 16) if W else [[F(int(i == j)) for j in range(16)] for i in range(16)]
        d0 = len(null)
        fieldw = {n: set(self.fields[n]["weights"]) for n, _ in comps}
        unbroken = []
        for a in self.data["roots"]:
            ok = True
            na = tuple(-x for x in a)
            for n, w in comps:
                if E.add(w, a) in fieldw[n] or E.add(w, na) in fieldw[n]:
                    ok = False
                    break
            if ok:
                unbroken.append(list(a))
        rss = X.rank_q(unbroken) if unbroken else 0
        return d0 - rss

    def run(self, seed, fi_bias=0.7):
        rng = random.Random(seed)
        order = list(range(len(self.cands)))
        rng.shuffle(order)
        # FI seeding: components with p.T < 0 first, with probability fi_bias
        neg = [i for i in order if E.dot(self.cands[i][1], self.T) < 0]
        rest = [i for i in order if i not in neg]
        order = neg + rest if rng.random() < fi_bias else order
        mask = self.alive([])
        chosen = []
        used_fields = set()
        for i in order:
            name, w = self.cands[i]
            if name in used_fields:
                continue
            trial = chosen + [self.cands[i]]
            m2 = self.alive(trial, mask)
            if m2.any():
                chosen = trial
                mask = m2
                used_fields.add(name)
        sub, sol = self.dflat_support(chosen)
        self.last_sub, self.last_sol = sub, sol
        res = {"seed": seed, "kind": self.kind, "n_chosen": len(chosen), "n_dflat": len(sub),
               "exact_dflat": sol is not None}
        if sub:
            m3 = self.alive(sub)
            res["n_elements_alive"] = int(m3.sum())
            res["unbroken_u1"] = self.unbroken_u1(sub)
            res["witness"] = bool(sol is not None and m3.any() and res["unbroken_u1"] == 1)
            if res["witness"]:
                res["support"] = [[n, [str(x) for x in w]] for n, w in sub]
                res["element_example"] = list(self.discrete[int(np.argmax(m3))])
        else:
            res["witness"] = False
        return res


def hidden_label(searcher, name, w):
    """SU(3)_h component label 1..3 (by sorted hidden weight of x1) for x/xb fields, else None."""
    data = searcher.data
    if not (name.startswith("x")):
        return None
    others = [r for r in data["roots"] if r not in data["su3h"]]
    perp = E.project_out([w], others)[0][0]
    ab = E.project_out([w], data["roots"])[0][0]
    h = tuple(a - b for a, b in zip(perp, ab))
    ref = []
    for ww in searcher.fields["x1"]["weights"]:
        pp = E.project_out([ww], others)[0][0]
        aa = E.project_out([ww], data["roots"])[0][0]
        ref.append(tuple(a - b for a, b in zip(pp, aa)))
    ref = sorted(set(ref))
    if name.startswith("xb"):
        h = tuple(-a for a in h)
    return ref.index(h) + 1


def verify_witness(searcher, sub, a):
    """Independent exact re-verification of a component witness.

    Returns the discrete part e, an exact Cartan lift u, and the checks:
    every support component phase is 0 mod 1, matter phases are the prescription,
    hb1/h1 phases are 0, theta condition, sum a_c w_c = -T with a_c > 0, and one
    unbroken U(1).
    """
    kind = searcher.kind
    fields = searcher.fields
    m = searcher.alive(sub)
    idx = [i for i in range(len(searcher.discrete)) if m[i]]
    e = list(searcher.discrete[idx[0]])
    A, b = [], []
    for n, w in sub:
        A.append(list(w))
        b.append(-S.geo_phase(e, S.geo(fields[n])))
    for mm in S.MATTER:
        A.append(list(fields[mm]["pab"]))
        b.append(P.PRESCRIBED[kind] - S.geo_phase(e, S.geo(fields[mm])))
    for hh in S.LIGHT_HIGGS:
        A.append(list(fields[hh]["pab"]))
        b.append(-S.geo_phase(e, S.geo(fields[hh])))
    u = X.solve_mod1(A, b)
    phases_ok = u is not None and all(X.frac_mod1(X.dot(r, u) - bb) == 0 for r, bb in zip(A, b))
    comp_phase = {}
    if u is not None:
        for n, w in sub:
            comp_phase[n] = str(X.frac_mod1(S.geo_phase(e, S.geo(fields[n])) + X.dot(w, u)))
        mat_phase = {mm: str(X.frac_mod1(S.geo_phase(e, S.geo(fields[mm])) + X.dot(fields[mm]["pab"], u)))
                     for mm in S.MATTER + S.LIGHT_HIGGS}
    else:
        mat_phase = {}
    tot = [F(0)] * 16
    for (n, w), ac in zip(sub, a):
        tot = [t + ac * x for t, x in zip(tot, w)]
    dflat = all(t == -x for t, x in zip(tot, searcher.T)) and min(a) > 0
    labels = {n: hidden_label(searcher, n, w) for n, w in sub if n.startswith("x")}
    return {"discrete_part": e, "n_discrete_alive": len(idx), "theta_ok": P.theta_ok(kind, e),
            "lift_u": [str(x) for x in u] if u is not None else None,
            "all_phases_exact": phases_ok, "support_component_phases": comp_phase,
            "matter_higgs_phases": mat_phase, "dflat_exact": dflat,
            "dflat_coefficients": [str(x) for x in a], "unbroken_u1": searcher.unbroken_u1(sub),
            "su3h_labels": labels, "support_weight_rank": X.rank_q([list(w) for _, w in sub])}


def campaign(kind, seeds, deg_confirm=6, pattern=()):
    """Recorded component-level campaign: per-seed summary, exact re-verification and the
    all-orders stabiliser bounds on the Higgs (6x6) and colour-triplet (3x3) mass matrices
    for every witness; witnesses whose bounds allow (5, 3) get a degree-limited numeric
    confirmation of the ranks."""
    import couplings as C
    s = Searcher(kind, pattern)
    runs, witnesses, seen = [], [], {}
    for sd in seeds:
        r = s.run(sd)
        runs.append({k: r[k] for k in ("seed", "n_chosen", "n_dflat", "exact_dflat", "witness")}
                    | {"unbroken_u1": r.get("unbroken_u1")})
        if not r["witness"]:
            continue
        sub, sol = s.last_sub, s.last_sol
        key = tuple(sorted((n, sorted(s.fields[n]["weights"]).index(w)) for n, w in sub))
        if key in seen:
            seen[key]["seeds"].append(sd)
            continue
        v = verify_witness(s, sub, sol)
        b = C.stabilizer_rank_bound(s.fields, sub)
        rec = {"seeds": [sd], "support": [list(x) for x in key], "n_support": len(sub),
               "discrete_part": v["discrete_part"], "n_discrete_alive": v["n_discrete_alive"],
               "all_phases_exact": v["all_phases_exact"], "dflat_exact": v["dflat_exact"],
               "unbroken_u1": v["unbroken_u1"], "support_weight_rank": v["support_weight_rank"],
               "su3h_labels": v["su3h_labels"],
               "x_fields": sorted(n for n, _ in sub if n.startswith("x") and not n.startswith("xb")),
               "xb_fields": sorted(n for n, _ in sub if n.startswith("xb")),
               "higgs_rank_bound": b["higgs_rank_bound"], "triplet_rank_bound": b["triplet_rank_bound"],
               "hb1_h1_allowed": b["hb1_h1_allowed"]}
        # C2-open: the all-order bounds allow exactly one light Higgs pair and no light
        # triplet; for Z4R the remnant must also forbid the mu term hb1*h1 (parity cannot).
        rec["c2_open"] = (b["higgs_rank_bound"] == 5 and b["triplet_rank_bound"] == 3
                          and (kind == "parity" or not b["hb1_h1_allowed"]))
        if rec["c2_open"]:
            mr = C.support_mass_report(s.fields, sub, deg_confirm)
            top = mr["ranks_by_dressing_degree"][deg_confirm]
            rec["numeric_ranks_deg%d" % deg_confirm] = top
        seen[key] = rec
        witnesses.append(rec)
    summary = {"kind": kind, "pattern": ["%s-%s" % e for e in pattern], "n_runs": len(runs), "seeds": [min(seeds), max(seeds)],
               "n_witness_runs": sum(r["witness"] for r in runs),
               "n_distinct_witnesses": len(witnesses),
               "n_c2_open": sum(w["c2_open"] for w in witnesses),
               "bounds_histogram": {}}
    for w in witnesses:
        k = "H%d_T%d_mu%s" % (w["higgs_rank_bound"], w["triplet_rank_bound"],
                               "allowed" if w["hb1_h1_allowed"] else "forbidden")
        summary["bounds_histogram"][k] = summary["bounds_histogram"].get(k, 0) + 1
    return {"summary": summary, "witnesses": witnesses, "runs": runs}


def c2_postprocess(path, deg=6):
    """Classify every witness of a campaign file for C2 (N_H = 1, no light Higgs or triplet exotics) and rewrite the file.

    FAIL_ALL_ORDERS   the stabiliser bounds give Higgs rank < 5 or triplet rank < 3
                      (a second light Higgs pair or a light triplet pair at every order);
    FAIL_GENERIC      the Higgs bound is 6 and the dressed Higgs mass matrix already has
                      rank 6 (two primes) at dressing degree <= deg, so for generic
                      coefficients no Higgs pair is light (a light pair needs det = 0);
    OPEN              anything else (bounds (5, 3) with mu forbidden for Z4R, or a
                      Higgs bound 6 not reached by degree deg).
    """
    import couplings as C
    with open(path, encoding="utf-8") as fh:
        res = json.load(fh)
    kind = res["summary"]["kind"]
    fields = S.build()["fields"]
    hist = {}
    for w in res["witnesses"]:
        comps = [(n, sorted(fields[n]["weights"])[i]) for n, i in w["support"]]
        hb, tb = w["higgs_rank_bound"], w["triplet_rank_bound"]
        if hb < 5 or tb < 3:
            st = "FAIL_ALL_ORDERS"
        else:
            mr = C.support_mass_report(fields, comps, deg)
            top = mr["ranks_by_dressing_degree"][deg]
            w["numeric_ranks_deg%d" % deg] = top
            h = min(top["higgs_p1"], top["higgs_p2"])
            st = "FAIL_GENERIC" if (hb == 6 and h == 6) else "OPEN"
        w["c2_status"] = st
        w["c2_open"] = st == "OPEN"
        hist[st] = hist.get(st, 0) + 1
    res["summary"]["c2_status_histogram"] = hist
    res["summary"]["n_c2_open"] = hist.get("OPEN", 0)
    res["summary"]["c2_dressing_degree"] = deg
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=0, allow_nan=False, sort_keys=True)
        fh.write("\n")
    return res["summary"]


def batch(kind, seeds):
    s = Searcher(kind)
    out = []
    for sd in seeds:
        out.append(s.run(sd))
    return out


C2_TARGETS = {
    # Higgs rank-5 matchings leaving (hb1, h1) light, with a triplet perfect matching;
    # each is allowed by some remnant of the group (g_screen.py)
    "T1": [("hb2", "h3"), ("hb3", "h2"), ("hb4", "h4"), ("hb5", "h5"), ("hb6", "h6"),
           ("deltab1", "delta1"), ("deltab2", "delta2"), ("deltab3", "delta3")],
    "T2": [("hb2", "h3"), ("hb3", "h2"), ("hb4", "h4"), ("hb5", "h5"), ("hb6", "h6"),
           ("deltab1", "delta1"), ("deltab2", "delta3"), ("deltab3", "delta2")],
}


if __name__ == "__main__":
    kind = sys.argv[1]
    s0, s1 = int(sys.argv[2]), int(sys.argv[3])
    path = sys.argv[4]
    pattern = C2_TARGETS[sys.argv[5]] if len(sys.argv) > 5 else ()
    res = campaign(kind, range(s0, s1), pattern=pattern)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=0, allow_nan=False, sort_keys=True)
        fh.write("\n")
    print(json.dumps(c2_postprocess(path), sort_keys=True))
