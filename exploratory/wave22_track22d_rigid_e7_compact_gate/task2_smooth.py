"""Task 2: smoothness certificates for the lifted base B~ and the fourfold Y4 (passagemath).

J1  B~ in X~: the Jacobian ideal (B~, dB~) is the unit ideal on every maximal-cone chart.
J   Y4 (frozen route C004; implementation note AMD002). Points of Y4 with zA != 0 lie over the
    Weierstrass model; there y = 0 at a singular point and x = zA^2 X turns W into
    -zA^5 W1, W1 = zA X^3 + f3 X + g5 (zA a unit), so the condition is rank[dB~; dW1] < 2.
    The lift B~+ -> B is an isomorphism over B_smooth = B - (Gamma3 u Gamma2) (every centre is a
    surface inside B, Cartier where B is smooth), so the zA != 0 part is covered by
      J2X  the 20 charts of the unlifted X. B = v P' + Q' is linear in v = zA or wA (B = zA P + wA Q).
           Piece A (P' != 0): B = 0 is the graph v = -Q'/P'; W_A = P' W1(v = -Q'/P') must have no
           singular point with P' (and, for v = zA, Q' = -zA P') invertible.
           Piece B (P' = Q' = 0, the curve C): the full rank condition with P', Q' added; on wA
           charts B is singular on Gamma3 u Gamma2 (wA = 0, u6 u4 = 0), so piece B is split into
           wA != 0 and u6 u4 != 0.
      J2E  every chart of X~+ and every exceptional ray r_k in it: the full rank condition on
           Y4 n {r_k = 0} (the points over Gamma3 u Gamma2 and over the centres).
    J3 = every chart of V containing a fibre-exceptional ray e1..e7 (the 15 fibre subcones over
    each cone of X~ containing zA) restricted to s = pullback(zA) = 0, with the full 2x2 minors.
    J0 (zero section): z = 0 forces x = 0 on Y4, the section avoids every centre (they lie in
    x = y = 0, z != 0) and dW/dz = 1 there, so with dB~ != 0 (J1) the rank is 2.
    J0 u J2X u J2E u J3 covers Y4.
All over GF(32003) for the seeded integer member; a unit ideal mod p certifies that the singular
scheme of the integer member is empty over Q (it is proper over Z_(p)), hence that the generic
member is smooth. Writes task2_smooth.json.
For the frozen lifts L1-L3 the non-unit J1 charts are classified over Q (Tjurina length versus
radical length: equal lengths mean every singular point has Tjurina number 1, an ordinary double
point). The Y4 certificate is run on the amended lifts L1+, L2+, L3+ (AMD001); a chart whose
two polynomials coincide with an already certified chart is reused (the charts over Sigma are
identical for all lifts because the base lift is disjoint from {zA = 0}).
Usage: python task2_smooth.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from sage.all__sagemath_singular import GF, QQ, PolynomialRing, ideal, matrix  # noqa: E402

import base  # noqa: E402
import members  # noqa: E402
import vfan  # noqa: E402

PRIME = 32003
SEED = 22041


def chart_poly(R, terms, names, chart):
    gens = dict(zip(chart, R.gens()))
    out = R(0)
    for c, e in terms:
        mon = R(c)
        for n, k in zip(names, e):
            if k and n in gens:
                mon *= gens[n] ** k
        out += mon
    return out


def j1(lift, seed=SEED):
    fx = base.fan_x()
    xt = base.fan_lift(lift)
    mem = members.random_member(seed, fx)
    bmon, mult, names = base.transform_monomials(fx, base.lift_steps(lift), [e for _, e in mem["B"]])
    terms = list(zip([c for c, _ in mem["B"]], bmon))
    K = GF(PRIME)
    bad = []
    for cone in xt.cones:
        chart = [names[i] for i in sorted(cone)]
        R = PolynomialRing(K, chart, order="degrevlex")
        B = chart_poly(R, terms, names, chart)
        I = ideal([B] + [B.derivative(v) for v in R.gens()])
        if I.dimension() >= 0:
            Rq = PolynomialRing(QQ, chart, order="degrevlex")
            Bq = chart_poly(Rq, terms, names, chart)
            Iq = ideal([Bq] + [Bq.derivative(v) for v in Rq.gens()])
            g = dict(zip(chart, Rq.gens()))
            dimq = int(Iq.dimension())
            entry = {"chart": chart, "dim_over_Q": dimq}
            if dimq == 0:
                tj = int(Iq.vector_space_dimension())
                rad = Iq.radical()
                entry.update({"tjurina_length": tj, "n_points": int(rad.vector_space_dimension()),
                              "vanishing_at_all_points": [n for n in chart if g[n] in rad]})
            bad.append(entry)
    return {"lift": lift, "n_charts": len(xt.cones), "multiplicities": mult, "non_unit_charts": bad}


def restrict_terms(terms, names, chart):
    """Terms restricted to a chart (variables off the chart set to 1), as a canonical tuple."""
    pos = [names.index(n) for n in chart]
    acc = {}
    for c, e in terms:
        k = tuple(e[i] for i in pos)
        acc[k] = acc.get(k, 0) + c
    return tuple(sorted((k, c) for k, c in acc.items() if c % PRIME))


E_RAYS = tuple(f"e{k}" for k in range(1, 8))
S_PULLBACK = {"zA": 1, "e1": 1, "e2": 1, "e3": 1, "e4": 1, "e5": 2, "e6": 2, "e7": 3}


def check_chart(job):
    """Worker: unit-ideal test over GF(p) for one job (kind, chart, data)."""
    kind, chart, data = job
    t0 = time.process_time()
    names = list(chart) + ["X", "s"]
    R = PolynomialRing(GF(PRIME), names, order="degrevlex")
    g = dict(zip(names, R.gens()))
    cv = [g[n] for n in chart]

    def poly(terms):
        out = R(0)
        for k, c in terms:
            m = R(c)
            for x, a in zip(cv, k):
                if a:
                    m *= x ** a
            out += m
        return out

    if kind == "J3":
        bt, wt = data
        B, W = poly(bt), poly(wt)
        jac = matrix(R, [[f.derivative(x) for x in cv] for f in (B, W)])
        s_pb = R(1)
        for n, m in S_PULLBACK.items():
            if n in chart:
                s_pb *= g[n] ** m
        gens = [B, W] + jac.minors(2) + [s_pb]
    else:
        bt, ft, gt, extra = data
        B, f3, g5 = poly(bt), poly(ft), poly(gt)
        X = g["X"]
        zA = g["zA"] if "zA" in chart else R(1)
        W1 = zA * X ** 3 + f3 * X + g5
        xs = cv + [X]
        if kind == "J2E":
            jac = matrix(R, [[f.derivative(x) for x in xs] for f in (B, W1)])
            gens = [B, W1] + jac.minors(2) + [g[extra]]
        else:
            v = g[extra[0]]
            Pp, Qp = B.coefficient({v: 1}), B.coefficient({v: 0})
            assert B == v * Pp + Qp and W1.degree(v) <= 1
            if kind == "J2A":
                WA = W1.coefficient({v: 1}) * (-Qp) + W1.coefficient({v: 0}) * Pp
                loc = Pp * (Qp if extra[0] == "zA" else 1)
                others = [g[n] for n in chart if n != extra[0]] + [X]
                gens = [WA] + [WA.derivative(x) for x in others] + [g["s"] * loc - 1]
            else:                                    # J2B: over C, localized by extra[1]
                jac = matrix(R, [[f.derivative(x) for x in xs] for f in (B, W1)])
                loc = R(1)
                for n in extra[1]:
                    if n in g:
                        loc *= g[n]
                gens = [Pp, Qp, W1] + jac.minors(2) + [g["s"] * loc - 1]
    unit = ideal(gens).dimension() < 0
    return job, bool(unit), time.process_time() - t0


def _x_jobs(seed):
    """J2X jobs on the 20 charts of the unlifted X (shared by every lift)."""
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    names = fx.names
    terms = {k: [(c, e) for c, e in mem[k]] for k in ("B", "f3", "g5")}
    jobs = []
    for cone in fx.cones:
        chart = tuple(names[i] for i in sorted(cone))
        bt, ft, gt = (restrict_terms(terms[k], names, chart) for k in ("B", "f3", "g5"))
        if "zA" in chart:
            jobs.append(("J2A", chart, (bt, ft, gt, ("zA",))))
            jobs.append(("J2B", chart, (bt, ft, gt, ("zA", ("zA",)))))
        else:
            assert "wA" in chart
            jobs.append(("J2A", chart, (bt, ft, gt, ("wA",))))
            jobs.append(("J2B", chart, (bt, ft, gt, ("wA", ("wA",)))))
            jobs.append(("J2B", chart, (bt, ft, gt, ("wA", ("u6", "u4")))))
    return jobs


def y4_jobs(lifts, seed=SEED):
    """J2X (unlifted X charts, shared), J2E (lift charts x exceptional rays), J3 (fibre charts)."""
    xjobs = _x_jobs(seed)
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    per_lift, jobs = {}, {}
    for j in xjobs:
        jobs.setdefault(j, None)
    for lift in lifts:
        d = vfan.y4_equations(lift, seed)
        names = d["V"].names
        xt = d["Xt"]
        steps = base.lift_steps(lift)
        lt = {}
        for key, proper in (("B", True), ("f3", False), ("g5", False)):
            mon, _, nm = base.transform_monomials(fx, steps, [e for _, e in mem[key]], proper=proper)
            assert nm == xt.names
            lt[key] = list(zip([c for c, _ in mem[key]], mon))
        keys = list(xjobs)
        exc = [n for n in xt.names if n.startswith("r")]
        for cone in xt.cones:
            chart = tuple(xt.names[i] for i in sorted(cone))
            bt, ft, gt = (restrict_terms(lt[k], xt.names, chart) for k in ("B", "f3", "g5"))
            for r in exc:
                if r in chart:
                    keys.append(("J2E", chart, (bt, ft, gt, r)))
        n_za = sum(1 for cone in xt.cones if xt.index("zA") in cone)
        j3 = 0
        for cone in d["V"].cones:
            chart = tuple(names[i] for i in sorted(cone))
            if not set(chart) & set(E_RAYS):
                continue
            assert "z" not in chart
            j3 += 1
            keys.append(("J3", chart, (restrict_terms(d["B"], names, chart), restrict_terms(d["W"], names, chart))))
        assert j3 == 15 * n_za, (j3, n_za)
        for k in keys:
            jobs.setdefault(k, None)
        per_lift[lift] = keys
    return per_lift, list(jobs)


def jy_all(lifts, workers=2):
    import multiprocessing as mp
    per_lift, jobs = y4_jobs(lifts)
    print("distinct charts", len(jobs), {k: len(v) for k, v in per_lift.items()}, flush=True)
    res, cpu = {}, {}
    ctx = mp.get_context("spawn")
    with ctx.Pool(workers) as pool:
        for k, (job, unit, t) in enumerate(pool.imap_unordered(check_chart, jobs, chunksize=1)):
            res[job] = unit
            cpu[job] = t
            print(k, job[0], job[1], job[2][-1] if job[0] != "J3" else "", unit, round(t, 2), flush=True)
    out = {}
    for lift, keys in per_lift.items():
        out[lift] = {"lift": lift, "n_jobs": {t: sum(1 for k in keys if k[0] == t) for t in ("J2A", "J2B", "J2E", "J3")},
                     "non_unit": [[k[0]] + list(k[1]) + [str(k[2][-1])] for k in keys if not res[k]]}
    return out, {"distinct_charts": len(jobs), "max_chart_cpu_s": round(max(cpu.values()), 2),
                 "total_worker_cpu_s": round(sum(cpu.values()), 1)}


def main():
    out = {"prime": PRIME, "seed": SEED, "J1": {}, "Y4": {}}
    for L in ("L1", "L2", "L3", "L1+", "L2+", "L3+"):
        out["J1"][L] = j1(L)
        print("J1", L, out["J1"][L], flush=True)
    out["Y4"], out["Y4_cpu"] = jy_all(("L1+", "L2+", "L3+"))
    print("Y4", out["Y4_cpu"], flush=True)
    fro, amd = ("L1", "L2", "L3"), ("L1+", "L2+", "L3+")
    # every node lies in the open orbit of the face (wA, r2), (wA, r3) or (wA, r2, r3); the chart
    # containing all of them has the largest point count
    out["frozen_lifts_node_count"] = {L: max(e.get("n_points", 0) for e in out["J1"][L]["non_unit_charts"]) for L in fro}
    out["frozen_lifts_all_singular_points_ODP"] = all(
        e["dim_over_Q"] == 0 and e["tjurina_length"] == e["n_points"] for L in fro for e in out["J1"][L]["non_unit_charts"])
    out["C01_base_lift_smooth"] = {L: not out["J1"][L]["non_unit_charts"] for L in fro + amd}
    out["C02_crepant"] = {L: all(m == 1 for m in out["J1"][L]["multiplicities"]) for L in fro + amd}
    out["C04_Y4_smooth"] = {L: not out["Y4"][L]["non_unit"] for L in amd}
    return out


if __name__ == "__main__":
    res = main()
    (HERE / "task2_smooth.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
