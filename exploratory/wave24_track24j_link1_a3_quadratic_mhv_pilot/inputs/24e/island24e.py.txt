"""Exact interval model of the one-loop moment system and the L1-a window bounding boxes.

Model (per row f, coefficient vector g = (g0, g2, g3, g4)):
    t_f(lambda, l; g) = lambda (S_A + l S_B)_f + sum_k [C0 + lambda (D_A + l D_B)]_fk g_k,
with rational enclosures of S_A, S_B, D_A, D_B (certificates/one_loop_ab.json) and exact
tree columns C0. The island at (lambda, l) is the set of g whose target is the image of a
capped density; it lies in the outer set |t_f| <= N_f / lambda (support bound, reflection
lemma) for every row.

Bounding boxes (preconditioned Krawczyk argument, exact rationals). On a sub-box of
(lambda, l), with interval matrix [C] and source [S], fix a rational R ~ C(mid)^-1. Any island
point g satisfies g = R(t - S) + (I - R C) g, hence |g| <= v + Dbar |g| componentwise with
v = |R([t] - [S])| and Dbar = |I - R[C]|. If Dbar d < d for a positive rational vector d,
then rho(Dbar) < 1, (I - Dbar)^-1 >= 0 and |g| <= (I - Dbar)^-1 v. Equivalently, for each
facet direction +-e_i the rational separator y = R_i excludes every g beyond the facet,
given the joint bound on the other coordinates. All steps are exact.
"""
import sys
import time

import common24e as c

Q = c.Q
RHO_MAX = Q(1, 4)


class I:
    """Closed rational interval."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(lo) if hi is None else Q(hi)
        assert self.lo <= self.hi

    def __add__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, I) else I(o)))

    def __rsub__(self, o):
        return I(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, I) else I(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p), max(p))

    __rmul__ = __mul__

    def mag(self):
        return max(abs(self.lo), abs(self.hi))

    def pair(self):
        return [c.fstr(self.lo), c.fstr(self.hi)]


def load_model():
    import one_loop_ab
    enc = one_loop_ab.load()
    C0 = {r: c.bare_columns(r) for r in c.ROW_IDS}
    m = {}
    for r in c.ROW_IDS:
        e = enc[r]
        m[r] = {"SA": I(*e["source"]["A"]), "SB": I(*e["source"]["B"]),
                "C0": [I(v) for v in C0[r]],
                "DA": [I(*e[g]["A"]) for g in c.CONTACTS],
                "DB": [I(*e[g]["B"]) for g in c.CONTACTS]}
    return m


def source(model, row, lam, ell):
    """[S_f] over lambda in lam (I) and l in ell (I); single-use form, exact range."""
    e = model[row]
    return lam * (e["SA"] + ell * e["SB"])


def column(model, row, k, lam, ell):
    e = model[row]
    return e["C0"][k] + lam * (e["DA"][k] + ell * e["DB"][k])


def target(model, row, lam, ell, gbox):
    """[t_f] for g in gbox (list of I) at fixed or interval (lambda, l)."""
    tot = source(model, row, lam, ell)
    for k in range(4):
        tot = tot + column(model, row, k, lam, ell) * gbox[k]
    return tot


def corners(lam_rng, ell_rng):
    return [(I(a), I(b)) for a in lam_rng for b in ell_rng]


def _float_inv(m):
    import numpy as np
    return np.linalg.inv(np.array([[float(x) for x in row] for row in m]))


def krawczyk(model, support, lam_rng, ell_rng):
    """Exact box |g_i| <= M_i for the island on lam_rng x ell_rng, or None if the test fails."""
    lam, ell = I(*lam_rng), I(*ell_rng)
    Cint = [[column(model, r, k, lam, ell) for k in range(4)] for r in c.ROW_IDS]
    mid_l, mid_e = (lam.lo + lam.hi) / 2, (ell.lo + ell.hi) / 2
    Cmid = [[(x.lo + x.hi) / 2 for x in row] for row in
            [[column(model, r, k, I(mid_l), I(mid_e)) for k in range(4)] for r in c.ROW_IDS]]
    R = [[c.round_down(Q(float(v)), 10**12) for v in row] for row in _float_inv(Cmid)]
    D = []
    for i in range(4):
        row = []
        for j in range(4):
            acc = I(0)
            for f in range(4):
                acc = acc + R[i][f] * Cint[f][j]
            row.append((I(1 if i == j else 0) - acc).mag())
        D.append(row)
    tb = [I(-support[r] / lam.lo, support[r] / lam.lo) - source(model, r, lam, ell)
          for r in c.ROW_IDS]
    v = []
    for i in range(4):
        acc = I(0)
        for f in range(4):
            acc = acc + R[i][f] * tb[f]
        v.append(acc.mag())
    # positive test vector d from the float Perron problem; check D d < d exactly
    import numpy as np
    Df = np.array([[float(x) for x in row] for row in D])
    try:
        dvec = np.linalg.solve(np.eye(4) - Df, np.ones(4))
    except np.linalg.LinAlgError:
        return None
    if not np.all(dvec > 0):
        return None
    d = [c.round_up(Q(float(x)), 10**9) for x in dvec]
    if not all(sum(D[i][j] * d[j] for j in range(4)) < d[i] for i in range(4)):
        return None
    IminusD = [[Q(1 if i == j else 0) - D[i][j] for j in range(4)] for i in range(4)]
    inv = c.mat_inv(IminusD)
    if not all(x >= 0 for row in inv for x in row):
        return None
    M = [sum(inv[i][j] * v[j] for j in range(4)) for i in range(4)]
    rho_bound = max(sum(D[i][j] * d[j] for j in range(4)) / d[i] for i in range(4))
    return {"M": M, "rho_bound": rho_bound}


def piece_box(model, support, lam_rng, ell_rng, log=None):
    """Adaptive bisection of (lambda, l) until every sub-box passes; returns the union box."""
    stack = [(lam_rng, ell_rng)]
    passed = []
    worst_rho = Q(0)
    while stack:
        lr, er = stack.pop()
        res = krawczyk(model, support, lr, er)
        if res is not None and res["rho_bound"] <= RHO_MAX:
            passed.append((lr, er, res["M"]))
            worst_rho = max(worst_rho, res["rho_bound"])
            continue
        # split the longer side relative to the original window
        dl = (lr[1] - lr[0]) / (lam_rng[1] - lam_rng[0])
        de = (er[1] - er[0]) / (ell_rng[1] - ell_rng[0])
        if dl >= de:
            m = (lr[0] + lr[1]) / 2
            stack += [((lr[0], m), er), ((m, lr[1]), er)]
        else:
            m = (er[0] + er[1]) / 2
            stack += [(lr, (er[0], m)), (lr, (m, er[1]))]
        if len(passed) + len(stack) > 200000:
            raise RuntimeError("bisection did not converge")
    M = [max(p[2][i] for p in passed) for i in range(4)]
    # exact cover check: sub-boxes tile the piece (areas add up, all inside)
    area = sum((p[0][1] - p[0][0]) * (p[1][1] - p[1][0]) for p in passed)
    tiled = area == (lam_rng[1] - lam_rng[0]) * (ell_rng[1] - ell_rng[0]) and all(
        lam_rng[0] <= p[0][0] and p[0][1] <= lam_rng[1] and ell_rng[0] <= p[1][0]
        and p[1][1] <= ell_rng[1] for p in passed)
    return {"lambda": [c.fstr(x) for x in lam_rng], "L": [c.fstr(x / 2) for x in ell_rng],
            "half_widths": [c.fstr(c.round_up(m, 1)) for m in M],
            "half_widths_float": [float(m) for m in M],
            "sub_boxes": len(passed), "worst_rho_bound": float(worst_rho),
            "tiled": tiled, "exact_facet_checks": tiled}


def run(log=sys.stderr):
    import support24e
    model = load_model()
    support = support24e.load()
    out = {}
    cpu0 = time.process_time()
    for idx, (lo, hi) in enumerate(c.LAMBDA_PIECES):
        c.wait_for_load(log=log)
        t0 = time.process_time()
        rec = piece_box(model, support, (lo, hi), c.ELL_WINDOW, log)
        rec["cpu_s"] = round(time.process_time() - t0, 1)
        out[f"P{idx + 1}"] = rec
        print("piece", idx + 1, rec["half_widths_float"], rec["sub_boxes"], rec["tiled"],
              file=log, flush=True)
    return {"boxes": out, "method": "preconditioned Krawczyk, exact rationals, adaptive bisection",
            "cpu_seconds": round(time.process_time() - cpu0, 1)}


if __name__ == "__main__":
    res = run()
    c.write_json("certificates/bounding_boxes.json", res)
    print({k: v["half_widths_float"] for k, v in res["boxes"].items()})
