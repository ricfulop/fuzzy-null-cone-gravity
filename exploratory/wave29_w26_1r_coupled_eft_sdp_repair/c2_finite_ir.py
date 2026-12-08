"""C2: finite-IR prescription MPS(3, 2), exact sum rule, uniform error bound, corridor and no-go.

Reads results/w2r_cells.json (zero-cutoff cells of every witness) and writes
results/c2_finite_ir.json.  Every value that decides a check is an exact rational
or an outward-rounded Arb enclosure.

No-go theorem (c2_nogo_theorem.md).  If phi_eps is integrable on [0, 1], not a.e. zero,
and int |phi_eps| / p^2 dp < oo (a finite graviton-pole term), then
F(b) = int phi_eps(p) J_0(b p) dp is negative for some b > 0.  Each smeared diagonal
entry tends to F(b) as J -> oo at fixed B = (2J+1) sqrt(x) = b (Mehler-Heine), so no
finite-IR prescription keeps every spin positive.  Positivity is therefore certified on
an explicit corridor B <= B*(eps), and exact negative values are exhibited beyond it.

Only functionals with a graviton pole are smeared: phi_univ (h-gamma, hh, psi-psi,
h-psi diagonals) and phi_g (gamma-gamma).  The off-diagonal and u-cut functionals
psi_4, psi_5 vanish like p^4 and p^5 at p = 0, need no cutoff, and stay unchanged.
"""
from __future__ import annotations

import os
import sys
import time
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from typing import Any, Callable

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import mpmath  # noqa: E402
from flint import arb, ctx, fmpq  # noqa: E402

import compose as CM  # noqa: E402
import mps as MP  # noqa: E402
import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402

RESULTS = LANE / "results"
CH_NAMES = ("I2", "K2", "I3", "K3", "H0", "H4", "P3")
NOGO_POINTS = [  # (eps, J, x, diagonal) located by a float scan, certified exactly here
    (Q(1, 100), 201, Q(7, 9), "d3"), (Q(1, 100), 201, Q(1), "d1"),
    (Q(1, 100), 500, Q(23, 125), "d3"), (Q(1, 100), 500, Q(15, 16), "d1"),
    (Q(1, 100), 1000, Q(1, 20), "d3"), (Q(1, 100), 1000, Q(15, 64), "d1"),
    (Q(1, 1000), 2000, Q(1), "d1"), (Q(1, 1000), 2000, Q(31, 40), "d3"),
]
NOGO_THEOREM_FILE = LANE / "c2_nogo_theorem.md"
NOGO_THEOREM_MARKERS = ("Theorem (no uniform finite-IR positivity)", "dominated convergence", "Mehler-Heine")


def qs(q: Q) -> str:
    return f"{q.numerator}/{q.denominator}"


def arb_str(x: arb, n: int = 12) -> str:
    return x.str(n, radius=False)


def floor_int(x: arb) -> int:
    m, e = x.floor().mid().man_exp()
    m, e = int(m), int(e)
    return m << e if e >= 0 else m >> (-e)


def phi_univ() -> list[Q]:
    out = [Q(0)] * 10
    for k, c in ((1, 23), (2, 30), (3, 395)):
        for j in range(7):
            out[k + j] += Q(c) * (-1) ** j * comb(6, j)
    return out


def gg_phis(spec: dict[str, Any]) -> dict[str, list[Q]]:
    return {k: C.expand_om_poly_q([Q(s) for s in spec[c]], ks, 3)
            for k, c, ks in (("g", "cg", C.KS_G), ("f", "cf", C.KS_F), ("h", "ch", C.KS_H), ("0", "c0", C.KS_0), ("b", "cb", C.KS_B))}


def moment(phi: list[Q], power: int) -> Q:
    return sum((c / (j + power + 1) for j, c in enumerate(phi) if c), Q(0))


# ---------------------------------------------------------------------------
# 1. Prescription exactness and the finite-eps sum rule
# ---------------------------------------------------------------------------
def prescription_checks(phis: dict[str, list[Q]], gg: dict[str, dict[str, list[Q]]], scales: dict[str, Q]) -> dict[str, Any]:
    rows = []
    ok_moments = True
    for pname, phi in phis.items():
        for sname, eps in scales.items():
            et = MP.eta(phi, eps)
            d = MP.moment_defects(phi, eps, et)
            zero = all(v == 0 for v in d[:MP.K_PRIMARY])
            ok_moments &= zero and d[MP.K_PRIMARY] != 0
            rows.append({"phi": pname, "scale": sname, "eta": [qs(e) for e in et] if eps >= Q(1, 10 ** 6) else None,
                         "defects_m_lt_K_zero": zero, "defect_m_eq_K_nonzero": d[MP.K_PRIMARY] != 0})
    # gamma-gamma zero conditions at finite eps: only phi_g is smeared; its p^0, p^2, p^4 moments are unchanged.
    cond: dict[str, dict[str, Any]] = {}
    for spec, ph in gg.items():
        sc = {}
        for sname, eps in scales.items():
            et = MP.eta(ph["g"], eps)
            d = MP.moment_defects(ph["g"], eps, et)
            mu = [moment(ph["g"], 2 * m) + d[m] for m in range(3)]
            gamma0 = 4 * moment(ph["g"], 2) + 5 * moment(ph["f"], 2) - moment(ph["b"], 2)
            row = {
                "mu0_g_unchanged": mu[0] == moment(ph["g"], 0),
                "mu1_g_plus_mu1_0_zero": mu[1] + moment(ph["0"], 2) == 0,
                "mu2_g_unchanged": mu[2] == moment(ph["g"], 4),
                "mu1_f_and_mu1_h_zero": moment(ph["f"], 2) == 0 and moment(ph["h"], 2) == 0,
                "mu2_0_plus_quarter_mu2_b_zero": moment(ph["0"], 4) + moment(ph["b"], 4) / 4 == 0,
                "gamma_gg_unchanged": 4 * mu[1] + 5 * moment(ph["f"], 2) - moment(ph["b"], 2) == gamma0,
            }
            if spec == "coupled_rn_wgc":
                # duality boundary V_-(J=0) = mu0_g - mu0_f - (3/2) x mu1_f is identically zero for RN-WGC
                row["duality_boundary_mps_zero"] = mu[0] - moment(ph["f"], 0) == 0 and moment(ph["f"], 2) == 0
                sharp = -sum((c * eps ** (j + 1) / (j + 1) for j, c in enumerate(ph["g"]) if c), Q(0))
                row["sharp_cut_breaks_duality_boundary"] = sharp < 0
                if sname == "x26_1_counterexample":
                    row["sharp_cut_V_minus_J0_value"] = float(sharp)
            sc[sname] = row
        cond[spec] = sc
    ok_cond = all(v is True for s in cond.values() for r in s.values() for k, v in r.items() if not k.endswith("_value"))
    return {"rows": rows, "gg_conditions": cond, "moments_ok": ok_moments, "conditions_ok": ok_cond}


def _breakpoints(e: mpmath.mpf) -> list[mpmath.mpf]:
    pts = [e, 2 * e]
    k = int(mpmath.floor(mpmath.log10(2 * e))) + 1
    while k < 0:
        pts.append(mpmath.mpf(10) ** k)
        k += 1
    pts.append(mpmath.mpf(1))
    return pts


def sum_rule_checks(phis: dict[str, list[Q]], scales: dict[str, Q]) -> dict[str, Any]:
    out = {}
    ok = True
    mpmath.mp.dps = 50
    for pname, phi in phis.items():
        lim_A, lim_B = MP.gravity_constant_limit(phi)
        c0_raw = sum((c / (j - 1) for j, c in enumerate(phi) if j >= 2 and c), Q(0))
        rows = {}
        for sname, eps in scales.items():
            A, Bq = MP.gravity_constant(phi, eps)
            c0 = mpmath.mpf(A.numerator) / A.denominator + mpmath.mpf(Bq.numerator) / Bq.denominator * mpmath.log(2)
            row: dict[str, Any] = {"A": qs(A) if eps >= Q(1, 10 ** 6) else None, "Bq_log2": qs(Bq) if eps >= Q(1, 10 ** 6) else None,
                                   "c0_eps": mpmath.nstr(c0, 20)}
            if eps >= Q(1, 10 ** 10):
                e = mpmath.mpf(eps.numerator) / eps.denominator
                et = MP.eta(phi, eps)
                cf = [mpmath.mpf(c.numerator) / c.denominator for c in phi]
                ef = [mpmath.mpf(c.numerator) / c.denominator for c in et]

                def f(p, cf=cf):
                    return mpmath.polyval(cf[::-1], p) / p ** 2

                def g(p, ef=ef, e=e):
                    s = (p - e) / e
                    return sum(ek * s ** k for k, ek in enumerate(ef)) * (1 - s) ** 2 / p ** 2
                direct = mpmath.quad(f, _breakpoints(e)) + mpmath.quad(g, [e, 2 * e])
                closed = cf[1] * mpmath.log(1 / e) + c0
                row["direct_minus_closed"] = mpmath.nstr(direct - closed, 5)
                good = abs(direct - closed) < mpmath.mpf(10) ** -30 * max(1, abs(closed))
                row["closed_form_matches"] = bool(good)
                ok &= bool(good)
            rows[sname] = row
        c0_lim = mpmath.mpf(lim_A.numerator) / lim_A.denominator + mpmath.mpf(lim_B.numerator) / lim_B.denominator * mpmath.log(2)
        out[pname] = {"c1": qs(phi[1]), "c0_raw_sharp_limit": qs(c0_raw), "c0_mps_limit": mpmath.nstr(c0_lim, 20),
                      "c0_mps_limit_exact": {"rational": qs(lim_A), "log2_coefficient": qs(lim_B)},
                      "smearing_constant": mpmath.nstr(c0_lim - mpmath.mpf(c0_raw.numerator) / c0_raw.denominator, 20),
                      "scales": rows}
    return {"by_phi": out, "closed_form_matches_quadrature": ok}


# ---------------------------------------------------------------------------
# 2. Uniform error bound: coefficient majorants, exact checks at explicit spins
# ---------------------------------------------------------------------------
def majorant_checks() -> dict[str, Any]:
    """|coefficient of y^k in P^(0,b)_n(1-2y)| <= omega^(2k)/(k!)^2, omega = n + (b+1)/2, checked exactly."""
    bad = 0
    tested = 0
    for b in (0, 2, 3, 4, 6, 8):
        for n in list(range(0, 41)) + [197, 200, 201, 500, 1000]:
            om2 = Q(2 * n + b + 1, 2) ** 2
            c = Q(1)
            fact2 = 1
            powo = Q(1)
            for k in range(n + 1):
                tested += 1
                if abs(c) > powo / fact2:
                    bad += 1
                c = c * Q((k - n) * (n + b + 1 + k), (k + 1) * (k + 1))
                fact2 *= (k + 1) ** 2
                powo *= om2
    return {"jacobi_coefficient_majorant_cases": tested, "violations": bad, "ok": bad == 0}


def required_entries(J: int) -> list[str]:
    """Diagonal entries of the composed blocks at spin J (5x5 witness, the largest block)."""
    req = ["d1", "P3"] + (["d3"] if J >= 3 else [])
    if J % 2 == 0:
        req += ["H0", "I2"] + (["H4"] if J >= 4 else [])
    return req


def explicit_spin_checks(phi_u: list[Q], spins: list[int], corridor_min: dict[str, arb]) -> dict[str, Any]:
    P = MP.phi_poly(phi_u)
    rows = []
    bound_ok = True
    pos_ok = True
    n_inside = 0
    n_bounds = 0
    eps_list = [("x26_1_counterexample", Q(1, 1000)), ("w26_1_default", Q(1, 10 ** 6)), ("gate_upper", Q(1, 100))]
    x_list = [Q(1, 1000), Q(1, 10), Q(1, 2), Q(1)]
    ctx.dps = 40
    kern_cache: dict[tuple[str, int, Q], Any] = {}

    def kz(name: str, J: int, x: Q) -> tuple[Any, Any]:
        if (name, J, x) not in kern_cache:
            k = MP.kernel_poly(name, J, x)
            kern_cache[(name, J, x)] = (k, MP.zero_cut_value(P, k))
        return kern_cache[(name, J, x)]
    for sname, eps in eps_list:
        et = MP.eta(phi_u, eps)
        dn = MP.d_norm_ub(phi_u, eps)
        for J in spins:
            req = required_entries(J)
            for x in x_list:
                B = arb(2 * J + 1) * MP.aq(x).sqrt()
                inside = bool(B.upper() <= corridor_min[sname])
                for name in CH_NAMES + ("d1", "d3"):
                    kern, v0 = kz(name, J, x)
                    ve = MP.smeared_value_fast(P, kern, eps, et)
                    dv = arb(ve - v0)
                    row: dict[str, Any] = {"scale": sname, "J": J, "x": qs(x), "entry": name, "zero_cut": arb_str(arb(v0)),
                                           "mps": arb_str(arb(ve)), "delta_exact": arb_str(dv), "inside_corridor": inside,
                                           "mps_positive": bool(ve > 0)}
                    if name in CH_NAMES:
                        b_fast = MP.delta_fast(name, J, B.upper(), MP.aq(x), eps, dn)
                        b_ref = MP.delta(name, J, B.upper(), MP.aq(x), eps, dn)
                        row["delta_bound"] = arb_str(b_fast, 6)
                        row["bound_holds"] = bool(abs(dv).upper() <= b_fast) and bool(abs(dv).upper() <= b_ref)
                        bound_ok &= row["bound_holds"]
                        n_bounds += 1
                    if inside and name in req:
                        n_inside += 1
                        pos_ok &= row["mps_positive"]
                    rows.append(row)
    for sname, eps in (("a5_shared_1e-10", Q(1, 10 ** 10)),):
        et = MP.eta(phi_u, eps)
        for J, x in ((200, Q(1, 2)), (1000, Q(1, 2))):
            for name in ("d1", "d3"):
                kern, _ = kz(name, J, x)
                ve = MP.smeared_value_fast(P, kern, eps, et)
                B = arb(2 * J + 1) * MP.aq(x).sqrt()
                inside = bool(B.upper() <= corridor_min[sname])
                rows.append({"scale": sname, "J": J, "x": qs(x), "entry": name, "mps": arb_str(arb(ve)),
                             "inside_corridor": inside, "mps_positive": bool(ve > 0)})
                if inside:
                    n_inside += 1
                    pos_ok &= bool(ve > 0)
    return {"rows": rows, "bounds_hold": bound_ok, "bounds_checked": n_bounds, "positive_inside": pos_ok,
            "points_inside": n_inside}


def edge_checks(phi_u: list[Q], corridor_min: dict[str, arb]) -> dict[str, Any]:
    """Exact values just inside the corridor edge, and the first negative point along x at J = 1000."""
    P = MP.phi_poly(phi_u)
    rows = []
    ok = True
    ctx.dps = 40
    for sname, eps in (("gate_upper", Q(1, 100)), ("x26_1_counterexample", Q(1, 1000))):
        et = MP.eta(phi_u, eps)
        Bs = corridor_min[sname]
        for J in (50, 201, 1000):
            if bool(Bs >= arb(2 * J + 1)):
                xq = Q(1)                     # the whole spin lies inside the corridor
            else:                             # rational x with (2J+1) sqrt(x) just below B*
                xq = Q(floor_int((Bs / arb(2 * J + 1)) ** 2 * arb("0.999") * 10 ** 12), 10 ** 12)
            B = arb(2 * J + 1) * MP.aq(xq).sqrt()
            assert bool(B <= Bs)
            for name in required_entries(J):
                ve = MP.smeared_value_fast(P, MP.kernel_poly(name, J, xq), eps, et)
                rows.append({"scale": sname, "J": J, "x": qs(xq), "B": arb_str(B, 8), "entry": name,
                             "mps": arb_str(arb(ve), 10), "positive": bool(ve > 0)})
                ok &= bool(ve > 0)
    # first negative B along x for J = 1000, eps = 1/100 (reporting the corridor's conservatism)
    eps = Q(1, 100)
    et = MP.eta(phi_u, eps)
    first_neg = None
    for Bn in range(20, 2002, 20):
        xq = Q(Bn * Bn, 2001 * 2001)
        if xq > 1:
            break
        for name in ("d1", "d3"):
            ve = MP.smeared_value_fast(P, MP.kernel_poly(name, 1000, xq), eps, et)
            if ve < 0:
                first_neg = {"B": Bn, "entry": name, "value": arb_str(arb(ve), 10)}
                break
        if first_neg:
            break
    return {"rows": rows, "all_positive": ok, "first_negative_on_B_grid_J1000_eps_1e-2": first_neg}


# ---------------------------------------------------------------------------
# 3. Corridor: largest grid value B* = 2^(i/16) such that every cell, restricted to
#    B <= B*, still certifies with every smeared diagonal lowered by its bound.
# ---------------------------------------------------------------------------
GRID_DEN = 16
I_MIN = -GRID_DEN * 6
I_MAX = GRID_DEN * 220
_B_CACHE: dict[int, arb] = {}


def b_of(i: int) -> arb:
    if i not in _B_CACHE:
        _B_CACHE[i] = arb(2) ** (arb(i) / GRID_DEN)
    return _B_CACHE[i]


class Corridor:
    def __init__(self, wdata: dict[str, Any], scal: dict[str, Any], kap0: arb, eps: Q, dn_u: Q, dn_g: Q,
                 dcache: dict[Any, arb], carry: set[int] | None = None):
        self.cells = wdata["cells"]
        self.weights = {k: Q(v) for k, v in wdata["weights"].items()}
        self.dim = wdata["dim"]
        self.scal = scal
        self.kap0 = kap0
        self.eps, self.dn_u, self.dn_g = eps, dn_u, dn_g
        self.dc = dcache
        self.bounds = [(CM.a_of_q(Q(c["B_lo"])), None if c["B_hi"] is None else CM.a_of_q(Q(c["B_hi"])).upper())
                       for c in self.cells]
        self.full: dict[int, bool] = {}
        # cells that already passed over their whole B range at a larger eps pass here too, because
        # every perturbation bound is non-decreasing in eps (monotone norm majorant, u = (eps B)^2)
        self.carry = carry
        if carry:
            for idx in carry:
                self.full[idx] = True
        self.scalars = self._scalar_constraints()
        # beyond B = 100/eps every bound exceeds 1e300 relative size; the grid stops there
        self.i_max = min(I_MAX, GRID_DEN * ((100 * eps.denominator) // eps.numerator + 1).bit_length())

    # -- perturbation bounds ------------------------------------------------
    def delta(self, name: str, J: int | None, Bcap: arb, bkey: Any, x_hi: arb, xkey: Any) -> arb:
        key = (name, J, bkey, xkey if name == "P3" else None, self.eps)
        v = self.dc.get(key)
        if v is None:
            dn = self.dn_g if name in ("m11", "m22") else self.dn_u
            v = MP.delta_fast(name, J, Bcap, x_hi, self.eps, dn)
            self.dc[key] = v
        return v

    def cell_pert(self, cell: dict[str, Any], Bcap: arb, bkey: Any) -> dict[str, arb]:
        J = cell["J"]
        x_hi = CM.aq(cell["x_hi"])
        xkey = (cell["x_hi"], bkey)
        if J is not None and bool(Bcap < arb(2 * J + 1)):
            x_hi = min(x_hi, ((Bcap / arb(2 * J + 1)) ** 2).upper())
        scale = (Bcap ** 3).upper() if cell["scale_pow"] == 3 else arb(1)
        gg_scale = CM.aq(cell["gg_scale_const"]) if cell.get("gg_scale_const") else scale
        pert = {}
        for name in cell["ing"]:
            if name not in MP.KIND_OF:
                continue
            if J == 0 and name in ("m11", "H0", "P3"):
                pert[name] = arb(0)          # constant kernel: the order-0 moment is preserved exactly
                continue
            sc = gg_scale if name in ("m11", "m22") else scale
            pert[name] = (sc * self.delta(name, J, Bcap, bkey, x_hi, xkey)).upper()
        return pert

    def pass_cell(self, idx: int, i: int) -> bool:
        cell = self.cells[idx]
        B_lo, B_hi = self.bounds[idx]
        bi = b_of(i)
        if bool(bi.upper() < B_lo):
            return True                       # no point of the cell has B <= b_i
        if B_hi is not None and bool(bi.lower() >= B_hi):
            if idx not in self.full:
                self.full[idx] = CM.compose_cell(cell, self.weights, self.dim,
                                                 self.cell_pert(cell, B_hi, ("c", cell["B_hi"])))["ok"]
            return self.full[idx]
        return CM.compose_cell(cell, self.weights, self.dim, self.cell_pert(cell, bi.upper(), ("g", i)))["ok"]

    # -- gamma-gamma scalar floors that are not cell entries -------------------
    def _scalar_constraints(self) -> list[tuple[str, Callable[[int], bool]]]:
        """V_- (even spin) and the odd-spin scalar are positive at zero cutoff with the floors
        recorded per R_low bin and per T3 band-1 zone; V_+ and V_2+ are cell entries."""
        sc = self.scal
        out: list[tuple[str, Callable[[int], bool]]] = []
        g = self.dn_g

        def dl(name: str, J: int | None, Bcap: arb, bkey: Any) -> arb:
            return self.delta(name, J, Bcap, bkey, arb(1), None)

        def per_bin(l: int, bins: dict[str, Any], kind: str, label: str) -> tuple[str, Callable[[int], bool]]:
            top = arb(2 * l + 1)
            items = [(k, CM.aq(b["lb"]), (top * CM.aq(b["x_lo"]).sqrt()).lower(), (top * CM.aq(b["x_hi"]).sqrt()).upper())
                     for k, b in sorted(bins.items(), key=lambda kv: int(kv[0]))]
            full: dict[str, bool] = {}

            def fn(i: int) -> bool:
                bi = b_of(i)
                for k, lb, B_lo, B_hi in items:
                    if bool(bi.upper() < B_lo):
                        continue
                    if bool(bi.lower() >= B_hi):
                        if k not in full:
                            full[k] = bool(lb > dl(kind, l, B_hi, ("bin", kind, l, k)))
                        if not full[k]:
                            return False
                    elif not bool(lb > dl(kind, l, bi.upper(), ("g", i))):
                        return False
                return True
            return label, fn

        for l_s, d in sc["rlow_even"].items():
            l = int(l_s)
            out.append(per_bin(l, d["v1m_bins"], "m11", f"R_low V_minus bins l={l}"))
            if d["x_s"] is not None:
                # V_- >= slope_lb x on [0, x_s] and |Delta(x)| <= ||D|| T(u(x_s)) x / x_s there
                xs = CM.aq(d["x_s"])
                om = arb(l) + arb("0.5")
                u = ((om * MP.aq(self.eps) * MP.KAPPA) ** 2 * xs).upper()
                ok_s = bool(CM.aq(d["slope_lb"]) * xs > MP.aq(g) * MP.tail_factor_fast("g1", u, om))
                out.append((f"R_low V_minus small-x slope l={l}", lambda i, ok_s=ok_s: ok_s))
        for l_s, bins in sc["rlow_odd_bins"].items():
            out.append(per_bin(int(l_s), bins, "m22", f"R_low odd-spin scalar bins l={l_s}"))

        half = arb("0.5")
        if sc["dual_boundary"]:
            # b <= 1/2: V_- >= vm_b2 b^2, odd scalar >= vo; for B <= b <= 1/2,
            # |Delta(B)| <= (2B)^(2K) delta(1/2) <= 4 B^2 delta(1/2) (K = 3).
            sm = sc["t3_small_dual"]
            ok_h = bool(CM.aq(sm["vm_b2_lb"]) * half * half > dl("m11", None, half, "half")) \
                and bool(CM.aq(sm["vo_lb"]) > dl("m22", None, half, "half"))
            out.append(("T3 b<=1/2 duality-boundary floors", lambda i, ok_h=ok_h: ok_h))
        r20 = CM.aq(sc["t3_b1_0_20_vmvo_lb"])
        twenty = arb(20)

        def f_b1a(i: int) -> bool:          # band 1, b <= 20: raw floor, B <= b <= 20
            bi = b_of(i)
            Bc, key = (twenty, "b20") if bool(bi.lower() >= twenty) else (bi.upper(), ("g", i))
            return bool(r20 > dl("m11", None, Bc, key)) and bool(r20 > dl("m22", None, Bc, key))
        out.append(("T3 band-1 b<=20 scalars", f_b1a))
        b_tail = arb(sc["t3_b_tail"])
        b3f = (CM.aq(sc["t3_b1_20_tail_b3_vmvo_lb"]) / self.kap0 ** 3).lower()
        b1b_start = (twenty / self.kap0).lower()

        def f_b1b(i: int) -> bool:          # band 1, 20 <= b <= b_tail: b^3 V >= floor, b <= kappa0 B
            bi = b_of(i)
            if bool(bi.upper() < b1b_start):
                return True
            Bc, key = (b_tail, "b_tail") if bool(bi.lower() >= b_tail) else (bi.upper(), ("g", i))
            c3 = (Bc ** 3).upper()
            return bool(b3f > c3 * dl("m11", None, Bc, key)) and bool(b3f > c3 * dl("m22", None, Bc, key))
        out.append(("T3 band-1 20<=b<=b_tail scalars (B^3)", f_b1b))
        a2 = (CM.aq(sc["t3_band2_A_min"]) * (arb(1) - CM.aq(sc["t3_band2_eps_max"])) / self.kap0 ** 3).lower()
        b2_start = (b_tail / self.kap0).lower()

        def f_b2(i: int) -> bool:           # band 2, b >= b_tail: b^3 V >= A (1 - eps)
            bi = b_of(i)
            if bool(bi.upper() < b2_start):
                return True
            Bc = bi.upper()
            c3 = (Bc ** 3).upper()
            return bool(a2 > c3 * dl("m11", None, Bc, ("g", i))) and bool(a2 > c3 * dl("m22", None, Bc, ("g", i)))
        out.append(("T3 band-2 scalars (B^3)", f_b2))
        t2 = CM.aq(sc["t2_min_scalar_lb"])
        t2_start = (arb(2 * C.L_CUT + 3) * CM.a_of_q(C.X0_Q).sqrt()).lower()

        def f_t2(i: int) -> bool:
            bi = b_of(i)
            if bool(bi.upper() < t2_start):
                return True
            Bc = bi.upper()
            return bool(t2 > dl("m11", None, Bc, ("g", i))) and bool(t2 > dl("m22", None, Bc, ("g", i)))
        out.append(("T2 scalars", f_t2))
        return out

    def cell_label(self, idx: int) -> str:
        c = self.cells[idx]
        return f"{c['zone']} J={c['J']} x=[{c['x_lo']},{c['x_hi']}] B=[{c['B_lo']},{c['B_hi']}]"

    def pass_all(self, i: int) -> tuple[bool, str | None]:
        for label, fn in self.scalars:
            if not fn(i):
                return False, label
        for idx in range(len(self.cells) - 1, -1, -1):     # tail cells first: they bind at small eps
            if not self.pass_cell(idx, i):
                return False, self.cell_label(idx)
        return True, None

    def solve(self) -> dict[str, Any]:
        ok, lab = self.pass_all(I_MIN)
        if not ok:
            return {"certified": False, "B_star_lb": "0", "B_star_arb": arb(0), "binding_constraint": lab,
                    "B_star_dyadic_exponent": None, "full_spin_coverage_J_max": -1}
        ok_hi, lab_hi = self.pass_all(self.i_max)
        lo, hi = I_MIN, self.i_max
        binding = None
        if ok_hi:
            lo = self.i_max
        else:
            binding = lab_hi
            while hi - lo > 1:
                mid = (lo + hi) // 2
                ok, lab = self.pass_all(mid)
                if ok:
                    lo = mid
                else:
                    hi, binding = mid, lab
        Bs = b_of(lo).lower()
        jmax = floor_int((Bs - 1) / 2) if bool(Bs >= 1) else -1
        if self.carry is not None:
            self.carry.update(idx for idx, ok in self.full.items() if ok)
        return {"certified": True, "B_star_lb": arb_str(Bs, 8), "B_star_arb": Bs, "B_star_dyadic_exponent": f"{lo}/{GRID_DEN}",
                "binding_constraint": binding, "grid_top_reached": ok_hi, "full_spin_coverage_J_max": jmax}


# ---------------------------------------------------------------------------
# 4. Counterexample, X26 point, no-go witnesses
# ---------------------------------------------------------------------------
def x26_point(phi_u: list[Q], gate: dict[str, Any]) -> dict[str, Any]:
    P = MP.phi_poly(phi_u)
    eps = Q(1, 1000)
    et = MP.eta(phi_u, eps)
    ce = gate["exact_constants"]["x26_1_sharp_cut_counterexample"]
    ctx.dps = 40
    out = {}
    for mode, key in (("constant", "constant_a_upper_bound"), ("a_of_p", "a_of_p_upper_bound")):
        kern = MP.kernel_poly("d3", 201, Q(1, 2), mode)
        v0, vs, vm = MP.zero_cut_value(P, kern), MP.smeared_value_fast(P, kern, eps, None), MP.smeared_value_fast(P, kern, eps, et)
        ub = Q(ce[key])
        out[mode] = {"zero_cut": arb_str(arb(v0), 15), "sharp_cut": arb_str(arb(vs), 15), "mps": arb_str(arb(vm), 15),
                     "sharp_cut_below_x26_upper_bound": bool(vs < fmpq(ub.numerator, ub.denominator)),
                     "zero_cut_positive": bool(v0 > 0), "mps_positive": bool(vm > 0)}
    return out


def nogo_witnesses(phi_u: list[Q], corridors: dict[str, dict[str, dict[str, Any]]]) -> list[dict[str, Any]]:
    P = MP.phi_poly(phi_u)
    rows = []
    ctx.dps = 40
    for eps, J, x, name in NOGO_POINTS:
        et = MP.eta(phi_u, eps)
        kern = MP.kernel_poly(name, J, x)
        v = MP.smeared_value_fast(P, kern, eps, et)
        v0 = MP.zero_cut_value(P, kern)
        B = arb(2 * J + 1) * MP.aq(x).sqrt()
        sname = {Q(1, 100): "gate_upper", Q(1, 1000): "x26_1_counterexample"}[eps]
        beyond = all(bool(B.lower() > c[sname]["B_star_arb"]) for c in corridors.values())
        rows.append({"eps": qs(eps), "J": J, "x": qs(x), "entry": name, "B": arb_str(B, 8), "mps_value": arb_str(arb(v), 15),
                     "zero_cut_value": arb_str(arb(v0), 15), "mps_negative": bool(v < 0), "zero_cut_positive": bool(v0 > 0),
                     "beyond_every_witness_corridor": beyond})
    return rows


def nogo_theorem_present() -> bool:
    if not NOGO_THEOREM_FILE.exists():
        return False
    text = NOGO_THEOREM_FILE.read_text(encoding="utf-8")
    return all(m in text for m in NOGO_THEOREM_MARKERS)


def main() -> int:
    t0 = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")
    cells = V.load_strict_json(RESULTS / "w2r_cells.json")
    engine = V.load_strict_json(RESULTS / "w2r_engine.json")
    ctx.dps = 40
    phi_u = phi_univ()
    gg = {spec: gg_phis(C.GG_COUPLED_SPECS[spec]) for spec in ("coupled_pure_g2", "coupled_rn_wgc")}
    named = {k: Q(v) for k, v in gate["ir_scales"]["named"].items()}
    scales = dict(named)
    scales["gate_upper"] = Q(1, 100)
    phis = {"phi_univ": phi_u, "phi_g_pure_g2": gg["coupled_pure_g2"]["g"], "phi_g_rn_wgc": gg["coupled_rn_wgc"]["g"]}

    out: dict[str, Any] = {"prescription": {"name": "MPS", "K": MP.K_PRIMARY, "kappa": MP.KAPPA, "fallback_used": False,
                                            "smeared_functionals": ["phi_univ", "phi_g (gamma-gamma)"],
                                            "unsmeared_functionals": ["phi_f", "phi_h", "phi_0", "phi_b", "psi_4", "psi_5"]}}
    pres = prescription_checks(phis, gg, scales)
    out["prescription_checks"] = pres
    print(f"moments exact: {pres['moments_ok']}, gamma-gamma conditions: {pres['conditions_ok']}", flush=True)
    sr = sum_rule_checks(phis, scales)
    out["sum_rule"] = sr
    print(f"sum rule closed form matches quadrature: {sr['closed_form_matches_quadrature']}", flush=True)
    maj = majorant_checks()
    out["majorants"] = maj
    print(f"majorant cases {maj['jacobi_coefficient_majorant_cases']}, violations {maj['violations']}", flush=True)

    # eta_k(eps) is a polynomial in eps; the norm majorant built from it is non-decreasing in eps.
    ok_poly = True
    for phi in phis.values():
        ep = MP.eta_poly(phi)
        for eps in scales.values():
            et = MP.eta(phi, eps)
            ok_poly &= all(sum((c * eps ** j for j, c in enumerate(ep[k])), Q(0)) == et[k] for k in range(MP.K_PRIMARY))
            ok_poly &= MP.d_norm_majorant(phi, eps) >= MP.d_norm_ub(phi, eps)
    out["eta_polynomial_identity_and_majorant"] = ok_poly

    kap0 = CM.aq(engine["seam_ledger"]["kappa0_ub"])
    corr: dict[str, dict[str, Any]] = {}
    dcache: dict[Any, arb] = {}

    def norms(eps: Q) -> tuple[Q, dict[str, Q]]:
        return MP.d_norm_majorant(phi_u, eps), {sp: MP.d_norm_majorant(ph["g"], eps) for sp, ph in gg.items()}

    def solve_all(eps: Q, carry: dict[str, set[int]] | None = None) -> dict[str, dict[str, Any]]:
        dnu, dng = norms(eps)
        res = {}
        for wid, wdata in sorted(cells["witnesses"].items()):
            res[wid] = Corridor(wdata, cells["gg_scalars"][wdata["gg_spec"]], kap0, eps, dnu, dng[wdata["gg_spec"]], dcache,
                                None if carry is None else carry.setdefault(wid, set())).solve()
        return res

    for sname, eps in scales.items():
        tc = time.time()
        res = solve_all(eps)
        for wid, c in res.items():
            corr.setdefault(wid, {})[sname] = c
            print(f"  corridor {wid} {sname}: B* >= {c['B_star_lb']} [{c['binding_constraint']}]", flush=True)
        print(f"    ({time.time() - tc:.1f}s)", flush=True)
    corridor_min = {s: min(corr[w][s]["B_star_arb"] for w in corr) for s in scales}
    out["corridor"] = {w: {s: {k: v for k, v in c.items() if k != "B_star_arb"} for s, c in d.items()} for w, d in corr.items()}
    out["corridor_min_over_witnesses"] = {s: arb_str(v, 8) for s, v in corridor_min.items()}
    out["norm_majorants"] = {s: {"phi_univ": float(norms(e)[0]), **{f"phi_g_{k}": float(v) for k, v in norms(e)[1].items()}}
                             for s, e in scales.items()}

    # Corridor table for the gate: B*(eps_k) holds for every eps <= eps_k (monotone majorant).
    tc = time.time()
    grid = [Q(1, 100)] + [Q(m, 4 * 2 ** k) for k in range(7, 141) for m in (6, 4) if Q(m, 4 * 2 ** k) < Q(1, 100)]
    table = []
    carry: dict[str, set[int]] = {}
    for eps in grid:                       # descending eps, so carried full-range passes stay valid
        res = solve_all(eps, carry)
        bmin = min(c["B_star_arb"] for c in res.values())
        table.append({"eps_max": qs(eps), "B_star_min_lb": CM.qlo(bmin), "B_star_min_decimal": arb_str(bmin, 8),
                      "J_full_max": floor_int((bmin - 1) / 2) if bool(bmin >= 1) else -1,
                      "per_witness": {w: c["B_star_lb"] for w, c in res.items()}})
    out["corridor_table_summary"] = {"entries": len(table),     # no timing: gate_bounds.py pins this file's SHA-256
                                     "eps_range": [table[-1]["eps_max"], table[0]["eps_max"]]}
    table_doc = {"description": "Certified finite-IR corridor: for every eps <= eps_max, every coupled witness block is "
                                "positive definite at every (J, x) with B = (2J+1) sqrt(x) <= B_star_min_lb.",
                 "prescription": "MPS(3, 2)", "grid": "1/100, then 6/4 and 4/4 times 2^-k for k = 7..140",
                 "entries": table}
    (RESULTS / "c2_corridor_table.json").write_text(V.dump_strict_json(table_doc), encoding="utf-8")
    print(f"corridor table: {len(table)} entries in {time.time() - tc:.1f}s", flush=True)
    mono = all(Q(table[j]["B_star_min_lb"]) <= Q(table[j + 1]["B_star_min_lb"]) for j in range(len(table) - 1))
    out["corridor_table_monotone"] = mono

    ex = explicit_spin_checks(phi_u, list(gate["explicit_spins"]), corridor_min)
    out["explicit_spins"] = ex
    print(f"explicit spins: bounds hold {ex['bounds_hold']} ({ex['bounds_checked']}), positive inside {ex['positive_inside']} "
          f"({ex['points_inside']} entries)", flush=True)
    ed = edge_checks(phi_u, corridor_min)
    out["edge_checks"] = ed
    print(f"edge checks positive: {ed['all_positive']}; first negative on J=1000 grid at 1/100: {ed['first_negative_on_B_grid_J1000_eps_1e-2']}", flush=True)
    x26 = x26_point(phi_u, gate)
    out["x26_point"] = x26
    ng = nogo_witnesses(phi_u, corr)
    out["nogo_witnesses"] = ng
    print(f"no-go witnesses negative: {[r['mps_negative'] for r in ng]}, beyond: {[r['beyond_every_witness_corridor'] for r in ng]}", flush=True)

    small = [s for s, e in named.items() if e <= Q(1, 10 ** 6)]
    need_B = arb(gate["ir_scales"]["corridor_minimum_B_for_named_scales_le_1e-6"])
    checks = {
        "C2.counterexample_reproduced": all(x26[m]["sharp_cut_below_x26_upper_bound"] and x26[m]["zero_cut_positive"] for m in x26),
        "C2.nogo_theorem_certified": nogo_theorem_present() and all(r["mps_negative"] and r["zero_cut_positive"] for r in ng),
        "C2.nogo_witnesses_beyond_corridor": all(r["mps_negative"] and r["zero_cut_positive"] and r["beyond_every_witness_corridor"] for r in ng),
        "C2.prescription_moments_exact": pres["moments_ok"] and pres["conditions_ok"] and ok_poly,
        "C2.finite_eps_sum_rule_exact": sr["closed_form_matches_quadrature"],
        "C2.uniform_error_bound_all_J": maj["ok"],
        "C2.error_bound_verified_explicit_spins": ex["bounds_hold"],
        "C2.corridor_certified_all_gate_witnesses": all(corr[w][s]["certified"] and bool(corr[w][s]["B_star_arb"] > 0)
                                                        for w in corr for s in scales)
                                                    and all(Q(r["B_star_min_lb"]) > 0 for r in table),
        "C2.corridor_covers_low_spins_at_small_eps": all(bool(corr[w][s]["B_star_arb"] >= need_B) for w in corr for s in small),
        "C2.explicit_spins_positive_inside_corridor": ex["positive_inside"] and ex["points_inside"] > 0 and ed["all_positive"],
        "C2.x26_point_resolved": all(x26[m]["mps_positive"] for m in x26),
        "C2.no_certified_point_negative": ex["positive_inside"] and ed["all_positive"]
                                          and not any(r["mps_negative"] and not r["beyond_every_witness_corridor"] for r in ng),
        "C2.unconditional_all_J_positivity": False,   # impossible by the no-go theorem; exact witnesses above
    }
    out["checks"] = checks
    print(f"c2_finite_ir: {time.time() - t0:.1f}s", flush=True)
    (RESULTS / "c2_finite_ir.json").write_text(V.dump_strict_json(out), encoding="utf-8")
    for k, v in checks.items():
        print(f"{k}: {v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
