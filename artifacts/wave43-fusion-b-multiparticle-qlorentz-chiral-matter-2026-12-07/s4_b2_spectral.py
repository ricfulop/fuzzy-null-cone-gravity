"""Stage 4 (Test B2): does the finite-level 2B background soften the SM48 spin-2 absorptive density enough for
INV-3's zero-pole condition?

Gating model B2Q (design_gate.json B2.gating_model_B2Q), INV-3 literal convention D(s) = -s + s^2 Pi(s),
G = -1/D, F = D/s^2 = Pi - 1/s:
  levels t_n = 4 mu^2 [n]_q^2, n = 1..n_max = floor((p - 1)/2), top level t_(n_max) = 1/k(A) (M_P = 1),
  weights r_n = (kappa/pi)(t_n - t_(n-1)) = (kappa/pi) 4 mu^2 [2n - 1]_q, Pi_q(s) = sum_n r_n/(t_n - s).
For every area: the zero of F in each gap (t_(n-1), t_n) is solved in the shifted variable delta = t_n - z
(differences t_m - t_n = 4 mu^2 [m - n][m + n] in closed form, no cancellation), certified by a sign change,
and its residue -1/(z^2 F'(z)) and the sum rule sum = 1/W - 1 are recorded; sign checks of F on s < 0,
s > t_max and in the upper half plane; INV-3 box windings; an upper-half-plane winding for A <= 2048;
the IR log slope. Diagnostics: Weyl-only weights, the B2Phi form factor, the continuum envelopes, the
Kallen-Lehmann-consistent (unitary) convention for the task map and the horizon map mu = 1/R, and the
angular q-truncation channel weights (q-Clebsch-Gordan). Writes results/s4_b2_spectral.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import numpy as np
import scipy.linalg as sla

AREAS = C.AREAS
KAPPA = C.KAPPA_SM48
CK = KAPPA / math.pi                          # log coefficient k = kappa/pi = 73/(480 pi^2)
CERT_MAX = C.LADDER["b2_certified_small_area_max"]
LEFT = (-128.0, -1.0, -4.0, 4.0)
UPPER = (3.0, 11.0, 3.0, 11.0)
CHUNK = 256
RECOUPLINGS = ((1, 3), (2, 2), (2, 4), (3, 3), (3, 5), (4, 4), (5, 5))   # doubled (2 j1, 2 j2), J = 2


# ---------------------------------------------------------------------------
# Lattices
# ---------------------------------------------------------------------------
class Lattice:
    """Discrete spectrum Pi(s) = sum r_n/(t_n - s) with closed-form level differences."""

    def __init__(self, t, r, diff):
        self.t = np.asarray(t, dtype=float)
        self.r = np.asarray(r, dtype=float)
        self.diff = diff                     # diff(rows, cols) -> t[cols] - t[rows] (matrix)
        self.n = len(self.t)

    def pi(self, s):
        s = np.atleast_1d(np.asarray(s))
        out = np.zeros(s.shape, dtype=complex if np.iscomplexobj(s) else float)
        for lo in range(0, self.n, 4096):
            tt = self.t[lo:lo + 4096]
            rr = self.r[lo:lo + 4096]
            out = out + np.sum(rr[None, :] / (tt[None, :] - s[:, None]), axis=1)
        return out


def b2q_lattice(area: int, coef: float = CK, top: float | None = None, horizon: bool = False) -> Lattice:
    k = C.level_primary(area)
    p = k + 2
    n_max = (p - 1) // 2
    s1 = math.sin(math.pi / p)
    qn = lambda x: np.sin(np.pi * np.asarray(x, dtype=float) / p) / s1  # noqa: E731
    n = np.arange(1, n_max + 1)
    if horizon:
        scale = 4.0 * 4.0 * math.pi / area             # 4 mu^2 with mu = 1/R, R^2 = A/(4 pi)
    else:
        tmax = 1.0 / k if top is None else top
        scale = tmax / float(qn(n_max)) ** 2           # 4 mu^2 fixed by t_(n_max) = t_max
    t = scale * qn(n) ** 2
    r = coef * scale * qn(2 * n - 1)

    def diff(rows, cols):
        a = np.asarray(cols, dtype=float)[None, :] + 1.0
        b = np.asarray(rows, dtype=float)[:, None] + 1.0
        return scale * qn(a - b) * qn(a + b)

    lat = Lattice(t, r, diff)
    lat.k, lat.p, lat.n_max, lat.scale = k, p, n_max, scale
    return lat


def phi_lattice(area: int, coef: float = CK) -> Lattice:
    """B2Phi: levels 4 mu^2 n^2, weights coef 4 mu^2 (2n - 1) Phi_p(n), same top scale 1/k."""
    k = C.level_primary(area)
    p = k + 2
    n_max = (p - 1) // 2
    scale = (1.0 / k) / float(n_max) ** 2
    n = np.arange(1, n_max + 1, dtype=float)
    phi = np.array([C.qnum(2 * x + 1, p) / (2 * x + 1) for x in n])
    t = scale * n ** 2
    r = coef * scale * (2 * n - 1) * phi

    def diff(rows, cols):
        a = np.asarray(cols, dtype=float)[None, :] + 1.0
        b = np.asarray(rows, dtype=float)[:, None] + 1.0
        return scale * (a - b) * (a + b)

    lat = Lattice(t, r, diff)
    lat.k, lat.p, lat.n_max, lat.scale = k, p, n_max, scale
    return lat


# ---------------------------------------------------------------------------
# INV-3 convention: zeros of F = Pi - 1/s, one per gap (0, t_1), (t_1, t_2), ...
# ---------------------------------------------------------------------------
def solve_gaps(lat: Lattice) -> dict:
    """delta_n = t_n - z_n solves r_n/delta + sum_(m != n) r_m/(t_m - t_n + delta) = 1/(t_n - delta)."""
    deltas = np.zeros(lat.n)
    resid = np.zeros(lat.n)
    certified = np.zeros(lat.n, dtype=bool)
    fprime = np.zeros(lat.n)
    gap = np.concatenate([[lat.t[0]], np.diff(lat.t)])
    iters_max = 0
    cols = np.arange(lat.n)
    for lo in range(0, lat.n, CHUNK):
        rows = np.arange(lo, min(lo + CHUNK, lat.n))
        dmat = lat.diff(rows, cols)                    # t_m - t_n
        mask = rows[:, None] == cols[None, :]
        tn = lat.t[rows]
        rn = lat.r[rows]
        delta = rn * tn                                # first guess
        for it in range(60):
            den = np.where(mask, np.inf, dmat + delta[:, None])
            s_other = np.sum(lat.r[None, :] / den, axis=1)
            new = rn / (1.0 / (tn - delta) - s_other)
            change = float(np.max(np.abs(new - delta) / new))
            delta = new
            iters_max = max(iters_max, it + 1)
            if change < 1e-15:
                break

        def g(dv):
            den2 = np.where(mask, np.inf, dmat + dv[:, None])
            return rn / dv + np.sum(lat.r[None, :] / den2, axis=1) - 1.0 / (tn - dv)

        resid[rows] = np.abs(g(delta)) / (rn / delta)
        ok_in = (delta > 0) & (2.0 * delta < gap[rows])
        certified[rows] = ok_in & (g(0.5 * delta) > 0) & (g(2.0 * delta) < 0)
        den = np.where(mask, np.inf, dmat + delta[:, None])
        z = tn - delta
        fprime[rows] = rn / delta ** 2 + np.sum(lat.r[None, :] / den ** 2, axis=1) + 1.0 / z ** 2
        deltas[rows] = delta
    z = lat.t - deltas
    residues = -1.0 / (z ** 2 * fprime)
    w = 1.0 + math.fsum(lat.r.tolist())
    target = 1.0 / w - 1.0
    total = math.fsum(residues.tolist())
    return {"zeros": z, "deltas": deltas, "residues": residues, "certified": certified,
            "ghost_count": int(np.sum(certified)), "rel_residual_max": float(np.max(resid)),
            "iterations_max": iters_max, "sum_rule_target": target, "residue_sum": total,
            "sum_rule_rel": abs(total - target) / abs(target), "max_residue": float(np.max(residues)),
            "W": w, "delta_over_gap": deltas / gap, "delta_over_gap_max": float(np.max(deltas / gap))}


def f_literal(lat: Lattice, s):
    s = np.asarray(s)
    return lat.pi(s) - 1.0 / s


def d_literal(lat: Lattice, s):
    s = np.asarray(s)
    return -s + s * s * lat.pi(s)


def winding(func, box, n_edge: int = 4000, fine_bottom: int | None = None) -> dict:
    """Argument-principle winding of func around the rectangle box = (x0, x1, y0, y1), counter-clockwise."""
    x0, x1, y0, y1 = box
    nb = fine_bottom or n_edge
    edges = [x0 + 1j * y0 + (x1 - x0) * np.linspace(0, 1, nb, endpoint=False),
             x1 + 1j * y0 + 1j * (y1 - y0) * np.linspace(0, 1, n_edge, endpoint=False),
             x1 + 1j * y1 - (x1 - x0) * np.linspace(0, 1, n_edge, endpoint=False),
             x0 + 1j * y1 - 1j * (y1 - y0) * np.linspace(0, 1, n_edge, endpoint=False)]
    pts = np.concatenate(edges + [np.array([x0 + 1j * y0])])
    vals = func(pts)
    steps = np.angle(vals[1:] / vals[:-1])
    return {"winding": int(round(float(np.sum(steps)) / (2 * math.pi))), "max_step": float(np.max(np.abs(steps))),
            "min_abs": float(np.min(np.abs(vals)))}


def sign_checks(lat: Lattice, tmax: float) -> dict:
    xs = np.logspace(math.log10(lat.t[0] * 1e-3), math.log10(tmax * 1e3), 200)
    left = f_literal(lat, -xs)
    above = f_literal(lat, tmax * (1.0 + np.logspace(-9, 3, 200)))
    grid = (np.linspace(-2.0, 2.0, 41)[:, None] + 1j * np.logspace(-3, 0.5, 15)[None, :]).ravel() * tmax
    im_f = np.imag(f_literal(lat, grid))
    return {"F_min_on_negative_axis": float(np.min(left)), "F_max_above_top": float(np.max(above)),
            "ImF_min_upper_half_plane": float(np.min(im_f / np.imag(grid)))}


def ir_log_ratio(lat: Lattice, tmax: float) -> float:
    xs = np.logspace(math.log10(100.0 * lat.t[0]), math.log10(tmax / 100.0), 40)
    vals = lat.pi(-xs)
    lx = np.log(xs)
    slope = float(np.polyfit(lx, vals, 1)[0])
    return slope / (-CK)


# ---------------------------------------------------------------------------
# Unitary (Kallen-Lehmann-consistent) convention: E = 1 - s Pi_u, Pi_u = -Pi
# ---------------------------------------------------------------------------
def unitary(lat: Lattice) -> dict:
    wp = math.fsum(lat.r.tolist())
    out = {"W_prime": wp, "tachyon_expected": bool(wp > 1.0)}
    rt = lat.r * lat.t

    def e_neg(x):
        return 1.0 - wp + float(np.sum(rt / (lat.t + x)))

    if wp > 1.0:
        lo, hi = 0.0, 1.0
        while e_neg(hi) > 0:
            hi *= 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if e_neg(mid) > 0:
                lo = mid
            else:
                hi = mid
        x_star = 0.5 * (lo + hi)
        eprime = float(np.sum(rt / (lat.t + x_star) ** 2))
        out.update({"tachyon_x": x_star, "tachyon_residue": 1.0 / (-x_star * eprime)})
    else:
        out["E_min_negative_axis"] = 1.0 - wp
    return out


# ---------------------------------------------------------------------------
# Continuum envelopes (diagnostic)
# ---------------------------------------------------------------------------
def envelope_hard(tmax: float, s):
    s = np.asarray(s, dtype=complex)
    return CK * np.log((tmax - s) / (-s))


def envelope_checks(area: int) -> dict:
    tmax = 1.0 / C.level_primary(area)

    def dfun(s):
        s = np.asarray(s, dtype=complex)
        return -s + s * s * envelope_hard(tmax, s)

    left = winding(dfun, LEFT)
    upper = winding(dfun, UPPER)
    uhp = winding(dfun, (-2 * tmax, 2 * tmax, 1e-3 * tmax, 2 * tmax), n_edge=4000, fine_bottom=40000)
    xs = np.logspace(-6, 3, 200) * tmax
    f_neg = np.real(envelope_hard(tmax, -xs) + 1.0 / xs)
    above = tmax * (1.0 + np.logspace(-9, 3, 200))
    f_above = np.real(envelope_hard(tmax, above + 0j) - 1.0 / above)
    near_edge = float(np.real(envelope_hard(tmax, np.array([tmax * (1 + 1e-12)]) + 0j))[0])
    return {"area": area, "left_winding": left["winding"], "upper_winding": upper["winding"],
            "uhp_winding": uhp["winding"], "uhp_max_step": uhp["max_step"], "F_min_negative_axis": float(np.min(f_neg)),
            "F_max_above_top": float(np.max(f_above)), "Pi_just_above_edge": near_edge,
            "im_pi_on_cut_over_kappa": float(np.imag(envelope_hard(tmax, np.array([0.5 * tmax + 1e-30j])))[0] / KAPPA)}


# ---------------------------------------------------------------------------
# Angular q-truncation: q-Clebsch-Gordan channel weights (diagnostic and O3 flag)
# ---------------------------------------------------------------------------
def su2_module(j2: int, p: int):
    ms = [(j2 - 2 * i) / 2.0 for i in range(j2 + 1)]           # m = j, j - 1, ..., -j
    d = len(ms)
    j0 = np.diag(ms).astype(complex)
    jp = np.zeros((d, d), dtype=complex)
    j = j2 / 2.0
    for col, m in enumerate(ms):
        if col >= 1:
            jp[col - 1, col] = math.sqrt(C.qnum(j - m, p) * C.qnum(j + m + 1, p))
    return j0, jp, jp.T.copy()


def channel_weights(j2a: int, j2b: int, p: int, big_j2: int = 4) -> dict:
    m1, m2 = su2_module(j2a, p), su2_module(j2b, p)
    j0, jp, jm = C.coproduct(m1, m2, p, "hopf")
    w = np.round(2.0 * np.diag(j0).real).astype(int)
    cols = np.where(w == big_j2)[0]
    rows = np.where(w == big_j2 + 2)[0]
    ker = sla.null_space(jp[np.ix_(rows, cols)], rcond=1e-10) if len(rows) else np.eye(len(cols))
    v = np.zeros(len(w), dtype=complex)
    v[cols] = ker[:, 0]
    v = v / np.sqrt(v @ v)                                     # bilinear (invariant) normalization
    big_j = big_j2 / 2.0
    bil, naive = [], []
    m = big_j
    while m >= -big_j - 1e-9:
        bil.append(abs(complex(v @ v) - 1.0))
        naive.append(abs(float(np.vdot(v, v).real) - 1.0))
        if m > -big_j + 1e-9:
            v = (jm @ v) / math.sqrt(C.qnum(big_j + m, p) * C.qnum(big_j - m + 1, p))
        m -= 1.0
    transpose = float(np.max(np.abs(jp.T - jm)))
    return {"j1": j2a / 2.0, "j2": j2b / 2.0, "p": p, "kernel_dim": int(ker.shape[1]),
            "bilinear_dev_max": max(bil), "naive_dev_max": max(naive), "transpose_identity_abs": transpose}


def main() -> dict:
    out: dict = {"stage": "s4_b2_spectral"}
    rows = []
    for area in AREAS:
        lat = b2q_lattice(area)
        tmax = float(lat.t[-1])
        sol = solve_gaps(lat)
        row = {"area": area, "k": lat.k, "p": lat.p, "n_levels": lat.n_max, "t_max": tmax, "t_1": float(lat.t[0]),
               "W_prime": math.fsum(lat.r.tolist()), "ghost_count": sol["ghost_count"],
               "solver_rel_residual_max": sol["rel_residual_max"], "solver_iterations_max": sol["iterations_max"],
               "max_ghost_residue": sol["max_residue"], "min_ghost_residue": float(np.min(sol["residues"])),
               "residue_sum": sol["residue_sum"], "sum_rule_target": sol["sum_rule_target"],
               "sum_rule_rel": sol["sum_rule_rel"], "delta_over_gap_max": sol["delta_over_gap_max"],
               "lowest_ghost": float(sol["zeros"][0]), "highest_ghost": float(sol["zeros"][-1]),
               "weight_above_edge": math.fsum(float(x) for x, tt in zip(lat.r, lat.t) if tt > tmax * (1 + 1e-12)),
               "ir_log_slope_ratio": ir_log_ratio(lat, tmax), **sign_checks(lat, tmax)}
        boxes = {"left": winding(lambda s, L=lat: d_literal(L, s), LEFT),
                 "upper": winding(lambda s, L=lat: d_literal(L, s), UPPER)}
        row["inv3_left_winding"] = boxes["left"]["winding"]
        row["inv3_upper_winding"] = boxes["upper"]["winding"]
        if area <= CERT_MAX:
            box = (-2 * tmax, 2 * tmax, 1e-3 * tmax, 2 * tmax)
            uw = winding(lambda s, L=lat: d_literal(L, s), box, n_edge=4000, fine_bottom=200000)
            row["uhp_winding"] = uw["winding"]
            row["uhp_max_step"] = uw["max_step"]
        weyl = b2q_lattice(area, coef=CK * float(C.WEYL_SHARE))
        row["weyl_only_ghost_count"] = solve_gaps(weyl)["ghost_count"]
        phi = phi_lattice(area)
        row["phi_ghost_count"] = solve_gaps(phi)["ghost_count"]
        row["phi_n_levels"] = phi.n_max
        row["unitary_task_map"] = unitary(lat)
        row["unitary_horizon_map"] = unitary(b2q_lattice(area, horizon=True))
        step = max(1, lat.n_max // 16)
        row["sample_gap_index"] = list(range(1, lat.n_max + 1, step))
        row["ghost_residues_sample"] = [float(x) for x in sol["residues"][::step]]
        row["ghost_zeros_sample"] = [float(x) for x in sol["zeros"][::step]]
        row["delta_over_gap_sample"] = [float(x) for x in sol["delta_over_gap"][::step]]
        rows.append(row)
    out["rows"] = rows
    out["envelopes"] = [envelope_checks(a) for a in AREAS]
    ang = [channel_weights(a, b, C.level_primary(area) + 2) for area in AREAS for (a, b) in RECOUPLINGS]
    out["angular"] = ang
    top = rows[-1]
    lat_top = b2q_lattice(AREAS[-1])
    xs = np.logspace(math.log10(100.0 * lat_top.t[0]), math.log10(float(lat_top.t[-1]) / 100.0), 40)
    out["ir_curve_top"] = {"x": xs.tolist(), "pi_q": lat_top.pi(-xs).tolist(),
                           "continuum": (CK * np.log((float(lat_top.t[-1]) + xs) / xs)).tolist()}
    out["gate_fields"] = {
        "ghost_count_by_rung": [r["ghost_count"] for r in rows],
        "n_levels_by_rung": [r["n_levels"] for r in rows],
        "max_ghost_residue": max(r["max_ghost_residue"] for r in rows),
        "residue_sum_rule_rel_max": max(r["sum_rule_rel"] for r in rows),
        "ir_log_slope_ratio_top": top["ir_log_slope_ratio"],
        "weight_above_edge": max(r["weight_above_edge"] for r in rows),
        "angular_channel_weight_dev_max": max(a["naive_dev_max"] for a in ang),
    }
    out["diagnostics"] = {
        "angular_bilinear_dev_max": max(a["bilinear_dev_max"] for a in ang),
        "angular_kernel_dims": sorted(set(a["kernel_dim"] for a in ang)),
        "angular_transpose_identity_max": max(a["transpose_identity_abs"] for a in ang),
        "inv3_windings": sorted(set((r["inv3_left_winding"], r["inv3_upper_winding"]) for r in rows)),
        "uhp_windings": [r.get("uhp_winding") for r in rows if "uhp_winding" in r],
        "weyl_only_matches_levels": all(r["weyl_only_ghost_count"] == r["n_levels"] for r in rows),
        "phi_matches_levels": all(r["phi_ghost_count"] == r["phi_n_levels"] for r in rows),
        "horizon_W_prime": [r["unitary_horizon_map"]["W_prime"] for r in rows],
        "task_W_prime": [r["unitary_task_map"]["W_prime"] for r in rows],
        "solver_rel_residual_max": max(r["solver_rel_residual_max"] for r in rows),
        "sign_checks_ok": all(r["F_min_on_negative_axis"] > 0 and r["F_max_above_top"] < 0
                              and r["ImF_min_upper_half_plane"] > 0 for r in rows),
    }
    C.write_json(C.RESULTS / "s4_b2_spectral.json", out)
    C.record_decision("S4", "B2 zeros solved in the shifted variable delta = t_n - z with closed-form level differences",
                      "each zero sits within c t_n (t_n - t_(n-1)) of a level, far below the double-precision "
                      "resolution of z itself near the top; differences 4 mu^2 [m - n][m + n] avoid cancellation",
                      f"solver residual max={out['diagnostics']['solver_rel_residual_max']:.1e}; ghost counts="
                      f"{out['gate_fields']['ghost_count_by_rung']}")
    C.record_decision("S4", "angular channel weight reported literally as sum |q-CG|^2 with the invariant bilinear "
                      "normalization; the bilinear sum is the invariant-form check",
                      "at |q| = 1 the transpose (not the adjoint) maps Delta(J+) to Delta(J-), so the q-CG are "
                      "orthonormal for the bilinear pairing; the naive Hermitian sum deviates at O(1/p^2)",
                      f"naive dev max={out['gate_fields']['angular_channel_weight_dev_max']:.2e}; bilinear dev max="
                      f"{out['diagnostics']['angular_bilinear_dev_max']:.1e}")
    return out


if __name__ == "__main__":
    res = main()
    print("gate", {k: v for k, v in res["gate_fields"].items() if k not in ("ghost_count_by_rung", "n_levels_by_rung")})
    print("ghosts", res["gate_fields"]["ghost_count_by_rung"], "levels", res["gate_fields"]["n_levels_by_rung"])
    print("diag", res["diagnostics"])
    for r in res["rows"]:
        print(r["area"], "W'", "%.3e" % r["W_prime"], "sumrule %.1e" % r["sum_rule_rel"], "irr %.4f" % r["ir_log_slope_ratio"],
              "res max %.2e min %.2e" % (r["max_ghost_residue"], r["min_ghost_residue"]), "d/gap %.1e" % r["delta_over_gap_max"],
              "uhp", r.get("uhp_winding"), r.get("uhp_max_step"), "hor", r["unitary_horizon_map"])
    print("env", [(e["area"], e["left_winding"], e["upper_winding"], e["uhp_winding"], round(e["uhp_max_step"], 3)) for e in res["envelopes"]])
