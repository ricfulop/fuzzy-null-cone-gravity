"""Open Limit 2: where the released 2-dof region of the BAO-only w0waCDM profile ends, and what cuts it.

Read-only use of the frozen judge (verdict.py), run with python3 -B. It changes no rule, record or grade and writes
nothing. Released: w0 and wa beyond the prior box. Kept: Omega_m in its nuisance box, P > 0, and the design's constraint
w0 + wa < 0. The BAO-only region is {profile delta chi2 <= DELTA_CHI2_THRESHOLD}, measured from the stored G2c MAP. Its
projection onto one coordinate is where that coordinate's profile, minimised over the other two, crosses the level.

Scope: this is the BAO-only surface, the G2c objective with P profiled out in closed form, no BBN term, and Omega_r at
h_fid_bao_only. It is a diagnostic. The pre-registered region statistic (decisions.tsv D01; design_gate.json region_rule)
profiles over (Omega_m, h, omega_b) with the Gaussian BBN term. This script does not compute it, so its output is not the
graded region, its touch flags, or LCDM membership under D01.

The BAO prediction is exactly 1/P times a vector A(Omega_m, w0, wa), so the chi2 minimum over P > 0 is closed form:
chi2 = d.W.d - (A.W.d)^2 / (A.W.A), attained at P = (A.W.A) / (A.W.d) wherever A.W.d > 0. The MAP check below replays the
frozen objective to confirm it. The global search is a search, not a proof of global minimality.
"""

import numpy as np
from scipy.optimize import brentq, minimize

import verdict as gate

INFEASIBLE = 1.0e12


class Profile:
    """chi2 minimised over P at fixed (Omega_m, w0, wa), from the frozen BAO model and inputs."""

    def __init__(self, rows, data, cov_inv, orr):
        self.bm = gate._bao_model()
        self.rows = rows
        self.data = data
        self.cov_inv = cov_inv
        self.orr = orr
        self.dd = float(data @ cov_inv @ data)

    def at(self, om, w0, wa):
        """Return (chi2 at the best P, that P), or (None, None) when no finite P > 0 minimises."""
        a = self.bm.bao_vector(self.rows, om, 1.0, self.orr, w0, wa)  # P = 1; every observable scales as 1/P
        aw = a @ self.cov_inv
        ad = float(aw @ self.data)
        aa = float(aw @ a)
        if not ad > 0.0:
            return None, None
        return self.dd - ad * ad / aa, aa / ad


def minimise(f, starts):
    best = None
    for s in starts:
        r = minimize(f, np.array(s, dtype=float), method="Nelder-Mead",
                     options={"xatol": 1e-9, "fatol": 1e-11, "maxfev": 1500})
        if best is None or r.fun < best.fun:
            best = r
    return best


def edge(f, a, b):
    """The point between a and b where f changes sign, or None when the bracket has no sign change."""
    if f(a) * f(b) > 0.0:
        return None
    return brentq(f, a, b, xtol=1e-7)


def fmt(x):
    return "none in bracket" if x is None else f"{x:+.6f}"


def main():
    design = gate.load_json_strict(gate.DESIGN_PATH)
    rows, data, cov_inv, orr = gate.bao_replay_inputs(design)
    prof = Profile(rows, data, cov_inv, orr)
    frozen = gate.g2c_objective(rows, data, cov_inv, orr, design)
    om_lo, om_hi = design["nuisance"]["omega_m_box"]
    w0_lo, w0_hi = design["model"]["prior_box"]["w0"]
    wa_lo, wa_hi = design["model"]["prior_box"]["wa"]
    g2c = gate.load_json_strict(gate.HERE / "calibration_g2c_status.json")["fit"]
    chi_lcdm = float(gate.load_json_strict(gate.HERE / "calibration_status.json")["fit"]["chi2_min"])
    om_m, p_m, w0_m, wa_m = (float(g2c[k]) for k in ("omega_m_map", "p_map_mpc", "w0_map", "wa_map"))
    chi_min = float(g2c["chi2_min"])
    level = chi_min + gate.DELTA_CHI2_THRESHOLD
    lo, hi = gate.g2c_window(design)

    def chi_at(om, w0, wa, constrained=True):
        if not (om_lo <= om <= om_hi) or (constrained and not w0 + wa < 0.0):
            return INFEASIBLE
        value, _ = prof.at(om, w0, wa)
        return INFEASIBLE if value is None else value

    def profile_wa(wa):
        """Profile chi2 at fixed wa over (Omega_m, w0): (value, Omega_m, w0). Starts are kept feasible."""
        starts = [(om_m, min(w0_m, -wa - 0.5)), (0.30, min(w0_m - 0.5, -wa - 1.0))]
        r = minimise(lambda v: chi_at(float(v[0]), float(v[1]), wa), starts)
        return float(r.fun), float(r.x[0]), float(r.x[1])

    def profile_w0(w0):
        """Profile chi2 at fixed w0 over (Omega_m, wa): (value, Omega_m, wa). Starts are kept feasible."""
        starts = [(om_m, min(wa_m, -w0 - 0.5)), (0.30, min(wa_m - 0.5, -w0 - 1.0))]
        r = minimise(lambda v: chi_at(float(v[0]), w0, float(v[1])), starts)
        return float(r.fun), float(r.x[0]), float(r.x[1])

    print("BAO-only surface (G2c objective, P profiled, no BBN term): a diagnostic, not the D01 region.")
    print()
    # 1. The closed form against the frozen objective, and the honest delta chi2.
    print(f"frozen objective at the stored MAP: {frozen([om_m, p_m, w0_m, wa_m])!r}; stored chi2_min {chi_min!r}")
    chi_map, p_map = prof.at(om_m, w0_m, wa_m)
    print(f"closed-form profile at the MAP: chi2 {chi_map!r}, P* {p_map:.6f} (stored {p_m:.6f})")
    print(f"honest delta chi2 (LCDM minus MAP) = {chi_lcdm - chi_min:.6f}; window [{lo:.6f}, {hi:.6f}]")
    print(f"LCDM delta chi2 against the level {gate.DELTA_CHI2_THRESHOLD}: "
          f"{'inside' if chi_lcdm - chi_min <= gate.DELTA_CHI2_THRESHOLD else 'outside'}")
    print()

    # 2. Projections of the released region onto wa and w0, and the box and constraint they meet.
    wa_low = edge(lambda wa: profile_wa(wa)[0] - level, -4.0, -9.0)
    wa_high = edge(lambda wa: profile_wa(wa)[0] - level, 0.0, 2.0)
    w0_low = edge(lambda w0: profile_w0(w0)[0] - level, -2.0, -1.0)
    w0_high = edge(lambda w0: profile_w0(w0)[0] - level, 0.5, 1.0)
    print(f"projection onto wa: {fmt(wa_low)} to {fmt(wa_high)}; box [{wa_lo}, {wa_hi}]")
    print(f"projection onto w0: {fmt(w0_low)} to {fmt(w0_high)}; box [{w0_lo}, {w0_hi}]")
    print(f"profile delta chi2 at the box edge wa = {wa_lo}: {profile_wa(wa_lo)[0] - chi_min:.6f}")
    if wa_low is not None:
        print(f"lower wa edge lies {wa_lo - wa_low:.4f} beyond the box edge {wa_lo}")
    if wa_high is not None:
        top = profile_wa(wa_high)
        free = minimise(lambda v: chi_at(float(v[0]), float(v[1]), wa_high, constrained=False),
                        [(om_m, -0.9), (0.20, -0.8), (0.30, -1.2)])
        print(f"at wa = {wa_high:+.6f}: constrained chi2 {top[0]:.6f} at w0 + wa = {top[2] + wa_high:+.6f}; "
              f"unconstrained chi2 {free.fun:.6f} at w0 + wa = {free.x[1] + wa_high:+.6f}")
    print()

    # 3. Released domain: a grid, then local starts outside the box (a search, not a proof).
    grid_count, outside_min, below = 0, None, 0
    for om in np.linspace(om_lo, om_hi, 19):
        for w0 in np.linspace(-6.0, 4.0, 41):
            for wa in np.linspace(-12.0, 6.0, 55):
                if not w0 + wa < 0.0:
                    continue
                value, _ = prof.at(float(om), float(w0), float(wa))
                if value is None:
                    continue
                grid_count += 1
                if w0_lo <= w0 <= w0_hi and wa_lo <= wa <= wa_hi:
                    continue
                outside_min = value if outside_min is None else min(outside_min, value)
                below += value < chi_map
    print(f"grid points {grid_count}; lowest chi2 outside the box {outside_min:.6f}; "
          f"outside-box points below the MAP chi2 {chi_map:.6f}: {below}")
    starts = [(0.40, 0.0, -3.33), (0.30, -1.0, -3.5), (0.50, 0.5, -4.0), (0.20, -2.0, -5.0),
              (0.70, -2.5, -6.0), (0.10, 0.5, -8.0), (0.60, -3.5, -4.0), (0.45, 1.5, -6.0)]
    for s in starts:
        r = minimize(lambda v: chi_at(float(v[0]), float(v[1]), float(v[2])), np.array(s, dtype=float),
                     method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-11, "maxfev": 6000})
        om, w0, wa = (float(v) for v in r.x)
        print(f"  start {s} -> chi2 {r.fun:.6f} at Omega_m {om:.4f}, w0 {w0:+.4f}, wa {wa:+.4f}, "
              f"in box {w0_lo <= w0 <= w0_hi and wa_lo <= wa <= wa_hi}")


if __name__ == "__main__":
    main()
