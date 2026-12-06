"""Compute every pre-registered branch B0-B7 of design_gate.json and write
results/branches.json (gate-format records) and results/details.json (extra metrics).

Usage:  python3 -B branches.py            (writes both files)
        python3 -B branches.py --print    (prints the records, writes nothing)
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import mpmath as mp  # noqa: E402

from sugra_model import (  # noqa: E402
    DPS,
    Model,
    ModulusFactor,
    Omega,
    gradient,
    mass_spectrum,
    newton_symmetric,
    reduced_point,
)

RESULTS = LANE_DIR / "results"
N_MOD = {"DFP_CLASS_0": 6, "DFP_CLASS_1B": 4, "DFP_CLASS_2A": 2}
ZERO_TOL_REL = mp.mpf("1e-20")
GATE_MINKOWSKI_ABS_TOL = mp.mpf("1e-40")  # verdict.MINKOWSKI_ABS_TOL (frozen)

# Hidden gauge content (design_gate.json field_basis.classes): every non-Abelian factor
# that can condense is SU(2) at Kac-Moody level 1 (SO(4) = SU(2) x SU(2), SO(4)_1 =
# SU(2)_1 x SU(2)_1; SO(2) factors are Abelian). Condensation exponent alpha = 8 pi^2 k / h,
# with h the dual Coxeter number, once vector-like matter is massive and decoupled.
HIDDEN_FACTORS = {
    "DFP_CLASS_0": [("SU2", 1, 2)] * 8,
    "DFP_CLASS_1B": [("SU2", 1, 2)] * 8,
    "DFP_CLASS_2A": [("SU2", 1, 2)] * 4,
}


def exponent_set(cls):
    """Distinct exponents alpha/(8 pi^2) = k/h over the condensing hidden factors."""
    return sorted({Fraction(k, h) for _, k, h in HIDDEN_FACTORS[cls]})


def f(x):
    return float(x)


def s30(x):
    return mp.nstr(x, 30)


def common_flags(in_model=True, modular=True, level=True):
    return {
        "mechanism_in_model": in_model,
        "modular_invariance_ok": modular,
        "level_matching_ok": level,
        # Geometric moduli and S are gauge singlets, so their VEVs keep the gauge group;
        # the net chirality is a topological index, constant under continuous deformations.
        "sm_gauge_preserved": True,
        "three_generations_preserved": True,
    }


def point_record(branch_id, cls, model, x, codes, in_model, notes, extra=None):
    """Full-basis record for a stationary point x of model."""
    n_real = 2 * (N_MOD[cls] + 1)
    assert len(x) == n_real
    V0 = model.V(x)
    scale = model.scale(x)
    g = gradient(model.V, x)
    gmax = max(abs(v) for v in g)
    denom = max(abs(V0), scale)
    resid = gmax / denom if denom > 0 else mp.mpf(0)
    ev, H = mass_spectrum(model, x)
    lam_scale = max(abs(e) for e in ev)
    lam_min = ev[0]
    n_neg = sum(1 for e in ev if e < -ZERO_TOL_REL * lam_scale)
    n_zero = sum(1 for e in ev if abs(e) <= ZERO_TOL_REL * lam_scale)
    # Frozen gate rule (verdict.py MINKOWSKI_ABS_TOL): |V0| <= 1e-40 M_P^4 is labelled MINKOWSKI.
    # The true sign is kept in V0_sign and drives the obstruction codes.
    if abs(V0) <= GATE_MINKOWSKI_ABS_TOL:
        vclass = "MINKOWSKI"
    elif V0 > 0:
        vclass = "DS"
    else:
        vclass = "ADS"
    bf_margin = lam_min - mp.mpf(3) / 4 * V0 if V0 < 0 else None
    s = x[0]
    taus_im = [x[3 + 2 * m] for m in range(N_MOD[cls])]
    aS, aT = model.fterm_ratios(x)
    rec = {
        "branch_id": branch_id,
        "model_class": cls,
        "control_classification": "physical",
        "vacuum_class": vclass,
        "V0": f(V0),
        "V0_sign": int(mp.sign(V0)),
        "gate_minkowski_tolerance_applied": bool(vclass == "MINKOWSKI" and V0 != 0),
        "n_real_dof": n_real,
        "mass_eigenvalues": [f(e) for e in ev],
        "lambda_min": f(lam_min),
        "n_negative_eigenvalues": n_neg,
        "n_zero_eigenvalues": n_zero,
        "stationarity_rel_residual": f(resid),
        "g_s": f(1 / mp.sqrt(s)),
        "re_S": f(s),
        "min_im_tau": f(min(taus_im)),
        "im_tau": [f(t) for t in taus_im],
        "re_tau": [f(x[2 + 2 * m]) for m in range(N_MOD[cls])],
        "fterm_ratio_S": f(aS),
        "fterm_ratio_moduli_sum": f(aT),
        "bf_margin": None if bf_margin is None else f(bf_margin),
        "bf_satisfied": None if bf_margin is None else bool(bf_margin > 0),
        "obstruction_codes": codes,
        "notes": notes,
    }
    rec.update(common_flags(in_model=in_model))
    detail = {
        "branch_id": branch_id,
        "V0_30": s30(V0),
        "re_S_30": s30(s),
        "im_tau_30": [s30(t) for t in taus_im],
        "lambda_min_30": s30(lam_min),
        "mass_eigenvalues_30": [s30(e) for e in ev],
        "stationarity_rel_residual_30": s30(resid),
        "hessian_real_coords": [[f(H[i, j]) for j in range(n_real)] for i in range(n_real)],
    }
    if extra:
        rec.update(extra)
    return rec, detail


def flat_record(branch_id, cls, codes, notes, in_model=True):
    """W = 0 identically: V = 0 on the whole moduli space, Hessian identically zero."""
    n_real = 2 * (N_MOD[cls] + 1)
    model = Model(N_MOD[cls], Omega([]), [ModulusFactor()] * N_MOD[cls])
    x = reduced_point(model, mp.mpf(2), mp.mpf(0), mp.mpf(0), mp.mpf("1.2"))
    V0 = model.V(x)
    assert V0 == 0
    ev, _ = mass_spectrum(model, x)
    assert all(e == 0 for e in ev)
    rec = {
        "branch_id": branch_id,
        "model_class": cls,
        "control_classification": "physical",
        "vacuum_class": "MINKOWSKI",
        "V0": 0.0,
        "n_real_dof": n_real,
        "mass_eigenvalues": [0.0] * n_real,
        "lambda_min": 0.0,
        "n_negative_eigenvalues": 0,
        "n_zero_eigenvalues": n_real,
        "stationarity_rel_residual": 0.0,
        "g_s": f(1 / mp.sqrt(x[0])),
        "re_S": 2.0,
        "min_im_tau": 1.2,
        "obstruction_codes": codes,
        "notes": notes,
    }
    rec.update(common_flags(in_model=in_model))
    return rec


def zero_w_record(branch_id, cls, model, s, codes, in_model, notes):
    """All moduli at tau = i with H(i) = 0 (E6 factor): W and every F-term vanish to high order,
    so V and its Hessian vanish there; S is exactly flat along this locus."""
    n_real = 2 * (N_MOD[cls] + 1)
    x = reduced_point(model, mp.mpf(s), mp.mpf(0), mp.mpf(0), mp.mpf(1))
    V0 = model.V(x)
    g = gradient(model.V, x)
    ev, _ = mass_spectrum(model, x)
    gmax = max(abs(v) for v in g)
    evmax = max(abs(e) for e in ev)
    assert abs(V0) < mp.mpf("1e-60") and gmax < mp.mpf("1e-60") and evmax < mp.mpf("1e-40")
    rec = {
        "branch_id": branch_id,
        "model_class": cls,
        "control_classification": "physical",
        "vacuum_class": "MINKOWSKI",
        "V0": f(V0),
        "n_real_dof": n_real,
        "mass_eigenvalues": [f(e) for e in ev],
        "lambda_min": f(ev[0]),
        "n_negative_eigenvalues": 0,
        "n_zero_eigenvalues": n_real,
        "max_abs_eigenvalue": f(evmax),
        "stationarity_rel_residual": 0.0,
        "stationarity_abs_gradient": f(gmax),
        "g_s": f(1 / mp.sqrt(x[0])),
        "re_S": f(x[0]),
        "min_im_tau": 1.0,
        "im_tau": [1.0] * N_MOD[cls],
        "re_tau": [0.0] * N_MOD[cls],
        "obstruction_codes": codes,
        "notes": notes,
    }
    rec.update(common_flags(in_model=in_model))
    return rec


# --------------------------------------------------------------------------- B0
def branch_B0():
    recs = []
    for cls in N_MOD:
        recs.append(flat_record(
            f"B0_tree_level:{cls}", cls, ["FLAT_DIRECTIONS"],
            "Perturbatively W = 0 for the untwisted geometric moduli and S (exactly marginal "
            "Thirring deformations; S-independence of W to all orders). V = 0 identically; "
            "all real DOF are flat, evaluated at a representative point (s, Im tau) = (2, 1.2)."))
    return recs, []


# --------------------------------------------------------------------------- B1
def branch_B1():
    recs, dets = [], []
    alpha_unit = 8 * mp.pi ** 2
    for cls in N_MOD:
        ex = exponent_set(cls)
        assert ex == [Fraction(1, 2)], ex
        alpha = alpha_unit * mp.mpf(ex[0].numerator) / ex[0].denominator
        for (n, p) in ((0, 0), (1, 0)):
            if cls != "DFP_CLASS_0" and (n, p) != (0, 0):
                continue
            model = Model(N_MOD[cls], Omega([(mp.mpf(1), alpha)]), [ModulusFactor(n, p)] * N_MOD[cls])
            # tau = i is a stationary point of every modular-invariant V (weight-2 forms vanish
            # there); F_T = 0 there for these H, so c = A_T - 3 = -3 and the unique S-stationary
            # point is x = 2 alpha s = sqrt(-1-c) = sqrt(2) (Lean thm_stationary_root).
            s_star = mp.sqrt(2) / (2 * alpha)
            x = reduced_point(model, s_star, mp.mpf(0), mp.mpf(0), mp.mpf(1))
            rec, det = point_record(
                f"B1_in_model_condensation:{cls}:H_n{n}_p{p}", cls, model, x,
                ["DINE_SEIBERG_RUNAWAY", "TACHYONIC_DIRECTION", "FLAT_DIRECTIONS", "STRONG_COUPLING_ONLY",
                 "CONTROL_VIOLATION"],
                True,
                "All condensing hidden factors are SU(2)_1, so Omega(S) = (sum_a d_a) exp(-4 pi^2 S): one "
                "exponent. The only S-stationary point is a dS maximum at Re S = sqrt(2)/(8 pi^2); "
                "the S axion is exactly flat; for larger Re S the potential runs away.",
                extra={"hidden_exponents_over_8pi2": [str(q) for q in ex], "alpha": f(alpha)})
            recs.append(rec)
            dets.append(det)
    model01 = Model(6, Omega([(mp.mpf(1), alpha_unit / 2)]), [ModulusFactor(0, 1)] * 6)
    recs.append(zero_w_record(
        "B1_in_model_condensation:DFP_CLASS_0:H_n0_p1:tau_i", "DFP_CLASS_0", model01, mp.mpf(2),
        ["FLAT_DIRECTIONS", "CONTROL_VIOLATION"], True,
        "H = E6/eta^12 vanishes at tau = i, so with all six moduli at i the superpotential and all "
        "F-terms vanish (V = O(delta tau^10)); V = 0 for every S on this locus, so S and its axion "
        "are unfixed (B = 0 case of the single-exponent lemma). Evaluated at Re S = 2."))
    # Analytic runaway record (c >= -1, e.g. A_T >= 2 anywhere in moduli space): no S-stationary point.
    lem = {
        "branch_id": "B1_in_model_condensation:lemma_all_classes",
        "model_class": "DFP_CLASS_0",
        "control_classification": "physical",
        "vacuum_class": "RUNAWAY",
        "obstruction_codes": ["DINE_SEIBERG_RUNAWAY", "STRONG_COUPLING_ONLY"],
        "notes": "Single-exponent lemma (Lean thm_N_factor, thm_runaway, thm_stationary_root, "
                 "thm_max_second, thm_ds_value, thm_strong_coupling): with W = d exp(-alpha S) G(moduli) "
                 "and K_S = -ln(S + Sbar), V = alpha exp(-x) [B ((1+x)^2 - 3) + C] / x, x = 2 alpha s. "
                 "dV/dx = -alpha B exp(-x) (x+1)(x^2+1+c)/x^2 with c = C/B - 3 >= -3. For c >= -1: V strictly "
                 "decreasing (runaway). For c < -1: one stationary point x = sqrt(-1-c) <= sqrt(2), a strict "
                 "maximum with V > 0. Holds for any H_m and any number of moduli.",
    }
    lem.update(common_flags())
    recs.append(lem)
    return recs, dets


# ------------------------------------------------------------------ racetracks
def racetrack_model(N1, N2, rho, n=0, p=0, n_mod=6):
    a1 = 8 * mp.pi ** 2 / N1
    a2 = 8 * mp.pi ** 2 / N2
    return Model(n_mod, Omega([(mp.mpf(rho), a1), (mp.mpf(-1), a2)]), [ModulusFactor(n, p)] * n_mod), a1, a2


def find_points(model, s0, starts):
    """Stationary points on the symmetric slices Re tau = 0 and Re tau = -1/2."""
    pts = []
    for a, t0 in starts:
        s, t, _ = newton_symmetric(model, s0, t0, a=a)
        if not (s > 0 and t > mp.mpf("0.5")):
            continue
        x = reduced_point(model, s, mp.mpf(0), mp.mpf(a), t)
        g = gradient(model.V, x)
        sc = max(abs(model.V(x)), model.scale(x))
        if sc == 0 or max(abs(v) for v in g) / sc > mp.mpf("1e-20"):
            continue
        if any(abs(s - q[0]) < mp.mpf("1e-12") and abs(t - q[1]) < mp.mpf("1e-12") and a == q[2] for q in pts):
            continue
        pts.append((s, t, a))
    return pts


def classify_codes(rec, base):
    codes = list(base)
    if rec["V0_sign"] < 0:
        codes.append("ADS_ONLY_NO_CONTROLLED_UPLIFT")
    if rec["n_negative_eigenvalues"] > 0:
        if rec["V0_sign"] >= 0 or not rec["bf_satisfied"]:
            codes.append("TACHYONIC_DIRECTION")
    if rec["g_s"] >= 1 or rec["min_im_tau"] <= 1:
        codes.append("CONTROL_VIOLATION")
    if rec["g_s"] >= 1:
        codes.append("STRONG_COUPLING_ONLY")
    return codes


def branch_B2():
    recs, dets = [], []
    for (N1, N2) in ((5, 6), (6, 8), (7, 8), (8, 9)):
        for rho in (10, 100, 1000):
            model, a1, a2 = racetrack_model(N1, N2, rho)
            s0 = mp.log(rho * a1 / a2) / (a1 - a2)
            pts = find_points(model, s0, [(0, mp.mpf("1.18")), (0, mp.mpf("1.3"))])
            for (s, t, a) in pts:
                x = reduced_point(model, s, mp.mpf(0), mp.mpf(a), t)
                rec, det = point_record(
                    f"B2_racetrack_sensitivity:SU{N1}xSU{N2}:rho{rho}:t{mp.nstr(t, 6)}",
                    "DFP_CLASS_0", model, x, [], False,
                    f"Racetrack SU({N1}) x SU({N2}) with d1/d2 = {rho}, H = 1. Not available in the "
                    "SO(4)^4 hidden sector (sensitivity only).",
                    extra={"N1": N1, "N2": N2, "rho": rho})
                rec["obstruction_codes"] = classify_codes(rec, ["MECHANISM_NOT_IN_MODEL"])
                recs.append(rec)
                dets.append(det)
    return recs, dets


def branch_B3():
    recs, dets = [], []
    N1, N2, rho = 7, 8, 100
    for (n, p) in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0)):
        model, a1, a2 = racetrack_model(N1, N2, rho, n, p)
        s0 = mp.log(rho * a1 / a2) / (a1 - a2)
        starts = [(0, mp.mpf(t)) for t in ("1.0", "1.1", "1.18", "1.3", "1.6", "2.2")]
        starts += [(mp.mpf(-1) / 2, mp.mpf(t)) for t in ("0.8660254", "0.95", "1.1", "1.4")]
        if p >= 1:
            recs.append(zero_w_record(
                f"B3_racetrack_with_H:n{n}_p{p}:tau_i_zero_W", "DFP_CLASS_0", model, s0,
                ["MECHANISM_NOT_IN_MODEL", "FLAT_DIRECTIONS", "CONTROL_VIOLATION"], False,
                "H(i) = 0: W and all F-terms vanish at tau = i for every S, so the racetrack cannot "
                "fix S on this locus (V = 0 along S)."))
        pts = find_points(model, s0, starts)
        for (s, t, a) in pts:
            x = reduced_point(model, s, mp.mpf(0), mp.mpf(a), t)
            rec, det = point_record(
                f"B3_racetrack_with_H:n{n}_p{p}:a{mp.nstr(a, 3)}:t{mp.nstr(t, 6)}",
                "DFP_CLASS_0", model, x, [], False,
                f"Racetrack SU(7) x SU(8), rho = 100, H = (E4/eta^8)^{n} (E6/eta^12)^{p} on every modulus; "
                "symmetric stationary point found by Newton on the Re tau = 0 or -1/2 slice.",
                extra={"H_n": n, "H_p": p})
            rec["obstruction_codes"] = classify_codes(rec, ["MECHANISM_NOT_IN_MODEL"])
            recs.append(rec)
            dets.append(det)
    return recs, dets


def branch_B4():
    recs, dets = [], []
    alpha = 4 * mp.pi ** 2
    for hexp in (2, 4, 8):
        h = -mp.mpf(10) ** (-hexp)
        # Class A guess: |h| = exp(-alpha s)(1 + 2 alpha s)
        # exp(-alpha s)(1 + 2 alpha s) decreases from 1 at s = 0 to 0, so the root is bracketed by (0, 5)
        lo, hi = mp.mpf(0), mp.mpf(5)
        for _ in range(200):
            mid = (lo + hi) / 2
            if mp.exp(-alpha * mid) * (1 + 2 * alpha * mid) + h > 0:
                lo = mid
            else:
                hi = mid
        sg = (lo + hi) / 2
        model = Model(6, Omega([(mp.mpf(1), alpha)], h=h), [ModulusFactor()] * 6)
        pts = find_points(model, sg, [(0, mp.mpf("1.18")), (0, mp.mpf("1.3"))])
        for (s, t, a) in pts:
            x = reduced_point(model, s, mp.mpf(0), mp.mpf(a), t)
            rec, det = point_record(
                f"B4_flux_constant:h_minus_1e-{hexp}:t{mp.nstr(t, 6)}", "DFP_CLASS_0", model, x, [], False,
                f"Omega = h + exp(-4 pi^2 S), h = -1e-{hexp}, H = 1. Constant h needs H-flux or a fractional "
                "Chern-Simons value, absent at the free fermionic point.",
                extra={"h": f(h)})
            rec["obstruction_codes"] = classify_codes(rec, ["MECHANISM_NOT_IN_MODEL"])
            recs.append(rec)
            dets.append(det)
    # largest |h| for which the SUSY point reaches Re S >= 1 (g_s <= 1): |h| = exp(-alpha)(1 + 2 alpha)
    hmax = mp.exp(-alpha) * (1 + 2 * alpha)
    dets.append({"branch_id": "B4_flux_constant:control_threshold",
                 "abs_h_max_for_gs_le_1": s30(hmax),
                 "note": "Class A point Re S(h) is decreasing in |h|; Re S >= 1 needs |h| <= exp(-4 pi^2)(1 + 8 pi^2)."})
    return recs, dets


def branch_B5():
    """Single exponent (B1) plus a non-increasing positive term c_D / s^3 at tau = i."""
    alpha = 4 * mp.pi ** 2
    model = Model(6, Omega([(mp.mpf(1), alpha)]), [ModulusFactor()] * 6)
    roots_all = []
    scan = []
    for cexp in range(-12, 7, 3):
        cD = mp.mpf(10) ** cexp

        def V1(s):
            return model.V(reduced_point(model, s, 0, 0, 1)) + cD / s ** 3

        def dV(s):
            return mp.diff(V1, s)

        grid = [mp.mpf(10) ** (mp.mpf(k) / 40) for k in range(-200, 41)]  # 1e-5 .. 10
        vals = [dV(s) for s in grid]
        roots = []
        for i in range(len(grid) - 1):
            if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
                r = mp.findroot(dV, (grid[i], grid[i + 1]), solver="anderson")
                roots.append(r)
        roots_all += roots
        scan.append({"c_D": f(cD), "stationary_re_S": [s30(r) for r in roots],
                     "max_stationary_re_S": None if not roots else f(max(roots))})
    bound = mp.sqrt(2) / (2 * alpha)
    assert all(r <= bound * (1 + mp.mpf("1e-20")) for r in roots_all)
    rec = {
        "branch_id": "B5_fi_dterm_and_positive_runaway_terms:lemma_plus_scan",
        "model_class": "DFP_CLASS_0",
        "control_classification": "physical",
        "vacuum_class": "NO_STATIONARY_POINT",
        "obstruction_codes": ["STRONG_COUPLING_ONLY", "DINE_SEIBERG_RUNAWAY"],
        "notes": "Lean thm_strong_coupling: adding any potential term that is non-increasing in s to the "
                 "single-exponent F-term potential leaves stationary points only where dV_F/dx >= 0, i.e. "
                 "x = 2 alpha s <= sqrt(2), Re S <= sqrt(2)/(8 pi^2) = 0.0179, g_s >= 7.47. The c_D/s^3 "
                 "D-term scan confirms: every stationary point found lies below this bound.",
        "re_S_upper_bound": f(bound),
        "g_s_lower_bound": f(1 / mp.sqrt(bound)),
        "n_stationary_points_found": len(roots_all),
        "max_stationary_re_S_found": None if not roots_all else f(max(roots_all)),
    }
    rec.update(common_flags())
    return [rec], [{"branch_id": rec["branch_id"], "scan": scan}]


def branch_B6():
    lam = Fraction(-247, 10 ** 6)
    rec = {
        "branch_id": "B6_n0_scherk_schwarz:class0_example_eq_8_30",
        "model_class": "DFP_CLASS_0",
        "control_classification": "physical",
        "vacuum_class": "RUNAWAY",
        "obstruction_codes": ["DILATON_TADPOLE_RUNAWAY"],
        "notes": "N = 0 Class 0 example (arXiv:2604.07950v2 Eq. 8.30): Lambda_ST = -2.47e-4 M^4 at the free "
                 "fermionic point. The genus-one energy carries no exp(-2 phi) factor, so in Einstein frame "
                 "V = Lambda / s^2 (M_P units, Lambda in string units) and dV/ds = -2 Lambda / s^3 != 0 for "
                 "Lambda != 0 (Lean thm_tadpole): no stationary point at finite s. A model with Lambda = 0 "
                 "would be flat at this order (FLAT_DIRECTIONS). Lambda is known only at the free fermionic "
                 "point, so its dependence on the 12 geometric moduli is not computed here.",
        "lambda_ST_over_M4": f(lam),
    }
    rec.update(common_flags())
    return [rec], []


def branch_B7():
    rec = flat_record(
        "B7_discrete_wilson_lines:class0", "DFP_CLASS_0", ["FLAT_DIRECTIONS", "MECHANISM_NOT_IN_MODEL"],
        "Discrete Wilson lines are quantised boundary-condition data: they add no continuous term to V "
        "for the 14 real DOF, so with W = 0 every direction stays flat. A choice that changes the hidden "
        "group (to permit a racetrack) defines a different model outside the DFP Class 0 example.",
        in_model=False)
    return [rec], []


def run():
    mp.mp.dps = DPS
    all_recs, all_dets = [], []
    for fn in (branch_B0, branch_B1, branch_B2, branch_B3, branch_B4, branch_B5, branch_B6, branch_B7):
        r, d = fn()
        all_recs += r
        all_dets += d
        print(fn.__name__, len(r), "records", flush=True)
    return {"branches": all_recs}, {"details": all_dets, "dps": DPS}


def dump(obj, path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(obj, indent=1, allow_nan=False, sort_keys=True) + "\n")


def main(argv):
    res, det = run()
    if "--print" in argv:
        print(json.dumps(res, indent=1, allow_nan=False))
        return 0
    RESULTS.mkdir(exist_ok=True)
    dump(res, RESULTS / "branches.json")
    dump(det, RESULTS / "details.json")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
