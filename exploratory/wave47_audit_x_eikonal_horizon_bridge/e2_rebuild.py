"""E2 rebuild of W47-XEIKONAL: absorption onsets, b_abs, R_s = ell_UV, R_s = b_I and sqrt(s_BH) at 30 digits.

The smeared ACV Gaussian Im delta(b, s) = G s int_1^2 w(u) (a_I / 2 a_R) exp(-b^2 / 4 a_R) du with
w(u) = 30 (u-1)^2 (2-u)^2, a_R = 2 (ln(alpha/u) + gamma_E) / (u m^2), a_I = pi / (u m^2) is integrated with mpmath
tanh-sinh quadrature at 30 digits (not the W46 64-node rule), and every root is refined with a bracketing solver
at 30 digits. The full-Gamma root uses the audit's own Regge evaluator (e_model). Writes results/e2_rebuild.json.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Callable

import mpmath as mp
import scipy.optimize as sopt

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402
import e_model as M  # noqa: E402

DPS = 30
W46_GATE = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/design_gate.json"))
THR = W46_GATE["pillar_E2_tidal_horizon_crossover"]["thresholds"]
RUNGS_GEV = list(W46_GATE["constants"]["M_UV_rungs_GeV"])
SPECIES_EXACT_GEV = float(W46_GATE["constants"]["M_UV_species_exact_GeV"])
SNAP_SQS = (0.35, 1.0, 8.0, 10.0)


def committed_e2() -> dict[str, Any]:
    return AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/results/e2_tidal_horizon_crossover.json"))


# ------------------------------------------------------------------------------------------------ 30-digit model
def _mpf(x: float | str) -> mp.mpf:
    return mp.mpf(repr(x)) if isinstance(x, float) else mp.mpf(x)


def g_mp() -> mp.mpf:
    return 1 / (8 * mp.pi)


def w_mp(u: mp.mpf) -> mp.mpf:
    return 30 * (u - 1) ** 2 * (2 - u) ** 2


def im_delta_mp(b: mp.mpf, e: mp.mpf, m: mp.mpf) -> mp.mpf:
    s = e * e
    m2 = m * m
    alpha = s / m2
    if alpha <= 1:
        return mp.mpf(0)

    def f(u: mp.mpf) -> mp.mpf:
        a_r = 2 * (mp.log(alpha / u) + mp.euler) / (u * m2)
        a_i = mp.pi / (u * m2)
        return w_mp(u) * (a_i / (2 * a_r)) * mp.exp(-b * b / (4 * a_r))

    return g_mp() * s * mp.quad(f, [1, 1.5, 2])


def b_i_mp(e: mp.mpf, m: mp.mpf) -> mp.mpf:
    m2 = m * m
    alpha = e * e / m2
    if alpha <= 2:
        return 1 / m
    return mp.sqrt(4 * mp.quad(lambda u: w_mp(u) * 2 * (mp.log(alpha / u) + mp.euler) / (u * m2), [1, 1.5, 2]))


def r_s_mp(e: mp.mpf) -> mp.mpf:
    return 2 * g_mp() * e


def refine(fn: Callable[[mp.mpf], mp.mpf], lo: mp.mpf, hi: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """Bracketing root at DPS digits; returns (root, |fn(root)|). Raises if the bracket has no sign change."""
    flo, fhi = fn(lo), fn(hi)
    if flo == 0:
        return lo, mp.mpf(0)
    if fhi == 0:
        return hi, mp.mpf(0)
    if mp.sign(flo) == mp.sign(fhi):
        raise ValueError("root not bracketed")
    root = mp.findroot(fn, (lo, hi), solver="anderson", tol=mp.mpf(10) ** (-2 * DPS + 8), maxsteps=200)
    # guard: the result must stay inside the bracket
    if not (min(lo, hi) <= root <= max(lo, hi)):
        raise ValueError("root left the bracket")
    return root, abs(fn(root))


def float_bracket(fn: Callable[[float], float], x0: float, grow: float = 2.0, rising: bool = True) -> tuple[float, float]:
    """Expand from x0 until fn changes sign; fn is monotone in the scanned direction."""
    lo, hi = x0, x0 * grow
    f_lo = fn(lo)
    n = 0
    while (fn(hi) > 0) == (f_lo > 0):
        lo, f_lo = hi, fn(hi)
        hi *= grow
        n += 1
        if n > 200:
            raise ValueError("no bracket")
    return lo, hi


def onset(m: mp.mpf, target: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    fn = lambda e: im_delta_mp(mp.mpf(0), e, m) - target  # noqa: E731
    lo = 1.0000001 * float(m)  # alpha just above 1
    lo_f, hi_f = float_bracket(lambda e: float(fn(mp.mpf(e))), lo)
    return refine(fn, mp.mpf(lo_f), mp.mpf(hi_f))


def rs_eq_bi(m: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    fn = lambda e: r_s_mp(e) - b_i_mp(e, m)  # noqa: E731
    lo_f, hi_f = float_bracket(lambda e: float(fn(mp.mpf(e))), float(4 * mp.pi / m))
    return refine(fn, mp.mpf(lo_f), mp.mpf(hi_f))


def bh_root(m: mp.mpf, target: mp.mpf, e_on: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    fn = lambda e: im_delta_mp(r_s_mp(e), e, m) - target  # noqa: E731
    lo = float(e_on) * 1.05
    if not float(fn(mp.mpf(lo))) > 0:
        raise ValueError("b_abs does not exceed R_s just above the onset")
    lo_f, hi_f = float_bracket(lambda e: float(fn(mp.mpf(e))), lo, grow=1.5)
    return refine(fn, mp.mpf(lo_f), mp.mpf(hi_f))


def b_abs(e: mp.mpf, m: mp.mpf, target: mp.mpf) -> mp.mpf:
    if im_delta_mp(mp.mpf(0), e, m) <= target:
        return mp.mpf(0)
    fn = lambda b: im_delta_mp(b, e, m) - target  # noqa: E731
    b0 = float(b_i_mp(e, m))
    lo_f, hi_f = 0.0, b0
    while float(fn(mp.mpf(hi_f))) > 0:
        lo_f, hi_f = hi_f, 2.0 * hi_f
    return refine(fn, mp.mpf(lo_f), mp.mpf(hi_f))[0]


def full_gamma_root(m_uv: float, e_guess: float) -> tuple[float, float]:
    """Im delta_hh(R_s(e), e) = 1 with the audit's Regge evaluator (exact Gamma ratios), forced Regge mode."""
    v = M.Variant("w46")

    def fn(e: float) -> float:
        ev = M.evaluate(e, M.r_s(e), m_uv, v, force_mode="regge", include_3pm=False)
        return ev["channels"]["hh_pm"].imag - 1.0

    lo, hi = 0.85 * e_guess, 1.10 * e_guess
    root = sopt.brentq(fn, lo, hi, xtol=1e-13 * e_guess, rtol=1e-14, maxiter=200)
    ev = M.evaluate(root, M.r_s(root), m_uv, v, force_mode="regge", include_3pm=False)
    return root, ev["channels"]["hh_pm"].imag


# ------------------------------------------------------------------------------------------------ rung evaluation
def rung(m_gev: float, with_full_gamma: bool = True) -> dict[str, Any]:
    with mp.workdps(DPS):
        m = _mpf(m_gev) / _mpf(M.M_P_GEV)
        half_p = mp.log(2) / 4
        e_on_1, r1 = onset(m, mp.mpf(1))
        e_on_h, r2 = onset(m, mp.mpf("0.5"))
        e_on_p, r3 = onset(m, half_p)
        e_luv = 4 * mp.pi / m
        e_bi, r4 = rs_eq_bi(m)
        e_bh_1, r5 = bh_root(m, mp.mpf(1), e_on_1)
        e_bh_h, r6 = bh_root(m, mp.mpf("0.5"), e_on_h)
        e_bh_p, r7 = bh_root(m, half_p, e_on_p)
        snaps = []
        for sqs in SNAP_SQS:
            e = _mpf(sqs)
            rs = r_s_mp(e)
            im_rs = im_delta_mp(rs, e, m)
            snaps.append({
                "sqrt_s_M_P": sqs, "R_s_M_P_inv": float(rs), "b_I_M_P_inv": float(b_i_mp(e, m)),
                "Im_delta_at_b0": float(im_delta_mp(mp.mpf(0), e, m)), "Im_delta_at_Rs": float(im_rs),
                "b_abs_Im1_M_P_inv": float(b_abs(e, m, mp.mpf(1))),
                "b_abs_P50_M_P_inv": float(b_abs(e, m, half_p)),
                "P_inel_at_Rs": float(1 - mp.exp(-4 * im_rs)), "R_s_over_ell_UV": float(rs * m),
            })
        a_luv = 2 * e_luv ** 2
        a_bh = 2 * e_bh_1 ** 2
        row = {
            "M_UV_GeV": m_gev, "M_UV_over_M_P": float(m), "ell_UV_M_P_inv": float(1 / m),
            "sqrt_s_onset_Im1_M_P": float(e_on_1), "sqrt_s_onset_2Im1_M_P": float(e_on_h),
            "sqrt_s_onset_P50_M_P": float(e_on_p), "sqrt_s_Rs_eq_ell_UV_M_P": float(e_luv),
            "A_Pl_at_Rs_eq_ell_UV": float(a_luv), "k_at_Rs_eq_ell_UV": int(mp.floor(a_luv / 4)),
            "sqrt_s_Rs_eq_bI_M_P": float(e_bi), "sqrt_s_BH_Im1_M_P": float(e_bh_1),
            "sqrt_s_BH_2Im1_M_P": float(e_bh_h), "sqrt_s_BH_P50_M_P": float(e_bh_p),
            "R_s_at_BH_Im1_M_P_inv": float(r_s_mp(e_bh_1)), "b_abs_over_ell_UV_at_BH_Im1": float(r_s_mp(e_bh_1) * m),
            "A_Pl_at_BH_Im1": float(a_bh), "k_at_BH_Im1": int(mp.floor(a_bh / 4)),
            "max_root_residual": float(max(r1, r2, r3 / half_p, r4 / r_s_mp(e_bi), r5, r6 / mp.mpf("0.5"), r7 / half_p)),
            "snapshots_in_0p35_to_10_M_P": snaps,
        }
    if with_full_gamma:
        m_uv = m_gev / M.M_P_GEV
        root, im_at = full_gamma_root(m_uv, row["sqrt_s_BH_Im1_M_P"])
        ev_g = M.evaluate(row["sqrt_s_BH_Im1_M_P"], M.r_s(row["sqrt_s_BH_Im1_M_P"]), m_uv, M.Variant("w46"),
                          force_mode="regge", include_3pm=False)
        row.update({"sqrt_s_BH_full_gamma_Im1_M_P": root, "full_gamma_root_residual": abs(im_at - 1.0),
                    "im_delta_full_gamma_at_BH_Im1": ev_g["channels"]["hh_pm"].imag,
                    "full_gamma_vs_gauss_BH_rel_diff": abs(root - row["sqrt_s_BH_Im1_M_P"]) / row["sqrt_s_BH_Im1_M_P"]})
    return row


def w46_root_residuals(committed_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """30-digit residual of the committed W46 roots (the scope of the W46 Arb check, with continuum quadrature)."""
    out = []
    with mp.workdps(DPS):
        for r in committed_rows:
            m = _mpf(r["M_UV_GeV"]) / _mpf(M.M_P_GEV)
            for key, tgt in (("sqrt_s_BH_Im1_M_P", mp.mpf(1)), ("sqrt_s_BH_2Im1_M_P", mp.mpf("0.5")),
                             ("sqrt_s_onset_Im1_M_P", None)):
                e = _mpf(r[key])
                if tgt is None:
                    val, tgt_v = im_delta_mp(mp.mpf(0), e, m), mp.mpf(1)
                else:
                    val, tgt_v = im_delta_mp(r_s_mp(e), e, m), tgt
                out.append({"M_UV_GeV": r["M_UV_GeV"], "root": key, "rel_residual": float(abs(val - tgt_v) / tgt_v)})
    return out


def breakdown_rows() -> list[dict[str, Any]]:
    rows = []
    for eta in (0.5, 0.8, 1.0, math.sqrt(2.0), 2.0, 1.5 * math.sqrt(3.0), 5.0, 10.0):
        rows.append({"b_over_Rs": eta, "pm_param": 1.0 / eta ** 2, "Theta_1PM_rad": 2.0 / eta,
                     "Theta_3PM_rad": (4.0 / 3.0) / eta ** 3, "Theta_3PM_over_Theta_1PM": (2.0 / 3.0) / eta ** 2})
    return rows


def run_e2(rungs_gev: list[float], species_gev: float, with_full_gamma: bool = True,
           committed: dict[str, Any] | None = None) -> dict[str, Any]:
    rows = [rung(g, with_full_gamma) for g in rungs_gev]
    with mp.workdps(DPS):
        m_sp = _mpf(species_gev) / _mpf(M.M_P_GEV)
        e_on_sp, _ = onset(m_sp, mp.mpf(1))
        e_bh_sp, _ = bh_root(m_sp, mp.mpf(1), e_on_sp)
        e_luv_sp = 4 * mp.pi / m_sp
        species = {"M_UV_GeV": species_gev, "sqrt_s_Rs_eq_ell_UV_M_P": float(e_luv_sp),
                   "A_Pl_at_Rs_eq_ell_UV": float(2 * e_luv_sp ** 2), "k_at_Rs_eq_ell_UV": int(mp.floor(e_luv_sp ** 2 / 2)),
                   "sqrt_s_BH_Im1_M_P": float(e_bh_sp), "A_Pl_at_BH_Im1": float(2 * e_bh_sp ** 2)}
    # W46 orders the rungs by increasing M_UV; monotonicity is checked in that order
    order = sorted(range(len(rows)), key=lambda i: rows[i]["M_UV_GeV"])
    e_luv = [rows[i]["sqrt_s_Rs_eq_ell_UV_M_P"] for i in order]
    e_bh = [rows[i]["sqrt_s_BH_Im1_M_P"] for i in order]
    mono_luv = all(e_luv[i] > e_luv[i + 1] for i in range(len(e_luv) - 1))
    mono_bh = all(e_bh[i] > e_bh[i + 1] for i in range(len(e_bh) - 1))
    bh_above = all(r["sqrt_s_BH_Im1_M_P"] > r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rows)
    # list-order variant (W46 checks list order; equals the sorted order on the W46 rungs)
    e_luv_l = [r["sqrt_s_Rs_eq_ell_UV_M_P"] for r in rows]
    e_bh_l = [r["sqrt_s_BH_Im1_M_P"] for r in rows]
    mono_list = (all(e_luv_l[i] > e_luv_l[i + 1] for i in range(len(rows) - 1))
                 and all(e_bh_l[i] > e_bh_l[i + 1] for i in range(len(rows) - 1)))
    resid = max(r["max_root_residual"] for r in rows)
    br = breakdown_rows()
    at = [r for r in br if r["b_over_Rs"] == 1.0][0]
    breakdown_ok = bool(abs(at["pm_param"] - THR["breakdown_param_at_Rs"]) < 1e-12
                        and abs(at["Theta_1PM_rad"] - THR["breakdown_theta_1pm_at_Rs_rad"]) < 1e-12
                        and abs(at["Theta_3PM_over_Theta_1PM"] - THR["breakdown_theta_3pm_ratio_at_Rs"]) < 1e-12)
    doc: dict[str, Any] = {"rungs": rows, "species_exact_crosscheck": species,
                           "monotonicity_sqrt_s_Rs_eq_ell_UV_decreasing": mono_luv,
                           "monotonicity_sqrt_s_BH_decreasing": mono_bh, "all_sqrt_s_BH_exceed_Rs_eq_ell_UV": bh_above,
                           "monotonicity_in_list_order": mono_list, "max_root_residual_30digit": resid,
                           "breakdown_rows": br}
    acc_ok = resid < 1e-20
    if committed is not None:
        res = w46_root_residuals(committed["muv_rungs"])
        doc["w46_committed_root_residuals"] = res
        doc["w46_committed_root_max_rel_residual"] = max(r["rel_residual"] for r in res)
        acc_ok = acc_ok and doc["w46_committed_root_max_rel_residual"] < THR["arb_crosscheck_rel_max"]
    four_ok = len(rows) == 4
    doc["gate_flags"] = {
        "E2.four_muv_rungs_evaluated": four_ok,
        "E2.b_abs_vs_Rs_and_lUV_certified": bool(acc_ok),
        "E2.s_bh_dominance_scale_bracketed": bool(mono_luv and mono_bh and bh_above and acc_ok),
        "E2.classical_breakdown_boundary_quantified": breakdown_ok,
        "E2_CROSSOVER_PASS": bool(four_ok and acc_ok and mono_luv and mono_bh and bh_above and breakdown_ok),
    }
    return doc


def compare(doc: dict[str, Any], committed: dict[str, Any]) -> dict[str, Any]:
    keys = ("sqrt_s_onset_Im1_M_P", "sqrt_s_onset_2Im1_M_P", "sqrt_s_onset_P50_M_P", "sqrt_s_Rs_eq_ell_UV_M_P",
            "A_Pl_at_Rs_eq_ell_UV", "sqrt_s_Rs_eq_bI_M_P", "sqrt_s_BH_Im1_M_P", "sqrt_s_BH_2Im1_M_P",
            "sqrt_s_BH_P50_M_P", "R_s_at_BH_Im1_M_P_inv", "b_abs_over_ell_UV_at_BH_Im1", "A_Pl_at_BH_Im1",
            "sqrt_s_BH_full_gamma_Im1_M_P", "im_delta_full_gamma_at_BH_Im1", "full_gamma_vs_gauss_BH_rel_diff")
    dev: dict[str, float] = {}
    k_match = True
    for mine, theirs in zip(doc["rungs"], committed["muv_rungs"]):
        assert mine["M_UV_GeV"] == theirs["M_UV_GeV"]
        for k in keys:
            dev[k] = max(dev.get(k, 0.0), AC.rel_dev(mine[k], theirs[k]))
        k_match = k_match and mine["k_at_Rs_eq_ell_UV"] == theirs["k_at_Rs_eq_ell_UV"] \
            and mine["k_at_BH_Im1"] == theirs["k_at_BH_Im1"]
        for sm, st in zip(mine["snapshots_in_0p35_to_10_M_P"], theirs["snapshots_in_0p35_to_10_M_P"]):
            for k in ("b_I_M_P_inv", "Im_delta_at_b0", "Im_delta_at_Rs", "P_inel_at_Rs", "b_abs_P50_M_P_inv",
                      "b_abs_Im1_M_P_inv"):
                dev["snap." + k] = max(dev.get("snap." + k, 0.0), AC.rel_dev(sm[k], st[k]))
    sp_m, sp_t = doc["species_exact_crosscheck"], committed["species_exact_crosscheck"]
    for k in ("sqrt_s_Rs_eq_ell_UV_M_P", "sqrt_s_BH_Im1_M_P", "A_Pl_at_BH_Im1"):
        dev["species." + k] = AC.rel_dev(sp_m[k], sp_t[k])
    exact_keys = [k for k in dev if "full_gamma" not in k]
    return {"max_rel_dev": dev, "k_levels_match": k_match,
            "max_rel_dev_gaussian_roots": max(dev[k] for k in exact_keys),
            "full_gamma_root_rel_dev": dev["sqrt_s_BH_full_gamma_Im1_M_P"]}


def run() -> dict[str, Any]:
    committed = committed_e2()
    doc = run_e2(RUNGS_GEV, SPECIES_EXACT_GEV, True, committed)
    doc["schema_version"] = "w47_xeikonal_e2_rebuild_v1"
    doc["comparison_with_committed"] = compare(doc, committed)
    doc["committed_gate_flags"] = committed["gate_flags"]
    doc["flags_agree_with_committed"] = doc["gate_flags"] == committed["gate_flags"]
    return doc


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "e2_rebuild.json", doc)
    print(AC.dumps_strict({"flags": doc["gate_flags"], "agree": doc["flags_agree_with_committed"],
                           "cmp": doc["comparison_with_committed"],
                           "w46_root_resid": doc["w46_committed_root_max_rel_residual"],
                           "resid30": doc["max_root_residual_30digit"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
