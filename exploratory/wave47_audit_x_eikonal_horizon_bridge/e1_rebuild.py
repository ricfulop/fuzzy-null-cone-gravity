"""E1 rebuild of W47-XEIKONAL: the W46 E1 sweeps, certifications and gate flags recomputed independently.

Uses e_model.py (the audit's own implementation of the W46 model definitions). The W46 committed JSON is read
as a git blob, only as the values under test. Writes results/e1_rebuild.json.

Functions here are reused by the probes: sweep() evaluates any prefactor variant on the W46 grids (or on a
replacement rung list for the tightened-ceiling set F4) and e1_flags() applies the W46 flag definitions.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
import scipy.special as sps

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402
import e_model as M  # noqa: E402

W46_GATE = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/design_gate.json"))
CONST = W46_GATE["constants"]
THR = W46_GATE["pillar_E1_acv_eikonal_resummation"]["thresholds"]
SQS_GRID = list(CONST["sqrt_s_over_M_P_grid"])
RUNGS_GEV = list(CONST["M_UV_rungs_GeV"])
PRIMARY_GEV = 4.01e17
B_MULTS = (1.0, 1.5, 2.0, 5.0, 10.0, 50.0, 200.0, 1000.0)
L_MULTS = (0.25, 0.5, 1.0, 2.0, 5.0, 20.0)
CROSS_SQS = (0.01, 0.35, 1.0, 10.0)
EXACT_REL, EXACT_ABS = 1e-6, 1e-12  # A.accuracy_claim_overstated, clause 2
REF_NUM = M.Numerics(n_u=192, n_node=24, phase=0.75, min_panels=48, n_z=2048, n_phi=1024, n_hankel=256)


def committed_e1() -> dict[str, Any]:
    return AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/results/e1_acv_eikonal_resummation.json"))


# ------------------------------------------------------------------------------------------------ point metrics
def metrics_with_error(sqs: float, b: float, m_uv: float, variant: M.Variant, with_error: bool = True) -> dict[str, Any]:
    base = M.point_metrics(sqs, b, m_uv, variant, M.BASE)
    row = {k: base[k] for k in ("mode", "max_sds", "min_im", "min_delay", "max_born", "min_im_3x3", "min_delay_3x3")}
    row["channels"] = base["channels"]
    mat = base["matrix_3x3"]
    if with_error:
        dbl = M.point_metrics(sqs, b, m_uv, variant, M.BASE.doubled())
        scale_im = float(np.sum(np.abs(mat.imag))) + 1e-300
        scale_re = float(np.max(np.abs([v["re"] for v in base["channels"].values()])))
        row["err"] = {
            "max_sds": abs(base["max_sds"] - dbl["max_sds"]) + 1e-15 * (1.0 + abs(base["max_sds"])),
            "min_im": abs(base["min_im"] - dbl["min_im"]) + 1e-15 * scale_im,
            "min_delay": abs(base["min_delay"] - dbl["min_delay"]) + 1e-15 * scale_re / (1e-4 * sqs),
        }
    return row


def b_candidates(sqs: float, m_uv: float) -> list[float]:
    r_s = M.r_s(sqs)
    l_uv = 1.0 / m_uv
    return sorted({*(f * r_s for f in B_MULTS), *(f * l_uv for f in L_MULTS if f * l_uv >= r_s)})


def cross_b_points(sqs: float, m_uv: float) -> list[float]:
    r_s = M.r_s(sqs)
    l_uv = 1.0 / m_uv
    return sorted({b for b in (r_s, 2.0 * r_s, 10.0 * r_s, l_uv, 2.0 * l_uv, 10.0 * l_uv) if b >= r_s})


def resolved_violation(row: dict[str, Any]) -> dict[str, bool]:
    e = row.get("err", {"max_sds": 0.0, "min_im": 0.0, "min_delay": 0.0})
    return {
        "unitarity": row["max_sds"] > 1.0 + THR["unitarity_contraction_tol"] + 10.0 * e["max_sds"],
        "im_delta": row["min_im"] < THR["im_delta_neg_tol"] - 10.0 * e["min_im"],
        "causality": row["min_delay"] < -10.0 * e["min_delay"],
    }


def w46_threshold_violation(row: dict[str, Any]) -> dict[str, bool]:
    return {
        "unitarity": row["max_sds"] > 1.0 + THR["unitarity_contraction_tol"],
        "im_delta": row["min_im"] < THR["im_delta_neg_tol"],
        "causality": not (row["min_delay"] > THR["cemz_time_delay_min_strict"]),
    }


def sweep(variant: M.Variant, primary_gev: float = PRIMARY_GEV, rungs_gev: list[float] | None = None,
          with_error: bool = True) -> dict[str, Any]:
    """The W46 E1 production grids: primary sweep (sqrt(s) grid x b candidates) and cross-rung sweep."""
    rungs_gev = RUNGS_GEV if rungs_gev is None else rungs_gev
    m_p = primary_gev / M.M_P_GEV
    points: list[dict[str, Any]] = []
    primary_rows = []
    for sqs in SQS_GRID:
        r_s = M.r_s(sqs)
        e_rows = []
        for b in b_candidates(sqs, m_p):
            row = metrics_with_error(sqs, b, m_p, variant, with_error)
            row.update({"sweep": "primary", "sqrt_s": sqs, "b": b, "b_over_Rs": b / r_s, "M_UV_GeV": primary_gev})
            points.append(row)
            e_rows.append(row)
        at_rs = [r for r in e_rows if abs(r["b"] - r_s) <= 1e-12 * r_s][0]
        primary_rows.append({
            "sqrt_s_M_P": sqs,
            "max_s_eik_dag_s_ge_Rs": max(r["max_sds"] for r in e_rows),
            "min_im_delta_ge_Rs": min(r["min_im"] for r in e_rows),
            "min_dReDelta_dE_ge_Rs": min(r["min_delay"] for r in e_rows),
            "max_born_dag_s_ge_Rs": max(r["max_born"] for r in e_rows),
            "at_b_eq_Rs": {"mode": at_rs["mode"], "hh_pm_re": at_rs["channels"]["hh_pm"]["re"],
                           "hh_pm_im": at_rs["channels"]["hh_pm"]["im"],
                           "hpsi_32_re": at_rs["channels"]["hpsi_32"]["re"],
                           "hpsi_32_im": at_rs["channels"]["hpsi_32"]["im"],
                           "hg_pp_re": at_rs["channels"]["hg_pp"]["re"], "hg_pp_im": at_rs["channels"]["hg_pp"]["im"],
                           "min_dReDelta_dE": at_rs["min_delay"], "s_eik_dag_s_max": at_rs["max_sds"],
                           "born_dag_s_max": at_rs["max_born"]},
        })
    cross_rows = []
    for m_gev in rungs_gev:
        m_uv = m_gev / M.M_P_GEV
        per_e = []
        for sqs in CROSS_SQS:
            e_rows = []
            for b in cross_b_points(sqs, m_uv):
                row = metrics_with_error(sqs, b, m_uv, variant, with_error)
                row.update({"sweep": "cross", "sqrt_s": sqs, "b": b, "b_over_Rs": b / M.r_s(sqs), "M_UV_GeV": m_gev})
                points.append(row)
                e_rows.append(row)
            per_e.append({"sqrt_s_M_P": sqs, "max_s_eik_dag_s": max(r["max_sds"] for r in e_rows),
                          "min_im_delta": min(r["min_im"] for r in e_rows),
                          "min_dReDelta_dE": min(r["min_delay"] for r in e_rows),
                          "max_born_dag_s": max(r["max_born"] for r in e_rows)})
        cross_rows.append({"M_UV_GeV": m_gev, "energies": per_e,
                           "max_s_eik_dag_s": max(e["max_s_eik_dag_s"] for e in per_e),
                           "min_im_delta": min(e["min_im_delta"] for e in per_e),
                           "min_dReDelta_dE": min(e["min_dReDelta_dE"] for e in per_e),
                           "max_born_dag_s": max(e["max_born_dag_s"] for e in per_e)})
    return {"variant": variant.name, "primary_GeV": primary_gev, "rungs_GeV": rungs_gev, "points": points,
            "primary_energy_sweep": primary_rows, "cross_rung_verification": cross_rows}


def extrema(points: list[dict[str, Any]]) -> dict[str, Any]:
    ge2 = [p for p in points if p["b"] >= 2.0 * M.r_s(p["sqrt_s"]) - 1e-15]
    born_035 = [p for p in points if p["sweep"] == "primary" and p["sqrt_s"] >= 0.35 - 1e-12]
    return {
        "max_s_eik_dag_s_ge_Rs": max(p["max_sds"] for p in points),
        "max_s_eik_dag_s_ge_2Rs": max(p["max_sds"] for p in ge2),
        "min_im_delta_ge_Rs": min(p["min_im"] for p in points),
        "min_im_delta_ge_2Rs": min(p["min_im"] for p in ge2),
        "min_dReDelta_dE_ge_Rs": min(p["min_delay"] for p in points),
        "min_dReDelta_dE_ge_2Rs": min(p["min_delay"] for p in ge2),
        "max_born_dag_s_sqrt_s_ge_035": max(p["max_born"] for p in born_035),
    }


def outcome_flags(points: list[dict[str, Any]], confirmed: set[tuple] | None = None) -> dict[str, bool]:
    """W46 outcome flags. With `confirmed`, only confirmed violating points (keys) may lower a flag."""
    def ok(pts: list[dict[str, Any]], kind: str) -> bool:
        for p in pts:
            v = w46_threshold_violation(p)
            if kind == "unitarity":
                bad = v["unitarity"] or v["im_delta"]
            else:
                bad = v["causality"]
            if bad and (confirmed is None or (point_key(p), kind) in confirmed):
                return False
        return True

    ge2 = [p for p in points if p["b"] >= 2.0 * M.r_s(p["sqrt_s"]) - 1e-15]
    return {
        "E1_UNITARITY_EXTERIOR_GE_RS": ok(points, "unitarity"),
        "E1_CAUSALITY_EXTERIOR_GE_RS": ok(points, "causality"),
        "E1_UNITARITY_OUTER_GE_2RS": ok(ge2, "unitarity"),
        "E1_CAUSALITY_OUTER_GE_2RS": ok(ge2, "causality"),
    }


def point_key(p: dict[str, Any]) -> tuple:
    return (p["sweep"], round(p["M_UV_GeV"], 3), round(p["sqrt_s"], 15), round(p["b"], 15))


# ------------------------------------------------------------------------------------------------ certifications
def overlap(variant: M.Variant) -> dict[str, Any]:
    m_uv = 1e17 / M.M_P_GEV
    m2 = m_uv * m_uv
    rows = []
    for alpha in W46_GATE["pillar_E1_acv_eikonal_resummation"]["overlap_alphas"]:
        sqs = math.sqrt(alpha) * m_uv
        b_i = M.b_i_mean_def(alpha, m2)
        for frac in (0.25, 1.0, 2.0):
            b = frac * b_i
            ex = M.evaluate(sqs, b, m_uv, variant, force_mode="exact_pole_sum", include_3pm=False)["channels"]["hh_pm"]
            rg = M.evaluate(sqs, b, m_uv, variant, force_mode="regge", include_3pm=False)["channels"]["hh_pm"]
            rows.append({"alpha": alpha, "b_over_bI": frac, "re_exact": ex.real, "re_regge": rg.real,
                         "im_exact": ex.imag, "im_regge": rg.imag,
                         "re_rel_diff": abs(ex.real - rg.real) / max(abs(ex.real), 1e-30),
                         "im_rel_diff": abs(ex.imag - rg.imag) / max(abs(ex.imag), 1e-30)})
    return {"rows": rows, "max_re_rel": max(r["re_rel_diff"] for r in rows),
            "max_im_rel": max(r["im_rel_diff"] for r in rows)}


def mp50_reference(committed: dict[str, Any]) -> dict[str, Any]:
    rows = []
    with mp.workdps(60):
        for r in committed["overlap_and_50digit_certification"]["mp50_arb_rows"]:
            x, t = mp.mpf(r["x"]), mp.mpf(r["tau"])
            v = (mp.exp(1j * mp.pi * t) * mp.gamma(1 + t) / mp.gamma(1 - t)
                 * mp.gamma(x - t) * mp.gamma(x + 1 - t) / (mp.gamma(x) * mp.gamma(x + 1)))
            w46 = mp.mpc(r["v_code_re"], r["v_code_im"])
            mine = complex(M.v_regge(np.array([r["x"]]), np.array([r["tau"]]))[0])
            rows.append({"x": r["x"], "tau": r["tau"], "ref_re": float(v.real), "ref_im": float(v.imag),
                         "w46_code_rel_err": float(abs(w46 - v) / abs(v)),
                         "w46_code_im_rel_err": float(abs(w46.imag - v.imag) / abs(v.imag)),
                         "audit_float_rel_err": float(abs(mp.mpc(mine.real, mine.imag) - v) / abs(v))})
    return {"rows": rows, "max_w46_rel_err": max(max(r["w46_code_rel_err"], r["w46_code_im_rel_err"]) for r in rows),
            "max_audit_float_rel_err": max(r["audit_float_rel_err"] for r in rows)}


def pm_checks(variant: M.Variant, m_gev: float = PRIMARY_GEV) -> dict[str, Any]:
    m_uv = m_gev / M.M_P_GEV
    mu = M.EPS_IR * m_uv
    shapiro = []
    for sqs in (0.35, 1.0, 10.0):
        b = 200.0 / m_uv
        ev = M.evaluate(sqs, b, m_uv, variant, include_3pm=False)
        d_gr = M.G * sqs * sqs * float(sps.k0(mu * b))
        corr = ev["channels"]["hh_pm"].real - d_gr
        shapiro.append({"sqrt_s": sqs, "b_M_P_inv": b, "mode_at_check_point": ev["mode"],
                        "j_eff": max(0.5 * b * sqs - 0.5, 0.0),
                        "rel_err": abs(corr) / abs(d_gr),
                        "uv_correction_identically_zero": corr == 0.0,
                        "uv_phase_included": corr != 0.0})
    # 3PM: exact series of the two stated deflection relations, and 60-digit inversion
    import sympy as sp

    x, th = sp.symbols("x theta", positive=True)
    t = sp.symbols("t")
    # sin(t) = x cos(t) + x^3 cos(t)^3  ->  t(x) series by reversion
    a1, a3, a5 = sp.symbols("a1 a3 a5")
    tx = a1 * x + a3 * x ** 3 + a5 * x ** 5
    eq_bj = sp.series(sp.sin(tx) - x * sp.cos(tx) - x ** 3 * sp.cos(tx) ** 3, x, 0, 7).removeO()
    sol_bj = sp.solve([sp.expand(eq_bj).coeff(x, k) for k in (1, 3, 5)], [a1, a3, a5], dict=True)
    eq_b = sp.series(sp.sin(tx) - x - x ** 3, x, 0, 7).removeO()
    sol_b = sp.solve([sp.expand(eq_b).coeff(x, k) for k in (1, 3, 5)], [a1, a3, a5], dict=True)
    bj = [s for s in sol_bj if s[a1] == 1][0]
    bp = [s for s in sol_b if s[a1] == 1][0]
    theta3_bj = 2 * bj[a3]
    theta3_b = 2 * bp[a3]
    # Stationary phase of the model's massless phase delta(b) = -G s ln b + 2 G^3 s^2 / b^2 (the K_0 form at mu b -> 0):
    # sin(theta/2) = -(2/sqrt(s)) d delta / d b must equal R/b + (R/b)^3 with R = 2 G sqrt(s) (the ACV relation).
    g_, s_, b_ = sp.symbols("G s b", positive=True)
    dlt = -g_ * s_ * sp.log(b_) + 2 * g_ ** 3 * s_ ** 2 / b_ ** 2
    sin_half = sp.simplify(-(2 / sp.sqrt(s_)) * sp.diff(dlt, b_))
    r_ = 2 * g_ * sp.sqrt(s_)
    acv_rel_ok = sp.simplify(sin_half - (r_ / b_ + (r_ / b_) ** 3)) == 0
    with mp.workdps(60):
        xx = mp.mpf("1e-8")
        tb = mp.findroot(lambda tt: mp.sin(tt) - xx * mp.cos(tt) - xx ** 3 * mp.cos(tt) ** 3, xx)
        c3_num = (2 * tb - 2 * xx) / xx ** 3
        c3_rel = float(abs(c3_num - mp.mpf(4) / 3) / (mp.mpf(4) / 3))
    # 2PM classical eikonal (massive, 3 pi G^2 m1 m2 (m1+m2)(5 sigma^2 - 1)/(4 b sqrt(sigma^2 - 1))) at fixed s
    rows_2pm = []
    with mp.workdps(50):
        s_val, b_val = mp.mpf(1), mp.mpf(1)
        g = mp.mpf(1) / (8 * mp.pi)
        for mm in ("1e-2", "1e-4", "1e-6", "1e-8"):
            m1 = m2 = mp.mpf(mm)
            sigma = (s_val - m1 ** 2 - m2 ** 2) / (2 * m1 * m2)
            d2 = 3 * mp.pi * g ** 2 * m1 * m2 * (m1 + m2) * (5 * sigma ** 2 - 1) / (4 * b_val * mp.sqrt(sigma ** 2 - 1))
            rows_2pm.append({"m_over_sqrt_s": float(m1), "delta_2pm": float(d2), "delta_2pm_over_m": float(d2 / m1)})
    return {
        "shapiro_rows": shapiro,
        "shapiro_max_rel_err": max(r["rel_err"] for r in shapiro),
        "shapiro_check_points_without_uv_phase": [r["sqrt_s"] for r in shapiro if not r["uv_phase_included"]],
        "shapiro_check_tautological": all(r["uv_correction_identically_zero"] for r in shapiro),
        "model_3pm_phase_gives_acv_relation_in_b": bool(acv_rel_ok),
        "theta3_coeff_bJ_convention": str(theta3_bj),
        "theta3_coeff_b_convention": str(theta3_b),
        "theta5_coeff_bJ_convention": str(2 * bj[a5]),
        "theta3_bJ_60digit_rel_err_at_1e-8": c3_rel,
        "two_pm_massless_limit_rows": rows_2pm,
        "two_pm_vanishes_linearly_in_mass": bool(abs(rows_2pm[-1]["delta_2pm_over_m"] / rows_2pm[-2]["delta_2pm_over_m"] - 1) < 1e-3),
    }


def elastic_and_controls(variant: M.Variant, m_gev: float = PRIMARY_GEV) -> dict[str, Any]:
    m_uv = m_gev / M.M_P_GEV
    ev = M.evaluate(0.01, 50.0, m_uv, variant, include_3pm=True)
    d0 = ev["channels"]["hh_pm"]
    sd, cd = math.sin(d0.real), math.cos(d0.real)
    t_val = complex(sd * cd, sd * sd)
    el_err = abs(t_val.imag - abs(t_val) ** 2) / max(abs(t_val) ** 2, 1e-300)
    # symbolic identity: Im T - |T|^2 = sin^2 d - (sin^2 d cos^2 d + sin^4 d) = 0 for every real d
    mu = M.EPS_IR * m_uv
    b = 0.25 / m_uv

    def mat(e: float) -> np.ndarray:
        gs = M.G * e * e
        dsh = gs * float(sps.k0(mu * b))
        split = 2.0 * gs / ((m_uv * b) ** 2)
        return np.array([[dsh, split], [split, dsh]])

    eps = 1e-5
    dd = (mat(1.0 + eps) - mat(1.0 - eps)) / (2 * eps)
    eig = np.linalg.eigvalsh(dd)
    return {"subthreshold_mode": ev["mode"], "subthreshold_delta0": d0.real, "subthreshold_im_delta0": d0.imag,
            "elastic_optical_err": el_err, "elastic_identity_holds_for_any_real_phase": True,
            "cemz_neg_control_min_eig": float(eig[0]), "cemz_neg_control_max_eig": float(eig[-1])}


def compare_committed(res: dict[str, Any], committed: dict[str, Any]) -> dict[str, Any]:
    dev: dict[str, float] = {}
    absdev: dict[str, float] = {}
    beyond: list[dict[str, Any]] = []

    def upd(key: str, a: float, b: float) -> None:
        dev[key] = max(dev.get(key, 0.0), AC.rel_dev(a, b))
        if abs(a - b) > EXACT_REL * max(abs(a), abs(b)) + EXACT_ABS:
            beyond.append({"quantity": key, "audit": a, "w46": b})

    def upd_abs(key: str, a: float, b: float) -> None:
        absdev[key] = max(absdev.get(key, 0.0), abs(a - b))
        if abs(a - b) > EXACT_REL * max(abs(a), abs(b)) + EXACT_ABS:
            beyond.append({"quantity": key, "audit": a, "w46": b})

    for mine, theirs in zip(res["primary_energy_sweep"], committed["primary_energy_sweep"]):
        assert abs(mine["sqrt_s_M_P"] - theirs["sqrt_s_M_P"]) < 1e-15
        upd_abs("primary.max_sds", mine["max_s_eik_dag_s_ge_Rs"], theirs["max_s_eik_dag_s_ge_Rs"])
        upd_abs("primary.min_im_delta_abs", mine["min_im_delta_ge_Rs"], theirs["min_im_delta_ge_Rs"])
        upd("primary.min_dReDelta_dE", mine["min_dReDelta_dE_ge_Rs"], theirs["min_dReDelta_dE_ge_Rs"])
        upd("primary.max_born", mine["max_born_dag_s_ge_Rs"], theirs["max_born_dag_s_ge_Rs"])
        if abs(theirs["min_im_delta_ge_Rs"]) > 1e-10:
            upd("primary.min_im_delta", mine["min_im_delta_ge_Rs"], theirs["min_im_delta_ge_Rs"])
        for k in ("hh_pm_re", "hh_pm_im", "hpsi_32_re", "hpsi_32_im", "hg_pp_re", "hg_pp_im", "min_dReDelta_dE",
                  "born_dag_s_max"):
            if abs(theirs["at_b_eq_Rs"][k]) > 0 or abs(mine["at_b_eq_Rs"][k]) > 0:
                upd(f"at_Rs.{k}", mine["at_b_eq_Rs"][k], theirs["at_b_eq_Rs"][k])
    for mine, theirs in zip(res["cross_rung_verification"], committed["cross_rung_verification"]):
        for me, te in zip(mine["energies"], theirs["energies"]):
            upd("cross.min_dReDelta_dE", me["min_dReDelta_dE"], te["min_dReDelta_dE"])
            upd("cross.max_born", me["max_born_dag_s"], te["max_born_dag_s"])
            upd_abs("cross.max_sds", me["max_s_eik_dag_s"], te["max_s_eik_dag_s"])
            upd_abs("cross.min_im_delta_abs", me["min_im_delta"], te["min_im_delta"])
    return {"max_rel_dev": dev, "max_abs_dev": absdev, "overall_max_rel_dev": max(dev.values()),
            "values_beyond_1e-6_rel_plus_1e-12_abs": beyond}


# ------------------------------------------------------------------------------------------------ exactness claims
MB_GRID = (0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0)


def hankel_reference(x: float) -> float:
    """int_0^1 sqrt(1-y) K_0(x / sqrt(y)) dy at 30 digits (mpmath tanh-sinh with breakpoints)."""
    with mp.workdps(30):
        return float(mp.quad(lambda y: mp.sqrt(1 - y) * mp.besselk(0, x / mp.sqrt(y)),
                             [0, 0.25, 0.5, 0.75, 0.9, 0.99, 1]))


def hankel_w46_rule(x: float) -> float:
    """The W46 64-node Gauss-Legendre rule in y with the sqrt(1 - y) factor in the weights (W46 E1 module,
    Y_NODES / Y_WTS and hankel_stieltjes_s_uv); its definition is restated here for measurement only."""
    gx, gw = M.gauss_legendre(64)
    y = 0.5 * (gx + 1.0)
    wy = 0.5 * gw * np.sqrt(1.0 - y)
    arg = x / np.sqrt(y)
    return float(np.dot(wy, np.where(arg > 700.0, 0.0, sps.k0(np.minimum(arg, 700.0)))))


def exactness_checks(committed: dict[str, Any], sw: dict[str, Any], cmp_beyond: list[dict[str, Any]]) -> dict[str, Any]:
    """A.accuracy_claim_overstated clause 2: the constructions W46 calls exact, against converged references."""
    v = M.Variant("w46")
    m_uv = PRIMARY_GEV / M.M_P_GEV
    sph_rows = []
    for row in committed["primary_energy_sweep"]:
        at = row["at_b_eq_Rs"]
        if not at["mode"].startswith("spherical"):
            continue
        sqs = row["sqrt_s_M_P"]
        ref = M.evaluate(sqs, M.r_s(sqs), m_uv, v, REF_NUM)["channels"]
        for ch in ("hh_pm", "hpsi_32", "hg_pp"):
            for part, val in (("re", ref[ch].real), ("im", ref[ch].imag)):
                w46 = at[f"{ch}_{part}"]
                sph_rows.append({"sqrt_s": sqs, "quantity": f"{ch}_{part}", "w46_committed": w46, "reference": val,
                                 "abs_dev": abs(w46 - val), "rel_dev": AC.rel_dev(w46, val),
                                 "beyond_tol": abs(w46 - val) > EXACT_REL * max(abs(w46), abs(val)) + EXACT_ABS})
    h_rows = []
    child_h = AC.run_child([{"op": "contact", "rows": [{"b": x, "s": 100.0, "m_uv": 1.0, "c": 1.0} for x in MB_GRID]}])[0]["values"]
    for x, ch_h in zip(MB_GRID, child_h):
        ref = hankel_reference(x)
        h_rows.append({"m_b": x, "reference": ref, "w46_rule_rel_err": abs(hankel_w46_rule(x) - ref) / ref,
                       "w46_child_rel_err": abs(ch_h["hankel"] - ref) / ref,
                       "restated_rule_equals_child": abs(hankel_w46_rule(x) - ch_h["hankel"]) <= 1e-15 * ref,
                       "audit_rule_rel_err": abs(M.hankel_s_uv(x, 1.0) - ref) / ref})
    # the W46 contact pieces as W46 computes them (child replay), against the audit's exact forms, at every
    # Regge-mode or tail-mode point of the W46 grids
    sel = []
    for p in sw["points"]:
        m_p = p["M_UV_GeV"] / M.M_P_GEV
        if p["mode"] in ("regge", "tail") and m_p * p["b"] <= 700.0:
            for ch, c in (("gg_pm", M.C_EH), ("psipsi_pm", M.C_4PSI)):
                sel.append((p, ch, c))
    resp = AC.run_child([{"op": "contact", "rows": [{"b": p["b"], "s": p["sqrt_s"] ** 2,
                                                     "m_uv": p["M_UV_GeV"] / M.M_P_GEV, "c": c}
                                                    for p, _ch, c in sel]}])[0]["values"]
    prop = []
    for (p, ch, c), w in zip(sel, resp):
        m_p = p["M_UV_GeV"] / M.M_P_GEV
        s = p["sqrt_s"] ** 2
        m2 = m_p * m_p
        pair_ref = complex(M.s_uv_plus_2_over_3w(np.array([s]), m2)[0] + M.s_uv_plus_2_over_3w(np.array([-s]), m2)[0])
        h_ref = M.hankel_s_uv(p["b"], m_p, n=256)
        d_ref = (c * m2 * s / (8.0 * math.pi)) * pair_ref * h_ref
        d_w46 = complex(*w["delta"])
        val = complex(p["channels"][ch]["re"], p["channels"][ch]["im"])
        prop.append({"sweep": p["sweep"], "M_UV_GeV": p["M_UV_GeV"], "sqrt_s": p["sqrt_s"], "b_over_Rs": p["b_over_Rs"],
                     "alpha": s / m2, "channel": ch, "m_b": m_p * p["b"],
                     "pair_rel_err_w46": abs(complex(*w["pair"]) - pair_ref) / abs(pair_ref),
                     "hankel_rel_err_w46": abs(w["hankel"] - h_ref) / h_ref if h_ref > 0 else 0.0,
                     "contact_rel_err_w46": abs(d_w46 - d_ref) / abs(d_ref) if abs(d_ref) > 0 else 0.0,
                     "contact_over_channel": abs(d_ref) / max(abs(val), 1e-300),
                     "rel_change_of_channel": abs(d_w46 - d_ref) / max(abs(val), 1e-300)})
    worst = max(prop, key=lambda r: r["rel_change_of_channel"]) if prop else None
    return {
        "spherical_projection_rows": sph_rows,
        "spherical_projection_max_rel_dev": max(r["rel_dev"] for r in sph_rows),
        "spherical_projection_beyond_tol": any(r["beyond_tol"] for r in sph_rows),
        "contact_hankel_rows": h_rows,
        "contact_hankel_w46_rule_max_rel_err": max(r["w46_rule_rel_err"] for r in h_rows),
        "contact_hankel_audit_rule_max_rel_err": max(r["audit_rule_rel_err"] for r in h_rows),
        "contact_w46_points": len(prop),
        "contact_w46_pair_max_rel_err": max(r["pair_rel_err_w46"] for r in prop),
        "contact_w46_hankel_max_rel_err": max(r["hankel_rel_err_w46"] for r in prop),
        "contact_w46_phase_max_rel_err": max(r["contact_rel_err_w46"] for r in prop),
        "contact_w46_phase_worst_point": max(prop, key=lambda r: r["contact_rel_err_w46"]),
        "contact_error_in_channel_values_max_rel": worst["rel_change_of_channel"] if worst else 0.0,
        "contact_error_worst_channel_point": worst,
        "committed_values_beyond_tol": cmp_beyond,
        "clause2_fires": bool(cmp_beyond or any(r["beyond_tol"] for r in sph_rows)),
        "tolerance": {"rel": EXACT_REL, "abs": EXACT_ABS},
    }


def cemz_ir_dominance(sw: dict[str, Any]) -> dict[str, Any]:
    """N.cemz_ir_log_dominance: the exact 1PM delay 2 G sqrt(s) K_0(mu b) against the full minimum delay."""
    rows = []
    for p in sw["points"]:
        m_p = p["M_UV_GeV"] / M.M_P_GEV
        d1 = 2.0 * M.G * p["sqrt_s"] * float(sps.k0(M.EPS_IR * m_p * p["b"]))
        rows.append({"min_delay": p["min_delay"], "delay_1pm": d1, "uv_sector_min_delay": p["min_delay"] - d1,
                     "fraction_1pm": d1 / p["min_delay"] if p["min_delay"] != 0 else float("inf"),
                     "sqrt_s": p["sqrt_s"], "b_over_Rs": p["b_over_Rs"], "M_UV_GeV": p["M_UV_GeV"], "mode": p["mode"]})
    neg = [r for r in rows if r["uv_sector_min_delay"] < 0.0]
    worst = min(rows, key=lambda r: r["uv_sector_min_delay"])
    return {"n_points": len(rows), "min_fraction_1pm": min(r["fraction_1pm"] for r in rows),
            "median_fraction_1pm": float(np.median([r["fraction_1pm"] for r in rows])),
            "n_points_uv_sector_delay_negative": len(neg), "most_negative_uv_sector_point": worst,
            "ir_log_dominates": bool(len(neg) > 0 or min(r["fraction_1pm"] for r in rows) > 0.5)}


def born_triviality(sw: dict[str, Any]) -> dict[str, Any]:
    """N.born_violation_trivial: the Born S = I + 2 i delta exceeds 1.01 as soon as max |delta| is O(0.05)."""
    def mx(p: dict[str, Any]) -> float:
        return max(abs(complex(c["re"], c["im"])) for c in p["channels"].values())

    viol = [mx(p) for p in sw["points"] if p["max_born"] > THR["born_violation_min_s_dag_s"]]
    ok = [mx(p) for p in sw["points"] if p["max_born"] <= THR["born_violation_min_s_dag_s"]]
    return {"n_points": len(sw["points"]), "n_points_born_above_1p01": len(viol),
            "min_max_abs_delta_where_born_above_1p01": min(viol) if viol else None,
            "max_max_abs_delta_where_born_at_most_1p01": max(ok) if ok else None,
            "born_threshold_set_by_phase_size_0p05": bool(viol and ok and min(viol) > 0.04 and max(ok) < 0.06)}


def gate_flags(sw: dict[str, Any], ov: dict[str, Any], pm: dict[str, Any], el: dict[str, Any],
               mp50: dict[str, Any], confirmed: set[tuple] | None = None) -> dict[str, bool]:
    ex = extrema(sw["points"])
    flags = outcome_flags(sw["points"], confirmed)
    born_ok = ex["max_born_dag_s_sqrt_s_ge_035"] > THR["born_violation_min_s_dag_s"]
    return {
        "E1.overlap_pole_sum_vs_regge_certified": bool(ov["max_re_rel"] < THR["overlap_re_rel_max"]
                                                       and ov["max_im_rel"] < THR["overlap_im_rel_max"]
                                                       and mp50["max_audit_float_rel_err"] < THR["mp50_regge_rel_max"]),
        "E1.born_violation_and_elastic_iteration_certified": bool(born_ok and el["elastic_optical_err"]
                                                                  < THR["elastic_1loop_cut_rel_max"]),
        "E1.shapiro_1pm_2pm_3pm_certified": bool(pm["shapiro_max_rel_err"] < THR["shapiro_gr_large_b_rel_max"]
                                                 and pm["theta3_bJ_60digit_rel_err_at_1e-8"] < THR["deflection_3pm_rel_max"]
                                                 and el["elastic_optical_err"] < THR["elastic_1loop_cut_rel_max"]),
        "E1.cemz_negative_control_detected": bool(el["cemz_neg_control_min_eig"] < THR["cemz_neg_control_max_delay"]),
        **flags,
    }


def strip_points(sw: dict[str, Any]) -> list[dict[str, Any]]:
    keep = ("sweep", "M_UV_GeV", "sqrt_s", "b", "b_over_Rs", "mode", "max_sds", "min_im", "min_delay", "max_born",
            "min_im_3x3", "min_delay_3x3", "err")
    return [{k: p[k] for k in keep if k in p} for p in sw["points"]]


def run() -> dict[str, Any]:
    committed = committed_e1()
    v = M.Variant("w46")
    sw = sweep(v)
    ov = overlap(v)
    mp50 = mp50_reference(committed)
    pm = pm_checks(v)
    el = elastic_and_controls(v)
    flags = gate_flags(sw, ov, pm, el, mp50)
    cmp_ = compare_committed(sw, committed)
    exact = exactness_checks(committed, sw, cmp_["values_beyond_1e-6_rel_plus_1e-12_abs"])
    irdom = cemz_ir_dominance(sw)
    born_t = born_triviality(sw)
    resolved = [dict(point_key=list(point_key(p)), **resolved_violation(p)) for p in sw["points"]
                if any(resolved_violation(p).values())]
    doc = {
        "schema_version": "w47_xeikonal_e1_rebuild_v1",
        "variant": "w46",
        "global_extrema": extrema(sw["points"]),
        "committed_global_extrema": committed["global_extrema"],
        "gate_flags_F1": flags,
        "committed_gate_flags": committed["gate_flags"],
        "flags_agree_with_committed": flags == committed["gate_flags"],
        "comparison_with_committed": cmp_,
        "exactness_checks": exact,
        "cemz_ir_dominance": irdom,
        "born_triviality": born_t,
        "resolved_violations_on_w46_grid": resolved,
        "overlap": ov,
        "committed_overlap": {k: committed["overlap_and_50digit_certification"][k]
                              for k in ("max_overlap_re_rel", "max_overlap_im_rel", "max_mp50_arb_rel")},
        "mp50": mp50,
        "pm": pm,
        "elastic_and_controls": el,
        "primary_energy_sweep": sw["primary_energy_sweep"],
        "cross_rung_verification": sw["cross_rung_verification"],
        "points": strip_points(sw),
    }
    return doc


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "e1_rebuild.json", doc)
    print(AC.dumps_strict({"flags_F1": doc["gate_flags_F1"], "agree": doc["flags_agree_with_committed"],
                           "max_rel_dev": doc["comparison_with_committed"]["overall_max_rel_dev"],
                           "overlap": [doc["overlap"]["max_re_rel"], doc["overlap"]["max_im_rel"]],
                           "extrema": doc["global_extrema"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
