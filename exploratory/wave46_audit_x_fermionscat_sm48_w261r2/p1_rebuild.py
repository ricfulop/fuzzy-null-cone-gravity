"""Probe 1 float rebuild of the W45-FERMIONSCAT partial waves (W46-XFERMIONSCAT audit).

Independent of the audited lane: amplitudes come from w46_amp / w46_pw (float) and w46_mp (mpmath).
The audited evaluator is only replayed in a child process (w45_child_replay.py) for attribution.

Stages
  scan      dense alpha x extended spin sweep of linear positivity and nonlinear unitarity, both weights,
            committed ('lane') and repaired prefactors, with the frozen resolution rule (two quadrature levels)
  w45def    the W45 per-mechanism criteria recomputed with the W45 implemented definitions on the W45 domain
  nearir    near-IR points s / mu^2 in [0.5, 1e4] and the residue sign of the s = mu^2 regulator pole
  child     W45 amplitudes (child replay) projected with the audit's quadrature at the violation points
  sheet     first-sheet circle integrals and Schwarz reflection (30 digits)
  regge     local Regge exponents on the extended (s, t) grid, unshifted and IR-shifted
  tu        the W45 tu_factor audit recomputed with the audit's evaluator

Writes results/p1_rebuild.json (no timings).
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.special as sps

import p1_exact_levels as EX
import w46_amp as A
import w46_mp as M
import w46_pw as W

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
W45_LANE = REPO / "exploratory" / "wave45_fermionscat_sm48_chiral_w261r2"
A3G_HANDOFF = REPO / "exploratory" / "wave25_A3g_hpsi_allspin_bmax_corridor" / "a3g_handoff.json"
CHILD = LANE / "w45_child_replay.py"
RESULTS = LANE / "results"


def _reject_constant(token):
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


GATE = load_json(LANE / "design_gate.json")
W45_GATE = load_json(W45_LANE / "design_gate.json")
P1W = W45_GATE["pillar_P1_chiral_5channel_smatrix"]
THR = P1W["thresholds"]
PROBE = GATE["probes"]["P1_rebuild"]
W45_ALPHAS = [float(a) for a in GATE["w45_declared_domain"]["p1_alphas"]]
M2 = A.m2_of(A.LAMBDA_SMG_GEV)
MU2 = A.M_IR_OVER_M ** 2 * M2
VARIANTS = ("lane", "repaired")

EVEN = list(P1W["spins_bosonic_even"])
DIAG = list(P1W["spins_bosonic_diagnostic_high"])
W45_2J = {
    "hh_pp": {2 * j for j in EVEN + DIAG},
    "gg_parity": {2 * j for j in EVEN},
    "psipsi_pp": {2 * j for j in EVEN},
    "r2f2": {2 * j for j in EVEN},
    "g3": {2 * j for j in EVEN if j >= 4},
    "coupled": {2 * j for j in P1W["spins_coupled_int"]},
    "hg_pp": {2 * j for j in P1W["spins_hgamma"]},
    "hg_pm": {2 * j for j in P1W["spins_hgamma"] if j >= 3},
    "hpsi_32": set(P1W["twoJ_hpsi_beta3"]),
    "hpsi_52": set(P1W["twoJ_hpsi_beta5"]),
    "gpsi_12": set(P1W["twoJ_gpsi_half"]),
    "gpsi_32": set(P1W["twoJ_hpsi_beta3"]),
}
# frozen extended set (design_gate probes.P1_rebuild.extended_spins)
EXT_BOS = {2 * j for j in PROBE["extended_spins"]["bosonic_even"]}
EXT_2J = {
    "hh_pp": EXT_BOS, "gg_parity": EXT_BOS, "psipsi_pp": EXT_BOS, "r2f2": EXT_BOS, "g3": EXT_BOS,
    "coupled": {2 * j for j in range(2, 61)} - W45_2J["coupled"],
    "hg_pp": {2 * j for j in range(1, 61)} - W45_2J["hg_pp"],
    "hg_pm": {2 * j for j in range(3, 61)} - W45_2J["hg_pm"],
    "hpsi_32": set(range(61, 80, 2)), "hpsi_52": set(range(61, 80, 2)),
    "gpsi_12": set(range(61, 80, 2)), "gpsi_32": set(range(61, 80, 2)),
}
W45_KEYS = {
    "hh_pp_J0_30": ("hh_pp", {2 * j for j in EVEN}),
    "hh_pp_diag_J32_40": ("hh_pp", {2 * j for j in DIAG}),
    "gg_parity_J0_30": ("gg_parity", W45_2J["gg_parity"]),
    "psipsi_pp_J0_30": ("psipsi_pp", W45_2J["psipsi_pp"]),
    "coupled_3x3_J2_30": ("coupled", W45_2J["coupled"]),
    "coupled_r2f2_J0_30": ("r2f2", W45_2J["r2f2"]),
    "coupled_g3_J4_30": ("g3", W45_2J["g3"]),
    "hgamma_pp_J1_30": ("hg_pp", W45_2J["hg_pp"]),
    "hgamma_pm_J3_30": ("hg_pm", W45_2J["hg_pm"]),
    "hpsi_beta3_J3_2_59_2": ("hpsi_32", W45_2J["hpsi_32"]),
    "hpsi_beta5_J5_2_59_2": ("hpsi_52", W45_2J["hpsi_52"]),
    "gpsi_12_J1_2_59_2": ("gpsi_12", W45_2J["gpsi_12"]),
    "gpsi_32_J3_2_59_2": ("gpsi_32", W45_2J["gpsi_32"]),
}


def is_w45_alpha(alpha: float) -> bool:
    return any(alpha == a for a in W45_ALPHAS)


def dense_alphas() -> list[float]:
    lo, hi = -8.0, math.log10(100.5)
    pts = set(W45_ALPHAS)
    for k in range(161):
        pts.add(float(10 ** (lo + k * (hi - lo) / 160)))
    for (a, b) in A.SUPPORT.values():
        for n in range(1, 5):
            pts.add(n * a * (1 + 1e-6))
            pts.add(n * b * (1 - 1e-6))
    return sorted(p for p in pts if p <= 100.5 * (1 + 1e-12))


def tag(alpha: float, blk: str, tj: int) -> str:
    if not is_w45_alpha(alpha):
        return "dense"
    if tj in W45_2J[blk]:
        return "w45"
    if tj in EXT_2J[blk]:
        return "ext_spin"
    return "ext_other"


def fnum(x: float) -> float:
    return float(f"{x:.12e}")


# ---------------------------------------------------------------------------
# Exact sign of the W45 UV-only projections (rational arithmetic, python-flint)
# ---------------------------------------------------------------------------
_Q_CACHE: dict = {}
_LEVEL_CACHE: dict = {}
_SIGN_CACHE: dict = {}


def uv_level_sign(key: str, tj: int, n: int) -> int:
    """Sign of int_0^1 q_J(theta) R_n(theta) d theta with R_n = prod_{k<n} (k - n theta)^2.

    key 'hh': q = P_J(1 - 2 theta) (W45 s^4 Im f_uv on P_J); key 'hpsi_32': q = d^J_{3/2,3/2} (1 - theta)^{3/2}
    (W45 s^2.5 |u|^1.5 Im f_uv on d_{3/2,3/2})."""
    k = (key, tj, n)
    if k not in _SIGN_CACHE:
        if (key, tj) not in _Q_CACHE:
            _Q_CACHE[(key, tj)] = (EX.wigner_q(tj, 0, 0, (0, 0)) if key == "hh"
                                   else EX.wigner_q(tj, 3, 3, (3, 0)))
        if n not in _LEVEL_CACHE:
            _LEVEL_CACHE[n] = EX.level_poly(n)
        _SIGN_CACHE[k] = EX.sign_str(EX.project(_Q_CACHE[(key, tj)], _LEVEL_CACHE[n]))
    return _SIGN_CACHE[k]


def uv_inside_levels(alpha: float, kind: str) -> list[int]:
    """Levels whose pole alpha / n lies strictly inside the weight support (same float test as w46_amp)."""
    a, b = A.SUPPORT[kind]
    return [n for n in range(1, int(math.floor(alpha / a)) + 2) if a < alpha / n < b]


def uv_exact_class(alpha: float, kind: str, key: str, tj: int) -> str:
    """'zero', 'positive', 'negative' or 'indefinite' (mixed level signs) for a W45 UV-only projection.

    Im f_uv = sum over inside levels of (positive weight) * R_n(theta), so the projection is a positive
    combination of the exact level projections."""
    lv = uv_inside_levels(alpha, kind)
    sg = [uv_level_sign(key, tj, n) for n in lv]
    if any(x > 0 for x in sg) and any(x < 0 for x in sg):
        return "indefinite"
    if any(x < 0 for x in sg):
        return "negative"
    return "positive" if any(x > 0 for x in sg) else "zero"


# ---------------------------------------------------------------------------
# Stage: dense alpha x extended spin scan
# ---------------------------------------------------------------------------
CURVE_ALPHAS = (20.5, 40.5, 100.5)


def stage_scan(quick: bool) -> dict:
    alphas = dense_alphas()
    if quick:
        alphas = [1e-08, 1.5, 5.5, 40.5]
    out = {"n_alphas": len(alphas), "alphas_dense_not_w45": sum(1 for a in alphas if not is_w45_alpha(a))}
    per = {}
    raw_w45 = {}
    for mech, cfg in A.MECH.items():
        per[mech] = {}
        raw_w45[mech] = {v: {} for v in VARIANTS}
        acc = {v: {"counts": {q: {t: 0 for t in ("w45", "ext_spin", "ext_other", "dense")} for q in ("lin", "nl")},
                   "unresolved_w45": [], "violations": [], "onset": [],
                   "uv_only": {"masked": [], "violations": [], "unresolved_w45": 0, "min_w45": {},
                               "exact_counts": {}, "w45_exact_counts": {}, "float_resolved_negative": [],
                               "exact_positive_float_negative": 0},
                   "curves": {}, "w45_doubling": {}}
               for v in VARIANTS}
        for alpha in alphas:
            outs = W.evaluate_alpha_variants(alpha, cfg, M2, VARIANTS)
            for v in VARIANTS:
                o = outs[v]
                ac = acc[v]
                onset_row = {}
                for blk, rows in o["blocks"].items():
                    neg_tj = []
                    for tj, r in rows.items():
                        tg = tag(alpha, blk, tj)
                        for q in ("lin", "nl"):
                            c = W.classify(r[q], r["err_" + q])
                            if c == "resolved_negative":
                                ac["counts"][q][tg] += 1
                                if q == "nl":
                                    neg_tj.append(tj)
                                ac["violations"].append({"alpha": alpha, "block": blk, "twoJ": tj, "quantity": q,
                                                         "value": fnum(r[q]), "err": fnum(r["err_" + q]), "tag": tg})
                            elif c == "unresolved" and tg == "w45":
                                ac["unresolved_w45"].append({"alpha": alpha, "block": blk, "twoJ": tj, "quantity": q,
                                                             "value": fnum(r[q]), "err": fnum(r["err_" + q])})
                        if is_w45_alpha(alpha) and tj in W45_2J[blk]:
                            raw_w45[mech][v].setdefault(blk, {}).setdefault(alpha, {})[tj] = (
                                r["lin"], r["err_lin"], r["nl"], r["err_nl"])
                    if neg_tj:
                        onset_row[blk] = min(neg_tj)
                if onset_row:
                    ac["onset"].append({"alpha": alpha, "onset_twoJ": onset_row})
                # UV-only linear checks (W45 lines 1343-1347), classified exactly: Im f_uv is a positive
                # combination of the level polynomials R_n (n with a < alpha / n < b), so each projection is
                # decided in rational arithmetic (stronger than the frozen 40-digit re-evaluation step)
                uo = ac["uv_only"]
                for key, w45set, label in (("hh", {2 * j for j in EVEN}, "uv_only_hh_J0_30"),
                                           ("hpsi_32", set(P1W["twoJ_hpsi_beta3"]), "uv_only_hpsi_J3_2_59_2")):
                    for tj, r in o["uv_only"][key].items():
                        val, err = r["val"], r["err"]
                        inside = is_w45_alpha(alpha) and tj in w45set
                        ex = uv_exact_class(alpha, cfg["kind"], key, tj)
                        uo["exact_counts"][ex] = uo["exact_counts"].get(ex, 0) + 1
                        if inside:
                            uo["w45_exact_counts"][ex] = uo["w45_exact_counts"].get(ex, 0) + 1
                            cur = uo["min_w45"].get(label)
                            if cur is None or val < cur["value"]:
                                uo["min_w45"][label] = {"value": fnum(val), "err": fnum(err), "alpha": alpha,
                                                        "twoJ": tj, "exact_class": ex}
                        fl = W.classify(val, err)
                        rec = {"alpha": alpha, "key": key, "twoJ": tj, "value": fnum(val), "err": fnum(err),
                               "w45_domain": inside, "exact_class": ex, "float_class": fl}
                        if fl == "resolved_negative":
                            uo["float_resolved_negative"].append(rec)
                        if ex == "positive" and fl == "resolved_negative":
                            uo["exact_positive_float_negative"] += 1
                        # a violation needs an exact negative, or a float resolved negative where the level
                        # signs are mixed ('indefinite', none expected)
                        if ex == "negative" or (ex == "indefinite" and fl == "resolved_negative"):
                            uo["violations"].append(rec)
                            if inside and val >= THR["uv_linear_min_pw_ge"]:
                                uo["masked"].append(rec)
                        if inside and ex == "indefinite" and fl == "unresolved":
                            uo["unresolved_w45"] += 1
                if any(alpha == c for c in CURVE_ALPHAS):
                    hh = o["blocks"]["hh_pp"]
                    cp = o["blocks"]["coupled"]
                    ac["curves"][str(alpha)] = {
                        "hh_pp": {"twoJ": sorted(hh), "nl": [fnum(hh[t]["nl"]) for t in sorted(hh)],
                                  "lin": [fnum(hh[t]["lin"]) for t in sorted(hh)],
                                  "absT2": [fnum(abs(complex(np.ravel(hh[t]["T_lin"] + hh[t]["T_box"])[0])) ** 2)
                                            for t in sorted(hh)]},
                        "coupled": {"twoJ": sorted(cp), "nl": [fnum(cp[t]["nl"]) for t in sorted(cp)]},
                    }
                if alpha == 5.5:  # W45 quadrature-doubling definition (p1:1466-1481) on the audit grids
                    hh = o["blocks"]["hh_pp"]
                    hp = o["blocks"]["hpsi_32"]

                    def rel(rows, tjs):
                        f = np.array([complex(np.ravel(rows[t]["T_lin"] + rows[t]["T_box"])[0]) for t in tjs])
                        c = np.array([complex(np.ravel(rows[t]["T_lin_coarse"] + rows[t]["T_box_coarse"])[0])
                                      for t in tjs])
                        return float(np.max(np.abs(c - f)) / np.max(np.abs(f)))

                    ac["w45_doubling"] = {"hh_pp_max_rel_diff": rel(hh, sorted({2 * j for j in EVEN})),
                                          "hpsi_beta3_max_rel_diff": rel(hp, sorted(P1W["twoJ_hpsi_beta3"]))}
        for v in VARIANTS:
            ac = acc[v]
            viol = ac.pop("violations")
            ac["n_violations"] = len(viol)
            ac["violations_w45_domain"] = [x for x in viol if x["tag"] == "w45"]
            ac["lin_violations"] = [x for x in viol if x["quantity"] == "lin"]
            ac["violations_ext_spin_sample"] = sorted((x for x in viol if x["tag"] == "ext_spin"),
                                                      key=lambda x: x["value"])[:12]
            ac["violations_dense_sample"] = sorted((x for x in viol if x["tag"] == "dense"),
                                                   key=lambda x: x["value"])[:12]
            dense_w45spin = [x for x in viol if x["tag"] == "dense" and x["twoJ"] in W45_2J[x["block"]]]
            ac["violations_dense_on_w45_spins"] = {"count": len(dense_w45spin),
                                                   "sample": sorted(dense_w45spin, key=lambda x: x["value"])[:12]}
            lowest = {}
            for x in viol:
                if x["quantity"] != "nl":
                    continue
                cur = lowest.get(x["block"])
                if cur is None or x["twoJ"] < cur["twoJ"]:
                    lowest[x["block"]] = {"twoJ": x["twoJ"], "alpha": x["alpha"], "value": x["value"]}
            ac["lowest_violating_twoJ_by_block"] = lowest
            alist = sorted({x["alpha"] for x in viol if x["quantity"] == "nl"})
            ac["violating_alpha_range"] = [alist[0], alist[-1]] if alist else []
            per[mech][v] = ac
    out["per_mech"] = per
    return out, raw_w45


# ---------------------------------------------------------------------------
# Stage: W45 per-mechanism criteria with the W45 implemented definitions
# ---------------------------------------------------------------------------
def w45_minima(raw: dict) -> dict:
    """W45-key minima of lin / nl over the W45 alphas and W45 spin lists, with resolution."""
    out = {}
    for key, (blk, tjs) in W45_KEYS.items():
        best = {"lin": None, "nl": None}
        for alpha, rows in raw.get(blk, {}).items():
            for tj, (lin, elin, nl, enl) in rows.items():
                if tj not in tjs:
                    continue
                for q, val, err in (("lin", lin, elin), ("nl", nl, enl)):
                    if best[q] is None or val < best[q]["value"]:
                        best[q] = {"value": val, "err": err, "alpha": alpha, "twoJ": tj}
        for q in ("lin", "nl"):
            b = best[q]
            b["class"] = W.classify(b["value"], b["err"])
            b["value"] = fnum(b["value"])
            b["err"] = fnum(b["err"])
        out[key] = best
    return out


def single_amp(alpha: float, theta: float, cfg: dict, variant: str, *, ir_shift: bool, n_node: int = 32):
    return amps_variants(alpha, theta, cfg, (variant,), ir_shift=ir_shift, n_node=n_node)[variant]


def amps_variants(alpha: float, theta: float, cfg: dict, variants, *, ir_shift: bool, n_node: int = 32):
    th = np.array([theta])
    omt = np.array([1.0 - theta])
    uvd = A.smeared_uv(alpha, th, omt, cfg["kind"], cfg["beta0"], n_node=n_node)
    out = {}
    for v in variants:
        amps = W.channel_amplitudes(alpha, th, omt, M2, cfg, v, ir_shift=ir_shift, n_node=n_node, uvd=uvd)
        out[v] = {k: complex(x[0][0] + x[1][0]) for k, x in amps.items() if not k.startswith("_")}
    return out


def regge_w45_def(cfg: dict, variant: str) -> dict:
    """W45 measure_regge_exponents (p1:1107-1142): t = -0.5 M^2, s = 15 and 35 M^2, unshifted pole."""
    t_fix = -0.5
    a1 = single_amp(15.0, -t_fix / 15.0, cfg, variant, ir_shift=False)
    a2 = single_amp(35.0, -t_fix / 35.0, cfg, variant, ir_shift=False)
    chans = ["hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"]
    if cfg["g3"] != 0.0:
        chans.append("hh_pp_to_pm")
    if cfg["c_R2F2"] != 0.0:
        chans.append("hh_to_gg_pp")
    ex = {c: math.log(abs(a2[c]) / abs(a1[c])) / math.log(35.0 / 15.0) for c in chans}
    return {"channel_exponents": {k: fnum(v) for k, v in ex.items()}, "max_exponent": fnum(max(ex.values())),
            "all_strictly_lt_2": bool(max(ex.values()) < THR["regge_exponent_strictly_lt"])}


def crossing_w45_def(cfg: dict, kind: str) -> dict:
    """W45 verify_crossing_and_einstein crossing part (p1:1149-1201), recomputed."""
    zp = np.array([-0.7, -0.3, 0.25, 0.65])
    s_al = 3.5
    tu = 0.0
    tu_rel = 0.0
    pos = [single_amp(s_al, (1 - z) / 2, cfg, "lane", ir_shift=False) for z in zp]
    neg = [single_amp(s_al, (1 + z) / 2, cfg, "lane", ir_shift=False) for z in zp]
    for ch in ("hh_pp", "gg_pp", "gg_flip", "psipsi_pp", "hh_to_gg_pp", "hh_pp_to_pm"):
        ap = np.array([p[ch] for p in pos])
        an = np.array([n[ch] for n in neg])
        denom = max(float(np.max(np.abs(ap))), 1.0)
        tu = max(tu, float(np.max(np.abs(ap - an))) / denom)
        if float(np.max(np.abs(ap))) > 0:
            tu_rel = max(tu_rel, float(np.max(np.abs(ap - an)) / np.max(np.abs(ap))))
    # S3 crossing of f_uv and s <-> u heterotic crossing at sub-threshold real points, 30 digits
    with mp.workdps(30):
        c_b = 4 * mp.mpf(cfg["beta0"]) ** 2
        a_s, b_s = M.support(kind)

        def stripped(s0, t0, u0):
            s0, t0, u0 = mp.mpf(s0), mp.mpf(t0), mp.mpf(u0)

            def g(up, which):
                st, tt, ut = s0 / up, t0 / up, u0 / up
                Vv = M.V(st, tt, ut)
                wv = M.weight(up, kind)
                if which == 0:
                    return wv * (Vv - 1) / (s0 * t0 * u0)
                if which == 1:
                    return wv * (-c_b * (tt * ut) / (1 + st)) * Vv / (s0 * t0 * u0)
                return wv * (-c_b * (tt * st) / (1 + ut)) * Vv / (s0 * t0 * u0)

            return [mp.quad(lambda up: g(up, i), [a_s, 1, b_s]) for i in range(3)]

        e1 = stripped("0.31", "-0.19", "-0.12")
        e2 = stripped("-0.19", "0.31", "-0.12")
        e3 = stripped("-0.12", "-0.19", "0.31")
        s3 = max(abs(e1[0] - e2[0]) / abs(e1[0]), abs(e1[0] - e3[0]) / abs(e1[0]))
        het = abs(e1[1] - e3[2]) / max(abs(e1[1]), 1)
    mx = max(tu, float(s3), float(het))
    return {"max_tu_crossing_residual": fnum(tu), "max_tu_crossing_relative": fnum(tu_rel),
            "max_s3_crossing_residual": float(mp.nstr(s3, 6)),
            "max_het_su_crossing_residual": float(mp.nstr(het, 6)), "max_crossing_residual": fnum(mx),
            "crossing_exact": bool(mx < THR["crossing_residual_max"]),
            "note": "the t <-> u and heterotic residuals are normalised by max(|a|, 1) as in W45 (p1:1167, 1200); "
                    "amplitudes are O(1e-12) in M_P = 1 units, so these two terms are absolute"}


def einstein_w45_def(cfg: dict, variant: str) -> dict:
    """W45 unit Einstein residue (p1:1203-1231) at s = 1e-4 M^2, t = -1e-12 M^2, unshifted pole."""
    s_al = 1e-4
    th = 1e-12 / 1e-4
    a = single_amp(s_al, th, cfg, variant, ir_shift=False)
    s = s_al * M2
    t = -th * s
    u = -s - t
    stu = s * t * u
    exp_lane = {
        "hh_pp": s ** 4 / stu, "gg_pp": s ** 4 / stu, "psipsi_pp": s ** 4 / stu,
        "hg_pp": (-(s ** 3) * u) / stu, "hpsi_32": (s ** 2.5) * ((-u) ** 1.5) / stu,
        "gpsi_12": (s ** 1.5) * ((-u) ** 2.5) / stu,
    }
    exp_rep = dict(exp_lane, gpsi_12=(s ** 2.5) * ((-u) ** 1.5) / stu)
    ref = exp_rep if variant == "repaired" else exp_lane
    ratios = {ch: a[ch].real / ref[ch] for ch in ref}
    err = max(abs(r - 1.0) for r in ratios.values())
    out = {"ratios": {k: float(f"{v:.15e}") for k, v in ratios.items()}, "max_rel_err": fnum(err),
           "einstein_residue_unit": bool(err < THR["einstein_residue_rel_max"])}
    if variant == "repaired":
        r_unrep = a["gpsi_12"].real / exp_lane["gpsi_12"]
        out["gpsi_12_ratio_against_unrepaired_reference"] = float(f"{r_unrep:.15e}")
        out["gpsi_12_unrepaired_reference_rel_err"] = fnum(abs(r_unrep - 1.0))
        out["note"] = ("the repaired gamma-psi structure replaces the W45 reference pole of the same channel; "
                       "both structures have the same t -> 0 residue s^4, and their ratio at the W45 test point is "
                       "s / |u| = 1 / (1 - 1e-8)")
    return out


def optical_floors_exact() -> dict:
    """W45 compute_optical_floors (p1:891-938) in exact arithmetic: d_J = 4 H_J."""
    d = {J: 4 * sum((Fraction(1, k) for k in range(1, J + 1)), Fraction(0)) for J in EVEN}
    spins20 = [J for J in EVEN if J <= 20]
    mean20 = sum((d[J] for J in spins20), Fraction(0)) / len(spins20)
    mean30 = sum(d.values(), Fraction(0)) / len(EVEN)
    fl = {
        "w43_two_spin_floor": d[4] * d[4] / 4,
        "J0_20_minimax_floor": d[20] ** 2 / 4,
        "J0_20_sum_floor": sum(((d[J] - mean20) ** 2 for J in spins20), Fraction(0)),
        "J0_30_minimax_floor": d[30] ** 2 / 4,
        "J0_30_sum_floor": sum(((d[J] - mean30) ** 2 for J in EVEN), Fraction(0)),
    }
    # the SDP min sum b_J s.t. b_J >= (a0 - d_J)^2 is attained at a0 = mean (exact), equal to the sum floor
    sdp_opt = min(sum(((m - d[J]) ** 2 for J in EVEN), Fraction(0)) for m in (mean30,))
    return {"floors_exact": {k: str(v) for k, v in fl.items()}, "floors_float": {k: float(v) for k, v in fl.items()},
            "sdp_optimum_equals_sum_floor": sdp_opt == fl["J0_30_sum_floor"]}


def stage_w45def(raw_w45: dict, scan_out: dict) -> dict:
    floors = optical_floors_exact()
    ff = floors["floors_float"]
    a3g = load_json(A3G_HANDOFF)["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]
    b_tilde_max = int(a3g["b_tilde_max_binding"])
    res = {"optical_floors": floors, "a3g_b_tilde_max_binding": b_tilde_max, "per_mech": {}}
    for mech, cfg in A.MECH.items():
        kind = cfg["kind"]
        res["per_mech"][mech] = {}
        cross = crossing_w45_def(cfg, kind)
        # pole-free continuum: the smearing weight is a polynomial (no isolated complex poles) for mech_b only
        import sympy as sy
        u = sy.Symbol("u")
        if kind == "b":
            wexpr = 30 * (u - 1) ** 2 * (2 - u) ** 2
        else:
            wexpr = sy.Rational(7, 10) * (u - sy.Rational(17, 20)) ** 2 * (sy.Rational(5, 2) - u) ** 2 / (
                (u - 1) ** 2 + sy.Rational(1, 25))
        den = sy.fraction(sy.together(wexpr))[1]
        pole_free = bool(sy.degree(den, u) == 0)
        for v in VARIANTS:
            mins = w45_minima(raw_w45[mech][v])
            uv = scan_out["per_mech"][mech][v]["uv_only"]
            dbl = scan_out["per_mech"][mech][v]["w45_doubling"]
            lin_ok = all(mins[k]["lin"]["class"] != "resolved_negative" for k in mins)
            uv_ok = all(not (r["w45_domain"] and (r["exact_class"] == "negative" or
                                                  r["value"] < THR["uv_linear_min_pw_ge"] - 10 * r["err"]))
                        for r in uv["violations"])
            nl_ok = all(mins[k]["nl"]["class"] != "resolved_negative" for k in mins)
            dbl_ok = dbl["hh_pp_max_rel_diff"] < 1e-7 and dbl["hpsi_beta3_max_rel_diff"] < 1e-7
            regge = regge_w45_def(cfg, v)
            ein = einstein_w45_def(cfg, v)
            # optical ratio b_J at alpha = 1.5 (p1:1402-1408), audit partial waves
            o15 = W.evaluate_alpha_variants(1.5, cfg, M2, (v,))[v]["blocks"]["hh_pp"]
            scale = (1.5 * M2) / (32.0 * math.pi)
            bj = {J: complex(np.ravel(o15[2 * J]["T_lin"] + o15[2 * J]["T_box"])[0]).imag / scale ** 2 for J in EVEN}
            mx20 = max(bj[J] for J in EVEN if J <= 20)
            sm20 = sum(bj[J] for J in EVEN if J <= 20)
            mx30 = max(bj.values())
            sm30 = sum(bj.values())
            beats = bool(mx20 > ff["w43_two_spin_floor"] and mx20 > ff["J0_20_minimax_floor"]
                         and sm20 > ff["J0_20_sum_floor"] and mx30 > ff["J0_30_minimax_floor"]
                         and sm30 > ff["J0_30_sum_floor"])
            umin = A.SUPPORT[kind][0]
            spec_b = 60.0 / math.sqrt(umin)
            a3g_ok = bool(float(regge["channel_exponents"]["hpsi_32"]) < 2.0
                          and float(regge["channel_exponents"]["hpsi_52"]) < 2.0
                          and mins["hpsi_beta3_J3_2_59_2"]["lin"]["class"] != "resolved_negative"
                          and mins["hpsi_beta5_J5_2_59_2"]["lin"]["class"] != "resolved_negative"
                          and mins["hpsi_beta3_J3_2_59_2"]["nl"]["class"] != "resolved_negative"
                          and mins["hpsi_beta5_J5_2_59_2"]["nl"]["class"] != "resolved_negative"
                          and spec_b < b_tilde_max)
            crit = {
                "pole_free_continuum": pole_free,
                "crossing_exact": cross["crossing_exact"],
                "einstein_residue_unit": ein["einstein_residue_unit"],
                "linear_positivity_J30_and_59_2": bool(lin_ok and uv_ok),
                "nonlinear_unitarity_J30_and_59_2": bool(nl_ok and dbl_ok),
                "regge_softened_all_channels_lt_2": regge["all_strictly_lt_2"],
                "beats_optical_floors": beats,
                "a3g_hpsi_corridor_consistent": a3g_ok,
            }
            res["per_mech"][mech][v] = {
                "criteria": crit, "w45_key_minima": mins, "uv_only_min_w45": uv["min_w45"],
                "doubling_alpha_5_5": dbl, "regge": regge, "einstein": ein, "crossing": cross,
                "optical": {"max_b_J0_20": fnum(mx20), "sum_b_J0_20": fnum(sm20), "max_b_J0_30": fnum(mx30),
                            "sum_b_J0_30": fnum(sm30)},
                "a3g": {"evaluated_spectrum_max_b_tilde": fnum(spec_b), "b_tilde_max_binding": b_tilde_max},
            }
    return res


# ---------------------------------------------------------------------------
# Stage: near-IR points and the s = mu^2 residue sign
# ---------------------------------------------------------------------------
RES_CHANNELS = {
    # channel: (block, d-function 2m, normalisation, prefactor exponents (s, |t|, |u|))
    "hh_pp": ("hh_pp", 0, A.N_ID), "gg_pp": ("gg_parity", 0, A.N_ID), "psipsi_pp": ("psipsi_pp", 0, A.N_ID),
    "hh_pm": ("coupled", 8, A.N_DIST), "gg_pm": ("coupled", 4, A.N_DIST), "psipsi_pm": ("coupled", 2, A.N_DIST),
    "hg_pp": ("hg_pp", 2, A.N_DIST), "hg_pm": ("hg_pm", 6, A.N_DIST),
    "hpsi_32": ("hpsi_32", 3, A.N_DIST), "hpsi_52": ("hpsi_52", 5, A.N_DIST),
    "gpsi_12": ("gpsi_12", 1, A.N_DIST), "gpsi_32": ("gpsi_32", 3, A.N_DIST),
}


def residue_table() -> dict:
    """Partial-wave residues at s = mu^2 of the IR-shifted pole, in units mu^4 (sign is what matters).

    Res_s T_c(theta) = mu^4 theta^b (1 - theta)^c / ((1 + theta)(2 - theta)) for prefactor s^a |t|^b |u|^c,
    a + b + c = 4; projected with d^J_{mm}(z) = (1 - theta)^m P^{(0, 2m)}_{J - m}(z)."""
    out = {}
    with mp.workdps(30):
        for v in VARIANTS:
            pre = W.PREF[v]
            out[v] = {}
            for ch, (blk, two_m, norm) in RES_CHANNELS.items():
                _, b, c = pre[ch]
                rows = {}
                for two_j in range(two_m, two_m + 9, 2):
                    n = (two_j - two_m) // 2

                    def integrand(th):
                        z = 1 - 2 * th
                        d = (1 - th) ** (mp.mpf(two_m) / 2) * M.jacobi_0b_table(n, two_m, z)[n]
                        return d * th ** b * (1 - th) ** c / ((1 + th) * (2 - th))

                    val = norm * mp.quad(integrand, [0, 1])
                    rows[str(two_j)] = float(mp.nstr(val, 15))
                out[v][ch] = rows
    ghost = any(x > 0 for v in out.values() for ch in v.values() for x in ch.values())
    return {"units": "mu^4 (M_P = 1)", "convention": "S = 1 + 2iT; a healthy s-channel pole has a negative residue",
            "residues_by_channel_twoJ": out, "ghost_sign_present": ghost,
            "hh_pp_J0_closed_form": "N_ID * (2/3) * ln 2 * mu^4 > 0"}


def stage_nearir() -> dict:
    s_list = [float(x) for x in PROBE["near_ir_s_over_mu2"]]
    rows = []
    viol_below = 0
    viol_above = 0
    by_x: dict = {}
    for mech, cfg in A.MECH.items():
        for x in s_list:
            alpha = x * A.M_IR_OVER_M ** 2
            outs = W.evaluate_alpha_variants(alpha, cfg, M2, VARIANTS, near_ir=True)
            for v in VARIANTS:
                for blk, rr in outs[v]["blocks"].items():
                    for tj, r in rr.items():
                        if tj > 9:
                            continue
                        c_nl = W.classify(r["nl"], r["err_nl"])
                        c_lin = W.classify(r["lin"], r["err_lin"])
                        T = np.ravel(r["T_lin"] + r["T_box"])
                        rec = {"mech": mech, "variant": v, "s_over_mu2": x, "block": blk, "twoJ": tj,
                               "lin": fnum(r["lin"]), "err_lin": fnum(r["err_lin"]), "nl": fnum(r["nl"]),
                               "err_nl": fnum(r["err_nl"]), "class_lin": c_lin, "class_nl": c_nl,
                               "max_abs_T": fnum(float(np.max(np.abs(T))))}
                        rows.append(rec)
                        if "resolved_negative" in (c_nl, c_lin):
                            by_x[str(x)] = by_x.get(str(x), 0) + 1
                            if x < 4.0:
                                viol_below += 1
                            else:
                                viol_above += 1
    hh0 = [r for r in rows if r["block"] == "hh_pp" and r["twoJ"] == 0 and r["variant"] == "lane"]
    above = [r for r in rows if r["s_over_mu2"] >= 4.0 and "resolved_negative" in (r["class_nl"], r["class_lin"])]
    return {"points": PROBE["near_ir_s_over_mu2"], "rows_hh_pp_J0": hh0,
            "violations_below_4mu2": viol_below, "violations_at_or_above_4mu2": viol_above,
            "violations_by_s_over_mu2": by_x,
            "violating_rows_at_or_above_4mu2_sample": above[:24],
            "lowest_alpha_w45_over_mu2": min(W45_ALPHAS) / A.M_IR_OVER_M ** 2,
            "violating_rows_sample": [r for r in rows if "resolved_negative" in (r["class_nl"], r["class_lin"])][:40],
            "n_rows": len(rows), "residues_at_s_eq_mu2": residue_table()}


# ---------------------------------------------------------------------------
# Stage: child replay of the audited evaluator at the violation points
# ---------------------------------------------------------------------------
def run_child(ops: list) -> list:
    with tempfile.TemporaryDirectory() as td:
        req = Path(td) / "req.json"
        resp = Path(td) / "resp.json"
        req.write_text(json.dumps(ops, allow_nan=False), encoding="utf-8")
        res = subprocess.run([sys.executable, "-I", "-B", str(CHILD), str(W45_LANE), str(req), str(resp)],
                             capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError("child replay failed: " + res.stderr[-400:])
        return load_json(resp)


def w45_blocks_on_grid(mech: str, alpha: float, level: int, *, near_ir: bool = False) -> dict:
    th, omt, wz = W.make_grid(alpha, level, near_ir=near_ir)
    z = 1.0 - 2.0 * th
    op = {"op": "amps", "mech": mech, "s": alpha * M2, "z": z.tolist(), "omz": (2.0 * th).tolist(),
          "opz": (2.0 * omt).tolist(), "m2": M2, "mu2": MU2, "ir_shift": True}
    vals = run_child([op])[0]["values"]
    amps = {}
    for k, arr in vals.items():
        a = np.array([complex(x[0], x[1]) for x in arr])
        amps[k] = (a, np.zeros_like(a))
    amps["_im_f_uv"] = (np.zeros(th.shape, dtype=complex), np.zeros(th.shape, dtype=complex))
    tabs = W.d_tables(th, omt)
    return W.block_matrices(amps, wz, tabs, "lin")


def stage_child(scan_out: dict) -> dict:
    out = {}
    for mech in A.MECH:
        out[mech] = {}
        for alpha in (40.5, 100.5):
            blocks = w45_blocks_on_grid(mech, alpha, 1)
            mine = W.evaluate_alpha_variants(alpha, A.MECH[mech], M2, ("lane",))["lane"]["blocks"]
            rows = []
            for blk in ("hh_pp", "coupled", "hg_pp"):
                for tj in sorted(blocks[blk]):
                    if tj < 72:
                        continue
                    e_lin, e_nl, _, _ = W.eig_checks(blocks[blk][tj])
                    rows.append({"block": blk, "twoJ": tj, "w45_nl": fnum(e_nl), "w45_lin": fnum(e_lin),
                                 "audit_nl": fnum(mine[blk][tj]["nl"]), "audit_err_nl": fnum(mine[blk][tj]["err_nl"])})
            neg = [r for r in rows if r["w45_nl"] < 0]
            out[mech][str(alpha)] = {"rows": rows, "w45_negative_count": len(neg),
                                     "w45_lowest_negative_twoJ": min((r["twoJ"] for r in neg), default=None),
                                     "max_abs_diff_nl": fnum(max(abs(r["w45_nl"] - r["audit_nl"]) for r in rows))}
        # near-IR: W45 evaluator below 4 mu^2 and next to the regulator pole
        nir = {}
        for x in (0.5, 1.01, 3.0, 5.0):
            alpha = x * A.M_IR_OVER_M ** 2
            blocks = w45_blocks_on_grid(mech, alpha, 1, near_ir=True)
            T = complex(np.ravel(blocks["hh_pp"][0])[0])
            nir[str(x)] = {"Im_T_J0": fnum(T.imag), "abs_T_J0_sq": fnum(abs(T) ** 2),
                           "nl_J0": fnum(T.imag - abs(T) ** 2)}
        out[mech]["near_ir_hh_pp_J0"] = nir
        # dense-alpha linear-positivity violations: W45 evaluator at the same points, and a window scan
        dl = [x for x in scan_out["per_mech"][mech]["lane"]["lin_violations"] if x["tag"] == "dense"]
        win = []
        if dl:
            pts = sorted({x["alpha"] for x in dl} | {1.01, 1.02, 1.03, 1.05, 1.07, 1.09, 1.11, 1.13})
            for alpha in pts:
                blocks = w45_blocks_on_grid(mech, alpha, 1)
                mine = W.evaluate_alpha_variants(alpha, A.MECH[mech], M2, ("lane",))["lane"]["blocks"]
                e_lin, e_nl, _, _ = W.eig_checks(blocks["gg_parity"][4])
                r = mine["gg_parity"][4]
                win.append({"alpha": alpha, "block": "gg_parity", "twoJ": 4, "w45_lin": fnum(e_lin),
                            "w45_nl": fnum(e_nl), "audit_lin": fnum(r["lin"]), "audit_err_lin": fnum(r["err_lin"]),
                            "audit_nl": fnum(r["nl"]), "audit_err_nl": fnum(r["err_nl"]),
                            "audit_class_lin": W.classify(r["lin"], r["err_lin"])})
        out[mech]["dense_linear_violation_window"] = {"scan_points": dl, "rows": win}
    return out


# ---------------------------------------------------------------------------
# Stage: first-sheet circle integrals and Schwarz reflection
# ---------------------------------------------------------------------------
def stage_sheet(quick: bool) -> dict:
    centres = [(0.5, 0.3), (1.5, 0.1), (3.0, 0.5), (10.0, 1.0)]
    r = mp.mpf("0.05")
    N = 8 if quick else 48
    tau = mp.mpf("-0.3")
    eps = mp.mpf(A.M_IR_OVER_M) ** 2
    out = {"t_over_M2": -0.3, "radius": 0.05, "nodes": N, "dps": 30, "rows": []}
    fail = False
    with mp.workdps(30):
        m2 = mp.mpf(M2)
        for mech, cfg in A.MECH.items():
            kind = cfg["kind"]

            def g(sv):
                return M.f_grav_hat_c(sv, tau, kind, cfg["c_box"], m2, eps, shifted=True)

            for (cr, ci) in centres:
                c = mp.mpc(cr, ci)
                vals = []
                integral = mp.mpc(0)
                for k in range(N):
                    e = mp.expj(2 * mp.pi * k / N)
                    fv = g(c + r * e)
                    vals.append(abs(fv))
                    integral += fv * 1j * r * e
                integral *= 2 * mp.pi / N
                d = mp.mpf(ci)
                rho = mp.mpf("0.9") * d
                mbig = max(abs(g(c + rho * mp.expj(2 * mp.pi * (k + mp.mpf(1) / 2) / N))) for k in range(N))
                q = r / rho
                bound = 10 * 2 * mp.pi * mbig * rho * q ** N / (1 - q ** N)
                tol = bound + mp.mpf(10) ** -25 * 2 * mp.pi * r * max(vals)
                gc = g(c)
                gcc = g(mp.conj(c))
                refl = abs(gcc - mp.conj(gc)) / abs(gc)
                ok = bool(abs(integral) <= tol and refl < mp.mpf(10) ** -25)
                fail = fail or not ok
                out["rows"].append({"mech": mech, "centre": [cr, ci],
                                    "abs_integral": float(mp.nstr(abs(integral), 6)),
                                    "rel_integral": float(mp.nstr(abs(integral) / (2 * mp.pi * r * max(vals)), 6)),
                                    "tolerance": float(mp.nstr(tol, 6)),
                                    "schwarz_rel_err": float(mp.nstr(refl, 6)), "pass": ok})
    out["all_pass"] = not fail
    out["tolerance_rule"] = ("a priori trapezoid aliasing bound 10 * 2 pi M(rho) rho q^N / (1 - q^N), q = r / rho, "
                             "rho = 0.9 Im(centre), M(rho) the largest |f| on N points of the radius-rho circle, plus "
                             "1e-25 * 2 pi r max|f| (30-digit arithmetic); Schwarz tolerance 1e-25 relative")
    return out


# ---------------------------------------------------------------------------
# Stage: Regge exponents on the extended grid
# ---------------------------------------------------------------------------
REGGE_CHANNELS = ["hh_pp", "hh_pm", "gg_pp", "gg_pm", "gg_flip", "psipsi_pp", "psipsi_pm", "hg_pp", "hg_pm",
                  "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32", "hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm",
                  "hh_to_gg_pp", "hh_pp_to_pm"]


def stage_regge() -> dict:
    s_list = [50.0, 100.0, 200.0, 400.0]
    t_list = [-0.1, -0.5, -1.0, -2.0]
    out = {"s_over_M2": s_list, "t_over_M2": t_list, "rows": [], "max_unshifted": None, "max_shifted": None}
    best = {"unshifted": (-1e9, None), "shifted": (-1e9, None)}
    for mech, cfg in A.MECH.items():
        for shifted in (False, True):
            for t in t_list:
                both = [amps_variants(s, -t / s, cfg, VARIANTS, ir_shift=shifted) for s in s_list]
                amps = {v: [b[v] for b in both] for v in VARIANTS}
                for v in VARIANTS:
                    for ch in REGGE_CHANNELS:
                        mags = [abs(a[ch]) for a in amps[v]]
                        if min(mags) == 0.0:
                            continue
                        ex = [math.log(mags[i + 1] / mags[i]) / math.log(s_list[i + 1] / s_list[i])
                              for i in range(len(s_list) - 1)]
                        key = "shifted" if shifted else "unshifted"
                        mx = max(ex)
                        if mx > best[key][0]:
                            best[key] = (mx, {"mech": mech, "variant": v, "channel": ch, "t_over_M2": t,
                                              "exponents": [fnum(e) for e in ex]})
                        out["rows"].append({"mech": mech, "variant": v, "shifted": shifted, "t_over_M2": t,
                                            "channel": ch, "local_exponents": [fnum(e) for e in ex]})
    out["max_unshifted"] = {"value": fnum(best["unshifted"][0]), "where": best["unshifted"][1]}
    out["max_shifted"] = {"value": fnum(best["shifted"][0]), "where": best["shifted"][1]}
    out["unshifted_all_lt_2"] = bool(best["unshifted"][0] < 2.0)
    # 30-digit cross-check of the float smeared UV integral at a Regge point
    with mp.workdps(30):
        al, th = 50.0, 0.5 / 50.0
        ref, _ = M.smeared(al, th, "b")
        flo = A.smeared_uv(al, np.array([th]), np.array([1 - th]), "b", 0.0, n_node=32)["f_uv"][0]
        out["mp_crosscheck_f_uv_alpha50_theta0p01"] = {
            "rel_diff": float(mp.nstr(abs(mp.mpc(flo.real, flo.imag) - ref["uv"]) / abs(ref["uv"]), 6))}
    return out


# ---------------------------------------------------------------------------
# Stage: W45 tu_factor audit recomputed (p1:841-885)
# ---------------------------------------------------------------------------
def stage_tu() -> dict:
    gx, gw = np.polynomial.legendre.leggauss(128)
    zp = 0.5 * (gx + 1.0)
    wp = 0.5 * gw
    z = np.concatenate((-zp[::-1], zp))
    w = np.concatenate((wp[::-1], wp))
    spins = EVEN + DIAG
    P = np.array([sps.eval_legendre(J, z) for J in spins])
    th = (1.0 - z) / 2.0
    omt = (1.0 + z) / 2.0
    clean = {J: float("inf") for J in spins}
    legacy = {J: float("inf") for J in spins}
    for alpha in (1.15, 1.50, 2.50, 5.50, 10.50, 30.50):
        s = alpha * M2
        t = -s * th
        u = -s * omt
        tuf = (t * u) / ((t - MU2) * (u - MU2))
        sf = s / (s - MU2)
        f = A.smeared_uv(alpha, th, omt, "b", 0.0, n_node=32)["f_uv"]
        imc = f.imag / M2 ** 3
        iml = imc * sf * tuf
        pc = A.N_ID * 0.5 * s ** 4 * (P @ (w * imc))
        pl = A.N_ID * 0.5 * s ** 4 * (P @ (w * iml))
        for i, J in enumerate(spins):
            clean[J] = min(clean[J], float(pc[i]))
            legacy[J] = min(legacy[J], float(pl[i]))
    neg = [J for J in spins if legacy[J] < -1e-22]
    cmin = min(clean.values())
    lmin = min(legacy.values())
    return {"legacy_negative_spin_count": len(neg), "legacy_min": fnum(lmin), "clean_min": fnum(cmin),
            "clean_min_by_J": {str(J): fnum(v) for J, v in clean.items()},
            "tu_factor_eliminated_clean_ir_certified": bool(len(neg) >= 10 and lmin < -1e-18 and cmin >= -1e-17)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=str(RESULTS / "p1_rebuild.json"))
    args = ap.parse_args()
    scan_out, raw = stage_scan(args.quick)
    doc = {"schema_version": "w46_p1_rebuild_v1", "audited_final_commit": GATE["audited"]["final_commit"],
           "m2_over_MP2": M2, "mu2_over_m2": A.M_IR_OVER_M ** 2,
           "resolution_rule": GATE["resolution_rule"], "scan": scan_out}
    doc["w45_definitions"] = stage_w45def(raw, scan_out)
    doc["near_ir"] = stage_nearir()
    doc["child_replay"] = stage_child(scan_out)
    doc["first_sheet"] = stage_sheet(args.quick)
    doc["regge"] = stage_regge()
    doc["tu_factor"] = stage_tu()
    # audit trigger components owned by Probe 1
    pm = scan_out["per_mech"]
    hs = any(pm[m][v]["counts"][q][tg] > 0 for m in pm for v in pm[m] for q in ("lin", "nl")
             for tg in ("ext_spin", "dense"))
    masked = any(r["w45_domain"] for m in pm for v in pm[m] for r in pm[m][v]["uv_only"]["masked"])
    unres = sum(len(pm[m][v]["unresolved_w45"]) for m in pm for v in pm[m])
    unres_uv = sum(pm[m][v]["uv_only"]["unresolved_w45"] for m in pm for v in pm[m])
    uv_viol = sum(len(pm[m][v]["uv_only"]["violations"]) for m in pm for v in pm[m])
    uv_art = sum(1 for m in pm for v in pm[m] for r in pm[m][v]["uv_only"]["float_resolved_negative"]
                 if r["exact_class"] == "zero")
    nir = doc["near_ir"]
    doc["trigger_components"] = {
        "A.near_ir_unitarity_scope": bool(nir["residues_at_s_eq_mu2"]["ghost_sign_present"]
                                          or nir["violations_below_4mu2"] + nir["violations_at_or_above_4mu2"] > 0),
        "A.high_spin_or_dense_scope.float_scan": hs,
        "A.threshold_masks_negativity": masked,
        "A.first_sheet_or_regge": bool((not doc["first_sheet"]["all_pass"]) or (not doc["regge"]["unshifted_all_lt_2"])),
        "w45_domain_unresolved_block_points": unres,
        "w45_domain_unresolved_uv_only_points_after_exact_step": unres_uv,
        "uv_only_violations_exact": uv_viol,
        "uv_only_float_negatives_that_are_exact_zeros": uv_art,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(doc["trigger_components"], sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
