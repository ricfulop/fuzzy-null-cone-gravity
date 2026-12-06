"""Witnesses and interval enclosure for the E-BAO chord certificate of Open Limit 18 (lane E-BAO, wave 25).

Operator answer to q9 (Director #12644): one run of 27 profile minimizations, the full nuisance witness (Omega_m, h,
omega_b) at each sum-line edge endpoint of the fine ray set (9 per factor), each checked against the archived dchi2, h and
spread to 1e-9. Then the interval enclosure of the chord test of #12473 and #12486: on each chord the nuisance vector is
interpolated affinely in x = w0 with w_a = -x, and the test bounds m''^T C^-1 m'' of the BAO prediction over the chord by
347^2. The enclosure uses mpmath.iv (directed rounding) on the closed-form derivatives of the frozen model and needs no
profile evaluations. Nothing is graded: the frozen gate, the verdict and the frozen files are unchanged.
"""

import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from mpmath import iv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bao_model as bm  # noqa: E402
import region_grid as rg  # noqa: E402
import verdict as gate  # noqa: E402

FINE_STATUS = HERE / "upper_left_rays_status.json"
OUT_PATH = HERE / "chord_witnesses_status.json"
SCHEMA = "wave25-E-bao-cpl/chord-witnesses/v1"
STEP_DEG = 0.25
N_WITNESS = 27
TOL_WITNESS = 1.0e-9
M_THRESHOLD = 347.0
Q_THRESHOLD = M_THRESHOLD * M_THRESHOLD
ARCHIVED_LIMIT_MIN = {"0.99": 347.0254, "1.00": 347.4178, "1.01": 347.8198}  # #12473, recomputed from the archive
TOL_LIMIT = 6.0e-5  # those numbers are printed to four decimals
IV_DPS = 40
MAX_DEPTH = 4  # bisections of one chord when the first enclosure is too wide: at most 16 pieces
FD_STEP = 1.0e-4
TOL_FROZEN = 1.0e-10  # interval midpoints against the frozen float model
TOL_FD = 1.0e-5  # interval m'' against central second differences of the frozen float model
SAMPLE_U = (0.3, 0.7)  # fractional positions of the validation points on each chord
BUDGET = {"profile_calls": 0, "enclosures": 0}


def _bound_check(name, value, bound):
    value = float(value)
    return {"name": name, "value": value, "bound": float(bound),
            "passed": bool(math.isfinite(value) and value <= bound)}


def edge_rays(status, key):
    """The sum-line edge rays of one factor, in angle order."""
    rays = [r for r in status["factors"][key]["rays"] if r["edge"]]
    return sorted(rays, key=lambda r: r["theta_deg"])


def chords(rows):
    """Adjacent edge endpoints 0.25 degrees apart, as (lower w0, upper w0) pairs: eight per factor."""
    out = []
    for a, b in zip(rows, rows[1:]):
        if abs((b["theta_deg"] - a["theta_deg"]) - STEP_DEG) <= 1e-6:
            out.append(tuple(sorted((a, b), key=lambda w: w["w0"])))
    return out


def plan(status):
    """The endpoints and the call count. Computes no profile and no enclosure."""
    endpoints = {}
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        endpoints[key] = [
            {"theta_deg": float(r["theta_deg"]), "w0": float(r["lo"]["w0"]), "wa": float(r["lo"]["wa"])}
            for r in edge_rays(status, key)
        ]
    return {
        "schema": SCHEMA,
        "status": "plan only: nothing was computed",
        "computed": False,
        "profile_calls": sum(len(v) for v in endpoints.values()),
        "chords_per_factor": {k: len(chords(v)) for k, v in endpoints.items()},
        "endpoints": endpoints,
        "output_if_run": OUT_PATH.name,
        "approval": "operator q9: approve witnesses + enclosure (Director #12644); untracked, 1 thread, nice 19, $0",
    }


def recover(status, ctx):
    """One profile minimization per edge endpoint, checked against the archived dchi2, h and spread."""
    witnesses = {}
    worst = {"dchi2": 0.0, "h": 0.0, "spread": 0.0}
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        p_min = float(status["factors"][key]["mle"]["chi2"])
        rows = []
        for r in edge_rays(status, key):
            BUDGET["profile_calls"] += 1
            lo = r["lo"]
            prof = rg.profile(ctx, float(lo["w0"]), float(lo["wa"]), factor)
            om, h, ob = (float(v) for v in prof["x"])
            dchi2 = float(prof["chi2"]) - p_min
            d_dchi2 = abs(dchi2 - float(lo["dchi2"]))
            d_h = abs(h - float(lo["h"]))
            d_spread = abs(float(prof["spread"]) - float(lo["spread"]))
            worst["dchi2"] = max(worst["dchi2"], d_dchi2)
            worst["h"] = max(worst["h"], d_h)
            worst["spread"] = max(worst["spread"], d_spread)
            rows.append({
                "theta_deg": float(r["theta_deg"]),
                "w0": float(lo["w0"]),
                "wa": float(lo["wa"]),
                "omega_m": om,
                "h": h,
                "omega_b": ob,
                "dchi2": dchi2,
                "archived_dchi2": float(lo["dchi2"]),
                "archived_h": float(lo["h"]),
                "diff_dchi2": d_dchi2,
                "diff_h": d_h,
                "diff_spread": d_spread,
                "all_success": bool(prof["all_success"]),
                "ok": bool(d_dchi2 <= TOL_WITNESS and d_h <= TOL_WITNESS and d_spread <= TOL_WITNESS),
            })
        witnesses[key] = rows
    return witnesses, worst


def frozen_model(ctx, factor, lo, hi, x):
    """The frozen float model at w0 = x, w_a = -x, on the affine chord from lo to hi (the make_objective model, no pull)."""
    nr, fit = ctx["design"]["neutrino_radiation"], ctx["design"]["rd_fit"]
    x0, x1 = float(lo["w0"]), float(hi["w0"])
    t = (x - x0) / (x1 - x0)
    om = float(lo["omega_m"]) + t * (float(hi["omega_m"]) - float(lo["omega_m"]))
    h = float(lo["h"]) + t * (float(hi["h"]) - float(lo["h"]))
    ob = float(lo["omega_b"]) + t * (float(hi["omega_b"]) - float(lo["omega_b"]))
    omega_bc = om * h * h - ctx["omega_nu"]
    r_d = factor * gate.rd_fit_mpc(ob, omega_bc, nr["n_eff"], fit)
    orr = bm.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])
    return rg.bao_fast(ctx, om, h * r_d, orr, x, -x)


def _mid(v):
    """Midpoint of an interval as a float, from its float-converted endpoints."""
    return 0.5 * (float(v.a) + float(v.b))


def _affine(lo, hi, key, t, dx):
    """Value and (constant) slope of one nuisance parameter along the affine chord; t = x - lo.w0 as an interval."""
    y0, y1 = float(lo[key]), float(hi[key])
    slope = (iv.mpf(y1) - iv.mpf(y0)) / dx
    return y0 + slope * t, slope


def _k_terms(z, om, r, om1, r1, r2, x):
    """K = 1/E at redshift z and its first and second x-derivatives, from G = E^2/(1+z)^3 (#12486).

    G = Om + (1+z) r + (1-Om-r) f with f = exp(k x) and k = 3z/(1+z), and K = (1+z)^(-3/2) G^(-1/2), so
    K'/K = -G'/(2G) and K''/K = (3/4)(G'/G)^2 - G''/(2G). Along the affine chord (Om, h, omega_b affine in x):
    G' = (1-f) Om' + (1+z-f) r' + k f (1-Om-r) and G'' = (1+z-f) r'' - 2 k f (Om'+r') + k^2 f (1-Om-r).
    """
    zi = iv.mpf(z)
    opz = 1 + zi
    kk = 3 * zi / opz
    f = iv.exp(kk * x)
    one_m = 1 - om - r
    g0 = om + opz * r + one_m * f
    g1 = (1 - f) * om1 + (opz - f) * r1 + kk * f * one_m
    g2 = (opz - f) * r2 - 2 * kk * f * (om1 + r1) + kk * kk * f * one_m
    gp = g1 / g0
    gpp = g2 / g0
    k_val = 1 / iv.sqrt(opz * opz * opz * g0)
    return k_val, k_val * (-0.5 * gp), k_val * (-0.5 * gpp + 0.75 * gp * gp)


def _integral(z, om, r, om1, r1, r2, x, nodes, weights):
    """I(z) = int_0^z dz'/E and its x-derivatives: the frozen Gauss-Legendre rule applied to K, K' and K''."""
    total_i, total_1, total_2 = iv.mpf(0), iv.mpf(0), iv.mpf(0)
    for node, weight in zip(nodes, weights):
        zj = 0.5 * z * (node + 1.0)
        k_val, k1, k2 = _k_terms(zj, om, r, om1, r1, r2, x)
        total_i += weight * k_val
        total_1 += weight * k1
        total_2 += weight * k2
    half = 0.5 * z
    return half * total_i, half * total_1, half * total_2


def chord_eval(ctx, factor, lo, hi, x):
    """q = m''^T C^-1 m'' over the x-interval x inside the chord [lo.w0, hi.w0], with the intervals m and m''.

    m_i = C (1/P) g_i with 1/P = exp(ell) and ell = -log h + 0.13 log omega_b + 0.23 log omega_bc + const. The log-shape
    g_i is I (D_M), K (D_H) or (z I^2 K)^(1/3) (D_V), and m''_i = m_i [(ell' + (log g_i)')^2 + ell'' + (log g_i)''].
    C^-1 = cov_inv = L L^T, so m''^T C^-1 m'' = |L^T m''|^2.
    """
    nr, fit = ctx["design"]["neutrino_radiation"], ctx["design"]["rd_fit"]
    x0, x1 = float(lo["w0"]), float(hi["w0"])
    dx = iv.mpf(x1) - iv.mpf(x0)
    t = x - x0
    om, om1 = _affine(lo, hi, "omega_m", t, dx)
    h, h1 = _affine(lo, hi, "h", t, dx)
    wb, wb1 = _affine(lo, hi, "omega_b", t, dx)
    hr = h1 / h
    wbr = wb1 / wb
    wbc = om * h * h - float(ctx["omega_nu"])
    wbc1 = om1 * h * h + 2 * om * h * h1
    wbc2 = 4 * om1 * h * h1 + 2 * om * h1 * h1
    wbcr = wbc1 / wbc
    w_gamma = float(nr["omega_gamma_h2"]) * (1.0 + float(nr["neutrino_energy_factor"]) * float(nr["n_eff"]))
    r = w_gamma / (h * h)
    r1 = -2 * r * hr
    r2 = 6 * r * hr * hr
    eb = -float(fit["exponent_omega_b"])
    ebc = -float(fit["exponent_omega_bc"])
    const = factor * float(fit["norm_mpc"]) * (float(nr["n_eff"]) / float(fit["pivot_n_eff"])) ** float(fit["exponent_n_eff"])
    ell = (-iv.log(h) + eb * iv.log(wb / float(fit["pivot_omega_b"]))
           + ebc * iv.log(wbc / float(fit["pivot_omega_bc"])) - math.log(const))
    ell1 = -hr + eb * wbr + ebc * wbcr
    ell2 = hr * hr - eb * wbr * wbr + ebc * (wbc2 / wbc - wbcr * wbcr)
    amp = bm.C_OVER_100_MPC * iv.exp(ell)
    nodes, weights = bm._gauss_legendre(bm.GL_ORDER)
    nodes = [float(v) for v in nodes]
    weights = [float(v) for v in weights]
    m_list, mpp_list = [], []
    for z, label in zip(ctx["zs"], ctx["labels"]):
        z = float(z)
        k_e, k1_e, k2_e = _k_terms(z, om, r, om1, r1, r2, x)
        kr1 = k1_e / k_e
        kr2 = k2_e / k_e - kr1 * kr1
        if label == "DH_over_rs":
            g, lg1, lg2 = k_e, kr1, kr2
        else:
            i_val, i1, i2 = _integral(z, om, r, om1, r1, r2, x, nodes, weights)
            ir1 = i1 / i_val
            ir2 = i2 / i_val - ir1 * ir1
            if label == "DM_over_rs":
                g, lg1, lg2 = i_val, ir1, ir2
            elif label == "DV_over_rs":
                g = iv.exp(iv.log(z * i_val * i_val * k_e) / 3)
                lg1 = (2 * ir1 + kr1) / 3
                lg2 = (2 * ir2 + kr2) / 3
            else:
                raise ValueError("unknown BAO observable: " + label)
        m = amp * g
        a1 = ell1 + lg1
        b2 = a1 * a1 + ell2 + lg2
        m_list.append(m)
        mpp_list.append(m * b2)
    chol = np.linalg.cholesky(np.asarray(ctx["cov_inv"], dtype=float))
    n = len(mpp_list)
    q = iv.mpf(0)
    for k in range(n):
        v = iv.mpf(0)
        for i in range(n):
            v += float(chol[i, k]) * mpp_list[i]
        q += v * v
    return q, m_list, mpp_list


def enclose_chord(ctx, factor, lo, hi):
    """Pieces of the chord whose interval upper bounds on q are at most Q_THRESHOLD, bisecting at most MAX_DEPTH times."""
    pieces = []

    def rec(xa, xb, depth):
        BUDGET["enclosures"] += 1
        q, _, _ = chord_eval(ctx, factor, lo, hi, iv.mpf([xa, xb]))
        if float(q.b) <= Q_THRESHOLD or depth >= MAX_DEPTH:
            pieces.append({"x": [xa, xb], "q_lower": float(q.a), "q_upper": float(q.b), "depth": depth})
            return
        xm = 0.5 * (xa + xb)
        rec(xa, xm, depth + 1)
        rec(xm, xb, depth + 1)

    rec(float(lo["w0"]), float(hi["w0"]), 0)
    return pieces


def validate_chord(ctx, factor, lo, hi, pieces):
    """Interval midpoints against the frozen float model, interval m'' against finite differences, and inclusion."""
    x0, x1 = float(lo["w0"]), float(hi["w0"])
    out = []
    for u in SAMPLE_U:
        xs = x0 + u * (x1 - x0)
        q_s, m_s, mpp_s = chord_eval(ctx, factor, lo, hi, iv.mpf(xs))
        m_iv = np.array([_mid(v) for v in m_s])
        mpp_iv = np.array([_mid(v) for v in mpp_s])
        m_fz = np.asarray(frozen_model(ctx, factor, lo, hi, xs), dtype=float)
        m_p = np.asarray(frozen_model(ctx, factor, lo, hi, xs + FD_STEP), dtype=float)
        m_m = np.asarray(frozen_model(ctx, factor, lo, hi, xs - FD_STEP), dtype=float)
        mpp_fd = (m_p - 2.0 * m_fz + m_m) / (FD_STEP * FD_STEP)
        rel_m = float(np.max(np.abs(m_iv - m_fz) / np.abs(m_fz)))
        rel_mpp = float(np.max(np.abs(mpp_iv - mpp_fd)) / np.max(np.abs(mpp_fd)))
        piece = next(p for p in pieces if p["x"][0] <= xs <= p["x"][1])
        inside = piece["q_lower"] <= float(q_s.a) and float(q_s.b) <= piece["q_upper"]
        tag = "u=%.1f" % u
        out.append(_bound_check(tag + " frozen m midpoint vs interval (max rel)", rel_m, TOL_FROZEN))
        out.append(_bound_check(tag + " m'' vs frozen central differences (max-norm rel)", rel_mpp, TOL_FD))
        out.append({"name": tag + " interval inclusion of the point value in its piece", "value": 0.0 if inside else 1.0,
                    "bound": 0.0, "passed": bool(inside)})
    return out


def run(out_path=OUT_PATH, log=print):
    started = time.time()
    BUDGET["profile_calls"] = 0
    BUDGET["enclosures"] = 0
    status = gate.load_json_strict(FINE_STATUS)
    ctx = rg.setup()
    iv.dps = IV_DPS
    witnesses, worst = recover(status, ctx)
    log("witnesses: %d profile minimizations" % BUDGET["profile_calls"])
    checks = [
        _bound_check("witness dchi2 reproduces the archive (max abs diff)", worst["dchi2"], TOL_WITNESS),
        _bound_check("witness h reproduces the archive (max abs diff)", worst["h"], TOL_WITNESS),
        _bound_check("witness spread reproduces the archive (max abs diff)", worst["spread"], TOL_WITNESS),
        {"name": "profile minimizations = 27", "value": float(BUDGET["profile_calls"]),
         "bound": float(N_WITNESS), "passed": BUDGET["profile_calls"] == N_WITNESS},
    ]
    chord_out, limit_errors = {}, []
    for factor in rg.FACTORS:
        key = rg.key_of(factor)
        chi = float(status["factors"][key]["mle"]["chi2"])
        t_norm = math.sqrt(chi + gate.DELTA_CHI2_THRESHOLD)
        out = []
        for lo, hi in chords(witnesses[key]):
            pieces = enclose_chord(ctx, factor, lo, hi)
            q_max = max(p["q_upper"] for p in pieces)
            m_enc = math.sqrt(q_max)
            d = float(hi["w0"]) - float(lo["w0"])
            a_lo = t_norm - math.sqrt(chi + float(lo["archived_dchi2"]))
            a_hi = t_norm - math.sqrt(chi + float(hi["archived_dchi2"]))
            limit = 2.0 * (math.sqrt(max(a_lo, 0.0)) + math.sqrt(max(a_hi, 0.0))) ** 2 / d ** 2
            th = sorted((lo["theta_deg"], hi["theta_deg"]))
            label = "chord %s [%.2f-%.2f]" % (key, th[0], th[1])
            for c in validate_chord(ctx, factor, lo, hi, pieces):
                c["name"] = label + " " + c["name"]
                checks.append(c)
            out.append({
                "theta_deg": th,
                "x": [float(lo["w0"]), float(hi["w0"])],
                "d": d,
                "margin_residual_norm": [a_lo, a_hi],
                "limit_M": limit,
                "pieces": pieces,
                "M_enclosed": m_enc,
                "certified_uniform": bool(q_max <= Q_THRESHOLD),
                "certified_limit": bool(m_enc <= limit),
            })
            log("%s: M enclosed %.4f, limit %.4f, uniform %s" % (label, m_enc, limit, q_max <= Q_THRESHOLD))
        chord_out[key] = out
        limit_errors.append(abs(min(c["limit_M"] for c in out) - ARCHIVED_LIMIT_MIN[key]))
    checks.append(_bound_check("chord limits reproduce the archived minimum per factor (#12473)",
                               max(limit_errors), TOL_LIMIT))
    rows = [c for key in chord_out for c in chord_out[key]]
    summary = {
        "chords": len(rows),
        "certified_uniform": sum(1 for c in rows if c["certified_uniform"]),
        "certified_limit": sum(1 for c in rows if c["certified_limit"]),
        "sup_M_enclosed": max(c["M_enclosed"] for c in rows),
        "min_margin_uniform": min(M_THRESHOLD - c["M_enclosed"] for c in rows),
        "min_margin_limit": min(c["limit_M"] - c["M_enclosed"] for c in rows),
        "profile_calls": BUDGET["profile_calls"],
        "enclosures": BUDGET["enclosures"],
        "wall_seconds": round(time.time() - started, 1),
    }
    inputs = {}
    for name in ("design_gate.json", "verdict.py", "bao_model.py", "region_grid.py", "upper_left_rays_status.json",
                 "chord_witnesses.py"):
        inputs[name] = gate.sha256_of(HERE / name)
    result = {
        "schema": SCHEMA,
        "lane": "E-BAO",
        "stage": "chord_witnesses",
        "run": True,
        "scope": "Witnesses and interval enclosure of the chord test (#12473, #12486) for Open Limit 18. Interval "
        "arithmetic (mpmath.iv, directed rounding) on the real-arithmetic frozen model with float64 inputs; no profile "
        "evaluation in the enclosure. Nothing is graded; the frozen gate, the verdict and the frozen files are unchanged.",
        "threshold": {"M_uniform": M_THRESHOLD, "q_uniform": Q_THRESHOLD},
        "method": {
            "interpolation": "affine in x = w0 between the two endpoint witnesses, w_a = -x",
            "quantity": "q(x) = m''^T C^-1 m'', m'' the second x-derivative of the BAO prediction (BBN row zero)",
            "enclosure": "bisection of each chord, at most %d times; a piece is accepted when its upper bound on q is <= %g"
            % (MAX_DEPTH, Q_THRESHOLD),
            "validation": "midpoints vs the frozen model; m'' vs central differences of the frozen model (step %g); "
            "inclusion of point values in their pieces" % FD_STEP,
        },
        "witnesses": witnesses,
        "witness_worst_diff": worst,
        "chords": chord_out,
        "summary": summary,
        "checks": checks,
        "inputs_sha256": inputs,
    }
    gate.dump_json_strict(result, out_path)
    failed = [c for c in checks if not c["passed"]]
    if failed:
        raise RuntimeError("checks failed: " + json.dumps(failed, sort_keys=True))
    return result


def main(argv=None):
    args = sys.argv[1:] if argv is None else list(argv)
    status = gate.load_json_strict(FINE_STATUS)
    if "--run" not in args:
        print(json.dumps(plan(status), indent=2, sort_keys=True))
        return 0
    result = run()
    print(json.dumps(result["summary"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
