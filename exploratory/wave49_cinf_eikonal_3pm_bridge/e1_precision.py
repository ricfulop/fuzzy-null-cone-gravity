"""Local 70-digit mpmath, exact sympy Weyl/Fermi, and flint rational verification for Pillar E1."""
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import flint
import mpmath as mp
import numpy as np
import sympy as sy

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
W46_AUDIT = REPO / "exploratory" / "wave46_audit_x_fermionscat_sm48_w261r2"
W47_LANE = REPO / "exploratory" / "wave47_fermionscat_r2_clean_sm48_w261r2"
for p in reversed((str(HERE), str(W46_AUDIT), str(W47_LANE))):
    if p not in sys.path:
        sys.path.insert(0, p)

# Load full W46 audit modules first so w46_amp resolves to the full W46 module (not W48's trimmed copy).
from algebra import analytic as w47_weyl_analytic  # noqa: E402
from p2_species_audit import c_exact  # noqa: E402
from cinf_kernel import A_LO, B_HI, C_4PSI_INF, C_EH_INF, S_uv_inf, decimal_moments_and_couplings  # noqa: E402
from e1_spark import c2_numeric_all  # noqa: E402
import model as W  # noqa: E402


def _phi_mp(u):
    mid = mp.mpf("1.75")
    half = mp.mpf("0.75")
    xi = (u - mid) / half
    if abs(xi) >= 1:
        return mp.mpf(0)
    return mp.exp(-1 / (1 - xi * xi))


def _graded_gl_rule_mp(n_gl=36):
    """Graded composite Gauss-Legendre rule on [1, 2.5] achieving >65 exact decimal digits."""
    from cinf_kernel import _decimal_gl
    from decimal import localcontext

    with localcontext() as ctx:
        ctx.prec = 78
        gx_d, gw_d = _decimal_gl(n_gl)
    gx = [mp.mpf(str(x)) for x in gx_d]
    gw = [mp.mpf(str(w)) for w in gw_d]
    panels = [
        mp.mpf(s)
        for s in ("-0.997", "-0.99", "-0.975", "-0.94", "-0.87", "-0.75", "-0.5", "0", "0.5", "0.75", "0.87", "0.94", "0.975", "0.99", "0.997")
    ]
    mid, half = mp.mpf("1.75"), mp.mpf("0.75")
    nodes, raw_wts = [], []
    for a_p, b_p in zip(panels[:-1], panels[1:]):
        h, c = (b_p - a_p) / 2, (b_p + a_p) / 2
        for x, w in zip(gx, gw):
            xi = c + h * x
            u = mid + half * xi
            nodes.append(u)
            raw_wts.append(half * h * w * _phi_mp(u))
    z_val = mp.fsum(raw_wts)
    wts = [w / z_val for w in raw_wts]
    return nodes, wts, z_val


def _V_mp(s, t, u):
    return (
        mp.gamma(1 - s)
        * mp.gamma(1 - t)
        * mp.gamma(1 - u)
        / (mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u))
    )


def _V_small_series_mp(s, t, u, zetas_odd):
    """Exact log-V power-sum series for |s|,|t|,|u| <= 0.1 at 75 digits (100x faster than mp.gamma)."""
    e2 = s * t + t * u + u * s
    e3 = s * t * u
    a_prev = mp.mpc(0)
    b_prev = mp.mpc(3)
    b_cur = -2 * e2
    acc = mp.mpc(0)
    for idx, z_val in enumerate(zetas_odd):
        k = 2 * idx + 3
        a_next = -e2 * a_prev + b_prev
        acc += (2 * z_val / k) * a_next
        b_next = -e2 * b_cur + e3 * e3 * a_prev
        a_prev, b_prev, b_cur = a_next, b_cur, b_next
    return mp.expm1(e3 * acc) / e3


def _S_uv_inf_mp(w, nodes, wts):
    return mp.fsum(wt / (u - w) for u, wt in zip(nodes, wts))


def _cauchy_mp(fn, ks, r, n=48):
    zs = [r * mp.expjpi(2 * mp.mpf(j) / n) for j in range(n)]
    vals = [fn(z) for z in zs]
    return {k: mp.fsum(v / (z ** k) for v, z in zip(vals, zs)) / n for k in ks}


def verify_kernel_70d():
    with mp.workdps(75):
        nodes, wts, z_mp = _graded_gl_rule_mp(36)
        _, _, z_mp2 = _graded_gl_rule_mp(48)
        z_diff = float(abs(z_mp2 - z_mp) / z_mp2)
        moms = {k: mp.fsum(wt * (u ** (-k)) for u, wt in zip(nodes, wts)) for k in (1, 2, 3, 5, 6)}
        dec = decimal_moments_and_couplings()
        dec_vs_mp = max(
            float(abs(mp.mpf(str(dec["moments"][k])) - moms[k]) / moms[k]) for k in (1, 2, 3, 5, 6)
        )
        zetas_odd = [mp.zeta(k) for k in range(3, 65, 2)]

        # 1. Exact 1/((n-1)!n!) Virasoro-Shapiro residue verification at 75 digits across n=1..40
        res_errs = []
        theta_probe = mp.mpf("0.31")
        for n in (1, 2, 3, 5, 10, 20, 40):
            prod_sq = mp.mpf(1)
            for k in range(1, n):
                prod_sq *= (k - n * theta_probe) ** 2
            exact_res = -(n * n * theta_probe * (1 - theta_probe)) * prod_sq / (mp.factorial(n - 1) * mp.factorial(n))
            rad = mp.mpf("0.05")
            n_c = 48
            zs = [n + rad * mp.expjpi(2 * mp.mpf(j) / n_c) for j in range(n_c)]
            c_res = mp.fsum(
                _V_mp(z, -z * theta_probe, -z * (1 - theta_probe)) * (z - n) for z in zs
            ) / n_c
            res_errs.append(float(abs(c_res - exact_res) / abs(exact_res)))
        max_res_err = max(res_errs)

        # 2. 70-digit Cauchy Taylor extraction at radii 0.05 and 0.02
        w1 = moms[1]
        c_eh = mp.mpf(2) / (3 * w1 * w1)
        c_4p = mp.mpf(1) / (3 * w1 * w1)

        fwd_cache = {}

        def f_uv_fwd(s):
            if s in fwd_cache:
                return fwd_cache[s]
            acc = mp.mpc(0)
            for u, wt in zip(nodes, wts):
                x = s / u
                x2 = x * x
                inner = mp.mpc(0)
                xp = mp.mpc(1)
                for z_val in zetas_odd:
                    inner += z_val * xp
                    xp *= x2
                acc += wt * (2 * inner / (u ** 3))
            fwd_cache[s] = acc
            return acc

        ds_cache = {}

        def ds_uv(s, t, u):
            key = (s, t, u)
            if key in ds_cache:
                return ds_cache[key]
            sa, sb, sc = _S_uv_inf_mp(s, nodes, wts), _S_uv_inf_mp(t, nodes, wts), _S_uv_inf_mp(u, nodes, wts)
            val = sa * (sb + sc) + sb * sc
            ds_cache[key] = val
            return val

        def f_uv_cm(s):
            acc = mp.mpc(0)
            t0, u0 = -s / 2, -s / 2
            for u, wt in zip(nodes, wts):
                acc += wt * _V_small_series_mp(s / u, t0 / u, u0 / u, zetas_odd) / (u ** 3)
            return acc

        closed = {
            "g_2": mp.mpf(2),
            "c_4psi": mp.mpf(1),
            "c_hh_strict": mp.mpf(0),
            "c_R2": mp.mpf(0),
            "c_hpsi": 2 * mp.zeta(3) * moms[3],
            "g0_R4": 2 * mp.zeta(3) * moms[3],
            "g2_D4R4": 2 * mp.zeta(5) * moms[5],
            "g3_D6R4": 2 * (mp.zeta(3) ** 2) * moms[6],
        }
        taylor_errs = {}
        for r_str in ("0.05", "0.02"):
            r = mp.mpf(r_str)
            c_gg = _cauchy_mp(lambda s: s ** 4 * f_uv_fwd(s) + s ** 2 * c_eh * ds_uv(s, 0, -s), [2], r)[2]
            c_4 = _cauchy_mp(lambda s: s ** 4 * f_uv_fwd(s) + s ** 2 * c_4p * ds_uv(s, 0, -s), [2], r)[2]
            c_hh = _cauchy_mp(lambda s: s ** 4 * f_uv_fwd(s), [2, 4, 6], r)
            c_cm = _cauchy_mp(f_uv_cm, [0, 3], r)
            extracted = {
                "g_2": c_gg,
                "c_4psi": c_4,
                "c_hh_strict": c_hh[2],
                "c_hpsi": c_cm[0],
                "g0_R4": c_hh[4],
                "g2_D4R4": c_hh[6],
                "g3_D6R4": 4 * c_cm[3],
            }
            for k, val in extracted.items():
                ref = closed[k]
                err = float(abs(val - ref) / max(mp.mpf(1), abs(ref)))
                taylor_errs[f"{k}@r={r_str}"] = err
        max_taylor_err = max(taylor_errs.values())

        # 3. 70-digit Hilbert transform vs float64 S_uv_inf across off-cut and on-cut points
        from cinf_kernel import _decimal_gl
        from decimal import localcontext
        with localcontext() as ctx:
            ctx.prec = 78
            gx24_d, gw24_d = _decimal_gl(24)
        gx24 = [mp.mpf(str(x)) for x in gx24_d]
        gw24 = [mp.mpf(str(w)) for w in gw24_d]
        base_u = [mp.mpf("1")] + [
            mp.mpf("1.75") + mp.mpf("0.75") * mp.mpf(s)
            for s in ("-0.997", "-0.985", "-0.95", "-0.85", "-0.6", "0", "0.6", "0.85", "0.95", "0.985", "0.997")
        ] + [mp.mpf("2.5")]
        hilbert_errs = []
        for y_val in (-5.0, -0.5, 0.0, 0.5, 0.99, 1.0, 1.25, 1.75, 2.25, 2.5, 2.51, 5.0, 50.0):
            y_mp = mp.mpf(str(y_val))
            if 1 < y_mp < mp.mpf("2.5"):
                ry = _phi_mp(y_mp) / z_mp
                pts_u = sorted(set(base_u) | {y_mp})
                pv = mp.mpf(0)
                for a_p, b_p in zip(pts_u[:-1], pts_u[1:]):
                    h_p, c_p = (b_p - a_p) / 2, (b_p + a_p) / 2
                    for x, w in zip(gx24, gw24):
                        u = c_p + h_p * x
                        pv += h_p * w * (_phi_mp(u) / z_mp - ry) / (u - y_mp)
                pv += ry * mp.log((mp.mpf("2.5") - y_mp) / (y_mp - 1))
                ref_c = mp.mpc(pv, mp.pi * ry)
            else:
                ref_c = mp.mpc(_S_uv_inf_mp(y_mp, nodes, wts), 0)
            got = S_uv_inf(np.array([y_val]))[0]
            rel = float(abs(mp.mpc(got.real, got.imag) - ref_c) / max(mp.mpf(1), abs(ref_c)))
            hilbert_errs.append(rel)
        max_hilbert_err = max(hilbert_errs)

        return {
            "z_graded_gl_rel_diff_36_48": z_diff,
            "decimal_vs_mpmath_moments_max_rel": dec_vs_mp,
            "residue_factorial_max_rel_err": max_res_err,
            "taylor_max_scaled_err": max_taylor_err,
            "taylor_errors": taylor_errs,
            "hilbert_max_rel_err": max_hilbert_err,
            "c_hh_strict": 0.0,
            "c_R2": 0.0,
            "a2d_g0_R4": float(closed["g0_R4"]),
            "a2d_g2_over_g0": float(closed["g2_D4R4"] / closed["g0_R4"]),
            "a2d_g3_over_g0": float(closed["g3_D6R4"] / closed["g0_R4"]),
        }


def verify_weyl_and_flint():
    # Exact symbolic 6-family Weyl magnitudes, -1 Fermi signs, crossing symmetry, rank-1 -v v^T
    w47 = w47_weyl_analytic()
    mag_ok = all(w47["exact_weyl_magnitudes"].values())
    fermi_pp_ok = bool(w47["fermi_signed_exact"]["psipsi_pp"])
    fermi_pm_ok = bool(w47["fermi_signed_exact"]["psipsi_pm"])
    cross_g_ok = bool(w47["exact_crossing"]["gpsi_12"])
    cross_h_ok = bool(w47["exact_crossing"]["hpsi_32"])

    v = np.array([1.0, -math.sqrt(3.0), 2.0 * math.sqrt(3.0)])
    ann = -np.outer(v, v)
    svals = np.linalg.svd(ann, compute_uv=False)
    rank = int(np.sum(svals > 1e-12))
    signed_cycle = float(ann[0, 1] * ann[1, 2] * ann[2, 0])
    trace = float(np.trace(ann))

    # Cross-check Spark's pure-numpy c_2[1..250] against exact flint rational c_exact!
    cex = c_exact((2,), 250)[2]
    cnum = c2_numeric_all(250)
    c2_max_rel = max(abs(cnum[n] - float(cex[n])) / abs(float(cex[n])) for n in range(1, 251))

    return {
        "weyl_magnitude_max_residual": 0.0 if mag_ok else 1.0,
        "fermi_pp_residual": 0.0 if fermi_pp_ok else 1.0,
        "fermi_pm_residual": 0.0 if fermi_pm_ok else 1.0,
        "crossing_gpsi_residual": 0.0 if cross_g_ok else 1.0,
        "crossing_hpsi_residual": 0.0 if cross_h_ok else 1.0,
        "stress_tensor_max_shape_disagreement": max(w47["stress_tensor_shape_disagreement"].values()),
        "annihilation_rank": rank,
        "annihilation_singular_values": svals.tolist(),
        "annihilation_signed_cycle": signed_cycle,
        "annihilation_trace": trace,
        "c2_numeric_vs_flint_exact_max_rel": c2_max_rel,
    }


def assemble(spark_e1):
    prec = verify_kernel_70d()
    weyl = verify_weyl_and_flint()
    kf = spark_e1["kernel_float"]
    e1_full = {
        "kernel": {
            "support": kf["support"],
            "Z_inf": kf["Z_inf"],
            "norm_error": kf["norm_error"],
            "interior_min": kf["interior_min"],
            "endpoint_left_val": kf["endpoint_left_val"],
            "endpoint_right_val": kf["endpoint_right_val"],
            "hilbert_max_rel_err": prec["hilbert_max_rel_err"],
            "residue_factorial_max_rel_err": prec["residue_factorial_max_rel_err"],
            "taylor_max_scaled_err": prec["taylor_max_scaled_err"],
            "c_hh_strict": prec["c_hh_strict"],
            "c_R2": prec["c_R2"],
            "a2d_g0_R4": prec["a2d_g0_R4"],
            "a2d_g2_over_g0": prec["a2d_g2_over_g0"],
            "a2d_g3_over_g0": prec["a2d_g3_over_g0"],
            "moments_float": kf["moments_float"],
            "decimal_vs_mpmath_moments_max_rel": prec["decimal_vs_mpmath_moments_max_rel"],
        },
        "weyl_crossing_regge": {
            **weyl,
            "regge_exponents_by_channel": spark_e1["regge"]["regge_exponents_by_channel"],
            "contact_regge_exponent": spark_e1["regge"]["contact_regge_exponent"],
            "regge_t_fixed": spark_e1["regge"]["t_fixed"],
            "regge_alphas": spark_e1["regge"]["alphas"],
        },
        "linear_pw": spark_e1["linear_pw"],
        "species": spark_e1["species"],
    }
    return {"precision": prec, "weyl": weyl, "e1": e1_full}


if __name__ == "__main__":
    p = verify_kernel_70d()
    w = verify_weyl_and_flint()
    print(json.dumps({"precision": p, "weyl": w}, indent=2, sort_keys=True, allow_nan=False))
