"""Numerical checks of the edge-mode wall response (writes data/wall_checks.json).

Per family of wall_model.family_catalog(T_H) at the GW150914 Hawking temperature:
  passivity on the real axis (Re Z >= 0, |R_w| <= 1), UHP analyticity / Herglotz sign (Re Z(z) >= 0,
  |R_w(z)| <= 1 on a grid), boundary limit Z(x + i y) -> Z(x), Kramers-Kronig in both directions,
  KMS ratio and fluctuation-dissipation relation (including the superradiant side wt < 0).
Plus: discrete-oscillator bath convergence to the continuum impedance (the action -> Z step),
the Drude time-domain kernel (support on t >= 0), and the Paley-Wiener divergence of the Boltzmann
modulus |R| = exp(-|wt|/(2 T_H)) compared with the causal thermal-Ohmic family.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy import integrate

import echo
import kerr_core as kc
import wall_model as wm

T_H = kc.hawking_temperature(0.69)
XS_KK = (-1.1, -0.25, -0.02, 0.03, 0.4, 1.5)
TOL = {"passivity": 0.0, "uhp_minRe": -1e-12, "boundary": 1e-5, "kk": 1e-6, "kk_thermal": 1e-5, "kms": 1e-10,
       "fdt": 1e-10}


def real_axis_grid(fam):
    x = np.linspace(-3.0, 3.0, 1201)
    if isinstance(fam, wm.Gapped):
        nt = fam.params["nu_th"]
        x = x[np.abs(np.abs(x) - nt) > 1e-9]
    return x


def boundary_limit_richardson(fam, xs, y):
    """Boundary value of the UHP function, with the linear-in-y term removed."""
    out = 0.0
    for x in xs:
        z1 = complex(np.atleast_1d(fam.Z_uhp(x + 1j * y))[0])
        z2 = complex(np.atleast_1d(fam.Z_uhp(x + 0.5j * y))[0])
        zb = complex(np.atleast_1d(fam.Z(np.array([x])))[0])
        out = max(out, abs(2 * z2 - z1 - zb))
    return out


def thermal_inverse_kk(fam, xs):
    """Inverse KK for family C from its (independently Hilbert-built) Im Z: Re Z - gamma = -H[Im Z],
    integrated on [-3.4, 3.4] with the analytic 1/nu tail c = -8 gamma T ln 2 / pi."""
    gm, T = fam.params["gamma"], fam.params["T"]
    spl = echo.thermal_imz_unit(T)
    f = lambda nu: gm * float(spl(nu))
    c = -8.0 * gm * T * math.log(2.0) / math.pi
    err = 0.0
    for x in xs:
        h, _ = wm.pv_hilbert(f, x, 3.4, breaks=(0.0,), odd_tail_c=c)
        err = max(err, abs((float(fam.g(np.array([x]))[0]) - gm) + h))
    return err


def family_checks(fam):
    x = real_axis_grid(fam)
    Zr = echo.wall_R(fam, x) if isinstance(fam, wm.ThermalOhmic) else fam.R(x)
    gx = fam.g(x)
    out = {"label": fam.label(), "free_parameters": fam.free_parameters(),
           "min_ReZ_real": float(np.min(gx)), "max_absR_real": float(np.max(np.abs(Zr)))}
    xs = np.linspace(-2.0, 2.0, 21)
    ys = (1e-3, 1e-2, 0.1, 1.0, 10.0)
    if isinstance(fam, wm.ThermalOhmic):
        xs, ys = np.linspace(-2.0, 2.0, 9), (1e-2, 0.1, 1.0)
    out.update(wm.uhp_check(fam, xs, ys))
    bx = [v for v in XS_KK if not (isinstance(fam, wm.Gapped) and abs(abs(v) - fam.params["nu_th"]) < 0.02)]
    y = 1e-6 if not isinstance(fam, wm.ThermalOhmic) else 1e-4
    out["boundary_limit_max_abs"] = float(boundary_limit_richardson(fam, bx, y))
    out["boundary_limit_y"] = y
    out["boundary_limit_note"] = "Richardson: |2 Z(x + i y/2) - Z(x + i y) - Z(x)| (removes the O(y) term)"
    if isinstance(fam, wm.Ohmic):
        out["forward_kk_max_abs_err"], out["inverse_kk_max_abs_err"] = 0.0, 0.0
        out["kk_note"] = "Z = gamma is constant: both Hilbert transforms vanish identically"
    elif isinstance(fam, wm.Drude):
        r = wm.kk_check(fam, XS_KK, 2.0e4, inverse_tail_c=fam.params["gamma"] * fam.params["W"])
        out.update({"forward_kk_max_abs_err": r["forward_kk_max_abs_err"],
                    "inverse_kk_max_abs_err": r["inverse_kk_max_abs_err"]})
    elif isinstance(fam, wm.Gapped):
        nt = fam.params["nu_th"]
        xk = [v for v in XS_KK if abs(abs(v) - nt) > 0.02]
        # forward: Im Z = H[g - gamma], with g - gamma = -gamma on |nu| < nu_th (compact support)
        fwd = 0.0
        for v in xk:
            h, _ = wm.pv_hilbert(lambda nu: -fam.params["gamma"] * (abs(nu) < nt), v, 1.0, breaks=(-nt, nt))
            fwd = max(fwd, abs(float(np.imag(fam.Z(np.array([v]))[0])) - h))
        # inverse: Im Z ~ (gamma/pi)(-2 nu_th/nu) at large nu (odd tail c = -2 gamma nu_th/pi)
        inv = 0.0
        for v in xk:
            f = lambda nu: float(np.imag(fam.Z(np.array([nu + (1e-13 if abs(abs(nu) - nt) < 1e-13 else 0.0)]))[0]))
            h, _ = wm.pv_hilbert(f, v, 2.0e4, breaks=(-nt, nt), odd_tail_c=-2 * fam.params["gamma"] * nt / math.pi)
            inv = max(inv, abs((float(fam.g(np.array([v]))[0]) - fam.params["gamma"]) + h))
        out.update({"forward_kk_max_abs_err": fwd, "inverse_kk_max_abs_err": inv})
    else:
        out["forward_kk_max_abs_err"] = None
        out["kk_note"] = ("forward KK is the construction of Im Z for family C; it is tested independently by the "
                          "boundary limit of the UHP Cauchy integral")
        out["inverse_kk_max_abs_err"] = thermal_inverse_kk(fam, XS_KK)
    wg = np.concatenate([-np.geomspace(1e-4, 2.0, 60)[::-1], np.geomspace(1e-4, 2.0, 60)])
    if isinstance(fam, wm.ThermalOhmic):
        # fdt uses Re Z = g only; use the closed-form real part to avoid re-running the Hilbert transform
        Zre = fam.g(wg)
        Gg, Gl = wm.wightman(fam, wg, T_H)
        mask = fam.J(wg) > 0
        kms = float(np.max(np.abs(Gl[mask] / Gg[mask] - np.exp(-wg[mask] / T_H)) / np.exp(-wg[mask] / T_H)))
        rho = Gg - Gl
        fdt = float(np.max(np.abs(rho - 2 * wg * Zre)) / np.max(np.abs(rho)))
        out.update({"kms_ratio_max_rel_err": kms, "fdt_max_rel_err": fdt, "min_G_greater": float(np.min(Gg)),
                    "min_G_lesser": float(np.min(Gl)), "n_superradiant_points": int(np.sum(wg < 0))})
    else:
        out.update(wm.kms_fdt_check(fam, T_H, wg))
    out["pass"] = bool(out["min_ReZ_real"] >= TOL["passivity"] and out["max_absR_real"] <= 1 + 1e-12 and
                       out["min_ReZ_uhp"] >= TOL["uhp_minRe"] and out["max_absR_uhp"] <= 1 + 1e-12 and
                       out["boundary_limit_max_abs"] <= TOL["boundary"] and
                       (out["forward_kk_max_abs_err"] is None or out["forward_kk_max_abs_err"] <= TOL["kk"]) and
                       out["inverse_kk_max_abs_err"] <= (TOL["kk_thermal"] if isinstance(fam, wm.ThermalOhmic) else TOL["kk"]) and
                       out["kms_ratio_max_rel_err"] <= TOL["kms"] and out["fdt_max_rel_err"] <= TOL["fdt"] and
                       out["min_G_greater"] >= 0 and out["min_G_lesser"] >= 0)
    return out


def discrete_bath_table():
    rows = []
    fam = wm.Drude(gamma=0.5, W=1.0)
    w = np.array([0.3, 0.7, 1.2])
    for n_osc in (2000, 8000, 32000):
        nu_max = 400.0
        dnu = nu_max / n_osc
        eta = 8 * dnu
        Zd = wm.discrete_bath_Z(fam, w, nu_max, n_osc, eta)
        Zc = fam.Z_uhp(w + 1j * eta)
        Zr = fam.Z(w)
        rows.append({"family": fam.label(), "n_osc": n_osc, "nu_max": nu_max, "eta": eta,
                     "max_abs_vs_continuum_at_w_plus_i_eta": float(np.max(np.abs(Zd - Zc))),
                     "max_abs_vs_real_axis_Z": float(np.max(np.abs(Zd - Zr)))})
    ok = all(rows[i + 1]["max_abs_vs_real_axis_Z"] < rows[i]["max_abs_vs_real_axis_Z"] for i in range(len(rows) - 1))
    return {"rows": rows, "monotone_convergence": ok, "final_abs_err": rows[-1]["max_abs_vs_real_axis_Z"]}


def drude_kernel_check(gamma=0.5, W=1.0):
    """Numerical inverse Fourier transform of R_w - r_inf (r_inf = 1) against the closed-form kernel."""
    Om, n = 4000.0, 2 ** 20
    dw = 2 * Om / n
    w = -Om + dw * np.arange(n)
    F = wm.Drude(gamma=gamma, W=W).R(w) - 1.0
    t = np.array([-20.0, -5.0, -1.0, 0.5, 1.0, 3.0, 6.0])
    num = np.array([np.sum(F * np.exp(-1j * w * tt)) * dw / (2 * math.pi) for tt in t])
    ana = wm.causality_kernel_drude(gamma, W, t)
    return {"gamma": gamma, "W": W, "t": t.tolist(), "numerical_real": num.real.tolist(),
            "closed_form": ana.tolist(), "max_abs_err_t_neq_0": float(np.max(np.abs(num - ana))),
            "max_abs_t_negative": float(np.max(np.abs(num[t < 0])))}


def paley_wiener_table():
    T = T_H
    rows = []
    for cut in (1.0, 10.0, 100.0, 1000.0):
        f = lambda w: (abs(w) / (2 * T)) / (1 + w * w)
        num = 2 * integrate.quad(f, 0, cut, limit=400, epsabs=1e-12, epsrel=1e-12)[0]
        rows.append({"cut": cut, "boltzmann_numeric": num, "boltzmann_closed_form": wm.paley_wiener_log_integral(T, cut)})
    famC = wm.ThermalOhmic(gamma=1.0, T=T)
    x = np.linspace(-3.4, 3.4, 13601)
    Rc = np.abs(echo.wall_R(famC, x))
    Rb = np.exp(-np.abs(x) / (2 * T))
    lnR = np.log(np.maximum(Rc, 1e-300))
    causal_int = float(np.trapezoid(np.abs(lnR) / (1 + x * x), x))
    return {"T": T, "rows": rows,
            "statement": "Int |ln|R_B||/(1 + w^2) = (1/(2T)) ln(1 + cut^2) -> infinity: no bounded causal R_w has the "
                         "Boltzmann modulus on the whole axis (Paley-Wiener / Hardy-space theorem)",
            "causal_family_C_gamma1_log_integral_on_pm3p4": causal_int,
            "max_abs_modulus_diff_C_vs_boltzmann_on_pm3p4": float(np.max(np.abs(Rc - Rb))),
            "modulus_diff_C_vs_boltzmann_at": {str(v): float(np.interp(v, x, np.abs(Rc - Rb))) for v in (0.01, 0.05, 0.1, 0.3, 1.0)}}


def main():
    fams = wm.family_catalog(T_H)
    res = {"T_H": T_H, "spin": 0.69, "tolerances": TOL, "families": [family_checks(f) for f in fams],
           "discrete_bath": discrete_bath_table(), "drude_kernel": drude_kernel_check(),
           "paley_wiener": paley_wiener_table()}
    res["all_families_pass"] = all(f["pass"] for f in res["families"])
    with open("data/wall_checks.json", "w") as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    return res


if __name__ == "__main__":
    r = main()
    for f in r["families"]:
        print(f["label"], f["pass"], {k: f[k] for k in ("min_ReZ_real", "max_absR_real", "min_ReZ_uhp", "max_absR_uhp",
                                                        "boundary_limit_max_abs", "forward_kk_max_abs_err",
                                                        "inverse_kk_max_abs_err", "kms_ratio_max_rel_err",
                                                        "fdt_max_rel_err")})
    print(json.dumps({k: r[k] for k in ("discrete_bath", "drude_kernel", "all_families_pass")}, indent=1))
    print(json.dumps(r["paley_wiener"], indent=1))
