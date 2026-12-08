"""Deterministic flat scalar background and projection onto pinned DESI DR2 CPL."""

from functools import cache
from itertools import product

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def rounded(x):
    return float(format(float(x), ".10g"))


@cache
def integrate(kind, shape, om, rad, a_start, rtol=2e-10):
    """Use p=phidot/(H0 Mp), V in units of 3 Mp² H0², and N=ln(a)."""
    target = 1-om-rad
    slope, initial = shape
    start = np.log(a_start)

    def potential(phi, scale):
        if kind == "radion_taylor":
            return scale + slope*slope*phi*phi/6, slope*slope*phi/3
        value = scale*np.exp(-slope*phi)
        return value, -slope*value

    def e2(n, p, v):
        return om*np.exp(-3*n) + rad*np.exp(-4*n) + p*p/6 + v

    def solve(scale, dense=False):
        def rhs(n, state):
            phi, p = state
            v, dv = potential(phi, scale)
            hubble = np.sqrt(e2(n, p, v))
            return (p/hubble, -3*p - 3*dv/hubble)

        sol = solve_ivp(rhs, (start, 0), (initial, 0), dense_output=dense,
                        method="DOP853", rtol=rtol, atol=rtol/50)
        if not sol.success:
            raise ValueError(sol.message)
        phi, p = sol.y[:, -1]
        v, dv = potential(phi, scale)
        return sol, (p*p/6+v, p, v, dv)

    def shooting(scale):
        return solve(scale)[1][0]-target

    lo, hi = 0.0, target
    if shooting(lo) > 0:
        return None
    while shooting(hi) < 0:
        hi *= 2
        if hi > 1e8:
            return None
    scale = brentq(shooting, lo, hi, xtol=5e-14)
    solution, (rho, p, v, dv) = solve(scale, dense=True)
    if abs(rho-target) > 2e-8:
        raise ValueError("ODE does not satisfy E(0)=1 after shooting")
    e = np.sqrt(om+rad+rho)
    kinetic = p*p/6
    dkinetic = p*(-3*p-3*dv/e)/3
    dpotential = dv*p/e
    w0 = (kinetic-v)/rho
    wa = -2*(v*dkinetic-kinetic*dpotential)/rho**2

    def hubble(z):
        n = -np.log1p(z)
        phi, p = solution.sol(n.ravel())
        v, _ = potential(phi, scale)
        return np.sqrt(e2(n.ravel(), p, v)).reshape(n.shape)

    start_fraction = scale if kind != "radion_taylor" else potential(initial, scale)[0]
    start_fraction /= e2(start, 0, start_fraction)
    return (w0, wa, hubble, scale, start_fraction)


def background_vector(ctx, model, hubble, p_mpc):
    nodes, weights = model._gauss_legendre(model.GL_ORDER)
    z = ctx["zs"]
    integral = 0.5*z*np.sum(weights/hubble(0.5*z[:, None]*(nodes+1)), axis=1)
    hz = hubble(z)
    dm, dh = integral, 1/hz
    dv = np.cbrt(z*dm*dm*dh)
    choices = {"DM_over_rs": dm, "DH_over_rs": dh, "DV_over_rs": dv}
    return model.C_OVER_100_MPC/p_mpc*np.array(
        [choices[label][i] for i, label in enumerate(ctx["labels"])])


def evaluate(design, region, ref):
    ctx = region.setup()
    if region.gate.grade_g0(ctx["design"])[0] != "PASS":
        raise ValueError("DESI DR2 data pin failed")
    validation = region.validate(ctx)
    c, d = design["constants"], design["domain"]
    fixed_m, fixed_h, a_start = (c["omega_m_fixed_trajectory"],
                                  c["h_fixed_trajectory"], c["a_start"])
    pinned = ctx["design"]
    nr, prior = pinned["neutrino_radiation"], pinned["prior_bbn"]
    baryons = prior["omega_b_mean"]
    model = region.bm

    def rad(h):
        return model.omega_r(h, nr["omega_gamma_h2"], nr["n_eff"], nr["neutrino_energy_factor"])

    def scale(om, h, ob, f):
        return h*f*region.gate.rd_fit_mpc(ob, om*h*h-ctx["omega_nu"],
                                         nr["n_eff"], pinned["rd_fit"])

    def score(kind, params):
        raw = integrate(kind, params, fixed_m, rad(fixed_h), a_start)
        if raw is None:
            return {"status": "NO_BRACKET_FOR_NONNEGATIVE_NORMALIZATION"}
        w0, wa, hubble, amplitude, start_fraction = raw
        fine = integrate(kind, params, fixed_m, rad(fixed_h), a_start/2, 5e-12)
        if fine is None:
            raise ValueError("Tighter ODE sensitivity replay failed")
        checks = {
            "w0": rounded(w0), "wa": rounded(wa), "initial_potential_normalization": rounded(amplitude),
            "initial_dark_energy_fraction": rounded(start_fraction),
            "max_w_shift_earlier_and_tighter": rounded(max(abs(w0-fine[0]), abs(wa-fine[1]))),
            "factors": {},
        }
        admissible = region.admissible(ctx, w0, wa)
        for factor in region.FACTORS:
            key = region.key_of(factor)
            fixed_vector = background_vector(ctx, model, hubble, scale(fixed_m, fixed_h, baryons, factor))
            direct = model.chi2(fixed_vector, ctx["data"], ctx["cov_inv"])
            out = {"trajectory_chi2_fixed_omega_m_h": rounded(direct)}
            if admissible:
                prof = region.profile(ctx, w0, wa, factor)
                profile_ok = prof["all_success"] and prof["spread"] <= ctx["mle_agreement"]
                out["profile_certified_for_screen"] = profile_ok
                out["profile_start_spread"] = rounded(prof["spread"])
                om, h, ob = prof["x"]
                p = scale(om, h, ob, factor)
                cpl = region.bao_fast(ctx, om, p, rad(h), w0, wa)
                # Re-solve the scalar at the CPL nuisance coordinates. Keep the
                # frozen projection as defined at the fiducial physical trajectory.
                match = integrate(kind, params, om, rad(h), a_start)
                delta = prof["chi2"]-ref["factors"][key]["mle"]["chi2"]
                out.update({"delta_chi2_CPL": rounded(delta), "inside_CPL": bool(profile_ok and delta <= ctx["threshold"]),
                            "CPL_nuisance": [rounded(x) for x in prof["x"]]})
                if match is not None:
                    candidate = background_vector(ctx, model, match[2], p)
                    norm = model.chi2(candidate, cpl, ctx["cov_inv"])**0.5
                    out.update({"whitened_trajectory_vs_CPL_at_profile": rounded(norm),
                                "projection_screen": norm <= c["max_cpl_whitened_residual_norm"],
                                "trajectory_chi2_at_CPL_nuisance": rounded(
                                    model.chi2(candidate, ctx["data"], ctx["cov_inv"])
                                    + ((ob-baryons)/prior["omega_b_sd"])**2)})
                else:
                    out["projection_screen"] = False
                    out["reason"] = "NO_BRACKET_AT_PROFILED_BACKGROUND"
            checks["factors"][key] = out
        checks["status"] = "PROFILED" if admissible else "OUTSIDE_PINNED_CPL_PRIOR"
        return checks

    def samples(x):
        return (0.95*x, x, 1.05*x) if x else (x,)

    rows = []
    for slope in d["lambda_exp_central"]:
        kind = "casimir_runaway" if slope == d["lambda_exp_central"][-1] else "exponential"
        for factor in ((1.0,) if kind == "casimir_runaway" else samples(1.0) if slope else (1.0,)):
            params = (factor*slope, 0)
            rows.append({"family": kind, "central": [slope, 0.0],
                         "parameters": list(params), **score(kind, params)})
    for mass, displacement in product(d["radion_taylor_mass_over_H0_central"],
                                      d["radion_taylor_displacement_Mp_central"]):
        for mu, phi in product(samples(mass), samples(displacement)):
            params = (mu, phi)
            rows.append({"family": "radion_taylor", "central": [mass, displacement],
                         "parameters": list(params), **score("radion_taylor", params)})
    return {"pinned_validation": validation, "pinned_lcdm_delta_chi2": ref["G3"]["lcdm_delta_chi2"],
            "rows": rows}
