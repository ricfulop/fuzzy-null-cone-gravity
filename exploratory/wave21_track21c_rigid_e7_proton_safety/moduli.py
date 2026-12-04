"""Frozen moduli region (M001, M002) and string/KK scales (R007).

For a coset with primitive ray u_hat (u = (t1, t2+3t5, t3+t5, t4)), the Kahler points are
t = (s u1, s u2 - 3w, s u3 - w, s u4, w) with 0 < w < s min(u2/3, u3). The shape parameter is
rho = w / (s min(u2/3, u3)) in (0, 1); the scale s is fixed by tau_Sigma = alpha_GUT^-1.
All volumes are homogeneous (tau degree 2, Vol degree 3), so exact polynomials in (s, w).
"""
from __future__ import annotations

import math
from fractions import Fraction as Fr

import geometry as geo

M_PL = 2.435e18          # reduced Planck mass, GeV (R006)
ALPHA_INV_BAND = (23.0, 26.0)
U_HAT = {"P0": (Fr(3), Fr(3), Fr(3), Fr(1)), "B45": (Fr(6), Fr(18), Fr(2), Fr(3)),
         "C45": (Fr(6), Fr(18), Fr(2), Fr(3))}


def t_point(u_hat, rho, s=Fr(1)):
    wmax = s * min(u_hat[1] / 3, u_hat[2])
    w = Fr(rho) * wmax
    return (s * u_hat[0], s * u_hat[1] - 3 * w, s * u_hat[2] - w, s * u_hat[3], w)


def shape_data(u_hat, rho):
    """Volumes at s = 1 (exact), to be rescaled: tau ~ s^2, Vol ~ s^3, curves ~ s."""
    t = t_point(u_hat, rho)
    assert all(x > 0 for x in t), t
    tau_s, vol_b, tau_div, curves = geo.volumes(t)
    J = geo.kahler_class(t)
    bcurves = {}
    for r1 in geo.RAYS:
        for r2 in geo.RAYS:
            if r1 < r2:
                v = geo.int4(J, geo.B_CLASS, geo.CLASS[r1], geo.CLASS[r2])
                cls_nonzero = any(geo.int4(geo.B_CLASS, geo.CLASS[r1], geo.CLASS[r2], geo.e(k)) != 0 for k in range(5))
                if cls_nonzero:
                    bcurves[(r1, r2)] = v
    meet_b = {w: geo.curve_pairing(geo.B_CLASS, w) for w in curves}
    return {"t": t, "tau_sigma": tau_s, "vol_b": vol_b, "tau_div": tau_div,
            "x_curves": curves, "x_curves_meet_B": meet_b, "b_curves": bcurves}


def normalized(u_hat, rho, alpha_inv):
    """Rescale so that tau_Sigma = alpha_inv; return floats and the scale s."""
    sd = shape_data(u_hat, rho)
    s = math.sqrt(alpha_inv / float(sd["tau_sigma"]))
    vol = float(sd["vol_b"]) * s ** 3
    tau_div = {r: float(v) * s ** 2 for r, v in sd["tau_div"].items()}
    xc = {w: float(v) * s for w, v in sd["x_curves"].items() if sd["x_curves_meet_B"][w] > 0}
    bc = {k: float(v) * s for k, v in sd["b_curves"].items()}
    m_s = M_PL * math.sqrt(math.pi / vol)
    m_kk = m_s * alpha_inv ** (-0.25)
    ctrl_frozen = all(v >= 1 for v in xc.values()) and all(v >= 1 for v in tau_div.values() if v > 0)
    ctrl_bcurves = all(v >= 1 for v in bc.values() if v > 0)
    return {"rho": float(rho), "alpha_inv": alpha_inv, "s": s, "vol": vol, "M_s": m_s, "M_KK": m_kk,
            "tau_div": tau_div, "min_x_curve": min(xc.values()) if xc else None,
            "min_b_curve": min(v for v in bc.values() if v > 0) if bc else None,
            "min_tau_div": min(v for v in tau_div.values() if v > 0),
            "zero_volume_divisors": sorted(r for r, v in tau_div.items() if v <= 0),
            "control_frozen_M002": ctrl_frozen, "control_b_curves": ctrl_bcurves,
            "t": [float(x) * s if i < 5 else None for i, x in enumerate(sd["t"])]}


def rho_grid(n=99):
    return [Fr(k, n + 1) for k in range(1, n + 1)]


def region_scan(coset, n=99):
    u_hat = U_HAT[coset]
    out = []
    for rho in rho_grid(n):
        for a in ALPHA_INV_BAND:
            out.append(normalized(u_hat, rho, a))
    return out


def endpoint_limits(coset):
    """Exact shape data at the two Kahler-cone walls rho -> 0 and rho -> 1 (closure values)."""
    u_hat = U_HAT[coset]
    res = {}
    for rho in (Fr(0), Fr(1)):
        wmax = min(u_hat[1] / 3, u_hat[2])
        w = rho * wmax
        t = (u_hat[0], u_hat[1] - 3 * w, u_hat[2] - w, u_hat[3], w)
        tau_s, vol_b, _, _ = geo.volumes(t)
        res[str(rho)] = {"tau_sigma": str(tau_s), "vol_b": str(vol_b),
                         "vol_over_tau_1p5": float(vol_b) / float(tau_s) ** 1.5}
    return res


if __name__ == "__main__":
    for c in ("P0", "B45"):
        sc = region_scan(c, n=19)
        vols = [r["vol"] for r in sc]
        mkk = [r["M_KK"] for r in sc]
        print(c, "Vol range", min(vols), max(vols), "M_KK range %.3e %.3e" % (min(mkk), max(mkk)),
              "ctrl frozen", sum(r["control_frozen_M002"] for r in sc), "/", len(sc),
              "ctrl bcurves", sum(r["control_b_curves"] for r in sc),
              "zero-vol divisors", sc[0]["zero_volume_divisors"], "min tau", min(r["min_tau_div"] for r in sc))
        print("  endpoints", endpoint_limits(c))
