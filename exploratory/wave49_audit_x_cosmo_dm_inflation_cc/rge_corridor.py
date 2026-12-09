"""W49-XCOSMO Probes P1a, P2b and P2e on the independent two-loop engine (rge2l.py).

P1a  corridor flows: lambda_S(M_S) with lambda_HS = sqrt(4 lambda_S Delta lambda_H)
     held at the Wave 47 threshold shift Delta lambda_H = 0.05, M_S = 1e7 GeV,
     Wave 47's M_VL, one- and two-loop flows from m_t to M_P; couplings recorded
     at fixed scales and tabulated on a ln(mu) grid for the inflation engine.
     Diagnostics D3 (mode "full") and D4 (one-loop xi running and the
     inflationary S-propagator suppression on the S-loop part of beta_lambda_S).
P2b  f_a back-reaction: (m_t, alpha_s, m_h) offsets in {-2..2} sigma, M_VL
     re-solved for exact two-loop unification, for the Wave 47 reference
     spectrum and for the f_a-consistent spectrum (KSVZ Yukawa
     y = sqrt(2) M_VL / f_a of the PQ field to Q1 and D1, half trace below the
     saxion mass sqrt(2 lambda_a) f_a, full trace above it, lambda_Ha = 0).
P2e  vector-like decay Yukawas by exact field rotation at Wave 47's M_VL:
     stability ceiling at +2 sigma m_t by bisection, BBN floors.

Nothing is imported from the audited Wave 47 or Wave 48 cosmology lanes.
"""
from __future__ import annotations

import math

import numpy as np

import group_theory as gt
import rge2l as r

ARCHS = ("N1", "N2")
ARCH_NAME = {"N1": "C1a_N1", "N2": "C1a_N2"}
M_S = 1.0e7
DELTA_LH = 0.05
MP = r.MP
W47_MU = {"N1": 1.447110741e16, "N2": 3.3105299922e16}
W47_W = {"N1": 410, "N2": 404}
HBAR_GEV_S = 6.582119569e-25
FA_DM_W48 = 222180796040.0
FA_REF_W47 = 1.0e12
LAMBDA_A = 0.04
T_LO = math.log(1.0e8)
T_HI = math.log(MP)
N_TABLE = 241


def species_ceiling(weight: int) -> float:
    return r.species_ceiling(weight, r.ANCHOR_100P5)


def portal(lam_s: float) -> dict:
    return {"lambda_S": float(lam_s), "delta_lambda_H": DELTA_LH, "M_S": M_S}


def lambda_hs_of(lam_s: float) -> float:
    return math.sqrt(4.0 * lam_s * DELTA_LH)


def record_scales(arch: str) -> dict:
    return {
        "M_S_plus": M_S * (1.0 + 1e-9),
        "1e10": 1.0e10,
        "1e13": 1.0e13,
        "M_U": W47_MU[arch],
        "Lambda_sp": species_ceiling(W47_W[arch]),
        "M_P": MP,
    }


class CorridorFlow:
    """Two-loop (or one-loop) flow at fixed M_VL with the corridor portal."""

    def __init__(self, arch: str, lam_s: float, kt: float = 0.0, loops: int = 2, mode: str = "w47",
                 mvl: float | None = None, rtol: float = 1e-10):
        self.arch, self.lam_s, self.kt, self.loops, self.mode = arch, float(lam_s), float(kt), int(loops), mode
        self.mvl = float(mvl if mvl is not None else r.W47_MVL[arch])
        self.pt = r.Point(arch, kt=kt, mode=mode, rtol=rtol, loops=loops, portal=portal(lam_s))
        self.tv = math.log(self.mvl)
        self.up = self.pt.upper_flow(self.mvl, stop=True)
        if self.up is None:
            self.diag = {"perturbative_to_MP": False, "stable_and_perturbative": False}
            self.t_end = self.pt.base.t_end
        else:
            self.diag = r._merge_diag(self.pt.base.diag, self.up, self.tv, self.pt)
            self.t_end = self.up.t_end

    def state(self, t: float) -> np.ndarray | None:
        if t < self.tv:
            if t > self.pt.base.t_end + 1e-12:
                return None
            return self.pt.base.state_at(t)[0]
        if self.up is None or t > self.up.t_end + 1e-12:
            return None
        return self.up.state_at(min(t, self.up.t_end))[0]

    def quartics(self, t: float) -> tuple[float, float, float] | None:
        x = self.state(t)
        if x is None:
            return None
        return float(x[r.IX["lH"]]), float(x[r.IX["lHS"]]), float(x[r.IX["lS"]])

    def table(self, n: int = N_TABLE) -> dict:
        ts = np.linspace(T_LO, T_HI, n)
        lh, lhs, ls = [], [], []
        for t in ts:
            q = self.quartics(float(t))
            if q is None:
                return {"complete": False}
            lh.append(q[0])
            lhs.append(q[1])
            ls.append(q[2])
        return {"complete": True, "t": [float(v) for v in ts], "lH": lh, "lHS": lhs, "lS": ls}

    def summary(self) -> dict:
        rec = {}
        for name, mu in record_scales(self.arch).items():
            q = self.quartics(math.log(mu))
            rec[name] = None if q is None else {"mu_GeV": mu, "lH": q[0], "lHS": q[1], "lS": q[2]}
        d = self.diag
        return {
            "arch": ARCH_NAME[self.arch], "lambda_S_MS": self.lam_s, "lambda_HS_MS": lambda_hs_of(self.lam_s),
            "kt": self.kt, "loops": self.loops, "mode": self.mode, "M_VL_GeV": self.mvl,
            "perturbative_to_MP": bool(d.get("perturbative_to_MP")),
            "stable_and_perturbative": bool(d.get("stable_and_perturbative")),
            "lH_min": d.get("lH_min"), "lS_min": d.get("lS_min"),
            "portal_margin_S_min": d.get("portal_margin_S_min"), "max_quart": d.get("max_quart"),
            "max_alpha": d.get("max_alpha"), "max_yuk2": d.get("max_yuk2"),
            "flow_end_GeV": math.exp(self.t_end),
            "record": rec,
            "lS_growth_MS_to_MP": (rec["M_P"]["lS"] / self.lam_s) if rec.get("M_P") else None,
        }


def corridor_point(arch: str, lam_s: float, kt: float, loops: int, mode: str = "w47", table: bool = False) -> dict:
    cf = CorridorFlow(arch, lam_s, kt=kt, loops=loops, mode=mode)
    out = cf.summary()
    if table:
        out["table"] = cf.table()
    return out


# ---------------------------------------------------------------------------
# D4: one-loop xi running and S-propagator suppression (diagnostic)
# ---------------------------------------------------------------------------
def d4_nonminimal(arch: str, lam_s: float, xi_s_star: float, xi_h: float = 1.0, mu_star: float | None = None,
                  n: int = 4001) -> dict:
    """Integrate beta_xi_S = [6 lS (xi_S - 1/6) + 4 lHS (xi_H - 1/6)] / (16 pi^2) and
    beta_xi_H = [12 lH (xi_H - 1/6) + lHS (xi_S - 1/6)] / (16 pi^2) + (Yukawa/gauge anomalous
    dimension terms, kept at one loop) on the two-loop quartic table, anchored at
    xi_S(mu_*) = xi_s_star; and the shift of lambda_S(mu_*) when the S-loop part 18 lS^2 of
    beta_lambda_S is multiplied by s(phi)^2 with
    s = (1 + xi_S phi^2) / (1 + (1 + 6 xi_S) xi_S phi^2) (phi in M_P units, Einstein frame
    mu = M_P phi / sqrt(1 + xi_S phi^2))."""
    cf = CorridorFlow(arch, lam_s, kt=0.0, loops=2)
    t_s = math.log(M_S * (1.0 + 1e-9))
    t_star = math.log(mu_star) if mu_star else math.log(MP / math.sqrt(max(xi_s_star, 1.0)) * 0.97)
    ts = np.linspace(t_s, min(t_star, cf.t_end), n)
    q = np.array([cf.quartics(float(t)) for t in ts])
    lh, lhs, ls = q[:, 0], q[:, 1], q[:, 2]
    states = np.array([cf.state(float(t)) for t in ts])
    yt2 = states[:, r.IX["u1"]] ** 2 + states[:, r.IX["u2"]] ** 2
    g1s, g2s = states[:, 0] ** 2, states[:, 1] ** 2
    # backward integration of xi from mu_* to M_S (explicit trapezoid on the fine grid)
    xs = np.empty(n)
    xh = np.empty(n)
    xs[-1], xh[-1] = xi_s_star, xi_h
    l16 = 16.0 * math.pi ** 2
    for i in range(n - 1, 0, -1):
        dt = ts[i] - ts[i - 1]
        bs = (6.0 * ls[i] * (xs[i] - 1.0 / 6.0) + 4.0 * lhs[i] * (xh[i] - 1.0 / 6.0)) / l16
        bh = ((12.0 * lh[i] + 2.0 * 3.0 * yt2[i] - 1.5 * (3.0 * g2s[i] + 0.6 * g1s[i])) * (xh[i] - 1.0 / 6.0)
              + lhs[i] * (xs[i] - 1.0 / 6.0)) / l16
        xs[i - 1] = xs[i] - bs * dt
        xh[i - 1] = xh[i] - bh * dt
    # S-propagator suppression of 18 lS^2: integrate the difference forward from M_S
    lsupp = np.empty(n)
    lsupp[0] = ls[0]
    for i in range(1, n):
        mu = math.exp(ts[i])
        u = (mu / MP) ** 2
        xi = max(xs[i], 1e-12)
        if u * xi >= 1.0:
            s2 = 0.0
        else:
            phi2 = u / (1.0 - xi * u)
            s = (1.0 + xi * phi2) / (1.0 + (1.0 + 6.0 * xi) * xi * phi2)
            s2 = s * s
        dt = ts[i] - ts[i - 1]
        lsupp[i] = lsupp[i - 1] + (ls[i] - ls[i - 1]) - 18.0 * (1.0 - s2) * ls[i] ** 2 / l16 * dt
    return {
        "arch": ARCH_NAME[arch], "lambda_S_MS": lam_s, "xi_S_star": xi_s_star, "xi_H_star": xi_h,
        "mu_star_GeV": math.exp(ts[-1]),
        "xi_S_at_MS": float(xs[0]), "xi_H_at_MS": float(xh[0]),
        "xi_S_rel_change_MS_to_mu_star": float(abs(xs[-1] / xs[0] - 1.0)),
        "lambda_S_star_standard": float(ls[-1]), "lambda_S_star_suppressed": float(lsupp[-1]),
        "lambda_S_star_rel_shift": float(lsupp[-1] / ls[-1] - 1.0),
    }


# ---------------------------------------------------------------------------
# P2b: f_a back-reaction box
# ---------------------------------------------------------------------------
def pq_coefficients(multiplets: tuple[str, ...] = ("Q1", "D1")) -> list[float]:
    """Two-loop gauge Yukawa-trace coefficients c_i for y Phi Fbar_L F_R, summed over the
    PQ-charged vector-like multiplets (one Dirac copy each)."""
    tot = [0.0, 0.0, 0.0]
    for m in multiplets:
        if m.startswith("Q"):
            c = gt.yukawa_gauge_coefficients("VLQ", "VLQ", 6)
        else:
            c = gt.yukawa_gauge_coefficients("VLD", "VLD", 3)
        tot = [tot[i] + float(c[i]) for i in range(3)]
    return tot


def pq_steps(arch: str, f_a: float, multiplets: tuple[str, ...] = ("Q1", "D1")) -> tuple:
    mvl = r.W47_MVL[arch]
    y = math.sqrt(2.0) * mvl / f_a
    c = pq_coefficients(multiplets)
    m_rho = math.sqrt(2.0 * LAMBDA_A) * f_a
    half = tuple(0.5 * ci * y * y for ci in c)
    full = tuple(ci * y * y for ci in c)
    lo = max(mvl, 1.0)
    if m_rho > lo:
        return ((lo, half), (m_rho, full))
    return ((lo, full),)


def box_point(arch: str, kt: float, ks: float, kh: float, spectrum: str) -> dict:
    kw = {}
    if spectrum == "fa_consistent":
        kw["pq_steps"] = pq_steps(arch, FA_DM_W48)
    elif spectrum == "fa_1e12_coupled":
        kw["pq_steps"] = pq_steps(arch, FA_REF_W47)
    elif spectrum != "w47_ref":
        raise ValueError(spectrum)
    o = r.evaluate(arch, kt=kt, ks=ks, kh=kh, mode="w47", fixed_mvl=None, **kw)
    u = o["unification"]
    rec = {"arch": ARCH_NAME[arch], "spectrum": spectrum, "kt": kt, "ks": ks, "kh": kh, "found": bool(u.get("found"))}
    if u.get("found"):
        rec.update({
            "M_VL_GeV": u["M_VL_GeV"], "M_U_GeV": u["M_U_GeV"], "alpha_U": u["alpha_U"],
            "superk_floor_GeV": u["superk_floor_GeV"], "above_superk_floor": u["above_superk_floor"],
            "stable_and_perturbative": u["stable_and_perturbative"], "lH_min": u["flow"]["lH_min"],
        })
    return rec


def box_pass(rec: dict, weight: int) -> bool:
    if not rec.get("found"):
        return False
    ceil = species_ceiling(weight)
    return bool(rec["above_superk_floor"] and rec["M_U_GeV"] < ceil and rec["stable_and_perturbative"])


def lh_min_top2(arch: str, spectrum: str) -> float | None:
    kw = {}
    if spectrum == "fa_consistent":
        kw["pq_steps"] = pq_steps(arch, FA_DM_W48)
    o = r.evaluate(arch, kt=2.0, mode="w47", fixed_mvl=r.W47_MVL[arch], solve=False, **kw)
    return o["fixed_mvl"].get("lH_min")


# ---------------------------------------------------------------------------
# P2e: decay Yukawas by exact rotation at Wave 47's M_VL
# ---------------------------------------------------------------------------
def decay_point(arch: str, y: float, kt: float, structure: str = "rotation_QD") -> dict:
    if structure == "rotation_QD":
        kw = {"decay_yq": y, "decay_yd": y}
    elif structure == "rotation_D_only":
        kw = {"decay_yq": 0.0, "decay_yd": y}
    else:
        raise ValueError(structure)
    o = r.evaluate(arch, kt=kt, mode="w47", fixed_mvl=r.W47_MVL[arch], solve=False, decay_y=y, **kw)
    f = o["fixed_mvl"]
    return {
        "arch": ARCH_NAME[arch], "y": y, "kt": kt, "structure": structure,
        "stable_and_perturbative": bool(f.get("stable_and_perturbative")),
        "perturbative_to_MP": bool(f.get("perturbative_to_MP")),
        "lH_min": f.get("lH_min"), "max_yuk2": f.get("max_yuk2"),
    }


def decay_ceiling(arch: str, kt: float = 2.0, structure: str = "rotation_QD", lo: float = 0.05, hi: float = 0.80,
                  tol: float = 1e-4) -> dict:
    """Largest y in [lo, hi] with a stable and perturbative flow (bisection; requires stable lo)."""
    s_lo = decay_point(arch, lo, kt, structure)["stable_and_perturbative"]
    s_hi = decay_point(arch, hi, kt, structure)["stable_and_perturbative"]
    if not s_lo:
        return {"bracketed": False, "y_max": None, "reason": "unstable at the lower end"}
    if s_hi:
        return {"bracketed": False, "y_max": hi, "reason": "stable at the upper end"}
    a, b = lo, hi
    steps = 0
    while b - a > tol:
        m = 0.5 * (a + b)
        if decay_point(arch, m, kt, structure)["stable_and_perturbative"]:
            a = m
        else:
            b = m
        steps += 1
    return {"bracketed": True, "y_max": a, "y_fail": b, "steps": steps}


def bbn_floors(arch: str, tau_max_s: float = 0.1) -> dict:
    m = r.W47_MVL[arch]
    y_d = math.sqrt(16.0 * math.pi * HBAR_GEV_S / (tau_max_s * m))
    y_q = math.sqrt(32.0 * math.pi * HBAR_GEV_S / (tau_max_s * m))
    return {"M_VL_GeV": m, "y_floor_D": y_d, "y_floor_Q": y_q, "y_floor_max": max(y_d, y_q)}
