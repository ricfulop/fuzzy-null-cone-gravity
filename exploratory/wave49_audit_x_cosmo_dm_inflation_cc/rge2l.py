"""Independent two-loop RGE engine for the W49-XCOSMO audit (C1a_N1, C1a_N2).

Provenance: copied from exploratory/wave48_audit_x_desert_complete/rge2l.py (git
blob 22dbd3ddc9e2beb24451b8feab3909560064f8cc, merged on main in 3b5960d9), an
independent rebuild that never imported the Wave 47 or Wave 48 cosmology lanes.
W49 changes (all opt-in; defaults reproduce the copied engine exactly):
* `loops` (2 default, 1 for a one-loop flow): every two-loop term is multiplied
  by 0 when loops == 1 (thresholds and inputs unchanged);
* split decay Yukawas: the VL event takes "yQ" and "yD" (both default to "y");
* "PQ" events: a constant two-loop gauge Yukawa-trace contribution
  c_i y_PQ^2 (KSVZ Yukawa of the PQ field to the vector-like quarks), added to
  the Yukawa traces of the gauge beta functions above the event scale.

* Gauge: b_i and b_ij come from group invariants of the active field content
  (group_theory.py, Machacek-Vaughn / Luo-Wang-Xiao hep-ph/0211440 Eq. 30).
  Yukawa traces enter with c_i = n (C2(f1) + C2(f2)) / d(G).
* Yukawas: the SM two-loop functions (Luo-Xiao hep-ph/0207271; Buttazzo et al.
  1307.3536) with lambda_H normalised as V = lambda_H |H|^4.
  - Up and down Yukawas are carried as vectors in the space of left-handed
    doublets (q3, Q_perp). Vector-like decay Yukawas therefore enter by an exact
    field rotation at M_VL, with the exact one-loop matrix structure.
  - Two-loop matrix products are projected on each vector's own direction; this
    is exact when the vectors are aligned (every flow except decay-Yukawa runs
    above M_VL).
  - Extra-matter vacuum polarisation uses the exact LWX Eq. 35 / Eq. 44 rules.
* Scalars: real singlet S (V += (1/2) l_HS |H|^2 S^2 + (1/4) l_S S^4) and complex
  flavon sigma (V += l_sig |sigma|^4 + l_Hsig |H|^2 |sigma|^2), both at two loops.
* "full" mode adds the couplings Wave 47 declares but does not run, all at one loop:
  - heavy-doublet Phi_a Yukawas (y_nu L Phi nu_R, y_u Q Phi u_R, taken
    flavour-diagonal in the first generation);
  - Phi_a quartics l_a |Phi_a|^4 + l3_a |H|^2|Phi_a|^2 + l4_a |H^dag Phi_a|^2,
    initialised at zero at threshold;
  - Majorana Yukawas (1/2) h_i sigma N_i N_i with h_i = M_i / <sigma>.
"""
from __future__ import annotations

import math
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import group_theory as gt

PI = math.pi
L16 = 16.0 * PI * PI
FOURPI = 4.0 * PI
MZ = 91.1876
MP = 2.43536e18
TOP, TOP_SIG = 172.57, 0.29
HIGGS, HIGGS_SIG = 125.20, 0.11
ALPHAS, ALPHAS_SIG = 0.1180, 0.0009
AE_INV = 127.95
SIN2 = 0.23122
MU_MIN_ABS = 1.11e16
BASE_W = 292
ANCHOR_20P5 = "3.92231443625155e17"
ANCHOR_100P5 = "4.732563972775e16"

NAMES = (
    "g1", "g2", "g3", "u1", "u2", "d1", "d2", "ytau", "lH", "lHS", "lS", "ynu", "lsig", "lHsig",
    "h1", "h2", "h3", "lp1", "l3p1", "l4p1", "lp2", "l3p2", "l4p2", "ynp1", "yup1", "ynp2", "yup2",
)
IX = {n: i for i, n in enumerate(NAMES)}
NSTATE = len(NAMES)

# Benchmarks as Wave 47 declares them (values only; nothing is imported).
S_BENCH = {"M_S": 1.0e7, "lambda_S": 0.04, "delta_lambda_H": 0.05}
N1_BENCH = {"M_Phi": (1.0e12, 3.0e12), "y_nu": (0.005, 0.080), "y_u": (0.040, 0.080)}
N2_BENCH = {
    "M_sigma": 3.0e11, "lambda_sigma": 0.04, "lambda_Hsigma": 0.02,
    "M_N": (2.0e11, 8.0e11, 3.0e12), "Tr_Ynu": 0.0042416, "Tr_fraction": (0.05, 0.25, 1.0),
    "vev_literal": 3.0e11,
}
VL_COUNTS = {"Q": 2, "D": 2}
W_EXTRA = {"N1": 8, "N2": 2}
W47_MVL = {"N1": 3402350970.5, "N2": 898364585.44}


# ---------------------------------------------------------------------------
# species ceilings and proton floor
# ---------------------------------------------------------------------------
def species_ceiling(weight: int, anchor: str) -> float:
    getcontext().prec = 50
    return float(Decimal(anchor) * (Decimal(BASE_W) / Decimal(weight)).sqrt())


def superk_floor(alpha_u: float) -> float:
    return 1e16 * (2.4 * (alpha_u / 0.04) ** 2) ** 0.25


def weight_of(arch: str, extra_vl: dict | None = None) -> int:
    vl = 36 * VL_COUNTS["Q"] + 18 * VL_COUNTS["D"]
    if extra_vl:
        vl += sum({"Q": 36, "D": 18, "U": 18, "L": 12, "E": 6}[k] * n for k, n in extra_vl.items())
    return BASE_W + 2 + vl + W_EXTRA[arch]


# ---------------------------------------------------------------------------
# phase: active content and precomputed coefficients
# ---------------------------------------------------------------------------
class Phase:
    __slots__ = (
        "nQ", "nD", "nU", "nphi", "S", "sigma", "nnu", "mode", "phi_on", "h_on", "w47_phi_yuk",
        "b1", "b2", "kt", "kb", "ke", "lam_lin", "lam_cub", "portal_lin", "key", "loops", "pq_c",
    )

    def __init__(self, mode: str, loops: int = 2):
        self.nQ = self.nD = self.nU = 0
        self.nphi = 0
        self.S = False
        self.sigma = False
        self.nnu = 0
        self.mode = mode
        self.phi_on = [False, False]
        self.h_on = [False, False, False]
        self.w47_phi_yuk = (0.0, 0.0)
        self.loops = int(loops)
        self.pq_c = (0.0, 0.0, 0.0)
        self.refresh()

    def copy(self) -> "Phase":
        p = Phase.__new__(Phase)
        for s in Phase.__slots__:
            v = getattr(self, s)
            setattr(p, s, list(v) if isinstance(v, list) else v)
        return p

    def content(self) -> tuple[dict, dict]:
        full = gt.sm_content()
        extra = {"weyl": [], "cscalar": [], "rscalar": []}
        for name, n in (("VLQ", self.nQ), ("VLD", self.nD), ("VLU", self.nU)):
            if n:
                full["weyl"].append((name, 2 * n))
                extra["weyl"].append((name, 2 * n))
        if self.nphi:
            full["cscalar"].append(("Phi", self.nphi))
            extra["cscalar"].append(("Phi", self.nphi))
        if self.S:
            full["rscalar"].append(("singlet", 1))
        if self.sigma:
            full["cscalar"].append(("singlet", 1))
        return full, extra

    def refresh(self) -> None:
        key = (self.nQ, self.nD, self.nU, self.nphi)
        cached = _COEFF_CACHE.get(key)
        if cached is None:
            full, extra = self.content()
            b, bij = gt.beta_coefficients(full)
            sf, ss = gt.extra_dynkin_sums(extra)
            kt_f, kt_s = gt.yukawa_vp_rule("Q", "uc", "H")
            kb_f, kb_s = gt.yukawa_vp_rule("Q", "dc", "H")
            ke_f, ke_s = gt.yukawa_vp_rule("L", "ec", "H")
            ll_f, ll_s = gt.quartic_linear_vp_rule(("H", "H", "H", "H"))
            pl_f, pl_s = gt.quartic_linear_vp_rule(("H", "H", "singlet", "singlet"))
            lc_f, lc_s = gt.quartic_cubic_vp_rule()
            kt = [float(kt_f[i] * sf[i] + kt_s[i] * ss[i]) for i in range(3)]
            kb = [float(kb_f[i] * sf[i] + kb_s[i] * ss[i]) for i in range(3)]
            ke = [float(ke_f[i] * sf[i] + ke_s[i] * ss[i]) for i in range(3)]
            lam_lin = [float(ll_f[i] * sf[i] + ll_s[i] * ss[i]) for i in range(3)]
            portal_lin = [float(pl_f[i] * sf[i] + pl_s[i] * ss[i]) for i in range(3)]
            lam_cub = [[float(lc_f[i][j] * sf[i] + lc_s[i][j] * ss[i]) for j in range(3)] for i in range(3)]
            # SM part of the two-loop gauge matrix is included in bij already.
            cached = ([float(v) for v in b], [[float(v) for v in r] for r in bij], kt, kb, ke, lam_lin, lam_cub, portal_lin)
            _COEFF_CACHE[key] = cached
        self.b1, self.b2, self.kt, self.kb, self.ke, self.lam_lin, self.lam_cub, self.portal_lin = cached
        self.key = key


_COEFF_CACHE: dict = {}

_SM_B, _SM_BIJ = gt.beta_coefficients(gt.sm_content())
assert [float(v) for v in _SM_B] == [4.1, -19.0 / 6.0, -7.0]


# ---------------------------------------------------------------------------
# beta functions
# ---------------------------------------------------------------------------
def make_rhs(ph: Phase):
    b1 = ph.b1
    b2 = ph.b2
    kt, kb, ke = ph.kt, ph.kb, ph.ke
    llin, lcub, plin = ph.lam_lin, ph.lam_cub, ph.portal_lin
    S_on, sig_on, nnu, full = ph.S, ph.sigma, ph.nnu, ph.mode == "full"
    phi_on = list(ph.phi_on)
    h_on = list(ph.h_on)
    w47_yn, w47_yu = ph.w47_phi_yuk
    l2 = 1.0 if ph.loops >= 2 else 0.0
    pq1, pq2, pq3 = ph.pq_c

    def rhs(_t, xv):
        x = xv.tolist()
        g1, g2, g3 = x[0], x[1], x[2]
        u1, u2, d1, d2, yta = x[3], x[4], x[5], x[6], x[7]
        lH = x[8]
        lHS = x[9] if S_on else 0.0
        lS = x[10] if S_on else 0.0
        ynu = x[11] if nnu else 0.0
        lsig = x[12] if sig_on else 0.0
        lHsig = x[13] if sig_on else 0.0
        a, b, c = g1 * g1, g2 * g2, g3 * g3
        u = u1 * u1 + u2 * u2
        d = d1 * d1 + d2 * d2
        ud = u1 * d1 + u2 * d2
        X = ud * ud
        e = yta * yta
        n = ynu * ynu
        n4 = n * n / nnu if nnu else 0.0
        nf = n / 3.0
        # heavy doublets (full mode runs their Yukawas; W47 mode keeps constants)
        if full:
            ynp = [x[23] if phi_on[0] else 0.0, x[25] if phi_on[1] else 0.0]
            yup = [x[24] if phi_on[0] else 0.0, x[26] if phi_on[1] else 0.0]
            yn_phi = ynp[0] ** 2 + ynp[1] ** 2
            yu_phi = yup[0] ** 2 + yup[1] ** 2
        else:
            yn_phi, yu_phi = w47_yn, w47_yu
        Y2 = 3.0 * u + 3.0 * d + e + n
        H4 = 3.0 * u * u + 3.0 * d * d + e * e + n4
        chi4 = 2.25 * (H4 - (2.0 / 3.0) * X - (2.0 / 3.0) * e * nf)
        Y4 = (
            (0.85 * a + 2.25 * b + 8.0 * c) * u + (0.25 * a + 2.25 * b + 8.0 * c) * d
            + 0.75 * (a + b) * e + (0.15 * a + 0.75 * b) * n
        )
        # ---------------- gauge ----------------
        yg1 = 1.7 * u + 0.5 * d + 1.5 * e + 0.3 * n + 0.3 * yn_phi + 1.7 * yu_phi + pq1
        yg2 = 1.5 * u + 1.5 * d + 0.5 * e + 0.5 * n + 0.5 * yn_phi + 1.5 * yu_phi + pq2
        yg3 = 2.0 * u + 2.0 * d + 2.0 * yu_phi + pq3
        dg1 = g1 * a * (b1[0] + l2 * (b2[0][0] * a + b2[0][1] * b + b2[0][2] * c - yg1) / L16) / L16
        dg2 = g2 * b * (b1[1] + l2 * (b2[1][0] * a + b2[1][1] * b + b2[1][2] * c - yg2) / L16) / L16
        dg3 = g3 * c * (b1[2] + l2 * (b2[2][0] * a + b2[2][1] * b + b2[2][2] * c - yg3) / L16) / L16
        # ---------------- Yukawas ----------------
        Gu = 0.85 * a + 2.25 * b + 8.0 * c
        Gd = 0.25 * a + 2.25 * b + 8.0 * c
        Ge = 2.25 * a + 2.25 * b
        P2 = 0.25 * lHS * lHS + 0.5 * lHsig * lHsig
        if full:
            for k in range(2):
                if phi_on[k]:
                    l3, l4 = x[18 + 3 * k], x[19 + 3 * k]
                    P2 += l3 * l3 + l3 * l4 + 0.5 * l4 * l4
        common = -chi4 + 6.0 * lH * lH + P2 + 2.5 * Y4
        # projections of the down-type (up-type) matrices on the up (down) vector
        dpu = X / u if u > 0.0 else d
        upd = X / d if d > 0.0 else u
        B2t = (
            common + 1.5 * u * u - 1.25 * X + 2.75 * d * dpu + Y2 * (1.25 * dpu - 2.25 * u)
            - 12.0 * lH * u - 4.0 * lH * dpu
            + (223.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * u
            - (43.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * dpu
            + (9.0 / 200.0 + 29.0 / 15.0) * a * a - 0.45 * a * b + 19.0 / 15.0 * a * c
            - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
            + kt[0] * a * a + kt[1] * b * b + kt[2] * c * c
        )
        B2b = (
            common + 1.5 * d * d - 1.25 * X + 2.75 * u * upd + Y2 * (1.25 * upd - 2.25 * d)
            - 12.0 * lH * d - 4.0 * lH * upd
            + (187.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * d
            - (79.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * upd
            - (29.0 / 200.0 + 1.0 / 15.0) * a * a - 1.35 * a * b + 31.0 / 15.0 * a * c
            - 23.0 / 4.0 * b * b + 9.0 * b * c - 108.0 * c * c
            + kb[0] * a * a + kb[1] * b * b + kb[2] * c * c
        )
        B2e = (
            common + 1.5 * e * e - 1.25 * e * nf + 2.75 * nf * nf + Y2 * (1.25 * nf - 2.25 * e)
            - 12.0 * lH * e - 4.0 * lH * nf
            + (387.0 / 80.0 * a + 135.0 / 16.0 * b) * e - (111.0 / 80.0 * a - 9.0 / 16.0 * b) * nf
            + (51.0 / 200.0 + 33.0 / 5.0) * a * a + 1.35 * a * b - 23.0 / 4.0 * b * b
            + ke[0] * a * a + ke[1] * b * b + ke[2] * c * c
        )
        cu = Y2 - Gu + l2 * B2t / L16
        cd = Y2 - Gd + l2 * B2b / L16
        du1 = (u1 * cu + 1.5 * (u * u1 - ud * d1)) / L16
        du2 = (u2 * cu + 1.5 * (u * u2 - ud * d2)) / L16
        dd1 = (d1 * cd + 1.5 * (d * d1 - ud * u1)) / L16
        dd2 = (d2 * cd + 1.5 * (d * d2 - ud * u2)) / L16
        dyta = yta * (1.5 * (e - nf) + Y2 - Ge + l2 * B2e / L16) / L16
        if nnu:
            dynu = ynu * (1.5 * (n / nnu - e / 3.0) + Y2 - (0.45 * a + 2.25 * b)) / L16
        else:
            dynu = 0.0
        # ---------------- Higgs quartic ----------------
        lH1 = (
            24.0 * lH * lH + 0.5 * lHS * lHS + lHsig * lHsig
            + (4.0 * Y2 - 1.8 * a - 9.0 * b) * lH
            - 2.0 * H4 + 27.0 / 200.0 * a * a + 0.45 * a * b + 9.0 / 8.0 * b * b
        )
        lH2 = (
            -312.0 * lH ** 3 - 5.0 * lH * lHS * lHS - 2.0 * lHS ** 3
            - 10.0 * lH * lHsig * lHsig - 4.0 * lHsig ** 3
            + (108.0 * b + 21.6 * a - 48.0 * Y2) * lH * lH
            + (-73.0 / 8.0 * b * b + 117.0 / 20.0 * a * b + 1887.0 / 200.0 * a * a
               + 10.0 * Y4 - H4 - 42.0 * X - 14.0 * e * nf) * lH
            + 0.5 * (
                (497.0 / 8.0 - 24.0) * b ** 3 - (97.0 / 40.0 + 24.0 / 5.0) * b * b * a
                - (717.0 / 200.0 + 24.0 / 5.0) * b * a * a - (531.0 / 1000.0 + 72.0 / 25.0) * a ** 3
            )
            - 32.0 * c * (u * u + d * d) - 0.8 * a * (2.0 * u * u - d * d + 3.0 * e * e)
            - 0.75 * b * b * Y2
            + 0.5 * a * ((12.6 * b - 3.42 * a) * u + (5.4 * b + 0.9 * a) * d + (6.6 * b - 4.5 * a) * e
                         + (0.6 * b - 0.9 * a) * n)
            + 10.0 * (3.0 * u ** 3 + 3.0 * d ** 3 + e ** 3 + n4 * n / max(nnu, 1))
            - 6.0 * X * (u + d) - 2.0 * e * nf * (e + nf)
            + (llin[0] * a * a + llin[1] * b * b + llin[2] * c * c) * lH
            + (lcub[0][0] * a * a * a + lcub[0][1] * a * a * b + lcub[1][0] * b * b * a + lcub[1][1] * b * b * b)
        )
        out = [0.0] * NSTATE
        out[0], out[1], out[2] = dg1, dg2, dg3
        out[3], out[4], out[5], out[6], out[7] = du1, du2, dd1, dd2, dyta
        out[11] = dynu
        lH_tot = lH1 + l2 * lH2 / L16
        # ---------------- singlet S ----------------
        plin_v = plin[0] * a * a + plin[1] * b * b + plin[2] * c * c
        if S_on:
            lHS1 = lHS * (12.0 * lH + 4.0 * lHS + 6.0 * lS + 2.0 * Y2 - 0.9 * a - 4.5 * b)
            lHS2 = lHS * (
                1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
                + (14.4 * a + 72.0 * b - 24.0 * Y2) * lH + (0.6 * a + 3.0 * b - 4.0 * Y2) * lHS
                + 5.0 * Y4 - 4.5 * H4 - 21.0 * X - 7.0 * e * nf
                - 60.0 * lH * lH - 72.0 * lH * lHS - 10.5 * lHS * lHS - 36.0 * lHS * lS - 30.0 * lS * lS
                - lHsig * lHsig + plin_v
            )
            lS1 = 18.0 * lS * lS + 2.0 * lHS * lHS
            lS2 = -204.0 * lS ** 3 - 20.0 * lHS * lHS * lS - 8.0 * lHS ** 3 + (2.4 * a + 12.0 * b - 4.0 * Y2) * lHS * lHS
            out[9] = (lHS1 + l2 * lHS2 / L16) / L16
            out[10] = (lS1 + l2 * lS2 / L16) / L16
        # ---------------- flavon sigma ----------------
        if sig_on:
            hs = [x[14 + i] if (full and h_on[i]) else 0.0 for i in range(3)]
            h2s = hs[0] ** 2 + hs[1] ** 2 + hs[2] ** 2
            h4s = hs[0] ** 4 + hs[1] ** 4 + hs[2] ** 4
            lsig1 = 20.0 * lsig * lsig + 2.0 * lHsig * lHsig + 2.0 * h2s * lsig - h4s
            lsig2 = -240.0 * lsig ** 3 - 20.0 * lHsig * lHsig * lsig - 8.0 * lHsig ** 3 + (2.4 * a + 12.0 * b - 4.0 * Y2) * lHsig * lHsig
            lHsig1 = lHsig * (12.0 * lH + 4.0 * lHsig + 8.0 * lsig + 2.0 * Y2 - 0.9 * a - 4.5 * b + h2s)
            lHsig2 = lHsig * (
                1671.0 / 400.0 * a * a + 9.0 / 8.0 * a * b - 145.0 / 16.0 * b * b
                + (14.4 * a + 72.0 * b - 24.0 * Y2) * lH + (0.6 * a + 3.0 * b - 4.0 * Y2) * lHsig
                + 5.0 * Y4 - 4.5 * H4 - 21.0 * X - 7.0 * e * nf
                - 60.0 * lH * lH - 72.0 * lH * lHsig - 11.0 * lHsig * lHsig - 48.0 * lHsig * lsig - 40.0 * lsig * lsig
                - 0.5 * lHS * lHS + plin_v
            )
            out[12] = (lsig1 + l2 * lsig2 / L16) / L16
            out[13] = (lHsig1 + l2 * lHsig2 / L16) / L16
            if full:
                nshare = n / nnu if nnu else 0.0
                for i in range(3):
                    if h_on[i]:
                        out[14 + i] = hs[i] * (hs[i] ** 2 + 0.5 * h2s + 2.0 * nshare) / L16
        # ---------------- heavy doublets (full mode, one loop) ----------------
        if full:
            sum_yn2 = ynp[0] ** 2 + ynp[1] ** 2
            sum_yu2 = yup[0] ** 2 + yup[1] ** 2
            for k in range(2):
                if not phi_on[k]:
                    continue
                lp, l3, l4 = x[17 + 3 * k], x[18 + 3 * k], x[19 + 3 * k]
                yn, yu = ynp[k], yup[k]
                Ta = yn * yn + 3.0 * yu * yu
                tr4 = yn ** 4 + 3.0 * yu ** 4
                out[17 + 3 * k] = (
                    24.0 * lp * lp + 2.0 * l3 * l3 + 2.0 * l3 * l4 + l4 * l4
                    + (4.0 * Ta - 1.8 * a - 9.0 * b) * lp - 2.0 * tr4
                    + 27.0 / 200.0 * a * a + 0.45 * a * b + 9.0 / 8.0 * b * b
                ) / L16
                out[18 + 3 * k] = (
                    (2.0 * lH + 2.0 * lp) * (6.0 * l3 + 2.0 * l4) + 4.0 * l3 * l3 + 2.0 * l4 * l4
                    + (2.0 * Y2 + 2.0 * Ta - 1.8 * a - 9.0 * b) * l3
                    + 0.75 * (3.0 * b * b + 0.36 * a * a - 1.2 * a * b)
                ) / L16
                out[19 + 3 * k] = (
                    2.0 * (2.0 * lH + 2.0 * lp) * l4 + 8.0 * l3 * l4 + 4.0 * l4 * l4
                    + (2.0 * Y2 + 2.0 * Ta - 1.8 * a - 9.0 * b) * l4 + 1.8 * a * b
                ) / L16
                lH_tot += 2.0 * l3 * l3 + 2.0 * l3 * l4 + l4 * l4
                out[23 + 2 * k] = yn * (1.5 * sum_yn2 + Ta - 0.45 * a - 2.25 * b) / L16
                out[24 + 2 * k] = yu * (1.5 * sum_yu2 + Ta - 0.85 * a - 2.25 * b - 8.0 * c) / L16
        out[8] = lH_tot / L16
        return np.array(out)

    return rhs


# ---------------------------------------------------------------------------
# perturbativity monitor
# ---------------------------------------------------------------------------
def _active_indices(ph: Phase) -> tuple[list[int], list[int]]:
    yuk = [3, 4, 5, 6, 7]
    quart = [8]
    if ph.nnu:
        yuk.append(11)
    if ph.S:
        quart += [9, 10]
    if ph.sigma:
        quart += [12, 13]
    if ph.mode == "full":
        for i in range(3):
            if ph.h_on[i]:
                yuk.append(14 + i)
        for k in range(2):
            if ph.phi_on[k]:
                quart += [17 + 3 * k, 18 + 3 * k, 19 + 3 * k]
                yuk += [23 + 2 * k, 24 + 2 * k]
    return yuk, quart


def margin_fn(ph: Phase):
    yuk, quart = _active_indices(ph)

    def m(_t, v):
        ma = max(v[0] ** 2, v[1] ** 2, v[2] ** 2) / FOURPI
        uy = v[3] ** 2 + v[4] ** 2
        dy = v[5] ** 2 + v[6] ** 2
        my = max([uy, dy] + [v[i] ** 2 for i in yuk[4:]])
        mq = max(abs(v[i]) for i in quart)
        return min(1.0 - ma, FOURPI - my, FOURPI - mq)

    m.terminal = True
    m.direction = -1
    return m


# ---------------------------------------------------------------------------
# inputs (the Wave 47 input recipe, rebuilt)
# ---------------------------------------------------------------------------
def _sm_phase() -> Phase:
    return Phase("w47")


def initial_state(kt: float = 0.0, ks: float = 0.0, kh: float = 0.0, rtol: float = 1e-11) -> tuple[float, np.ndarray]:
    """g3, y_t, lambda_H at m_t from the Buttazzo et al. fits; g1, g2 matched at MZ."""
    mt = TOP + TOP_SIG * kt
    mh = HIGGS + HIGGS_SIG * kh
    alphas = ALPHAS + ALPHAS_SIG * ks
    das = (alphas - 0.1184) / 0.0007
    yt = 0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    target = np.array([
        math.sqrt(4.0 * PI / AE_INV * 5.0 / (3.0 * (1.0 - SIN2))),
        math.sqrt(4.0 * PI / AE_INV / SIN2),
    ])
    rhs = make_rhs(_sm_phase())
    base = np.zeros(NSTATE)
    base[2], base[3], base[5], base[7], base[8] = g3, yt, 0.0156, 0.0100, lam

    def down(g12: np.ndarray) -> np.ndarray:
        x0 = base.copy()
        x0[0], x0[1] = g12
        sol = solve_ivp(rhs, (math.log(mt), math.log(MZ)), x0, method="DOP853", rtol=rtol, atol=rtol * 1e-3)
        return sol.y[:2, -1]

    g = target.copy()
    for _ in range(30):
        r = down(g) - target
        if np.max(np.abs(r)) < 1e-13:
            break
        jac = np.zeros((2, 2))
        for k in range(2):
            dg = np.zeros(2)
            dg[k] = 1e-7
            jac[:, k] = (down(g + dg) - down(g - dg)) / 2e-7
        g = g - np.linalg.solve(jac, r)
    else:
        raise RuntimeError("g1/g2 matching did not converge")
    x0 = base.copy()
    x0[0], x0[1] = g
    return mt, x0


# ---------------------------------------------------------------------------
# thresholds and piecewise flows
# ---------------------------------------------------------------------------
def events_for(arch: str, mvl: float | None, mode: str, decay_y: float = 0.0, vev: float | None = None,
               sigma_mass: float | None = None, lam_sigma: float | None = None, portal: dict | None = None,
               extra_vl: dict | None = None, extra_vl_mass: float | None = None,
               decay_yq: float | None = None, decay_yd: float | None = None,
               pq_steps: tuple | None = None) -> list[tuple[float, str, dict]]:
    sb = dict(S_BENCH)
    if portal:
        sb.update(portal)
    ev = [(math.log(sb["M_S"]), "S", sb)]
    if mvl is not None:
        ev.append((math.log(mvl), "VL", {
            "nQ": VL_COUNTS["Q"], "nD": VL_COUNTS["D"], "y": decay_y,
            "yQ": decay_y if decay_yq is None else decay_yq,
            "yD": decay_y if decay_yd is None else decay_yd,
        }))
    if pq_steps:
        for scale, coeffs in pq_steps:
            ev.append((math.log(scale), "PQ", {"c": tuple(float(v) for v in coeffs)}))
    if extra_vl:
        ev.append((math.log(extra_vl_mass), "VLX", extra_vl))
    if arch == "N1":
        for k in range(2):
            ev.append((math.log(N1_BENCH["M_Phi"][k]), "PHI", {"k": k, "y_nu": N1_BENCH["y_nu"][k], "y_u": N1_BENCH["y_u"][k]}))
    elif arch == "N2":
        ms = sigma_mass if sigma_mass is not None else N2_BENCH["M_sigma"]
        lsig = lam_sigma if lam_sigma is not None else N2_BENCH["lambda_sigma"]
        v = vev if vev is not None else N2_BENCH["vev_literal"]
        for i in range(3):
            ev.append((math.log(N2_BENCH["M_N"][i]), "NU", {
                "i": i, "n_active": i + 1, "tr": N2_BENCH["Tr_Ynu"] * N2_BENCH["Tr_fraction"][i], "vev": v}))
        ev.append((math.log(ms), "SIGMA", {"lambda_sigma": lsig, "lambda_Hsigma": N2_BENCH["lambda_Hsigma"], "vev": v}))
    return sorted(ev, key=lambda e: e[0])


def apply_event(kind: str, p: dict, ph: Phase, x: np.ndarray, t: float) -> None:
    if kind == "S":
        x[8] += p["delta_lambda_H"]
        x[9] = math.sqrt(4.0 * p["lambda_S"] * p["delta_lambda_H"])
        x[10] = p["lambda_S"]
        ph.S = True
    elif kind == "VL":
        ph.nQ += p["nQ"]
        ph.nD += p["nD"]
        y = p.get("y", 0.0)
        yq = p.get("yQ", y)
        yd = p.get("yD", y)
        if yq > 0.0:
            # exact rotation: (q3, Q_perp) doublet basis; the up singlet t_R couples to Q_perp
            x[4] = math.hypot(x[4], math.sqrt(p["nQ"]) * yq)
        if yd > 0.0:
            # down singlets (b_R, D_R) rotated onto the q3 direction
            x[5] = math.sqrt(x[5] ** 2 + x[6] ** 2 + p["nD"] * yd * yd)
            x[6] = 0.0
    elif kind == "PQ":
        ph.pq_c = tuple(p["c"])
    elif kind == "VLX":
        ph.nQ += p.get("Q", 0)
        ph.nD += p.get("D", 0)
        ph.nU += p.get("U", 0)
    elif kind == "PHI":
        k = p["k"]
        ph.nphi += 1
        ph.phi_on[k] = True
        if ph.mode == "full":
            x[23 + 2 * k] = p["y_nu"]
            x[24 + 2 * k] = p["y_u"]
            x[17 + 3 * k] = x[18 + 3 * k] = x[19 + 3 * k] = 0.0
        else:
            ph.w47_phi_yuk = (ph.w47_phi_yuk[0] + p["y_nu"] ** 2, ph.w47_phi_yuk[1] + p["y_u"] ** 2)
    elif kind == "NU":
        ph.nnu = p["n_active"]
        x[11] = math.sqrt(p["tr"])
        if ph.mode == "full" and ph.sigma:
            i = p["i"]
            ph.h_on[i] = True
            x[14 + i] = N2_BENCH["M_N"][i] / p["vev"]
    elif kind == "SIGMA":
        ls, lhs = p["lambda_sigma"], p["lambda_Hsigma"]
        x[8] += lhs * lhs / (4.0 * ls)
        x[12], x[13] = ls, lhs
        ph.sigma = True
        if ph.mode == "full":
            for i in range(ph.nnu):
                ph.h_on[i] = True
                x[14 + i] = N2_BENCH["M_N"][i] / p["vev"]
    else:
        raise ValueError(kind)
    ph.refresh()


class Flow:
    """Piecewise flow from t0 to t1 through ordered thresholds, with diagnostics."""

    def __init__(self, x0: np.ndarray, t0: float, t1: float, events: list, mode: str = "w47",
                 rtol: float = 1e-10, phase: Phase | None = None, samples: int = 64, stop: bool = True,
                 loops: int = 2):
        self.segments: list = []
        self.nonpert_at_threshold = False
        self.integration_failed = False
        ph = phase.copy() if phase is not None else Phase(mode, loops)
        x = x0.copy()
        t = t0
        self.perturbative = True
        self.t_reached = t0
        self.diag = _Diag()
        pending = [e for e in events if e[0] > t0 - 1e-12]
        for te, kind, p in pending:
            if te > t1:
                break
            if te > t + 1e-12:
                ok, x, t = self._seg(ph, x, t, te, rtol, samples, stop)
                if not ok:
                    self.perturbative = False
                    break
            apply_event(kind, p, ph, x, te)
            self.diag.point(ph, x)
        if self.perturbative and t1 > t + 1e-12:
            ok, x, t = self._seg(ph, x, t, t1, rtol, samples, stop)
            if not ok:
                self.perturbative = False
        self.x_end = x
        self.t_end = t
        self.phase_end = ph
        self.perturbative = self.perturbative and abs(t - t1) < 1e-9

    def _seg(self, ph, x, t, te, rtol, samples, stop):
        rhs = make_rhs(ph)
        mfn = margin_fn(ph)
        if stop and mfn(t, x) <= 0.0:
            self.nonpert_at_threshold = True
            return False, x, t
        with np.errstate(over="ignore", invalid="ignore"):
            sol = solve_ivp(rhs, (t, te), x, method="DOP853", rtol=rtol, atol=rtol * 1e-3,
                            dense_output=True, events=mfn if stop else None)
        if not sol.success:
            # a Landau pole inside an unmonitored segment: record it as nonperturbative
            self.integration_failed = True
            if len(sol.t) < 2:
                return False, x, t
            self.segments.append((sol, ph.copy()))
            return False, sol.y[:, -1].copy(), float(sol.t[-1])
        self.segments.append((sol, ph.copy()))
        ts = np.linspace(sol.t[0], sol.t[-1], samples)
        self.diag.block(ph, sol.sol(ts))
        xe = sol.y[:, -1].copy()
        self.diag.point(ph, xe)
        hit = stop and sol.status == 1
        return (not hit), xe, float(sol.t[-1])

    def state_at(self, t: float) -> tuple[np.ndarray, Phase]:
        for sol, ph in self.segments:
            if sol.t[0] - 1e-12 <= t <= sol.t[-1] + 1e-12:
                return sol.sol(t).copy(), ph
        raise ValueError("t outside the integrated range")


class _Diag:
    def __init__(self):
        self.lH_min = math.inf
        self.lS_min = math.inf
        self.lsig_min = math.inf
        self.marg_S = math.inf
        self.marg_sig = math.inf
        self.max_alpha = 0.0
        self.max_yuk2 = 0.0
        self.max_quart = 0.0
        self.phi_lam_min = math.inf
        self.phi_marg_min = math.inf
        self.max_h2 = 0.0

    def point(self, ph, x):
        self.block(ph, x.reshape(-1, 1))

    def block(self, ph, ys):
        self.lH_min = min(self.lH_min, float(np.min(ys[8])))
        self.max_alpha = max(self.max_alpha, float(np.max(ys[:3] ** 2)) / FOURPI)
        yuk, quart = _active_indices(ph)
        uy = ys[3] ** 2 + ys[4] ** 2
        dy = ys[5] ** 2 + ys[6] ** 2
        my = max(float(np.max(uy)), float(np.max(dy)))
        for i in yuk[4:]:
            my = max(my, float(np.max(ys[i] ** 2)))
        self.max_yuk2 = max(self.max_yuk2, my)
        self.max_quart = max(self.max_quart, max(float(np.max(np.abs(ys[i]))) for i in quart))
        lh_pos = np.maximum(ys[8], 0.0)
        if ph.S:
            self.lS_min = min(self.lS_min, float(np.min(ys[10])))
            self.marg_S = min(self.marg_S, float(np.min(ys[9] + 2.0 * np.sqrt(lh_pos * np.maximum(ys[10], 0.0)))))
        if ph.sigma:
            self.lsig_min = min(self.lsig_min, float(np.min(ys[12])))
            self.marg_sig = min(self.marg_sig, float(np.min(ys[13] + 2.0 * np.sqrt(lh_pos * np.maximum(ys[12], 0.0)))))
            if ph.mode == "full":
                for i in range(3):
                    if ph.h_on[i]:
                        self.max_h2 = max(self.max_h2, float(np.max(ys[14 + i] ** 2)))
        if ph.mode == "full":
            for k in range(2):
                if ph.phi_on[k]:
                    lp, l3, l4 = ys[17 + 3 * k], ys[18 + 3 * k], ys[19 + 3 * k]
                    self.phi_lam_min = min(self.phi_lam_min, float(np.min(lp)))
                    root = 2.0 * np.sqrt(lh_pos * np.maximum(lp, 0.0))
                    self.phi_marg_min = min(self.phi_marg_min, float(np.min(np.minimum(l3 + root, l3 + l4 + root))))

    def summary(self) -> dict:
        f = lambda v: None if not math.isfinite(v) else float(v)  # noqa: E731
        return {
            "lH_min": f(self.lH_min), "lS_min": f(self.lS_min), "lsig_min": f(self.lsig_min),
            "portal_margin_S_min": f(self.marg_S), "portal_margin_sigma_min": f(self.marg_sig),
            "max_alpha": f(self.max_alpha), "max_yuk2": f(self.max_yuk2), "max_quart": f(self.max_quart),
            "phi_lambda_min": f(self.phi_lam_min), "phi_portal_margin_min": f(self.phi_marg_min),
            "max_majorana_h2": f(self.max_h2),
        }


def w47_stable(fl: Flow) -> bool:
    """Wave 47's stable_and_perturbative definition (pillar_c1 semantics, rebuilt)."""
    d = fl.diag
    lS_comb = min(d.lS_min, d.lsig_min)
    marg = min(d.marg_S, d.marg_sig)
    return bool(
        fl.perturbative and d.lH_min > 0.0
        and (not math.isfinite(lS_comb) or lS_comb > 0.0)
        and (not math.isfinite(marg) or marg > 0.0)
        and d.max_alpha < 1.0 and d.max_yuk2 < FOURPI and d.max_quart < FOURPI
    )


# ---------------------------------------------------------------------------
# unification solver
# ---------------------------------------------------------------------------
def _inv_alpha(g: np.ndarray) -> np.ndarray:
    return FOURPI / (g * g)


class Point:
    """One input point (m_t, alpha_s, m_h offsets) for one architecture and mode."""

    def __init__(self, arch: str, kt: float = 0.0, ks: float = 0.0, kh: float = 0.0, mode: str = "w47",
                 rtol: float = 1e-10, decay_y: float = 0.0, loops: int = 2, **kw):
        self.arch, self.mode, self.rtol, self.decay_y, self.kw = arch, mode, rtol, decay_y, kw
        self.loops = int(loops)
        self.mt, self.x0 = initial_state(kt, ks, kh)
        self.t0 = math.log(self.mt)
        self.tP = math.log(MP)
        self.base = Flow(self.x0, self.t0, self.tP, events_for(arch, None, mode, **kw), mode, rtol, stop=True,
                         loops=self.loops)

    def upper_flow(self, mvl: float, stop: bool = True, samples: int = 64) -> Flow | None:
        tv = math.log(mvl)
        if tv > self.base.t_end:
            return None
        x, ph = self.base.state_at(tv)
        ev = [e for e in events_for(self.arch, mvl, self.mode, decay_y=self.decay_y, **self.kw) if e[0] >= tv - 1e-12]
        return Flow(x, tv, self.tP, ev, self.mode, self.rtol, phase=ph, samples=samples, stop=stop)

    def mismatch(self, lnmvl: float) -> tuple[float, float] | None:
        fl = self.upper_flow(math.exp(lnmvl), stop=True, samples=8)
        return None if fl is None else _crossing(fl)

    def solve(self, guess: float | None = None) -> dict:
        lo_hi = None
        if guess is not None:
            grid = np.linspace(math.log(guess) - 2.5, math.log(guess) + 2.5, 6)
            lo_hi = _bracket(self, grid)
        if lo_hi is None:
            lo_hi = _bracket(self, np.linspace(math.log(1e4), math.log(1e14), 21))
        if lo_hi is None:
            return {"found": False}
        def f(z: float) -> float:
            m = self.mismatch(z)
            if m is None:
                raise ValueError("crossing lost inside the bracket")
            return m[0]

        try:
            z = brentq(f, lo_hi[0], lo_hi[1], xtol=1e-12, rtol=1e-14, maxiter=200)
        except ValueError:
            return {"found": False, "reason": "crossing lost inside the bracket"}
        _res, tu = self.mismatch(z)
        mvl = math.exp(z)
        fl = self.upper_flow(mvl, stop=True)
        x_u, _ = fl.state_at(tu) if tu <= fl.t_end else (None, None)
        if x_u is None:
            return {"found": False, "M_VL_GeV": mvl, "reason": "flow nonperturbative below M_U"}
        inv = _inv_alpha(x_u[:3])
        au = float(1.0 / inv[0])
        return {
            "found": True, "M_VL_GeV": mvl, "M_U_GeV": math.exp(tu), "alpha_U": au,
            "max_inv_alpha_residual": float(np.max(np.abs(inv - inv[0]))),
            "superk_floor_GeV": superk_floor(au), "lH_at_MU": float(x_u[8]),
            "_flow": fl, "_lnmvl": z,
        }


def _crossing(fl: Flow) -> tuple[float, float] | None:
    """Locate 1/alpha1 = 1/alpha2 on the upper flow; return (1/a1 - 1/a3, t)."""
    for sol, _ph in fl.segments:
        ts = np.linspace(sol.t[0], sol.t[-1], 40)
        gs = sol.sol(ts)
        d12 = _inv_alpha(gs[0]) - _inv_alpha(gs[1])
        for i in range(len(ts) - 1):
            if d12[i] == 0.0 or d12[i] * d12[i + 1] < 0.0:
                fn = lambda tt, s=sol: float(_inv_alpha(s.sol(tt)[0:1])[0] - _inv_alpha(s.sol(tt)[1:2])[0])  # noqa: E731
                tc = brentq(fn, ts[i], ts[i + 1], xtol=1e-13, rtol=1e-15)
                g = sol.sol(tc)
                return float(_inv_alpha(g[0:1])[0] - _inv_alpha(g[2:3])[0]), float(tc)
    return None


def _bracket(pt: Point, grid: np.ndarray) -> tuple[float, float] | None:
    prev = None
    for z in grid:
        m = pt.mismatch(float(z))
        if m is None:
            prev = None
            continue
        if prev is not None and prev[1] * m[0] < 0.0:
            return (prev[0], float(z))
        prev = (float(z), m[0])
    return None


def evaluate(arch: str, kt: float = 0.0, ks: float = 0.0, kh: float = 0.0, mode: str = "w47",
             rtol: float = 1e-10, decay_y: float = 0.0, fixed_mvl: float | None = None,
             guess: float | None = None, solve: bool = True, **kw) -> dict:
    """Unification (M_VL re-solved) and Wave 47's flags at one input point."""
    pt = Point(arch, kt, ks, kh, mode, rtol, decay_y, **kw)
    out: dict = {"arch": arch, "mode": mode, "kt": kt, "ks": ks, "kh": kh, "decay_y": decay_y, "mt_GeV": pt.mt}
    W = weight_of(arch, kw.get("extra_vl"))
    c20, c100 = species_ceiling(W, ANCHOR_20P5), species_ceiling(W, ANCHOR_100P5)
    out["species"] = {"W": W, "ceiling_20p5_GeV": c20, "ceiling_100p5_GeV": c100}
    if solve:
        u = pt.solve(guess if guess is not None else W47_MVL.get(arch))
        if u.get("found"):
            fl = u.pop("_flow")
            u.pop("_lnmvl")
            mu = u["M_U_GeV"]
            u["above_superk_floor"] = bool(mu >= u["superk_floor_GeV"] and mu >= MU_MIN_ABS)
            u["below_ceiling_20p5"] = bool(mu < c20)
            u["below_ceiling_100p5"] = bool(mu < c100)
            u["joint_unification_flag"] = bool(u["above_superk_floor"] and u["below_ceiling_20p5"] and u["below_ceiling_100p5"])
            low = pt.base.diag
            comb = _merge_diag(low, fl, math.log(u["M_VL_GeV"]), pt)
            u["flow"] = comb
            u["lH_at_MP"] = float(fl.x_end[8]) if fl.perturbative else None
            u["flow_end_GeV"] = math.exp(fl.t_end)
            u["end_state"] = _end_state(fl)
            u["perturbative_to_MP"] = bool(fl.perturbative)
            u["stable_and_perturbative"] = bool(comb["stable_and_perturbative"])
        out["unification"] = u
    if fixed_mvl is not None:
        fl = pt.upper_flow(fixed_mvl, stop=True)
        if fl is None:
            out["fixed_mvl"] = {"M_VL_GeV": fixed_mvl, "perturbative_to_MP": False, "stable_and_perturbative": False,
                                "lH_at_MP": None, "reason": "nonperturbative below M_VL"}
            return out
        comb = _merge_diag(pt.base.diag, fl, math.log(fixed_mvl), pt)
        comb["lH_at_MP"] = float(fl.x_end[8]) if fl.perturbative else None
        comb["flow_end_GeV"] = math.exp(fl.t_end)
        comb["end_state"] = _end_state(fl)
        out["fixed_mvl"] = {"M_VL_GeV": fixed_mvl, **comb}
    return out


def _end_state(fl: Flow) -> dict:
    """Couplings at the end of a flow (M_P when perturbative); inactive slots read 0."""
    return {n: float(fl.x_end[i]) for i, n in enumerate(NAMES)}


def _merge_diag(_low, fl: Flow, tv: float, pt: Point) -> dict:
    """Diagnostics of base flow below M_VL combined with the upper flow."""
    lowfl = Flow(pt.x0, pt.t0, tv, events_for(pt.arch, None, pt.mode, **pt.kw), pt.mode, pt.rtol, stop=True,
                 loops=pt.loops)
    d = _Diag()
    for src in (lowfl.diag, fl.diag):
        d.lH_min = min(d.lH_min, src.lH_min)
        d.lS_min = min(d.lS_min, src.lS_min)
        d.lsig_min = min(d.lsig_min, src.lsig_min)
        d.marg_S = min(d.marg_S, src.marg_S)
        d.marg_sig = min(d.marg_sig, src.marg_sig)
        d.max_alpha = max(d.max_alpha, src.max_alpha)
        d.max_yuk2 = max(d.max_yuk2, src.max_yuk2)
        d.max_quart = max(d.max_quart, src.max_quart)
        d.phi_lam_min = min(d.phi_lam_min, src.phi_lam_min)
        d.phi_marg_min = min(d.phi_marg_min, src.phi_marg_min)
        d.max_h2 = max(d.max_h2, src.max_h2)

    class _F:
        pass

    f = _F()
    f.diag = d
    f.perturbative = lowfl.perturbative and fl.perturbative
    s = d.summary()
    s["perturbative_to_MP"] = bool(f.perturbative)
    s["stable_and_perturbative"] = w47_stable(f)
    return s


# ---------------------------------------------------------------------------
# Wave 47 C1 flags rebuilt (pillar_c1 / reproduce.py semantics) for one mode
# ---------------------------------------------------------------------------
def c1_flags(arch: str, mode: str, rtol: float = 1e-10) -> dict:
    """Unification flag, stability flag and perturbativity of every coupling, as
    design_gate repair_sets.F1 defines them, in the given mode ("w47" or "full")."""
    mvl = W47_MVL[arch]
    central = evaluate(arch, mode=mode, rtol=rtol, fixed_mvl=mvl)
    u = central["unification"]
    tops = {}
    for kt in (-2, -1, 0, 1, 2):
        r = evaluate(arch, kt=kt, mode=mode, rtol=rtol, fixed_mvl=mvl, solve=False)["fixed_mvl"]
        tops[str(kt)] = r
    higgs = {}
    for kh in (-1, 1):
        r = evaluate(arch, kh=kh, mode=mode, rtol=rtol, fixed_mvl=mvl, solve=False)["fixed_mvl"]
        higgs[str(kh)] = r
    top_ok = all(bool(r.get("stable_and_perturbative")) for r in tops.values())
    higgs_ok = all(
        bool(r.get("perturbative_to_MP")) and r.get("lH_min") is not None and r["lH_min"] > 0.0
        and r.get("max_quart") is not None and r["max_quart"] < FOURPI
        for r in higgs.values()
    )
    found = bool(u.get("found"))
    unif_flag = bool(found and u["joint_unification_flag"])
    rows = [central["fixed_mvl"]] + list(tops.values()) + list(higgs.values())
    if found:
        rows.append(u["flow"])
    # Phi_a quartics start at zero at threshold (F1), so their bounded-below test is non-strict.
    phi_ok = all(
        (r.get("phi_lambda_min") is None or r["phi_lambda_min"] >= 0.0)
        and (r.get("phi_portal_margin_min") is None or r["phi_portal_margin_min"] >= 0.0)
        for r in rows
    )
    stab_flag = bool(found and u["stable_and_perturbative"] and top_ok and higgs_ok and phi_ok)
    pert_fixed = bool(central["fixed_mvl"].get("perturbative_to_MP"))
    pert_solved = bool(u.get("perturbative_to_MP")) if found else False
    return {
        "arch": arch,
        "mode": mode,
        "unification": u,
        "fixed_mvl_central": central["fixed_mvl"],
        "species": central["species"],
        "top_rows": tops,
        "higgs_rows": higgs,
        "all_top_2sigma_stable_perturbative": top_ok,
        "all_higgs_1sigma_stable_perturbative": higgs_ok,
        "phi_sector_bounded_below_nonstrict": phi_ok,
        "joint_gauge_unification_proton_and_species_safe": unif_flag,
        "global_2loop_higgs_stability_2sigma_and_perturbative": stab_flag,
        "every_coupling_perturbative_central": bool(pert_fixed and pert_solved),
        "full_2loop_consistent_rges": bool(mode == "full" and pert_fixed and pert_solved),
    }


def majorana_yukawas(vev: float, kappa: float = 1.0) -> list[float]:
    return [m / (kappa * vev) for m in N2_BENCH["M_N"]]


def bbn_min_yukawa(mass: float, tau_max_s: float = 0.1) -> float:
    """Smallest decay Yukawa with tau < tau_max for a vector-like quark of this mass,
    using Gamma = y^2 M / (16 pi) (all channels, Goldstone-equivalence limit)."""
    hbar = 6.582119569e-25
    return math.sqrt(16.0 * PI * hbar / (tau_max_s * mass))
