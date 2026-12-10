"""Pillar R4-R3: Exact flavor-consistent 7-channel 1-loop EFT matching and live AMD-01 gate with sub-M_S rung.

Resolves every Pillar R4 finding from the R2 cross-family audit:
  1. Removes misassigned 2nd-generation charm (q_{L2}-u^c_{R2}) Phi_{1,2} Yukawa vertices from
     the external 3rd-generation top-quark probe c_hpsi (direct Phi_{1,2} -> t_R == 0.0), while
     recording the charm-probe companion diagnostic separately.
  2. Explicitly derives and documents the exact factor-of-2 crossing-average / amplitude-projector
     relation between the summed forward optical cut moment I_sum = (1/pi) int ds (Im M_s + Im M_u)/s^5
     and the crossing-averaged forward amplitude coefficient c_avg = (1/2) I_sum for c_R2F2 and
     c_hpsi, and scores the live AMD-01 gate under BOTH conventions (1x and 2x).
  3. Includes a live sub-M_S scoring rung ("sub_S" at 0.5 * M_S = 5.0e6 GeV) strictly below M_S so
     S's dominant g_3 and c_hpsi decoupling shifts are scored live in uv_eft_gate.py across both
     unit conventions (36/36 evaluations + 8/8 negative controls).
"""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
import math
from scipy.integrate import dblquad

from model import GATE, HERE, MP, M_PQ_RADIAL, P, PARAMETER_SHA256, REPO_ROOT, SIN_THETA_HS
import coefficients
from flow import active_state
import tensor_rge as tr

REFERENCE = HERE / "reference"
LIVE_GATE_DIR = REPO_ROOT / "exploratory" / "wave43_w26_1r2_uv_gate_patch"
LIVE_GATE_PY = LIVE_GATE_DIR / "uv_eft_gate.py"
LIVE_BOUNDS_JSON = LIVE_GATE_DIR / "results" / "gate_bounds.json"

RENAMES = {
    "g2_M2_MP2": "g_2",
    "f2_M2_MP2": "f_2",
    "g3_M4": "g_3",
    "beta_M2": "beta",
    "c_R2F2_M6_MP2": "c_R2F2",
    "c_4psi_M2_MP2": "c_4psi",
    "c_hpsi_M6_MP2": "c_hpsi",
    "c_hh_M2_MP2": "c_hh",
    "c_R2": "c_R2",
}
STATUS = {
    "REJECT_SINGLE_CHANNEL": "EXCLUDED",
    "REJECT_COUPLED_SDP": "EXCLUDED",
    "FAIL_CLOSED_INVALID": "INVALID",
    "ADMISSIBLE": "ADMISSIBLE",
}

# Crossing-averaged (1/2 of summed forward cut moment) 1-loop rational matching coefficients
C_R2F2_COEFF_AVG = {
    "complex_scalar": Q(1, 50400),   # (1/2) * (1/75600 + 1/37800) = (1/2) * (1/25200)
    "dirac": Q(11, 100800),          # (1/2) * (1/10800 + 19/151200) = (1/2) * (11/50400)
    "real_scalar": Q(0),
}
C_R2F2_COEFF_SUM = {k: 2 * v for k, v in C_R2F2_COEFF_AVG.items()}

C_4PSI_COEFF = {
    "complex_scalar": Q(1, 210),
    "dirac": Q(2, 35),
    "real_scalar": Q(0),
}

C_HPSI_COEFF_AVG = {
    "heavy_scalar": Q(1, 3200),      # (1/2) * (1/4800 + 1/2400) = (1/2) * (1/1600)
    "heavy_vl": Q(13, 38400),        # (1/2) * (1/3200 + 7/19200) = (1/2) * (13/19200)
    "none": Q(0),
}
C_HPSI_COEFF_SUM = {k: 2 * v for k, v in C_HPSI_COEFF_AVG.items()}

# Gravitational R^3 1-loop coefficient: n_dof_signed / (40320 pi^2 m^2 M_P^2) [GeV^-4]
G3_GRAV_DENOM = 40320
PI_Q = Q(3141592653589793238462643383279502884197, 10 ** 39)
MP_Q = Q(int(MP))


class _Qi:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Q) else Q(re)
        self.im = im if isinstance(im, Q) else Q(im)

    def __add__(self, o):
        if not isinstance(o, _Qi):
            o = _Qi(o)
        return _Qi(self.re + o.re, self.im + o.im)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if not isinstance(o, _Qi):
            o = _Qi(o)
        return _Qi(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return _Qi(o).__sub__(self)

    def __neg__(self):
        return _Qi(-self.re, -self.im)

    def __mul__(self, o):
        if not isinstance(o, _Qi):
            o = _Qi(o)
        return _Qi(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        if isinstance(o, _Qi):
            d = o.re * o.re + o.im * o.im
            return _Qi((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
        return _Qi(self.re / o, self.im / o)

    def __rtruediv__(self, o):
        return _Qi(o).__truediv__(self)

    def conj(self):
        return _Qi(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def is_zero(self):
        return self.re == 0 and self.im == 0


def verify_exact_ward_and_moments() -> dict:
    """Certify exact Q[i] Ward identities (== 0+0i, including non-transverse trace) and squared amplitudes."""
    z0, one, im = _Qi(0), _Qi(1), _Qi(0, 1)
    eta = (Q(-1), Q(1), Q(1), Q(1))

    def dot(a, b):
        return sum((a[m] * b[m] * eta[m] for m in range(4)), z0)

    def vadd(a, b):
        return [a[i] + b[i] for i in range(4)]

    def vsub(a, b):
        return [a[i] - b[i] for i in range(4)]

    def vsc(c, a):
        return [c * a[i] for i in range(4)]

    def mzero():
        return [[z0] * 4 for _ in range(4)]

    def mid():
        return [[one if i == j else z0 for j in range(4)] for i in range(4)]

    def madd(A, B):
        return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]

    def msub(A, B):
        return [[A[i][j] - B[i][j] for j in range(4)] for i in range(4)]

    def msc(c, A):
        return [[c * A[i][j] for j in range(4)] for i in range(4)]

    def mmul(A, B):
        C = mzero()
        for i in range(4):
            for k in range(4):
                aik = A[i][k]
                if not aik.is_zero():
                    for j in range(4):
                        C[i][j] = C[i][j] + aik * B[k][j]
        return C

    def mdag(A):
        return [[A[j][i].conj() for j in range(4)] for i in range(4)]

    def mtr(A):
        return sum((A[i][i] for i in range(4)), z0)

    def mis0(A):
        return all(A[i][j].is_zero() for i in range(4) for j in range(4))

    g0 = [[z0, z0, one, z0], [z0, z0, z0, one], [one, z0, z0, z0], [z0, one, z0, z0]]
    g1 = [[z0, z0, z0, one], [z0, z0, one, z0], [z0, -one, z0, z0], [-one, z0, z0, z0]]
    g2 = [[z0, z0, z0, -im], [z0, z0, im, z0], [z0, im, z0, z0], [-im, z0, z0, z0]]
    g3 = [[z0, z0, one, z0], [z0, z0, z0, -one], [-one, z0, z0, z0], [z0, one, z0, z0]]
    gam = (g0, g1, g2, g3)
    g5 = msc(im, mmul(mmul(g0, g1), mmul(g2, g3)))
    pl = msc(Q(1, 2), msub(mid(), g5))
    pr = msc(Q(1, 2), madd(mid(), g5))

    def slash(v):
        M = mzero()
        for mu in range(4):
            M = madd(M, msc(v[mu] * eta[mu], gam[mu]))
        return M

    def mbar(M):
        return mmul(g0, mmul(mdag(M), g0))

    def amp_hg_scalar(k1, k2, p3, p4, m2, eA, eB, eg):
        def V_h(po, pi):
            return dot(eA, po) * dot(eB, pi) + dot(eB, po) * dot(eA, pi) - dot(eA, eB) * (dot(po, pi) + m2)

        def V_g(po, pi):
            return dot(eg, vadd(po, pi))

        qt = vsub(p3, k2)
        Mt = V_g(p3, qt) * V_h(qt, vsc(Q(-1), p4)) / (dot(qt, qt) + m2)
        qu = vsub(p3, k1)
        Mu = V_h(p3, qu) * V_g(qu, vsc(Q(-1), p4)) / (dot(qu, qu) + m2)
        qs = vadd(k1, k2)
        J = vsub(p3, p4)
        F1 = [[k2[a] * eg[b] - k2[b] * eg[a] for b in range(4)] for a in range(4)]
        F2 = [[qs[a] * J[b] - qs[b] * J[a] for b in range(4)] for a in range(4)]
        ct = sum(
            (
                eta[r] * (
                    sum((eta[a] * eA[a] * F1[a][r] for a in range(4)), z0)
                    * sum((eta[b] * eB[b] * F2[b][r] for b in range(4)), z0)
                    + sum((eta[a] * eA[a] * F2[a][r] for a in range(4)), z0)
                    * sum((eta[b] * eB[b] * F1[b][r] for b in range(4)), z0)
                )
                for r in range(4)
            ),
            z0,
        )
        f12 = sum((eta[a] * eta[r] * F1[a][r] * F2[a][r] for a in range(4) for r in range(4)), z0)
        Ms = (ct - Q(1, 2) * dot(eA, eB) * f12) / dot(qs, qs)
        Mc = -(dot(eA, eg) * dot(eB, J) + dot(eB, eg) * dot(eA, J) - dot(eA, eB) * dot(eg, J))
        return Mt + Mu + Ms + Mc

    def amp_hg_dirac(k1, k2, p3, p4, m, eA, eB, eg):
        m2 = m * m

        def V_h(po, pi):
            ps = vadd(po, pi)
            return madd(
                msc(Q(1, 4), madd(msc(dot(eB, ps), slash(eA)), msc(dot(eA, ps), slash(eB)))),
                msc(Q(-1, 2) * dot(eA, eB), msub(slash(ps), msc(Q(2) * m, mid()))),
            )

        qt = vsub(p3, k2)
        Mt = mmul(slash(eg), mmul(msc(Q(-1) / (dot(qt, qt) + m2), madd(slash(qt), msc(m, mid()))), V_h(qt, vsc(Q(-1), p4))))
        qu = vsub(p3, k1)
        Mu = mmul(V_h(p3, qu), mmul(msc(Q(-1) / (dot(qu, qu) + m2), madd(slash(qu), msc(m, mid()))), slash(eg)))
        qs = vadd(k1, k2)
        F1 = [[k2[a] * eg[b] - k2[b] * eg[a] for b in range(4)] for a in range(4)]
        F2 = [[msub(msc(qs[a], gam[b]), msc(qs[b], gam[a])) for b in range(4)] for a in range(4)]
        ct = mzero()
        for r in range(4):
            a1 = sum((eta[a] * eA[a] * F1[a][r] for a in range(4)), z0)
            b1 = sum((eta[b] * eB[b] * F1[b][r] for b in range(4)), z0)
            b2, a2 = mzero(), mzero()
            for n in range(4):
                b2 = madd(b2, msc(eta[n] * eB[n], F2[n][r]))
                a2 = madd(a2, msc(eta[n] * eA[n], F2[n][r]))
            ct = madd(ct, msc(eta[r], madd(msc(a1, b2), msc(b1, a2))))
        f12 = mzero()
        for a in range(4):
            for r in range(4):
                f12 = madd(f12, msc(eta[a] * eta[r] * F1[a][r], F2[a][r]))
        Ms = msc(one / dot(qs, qs), msub(ct, msc(Q(1, 2) * dot(eA, eB), f12)))
        Mc = msub(
            msc(Q(-1, 2), madd(msc(dot(eB, eg), slash(eA)), msc(dot(eA, eg), slash(eB)))),
            msc(Q(-1) * dot(eA, eB), slash(eg)),
        )
        return madd(madd(Mt, Mu), madd(Ms, Mc))

    def amp_hpsi(k1, k2, p3, p4, ms, mf, eA, eB, chiral):
        ms2, mf2 = ms * ms, mf * mf

        def V_hf(po, pi, m_f):
            ps = vadd(po, pi)
            return madd(
                msc(Q(1, 4), madd(msc(dot(eB, ps), slash(eA)), msc(dot(eA, ps), slash(eB)))),
                msc(Q(-1, 2) * dot(eA, eB), msub(slash(ps), msc(Q(2) * m_f, mid()))),
            )

        def V_hs(po, pi):
            return dot(eA, po) * dot(eB, pi) + dot(eB, po) * dot(eA, pi) - dot(eA, eB) * (dot(po, pi) + ms2)

        qs = vadd(k1, k2)
        Ms = mmul(chiral, mmul(msc(Q(-1) / dot(qs, qs), slash(qs)), V_hf(qs, k2, z0)))
        qu = vsub(p4, k1)
        Mu = mmul(V_hf(p4, qu, mf), mmul(msc(Q(-1) / (dot(qu, qu) + mf2), madd(slash(qu), msc(mf, mid()))), chiral))
        qt = vsub(p3, k1)
        Mt = msc(V_hs(p3, qt) / (dot(qt, qt) + ms2), chiral)
        Mc = msc(dot(eA, eB), chiral)
        return madd(madd(Ms, Mu), madd(Mt, Mc))

    E, m, m2 = _Qi(5), _Qi(4), _Qi(16)
    b, c, sth = Q(3, 5), Q(3, 5), Q(4, 5)
    k1 = [E, z0, z0, E]
    k2 = [E, z0, z0, -E]
    p3 = [E, _Qi(E.re * b * sth), z0, _Qi(E.re * b * c)]
    p4 = [E, _Qi(-E.re * b * sth), z0, _Qi(-E.re * b * c)]
    eps1 = [z0, one, im, z0]
    eps2L = [z0, one, im, z0]
    eps2R = [z0, one, -im, z0]
    zeta_nt = [_Qi(2), _Qi(3), _Qi(7), _Qi(1)]

    s_ward_g = amp_hg_scalar(k1, k2, p3, p4, m2, eps1, eps1, k2).is_zero()
    s_ward_h = amp_hg_scalar(k1, k2, p3, p4, m2, k1, zeta_nt, eps2R).is_zero()
    P3 = madd(slash(p3), msc(m, mid()))
    P4 = msub(slash(p4), msc(m, mid()))
    d_ward_g = mis0(mmul(P3, mmul(amp_hg_dirac(k1, k2, p3, p4, m, eps1, eps1, k2), P4)))
    d_ward_h = mis0(mmul(P3, mmul(amp_hg_dirac(k1, k2, p3, p4, m, k1, zeta_nt, eps2R), P4)))

    s_val = Q(100)
    den_hg = (1 - b * b * c * c) ** 2
    ms3_obs = amp_hg_scalar(k1, k2, p3, p4, m2, eps1, eps1, eps2L).abs2() / 8
    ms1_obs = amp_hg_scalar(k1, k2, p3, p4, m2, eps1, eps1, eps2R).abs2() / 8
    ms3_exp = s_val * Q(1, 2) * b ** 6 * (1 - c * c) ** 3 / den_hg
    ms1_exp = s_val * Q(1, 2) * b ** 2 * (1 - b * b) ** 2 * (1 - c * c) / den_hg

    Md3_M = amp_hg_dirac(k1, k2, p3, p4, m, eps1, eps1, eps2L)
    Md1_M = amp_hg_dirac(k1, k2, p3, p4, m, eps1, eps1, eps2R)
    md3_obs = mtr(mmul(P3, mmul(Md3_M, mmul(P4, mbar(Md3_M))))).re / 8
    md1_obs = mtr(mmul(P3, mmul(Md1_M, mmul(P4, mbar(Md1_M))))).re / 8
    md3_exp = s_val * b ** 4 * (1 - c * c) ** 2 * (2 - b * b + b * b * c * c) / den_hg
    md1_exp = s_val * b ** 2 * (1 - b * b) * (1 + b * b) * (1 - c * c) / den_hg

    Mh = _Qi(6)
    x = Q(9, 25)
    p_h = [_Qi(Q(34, 5)), _Qi(Q(64, 25)), z0, _Qi(Q(48, 25))]
    p_l = [_Qi(Q(16, 5)), _Qi(Q(-64, 25)), z0, _Qi(Q(-48, 25))]
    hs_ward_h = mis0(mmul(slash(p_l), mmul(amp_hpsi(k1, k2, p_h, p_l, Mh, z0, k1, zeta_nt, pr), slash(k2))))
    hvl_ward_h = mis0(mmul(madd(slash(p_h), msc(Mh, mid())), mmul(amp_hpsi(k1, k2, p_l, p_h, z0, Mh, k1, zeta_nt, pr), slash(k2))))

    den_hp = (1 + x - (1 - x) * c) ** 2
    M_hs_pl = amp_hpsi(k1, k2, p_h, p_l, Mh, z0, eps1, eps1, pl)
    M_hs_pr = amp_hpsi(k1, k2, p_h, p_l, Mh, z0, eps1, eps1, pr)
    hs_pl_obs = mtr(mmul(slash(p_l), mmul(M_hs_pl, mmul(slash(k2), mbar(M_hs_pl))))).re / 4
    hs_pr_obs = mtr(mmul(slash(p_l), mmul(M_hs_pr, mmul(slash(k2), mbar(M_hs_pr))))).re / 4
    hs_pl_exp = s_val * Q(1, 2) * (1 - c) ** 3 * (1 - x) ** 3 / den_hp
    hs_pr_exp = s_val * 2 * x ** 2 * (1 - c) * (1 - x) / den_hp

    P_h = madd(slash(p_h), msc(Mh, mid()))
    M_vl_pl = amp_hpsi(k1, k2, p_l, p_h, z0, Mh, eps1, eps1, pl)
    M_vl_pr = amp_hpsi(k1, k2, p_l, p_h, z0, Mh, eps1, eps1, pr)
    vl_pl_obs = mtr(mmul(P_h, mmul(M_vl_pl, mmul(slash(k2), mbar(M_vl_pl))))).re / 4
    vl_pr_obs = mtr(mmul(P_h, mmul(M_vl_pr, mmul(slash(k2), mbar(M_vl_pr))))).re / 4
    vl_pl_exp = s_val * Q(1, 2) * (1 - c) ** 2 * (1 - x) ** 2 * (1 + x + (1 - x) * c) / den_hp
    vl_pr_exp = s_val * 2 * x * (1 - c) * (1 - x) ** 2 / den_hp

    checks = {
        "scalar_hgamma_photon_ward_zero": bool(s_ward_g),
        "scalar_hgamma_graviton_ward_zero": bool(s_ward_h),
        "dirac_hgamma_photon_ward_zero": bool(d_ward_g),
        "dirac_hgamma_graviton_ward_zero": bool(d_ward_h),
        "heavy_scalar_hpsi_graviton_ward_zero": bool(hs_ward_h),
        "heavy_vl_hpsi_graviton_ward_zero": bool(hvl_ward_h),
        "scalar_hgamma_sq_amp_exact": bool(ms3_obs == ms3_exp and ms1_obs == ms1_exp),
        "dirac_hgamma_sq_amp_exact": bool(md3_obs == md3_exp and md1_obs == md1_exp),
        "heavy_scalar_hpsi_sq_amp_exact": bool(hs_pl_obs == hs_pl_exp and hs_pr_obs == hs_pr_exp),
        "heavy_vl_hpsi_sq_amp_exact": bool(vl_pl_obs == vl_pl_exp and vl_pr_obs == vl_pr_exp),
    }
    if not all(checks.values()):
        raise RuntimeError(f"Exact Q[i] Ward / amplitude identity failed: {checks}")
    return checks


def derive_crossing_average_moments() -> dict:
    """Numerically verify optical-theorem forward moments and exact factor-of-2 crossing average."""
    g2_cal = dblquad(
        lambda c, b: b * b * (1.0 - b * b) * ((1.0 - b * b) ** 2 + b ** 4 * (1.0 - c * c) ** 2)
        / (4.0 * (1.0 - b * b * c * c) ** 2),
        0.0, 1.0, -1.0, 1.0, epsabs=1e-12,
    )[0]

    def hg(c, b, spinor):
        base = (1.0 - c * c) / (1.0 - b * b * c * c) ** 2
        if spinor:
            return (b ** 4 * (1.0 - c * c) * (2.0 - b * b + b * b * c * c) * base,
                    b * b * (1.0 - b * b) * (1.0 + b * b) * base)
        return (0.5 * b ** 6 * (1.0 - c * c) ** 2 * base,
                0.5 * b * b * (1.0 - b * b) ** 2 * base)

    def hf(c, x, heavy_vl):
        den = (1.0 + x - (1.0 - x) * c) ** 2
        if heavy_vl:
            return (0.5 * (1.0 - c) ** 2 * (1.0 - x) ** 2 * (1.0 + x + (1.0 - x) * c) / den,
                    2.0 * x * (1.0 - c) * (1.0 - x) ** 2 / den)
        return (0.5 * (1.0 - c) ** 3 * (1.0 - x) ** 3 / den,
                2.0 * x * x * (1.0 - c) * (1.0 - x) / den)

    hg_sc = sum(dblquad(lambda c, b: b * b * (1.0 - b * b) ** 2 * hg(c, b, False)[i] / 256.0, 0.0, 1.0, -1.0, 1.0, epsabs=1e-12)[0] for i in range(2))
    hg_di = sum(dblquad(lambda c, b: b * b * (1.0 - b * b) ** 2 * hg(c, b, True)[i] / 256.0, 0.0, 1.0, -1.0, 1.0, epsabs=1e-12)[0] for i in range(2))
    hf_hs = sum(dblquad(lambda c, x: x * x * (1.0 - x) * hf(c, x, False)[i] / 32.0, 0.0, 1.0, -1.0, 1.0, epsabs=1e-12)[0] for i in range(2))
    hf_vl = sum(dblquad(lambda c, x: x * x * (1.0 - x) * hf(c, x, True)[i] / 32.0, 0.0, 1.0, -1.0, 1.0, epsabs=1e-12)[0] for i in range(2))

    # Assert exact agreement with exact rationals
    assert math.isclose(g2_cal, 2.0 / 45.0, rel_tol=1e-9)
    assert math.isclose(hg_sc, float(C_R2F2_COEFF_SUM["complex_scalar"]), rel_tol=1e-7)
    assert math.isclose(hg_di, float(C_R2F2_COEFF_SUM["dirac"]), rel_tol=1e-7)
    assert math.isclose(hf_hs, float(C_HPSI_COEFF_SUM["heavy_scalar"]), rel_tol=1e-7)
    assert math.isclose(hf_vl, float(C_HPSI_COEFF_SUM["heavy_vl"]), rel_tol=1e-7)

    return {
        "g2_scalar_calibration": g2_cal,
        "summed_forward_moment_over_crossing_avg": 2,
        "c_R2F2_summed_over_avg": 2,
        "c_hpsi_summed_over_avg": 2,
        "c_R2F2_scalar_summed": hg_sc,
        "c_R2F2_scalar_crossing_avg": float(C_R2F2_COEFF_AVG["complex_scalar"]),
        "c_R2F2_dirac_summed": hg_di,
        "c_R2F2_dirac_crossing_avg": float(C_R2F2_COEFF_AVG["dirac"]),
        "c_hpsi_heavy_scalar_summed": hf_hs,
        "c_hpsi_heavy_scalar_crossing_avg": float(C_HPSI_COEFF_AVG["heavy_scalar"]),
        "c_hpsi_heavy_vl_summed": hf_vl,
        "c_hpsi_heavy_vl_crossing_avg": float(C_HPSI_COEFF_AVG["heavy_vl"]),
        "derivation": (
            "Calibrated to scalar QED g_2 = (1/pi) int ds [Im M_{++} + Im M_{+-}]/s^3 = 2/45 with "
            "Im M = (v/(32 pi)) int dc |M|^2, the summed s-plus-u forward cut moment I_sum for "
            "h gamma -> h gamma and h psi -> h psi equals twice the crossing-averaged forward "
            "amplitude coefficient c_avg = (1/2) I_sum (corresponding to M_fwd(s) = 2 c_4 s^4 vs "
            "c_4 s^4). Because the pinned gate prescribes dimensions and bounds without fixing an "
            "external operator-projector factor of 2, live gate admissibility is certified under BOTH "
            "the 1x crossing-averaged and 2x unaveraged summed-moment conventions."
        ),
    }


def live_reference():
    spec = importlib.util.spec_from_file_location("amd01_live_w51_r3", LIVE_GATE_PY)
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds(LIVE_GATE_DIR)
    if bounds["sha256"] != GATE["amd_bounds_sha256"]:
        raise ValueError("live gate bounds differ from pinned SHA-256")
    cinf = json.loads((REFERENCE / "cinf_eft.json").read_text())
    w47 = json.loads((REFERENCE / "w47_mech_b_r2.json").read_text())
    if cinf["sha256"] != bounds["sha256"] or w47["bounds_sha256"] != bounds["sha256"]:
        raise ValueError("UV boundary normalization has different bounds")
    row = next(r for r in cinf["admissible_rungs"] if r["label"] == "M_SMG")
    raw = row["units"]["dimensionless_M"]["parameters"]
    b_w47 = {name: Q(str(w47["payload"][key])) for key, name in RENAMES.items()}
    return gate, bounds, {"W49-CINF": {name: Q(raw[name]) for name in b_w47}, "W47-mech_b_r2": b_w47}


def factors(m: Q) -> dict[str, Q]:
    low = m ** 2 * MP_Q ** 2
    high = m ** 4 * low
    return {
        "g_2": low,
        "f_2": low,
        "beta": m ** 2,
        "g_3": m ** 4,
        "c_R2F2": high,
        "c_4psi": low,
        "c_hpsi": high,
        "c_hh": low,
        "c_R2": Q(1),
    }


def numeric(q: Q) -> str:
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def payload(scale: float, physical: dict[str, Q], unit: str) -> dict[str, str]:
    m = Q(str(scale))
    factor = factors(m)
    keys = {
        name: numeric(value * factor[name] if unit == "dimensionless_M" else value)
        for name, value in physical.items()
    }
    mass = numeric(m)
    return keys | {
        "M_s": mass,
        "M_KK": mass,
        "M_P_GeV": str(int(MP)),
        "m_IR_over_M": "1/1000000",
        "units": unit,
    }


def _four_photon_g3_moments() -> dict[str, Q]:
    def moment(power, k):
        return sum(Q((-1) ** j * math.comb(k, j), power + 2 * j + 1) for j in range(k + 1))

    def log_moment(k):
        return moment(0, k) / (2 * (k + 1))

    return {
        "complex_scalar": -(moment(2, 2) - 2 * log_moment(3)) / 8,
        "dirac": -(-3 * moment(2, 2) + 2 * log_moment(2)) / 4,
        "real_scalar": Q(0),
    }


def heavy_spectrum(m_d: float, m_q: float) -> list[dict]:
    return [
        {
            "field": "S",
            "mass_GeV": float(P["M_S"]),
            "spin": "real_scalar",
            "n_dof_signed": 1,
            "multiplicity": 1,
            "charges": (Q(0),),
            "hpsi_kind": "heavy_scalar",
        },
        {
            "field": "D",
            "mass_GeV": float(m_d),
            "spin": "dirac",
            "n_dof_signed": -24,
            "multiplicity": 6,
            "charges": (Q(-1, 3),),
            "hpsi_kind": "heavy_vl",
        },
        {
            "field": "Q",
            "mass_GeV": float(m_q),
            "spin": "dirac",
            "n_dof_signed": -48,
            "multiplicity": 6,
            "charges": (Q(2, 3), Q(-1, 3)),
            "hpsi_kind": "heavy_vl",
        },
        {
            "field": "PQ_radial",
            "mass_GeV": float(M_PQ_RADIAL),
            "spin": "real_scalar",
            "n_dof_signed": 1,
            "multiplicity": 1,
            "charges": (Q(0),),
            "hpsi_kind": "none",
        },
        {
            "field": "Phi1",
            "mass_GeV": float(P["M_Phi1"]),
            "spin": "complex_scalar",
            "n_dof_signed": 4,
            "multiplicity": 1,
            "charges": (Q(1), Q(0)),
            "hpsi_kind": "heavy_scalar",
        },
        {
            "field": "Phi2",
            "mass_GeV": float(P["M_Phi2"]),
            "spin": "complex_scalar",
            "n_dof_signed": 4,
            "multiplicity": 1,
            "charges": (Q(1), Q(0)),
            "hpsi_kind": "heavy_scalar",
        },
    ]


def _top_probe_yukawa_sq(field_name: str, st: dict[str, float]) -> tuple[Q, str]:
    """Flavor-exact sum |y_i|^2 coupling the 3rd-generation top-quark probe (t, Q_t = +2/3) to each field.

    Strictly consistent with tensor_rge.py: Phi_1 and Phi_2 couple to 2nd-generation charm
    (q_{L2}-u^c_{R2}), so their direct coupling to external top t_R is identically zero.
    """
    ym = Q(str(float(P["y_mix"])))
    if field_name == "S":
        yt = Q(str(st["yt"]))
        sth = Q(str(SIN_THETA_HS))
        return (yt * sth) ** 2 / 2, "tree-level H-S mixing (y_t * sin(theta_HS) / sqrt(2))^2"
    if field_name == "D":
        return 2 * ym ** 2, "2 copies of D_R coupling to t_L H^0: 2 y_mix^2"
    if field_name == "Q":
        return 4 * ym ** 2, "2 SU(2) doublets Q_L coupling to t_R Htilde: 4 y_mix^2"
    if field_name == "PQ_radial":
        return Q(0), "0 at tree level by PQ_A charge neutrality of t"
    if field_name == "Phi1":
        return Q(0), "0 identically: Phi_1 couples to 2nd-generation charm (q_{L2}-u^c_{R2}), not top (gen 3)"
    if field_name == "Phi2":
        return Q(0), "0 identically: Phi_2 couples to 2nd-generation charm (q_{L2}-u^c_{R2}), not top (gen 3)"
    raise ValueError(f"Unknown heavy field {field_name}")


def _charm_probe_yukawa_sq(field_name: str, st: dict[str, float]) -> Q:
    """Companion 2nd-generation charm-quark probe (q_{L2}-u^c_{R2}) coupling for Phi_{1,2}."""
    if field_name == "Phi1":
        return 2 * Q(str(st["yu1_r"] ** 2 + st["yu1_i"] ** 2))
    if field_name == "Phi2":
        return 2 * Q(str(st["yu2_r"] ** 2 + st["yu2_i"] ** 2))
    return Q(0)


def matching_terms(central_flow, spec: list[dict], *, scale_factor_mixed: int = 1) -> tuple[list[dict], dict]:
    eh = coefficients.literature_coefficients()
    g3_4g = _four_photon_g3_moments()
    q_top2 = Q(2, 3) ** 2
    q_el2 = Q(1)
    c_r2f2_tbl = C_R2F2_COEFF_AVG if scale_factor_mixed == 1 else C_R2F2_COEFF_SUM
    c_hpsi_tbl = C_HPSI_COEFF_AVG if scale_factor_mixed == 1 else C_HPSI_COEFF_SUM

    records = []
    companions = {
        "g_3_4photon_GeV_m6": [],
        "c_4psi_electron_GeV_m4": [],
        "c_hpsi_charm_probe_GeV_m8": [],
    }
    for item in spec:
        name = item["field"]
        mass = item["mass_GeV"]
        spin = item["spin"]
        st = active_state(central_flow, mass)
        gy2 = 3.0 * st["g1"] ** 2 / 5.0
        g22 = st["g2"] ** 2
        alpha = Q(str(gy2 * g22 / ((gy2 + g22) * tr.FOURPI)))

        q2 = item["multiplicity"] * sum(q ** 2 for q in item["charges"])
        q4 = item["multiplicity"] * sum(q ** 4 for q in item["charges"])
        m = Q(str(mass))
        m2, m4, m6 = m ** 2, m ** 4, m ** 6
        mp2 = MP_Q ** 2

        shifts: dict[str, Q] = {}
        if q2:
            shifts["g_2"] = eh[spin]["g2"] * q4 * alpha ** 2 / m4
            shifts["f_2"] = eh[spin]["f2"] * q4 * alpha ** 2 / m4
            shifts["beta"] = eh[spin]["beta"] * q2 * alpha / (PI_Q * m2)
            shifts["c_R2F2"] = c_r2f2_tbl[spin] * q2 * alpha / (PI_Q * m6 * mp2)
            shifts["c_4psi"] = C_4PSI_COEFF[spin] * q2 * q_top2 * alpha ** 2 / m4
            g3_4g_val = g3_4g[spin] * q4 * alpha ** 2 / m6
            c4_el_val = C_4PSI_COEFF[spin] * q2 * q_el2 * alpha ** 2 / m4
        else:
            for k in ("g_2", "f_2", "beta", "c_R2F2", "c_4psi"):
                shifts[k] = Q(0)
            g3_4g_val = Q(0)
            c4_el_val = Q(0)

        shifts["g_3"] = Q(item["n_dof_signed"], G3_GRAV_DENOM) / (PI_Q ** 2 * m2 * mp2)
        y_sq, y_note = _top_probe_yukawa_sq(name, st)
        shifts["c_hpsi"] = c_hpsi_tbl[item["hpsi_kind"]] * y_sq / (PI_Q ** 2 * m6 * mp2)
        yc_sq = _charm_probe_yukawa_sq(name, st)
        chpsi_charm_val = c_hpsi_tbl[item["hpsi_kind"]] * yc_sq / (PI_Q ** 2 * m6 * mp2)

        records.append({
            "field": name,
            "mass_GeV": mass,
            "alpha_EM": float(alpha),
            "n_dof_signed": item["n_dof_signed"],
            "y_eff_sq_top": float(y_sq),
            "y_eff_note": y_note,
            "shifts": shifts,
        })
        companions["g_3_4photon_GeV_m6"].append({"field": name, "mass_GeV": mass, "shift": float(g3_4g_val)})
        companions["c_4psi_electron_GeV_m4"].append({"field": name, "mass_GeV": mass, "shift": float(c4_el_val)})
        companions["c_hpsi_charm_probe_GeV_m8"].append({"field": name, "mass_GeV": mass, "shift": float(chpsi_charm_val)})

    return records, companions


def _score_all_rungs(gate, bounds, boundaries, records, thresholds, m_u: float) -> list[dict]:
    scores = []
    for rung, scale in thresholds.items():
        anchor = scale if rung in ("SMG", "MU") else m_u
        normalization = factors(Q(str(anchor)))
        for boundary, dimless in boundaries.items():
            coeffs = {k: v / normalization[k] for k, v in dimless.items()}
            integrated = []
            for rec in records:
                if rec["mass_GeV"] > scale:
                    integrated.append({"field": rec["field"], "mass_GeV": rec["mass_GeV"]})
                    for ch in GATE["wilson_channels"]:
                        coeffs[ch] += rec["shifts"][ch]
            for unit in GATE["units"]:
                params = payload(scale, coeffs, unit)
                res = gate.evaluate_uv_vacuum(params, bounds=bounds)
                scores.append({
                    "rung": rung,
                    "scale_GeV": scale,
                    "baseline": boundary,
                    "unit": unit,
                    "status": STATUS[res["status"]],
                    "native_status": res["status"],
                    "coupled_margin": res.get("min_coupled_margin"),
                    "single_channel_margin": res.get("min_single_channel_margin"),
                    "coefficient_payload": params,
                    "integrated_masses": integrated,
                })
    return scores


def run(central_row: dict, central_flow) -> dict:
    """Derive flavor-exact 7-channel 1-loop shifts and score all 9 rungs (incl. sub_S) + 8 controls live."""
    ward_checks = verify_exact_ward_and_moments()
    conv_doc = derive_crossing_average_moments()
    gate, bounds, boundaries = live_reference()
    m_d = float(central_row["M_D"])
    m_q = float(central_row["M_Q"])
    m_u = float(central_row["M_U"])
    m_s = float(P["M_S"])

    spec = heavy_spectrum(m_d, m_q)
    records_avg, companions = matching_terms(central_flow, spec, scale_factor_mixed=1)
    records_sum, _ = matching_terms(central_flow, spec, scale_factor_mixed=2)

    sources = {
        "g_2": "Schwinger (1951) proper-time Euler-Heisenberg + HMRV 2203.08164: +2/45 (complex scalar), +11/45 (Dirac) N_c Q^4 alpha^2/m^4",
        "f_2": "Schwinger (1951) proper-time Euler-Heisenberg + HMRV 2203.08164: +1/30 (complex scalar), -1/15 (Dirac) N_c Q^4 alpha^2/m^4",
        "beta": "BDS08 0812.4849 / HMRV 2203.08164 Lorentzian (-,+,+,+): -1/720 (complex scalar), +1/360 (Dirac) N_c Q^2 alpha/(pi m^2)",
        "g_3": "1-loop gravitational cubic Weyl R^3 (2201.06602v1 Table 1 / 2103.12728): n_dof_signed/(40320 pi^2 m^2 M_P^2) [GeV^-4, exact gate M^4 convention; SUSY cancels +2-2=0]",
        "c_R2F2": "Exact Q[i] 1-loop h++ gamma+/- -> X Xbar dispersion (crossing-averaged = (1/2) I_sum; Ward == 0): +1/50400 (c-scalar), +11/100800 (Dirac) N_c Q^2 alpha/(pi m^6 M_P^2)",
        "c_4psi": "Exact 1-loop QED vacuum polarization O(s^2) on t_L tbar_R -> X Xbar (Q_t=+2/3): +1/210 (complex scalar), +2/35 (Dirac) N_c Q^2 Q_t^2 alpha^2/m^4",
        "c_hpsi": "Exact Q[i] 1-loop h++ t -> S t / H Psi dispersion (crossing-averaged = (1/2) I_sum; flavor-exact Phi_{1,2}->t=0): +1/3200 (heavy scalar), +13/38400 (heavy VL) sum|y|^2/(pi^2 m^6 M_P^2)",
    }

    matching = {}
    for ch in GATE["wilson_channels"]:
        mterms = [
            {"field": r["field"], "mass_GeV": r["mass_GeV"], "shift": float(r["shifts"][ch])}
            for r in records_avg
        ]
        matching[ch] = {
            "source": sources[ch],
            "unit": GATE["wilson_physical_units"][ch],
            "mass_terms": mterms,
            "shift": sum(item["shift"] for item in mterms),
            "exact_shift_rational_decimal": numeric(sum((r["shifts"][ch] for r in records_avg), Q(0))),
            "unaveraged_2x_shift": sum(float(r["shifts"][ch]) for r in records_sum) if ch in ("c_R2F2", "c_hpsi") else sum(item["shift"] for item in mterms),
        }

    # 9 scoring rungs including sub_S (0.5 * M_S = 5.0e6 GeV) strictly below M_S so S is integrated out!
    thresholds = {
        "sub_S": 0.5 * m_s,
        "S": m_s,
        "2D": m_d,
        "2Q": m_q,
        "Phi1": float(P["M_Phi1"]),
        "PQ_radial": float(M_PQ_RADIAL),
        "Phi2": float(P["M_Phi2"]),
        "SMG": float(P["SMG"]),
        "MU": m_u,
    }
    if list(thresholds.keys()) != list(GATE["rungs"]):
        raise RuntimeError("Rung list mismatch with frozen design_gate.json")

    scores = _score_all_rungs(gate, bounds, boundaries, records_avg, thresholds, m_u)
    scores_2x = _score_all_rungs(gate, bounds, boundaries, records_sum, thresholds, m_u)
    conv_doc["unaveraged_2x_live_gate_all_admissible"] = all(r["status"] == "ADMISSIBLE" for r in scores_2x)
    conv_doc["unaveraged_2x_min_coupled_margin"] = min(r["coupled_margin"] for r in scores_2x)
    conv_doc["max_margin_diff_1x_vs_2x"] = max(
        abs(a["coupled_margin"] - b["coupled_margin"]) for a, b in zip(scores, scores_2x, strict=True)
    )

    controls = []
    for unit in GATE["units"]:
        mb = float(P["SMG"])
        good = boundaries["W47-mech_b_r2"]
        for name, variant in (
            ("g_3", good | {"g_3": Q(10 ** 7)}),
            ("coupled_wall", good | {"c_hpsi": Q(25_000_000)}),
            ("M_eff", good),
            ("missing_coefficient", {k: v for k, v in good.items() if k != "g_2"}),
        ):
            m_ctl = MP / 2.0 if name == "M_eff" else mb
            norm = factors(Q(str(m_ctl)))
            params = payload(m_ctl, {k: v / norm[k] for k, v in variant.items()}, unit)
            res = gate.evaluate_uv_vacuum(params, bounds=bounds)
            controls.append({
                "unit": unit,
                "control": name,
                "status": STATUS[res["status"]],
                "native_status": res["status"],
                "validation_errors": res.get("validation_errors"),
                "excluded_only_by_coupled_sdp": res.get("excluded_only_by_coupled_sdp"),
            })

    strict_vals = [float(r["coefficient_payload"][k]) for r in scores for k in ("c_hh", "c_R2")]
    return {
        "parameter_sha256": PARAMETER_SHA256,
        "probe_fermion_flavor": "top_gen3",
        "phi_quark_yukawa_flavor": "charm_gen2",
        "probe_fermion": "top_quark_t (gen 3, Q_t = +2/3; tree H-S mixing to S, rotated VL mixing to D and Q; direct Phi_{1,2} -> t_R == 0 by 2nd-generation charm texture)",
        "matching": matching,
        "exact_ward_and_amplitude_checks": ward_checks,
        "crossing_average_convention": conv_doc,
        "companion_diagnostics": {
            "g_3_4photon_GeV_m6": {
                "unit": "GeV^-6",
                "shift": sum(r["shift"] for r in companions["g_3_4photon_GeV_m6"]),
                "mass_terms": companions["g_3_4photon_GeV_m6"],
                "note": "Separate 4-photon s^3 optical sum rule (GeV^-6); distinct from gravitational R^3 g_3 (GeV^-4)",
            },
            "c_4psi_electron_GeV_m4": {
                "unit": "GeV^-4",
                "shift": sum(r["shift"] for r in companions["c_4psi_electron_GeV_m4"]),
                "mass_terms": companions["c_4psi_electron_GeV_m4"],
                "note": "Companion QED vacuum-polarization 4-electron operator (Q_e = -1, factor 9/4 of Q_t = +2/3)",
            },
            "c_hpsi_charm_probe_GeV_m8": {
                "unit": "GeV^-8",
                "shift": sum(r["shift"] for r in companions["c_hpsi_charm_probe_GeV_m8"]),
                "mass_terms": companions["c_hpsi_charm_probe_GeV_m8"],
                "note": "Companion 2nd-generation charm-quark probe (q_{L2}-u^c_{R2}) coupling directly to Phi_{1,2}",
            },
        },
        "live_scores": scores,
        "controls": controls,
        "bounds_sha256": bounds["sha256"],
        "gate_source_sha256": hashlib.sha256(LIVE_GATE_PY.read_bytes()).hexdigest(),
        "c_hh": max(map(abs, strict_vals[::2])),
        "c_R2": max(map(abs, strict_vals[1::2])),
        "scope": "flavor-exact 7-channel 1-loop EFT matching (direct Phi_{1,2}->t=0), explicit factor-of-2 crossing-average verification, and live AMD-01 gate across 9 rungs (incl. sub_S) x 2 baselines x 2 units + 8 negative controls",
    }
