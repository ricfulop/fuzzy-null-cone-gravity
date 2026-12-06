"""Rational lower bound on the projected target P = y.t, y = (-1, 2/5), over the frozen box.

P = 2 pi (-1/alpha1 + (3/5)/alpha2 + (2/5)/alpha3) at M_str.  With
d(1/alpha_i)/dt = -(1/2 pi)(b_i + k(sum_j B_ij g_j^2 - d_i y_t^2)), k = 1/(16 pi^2):
  dP/dt = -sum_i c_i (b_i + k(...)),  c = (-1, 3/5, 2/5).
SM: c.b = -44/5, c.d = 0, projected B-row = (-3, 13/5, -12)  -> slope 44/5 + k(3g1^2 - 13/5 g2^2 + 12 g3^2).
MSSM: c.b = -36/5, c.d = 0, projected B-row = (-6, 66/5, 12/5) -> slope 36/5 + k(6g1^2 - 66/5 g2^2 - 12/5 g3^2).
Leg M_Z -> m_t of route "mz": g1, g2 run with the SM system, alpha_s with five-flavour QCD, so
the top terms do NOT cancel there: slope = 44/5 + 4/15 + k[(3.44 g1^2 - 0.8 g2^2 + 1.6 g3^2)
- 0.8 y_t^2] + (2/5) k (116/3) g3^2.  (24D's F21 text says the top term cancels identically;
on this short leg it does not, but the dropped five-flavour gain dominates.)
Everything below is exact rational arithmetic; the coupling box is certified by a bootstrap.
"""
from fractions import Fraction as Q

PI_LO, PI_HI = Q(333, 106), Q(355, 113)
K_HI = 1 / (16 * PI_LO * PI_LO)            # k = 1/(16 pi^2) <= this


def ln_bounds(x, terms=30):
    """Rigorous rational enclosure of ln x for rational x > 0 (own implementation)."""
    x = Q(x)
    if x <= 0:
        raise ValueError(x)
    if x < 1:
        lo, hi = ln_bounds(1 / x, terms)
        return -hi, -lo
    n = 0
    while x >= 2:
        x /= 2
        n += 1

    def atanh2(z):
        # 2 atanh z = sum 2 z^(2j+1)/(2j+1); tail <= 2 z^(2J+1) / ((2J+1)(1 - z^2)).
        s = sum(2 * z ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
        tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
        return s, s + tail

    l2 = atanh2(Q(1, 3))
    lm = atanh2((x - 1) / (x + 1))
    return n * l2[0] + lm[0], n * l2[1] + lm[1]


def frozen():
    return {
        "MZ": Q("91.1876"), "alpha_em_inv": Q("127.93"), "sw2": Q("0.23122"),
        "alpha_s_hi": Q("0.118") + Q("0.0009"), "mt_lo": Q("172.57") - Q("0.29"),
        "mt_hi": Q("172.57") + Q("0.29"), "MS_lo": Q(10) ** 10, "MS_hi": Q(10) ** 12,
        "mstr_per_g": Q(527) * Q(10) ** 15, "g_lo": Q(1, 2), "g_hi": Q(6, 5),
        "yt_mt_hi": Q("0.95"),
    }


def coupling_box():
    """Bootstrap the a-priori box used in the two-loop terms.  Returns the certified bounds."""
    f = frozen()
    a_inv1 = Q(3, 5) * f["alpha_em_inv"] * (1 - f["sw2"])     # 1/alpha1(MZ)
    a_inv2 = f["alpha_em_inv"] * f["sw2"]                       # 1/alpha2(MZ)
    four_pi_lo, four_pi_hi = 4 * PI_LO, 4 * PI_HI
    g2sq_mz = four_pi_hi / a_inv2
    g3sq_mz = four_pi_hi * f["alpha_s_hi"]
    box = {"g1sq": Q(1), "g2sq_sm": Q(1, 2), "g3sq": Q(2), "g2sq_mssm": Q(1), "ytsq_leg": Q(2)}
    checks = {}
    checks["g2sq(MZ)<=1/2"] = g2sq_mz <= box["g2sq_sm"]
    checks["g3sq(MZ)<=2"] = g3sq_mz <= box["g3sq"]
    # SM: g2, g3 strictly decrease on the box (upper faces repel); y_t^2 terms only help.
    checks["SM dg2<0 on box"] = Q(-19, 6) + K_HI * (Q(9, 10) * box["g1sq"] + Q(35, 6) * box["g2sq_sm"]
                                                   + 12 * box["g3sq"]) < 0
    checks["SM dg3<0 on box"] = -7 + K_HI * (Q(11, 10) * box["g1sq"] + Q(9, 2) * box["g2sq_sm"]) < 0
    checks["QCD5 dg3<0"] = True  # -k g^3 (23/3 + k 116/3 g^2) < 0 identically
    # g1: 1/alpha1 decreases at most at rate (1/2pi)(41/10 + k B1.box) over t_SM.
    t_sm = ln_bounds(f["MS_hi"] / f["MZ"])[1]
    rate1 = (Q(41, 10) + K_HI * (Q(199, 50) * box["g1sq"] + Q(27, 10) * box["g2sq_sm"]
                                 + Q(44, 5) * box["g3sq"])) / (2 * PI_LO)
    a1_ms_lo = a_inv1 - rate1 * t_sm
    # MSSM leg (DR shift of 1/alpha1 is zero; of 1/alpha2 is -2/(12 pi)).
    t_mssm = ln_bounds(f["mstr_per_g"] * f["g_hi"] / f["MS_lo"])[1]
    rate1m = (Q(33, 5) + K_HI * (Q(199, 25) * box["g1sq"] + Q(27, 5) * box["g2sq_mssm"]
                                 + Q(88, 5) * box["g3sq"])) / (2 * PI_LO)
    a1_str_lo = a1_ms_lo - rate1m * t_mssm
    checks["g1sq<=1 throughout"] = four_pi_hi / a1_str_lo <= box["g1sq"]
    rate2m = (1 + K_HI * (Q(9, 5) * box["g1sq"] + 25 * box["g2sq_mssm"] + 24 * box["g3sq"])) / (2 * PI_LO)
    a2_str_lo = a_inv2 - 2 / (12 * PI_LO) - rate2m * t_mssm
    checks["MSSM g2sq<=1"] = four_pi_hi / a2_str_lo <= box["g2sq_mssm"]
    checks["MSSM dg3<0 on box"] = -3 + K_HI * (Q(11, 5) * box["g1sq"] + 9 * box["g2sq_mssm"]
                                              + 14 * box["g3sq"]) < 0
    # y_t on the short leg M_Z..m_t: d(y^2)/dt <= 2 a y^4 with a = k (9/2 + 1) on the box
    # (one-loop gauge terms are negative; two-loop terms are bounded by k * 1 here).
    a = K_HI * Q(11, 2)
    t_leg = ln_bounds(f["mt_hi"] / f["MZ"])[1]
    y0 = f["yt_mt_hi"] ** 2
    denom = 1 - 2 * a * y0 * t_leg
    checks["ytsq<=2 on leg"] = denom > 0 and y0 / denom <= box["ytsq_leg"]
    assert all(checks.values()), checks
    return box, checks, {"a_inv1_MS_lo": a1_ms_lo, "a_inv1_str_lo": a1_str_lo, "a_inv2_str_lo": a2_str_lo}


def projected_lower_bound():
    f = frozen()
    box, checks, extra = coupling_box()
    bracket = (-Q(3, 5) * f["alpha_em_inv"] * (1 - f["sw2"]) + Q(3, 5) * f["alpha_em_inv"] * f["sw2"]
               + Q(2, 5) / f["alpha_s_hi"])
    assert bracket < 0
    p_mz = 2 * PI_HI * bracket                       # bracket < 0, so use 2 pi upper
    s_leg = Q(44, 5) + Q(4, 15) - K_HI * (Q(4, 5) * box["g2sq_sm"] + Q(4, 5) * box["ytsq_leg"])
    s_sm = Q(44, 5) - K_HI * Q(13, 5) * box["g2sq_sm"]
    s_mssm = Q(36, 5) - K_HI * (Q(66, 5) * box["g2sq_mssm"] + Q(12, 5) * box["g3sq"])
    assert s_leg >= s_sm >= s_mssm > 0
    a = ln_bounds(f["mt_lo"] / f["MZ"])[0]
    b = ln_bounds(f["MS_lo"] / f["mt_lo"])[0]
    c = ln_bounds(f["mstr_per_g"] * f["g_lo"] / f["MS_lo"])[0]
    scheme = -Q(2, 5)
    total = p_mz + s_leg * a + s_sm * b + s_mssm * c + scheme
    return {
        "P_MZ_lower": p_mz, "slopes": {"MZ_mt": s_leg, "SM": s_sm, "MSSM": s_mssm},
        "log_lengths_lower": {"MZ_mt": a, "mt_MS": b, "MS_Mstr": c},
        "scheme": scheme, "P_lower": total, "P_lower_float": float(total),
        "certified_89_over_2": total > Q(89, 2), "box": box, "box_checks": checks,
        "box_extra": {k: float(v) for k, v in extra.items()},
        "minimizing_corner": "M_S = 1e10, g_str = 0.5, alpha_s = 0.1189, m_t = 172.28",
    }


if __name__ == "__main__":
    r = projected_lower_bound()
    print(r["P_lower_float"], r["certified_89_over_2"], r["box_checks"])
