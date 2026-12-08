"""Independent partial-wave blocks of the W45-FERMIONSCAT model (W46-XFERMIONSCAT audit).

Channel amplitudes are rebuilt from w46_amp (no audited-lane imports) and split as
T = m2 * A + m2^2 * B: the 'lin' part (pole, smeared UV, heterotic delta, contact terms) scales as m2 and
the 'box' part (f_box * v_smear) as m2^2 at fixed m_IR / M. Blocks follow the W45 layout
(p1_chiral_5channel_smatrix.py lines 1355-1464) with standard Wigner d-functions; the coupled-block
off-diagonal sign convention of W45 differs from the standard one only by a diagonal-sign congruence,
which leaves every eigenvalue unchanged.
"""
from __future__ import annotations

import math

import numpy as np

import w46_amp as A

N_ID, N_DIST, N_MIX = A.N_ID, A.N_DIST, A.N_MIX
MU2_OVER_M2 = A.M_IR_OVER_M ** 2

# exponents (s, |t|, |u|) of the prefactor magnitudes and the relative sign of each channel
PREF = {
    "lane": dict(A.PREFACTORS_LANE),
    "repaired": dict(A.PREFACTORS_LANE, **A.REPAIR),
    "repaired_naive_sign": dict(A.PREFACTORS_LANE, **A.REPAIR),
}
SIGN = {"lane": {}, "repaired": {"gg_to_psi_pm": -1.0}, "repaired_naive_sign": {}}

D_PAIRS = [(0, 0), (8, 8), (4, 4), (2, 2), (8, 4), (8, 2), (4, 2), (0, 8), (6, 6), (1, 1), (3, 3), (5, 5)]


def make_grid(alpha: float, level: int, near_ir: bool = False):
    """z quadrature for s = alpha m2: an expm1 boundary layer resolving mu^2 / s at both ends."""
    eps = MU2_OVER_M2 / alpha
    n_bl, n_bulk = (64, 128) if level == 0 else (128, 256)
    q0 = 0.25 * eps
    if near_ir or q0 > 2e-3:
        gx, gw = A.gl(n_bl + n_bulk)
        q = 0.25 * (gx + 1.0)
        wq = 0.25 * gw
        th = np.concatenate((q, 1.0 - q))
        omt = np.concatenate((1.0 - q, q))
        return th, omt, 2.0 * np.concatenate((wq, wq))
    return A.z_grid(q0, 0.05, n_bl, n_bulk)


def channel_amplitudes(alpha: float, th, omt, m2: float, cfg: dict, variant: str = "lane", *,
                       ir_shift: bool = True, n_node: int = 16, mu2: float | None = None,
                       sbox_s: complex | None = None, uvd: dict | None = None):
    """Return {channel: (lin, box)} complex arrays on the nodes (M_P = 1 units).

    sbox_s overrides the s-channel box kernel value S_box(s) (used only for attribution tests);
    uvd passes a precomputed w46_amp.smeared_uv result for the same nodes (shared between variants)."""
    th = np.asarray(th, float)
    omt = np.asarray(omt, float)
    s = alpha * m2
    t = -s * th
    u = -s * omt
    if mu2 is None:
        mu2 = MU2_OVER_M2 * m2
    if uvd is None:
        uvd = A.smeared_uv(alpha, th, omt, cfg["kind"], cfg["beta0"], n_node=n_node)
    f_uv = uvd["f_uv"] / m2 ** 3
    v_sm = uvd["v_smear"]
    f_pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2)) if ir_shift else 1.0 / (s * t * u)
    a_box = 4.0 * mu2
    sb_s = A.S_box(np.array([s]), a_box, m2)[0] if sbox_s is None else sbox_s
    sb_t = A.S_box(t, a_box, m2)
    sb_u = A.S_box(u, a_box, m2)
    f_box = cfg["c_box"] * (sb_s * sb_t + sb_s * sb_u + sb_t * sb_u)
    box_f = f_box * v_sm
    lin_f = f_pole + f_uv
    su_s = A.S_uv(np.array([s]), m2)[0]
    su_t = A.S_uv(t, m2)
    su_u = A.S_uv(u, m2)
    ds = su_s * su_t + su_s * su_u + su_t * su_u
    f_eh = cfg["c_eh"] * m2 * ds
    f_4psi = cfg["c_4psi"] * m2 * ds
    sym = -(s * t + t * u + u * s)
    if cfg["beta0"] != 0.0:
        lin_hpp = lin_f + uvd["d_pp"] / m2 ** 3
        lin_hpm = lin_f + uvd["d_pm"] / m2 ** 3
    else:
        lin_hpp = lin_f
        lin_hpm = lin_f
    at, au = s * th, s * omt
    pre = PREF[variant]
    sg = SIGN[variant]

    def P(name):
        ea, eb, ec = pre[name]
        return sg.get(name, 1.0) * (s ** ea) * (at ** eb) * (au ** ec)

    zero = np.zeros(th.shape, dtype=complex)
    out = {}
    for name in ("hh_pp", "hh_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32", "hh_to_gg_pm", "hh_to_psi_pm",
                 "gg_to_psi_pm"):
        p = P(name)
        out[name] = (p * lin_f, p * box_f)
    out["gg_pp"] = (P("gg_pp") * lin_f + s ** 2 * f_eh, P("gg_pp") * box_f)
    out["gg_pm"] = (P("gg_pm") * lin_f + u ** 2 * f_eh, P("gg_pm") * box_f)
    out["gg_flip"] = (cfg["eta_f"] * sym * f_eh + zero, zero.copy())
    out["psipsi_pp"] = (P("psipsi_pp") * lin_f + s ** 2 * f_4psi, P("psipsi_pp") * box_f)
    out["psipsi_pm"] = (P("psipsi_pm") * lin_f + u ** 2 * f_4psi, P("psipsi_pm") * box_f)
    # Compton h-gamma: W45 writes -s^3 u f and -u^3 s f (positive magnitudes s^3 |u| and |u|^3 s)
    out["hg_pp"] = (P("hg_pp") * lin_hpp, P("hg_pp") * box_f)
    out["hg_pm"] = (P("hg_pm") * lin_hpm, P("hg_pm") * box_f)
    if cfg["c_R2F2"] != 0.0:
        su0 = 4.0 / (15.0 * m2)
        out["hh_to_gg_pp"] = (np.full(th.shape, (cfg["c_R2F2"] / m2 ** 3) * s ** 4 * (su_s / su0) ** 3, dtype=complex), zero.copy())
    else:
        out["hh_to_gg_pp"] = (zero.copy(), zero.copy())
    if cfg["g3"] != 0.0:
        m3 = cfg["m3_mult"] * m2
        ds0 = 3.0 * (4.0 / (15.0 * m3)) ** 2
        s3s = A.S_uv(np.array([s]), m3)[0]
        s3t = A.S_uv(t, m3)
        s3u = A.S_uv(u, m3)
        ds3 = (s3s * s3t + s3s * s3u + s3t * s3u) / ds0
        out["hh_pp_to_pm"] = ((cfg["g3"] / m2 ** 2) * (t * t * u * u / s) * ds3, zero.copy())
    else:
        out["hh_pp_to_pm"] = (zero.copy(), zero.copy())
    out["_im_f_uv"] = (f_uv.imag + 0j, zero.copy())
    return out


def d_tables(th, omt, two_j_max_int: int = 120, two_j_max_half: int = 79):
    tabs = {}
    for (a, b) in D_PAIRS:
        jm = two_j_max_half if (a % 2) else two_j_max_int
        tabs[(a, b)] = A.wigner_d_table(a, b, jm, th, omt)
    return tabs


def proj(M, wz, dtab, norm):
    """{2J: N * (1/2) * sum_z w d^J M} for every tabulated 2J."""
    wm = wz * M
    return {tj: norm * 0.5 * complex(np.dot(d, wm)) for tj, d in dtab.items()}


SPINS = {
    # block: (list of 2J values on the full audit range, W45-listed 2J values)
    "hh_pp": ([2 * J for J in range(0, 61, 2)], [2 * J for J in range(0, 41, 2)]),
    "gg_parity": ([2 * J for J in range(0, 61, 2)], [2 * J for J in range(0, 31, 2)]),
    "psipsi_pp": ([2 * J for J in range(0, 61, 2)], [2 * J for J in range(0, 31, 2)]),
    "r2f2": ([2 * J for J in range(0, 61, 2)], [2 * J for J in range(0, 31, 2)]),
    "g3": ([2 * J for J in range(4, 61, 2)], [2 * J for J in range(4, 31, 2)]),
    "coupled": ([2 * J for J in range(2, 61)], [2 * J for J in range(2, 31)]),
    "hg_pp": ([2 * J for J in range(1, 61)], [2 * J for J in range(1, 31)]),
    "hg_pm": ([2 * J for J in range(3, 61)], [2 * J for J in range(3, 31)]),
    "hpsi_32": (list(range(3, 80, 2)), list(range(3, 60, 2))),
    "hpsi_52": (list(range(5, 80, 2)), list(range(5, 60, 2))),
    "gpsi_12": (list(range(1, 80, 2)), list(range(1, 60, 2))),
    "gpsi_32": (list(range(3, 80, 2)), list(range(3, 60, 2))),
}
EXTENDED_2J = {
    "hh_pp": set(2 * J for J in range(42, 61, 2)),
    "gg_parity": set(), "psipsi_pp": set(), "r2f2": set(), "g3": set(),
    "coupled": set(2 * J for J in range(31, 61)),
    "hg_pp": set(2 * J for J in range(31, 61)), "hg_pm": set(2 * J for J in range(31, 61)),
    "hpsi_32": set(range(61, 80, 2)), "hpsi_52": set(range(61, 80, 2)),
    "gpsi_12": set(range(61, 80, 2)), "gpsi_32": set(range(61, 80, 2)),
}


def block_matrices(amps: dict, wz, tabs, which: str):
    """{block: {2J: (T_lin_matrix, T_box_matrix)}} for one of 'lin' (index 0) or 'box' (index 1)."""
    idx = 0 if which == "lin" else 1

    def pj(ch, pair, norm):
        return proj(amps[ch][idx], wz, tabs[pair], norm)

    P_hh = pj("hh_pp", (0, 0), N_ID)
    P_ggpp = pj("gg_pp", (0, 0), N_ID)
    P_flip = pj("gg_flip", (0, 0), N_ID)
    P_pp = pj("psipsi_pp", (0, 0), N_ID)
    P_r2 = pj("hh_to_gg_pp", (0, 0), N_ID)
    P_g3 = pj("hh_pp_to_pm", (0, 8), N_MIX)
    P_hpm = pj("hh_pm", (8, 8), N_DIST)
    P_22 = pj("gg_pm", (4, 4), N_DIST)
    P_11 = pj("psipsi_pm", (2, 2), N_DIST)
    P_42 = pj("hh_to_gg_pm", (8, 4), N_DIST)
    P_41 = pj("hh_to_psi_pm", (8, 2), N_DIST)
    P_21 = pj("gg_to_psi_pm", (4, 2), N_DIST)
    P_hgpp = pj("hg_pp", (2, 2), N_DIST)
    P_hgpm = pj("hg_pm", (6, 6), N_DIST)
    P_hp3 = pj("hpsi_32", (3, 3), N_DIST)
    P_hp5 = pj("hpsi_52", (5, 5), N_DIST)
    P_gp1 = pj("gpsi_12", (1, 1), N_DIST)
    P_gp3 = pj("gpsi_32", (3, 3), N_DIST)
    out: dict[str, dict[int, np.ndarray]] = {k: {} for k in SPINS}
    for tj in SPINS["hh_pp"][0]:
        out["hh_pp"][tj] = np.array([[P_hh[tj]]])
        out["gg_parity"][tj] = np.array([[P_ggpp[tj], P_flip[tj]], [P_flip[tj], P_ggpp[tj]]])
        out["psipsi_pp"][tj] = np.array([[P_pp[tj]]])
        out["r2f2"][tj] = np.array([[P_hh[tj], P_r2[tj]], [P_r2[tj], P_ggpp[tj]]])
        if tj >= 8:
            out["g3"][tj] = np.array([[P_hh[tj], P_g3[tj]], [P_g3[tj], P_hpm[tj]]])
    for tj in SPINS["coupled"][0]:
        if tj >= 8:
            out["coupled"][tj] = np.array([[P_hpm[tj], P_42[tj], P_41[tj]], [P_42[tj], P_22[tj], P_21[tj]],
                                           [P_41[tj], P_21[tj], P_11[tj]]])
        else:
            out["coupled"][tj] = np.array([[P_22[tj], P_21[tj]], [P_21[tj], P_11[tj]]])
    for tj in SPINS["hg_pp"][0]:
        out["hg_pp"][tj] = np.array([[P_hgpp[tj]]])
    for tj in SPINS["hg_pm"][0]:
        out["hg_pm"][tj] = np.array([[P_hgpm[tj]]])
    for tj in SPINS["hpsi_32"][0]:
        out["hpsi_32"][tj] = np.array([[P_hp3[tj]]])
    for tj in SPINS["hpsi_52"][0]:
        out["hpsi_52"][tj] = np.array([[P_hp5[tj]]])
    for tj in SPINS["gpsi_12"][0]:
        out["gpsi_12"][tj] = np.array([[P_gp1[tj]]])
    for tj in SPINS["gpsi_32"][0]:
        out["gpsi_32"][tj] = np.array([[P_gp3[tj]]])
    return out


def uv_only(amps: dict, wz, tabs, alpha: float, m2: float, th, omt):
    """W45 UV-only linear checks: s^4 Im f_uv on P_J (even J) and s^2.5 |u|^1.5 Im f_uv on d_{3/2,3/2}."""
    s = alpha * m2
    imf = amps["_im_f_uv"][0].real
    au = s * np.asarray(omt)
    g_hh = N_ID * 0.5 * s ** 4 * wz * imf
    g_hp = N_DIST * 0.5 * s ** 2.5 * wz * au ** 1.5 * imf
    # (value, sum of magnitudes of the combined terms) per 2J
    hh = {tj: (float(np.dot(d, g_hh)), float(np.dot(np.abs(d), np.abs(g_hh)))) for tj, d in tabs[(0, 0)].items()}
    hp = {tj: (float(np.dot(d, g_hp)), float(np.dot(np.abs(d), np.abs(g_hp)))) for tj, d in tabs[(3, 3)].items()}
    return hh, hp


def eig_checks(T: np.ndarray):
    T = np.atleast_2d(T)
    ImT = (T - T.conj().T) / 2j
    ImT = 0.5 * (ImT + ImT.conj().T)
    U = ImT - T.conj().T @ T
    U = 0.5 * (U + U.conj().T)
    e_lin = float(np.linalg.eigvalsh(ImT)[0])
    e_nl = float(np.linalg.eigvalsh(U)[0])
    sc_lin = float(np.max(np.abs(ImT)))
    sc_nl = sc_lin + float(np.max(np.abs(T))) ** 2
    return e_lin, e_nl, sc_lin, sc_nl


def evaluate_alpha(alpha: float, cfg: dict, m2: float, variant: str, *, near_ir: bool = False):
    """Both resolutions; returns per block and 2J the linear and nonlinear eigenvalues with error estimates,
    and the lin / box partial waves at the fine resolution (for species-scale rescaling)."""
    res = []
    for level in (0, 1):
        th, omt, wz = make_grid(alpha, level, near_ir=near_ir)
        amps = channel_amplitudes(alpha, th, omt, m2, cfg, variant, n_node=16 if level == 0 else 32)
        tabs = d_tables(th, omt)
        lin = block_matrices(amps, wz, tabs, "lin")
        box = block_matrices(amps, wz, tabs, "box")
        hh, hp = uv_only(amps, wz, tabs, alpha, m2, th, omt)
        res.append((lin, box, hh, hp))
    out = {"blocks": {}, "uv_only": {}}
    for blk in SPINS:
        rows = {}
        for tj in res[1][0][blk]:
            q = []
            for lvl in (0, 1):
                T = res[lvl][0][blk][tj] + res[lvl][1][blk][tj]
                q.append(eig_checks(T))
            e_lin, e_nl = q[1][0], q[1][1]
            err_lin = abs(q[0][0] - q[1][0]) + 1e-15 * q[1][2]
            err_nl = abs(q[0][1] - q[1][1]) + 1e-15 * q[1][3]
            rows[tj] = {"lin": e_lin, "err_lin": err_lin, "nl": e_nl, "err_nl": err_nl,
                        "T_lin": res[1][0][blk][tj], "T_box": res[1][1][blk][tj]}
        out["blocks"][blk] = rows
    for key, k in (("hh", 2), ("hpsi_32", 3)):
        a0, a1 = res[0][k], res[1][k]
        out["uv_only"][key] = {tj: {"val": a1[tj][0], "err": abs(a0[tj][0] - a1[tj][0]) + 1e-15 * a1[tj][1]}
                               for tj in a1}
    return out


def evaluate_alpha_variants(alpha: float, cfg: dict, m2: float, variants, *, near_ir: bool = False,
                            mu2: float | None = None, ir_shift: bool = True):
    """evaluate_alpha for several prefactor variants, sharing the smeared UV integrals per level."""
    per = {v: [] for v in variants}
    for level in (0, 1):
        th, omt, wz = make_grid(alpha, level, near_ir=near_ir)
        n_node = 16 if level == 0 else 32
        uvd = A.smeared_uv(alpha, th, omt, cfg["kind"], cfg["beta0"], n_node=n_node)
        tabs = d_tables(th, omt)
        for v in variants:
            amps = channel_amplitudes(alpha, th, omt, m2, cfg, v, n_node=n_node, uvd=uvd, mu2=mu2,
                                      ir_shift=ir_shift)
            lin = block_matrices(amps, wz, tabs, "lin")
            box = block_matrices(amps, wz, tabs, "box")
            hh, hp = uv_only(amps, wz, tabs, alpha, m2, th, omt)
            per[v].append((lin, box, hh, hp))
    outs = {}
    for v in variants:
        res = per[v]
        out = {"blocks": {}, "uv_only": {}}
        for blk in SPINS:
            rows = {}
            for tj in res[1][0][blk]:
                q = []
                for lvl in (0, 1):
                    T = res[lvl][0][blk][tj] + res[lvl][1][blk][tj]
                    q.append(eig_checks(T))
                rows[tj] = {"lin": q[1][0], "err_lin": abs(q[0][0] - q[1][0]) + 1e-15 * q[1][2],
                            "nl": q[1][1], "err_nl": abs(q[0][1] - q[1][1]) + 1e-15 * q[1][3],
                            "T_lin": res[1][0][blk][tj], "T_box": res[1][1][blk][tj],
                            "T_lin_coarse": res[0][0][blk][tj], "T_box_coarse": res[0][1][blk][tj]}
            out["blocks"][blk] = rows
        for key, k in (("hh", 2), ("hpsi_32", 3)):
            a0, a1 = res[0][k], res[1][k]
            out["uv_only"][key] = {tj: {"val": a1[tj][0], "err": abs(a0[tj][0] - a1[tj][0]) + 1e-15 * a1[tj][1]}
                                   for tj in a1}
        outs[v] = out
    return outs


def classify(val: float, err: float, slack: float = 0.0) -> str:
    if val < -(slack + 10.0 * err):
        return "resolved_negative"
    if val > 10.0 * err:
        return "resolved_positive"
    return "unresolved"
