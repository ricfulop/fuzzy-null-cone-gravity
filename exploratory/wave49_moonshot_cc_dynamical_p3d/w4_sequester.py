#!/usr/bin/env python3
"""W49 mechanism W4: Kaloper-Padilla 4-form sequestering with the C1a-N1 jumps and the Bridge A k_dS level.

Raw numbers only, exactly on the frozen design_gate.json sections "w4", "constants", "desi_planck_likelihood"
and "result_schemas.w4".  No pass/fail flag and no timing is written; the frozen reducer verdict.py decides.

Parts:
  core  4-volume fractions f_i of the W1 post-inflation jumps on the frozen history, the matter-trace residual,
        the four traps and the k_dS block
  desi  DESI DR2 BAO + Planck priors: the k_dS-lattice LCDM variant and the linear crunch-field variant

Frozen history (w4.history): radiation era from T_rh,max (the W1 instant-reheating temperature) with g_star(T)
of the C1a-N1 spectrum, then the matter and Lambda eras of flat LCDM with Planck 2018 h and Omega_m (radiation
Omega_r(h) of the lane likelihood), expansion until ln a = N_turn (a = 1 today), then the time-symmetric mirror
to the crunch.  4-volume per comoving volume V4 = int a^3 dt = int a^3/H d ln a; the total is twice the
expanding half.  The thermal history uses entropy conservation, a(T) = (g_s0/g_s(T))^(1/3) T0/T, with T0 from
omega_gamma h^2 and g_s0 = 43/11, and rho_r(T) = (pi^2/30) g_rho(T) T^4; at late times this is exactly
Omega_r(h) a^-4 because g_rho,0 = 2 (1 + 0.2271 N_eff).

g_star choice (documented; f is reported for every variant and the reducer reads the primary):
  step (primary)       W2 field_table masses (graviton excluded: never in equilibrium), each species switched on
                       above T = m by a logistic step of width 0.01 in ln T; quarks and gluons confined below
                       T_QCD = 0.15 GeV (the frozen QCD rung), replaced there by 3 pions (m = 0.13957 GeV); the jump
                       is placed at T = T_c exactly (the middle of a threshold that coincides with T_c)
  step_plateau_start   same, jump at T_c e^(+0.05) (every coinciding threshold still fully open)
  step_plateau_end     same, jump at T_c e^(-0.05) (every coinciding threshold closed)
  smooth               exact massive Bose/Fermi ideal-gas g_rho, g_s for every species and a QCD crossover of
                       width 0.1 in ln T
  step_SM_neutrinos    primary with 2 (instead of the field-table 4) dof per neutrino
Below T = 1e-2 GeV the spectrum is blended smoothly in ln T into the late (g_rho,0, g_s0) by T = 1e-4 GeV;
this region changes no quoted digit (f depends on g_s(T_c), g_s0 and g at T >= T_c >= 0.15 GeV, and the
total 4-volume is dominated by a ~ e^N_turn).

API: MECHANISM, RESULTS_NAME, parts(mode), run_part(part, mode, progress), assemble(part_results, mode), run(mode).
"""
from __future__ import annotations

import argparse
import functools
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from scipy import optimize  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.special import expit  # noqa: E402

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import w1_unimodular as W1  # noqa: E402
from lane_common import (C, GATE, H0_PLANCK, MP, REPO, RHO_L, DesiPlanck, dumps_strict, e_lcdm, omega_r,  # noqa: E402
                         q0_from_e, reference_fits)

MECHANISM = "w4"
RESULTS_NAME = "w4_sequestering_kds.json"
G4 = GATE["w4"]
PARTS = ("core", "desi")
CORE_KEYS = ("w48_m3", "w48_m2")
DESI_KEYS = ("desi_dr2_mean", "desi_dr2_cov")
N_TURN = [float(x) for x in G4["N_turn_grid"]]

FIELD_TABLE = GATE["w2"]["field_table"]
QCD_SPECIES = ("gluons", "up", "down", "strange", "charm", "bottom", "top")
T_QCD = float(GATE["w1"]["ssb_table"]["QCD_chiral_transition"]["vev_GeV"])
M_PION = 0.13957039          # PDG charged-pion mass; only used below T_QCD
STEP_WIDTH = 0.01            # logistic step width in ln T
QCD_CROSSOVER_WIDTH = 0.1    # smooth variant
PLATEAU_SHIFT = 0.05         # = 5 step widths in ln T
LOW_BLEND = (1e-4, 1e-2)     # GeV: blend window into the late (g_rho,0, g_s0)
DLNT = 5e-4                  # quadrature step in ln T
G_S0 = 43.0 / 11.0
VARIANTS = ("step", "step_plateau_start", "step_plateau_end", "smooth", "step_SM_neutrinos")
CHI_MAX = 100.0              # eternal-inflation scan range in M_P (frozen)
Z_INIT = 1.0e4               # crunch-field start (at rest), deep in matter domination
Z_INIT_CHECK = 1.0e5
S_BOUNDS = (0.0, 3.0)        # s >= 0 without loss of generality (phi -> -phi)


def _sha_inputs(keys) -> dict:
    return W1._sha_inputs(keys)


# ---------------------------------------------------------------------------------------------------------
# background constants
# ---------------------------------------------------------------------------------------------------------
def background() -> dict:
    h = C["planck2018_h"]
    om = C["planck2018_omega_m"]
    orr = omega_r(h)
    rho_c0 = 3.0 * H0_PLANCK ** 2 * MP ** 2
    omega_gamma = C["omega_gamma_h2"] / h ** 2
    t0 = (15.0 * omega_gamma * rho_c0 / math.pi ** 2) ** 0.25
    g_rho0 = 2.0 * (1.0 + C["neutrino_energy_factor"] * C["N_eff"])
    return {"h": h, "Om": om, "Or": orr, "OL": 1.0 - om - orr, "rho_c0_GeV4": rho_c0, "T0_GeV": t0,
            "g_rho0": g_rho0, "g_s0": G_S0, "H0_GeV": H0_PLANCK}


# ---------------------------------------------------------------------------------------------------------
# g_star(T) models
# ---------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def _massive_tables():
    """Per-dof g_rho(x), g_s(x) of a massive boson/fermion, x = m/T (massless limits 1 and 7/8).

    I_rho = int u^2 sqrt(u^2 - x^2)/(e^u -+ 1) du, I_p = int (u^2 - x^2)^(3/2)/(e^u -+ 1) du with u = x + s^2;
    g_rho = 15 I_rho/pi^4, g_s = 45 (I_rho + I_p/3)/(4 pi^4).  Manual trapezoid on s in [0, 10].
    """
    lx = np.linspace(math.log(1e-4), math.log(100.0), 700)
    s = np.linspace(0.0, 10.0, 8001)[None, :]
    ds = float(s[0, 1] - s[0, 0])
    acc = {"boson": ([], []), "fermion": ([], [])}
    for lo in range(0, lx.size, 50):
        x = np.exp(lx[lo:lo + 50])[:, None]
        u = x + s * s
        root = s * np.sqrt(s * s + 2.0 * x)
        for name, occ in (("boson", 1.0 / np.expm1(u)), ("fermion", 1.0 / (np.exp(u) + 1.0))):
            f_rho = u * u * root * occ * 2.0 * s
            f_p = root ** 3 * occ * 2.0 * s
            acc[name][0].append(np.sum(0.5 * (f_rho[:, 1:] + f_rho[:, :-1]), axis=1) * ds)
            acc[name][1].append(np.sum(0.5 * (f_p[:, 1:] + f_p[:, :-1]), axis=1) * ds)
    out = {}
    for name, (ir, ip) in acc.items():
        i_rho, i_p = np.concatenate(ir), np.concatenate(ip)
        out[name] = (15.0 * i_rho / math.pi ** 4, 45.0 * (i_rho + i_p / 3.0) / (4.0 * math.pi ** 4))
    return lx, out


def _massive(m: float, lnt: np.ndarray, boson: bool):
    lx_tab, tab = _massive_tables()
    gr, gs = tab["boson" if boson else "fermion"]
    lx = math.log(m) - lnt
    return np.interp(lx, lx_tab, gr, left=gr[0], right=0.0), np.interp(lx, lx_tab, gs, left=gs[0], right=0.0)


def species(variant: str) -> list:
    """(name, dof, boson, mass, sector) from the frozen W2 field_table, graviton excluded, plus 3 pions."""
    rows = []
    for name, g, m in FIELD_TABLE:
        if name == "graviton":
            continue
        n = abs(int(g))
        if variant == "step_SM_neutrinos" and name.startswith("nu"):
            n = 2
        rows.append((name, n, g > 0, float(m), "qcd" if name in QCD_SPECIES else "free"))
    rows.append(("pions", 3, True, M_PION, "hadron"))
    return rows


def g_spectrum(lnt: np.ndarray, variant: str):
    """Equilibrium (g_rho, g_s) of the C1a-N1 spectrum at photon temperature exp(lnt) GeV."""
    smooth = variant == "smooth"
    wq = expit((lnt - math.log(T_QCD)) / (QCD_CROSSOVER_WIDTH if smooth else STEP_WIDTH))
    g_rho = np.zeros_like(lnt)
    g_s = np.zeros_like(lnt)
    for _name, n, boson, m, sector in species(variant):
        if m <= 0.0:
            fr = fs = np.full_like(lnt, 1.0 if boson else 7.0 / 8.0)
        elif smooth:
            fr, fs = _massive(m, lnt, boson)
        else:
            fr = fs = expit((lnt - math.log(m)) / STEP_WIDTH) * (1.0 if boson else 7.0 / 8.0)
        w = wq if sector == "qcd" else (1.0 - wq if sector == "hadron" else 1.0)
        g_rho = g_rho + n * w * fr
        g_s = g_s + n * w * fs
    return g_rho, g_s


def g_history(lnt: np.ndarray, variant: str, bg: dict):
    """Spectrum above 1e-2 GeV, late (g_rho,0, g_s0) below 1e-4 GeV, smoothstep blend of ln g in between."""
    g_rho, g_s = g_spectrum(lnt, variant)
    lo, hi = math.log(LOW_BLEND[0]), math.log(LOW_BLEND[1])
    y = np.clip((lnt - lo) / (hi - lo), 0.0, 1.0)
    sw = y * y * (3.0 - 2.0 * y)
    lg_rho = (1.0 - sw) * math.log(bg["g_rho0"]) + sw * np.log(g_rho)
    lg_s = (1.0 - sw) * math.log(bg["g_s0"]) + sw * np.log(g_s)
    return lg_rho, lg_s


# ---------------------------------------------------------------------------------------------------------
# 4-volume of the frozen history
# ---------------------------------------------------------------------------------------------------------
def _log_segments(v: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """log of int exp(phi) dv on each segment, exact for phi linear in v."""
    h = np.diff(v)
    d = np.abs(np.diff(phi))
    big = np.maximum(phi[1:], phi[:-1])
    small = d < 1e-12
    dd = np.where(small, 1.0, d)
    fac = np.where(small, 1.0 - 0.5 * d, -np.expm1(-dd) / dd)
    return big + np.log(h) + np.log(fac)


def _cumlog(v: np.ndarray, phi: np.ndarray) -> np.ndarray:
    seg = _log_segments(v, phi)
    return np.concatenate([[-np.inf], np.logaddexp.accumulate(seg)])


def history(variant: str, t_rh: float, t_marks, bg=None) -> dict:
    """Cumulative 4-volume and cosmic time (units 1/H0, comoving volume with a0 = 1) from T_rh downward.

    Integration variable v = -ln T (ascending); d ln a = J dv with J = -d ln a/d ln T from the tabulated
    ln a(T) (np.gradient); E^2 = Om a^-3 + OL + rho_r(T)/rho_c0.  Returns callables for ln V4 and ln t at any
    of the marked temperatures (inserted as exact grid nodes).
    """
    bg = bg or background()
    t_end = bg["T0_GeV"] * math.exp(-max(N_TURN))
    marks = [math.log(t) for t in t_marks] + [math.log(bg["T0_GeV"]) - n for n in N_TURN] + [math.log(bg["T0_GeV"])]
    marks = np.array(marks + [math.log(t_end), math.log(t_rh)])
    base = np.arange(math.log(t_rh), math.log(t_end), -DLNT)
    base = base[np.min(np.abs(base[:, None] - marks[None, :]), axis=1) > 1e-6]
    lnt = np.union1d(base, marks)
    lnt = lnt[(lnt <= math.log(t_rh)) & (lnt >= math.log(t_end))][::-1]
    lg_rho, lg_s = g_history(lnt, variant, bg)
    lna = math.log(bg["T0_GeV"]) - lnt + (math.log(bg["g_s0"]) - lg_s) / 3.0
    v = -lnt
    jac = np.gradient(lna, v)
    if np.any(jac <= 0.0):
        raise RuntimeError("non-monotone a(T)")
    ln_rad = math.log(math.pi ** 2 / 30.0) + lg_rho + 4.0 * lnt - math.log(bg["rho_c0_GeV4"])
    ln_e2 = np.logaddexp(np.logaddexp(math.log(bg["Om"]) - 3.0 * lna, math.log(bg["OL"])), ln_rad)
    phi_v = 3.0 * lna - 0.5 * ln_e2 + np.log(jac)
    phi_t = -0.5 * ln_e2 + np.log(jac)
    cum_v = _cumlog(v, phi_v)
    cum_t = _cumlog(v, phi_t)

    def at(t_gev: float):
        i = int(np.argmin(np.abs(lnt - math.log(t_gev))))
        if abs(lnt[i] - math.log(t_gev)) > 1e-12:
            raise RuntimeError("temperature mark is not a grid node")
        return float(cum_v[i]), float(cum_t[i]), float(lna[i])

    return {"at": at, "lnt": lnt, "lna": lna, "lg_rho": lg_rho, "lg_s": lg_s, "ln_e2": ln_e2, "n_nodes": int(lnt.size)}


def jump_temperature(t_c: float, variant: str) -> float:
    if variant == "step_plateau_start":
        return t_c * math.exp(PLATEAU_SHIFT)
    if variant == "step_plateau_end":
        return t_c * math.exp(-PLATEAU_SHIFT)
    return t_c


def jumps_block(progress=print) -> dict:
    bg = background()
    t_rh = W1.t_rh_max()
    rungs = W1.rung_records()
    by_name = {r["name"]: r for r in rungs}
    post = W1.post_inflation_rungs(t_rh, rungs)
    jumps = [{"name": n, "delta_V_GeV4": W1.leak_components_sum(by_name[n]), "T_c_GeV": float(by_name[n]["vev_GeV"])}
             for n in post]
    variants = {}
    for var in VARIANTS:
        marks = sorted({jump_temperature(j["T_c_GeV"], var) for j in jumps})
        hist = history(var, t_rh, marks, bg)
        half = {}
        for n in N_TURN:
            lv, lt, _ = hist["at"](bg["T0_GeV"] * math.exp(-n))
            half[n] = (lv, lt)
        lv0, lt0, _ = hist["at"](bg["T0_GeV"])
        rec = {"ln_f": {}, "a_c": {}, "g_s_at_jump": {}, "g_rho_at_jump": {}}
        for j in jumps:
            tj = jump_temperature(j["T_c_GeV"], var)
            lvb, _, lna_c = hist["at"](tj)
            i = int(np.argmin(np.abs(hist["lnt"] - math.log(tj))))
            rec["a_c"][j["name"]] = math.exp(lna_c)
            rec["g_s_at_jump"][j["name"]] = math.exp(float(hist["lg_s"][i]))
            rec["g_rho_at_jump"][j["name"]] = math.exp(float(hist["lg_rho"][i]))
            rec["ln_f"][j["name"]] = {n: lvb - math.log(2.0) - half[n][0] for n in N_TURN}
        rec["ln_V4_half_H0"] = {n: half[n][0] for n in N_TURN}
        rec["ln_t_half_H0"] = {n: half[n][1] for n in N_TURN}
        rec["age_today_H0"] = math.exp(lt0)
        rec["ln_V4_today_H0"] = lv0
        i_rh = 0
        rec["g_rho_at_T_rh"] = math.exp(float(hist["lg_rho"][i_rh]))
        rec["n_nodes"] = hist["n_nodes"]
        variants[var] = rec
    prim = variants["step"]
    out_jumps = []
    for j in jumps:
        f = {str(n): math.exp(prim["ln_f"][j["name"]][n]) for n in N_TURN}
        spread = max(abs(variants[v]["ln_f"][j["name"]][n] - prim["ln_f"][j["name"]][n]) / math.log(10.0)
                     for v in VARIANTS for n in N_TURN)
        out_jumps.append({**j, "f_by_Nturn": f, "log10_f_by_Nturn": {str(n): prim["ln_f"][j["name"]][n] / math.log(10.0)
                                                                    for n in N_TURN},
                          "a_c": prim["a_c"][j["name"]], "g_s_at_T_c": prim["g_s_at_jump"][j["name"]],
                          "g_rho_at_T_c": prim["g_rho_at_jump"][j["name"]],
                          "log10_f_max_abs_diff_across_variants": spread})

    def seq(var):
        res = {}
        for n in N_TURN:
            terms = [math.log(abs(j["delta_V_GeV4"])) + variants[var]["ln_f"][j["name"]][n] for j in jumps]
            tot = float(np.logaddexp.reduce(np.array(terms)))
            res[str(n)] = {"sum_r_GeV4": math.exp(tot), "log10_sum_r_over_rhoL": (tot - math.log(RHO_L)) / math.log(10.0)}
        return res

    variant_report = {}
    for var in VARIANTS:
        v = variants[var]
        variant_report[var] = {
            "log10_f": {j["name"]: {str(n): v["ln_f"][j["name"]][n] / math.log(10.0) for n in N_TURN} for j in jumps},
            "g_s_at_jump": v["g_s_at_jump"], "g_rho_at_jump": v["g_rho_at_jump"],
            "sequestering": seq(var), "age_today_H0": v["age_today_H0"], "g_rho_at_T_rh": v["g_rho_at_T_rh"],
            "n_nodes": v["n_nodes"]}
    # matter trace residual of the primary history: (1/4)|<T>| = (1/4) Om rho_c0 t_half / V4_half
    mt = {str(n): 0.25 * bg["Om"] * bg["rho_c0_GeV4"] * math.exp(prim["ln_t_half_H0"][n] - prim["ln_V4_half_H0"][n])
          for n in N_TURN}
    if progress is not None:
        for j in out_jumps:
            progress(f"w4 jump {j['name']}: dV {j['delta_V_GeV4']:.4e} T_c {j['T_c_GeV']:.4e} "
                     f"log10 f {[round(x, 3) for x in j['log10_f_by_Nturn'].values()]} spread {j['log10_f_max_abs_diff_across_variants']:.3f}")
        progress(f"w4 sequestering log10 {[round(x['log10_sum_r_over_rhoL'], 3) for x in seq('step').values()]}; "
                 f"age H0 t0 {prim['age_today_H0']:.6f}")
    return {"jumps": out_jumps, "sequestering_by_Nturn": seq("step"), "g_star_variants": variant_report,
            "matter_trace_residual_by_Nturn": mt,
            "matter_trace_log10_over_rhoL_by_Nturn": {k: math.log10(v / RHO_L) for k, v in mt.items()},
            "history": {"T_rh_GeV": t_rh, "T0_GeV": bg["T0_GeV"], "g_s0": bg["g_s0"], "g_rho0": bg["g_rho0"],
                        "rho_c0_GeV4": bg["rho_c0_GeV4"], "Omega_m": bg["Om"], "Omega_r": bg["Or"],
                        "Omega_L": bg["OL"], "age_today_H0": prim["age_today_H0"],
                        "ln_V4_half_H0_by_Nturn": {str(n): prim["ln_V4_half_H0"][n] for n in N_TURN},
                        "t_half_H0_by_Nturn": {str(n): math.exp(prim["ln_t_half_H0"][n]) for n in N_TURN},
                        "g_rho_at_T_rh_step": prim["g_rho_at_T_rh"], "g_star_W1_rule": W1.g_star_uv()["g_star"]}}


# ---------------------------------------------------------------------------------------------------------
# traps
# ---------------------------------------------------------------------------------------------------------
def _ln_v_plateau(y, lam: float, xi: float):
    """ln V/M_P^4 of V = lambda_S M_P^4/(4 xi_S^2) (1 - exp(-2 chi/(sqrt(6) M_P)))^2, y = chi/M_P (complex ok)."""
    return math.log(lam / (4.0 * xi * xi)) + 2.0 * np.log(1.0 - np.exp(-2.0 * y / math.sqrt(6.0)))


def _ln_p_zeta(y, lam: float, xi: float):
    """ln P_zeta = ln V - ln(24 pi^2) - ln eps_V, eps_V = (1/2)(d ln V/d y)^2 by complex step."""
    y = np.asarray(y, dtype=float)
    hstep = 1e-20
    dlnv = np.imag(_ln_v_plateau(y + 1j * hstep, lam, xi)) / hstep
    ln_eps = math.log(0.5) + 2.0 * np.log(np.abs(dlnv))
    return np.real(_ln_v_plateau(y, lam, xi)) - math.log(24.0 * math.pi ** 2) - ln_eps


def traps_block(progress=print) -> dict:
    bench = W1.benchmark()
    lam, xi = float(bench["lambda_S_init"]), float(bench["xi_S"])
    lam_sp = float(bench["species_ceiling_100p5_GeV"])
    rho_grav = 2.0 * lam_sp ** 4 / (64.0 * math.pi ** 2)
    y = np.linspace(0.0, CHI_MAX, 200001)[1:]
    ln_p = _ln_p_zeta(y, lam, xi)
    i_max = int(np.argmax(ln_p))
    ln_pmax = float(ln_p[i_max])
    hit = np.nonzero(ln_p >= 0.0)[0]
    chi_p1 = None
    if hit.size:
        i = int(hit[0])
        lo = float(y[i - 1]) if i > 0 else 1e-12
        chi_p1 = float(optimize.brentq(lambda t: float(_ln_p_zeta(np.array([t]), lam, xi)[0]), lo, float(y[i]),
                                       xtol=1e-14, rtol=1e-15))
    # exact closed form at the endpoint, written independently of the reducer
    u = math.exp(-2.0 * CHI_MAX / math.sqrt(6.0))
    ln_closed = math.log(lam) + 4.0 * math.log1p(-u) - math.log(128.0 * math.pi ** 2 * xi * xi) - 2.0 * math.log(u)
    out = {
        "graviton_loop_rho_GeV4": rho_grav,
        "graviton_loop_log10_over_rhoL": math.log10(rho_grav / RHO_L),
        "Lambda_sp_GeV": lam_sp,
        "eternal_inflation_P_zeta_max": math.exp(ln_pmax),
        "eternal_inflation_log10_P_zeta_max": ln_pmax / math.log(10.0),
        "eternal_inflation_chi_at_max_over_MP": float(y[i_max]),
        "eternal_inflation_log10_P_closed_form_at_chi_max": ln_closed / math.log(10.0),
        "eternal_inflation_chi_at_P1_over_MP": chi_p1,
        "eternal_inflation_grid_points": int(y.size),
        "lambda_S": lam, "xi_S": xi,
        "lH_min": float(bench["lH_min_top_p2sigma"]),
    }
    if progress is not None:
        progress(f"w4 traps: graviton loop log10 {out['graviton_loop_log10_over_rhoL']:.3f}, log10 P_zeta max "
                 f"{out['eternal_inflation_log10_P_zeta_max']:.6f} at chi {out['eternal_inflation_chi_at_max_over_MP']}"
                 f", P = 1 at chi {chi_p1}, lH_min {out['lH_min']}")
    return out


def kds_block() -> dict:
    """One Bridge A level transition Lambda_k -> Lambda_(k+1), Lambda_k = Lambda_obs k_dS/k (k = k_dS today).

    rho_DE(a) = Lambda_k [1 - eps S(a)], eps = 1 - k/(k+1) = 1/(k+1), with S rising linearly in ln a from 0 at
    z = 3 to 1 at z = 0.  Continuity gives 1 + w = -(1/3) d ln rho_DE/d ln a = eps/(3 ln 4 (1 - eps S)), maximal
    at z = 0: max |1 + w| = (1/(k+1))/(3 ln 4 (k/(k+1))) = 1/(3 k_dS ln 4).
    """
    k = float(C["k_dS_bridgeA"])
    return {"k_dS": k, "fractional_spacing": 1.0 / k, "max_abs_1_plus_w": 1.0 / (3.0 * k * math.log(4.0)),
            "z_window": list(GATE["desi_planck_likelihood"]["redshift_window"])}


def core_part(progress=print) -> dict:
    inputs = _sha_inputs(CORE_KEYS)
    jb = jumps_block(progress)
    traps = traps_block(progress)
    mtl = jb["matter_trace_log10_over_rhoL_by_Nturn"]
    traps["n_fitted_params_for_rho_Lambda"] = 0 if all(abs(v) <= 1.0 for v in mtl.values()) else 1
    return {"inputs": inputs, "jumps": jb["jumps"], "sequestering_by_Nturn": jb["sequestering_by_Nturn"],
            "g_star_variants": jb["g_star_variants"], "history": jb["history"],
            "matter_trace_residual_by_Nturn": jb["matter_trace_residual_by_Nturn"],
            "matter_trace_log10_over_rhoL_by_Nturn": mtl, "traps": traps, "kds": kds_block()}


# ---------------------------------------------------------------------------------------------------------
# DESI: linear crunch field
# ---------------------------------------------------------------------------------------------------------
class _Crunched(Exception):
    """H^2 <= 0 or a kinetic-dominated field before today: no expanding solution at this parameter point."""


def _crunch_rhs(n, st, om, orr, v0, s):
    x, y = st
    den = 1.0 - y * y / 6.0
    num_ = om * math.exp(-3.0 * n) + orr * math.exp(-4.0 * n) + v0 * (1.0 - s * x)
    if den <= 0.0 or num_ <= 0.0:
        raise _Crunched()
    e2 = num_ / den
    een = -1.5 * om * math.exp(-3.0 * n) - 2.0 * orr * math.exp(-4.0 * n) - 0.5 * e2 * y * y
    return [y, 3.0 * v0 * s / e2 - (een / e2 + 3.0) * y]


def _crunch_e2(n, st, om, orr, v0, s):
    x, y = st[0], st[1]
    return (om * np.exp(-3.0 * n) + orr * np.exp(-4.0 * n) + v0 * (1.0 - s * x)) / (1.0 - y * y / 6.0)


def crunch_solve(om: float, orr: float, v0: float, s: float, z_init: float = Z_INIT, dense: bool = False):
    """phi'' + 3 H phi' - V0 s/M_P = 0 in N = ln a with x = phi/M_P, at rest at z_init; DOP853."""
    try:
        sol = solve_ivp(_crunch_rhs, (-math.log1p(z_init), 0.0), [0.0, 0.0], method="DOP853", rtol=1e-11,
                        atol=1e-14, args=(om, orr, v0, s), dense_output=dense)
    except _Crunched:
        return None
    if sol.status != 0:
        return None
    return sol


def crunch_v0(om: float, orr: float, s: float, z_init: float = Z_INIT):
    """V0/(3 H0^2 M_P^2) fixed by flatness E(0) = 1: the smallest root, continuously connected to LCDM at s = 0.

    g(V0) = E^2(z = 0) - 1 <= 0 at the LCDM value V0 = 1 - Om - Or (Hubble friction only drains rho_phi below
    V0); scan V0 upward by factors 1.05 until g >= 0 and refine with brentq.  If g turns down (or the solution
    crunches) while still negative there is no flat expanding solution on this branch and the point is excluded.
    For s near 1 a second, larger-V0 root exists on the falling branch (a universe about to crunch today); it is
    not the LCDM-connected solution and is not used.
    """
    if 1.0 - om - orr <= 0.0:
        return None

    def g(v0):
        sol = crunch_solve(om, orr, v0, s, z_init)
        if sol is None:
            return math.nan
        st = sol.y[:, -1]
        if abs(st[1]) >= math.sqrt(6.0):
            return math.nan
        return float(_crunch_e2(0.0, st, om, orr, v0, s)) - 1.0

    guess = 1.0 - om - orr
    if s == 0.0:
        return guess
    lo, glo = guess, g(guess)
    if not math.isfinite(glo):
        return None
    if glo >= 0.0:
        return guess
    for _ in range(400):
        hi = lo * 1.05
        ghi = g(hi)
        if not math.isfinite(ghi) or ghi < glo:
            return None
        if ghi >= 0.0:
            break
        lo, glo = hi, ghi
    else:
        return None
    try:
        root = float(optimize.brentq(g, lo, hi, xtol=1e-15, rtol=1e-14))
    except (ValueError, RuntimeError):
        return None
    return root if math.isfinite(g(root)) else None


@functools.lru_cache(maxsize=64)
def _crunch_model(om: float, h: float, s: float, z_init: float = Z_INIT):
    orr = omega_r(h)
    v0 = crunch_v0(om, orr, s, z_init)
    if v0 is None:
        return None
    sol = crunch_solve(om, orr, v0, s, z_init, dense=True)
    if sol is None:
        return None
    return {"v0": v0, "sol": sol, "orr": orr}


def e_crunch(z, om, h, theta, z_init: float = Z_INIT):
    s = float(theta[0])
    if not (S_BOUNDS[0] <= s <= S_BOUNDS[1]):
        return None
    mod = _crunch_model(float(om), float(h), s, z_init)
    if mod is None:
        return None
    n = -np.log1p(np.asarray(z, dtype=float))
    st = mod["sol"].sol(n)
    if np.any(np.abs(st[1]) >= math.sqrt(6.0)):
        return None
    e2 = _crunch_e2(n, st, float(om), mod["orr"], mod["v0"], s)
    return np.sqrt(e2) if np.all(e2 > 0) else None


def crunch_q0_analytic(om: float, h: float, s: float) -> float:
    mod = _crunch_model(float(om), float(h), float(s))
    st = mod["sol"].sol(0.0)
    e2 = float(_crunch_e2(0.0, st, om, mod["orr"], mod["v0"], s))
    een = -1.5 * om - 2.0 * mod["orr"] - 0.5 * e2 * st[1] ** 2
    return -1.0 - een / e2


def crunch_turnaround(om: float, h: float, s: float, t_max: float = 5000.0) -> dict:
    """Forward evolution in cosmic time (units 1/H0) from today until H = 0: N' = E, x'' = -3 E x' + 3 v0 s."""
    mod = _crunch_model(float(om), float(h), float(s))
    orr, v0 = mod["orr"], mod["v0"]
    st = mod["sol"].sol(0.0)
    e_today = math.sqrt(float(_crunch_e2(0.0, st, om, orr, v0, s)))

    def e2_of(nn, x, xd):
        return om * math.exp(-3.0 * nn) + orr * math.exp(-4.0 * nn) + xd * xd / 6.0 + v0 * (1.0 - s * x)

    def rhs(t, z):
        nn, x, xd = z
        e = math.sqrt(max(e2_of(nn, x, xd), 0.0))
        return [e, xd, -3.0 * e * xd + 3.0 * v0 * s]

    def ev(t, z):
        return e2_of(*z)

    ev.terminal = True
    ev.direction = -1
    sol = solve_ivp(rhs, (0.0, t_max), [0.0, float(st[0]), float(st[1]) * e_today], method="DOP853",
                    rtol=1e-10, atol=1e-12, events=ev)
    if sol.t_events[0].size:
        return {"N_turn_efolds": float(sol.y_events[0][0][0]), "t_turn_minus_t0_H0": float(sol.t_events[0][0]),
                "phi_turn_over_MP": float(sol.y_events[0][0][1])}
    return {"N_turn_efolds": None, "t_turn_minus_t0_H0": None, "phi_turn_over_MP": None, "t_max_H0": t_max}


def desi_part(progress=print, mode: str = "full") -> dict:
    """mode "smoke" runs the same code with a single Nelder-Mead start for the crunch-field fit."""
    inputs = _sha_inputs(DESI_KEYS)
    ref = reference_fits()
    cpl, lcdm = ref["cpl"], ref["lcdm"]
    chi2_cpl = float(cpl["chi2"])
    lik = DesiPlanck()
    q0_lcdm = q0_from_e(e_lcdm, lcdm["Om"], lcdm["h"], ())
    if progress is not None:
        progress(f"w4 desi: CPL chi2 {chi2_cpl:.4f} (w0 {cpl['theta'][0]:.4f}, wa {cpl['theta'][1]:.4f}); "
                 f"LCDM chi2 {lcdm['chi2']:.4f} Om {lcdm['Om']:.5f} h {lcdm['h']:.5f}")
    starts = [[0.31, 0.68, 0.3], [0.30, 0.69, 0.8], [0.32, 0.67, 1.4], [0.31, 0.68, 0.05]]
    if mode == "smoke":
        starts = starts[:1]
    fit = lik.fit(e_crunch, theta0=(0.5,), extra_bounds=[S_BOUNDS], starts=starts)
    om, h, s = fit["Om"], fit["h"], fit["theta"][0]
    q0_c = q0_from_e(e_crunch, om, h, (s,))
    zz = np.concatenate([lik.zall, [0.0]])
    e_a = e_crunch(zz, om, h, (s,), Z_INIT)
    e_b = e_crunch(zz, om, h, (s,), Z_INIT_CHECK)
    zi_sens = float(np.max(np.abs(e_a / e_b - 1.0)))
    chi2_zb = lik.chi2(lambda z, a, b, t: e_crunch(z, a, b, t, Z_INIT_CHECK), om, h, (s,))
    turn = crunch_turnaround(om, h, s)
    mod = _crunch_model(float(om), float(h), float(s))
    out = {
        "variants": {
            "kdS_lattice_LCDM": {"delta_chi2": float(lcdm["chi2"]) - chi2_cpl, "q0": q0_lcdm, "chi2": float(lcdm["chi2"]),
                                 "Om": lcdm["Om"], "h": lcdm["h"],
                                 "note_level_spacing": 1.0 / float(C["k_dS_bridgeA"])},
            "linear_crunch_field": {"delta_chi2": float(fit["chi2"]) - chi2_cpl, "q0": q0_c, "chi2": float(fit["chi2"]),
                                    "Om": om, "h": h, "s": s, "V0_over_3H0sq_MPsq": mod["v0"],
                                    "q0_analytic": crunch_q0_analytic(om, h, s),
                                    "delta_chi2_vs_lcdm": float(fit["chi2"]) - float(lcdm["chi2"]),
                                    "z_init": Z_INIT, "max_rel_E_diff_z_init_1e5": zi_sens,
                                    "chi2_with_z_init_1e5": chi2_zb,
                                    "turnaround": turn, "s_bounds": list(S_BOUNDS)}},
        "chi2_cpl_ref": chi2_cpl,
        "cpl_ref": {"Om": cpl["Om"], "h": cpl["h"], "w0": cpl["theta"][0], "wa": cpl["theta"][1]},
        "chi2_lcdm_ref": float(lcdm["chi2"]),
    }
    if progress is not None:
        v = out["variants"]["linear_crunch_field"]
        progress(f"w4 desi crunch: chi2 {v['chi2']:.4f} dchi2 {v['delta_chi2']:.4f} Om {om:.5f} h {h:.5f} s {s:.5f} "
                 f"q0 {q0_c:.5f} turnaround {turn['N_turn_efolds']}")
    return {"inputs": inputs, "desi": out}


# ---------------------------------------------------------------------------------------------------------
# module interface
# ---------------------------------------------------------------------------------------------------------
def parts(mode: str = "full") -> list:
    if mode not in ("full", "smoke"):
        raise ValueError(mode)
    return list(PARTS)


def run_part(part: str, mode: str = "full", progress=print) -> dict:
    if mode not in ("full", "smoke"):
        raise ValueError(mode)
    if part == "core":
        return core_part(progress)
    if part == "desi":
        return desi_part(progress, mode)
    raise ValueError(f"unknown part {part}")


def assemble(part_results: dict, mode: str = "full") -> dict:
    if set(part_results) != set(parts(mode)):
        raise ValueError(f"w4 parts {sorted(part_results)} differ from {parts(mode)}")
    out = {"mechanism": MECHANISM, "schema_version": 1, "inputs": {}}
    for part in parts(mode):
        res = dict(part_results[part])
        out["inputs"].update(res.pop("inputs", {}))
        for key, val in res.items():
            if key in out:
                raise ValueError(f"w4 key {key} produced twice")
            out[key] = val
    return out


def run(mode: str = "full", progress=print) -> dict:
    return assemble({p: run_part(p, mode, progress) for p in parts(mode)}, mode)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mode", choices=("full", "smoke"), default="full")
    ap.add_argument("--part", choices=PARTS + ("all",), default="all")
    ap.add_argument("--out", required=True, help="output JSON path (outside the repository)")
    args = ap.parse_args(argv)
    out_path = Path(args.out).resolve()
    if REPO.resolve() in out_path.parents:
        raise SystemExit("write local outputs outside the repository")
    res = run(args.mode) if args.part == "all" else run_part(args.part, args.mode)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(dumps_strict(res), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
