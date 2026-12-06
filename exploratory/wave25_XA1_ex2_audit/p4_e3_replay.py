"""X-A1-Ex2 audit P4: independent mpmath replay of E3 (certify_g3_sm_and_ir.py) headline numbers.

Zero target imports. Inputs: the four vendored SM JSONs, design_gate constants and E2 T3 tail floors, all read via the
gate-checked git_show at d8fe83d7; the repaired c, d rationals come from p3a (exact match to E2, P3a). Low-energy
integrals int_eps^1 phi_g, 4 int_eps^1 p^2 phi_g, int_eps^1 phi_g / p^2 are evaluated by mpmath quadrature (dps 60),
not by E3's closed form. Species sums are rebuilt from per-species formulas:
  g2_Dirac = (11/45) NcQ4 alpha^2/m^4, beta_Dirac = -(1/360) NcQ2 alpha/(pi m^2), g2_W = 8 (c1 + c2) alpha^2/M_W^4,
  beta_W = (1/240) alpha/(pi M_W^2), beta_pi = alpha/(720 pi m_pi^2).
Checks: N_SM (pi/2, 4 mu1 = -1) for the four (g2, beta) corners; pi-ray allowed negativity, Ex1 c1 = 28.01 negativity,
ratio and k*; route factor rho = sqrt(l(l+1))/(l+1/2) * sqrt(x0)/asin(sqrt(x0)) at l = 202/201, x0 = 1/10; and
b_HMRV_max = rho * 0.999 (c0_eff / delta_g)^(1/3) with delta_g = (1/2) M_g eps^2 (1+eps^2)/(1-eps^2)^2.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p4_e3_replay.py
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
mp.mp.dps = 60


def mq(s):
    f = Fr(str(s))
    return mp.mpf(f.numerator) / f.denominator


def lowE(name, eps):
    c, _, _, _ = P3A.build(name)
    ph = P3A.phig_coeffs(c)
    f = lambda p: sum(mq(v) * p**k for k, v in enumerate(ph))
    pts = [eps, mp.mpf(10) ** -30, mp.mpf(10) ** -20, mp.mpf(10) ** -10, mp.mpf(10) ** -4, mp.mpf(1) / 100, 1]
    pts = sorted(set(pt for pt in pts if pt >= eps))
    mu0 = mp.quad(f, pts)
    f4 = 4 * mp.quad(lambda p: p * p * f(p), pts)
    # pole integral: split off c1/p analytically-free via quadrature in log variable for accuracy
    pole = mp.quad(lambda s: f(mp.e**s) / mp.e**s, [mp.log(eps)] + [mp.log(pt) for pt in pts[1:]])
    return mu0, f4, pole, ph


def main():
    gate = json.loads(P2B.git_show("design_gate.json"))
    K = gate["physical_constants_frozen"]
    sm = json.loads(P2B.git_show("inputs/sm_light_spectrum_v1.json"))
    ws = json.loads(P2B.git_show("inputs/w_sector_v1.json"))
    e2 = json.loads(P2B.git_show("results/e2_allspin_certification.json"))["rays"]
    e3 = json.loads(P2B.git_show("results/e3_g3_sm_upgrade.json"))
    alpha = 1 / mq(K["alpha_inv"])
    MP, H0, me = mq(K["MP_reduced_GeV"]), mq("2.1332e-42") * mq("0.6736"), mq(K["m_e_GeV"])
    MW, mpi, box = mq(K["M_W_GeV"]), mq(K["m_pi_charged_GeV"]), mq(K["hadron_box_rel_g2"])
    g2f = bf = bl = g2e = mp.mpf(0)
    for s in sm["dirac_species"]:
        m = mq(s["mass_GeV"])
        g = mp.mpf(11) / 45 * mq(s["N_c_Q4"]) * alpha**2 / m**4
        b = -mq(s["N_c_Q2"]) * alpha / (360 * mp.pi * m**2)
        g2f, bf = g2f + g, bf + b
        bl += b if s["kind"] == "lepton" else 0
        g2e = g if s["name"] == "e" else g2e
    w = ws["species"][0]
    g2W = 8 * (mq(w["eh_c1_per_nc_q4_alpha2_over_m4"]) + mq(w["eh_c2_per_nc_q4_alpha2_over_m4"])) * alpha**2 / MW**4
    bW = alpha / (240 * mp.pi * MW**2)
    bpi = alpha / (720 * mp.pi * mpi**2)
    g2_lo, g2_tot = g2e * (1 - box), g2f + g2W
    b_lo, b_hi = abs(bl + bW + bpi), abs(bf + bW)
    out = {"schema": "wave25_XA1_ex2_audit_p4_v1", "target_commit": P2B.TCOMMIT, "dps": 60,
           "beta_SM_lo_hi_GeVm2": [mp.nstr(b_lo, 12), mp.nstr(b_hi, 12)], "scales": {}}
    for lab, M in (("M_eq_me", me), ("M_eq_2me", 2 * me)):
        eps = H0 / M
        gl, gt = g2_lo * M**2 * MP**2, g2_tot * M**2 * MP**2
        bl2, bh2 = b_lo**2 * M**4, b_hi**2 * M**4
        mu0, f4, pole, _ = lowE("pi/2", eps)
        A = -f4
        Ns = {}
        for k, g, b2 in (("g2_total_beta_lo", gt, bl2), ("g2_total_beta_hi", gt, bh2),
                         ("g2_lower_beta_lo", gl, bl2), ("g2_lower_beta_hi", gl, bh2)):
            a, bq = A * b2, mu0 * g
            Ns[k] = (bq + mp.sqrt(bq * bq + 4 * a * pole)) / (2 * a)
        m0p, f4p, polep, _ = lowE("pi", eps)
        neg = (polep + f4p * bh2) / m0p
        ex1 = mq("28.01") * mp.log(M / H0) + 42 - 91 * mq("28.01") / 30
        out["scales"][lab] = {"N_SM": {k: mp.nstr(v, 12) for k, v in Ns.items()},
                              "pi2_mu0_4mu1_pole": [mp.nstr(mu0, 15), mp.nstr(f4, 15), mp.nstr(pole, 15)],
                              "pi_mu0_4mu1": [mp.nstr(m0p, 15), mp.nstr(f4p, 15)],
                              "pi_allowed_negativity": mp.nstr(neg, 14), "ex1_negativity": mp.nstr(ex1, 14),
                              "ratio": mp.nstr(ex1 / neg, 12), "k_star": mp.nstr(neg / gl, 12)}
        if lab == "M_eq_me":
            P = e3["scales"]["M_eq_me_primary"]
            tgt = {"N_cons": P["g3_certified_pi2"]["N_SM_max_conservative_upper"],
                   "N_tight": P["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"],
                   "neg": P["g2_pi_ray_comparison"]["ex2_pi_c1_10p9_allowed_negativity_at_betaSM_hi_upper"],
                   "kstar": P["g2_pi_ray_comparison"]["k_star_ex2_pi_10p9_at_betaSM_hi_upper"],
                   "ratio": P["g2_pi_ray_comparison"]["sharpening_factor_ex1_over_ex2_pi_lb"]}
            mine = {"N_cons": Ns["g2_total_beta_lo"], "N_tight": Ns["g2_total_beta_hi"], "neg": neg,
                    "kstar": neg / gl, "ratio": ex1 / neg}
            out["E3_vs_replay_rel"] = {k: float(abs(mine[k] - tgt[k]) / abs(mine[k])) for k in tgt}
            out["E3_upper_bounds_cover_replay"] = {k: bool(tgt[k] >= mine[k] * (1 - mp.mpf(10) ** -14))
                                                   for k in ("N_cons", "N_tight", "neg", "kstar")}
    # route factor and b_HMRV_max (primary eps)
    eps = H0 / me
    x0 = mp.mpf(1) / 10
    rho = {l: mp.sqrt(l * (l + 1)) / (l + mp.mpf(1) / 2) * mp.sqrt(x0) / mp.asin(mp.sqrt(x0)) for l in (202, 201)}
    bh = {}
    for name in ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"):
        _, _, _, ph = lowE(name, mp.mpf(1) / 2)
        Mg = sum(abs(mq(v)) * eps ** (k - 1) for k, v in enumerate(ph) if k >= 1)
        dg = Mg * eps**2 * (1 + eps**2) / (1 - eps**2) ** 2 / 2
        row = {}
        for ch, l in (("ig1", 202), ("ig2", 201)):
            c0 = mq(repr(e2[name]["T3"][ch]["tail_ge_Bcut"]["c0_eff_quadratic_lb"]))
            row[ch] = mp.nstr(rho[l] * mq("0.999") * (c0 / dg) ** (mp.mpf(1) / 3), 10)
        bh[name] = row
    out["rho_coord"] = {"ig1_l202": mp.nstr(rho[202], 12), "ig2_l201": mp.nstr(rho[201], 12)}
    out["b_hmrv_max"] = bh
    pi_min = min(mp.mpf(v) for v in bh["pi"].values())
    out["b_hmrv_min_pi"] = mp.nstr(pi_min, 10)
    out["report_claim_b_hmrv_ge_3p649e25_holds"] = bool(pi_min >= mq("3.649e25"))
    (HERE / "p4_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1)[:4000])


if __name__ == "__main__":
    main()
