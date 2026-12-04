"""Probe 5 (proton protection) and probe 6 (Yukawa texture).

CERTIFIED parts (exact integer arithmetic): the (6Y, 3(B-L)) charge table, operator charges,
anomaly traces, the remnant-symmetry test for every listed vacuum class, the exhaustive search of
E8 -> SU(4) x Spin(10) -> SM x U(1)_{B-L} states for colour-neutral, charge-neutral fields with
nonzero 3(B-L), and the Leray-filtration rank bound.
NUMERICAL ESTIMATE parts (labelled, assumption-dependent): the lambda' lambda'' proton estimate.
"""
from fractions import Fraction
from itertools import product
from math import log10, sqrt

# ---------------------------------------------------------------- charges
# (6Y, 3(B-L), dim SU(3), dim SU(2)); left-chiral superfields.
FIELDS = {
    "Q": (1, 1, 3, 2), "u": (-4, -1, 3, 1), "d": (2, -1, 3, 1), "L": (-3, -3, 1, 2),
    "e": (6, 3, 1, 1), "N": (0, 3, 1, 1), "Hu": (3, 0, 1, 2), "Hd": (-3, 0, 1, 2),
}
OPERATORS = {
    "LQd": ("L", "Q", "d"), "LLe": ("L", "L", "e"), "udd": ("u", "d", "d"), "LHu": ("L", "Hu"),
    "QQQL": ("Q", "Q", "Q", "L"), "uude": ("u", "u", "d", "e"), "Nudd": ("N", "u", "d", "d"),
    "NLQd": ("N", "L", "Q", "d"), "NLHu": ("N", "L", "Hu"), "HuHd": ("Hu", "Hd"),
    "QuHu": ("Q", "u", "Hu"), "QdHd": ("Q", "d", "Hd"), "LeHd": ("L", "e", "Hd"), "NN": ("N", "N"),
}
MSSM_RPV = ("LQd", "LLe", "udd", "LHu")


def op_charge(name):
    return tuple(sum(FIELDS[f][k] for f in OPERATORS[name]) for k in (0, 1))


def anomalies():
    """Per family (Q,u,d,L,e,N) plus one Higgs pair; SU(2) doublets counted with index 1/2 x 2."""
    fam = ("Q", "u", "d", "L", "e", "N", "Hu", "Hd")
    mult = lambda f: FIELDS[f][2] * FIELDS[f][3]
    out = {}
    for a, b in ((1, 0), (0, 1), (3, 0), (2, 1), (1, 2), (0, 3)):
        out[f"Y{a}X{b}"] = sum(mult(f) * FIELDS[f][0] ** a * FIELDS[f][1] ** b for f in fam)
    out["SU3sq_Y"] = sum(FIELDS[f][3] * FIELDS[f][0] for f in fam if FIELDS[f][2] == 3)
    out["SU3sq_X"] = sum(FIELDS[f][3] * FIELDS[f][1] for f in fam if FIELDS[f][2] == 3)
    out["SU2sq_Y"] = sum(FIELDS[f][2] * FIELDS[f][0] for f in fam if FIELDS[f][3] == 2)
    out["SU2sq_X"] = sum(FIELDS[f][2] * FIELDS[f][1] for f in fam if FIELDS[f][3] == 2)
    return out


# ---------------------------------------------------------------- remnant symmetry
# VEV components as integer characters (2 T3, 6Y, 3(B-L)) of the torus U(1)_T3 x U(1)_Y x U(1)_X.
VEV_COMPONENTS = {"Hu0": (-1, 3, 0), "Hd0": (1, -3, 0), "N": (0, 0, 3), "nuL": (1, -3, -3)}
VACUA = {
    "higgs_only": ("Hu0", "Hd0"),
    "higgs_plus_N": ("Hu0", "Hd0", "N"),
    "higgs_plus_nuL": ("Hu0", "Hd0", "nuL"),
    "higgs_plus_N_plus_nuL": ("Hu0", "Hd0", "N", "nuL"),
    "N_only_intermediate": ("N",),
    "nuL_only_no_higgs": ("nuL",),
    "hypothetical_x6_field_plus_higgs": ("Hu0", "Hd0", "X6"),
}
HYPOTHETICAL = {"X6": (0, 0, 6)}


def hermite(rows):
    """Integer row echelon basis of the lattice spanned by rows (Euclid on columns)."""
    rows = [list(r) for r in rows if any(r)]
    basis = []
    ncol = len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = [r for r in rows if r[col] != 0]
        rest = [r for r in rows if r[col] == 0]
        while len(piv) > 1:
            piv.sort(key=lambda r: abs(r[col]))
            p = piv[0]
            new = [p]
            for r in piv[1:]:
                q = r[col] // p[col]
                r2 = [a - q * b for a, b in zip(r, p)]
                (new if r2[col] != 0 else rest).append(r2)
            piv = new
        if piv:
            p = piv[0] if piv[0][col] > 0 else [-a for a in piv[0]]
            basis.append(p)
        rows = [r for r in rest if any(r)]
    return basis


def in_lattice(vec, basis):
    v = list(vec)
    for row in basis:
        col = next(i for i, a in enumerate(row) if a)
        if v[col] % row[col]:
            return False
        q = v[col] // row[col]
        v = [a - q * b for a, b in zip(v, row)]
    return not any(v)


def remnant_analysis():
    """By Pontryagin duality the torus character (0, 0, x_O) of an SM-singlet operator is trivial on
    the stabiliser of the VEVs iff it lies in the Z-span of the VEV characters.  Colour and SU(2)
    centre elements act trivially on colour-neutral VEVs and on singlet operators."""
    charges = {**VEV_COMPONENTS, **HYPOTHETICAL}
    out = {}
    for vac, comps in VACUA.items():
        basis = hermite([charges[c] for c in comps])
        allowed = {op: in_lattice((0, 0, op_charge(op)[1]), basis) for op in ("LQd", "LLe", "udd", "LHu", "Nudd")}
        out[vac] = {"lattice_basis": basis, "rpv_allowed": allowed,
                    "dim4_rpv_forbidden_by_remnant": not any(allowed[o] for o in ("LQd", "LLe", "udd"))}
    return out


# ---------------------------------------------------------------- exhaustive state search
def spin10_weights():
    vec = []
    for i in range(5):
        for s in (1, -1):
            w = [0] * 5
            w[i] = s
            vec.append(tuple(Fraction(a) for a in w))
    spinor = []
    for signs in product((1, -1), repeat=5):
        if signs.count(-1) % 2 == 0:
            spinor.append(tuple(Fraction(s, 2) for s in signs))
    cospinor = [tuple(-a for a in w) for w in spinor]
    adj = []
    for i in range(5):
        for j in range(i + 1, 5):
            for si, sj in product((1, -1), repeat=2):
                w = [Fraction(0)] * 5
                w[i], w[j] = Fraction(si), Fraction(sj)
                adj.append(tuple(w))
    adj += [tuple(Fraction(0) for _ in range(5))] * 5
    return {"10": vec, "16": spinor, "16bar": cospinor, "45": adj}


def state_charges(mu):
    x = 2 * (mu[0] + mu[1] + mu[2])
    six_y = 3 * (mu[3] + mu[4]) + x
    two_t3 = mu[3] - mu[4]
    q_em = Fraction(two_t3, 2) + Fraction(six_y, 6)
    colour_zero = mu[0] == mu[1] == mu[2]
    return x, six_y, q_em, colour_zero


def neutral_state_search():
    """E8 >= SU(4) x Spin(10): 248 = (15,1) + (1,45) + (4,16) + (4bar,16bar) + (6,10).  The SU(4)
    factor only sets multiplicities (bundle cohomology), so every 4D state carries a Spin(10) weight
    from 1, 45, 16, 16bar or 10.  Search colour-zero, Q_em = 0 weights for 3(B-L) != 0.
    Colour-zero weight space is necessary for a colour-singlet component (a state of a non-singlet
    colour multiplet with zero colour weight would also be colour-charged; over-inclusion is safe)."""
    found = {}
    for rep, weights in spin10_weights().items():
        xs = sorted({int(state_charges(w)[0]) for w in weights
                     if state_charges(w)[3] and state_charges(w)[2] == 0})
        found[rep] = xs
    found["1"] = [0]
    nonzero = sorted({x for xs in found.values() for x in xs if x != 0})
    return {"x_values_of_neutral_colourless_states": found, "nonzero_x": nonzero,
            "any_even_nonzero_x": any(x % 2 == 0 for x in nonzero)}


# ---------------------------------------------------------------- lambda' lambda'' estimate (NUMERICAL)
# hep-ph/0406039 Eq. (6.110): |lambda'_{i2k} lambda''_{11k}| < 3e-27 (m/100 GeV)^2 [p -> K+ nubar],
# |lambda'_{l1k} lambda''_{11k}| < (2-3)e-27 (m/100 GeV)^2 [p -> pi0 l+], derived with the PDG-2004
# partial-lifetime limits 6.7e32 yr (K+ nubar) and 1.6e33 yr (pi0 e+).  The product enters the
# amplitude linearly, so the bound scales as tau^(-1/2); rescale to the frozen Super-K thresholds.
REVIEW_BOUND_KNU = 3e-27
REVIEW_BOUND_PIE = (2e-27, 3e-27)
PDG2004_TAU = {"Knu": 6.7e32, "pie": 1.6e33}
FROZEN_TAU = {"Knu": 5.9e33, "pie": 2.4e34}
V_EW = 174.0           # GeV, v = 246/sqrt(2)
M_S_TEV = 0.045        # GeV, strange mass run to ~1 TeV (assumption A6)

CENTRAL = {"v_R_GeV": 5e3, "M_star_GeV": 2.19e16, "c_pp": 1.0, "eps_over_mu": 1e-6, "tan_beta": 10.0,
           "m_squark_GeV": 3e3}
BOX = {"v_R_GeV": (2e3, 2e4), "M_star_GeV": (2.19e16, 2.4e18), "c_pp": (1e-6, 1.0),
       "eps_over_mu": (1e-9, 1e-5), "tan_beta": (5.0, 50.0), "m_squark_GeV": (1e3, 1e4)}
ASSUMPTIONS = {
    "A1": "lambda'' from W > c'' N u d d / M_star after <N> = v_R/sqrt2 (dressed udd; S10).",
    "A2": "M_star between the one-loop unification scale 2.19e16 GeV of 1503.01473 and the reduced Planck mass 2.4e18 GeV; c'' in [1e-6, 1] (no computed coefficient).",
    "A3": "lambda'_{i22} from the bilinear eps_i L_i Hu rotated into Hd: lambda' = (eps/mu) y_s; eps_i = Y_nu v_R/sqrt2 (1503.01473 Eq. 19).",
    "A4": "eps/mu in [1e-9, 1e-5]; the upper end corresponds to Y_nu about 3e-6 with mu about 1 TeV. A neutrino-mass-motivated sub-range is [3e-7, 1e-5] (Y_nu about 1e-7 to 3e-6 for a TeV-scale B-L gaugino seesaw; author estimate, not a source number).",
    "A5": "Single squark mass m for the exchanged d~_kR, in [1, 10] TeV; tan beta in [5, 50].",
    "A6": "m_s(1 TeV) = 0.045 GeV, y_s = m_s sqrt(1 + tan^2 beta)/174 GeV.",
    "A7": "Bound: hep-ph/0406039 Eq. (6.110) rescaled by sqrt(tau_2004/tau_frozen); hadronic matrix elements as in that review.",
    "A8": "No flavour suppression or cancellation beyond the diagonal y_s; the K+ nubar channel uses k = 2 (lambda''_112).",
}


def rescaled_bounds():
    knu = REVIEW_BOUND_KNU * sqrt(PDG2004_TAU["Knu"] / FROZEN_TAU["Knu"])
    pie = tuple(b * sqrt(PDG2004_TAU["pie"] / FROZEN_TAU["pie"]) for b in REVIEW_BOUND_PIE)
    return {"Knu_at_100GeV": knu, "pie_at_100GeV": list(pie)}


def estimate(p):
    y_s = M_S_TEV * sqrt(1 + p["tan_beta"] ** 2) / V_EW
    lam_p = p["eps_over_mu"] * y_s
    lam_pp = p["c_pp"] * p["v_R_GeV"] / (sqrt(2) * p["M_star_GeV"])
    direct_lam_p = p["v_R_GeV"] / (sqrt(2) * p["M_star_GeV"])          # N L Q d / M_star route
    bound = rescaled_bounds()["Knu_at_100GeV"] * (p["m_squark_GeV"] / 100.0) ** 2
    prod = lam_p * lam_pp
    return {"y_s": y_s, "lambda_prime": lam_p, "lambda_pp": lam_pp, "direct_lambda_prime": direct_lam_p,
            "product": prod, "bound": bound, "ratio": prod / bound}


NATURAL = {"c_pp": (0.1, 1.0), "eps_over_mu": (3e-7, 1e-5)}


def log_grid(box, n):
    keys = list(box)
    for idx in product(range(n), repeat=len(keys)):
        p = {}
        for k, i in zip(keys, idx):
            lo, hi = box[k]
            p[k] = 10 ** (log10(lo) + (log10(hi) - log10(lo)) * i / (n - 1))
        yield p


def proton_estimate(points_per_axis=5):
    central = estimate(CENTRAL)
    keys = list(BOX)
    ratios = [estimate(p)["ratio"] for p in log_grid(BOX, points_per_axis)]
    natural_box = {**BOX, **NATURAL}
    natural = [estimate(p)["ratio"] for p in log_grid(natural_box, points_per_axis)]
    up = ("v_R_GeV", "c_pp", "eps_over_mu", "tan_beta")
    worst = {k: (BOX[k][1] if k in up else BOX[k][0]) for k in keys}
    best = {k: (BOX[k][0] if k in up else BOX[k][1]) for k in keys}
    # Safety thresholds at the central point (others fixed): ratio is linear in c'' and eps/mu.
    need = {"c_pp_max": CENTRAL["c_pp"] / central["ratio"],
            "eps_over_mu_max": CENTRAL["eps_over_mu"] / central["ratio"],
            "m_squark_min_GeV": CENTRAL["m_squark_GeV"] * sqrt(central["ratio"])}
    at_planck = estimate({**CENTRAL, "M_star_GeV": 2.4e18})
    nat_low = estimate({**CENTRAL, "eps_over_mu": NATURAL["eps_over_mu"][0]})
    return {
        "label": "NUMERICAL ESTIMATE, assumption-dependent (A1-A8)",
        "assumptions": ASSUMPTIONS, "central_inputs": CENTRAL, "box": BOX, "natural_subrange": NATURAL,
        "rescaled_bounds": rescaled_bounds(), "central": central,
        "central_ratio_at_planck_mass": at_planck["ratio"],
        "central_ratio_at_low_natural_eps": nat_low["ratio"],
        "corner_worst_ratio": estimate(worst)["ratio"], "corner_best_ratio": estimate(best)["ratio"],
        "log_grid_points": len(ratios),
        "log_grid_fraction_safe_not_a_probability": sum(r < 1 for r in ratios) / len(ratios),
        "natural_grid_fraction_safe_not_a_probability": sum(r < 1 for r in natural) / len(natural),
        "natural_grid_min_ratio": min(natural), "natural_grid_max_ratio": max(natural),
        "central_safety_thresholds": need,
        "classification": "OPEN, plausibly unsafe",
    }


# ---------------------------------------------------------------- Yukawa filtration rank bound
def yukawa_rank_bound():
    """Leray filtration of pi2: X~ -> B2 (fibre E1).  H^1(V1) has type (0,1) (F^0), H^1(V2) type (1,0)
    (F^1), the physical Higgs doublets lie in the base H^1 summand (F^1).  Multiplicativity sends
    F^a x F^b x F^c into F^(a+b+c) H^3(O), and F^3 H^3 = H^3(B2, pi_* O) = 0 for a surface base.
    So lambda_ij = 0 whenever deg_i + deg_j + 1 >= 3."""
    import sympy as sp
    deg = [0, 1, 1]                      # family 1 from V1 (1R), families 2,3 from V2 (2R)
    forced_zero = [[deg[i] + deg[j] + 1 >= 3 for j in range(3)] for i in range(3)]
    syms = sp.symbols("y0:9")
    M = sp.Matrix(3, 3, lambda i, j: 0 if forced_zero[i][j] else syms[3 * i + j])
    generic_rank = M.rank()
    # Associated graded (split) bundle: additionally lambda_11 = 0 (two V1 legs through det V1).
    G = M.copy()
    G[0, 0] = 0
    det_full = sp.factor(M.det())
    return {"filtration_degrees": deg, "forced_zero_block": forced_zero,
            "generic_rank_with_filtration": generic_rank, "generic_rank_graded": G.rank(),
            "determinant": str(det_full), "rank3_possible": det_full != 0}


def run():
    return {
        "operator_charges": {k: op_charge(k) for k in OPERATORS},
        "anomalies": anomalies(),
        "remnants": remnant_analysis(),
        "neutral_states": neutral_state_search(),
        "proton": proton_estimate(),
        "yukawa": yukawa_rank_bound(),
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
