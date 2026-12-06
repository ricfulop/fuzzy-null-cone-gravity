"""Track 24N Stage B: closed-sector spectrum with the Stueckelberg D-terms (I3) and the I4 diagnostics.

Numerical (mpmath at dps 100): the F-term Hessian from the copied 24L engine, the D-term Hessian (exact
formula at the D-flat point, checked against finite differences), the Goldstone projection, the vector
masses and the massive-vector-multiplet relation m_s^2 = m_V^2 - 2 (AdS units).
Exact: the open certified-flat count (iwasawa.py), the twisted fixed-torus count and the n-table.

Normalisation (an assumption, decisions.tsv): V = 8 V_F + sum_s (1/2) (Re f_s)^-1 D_s^2 with
Re f_s = (N_s/2) sum_K q_sK Re Phi_K and D_s = (N_s/2) sum_K chi_sK / Re Phi_K (Villadoro-Zwirner
hep-th/0602120 conventions mapped to this W; gauge shift delta Im Phi_K = N_s chi_sK). The massless count
and the BF status do not depend on the overall D-term normalisation (m_s^2 - m_V^2 = -2 for any positive one).
"""
import common
import mpmath as mp
import sympy as sp
import iwasawa as iw
import stagea

GATE = common.load_json("design_gate.json")
TH = GATE["thresholds"]
CAND = GATE["candidate"]
DPS = int(TH["dps"])
PRED_EXP = {"g_s": sp.Rational(-1, 8), "L_T": sp.Rational(1, 8), "L_2": sp.Rational(1, 4), "L_H": sp.Rational(3, 8),
            "LKK2_over_LH2": sp.Rational(-1, 4)}


def _canon_factors(phi):
    # sqrt(G)^-1 per real coordinate (K = -log(2x) per field, n = 1): 2x
    out = []
    for p in phi:
        out += [2 * mp.re(p), 2 * mp.re(p)]
    return out


def _canon(H, gh):
    n = H.rows
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = H[i, j] * gh[i] * gh[j] / 2
    return M


def _gram_schmidt(vecs, n):
    basis = []
    for v in vecs:
        w = mp.matrix(v)
        for q in basis:
            w = w - (q.T * w)[0, 0] * q
        nr = mp.norm(w)
        if nr > mp.mpf(10) ** (-DPS // 2):
            basis.append(w / nr)
    return basis


def n_table(pmax=8):
    k = CAND["k"]
    f1 = CAND["flux"]["f1"]
    rows, vals = [], {x: [] for x in PRED_EXP}
    for p in range(1, pmax + 1):
        pt = stagea.inverse_flux_map(k, f1, -20 * p, 20 * p, 400 * p ** 4)
        LH = 2 * pt["L_2"] * pt["L_3"] / (k * pt["L_T"])
        lam1 = 4 * sp.pi ** 2 / sp.Max(pt["L_2"], pt["L_3"]) ** 2
        q = {"g_s": pt["g_s"], "L_T": pt["L_T"], "L_2": pt["L_2"], "L_H": LH, "LKK2_over_LH2": 1 / (lam1 * LH ** 2)}
        for x in q:
            vals[x].append(sp.simplify(q[x]))
        rows.append({"p": p, "n": p ** 4, **{x: float(v) for x, v in q.items()},
                     "spin2_m2LH2": float(lam1 * LH ** 2), "t_T": float(pt["L_T"] ** 2)})
    match, fitted = {}, {}
    for x, a in PRED_EXP.items():
        match[x] = all(sp.simplify(vals[x][p - 1] / vals[x][0] - sp.Integer(p) ** (4 * a)) == 0
                       for p in range(1, pmax + 1))
        xs = [mp.log(mp.mpf(p) ** 4) for p in range(1, pmax + 1)]
        ys = [mp.log(mp.mpf(str(sp.N(v, 40)))) for v in vals[x]]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        fitted[x] = float(sum((u - mx) * (w - my) for u, w in zip(xs, ys)) / sum((u - mx) ** 2 for u in xs))
    return rows, match, fitted


def spectrum(pair_id):
    mp.mp.dps = DPS
    d6 = common.load_json("d6_sector.json")
    pair = d6["pairs"][pair_id]
    extra = pair["extra"]
    sector = d6["sector_counts"]
    spec = next(p for p in GATE["pairs_in_test_order"] if p["id"] == pair_id)
    stacks = spec["stacks"]
    k = CAND["k"]
    fl = {x: sp.Integer(v) for x, v in CAND["flux"].items()}
    pt = stagea.candidate_point()
    model = stagea.eft_model(k, fl["f1"], fl["f2"], fl["f3"], fl["e0"])
    phi = stagea.eft_phi(pt)
    n = 2 * len(phi)
    F = max(abs(x) for x in model.fterms(phi))
    HF, V0F = model.hessian_fd(phi)
    gh = _canon_factors(phi)
    R = [mp.re(phi[3 + K]) for K in range(4)]
    names = list(stacks)
    N = {s: stacks[s]["N"] for s in names}
    q = {s: iw.q_charges(stacks[s]["w"]) for s in names}
    chi = {s: iw.chi_vector(stacks[s]["w"]) for s in names}
    f = {s: mp.mpf(N[s]) / 2 * sum(q[s][K] * R[K] for K in range(4)) for s in names}
    D = {s: mp.mpf(N[s]) / 2 * sum(chi[s][K] / R[K] for K in range(4)) for s in names}

    def VD_of_R(Rv):
        tot = mp.mpf(0)
        for s in names:
            fs = mp.mpf(N[s]) / 2 * sum(q[s][K] * Rv[K] for K in range(4))
            Ds = mp.mpf(N[s]) / 2 * sum(chi[s][K] / Rv[K] for K in range(4))
            tot += Ds ** 2 / (2 * fs)
        return tot
    HD = mp.matrix(n, n)
    idx = [2 * (3 + K) for K in range(4)]           # real parts of Phi_K
    for a in range(4):
        for b in range(4):
            HD[idx[a], idx[b]] = sum((mp.mpf(N[s]) / 2) ** 2 * chi[s][a] * chi[s][b] / (R[a] ** 2 * R[b] ** 2) / f[s]
                                     for s in names)
    # finite-difference check of the D-term Hessian (4 x 4 block)
    h = mp.mpf(10) ** (-DPS // 4)
    fd_dev = mp.mpf(0)
    def VD_shift(da, db, a, b):
        Rv = list(R)
        Rv[a] += da * h
        Rv[b] += db * h
        return VD_of_R(Rv)
    for a in range(4):
        for b in range(4):
            if a == b:
                val = (-VD_shift(2, 0, a, a) + 16 * VD_shift(1, 0, a, a) - 30 * VD_of_R(R)
                       + 16 * VD_shift(-1, 0, a, a) - VD_shift(-2, 0, a, a)) / (12 * h * h)
            else:
                val = (VD_shift(1, 1, a, b) - VD_shift(1, -1, a, b) - VD_shift(-1, 1, a, b)
                       + VD_shift(-1, -1, a, b)) / (4 * h * h)
            fd_dev = max(fd_dev, abs(val - HD[idx[a], idx[b]]))
    H = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            H[i, j] = 8 * HF[i, j] + HD[i, j]
    V0 = 8 * V0F
    L2 = 3 / abs(V0)
    MF = _canon(HF, gh)
    M = _canon(H, gh)
    evF = sorted(mp.eigsy(MF, eigvals_only=True))
    evF = [e * 3 / abs(V0F) for e in evF]
    n_flat = sum(1 for e in evF if abs(e) <= TH["massless_tol"])
    # Goldstone directions: delta Im Phi_K = N_s chi_sK (canonical: sqrt2 delta / gh)
    gold, gold_stacks = [], []
    for s in names:
        if any(chi[s]):
            v = [mp.mpf(0)] * n
            for K in range(4):
                v[2 * (3 + K) + 1] = mp.sqrt(2) * N[s] * chi[s][K] / gh[2 * (3 + K) + 1]
            gold.append(v)
            gold_stacks.append(s)
    Mv = max(mp.norm(M * mp.matrix(v)) for v in gold) if gold else mp.mpf(0)
    gb = _gram_schmidt(gold, n)
    eater_rank_num = len(gb)
    # F-flat axions are spanned by the Goldstones (null space of MF vs span of gb)
    evals, Q = mp.eigsy(MF)
    null = [mp.matrix([Q[i, j] for i in range(n)]) for j in range(n)
            if abs(evals[j] * 3 / abs(V0F)) <= TH["massless_tol"]]
    resid_null = max((mp.norm(v - sum(((g.T * v)[0, 0] * g for g in gb), mp.matrix(n, 1))) for v in null),
                     default=mp.mpf(0))
    comp = _gram_schmidt(gb + [[1 if i == j else 0 for i in range(n)] for j in range(n)], n)[len(gb):]
    m = len(comp)
    Mp = mp.matrix(m, m)
    for i in range(m):
        for j in range(m):
            Mp[i, j] = (comp[i].T * M * comp[j])[0, 0]
    phys = sorted(e * L2 for e in mp.eigsy(Mp, eigvals_only=True))
    # vector masses (canonical gauge fields): M_V^2_st = sum_K x_sK x_tK / (2 R_K^2) / sqrt(f_s f_t)
    MV = mp.matrix(len(names), len(names))
    for i, s in enumerate(names):
        for j, t in enumerate(names):
            MV[i, j] = sum(N[s] * chi[s][K] * N[t] * chi[t][K] / (2 * R[K] ** 2) for K in range(4)) / mp.sqrt(f[s] * f[t])
    mV = sorted(e * L2 for e in mp.eigsy(MV, eigvals_only=True))
    tol = mp.mpf(10) ** -20
    mV_massive = [x for x in mV if x > tol]
    pred_phys = sorted([x - 2 for x in mV_massive] + [10] * 3 + [18] * 3 + [70, 88])
    mult_dev = max(abs(x - y) for x, y in zip(phys, pred_phys)) if len(phys) == len(pred_phys) else mp.mpf(10) ** 300
    closed_massless = sum(1 for x in phys if abs(x) <= TH["massless_tol"])
    open_flat = int(extra["open_certified_flat_real_total"])
    twisted = int(sector["twisted_fixed_tori_k2"])
    computed = list(phys) + ([mp.mpf(0)] if open_flat > 0 else [])
    # exact gauge invariance of W under delta Phi_K = i eps N chi_K
    eps = sp.Symbol("eps", real=True)
    z = model.z
    w_inv = {}
    for s in names:
        sh = {z[3 + K]: z[3 + K] + sp.I * eps * N[s] * chi[s][K] for K in range(4)}
        w_inv[s] = sp.expand(model.W.subs(sh, simultaneous=True) - model.W) == 0
    i3 = {"fterm_max_abs": float(F), "dterm_max_abs": float(max(abs(x) for x in D.values())),
          "saxions_positive": all(mp.re(p) > 0 for p in phi), "eater_rank": int(extra["eater_rank"]),
          "n_W_flat_axions": int(n_flat), "chi_W_compatible": all(w_inv.values()) and all(extra["chi_sum_zero"].values()),
          "closed_massless_after_eating": int(closed_massless), "open_certified_flat_real": open_flat,
          "twisted_moduli_uncomputed": twisted, "min_physical_m2L2": float(min(computed))}
    rows, match, fitted = n_table()
    calib = extra["calibration_detail"]
    V = pt["L_T"] * pt["L_2"] * pt["L_3"]
    vols = {"t_T": float(pt["L_T"] ** 2), "t_2": float(pt["L_2"] ** 2), "t_3": float(pt["L_3"] ** 2),
            "O6_volume": float(V)}
    vols.update({"stack_" + t: v["ImOmega_period"] for t, v in calib.items()})
    spin2 = sp.simplify(4 * sp.pi ** 2 / pt["L_2"] ** 2 * pt["L_H"] ** 2)
    i4 = {"all_field_lower_bound": None, "spin2_m2L2": float(spin2), "g_s": float(pt["g_s"]),
          "min_volume": min(vols.values()), "exponent_match": match}
    return {
        "track": "24N", "kind": "Stage B closed-sector spectrum and I4 diagnostics", "pair": pair_id,
        "normalisation_assumption": ("V = 8 V_F + sum_s (1/2)(Re f_s)^-1 D_s^2 (Villadoro-Zwirner mapped to this W); "
                                     "massless count and BF status independent of it"),
        "numerical_dps": DPS,
        "F_term": {"fterm_max_abs": float(F), "V0_F": mp.nstr(V0F, 40),
                   "m2L2": [mp.nstr(x, 40) for x in evF], "n_flat_abs_le_1e-20": int(n_flat)},
        "D_term": {"D_s": {s: float(v) for s, v in D.items()}, "Re_f_s": {s: mp.nstr(v, 30) for s, v in f.items()},
                   "chi": chi, "hessian_fd_check_max_dev": float(fd_dev),
                   "W_gauge_invariant_exact": w_inv},
        "goldstones": {"stacks": gold_stacks, "eater_rank_numerical": eater_rank_num,
                       "max_norm_M_times_goldstone": float(Mv),
                       "F_flat_axions_in_goldstone_span_max_residual": float(resid_null)},
        "physical_closed_m2L2": [mp.nstr(x, 40) for x in phys], "n_physical_closed_real": len(phys),
        "vector_m2L2_all_stacks": [mp.nstr(x, 40) for x in mV], "vector_m2L2_massive": [mp.nstr(x, 40) for x in mV_massive],
        "multiplet_relation_ms2_eq_mV2_minus_2_max_dev": float(mult_dev),
        "strict_positive_hessian_closed": all(x > 0 for x in phys),
        "strict_positive_hessian_including_open_flat": all(x > 0 for x in computed),
        "charged_matter_not_computed": "intersection scalars m^2 L^2 = -2 at leading order (frozen statement, not gated)",
        "I3_measured": i3,
        "I4_measured": i4,
        "I4_diagnostics": {"volumes": vols, "n_table": rows, "fitted_exponents_in_n": fitted,
                           "predicted_exponents_in_n": {x: str(v) for x, v in PRED_EXP.items()},
                           "spin2_m2LH2_exact": str(spin2),
                           "kk_note": "spin-2 value is an upper bound on the gap; no all-field lower bound is computed"},
    }
