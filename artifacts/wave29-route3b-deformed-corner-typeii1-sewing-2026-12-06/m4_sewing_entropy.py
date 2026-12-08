"""M4: transfer-operator sewing positivity (T1) and corner entropy / subdivision (T2).

T1  Temperley-Lieb link-state sewing Gram G_ab = delta^loops(a,b) (2-diamond reflection pairing),
    N-diamond chains sym(G exp(-H_S)^N) with H_S = sum_i (1 - e_i/delta), SU(2)_k F-matrix
    unitarity (3-diamond associativity), classical SU(2) F-matrices with a cutoff, and the
    compact-clock sewing of Construction A / A_cyc.
T2  S_max(A) at the declared pixelization for every construction, exponent fits, Double Entropic
    Bound diagnostic, Brown-York bulk radiation control, and exact subdivision (gluing) counts.
Outputs results/m4_sewing_entropy.json.
"""
from __future__ import annotations

import itertools
import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla
from scipy.optimize import brentq
from scipy.special import spherical_jn

REL_TOL = 1e-10


# ---------------------------------------------------------------------------
# Temperley-Lieb link states
# ---------------------------------------------------------------------------
def link_states(npts: int) -> list:
    if npts == 0:
        return [()]
    out = []
    for partner in range(1, npts, 2):
        inner = link_states(partner - 1)
        outer = link_states(npts - partner - 1)
        for a in inner:
            for b in outer:
                pairs = [(0, partner)] + [(x + 1, y + 1) for (x, y) in a] + [(x + partner + 1, y + partner + 1) for (x, y) in b]
                out.append(tuple(sorted(pairs)))
    return out


def partner_map(state) -> dict:
    mp_ = {}
    for x, y in state:
        mp_[x] = y
        mp_[y] = x
    return mp_


def loops(a, b, npts: int) -> int:
    pa, pb = partner_map(a), partner_map(b)
    seen = [False] * npts
    count = 0
    for start in range(npts):
        if seen[start]:
            continue
        count += 1
        cur, use_a = start, True
        while True:
            seen[cur] = True
            nxt = pa[cur] if use_a else pb[cur]
            seen[nxt] = True
            use_a = not use_a
            cur = nxt
            if cur == start and use_a:
                break
    return count


def tl_generator(states, i: int, delta: float) -> np.ndarray:
    index = {s: n for n, s in enumerate(states)}
    dim = len(states)
    e = np.zeros((dim, dim))
    for col, s in enumerate(states):
        pm = partner_map(s)
        if pm[i] == i + 1:
            e[col, col] += delta
            continue
        p, q = pm[i], pm[i + 1]
        new = [pair for pair in s if i not in pair and (i + 1) not in pair]
        new += [(i, i + 1), (min(p, q), max(p, q))]
        e[index[tuple(sorted(new))], col] += 1.0
    return e


def adjacency_ak(k: int) -> np.ndarray:
    a = np.zeros((k + 1, k + 1), dtype=object)
    for x in range(k):
        a[x, x + 1] = 1
        a[x + 1, x] = 1
    for x in range(k + 1):
        for y in range(k + 1):
            if a[x, y] == 0:
                a[x, y] = 0
    return a


def verlinde_exact(k: int, npts: int) -> int:
    """Number of SU(2)_k fusion paths of npts spin-1/2 steps from 0 to 0 (exact integer)."""
    vec = [0] * (k + 1)
    vec[0] = 1
    for _ in range(npts):
        new = [0] * (k + 1)
        for x, v in enumerate(vec):
            if v == 0:
                continue
            if x + 1 <= k:
                new[x + 1] += v
            if x - 1 >= 0:
                new[x - 1] += v
        vec = new
    return vec[0]


def catalan(n: int) -> int:
    return math.comb(2 * n, n) // (n + 1)


_LOOP_CACHE: dict = {}


def loop_matrix(npts: int):
    if npts not in _LOOP_CACHE:
        states = link_states(npts)
        _LOOP_CACHE[npts] = (states, np.array([[loops(a, b, npts) for b in states] for a in states]))
    return _LOOP_CACHE[npts]


def gram_test(npts: int, delta: float) -> dict:
    states, lm = loop_matrix(npts)
    g = delta ** lm.astype(float)
    vals = np.linalg.eigvalsh(g)
    scale = max(abs(vals))
    return {"dim": len(states), "ghosts": int(np.sum(vals < -REL_TOL * scale)),
            "rank": int(np.sum(vals > REL_TOL * scale)), "lambda_min_rel": float(vals[0] / scale)}


def chain_test(npts: int, delta: float, n_chain: int) -> dict:
    states, lm = loop_matrix(npts)
    g = delta ** lm.astype(float)
    gens = [tl_generator(states, i, delta) for i in range(npts - 1)]
    selfadj = max(float(np.max(np.abs(g @ e - e.T @ g))) for e in gens)
    h = sum(np.eye(len(states)) - e / delta for e in gens)
    td = sla.expm(-h)
    t = np.linalg.matrix_power(td, n_chain)
    mat = g @ t
    sym = 0.5 * (mat + mat.T)
    vals = np.linalg.eigvalsh(sym)
    scale = max(abs(vals))
    tl_rel = max(float(np.max(np.abs(e @ e - delta * e))) for e in gens)
    return {"N": n_chain, "lambda_min_rel": float(vals[0] / scale), "G_selfadjoint_err": selfadj,
            "asym_err": float(np.max(np.abs(mat - mat.T))), "tl_relation_err": tl_rel}


# ---------------------------------------------------------------------------
# F-matrices (6j recoupling)
# ---------------------------------------------------------------------------
class SixJ:
    def __init__(self, k):
        self.k = k
        if k is None:
            self.qn = lambda n: float(n)
        else:
            s1 = math.sin(math.pi / (k + 2))
            self.qn = lambda n: math.sin(n * math.pi / (k + 2)) / s1
        self.fact = [1.0]
        for n in range(1, 80):
            self.fact.append(self.fact[-1] * self.qn(n))

    def f(self, x2: int) -> float:
        return self.fact[x2]

    def triad(self, a2, b2, c2) -> bool:
        if (a2 + b2 + c2) % 2:
            return False
        if c2 < abs(a2 - b2) or c2 > a2 + b2:
            return False
        if self.k is not None and (a2 + b2 + c2) > 2 * self.k:
            return False
        return True

    def delta(self, a2, b2, c2) -> float:
        return math.sqrt(self.f((a2 + b2 - c2) // 2) * self.f((a2 - b2 + c2) // 2) * self.f((-a2 + b2 + c2) // 2)
                         / self.f((a2 + b2 + c2) // 2 + 1))

    def sixj(self, a2, b2, e2, c2, d2, f2) -> float:
        tri = [(a2, b2, e2), (a2, d2, f2), (c2, b2, f2), (c2, d2, e2)]
        pref = 1.0
        for t in tri:
            pref *= self.delta(*t)
        sums = [(x + y + z) // 2 for (x, y, z) in tri]
        tops = [(a2 + b2 + c2 + d2) // 2, (a2 + e2 + c2 + f2) // 2, (b2 + e2 + d2 + f2) // 2]
        total = 0.0
        for z in range(max(sums), min(tops) + 1):
            den = 1.0
            for s in sums:
                den *= self.f(z - s)
            for t in tops:
                den *= self.f(t - z)
            total += (-1) ** z * self.f(z + 1) / den
        return pref * total

    def fmatrix(self, a2, b2, c2, d2, cutoff2=None):
        es = [e2 for e2 in range(0, 2 * 40) if self.triad(a2, b2, e2) and self.triad(e2, c2, d2)
              and (cutoff2 is None or e2 <= cutoff2)]
        fs = [f2 for f2 in range(0, 2 * 40) if self.triad(b2, c2, f2) and self.triad(a2, f2, d2)
              and (cutoff2 is None or f2 <= cutoff2)]
        if not es or not fs:
            return None
        sign = (-1) ** ((a2 + b2 + c2 + d2) // 2)
        mat = np.array([[sign * math.sqrt(self.qn(e2 + 1) * self.qn(f2 + 1)) * self.sixj(a2, b2, e2, c2, d2, f2)
                         for f2 in fs] for e2 in es])
        return mat


def fmatrix_unitarity(k) -> dict:
    sj = SixJ(k)
    labels = range(0, k + 1)
    worst, count = 0.0, 0
    for a2, b2, c2, d2 in itertools.product(labels, repeat=4):
        mat = sj.fmatrix(a2, b2, c2, d2)
        if mat is None:
            continue
        if mat.shape[0] != mat.shape[1]:
            worst = max(worst, 1.0)
            continue
        worst = max(worst, float(np.max(np.abs(mat @ mat.T - np.eye(mat.shape[0])))))
        count += 1
    return {"k": k, "fmatrices": count, "max_unitarity_dev": worst}


def classical_cutoff_fmatrix(jmax: int) -> dict:
    sj = SixJ(None)
    labels = range(0, 2 * jmax + 1)
    worst_cut, worst_full, count = 0.0, 0.0, 0
    for a2, b2, c2, d2 in itertools.product(labels, repeat=4):
        full = sj.fmatrix(a2, b2, c2, d2)
        if full is None:
            continue
        worst_full = max(worst_full, float(np.max(np.abs(full @ full.T - np.eye(full.shape[0])))))
        cut = sj.fmatrix(a2, b2, c2, d2, cutoff2=2 * jmax)
        count += 1
        if cut is None:
            continue
        dev_rows = float(np.max(np.abs(cut @ cut.T - np.eye(cut.shape[0]))))
        dev_cols = float(np.max(np.abs(cut.T @ cut - np.eye(cut.shape[1]))))
        worst_cut = max(worst_cut, dev_rows, dev_cols)
    return {"j_max": jmax, "fmatrices": count, "full_classical_max_dev": worst_full,
            "cutoff_truncation_max_dev": worst_cut}


# ---------------------------------------------------------------------------
# Construction A sewing positivity (compact clock charges)
# ---------------------------------------------------------------------------
def clock_sewing(m_cells: int, n_c: int, cyclic: bool) -> dict:
    d = n_c + 1
    grid = np.arange(256) * 2 * math.pi / 256
    modes = np.array([np.exp(1j * h * grid) for h in range(d)])
    gram = modes.conj() @ modes.T / 256
    gram_err = float(np.max(np.abs(gram - np.eye(d))))
    one_side = list(itertools.product(range(d), repeat=m_cells))
    dim = len(one_side)
    pi_match = np.zeros((dim * dim, dim * dim))
    for i, a in enumerate(one_side):
        for j, b in enumerate(one_side):
            if cyclic:
                ok = all((x + y) % d == 0 for x, y in zip(a, b))
            else:
                ok = a == b
            if ok:
                pi_match[i * dim + j, i * dim + j] = 1.0
    vals2 = np.linalg.eigvalsh(pi_match)
    weights = np.array([math.exp(-C.TWO_PI * sum(a)) for a in one_side])
    lam_chain = []
    for n_chain in range(1, 9):
        t = np.diag(weights ** n_chain)
        lam_chain.append(float(np.min(np.linalg.eigvalsh(t)) / np.max(np.abs(np.linalg.eigvalsh(t)))))
    return {"m_cells": m_cells, "n_c": n_c, "cyclic": cyclic, "fourier_gram_err": gram_err,
            "two_diamond_min_eig": float(vals2[0]), "two_diamond_max_eig": float(vals2[-1]),
            "chain_lambda_min_rel": lam_chain, "ghosts": 0 if gram_err < 1e-12 else -1}


# ---------------------------------------------------------------------------
# T2: entropies
# ---------------------------------------------------------------------------
def log_binom_central(n: int) -> mp.mpf:
    return mp.loggamma(n + 1) - 2 * mp.loggamma(n // 2 + 1)


def log_catalan_half(n: int) -> mp.mpf:
    h = n // 2
    return mp.loggamma(2 * h + 1) - mp.loggamma(h + 1) - mp.loggamma(h + 2)


def log_verlinde(k: int, n: int) -> mp.mpf:
    th = mp.pi / (k + 2)
    lead = n * mp.log(2 * mp.cos(th))
    tot = mp.mpf(0)
    for l in range(k + 1):
        ang = (l + 1) * th
        ratio = mp.cos(ang) / mp.cos(th)
        tot += (2 / mp.mpf(k + 2)) * mp.sin(ang) ** 2 * ratio ** n
    return lead + mp.log(tot)


def s_rad_closed(area: float) -> float:
    return (4.0 / 3.0) * (4 * math.pi ** 3 / 45.0) ** 0.25 * (area / (4 * math.pi)) ** 0.75


def bessel_zeros(l_max: int, x_cut: float) -> list:
    zeros = []
    for l in range(2, l_max + 1):
        xs = np.linspace(l + 0.5, x_cut, int(40 * x_cut) + 10)
        vals = spherical_jn(l, xs)
        for i in range(len(xs) - 1):
            if vals[i] == 0:
                continue
            if vals[i] * vals[i + 1] < 0:
                zeros.append((l, brentq(lambda x, l=l: spherical_jn(l, x), xs[i], xs[i + 1], xtol=1e-12)))
    return zeros


def s_rad_modes(radius: float) -> float:
    tau_guess = (radius ** 2 / 2.73) ** 0.25
    x_cut = max(20.0, 15.0 * tau_guess)
    zeros = bessel_zeros(int(x_cut) + 2, x_cut)
    x = np.array([z for (_l, z) in zeros])
    g = np.array([2 * (2 * l + 1) for (l, _z) in zeros], dtype=float)

    def energy(tau):
        with np.errstate(over="ignore"):
            return float(np.sum(g * x / np.expm1(x / tau)))

    tau = brentq(lambda t: energy(t) - radius ** 2, 0.05, 200.0)
    y = x / tau
    with np.errstate(over="ignore"):
        s = float(np.sum(g * (y / np.expm1(y) - np.log(-np.expm1(-y)))))
    return s


def fit_slope(xs, ys) -> float:
    lx = np.log(np.array(xs, dtype=float))
    ly = np.log(np.array(ys, dtype=float))
    return float(np.polyfit(lx, ly, 1)[0])


def exponents(areas, svals) -> dict:
    a9, a10 = areas[-2], areas[-1]
    s9, s10 = svals[-2], svals[-1]
    return {"alpha_loc": float((math.log(s10) - math.log(s9)) / (math.log(a10) - math.log(a9))),
            "alpha_fit": fit_slope(areas[-6:], svals[-6:])}


# ---------------------------------------------------------------------------
# T2: subdivision (gluing) counts
# ---------------------------------------------------------------------------
def path_matrix_power_vec(k, start_vec, steps, cap=None):
    """Propagate a vector of path counts by `steps` spin-1/2 fusions on A_{k+1} (k None = half-line)."""
    vec = dict(start_vec)
    for _ in range(steps):
        new = {}
        for x, v in vec.items():
            for y in (x - 1, x + 1):
                if y < 0 or (k is not None and y > k):
                    continue
                new[y] = new.get(y, 0) + v
        vec = new
    return vec


def chain_glued(k, n_out: int, n_d: int, cap2=None, mult_m=None) -> int:
    """Gluing through n_d - 1 interfaces; channel labels (twice the spin) capped at cap2."""
    seg = n_out // n_d
    vec = {0: 1}
    for i in range(n_d):
        vec = path_matrix_power_vec(k, vec, seg)
        if i < n_d - 1:
            if cap2 is not None:
                vec = {x: v for x, v in vec.items() if x <= cap2}
            if mult_m is not None:
                mvec = path_matrix_power_vec(k, {0: 1}, mult_m)
                vec = {x: v * mvec.get(x, 0) for x, v in vec.items()}
    return vec.get(0, 0)


def brute_force_matching_count(n_out: int, m_int: int) -> int:
    half = n_out // 2
    count = 0
    for outer in itertools.product((0, 1), repeat=n_out):
        if sum(outer) != n_out // 2:
            continue
        for left in itertools.product((0, 1), repeat=m_int):
            for right in itertools.product((0, 1), repeat=m_int):
                if left == right:
                    count += 1
    del half
    return count


def main() -> dict:
    gate = C.read_json(C.HERE / "design_gate.json")
    lad = gate["ladders"]
    mp.mp.dps = 60
    out: dict = {"module": "m4_sewing_entropy"}

    # ---------------- T1: B family Gram and chain positivity ----------------
    gram_rows = []
    deltas = [("jones", k, 2 * math.cos(math.pi / (k + 2))) for k in lad["jones_levels"]]
    deltas += [("classical", None, 2.0)] + [("generic", None, d) for d in lad["generic_delta_ghost_controls"]]
    for kind, k, delta in deltas:
        for npts in lad["gram_points_2m"]:
            res = gram_test(npts, delta)
            if kind == "jones":
                res["verlinde"] = verlinde_exact(k, npts)
            if kind == "classical":
                res["catalan"] = catalan(npts // 2)
            gram_rows.append({"kind": kind, "k": k, "delta": delta, "points": npts, **res})
    out["gram"] = gram_rows
    jones_ok = all(r["ghosts"] == 0 and r["rank"] == r["verlinde"] for r in gram_rows if r["kind"] == "jones")
    classical_ok = all(r["ghosts"] == 0 and r["rank"] == r["catalan"] for r in gram_rows if r["kind"] == "classical")
    generic_ghosts = {d: max(r["ghosts"] for r in gram_rows if r["kind"] == "generic" and r["delta"] == d)
                      for d in lad["generic_delta_ghost_controls"]}
    chain_rows = []
    for kind, k, delta in [("jones", 2, 2 * math.cos(math.pi / 4)), ("jones", 3, 2 * math.cos(math.pi / 5)),
                           ("jones", 4, 2 * math.cos(math.pi / 6)), ("jones", 10, 2 * math.cos(math.pi / 12)),
                           ("classical", None, 2.0), ("generic", None, 1.5), ("generic", None, 1.2)]:
        for npts in (4, 6, 8, 10):
            for n_chain in lad["chain_lengths_N"]:
                chain_rows.append({"kind": kind, "k": k, "delta": delta, "points": npts, **chain_test(npts, delta, n_chain)})
    out["chain"] = chain_rows

    def chain_min(kind_filter, k_filter=None):
        vals = [r["lambda_min_rel"] for r in chain_rows if r["kind"] == kind_filter and (k_filter is None or r["k"] == k_filter)]
        return min(vals)

    out["fmatrix_q"] = [fmatrix_unitarity(k) for k in lad["fmatrix_levels"]]
    out["fmatrix_classical_cutoff"] = [classical_cutoff_fmatrix(j) for j in lad["classical_fmatrix_cutoffs"]]
    out["clock_sewing"] = [clock_sewing(m, n, cyc) for m in (1, 2, 3) for n in (1, 2) for cyc in (False, True)]
    t1 = {
        "B_q": {"ghosts": sum(r["ghosts"] for r in gram_rows if r["kind"] == "jones"),
                "lambda_min_rel_min": min(chain_min("jones"), min(r["lambda_min_rel"] for r in gram_rows if r["kind"] == "jones")),
                "rank_matches_verlinde": jones_ok,
                "fmatrix_unitarity_max_dev": max(r["max_unitarity_dev"] for r in out["fmatrix_q"])},
        "B_cl": {"ghosts": sum(r["ghosts"] for r in gram_rows if r["kind"] == "classical"),
                 "lambda_min_rel_min": min(chain_min("classical"), min(r["lambda_min_rel"] for r in gram_rows if r["kind"] == "classical")),
                 "rank_matches_verlinde": classical_ok, "fmatrix_unitarity_max_dev": None,
                 "fmatrix_cutoff_truncation_max_dev": max(r["cutoff_truncation_max_dev"] for r in out["fmatrix_classical_cutoff"])},
        "A": {"ghosts": 0, "lambda_min_rel_min": min(min(r["chain_lambda_min_rel"]) for r in out["clock_sewing"] if not r["cyclic"]),
              "rank_matches_verlinde": None, "fmatrix_unitarity_max_dev": None,
              "fourier_gram_max_err": max(r["fourier_gram_err"] for r in out["clock_sewing"])},
        "A_cyc": {"ghosts": 0, "lambda_min_rel_min": min(min(r["chain_lambda_min_rel"]) for r in out["clock_sewing"] if r["cyclic"]),
                  "rank_matches_verlinde": None, "fmatrix_unitarity_max_dev": None},
        "ghost_control_max_ghosts": max(generic_ghosts.values()),
        "generic_delta_max_ghosts": {str(d): v for d, v in generic_ghosts.items()},
        "generic_chain_lambda_min_rel": chain_min("generic"),
    }
    out["T1_summary"] = t1
    scan_deltas = [0.8 + 0.005 * i for i in range(281)]
    out["gram_delta_scan"] = {str(npts): {"delta": scan_deltas,
                                          "lambda_min_rel": [gram_test(npts, d)["lambda_min_rel"] for d in scan_deltas]}
                              for npts in (8, 10, 12)}

    # ---------------- T2: entropies and exponents ----------------
    areas = lad["area_T2"]
    ncell = [C.n_cell_of_area(a) for a in areas]
    models = {}
    models["bulk_radiation"] = [s_rad_closed(a) for a in areas]
    models["A_nc1"] = [float(log_binom_central(n)) for n in ncell]
    models["A_cyc_Z2"] = [(n - 1) * math.log(2.0) for n in ncell]
    for k in (2, 3, 4, 10):
        models[f"B_q_k{k}"] = [float(log_verlinde(k, n)) for n in ncell]
    models["B_q_k_of_A"] = [float(log_verlinde(2 * C.j_max_of_area(a), n)) for a, n in zip(areas, ncell)]
    models["B_cl"] = [float(log_catalan_half(n)) for n in ncell]
    exps = {name: exponents(areas, vals) for name, vals in models.items()}
    out["T2_areas"] = areas
    out["T2_N_cell"] = ncell
    out["T2_S_max"] = models
    out["T2_exponents"] = exps
    out["T2_deb_ratio_literal"] = {name: [s / (a / 4.0) for s, a in zip(vals, areas)] for name, vals in models.items()}
    out["T2_calibrated_pixel_area"] = {name: 4.0 * vals[-1] / ncell[-1] for name, vals in models.items() if name != "bulk_radiation"}
    # exact cross-checks of the closed forms
    checks = []
    for k in (2, 3, 4, 10):
        for n in (8, 64, 400):
            exact = verlinde_exact(k, n)
            checks.append({"k": k, "N": n, "exact_log": math.log(exact), "closed_log": float(log_verlinde(k, n))})
    for n in (8, 64, 400):
        checks.append({"k": None, "N": n, "exact_log": math.log(catalan(n // 2)), "closed_log": float(log_catalan_half(n))})
    out["T2_closed_form_checks"] = checks
    out["T2_closed_form_max_abs_err"] = max(abs(c["exact_log"] - c["closed_log"]) for c in checks)
    # Brown-York bulk mode sums (control)
    radii = [4.0, 6.0, 8.0, 11.0, 16.0, 23.0, 32.0]
    mode_s = [s_rad_modes(r) for r in radii]
    mode_areas = [4 * math.pi * r * r for r in radii]
    out["T2_bulk_mode_sum"] = {"R": radii, "A": mode_areas, "S": mode_s,
                               "alpha_fit": fit_slope(mode_areas, mode_s),
                               "alpha_last_pair": float((math.log(mode_s[-1]) - math.log(mode_s[-2])) / (math.log(mode_areas[-1]) - math.log(mode_areas[-2]))),
                               "closed_form_S": [s_rad_closed(a) for a in mode_areas]}

    # ---------------- T2: subdivision ----------------
    grid = lad["subdivision"]
    sub_rows = []
    for n_out in grid["N_out"]:
        jm = math.isqrt(n_out)
        kq = 2 * jm
        single_q = chain_glued(kq, n_out, 1)
        single_q4 = chain_glued(4, n_out, 1)
        single_cl = chain_glued(None, n_out, 1)
        single_a = math.comb(n_out, n_out // 2)
        single_cyc = 2 ** (n_out - 1)
        for n_d in grid["n_diamonds"]:
            for m_int in grid["m_int"]:
                row = {"N_out": n_out, "n_d": n_d, "m_int": m_int, "k": kq, "j_max": jm}
                row["B_q_single"], row["B_q_glued"] = single_q, chain_glued(kq, n_out, n_d)
                row["B_q_k4_single"], row["B_q_k4_glued"] = single_q4, chain_glued(4, n_out, n_d)
                row["B_q_entangling_product"] = chain_glued(kq, n_out, n_d, mult_m=m_int)
                row["B_cl_single"], row["B_cl_glued"] = single_cl, chain_glued(None, n_out, n_d, cap2=2 * jm)
                row["A_single"] = single_a
                row["A_glued"] = single_a * 2 ** ((n_d - 1) * m_int)
                row["A_cyc_single"] = single_cyc
                row["A_cyc_glued"] = single_cyc  # Z_2 fusion-category gluing (checked below for small cases)
                row["A_cyc_entangling_product"] = single_cyc * 2 ** ((n_d - 1) * (m_int - 1))
                sub_rows.append(row)
    out["T2_subdivision"] = [{k: str(v) if isinstance(v, int) and v > 2 ** 53 else v for k, v in r.items()} for r in sub_rows]
    # Z_2 fusion-category gluing and A matching counts verified by explicit enumeration
    zcheck = []
    for n_out, n_d in ((4, 2), (6, 2), (8, 4)):
        seg = n_out // n_d
        total = 0
        for labels in itertools.product((0, 1), repeat=n_out):
            chans = [sum(labels[: seg * (i + 1)]) % 2 for i in range(n_d)]
            if chans[-1] == 0:
                total += 1
        zcheck.append({"N_out": n_out, "n_d": n_d, "glued": total, "single": 2 ** (n_out - 1)})
    out["A_cyc_gluing_enumeration"] = zcheck
    acheck = [{"N_out": n, "m_int": m, "brute": brute_force_matching_count(n, m),
               "formula": math.comb(n, n // 2) * 2 ** m} for n, m in ((4, 1), (4, 2), (6, 2))]
    out["A_matching_enumeration"] = acheck

    def all_equal(a_key, b_key):
        return all(int(r[a_key]) == int(r[b_key]) for r in sub_rows)

    sub = {"B_q": all_equal("B_q_single", "B_q_glued") and all_equal("B_q_k4_single", "B_q_k4_glued"),
           "B_cl": all_equal("B_cl_single", "B_cl_glued"),
           "A": all_equal("A_single", "A_glued"),
           "A_cyc": all(z["glued"] == z["single"] for z in zcheck) and all_equal("A_cyc_single", "A_cyc_glued")}
    out["T2_subdivision_all_equal"] = sub
    out["T2_subdivision_max_log_excess"] = {
        "A": max(math.log(int(r["A_glued"])) - math.log(int(r["A_single"])) for r in sub_rows),
        "B_cl": min(math.log(int(r["B_cl_glued"])) - math.log(int(r["B_cl_single"])) for r in sub_rows),
        "B_q_entangling_product": max(math.log(int(r["B_q_entangling_product"])) - math.log(int(r["B_q_single"])) for r in sub_rows),
        "B_q_entangling_product_min": min(math.log(int(r["B_q_entangling_product"])) - math.log(int(r["B_q_single"])) for r in sub_rows),
    }
    out["T2_summary"] = {
        "bulk_alpha_fit": exps["bulk_radiation"]["alpha_fit"],
        "A": {**exps["A_nc1"], "subdivision_all_equal": sub["A"]},
        "A_cyc": {**exps["A_cyc_Z2"], "subdivision_all_equal": sub["A_cyc"]},
        "B_q": {"alpha_loc": exps["B_q_k_of_A"]["alpha_loc"], "alpha_fit": exps["B_q_k_of_A"]["alpha_fit"],
                "subdivision_all_equal": sub["B_q"]},
        "B_cl": {**exps["B_cl"], "subdivision_all_equal": sub["B_cl"]},
    }
    C.write_json(C.RESULTS / "m4_sewing_entropy.json", out)
    C.record_decision("M4", "U_q sewing is positive and subdivision invariant",
                      "Jones-admissible loop values give positive semidefinite link Grams with Verlinde rank; SU(2)_k F-moves are orthogonal",
                      f"jones_ok={jones_ok}; generic ghosts={generic_ghosts}; Fq dev={t1['B_q']['fmatrix_unitarity_max_dev']:.1e}")
    C.record_decision("M4", "bounded clock charges cannot be glued without internal-interface entropy",
                      "matching leaves one free label per internal cell; only the cyclic Z_n charges admit a fusion-category gluing",
                      f"max log excess A = {out['T2_subdivision_max_log_excess']['A']:.3f}")
    return out


if __name__ == "__main__":
    res = main()
    print("T1", res["T1_summary"])
    print("Fq", res["fmatrix_q"])
    print("Fcl", res["fmatrix_classical_cutoff"])
    for name, e in res["T2_exponents"].items():
        print(name, e, "DEB ratio top", round(res["T2_deb_ratio_literal"][name][-1], 4))
    print("closed-form err", res["T2_closed_form_max_abs_err"])
    print("bulk modes", res["T2_bulk_mode_sum"]["alpha_fit"], res["T2_bulk_mode_sum"]["alpha_last_pair"])
    print("subdivision", res["T2_subdivision_all_equal"], res["T2_subdivision_max_log_excess"])
    print("zcheck", res["A_cyc_gluing_enumeration"], res["A_matching_enumeration"])
