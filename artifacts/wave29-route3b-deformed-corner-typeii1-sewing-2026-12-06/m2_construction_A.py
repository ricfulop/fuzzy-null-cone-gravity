"""M2: Construction A (compact periodic Euclidean boost / KMS edge-mode clock) and A_cyc.

Finite crossed product: integer boost charge h (conjugate to the periodic Euclidean boost angle),
exact Z-shift dressing of Paper II's two-graviton boosts, compressed by
P_A = 1(h >= 0) 1(omega + h <= n_F(A)).  The dressed generators conserve H_mod = omega + h, so
inside a sector of fixed Q = omega + h the dressed compression equals the undressed budget
projector 1(omega <= Q): the clock floor plays the role of Paper I's budget edge.

Outputs results/m2_construction_A.json.
"""
from __future__ import annotations

import math
from fractions import Fraction

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.sparse as sps

X_KMS = math.exp(-C.TWO_PI)
FAMILIES = {
    "boltzmann_beta_2": ("boltzmann", 2.0),
    "boltzmann_beta_1": ("boltzmann", 1.0),
    "boltzmann_beta_0.5": ("boltzmann", 0.5),
    "boltzmann_beta_0.125": ("boltzmann", 0.125),
    "boltzmann_beta_0.03125": ("boltzmann", 0.03125),
    "uniform_tracial_fibre": ("uniform", None),
    "gamma_h28": ("gamma", 28),
    "gauss_c20_w2": ("gauss", (20.0, 2.0)),
}


# ---------------------------------------------------------------------------
# clock distributions on a fibre {0, ..., L}
# ---------------------------------------------------------------------------
def clock_weights(kind: str, param, length: int) -> np.ndarray:
    h = np.arange(length + 1, dtype=float)
    if kind == "kms":
        logw = -C.TWO_PI * h
    elif kind == "boltzmann":
        logw = -param * h
    elif kind == "uniform":
        logw = np.zeros_like(h)
    elif kind == "gamma":
        with np.errstate(divide="ignore"):
            logw = np.where(h > 0, param * np.log(np.maximum(h, 1.0)) - h, -np.inf)
    elif kind == "gauss":
        centre, width = param
        logw = -((h - centre) ** 2) / (2.0 * width * width)
    else:
        raise ValueError(kind)
    finite = np.isfinite(logw)
    w = np.zeros_like(h)
    if not finite.any():
        return None
    w[finite] = np.exp(logw[finite] - np.max(logw[finite]))
    return w / w.sum()


def relative_entropy(p: np.ndarray, q: np.ndarray) -> float:
    mask = p > 0
    return float(np.sum(p[mask] * (np.log(p[mask]) - np.log(q[mask]))))


def log_kms_weights(length: int) -> np.ndarray:
    """Exact log of the normalized KMS clock law on {0..L} (robust for tiny weights)."""
    h = np.arange(length + 1, dtype=float)
    log_z = float(mp.log((1 - mp.e ** (-2 * mp.pi * (length + 1))) / (1 - mp.e ** (-2 * mp.pi))))
    return -C.TWO_PI * h - log_z


# ---------------------------------------------------------------------------
# fibre profile of the probe and explicit dressed tensor-product check
# ---------------------------------------------------------------------------
def probe_fibre_profile(max_depth: int = 8) -> list:
    tg = C.TwoGraviton(5, 5)
    psi = tg.ket(2, 2, 3, 3)
    out = []
    for depth in range(max_depth + 1):
        blk, p = C.defect_block(tg.K[0], tg.K[1], tg.cost <= 9 + depth)
        out.append(float(np.linalg.norm(blk @ psi[p])))
    return out


def dressed_operator(gen: np.ndarray, cost: np.ndarray, h_lo: int, h_hi: int, cyclic_n: int | None = None):
    """Sparse dressed generator sum_ss' G_ss' |s><s'| (x) S^(cost_s' - cost_s) on clock [h_lo, h_hi]."""
    nh = h_hi - h_lo + 1
    rows, cols, vals = [], [], []
    nz_r, nz_c = np.nonzero(np.abs(gen) > 1e-14)
    for r, c in zip(nz_r, nz_c):
        shift = int(cost[c] - cost[r])
        for hi in range(nh):
            h = h_lo + hi
            if cyclic_n is None:
                hn = h + shift
                if hn < h_lo or hn > h_hi:
                    continue
                rows.append(r * nh + (hn - h_lo))
            else:
                hn = (h + shift) % cyclic_n
                rows.append(r * nh + hn)
            cols.append(c * nh + hi)
            vals.append(gen[r, c])
    dim = gen.shape[0] * nh
    return sps.csr_matrix((vals, (rows, cols)), shape=(dim, dim), dtype=complex)


def explicit_dressed_probe(n_f: int, clock: np.ndarray) -> dict:
    """Explicit Z-dressed tensor-product defect on psi (x) clock, compared with the fibre law."""
    tg = C.TwoGraviton(5, 5)
    h_lo, h_hi = -8, n_f + 8
    nh = h_hi - h_lo + 1
    kx = dressed_operator(tg.K[0], tg.cost, h_lo, h_hi)
    ky = dressed_operator(tg.K[1], tg.cost, h_lo, h_hi)
    lz = sps.kron(sps.csr_matrix(tg.L[2]), sps.identity(nh), format="csr")
    hgrid = np.tile(np.arange(h_lo, h_hi + 1), tg.dim)
    cost = np.repeat(tg.cost, nh)
    pmask = ((hgrid >= 0) & (cost + hgrid <= n_f)).astype(float)
    pmat = sps.diags(pmask)
    qmat = sps.diags(1.0 - pmask)
    vec = np.zeros(tg.dim * nh, dtype=complex)
    base = tg.index[(2, 2, 3, 3)] * nh
    for h, amp in enumerate(clock):
        vec[base + (h - h_lo)] = math.sqrt(amp)
    dv = -(pmat @ (kx @ (qmat @ (ky @ (pmat @ vec))))) + pmat @ (ky @ (qmat @ (kx @ (pmat @ vec))))
    # dressed algebra closure on the clock interior and constraint covariance
    probe_states = np.zeros(tg.dim * nh, dtype=complex)
    probe_states[base - h_lo + 2] = 1.0
    comm = kx @ (ky @ probe_states) - ky @ (kx @ probe_states) + 1j * (lz @ probe_states)
    hmod = sps.diags(cost + hgrid)
    pk = pmat @ kx @ pmat
    cov = (hmod @ pk - pk @ hmod)
    cov_rel = float(abs(cov).max() / max(abs(pk).max(), 1e-300))
    return {"defect": float(np.linalg.norm(dv)), "closure_err_interior": float(np.linalg.norm(comm)),
            "covariance_commutator_rel": cov_rel}


# ---------------------------------------------------------------------------
# KMS / tracial sector sums
# ---------------------------------------------------------------------------
def sector_frobenius(q_max: int):
    tg = C.TwoGraviton(6, 6)
    lz2 = tg.L[2] @ tg.L[2]
    rows = {}
    for q in range(6, q_max + 1):
        mask = tg.cost <= q
        blk, p = C.defect_block(tg.K[0], tg.K[1], mask)
        rows[q] = {"frob_sq": float(np.sum(np.abs(blk) ** 2)), "rank": int(mask.sum()),
                   "lz_sq": float(np.real(np.trace(lz2[np.ix_(p, p)])))}
    return rows


def sector_average(rows: dict, n_f: int, beta: float | None):
    num = den = lz = 0.0
    q0 = min(rows)
    for q, r in rows.items():
        if q > n_f:
            continue
        w = 1.0 if beta is None else math.exp(-beta * (q - q0))
        num += w * r["frob_sq"]
        den += w * r["rank"]
        lz += w * r["lz_sq"]
    return math.sqrt(num / den), math.sqrt(lz / den)


# ---------------------------------------------------------------------------
# thermal floor theorem checks
# ---------------------------------------------------------------------------
def random_chain_trials(n_trials: int, rng) -> dict:
    worst = 0.0
    for _ in range(n_trials):
        hmax = int(rng.integers(5, 41))
        g = rng.integers(1, 51, size=hmax + 1)
        beta = float(rng.choice([C.TWO_PI, 2.0, 1.0, 0.5, 0.1]))
        delta = int(rng.integers(1, 6))
        depths = []
        prev = []
        for level in range(hmax + 1):
            cont = 0 if level == 0 else int(rng.integers(0, min(g[level - 1], g[level]) + 1))
            chosen = list(rng.choice(len(prev), size=cont, replace=False)) if cont else []
            cur = [prev[i] + 1 for i in chosen] + [0] * (int(g[level]) - cont)
            depths.append(cur)
            prev = cur
        num = sum(math.exp(-beta * lv) * sum(1 for d in depths[lv] if d >= delta) for lv in range(hmax + 1))
        den = sum(math.exp(-beta * lv) * len(depths[lv]) for lv in range(hmax + 1))
        worst = max(worst, (num / den) / math.exp(-beta * delta))
    return {"trials": n_trials, "max_ratio_P_depth_ge_delta_over_exp_minus_beta_delta": worst}


def power_partial_isometry_checks(n_trials: int, rng) -> dict:
    max_identity_err = 0.0
    max_ratio = 0.0
    max_ppi_err = 0.0
    for _ in range(n_trials):
        hmax = int(rng.integers(3, 8))
        g = [int(x) for x in rng.integers(1, 5, size=hmax + 1)]
        offsets = np.concatenate([[0], np.cumsum(g)])
        dim = int(offsets[-1])
        w = np.zeros((dim, dim), dtype=complex)
        prev = list(range(g[0]))
        for level in range(1, hmax + 1):
            cont = int(rng.integers(0, min(g[level - 1], g[level]) + 1))
            src = rng.choice(g[level - 1], size=cont, replace=False)
            for t, s in enumerate(src):
                w[offsets[level] + t, offsets[level - 1] + s] = 1.0
        blocks = []
        for level in range(hmax + 1):
            a = rng.normal(size=(g[level], g[level])) + 1j * rng.normal(size=(g[level], g[level]))
            qm, _ = np.linalg.qr(a)
            blocks.append(qm)
        u = np.zeros((dim, dim), dtype=complex)
        for level in range(hmax + 1):
            sl = slice(offsets[level], offsets[level + 1])
            u[sl, sl] = blocks[level]
        w = u @ w @ u.conj().T
        hdiag = np.concatenate([[lv] * g[lv] for lv in range(hmax + 1)]).astype(float)
        beta = float(rng.choice([C.TWO_PI, 1.0, 0.3]))
        rho = np.diag(np.exp(-beta * hdiag))
        for delta in range(1, hmax + 1):
            wd = np.linalg.matrix_power(w, delta)
            lhs = np.trace(rho @ wd @ wd.conj().T).real
            rhs = math.exp(-beta * delta) * np.trace(rho @ wd.conj().T @ wd).real
            max_identity_err = max(max_identity_err, abs(lhs - rhs) / max(1.0, abs(lhs)))
            max_ratio = max(max_ratio, lhs / (math.exp(-beta * delta) * np.trace(rho).real))
            max_ppi_err = max(max_ppi_err, float(np.linalg.norm(wd @ wd.conj().T @ wd - wd)))
    return {"trials": n_trials, "detailed_balance_identity_max_rel_err": max_identity_err,
            "max_ratio_to_bound": max_ratio, "power_partial_isometry_err": max_ppi_err}


def extensive_qubit_reservoir(n_cells: int, d_profile: list) -> dict:
    """Maximal-continuation chains of N qubit edge clocks (g(H) = binom(N, H)) in the KMS state."""
    mp.mp.dps = 40
    beta = 2 * mp.pi
    mean = n_cells * X_KMS / (1.0 + X_KMS)
    hmax = min(n_cells, int(mean + 40.0 * math.sqrt(mean + 1.0) + 60))
    logs = [mp.log(mp.binomial(n_cells, h)) - beta * h for h in range(hmax + 1)]
    top = max(logs)
    weights = [mp.e ** (v - top) for v in logs]
    z = mp.fsum(weights)
    p_depth = [mp.mpf(0)] * 8

    def g(h):
        return mp.binomial(n_cells, h) if 0 <= h <= n_cells else mp.mpf(0)

    for h in range(hmax + 1):
        if weights[h] / z < mp.mpf(10) ** (-35):
            continue
        gh = g(h)
        # maximal continuation with deepest chains surviving; depth >= d count is min_{0<=t<=d} g(h - t)
        ge = [min(g(h - t) for t in range(dd + 1)) for dd in range(8)]
        for dd in range(8):
            exact = ge[dd] - (ge[dd + 1] if dd + 1 < 8 else 0)
            p_depth[dd] += weights[h] / z * exact / gh
    p_ge3 = 1 - (p_depth[0] + p_depth[1] + p_depth[2])
    defect_sq = mp.fsum(p_depth[dd] * d_profile[dd] ** 2 for dd in range(min(8, len(d_profile))))
    return {"N_cells": n_cells, "P_depth_ge_3": float(p_ge3), "bound_exp_minus_6pi": math.exp(-3 * C.TWO_PI),
            "probe_defect": float(mp.sqrt(defect_sq))}


# ---------------------------------------------------------------------------
# A_cyc: cyclic clock (Z_n Weyl pair) with per-particle truncation j <= 5
# ---------------------------------------------------------------------------
def a_cyc_explicit(n: int) -> dict:
    tg = C.TwoGraviton(6, 6)
    pg = ((tg.j1 <= 5) & (tg.j2 <= 5)).astype(float)
    nh = n
    kx = dressed_operator(tg.K[0], tg.cost, 0, n - 1, cyclic_n=n)
    ky = dressed_operator(tg.K[1], tg.cost, 0, n - 1, cyclic_n=n)
    k1x = dressed_operator(tg.k1[0], tg.cost, 0, n - 1, cyclic_n=n)
    k1y = dressed_operator(tg.k1[1], tg.cost, 0, n - 1, cyclic_n=n)
    pmask = np.repeat(pg, nh)
    pmat = sps.diags(pmask)
    qmat = sps.diags(1.0 - pmask)

    def defect_vec(ax, ay, vec):
        return -(pmat @ (ax @ (qmat @ (ay @ (pmat @ vec))))) + pmat @ (ay @ (qmat @ (ax @ (pmat @ vec))))

    clock = np.exp(-C.TWO_PI * np.arange(n) / 2.0)
    clock /= np.linalg.norm(clock)
    vec = np.zeros(tg.dim * nh, dtype=complex)
    base = tg.index[(2, 2, 3, 3)] * nh
    vec[base:base + nh] = clock
    probe = float(np.linalg.norm(defect_vec(kx, ky, vec)))
    ir_worst = 0.0
    for j2 in range(2, 6):
        for m1 in range(-2, 3):
            for m2 in range(-j2, j2 + 1):
                v = np.zeros(tg.dim * nh, dtype=complex)
                b0 = tg.index[(2, m1, j2, m2)] * nh
                v[b0:b0 + nh] = clock
                ir_worst = max(ir_worst, float(np.linalg.norm(defect_vec(k1x, k1y, v))))
    hrep = np.tile(np.arange(nh), tg.dim).astype(float)
    hmod = sps.diags(np.repeat(tg.cost, nh) + hrep)
    pk = pmat @ kx @ pmat
    cov = hmod @ pk - pk @ hmod
    # KMS-weighted RMS defect over the per-particle-truncated two-graviton sector (x) clock
    weights = np.exp(-C.TWO_PI * (tg.cost - 6))
    blk, p = C.defect_block(tg.K[0], tg.K[1], pg > 0)
    num = float(np.sum(weights[p] * np.sum(np.abs(blk) ** 2, axis=0)))
    den = float(np.sum(weights[p]))
    return {"n": n, "probe_defect": probe, "ir_leak_worst": ir_worst,
            "kms_rms_defect": math.sqrt(num / den),
            "covariance_commutator_rel": float(abs(cov).max() / abs(pk).max())}


def main() -> dict:
    gate = C.read_json(C.HERE / "design_gate.json")
    m1 = C.read_json(C.RESULTS / "m1_baseline.json")
    b = m1["b"]
    exact = [Fraction(r["d_sq"]) for r in m1["exact_budget_profile_on_probe"]]
    profile = probe_fibre_profile(8)
    exact_float = [math.sqrt(float(v)) for v in exact]
    out: dict = {"module": "m2_construction_A",
                 "model": "two spin-2 gravitons (shells 2..5 for the probe, 2..6 for sector sums) (x) integer clock"}
    out["fibre_profile_numeric"] = profile
    out["fibre_profile_exact_sq"] = [r["d_sq"] for r in m1["exact_budget_profile_on_probe"]]
    out["fibre_vs_exact_max_abs"] = max(abs(a - c) for a, c in zip(profile, exact_float))
    out["periodicity_check_max_abs"] = float(np.max(np.abs(np.exp(2j * np.pi * np.arange(0, 64)) - 1.0)))
    d_ir = m1["single_graviton_jcut2_defect"]
    C.record_decision("M2", "E family spectators are k=1 multi-graviton configurations",
                      "declared before the E sweep: with one k=1 spectator the at-edge set is empty whenever no shell cost lies in (B-6, B-3], a sparse-spectrum artifact",
                      "integer spectator costs from sums of omega(j) = 3, 6, 10, 15, ... cover every integer >= 18 (Frobenius number of {3,10} is 17)")

    # explicit dressed tensor-product cross-checks of the fibre law
    checks = []
    for n_f in (12, 20):
        length = n_f - 9
        for kind, param in (("kms", None), ("uniform", None), ("gauss", (6.0, 1.0))):
            clock = clock_weights(kind, param, length)
            fibre = math.sqrt(sum(clock[h] * profile[min(h, 8)] ** 2 for h in range(length + 1)))
            ex = explicit_dressed_probe(n_f, clock)
            checks.append({"n_F": n_f, "clock": kind, "fibre_law": fibre, **ex,
                           "abs_diff": abs(ex["defect"] - fibre)})
    out["explicit_dressed_checks"] = checks

    area = gate["ladders"]["area_T3"]
    nf = [C.n_fourier(a) for a in area]
    out["area_T3"] = area
    out["n_F"] = nf
    # representable spectator costs (k = 1 multi-graviton sums)
    shells = [C.omega(j) for j in range(2, 200)]
    limit = max(nf) + 10
    reachable = np.zeros(limit + 1, dtype=bool)
    reachable[0] = True
    for c in shells:
        if c > limit:
            break
        for v in range(c, limit + 1):
            if reachable[v - c]:
                reachable[v] = True
    single_costs = set(shells)

    def probe_defect(kind, param, n_f):
        length = n_f - 9
        clock = clock_weights(kind, param, length)
        return math.sqrt(sum(clock[h] * profile[min(h, 8)] ** 2 for h in range(length + 1)))

    def ir_leak(kind, param, n_f, multi: bool):
        worst = 0.0
        for c in range(1, n_f - 3 + 1):
            ok = reachable[c] if multi else (c in single_costs)
            if not ok or c < 3:
                continue
            length = n_f - 3 - c
            if length < 0:
                continue
            clock = clock_weights(kind, param, length)
            if clock is None:
                continue
            worst = max(worst, d_ir * math.sqrt(float(np.sum(clock[:3]))))
        return worst

    out["P_series_KMS"] = [probe_defect("kms", None, n) for n in nf]
    out["E_series_KMS"] = [ir_leak("kms", None, n, True) for n in nf]
    out["E_series_KMS_single_spectator"] = [ir_leak("kms", None, n, False) for n in nf]
    rows = sector_frobenius(18)
    k_series, k_bound = [], []
    for n in nf:
        kval, kb = sector_average(rows, n, C.TWO_PI)
        k_series.append(kval)
        k_bound.append(kb)
    out["K_series"] = k_series
    out["K_trace_bound_series"] = k_bound
    tracial = []
    for n in (10, 14, 18):
        tval, tb = sector_average(rows, n, None)
        tracial.append({"n_F": n, "tracial_rms_defect": tval, "trace_bound": tb})
    out["tracial"] = tracial
    fams = {}
    for name, (kind, param) in FAMILIES.items():
        p_ser = [probe_defect(kind, param, n) for n in nf]
        e_ser = [ir_leak(kind, param, n, True) for n in nf]
        rel, bound = [], []
        for n in nf:
            length = n - 9
            sig = clock_weights(kind, param, length)
            logp = log_kms_weights(length)
            mask = sig > 0
            srel = float(np.sum(sig[mask] * (np.log(sig[mask]) - logp[mask])))
            a = float(np.sum(sig[4:]))
            rel.append(srel)
            bound.append(a * 4 * C.TWO_PI - math.log(2.0))
        fams[name] = {"P_series": p_ser, "E_series": e_ser, "entropy_deficit_nats": rel,
                      "headroom_bound_nats": bound,
                      "E_series_single_spectator": [ir_leak(kind, param, n, False) for n in nf]}
    out["nonkms_families"] = fams
    out["kms_state_geometric"] = True
    out["kms_covariance_commutator_rel"] = max(c["covariance_commutator_rel"] for c in checks)
    out["kms_covariant"] = out["kms_covariance_commutator_rel"] <= 1e-12

    rng = np.random.default_rng(29)
    out["thermal_floor_random_chains"] = random_chain_trials(300, rng)
    out["thermal_floor_operator_identity"] = power_partial_isometry_checks(200, rng)
    out["thermal_floor_extensive_reservoir"] = [extensive_qubit_reservoir(n, profile)
                                                for n in (10, 100, 1000, 10000, 100000)]

    cyc = [a_cyc_explicit(n) for n in (8, 16)]
    out["A_cyc_explicit"] = cyc
    out["A_cyc"] = {
        "P_series": [cyc[0]["probe_defect"]] * len(nf),
        "E_series": [cyc[0]["ir_leak_worst"]] * len(nf),
        "K_series": [cyc[0]["kms_rms_defect"]] * len(nf),
        "kms_state_geometric": True,
        "kms_covariant": max(c["covariance_commutator_rel"] for c in cyc) <= 1e-12,
        "covariance_commutator_rel": [c["covariance_commutator_rel"] for c in cyc],
        "ladder_note": "exact unitary equivalence D^d = U (D_g (x) 1) U^dagger makes P, E, K independent of n",
    }
    out["baseline_b"] = b
    C.write_json(C.RESULTS / "m2_construction_A.json", out)
    C.record_decision("M2", "A probe defect pinned in the geometric KMS state",
                      "detailed balance: P_KMS(clock depth >= 3) <= exp(-6 pi) for any exactly covariant dressing",
                      f"P_KMS(top)={out['P_series_KMS'][-1]:.10f}; b={b:.10f}; E_KMS={out['E_series_KMS'][-1]:.6f}; K={out['K_series'][-1]:.6f}")
    C.record_decision("M2", "A_cyc removes the defect but breaks constraint covariance",
                      "cyclic dressing conserves (omega + h) mod n only",
                      f"covariance commutator rel = {out['A_cyc']['covariance_commutator_rel']}")
    return out


if __name__ == "__main__":
    res = main()
    print("P_KMS", [round(v, 10) for v in res["P_series_KMS"]])
    print("E_KMS", res["E_series_KMS"])
    print("E_KMS single", res["E_series_KMS_single_spectator"])
    print("K", res["K_series"], "bound", res["K_trace_bound_series"][-1])
    print("tracial", res["tracial"])
    for name, fam in res["nonkms_families"].items():
        print(name, [round(v, 6) for v in fam["P_series"][-3:]], [round(v, 4) for v in fam["E_series"][-3:]],
              [round(v, 2) for v in fam["entropy_deficit_nats"][-2:]], [round(v, 2) for v in fam["headroom_bound_nats"][-2:]])
    print("checks", [(c["n_F"], c["clock"], round(c["abs_diff"], 15), c["closure_err_interior"], c["covariance_commutator_rel"]) for c in res["explicit_dressed_checks"]])
    print("floor random", res["thermal_floor_random_chains"])
    print("floor op", res["thermal_floor_operator_identity"])
    print("extensive", res["thermal_floor_extensive_reservoir"])
    print("A_cyc", res["A_cyc_explicit"], res["A_cyc"]["kms_covariant"])
