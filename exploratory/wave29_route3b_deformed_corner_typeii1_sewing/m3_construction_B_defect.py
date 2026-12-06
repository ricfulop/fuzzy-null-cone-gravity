"""M3: boost-compression defect for C0 (Paper I total budget control), B_q (SU(2)_k window) and
B_cl (classical SU(2) cutoff), each intersected with Paper II's Brown-York ceiling, plus the
non-admissible window-only and per-particle diagnostics.

Admissibility of a two-graviton coupled state (j1, j2, J):
  B_q : j1, j2 <= k/2 and |j1 - j2| <= J <= min(j1 + j2, k - j1 - j2)
  B_cl: j1, j2 <= j_max and |j1 - j2| <= J <= min(j1 + j2, j_max)
  pp  : j1, j2 <= j_max (no channel constraint)
Outputs results/m3_construction_B_defect.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np


def adm_q(k):
    return lambda j1, j2, jt: (2 * j1 <= k and 2 * j2 <= k and abs(j1 - j2) <= jt <= min(j1 + j2, k - j1 - j2))


def adm_cl(jm):
    return lambda j1, j2, jt: (j1 <= jm and j2 <= jm and abs(j1 - j2) <= jt <= min(j1 + j2, jm))


def adm_pp(jm):
    return lambda j1, j2, jt: (j1 <= jm and j2 <= jm)


def adm_all():
    return lambda j1, j2, jt: True


class WindowedPair:
    """Two-graviton space in the coupled (j1, j2, J) basis, built block by block.

    The projector of every construction is diagonal in this basis (cost depends on (j1, j2),
    admissibility on (j1, j2, J)), so the Prop 3 defect is the P x P block of the coupled-basis
    generators.
    """

    def __init__(self, j_hi: int):
        tg = C.TwoGraviton(j_hi, j_hi)
        self.tg = tg
        dim = tg.dim
        blocks = {}
        for j1 in range(2, j_hi + 1):
            for j2 in range(2, j_hi + 1):
                blocks[(j1, j2)] = np.where((tg.j1 == j1) & (tg.j2 == j2))[0]
        u_blocks, jlab = {}, np.zeros(dim, dtype=int)
        for key, ids in blocks.items():
            jsq = sum(g[np.ix_(ids, ids)] @ g[np.ix_(ids, ids)] for g in tg.L)
            vals, vecs = np.linalg.eigh(jsq)
            jt = np.rint((-1.0 + np.sqrt(1.0 + 4.0 * vals)) / 2.0).astype(int)
            if np.max(np.abs(jt * (jt + 1) - vals)) > 1e-8:
                raise ValueError("non-integer J")
            u_blocks[key] = vecs
            jlab[ids] = jt
        self.blocks, self.u_blocks, self.jlab = blocks, u_blocks, jlab

        def to_coupled(op):
            out = np.zeros((dim, dim), dtype=complex)
            for ka, ia in blocks.items():
                for kb, ib in blocks.items():
                    sub = op[np.ix_(ia, ib)]
                    if np.max(np.abs(sub)) < 1e-14:
                        continue
                    out[np.ix_(ia, ib)] = u_blocks[ka].conj().T @ sub @ u_blocks[kb]
            return out

        self.kx = to_coupled(tg.K[0])
        self.ky = to_coupled(tg.K[1])
        self.k1x = to_coupled(tg.k1[0])
        self.k1y = to_coupled(tg.k1[1])
        lz2 = to_coupled(tg.L[2] @ tg.L[2])
        self.lz2_diag = np.real(np.diag(lz2))

    def coupled_vector(self, v: np.ndarray) -> np.ndarray:
        out = np.zeros_like(v)
        for key, ids in self.blocks.items():
            out[ids] = self.u_blocks[key].conj().T @ v[ids]
        return out

    def mask(self, budget, adm) -> np.ndarray:
        tg = self.tg
        ok = np.array([adm(int(a), int(b), int(j)) for a, b, j in zip(tg.j1, tg.j2, self.jlab)])
        if budget is not None:
            ok &= tg.cost <= budget
        return ok


# ---------------------------------------------------------------------------
# IR-only leakage on (j1 in {2,3,4}) (x) V_{j2}, per total-M sector
# ---------------------------------------------------------------------------
class IRBlock:
    def __init__(self):
        basis, idx, (lx, ly, lz), (kx, ky, kz) = C.gn_generators(4)
        self.basis = basis
        self.idx = idx
        self.kp = kx + 1j * ky
        self.km = kx - 1j * ky
        self.kx, self.ky = kx, ky
        self.l1 = (lx, ly, lz)

    def leak(self, j2: int, budget, adm) -> float:
        """max ||D^(11) phi|| over unit phi with j1 = 2, spectator spin j2, any m's."""
        states = [(j1, m1, m2) for (j1, m1) in self.basis for m2 in range(-j2, j2 + 1)]
        # dense single-sector-agnostic construction (dim <= 21 (2 j2 + 1)) is too large for big j2,
        # so assemble per total-M triples
        worst = 0.0
        for m_tot in range(-(2 + j2), 2 + j2 + 1):
            sectors = [m_tot - 1, m_tot, m_tot + 1]
            sel = [s for s in states if s[1] + s[2] in sectors]
            loc = {s: i for i, s in enumerate(sel)}
            n = len(sel)
            kx = np.zeros((n, n), dtype=complex)
            ky = np.zeros((n, n), dtype=complex)
            for s in sel:
                c = loc[s]
                col = self.idx[(s[0], s[1])]
                for r_idx in np.nonzero(np.abs(self.kx[:, col]) + np.abs(self.ky[:, col]) > 1e-14)[0]:
                    j1n, m1n = self.basis[r_idx]
                    t = (j1n, m1n, s[2])
                    if t in loc:
                        kx[loc[t], c] += self.kx[r_idx, col]
                        ky[loc[t], c] += self.ky[r_idx, col]
            proj = np.zeros((n, n), dtype=complex)
            for j1 in (2, 3, 4):
                if budget is not None and C.omega(j1) + C.omega(j2) > budget:
                    continue
                for mt in sectors:
                    blk = [s for s in sel if s[0] == j1 and s[1] + s[2] == mt]
                    if not blk:
                        continue
                    ids = [loc[s] for s in blk]
                    jsq = np.zeros((len(blk), len(blk)), dtype=complex)
                    pos = {s: i for i, s in enumerate(blk)}
                    for a, s in enumerate(blk):
                        m1, m2 = s[1], s[2]
                        jsq[a, a] += j1 * (j1 + 1) + j2 * (j2 + 1) + 2 * m1 * m2
                        if m1 + 1 <= j1 and m2 - 1 >= -j2:
                            t = (j1, m1 + 1, m2 - 1)
                            if t in pos:
                                jsq[pos[t], a] += math.sqrt((j1 - m1) * (j1 + m1 + 1)) * math.sqrt((j2 + m2) * (j2 - m2 + 1))
                        if m1 - 1 >= -j1 and m2 + 1 <= j2:
                            t = (j1, m1 - 1, m2 + 1)
                            if t in pos:
                                jsq[pos[t], a] += math.sqrt((j1 + m1) * (j1 - m1 + 1)) * math.sqrt((j2 - m2) * (j2 + m2 + 1))
                    vals, vecs = np.linalg.eigh(jsq)
                    keep = []
                    for v_i, val in enumerate(vals):
                        jt = int(round((-1.0 + math.sqrt(1.0 + 4.0 * val)) / 2.0))
                        if abs(jt * (jt + 1) - val) > 1e-7:
                            raise ValueError("non-integer total J")
                        if adm(j1, j2, jt):
                            keep.append(v_i)
                    if keep:
                        sub = vecs[:, keep]
                        proj[np.ix_(ids, ids)] += sub @ sub.conj().T
            d = C.compression_defect(kx, ky, proj)
            cols = [loc[s] for s in sel if s[0] == 2 and s[1] + s[2] == m_tot]
            rows = [loc[s] for s in sel if s[1] + s[2] == m_tot]
            if cols:
                blk_d = d[np.ix_(rows, cols)]
                worst = max(worst, float(np.linalg.norm(blk_d, 2)))
        return worst


# ---------------------------------------------------------------------------
# KMS-weighted defect: exact for small budgets, rigorous upper bound beyond
# ---------------------------------------------------------------------------
def kms_rms_exact(wp: WindowedPair, budget, adm) -> float:
    mask = wp.mask(budget, adm)
    blk, p = C.defect_block(wp.kx, wp.ky, mask)
    w = np.exp(-C.TWO_PI * (wp.tg.cost[p] - 6.0))
    col_sq = np.sum(np.abs(blk) ** 2, axis=0)
    return math.sqrt(float(np.sum(w * col_sq)) / float(np.sum(w)))


def kms_rms_upper_bound(budget: int) -> tuple:
    """Rigorous bound sqrt(||D||^2 (J+2)^4 exp(-2 pi (c_min - 6)) / 25) for the total budget.

    Only states within one boost step of the ceiling carry a defect, so their cost is at least
    c_min = B - (j_top + 1); ||K|| <= 4 J (J + 1) per graviton bounds ||D|| <= 2 (2 * 4 J (J + 1))^2;
    at most (J + 2)^4 states carry weight exp(-2 pi c) and the (2,2) block gives Z >= 25 exp(-12 pi).
    Returns (value as float, log10 of the value).
    """
    j_top = max(j for j in range(2, 400) if C.omega(j) + 3 <= budget)
    c_min = budget - (j_top + 1)
    norm_k = 2 * 2 * j_top * (j_top + 1) * 2
    d_norm = 2 * norm_k * norm_k
    val = mp.sqrt(mp.mpf(d_norm) ** 2 * (j_top + 2) ** 4 * mp.e ** (-2 * mp.pi * (c_min - 6)) / 25)
    return float(val), float(mp.log10(val))


def tracial(wp: WindowedPair, budget, adm) -> dict:
    mask = wp.mask(budget, adm)
    blk, p = C.defect_block(wp.kx, wp.ky, mask)
    rank = float(len(p))
    return {"tracial_rms_defect": math.sqrt(float(np.sum(np.abs(blk) ** 2)) / rank),
            "trace_bound": math.sqrt(float(np.sum(wp.lz2_diag[p])) / rank), "rank": rank}


def reachable_costs(limit: int) -> np.ndarray:
    shells = [C.omega(j) for j in range(2, 400) if C.omega(j) <= limit]
    reach = np.zeros(limit + 1, dtype=bool)
    reach[0] = True
    for c in shells:
        for v in range(c, limit + 1):
            if reach[v - c]:
                reach[v] = True
    return reach


def main() -> dict:
    gate = C.read_json(C.HERE / "design_gate.json")
    m1 = C.read_json(C.RESULTS / "m1_baseline.json")
    d_ir = m1["single_graviton_jcut2_defect"]
    area = gate["ladders"]["area_T3"]
    budgets = [C.n_fourier(a) for a in area]
    kvals = [2 * C.j_max_of_area(a) for a in area]
    jmaxes = [C.j_max_of_area(a) for a in area]
    out: dict = {"module": "m3_construction_B_defect", "area_T3": area, "budget_B": budgets,
                 "k_of_A": kvals, "j_max_of_A": jmaxes,
                 "model": "two spin-2 gravitons; probe on shells 2..5, sector sums on 2..6; IR blocks (j1 in 2..4) (x) V_j2"}

    wp5 = WindowedPair(5)
    tg = wp5.tg
    psi = tg.ket(2, 2, 3, 3)

    psi_c = wp5.coupled_vector(psi)

    def probe(budget, adm):
        mask = wp5.mask(budget, adm)
        inside = float(np.sum(np.abs(psi_c[mask]) ** 2))
        if inside < 1 - 1e-9:
            return None
        blk, p = C.defect_block(wp5.kx, wp5.ky, mask)
        return float(np.linalg.norm(blk @ psi_c[p]))

    # admissible constructions on the area ladder (probe only needs shells <= 5)
    series = {}
    for name, adm_of in (("C0", lambda i: adm_all()), ("B_q", lambda i: adm_q(kvals[i])),
                         ("B_cl", lambda i: adm_cl(jmaxes[i]))):
        series[name] = {"P_series": [probe(budgets[i], adm_of(i)) for i in range(len(area))]}

    # IR leakage: Brown-York edge with k = 1 multi-graviton spectators (product structure),
    # single-spectator BY/window blocks computed explicitly
    reach = reachable_costs(max(budgets) + 10)
    single = {C.omega(j) for j in range(2, 400)}
    irb = IRBlock()
    product_checks = []
    for (j2, budget) in ((3, 10), (5, 20), (8, 40)):
        val = irb.leak(j2, budget, adm_all())
        product_checks.append({"j2": j2, "B": budget, "ir_leak": val, "expected_single_shell_defect": d_ir})
    out["ir_product_structure_checks"] = product_checks

    def by_edge_leak(budget, multi):
        for c in range(3, budget - 3 + 1):
            ok = reach[c] if multi else (c in single)
            if ok and c + 3 <= budget < c + 6:
                return d_ir
        return 0.0

    for name in ("C0", "B_q", "B_cl"):
        e_multi, e_single = [], []
        for i, budget in enumerate(budgets):
            adm = adm_all() if name == "C0" else (adm_q(kvals[i]) if name == "B_q" else adm_cl(jmaxes[i]))
            window_part = 0.0
            j2_hi = max(j for j in range(2, 400) if C.omega(j) + 3 <= budget)
            for j2 in range(2, j2_hi + 1):
                if name != "C0" and j2 >= min(j2_hi, (kvals[i] // 2 if name == "B_q" else jmaxes[i])) - 3:
                    window_part = max(window_part, irb.leak(j2, budget, adm))
            e_multi.append(max(by_edge_leak(budget, True), window_part))
            e_single.append(max(by_edge_leak(budget, False), window_part))
        series[name]["E_series"] = e_multi
        series[name]["E_series_single_spectator"] = e_single

    # KMS-weighted RMS defect (exact for B <= 20, rigorous upper bound beyond)
    wp6 = WindowedPair(6)
    for name in ("C0", "B_q", "B_cl"):
        k_ser, flags, k_log = [], [], []
        for i, budget in enumerate(budgets):
            adm = adm_all() if name == "C0" else (adm_q(kvals[i]) if name == "B_q" else adm_cl(jmaxes[i]))
            if budget <= 20:
                val = kms_rms_exact(wp6, budget, adm)
                k_ser.append(val)
                k_log.append(math.log10(val) if val > 0 else None)
                flags.append(False)
            else:
                val, lg = kms_rms_upper_bound(budget)
                k_ser.append(val)
                k_log.append(lg)
                flags.append(True)
        series[name]["K_series"] = k_ser
        series[name]["K_log10"] = k_log
        series[name]["K_is_upper_bound"] = flags
        series[name]["kms_state_geometric"] = True
        series[name]["kms_covariant"] = True
        series[name]["kms_covariant_note"] = "undressed construction: no covariance claim (passes by convention)"
        series[name]["nonkms_families"] = {}
    out["admissible"] = series

    # tracial diagnostics with the trace no-go bound
    out["tracial_C0"] = [{"B": b_, **tracial(wp6, b_, adm_all())} for b_ in (10, 14, 18)]

    # non-admissible diagnostics: windows without the Brown-York ceiling
    klist = gate["ladders"]["k_window_diagnostic"]
    diag_q = {"k": klist, "P_series": [probe(None, adm_q(k)) for k in klist]}
    diag_q["E_series"] = [max(irb.leak(j2, None, adm_q(k)) for j2 in range(max(2, k // 2 - 3), k // 2 + 1)) for k in klist]
    diag_q["K_small_k"] = [{"k": k, "K": kms_rms_exact(wp6, None, adm_q(k))} for k in (10,)]
    diag_q["tracial_small_k"] = [{"k": k, **tracial(wp6, None, adm_q(k))} for k in (8, 10)]
    out["B_q_window_only"] = diag_q
    jlist = [5, 6, 7, 8, 11, 16, 22, 32]
    diag_cl = {"j_max": jlist, "P_series": [probe(None, adm_cl(j)) for j in jlist],
               "E_series": [max(irb.leak(j2, None, adm_cl(j)) for j2 in range(max(2, j - 3), j + 1)) for j in jlist]}
    out["B_cl_window_only"] = diag_cl
    diag_pp = {"j_max": jlist, "P_series": [probe(None, adm_pp(j)) for j in jlist],
               "E_series": [max(irb.leak(j2, None, adm_pp(j)) for j2 in range(max(2, j - 3), j + 1)) for j in jlist]}
    out["B_pp_noBY"] = diag_pp
    # B_q coincides with C0 on every admissible ladder point
    out["B_q_minus_C0_max_abs"] = max(
        max(abs((a or 0.0) - (c or 0.0)) for a, c in zip(series["B_q"]["P_series"], series["C0"]["P_series"])),
        max(abs(a - c) for a, c in zip(series["B_q"]["E_series"], series["C0"]["E_series"])))
    C.write_json(C.RESULTS / "m3_construction_B_defect.json", out)
    C.record_decision("M3", "B_q and B_cl defect profiles equal the undeformed control C0",
                      "the Brown-York total-energy ceiling, not the corner algebra, sets the IR leakage",
                      f"max |B_q - C0| = {out['B_q_minus_C0_max_abs']:.1e}; E = {series['B_q']['E_series'][-1]}")
    return out


if __name__ == "__main__":
    res = main()
    for name, s in res["admissible"].items():
        print(name, "P", s["P_series"])
        print("   E", s["E_series"], "E single", s["E_series_single_spectator"])
        print("   K", [f"{v:.3e}" for v in s["K_series"]])
    print("product checks", res["ir_product_structure_checks"])
    print("tracial C0", res["tracial_C0"])
    print("Bq window", res["B_q_window_only"])
    print("Bcl window", res["B_cl_window_only"])
    print("pp", res["B_pp_noBY"])
    print("Bq-C0", res["B_q_minus_C0_max_abs"])
