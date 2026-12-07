"""Stage 4: corner sewing and area law at the common level k(A) = floor(A/4), q = exp(i pi/(k+2)).

Sewing (gating, compact SU(2)_k corner shared by 2A, 2B, 2C):
  * two-diamond Temperley-Lieb link-state Gram G_ab = delta^loops(a,b), delta = [2]_q, on n = 2..14
    interface points (even n: no through-line; odd n: one through-line);
  * N-diamond chains sym(G exp(-H_S)^N), H_S = sum_i (1 - e_i/delta), N = 1..8, n = 10;
  * spin-1/2 F-blocks F^{a,1/2,1/2}_d for every admissible a, d (orthogonality).
Diagnostics: twisted noncompact loop value -[2]_q (2B), classical F-blocks with a spin cutoff.
Area: log of the number of SU(2)_k singlet paths of N_cell(A) spin-1/2 punctures (float transfer
recursion, exact integers where feasible, Verlinde formula), plus each invention's bulk log-dimension;
subdivision by path-concatenation gluing over declared 2- and 3-region splits.
Writes results/s4_corner.json.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import mpmath as mp
import numpy as np
import scipy.linalg as sla

AREAS = C.AREAS
REL = 1e-12
GRAM_POINTS = list(range(2, 15))
CHAIN_POINTS = 10
CHAIN_N = list(range(1, 9))
EXACT_AREA_MAX = 4096


# ---------------------------------------------------------------------------
# Temperley-Lieb link states (with at most one through-line)
# ---------------------------------------------------------------------------
def link_states(npts: int, defects: int) -> list:
    """Non-crossing link states on npts points with `defects` unpaired points not enclosed by arcs."""
    if npts == 0:
        return [((), ())] if defects == 0 else []
    out = []
    if defects > 0:
        for arcs, defs in link_states(npts - 1, defects - 1):
            out.append((tuple((x + 1, y + 1) for (x, y) in arcs), (0,) + tuple(d + 1 for d in defs)))
    for partner in range(1, npts, 2):
        for inner, idef in link_states(partner - 1, 0):
            for outer, odef in link_states(npts - partner - 1, defects):
                arcs = [(0, partner)] + [(x + 1, y + 1) for (x, y) in inner]
                arcs += [(x + partner + 1, y + partner + 1) for (x, y) in outer]
                out.append((tuple(sorted(arcs)), tuple(d + partner + 1 for d in odef)))
    return out


def partners(state) -> dict:
    arcs, _defs = state
    pm = {}
    for x, y in arcs:
        pm[x] = y
        pm[y] = x
    return pm


def closed_loops(a, b, npts: int) -> int:
    pa, pb = partners(a), partners(b)
    seen = [False] * npts
    for d in a[1]:
        # open path from a's defect: alternate b-arc, a-arc until a b-defect
        cur, use_b = d, True
        while True:
            seen[cur] = True
            nxt = pb.get(cur) if use_b else pa.get(cur)
            if nxt is None:
                break
            seen[nxt] = True
            cur, use_b = nxt, not use_b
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


_LOOPS: dict = {}


def loop_matrix(npts: int):
    if npts not in _LOOPS:
        states = link_states(npts, npts % 2)
        _LOOPS[npts] = (states, np.array([[closed_loops(a, b, npts) for b in states] for a in states]))
    return _LOOPS[npts]


def gram(npts: int, delta: float) -> dict:
    states, lm = loop_matrix(npts)
    g = np.sign(delta) ** lm * abs(delta) ** lm.astype(float)
    vals = np.linalg.eigvalsh(g)
    scale = float(np.max(np.abs(vals)))
    return {"points": npts, "dim": len(states), "ghosts": int(np.sum(vals < -REL * scale)),
            "min_rel_eig": float(vals[0] / scale), "max_rel_eig": float(vals[-1] / scale)}


def tl_generator(states, i: int, delta: float) -> np.ndarray:
    index = {s: n for n, s in enumerate(states)}
    e = np.zeros((len(states), len(states)))
    for col, s in enumerate(states):
        pm = partners(s)
        if pm[i] == i + 1:
            e[col, col] += delta
            continue
        p, q = pm[i], pm[i + 1]
        new = [pair for pair in s[0] if i not in pair and (i + 1) not in pair]
        new += [(i, i + 1), (min(p, q), max(p, q))]
        e[index[(tuple(sorted(new)), ())], col] += 1.0
    return e


def chain(delta: float) -> dict:
    states, lm = loop_matrix(CHAIN_POINTS)
    g = delta ** lm.astype(float)
    gens = [tl_generator(states, i, delta) for i in range(CHAIN_POINTS - 1)]
    selfadj = max(float(np.max(np.abs(g @ e - e.T @ g))) for e in gens)
    tl_rel = max(float(np.max(np.abs(e @ e - delta * e))) for e in gens)
    h = sum(np.eye(len(states)) - e / delta for e in gens)
    td = sla.expm(-h)
    worst = 1.0
    asym = 0.0
    for n_chain in CHAIN_N:
        mat = g @ np.linalg.matrix_power(td, n_chain)
        asym = max(asym, float(np.max(np.abs(mat - mat.T)) / np.max(np.abs(mat))))
        vals = np.linalg.eigvalsh(0.5 * (mat + mat.T))
        worst = min(worst, float(vals[0] / np.max(np.abs(vals))))
    return {"min_rel_eig": worst, "selfadjoint_err": selfadj, "tl_relation_err": tl_rel, "asym_rel": asym}


# ---------------------------------------------------------------------------
# q-6j symbols in log space and spin-1/2 F-blocks
# ---------------------------------------------------------------------------
class QSixJ:
    def __init__(self, k):
        self.k = k
        n_max = (k + 2) if k is not None else 200
        logs = [0.0]
        for n in range(1, n_max + 1):
            val = C.qnum(n, k + 2) if k is not None else float(n)
            logs.append(math.log(val) if (k is None or n < k + 2) else -math.inf)
        self.lf = np.cumsum(logs)
        if k is not None:
            self.lf[k + 2:] = -math.inf
        self.log_qn = logs

    def triad(self, a2, b2, c2) -> bool:
        if (a2 + b2 + c2) % 2 or c2 < abs(a2 - b2) or c2 > a2 + b2:
            return False
        return self.k is None or (a2 + b2 + c2) <= 2 * self.k

    def lfac(self, n: int) -> float:
        if self.k is not None and n >= self.k + 2:
            return -math.inf
        return float(self.lf[n])

    def log_delta(self, a2, b2, c2) -> float:
        return 0.5 * (self.lfac((a2 + b2 - c2) // 2) + self.lfac((a2 - b2 + c2) // 2)
                      + self.lfac((-a2 + b2 + c2) // 2) - self.lfac((a2 + b2 + c2) // 2 + 1))

    def sixj(self, a2, b2, e2, c2, d2, f2) -> float:
        tri = [(a2, b2, e2), (a2, d2, f2), (c2, b2, f2), (c2, d2, e2)]
        lpref = sum(self.log_delta(*t) for t in tri)
        sums = [(x + y + z) // 2 for (x, y, z) in tri]
        tops = [(a2 + b2 + c2 + d2) // 2, (a2 + e2 + c2 + f2) // 2, (b2 + e2 + d2 + f2) // 2]
        total = 0.0
        for z in range(max(sums), min(tops) + 1):
            den = sum(self.lfac(z - s) for s in sums) + sum(self.lfac(t - z) for t in tops)
            if not math.isfinite(den):
                raise AssertionError("q-factorial beyond the level in a denominator")
            num = self.lfac(z + 1)
            if num == -math.inf:
                continue
            total += (-1) ** z * math.exp(num - den + lpref)
        return total

    def qn(self, n: int) -> float:
        return math.exp(self.log_qn[n])

    def fblock(self, a2, d2, b2=1, c2=1, cutoff2=None):
        es = [e for e in range(abs(a2 - b2), a2 + b2 + 1, 2) if self.triad(a2, b2, e) and self.triad(e, c2, d2)
              and (cutoff2 is None or e <= cutoff2)]
        fs = [f for f in range(abs(b2 - c2), b2 + c2 + 1, 2) if self.triad(b2, c2, f) and self.triad(a2, f, d2)
              and (cutoff2 is None or f <= cutoff2)]
        if not es or not fs:
            return None
        sign = (-1) ** ((a2 + b2 + c2 + d2) // 2)
        return np.array([[sign * math.sqrt(self.qn(e + 1) * self.qn(f + 1)) * self.sixj(a2, b2, e, c2, d2, f)
                          for f in fs] for e in es])


def fblock_orthogonality(k: int) -> dict:
    sj = QSixJ(k)
    worst = 0.0
    count = 0
    for a2 in range(0, k + 1):
        for d2 in (a2 - 2, a2, a2 + 2):
            if d2 < 0 or d2 > k:
                continue
            f = sj.fblock(a2, d2)
            if f is None:
                continue
            if f.shape[0] != f.shape[1]:
                worst = max(worst, 1.0)
                continue
            worst = max(worst, float(np.max(np.abs(f @ f.T - np.eye(f.shape[0])))))
            count += 1
    return {"k": k, "blocks": count, "max_dev": worst}


def classical_cut(j_max2: int) -> dict:
    sj = QSixJ(None)
    worst = 0.0
    for a2 in range(0, j_max2 + 1):
        for d2 in (a2 - 2, a2, a2 + 2):
            if d2 < 0 or d2 > j_max2:
                continue
            f = sj.fblock(a2, d2, cutoff2=j_max2)
            if f is None:
                continue
            worst = max(worst, float(np.max(np.abs(f @ f.T - np.eye(f.shape[0])))),
                        float(np.max(np.abs(f.T @ f - np.eye(f.shape[1])))))
    return {"j_max": j_max2 / 2.0, "max_dev": worst}


# ---------------------------------------------------------------------------
# Area: singlet path counting and subdivision
# ---------------------------------------------------------------------------
def propagate_log(k: int, steps: int, snaps: set) -> dict:
    """Paths of spin-1/2 fusions on A_{k+1} from 0; snapshots {step: (vector, log_scale)}."""
    length = min(k, steps) + 1
    v = np.zeros(length)
    v[0] = 1.0
    log_scale = 0.0
    out = {}
    if 0 in snaps:
        out[0] = (v.copy(), log_scale)
    for t in range(1, steps + 1):
        nv = np.zeros(length)
        nv[1:] += v[:-1]
        nv[:-1] += v[1:]
        v = nv
        if t % 32 == 0 or t in snaps:
            top = float(v.max())
            v /= top
            log_scale += math.log(top)
        if t in snaps:
            out[t] = (v.copy(), log_scale)
    return out


def log_dot(s1, s2) -> float:
    v1, l1 = s1
    v2, l2 = s2
    n = min(len(v1), len(v2))
    return l1 + l2 + math.log(float(np.dot(v1[:n], v2[:n])))


def splits_of(n: int) -> list:
    return [("2:half", [n // 2, n - n // 2]), ("2:quarter", [n // 4, n - n // 4]),
            ("3:thirds", [n // 3, n // 3, n - 2 * (n // 3)]),
            ("3:half-quarter", [n // 2, n // 4, n - n // 2 - n // 4])]


def exact_counts(k: int, steps: int, snaps: set) -> dict:
    vec = [0] * (k + 1)
    vec[0] = 1
    out = {}
    for t in range(1, steps + 1):
        new = [0] * (k + 1)
        for x, v in enumerate(vec):
            if v:
                if x + 1 <= k:
                    new[x + 1] += v
                if x >= 1:
                    new[x - 1] += v
        vec = new
        if t in snaps:
            out[t] = list(vec)
    return out


def log_verlinde(k: int, n: int):
    with mp.workdps(40):
        th = mp.pi / (k + 2)
        lead = n * mp.log(2 * mp.cos(th))
        tot = mp.mpf(0)
        for l in range(k + 1):
            ang = (l + 1) * th
            tot += (2 / mp.mpf(k + 2)) * mp.sin(ang) ** 2 * (mp.cos(ang) / mp.cos(th)) ** n
        return lead + mp.log(tot)


def area_row(area: int) -> dict:
    k = C.level_of_area(area)
    n = C.n_cell_of_area(area)
    sp = splits_of(n)
    snaps = {n}
    for _name, parts in sp:
        acc = 0
        for prt in parts:
            snaps.add(prt)
            acc += prt
            snaps.add(acc)
        snaps.add(n - parts[0])
    snaps.discard(0)
    st = propagate_log(k, n, snaps)
    direct = st[n][1] + math.log(float(st[n][0][0]))
    devs = {}
    for name, parts in sp:
        if len(parts) == 2:
            glued = log_dot(st[parts[0]], st[parts[1]])
            devs[name] = abs(glued - direct)
        else:
            a, b, c = parts
            left = log_dot(st[a + b], st[c])
            right = log_dot(st[a], st[b + c])
            devs[name] = max(abs(left - direct), abs(right - direct), abs(left - right))
    verl = float(log_verlinde(k, n))
    row = {"area": area, "k": k, "N_cell": n, "log_paths_float": direct, "log_paths_verlinde": verl,
           "float_vs_verlinde": abs(direct - verl), "subdivision_dev": devs}
    if area <= EXACT_AREA_MAX:
        ex = exact_counts(k, n, snaps)
        total = ex[n][0]
        exact_dev = 0
        for _name, parts in sp:
            if len(parts) == 2:
                g = sum(x * y for x, y in zip(ex[parts[0]], ex[parts[1]]))
            else:
                a, b, c = parts
                g = sum(x * y for x, y in zip(ex[a + b], ex[c]))
            exact_dev = max(exact_dev, abs(g - total))
        row["exact_integer_glue_max_abs_diff"] = int(exact_dev)
        row["exact_log_vs_float"] = abs(math.log(total) - direct)
    return row


def bulk_terms() -> dict:
    s1 = C.read_json(C.RESULTS / "s1_inv2a.json")
    s2 = C.read_json(C.RESULTS / "s2_inv2b.json")
    s3 = C.read_json(C.RESULTS / "s3_inv2c.json")
    return {"2A": [r["bulk_log_dim"] for r in s1["rows"]], "2B": [r["bulk_log_dim"] for r in s2["rows"]],
            "2C": [r["bulk_log_dim"] for r in s3["rows"]],
            "2C_code_overlap_min_rel_eig": s3["code_overlap"]["min_rel_eig"]}


def main() -> dict:
    out: dict = {"stage": "s4_corner"}
    sew_rows = []
    ghosts_total = 0
    min_rel = 1.0
    f_dev = 0.0
    twisted = []
    for area in AREAS:
        k = C.level_of_area(area)
        delta = C.qnum(2, k + 2)
        grams = [gram(n, delta) for n in GRAM_POINTS]
        ch = chain(delta)
        fb = fblock_orthogonality(k)
        ghosts_total += sum(g["ghosts"] for g in grams)
        min_rel = min(min_rel, ch["min_rel_eig"], min(g["min_rel_eig"] for g in grams))
        f_dev = max(f_dev, fb["max_dev"])
        sew_rows.append({"area": area, "k": k, "delta": delta, "gram": grams, "chain": ch, "fblocks": fb})
        tw = [gram(n, -delta) for n in GRAM_POINTS]
        twisted.append({"area": area, "k": k, "ghosts_by_points": {str(g["points"]): g["ghosts"] for g in tw},
                        "ghosts_total": sum(g["ghosts"] for g in tw)})
    out["sewing"] = sew_rows
    out["twisted_noncompact_2B_diagnostic"] = twisted
    out["classical_cut_control"] = [classical_cut(j2) for j2 in (4, 6, 8)]
    area_rows = [area_row(a) for a in AREAS]
    out["area"] = area_rows
    bulk = bulk_terms()
    alpha = {}
    s_tot = {}
    for inv in ("2A", "2B", "2C"):
        s_tot[inv] = [r["log_paths_verlinde"] + b for r, b in zip(area_rows, bulk[inv])]
        a9, a10 = AREAS[-2], AREAS[-1]
        alpha[inv] = (math.log(s_tot[inv][-1]) - math.log(s_tot[inv][-2])) / (math.log(a10) - math.log(a9))
    out["S_tot"] = s_tot
    out["alpha_local_top"] = alpha
    out["corner_only_alpha_local_top"] = ((math.log(area_rows[-1]["log_paths_verlinde"])
                                           - math.log(area_rows[-2]["log_paths_verlinde"]))
                                          / (math.log(AREAS[-1]) - math.log(AREAS[-2])))
    sub_dev = max(max(r["subdivision_dev"].values()) for r in area_rows)
    out["subdivision_max_dev_nats"] = sub_dev
    out["float_vs_verlinde_max"] = max(r["float_vs_verlinde"] for r in area_rows)
    out["gate_common"] = {"sew_ghosts_total": int(ghosts_total), "sew_min_rel_eig": min_rel,
                          "f_orth_max_dev": f_dev, "subdivision_max_dev_nats": sub_dev}
    out["sew_min_rel_eig_2C"] = min(min_rel, bulk["2C_code_overlap_min_rel_eig"])
    C.write_json(C.RESULTS / "s4_corner.json", out)
    C.record_decision("S4", "sewing Grams on n = 2..14 interface points; odd n carries one through-line",
                      "two-diamond link states with n points need a defect line when n is odd; the chain test uses "
                      "n = 10 and T_N = sym(G exp(-H_S)^N) for N = 1..8",
                      f"ghosts={ghosts_total}; min_rel_eig={min_rel:.3e}")
    C.record_decision("S4", "F-block test on F^(a,1/2,1/2)_d for every admissible a, d at each level k(A)",
                      "spin-1/2 punctures fuse one at a time, so these blocks generate every recoupling used by the "
                      "corner; q-6j symbols in log space avoid overflow at large k",
                      f"f_orth_max_dev={f_dev:.3e}")
    C.record_decision("S4", "area from SU(2)_k singlet-path counts with exact and Verlinde cross-checks",
                      "float transfer with log scaling at every area, exact integers for A <= 4096, and the 40-digit "
                      "Verlinde formula; subdivision over splits 2:half, 2:quarter, 3:thirds, 3:half-quarter",
                      f"float_vs_verlinde_max={out['float_vs_verlinde_max']:.3e}; subdivision={sub_dev:.3e}")
    return out


if __name__ == "__main__":
    res = main()
    print("gate_common", res["gate_common"], "2C", res["sew_min_rel_eig_2C"])
    print("alpha", res["alpha_local_top"], "corner", res["corner_only_alpha_local_top"])
    print("float vs verlinde", res["float_vs_verlinde_max"])
    print("twisted", [t["ghosts_by_points"] for t in res["twisted_noncompact_2B_diagnostic"][:1]])
    print("classical cut", res["classical_cut_control"])
    print("exact", [(r["area"], r.get("exact_integer_glue_max_abs_diff"), r.get("exact_log_vs_float")) for r in res["area"]])
    print("chains", [round(r["chain"]["min_rel_eig"], 6) for r in res["sewing"]])
    print("gram min", [min(g["min_rel_eig"] for g in r["gram"]) for r in res["sewing"]])
