"""Probe 3: Stage 1 replay, F10, the DKMMR control and an independent brute force.

Mirror data are rebuilt from the MMNS dual polytope and mirror heights:
kappa~ and c~2 on the mirror hypersurface, in the divisor basis that this
module re-identifies by search (the unique 5-ray basis with a unimodular
complement that reproduces both published p exactly), then moved to the
conifold frame with MMNS's basis transformation exactly as their
validation code does (each index contracted with T; c~2' = T c~2 + n_cf e0).

PFV conditions (MMNS 3.13-3.17, 4.13-4.14):
  N = kappa'(M) on bulk indices 1..4, det N != 0, p = (0, N^-1 K_bulk);
  K . p = 0;  A M / 2 integral;  c~2' . M / 24 integral;
  p in the relative interior of the conifold face of the mirror Kahler cone
  (cone_x: outer test on 2-face wall curves and MMNS GV rows, inner exact
  covering by the ambient cones of all 2-face-equivalent chambers reached by
  flips; the single published fan alone is not enough, see single_fan_*);
  K' = (kappa'(M) p)_0 - K_0 > 0;  Q_bulk = -M kappa'(M) p / 2 > 0;
  Q = -M . K / 2 = Q_bulk + M_0 K' / 2,  PASS iff 0 < Q <= L = 50.
"""

import json
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from math import gcd

import numpy as np

import cone_x
import guard_x
import src_x
import toric_x as T

L = 50
SEEDS = ("orome", "aule")


def frac_list(v):
    return [str(x) for x in v]


class Mirror:
    def __init__(self, seed):
        rec = src_x.mmns_record(seed)
        self.seed = seed
        self.rec = rec
        self.poly = T.Polytope(rec["dual points"], rec["points"])
        self.fan = T.Fan(self.poly, rec["mirror heights"])
        self.rays = list(self.poly.active)
        self.T = [list(map(int, r)) for r in rec["basis transformation"]]
        self.gv = [list(map(int, r)) for r in rec["mirror GVs"]]
        self.qcf = list(map(int, rec["conifold curve"]))
        self.M_pub = list(map(int, rec["M vector"]))
        self.K_pub = list(map(int, rec["K vector"]))

    def kappa_in(self, basis):
        n = len(basis)
        k = [[[0] * n for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(a, n):
                for c in range(b, n):
                    v = self.fan.kappa(basis[a], basis[b], basis[c])
                    if v.denominator != 1:
                        raise ValueError("non-integral intersection number in a Z-basis")
                    for x, y, z in {(a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)}:
                        k[x][y][z] = int(v)
        c2 = []
        for a in range(n):
            v = self.fan.c2_dot(basis[a])
            if v.denominator != 1:
                raise ValueError("non-integral c2")
            c2.append(int(v))
        return k, c2

    def to_frame(self, k, c2):
        t = self.T
        n = len(t)
        kp = [[[sum(t[a][i] * t[b][j] * t[c][l] * k[i][j][l]
                    for i in range(n) for j in range(n) for l in range(n) if t[a][i] and t[b][j] and t[c][l])
                for c in range(n)] for b in range(n)] for a in range(n)]
        c2p = [sum(t[a][i] * c2[i] for i in range(n)) for a in range(n)]
        return kp, c2p

    def identify_basis(self, p_pub):
        hits = []
        for basis in combinations(self.rays, 5):
            comp = [r for r in self.rays if r not in basis]
            if abs(T.det_int([self.poly.pts[r] for r in comp])) != 1:
                continue
            k, c2 = self.kappa_in(basis)
            kp, c2p = self.to_frame(k, c2)
            try:
                p = solve_p(kp, self.M_pub, self.K_pub)
            except ValueError:
                continue
            if p == p_pub:
                hits.append((basis, kp, c2p))
        return hits

    def setup(self, basis):
        k, c2 = self.kappa_in(basis)
        self.basis = list(basis)
        self.kp, c2p = self.to_frame(k, c2)
        self.qcf_frame = [sum(self.T[a][i] * self.qcf[i] for i in range(5)) for a in range(5)]
        gv_frame = [[sum(self.T[a][i] * row[i] for i in range(5)) for a in range(5)] + [row[5]] for row in self.gv]
        self.gv_frame = gv_frame
        self.n_cf = next(row[5] for row in gv_frame if row[:5] == self.qcf_frame)
        e0 = [1, 0, 0, 0, 0]
        if self.qcf_frame != e0:
            raise ValueError("conifold curve is not e0 in the conifold frame")
        self.c2p = [c + self.n_cf * e for c, e in zip(c2p, e0)]
        self.c2_plain = c2p
        self.walls = self._walls()
        self.chambers, self.chamber_info = cone_x.explore_chambers(self.poly, self.fan, self.basis, self.T)
        self._check_height_map()
        return self

    def _check_height_map(self):
        """The class-to-heights map used for flips must reproduce the published chamber."""
        from scipy.optimize import linprog
        normals = self.chambers[0]["normals"]
        a_ub = [[-float(x) for x in n] + [1.0] for n in normals]
        res = linprog(c=[0.0] * 5 + [-1.0], A_ub=a_ub, b_ub=[0.0] * len(a_ub),
                      bounds=[(-1, 1)] * 5 + [(None, 1)], method="highs")
        t = [Fraction(x).limit_denominator(10 ** 4) for x in res.x[:5]]
        if min(cone_x._dot(n, t) for n in normals) <= 0:
            raise AssertionError("no exact interior class for the published chamber")
        fan = cone_x._fan_from_class(self.poly, self.basis, self.T, t)
        if tuple(fan.cones) != tuple(self.fan.cones):
            raise AssertionError("height map does not reproduce the published mirror chamber")

    def _walls(self):
        pts = self.poly.pts
        out = []
        for tau, cones in self.fan.walls().items():
            if len(cones) != 2:
                continue
            tau = sorted(tau)
            mult = 0
            rows = [pts[i] for i in tau]
            for cols in combinations(range(4), 3):
                mult = gcd(mult, T.det_int([[r[c] for c in cols] for r in rows]))
            # D_b . V(tau) = mult(tau) D_b D_tau; rational on a simplicial fan, so keep the
            # primitive integral vector on the same ray (only the direction enters the test)
            q = [mult * self.fan.quad(tuple(sorted(tau + [b]))) for b in self.basis]
            den = 1
            for x in q:
                den = den * x.denominator // gcd(den, x.denominator)
            q = [int(x * den) for x in q]
            g = 0
            for x in q:
                g = gcd(g, x)
            q = [x // g for x in q] if g else q
            qf = [sum(self.T[a][i] * q[i] for i in range(5)) for a in range(5)]
            out.append({"wall": tau, "q_frame": qf})
        return out


def solve_p(kp, M, K):
    n = len(M)
    N = [[sum(kp[a][b][c] * M[c] for c in range(n)) for b in range(1, n)] for a in range(1, n)]
    pb = T.solve_q(N, K[1:])
    return [Fraction(0)] + pb


def evaluate(mir, M, K, limit=L):
    n = 5
    kp = mir.kp
    Nfull = [[sum(kp[a][b][c] * M[c] for c in range(n)) for b in range(n)] for a in range(n)]
    Nb = [row[1:] for row in Nfull[1:]]
    det = T.det_int(Nb)
    out = {"M": list(M), "K": list(K), "det_N": det}
    if det == 0:
        out["grade"] = "FAIL"
        out["reason"] = "singular N"
        return out
    p = [Fraction(0)] + T.solve_q(Nb, K[1:])
    kdotp = sum(Fraction(k) * x for k, x in zip(K, p))
    kMp = [sum(Nfull[a][b] * p[b] for b in range(n)) for a in range(n)]
    A = [[kp[a][b][b] if a <= b else kp[b][a][a] for b in range(n)] for a in range(n)]
    AM = [sum(A[a][b] * M[b] for b in range(n)) for a in range(n)]
    lin = [Fraction(x, 2) for x in AM]
    const = Fraction(sum(c * m for c, m in zip(mir.c2p, M)), 24)
    kprime = kMp[0] - K[0]
    qbulk = -sum(M[a] * kMp[a] for a in range(n)) / 2
    Q = Fraction(-sum(m * k for m, k in zip(M, K)), 2)
    gv_vals = [(sum(Fraction(r[a]) * p[a] for a in range(n)), r) for r in mir.gv_frame]
    gv_bad = [r[:5] for v, r in gv_vals if v <= 0 and r[:5] != mir.qcf_frame]
    gv_margin = min(v for v, r in gv_vals if r[:5] != mir.qcf_frame)
    wall_vals = [(sum(Fraction(w["q_frame"][a]) * p[a] for a in range(n)), w) for w in mir.walls]
    zero = [w["q_frame"] for v, w in wall_vals if v == 0]
    negative = [w["q_frame"] for v, w in wall_vals if v < 0]
    single_fan = (not negative) and all(z[1:] == [0, 0, 0, 0] and z[0] > 0 for z in zero) and bool(zero)
    cone = cone_x.certify(p, mir.chambers, mir.gv_frame, [1, 0, 0, 0, 0])
    checks = {
        "invertible": True,
        "K_dot_p_zero": kdotp == 0,
        "A_M_even": all(x.denominator == 1 for x in lin),
        "c2prime_M_24": const.denominator == 1,
        "cone_outer_two_face_and_gv": cone["outer"]["passes"],
        "cone_inner_covering": cone["inner"]["certified"],
        "cone_gv_test": not gv_bad,
        "K_prime_positive": kprime > 0,
        "bulk_Q_positive": qbulk > 0,
        "Q_identity": Q == qbulk + Fraction(M[0]) * kprime / 2,
        "tadpole": 0 < Q <= limit,
    }
    out.update({
        "p": frac_list(p), "K_dot_p": str(kdotp), "period_linear_shifts": frac_list(lin),
        "period_constant_shift": str(const), "K_prime": str(kprime), "bulk_Q": str(qbulk), "Q": str(Q),
        "mobile_margin": str(limit - Q), "gv_margin": str(gv_margin),
        "cone_margin": cone["outer"]["margin"], "cone_inner_margin": cone["inner"].get("inner_margin"),
        "cone_chambers_at_p": cone["inner"]["chambers"],
        "cone_active_hyperplanes": [list(h) for h in cone["inner"].get("active_hyperplanes", [])],
        "single_fan_certificate": single_fan, "single_fan_zero_walls": zero, "checks": checks,
        "all_even_K": all(k % 2 == 0 for k in K),
    })
    core = [k for k in checks if k != "tadpole"]
    out["grade"] = "PASS" if all(checks[k] for k in core) and checks["tadpole"] else "FAIL"
    return out


def zcf_estimate(gs, M0, kprime, ncf):
    """MMNS (3.11) with Q_throat ~ M K': |z_cf| ~ exp(-2 pi K' / (g_s M n_cf)) / (2 pi)."""
    return float(np.exp(-2 * np.pi * float(kprime) / (gs * M0 * ncf)) / (2 * np.pi))


# -------------------------------------------------------------- brute force
def _adjugate_batch(N):
    """Exact integer adjugate and determinant of a batch of 4x4 int64 matrices."""
    m = N.shape[0]
    cof = np.empty((m, 4, 4), dtype=np.int64)
    idx = [0, 1, 2, 3]
    for i in range(4):
        for j in range(4):
            r = [x for x in idx if x != i]
            c = [x for x in idx if x != j]
            s = N[:, r][:, :, c]
            d3 = (s[:, 0, 0] * (s[:, 1, 1] * s[:, 2, 2] - s[:, 1, 2] * s[:, 2, 1])
                  - s[:, 0, 1] * (s[:, 1, 0] * s[:, 2, 2] - s[:, 1, 2] * s[:, 2, 0])
                  + s[:, 0, 2] * (s[:, 1, 0] * s[:, 2, 1] - s[:, 1, 1] * s[:, 2, 0]))
            cof[:, i, j] = (-1) ** (i + j) * d3
    det = np.einsum("mj,mj->m", N[:, 0, :], cof[:, 0, :])
    return np.transpose(cof, (0, 2, 1)), det


def brute_force(mir, m0_values, bulk_abs, k_abs=5, k2_max=49, limit=L, chunk=4096):
    """Independent enumeration over an even-M sub-lattice; exact integer arithmetic throughout.

    p_bulk = adj(N) K_bulk / det(N), so K . p = 0 and every cone sign is an
    integer sign; the cone verdict depends only on the sign pattern of p against
    the finite list of chamber normals and GV rows, and is computed exactly once
    per pattern with cone_x.certify. Rows that survive are re-graded by evaluate().
    """
    kp = np.array(mir.kp, dtype=np.int64)
    c2p = np.array(mir.c2p, dtype=np.int64)
    rng = list(range(-bulk_abs, bulk_abs + 1, 2))
    # K_bulk = 0 gives p = 0, which fails the outer cone test outright
    kb = np.array([k for k in product(range(-k_abs, k_abs + 1), repeat=4)
                   if 0 < sum(x * x for x in k) <= k2_max], dtype=np.int64)
    kb2 = (kb * kb).sum(axis=1)
    orows = cone_x.outer_rows(mir.chambers, mir.gv_frame, [1, 0, 0, 0, 0])
    ob = np.array([r[1:] for r in orows], dtype=np.int64)          # p_0 = 0: bulk entries suffice
    rows = sorted({tuple(n) for ch in mir.chambers for n in ch["normals"]} | set(orows))
    nb = np.array([r[1:] for r in rows], dtype=np.int64)
    if max(np.abs(nb).max(), np.abs(ob).max()) > 2 ** 12:
        raise OverflowError("normal entries too large for the int64 sign products below")
    allM = np.array([(m0,) + mb for m0 in m0_values for mb in product(rng, repeat=4)], dtype=np.int64)
    stats = {"M_box": int(len(allM)), "M_c2": 0, "M_A_even": 0, "M_invertible": 0,
             "K_bulk_vectors": int(len(kb)), "bulk_orthogonal_pairs": 0, "outer_pass_pairs": 0, "cone_pass_pairs": 0,
             "bulk_Q_positive_pairs": 0, "sign_patterns": 0, "rows_through_L_plus_2": 0}
    A = np.array([[mir.kp[min(a, b)][max(a, b)][max(a, b)] for b in range(5)] for a in range(5)], dtype=np.int64)
    pattern_cache = {}
    found = []
    for lo in range(0, len(allM), chunk):
        Ms = allM[lo:lo + chunk]
        Ms = Ms[(Ms @ c2p) % 24 == 0]
        stats["M_c2"] += int(len(Ms))
        Ms = Ms[np.all((Ms @ A.T) % 2 == 0, axis=1)]
        stats["M_A_even"] += int(len(Ms))
        if not len(Ms):
            continue
        Nfull = np.einsum("abc,mc->mab", kp, Ms)
        adj, det = _adjugate_batch(Nfull[:, 1:, 1:])
        keep = det != 0
        Ms, Nfull, adj, det = Ms[keep], Nfull[keep], adj[keep], det[keep]
        stats["M_invertible"] += int(len(Ms))
        if np.abs(adj).max() > 2 ** 44:
            raise OverflowError("adjugate too large for exact float64 products")
        adjf = adj.astype(np.float64)
        kbf = kb.astype(np.float64)
        for i in range(len(Ms)):
            M = Ms[i]
            v = kbf @ adjf[i].T                     # rows: det * p_bulk, exact (< 2^53)
            q = np.einsum("kj,kj->k", kbf, v)        # det * (K_bulk . p_bulk)
            hit = np.nonzero(q == 0)[0]
            if not len(hit):
                continue
            stats["bulk_orthogonal_pairs"] += int(len(hit))
            vi = np.rint(v[hit]).astype(np.int64)
            sgn = 1 if det[i] > 0 else -1
            ok = np.all((vi @ ob.T) * sgn > 0, axis=1)   # outer (necessary) test, exact int64
            stats["outer_pass_pairs"] += int(ok.sum())
            hit, vi = hit[ok], vi[ok]
            if not len(hit):
                continue
            signs = np.sign(vi @ nb.T) * sgn         # |entries| < 2^44 * 20 * max|n|: exact
            mkm = [int(x) for x in (M @ Nfull[i])[1:]]   # (M kappa M)_b, b = 1..4
            k0row = [int(x) for x in Nfull[i][0, 1:]]
            for j, h in enumerate(hit):
                key = signs[j].tobytes()
                if key not in pattern_cache:
                    p = [Fraction(0)] + [Fraction(int(x), int(det[i])) for x in vi[j]]
                    pattern_cache[key] = cone_x.certify(p, mir.chambers, mir.gv_frame, [1, 0, 0, 0, 0],
                                                        orows)["certified"]
                if not pattern_cache[key]:
                    continue
                stats["cone_pass_pairs"] += 1
                vj = [int(x) for x in vi[j]]
                if -sum(a * b for a, b in zip(mkm, vj)) * sgn <= 0:      # sign of Q_bulk, Python ints
                    continue
                stats["bulk_Q_positive_pairs"] += 1
                kpm0 = Fraction(sum(a * b for a, b in zip(k0row, vj)), int(det[i]))   # (kappa M p)_0
                for k0 in range(-k_abs, k_abs + 1):
                    if k0 * k0 + kb2[h] > k2_max or not k0 < kpm0:
                        continue
                    K = [k0] + [int(x) for x in kb[h]]
                    Q2 = -int(M @ np.array(K, dtype=np.int64))
                    if not 0 < Q2 <= 2 * (limit + 2):
                        continue
                    ev = evaluate(mir, [int(x) for x in M], K, limit)
                    c = ev["checks"]
                    if not all(c[k] for k in c if k != "tadpole"):
                        raise AssertionError("vectorised filter and exact re-grade disagree")
                    found.append(ev)
    stats["sign_patterns"] = len(pattern_cache)
    stats["rows_through_L_plus_2"] = len(found)
    stats["passes"] = sum(1 for r in found if r["grade"] == "PASS")
    return found, stats


def dkmmr_control():
    rec = "5-113-4627-main"
    pts = src_x.dkmmr_rows(rec, "dual_points")
    xpts = src_x.dkmmr_rows(rec, "points")
    cones = [row[1:] for row in src_x.dkmmr_rows(rec, "dual_simplices")]
    M = src_x.dkmmr_rows(rec, "M_vec")[0]
    K = src_x.dkmmr_rows(rec, "K_vec")[0]
    poly = T.Polytope(pts, xpts)
    fan = T.Fan.from_cones(poly, cones)
    rays = sorted({x for c in cones for x in c})
    hits = []
    for basis in combinations(rays, 5):
        comp = [r for r in rays if r not in basis]
        if abs(T.det_int([poly.pts[r] for r in comp])) != 1:
            continue
        k = [[[fan.kappa(basis[a], basis[b], basis[c]) for c in range(5)] for b in range(5)] for a in range(5)]
        N = [[sum(k[a][b][c] * M[c] for c in range(5)) for b in range(5)] for a in range(5)]
        if any(x.denominator != 1 for row in N for x in row):
            continue
        det = T.det_int([[int(x) for x in row] for row in N])
        if det == 0:
            continue
        p = T.solve_q(N, K)
        kdotp = sum(Fraction(a) * b for a, b in zip(K, p))
        hits.append({"basis": list(basis), "det_N": det, "K_dot_p": str(kdotp), "p": frac_list(p)})
    match = [h for h in hits if abs(h["det_N"]) == 107648 and h["K_dot_p"] == "0"]
    return {"record": rec, "M": M, "K": K, "Q": str(Fraction(-sum(a * b for a, b in zip(M, K)), 2)),
            "cones": len(cones), "fan_volume": fan.volume, "bases_tested": len(hits),
            "bases_matching_det_and_orthogonality": match,
            "det_N_values": sorted({abs(h["det_N"]) for h in hits})}


TRACK_COMMIT = "94c337ce0703dd5b7a8ac676de6c5f223de20c14"
TRACK_STAGE1 = "exploratory/wave24_track24k_k3a_rho_r_orome_pfv_and_quiver/pfv_stage1.json"


def track_rows():
    """24K's committed Stage 1 rows, read from its pinned commit with git show (never imported)."""
    import subprocess
    raw = subprocess.run(["git", "show", f"{TRACK_COMMIT}:{TRACK_STAGE1}"], capture_output=True,
                         check=True, cwd=str(guard_x.HERE)).stdout
    return json.loads(raw)


def compare_with_track(bf, m0_values, bulk_abs, k_abs=5, k2_max=49, limit=L):
    data = track_rows()
    out = {"track_commit": TRACK_COMMIT, "seeds": {}}
    for block in data["seeds"]:
        seed = block["seed"]
        inbox = set()
        for r in block["rows"]:
            M, K = r["M"], r["K_published_sign"]
            if (M[0] in m0_values and all(abs(x) <= bulk_abs for x in M[1:])
                    and all(abs(x) <= k_abs for x in K) and sum(x * x for x in K) <= k2_max
                    and 0 < Fraction(r["Q"]) <= limit + 2):
                inbox.add((tuple(M), tuple(K), r["grade"]))
        mine = {(tuple(r["M"]), tuple(r["K"]), r["grade"]) for r in bf["seeds"][seed]["rows"]}
        out["seeds"][seed] = {
            "track_rows_in_box": len(inbox), "audit_rows_in_box": len(mine),
            "identical_sets_with_grades": inbox == mine,
            "only_track": sorted([list(map(list, x[:2])) + [x[2]] for x in inbox - mine])[:20],
            "only_audit": sorted([list(map(list, x[:2])) + [x[2]] for x in mine - inbox])[:20],
            "track_passes_in_box": sum(1 for x in inbox if x[2] == "PASS"),
            "audit_passes_in_box": sum(1 for x in mine if x[2] == "PASS"),
        }
    return out


def main(out_path="outputs/pfv_replay.json", bf_path="outputs/pfv_bruteforce.json", bulk_abs=12, m0_max=12):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    witnesses = {
        "orome": {"published": ([16, 12, -10, -30, -14], [-4, 4, 1, 3, -1]),
                  "minimum_Q": ([4, 4, -4, -10, -4], [-2, 3, 2, 2, -1]),
                  "all_even_minimum_Q": ([4, 10, -20, -16, -30], [0, -4, 2, -2, 0])},
        "aule": {"published": ([20, 4, 8, -18, -20], [-5, -1, 0, 1, -1]),
                 "minimum_Q": ([4, 2, 2, -16, -4], [-1, -3, -2, 1, -2]),
                 "all_even_minimum_Q": ([8, -2, -4, 6, -2], [-4, -2, 2, -2, 0])},
    }
    result = {"gate": gate, "seeds": {}, "dkmmr": None}
    mirrors = {}
    for seed in SEEDS:
        mir = Mirror(seed)
        p_pub = [Fraction(x).limit_denominator(1000) for x in mir.rec["P vector"]]
        hits = mir.identify_basis(p_pub)
        if len(hits) != 1:
            raise AssertionError(f"{seed}: {len(hits)} bases reproduce the published p")
        mir.setup(hits[0][0])
        mirrors[seed] = mir
        reps = {name: evaluate(mir, M, K) for name, (M, K) in witnesses[seed].items()}
        # the published pairs at L + 1 (reachability control)
        reps["published_at_L_plus_1"] = evaluate(mir, *witnesses[seed]["published"], limit=L + 1)
        kpr = Fraction(reps["published"]["K_prime"])
        susy_gs, susy_z = mir.rec["SUSY gs"], abs(complex(mir.rec["SUSY zcf"]))
        result["seeds"][seed] = {
            "basis": mir.basis, "bases_reproducing_published_p": len(hits),
            "mirror_cones": len(mir.fan.cones), "mirror_volume": mir.fan.volume,
            "kappa_frame": mir.kp, "c2_frame": mir.c2_plain, "c2_prime": mir.c2p, "n_cf": mir.n_cf,
            "interior_walls": len(mir.walls), "replays": reps,
            "two_face_equivalent_chambers": len(mir.chambers), "chamber_search": mir.chamber_info,
            "K_prime_exact": str(kpr),
            "K_prime_lattice": "p in (1/%d)Z^5, so K' - K'_0-shift lies in (1/%d)Z" % (
                max(Fraction(x).denominator for x in reps["published"]["p"]),
                max(Fraction(x).denominator for x in reps["published"]["p"])),
            "zcf_leading_order_check": {
                "SUSY_gs": susy_gs, "SUSY_zcf_abs": susy_z,
                "estimate_with_exact_K_prime": zcf_estimate(susy_gs, witnesses[seed]["published"][0][0], kpr, mir.n_cf),
            },
        }
    aule = result["seeds"]["aule"]
    alt = Fraction(17, 5)
    aule["F10"] = {
        "exact_K_prime": aule["K_prime_exact"], "printed_K_prime": "17/5",
        "printed_in_lattice": (alt * 48).denominator == 1,
        "zcf_estimate_printed": zcf_estimate(aule["zcf_leading_order_check"]["SUSY_gs"], 20, alt, mirrors["aule"].n_cf),
        "zcf_estimate_exact": aule["zcf_leading_order_check"]["estimate_with_exact_K_prime"],
        "zcf_published": aule["zcf_leading_order_check"]["SUSY_zcf_abs"],
    }
    result["dkmmr"] = dkmmr_control()
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=1, sort_keys=True, allow_nan=False, default=str)
        handle.write("\n")
    guard_x.ledger("pfv_x replay", cpu0, wall0, "witness replays, F10, DKMMR control")
    # brute force
    gate2 = guard_x.gate()
    cpu1, wall1 = guard_x.cpu_seconds(), time.time()
    bf = {"gate": gate2, "box": {"M0": list(range(2, m0_max + 1, 2)), "M_bulk_abs": bulk_abs,
                                  "M_parity": "even", "K_abs": 5, "K2_max": 49, "Q_window": [1, L + 2]},
          "seeds": {}}
    for seed in SEEDS:
        found, stats = brute_force(mirrors[seed], range(2, m0_max + 1, 2), bulk_abs)
        bf["seeds"][seed] = {"stats": stats,
                             "rows": [{"M": r["M"], "K": r["K"], "Q": r["Q"], "grade": r["grade"],
                                       "cone_margin": r["cone_margin"], "K_prime": r["K_prime"],
                                       "bulk_Q": r["bulk_Q"], "all_even_K": r["all_even_K"]} for r in found]}
    bf["comparison_with_track"] = compare_with_track(bf, list(range(2, m0_max + 1, 2)), bulk_abs)
    with open(bf_path, "w") as handle:
        json.dump(bf, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    guard_x.ledger("pfv_x brute force", cpu1, wall1, f"even M box |M_bulk|<={bulk_abs}, M0<={m0_max}")
    return result, bf


if __name__ == "__main__":
    res, bf = main()
    for seed, d in res["seeds"].items():
        print(seed, "basis", d["basis"], "n_cf", d["n_cf"], "c2'", d["c2_prime"], "walls", d["interior_walls"])
        for name, r in d["replays"].items():
            print("  ", name, r["grade"], "det", r["det_N"], "Q", r["Q"], "p", r["p"], "K'", r["K_prime"],
                  "Qb", r["bulk_Q"], "cone", r["cone_margin"], r["cone_chambers_at_p"], "gv", r["gv_margin"],
                  "lin", r["period_linear_shifts"], "const", r["period_constant_shift"],
                  {k: v for k, v in r["checks"].items() if not v})
        print("  zcf", d["zcf_leading_order_check"])
    print("F10", res["seeds"]["aule"]["F10"])
    print("DKMMR", {k: v for k, v in res["dkmmr"].items() if k != "bases_matching_det_and_orthogonality"},
          res["dkmmr"]["bases_matching_det_and_orthogonality"][:3])
    for seed, d in bf["seeds"].items():
        from collections import Counter
        print("BF", seed, d["stats"], Counter(r["grade"] for r in d["rows"]))
    print("vs track", json.dumps(bf["comparison_with_track"])[:2000])
