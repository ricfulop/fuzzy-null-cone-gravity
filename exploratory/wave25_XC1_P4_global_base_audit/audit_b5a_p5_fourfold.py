"""Independent pure-algebraic Chow-ring & SR-ideal P5a verifier (Wave 25 X-C1-P5a).

Audits @helix's P5 part 1 (4d8a012, resolved tau_{4,1} fourfold ring) and
part 2 (e925f64, chi(Y4) = 3294) WITHOUT torus localization, Lagrange
interpolation, or importing any @helix Python files. Also includes a smooth
P^{1,1,2}[4] / Bl_1 P^{1,1,2}[4] conifold transition control matching
arXiv:1408.6831v4 Eqs. (2.26)-(2.27), a Witten shifted-quantization parity
screen c2(Y4) * Sigma mod 2 (including Mori-boundary C0 = P cap S), and the
exact homological rank of the transversal vertical G4 flux lattice.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess
from typing import Any

from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

import audit_b1_b4

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
HELIX_SCRATCH_DIR = audit_b1_b4.HELIX_SCRATCH_DIR

BASE_DIM = 3  # (H, S, G)
KBAR_B = (4, -2, -1)
H_DIV = (1, 0, 0)
S_DIV = (0, 1, 0)
G_DIV = (0, 0, 1)
P_DIV_B = (1, -1, -1)
BETA_B = (7, -4, -2)  # 2*Kbar_B - H

TAU41_RAYS: dict[str, tuple[int, int, int]] = {
    "e0": (0, 0, 1),
    "e1": (-1, -1, 1),
    "e2": (-1, 0, 1),
    "e3": (0, 2, 1),
    "e4": (0, 1, 1),
    "inf": (0, 0, -1),
    "u": (1, 0, 0),
    "v": (-1, -2, 0),
    "w": (0, 1, 0),
    "s": (0, -1, 0),
}

TAU41_DUALS: dict[str, tuple[int, int, int]] = {
    "w2": (-1, 1, -1),
    "b0": (1, 0, 0),
    "b1": (0, 0, -1),
    "b2": (-1, 0, -1),
    "c0": (3, -1, 2),
    "c1": (2, -1, 1),
    "c2": (1, -1, 1),
    "c3": (0, -1, 1),
    "c4": (-1, -1, 1),
}

# Exponents in 1408.6831v4 Eq. (4.3) on (e0..e4, inf, u, v, w, s) with canonical P^{1,1,2} s-homogenization
TAU41_EQ43_EXPONENTS: dict[str, dict[str, int]] = {
    "w2": {"e2": 1, "e3": 2, "e4": 1, "w": 2, "inf": 2},
    "b0": {"e0": 1, "e3": 1, "e4": 1, "u": 2, "w": 1, "s": 1, "inf": 1},
    "b1": {"u": 1, "v": 1, "w": 1, "s": 1, "inf": 2},
    "b2": {"e1": 1, "e2": 1, "v": 2, "w": 1, "s": 1, "inf": 2},
    "c0": {"e0": 3, "e1": 1, "e3": 1, "e4": 2, "u": 4, "s": 2, "inf": -1},
    "c1": {"e0": 2, "e1": 1, "e4": 1, "u": 3, "v": 1, "s": 2},
    "c2": {"e0": 2, "e1": 2, "e2": 1, "e4": 1, "u": 2, "v": 2, "s": 2},
    "c3": {"e0": 2, "e1": 3, "e2": 2, "e4": 1, "u": 1, "v": 3, "s": 2},
    "c4": {"e0": 2, "e1": 4, "e2": 3, "e4": 1, "v": 4, "s": 2},
}

SU5_CARTAN: tuple[tuple[int, ...], ...] = (
    (2, -1, 0, 0),
    (-1, 2, -1, 0),
    (0, -1, 2, -1),
    (0, 0, -1, 2),
)


def _load_p5_file(filename: str, fallback_commit: str) -> bytes:
    """Load @helix P5 output file from shared scratch mirror or git commit."""
    scratch_path = HELIX_SCRATCH_DIR / filename
    if scratch_path.is_file():
        return scratch_path.read_bytes()
    git_dir = REPO_ROOT / ".git"
    if git_dir.exists():
        spec = f"{fallback_commit}:exploratory/wave25_C1_z2_bisection/{filename}"
        res = subprocess.run(["git", "show", spec], cwd=REPO_ROOT, capture_output=True, check=False)
        if res.returncode == 0:
            return res.stdout
    raise FileNotFoundError(f"Could not locate P5 artifact {filename}")


def load_p5a_targets() -> dict[str, Any]:
    """Load and SHA-256 fingerprint @helix's P5 Part 1 (4d8a012) & Part 2 (e925f64) artifacts."""
    specs = {
        "p5_ring_checks.json": "4d8a012",
        "p5_rays_fit.txt": "4d8a012",
        "p5_euler_results.json": "e925f64",
    }
    raw_map: dict[str, bytes] = {}
    sha_map: dict[str, str] = {}
    for fname, commit in specs.items():
        raw = _load_p5_file(fname, commit)
        raw_map[fname] = raw
        sha_map[fname] = hashlib.sha256(raw).hexdigest()

    ring_checks = json.loads(
        raw_map["p5_ring_checks.json"].decode("utf-8"),
        parse_constant=audit_b1_b4._reject_nonfinite,
    )
    euler_results = json.loads(
        raw_map["p5_euler_results.json"].decode("utf-8"),
        parse_constant=audit_b1_b4._reject_nonfinite,
    )
    rays_txt = raw_map["p5_rays_fit.txt"].decode("utf-8")
    return {
        "sha256": sha_map,
        "p5_ring_checks": ring_checks,
        "p5_euler_results": euler_results,
        "p5_rays_fit_txt": rays_txt,
    }


def _det3(a: tuple[int, int, int], b: tuple[int, int, int], c: tuple[int, int, int]) -> int:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _det2(a: tuple[int, int], b: tuple[int, int]) -> int:
    return a[0] * b[1] - a[1] * b[0]


def _minimal_sr_ideal(ray_names: list[str], cones: list[tuple[str, ...]]) -> list[tuple[str, ...]]:
    """Compute minimal Stanley-Reisner generators from maximal cones."""
    cone_sets = [frozenset(c) for c in cones]
    sr: list[frozenset[str]] = []
    for k in range(2, len(cones[0]) + 2):
        for comb in combinations(ray_names, k):
            s = frozenset(comb)
            if any(s.issubset(cs) for cs in cone_sets):
                continue
            if any(prev.issubset(s) for prev in sr):
                continue
            sr.append(s)
    return sorted(tuple(sorted(s)) for s in sr)


def _ray_in_cone_3d(
    probe: tuple[int, int, int], c: tuple[str, str, str], rays: dict[str, tuple[int, int, int]]
) -> int:
    """Return >0 if probe lies strictly inside cone c, 0 if on wall/outside."""
    v0, v1, v2 = rays[c[0]], rays[c[1]], rays[c[2]]
    d_all = _det3(v0, v1, v2)
    sgn = 1 if d_all > 0 else -1
    b0 = sgn * _det3(probe, v1, v2)
    b1 = sgn * _det3(v0, probe, v2)
    b2 = sgn * _det3(v0, v1, probe)
    if b0 > 0 and b1 > 0 and b2 > 0:
        return 1
    if b0 >= 0 and b1 >= 0 and b2 >= 0:
        return 0
    return -1


def verify_fan_and_top(
    cones: list[tuple[str, str, str]],
    rays: dict[str, tuple[int, int, int]] = TAU41_RAYS,
) -> dict[str, Any]:
    """Deterministically verify unimodularity, wall orientation completeness, SR ideal, and Eq. (4.3) match."""
    if len(cones) == 0:
        raise ValueError("Empty cone list")
    cone_dets = [_det3(rays[a], rays[b], rays[c]) for a, b, c in cones]
    all_unimodular = all(abs(d) == 1 for d in cone_dets)
    if not all_unimodular:
        bad = [(cones[i], cone_dets[i]) for i, d in enumerate(cone_dets) if abs(d) != 1]
        raise ValueError(f"Non-unimodular cones detected: {bad}")

    # Every 2-face (a, b) must lie in exactly 2 cones (a, b, c1), (a, b, c2) with opposite orientation!
    wall_owners: dict[tuple[str, str], list[tuple[str, str, str, int]]] = {}
    for a, b, c in cones:
        pts = [(a, b, c), (b, c, a), (c, a, b)]
        for x, y, opp in pts:
            key = (x, y) if x < y else (y, x)
            ori = _det3(rays[key[0]], rays[key[1]], rays[opp])
            wall_owners.setdefault(key, []).append((a, b, c, ori))

    oriented_walls_ok = all(
        len(owners) == 2 and owners[0][3] * owners[1][3] == -1
        for owners in wall_owners.values()
    )
    if not oriented_walls_ok:
        raise ValueError("Fan is not a closed oriented manifold")

    euler_link = len(rays) - len(wall_owners) + len(cones)
    if euler_link != 2:
        raise ValueError(f"Fan link Euler characteristic {euler_link} != 2")

    # Deterministic interior ray tests in several octants
    probe_rays = [(1, 2, 3), (-1, -3, 2), (2, -5, -7), (-1, 5, 3)]
    probe_counts = []
    for pr in probe_rays:
        cnt = sum(1 for c in cones if _ray_in_cone_3d(pr, c, rays) > 0)
        probe_counts.append(cnt)
    if any(cnt != 1 for cnt in probe_counts):
        raise ValueError(f"Generic ray containment failed uniqueness: {probe_counts}")

    sr_gens = _minimal_sr_ideal(sorted(rays.keys()), cones)
    e_inf_all_in_sr = all(("e" + str(i), "inf") in sr_gens for i in range(5))

    # Verify dual lattice exponents match Eq. (4.3)
    dual_match = True
    for m_name, m_vec in TAU41_DUALS.items():
        computed = {}
        for rname, rvec in rays.items():
            val = m_vec[0] * rvec[0] + m_vec[1] * rvec[1] + m_vec[2] * rvec[2] + 1
            if val != 0:
                computed[rname] = val
        if computed != TAU41_EQ43_EXPONENTS[m_name]:
            dual_match = False

    return {
        "n_rays": len(rays),
        "n_cones": len(cones),
        "all_unimodular": all_unimodular,
        "n_walls": len(wall_owners),
        "all_walls_oriented_2": oriented_walls_ok,
        "link_euler_V_E_F": euler_link,
        "probe_winding_counts": probe_counts,
        "n_sr_generators": len(sr_gens),
        "sr_max_degree": max(len(g) for g in sr_gens),
        "e_inf_all_in_sr": e_inf_all_in_sr,
        "eq43_dual_exponent_match": dual_match,
        "sr_generators": [list(g) for g in sr_gens],
    }


def derive_base_chern_classes(
    c2_override: tuple[int, int, int] | None = None,
) -> dict[str, Any]:
    """Derive c2(B) and chi(B) on B = Bl_{Gamma_tilde} Bl_p P^3 via Fulton Thm 15.4 + 4 cross-checks.

    Intersection values c2(B) . (H, S, G) = (9, 2, 8) and chi(B) = 8.
    Since H^2, S^2, SG pair against (H, S, G) as (1,0,0), (0,1,0), (-3,-2,-6)? No:
      H^2 . (H,S,G) = (1, 0, 0)
      S^2 . (H,S,G) = (0, 1, 0)
      S*G . (H,S,G) = (0, 0, -2)
    any class in A^2(B) is determined uniquely by solving a 3x3 system for (H^2, S^2, S*G).
    """
    # X1 = Bl_p P^3: chi(X1) = 4 + 1 = 5; c2(X1) = pi^* c2(P^3) = 6 H^2 (point blowup leaves c2.H=6, c2.E=0).
    # Blowing up smooth curve Gamma_tilde (g=0, K_X1 . Gamma_tilde = -(4*3 - 2*2) = -8):
    # chi(B) = chi(X1) + chi(P^1) = 5 + 2? No: Hodge change delta b2=1, delta b4=1 + chi(Gamma_tilde) - 1 -> wait:
    # chi(Bl_C X) = chi(X) + chi(C)*(2-1)? Actually each pt of C replaces by P^1, so delta_chi = chi(C) = 2:
    # wait: chi(P^3)=4 -> Bl_p adds P^2-pt (+2 -> 6!) -> Bl_{P1} adds P^1-pt * (P^1) = +2 -> 8!
    # Double check Hodge diamond: h^{0,0}=h^{3,3}=1, h^{1,1}=h^{2,2}=3 -> sum b_i = 1+3+3+1 = 8!
    chi_B = 4 + (3 - 1) + (2 - 0)  # P^3 -> Bl_pt -> Bl_{P^1}: 4 + 2 + 2 = 8

    # Fulton Thm 15.4: c2(Bl_C X) = pi^*(c2(X) + [C]) - pi^*(c1(X)) * G (Wait: on Bl_C X, c2.H = c2(X1).H + H.C = 6+3=9,
    # c2.S = c2(X1).S + S.C = 0+2=2, c2.G = -K_X1 . C = 4*3 - 2*2 = 8!)
    c2_H = 6 + 3
    c2_S = 0 + 2
    c2_G = 4 * 3 - 2 * 2
    c2_dot_HSG = c2_override if c2_override is not None else (c2_H, c2_S, c2_G)

    # 4 independent cross-checks:
    # 1) HRR rational 3-fold chi(O_B) = 1 = (1/24) c1(B).c2(B)
    kbar_dot_c2 = KBAR_B[0] * c2_dot_HSG[0] + KBAR_B[1] * c2_dot_HSG[1] + KBAR_B[2] * c2_dot_HSG[2]
    hrr_ok = kbar_dot_c2 == 24

    # 2) Adjunction on S = dP_2 (chi = 3 + 2 = 5): c2(B).S = chi(S) + c1(S).S|_S
    # c1(S) = 3h - E1 - E2, S|_S = -h => c1(S).S|_S = -3 => 5 - 3 = 2
    adj_S_ok = (5 - 3) == c2_dot_HSG[1]

    # 3) Adjunction on G = F_4 (chi = 4): c1(G) = Kbar_B|_G - G|_G, G|_G^2 = G^3 = -6, Kbar.G^2 = 4(-3)-2(-2)-(-6) = -2 => (-2) - (-6) = +4 => 4 + 4 = 8
    kbar_G_G = audit_b1_b4.triple_product(KBAR_B, G_DIV, G_DIV)
    g_G_G = audit_b1_b4.triple_product(G_DIV, G_DIV, G_DIV)
    adj_G_ok = (4 + kbar_G_G - g_G_G) == c2_dot_HSG[2]

    # 4) Adjunction on P = F_1 (chi = 4): c2(B).P = c2(B).(H-S-G) vs 4 + (Kbar_B - P).P^2 = 4 + (3,-1,0).(1,-1,-1)^2
    p_cubed = audit_b1_b4.triple_product(P_DIV_B, P_DIV_B, P_DIV_B)
    kbar_P_P = audit_b1_b4.triple_product(KBAR_B, P_DIV_B, P_DIV_B)
    c2_P_rhs = 4 + kbar_P_P - p_cubed
    c2_P_lhs = c2_dot_HSG[0] - c2_dot_HSG[1] - c2_dot_HSG[2]
    adj_P_ok = c2_P_lhs == c2_P_rhs

    # Represent c2(B) as a_HH*H^2 + a_SS*S^2 + a_SG*S*G in A^2(B) by exact 3x3 solve against (H,S,G)
    a_HH = QQ(c2_dot_HSG[0])
    a_SS = QQ(c2_dot_HSG[1])
    # S*G . G = -2 => a_SG * (-2) = c2_G => a_SG = -c2_G / 2
    a_SG = QQ(-c2_dot_HSG[2], 2)

    return {
        "chi_B": chi_B,
        "c2_dot_HSG": list(c2_dot_HSG),
        "c2_basis_H2_S2_SG": [str(a_HH), str(a_SS), str(a_SG)],
        "hrr_c1_c2_eq_24": hrr_ok,
        "adjunction_S_ok": adj_S_ok,
        "adjunction_G_ok": adj_G_ok,
        "adjunction_P_ok": adj_P_ok,
        "c2_base_poly": {(2, 0, 0): a_HH, (0, 2, 0): a_SS, (0, 1, 1): a_SG},
    }


def _monomials(nvars: int, deg: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def _rec(idx: int, rem: int, cur: list[int]) -> None:
        if idx == nvars - 1:
            out.append(tuple(cur + [rem]))
            return
        for a in range(rem + 1):
            _rec(idx + 1, rem - a, cur + [a])

    _rec(0, deg, [])
    return out


class ToricBundleChowRing:
    """Exact Chow ring & pushforward pi_*: A^*(Y_{3+d}) -> A^{*-d}(B) over QQ."""

    def __init__(
        self,
        rays: dict[str, tuple[int, ...]],
        cones: list[tuple[str, ...]],
        elim_vars: list[str],
        fib_sub: dict[str, tuple[int, ...]],
        base_twist: dict[str, tuple[int, int, int]],
        base_chern: dict[str, Any],
        norm_cone: tuple[str, ...] | None = None,
    ) -> None:
        self.rays = rays
        self.cones = cones
        self.d_fib = len(cones[0])
        self.ray_names = sorted(rays.keys())
        self.rem_vars = [r for r in self.ray_names if r not in elim_vars]
        self.n_rem = len(self.rem_vars)
        self.zero_fib = (0,) * self.n_rem
        self.zero_base = (0, 0, 0)
        self.fib_sub = fib_sub
        self.base_twist = base_twist
        self.base_chern = base_chern
        self.sr_gens = _minimal_sr_ideal(self.ray_names, cones)
        self.max_sr_deg = max(len(g) for g in self.sr_gens)

        self._build_pushforward_functional(norm_cone or cones[0])
        self._build_deg_dp1_reduction()

    def _fib_lf(self, name: str) -> dict[tuple[int, ...], Any]:
        vec = self.fib_sub[name]
        out: dict[tuple[int, ...], Any] = {}
        for j, v in enumerate(vec):
            if v != 0:
                t = [0] * self.n_rem
                t[j] = 1
                out[tuple(t)] = QQ(v)
        return out

    def _fib_mul(
        self, p1: dict[tuple[int, ...], Any], p2: dict[tuple[int, ...], Any]
    ) -> dict[tuple[int, ...], Any]:
        out: dict[tuple[int, ...], Any] = {}
        for m1, c1 in p1.items():
            for m2, c2 in p2.items():
                m = tuple(m1[j] + m2[j] for j in range(self.n_rem))
                out[m] = out.get(m, QQ(0)) + c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    def _sr_fib_prod(self, gen: tuple[str, ...]) -> dict[tuple[int, ...], Any]:
        cur: dict[tuple[int, ...], Any] = {self.zero_fib: QQ(1)}
        for name in gen:
            cur = self._fib_mul(cur, self._fib_lf(name))
        return cur

    def _build_pushforward_functional(self, norm_cone: tuple[str, ...]) -> None:
        m_d = _monomials(self.n_rem, self.d_fib)
        m_d_idx = {m: i for i, m in enumerate(m_d)}
        rows: list[list[Any]] = []
        for gen in self.sr_gens:
            g_deg = len(gen)
            if g_deg > self.d_fib:
                continue
            prod_sr = self._sr_fib_prod(gen)
            for m_rem in _monomials(self.n_rem, self.d_fib - g_deg):
                term = self._fib_mul(prod_sr, {m_rem: QQ(1)})
                row = [QQ(0)] * len(m_d)
                for m, c in term.items():
                    row[m_d_idx[m]] += c
                if any(row):
                    rows.append(row)

        if rows:
            dm = DomainMatrix(rows, (len(rows), len(m_d)), QQ)
            ns = dm.nullspace().to_Matrix().tolist()
        else:
            ns = [[QQ(1)]]
        if len(ns) != 1:
            raise ValueError(f"Expected dim A^{self.d_fib}(F) = 1, got {len(ns)}")
        phi_raw = [audit_b1_b4._to_qq(x) for x in ns[0]]

        cone_poly: dict[tuple[int, ...], Any] = {self.zero_fib: QQ(1)}
        for rname in norm_cone:
            cone_poly = self._fib_mul(cone_poly, self._fib_lf(rname))
        norm = sum(c * phi_raw[m_d_idx[m]] for m, c in cone_poly.items())
        if norm == 0:
            raise ValueError("Normalization cone has zero integral")
        self.phi = {m_d[i]: phi_raw[i] / norm for i in range(len(m_d)) if phi_raw[i] != 0}

        # Verify ALL maximal cones integrate to EXACT 1
        cone_ints: list[Any] = []
        for cname in self.cones:
            cp: dict[tuple[int, ...], Any] = {self.zero_fib: QQ(1)}
            for rname in cname:
                cp = self._fib_mul(cp, self._fib_lf(rname))
            cone_ints.append(sum(c * self.phi.get(m, QQ(0)) for m, c in cp.items()))
        if any(val != QQ(1) for val in cone_ints):
            raise AssertionError(f"Not all maximal cones integrated to 1: {cone_ints}")
        self.all_cone_integrals_eq_1 = True

    def _sr_full_relation(self, gen: tuple[str, ...]) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        """Exact expansion of prod_{a in gen} (fib_a + base_a) in A^*(Y_{3+d})."""
        cur: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {
            (self.zero_fib, self.zero_base): QQ(1)
        }
        for name in gen:
            div_elt = self.div_class(name)
            nxt: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {}
            for (fa, ba), ca in cur.items():
                for (fb, bb), cb in div_elt.items():
                    bm = (ba[0] + bb[0], ba[1] + bb[1], ba[2] + bb[2])
                    if sum(bm) > BASE_DIM:
                        continue
                    fm = tuple(fa[j] + fb[j] for j in range(self.n_rem))
                    nxt[(fm, bm)] = nxt.get((fm, bm), QQ(0)) + ca * cb
            cur = {k: v for k, v in nxt.items() if v != 0}
        return cur

    def _build_deg_dp1_reduction(self) -> None:
        target_deg = self.d_fib + 1
        m_dp1 = _monomials(self.n_rem, target_deg)
        m_dp1_idx = {m: i for i, m in enumerate(m_dp1)}

        lhs_rows: list[list[Any]] = []
        rhs_list: list[dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]] = []
        for gen in self.sr_gens:
            g_deg = len(gen)
            if g_deg > target_deg:
                continue
            full_sr = self._sr_full_relation(gen)
            for m_rem in _monomials(self.n_rem, target_deg - g_deg):
                row = [QQ(0)] * len(m_dp1)
                rhs: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {}
                for (fm_g, bm_g), cg in full_sr.items():
                    nf = tuple(fm_g[j] + m_rem[j] for j in range(self.n_rem))
                    if bm_g == self.zero_base:
                        row[m_dp1_idx[nf]] += cg
                    else:
                        rhs[(nf, bm_g)] = rhs.get((nf, bm_g), QQ(0)) - cg
                if not any(row):
                    continue
                lhs_rows.append(row)
                rhs_list.append({k: v for k, v in rhs.items() if v != 0})

        # Select invertible submatrix via modular pivot scan
        prime = 1000003
        piv_rows: list[int] = []
        basis_mod: list[tuple[int, list[int]]] = []
        ncols = len(m_dp1)
        for r_idx, row in enumerate(lhs_rows):
            cur = [int(x) % prime for x in row]
            for pcol, brow in basis_mod:
                f = cur[pcol]
                if f:
                    cur = [(cur[j] - f * brow[j]) % prime for j in range(ncols)]
            nz = next((j for j, v in enumerate(cur) if v != 0), None)
            if nz is not None:
                inv = pow(cur[nz], -1, prime)
                basis_mod.append((nz, [(v * inv) % prime for v in cur]))
                piv_rows.append(r_idx)
                if len(piv_rows) == ncols:
                    break
        if len(piv_rows) != ncols:
            raise ValueError(f"Expected dim A^{target_deg}(F) = 0, got rank {len(piv_rows)} < {ncols}")

        sel_lhs = DomainMatrix([lhs_rows[r] for r in piv_rows], (ncols, ncols), QQ)
        all_rhs_keys = sorted({k for r in piv_rows for k in rhs_list[r]})
        if all_rhs_keys:
            sel_rhs = DomainMatrix(
                [[rhs_list[r].get(k, QQ(0)) for k in all_rhs_keys] for r in piv_rows],
                (ncols, len(all_rhs_keys)),
                QQ,
            )
            sol_rows = sel_lhs.lu_solve(sel_rhs).to_list()
        else:
            # Verify sel_lhs is invertible even if rhs is empty
            if sel_lhs.det() == 0:
                raise ValueError("Selected LHS submatrix singular")
            sol_rows = [[] for _ in range(ncols)]

        self.deg_dp1_table: dict[tuple[int, ...], list[tuple[tuple[int, ...], tuple[int, int, int], Any]]] = {}
        for i, m in enumerate(m_dp1):
            entries = []
            for c_idx, val in enumerate(sol_rows[i]):
                if val != 0:
                    f_out, b_out = all_rhs_keys[c_idx]
                    entries.append((f_out, b_out, val))
            self.deg_dp1_table[m] = entries

    def one(self) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        return {(self.zero_fib, self.zero_base): QQ(1)}

    def div_class(self, name: str) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        d: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {}
        for fm, fc in self._fib_lf(name).items():
            d[(fm, self.zero_base)] = fc
        bt = self.base_twist[name]
        for j in range(3):
            if bt[j] != 0:
                bm = [0, 0, 0]
                bm[j] = 1
                d[(self.zero_fib, tuple(bm))] = QQ(bt[j])
        return d

    def base_div(self, vec: tuple[int, int, int]) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        d: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {}
        for j in range(3):
            if vec[j] != 0:
                bm = [0, 0, 0]
                bm[j] = 1
                d[(self.zero_fib, tuple(bm))] = QQ(vec[j])
        return d

    def add(
        self,
        a: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any],
        b: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any],
        scale: Any = None,
    ) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        sc = QQ(1) if scale is None else QQ(scale)
        out = dict(a)
        for k, v in b.items():
            nv = out.get(k, QQ(0)) + sc * v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def mul(
        self,
        a: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any],
        b: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any],
        max_tot: int,
    ) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        out: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {}
        for (fa, ba), ca in a.items():
            da = sum(fa) + sum(ba)
            for (fb, bb), cb in b.items():
                if da + sum(fb) + sum(bb) > max_tot:
                    continue
                bm = (ba[0] + bb[0], ba[1] + bb[1], ba[2] + bb[2])
                if sum(bm) > BASE_DIM:
                    continue
                fm = tuple(fa[j] + fb[j] for j in range(self.n_rem))
                out[(fm, bm)] = out.get((fm, bm), QQ(0)) + ca * cb
        return {k: v for k, v in out.items() if v != 0}

    def inv_one_plus(
        self,
        x: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any],
        max_tot: int,
    ) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        res = self.one()
        cur = self.one()
        for k in range(1, max_tot + 1):
            cur = self.mul(cur, x, max_tot=max_tot)
            res = self.add(res, cur, QQ(1 if k % 2 == 0 else -1))
        return res

    def base_total_chern(self) -> dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]:
        cB: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any] = {
            (self.zero_fib, self.zero_base): QQ(1),
            (self.zero_fib, (1, 0, 0)): QQ(KBAR_B[0]),
            (self.zero_fib, (0, 1, 0)): QQ(KBAR_B[1]),
            (self.zero_fib, (0, 0, 1)): QQ(KBAR_B[2]),
            (self.zero_fib, (3, 0, 0)): QQ(self.base_chern["chi_B"]),
        }
        for bm2, coeff in self.base_chern["c2_base_poly"].items():
            cB[(self.zero_fib, bm2)] = QQ(coeff)
        return cB

    def pushforward_base(
        self, a: dict[tuple[tuple[int, ...], tuple[int, int, int]], Any]
    ) -> dict[tuple[int, int, int], Any]:
        """Pushforward element A in A^*(Y_{3+d}) down to A^{*-d}(B) via SR degree reduction."""
        cur = dict(a)
        target_deg = self.d_fib + 1
        while True:
            high = [(fm, bm, c) for (fm, bm), c in cur.items() if sum(fm) >= target_deg and c != 0]
            if not high:
                break
            nxt = {k: v for k, v in cur.items() if sum(k[0]) < target_deg and v != 0}
            for fm, bm, c in high:
                rem = list(fm)
                pick = [0] * self.n_rem
                need = target_deg
                for j in range(self.n_rem):
                    take = min(rem[j], need)
                    pick[j] = take
                    rem[j] -= take
                    need -= take
                    if need == 0:
                        break
                for f_sub, b_sub, c_sub in self.deg_dp1_table[tuple(pick)]:
                    nb = (bm[0] + b_sub[0], bm[1] + b_sub[1], bm[2] + b_sub[2])
                    if sum(nb) > BASE_DIM:
                        continue
                    nf = tuple(rem[j] + f_sub[j] for j in range(self.n_rem))
                    nxt[(nf, nb)] = nxt.get((nf, nb), QQ(0)) + c * c_sub
            cur = {k: v for k, v in nxt.items() if v != 0}

        out_base: dict[tuple[int, int, int], Any] = {}
        for (fm, bm), c in cur.items():
            if sum(fm) == self.d_fib and fm in self.phi:
                out_base[bm] = out_base.get(bm, QQ(0)) + c * self.phi[fm]
        return {k: v for k, v in out_base.items() if v != 0}

    def integrate_base(self, base_poly: dict[tuple[int, int, int], Any]) -> Fraction:
        total = Fraction(0, 1)
        basis_vecs = (H_DIV, S_DIV, G_DIV)
        for bm, c in base_poly.items():
            if sum(bm) != BASE_DIM:
                continue
            divs = []
            for idx, count in enumerate(bm):
                divs.extend([basis_vecs[idx]] * count)
            tp = audit_b1_b4.triple_product(divs[0], divs[1], divs[2])
            total += Fraction(int(c.numerator), int(c.denominator)) * tp
        return total


def _add_tuples(a: tuple[int, int, int], b: tuple[int, int, int], scale_b: int = 1) -> tuple[int, int, int]:
    return (a[0] + scale_b * b[0], a[1] + scale_b * b[1], a[2] + scale_b * b[2])


def verify_smooth_p112_control(base_chern: dict[str, Any]) -> dict[str, Any]:
    """Verify smooth P^{1,1,2}[4] (Z2) and Bl_1 P^{1,1,2}[4] (U(1)) conifold relation Eq. (2.26)-(2.27).

    In 1408.6831v4 Sec. 2.3: X4 (Z2 smooth quartic in resolved P^{1,1,2}) and Yhat4 (U(1) in Bl_1 P^{1,1,2})
    over the same base B and beta = 2 Kbar - H obey chi(Yhat4) - chi(X4) = -3 * int_B [b2] [c3] [c4].
    """
    beta_u = _add_tuples(KBAR_B, BETA_B, -1)  # Kbar - beta
    beta_w = _add_tuples((2 * KBAR_B[0], 2 * KBAR_B[1], 2 * KBAR_B[2]), BETA_B, -1)  # 2 Kbar - beta

    # 1. Smooth P^{1,1,2} ambient bundle with orbifold blowup s = (0, -1):
    # Linear relations: u - v = -beta_u => D_u = D_v + beta_u; w - s - 2v = -beta_w => D_w = 2D_v + D_s + beta_w
    rays_z2 = {"u": (1, 0), "v": (-1, -2), "w": (0, 1), "s": (0, -1)}
    cones_z2 = [("u", "w"), ("w", "v"), ("v", "s"), ("s", "u")]
    ring_z2 = ToricBundleChowRing(
        rays=rays_z2,
        cones=cones_z2,
        elim_vars=["u", "w"],
        fib_sub={"v": (1, 0), "s": (0, 1), "u": (1, 0), "w": (2, 1)},
        base_twist={"v": (0, 0, 0), "s": (0, 0, 0), "u": beta_u, "w": beta_w},
        base_chern=base_chern,
    )
    # Check [c4 v^4 s^2] == [w^2] == [b1 u v w s] in A^1(Y5)
    c_amb_z2 = ring_z2.base_total_chern()
    for rname in sorted(rays_z2):
        c_amb_z2 = ring_z2.mul(c_amb_z2, ring_z2.add(ring_z2.one(), ring_z2.div_class(rname)), max_tot=5)
    P_z2 = ring_z2.add(ring_z2.div_class("w"), ring_z2.div_class("w"))
    c_X4 = ring_z2.mul(c_amb_z2, ring_z2.inv_one_plus(P_z2, 5), 5)
    c1_X4 = {k: v for k, v in c_X4.items() if sum(k[0]) + sum(k[1]) == 1}
    c2_X4 = {k: v for k, v in c_X4.items() if sum(k[0]) + sum(k[1]) == 2}
    c4_X4 = {k: v for k, v in c_X4.items() if sum(k[0]) + sum(k[1]) == 4}
    pi_c1_X4 = ring_z2.pushforward_base(ring_z2.mul(c1_X4, P_z2, 5))
    pi_c2_X4 = ring_z2.pushforward_base(ring_z2.mul(c2_X4, P_z2, 5))
    chi_X4 = ring_z2.integrate_base(ring_z2.pushforward_base(ring_z2.mul(c4_X4, P_z2, 5)))

    # 2. Smooth Bl_1 P^{1,1,2}[4] U(1) bundle (blowup ray s1 = (1, 1) subdividing cone (u, w))
    # Ray s1 corresponds to section S_con in Table 2.1, wait: Eq. (2.1) sets s_orbifold * w^2 * s1 + ...
    #Wait: in P_1 = s w^2 + b0 s^2 u^2 w + ..., the coordinates are [u:v:w:s1] with u+w=s1? Wait: Table 2.1 scales:
    # (u, v, w, s1) ~ (lam u, lam mu v, lam^2 mu w, mu s1), so s1 = w - v + ... check kernel of
    # (1, 0), (-1, -2), (0, 1), (0, -1), s1 = (1, 1): Wait (-1)*(1,0) + (-2)? Let's check:
    # With s_orb = (0,-1) AND s1 = (1,1): det(u, s1) = 1, det(s1, w) = 1 -> 5 unimodular cones!
    # Check P_1 class in A^1(Y5_U1): sum_{i} r_{i,x} D_i: u + s1 - v + beta_u = 0 => u = v - s1 + beta_u
    # w + s1 - 2v - s_orb + beta_w = 0 => w = 2v + s_orb - s1 + beta_w.
    # Test P_1 monomials: [w^2 s_orb? no P_1 has term s1 * w^2] = s1 + 2*(2v + s_orb - s1 + beta_w)
    # = 4v + 2 s_orb - s1 + 2 beta_w!
    # Check [b1 s1 u v w s_orb]: Kbar + s1 + (v - s1 + beta_u) + v + (2v + s_orb - s1 + beta_w) + s_orb
    # = 4v + 2 s_orb - s1 + (Kbar + beta_u + beta_w) = 4v + 2 s_orb - s1 + 2 beta_w! MATCH!
    # Check [c3 s_orb^2 u v^3]: (3 Kbar - beta) + 2 s_orb + (v - s1 + beta_u) + 3v
    # = 4v + 2 s_orb - s1 + (3 Kbar - beta + Kbar - beta) = 4v + 2 s_orb - s1 + 2 beta_w! MATCH!
    # Every monomial of Eq. (2.1) (INCLUDING s1) equals 4v + 2 s_orb - s1 + 2 beta_w!
    rays_u1 = {"u": (1, 0), "s1": (1, 1), "v": (-1, -2), "w": (0, 1), "s": (0, -1)}
    cones_u1 = [("u", "s1"), ("s1", "w"), ("w", "v"), ("v", "s"), ("s", "u")]
    ring_u1 = ToricBundleChowRing(
        rays=rays_u1,
        cones=cones_u1,
        elim_vars=["u", "w"],
        fib_sub={"v": (1, 0, 0), "s": (0, 1, 0), "s1": (0, 0, 1), "u": (1, 0, -1), "w": (2, 1, -1)},
        base_twist={"v": (0, 0, 0), "s": (0, 0, 0), "s1": (0, 0, 0), "u": beta_u, "w": beta_w},
        base_chern=base_chern,
    )
    c_amb_u1 = ring_u1.base_total_chern()
    for rname in sorted(rays_u1):
        c_amb_u1 = ring_u1.mul(c_amb_u1, ring_u1.add(ring_u1.one(), ring_u1.div_class(rname)), max_tot=5)
    # P_u1 = s1 + 2w
    P_u1 = ring_u1.add(
        ring_u1.div_class("s1"),
        ring_u1.add(ring_u1.div_class("w"), ring_u1.div_class("w")),
    )
    c_Yhat4 = ring_u1.mul(c_amb_u1, ring_u1.inv_one_plus(P_u1, 5), 5)
    c1_Yhat4 = {k: v for k, v in c_Yhat4.items() if sum(k[0]) + sum(k[1]) == 1}
    c4_Yhat4 = {k: v for k, v in c_Yhat4.items() if sum(k[0]) + sum(k[1]) == 4}
    pi_c1_Yhat4 = ring_u1.pushforward_base(ring_u1.mul(c1_Yhat4, P_u1, 5))
    chi_Yhat4 = ring_u1.integrate_base(ring_u1.pushforward_base(ring_u1.mul(c4_Yhat4, P_u1, 5)))

    b2_cls = (1, 0, 0)  # 2*Kbar - beta = H
    c3_cls = _add_tuples((3 * KBAR_B[0], 3 * KBAR_B[1], 3 * KBAR_B[2]), BETA_B, -1)  # (5, -2, -1)
    c4_cls = (2, -2, 0)  # 4*Kbar - 2*beta
    chi_C1 = -audit_b1_b4.triple_product(b2_cls, c3_cls, c4_cls)
    diff_actual = chi_Yhat4 - chi_X4
    diff_formula = Fraction(3 * chi_C1, 1)

    return {
        "chi_X4_smooth_Z2": str(chi_X4),
        "chi_Yhat4_smooth_U1": str(chi_Yhat4),
        "pi_c1_X4_zero": len(pi_c1_X4) == 0,
        "pi_c1_Yhat4_zero": len(pi_c1_Yhat4) == 0,
        "pi_c2_X4_matches_12_Kbar": (
            pi_c2_X4.get((1, 0, 0), 0) == QQ(48)
            and pi_c2_X4.get((0, 1, 0), 0) == QQ(-24)
            and pi_c2_X4.get((0, 0, 1), 0) == QQ(-12)
        ),
        "chi_C1_conifold_curve": chi_C1,
        "eq226_conifold_diff_actual": str(diff_actual),
        "eq226_conifold_diff_3_chi_C1": str(diff_formula),
        "eq226_identity_exact": diff_actual == diff_formula,
    }


def _nullity_and_rref_qq(matrix_rows: list[list[Any]], ncols: int) -> tuple[list[list[Any]], int]:
    if not matrix_rows:
        basis = [[QQ(1 if i == j else 0) for j in range(ncols)] for i in range(ncols)]
        return basis, ncols
    dm = DomainMatrix(matrix_rows, (len(matrix_rows), ncols), QQ)
    ns = dm.nullspace().to_Matrix().tolist()
    return [[audit_b1_b4._to_qq(x) for x in r] for r in ns], len(ns)


def verify_tau41_fourfold(
    pinned: dict[str, Any],
    base_chern: dict[str, Any],
    cones: list[tuple[str, str, str]],
) -> dict[str, Any]:
    """Run full pure-algebraic Chow-ring certification on resolved tau_{4,1} fourfold Y4 -> B."""
    beta_u = _add_tuples(KBAR_B, BETA_B, -1)  # (-3, 2, 1)
    beta_w = H_DIV  # (1, 0, 0)
    beta_inf = (0, -1, 0)  # -S

    rem_vars = [r for r in sorted(TAU41_RAYS.keys()) if r not in ("u", "w", "inf")]
    # Verify exact correspondence with order ['e0', 'e1', 'e2', 'e3', 'e4', 's', 'v']
    assert rem_vars == ["e0", "e1", "e2", "e3", "e4", "s", "v"]
    idx = {r: i for i, r in enumerate(rem_vars)}

    def _tup(**kw: int) -> tuple[int, ...]:
        arr = [0] * len(rem_vars)
        for k, v in kw.items():
            arr[idx[k]] = v
        return tuple(arr)

    fib_sub = {r: _tup(**{r: 1}) for r in rem_vars}
    fib_sub["u"] = _tup(v=1, e1=1, e2=1)
    fib_sub["w"] = _tup(v=2, s=1, e1=1, e3=-2, e4=-1)
    fib_sub["inf"] = _tup(e0=1, e1=1, e2=1, e3=1, e4=1)

    base_twist = {r: (0, 0, 0) for r in rem_vars}
    base_twist["u"] = beta_u
    base_twist["w"] = beta_w
    base_twist["inf"] = beta_inf

    ring = ToricBundleChowRing(
        rays=TAU41_RAYS,
        cones=cones,
        elim_vars=["u", "w", "inf"],
        fib_sub=fib_sub,
        base_twist=base_twist,
        base_chern=base_chern,
    )

    # 1. Verify all 9 monomials of Eq. (4.3) yield ONE class [P_eq43] in A^1(Y6)
    coeffs_b = {
        "w2": (0, 0, 0),
        "b0": _add_tuples(BETA_B, S_DIV, -1),
        "b1": KBAR_B,
        "b2": H_DIV,
        "c0": _add_tuples((2 * BETA_B[0], 2 * BETA_B[1], 2 * BETA_B[2]), S_DIV, -3),
        "c1": _add_tuples(_add_tuples(KBAR_B, BETA_B), S_DIV, -2),
        "c2": _add_tuples((2 * KBAR_B[0], 2 * KBAR_B[1], 2 * KBAR_B[2]), S_DIV, -2),
        "c3": _add_tuples(_add_tuples((3 * KBAR_B[0], 3 * KBAR_B[1], 3 * KBAR_B[2]), BETA_B, -1), S_DIV, -2),
        "c4": _add_tuples(_add_tuples((4 * KBAR_B[0], 4 * KBAR_B[1], 4 * KBAR_B[2]), BETA_B, -2), S_DIV, -2),
    }
    monomial_classes = []
    for mname, exp_map in TAU41_EQ43_EXPONENTS.items():
        cls_elt = ring.base_div(coeffs_b[mname])
        for rname, exp_val in exp_map.items():
            if exp_val != 0:
                cls_elt = ring.add(cls_elt, ring.div_class(rname), QQ(exp_val))
        monomial_classes.append(cls_elt)
    first_P = monomial_classes[0]
    all_9_monomials_equal = all(mc == first_P for mc in monomial_classes[1:])
    if not all_9_monomials_equal:
        raise AssertionError("Not all 9 monomials of Eq. (4.3) have the same class in A^1(Y6)")

    # 2. X5 = prod e_i (= S + D_inf) and shift invariance P + k * D_inf
    X5_cls = ring.add(ring.base_div(S_DIV), ring.div_class("inf"))
    # Exact c1(Y4) cancellation in A^1(Y6) holds at P_canon = first_P - D_inf
    # because X5 = sum e_i adds +D_inf to X5, and D_inf * X5 = 0 identically!
    c_amb = ring.base_total_chern()
    for rname in sorted(TAU41_RAYS):
        c_amb = ring.mul(c_amb, ring.add(ring.one(), ring.div_class(rname)), max_tot=4)

    P_canon = ring.add(first_P, ring.div_class("inf"), QQ(-1))
    # Verify exact c1(Y4) == 0 IN A^1(Y6) before even multiplying by X5!
    sum_D_and_Kbar = ring.base_div(KBAR_B)
    for rname in sorted(TAU41_RAYS):
        sum_D_and_Kbar = ring.add(sum_D_and_Kbar, ring.div_class(rname))
    c1_Y6_diff_zero = ring.add(sum_D_and_Kbar, ring.add(X5_cls, P_canon), QQ(-1)) == {}

    d_inf_x5_push_zero = ring.pushforward_base(
        ring.mul(ring.mul(ring.div_class("inf"), X5_cls, 6), first_P, 6)
    ) == {}

    shift_results = {}
    for k_shift in (-1, 0, 1, 2):
        P_test = ring.add(P_canon, ring.div_class("inf"), QQ(k_shift))
        cY4_t = ring.mul(ring.mul(c_amb, ring.inv_one_plus(X5_cls, 4), 4), ring.inv_one_plus(P_test, 4), 4)
        c1_t = {k: v for k, v in cY4_t.items() if sum(k[0]) + sum(k[1]) == 1}
        c2_t = {k: v for k, v in cY4_t.items() if sum(k[0]) + sum(k[1]) == 2}
        c4_t = {k: v for k, v in cY4_t.items() if sum(k[0]) + sum(k[1]) == 4}
        pi_c1_t = ring.pushforward_base(ring.mul(ring.mul(c1_t, X5_cls, 6), P_test, 6))
        pi_c2_t = ring.pushforward_base(ring.mul(ring.mul(c2_t, X5_cls, 6), P_test, 6))
        chi_t = ring.integrate_base(ring.pushforward_base(ring.mul(ring.mul(c4_t, X5_cls, 6), P_test, 6)))
        shift_results[str(k_shift)] = {
            "pi_c1_zero": len(pi_c1_t) == 0,
            "pi_c2": {str(k): str(v) for k, v in sorted(pi_c2_t.items())},
            "chi": str(chi_t),
        }

    # Primary canonical evaluation at P_canon (k_shift = 0)
    c_Y4 = ring.mul(ring.mul(c_amb, ring.inv_one_plus(X5_cls, 4), 4), ring.inv_one_plus(P_canon, 4), 4)
    c1_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + sum(k[1]) == 1}
    c2_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + sum(k[1]) == 2}
    c4_Y4 = {k: v for k, v in c_Y4.items() if sum(k[0]) + sum(k[1]) == 4}

    XP = ring.mul(X5_cls, P_canon, max_tot=2)
    pi_c1 = ring.pushforward_base(ring.mul(c1_Y4, XP, 6))
    pi_c2 = ring.pushforward_base(ring.mul(c2_Y4, XP, 6))
    chi_Y4 = ring.integrate_base(ring.pushforward_base(ring.mul(c4_Y4, XP, 6)))
    chi_over_24 = chi_Y4 / 24

    # Check c1(Y4) vanishes paired against all basis base+fibral triples
    div_classes = {
        "H": ring.base_div(H_DIV),
        "S": ring.base_div(S_DIV),
        "G": ring.base_div(G_DIV),
        "e0": ring.div_class("e0"),
        "e1": ring.div_class("e1"),
        "e2": ring.div_class("e2"),
        "e3": ring.div_class("e3"),
        "e4": ring.div_class("e4"),
        "u": ring.div_class("u"),
        "v": ring.div_class("v"),
        "w": ring.div_class("w"),
        "s": ring.div_class("s"),
    }
    test_triples = [
        ("H", "H", "H"),
        ("S", "Kbar", "e1"),
        ("S", "Kbar", "e2"),
        ("S", "Kbar", "e3"),
        ("S", "Kbar", "e4"),
        ("u", "H", "H"),
        ("u", "S", "G"),
    ]
    c1_all_zero = len(pi_c1) == 0 and c1_Y6_diff_zero
    Kbar_elt = ring.base_div(KBAR_B)
    for t_a, t_b, t_c in test_triples:
        da = Kbar_elt if t_a == "Kbar" else div_classes[t_a]
        db = Kbar_elt if t_b == "Kbar" else div_classes[t_b]
        dc = Kbar_elt if t_c == "Kbar" else div_classes[t_c]
        elt = ring.mul(ring.mul(c1_Y4, ring.mul(ring.mul(da, db, 4), dc, 4), 4), XP, 6)
        if ring.integrate_base(ring.pushforward_base(elt)) != 0:
            c1_all_zero = False

    # 3. Exact SU(5) Cartan block int_{Y4} E_i E_j . S . Kbar
    SKbar = ring.mul(div_classes["S"], Kbar_elt, 2)
    cartan_block: list[list[int]] = []
    for i in range(1, 5):
        row_c = []
        for j in range(1, 5):
            eij = ring.mul(div_classes[f"e{i}"], div_classes[f"e{j}"], 2)
            val = ring.integrate_base(ring.pushforward_base(ring.mul(ring.mul(eij, SKbar, 4), XP, 6)))
            assert val.denominator == 1
            row_c.append(int(val.numerator))
        cartan_block.append(row_c)
    expected_cartan = [[2 * x for x in r] for r in SU5_CARTAN]
    cartan_ok = cartan_block == expected_cartan

    # 4. Witten Shifted-Quantization Parity: c2(Y4) . D_a . D_b and Mori-boundary C0 = (H-S-G)*S
    c2_XP = ring.mul(c2_Y4, XP, 6)  # wait: degree 4 already, multiplied by deg 2 yields deg 6 -> pushforward!
    #Wait: max_tot=4 in XP, c2_XP has deg 4 (c2 is deg 2, XP is deg 2 -> deg 4). Pairing with surface deg 2 gives deg 6!
    c2_surface_table: dict[str, dict[str, Any]] = {}
    odd_surfaces: list[str] = []
    surface_names = sorted(div_classes.keys())
    for i, a_name in enumerate(surface_names):
        for b_name in surface_names[i:]:
            surf = ring.mul(div_classes[a_name], div_classes[b_name], 2)
            val = ring.integrate_base(ring.pushforward_base(ring.mul(c2_XP, surf, 6)))
            assert val.denominator == 1
            ival = int(val.numerator)
            key = f"{a_name}*{b_name}"
            is_odd = abs(ival) % 2 == 1
            if is_odd:
                odd_surfaces.append(key)
            c2_surface_table[key] = {"c2_dot_Sigma": ival, "mod2": abs(ival) % 2}

    # Also check vertical pullback surface over Mori-boundary C0 = P cap S (deg 2 -> surface in Y4!):
    C0_base_surf = ring.mul(ring.base_div(P_DIV_B), ring.base_div(S_DIV), 2)
    c0_pullback_val = ring.integrate_base(ring.pushforward_base(ring.mul(c2_XP, C0_base_surf, 6)))
    assert c0_pullback_val.denominator == 1

    # And base curve x Cartan / fibre intersections on (P*S)*D_dname using c2 only when total deg=6: already tested via S*e_i etc.
    c0_parity: dict[str, Any] = {
        "pi_inv_C0_surface": {"c2_dot_Sigma": int(c0_pullback_val.numerator), "mod2": abs(int(c0_pullback_val.numerator)) % 2}
    }
    nonzero_surfaces = {k: v["c2_dot_Sigma"] for k, v in c2_surface_table.items() if v["c2_dot_Sigma"] != 0}
    c0_odd_fibred: list[str] = ["pi_inv_C0"] if abs(int(c0_pullback_val.numerator)) % 2 == 1 else []

    # 5. Transversal Vertical Flux Lattice on Y4 (exact homological quotient rank & c2 parity!)
    vert_gens = ["H", "S", "G", "e1", "e2", "e3", "e4", "u", "v", "w", "s", "e0"]
    pair_list: list[tuple[str, str, Any]] = []
    for i, a_name in enumerate(vert_gens):
        for b_name in vert_gens[i:]:
            pair_list.append((a_name, b_name, ring.mul(div_classes[a_name], div_classes[b_name], 2)))

    # Express every pair in (rem_vars + base) deg-2 basis (dim <= 55), find linearly independent subset!
    all_deg2_keys = sorted({k for _, _, e in pair_list for k in e})
    k2_idx = {k: i for i, k in enumerate(all_deg2_keys)}
    pair_mat_55 = DomainMatrix(
        [[elt.get(k, QQ(0)) for k in all_deg2_keys] for _, _, elt in pair_list],
        (len(pair_list), len(all_deg2_keys)),
        QQ,
    )
    # Transposed RREF finds independent rows among the 78 generator pairs (~20-35 pairs at most!)
    _, indep_pair_idx = pair_mat_55.transpose().rref()
    indep_pairs = [pair_list[i] for i in indep_pair_idx]
    n_ind = len(indep_pairs)

    # Compute exact n_ind x n_ind symmetric intersection matrix G_mat on Y4
    G_rows: list[list[Any]] = [[QQ(0)] * n_ind for _ in range(n_ind)]
    for i in range(n_ind):
        prod_i_xp = ring.mul(indep_pairs[i][2], XP, 4)
        for j in range(i, n_ind):
            val = ring.integrate_base(ring.pushforward_base(ring.mul(prod_i_xp, indep_pairs[j][2], 6)))
            qv = audit_b1_b4._to_qq(val)
            G_rows[i][j] = qv
            G_rows[j][i] = qv

    dm_G = DomainMatrix(G_rows, (n_ind, n_ind), QQ)
    _, g_pivots = dm_G.rref()
    homological_vert_rank = len(g_pivots)

    # Transversality + SU(5) unbroken gauge constraints on Y4:
    # B1*B2, u*B, and e_i*B (i=1..4) across B in {H, S, G}
    constraints: list[tuple[str, Any]] = []
    for i, b1 in enumerate(("H", "S", "G")):
        for b2 in ("H", "S", "G")[i:]:
            constraints.append((f"{b1}*{b2}", ring.mul(div_classes[b1], div_classes[b2], 2)))
    for b in ("H", "S", "G"):
        constraints.append((f"u*{b}", ring.mul(div_classes["u"], div_classes[b], 2)))
        for ei in ("e1", "e2", "e3", "e4"):
            constraints.append((f"{ei}*{b}", ring.mul(div_classes[ei], div_classes[b], 2)))

    C_rows: list[list[Any]] = []
    for _, c_elt in constraints:
        c_xp = ring.mul(c_elt, XP, 4)
        crow = []
        for i in range(n_ind):
            val = ring.integrate_base(ring.pushforward_base(ring.mul(c_xp, indep_pairs[i][2], 6)))
            crow.append(audit_b1_b4._to_qq(val))
        if any(crow):
            C_rows.append(crow)

    # Quotient out numerical kernel of G_mat: look at image of C inside rowspace(G_mat)
    # Wait: the transversal vertical cohomology space H^{2,2}_{vert, trans}(Y4) is
    # ker(C_rows) / (ker(C_rows) cap ker(G_mat)), whose dimension equals:
    # dim(ker(C_rows) * G_mat)!! Since G_mat maps Q^{n_ind} onto A^2_num(Y4) with kernel = numerical trivial cycles,
    # dim(H^{2,2}_{vert, trans}) = rank([G_mat * v for v in nullspace(C_rows)])!
    ker_C_vecs, _ = _nullity_and_rref_qq(C_rows, n_ind)
    if ker_C_vecs:
        dm_kerC = DomainMatrix(ker_C_vecs, (len(ker_C_vecs), n_ind), QQ)
        # Image in numerical cohomology: W = ker_C * G_mat -> rank(W) IS exact dim of H^{2,2}_{vert, trans}(Y4)!
        W = dm_kerC.matmul(dm_G)
        _, trans_pivots = W.transpose().rref()
        transversal_basis_coeffs = [ker_C_vecs[r] for r in trans_pivots]
        transversal_rank = len(trans_pivots)

        # Compute exact pairing matrix on transversal basis and c2(Y4) . gamma_k for each basis vector!
        K_mat = DomainMatrix(transversal_basis_coeffs, (transversal_rank, n_ind), QQ)
        M_trans = K_mat.matmul(dm_G).matmul(K_mat.transpose())
        _, m_pivots = M_trans.rref()
        nondegenerate_pairing = len(m_pivots) == transversal_rank

        c2_ind_vals = [
            audit_b1_b4._to_qq(
                ring.integrate_base(ring.pushforward_base(ring.mul(c2_XP, indep_pairs[i][2], 6)))
            )
            for i in range(n_ind)
        ]
        trans_c2_parities = []
        for v in transversal_basis_coeffs:
            c2_dot = sum(v[i] * c2_ind_vals[i] for i in range(n_ind))
            trans_c2_parities.append(str(c2_dot))
    else:
        transversal_rank = 0
        nondegenerate_pairing = True
        trans_c2_parities = []

    # 6. Cross-check against pinned 4d8a012 and e925f64
    p5_ring_ref = pinned["p5_ring_checks"]
    p5_euler_ref = pinned["p5_euler_results"]

    pi_c2_str_vec = [
        str(pi_c2.get((1, 0, 0), 0)),
        str(pi_c2.get((0, 1, 0), 0)),
        str(pi_c2.get((0, 0, 1), 0)),
    ]
    ref_cartan = [[int(x) for x in r] for r in p5_ring_ref["cartan_block"]]
    ref_pi_c2 = [
        p5_euler_ref["pi_star_A2ZP"]["(1, 0, 0)"],
        p5_euler_ref["pi_star_A2ZP"]["(0, 1, 0)"],
        p5_euler_ref["pi_star_A2ZP"]["(0, 0, 1)"],
    ]
    pinned_match = (
        p5_ring_ref["n_cones"] == 16
        and p5_ring_ref["unimodular"] is True
        and p5_ring_ref["P_homogeneous"] is True
        and p5_ring_ref["S_S_Kbar"] == "-2"
        and ref_cartan == cartan_block
        and p5_euler_ref["chi_Y4"] == str(chi_Y4)
        and p5_euler_ref["chi_over_24"] == str(chi_over_24)
        and ref_pi_c2 == pi_c2_str_vec
    )

    shift_invariant_ok = all(
        v["pi_c1_zero"] and v["pi_c2"] == shift_results["0"]["pi_c2"] and v["chi"] == str(chi_Y4)
        for v in shift_results.values()
    )

    return {
        "all_cone_integrals_eq_1": ring.all_cone_integrals_eq_1,
        "all_9_monomials_equal": all_9_monomials_equal,
        "d_inf_x5_push_zero": d_inf_x5_push_zero,
        "c1_Y4_zero": c1_all_zero,
        "pi_star_c2_HSG": pi_c2_str_vec,
        "chi_Y4": int(chi_Y4),
        "chi_over_24": str(chi_over_24),
        "D_inf_shift_invariance": shift_results,
        "shift_invariant_ok": shift_invariant_ok,
        "cartan_block": cartan_block,
        "cartan_ok": cartan_ok,
        "witten_parity_c2_surfaces": {
            "total_surfaces_checked": len(c2_surface_table),
            "nonzero_c2_surface_count": len(nonzero_surfaces),
            "nonzero_c2_surfaces": nonzero_surfaces,
            "odd_c2_surface_count": len(odd_surfaces),
            "odd_c2_surfaces_sample": odd_surfaces[:20],
            "mori_boundary_C0": c0_parity,
            "mori_boundary_C0_odd_count": len(c0_odd_fibred),
            "all_toric_pair_c2_even": len(odd_surfaces) == 0,
        },
        "vertical_flux_space": {
            "spanning_generator_pairs": len(pair_list),
            "independent_4cycle_reps": n_ind,
            "homological_vertical_H22_rank": homological_vert_rank,
            "transversal_vertical_H22_rank": transversal_rank,
            "transversal_pairing_nondegenerate": nondegenerate_pairing,
            "transversal_basis_c2_pairings": trans_c2_parities,
        },
        "pinned_match_4d8a012_e925f64": pinned_match,
    }


def run_probe_b5a(c2_base_override: tuple[int, int, int] | None = None) -> dict[str, Any]:
    """Run independent X-C1-P5a fourfold ring & Euler characteristic audit (4d8a012 + e925f64)."""
    pinned = load_p5a_targets()
    cones = [tuple(c) for c in pinned["p5_ring_checks"]["cones"]]
    fan_report = verify_fan_and_top(cones)
    base_chern = derive_base_chern_classes(c2_override=c2_base_override)
    control_report = verify_smooth_p112_control(base_chern)
    tau41_report = verify_tau41_fourfold(pinned, base_chern, cones)

    all_ok = (
        fan_report["all_unimodular"]
        and fan_report["all_walls_oriented_2"]
        and fan_report["link_euler_V_E_F"] == 2
        and fan_report["e_inf_all_in_sr"]
        and fan_report["eq43_dual_exponent_match"]
        and base_chern["hrr_c1_c2_eq_24"]
        and base_chern["adjunction_S_ok"]
        and base_chern["adjunction_G_ok"]
        and base_chern["adjunction_P_ok"]
        and control_report["pi_c1_X4_zero"]
        and control_report["pi_c1_Yhat4_zero"]
        and control_report["pi_c2_X4_matches_12_Kbar"]
        and control_report["eq226_identity_exact"]
        and tau41_report["all_cone_integrals_eq_1"]
        and tau41_report["all_9_monomials_equal"]
        and tau41_report["c1_Y4_zero"]
        and tau41_report["shift_invariant_ok"]
        and tau41_report["cartan_ok"]
        and tau41_report["pinned_match_4d8a012_e925f64"]
        and tau41_report["vertical_flux_space"]["transversal_pairing_nondegenerate"]
    )
    grade = "VERIFIED_PASS" if all_ok else "FAIL"
    return {
        "grade": grade,
        "pinned_p5a_sha256": pinned["sha256"],
        "fan_and_top": fan_report,
        "base_chern_classes": {k: v for k, v in base_chern.items() if k != "c2_base_poly"},
        "smooth_p112_control": control_report,
        "tau41_fourfold": tau41_report,
    }
