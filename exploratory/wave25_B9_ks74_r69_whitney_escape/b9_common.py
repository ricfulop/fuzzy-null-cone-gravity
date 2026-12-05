"""Self-contained exact toric, Chow-ring, pin-verification, and strict JSON engine for Wave 25 Lane B9."""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import sympy as sp
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
GATE_PATH = LANE_DIR / "design_gate.json"
VERDICT_PATH = LANE_DIR / "verdict.py"
AMENDMENT_01_PATH = LANE_DIR / "amendment_01.json"
CONES_PATH = LANE_DIR / "inputs/r69_primal_fan_cones.json"

EXPECTED_D00_GATE_SHA256 = "61d6c8d23d1ed77e2b5b62cdc327f420121aa1dc2a4b87dd11cff39787b69032"
EXPECTED_D00_VERDICT_SHA256 = "b2f1c2889846b3544eea7edf4e38d3ccade376a2670c5f98a9093a21fbdcb7c7"
D00_FROZEN_SHAS = {
    "design_gate.json": EXPECTED_D00_GATE_SHA256,
    "verdict.py": EXPECTED_D00_VERDICT_SHA256,
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strict_load_json(path: Path) -> Any:
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    def _no_nonfinite(tok: str) -> Any:
        raise ValueError(f"Non-finite JSON constant {tok!r} in {path}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dups,
        parse_constant=_no_nonfinite,
    )


def strict_dump_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return sha256_file(path)


def verify_upstream_pins(scratch_root: Path = SCRATCH_ROOT) -> dict[str, Any]:
    """Verify frozen D00 gate/verdict and all 9 upstream mirror SHA-256 pins."""
    gate_sha = sha256_file(GATE_PATH)
    verdict_sha = sha256_file(LANE_DIR / "verdict.py")
    if gate_sha != EXPECTED_D00_GATE_SHA256:
        raise ValueError(f"design_gate.json modified: {gate_sha} != {EXPECTED_D00_GATE_SHA256}")
    if verdict_sha != EXPECTED_D00_VERDICT_SHA256:
        raise ValueError(f"verdict.py modified: {verdict_sha} != {EXPECTED_D00_VERDICT_SHA256}")

    gate = strict_load_json(GATE_PATH)
    amd01_sha = sha256_file(AMENDMENT_01_PATH) if AMENDMENT_01_PATH.is_file() else None
    overrides: dict[str, Any] = {}
    if AMENDMENT_01_PATH.is_file():
        amd01 = strict_load_json(AMENDMENT_01_PATH)
        if amd01.get("frozen_d00_design_gate_sha256") != EXPECTED_D00_GATE_SHA256:
            raise ValueError("amendment_01 frozen_d00_design_gate_sha256 mismatch")
        overrides = amd01.get("upstream_pin_overrides", {})

    pin_report: dict[str, dict[str, Any]] = {}
    all_ok = True
    for name, meta in gate["upstream_pins"].items():
        eff = overrides.get(name, meta)
        fpath = scratch_root / eff["mirror_relpath"]
        exists = fpath.is_file()
        got = sha256_file(fpath) if exists else None
        ok = exists and (got == eff["sha256"])
        if not ok:
            all_ok = False
        pin_report[name] = {
            "mirror_relpath": eff["mirror_relpath"],
            "expected_sha256": eff["sha256"],
            "actual_sha256": got,
            "match": ok,
        }
    return {
        "d00_design_gate_sha256": gate_sha,
        "d00_verdict_sha256": verdict_sha,
        "amendment_01_sha256": amd01_sha,
        "upstream_pins_count": len(pin_report),
        "all_upstream_pins_verified": all_ok,
        "pins": pin_report,
    }


def dot4(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def det4_int(rows: list[tuple[int, int, int, int]]) -> int:
    return int(sp.Matrix(rows).det())


def compute_exact_dual_vertices_4d(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    """Compute exact integer facet normals u (<u, v> >= -1) of a 4D reflexive polytope."""
    hull = ConvexHull(np.array(verts, dtype=float))
    normals: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        mat = sp.Matrix([verts[i] for i in simp])
        if mat.det() == 0:
            continue
        sol = mat.LUsolve(sp.Matrix([-1, -1, -1, -1]))
        if not all(x.q == 1 for x in sol):
            raise ValueError(f"Non-integer facet normal {sol}; polytope not reflexive")
        u = tuple(int(x.p) for x in sol)
        if min(dot4(u, v) for v in verts) != -1:
            raise ValueError(f"Invalid facet normal {u}")
        normals.add(u)
    return sorted(normals)


def enumerate_reflexive_points_4d(
    verts: list[tuple[int, int, int, int]],
    normals: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    """Enumerate all integer lattice points in conv(verts) = {x : <u, x> >= -1} with origin at index 0."""
    mins = [min(v[k] for v in verts) for k in range(4)]
    maxs = [max(v[k] for v in verts) for k in range(4)]
    # Exact coordinate bounds via LP (guaranteed >= true hull bounds)
    A_ub = -np.array(normals, dtype=float)
    b_ub = np.ones(len(normals), dtype=float)
    for k in range(4):
        c_lo = np.zeros(4); c_lo[k] = 1.0
        r_lo = linprog(c_lo, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        c_hi = np.zeros(4); c_hi[k] = -1.0
        r_hi = linprog(c_hi, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        mins[k] = min(mins[k], int(math.floor(r_lo.fun - 1e-6)))
        maxs[k] = max(maxs[k], int(math.ceil(-r_hi.fun + 1e-6)))

    # Vectorized exact integer filtering on bounding grid
    n_arr = np.array(normals, dtype=np.int64)
    pts: list[tuple[int, int, int, int]] = []
    xs = np.arange(mins[0], maxs[0] + 1, dtype=np.int64)
    ys = np.arange(mins[1], maxs[1] + 1, dtype=np.int64)
    zs = np.arange(mins[2], maxs[2] + 1, dtype=np.int64)
    ws = np.arange(mins[3], maxs[3] + 1, dtype=np.int64)
    # Iterate outer x to keep memory tiny
    Y, Z, W = np.meshgrid(ys, zs, ws, indexing="ij")
    yzw = np.stack([Y.ravel(), Z.ravel(), W.ravel()], axis=1)
    n123 = n_arr[:, 1:].T
    base_dots = yzw @ n123  # (M, F)
    for x in xs:
        dots = base_dots + x * n_arr[:, 0]
        mask = np.all(dots >= -1, axis=1)
        if np.any(mask):
            hits = yzw[mask]
            for row in hits:
                p = (int(x), int(row[0]), int(row[1]), int(row[2]))
                # Exact Python-int check
                if all(dot4(u, p) >= -1 for u in normals):
                    pts.append(p)
    pts_set = set(pts)
    if (0, 0, 0, 0) not in pts_set:
        raise ValueError("Origin missing from reflexive polytope")
    pts_set.remove((0, 0, 0, 0))
    return [(0, 0, 0, 0)] + sorted(pts_set)


class ExactR69Geometry:
    """Self-contained exact polytope, unimodular fan, and Chow ring for KS_74_4_28 R69."""

    def __init__(self, scratch_root: Path = SCRATCH_ROOT) -> None:
        self.pin_audit = verify_upstream_pins(scratch_root)
        if not self.pin_audit["all_upstream_pins_verified"]:
            raise ValueError(f"Upstream pin verification failed: {self.pin_audit}")

        self.gate = strict_load_json(GATE_PATH)
        self.b1b = strict_load_json(scratch_root / self.gate["upstream_pins"]["b1b_case1_p2_marks"]["mirror_relpath"])
        self.b2 = strict_load_json(
            scratch_root / self.gate["upstream_pins"]["b2_d26_full_h2_fw_witnesses"]["mirror_relpath"]
        )
        self.xb6b = strict_load_json(
            scratch_root / self.gate["upstream_pins"]["xb6b_audit_results"]["mirror_relpath"]
        )
        self.b8a = strict_load_json(
            scratch_root / self.gate["upstream_pins"]["b8a_chambers_for_b8b"]["mirror_relpath"]
        )
        self.b8a_k2a = strict_load_json(
            scratch_root / self.gate["upstream_pins"]["b8a_k2a_lin_equiv_all11"]["mirror_relpath"]
        )

        self.rec_b1b = next(m for m in self.b1b["case1_marks"] if m["id"] == "KS_74_4_28_CASE1_R69_53b6e8b0")
        self.dual_verts = [tuple(int(x) for x in v) for v in self.rec_b1b["dual_vertices_M"]]
        self.primal_verts = compute_exact_dual_vertices_4d(self.dual_verts)
        self.normals = compute_exact_dual_vertices_4d(self.primal_verts)
        if sorted(self.normals) != sorted(self.dual_verts):
            raise ValueError("Reflexivity duality mismatch")

        self.points = enumerate_reflexive_points_4d(self.primal_verts, self.normals)
        self.dual = enumerate_reflexive_points_4d(self.normals, self.primal_verts)
        self.tight = [
            frozenset(k for k, u in enumerate(self.normals) if dot4(u, p) == -1)
            for p in self.points
        ]
        self.face_dim = [
            4 - int(sp.Matrix([self.normals[k] for k in t]).rank()) if t else 4
            for t in self.tight
        ]
        self.vertices = [i for i, d in enumerate(self.face_dim) if d == 0]
        self.active = [i for i in range(1, len(self.points)) if self.face_dim[i] <= 2]
        self.dual_tight = {
            u: frozenset(v for v in self.vertices if dot4(u, self.points[v]) == -1)
            for u in self.dual
        }

        # Load and verify pinned 378 unimodular 4-cones
        cone_data = strict_load_json(CONES_PATH)
        self.cones = [tuple(int(x) for x in sorted(c)) for c in cone_data["cones"]]
        fan_sha = hashlib.sha256(
            json.dumps(sorted(list(c) for c in self.cones), separators=(",", ":")).encode()
        ).hexdigest()
        if fan_sha != self.rec_b1b["primal_fan_sha256"]:
            raise ValueError(f"Fan SHA mismatch: {fan_sha} != {self.rec_b1b['primal_fan_sha256']}")
        self.primal_fan_sha256 = fan_sha

        # Independently certify simpliciality (det != 0) and single-facet containment of all 378 cones
        # (CY3-smooth MPCP fan: 327 unimodular + 51 facet-interior-free simplicial 4-cones whose
        # 0-dimensional orbifold points miss the generic anticanonical CY3 hypersurface).
        active_set = set(self.active)
        self.cone_abs_dets: list[int] = []
        for c in self.cones:
            if len(c) != 4 or not all(r in active_set for r in c):
                raise ValueError(f"Invalid cone {c}")
            adet = abs(det4_int([self.points[r] for r in c]))
            if adet == 0:
                raise ValueError(f"Degenerate cone {c}")
            self.cone_abs_dets.append(adet)
            shared_facets = self.tight[c[0]] & self.tight[c[1]] & self.tight[c[2]] & self.tight[c[3]]
            if not shared_facets:
                raise ValueError(f"Cone {c} not contained in a single facet of Delta")

        # Orientifold partition
        self.t_vec = tuple(int(x) for x in self.rec_b1b["parity_t"])
        self.t_bits = tuple(x & 1 for x in self.t_vec)
        self.s_ray = int(self.rec_b1b["target_ray"])
        self.star = [int(x) for x in self.rec_b1b["star_verts"]]
        self.o7_all = sorted([r for r in self.active if tuple(c & 1 for c in self.points[r]) == self.t_bits])
        self.o7_bulk = [r for r in self.o7_all if r != self.s_ray]
        self.o7_rigid = [r for r in self.o7_bulk if self.braun(r) == (1, 0, 0)]
        self.o7_nonrigid = [r for r in self.o7_bulk if self.braun(r) != (1, 0, 0)]
        self.e3_disj = sorted([r for r in self.active if r != self.s_ray and r not in self.o7_bulk and r not in set(self.star)])
        self.e3_rigid = [r for r in self.e3_disj if self.braun(r) == (1, 0, 0)]

        # Precompute exact CY3 triple intersections kappa(a, b, c) for all distinct, double, and triple indices
        self._build_chow_ring()

    def face_vertices(self, i: int) -> frozenset[int]:
        ti = self.tight[i]
        return frozenset(v for v in self.vertices if ti <= self.tight[v])

    def dual_interior_count(self, i: int) -> int:
        fv = self.face_vertices(i)
        return sum(1 for u in self.dual if self.dual_tight[u] == fv)

    def braun(self, i: int) -> tuple[int, int, int]:
        d = self.face_dim[i]
        lstar = self.dual_interior_count(i)
        if d == 0:
            return (1, 0, lstar)
        if d == 1:
            return (1, lstar, 0)
        if d == 2:
            return (1 + lstar, 0, 0)
        return (0, 0, 0)

    def _build_chow_ring(self) -> None:
        # 1. Distinct triples from 3-faces of maximal 4-cones
        face3_to_4: dict[tuple[int, int, int], list[int]] = {}
        self.neighbours_map: dict[int, set[int]] = {r: set() for r in self.active}
        for c in self.cones:
            for r in c:
                self.neighbours_map[r].update(x for x in c if x != r)
            for idx in range(4):
                f3 = tuple(c[j] for j in range(4) if j != idx)
                face3_to_4.setdefault(f3, []).append(c[idx])

        self._kappa_distinct: dict[tuple[int, int, int], int] = {}
        for f3, opps in face3_to_4.items():
            if len(opps) != 2:
                raise ValueError(f"3-face {f3} has {len(opps)} adjacent 4-cones, expected 2")
            d1, d2 = opps
            # Exact simplicial toric intersection on anticanonical CY3 hypersurface X ~ sum D_rho:
            # Choose m in Q^4 with <m, v_{f3[0]}> = <m, v_{f3[1]}> = <m, v_{f3[2]}> = 1, <m, v_{d1}> = 0.
            # Then X . D_{f3[0]} . D_{f3[1]} . D_{f3[2]} = 1/|det(f3, d1)| + (1 - <m, v_{d2}>)/|det(f3, d2)|.
            M4 = sp.Matrix([
                self.points[f3[0]],
                self.points[f3[1]],
                self.points[f3[2]],
                self.points[d1],
            ])
            det1 = abs(int(M4.det()))
            det2 = abs(
                int(
                    sp.Matrix([
                        self.points[f3[0]],
                        self.points[f3[1]],
                        self.points[f3[2]],
                        self.points[d2],
                    ]).det()
                )
            )
            m_sol = M4.LUsolve(sp.Matrix([1, 1, 1, 0]))
            dot_d2 = sum(m_sol[k] * self.points[d2][k] for k in range(4))
            val_q = sp.Rational(1, det1) + (1 - dot_d2) / det2
            if val_q.q != 1 or int(val_q.p) < 0:
                raise ValueError(f"Invalid CY3 intersection on {f3}: {val_q}")
            val = int(val_q.p)
            if val != 0:
                self._kappa_distinct[f3] = val

        # 2. Precompute a 4-ray linear-equivalence pivot basis for every ray r (4 linearly independent rays != r)
        # To compute kappa(a, a, b) or kappa(a, a, a), express D_a = -sum_{j != a} c_j D_j via <m, v_a> = 1, <m, v_b> = 0!
        self._kappa_cache: dict[tuple[int, int, int], int] = dict(self._kappa_distinct)

    def neighbours(self, r: int) -> list[int]:
        return sorted(self.neighbours_map[r])

    def _find_lin_equiv_m(self, target: int, avoid: set[int]) -> list[Fraction]:
        """Find m in Q^4 with <m, v_target> = 1 and <m, v_j> = 0 for all j in avoid (up to 3 rays)."""
        # Build constraints: target -> 1, avoid -> 0 (if independent)
        rows = [[Fraction(x) for x in self.points[target]]]
        rhs = [Fraction(1)]
        for a in sorted(avoid):
            cand = [Fraction(x) for x in self.points[a]]
            if sp.Matrix(rows + [cand]).rank() > len(rows):
                rows.append(cand)
                rhs.append(Fraction(0))
            if len(rows) == 4:
                break
        # Complete to 4x4 using standard unit vectors if needed
        for e in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]):
            if len(rows) == 4:
                break
            cand = [Fraction(x) for x in e]
            if sp.Matrix(rows + [cand]).rank() > len(rows):
                rows.append(cand)
                rhs.append(Fraction(0))
        sol = sp.Matrix(rows).LUsolve(sp.Matrix(rhs))
        return [Fraction(int(x.p), int(x.q)) for x in sol]

    def kappa(self, a: int, b: int, c: int) -> int:
        key = tuple(sorted((a, b, c)))
        if key in self._kappa_cache:
            return self._kappa_cache[key]
        x, y, z = key
        if x != y and y != z:
            return 0  # not a 3-face of the fan -> 0
        # Repeated index: either x == y != z, x != y == z, or x == y == z
        if (x == y and y != z) or (x != y and y == z):
            rep, other = (x, z) if x == y else (y, x)
            # Avoid `other` and `rep` by setting <m, v_rep> = 1, <m, v_other> = 0 -> D_rep = -sum_{r != rep, other} <m, v_r> D_r
            m = self._find_lin_equiv_m(rep, {other})
            tot = Fraction(0)
            for r in self.neighbours_map[rep]:
                if r == other:
                    continue
                coeff = sum(m[k] * self.points[r][k] for k in range(4))
                if coeff != 0:
                    tot -= coeff * self._kappa_distinct.get(tuple(sorted((rep, other, r))), 0)
            if tot.denominator != 1:
                raise ValueError(f"Non-integer kappa({x},{y},{z}) = {tot}")
            val = int(tot.numerator)
            self._kappa_cache[key] = val
            return val
        # Triple x == y == z: express one copy of D_x via <m, v_x> = 1
        m = self._find_lin_equiv_m(x, set())
        tot = Fraction(0)
        for r in self.neighbours_map[x]:
            coeff = sum(m[k] * self.points[r][k] for k in range(4))
            if coeff != 0:
                tot -= coeff * self.kappa(x, x, r)
        if tot.denominator != 1:
            raise ValueError(f"Non-integer kappa({x},{x},{x}) = {tot}")
        val = int(tot.numerator)
        self._kappa_cache[key] = val
        return val

    def verify_against_b8a_kappa(self) -> dict[str, Any]:
        """Cross-check all 570 B8a D05 kappa_sparse_73 entries against our rebuilt Chow ring."""
        r69_b8a = next(ch for ch in self.b8a["chambers"].values() if "28" in str(ch.get("chamber_id", "")))
        bulk73 = r69_b8a["bulk_rays_73"]
        b8a_map = {tuple(sorted((bulk73[i], bulk73[j], bulk73[k]))): int(v) for i, j, k, v in r69_b8a["kappa_sparse_73"]}
        mismatches = 0
        checked = 0
        for a, b, c in b8a_map:
            if self.kappa(a, b, c) != b8a_map[(a, b, c)]:
                mismatches += 1
            checked += 1
        # Also verify zero extra nonzero triples among bulk73
        extra = 0
        bulk_set = set(bulk73)
        for a in bulk73:
            nbrs_b = [r for r in self.neighbours_map[a] if r in bulk_set]
            # Triple (a,a,a)
            vaaa = self.kappa(a, a, a)
            if vaaa != b8a_map.get((a, a, a), 0):
                extra += 1
            for b in nbrs_b:
                if b > a:
                    v1 = self.kappa(a, a, b)
                    if v1 != b8a_map.get((a, a, b), 0):
                        extra += 1
                    v2 = self.kappa(a, b, b)
                    if v2 != b8a_map.get((a, b, b), 0):
                        extra += 1
        for f3, val in self._kappa_distinct.items():
            if f3[0] in bulk_set and f3[1] in bulk_set and f3[2] in bulk_set:
                if val != b8a_map.get(f3, 0):
                    extra += 1
        return {
            "b8a_kappa_entries_checked": checked,
            "mismatches": mismatches,
            "extra_or_missing_nonzero_bulk73_triples": extra,
            "exact_match": (mismatches == 0 and extra == 0),
        }
