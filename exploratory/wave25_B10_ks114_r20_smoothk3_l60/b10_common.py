"""Self-contained exact toric, simplicial Chow-ring, pin-verification, and strict JSON engine for Wave 25 Lane B10."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
import sympy as sp

LANE_DIR = Path(__file__).resolve().parent
VENDORED_UPSTREAM_ROOT = LANE_DIR / "inputs/upstream"
SCRATCH_ROOT = VENDORED_UPSTREAM_ROOT
GATE_PATH = LANE_DIR / "design_gate.json"
VERDICT_PATH = LANE_DIR / "verdict.py"
TEST_GATE_PATH = LANE_DIR / "test_gate.py"
AMENDMENT_01_PATH = LANE_DIR / "amendment_01.json"
INPUT_DATA_PATH = LANE_DIR / "inputs/r20_primal_and_mirror_cones.json"

D00_FROZEN_SHAS: dict[str, str] = {
    "design_gate.json": "78fa2efac3bed2cd1b5f63e1bb009032f69c9370b7c0957e09e9b3ae2c4d370e",
    "verdict.py": "69f6d15d0ee0ac5c49605787938ba8f0a71ba6d2532b32d5109f17521d8fc45c",
    "test_gate.py": "1da4a38a36a5c201c189021cb743f5049753f4170a201e32b998ced37a541770",
}

EXPECTED_LEAN_VERSION = "4.36.0"


def resolve_lean_bin(expected_version: str = EXPECTED_LEAN_VERSION) -> tuple[str, str]:
    """Resolve Lean compiler binary (LEAN_BIN -> ~/.elan 4.36.0 -> ~/.elan/bin -> PATH) and enforce exact version."""
    env_override = os.environ.get("LEAN_BIN")
    candidates: list[str] = []
    if env_override is not None:
        if not env_override.strip():
            raise RuntimeError("LEAN_BIN is set to an empty string")
        candidates.append(env_override)
    else:
        tc_bin = Path.home() / f".elan/toolchains/leanprover--lean4---v{expected_version}/bin/lean"
        if tc_bin.is_file():
            candidates.append(str(tc_bin))
        elan_bin = Path.home() / ".elan/bin/lean"
        if elan_bin.is_file() and str(elan_bin) not in candidates:
            candidates.append(str(elan_bin))
        which_bin = shutil.which("lean")
        if which_bin and which_bin not in candidates:
            candidates.append(which_bin)

    if not candidates:
        raise RuntimeError(f"Lean {expected_version} binary not found via LEAN_BIN, ~/.elan, or PATH")

    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    errors: list[str] = []
    for cand in candidates:
        if not Path(cand).is_file():
            errors.append(f"{cand}: file not found")
            continue
        try:
            proc = subprocess.run([cand, "--version"], capture_output=True, text=True, timeout=15, check=False, env=env)
        except OSError as exc:
            errors.append(f"{cand}: {exc}")
            continue
        ver_str = (proc.stdout or "").strip()
        if proc.returncode != 0:
            errors.append(f"{cand}: rc={proc.returncode} stderr={proc.stderr.strip()!r}")
            continue
        m_ver = re.search(r"\(version\s+([^,\s)]+)", ver_str)
        if not m_ver or m_ver.group(1) != expected_version:
            errors.append(f"{cand}: version mismatch (expected {expected_version}, got {ver_str!r})")
            continue
        return cand, ver_str

    raise RuntimeError(f"No valid Lean {expected_version} compiler found: {'; '.join(errors)}")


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
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def verify_upstream_pins(scratch_root: Path | None = None) -> dict[str, Any]:
    """Verify frozen D00 SHAs and all 8 upstream SHA-256 + byte-length pins (hermetic inputs/upstream/ default)."""
    if scratch_root is not None:
        root = scratch_root
        pin_source = "explicit_root_arg"
    elif os.environ.get("WAVE25_SCRATCH_ROOT"):
        root = Path(os.environ["WAVE25_SCRATCH_ROOT"])
        pin_source = "env_WAVE25_SCRATCH_ROOT"
    else:
        root = VENDORED_UPSTREAM_ROOT
        pin_source = "vendored_inputs_upstream"

    gate_sha = sha256_file(GATE_PATH)
    verdict_sha = sha256_file(VERDICT_PATH)
    test_gate_sha = sha256_file(TEST_GATE_PATH)
    if gate_sha != D00_FROZEN_SHAS["design_gate.json"]:
        raise ValueError(f"design_gate.json modified! {gate_sha}")
    if verdict_sha != D00_FROZEN_SHAS["verdict.py"]:
        raise ValueError(f"verdict.py modified! {verdict_sha}")
    if test_gate_sha != D00_FROZEN_SHAS["test_gate.py"]:
        raise ValueError(f"test_gate.py modified! {test_gate_sha}")

    gate = strict_load_json(GATE_PATH)
    overrides: dict[str, Any] = {}
    amd_sha: str | None = None
    if AMENDMENT_01_PATH.exists():
        amd = strict_load_json(AMENDMENT_01_PATH)
        amd_sha = sha256_file(AMENDMENT_01_PATH)
        overrides = amd.get("upstream_pin_overrides", {})

    pins_out: dict[str, dict[str, Any]] = {}
    all_ok = True
    for name, base_spec in gate["upstream_pins"].items():
        spec = overrides.get(name, base_spec)
        p = root / spec["mirror_relpath"]
        if not p.exists():
            pins_out[name] = {"exists": False, "match": False}
            all_ok = False
            continue
        strict_load_json(p)
        actual_sha = sha256_file(p)
        actual_bytes = p.stat().st_size
        ok = (actual_sha == spec["sha256"]) and (actual_bytes == int(spec["bytes"]))
        if not ok:
            all_ok = False
        pins_out[name] = {
            "exists": True,
            "mirror_relpath": spec["mirror_relpath"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual_sha,
            "expected_bytes": int(spec["bytes"]),
            "actual_bytes": actual_bytes,
            "amended": (name in overrides),
            "match": ok,
        }
    return {
        "pin_source": pin_source,
        "d00_design_gate_sha256": gate_sha,
        "d00_verdict_sha256": verdict_sha,
        "d00_test_gate_sha256": test_gate_sha,
        "amendment_01_sha256": amd_sha,
        "d00_files_zero_byte_immutable": True,
        "upstream_pins_count": len(pins_out),
        "all_upstream_pins_verified": all_ok,
        "pins": pins_out,
    }


def dot4(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> int:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def det4_int(m: list[tuple[int, int, int, int]]) -> int:
    a, b, c, d = m
    return (
        a[0] * (b[1] * (c[2] * d[3] - c[3] * d[2]) - b[2] * (c[1] * d[3] - c[3] * d[1]) + b[3] * (c[1] * d[2] - c[2] * d[1]))
        - a[1] * (b[0] * (c[2] * d[3] - c[3] * d[2]) - b[2] * (c[0] * d[3] - c[3] * d[0]) + b[3] * (c[0] * d[2] - c[2] * d[0]))
        + a[2] * (b[0] * (c[1] * d[3] - c[3] * d[1]) - b[1] * (c[0] * d[3] - c[3] * d[0]) + b[3] * (c[0] * d[1] - c[1] * d[0]))
        - a[3] * (b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0]) + b[2] * (c[0] * d[1] - c[1] * d[0]))
    )


def compute_exact_dual_vertices_4d(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    hull = ConvexHull(np.array(verts, dtype=float))
    normals: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        mat = sp.Matrix([verts[i] for i in simp])
        if mat.det() == 0:
            continue
        sol = mat.LUsolve(sp.Matrix([-1, -1, -1, -1]))
        if not all(x.q == 1 for x in sol):
            raise ValueError(f"Non-integer facet normal {sol}")
        u = tuple(int(x.p) for x in sol)
        if min(dot4(u, v) for v in verts) != -1:
            raise ValueError(f"Invalid facet normal {u}")
        normals.add(u)
    return sorted(normals)


def enumerate_reflexive_points_4d(
    verts: list[tuple[int, int, int, int]],
    normals: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    mins = [min(v[k] for v in verts) for k in range(4)]
    maxs = [max(v[k] for v in verts) for k in range(4)]
    A_ub = -np.array(normals, dtype=float)
    b_ub = np.ones(len(normals), dtype=float)
    for k in range(4):
        c_lo = np.zeros(4); c_lo[k] = 1.0
        r_lo = linprog(c_lo, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        c_hi = np.zeros(4); c_hi[k] = -1.0
        r_hi = linprog(c_hi, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        mins[k] = min(mins[k], int(math.floor(r_lo.fun - 1e-6)))
        maxs[k] = max(maxs[k], int(math.ceil(-r_hi.fun + 1e-6)))

    n_arr = np.array(normals, dtype=np.int64)
    Y, Z, W = np.meshgrid(
        np.arange(mins[1], maxs[1] + 1, dtype=np.int64),
        np.arange(mins[2], maxs[2] + 1, dtype=np.int64),
        np.arange(mins[3], maxs[3] + 1, dtype=np.int64),
        indexing="ij",
    )
    yzw = np.stack([Y.ravel(), Z.ravel(), W.ravel()], axis=1)
    base_dots = yzw @ n_arr[:, 1:].T
    pts_set: set[tuple[int, int, int, int]] = set()
    for x in range(mins[0], maxs[0] + 1):
        mask = np.all(base_dots + x * n_arr[:, 0] >= -1, axis=1)
        if np.any(mask):
            for row in yzw[mask]:
                p = (int(x), int(row[0]), int(row[1]), int(row[2]))
                if all(dot4(u, p) >= -1 for u in normals):
                    pts_set.add(p)
    if (0, 0, 0, 0) not in pts_set:
        raise ValueError("Origin missing from reflexive polytope")
    pts_set.remove((0, 0, 0, 0))
    return [(0, 0, 0, 0)] + sorted(pts_set)


class ExactR20Geometry:
    """Self-contained exact polytope, 584-cone simplicial fan, and Chow ring for KS_114_4_05 R20."""

    def __init__(self, scratch_root: Path = SCRATCH_ROOT) -> None:
        self.pin_audit = verify_upstream_pins(scratch_root)
        if not self.pin_audit["all_upstream_pins_verified"]:
            raise ValueError(f"Upstream pins failed: {self.pin_audit}")

        self.gate = strict_load_json(GATE_PATH)
        self.b1c_results = strict_load_json(scratch_root / self.gate["upstream_pins"]["b1c_results"]["mirror_relpath"])
        self.b1c_champs = strict_load_json(scratch_root / self.gate["upstream_pins"]["b1c_champion_polytopes"]["mirror_relpath"])
        self.b8d_m2a = strict_load_json(scratch_root / self.gate["upstream_pins"]["b8d_m2a_lin_equiv_all10"]["mirror_relpath"])
        self.input_data = strict_load_json(INPUT_DATA_PATH)

        self.rec_b1c = next(
            m for m in self.b1c_results["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
            if m["mark_id"] == "KS_114_4_05_CASE1_P2_R20_e4fdfaa6"
        )
        champ_ent = self.b1c_champs["polytopes"]["KS_114_4_05"]["entry"]
        self.dual_verts = [tuple(int(x) for x in v) for v in champ_ent["raw_vertices"]]
        if [list(v) for v in self.dual_verts] != self.input_data["dual_vertices_M"]:
            raise ValueError("dual_vertices_M mismatch between B1c champion_polytopes and input_data")

        self.primal_verts = compute_exact_dual_vertices_4d(self.dual_verts)
        self.normals = compute_exact_dual_vertices_4d(self.primal_verts)
        if sorted(self.normals) != sorted(self.dual_verts):
            raise ValueError("Reflexivity duality mismatch")

        self.points = enumerate_reflexive_points_4d(self.primal_verts, self.normals)
        self.dual = enumerate_reflexive_points_4d(self.normals, self.primal_verts)
        if len(self.points) != 153 or len(self.dual) != 10:
            raise ValueError(f"Unexpected point counts: N={len(self.points)}, M={len(self.dual)}")

        self.tight = [frozenset(k for k, u in enumerate(self.normals) if dot4(u, p) == -1) for p in self.points]
        self.face_dim = [4 - int(sp.Matrix([self.normals[k] for k in t]).rank()) if t else 4 for t in self.tight]
        self.vertices = [i for i, d in enumerate(self.face_dim) if d == 0]
        self.active = [i for i in range(1, len(self.points)) if self.face_dim[i] <= 2]
        if len(self.active) != 118:
            raise ValueError(f"Expected 118 active rays, got {len(self.active)}")
        self.dual_tight = {u: frozenset(v for v in self.vertices if dot4(u, self.points[v]) == -1) for u in self.dual}

        self.cones = [tuple(int(x) for x in sorted(c)) for c in self.input_data["primal_cones"]]
        fan_sha = hashlib.sha256(json.dumps(sorted(list(c) for c in self.cones), separators=(",", ":")).encode()).hexdigest()
        if fan_sha != self.rec_b1c["primal_fan_sha256"]:
            raise ValueError(f"Fan SHA mismatch: {fan_sha} != {self.rec_b1c['primal_fan_sha256']}")
        self.primal_fan_sha256 = fan_sha

        active_set = set(self.active)
        self.cone_abs_dets: list[int] = []
        for c in self.cones:
            if len(c) != 4 or not all(r in active_set for r in c):
                raise ValueError(f"Invalid cone {c}")
            adet = abs(det4_int([self.points[r] for r in c]))
            if adet == 0:
                raise ValueError(f"Degenerate cone {c}")
            self.cone_abs_dets.append(adet)
            if not (self.tight[c[0]] & self.tight[c[1]] & self.tight[c[2]] & self.tight[c[3]]):
                raise ValueError(f"Cone {c} not contained in a single facet")

        # Orientifold partition
        self.t_vec = tuple(int(x) for x in self.rec_b1c["parity_t"])
        self.t_bits = tuple(x & 1 for x in self.t_vec)
        self.s_ray = int(self.rec_b1c["target_ray"])
        self.star = [int(x) for x in self.rec_b1c["star_verts"]]
        self.k3_ray = 152
        self.o7_all = sorted([r for r in self.active if tuple(c & 1 for c in self.points[r]) == self.t_bits])
        self.o7_bulk = [r for r in self.o7_all if r != self.s_ray]
        self.o7_rigid = [r for r in self.o7_bulk if self.braun(r) == (1, 0, 0)]
        self.o7_nonrigid = [r for r in self.o7_bulk if self.braun(r) != (1, 0, 0)]
        self.e3_disj = sorted([r for r in self.active if r != self.s_ray and r not in self.o7_bulk and r not in set(self.star)])
        self.e3_rigid = [r for r in self.e3_disj if self.braun(r) == (1, 0, 0)]
        self.bulk_113 = sorted(self.o7_rigid + self.e3_rigid)
        self.comp_4 = sorted(self.star + [self.k3_ray])
        assert len(self.o7_rigid) == 25 and len(self.e3_rigid) == 88 and len(self.bulk_113) == 113
        assert self.o7_nonrigid == [152]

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
        face3_to_4: dict[tuple[int, int, int], list[int]] = {}
        self.neighbours_map: dict[int, set[int]] = {r: set() for r in self.active}
        for c in self.cones:
            for r in c:
                self.neighbours_map[r].update(x for x in c if x != r)
            for idx in range(4):
                f3 = tuple(c[j] for j in range(4) if j != idx)
                face3_to_4.setdefault(f3, []).append(c[idx])

        self._kappa_distinct: dict[tuple[int, int, int], int] = {}
        self.wall_relations: list[dict[int, Fraction]] = []
        for f3, opps in sorted(face3_to_4.items()):
            if len(opps) != 2:
                raise ValueError(f"3-face {f3} has {len(opps)} adjacent 4-cones")
            d1, d2 = opps
            M4 = sp.Matrix([self.points[f3[0]], self.points[f3[1]], self.points[f3[2]], self.points[d1]])
            det1 = abs(int(M4.det()))
            det2 = abs(int(sp.Matrix([self.points[f3[0]], self.points[f3[1]], self.points[f3[2]], self.points[d2]]).det()))
            m_sol = M4.LUsolve(sp.Matrix([1, 1, 1, 0]))
            dot_d2 = sum(m_sol[k] * self.points[d2][k] for k in range(4))
            val_q = sp.Rational(1, det1) + (1 - dot_d2) / det2
            if val_q.q != 1 or int(val_q.p) < 0:
                raise ValueError(f"Invalid CY3 intersection on {f3}: {val_q}")
            val = int(val_q.p)
            if val != 0:
                self._kappa_distinct[f3] = val

            # Exact ambient wall curve C_{f3}: solves alpha_d1 v_{d1} + alpha_d2 v_{d2} + sum_i beta_i v_{f3[i]} = 0
            # with alpha_d1 = 1/det1, alpha_d2 = 1/det2 (both > 0)!
            M_cols = sp.Matrix([
                [self.points[f3[0]][k], self.points[f3[1]][k], self.points[f3[2]][k], self.points[d1][k]]
                for k in range(4)
            ])
            rhs = sp.Matrix([-self.points[d2][k] for k in range(4)])
            wsol = M_cols.LUsolve(rhs)
            # Multiply so coefficient of d2 is 1/det2 (all scaled by 1/det2 -> d1 gets wsol[3]/det2 == 1/det1 > 0!)
            if wsol[3] <= 0:
                raise ValueError(f"Non-positive opposite ray weight on wall {f3}: {wsol[3]}")
            c_rel: dict[int, Fraction] = {
                d2: Fraction(1, det2),
                d1: Fraction(int(wsol[3].p), int(wsol[3].q) * det2),
            }
            for idx_i, ray_i in enumerate(f3):
                q_i = Fraction(int(wsol[idx_i].p), int(wsol[idx_i].q) * det2)
                if q_i != 0:
                    c_rel[ray_i] = q_i
            self.wall_relations.append(c_rel)

        self._kappa_cache: dict[tuple[int, int, int], int] = dict(self._kappa_distinct)

    def neighbours(self, r: int) -> list[int]:
        return sorted(self.neighbours_map[r])

    def _find_lin_equiv_m(self, target: int, avoid: set[int]) -> list[Fraction]:
        rows = [[Fraction(x) for x in self.points[target]]]
        rhs = [Fraction(1)]
        for a in sorted(avoid):
            cand = [Fraction(x) for x in self.points[a]]
            if sp.Matrix(rows + [cand]).rank() > len(rows):
                rows.append(cand)
                rhs.append(Fraction(0))
            if len(rows) == 4:
                break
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
            return 0
        if (x == y and y != z) or (x != y and y == z):
            rep, other = (x, z) if x == y else (y, x)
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
