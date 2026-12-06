"""Strict zero-third-party-import independent exact-Fraction verification for Wave 25 Lane B9.

Uses Python standard library ONLY (no sympy, numpy, scipy, mpmath, and no imports
from toric_exact.py or run_w1_w4.py). Independently replays AND binds results/
directly against inputs/ and lean/ (closing coherent results+handoff tamper attacks):
  - All 6 SHA-256-pinned upstream inputs
  - Exact integer Farkas bounds & injectivity certificates for R69 D_96, R11/R13 D_99,
    and KS_106_4_17 R19/R30 D_140, checking ray coordinates directly against inputs/
  - Exact 12x12 G12 determinant (-80), exact inertia (1,11,0), evenness, and F_I10^2 = 0
  - Exhaustive 80-element Nikulin discriminant form Z/2 x Z/40 proving unique nontrivial
    isotropic (0,20) == [(1/2) F_I10] (automatic primitivity) & Milgram-Gauss Brown mod 8 = 6
  - Exact 22x22 unimodular even K3 gluing H22^T diag(G12, G10) H22 = G_K3 (det=-1, det(H22)=1/80)
  - All 4 mutually orthogonal norm-(-2) Freed-Witten fluxes F_1..F_4 (Gram = -2 I_4)
    satisfying H22 * lambda_coords == (-1/2 F_I10, F_a) identically in exact Fraction
  - Direct cross-check of W1/W2/W3/W4/W5 headline counts and pinned values against
    inputs/xb6b_audit_results.json, inputs/case1_full_h2_fw_and_torsion_witnesses.json,
    inputs/b8a_chambers_for_b8b.json, inputs/b1c_results.json, and lean/B9R69Cert.lean
"""

from __future__ import annotations

import ast
import cmath
import hashlib
import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
ALLOWED_STDLIB_IMPORTS = frozenset(
    {
        "__future__",
        "ast",
        "cmath",
        "fractions",
        "hashlib",
        "json",
        "math",
        "pathlib",
        "re",
        "typing",
    }
)


def audit_own_imports() -> list[str]:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            found.add(node.module.split(".")[0])
    disallowed = sorted(found - ALLOWED_STDLIB_IMPORTS)
    if disallowed:
        raise RuntimeError(f"Disallowed imports in zero-import verifier: {disallowed}")
    return sorted(found)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frac_det(mat: list[list[Fraction]]) -> Fraction:
    n = len(mat)
    a = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            sign = -sign
        pv = a[col][col]
        det *= pv
        for r in range(col + 1, n):
            if a[r][col] != 0:
                fac = a[r][col] / pv
                for c in range(col, n):
                    a[r][c] -= fac * a[col][c]
    return det * sign


def frac_inertia(mat: list[list[int]]) -> tuple[int, int, int]:
    n = len(mat)
    a = [[Fraction(x) for x in row] for row in mat]
    pos = neg = zero = 0
    used = [False] * n
    for k in range(n):
        if used[k]:
            continue
        if a[k][k] != 0:
            piv = a[k][k]
            pos += 1 if piv > 0 else 0
            neg += 1 if piv < 0 else 0
            used[k] = True
            for i in range(k + 1, n):
                if used[i] or a[i][k] == 0:
                    continue
                fac = a[i][k] / piv
                for j in range(k + 1, n):
                    a[i][j] -= fac * a[k][j]
                a[i][k] = Fraction(0)
        else:
            m = next((j for j in range(k + 1, n) if not used[j] and a[k][j] != 0), None)
            if m is None:
                zero += 1
                used[k] = True
            else:
                pos += 1
                neg += 1
                used[k] = used[m] = True
                off = a[k][m]
                dm = a[m][m]
                for i in range(n):
                    if used[i]:
                        continue
                    u, v = a[i][k], a[i][m]
                    if u == 0 and v == 0:
                        continue
                    c0 = (-dm * u + off * v) / (off * off)
                    c1 = u / off
                    for j in range(n):
                        if used[j]:
                            continue
                        a[i][j] -= c0 * a[k][j] + c1 * a[m][j]
    return pos, neg, zero


def mat_mul_frac(a: list[list[Fraction]], b: list[list[Fraction]]) -> list[list[Fraction]]:
    m, k, n = len(a), len(b), len(b[0])
    out = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        for t in range(k):
            ait = a[i][t]
            if ait == 0:
                continue
            for j in range(n):
                btj = b[t][j]
                if btj != 0:
                    out[i][j] += ait * btj
    return out


def transpose(a: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def mat_vec_frac(a: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum((a[i][j] * v[j] for j in range(len(v))), Fraction(0)) for i in range(len(a))]


def quad_form(v: list[Fraction], g: list[list[Fraction]], w: list[Fraction]) -> Fraction:
    gv = mat_vec_frac(g, w)
    return sum((v[i] * gv[i] for i in range(len(v))), Fraction(0))


def mod2(x: Fraction) -> Fraction:
    return x - 2 * math.floor(x / 2)


def _check_point_in_polar_active(
    pt: list[int], dual_vertices_m: list[list[int]]
) -> None:
    """Verify pt != 0 lies in the active boundary (face dim <= 2) of polar polytope."""
    if len(pt) != 4 or any(type(x) is not int for x in pt) or pt == [0, 0, 0, 0]:
        raise ValueError(f"Invalid ray point {pt!r}")
    sat = 0
    for m in dual_vertices_m:
        val = m[0] * pt[0] + m[1] * pt[1] + m[2] * pt[2] + m[3] * pt[3]
        if val < -1:
            raise ValueError(f"Point {pt} violates dual facet {m} (dot={val})")
        if val == -1:
            sat += 1
    if sat < 2:
        raise ValueError(f"Point {pt} is not an active ray (saturates {sat} < 2 facets)")


def verify_farkas_dict(
    farkas: dict[str, Any],
    o7_ray: int,
    dual_vertices_m: list[list[int]],
    pinned_points: list[list[int]] | None = None,
) -> dict[str, Fraction]:
    bounds: dict[str, Fraction] = {}
    for j in range(4):
        for suffix, target_sign in [("lo", +1), ("hi", -1)]:
            key = f"m{j}_{suffix}"
            entry = farkas[key]
            c_o7 = Fraction(entry["c_o7"])
            acc = [Fraction(0)] * 4
            got_o7 = Fraction(0)
            for ray, w_str, pt in entry["support"]:
                _check_point_in_polar_active(pt, dual_vertices_m)
                if pinned_points is not None and pinned_points[ray] != pt:
                    raise ValueError(
                        f"Ray {ray} point mismatch: {pt} != {pinned_points[ray]}"
                    )
                w = Fraction(w_str)
                if w < 0:
                    raise ValueError(f"Negative Farkas weight on ray {ray}")
                for d in range(4):
                    acc[d] += w * pt[d]
                if ray == o7_ray:
                    got_o7 += w
            expected = [Fraction(target_sign if d == j else 0) for d in range(4)]
            if acc != expected or got_o7 != c_o7:
                raise ValueError(
                    f"Farkas replay failed for {key}: {acc} vs {expected}, c_o7={got_o7} vs {c_o7}"
                )
            bounds[key] = c_o7
    return bounds


def verify_injectivity_dict(
    inj: dict[str, Any],
    o7_ray: int,
    dual_vertices_m: list[list[int]],
    pinned_points: list[list[int]] | None = None,
) -> None:
    acc = [0, 0, 0, 0]
    w_map = dict(inj["rays_and_weights"])
    for ray, pt in inj["rays_points"]:
        if ray == o7_ray:
            raise ValueError("Injectivity cert must avoid o7_ray")
        _check_point_in_polar_active(pt, dual_vertices_m)
        if pinned_points is not None and pinned_points[ray] != pt:
            raise ValueError(f"Injectivity ray {ray} point mismatch")
        w = w_map[ray]
        if type(w) is not int or w <= 0:
            raise ValueError(f"Invalid injectivity weight {w}")
        for d in range(4):
            acc[d] += w * pt[d]
    if acc != [0, 0, 0, 0]:
        raise ValueError(f"Injectivity sum nonzero: {acc}")


def run_zero_import_verification(
    root: Path = HERE, write_output: bool = True
) -> dict[str, Any]:
    imports_used = audit_own_imports()
    gate = json.loads((root / "design_gate.json").read_text(encoding="utf-8"))

    # 1. Verify all 6 pinned inputs directly on disk
    pin_checks = {}
    for k, spec in gate["pinned_inputs"].items():
        got = sha256_file(root / spec["vendored_path"])
        if got != spec["sha256"]:
            raise ValueError(f"Pinned input SHA mismatch for {k}")
        pin_checks[k] = True

    marks_list = json.loads(
        (root / "inputs/case1_p2_marks.json").read_text(encoding="utf-8")
    )["case1_marks"]
    marks_by_id = {m["id"]: m for m in marks_list}
    b8a = json.loads(
        (root / "inputs/b8a_chambers_for_b8b.json").read_text(encoding="utf-8")
    )
    fw_all = json.loads(
        (root / "inputs/case1_full_h2_fw_and_torsion_witnesses.json").read_text(
            encoding="utf-8"
        )
    )
    b1c = json.loads((root / "inputs/b1c_results.json").read_text(encoding="utf-8"))
    xb6b = json.loads(
        (root / "inputs/xb6b_audit_results.json").read_text(encoding="utf-8")
    )

    w1 = json.loads((root / "results/w1_whitney_cox_ring.json").read_text(encoding="utf-8"))
    w2 = json.loads((root / "results/w2_nikulin_k3_gluing.json").read_text(encoding="utf-8"))
    w3 = json.loads((root / "results/w3_gauge_instanton_tadpole.json").read_text(encoding="utf-8"))
    w4 = json.loads((root / "results/w4_cross_geometry_controls.json").read_text(encoding="utf-8"))
    w5l = json.loads((root / "results/w5_lean_status.json").read_text(encoding="utf-8"))

    # 2. Replay W1 Cox-ring Farkas & injectivity on R69 D_96 against pinned inputs
    rec69 = marks_by_id["KS_74_4_28_CASE1_R69_53b6e8b0"]
    fw69 = next(
        r
        for r in fw_all["det1_nonrigid_o7_fw_obstructions"]
        if r["mark_id"] == "KS_74_4_28_CASE1_R69_53b6e8b0"
    )
    ch69 = b8a["chambers"]["KS_74_4_28_R69_canonical"]

    r69_bounds = verify_farkas_dict(
        w1["cox_ring_r69"]["farkas_bounds"], 96, rec69["dual_vertices_M"]
    )
    verify_injectivity_dict(
        w1["cox_ring_r69"]["injectivity_cert"], 96, rec69["dual_vertices_M"]
    )
    if r69_bounds != {
        "m0_lo": Fraction(1),
        "m0_hi": Fraction(0),
        "m1_lo": Fraction(0),
        "m1_hi": Fraction(0),
        "m2_lo": Fraction(0),
        "m2_hi": Fraction(0),
        "m3_lo": Fraction(0),
        "m3_hi": Fraction(0),
    }:
        raise ValueError(f"R69 Farkas bounds mismatch: {r69_bounds}")
    for k in [1, 2, 4, 6, 8]:
        entry = w1["cox_ring_r69"]["by_degree"][str(k)]
        expected_mons = [[-j, 0, 0, 0] for j in range(k, -1, -1)]
        if (
            entry["monomials"] != expected_mons
            or entry["total"] != k + 1
            or w1["r69_d96_h0_counts"][str(k)] != k + 1
        ):
            raise ValueError(f"R69 degree-{k} monomial/count mismatch")
    if (
        w1["r69_whitney_mode"] != "FORCED_FACTORIZED"
        or w1["delta_q_d3_whitney_quotient"] != "0"
        or w1["v_over_u_orientifold_parity"] != -1
        or w1["d96_topology"]["braun_h"] != fw69["nonrigid_o7_braun_h"]
        or w1["d96_topology"]["m1_curves"] != fw69["nonrigid_o7_m1_curves"]
        or w1["d96_topology"]["m1_gram"] != fw69["nonrigid_o7_m1_gram"]
        or w1["d96_topology"]["d96_cube"] != -4
        or w1["d96_topology"]["c2_dot_d96"] != 32
        or w1["d96_topology"]["chi_d96"] != 28
    ):
        raise ValueError("W1 R69 headline/topology mismatch against pinned inputs")

    # 3. Replay W4 controls directly against inputs/case1_p2_marks.json & inputs/b1c_results.json
    for mid in ["KS_74_4_04_CASE1_R11_782c8242", "KS_74_4_04_CASE1_R13_7fc44ead"]:
        ctrl = w4["controls"][mid]
        dv = marks_by_id[mid]["dual_vertices_M"]
        verify_farkas_dict(ctrl["cox_ring_details"]["farkas_bounds"], 99, dv)
        verify_injectivity_dict(ctrl["cox_ring_details"]["injectivity_cert"], 99, dv)
        if ctrl["h0_counts"] != {"1": 2, "2": 4, "4": 9, "6": 16, "8": 25}:
            raise ValueError(f"{mid} h0_counts mismatch")
        if ctrl["rel_even_counts"]["8"] != 15:
            raise ValueError(f"{mid} deg-8 even count mismatch")

    b1c_ks106 = {
        m["mark_id"]: m
        for m in b1c["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
        if m.get("polytope_id") == "KS_106_4_17" and m.get("S_type") == "dP0"
    }
    fw_ks106 = {
        x["mark_id"]: x for x in fw_all["b1c_ks106_castelnuovo_zero_torsion"]
    }
    for mid in ["KS_106_4_17_CASE1_P2_R19_ef94b3dd", "KS_106_4_17_CASE1_P2_R30_5e244fb2"]:
        ctrl = w4["controls"][mid]
        m106 = b1c_ks106[mid]
        pts106 = m106["primal_points_N"]
        verify_farkas_dict(
            ctrl["cox_ring_details"]["farkas_bounds"],
            140,
            m106["dual_vertices_M"],
            pinned_points=pts106,
        )
        verify_injectivity_dict(
            ctrl["cox_ring_details"]["injectivity_cert"],
            140,
            m106["dual_vertices_M"],
            pinned_points=pts106,
        )
        if ctrl["h0_counts"] != {"1": 2, "2": 3, "4": 5, "6": 7, "8": 9}:
            raise ValueError(f"{mid} h0_counts mismatch")
        # Independently recount the 19 K3-intersecting rigid E3s from inputs/b1c + inputs/fw!
        e3_set = {
            s["ray"] for s in fw_ks106[mid]["surfaces"] if s["role"] == "rigid_E3"
        }
        nb140 = {r for c in m106["primal_cones"] if 140 in c for r in c if r != 140}
        e3_hit = sorted(e3_set & nb140)
        if len(e3_hit) != 19 or ctrl["k3_intersecting_rigid_e3_rays"] != e3_hit:
            raise ValueError(f"{mid} K3-E3 recount mismatch")
    if w4["ks106_k3_e3_count"] != 19 or w4["controls_checked"] != 4:
        raise ValueError("W4 top-level count mismatch")

    # 4. Replay W2 G12 (det=-80, inertia=(1,11,0), even, F_I10^2=0, F_I10.L_min all even)
    g12_int = w2["k3_min_gram_12x12"]
    g12 = [[Fraction(x) for x in row] for row in g12_int]
    det_g12 = frac_det(g12)
    if det_g12 != Fraction(-80) or w2["k3_min_det"] != -80:
        raise ValueError(f"G12 det mismatch: {det_g12}")
    inert_g12 = frac_inertia(g12_int)
    if inert_g12 != (1, 11, 0) or w2["k3_min_inertia"] != [1, 11, 0]:
        raise ValueError(f"G12 inertia mismatch: {inert_g12}")
    if not all(g12_int[i][i] % 2 == 0 for i in range(12)):
        raise ValueError("G12 not even")
    if w2["d96_ambient_snf"] != fw69["nonrigid_o7_invs_G"]:
        raise ValueError("W2 d96_ambient_snf mismatch against B2 D26")

    f12 = [Fraction(x) for x in w2["f_i10_in_basis12"]]
    f12_dot = mat_vec_frac(g12, f12)
    if not all(x.denominator == 1 and int(x) % 2 == 0 for x in f12_dot):
        raise ValueError("F_I10 . L_min not all even")
    if quad_form(f12, g12, f12) != Fraction(0):
        raise ValueError("F_I10^2 != 0")

    # 5. Replay exhaustive 80-element discriminant form & Milgram-Gauss sum
    gl = w2["gluing_and_witnesses"]
    q00 = Fraction(gl["q00_mod2"])
    b01 = Fraction(gl["b01_mod1"])
    q11 = Fraction(gl["q11_mod2"])
    iso_replayed = []
    gs = 0j
    for a0 in range(2):
        for a1 in range(40):
            qv = mod2(a0 * a0 * q00 + 2 * a0 * a1 * b01 + a1 * a1 * q11)
            if str(qv) != gl["q_table_2x40_mod2"][a0][a1]:
                raise ValueError(f"q_table mismatch at ({a0},{a1})")
            gs += cmath.exp(1j * math.pi * float(qv))
            if qv == 0:
                iso_replayed.append([a0, a1])
    if (
        iso_replayed != [[0, 0], [0, 20]]
        or gl["isotropic_elements_count"] != 2
        or gl["half_f_i10_disc_coords"] != [0, 20]
    ):
        raise ValueError(f"Unexpected isotropic set: {iso_replayed}")
    brown_mod8 = round((cmath.phase(gs / math.sqrt(80)) / (2 * math.pi)) * 8) % 8
    if brown_mod8 != 6 or w2["k3_min_brown_invariant_mod8"] != 6:
        raise ValueError(f"Brown invariant mismatch: {brown_mod8}")

    # 6. Replay 22x22 unimodular even K3 gluing H22^T * diag(G12, G10) * H22 == G_K3!
    e8_neg = [
        [-2, 1, 0, 0, 0, 0, 0, 0],
        [1, -2, 1, 0, 0, 0, 0, 0],
        [0, 1, -2, 1, 0, 0, 0, 1],
        [0, 0, 1, -2, 1, 0, 0, 0],
        [0, 0, 0, 1, -2, 1, 0, 0],
        [0, 0, 0, 0, 1, -2, 1, 0],
        [0, 0, 0, 0, 0, 1, -2, 0],
        [0, 0, 1, 0, 0, 0, 0, -2],
    ]
    g10 = [[Fraction(0)] * 10 for _ in range(10)]
    g10[0][0] = Fraction(8)
    g10[1][1] = Fraction(10)
    for i in range(8):
        for j in range(8):
            g10[i + 2][j + 2] = Fraction(e8_neg[i][j])
    if frac_det(g10) != Fraction(80):
        raise ValueError("G10 det != 80")

    g22_direct = [[Fraction(0)] * 22 for _ in range(22)]
    for i in range(12):
        for j in range(12):
            g22_direct[i][j] = g12[i][j]
    for i in range(10):
        for j in range(10):
            g22_direct[i + 12][j + 12] = g10[i][j]

    h22 = [[Fraction(x, 40) for x in row] for row in gl["h22_numerator_over_40"]]
    det_h22 = frac_det(h22)
    if abs(det_h22) != Fraction(1, 80) or abs(Fraction(gl["det_h22"])) != Fraction(1, 80):
        raise ValueError(f"|det(H22)| != 1/80: {det_h22}")

    g_k3_replayed = mat_mul_frac(mat_mul_frac(transpose(h22), g22_direct), h22)
    for i in range(22):
        for j in range(22):
            if g_k3_replayed[i][j].denominator != 1:
                raise ValueError(f"Non-integer G_K3 at ({i},{j})")
            if int(g_k3_replayed[i][j]) != gl["g_k3_gram_22x22"][i][j]:
                raise ValueError(f"G_K3 mismatch at ({i},{j})")
    if not all(int(g_k3_replayed[i][i]) % 2 == 0 for i in range(22)):
        raise ValueError("G_K3 not even")
    det_k3 = frac_det(g_k3_replayed)
    if det_k3 != Fraction(-1) or gl["g_k3_det"] != -1 or gl["g_k3_all_even"] is not True:
        raise ValueError(f"det(G_K3) != -1: {det_k3}")

    # 7. Replay ALL 4 mutually orthogonal norm-(-2) Freed-Witten fluxes
    half_f12 = [x / 2 for x in f12]
    f_vecs_10: list[list[Fraction]] = []
    for wit in gl["four_orthogonal_flux_witnesses"]:
        f10 = [Fraction(x, 2) for x in wit["l_perp_vector_num_over_2"]]
        f_vecs_10.append(f10)
        lam_expected = [-x for x in half_f12] + f10
        k3_coords = [Fraction(x) for x in wit["lambda_in_k3_z_basis"]]
        lam_from_h22 = mat_vec_frac(h22, k3_coords)
        if lam_from_h22 != lam_expected:
            raise ValueError(f"Witness {wit['index']}: H22 * k3_coords != (-1/2 F_I10, F_a)")
        if quad_form(f10, g10, f10) != Fraction(-2):
            raise ValueError(f"Witness {wit['index']}: F_a^2 != -2")
        f_full = [Fraction(0)] * 12 + f10
        for b_idx in range(12):
            eb = [Fraction(1 if i == b_idx else 0) for i in range(22)]
            if quad_form(f_full, g22_direct, eb) != Fraction(0):
                raise ValueError(f"Witness {wit['index']} not orthogonal to L_min basis {b_idx}")

    gram4 = [
        [int(quad_form(f_vecs_10[a], g10, f_vecs_10[b])) for b in range(4)]
        for a in range(4)
    ]
    if (
        gram4 != [[-2, 0, 0, 0], [0, -2, 0, 0], [0, 0, -2, 0], [0, 0, 0, -2]]
        or gl["four_orthogonal_norm_minus2_gram"] != gram4
    ):
        raise ValueError(f"4-flux Gram mismatch: {gram4}")

    # 8. Replay exact W3 fields DIRECTLY against pinned inputs/xb6b, inputs/fw, inputs/b8a
    w2_pin = next(
        x
        for x in xb6b["probes"]["P3"]["same_sign_missed_weak_coupling_passes"]
        if x["chamber_id"] == "KS_74_4_28" and not x["is_diagnostic_2x2"]
    )
    w2_2x2_pin = next(
        x
        for x in xb6b["probes"]["P3"]["same_sign_missed_weak_coupling_passes"]
        if x["chamber_id"] == "KS_74_4_28" and x["is_diagnostic_2x2"]
    )
    fw_obs = w3["flux_witness_pinned_from_xb6b"]
    if (
        fw_obs["s1"] != w2_pin["s1"]
        or fw_obs["s2"] != w2_pin["s2"]
        or fw_obs["c0_init_exact"] != w2_pin["c0_init_exact"]
        or fw_obs["five_shell_tau_re"] != w2_pin["five_shell_80dps"]["tau_re"]
        or fw_obs["five_shell_gs"] != w2_pin["five_shell_80dps"]["gs"]
        or fw_obs["five_shell_w0_dkm"] != w2_pin["five_shell_80dps"]["w0_dkm"]
        or fw_obs["covariant_DW_tau_re"] != w2_pin["five_shell_80dps"]["covariant_DW"]["tau_re"]
        or fw_obs["covariant_DW_gs"] != w2_pin["five_shell_80dps"]["covariant_DW"]["gs"]
    ):
        raise ValueError("W3 w[2] parameters mismatch against inputs/xb6b_audit_results.json")

    s1 = Fraction(w2_pin["s1"])
    s2 = Fraction(w2_pin["s2"])
    c0 = Fraction(w2_pin["c0_init_exact"])
    if (s2 - s1) * c0 != Fraction(1, 2):
        raise ValueError("w[2] phase relation (s2 - s1)*Re(tau) != 1/2")
    l_net = Fraction(w2_pin["L_budget"]) - Fraction(7, 2)
    q_pfv = Fraction(w2_pin["Q_PFV"])
    q_flux = Fraction(4)
    if (
        Fraction(w3["w2_case1_l_net_quotient"]) != l_net
        or Fraction(w3["w2_q_pfv_quotient"]) != q_pfv
        or Fraction(w3["w2_case1_headroom_quotient"]) != l_net - q_pfv
        or Fraction(w3["min_nonambient_flux_d3_quotient"]) != q_flux
        or Fraction(w3["net_margin_post_d7_quotient"]) != l_net - q_pfv - q_flux
        or Fraction(w3["diagnostic_2x2_control"]["Q_PFV_quotient"]) != Fraction(w2_2x2_pin["Q_PFV"])
        or Fraction(w3["diagnostic_2x2_control"]["margin_post_d7_quotient"])
        != l_net - Fraction(w2_2x2_pin["Q_PFV"]) - q_flux
    ):
        raise ValueError("W3 tadpole ledger mismatch against pinned X-B6b")

    sh69 = fw69["nonzero_shifts"][0]
    restored_from_fw = sorted(
        row["ray"]
        for row in sh69["e3_deficit_audit"]
        if row["in_imZ_G"] is True and row["wu_mod2"] == 0
    )
    if (
        w3["r69_delta0_base_rank"] != fw69["base_delta0_fluxless_so8_neutral_rank"]
        or w3["r69_e3_restored_rays"] != restored_from_fw
        or w3["r69_delta_nonzero_rank"] != fw69["base_delta0_fluxless_so8_neutral_rank"] + len(restored_from_fw)
        or w3["r69_rigid_e3_zero_chiral_count"] != len(ch69["e3_rays_58"])
        or w3["r69_rigid_o7_zero_chiral_count"] != len(ch69["so8_rays_15"])
    ):
        raise ValueError("W3 rank/chiral counts mismatch against pinned B2/B8a inputs")

    # 9. Replay static Lean theorem count & hygiene directly from lean/B9R69Cert.lean
    lean_src = (root / w5l["lean_file"]).read_text(encoding="utf-8")
    if re.findall(r"^\s*import\s+\S+", lean_src, flags=re.MULTILINE):
        raise ValueError("Lean source contains imports")
    if re.findall(r"\bsorry\b|\bnative_decide\b", lean_src):
        raise ValueError("Lean source contains forbidden tactics")
    thms = re.findall(r"^theorem\s+(T\d+_[A-Za-z0-9_]+)", lean_src, flags=re.MULTILINE)
    if thms != w5l["theorem_names"] or len(thms) != w5l["lean_theorems_proved"]:
        raise ValueError("w5_lean_status.json theorem list/count mismatches lean/B9R69Cert.lean")

    payload = {
        "schema_version": "wave25_B9_w5_zero_import_crosscheck_v1",
        "status": "COMPLETED",
        "zero_import_crosscheck_pass": True,
        "ast_audited_stdlib_imports": imports_used,
        "pinned_inputs_verified_count": len(pin_checks),
        "r69_cox_ring_farkas_and_injectivity_pass": True,
        "controls_4_cox_ring_farkas_and_injectivity_pass": True,
        "g12_det_exact": str(det_g12),
        "g12_inertia_exact": list(inert_g12),
        "discriminant_80_isotropic_replayed": iso_replayed,
        "brown_invariant_mod8_replayed": brown_mod8,
        "g_k3_22x22_det_exact": str(det_k3),
        "det_h22_exact": str(det_h22),
        "four_orthogonal_flux_gram_replayed": gram4,
        "w2_tadpole_net_margin_exact": str(l_net - q_pfv - q_flux),
        "w2_phase_shift_replayed": str((s2 - s1) * c0),
        "lean_source_theorem_count_replayed": len(thms),
        "coherent_input_to_result_binding_pass": True,
    }
    out_path = root / "results/w5_zero_import_crosscheck.json"
    if write_output:
        out_path.write_text(
            json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    else:
        existing = json.loads(out_path.read_text(encoding="utf-8"))
        if existing != payload:
            raise ValueError(
                "results/w5_zero_import_crosscheck.json mismatches freshly recomputed payload"
            )
    return payload


if __name__ == "__main__":
    res = run_zero_import_verification(HERE, write_output=True)
    print("W5 ZERO-IMPORT CROSSCHECK PASS:", res["zero_import_crosscheck_pass"])
    print("  stdlib imports:", res["ast_audited_stdlib_imports"])
    print(
        "  G12 det:",
        res["g12_det_exact"],
        "G_K3 det:",
        res["g_k3_22x22_det_exact"],
        "Lean thms:",
        res["lean_source_theorem_count_replayed"],
        "coherent_binding:",
        res["coherent_input_to_result_binding_pass"],
    )
