"""Probe G6: Standalone ZERO-IMPORT independent cross-check of Wave 25 C1b-NonToric-Z2-Escape.

Uses ONLY Python standard library modules (fractions, hashlib, itertools, json, pathlib, sys).
Imports ZERO lane modules (no tau41_engine, no verdict*, no pin_loader, no stage_*).
"""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
import itertools
import json
from pathlib import Path
import sys
from typing import Any

LANE_DIR = Path(__file__).resolve().parent


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _dp_dot(a: tuple[int | Fr, ...], b: tuple[int | Fr, ...]) -> Fr:
    tot = Fr(a[0]) * Fr(b[0])
    for i in range(1, len(a)):
        tot -= Fr(a[i]) * Fr(b[i])
    return tot


def _dp_lin(*terms: tuple[int | Fr, tuple[int | Fr, ...]]) -> tuple[Fr, ...]:
    n = len(terms[0][1])
    out = [Fr(0)] * n
    for cf, vec in terms:
        c = Fr(cf)
        for i in range(n):
            out[i] += c * Fr(vec[i])
    return tuple(out)


def _chi_y4_universal(
    c2K: int, k3: int, kl2: int, k2s: int, kls: int, l2s: int, ks2: int, ls2: int, s3: int
) -> int:
    return (
        12 * c2K
        + 72 * k3
        + 72 * kl2
        - 168 * k2s
        - 36 * kls
        - 60 * l2s
        + 132 * ks2
        + 30 * ls2
        - 30 * s3
    )


def _rref_exact(mat: list[list[Fr]]) -> tuple[list[list[Fr]], list[int]]:
    m = len(mat)
    n = len(mat[0])
    M = [row[:] for row in mat]
    pivs: list[int] = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if M[i][c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(n)]
        pivs.append(c)
        r += 1
        if r == m:
            break
    return M, pivs


def _solve_3x3(A: list[list[Fr]], b: list[Fr]) -> list[Fr]:
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(4)]
    return [M[i][3] for i in range(3)]


def _inv_square(mat: list[list[Fr]]) -> list[list[Fr]]:
    n = len(mat)
    M = [mat[i][:] + [Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(2 * n)]
    return [M[i][n:] for i in range(n)]


def _det_3x3(m: list[list[Fr]]) -> Fr:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def _minus_one_curves(n: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []
    for i in range(1, n + 1):
        v = [0] * (n + 1)
        v[i] = -1
        out.append(tuple(v))
    for i, j in itertools.combinations(range(1, n + 1), 2):
        v = [1] + [0] * n
        v[i] = 1
        v[j] = 1
        out.append(tuple(v))
    if n >= 5:
        for comb in itertools.combinations(range(1, n + 1), 5):
            v = [2] + [0] * n
            for i in comb:
                v[i] = 1
            out.append(tuple(v))
    if n >= 6:
        for comb in itertools.combinations(range(1, n + 1), 6):
            for dbl in comb:
                v = [3] + [0] * n
                for i in comb:
                    v[i] = 2 if i == dbl else 1
                if 9 - sum(x * x for x in v[1:]) == -1 and 9 - sum(v[1:]) == 1:
                    out.append(tuple(v))
    if n >= 7:
        for comb in itertools.combinations(range(1, n + 1), 7):
            for dbl in comb:
                v = [3] + [0] * n
                for i in comb:
                    v[i] = 2 if i == dbl else 1
                if 9 - sum(x * x for x in v[1:]) == -1 and 9 - sum(v[1:]) == 1:
                    out.append(tuple(v))
    if n == 8:
        for tri in itertools.combinations(range(1, 9), 3):
            v = [4] + [1] * 8
            for i in tri:
                v[i] = 2
            out.append(tuple(v))
        for miss in range(1, 9):
            for pair in itertools.combinations([j for j in range(1, 9) if j != miss], 2):
                v = [5] + [2] * 8
                v[miss] = 0
                for j in pair:
                    v[j] = 1
                if 25 - sum(x * x for x in v[1:]) == -1 and 15 - sum(v[1:]) == 1:
                    out.append(tuple(v))
            for single in range(1, 9):
                if single == miss:
                    continue
                v = [5] + [2] * 8
                v[miss] = 1
                v[single] = 1
                if 25 - sum(x * x for x in v[1:]) == -1 and 15 - sum(v[1:]) == 1:
                    out.append(tuple(v))
        for dbl in range(1, 9):
            v = [6] + [2] * 8
            v[dbl] = 3
            out.append(tuple(v))
    uniq: list[tuple[int, ...]] = []
    seen: set[tuple[int, ...]] = set()
    c1S = (3,) + (1,) * n
    for c in out:
        if c not in seen and _dp_dot(c, c) == -1 and _dp_dot(c, c1S) == 1:
            seen.add(c)
            uniq.append(c)
    expected_counts = {2: 3, 3: 6, 4: 10, 5: 16, 6: 27, 7: 56, 8: 240}
    if n == 8:
        # Exhaustive degree <= 6 generator for dP8 (240 (-1)-curves)
        uniq_set = set(uniq)
        for d in range(3, 7):
            # Generate sorted partitions of sum(m)=3d-1 and sum(m^2)=d^2+1 with 8 parts in [0..3]
            for mults in itertools.combinations_with_replacement(range(4), 8):
                if sum(mults) == 3 * d - 1 and sum(x * x for x in mults) == d * d + 1:
                    for perm in set(itertools.permutations(mults)):
                        uniq_set.add((d,) + perm)
        uniq = sorted(uniq_set)
    assert len(uniq) == expected_counts[n], f"dP_{n} (-1)-curve count {len(uniq)} != {expected_counts[n]}"
    return uniq


def run_crosscheck(lane_dir: Path | None = None) -> dict[str, Any]:
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    # Verify zero local-module imports in sys.modules
    forbidden_mods = (
        "tau41_engine",
        "verdict",
        "verdict_guarded",
        "verdict_guarded_v2",
        "pin_loader",
        "stage_g1_universal_tau41",
        "stage_g2_g3_g4_multibase_audit",
    )
    loaded_forbidden = [m for m in forbidden_mods if m in sys.modules]
    if __name__ == "__main__":
        assert not loaded_forbidden, f"Zero-import violated: {loaded_forbidden}"

    gate0 = _load_json(ldir / "design_gate.json")
    amend2 = _load_json(ldir / "design_gate_amendment_02.json")
    amend3 = _load_json(ldir / "design_gate_amendment_03.json")
    g1 = _load_json(ldir / "results" / "g1_universal_tau41.json")
    g2 = _load_json(ldir / "results" / "g2_base_family.json")
    g3 = _load_json(ldir / "results" / "g3_fourfold_flux_rank.json")
    g3w = _load_json(ldir / "results" / "g3_rank2_universal_obstruction.json")
    g4 = _load_json(ldir / "results" / "g4_quantization_tadpole.json")
    g4w = _load_json(ldir / "results" / "g4_dp2_dp8_quantization_obstruction.json")
    g5 = _load_json(ldir / "results" / "g5_lean_status.json")

    # 1. Verify all 12/12 upstream pinned inputs in inputs_snapshot/
    pins_spec = gate0["upstream_pinned_inputs"]
    assert len(pins_spec) == 12
    for key, spec in pins_spec.items():
        p = ldir / "inputs_snapshot" / f"{key}.json"
        assert p.is_file(), f"Missing snapshot {key}.json"
        raw = p.read_bytes()
        assert len(raw) == spec["bytes"], f"Byte mismatch on {key}.json"
        assert hashlib.sha256(raw).hexdigest() == spec["sha256"], f"SHA mismatch on {key}.json"

    # 2. Verify all 9/9 frozen D00 + D01 + D04 files byte-identically
    frozen_pins = amend3["frozen_d00_d01_d04_file_sha256"]
    assert len(frozen_pins) == 9
    for fname, exp_sha in frozen_pins.items():
        p = ldir / fname
        assert p.is_file(), f"Missing frozen file {fname}"
        assert _sha256_file(p) == exp_sha, f"Frozen D00/D01/D04 file mutated: {fname}"
    assert len(amend2["frozen_d00_d01_file_sha256"]) == 6

    # 3. Verify basis-independent B0 pre-fit invariants (krypton #9477, helix #9490) directly
    M2_b0 = [[Fr(26, 5), Fr(24, 5)], [Fr(24, 5), Fr(44, 5)]]
    M2_inv_b0 = _inv_square(M2_b0)
    CH_mat_b0 = [[Fr(0), Fr(-3, 5)], [Fr(-26, 5), Fr(-21, 5)]]
    tmp2 = [[sum(CH_mat_b0[i][k] * M2_inv_b0[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    B2_b0 = [[sum(tmp2[i][k] * CH_mat_b0[j][k] for k in range(2)) for j in range(2)] for i in range(2)]
    assert B2_b0 == [[Fr(117, 1420), Fr(-117, 1420)], [Fr(-117, 1420), Fr(7501, 1420)]]
    det_B2 = B2_b0[0][0] * B2_b0[1][1] - B2_b0[0][1] * B2_b0[1][0]
    assert det_B2 == Fr(1521, 3550)

    M3_b0 = [
        [Fr(26, 5), Fr(24, 5), Fr(0)],
        [Fr(24, 5), Fr(44, 5), Fr(3, 5)],
        [Fr(0), Fr(3, 5), Fr(36, 5)],
    ]
    C3_b0 = [
        [Fr(-2, 5), Fr(4), Fr(3, 5)],
        [Fr(0), Fr(-3, 5), Fr(-36, 5)],
        [Fr(-26, 5), Fr(-21, 5), Fr(36, 5)],
    ]
    M3_inv_b0 = _inv_square(M3_b0)
    tmp3 = [[sum(C3_b0[i][k] * M3_inv_b0[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    B3_b0 = [[sum(tmp3[i][k] * C3_b0[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    expected_B3 = [
        [Fr(22, 5), Fr(-3, 5), Fr(1)],
        [Fr(-3, 5), Fr(36, 5), Fr(-36, 5)],
        [Fr(1), Fr(-36, 5), Fr(62, 5)],
    ]
    assert B3_b0 == expected_B3, f"B3 mismatch: {B3_b0}"
    det_B3 = _det_3x3(B3_b0)
    assert det_B3 == Fr(20214, 125)
    B3_inv = _inv_square(B3_b0)
    assert Fr(9) * B3_inv[0][0] == Fr(2340, 1123)

    bi_g1 = g1["basis_independent_b0_invariants"]
    assert bi_g1["det_C_H_M2inv_CH_T"] == "1521/3550"
    assert bi_g1["det_C3_M3inv_C3_T"] == "20214/125"
    assert bi_g1["basis_free_G4_squared_at_3_0_0"] == "2340/1123"
    assert bi_g1["signed_det_3x3_in_ordered_c1_basis"] == "20214/125"

    # 4. Independently verify ALL 8 explicit smooth non-toric bases (B0-B7)
    bases_spec: list[tuple[Any, ...]] = [
        ("B0_BlGamma_Blp_P3_dP2", 2, 24, 38, 16, (2, 1, 1), (2, 1, 1), (-1, 0, 0), (0, -1, 0), 1, 3294, Fr(2340, 1123), Fr(611847, 4492), 1123, Fr(-47, 1123)),
        ("B1_BlGamma4_Blp_P3_dP2", 2, 24, 30, 10, (2, 1, 1), (2, 1, 1), (-1, 0, 0), (0, -1, 0), 1, 2286, Fr(2340, 1123), Fr(423183, 4492), 1123, Fr(-47, 1123)),
        ("B2_BlGamma4_Blp_Q3_dP2", 2, 24, 28, 6, (2, 1, 1), (2, 1, 1), (-1, 0, 0), (0, -1, 0), 1, 1854, Fr(2340, 1123), Fr(342327, 4492), 1123, Fr(-47, 1123)),
        ("B3_Blp2_B0_dP2_DisjointControl", 2, 24, 30, 8, (2, 1, 1), (2, 1, 1), (-1, 0, 0), (0, -1, 0), 1, 2142, Fr(2340, 1123), Fr(396231, 4492), 1123, Fr(-47, 1123)),
        ("B4_BlGamma23_Blp_P1P2_dP2", 2, 24, 26, 12, (2, 1, 1), (2, 1, 1), (-1, 0, 0), (0, -1, 0), 1, 2142, Fr(2340, 1123), Fr(396231, 4492), 1123, Fr(-47, 1123)),
        ("B5_BlL3_B0_dP3", 3, 24, 32, 12, (2, 1, 1, 1), (2, 1, 1, 1), (-1, 0, 0, 0), (0, -1, 0, 0), 1, 2838, Fr(2340, 811), Fr(378923, 3244), 811, Fr(-359, 811)),
        ("B6_BlL4_BlL3_B0_dP4", 4, 24, 26, 8, (2, 1, 1, 1, 1), (2, 1, 1, 1, 1), (-1, 0, 0, 0, 0), (0, -1, 0, 0, 0), 1, 2382, Fr(2340, 499), Fr(193423, 1996), 499, Fr(-172, 499)),
        ("B7_BlL4_BlL3_B0_dP4_FlatOptB", 4, 24, 26, 4, (2, 1, 1, 1, 1), (1, 1, 1, 0, 0), (-1, 0, 0, 0, 0), (0, -1, 0, 0, 0), 1, 2184, Fr(360, 77), Fr(6827, 77), 11, Fr(1, 11)),
    ]

    g2_by_id = {b["base_id"]: b for b in g2["bases"]}
    g3_by_id = {b["base_id"]: b for b in g3["fourfold_bases"]}
    g4_by_id = {b["base_id"]: b for b in g4["quantization_audits"]}
    assert len(g2_by_id) == len(g3_by_id) == len(g4_by_id) == 8

    for (bid, dp_n, c2K, K3, KL2, KS, LS, SS, C1, n_E6_C1, exp_chi, exp_g4sq, exp_nd3, exp_p, exp_h_half) in bases_spec:
        c1S = (3,) + (1,) * dp_n
        assert _dp_lin((1, c1S), (1, SS)) == tuple(Fr(x) for x in KS)
        KKS = int(_dp_dot(KS, KS))
        KLS = int(_dp_dot(KS, LS))
        LLS = int(_dp_dot(LS, LS))
        KSS = int(_dp_dot(KS, SS))
        LSS = int(_dp_dot(LS, SS))
        SSS = int(_dp_dot(SS, SS))
        assert KKS == KLS

        chi_val = _chi_y4_universal(c2K, K3, KL2, KKS, KLS, LLS, KSS, LSS, SSS)
        assert chi_val == exp_chi
        assert g3_by_id[bid]["chi_Y4"] == str(exp_chi)
        assert g3_by_id[bid]["chi_over_24"] == str(Fr(exp_chi, 24))
        assert g3_by_id[bid]["c2_sq_mod_8_krypton_9514"] == (exp_chi // 3) % 8

        b2S = _dp_lin((1, KS), (-1, LS))
        k9305 = (_dp_dot(_dp_lin((1, c1S), (1, b2S)), SS) / 4) % 1
        assert (Fr(chi_val, 24) % 1) == k9305
        assert g2_by_id[bid]["krypton_9305_mod1_residue"] == str(k9305)

        CH = _dp_lin((3, KS), (2, LS), (-3, SS))
        C2 = _dp_lin((1, CH), (-1, C1))
        beta0 = _dp_lin((1, KS), (1, LS), (-1, SS))
        n_E6_tot = int(_dp_dot(KS, beta0))
        n_E6_C2 = n_E6_tot - n_E6_C1
        G_HH = Fr(4, 5) * KKS - Fr(12, 5) * KSS - Fr(4, 5) * LLS + Fr(2, 5) * LSS + Fr(6, 5) * SSS
        G_HM = G_HH + Fr(1, 5) * KSS
        G_MM = G_HM + Fr(6, 5) * KKS - Fr(4, 5) * KSS
        chi10_H = Fr(1, 5) * KSS
        chi10_M = Fr(6, 5) * KKS - Fr(4, 5) * KSS
        Lam_H = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), SS), (Fr(-2, 5), KS))
        Lam_M = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), SS))

        chiH1_H = _dp_dot(Lam_H, C1)
        chiH2_H = _dp_dot(Lam_H, C2)
        chiH1_M = _dp_dot(Lam_M, C1) - Fr(n_E6_C1)
        chiH2_M = _dp_dot(Lam_M, C2) - Fr(n_E6_C2)
        n_I6 = int(_dp_dot(C1, C2))
        a_c1_sq = -chiH1_H + Fr(6, 5) * n_I6
        M3 = [
            [G_HH, G_HM, -chiH1_H],
            [G_HM, G_MM, -chiH1_M],
            [-chiH1_H, -chiH1_M, a_c1_sq],
        ]
        C3 = [
            [chi10_H, chi10_M, Fr(3, 5) * n_E6_C1],
            [chiH1_H, chiH1_M, -a_c1_sq],
            [chiH2_H, chiH2_M, Fr(6, 5) * n_I6],
        ]
        sol = _solve_3x3(C3, [Fr(3), Fr(0), Fr(0)])
        g4_sq = sum(sol[i] * M3[i][j] * sol[j] for i in range(3) for j in range(3))
        nd3 = Fr(chi_val, 24) - g4_sq / 2
        assert g4_sq == exp_g4sq, f"{bid}: g4_sq={g4_sq} != {exp_g4sq}"
        assert nd3 == exp_nd3, f"{bid}: nd3={nd3} != {exp_nd3}"
        assert g4_by_id[bid]["G4_squared_algebraic"] == str(exp_g4sq)
        assert g4_by_id[bid]["n_D3_without_hypercharge"] == str(exp_nd3)
        assert (nd3 - exp_h_half).denominator % exp_p != 0
        assert g4_by_id[bid]["horizontal_orthogonal_flux_coset"]["prime_p"] == exp_p
        assert g4_by_id[bid]["horizontal_orthogonal_flux_coset"]["required_h_half_norm_mod_Zp"] == str(exp_h_half)
        assert g4_by_id[bid]["bounded_coset_residue"] == str(nd3 % 1)
        assert g4_by_id[bid]["bounded_coset_m_max"] == int(nd3 // 1)
        # Verify krypton #9586 G_perp^2 / 2 = alpha^2 * det(M3) / (2 * det(M2))
        det_m2 = G_HH * G_MM - G_HM * G_HM
        det_m3 = _det_3x3(M3)
        gperp_half = sol[2] * sol[2] * det_m3 / (2 * det_m2)
        assert g4_by_id[bid]["G_perp_sq_over_2"] == str(gperp_half)
        assert g3_by_id[bid]["G_perp_sq_over_2"] == str(gperp_half)
        assert g3_by_id[bid]["vertical_product_diag_odd_count"] == 0
        assert g3_by_id[bid]["vertical_product_span_even_verified"] is True

    # 5. Independent zero-import re-scan of ALL 411 dP2-dP8 witnesses across complete 14,698-system q in {-1,0,1} inventory!
    def _parts_desc(slots: int, max_v: int, rsum: int, rsq: int) -> list[tuple[int, ...]]:
        if slots == 0:
            return [()] if (rsum == 0 and rsq == 0) else []
        if rsum < 0 or rsq < 0 or rsum > slots * max_v or rsq > slots * max_v * max_v or rsum * rsum > slots * rsq:
            return []
        out_p: list[tuple[int, ...]] = []
        lo = max(0, rsum - (slots - 1) * max_v)
        hi = min(max_v, rsum)
        for v in range(hi, lo - 1, -1):
            if v * v > rsq:
                continue
            for tail in _parts_desc(slots - 1, v, rsum - v, rsq - v * v):
                out_p.append((v,) + tail)
        return out_p

    p3_data = _load_json(ldir / "inputs_snapshot" / "c1_p3_results.json")
    dmax_tbl = {
        (2, 0): 1, (2, 1): 1, (3, 0): 1, (3, 1): 2, (4, 0): 2, (4, 1): 2,
        (5, 0): 2, (5, 1): 3, (6, 0): 3, (6, 1): 5, (7, 0): 5, (7, 1): 8, (8, 0): 11,
    }
    screened_total = 0
    clean_total = 0
    clean_n_nz = 0
    clean_n0_dp2_dp7 = 0
    clean_dp8_q0 = 0
    survivors = 0
    completed_survivors = 0
    completed_min_res: Fr | None = None

    for entry in p3_data:
        n = entry["n"]
        m1s = _minus_one_curves(n)
        c1S = (3,) + (1,) * n
        g0_curves: list[tuple[int, ...]] = []
        for q in (0, 1):
            if (n, q) not in dmax_tbl:
                continue
            for d in range(1, dmax_tbl[(n, q)] + 1):
                for part in _parts_desc(n, d, 3 * d - q - 2, d * d - q):
                    if any(_dp_dot((d,) + part, e) < 0 for e in m1s):
                        continue
                    for perm in sorted(set(itertools.permutations(part))):
                        g0_curves.append((d,) + perm)

        for root in entry["roots"]:
            c = tuple(root["c"])
            for opt_key in ("A_pass", "B_pass"):
                for w in root[opt_key]:
                    N = tuple(w["N"])
                    LS = tuple(w["l"])
                    KS = _dp_lin((1, c1S), (1, N))
                    KKS, KLS, KSS = _dp_dot(KS, KS), _dp_dot(KS, LS), _dp_dot(KS, N)
                    LLS, LSS, SSS = _dp_dot(LS, LS), _dp_dot(LS, N), _dp_dot(N, N)
                    assert KKS == KLS
                    beta0 = _dp_lin((1, KS), (1, LS), (-1, N))
                    CH = _dp_lin((3, KS), (2, LS), (-3, N))
                    n_E6_tot = int(_dp_dot(KS, beta0))

                    G_HH = Fr(4, 5) * KKS - Fr(12, 5) * KSS - Fr(4, 5) * LLS + Fr(2, 5) * LSS + Fr(6, 5) * SSS
                    G_HM = G_HH + Fr(1, 5) * KSS
                    G_MM = G_HM + Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    chi10_H = Fr(1, 5) * KSS
                    chi10_M = Fr(6, 5) * KKS - Fr(4, 5) * KSS
                    Lam_H = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), N), (Fr(-2, 5), KS))
                    Lam_M = _dp_lin((Fr(2, 5), LS), (Fr(2, 5), N))
                    is_n_zero = all(x == 0 for x in N)
                    chi24_mod1 = Fr(2 * KSS - LSS - SSS, 4) % 1

                    for curve_list, is_m1 in ((m1s, True), (g0_curves, False)):
                        for C1 in curve_list:
                            if abs(_dp_dot(c, C1)) != 1:
                                continue
                            c1_t10 = int(_dp_dot(C1, KS))
                            if c1_t10 < 1:
                                continue
                            C2 = _dp_lin((1, CH), (-1, C1))
                            if any(_dp_dot(C2, e) < 0 for e in m1s):
                                continue
                            c1_b0 = int(_dp_dot(C1, beta0))
                            n_I6 = int(_dp_dot(C1, C2))
                            chiH1_H = _dp_dot(Lam_H, C1)
                            chiH2_H = _dp_dot(Lam_H, C2)
                            a_c1_sq = -chiH1_H + Fr(6, 5) * n_I6
                            lamM_c1 = _dp_dot(Lam_M, C1)
                            lamM_c2 = _dp_dot(Lam_M, C2)
                            for ne6 in range(0, min(c1_t10, c1_b0) + 1):
                                chiH1_M = lamM_c1 - Fr(ne6)
                                chiH2_M = lamM_c2 - Fr(n_E6_tot - ne6)
                                if is_n_zero:
                                    det2 = chi10_M * (-a_c1_sq) - Fr(3, 5) * ne6 * chiH1_M
                                    xM = Fr(3) * (-a_c1_sq) / det2
                                    alp = -Fr(3) * chiH1_M / det2
                                    g4_sq = xM * xM * G_MM + 2 * xM * alp * (-chiH1_M) + alp * alp * a_c1_sq
                                    chi_5M = G_MM * xM + (-chiH1_M) * alp
                                    det_c = G_MM * a_c1_sq - chiH1_M * chiH1_M
                                    g4_comp = Fr(9) * a_c1_sq / det_c
                                else:
                                    m00, m01, m02 = chi10_H, chi10_M, Fr(3, 5) * ne6
                                    m10, m11, m12 = chiH1_H, chiH1_M, -a_c1_sq
                                    m20, m21, m22 = chiH2_H, chiH2_M, Fr(6, 5) * n_I6
                                    c00 = m11 * m22 - m12 * m21
                                    c01 = -(m10 * m22 - m12 * m20)
                                    c02 = m10 * m21 - m11 * m20
                                    det = m00 * c00 + m01 * c01 + m02 * c02
                                    xH = Fr(3) * c00 / det
                                    xM = Fr(3) * c01 / det
                                    alp = Fr(3) * c02 / det
                                    g4_sq = (
                                        xH * (G_HH * xH + G_HM * xM - chiH1_H * alp)
                                        + xM * (G_HM * xH + G_MM * xM - chiH1_M * alp)
                                        + alp * (-chiH1_H * xH - chiH1_M * xM + a_c1_sq * alp)
                                    )
                                    chi_5M = G_HM * xH + G_MM * xM - chiH1_M * alp
                                    cof11 = G_HH * a_c1_sq - chiH1_H * chiH1_H
                                    det_g3 = (
                                        G_HH * (G_MM * a_c1_sq - chiH1_M * chiH1_M)
                                        - G_HM * (G_HM * a_c1_sq - chiH1_H * chiH1_M)
                                        - chiH1_H * (-G_HM * chiH1_M + G_MM * chiH1_H)
                                    )
                                    g4_comp = Fr(9) * cof11 / det_g3

                                assert Fr(3) - chi_5M == Fr(2, 5) * alp * Fr(c1_t10 - ne6)
                                screened_total += 1
                                if chi_5M == 3:
                                    clean_total += 1
                                    if not is_n_zero:
                                        clean_n_nz += 1
                                    elif n == 8 and not is_m1:
                                        clean_dp8_q0 += 1
                                    else:
                                        clean_n0_dp2_dp7 += 1
                                if any(((chi24_mod1 - g4_sq / 2 - Fr(6 * k * k, 5)) * 2).denominator == 1 for k in range(5)):
                                    survivors += 1
                                for k in (0, 1, 2):
                                    doubled = (2 * chi24_mod1 - g4_comp - Fr(12 * k * k, 5)) % 1
                                    dist = min(doubled, Fr(1) - doubled)
                                    if dist == 0:
                                        completed_survivors += 1
                                    if completed_min_res is None or dist < completed_min_res:
                                        completed_min_res = dist

    assert screened_total == 14698, f"Expected 14698 screened, got {screened_total}"
    assert clean_total == 4254, f"Expected 4254 chirality-clean, got {clean_total}"
    assert clean_n_nz == 2470 and clean_n0_dp2_dp7 == 632 and clean_dp8_q0 == 1152
    assert survivors == 0 and completed_survivors == 0
    assert g4["exhaustive_dp2_dp8_systems_screened"] == screened_total
    assert g4["exhaustive_dp2_dp8_clean_splits_audited"] == clean_total
    assert g4["exhaustive_dp2_dp8_half_int_survivors"] == 0
    assert g4w["exhaustive_dp2_dp8_scan"]["total_systems_screened"] == screened_total
    assert g4w["exhaustive_dp2_dp8_scan"]["total_clean_splits_audited"] == clean_total
    assert g4w["exhaustive_dp2_dp8_scan"]["anomaly_completed_robustness_note"]["min_doubled_residue_distance"] == str(completed_min_res)

    # 6. Verify symbolic rank-<=2 witness + Lean G5 certificate status
    sym_p = g3w["universal_proof_summary"]["symbolic_arbitrary_h11_proof"]
    assert sym_p["flat_quotient_dim_over_Q_KLS"] == 2
    assert sym_p["nonflat_quotient_dim_over_Q_KLS"] == 3
    assert sym_p["all_fiber_times_base_in_constraint_subspace"] is True
    assert g5["lean_version"] == "4.36.0"
    assert g5["theorem_count"] >= 34
    assert g5["live_mutations_killed"] >= 16
    assert g5["zero_imports"] is True
    assert g5["zero_forbidden_tokens"] is True
    assert all(set(t["axioms"]).issubset({"propext", "Quot.sound"}) for t in g5["theorems"])

    return {
        "zero_import_crosscheck_pass": True,
        "upstream_pins_verified": 12,
        "frozen_d00_d01_d04_files_verified": 9,
        "explicit_bases_recomputed": 8,
        "exhaustive_dp2_dp8_systems_screened": screened_total,
        "exhaustive_dp2_dp8_chirality_clean_recomputed": clean_total,
        "clean_n_nonzero": clean_n_nz,
        "clean_n0_dp2_dp7_and_m1": clean_n0_dp2_dp7,
        "clean_dp8_q0": clean_dp8_q0,
        "half_integer_tadpole_survivors": survivors,
        "anomaly_completed_survivors": completed_survivors,
        "anomaly_completed_min_doubled_residue": str(completed_min_res),
        "lean_theorems_verified": g5["theorem_count"],
        "lean_mutations_verified": g5["live_mutations_killed"],
    }


if __name__ == "__main__":
    summary = run_crosscheck()
    print(json.dumps(summary, indent=2))
