"""Task C1: Exact Fraction B6b Flux-Basis Binding to B7/B2 Case I Primal Fans & Parity Transport.

Binds all 13 Case-I-compatible B6b (fcc57db5) KS_74_4_04 15-cone racetrack witnesses
explicitly to B7 (b56d3070) / B2 (836d600f) R11/R13/R27/R29/R69 primal fans, parity t=(1,1,1,1),
SL(4,Z) R11<->R13 involution T, index-2 bulk charge lattice, and fluxless-SO(8) FW census (#3331/#3385),
while preserving the S_max=12 vs S_max=13 completeness tiering (#3399).
"""
from __future__ import annotations

import hashlib
from fractions import Fraction
from pathlib import Path
from typing import Any

from verdict import dumps_strict_json, loads_strict_json

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
FLUX_TRANSPORT_REL = "wave25-voxel-ks74_4_04-flux-transport.json"
FLUX_TRANSPORT_SHA256 = "42166c41c3c4fc78303eae5ea95cf6e83a8d4549701607881b7401b51e68af1c"

CHAMBER_ID = "KS_74_4_04_alt_15cone"
CASE_I_WITNESS_INDICES: tuple[int, ...] = (8, 9, 12, 13, 17, 29, 38, 41, 49, 53, 54, 64, 65)


def _frac(x: Any) -> Fraction:
    return Fraction(str(x)) if isinstance(x, str) else Fraction(x)


def _matvec(M: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum((M[i][j] * v[j] for j in range(len(v))), Fraction(0)) for i in range(len(M))]


def _mat_T_vec(M: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum((M[i][j] * v[i] for i in range(len(M))), Fraction(0)) for j in range(len(M[0]))]


def _matmul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    return [
        [sum((A[i][k] * B[k][j] for k in range(len(B))), Fraction(0)) for j in range(len(B[0]))]
        for i in range(len(A))
    ]


def _transpose(A: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def _det4(m: list[list[Fraction]]) -> Fraction:
    def _det3(a: list[list[Fraction]]) -> Fraction:
        return (
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        )

    total = Fraction(0)
    for col in range(4):
        sub = [[m[r][c] for c in range(4) if c != col] for r in range(1, 4)]
        sign = Fraction(1) if col % 2 == 0 else Fraction(-1)
        total += sign * m[0][col] * _det3(sub)
    return total


def _inv4(m: list[list[Fraction]]) -> list[list[Fraction]]:
    aug = [list(m[r]) + [Fraction(1 if c == r else 0) for c in range(4)] for r in range(4)]
    for col in range(4):
        piv = next((r for r in range(col, 4) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular 4x4 matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for r in range(4):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [aug[r][c] - f * aug[col][c] for c in range(8)]
    return [row[4:] for row in aug]


def _load_pinned_scratch(relpath: str, expected_sha: str) -> Any:
    path = SCRATCH_ROOT / relpath
    raw_bytes = path.read_bytes()
    got_sha = hashlib.sha256(raw_bytes).hexdigest()
    if got_sha != expected_sha:
        raise ValueError(f"SHA mismatch for {relpath}: got {got_sha}, expected {expected_sha}")
    return loads_strict_json(raw_bytes.decode("utf-8"))


def run_task_c1(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    gate = loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    pins = gate["upstream_immutable_pins"]

    b6b = _load_pinned_scratch(pins["B6b_results_json"]["scratch_relpath"], pins["B6b_results_json"]["sha256"])
    b7h = _load_pinned_scratch(pins["B7_handoff_json"]["scratch_relpath"], pins["B7_handoff_json"]["sha256"])
    b7r = _load_pinned_scratch(pins["B7_results_json"]["scratch_relpath"], pins["B7_results_json"]["sha256"])
    b2c = _load_pinned_scratch(pins["B2_case1_crosswalk_json"]["scratch_relpath"], pins["B2_case1_crosswalk_json"]["sha256"])
    b1bm = _load_pinned_scratch(pins["B1b_case1_p2_marks_json"]["scratch_relpath"], pins["B1b_case1_p2_marks_json"]["sha256"])
    ft = _load_pinned_scratch(FLUX_TRANSPORT_REL, FLUX_TRANSPORT_SHA256)

    assert ft["source_input_sha256"]["results/b6b_results.json"] == pins["B6b_results_json"]["sha256"]
    assert ft["source_input_sha256"]["design_gate.json"] == pins["B6b_design_gate_json"]["sha256"]

    # 1. Verify basis_map P (det = -1) and exact B6b <-> flux-transport witness identity across all 13 rows
    P = [[_frac(x) for x in row] for row in ft["basis_map"]["P"]]
    assert _det4(P) == Fraction(-1)
    P_inv = _inv4(P)
    P_T = _transpose(P)

    b6b_map = {
        int(w["witness_index"]): w
        for w in b6b["witness_records"]
        if w["chamber_id"] == CHAMBER_ID
    }
    ft_map = {int(w["witness_index"]): w for w in ft["witnesses"]}
    assert tuple(sorted(ft_map)) == CASE_I_WITNESS_INDICES

    L_all = Fraction(40, 1)
    L_bulk = Fraction(157, 4)
    L_net = Fraction(73, 2)  # 40 - 7/2 (Case I SU(7)xSO(3) local quotient 11/4 + 3/4)

    bound_witnesses: list[dict[str, Any]] = []
    smax12_five_shell_count = 0
    smax12_s2_only_count = 0

    for idx in CASE_I_WITNESS_INDICES:
        bw = b6b_map[idx]
        fw = ft_map[idx]

        # Match M, K_pub, p in source basis
        M_src = [_frac(x) for x in bw["M"]]
        K_src = [_frac(x) for x in bw["K_pub"]]
        p_src = [_frac(x) for x in bw["p"]]
        assert M_src == [_frac(x) for x in fw["source"]["M"]]
        assert K_src == [_frac(x) for x in fw["source"]["K_pub"]]
        assert p_src == [_frac(x) for x in fw["source"]["p"]]

        # Verify exact basis transport to native 16-cone frame
        M_nat = [_frac(x) for x in fw["native"]["M"]]
        K_nat = [_frac(x) for x in fw["native"]["K_pub"]]
        p_nat = [_frac(x) for x in fw["native"]["p"]]
        assert _mat_T_vec(P, M_src) == M_nat
        assert _mat_T_vec(P, p_src) == p_nat
        assert _matvec(P_inv, K_src) == K_nat

        N_src = [[_frac(x) for x in row] for row in fw["source"]["N"]]
        N_nat = [[_frac(x) for x in row] for row in fw["native"]["N"]]
        assert _matmul(_matmul(P, N_nat), P_T) == N_src
        assert _matvec(N_src, p_src) == K_src
        assert _matvec(N_nat, p_nat) == K_nat
        assert sum(k * p for k, p in zip(K_src, p_src)) == Fraction(0)
        assert sum(k * p for k, p in zip(K_nat, p_nat)) == Fraction(0)

        Q_pfv = -Fraction(1, 2) * sum(m * k for m, k in zip(M_src, K_src))
        assert Q_pfv == _frac(bw["Q_PFV"]) == _frac(fw["Q"])
        assert Q_pfv == -Fraction(1, 2) * sum(m * k for m, k in zip(M_nat, K_nat))
        assert _frac(bw["L_budget"]) == L_all
        margin_vs_L_all = L_all - Q_pfv
        assert margin_vs_L_all == _frac(bw["margin"])
        margin = L_net - Q_pfv
        assert margin == margin_vs_L_all - Fraction(7, 2)
        assert margin > 0

        # Completeness tier preservation (#3399)
        lp_s2 = bool(bw["lp_complete_s2"])
        lp_multi_s12 = bool(bw["lp_complete_multi"])
        assert lp_s2 is True
        assert lp_multi_s12 == bool(fw["five_shell_lp_complete_at_frozen_degree"])
        if lp_multi_s12:
            smax12_five_shell_count += 1
            completeness_tier = "FIVE_SHELL_LP_COMPLETE_AT_SMAX_12"
        else:
            smax12_s2_only_count += 1
            completeness_tier = "S2_LP_COMPLETE_AT_SMAX_12_NEEDS_SMAX_13_REPLAY"

        ms = bw["multi_shell_li2"]
        bound_witnesses.append(
            {
                "witness_index": idx,
                "witness_id": f"{CHAMBER_ID}#w{idx}",
                "Q_PFV": str(Q_pfv),
                "margin_vs_L_all": str(margin_vs_L_all),
                "case_i_margin": str(margin),
                "M_source": [int(x) for x in bw["M"]],
                "K_pub_source": [int(x) for x in bw["K_pub"]],
                "p_source": list(bw["p"]),
                "M_native": [int(x) for x in fw["native"]["M"]],
                "K_pub_native": [int(x) for x in fw["native"]["K_pub"]],
                "p_native": list(fw["native"]["p"]),
                "det_N": int(fw["det_N"]),
                "completeness_tier": completeness_tier,
                "lp_complete_s2_at_smax12": lp_s2,
                "lp_complete_multi_at_smax12": lp_multi_s12,
                "g_s": float(ms["gs"]),
                "W0_abs_dkm": float(ms["w0_dkm"]),
                "has_weak_gs_small_w0_dkm": bool(ms["gs"] < 0.25 and ms["w0_dkm"] < 1e-4),
            }
        )

    assert smax12_five_shell_count == 11
    assert smax12_s2_only_count == 2

    # 2. Verify primal fan & R11<->R13 parity transport from B7 (b56d3070) and B2 (836d600f)
    marks_by_pr = {
        (m["polytope_id"], int(m["ray"])): m
        for m in b7h["certified_case_i_marks_summary"]
    }
    b1bm_by_pr: dict[tuple[str, int], set[str]] = {}
    for m in b1bm["case1_marks"]:
        b1bm_by_pr.setdefault((m["parent_polytope_id"], int(m["target_ray"])), set()).add(
            m["primal_fan_sha256"]
        )
    matched_b1b_fan_count = 0
    bound_fans: list[dict[str, Any]] = []
    for (pid, ray), m in sorted(marks_by_pr.items()):
        assert m["parity_t"] == [1, 1, 1, 1]
        assert m["s_is_o7"] is True
        assert m["o7_meeting_S"] == []
        assert m["o3_on_S"] == 0
        assert _frac(m["L_budget"]) == L_all
        assert _frac(m["L_bulk_after_O7_S_debit"]) == L_bulk
        in_b1b = m["primal_fan_sha256"] in b1bm_by_pr.get((pid, ray), set())
        if in_b1b:
            matched_b1b_fan_count += 1
        bound_fans.append(
            {
                "polytope_id": pid,
                "ray": ray,
                "star_verts": list(m["star_verts"]),
                "primal_fan_sha256": m["primal_fan_sha256"],
                "frst_cones": int(m["frst_cones"]),
                "parity_t": list(m["parity_t"]),
                "e3_condenser_count": int(m["e3_condenser_count"]),
                "so8_condenser_count": int(m["so8_condenser_count"]),
                "in_b1b_case1_p2_marks": in_b1b,
            }
        )
    assert len(bound_fans) == 8
    assert matched_b1b_fan_count == 6

    inv = b2c["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    T_mat = [[_frac(x) for x in row] for row in inv["dual_row_involution_T"]]
    assert _det4(T_mat) == Fraction(-1)
    assert _matmul(T_mat, T_mat) == [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    assert inv["parity_t_1111_in_N_mod2_preserved"] is True
    swaps = inv["key_case1_swaps"]
    assert swaps["R11_index"] == 11 and swaps["R11_image_index"] == 13
    assert swaps["R13_index"] == 13 and swaps["R13_image_index"] == 11
    assert swaps["R11_star_indices"] == [2, 5, 32] and swaps["R11_star_image_indices"] == [2, 7, 36]
    assert swaps["R13_star_indices"] == [2, 7, 36] and swaps["R13_star_image_indices"] == [2, 5, 32]
    perm = inv["primal_point_permutation_under_T"]
    assert perm[11] == 13 and perm[13] == 11
    assert [perm[i] for i in [2, 5, 32]] == [2, 7, 36]

    # Fluxless-SO(8) FW partition from B7 D07 (b56d3070) + #3331/#3385
    p4_tot = b7r["probes"]["P4"]["totals"]
    assert p4_tot["o7_fw_pass"] == "68/68"
    assert p4_tot["e3_fw_pass"] == "232/232"
    assert p4_tot["zero_chiral_E3_D7_pairs_under_Fcal_zero"] == 3712
    km = b7h["key_metrics"]
    assert km["p4_e3_unconditional_full_H2_zero_flux"] == "216/232"
    assert km["p4_e3_mod4_zero_flux_obstructed"] == "14/232"
    assert km["p4_e3_mod4_zero_deficit_open"] == "2/232"

    out = {
        "schema": "wave25_B8c_task_c1_flux_binding_v1",
        "chamber_id": CHAMBER_ID,
        "flux_transport_pin": {
            "relpath": FLUX_TRANSPORT_REL,
            "sha256": FLUX_TRANSPORT_SHA256,
            "det_P": -1,
        },
        "case_i_tadpole": {
            "L_all": "40",
            "L_bulk": "157/4",
            "L_net_su7xso3": "73/2",
        },
        "completeness_tier_summary": {
            "total_case_i_compatible_b6b_witnesses": len(bound_witnesses),
            "five_shell_lp_complete_at_smax12": smax12_five_shell_count,
            "s2_only_at_smax12_needs_smax13_replay": smax12_s2_only_count,
            "s2_only_indices": [12, 13],
        },
        "ks74_04_r11_r13_involution": {
            "det_T": -1,
            "T_squared_eq_I": True,
            "parity_t_1111_preserved": True,
            "swaps": ["R11 <-> R13", "[2, 5, 32] <-> [2, 7, 36]"],
        },
        "fluxless_so8_fw_census_summary": {
            "b7_d07_ambient_e3_fw_pass": p4_tot["e3_fw_pass"],
            "b7_d07_unconditional_full_H2_e3": km["p4_e3_unconditional_full_H2_zero_flux"],
            "b7_d07_mod4_obstructed_e3": km["p4_e3_mod4_zero_flux_obstructed"],
            "b7_d07_mod4_zero_deficit_open_e3": km["p4_e3_mod4_zero_deficit_open"],
            "fluxless_so8_neutral_ranks_after_3331_3385": {
                "KS_74_4_04_R11_R13": "55/58 E3 (70/73 incl 15 SO8)",
                "KS_74_4_05_R18_R20": "55/58 E3 (70/73 incl 15 SO8)",
                "KS_74_4_28_R69": "54/58 E3 (69/73 incl 15 SO8; shifted 58/58 excluded in fluxless D96 by I_10 #3331/#3385)",
            },
        },
        "bound_witnesses": bound_witnesses,
        "bound_primal_fans": bound_fans,
        "fan_binding_verified": True,
    }
    return out


if __name__ == "__main__":
    res_dir = LANE_DIR / "results"
    res_dir.mkdir(exist_ok=True)
    out = run_task_c1(LANE_DIR)
    (res_dir / "c1_flux_binding.json").write_text(dumps_strict_json(out), encoding="utf-8")
    print(
        "C1 OK:",
        out["completeness_tier_summary"],
        "| fans=",
        len(out["bound_primal_fans"]),
    )
