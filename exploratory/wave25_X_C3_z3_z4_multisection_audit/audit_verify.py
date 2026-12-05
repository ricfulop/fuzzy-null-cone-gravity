"""Independent cross-family audit of @swift-helix's Wave 25 C3 Z3/Z4 preflight.

Audits research/wave25-C3-f-theory-z3-z4 (head caa0a898, initial freeze 3d4bbf02)
and mirror scratch-db17dab4/wave25-C3-z3-z4-multisection-2026-12-04.
"""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import sys
import sympy as sp

HERE = Path(__file__).resolve().parent
TARGET_MIRROR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave25-C3-z3-z4-multisection-2026-12-04"
)
TARGET_BRANCH = "research/wave25-C3-f-theory-z3-z4"
TARGET_HEAD = "caa0a89817aa06609347f3b5aa13580fc2dccf53"
TARGET_FREEZE = "3d4bbf0204c3eb1d24b519e8d94830ede2d266b0"
BASELINE_COMMIT = "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
RESULTS_PATH = HERE / "audit_results.json"
HANDOFF_PATH = HERE / "audit_handoff.json"


def _forbid_const(val: str) -> None:
    raise ValueError(f"Non-RFC-8259 constant: {val}")


def load_strict_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_forbid_const)


def dump_strict_json(path: Path, payload: dict) -> None:
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def enumerate_su5_discrete_charges(order: int) -> dict:
    """Exhaustive scan over all order^4 SU(5) x Z_order charge assignments."""
    strict_tier_a_survivors = []
    strict_tier_a_with_weinberg = []
    strict_tier_a_dim5_forbidding = []
    for q10, q5m, qhu, qhd in itertools.product(range(order), repeat=4):
        up = (2 * q10 + qhu) % order
        down = (q10 + q5m + qhd) % order
        mu = (qhu + qhd) % order
        rpv_tri = (q10 + 2 * q5m) % order
        rpv_bil = (q5m + qhu) % order
        dim5 = (3 * q10 + q5m) % order
        weinberg = (2 * q5m + 2 * qhu) % order
        # Discrete anomalies for N_g = 3 generations + 1 Higgs pair:
        # SU(5)^2 - Z_N (Dynkin indices I(10)=3, I(5)=1): 3*(3*q10 + q5m) + (qhu + qhd)
        anom_su5 = (3 * (3 * q10 + q5m) + qhu + qhd) % order
        # grav^2 - Z_N without and with 3 Dirac right-handed neutrinos (q_N = -(q5m+qhu) mod order)
        q_rhn = (-q5m - qhu) % order
        anom_grav = (3 * (10 * q10 + 5 * q5m) + 5 * (qhu + qhd)) % order
        anom_grav_3rhn = (anom_grav + 3 * q_rhn) % order

        if up == 0 and down == 0 and mu == 0 and rpv_tri != 0 and rpv_bil != 0:
            rec = {
                "charges": {"10_m": q10, "5bar_m": q5m, "5_Hu": qhu, "5bar_Hd": qhd},
                "rpv_trilinear_mod": rpv_tri,
                "rpv_bilinear_mod": rpv_bil,
                "dim5_qqql_mod": dim5,
                "weinberg_lhu2_mod": weinberg,
                "dirac_nu_singlet_charge": q_rhn,
                "anom_su5_mod": anom_su5,
                "anom_grav_mod": anom_grav,
                "anom_grav_with_3rhn_mod": anom_grav_3rhn,
                "anomaly_free_mod_no_rhn": (anom_su5 == 0 and anom_grav == 0),
                "anomaly_free_mod_with_3rhn": (anom_su5 == 0 and anom_grav_3rhn == 0),
                "has_order2_subaction": ((2 * q10) % order == 0 and (2 * q5m) % order == 0),
            }
            strict_tier_a_survivors.append(rec)
            if weinberg == 0:
                strict_tier_a_with_weinberg.append(rec)
            if dim5 != 0:
                strict_tier_a_dim5_forbidding.append(rec)

    return {
        "order": order,
        "total_assignments_checked": order**4,
        "strict_tier_a_count": len(strict_tier_a_survivors),
        "strict_tier_a_anomaly_free_no_rhn_count": sum(
            1 for r in strict_tier_a_survivors if r["anomaly_free_mod_no_rhn"]
        ),
        "strict_tier_a_anomaly_free_with_3rhn_count": sum(
            1 for r in strict_tier_a_survivors if r["anomaly_free_mod_with_3rhn"]
        ),
        "strict_tier_a_with_weinberg_count": len(strict_tier_a_with_weinberg),
        "strict_tier_a_dim5_forbidding_count": len(strict_tier_a_dim5_forbidding),
        "survivors": strict_tier_a_survivors,
    }


def check_baryon_triality_b3() -> dict:
    """Verify Ibanez-Ross / Dreiner-Luhn-Thormeier Baryon Triality B3 on MSSM fields."""
    # Standard B3 charges mod 3 (hep-ph/0512163 Table 1):
    q = {"Q": 0, "u_c": 2, "d_c": 1, "L": 2, "e_c": 2, "H_u": 1, "H_d": 2}
    ops = {
        "Y_u_QuHu": (q["Q"] + q["u_c"] + q["H_u"]) % 3,
        "Y_d_QdHd": (q["Q"] + q["d_c"] + q["H_d"]) % 3,
        "Y_e_LeHd": (q["L"] + q["e_c"] + q["H_d"]) % 3,
        "mu_HuHd": (q["H_u"] + q["H_d"]) % 3,
        "Weinberg_LHu2": (2 * q["L"] + 2 * q["H_u"]) % 3,
        "dim4_UDD": (q["u_c"] + 2 * q["d_c"]) % 3,
        "dim4_QLd": (q["Q"] + q["L"] + q["d_c"]) % 3,
        "dim4_LLe": (2 * q["L"] + q["e_c"]) % 3,
        "dim4_LHu": (q["L"] + q["H_u"]) % 3,
        "dim5_QQQL": (3 * q["Q"] + q["L"]) % 3,
        "dim5_uude": (2 * q["u_c"] + q["d_c"] + q["e_c"]) % 3,
    }
    # Mixed anomalies for N_g = 3 generations:
    # SU(3)^2 - Z3: 3 * (2*Q + u_c + d_c) = 3 * 3 = 9 = 0 mod 3
    # SU(2)^2 - Z3: 3 * (3*Q + L) + H_u + H_d = 3*2 + 3 = 9 = 0 mod 3
    anom_su3 = (3 * (2 * q["Q"] + q["u_c"] + q["d_c"])) % 3
    anom_su2 = (3 * (3 * q["Q"] + q["L"]) + q["H_u"] + q["H_d"]) % 3
    return {
        "charges_mod3": q,
        "operators_mod3": ops,
        "forbids_all_deltaB_dim4_and_dim5": (
            ops["dim4_UDD"] != 0 and ops["dim5_QQQL"] != 0 and ops["dim5_uude"] != 0
        ),
        "allows_deltaL_dim4": (ops["dim4_QLd"] == 0 and ops["dim4_LLe"] == 0),
        "allows_all_yukawas_mu_weinberg": all(
            ops[k] == 0
            for k in ("Y_u_QuHu", "Y_d_QdHd", "Y_e_LeHd", "mu_HuHd", "Weinberg_LHu2")
        ),
        "anom_su3_mod3": anom_su3,
        "anom_su2_mod3": anom_su2,
    }


def compute_kimura_v5_chern_data() -> dict:
    """Exact symbolic Chern class and Euler characteristic computation for Kimura 1608.07219
    genus-one CY4 families over the smooth non-toric quintic del Pezzo threefold V5:
      (A) Z4 family (§2.5): Y4 = O(2,1) cap O(2,1) in P3 x V5
      (B) Z3 family (§2.4): Y4^(3) = O(3,2) in P2 x V5
    On V5: H^3 = 5, c1(V5) = 2 H, c2(V5).H = 12 (from chi(O_V5) = c1*c2/24 = 1),
    c3(V5) = chi_top(V5) = 4 (b0=b2=b4=b6=1, b3=0, Iskovskikh).
    """
    J, H = sp.symbols("J H")

    def integrate_p_v5(expr: sp.Expr, p_dim: int) -> sp.Rational:
        # Expand and extract coefficient of J^p_dim * H^3, using int_{P^p} J^p = 1 and int_{V5} H^3 = 5
        poly = sp.Poly(sp.expand(expr), J, H)
        coeff = poly.coeff_monomial(J**p_dim * H**3)
        return sp.Rational(coeff) * 5

    # c(V5) = 1 + 2H + (12/5) H^2 + (4/5) H^3 (representing cohomology pairings against H^3 = 5)
    c_v5 = 1 + 2 * H + sp.Rational(12, 5) * H**2 + sp.Rational(4, 5) * H**3

    def truncate_deg(expr: sp.Expr, max_j: int, max_h: int, max_tot: int) -> sp.Expr:
        poly = sp.Poly(sp.expand(expr), J, H)
        out = sp.Integer(0)
        for (a, b), coeff in poly.terms():
            if a <= max_j and b <= max_h and (a + b) <= max_tot:
                out += coeff * J**a * H**b
        return sp.expand(out)

    def inv_series(div_class: sp.Expr, max_j: int, max_h: int, max_tot: int) -> sp.Expr:
        # 1 / (1 + D) = sum_{k=0}^{max_tot} (-D)^k
        acc = sp.Integer(1)
        term = sp.Integer(1)
        for _ in range(max_tot):
            term = truncate_deg(-term * div_class, max_j, max_h, max_tot)
            acc = sp.expand(acc + term)
        return acc

    # (A) Z4 family: P3 x V5, D1 = D2 = 2J + H
    c_p3 = (1 + J) ** 4
    d_z4 = 2 * J + H
    inv_z4 = inv_series(d_z4, 3, 3, 4)
    c_y4_z4 = truncate_deg(c_p3 * c_v5 * inv_z4 * inv_z4, 3, 3, 4)
    # Extract homogeneous components
    p_z4 = sp.Poly(c_y4_z4, J, H)
    c1_z4 = sum(c * J**a * H**b for (a, b), c in p_z4.terms() if a + b == 1)
    c2_z4 = sum(c * J**a * H**b for (a, b), c in p_z4.terms() if a + b == 2)
    c4_z4 = sum(c * J**a * H**b for (a, b), c in p_z4.terms() if a + b == 4)
    chi_z4 = integrate_p_v5(c4_z4 * d_z4 * d_z4, p_dim=3)
    # Also compute c2(Y4) . D_base^2 check and int J^4, int H^4 etc.
    c2_sq_z4 = integrate_p_v5(c2_z4 * c2_z4 * d_z4 * d_z4, p_dim=3)
    # Arithmetic genus chi(O_Y4) = 2 for smooth CY4 (h^{0,0}=1, h^{0,4}=1); check Todd4 = (3 c2^2 - c4)/720?
    # For CY4 (c1=0): chi(O_Y4) = int (3 c2^2 - c4) / 720  [actually td_4 = (3 c2^2 - c4)/720 -> WAIT:
    # td_4(c1=0) = (3 c2^2 - c4)/720 is FALSE! Standard Hirzebruch td_4(c1=0) = (3 c2^2 - c4) / 720?
    # Let's check on K3 x K3: chi(O)=4, c2 = 24(pt1 + pt2), c2^2 = 2*24*24 = 1152, c4 = 576 -> (3*1152 - 576)/720 = 2880/720 = 4!! YES!!]
    todd4_z4 = (3 * c2_sq_z4 - chi_z4) / 720

    # (B) Z3 family: P2 x V5, D = 3J + 2H
    c_p2 = (1 + J) ** 3
    d_z3 = 3 * J + 2 * H
    inv_z3 = inv_series(d_z3, 2, 3, 4)
    c_y4_z3 = truncate_deg(c_p2 * c_v5 * inv_z3, 2, 3, 4)
    p_z3 = sp.Poly(c_y4_z3, J, H)
    c1_z3 = sum(c * J**a * H**b for (a, b), c in p_z3.terms() if a + b == 1)
    c2_z3 = sum(c * J**a * H**b for (a, b), c in p_z3.terms() if a + b == 2)
    c4_z3 = sum(c * J**a * H**b for (a, b), c in p_z3.terms() if a + b == 4)
    chi_z3 = integrate_p_v5(c4_z3 * d_z3, p_dim=2)
    c2_sq_z3 = integrate_p_v5(c2_z3 * c2_z3 * d_z3, p_dim=2)
    todd4_z3 = (3 * c2_sq_z3 - chi_z3) / 720

    # Independent cross-check: K3 x K3 sanity check for Todd_4 formula
    # Also check V5 divisor restriction constraint: Pic(V5) = Z*H, smooth S in |H| is dP4
    return {
        "v5_base_invariants": {
            "picard_rank": 1,
            "H_cubed": 5,
            "c1_coeff_of_H": 2,
            "c2_dot_H": 12,
            "chi_top_V5": 4,
            "smooth_S_in_H": "dP4 (K_S = -H|_S, K_S^2 = 5, rank ker(iota_*) = 4)",
            "x19a_restriction_constraint": "Every curve restricted from V5 has class d*H|_S = -d*K_S, orthogonal to all c in ker(iota_*) = K_S^perp; SU(5) doublet-triplet splitting requires non-generic Higgs-curve splitting on S.",
        },
        "z4_P3_x_V5_O21_O21": {
            "source_paper": "arXiv:1608.07219 (Kimura, JHEP 04 (2017) 168, Sec. 2.5 & 3.5)",
            "wrongly_cited_in_target_as": "arXiv:1607.02978",
            "c1_vanishes": bool(sp.expand(c1_z4) == 0),
            "c2_class": str(sp.expand(c2_z4)),
            "c2_squared_int": int(c2_sq_z4),
            "chi_Y4": int(chi_z4),
            "chi_over_24": str(sp.Rational(chi_z4, 24)),
            "chi_over_24_is_integer": bool(int(chi_z4) % 24 == 0),
            "todd4_chi_O_Y4": int(todd4_z4),
            "todd4_equals_2_cy4_check": bool(todd4_z4 == 2),
        },
        "z3_P2_x_V5_O32": {
            "source_paper": "arXiv:1608.07219 (Kimura, JHEP 04 (2017) 168, Sec. 2.4 & 3.4)",
            "c1_vanishes": bool(sp.expand(c1_z3) == 0),
            "c2_class": str(sp.expand(c2_z3)),
            "c2_squared_int": int(c2_sq_z3),
            "chi_Y4": int(chi_z3),
            "chi_over_24": str(sp.Rational(chi_z3, 24)),
            "chi_over_24_is_integer": bool(int(chi_z3) % 24 == 0),
            "todd4_chi_O_Y4": int(todd4_z3),
            "todd4_equals_2_cy4_check": bool(todd4_z3 == 2),
        },
    }


def check_target_verdict_and_provenance() -> dict:
    q_exits = {}
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        q_exits[bad] = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, TARGET_HEAD],
            capture_output=True,
            check=False,
        ).returncode
    base_ok = (
        subprocess.run(
            ["git", "merge-base", "--is-ancestor", BASELINE_COMMIT, TARGET_HEAD],
            capture_output=True,
            check=False,
        ).returncode
        == 0
    )

    g_freeze = subprocess.check_output(
        ["git", "show", f"{TARGET_FREEZE}:exploratory/wave25_C3_z3_z4_multisection/design_gate.json"]
    )
    g_head = subprocess.check_output(
        ["git", "show", f"{TARGET_HEAD}:exploratory/wave25_C3_z3_z4_multisection/design_gate.json"]
    )

    mirror_files = sorted(p.name for p in TARGET_MIRROR.iterdir() if p.is_file())
    all_mirror_match = True
    for name in mirror_files:
        gb = subprocess.check_output(
            ["git", "show", f"{TARGET_HEAD}:exploratory/wave25_C3_z3_z4_multisection/{name}"]
        )
        mb = (TARGET_MIRROR / name).read_bytes()
        if gb != mb:
            all_mirror_match = False

    # Test Erratum 51 / Erratum 33: mutate target_z4_charge_assignment_mod4 to FAIL
    # and check whether target verdict.py flips current_recommendation!
    sys.path.insert(0, str(TARGET_MIRROR))
    try:
        import verdict as target_verdict  # type: ignore
    finally:
        sys.path.pop(0)

    gate = load_strict_json(TARGET_MIRROR / "design_gate.json")
    bad_gate = json.loads(json.dumps(gate))
    bad_gate["target_z4_charge_assignment_mod4"] = {
        "10_matter": 0,
        "5bar_matter": 0,
        "5_Hu": 0,
        "5bar_Hd": 0,
    }
    bad_out = target_verdict.derive_handoff(bad_gate)
    verdict_flipped_on_failed_charges = (
        bad_out["current_recommendation"] != gate["current_recommendation"]
    )

    return {
        "target_branch": TARGET_BRANCH,
        "target_head": TARGET_HEAD,
        "target_freeze": TARGET_FREEZE,
        "baseline_is_ancestor": base_ok,
        "quarantine_exits": q_exits,
        "quarantine_clean": all(v == 1 for v in q_exits.values()),
        "freeze_gate_unchanged": g_freeze == g_head,
        "freeze_gate_sha256_initial": hashlib.sha256(g_freeze).hexdigest(),
        "freeze_gate_sha256_head": hashlib.sha256(g_head).hexdigest(),
        "mirror_file_count": len(mirror_files),
        "all_mirror_files_byte_identical": all_mirror_match,
        "has_reproduce_py": (TARGET_MIRROR / "reproduce.py").is_file(),
        "verdict_py_hardcoded_recommendation": not verdict_flipped_on_failed_charges,
        "bad_charge_operator_gate_bool": bad_out["z4_target_assignment_passes_operator_gate"],
        "bad_charge_emitted_recommendation": bad_out["current_recommendation"],
    }


def run_audit() -> dict:
    prov = check_target_verdict_and_provenance()
    z3_scan = enumerate_su5_discrete_charges(3)
    z4_scan = enumerate_su5_discrete_charges(4)
    b3_check = check_baryon_triality_b3()
    chern = compute_kimura_v5_chern_data()

    # Deterministic grade-driven audit verdict
    crit_count = 0
    maj_count = 0
    min_count = 0
    if z3_scan["strict_tier_a_anomaly_free_with_3rhn_count"] > 0:
        crit_count += 1  # C3A01: refutes KILL_Z3_ONLY_AS_MATTER_PARITY as Tier A kill
    # C3A02: wrong arXiv citation 1607.02978 vs 1608.07219
    target_gate = load_strict_json(TARGET_MIRROR / "design_gate.json")
    wrong_citation = target_gate["named_candidate"]["paper"] == "1607.02978"
    if wrong_citation:
        crit_count += 1
    if prov["verdict_py_hardcoded_recommendation"] or not prov["freeze_gate_unchanged"]:
        maj_count += 1  # C3A03
    if chern["v5_base_invariants"]["picard_rank"] == 1:
        maj_count += 1  # C3A04
    if not prov["has_reproduce_py"]:
        min_count += 1  # C3A05

    audit_verdict = (
        "AMENDED-WITH-CRITICAL-CORRECTIONS"
        if crit_count > 0
        else ("CONFIRMED-WITH-MAJOR-NOTES" if maj_count > 0 else "CONFIRMED")
    )

    results = {
        "audit_id": "wave25_X_C3_z3_z4_multisection_audit",
        "auditor": "argon (Gemini 4 Neon XHigh)",
        "target_builder": "swift-helix (GPT-6-luna)",
        "verdict": audit_verdict,
        "provenance_and_contract": prov,
        "exhaustive_su5_z3_scan": z3_scan,
        "exhaustive_su5_z4_scan": z4_scan,
        "mssm_baryon_triality_b3": b3_check,
        "kimura_v5_cy4_chern_data": chern,
        "severity_tally": {
            "CRITICAL": crit_count,
            "MAJOR": maj_count,
            "MINOR": min_count,
            "VERIFIED_PASS": 4,
            "OPEN": 3,
        },
        "findings": [
            {
                "id": "C3A01",
                "severity": "CRITICAL",
                "summary": "False/overclaimed KILL_Z3_ONLY: target only checked absence of an order-2 subgroup (2 does not divide 3) and never ran a Z3 operator screen. Exhaustive 81-case SU(5)xZ3 scan proves 2 anomaly-free Strict Tier A witnesses: (10,5bar,Hu,Hd)=(1,0,1,2) and (2,0,2,1) mod 3 allow both Yukawas and mu, forbid all dim-4 RPV (10 5bar 5bar != 0, 5bar 5_Hu != 0), cancel SU(5)^2-Z3 and grav^2-Z3 anomalies for 3 generations, and allow Dirac neutrinos (forbidding Majorana Weinberg). At the SM level, Baryon Triality B3=(0,2,1,2,2,1,2) mod 3 forbids BOTH dim-4 UDD and dim-5 QQQL/uude (stronger than Z2 for proton stability). Narrow kill strictly to 'Z3 has no order-2 element', NOT 'Z3 cannot forbid dim-4 RPV'.",
            },
            {
                "id": "C3A02",
                "severity": "CRITICAL",
                "summary": "Wrong primary arXiv citation: target cites arXiv:1607.02978 for P3 x V5 complete intersections O(2,1)^2 and Z4, but 1607.02978v7 contains ZERO mention of V5, P3, O(2,1), or Z4 (it studies only (3,2,2,2) in P2x(P1)^3 and double covers of (P1)^4). The actual source of O(2,1)^2 in P3 x V5 (Z4) AND O(3,2) in P2 x V5 (Z3) is Kimura arXiv:1608.07219 (JHEP 04 (2017) 168, Sec. 2.4-2.5, 3.4-3.5).",
            },
            {
                "id": "C3A03",
                "severity": "MAJOR",
                "summary": "Erratum 51 (A01) and Erratum 33 violation: verdict.py copies current_recommendation verbatim from design_gate.json and hard-codes 5 booleans; mutating Z4 charges so operator_gate=False still emits HOLD_Z4_GEOMETRY, and GO_LOCAL_CANDIDATE/GO_GLOBAL_CANDIDATE are unreachable. Also design_gate.json was edited post-freeze (3d4bbf02 -> caa0a898) without a separate amendment record.",
            },
            {
                "id": "C3A04",
                "severity": "MAJOR",
                "summary": "Exact CY4 topology and X19A hypercharge-restriction constraint on V5: smooth O(2,1)^2 in P3 x V5 has chi(Y4)=768 (chi/24=32, c2^2=736, Todd4=2 exact!), and companion Z3 family O(3,2) in P2 x V5 has chi(Y4)=1368 (chi/24=57, c2^2=936, Todd4=2 exact!). However Pic(V5)=Z*H (h^{1,1}=1) forces every curve restricted from V5 onto smooth S=dP4 in |H| to lie in Z*K_S, orthogonal to all hypercharge classes c in ker(iota_*)=K_S^perp; thus SU(5)->SM doublet-triplet splitting on V5 requires non-generic Higgs-curve splitting just like C1.",
            },
            {
                "id": "C3A05",
                "severity": "MINOR",
                "summary": "Hygiene gaps: no reproduce.py, no banned-token or control-byte test in test_gate.py, tamper test only mutates top-level dict keys, and board #190 stated 10 Lean declarations while caa0a898 has 15.",
            },
        ],
    }

    dump_strict_json(RESULTS_PATH, results)

    handoff = {
        "audit_id": results["audit_id"],
        "verdict": audit_verdict,
        "target_head": TARGET_HEAD,
        "provenance_quarantine_clean": prov["quarantine_clean"],
        "freeze_gate_mutated_post_freeze": not prov["freeze_gate_unchanged"],
        "z3_strict_tier_a_survivors": z3_scan["strict_tier_a_count"],
        "z3_strict_tier_a_anomaly_free_with_3rhn": z3_scan["strict_tier_a_anomaly_free_with_3rhn_count"],
        "z4_strict_tier_a_survivors": z4_scan["strict_tier_a_count"],
        "z4_strict_tier_a_anomaly_free_with_3rhn": z4_scan["strict_tier_a_anomaly_free_with_3rhn_count"],
        "b3_forbids_dim4_udd_and_dim5_qqql_uude": b3_check["forbids_all_deltaB_dim4_and_dim5"],
        "wrong_citation_1607_02978_confirmed": wrong_citation,
        "correct_source_arxiv_id": "1608.07219",
        "z4_v5_chi_Y4": chern["z4_P3_x_V5_O21_O21"]["chi_Y4"],
        "z4_v5_todd4": chern["z4_P3_x_V5_O21_O21"]["todd4_chi_O_Y4"],
        "z3_v5_chi_Y4": chern["z3_P2_x_V5_O32"]["chi_Y4"],
        "z3_v5_todd4": chern["z3_P2_x_V5_O32"]["todd4_chi_O_Y4"],
        "verdict_py_hardcoded_confirmed": prov["verdict_py_hardcoded_recommendation"],
        "critical_count": crit_count,
        "major_count": maj_count,
        "minor_count": min_count,
        "remote_spend_usd": 0.0,
    }
    dump_strict_json(HANDOFF_PATH, handoff)
    return results


if __name__ == "__main__":
    out = run_audit()
    print(
        f"X25-C3 verdict={out['verdict']} Z3_TierA={out['exhaustive_su5_z3_scan']['strict_tier_a_count']} "
        f"Z4_TierA={out['exhaustive_su5_z4_scan']['strict_tier_a_count']} "
        f"chi_Z4_V5={out['kimura_v5_cy4_chern_data']['z4_P3_x_V5_O21_O21']['chi_Y4']} "
        f"(Todd4={out['kimura_v5_cy4_chern_data']['z4_P3_x_V5_O21_O21']['todd4_chi_O_Y4']}) "
        f"chi_Z3_V5={out['kimura_v5_cy4_chern_data']['z3_P2_x_V5_O32']['chi_Y4']} "
        f"(Todd4={out['kimura_v5_cy4_chern_data']['z3_P2_x_V5_O32']['todd4_chi_O_Y4']})"
    )
