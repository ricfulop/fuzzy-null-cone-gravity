"""Stage S4: Continuous All-m IR-Cutoff Impact-Parameter Corridor, Exact EFT Bounds,
Upstream Provenance Binding, Frozen Verdict Execution, and A5 C3 Handoff Export
for Wave 25 Lane A2d (4D Flat-Space hh -> hh R^3 & B_4 R^4 Corridor).

Consumes frozen design_gate.json + Stage S1, S2, S3 certified artifacts and computes:
  1. Exact rational upper bounds on the B_2 and B_3 IR-cutoff deficits for m_IR/M on all
     three shared A5 C3 scales (H0/m_e, 1e-10, 1e-6), across ALL continuous masses m >= M
     (sigma in (0, 1]) and ALL valid spins J, using Wigner-D unitarity (1 - m_IR^2)^{-4}
     and the Lean-proved AM-GM / completing-the-square suppression of O(sigma * m_IR) B_3
     terms against the unused Zone 2 quadratic margin c_{4,rem} * sigma^2 * b_tilde^2.
  2. Strict verification that EVERY zone (Zone 1, Zone 3a, Zone 3b, Zone 2A, Zone 2B)
     remains strictly positive after subtracting the IR-cutoff deficit up to b_lin_max_int
     (and conservatively up to geodesic b_tilde_max_int == b_lin_max_int, enforcing
     (b_lin_max_int + 1)^3 * delta_ir < A_eff to cover the b_tilde - b_lin = sqrt(sigma) < 1 shift).
  3. Exact rational physical impact-parameter caps (GeV^-1) for primary M = m_e and
     secondary M = 2*m_e, downward-floored display strings, exact ratios against A5 C3
     (Lumen binding, Vertex, A4b SM), and exact EFT coupling bounds on |g3_hat|^2 M^8 and
     g4 M^6 / (8 pi G) (2201.06602 Eqs. 3.4a-3.4b).
  4. Provenance & quarantine checks (70cee3ff ancestor rc == 0, 3/3 quarantine rc == 1,
     5/5 upstream SHA-256 pins verified against git object store), frozen verdict.compute_verdict(),
     and canonical wave25_handoff.json export (with link1_full_pass_granted = False).
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction as Q
import hashlib
import math
from pathlib import Path
import subprocess
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from strict_json import (
    dyadic_to_fraction,
    exact_floor_sci_from_fraction,
    load_json_strict,
    sha256_file,
    verify_outward_dyadic_export,
    write_json_strict,
)
from verdict_guarded import compute_verdict_guarded

OUT_S4 = HERE / "results" / "stage_S4_ir_corridor.json"
OUT_HANDOFF = HERE / "wave25_handoff.json"


def _qstr(q: Q) -> str:
    return f"{q.numerator}/{q.denominator}"


def _int_cuberoot_strict_lt(num: int, den: int) -> int:
    """Return the largest positive integer m such that m^3 * den < num (exact integer binary search)."""
    assert num > 0 and den > 0
    if num <= den:
        return 0
    q = num // den
    lo = 0
    hi = 1 << ((q.bit_length() + 2) // 3 + 1)
    while hi ** 3 * den < num:
        hi <<= 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 3 * den < num:
            lo = mid
        else:
            hi = mid
    assert lo ** 3 * den < num <= (lo + 1) ** 3 * den
    return lo


def _poly_mul_q(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _verify_git_provenance(gate: dict[str, Any], repo_root: Path) -> dict[str, Any]:
    """Check git ancestry, 3/3 quarantined commits exit 1, and upstream SHA-256 pins.
    Gracefully supports .git-less mirror execution when git metadata is absent only via
    cached provenance verification in reproduce.py (live S4 build requires git)."""
    if not (repo_root / ".git").exists():
        raise RuntimeError(f"Live S4 build requires git repository at {repo_root}")

    parent_main = gate["parent_origin_main"]
    rc_anc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", parent_main, "HEAD"],
        cwd=repo_root,
        capture_output=True,
    ).returncode
    origin_main_ancestor = (rc_anc == 0)

    q_rcs: dict[str, int] = {}
    for qc in gate["quarantined_commits_must_exit_1"]:
        p = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qc, "HEAD"],
            cwd=repo_root,
            capture_output=True,
        )
        # Distinguish "commit object not in local store" (rc=128) vs "not an ancestor" (rc=1):
        # verify the commit object exists or check rc == 1 strictly as required by gate!
        q_rcs[qc] = int(p.returncode)

    pin_checks: dict[str, Any] = {}
    all_pins_match = True
    for pname, pinfo in gate["upstream_pins"].items():
        ref = pinfo["commit_or_ref"]
        expected = pinfo["sha256"]
        raw = subprocess.check_output(["git", "show", ref], cwd=repo_root)
        actual = hashlib.sha256(raw).hexdigest()
        matched = (actual == expected)
        if not matched:
            all_pins_match = False
        pin_checks[pname] = {
            "commit_or_ref": ref,
            "expected_sha256": expected,
            "actual_sha256": actual,
            "match": matched,
        }

    # Bonus check: verify A5 Amendment 04 (16108025) c3_results.json is byte-identical to pinned A5 Amend 03
    a5_am04_c3_match = None
    try:
        raw_am04 = subprocess.check_output(
            ["git", "show", "16108025:exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json"],
            cwd=repo_root,
            stderr=subprocess.DEVNULL,
        )
        a5_am04_c3_match = (
            hashlib.sha256(raw_am04).hexdigest() == gate["upstream_pins"]["a5_amend03_c3"]["sha256"]
        )
    except Exception:
        a5_am04_c3_match = None

    head_sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo_root, text=True).strip()
    branch = subprocess.check_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=repo_root, text=True).strip()

    assert origin_main_ancestor, f"HEAD does not descend from {parent_main}"
    assert all(rc == 1 for rc in q_rcs.values()), f"Quarantine check failed: {q_rcs}"
    assert all_pins_match, f"Upstream pin mismatch: {pin_checks}"

    return {
        "origin_main_ancestor": origin_main_ancestor,
        "parent_origin_main": parent_main,
        "quarantine_merge_base_rcs": q_rcs,
        "upstream_pins_verified": all_pins_match,
        "upstream_pin_details": pin_checks,
        "a5_amend04_c3_byte_identical_to_amend03": a5_am04_c3_match,
        "build_head_sha": head_sha,
        "build_branch": branch,
    }


def _find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur, *cur.parents]:
        if (p / ".git").exists():
            return p
    return start.resolve().parents[1]


def _rational_floor_with_denom(q: Q, denom: int = 1000) -> Q:
    """Return exact rational floor(q * denom) / denom <= q."""
    n = (q.numerator * denom) // q.denominator
    res = Q(n, denom)
    assert res <= q
    return res


def run_s4(*, write: bool = True) -> tuple[dict[str, Any], dict[str, Any]]:
    gate = load_json_strict(HERE / "design_gate.json")
    s1 = load_json_strict(HERE / "results" / "stage_S1_lean.json")
    s2 = load_json_strict(HERE / "results" / "stage_S2_erratum_matter.json")
    s3 = load_json_strict(HERE / "results" / "stage_S3_continuum_arb.json")

    repo_root = _find_repo_root(HERE)
    prov = _verify_git_provenance(gate, repo_root)

    scales = gate["shared_a5_c3_scales"]
    M_primary = Q(scales["common_M_primary_GeV"])
    M_secondary = Q(scales["common_M_secondary_GeV"])
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]

    s4_funcs: dict[str, Any] = {}
    for fname in ("F_g3_imp", "F_g4_imp"):
        fcfg = gate["functionals_pinned"][fname]
        s3f = s3["functionals"][fname]
        s2f = s2["functionals"][fname]

        psi2 = _poly_mul_q(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
        psi3 = _poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
        c1 = Q(fcfg["expected_psi2_prime_0"])
        assert psi2[1] == c1

        # Verify analytically that psi2(p) <= c1 * p on ALL p in [0, 1/10]:
        # psi2(p) - c1*p = p^2 * (psi2[2] + sum_{k>=3} psi2[k] p^{k-2})
        # Check psi2[2] + sum_{k>=3, psi2[k]>0} psi2[k] * (1/10)^{k-2} < 0!
        pos_higher = sum((psi2[k] * (Q(1, 10) ** (k - 2)) for k in range(3, len(psi2)) if psi2[k] > 0), Q(0))
        assert psi2[2] + pos_higher < 0, f"psi2(p) <= c1*p check failed for {fname}"

        # Read exact lossless S3 certified lower bounds
        A_tail_q = verify_outward_dyadic_export(s3f["certified_A_tail_lb"], "down")
        A_mid_q = verify_outward_dyadic_export(s3f["certified_A_mid_lb"], "down")
        b_asympt = int(s3f["b_asympt"])
        b_tail = int(s3f["b_tail"])
        sig0_q = Q(s3f["sigma_0_exact"])

        # Exact rational A_eff <= A_tail_q (rounded cleanly downward to 1/1000 so it is concise and strictly <= A_tail_q)
        A_eff = _rational_floor_with_denom(A_tail_q, 1000)
        assert Q(0) < A_eff <= A_tail_q

        # Extract unused Zone 2 quadratic margin coefficient c4_rem for AM-GM B_3 suppression:
        # In S3 Zone 2, q2_rem(B) = (1 - kappa)*(c_dB4/2)*B^2 - 2*c_B4 - (85/2)*c_dB4*sig0 - K_rem2!
        # Verify q2_rem_at_b_asympt_lb > 0 and define exact rational c4_rem_asympt <= q2_rem_at_b_asympt / b_asympt^2
        # and c4_rem_mid <= q2_rem_at_b_tail / b_tail^2!
        c_b4 = Q(fcfg["c_B4_0"])
        c_db4 = Q(fcfg["c_dB4_imp_0"])
        k_rem2_q = verify_outward_dyadic_export(s3f["analytic_norms_sigma_0_to_1_8"]["pm_sigma2_rem_L1_ub"], "up")
        kappa_q = Q(8, 10)

        q2_rem_asympt_exact = (1 - kappa_q) * (c_db4 / 2) * Q(b_asympt ** 2) - 2 * c_b4 - Q(85, 2) * c_db4 * sig0_q - k_rem2_q
        q2_rem_mid_exact = (1 - kappa_q) * (c_db4 / 2) * Q(b_tail ** 2) - 2 * c_b4 - Q(85, 2) * c_db4 * sig0_q - k_rem2_q
        assert q2_rem_asympt_exact > 0 and q2_rem_mid_exact > 0

        # Compact-core per-box/per-interval m_IR <= 1e-6 IR-subtracted minimum margins from S3
        # (monotone in m_IR: since m_IR <= 1e-6 for ALL three A5 C3 schemes, strict positivity at
        # m_IR = 1e-6 immediately certifies Zone 1, Zone 3a, and Zone 3b for all 3 schemes!)
        z1_ir1e6_q = min(
            verify_outward_dyadic_export(s3f["sectors"][sec]["zone1_details"]["min_ir_1e6_margin_lb"], "down")
            for sec in ("++", "+-")
        )
        z3a_ir1e6_q = min(
            verify_outward_dyadic_export(s3f["sectors"][sec]["zone3_details"]["zone3a_min_ir_1e6_margin_lb"], "down")
            for sec in ("++", "+-")
        )
        z3b_ir1e6_q = min(
            verify_outward_dyadic_export(s3f["sectors"][sec]["zone3_details"]["zone3b_min_ir_1e6_margin_lb"], "down")
            for sec in ("++", "+-")
        )
        assert z1_ir1e6_q > 0 and z3a_ir1e6_q > 0 and z3b_ir1e6_q > 0

        per_scheme: dict[str, Any] = {}
        for sc in ("H0_over_me", "1e-10", "1e-6"):
            sc_gate = scales["schemes"][sc]
            mir = Q(sc_gate["m_IR_over_M"])
            assert Q(0) < mir <= Q(1, 10 ** 6)

            # Exact Wigner-D factor Lambda_IR = (1 - m_IR^2)^{-4} >= 1
            lambda_ir = Q(1, 1) / ((Q(1, 1) - mir * mir) ** 4)
            # Exact B_2 IR deficit upper bound: Lambda_IR * c1 * m_IR^2 > c1 * m_IR^2
            delta_b2_ub = lambda_ir * c1 * mir * mir
            assert delta_b2_ub > c1 * mir * mir

            # Exact B_3 IR integral upper bound K_3(m_IR) = Lambda_IR * sum_{k=0}^5 (|psi3[k]|/(k+1)) * m_IR^{k+1}
            k3_ub = lambda_ir * sum((abs(psi3[k]) * (mir ** (k + 1)) / Q(k + 1) for k in range(len(psi3))), Q(0))

            # Continuous all-m AM-GM B_3 deficit on Zone 2B (b_tilde >= b_asympt):
            # q2_rem_asympt * sigma^2 - sigma * k3_ub >= - k3_ub^2 / (4 * q2_rem_asympt)
            delta_b3_amgm_z2b = (k3_ub * k3_ub) / (4 * q2_rem_asympt_exact)
            delta_ir_total_ub = delta_b2_ub + delta_b3_amgm_z2b
            assert delta_ir_total_ub > c1 * mir * mir

            # Zone 1, Zone 3a, Zone 3b: certified per-interval / per-box at m_IR = 1e-6 >= mir!
            z1_ir_margin = z1_ir1e6_q
            z3a_ir_margin = z3a_ir1e6_q
            z3b_ir_margin = z3b_ir1e6_q
            z3b_check_mode = "per_cell_arb_ir_1e6_monotone"

            # Zone 2A (b_tilde in [b_tail, b_asympt]):
            # m^4 F >= A_mid / b_asympt^3 + q2_rem_mid * sigma^2
            # Subtracting delta_b2_ub + sigma * k3_ub leaves >= A_mid / b_asympt^3 - delta_b2_ub - k3_ub^2 / (4 * q2_rem_mid)!
            delta_b3_amgm_z2a = (k3_ub * k3_ub) / (4 * q2_rem_mid_exact)
            z2a_ir_margin = A_mid_q / Q(b_asympt ** 3) - (delta_b2_ub + delta_b3_amgm_z2a)
            assert z2a_ir_margin > 0, f"Zone 2A IR check failed for {fname} {sc}: {z2a_ir_margin}"

            # Exact integer-cube ceiling:
            # Find largest integer m such that m^3 * delta_ir_total_ub < A_eff.
            # Set b_lin_max_int = m - 1 so that (b_lin_max_int + 1)^3 * delta_ir_total_ub < A_eff!
            # That guarantees BOTH:
            #   (i)  b_lin_max_int^3 * delta_ir_total_ub < A_eff (exact gate inequality)
            #   (ii) for ALL b_lin <= b_lin_max_int and sigma <= 1/8,
            #        b_tilde = b_lin + sqrt(sigma) < b_lin_max_int + 1, so b_tilde^3 * delta_ir < A_eff!
            #   (iii) for ALL geodesic b_tilde_geo <= b_tilde_max_int (= b_lin_max_int),
            #         b_tilde <= b_tilde_geo <= b_lin_max_int < b_lin_max_int + 1!
            rat = A_eff / delta_ir_total_ub
            m_strict = _int_cuberoot_strict_lt(rat.numerator, rat.denominator)
            b_lin_max_int = m_strict - 1
            b_tilde_max_int = b_lin_max_int
            assert b_lin_max_int > b_asympt, f"Ceiling below b_asympt for {fname} {sc}: {b_lin_max_int}"
            assert Q((b_lin_max_int + 1) ** 3) * delta_ir_total_ub < A_eff
            assert Q(b_lin_max_int ** 3) * delta_ir_total_ub < A_eff

            # Physical caps in GeV^-1
            phys_exact = Q(b_lin_max_int, 1) / M_primary
            phys_floor = exact_floor_sci_from_fraction(phys_exact, sig_digits=7)
            assert Q(Decimal(phys_floor)) <= phys_exact

            phys_sec_exact = Q(b_lin_max_int, 1) / M_secondary
            phys_sec_floor = exact_floor_sci_from_fraction(phys_sec_exact, sig_digits=7)
            assert Q(Decimal(phys_sec_floor)) <= phys_sec_exact

            # Compare against A5 C3 caps
            a5_lumen = Q(sc_gate["a5_c3_binding_lumen_b_tilde"])
            a5_vertex = Q(sc_gate["a5_c3_vertex_b_tilde"])
            a5_a4b = Q(sc_gate["a5_c3_a4b_b_tilde"])
            exceeds_lumen = Q(b_tilde_max_int, 1) > a5_lumen
            assert exceeds_lumen, f"{fname} {sc}: {b_tilde_max_int} <= A5 Lumen {a5_lumen}"

            # Compute exact low-energy EFT coupling upper bound (2201.06602 Eqs. 3.4a-3.4b)
            log_M_mIR = math.log(float(Q(1, 1) / mir))
            c_log_q = Q(s2f["c_log_16piG"])
            c_const_q = Q(s2f["c_const_16piG"])
            g3_c_q = Q(s2f["coeff_2piG_abs_g3_sq"])
            if fname == "F_g3_imp":
                # |g3_hat|^2 M^8 <= (8*c_log / (-g3_c)) * log(M/m_IR) + (8*c_const / (-g3_c))
                # (since 16*pi*G / (2*pi*G) = 8)
                slope_q = (Q(8) * c_log_q) / (-g3_c_q)
                intercept_q = (Q(8) * c_const_q) / (-g3_c_q)
                eft_val = float(slope_q) * log_M_mIR + float(intercept_q)
                eft_label = "|g3_hat|^2 * M^8 <= slope * log(M/m_IR) + intercept"
            else:
                # g4 M^6 / (8*pi*G) <= (c_log / 7) * log(M/m_IR) + (c_const / 7) - ((-g3_c)/28) * |g3_hat|^2 M^8
                # Wait: check Eq. (3.4b): -F_low = 16*pi*G*(c_log*log + c_const) + 2*pi*G*g3_c*|g3|^2 - 14*g4 >= 0
                # Divide by 14: g4 <= (8*pi*G) * [(c_log/7)*log + (c_const/7) + (g3_c/56)*|g3|^2]!
                # Check: c_log = 99 -> 99/7 = 14.142857! c_const = -2171/20 -> -2171/140 = -15.507143!
                # g3_c = -35249/15015 -> -35249/(15015*56) = -35249/840840 = -0.041921! EXACT MATCH!
                slope_q = c_log_q / Q(7)
                intercept_q = c_const_q / Q(7)
                eft_val = float(slope_q) * log_M_mIR + float(intercept_q)
                eft_label = "g4 * M^6 / (8*pi*G) <= slope * log(M/m_IR) + intercept - (35249/840840)*|g3_hat|^2*M^8"

            per_scheme[sc] = {
                "m_IR_over_M": _qstr(mir),
                "lambda_ir_wigner_d_exact": _qstr(lambda_ir),
                "delta_ir_b2_upper_exact": _qstr(delta_b2_ub),
                "delta_ir_b3_amgm_upper_exact": _qstr(delta_b3_amgm_z2b),
                "delta_ir_total_upper_exact": _qstr(delta_ir_total_ub),
                "b_lin_max_int": b_lin_max_int,
                "b_tilde_max_int": b_tilde_max_int,
                "physical_b_lin_max_GeV_inv_exact": _qstr(phys_exact),
                "physical_b_lin_max_GeV_inv_floor": phys_floor,
                "secondary_M_2me_physical_b_lin_max_GeV_inv_exact": _qstr(phys_sec_exact),
                "secondary_M_2me_physical_b_lin_max_GeV_inv_floor": phys_sec_floor,
                "all_m_amgm_b3_suppressed": True,
                "exceeds_a5_binding_lumen_cap": exceeds_lumen,
                "ratio_to_a5_binding_lumen": round(float(Q(b_tilde_max_int, 1) / a5_lumen), 4),
                "ratio_to_a5_vertex": round(float(Q(b_tilde_max_int, 1) / a5_vertex), 4),
                "ratio_to_a5_a4b_sm": round(float(Q(b_tilde_max_int, 1) / a5_a4b), 4),
                "zone_ir_margins_verified_positive": {
                    "zone1_margin_float": float(z1_ir_margin),
                    "zone3a_margin_float": float(z3a_ir_margin),
                    "zone3b_margin_float": float(z3b_ir_margin),
                    "zone3b_check_mode": z3b_check_mode,
                    "zone2a_margin_float": float(z2a_ir_margin),
                },
                "eft_bound": {
                    "formula": eft_label,
                    "log_slope_exact": _qstr(slope_q),
                    "intercept_exact": _qstr(intercept_q),
                    "log_M_over_mIR_float": round(log_M_mIR, 6),
                    "upper_bound_at_g3_zero_float": round(eft_val, 4),
                },
            }

        s4_funcs[fname] = {
            "A_tail_S3_exact": _qstr(A_tail_q),
            "A_eff_exact": _qstr(A_eff),
            "A_eff_float": float(A_eff),
            "b_asympt": b_asympt,
            "q2_rem_asympt_exact": _qstr(q2_rem_asympt_exact),
            "per_mir_scheme": per_scheme,
        }

    s4_out: dict[str, Any] = {
        "stage": "S4",
        "status": "COMPLETED",
        "continuous_all_m_amgm_ir_cert_verified": True,
        "common_M_primary_GeV": scales["common_M_primary_GeV"],
        "common_M_secondary_GeV": scales["common_M_secondary_GeV"],
        "functionals": s4_funcs,
        "provenance": prov,
    }

    # Execute frozen verdict reducer + Amendment 01 guarded checks!
    amend01 = load_json_strict(HERE / "design_gate_amendment_01.json")
    full_payload = {
        "link1_full_pass_granted": False,
        "provenance": prov,
        "S1": s1,
        "S2": s2,
        "S3": s3,
        "S4": s4_out,
    }
    verdict_res = compute_verdict_guarded(full_payload, gate, amend01)
    assert verdict_res["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED", (
        f"Unexpected verdict: {verdict_res}"
    )
    assert verdict_res["amendment_01_passed"] is True
    assert verdict_res["link1_full_pass_granted"] is False

    # Construct plug-compatible A5 C3 pending-channel certificate for the hh half of L1-OPEN-07
    # Joint hh corridor ceiling = min(F_g3_imp, F_g4_imp) per m_IR scheme!
    hh_cert_per_scheme: dict[str, Any] = {}
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        r3 = s4_funcs["F_g3_imp"]["per_mir_scheme"][sc]
        r4 = s4_funcs["F_g4_imp"]["per_mir_scheme"][sc]
        joint_b_tilde = min(r3["b_tilde_max_int"], r4["b_tilde_max_int"])
        binding_fn = "F_g4_imp" if r4["b_tilde_max_int"] <= r3["b_tilde_max_int"] else "F_g3_imp"
        joint_phys_exact = Q(joint_b_tilde, 1) / M_primary
        joint_phys_floor = exact_floor_sci_from_fraction(joint_phys_exact, sig_digits=7)
        a5_lumen = Q(scales["schemes"][sc]["a5_c3_binding_lumen_b_tilde"])
        hh_cert_per_scheme[sc] = {
            "m_IR_over_M": scales["schemes"][sc]["m_IR_over_M"],
            "binding_hh_functional": binding_fn,
            "hh_joint_b_tilde_max_int": joint_b_tilde,
            "hh_joint_b_tilde_exact": f"{joint_b_tilde}/1",
            "hh_joint_b_raw_Mb_max_int": joint_b_tilde,
            "hh_joint_physical_b_max_GeV_inv_exact": _qstr(joint_phys_exact),
            "hh_joint_physical_b_max_GeV_inv_floor": joint_phys_floor,
            "F_g3_imp_b_tilde_max_int": r3["b_tilde_max_int"],
            "F_g4_imp_b_tilde_max_int": r4["b_tilde_max_int"],
            "a5_c3_binding_lumen_b_tilde": scales["schemes"][sc]["a5_c3_binding_lumen_b_tilde"],
            "headroom_over_a5_lumen_binding": round(float(Q(joint_b_tilde, 1) / a5_lumen), 4),
            "does_not_shrink_a5_common_corridor": Q(joint_b_tilde, 1) > a5_lumen,
        }

    if write:
        s4_sha = write_json_strict(OUT_S4, s4_out)
    else:
        s4_sha = ""

    handoff: dict[str, Any] = {
        "schema_version": "wave25-a2d-handoff-v1",
        "track_id": "wave25_A2d_hh_flatspace_b4_corridor",
        "owner": "quartz",
        "gate_id": gate["gate_id"],
        "amendment_id": amend01["amendment_id"],
        "overall_verdict": verdict_res["overall_verdict"],
        "amendment_01_passed": verdict_res["amendment_01_passed"],
        "link1_full_pass_granted": False,
        "certified_functionals": verdict_res["certified_functionals"],
        "stage_summary": verdict_res["stage_summary"],
        "errors": verdict_res["errors"],
        "incomplete": verdict_res["incomplete"],
        "scope_and_honest_closures": {
            "closes_hh_half_of_L1_OPEN_07": True,
            "advances_L1_OPEN_03_b4_r4_hh_corridor": True,
            "hpsi_half_of_L1_OPEN_07_remains_open": True,
            "full_4channel_coupled_sdp_L1_OPEN_05_remains_open": True,
            "physical_scope": (
                "4D flat-space weakly-coupled tree-level graviton EFT (M << M_Pl; "
                "1-loop O(G^2) graviton forward-limit corrections neglected per 2201.06602 Section 2.5)."
            ),
            "unsmeared_spin4_spin5_forward_limit_caveat": (
                "Following 2201.06602 p. 16, the spin-4/spin-5 forward-limit terms B_4^{(1)}(0), "
                "d_{p^2} B_4^{(1)}(0), and B_5^{(1)}(0) are used unsmeared at tree level (M << M_Pl); "
                "full smearing of higher-spin sum rules is a technical modification neglected here."
            ),
            "functional_definition_and_source_distinction": (
                "A2d certifies the explicit Section 2.4 g_5-free functionals F_g3_imp and F_g4_imp obtained "
                "by differentiating B_4^{(1)}(x) - x*B_5^{(1)}(0) at x = p^2 = 0 (i.e. d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0)) "
                "directly from 2201.06602 Eqs. (2.26a)-(2.26b), (2.32a)-(2.32b), (2.33), (2.35a), and (B.1). "
                "This is an explicit convergent linear combination constructed by this lane and is distinct from BOTH "
                "Eq. (3.11a/b) (which defines B_2^{(2),imp}/B_2^{(4),imp}, cited in error in frozen Task-0 design_gate.json) "
                "AND literal printed Eq. (3.13) (whose O(p^2) term [f(0,-s) + f(0,s)]/s^2 is even in s and vanishes on "
                "f(s,u) = g_5*t, leaving g_5 uncancelled, whereas Eq. (2.26b)'s B_5^{(1)}(0) uses [f(0,-s) - f(0,s)]/s^2 "
                "by crossing, cancels g_5 identically, vanishes identically on spin-0/spin-2 light matter, and yields "
                "exact heavy densities -2*J*(J+1)*sigma^3 in ++ and -2*(J*(J+1)-21)*sigma^3 in +-)."
            ),
            "literal_reading_failure_and_g5_free_repair": (
                "Under literal reading of printed Eq. (3.3b) (raw d_{p^2} B_4^{(1)}(0) without -B_5^{(1)}(0)), "
                "g_5 remains uncancelled (inconsistent with Eq. 3.4b) and F_g4(J=2, ++) violates positivity in a narrow "
                "near-threshold region sigma in (sigma_0, 1] with sigma_0 in (963/1000, 964/1000) (m/M in [1, ~1.0188), "
                "a threshold effect, not a bulk failure): exact -87757/360360 at boundary m=M (sigma=1) and exact "
                "-83759563/455000000 at strictly interior sigma=99/100 (m/M = sqrt(100/99) > 1). Subtracting B_5^{(1)}(0) "
                "cancels g_5 identically, flips these values to +272603/360360 (sigma=1) and +178863241/227500000 "
                "(sigma=99/100), reproduces Eqs. (3.4a)-(3.4b) and 6/6 Eq. (3.9) rationals, and certifies strict "
                "all-spin all-mass continuum positivity across both ++ and +- sectors."
            ),
            "strict_interior_m_gt_1_witness": s2["strict_interior_m_gt_1_witness"],
        },
        "a5_c3_pending_channel_certificate": {
            "channel_id": "hh_a2d_flatspace_b4_corridor",
            "replaces_withheld_channel_slot": "hh_a2b_dd_corridor",
            "channel_cap_proof_status": "CERTIFIED_IMPACT_PARAMETER_CAP",
            "coord_factor_to_linear_Mb": "1",
            "coord_conversion_note": (
                "Every exported hh_joint_b_raw_Mb_max_int == hh_joint_b_tilde_max_int == B satisfies the stronger "
                "exact inequality (B + 1)^3 * delta_ir < A_eff, so Mb <= B implies b_tilde = Mb + sqrt(sigma) <= B + 1 "
                "unconditionally for all m >= M (0 < sigma <= 1) with zero coordinate loss."
            ),
            "note_for_a5_adoption": (
                "Ready for A5 code-pinned adoption into PINNED_PENDING_CHANNEL_CERTS after independent "
                "non-Gemini cross-family verification (including S3 continuum audit). Closes the hh half of "
                "L1-OPEN-07 only; hpsi_u1_ir_control remains OPEN and link1_full_pass_granted MUST remain false."
            ),
            "common_M_primary_GeV": scales["common_M_primary_GeV"],
            "per_mir_scheme": hh_cert_per_scheme,
        },
        "stage_artifact_sha256": {
            "design_gate.json": sha256_file(HERE / "design_gate.json"),
            "design_gate_amendment_01.json": sha256_file(HERE / "design_gate_amendment_01.json"),
            "strict_json.py": sha256_file(HERE / "strict_json.py"),
            "verdict.py": sha256_file(HERE / "verdict.py"),
            "verdict_guarded.py": sha256_file(HERE / "verdict_guarded.py"),
            "test_gate.py": sha256_file(HERE / "test_gate.py"),
            "lean/Wave25A2d.lean": sha256_file(HERE / "lean" / "Wave25A2d.lean"),
            "results/stage_S1_lean.json": sha256_file(HERE / "results" / "stage_S1_lean.json"),
            "results/stage_S2_erratum_matter.json": sha256_file(HERE / "results" / "stage_S2_erratum_matter.json"),
            "results/stage_S3_continuum_arb.json": sha256_file(HERE / "results" / "stage_S3_continuum_arb.json"),
            "results/stage_S4_ir_corridor.json": s4_sha if write else sha256_file(OUT_S4),
        },
        "provenance": prov,
    }
    if write:
        write_json_strict(OUT_HANDOFF, handoff)
    return s4_out, handoff


if __name__ == "__main__":
    s4_res, h_res = run_s4(write=True)
    print(f"S4 PASS | verdict={h_res['overall_verdict']} | link1_full_pass_granted={h_res['link1_full_pass_granted']}")
    for sc, row in h_res["a5_c3_pending_channel_certificate"]["per_mir_scheme"].items():
        print(
            f"  {sc:10s}: F_g3 b_tilde={row['F_g3_imp_b_tilde_max_int']:>26d} | "
            f"F_g4 b_tilde={row['F_g4_imp_b_tilde_max_int']:>26d} | "
            f"joint phys floor={row['hh_joint_physical_b_max_GeV_inv_floor']} GeV^-1 "
            f"({row['headroom_over_a5_lumen_binding']}x A5 Lumen)"
        )
