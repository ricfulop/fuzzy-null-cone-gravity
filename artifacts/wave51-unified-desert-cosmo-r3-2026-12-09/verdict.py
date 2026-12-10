"""Frozen Wave 51 Track 6 (R3) fail-closed reducer for unified C1a-N1 evidence.

Resolves every tamper weakness uncovered by the R2 cross-family audit:
  1. Recomputes SHA-256 of canonical parameters (rejects repeated replacement hashes).
  2. Recomputes SHA-256 of the 2-loop coverage manifest and Phi_1 state record.
  3. Requires exact 10-entry Q[i] Ward & squared-amplitude dictionary (all True).
  4. Cryptographically verifies Spark manifest entries against embedded grids & controls.
  5. Enforces full 5-field all-scale copositivity via Sylvester & Gershgorin checks on
     every box row (5 diagonals + 10 pairwise/angular portal lower bounds).
  6. Enforces self-consistent finite-temperature reheating (rejects unblocked vacuum
     S -> H H width whenever 2 m_H(T_reh) >= M_S) and distinct vacuum vs background
     inflationary cutoffs.
  7. Enforces single canonical CP phase across equilibrium and empty initial Phi_1,
     massive-gas g*_s(T_reh), 1- and 3-generation Delta N_eff <= 0.17, quark flavor
     consistency (direct Phi_{1,2} -> t_R == 0), crossing-average factor-of-2
     documentation, and a live sub-M_S AMD-01 scoring rung integrating out S.
"""
from __future__ import annotations

import hashlib
from itertools import product
import json
import math
from math import isclose, isfinite, pi, sqrt
from pathlib import Path
import re

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
FULL, PARTIAL, OBSTRUCTED, INVALID = GATE["verdicts"]
HEX64 = re.compile(r"[0-9a-f]{64}")

PAIR_INDEX = [
    (0, 1, "H_S"),
    (0, 2, "H_PQ"),
    (1, 2, "S_PQ"),
    (0, 3, "H_Phi1"),
    (1, 3, "S_Phi1"),
    (2, 3, "PQ_Phi1"),
    (0, 4, "H_Phi2"),
    (1, 4, "S_Phi2"),
    (2, 4, "PQ_Phi2"),
    (3, 4, "Phi1_Phi2"),
]


def number(value) -> bool:
    return type(value) in (float, int) and isfinite(value)


def eq(value, target) -> bool:
    return number(value) and value == target


def between(value, low: float, high: float) -> bool:
    return number(value) and low <= value <= high


def hex64(value) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def canonical_digest(value) -> str:
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def canonical_payload_bytes(value) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def _det(mat: list[list[float]]) -> float:
    """Exact Gaussian-elimination determinant for small symmetric matrices (size <= 5)."""
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1.0
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(a[r][i]))
        if abs(a[piv][i]) == 0.0:
            return 0.0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        diag = a[i][i]
        for r in range(i + 1, n):
            fac = a[r][i] / diag
            for c in range(i + 1, n):
                a[r][c] -= fac * a[i][c]
    prod = sign
    for i in range(n):
        prod *= a[i][i]
    return prod


def check_five_field_copositivity(diag5: list[float], portals10: dict[str, float]) -> dict:
    """Certify strict 5-field copositivity on the nonnegative orthant R_+^5.

    Quartic lower bound in squared radii r = (|H|^2, S^2/2, |P|^2, |Phi1|^2, |Phi2|^2):
      V(r) >= sum_i d_i r_i^2 + sum_{i<j} M_{ij} r_i r_j
           >= sum_i d_i r_i^2 + sum_{i<j} min(0, M_{ij}) r_i r_j = r^T A_neg r
    where (A_neg)_{ii} = d_i and (A_neg)_{ij} = min(0, M_{ij}) / 2 for i != j.
    If all 5 leading principal minors of A_neg are strictly positive (Sylvester's
    criterion), A_neg is positive definite on R^5 and hence strictly copositive on R_+^5.
    Also evaluates the scaled Gershgorin / orthant-dominance certificate.
    """
    if not isinstance(diag5, list) or len(diag5) != 5 or not all(number(x) for x in diag5):
        raise ValueError("invalid 5-field diagonal vector")
    if not isinstance(portals10, dict) or set(portals10.keys()) != set(GATE["quartic_portal_pairs"]):
        raise ValueError("invalid 10-portal dictionary")
    if not all(number(v) for v in portals10.values()):
        raise ValueError("non-finite portal coupling")

    if any(d <= 0.0 for d in diag5):
        return {
            "copositive": False,
            "sylvester_ok": False,
            "gershgorin_ok": False,
            "min_sylvester_minor": min(diag5),
            "gershgorin_ratio": -1.0,
            "copositivity_margin": min(diag5),
        }

    mat = [[0.0] * 5 for _ in range(5)]
    for i in range(5):
        mat[i][i] = float(diag5[i])
    row_sums = [0.0] * 5
    for i, j, key in PAIR_INDEX:
        mij = float(portals10[key])
        if mij < 0.0:
            half = 0.5 * mij
            mat[i][j] = half
            mat[j][i] = half
            scaled = abs(mij) / (2.0 * sqrt(diag5[i] * diag5[j]))
            row_sums[i] += scaled
            row_sums[j] += scaled

    minors = [_det([row[:k] for row in mat[:k]]) for k in range(1, 6)]
    min_minor = min(minors)
    sylvester_ok = all(m > 0.0 for m in minors)
    gersh_ratio = 1.0 - max(row_sums)
    gersh_ok = gersh_ratio > 0.0
    margin = gersh_ratio * (min(diag5) if gersh_ratio >= 0.0 else max(diag5))
    return {
        "copositive": bool(sylvester_ok and gersh_ok),
        "sylvester_ok": sylvester_ok,
        "gershgorin_ok": gersh_ok,
        "min_sylvester_minor": min_minor,
        "gershgorin_ratio": gersh_ratio,
        "copositivity_margin": margin,
    }


def evaluate_grid(rows: list[dict], extent: int, species_ceiling: float, expected_r_qd: float) -> int:
    if not isinstance(rows, list):
        raise ValueError("grid must be a list")
    expected = set(product(range(-extent, extent + 1), repeat=3))
    seen = {tuple(row["offsets"]) for row in rows}
    if len(rows) != len(expected) or seen != expected:
        raise ValueError("incomplete or duplicate grid")
    passed = 0
    for row in rows:
        req = (
            "M_U", "M_D", "M_Q",
            "min_lambda_H", "min_lambda_S", "min_lambda_PQ",
            "min_lambda_Phi1", "min_lambda_Phi2",
            "min_copositivity_margin", "min_gershgorin_ratio", "min_sylvester_minor",
            "max_alpha", "max_yukawa_squared", "max_abs_lambda",
            "inverse_alpha_residual",
        )
        if not all(number(row.get(k)) for k in req):
            continue
        diag_env = [
            row["min_lambda_H"],
            row["min_lambda_S"],
            row["min_lambda_PQ"],
            row["min_lambda_Phi1"],
            row["min_lambda_Phi2"],
        ]
        env_cert = check_five_field_copositivity(diag_env, row["min_portals_10"])
        worst_cert = check_five_field_copositivity(
            row["worst_knot_diagonal_5"], row["worst_knot_portals_10"]
        )
        ratio = row["M_Q"] / row["M_D"] if row["M_D"] > 0 else -1.0
        ok = (
            GATE["MU_floor_GeV"] < row["M_U"] < species_ceiling
            and row["M_D"] > 0 and row["M_Q"] > 0
            and isclose(ratio, expected_r_qd, rel_tol=1e-9, abs_tol=1e-12)
            and all(d > 0.0 for d in diag_env)
            and row["min_copositivity_margin"] > 0.0
            and row["min_gershgorin_ratio"] > 0.0
            and row["min_sylvester_minor"] > 0.0
            and env_cert["copositive"]
            and worst_cert["copositive"]
            and 0.0 <= row["max_alpha"] < GATE["alpha_limit"]
            and 0.0 <= row["max_yukawa_squared"] < GATE["perturbative_limit"]
            and 0.0 <= row["max_abs_lambda"] < GATE["perturbative_limit"]
            and 0.0 <= row["inverse_alpha_residual"] <= GATE["inv_alpha_residual_max"]
        )
        if ok:
            passed += 1
    return passed


def _solver_match(a, b, scale: float) -> bool:
    return (
        all(number(x) for x in (a, b, scale))
        and scale > 0.0
        and abs(a - b) <= scale * GATE["relative_solver_tolerance"]
    )


def check_kinetic_scenario(block, expected_fraction: float, expected_z: float, canonical_sin_delta: float) -> bool:
    if not isinstance(block, dict):
        return False
    radau = block.get("Radau")
    lsoda = block.get("LSODA")
    if not isinstance(radau, dict) or not isinstance(lsoda, dict):
        return False
    z_init = block.get("z_initial")
    frac = block.get("initial_doublet_fraction")
    sin_d = block.get("sin_delta")
    if not (
        number(z_init) and 0.0 < z_init < 1.0
        and isclose(z_init, expected_z, rel_tol=1e-6, abs_tol=1e-12)
        and number(frac) and isclose(frac, expected_fraction, rel_tol=0.0, abs_tol=1e-12)
        and number(sin_d) and 0.0 < sin_d < 1.0
    ):
        return False
    # Strict single-phase binding: reject dual-phase fitting as schema/integrity violation
    if not isclose(sin_d, canonical_sin_delta, rel_tol=0.0, abs_tol=1e-15):
        raise ValueError("distinct CP phases fitted across initial conditions")

    eta_r = radau.get("eta_B")
    eta_l = lsoda.get("eta_B")
    eta_target = GATE["eta_B"]
    eta_1sig = GATE["eta_B_1sigma"]
    eta_ok = (
        _solver_match(eta_r, eta_l, eta_target)
        and abs(eta_r - eta_target) <= eta_1sig
        and abs(eta_l - eta_target) <= eta_1sig
    )
    neff_r = radau.get("Delta_N_eff")
    neff_l = lsoda.get("Delta_N_eff")
    neff_ok = (
        between(neff_r, *GATE["Neff_1gen_range"])
        and neff_r <= GATE["Neff_max"]
        and _solver_match(neff_r, neff_l, neff_r)
    )
    return eta_ok and neff_ok


def _verify_spark_manifest(manifest, model_hash: str, rge: dict) -> None:
    if not isinstance(manifest, dict):
        raise ValueError("missing spark_manifest")
    if manifest.get("parameter_sha256") != model_hash:
        raise ValueError("spark_manifest parameter_sha256 mismatch")
    if manifest.get("host") != GATE["spark_host"]:
        raise ValueError("unexpected Spark host")
    if not (eq(manifest.get("paid_usd"), 0) and number(manifest.get("workers"))
            and 1 <= manifest["workers"] <= GATE["spark_max_workers"]):
        raise ValueError("invalid Spark spend or worker count")
    if not (number(manifest.get("peak_sampled_tree_RSS_KiB"))
            and 0 < manifest["peak_sampled_tree_RSS_KiB"] < GATE["spark_rss_limit_KiB"]):
        raise ValueError("Spark RSS guardrail violated")
    if not (number(manifest.get("MemAvailable_KiB"))
            and manifest["MemAvailable_KiB"] >= GATE["spark_min_mem_available_KiB"]):
        raise ValueError("Spark MemAvailable guardrail violated")
    if not (number(manifest.get("gzip_archive_bytes"))
            and 0 < manifest["gzip_archive_bytes"] < GATE["spark_max_gzip_bytes"]):
        raise ValueError("Spark snapshot size limit violated")

    files = manifest.get("files")
    if not isinstance(files, dict) or set(files.keys()) != set(GATE["required_spark_files"]):
        raise ValueError("missing or unexpected Spark manifest entries")

    expected_payloads = {
        "spark_boxes.json": {
            "parameter_sha256": model_hash,
            "2": rge["grids"]["2"],
            "3": rge["grids"]["3"],
        },
        "spark_controls.json": rge["controls"],
    }
    for fname, obj in expected_payloads.items():
        meta = files[fname]
        if not isinstance(meta, dict):
            raise ValueError(f"invalid Spark file entry: {fname}")
        sha = meta.get("sha256")
        nbytes = meta.get("bytes")
        chunks = meta.get("chunks")
        if not (hex64(sha) and type(nbytes) is int and nbytes > 0 and type(chunks) is int and chunks > 0):
            raise ValueError(f"malformed Spark file metadata: {fname}")
        raw = canonical_payload_bytes(obj)
        if hashlib.sha256(raw).hexdigest() != sha or len(raw) != nbytes:
            raise ValueError(f"tampered Spark manifest digest/size for {fname}")


def _verify_reheating_consistency(reheating: dict, wall: dict, params: dict) -> bool:
    if not isinstance(reheating, dict):
        raise ValueError("missing cosmology.reheating block")
    method = reheating.get("method")
    if not isinstance(method, str) or not method.strip() or method == "vacuum_1to2_width":
        raise ValueError("invalid reheating method")
    req = (
        "T_reh_GeV", "T_max_GeV", "T_c_Z2_GeV", "T_unblock_1to2_GeV",
        "T_reh_naive_vacuum_1to2_GeV", "m_H_thermal_at_Treh_GeV",
        "two_mH_over_MS_at_Treh", "on_shell_1to2_rate_at_Treh_GeV",
        "landau_damping_rate_at_Treh_GeV", "preheating_rate_at_Treh_GeV",
        "scattering_2to2_rate_at_Treh_GeV", "H_at_Treh_GeV",
        "gstar_rho_at_Treh", "gstar_s_at_Treh",
    )
    if not all(number(reheating.get(k)) for k in req):
        raise ValueError("missing or non-finite reheating field")
    blocked_flag = reheating.get("on_shell_1to2_blocked_at_Treh")
    if type(blocked_flag) is not bool:
        raise ValueError("on_shell_1to2_blocked_at_Treh must be bool")

    t_reh = float(reheating["T_reh_GeV"])
    m_s = float(params["M_S"])
    ls = float(params["lambda_S"])
    c_cub = float(params["mu_3"])
    d_odd = float(params["mu_HS"])
    dlh = float(params["delta_lambda_H_reference"])
    if not (t_reh > 0.0 and m_s > 0.0 and ls > 0.0 and dlh > 0.0):
        raise ValueError("non-positive reheating parameter")
    if not isclose(wall["T_reh"], t_reh, rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError("wall.T_reh mismatches reheating.T_reh_GeV")

    # Recompute naive zero-T vacuum S -> H H width and T_reh_vac directly from parameters
    lhs = sqrt(4.0 * ls * dlh)
    v_true = (-c_cub / 2.0 - sqrt((c_cub / 2.0) ** 2 + 8.0 * ls * m_s * m_s)) / (4.0 * ls)
    kap_h = lhs * v_true + d_odd
    gamma_vac = kap_h * kap_h / (8.0 * pi * m_s)
    g_rho = float(reheating["gstar_rho_at_Treh"])
    if g_rho <= 0.0:
        raise ValueError("invalid gstar_rho_at_Treh")
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho / 90.0))
    if not isclose(reheating["T_reh_naive_vacuum_1to2_GeV"], t_reh_vac, rel_tol=2e-2, abs_tol=0.0):
        raise ValueError("T_reh_naive_vacuum_1to2_GeV inconsistent with parameters")

    # Verify thermal Higgs mass floor (unavoidable electroweak gauge thermal mass)
    m_h_th = float(reheating["m_H_thermal_at_Treh_GeV"])
    if m_h_th < GATE["thermal_higgs_mass_gauge_floor_over_T"] * t_reh:
        raise ValueError("unphysically small Higgs thermal mass at T_reh")
    ratio_2mh_ms = 2.0 * m_h_th / m_s
    if not isclose(reheating["two_mH_over_MS_at_Treh"], ratio_2mh_ms, rel_tol=1e-6, abs_tol=1e-12):
        raise ValueError("two_mH_over_MS_at_Treh arithmetic mismatch")

    # Core thermal-blocking guard: NEVER allow unblocked vacuum S -> H H width when 2 m_H(T) >= M_S
    if ratio_2mh_ms >= 1.0:
        if blocked_flag is not True:
            raise ValueError("thermal blocking flag false while 2 m_H(T_reh) >= M_S")
        if reheating["on_shell_1to2_rate_at_Treh_GeV"] != 0.0:
            raise ValueError("nonzero on-shell S -> H H rate while thermally blocked")
        if isclose(t_reh, t_reh_vac, rel_tol=2e-2, abs_tol=0.0):
            raise ValueError("unblocked vacuum-width T_reh substituted despite thermal blocking")
        open_rate = (
            float(reheating["landau_damping_rate_at_Treh_GeV"])
            + float(reheating["preheating_rate_at_Treh_GeV"])
            + float(reheating["scattering_2to2_rate_at_Treh_GeV"])
        )
        if open_rate < 0.5 * float(reheating["H_at_Treh_GeV"]):
            return False
    else:
        if blocked_flag is not False:
            raise ValueError("thermal blocking flag true while 2 m_H(T_reh) < M_S")
        total_rate = (
            float(reheating["on_shell_1to2_rate_at_Treh_GeV"])
            + float(reheating["landau_damping_rate_at_Treh_GeV"])
            + float(reheating["preheating_rate_at_Treh_GeV"])
            + float(reheating["scattering_2to2_rate_at_Treh_GeV"])
        )
        if total_rate < 0.5 * float(reheating["H_at_Treh_GeV"]):
            return False

    ms_scan = reheating.get("M_S_scan")
    if not isinstance(ms_scan, list) or len(ms_scan) < 4:
        raise ValueError("missing M_S_scan in reheating")
    if max(float(row["M_S_GeV"]) for row in ms_scan) < 5.0e8:
        raise ValueError("M_S_scan must span up to >= 5e8 GeV")
    return True


def reduce(evidence) -> dict:
    try:
        return _reduce(evidence)
    except (TypeError, ValueError, KeyError, OverflowError, AttributeError, ZeroDivisionError):
        return {"verdict": INVALID}


def _reduce(evidence: dict) -> dict:
    if not isinstance(evidence, dict):
        raise ValueError("evidence must be dict")
    if evidence["schema"] != GATE["schema"] or evidence["model"] != GATE["model"]:
        raise ValueError("wrong schema or model")

    params = evidence["parameters"]
    if not isinstance(params, dict):
        raise ValueError("missing parameters dict")
    computed_hash = canonical_digest(params)
    model_hash = evidence["parameter_sha256"]
    if not hex64(model_hash) or model_hash != computed_hash:
        raise ValueError("parameter_sha256 does not match canonical parameters digest")

    blocks = [evidence[k] for k in ("rge", "cosmology", "kinetics", "eft")]
    if any(not isinstance(b, dict) or b.get("parameter_sha256") != computed_hash for b in blocks):
        raise ValueError("cross-model or tampered block fingerprint")
    rge, cosmo, kinetic, eft = blocks

    # Spark manifest cryptographic binding
    _verify_spark_manifest(evidence.get("spark_manifest"), computed_hash, rge)

    # Species ceilings in BOTH W48 and W49-CINF normalizations
    anchors = GATE["Lambda_sp_anchors"]
    exp_w48 = anchors["W48"] * sqrt(anchors["base_W"] / GATE["W"])
    exp_cinf = anchors["W49_CINF"] * sqrt(anchors["base_W"] / GATE["W"])
    sp_w48 = rge["Lambda_sp_W48"]
    sp_cinf = rge["Lambda_sp_Cinf"]
    if not (number(sp_w48) and number(sp_cinf)
            and isclose(sp_w48, exp_w48, rel_tol=1e-6)
            and isclose(sp_cinf, exp_cinf, rel_tol=1e-6)):
        raise ValueError("species ceiling mismatch")
    tight_species = min(sp_w48, sp_cinf)

    # Cross-check shared mass scales against parameters
    m_s = rge["M_S"]
    m_d = rge["M_D"]
    m_q = rge["M_Q"]
    m_pq = rge["M_PQ_radial"]
    m_phi1 = rge["M_Phi1"]
    m_phi2 = rge["M_Phi2"]
    if not all(number(x) and x > 0 for x in (m_s, m_d, m_q, m_pq, m_phi1, m_phi2)):
        raise ValueError("invalid physical masses")
    if not (
        isclose(m_s, float(params["M_S"]), rel_tol=1e-12)
        and isclose(m_phi1, float(params["M_Phi1"]), rel_tol=1e-12)
        and isclose(m_phi2, float(params["M_Phi2"]), rel_tol=1e-12)
        and isclose(rge["fa_GeV"], float(params["f_a"]), rel_tol=1e-12)
        and isclose(m_q / m_d, float(params["r_QD"]), rel_tol=1e-9)
    ):
        raise ValueError("rge mass parameters mismatch canonical parameters dict")

    r_qd = m_q / m_d
    mass_hierarchy_ok = (
        between(r_qd, *GATE["r_QD_range"])
        and m_s < min(m_d, m_q) <= max(m_d, m_q) < min(m_pq, m_phi1)
        and between(m_phi1, *GATE["M_Phi1_window_GeV"])
        and between(m_phi2 / m_phi1, *GATE["M_Phi2_over_M_Phi1_range"])
    )

    # Grids: verify nested consistency + full 5-field copositivity on every single row
    rows_2 = rge["grids"]["2"]
    rows_3 = rge["grids"]["3"]
    counts = {
        2: evaluate_grid(rows_2, 2, tight_species, r_qd),
        3: evaluate_grid(rows_3, 3, tight_species, r_qd),
    }
    map_3 = {tuple(row["offsets"]): row for row in rows_3}
    if any(map_3[tuple(row["offsets"])] != row for row in rows_2):
        raise ValueError("nested box mismatch")

    # Verify degenerate r_QD = 1.0 control cube completeness (27 rows)
    deg_cube = rge["controls"].get("degenerate_rQD1_cube")
    if not isinstance(deg_cube, list) or len(deg_cube) != 27:
        raise ValueError("degenerate r_QD=1 control cube must have 27 rows")
    expected_deg = set(product((-3, 0, 3), repeat=3))
    if {tuple(r["offsets"]) for r in deg_cube} != expected_deg:
        raise ValueError("degenerate r_QD=1 cube offsets incomplete")
    deg_pass = sum(
        1 for r in deg_cube
        if number(r.get("M_U")) and GATE["MU_floor_GeV"] < r["M_U"] < tight_species
    )

    # Complete 2-loop RGE coverage manifest + recomputed SHA-256 binding
    loops = rge["beta_orders"]
    cov_manifest = rge["two_loop_coverage_manifest"]
    if not isinstance(cov_manifest, dict):
        raise ValueError("missing two_loop_coverage_manifest")
    if rge.get("two_loop_coverage_sha256") != canonical_digest(cov_manifest):
        raise ValueError("invented or mismatched two_loop_coverage_sha256")
    if (
        cov_manifest.get("beta_orders") != loops
        or not eq(cov_manifest.get("state_count"), GATE["required_state_count"])
        or not eq(cov_manifest.get("dim4_count"), GATE["required_dim4_count"])
        or not eq(cov_manifest.get("quartic_count"), GATE["required_quartic_count"])
        or set(cov_manifest.get("oracle_phases_checked", [])) != set(GATE["required_oracle_phases"])
        or not (number(cov_manifest.get("oracle_max_err"))
                and 0.0 <= cov_manifest["oracle_max_err"] <= GATE["oracle_max_err_limit"])
    ):
        raise ValueError("incomplete 2-loop coverage manifest")

    portal = rge["generated_portal"]
    thresh = rge["finite_threshold_matching"]
    portal_ok = (
        isinstance(portal, dict)
        and number(portal.get("beta_lambda_HPQ_fermion_det"))
        and number(portal.get("expected_minus_12_ypq2_yd12_over_16pi2"))
        and portal["beta_lambda_HPQ_fermion_det"] < 0
        and isclose(
            portal["beta_lambda_HPQ_fermion_det"],
            portal["expected_minus_12_ypq2_yd12_over_16pi2"],
            rel_tol=1e-9, abs_tol=1e-30,
        )
    )
    thresh_ok = (
        isinstance(thresh, dict)
        and all(number(thresh.get(k)) for k in (
            "delta_lambda_H_tree", "delta_lambda_H_1loop",
            "delta_mH2_1loop", "delta_mS2_1loop", "delta_tS_1loop",
        ))
        and abs(thresh["delta_lambda_H_1loop"]) > 0
        and abs(thresh["delta_mS2_1loop"]) > 0
    )
    full_running = (
        set(loops) == set(GATE["required_two_loop_sectors"])
        and all(eq(order, 2) for order in loops.values())
        and portal_ok
        and thresh_ok
    )

    spectrum_ok = (
        all(eq(rge[key], GATE[key]) for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "N_DW"))
        and rge["PQ"] == GATE["PQ"]
        and rge["E_over_N"] == GATE["E_over_N"]
        and eq(rge["additional_colored_multiplets"], 0)
    )

    axion = cosmo["axion"]
    relic_ok = (
        eq(axion["angle_min"], 0)
        and isclose(axion["angle_max"], GATE["perturbative_limit"] / 4.0, rel_tol=1e-12)
        and between(axion["Omega_h2"], 0.1176, 0.1224)
        and len(axion["scan"]) >= 3
        and axion["scan"][0]["fa_GeV"] <= 1e11
        and axion["scan"][-1]["fa_GeV"] >= 2.5e11
    )

    decay = rge["decay"]
    vl_decay_ok = (
        all(number(decay.get(k)) for k in (
            "y_mix", "y_lo", "y_hi", "margin_lo", "margin_hi", "tau_max_s", "fcnc_ratio"
        ))
        and 0 < decay["y_mix"] < decay["y_lo"] < decay["y_hi"] <= decay["y_lo"] + 1e-5
        and decay["margin_lo"] > 0 >= decay["margin_hi"]
        and 0 < decay["tau_max_s"] < 0.1
        and 0 <= decay["fcnc_ratio"] < 1
    )

    wall = cosmo["wall"]
    wall_keys = ("Delta_V", "T_ann", "T_dom", "T_reh", "tau_S", "pta_ratio_max", "cmb_ratio")
    wall_safe = (
        all(number(wall.get(k)) for k in wall_keys)
        and wall["Delta_V"] > 0
        and wall["T_ann"] > max(0.1, 10.0 * wall["T_dom"])
        and 0 < wall["tau_S"] < 0.1
        and 0 <= wall["pta_ratio_max"] < 1
        and 0 <= wall["cmb_ratio"] < 1
    )
    reheating_ok = _verify_reheating_consistency(cosmo["reheating"], wall, params)
    thermal_phi1_window = number(wall.get("T_reh")) and m_phi1 < wall["T_reh"]

    r1 = (
        full_running and spectrum_ok and mass_hierarchy_ok and thermal_phi1_window
        and counts == {2: 125, 3: 343} and relic_ok and vl_decay_ok
    )

    # Pillar R2: Inflation with distinct vacuum & background cutoffs + PQ restoration + finite-T reheating
    inf = cosmo["inflation"]
    xi_s = float(params["xi_S"])
    exp_vac_cut = GATE["MP_GeV"] / xi_s
    vac_cut = inf["Lambda_uni_vac_GeV"]
    bg_cut = inf["Lambda_uni_bg_GeV"]
    if not (number(vac_cut) and number(bg_cut) and number(inf.get("s_star_MP")) and inf["s_star_MP"] > 0):
        raise ValueError("missing distinct inflation cutoffs or s_star_MP")
    if not isclose(vac_cut, exp_vac_cut, rel_tol=1e-5):
        raise ValueError("Lambda_uni_vac_GeV mismatches M_P / xi_S")
    if not (bg_cut > vac_cut * 1.01):
        raise ValueError("Lambda_uni_bg_GeV collapsed onto vacuum cutoff")

    pq_restoration_ok = (
        number(axion.get("H_star_over_2pi_GeV"))
        and axion["H_star_over_2pi_GeV"] > GATE["fa_GeV"]
    )
    inflation_window = (
        eq(inf["N_star"], GATE["inflation_N"])
        and between(inf["ns"], *GATE["ns_range"])
        and number(inf["r"]) and 0 <= inf["r"] < GATE["r_max"]
        and number(inf["As"]) and abs(inf["As"] - GATE["As_target"]) <= GATE["As_2sigma"]
        and between(inf["beta_iso"], 0, GATE["inflation_beta_iso_max"])
        and number(rge["M_U"])
        and vac_cut > max(sp_w48, sp_cinf, rge["M_U"])
        and number(inf.get("mu_3_at_pivot_GeV")) and number(inf.get("mu_HS_at_pivot_GeV"))
    )
    r2 = (
        full_running and counts[2] == 125 and wall_safe and reheating_ok
        and inflation_window and pq_restoration_ok and thermal_phi1_window
    )

    # Pillar R3: Single canonical CP phase, massive g*_s(T_reh), 1-gen and 3-gen Delta N_eff <= 0.17
    phi1_state = rge["phi1_state"]
    if not isinstance(phi1_state, dict):
        raise ValueError("missing rge.phi1_state")
    computed_phi1_sha = canonical_digest(phi1_state)
    if (
        rge.get("phi1_state_sha256") != computed_phi1_sha
        or kinetic.get("phi1_state_sha256") != computed_phi1_sha
    ):
        raise ValueError("phi1_state_sha256 mismatch")

    canonical_sin_delta = kinetic["canonical_sin_delta"]
    if not (number(canonical_sin_delta) and 0.0 < canonical_sin_delta < 1.0):
        raise ValueError("invalid canonical_sin_delta")

    z_reheat = m_phi1 / wall["T_reh"] if number(wall.get("T_reh")) and wall["T_reh"] > 0 else -1.0
    eq_ok = check_kinetic_scenario(kinetic.get("equilibrium_Phi1"), 1.0, z_reheat, canonical_sin_delta)
    empty_ok = check_kinetic_scenario(kinetic.get("empty_Phi1"), 0.0, z_reheat, canonical_sin_delta)

    gstar_s_ok = (
        number(kinetic.get("gstar_s_reheat"))
        and kinetic["gstar_s_reheat"] > GATE["gstar_s_min_with_Phi2"]
        and number(kinetic.get("gstar_rho_reheat"))
        and kinetic["gstar_rho_reheat"] > GATE["gstar_s_min_with_Phi2"]
    )
    gauge_therm_ok = (
        number(kinetic.get("phi1_gauge_relaxation_over_H"))
        and kinetic["phi1_gauge_relaxation_over_H"] >= GATE["phi1_gauge_relaxation_min_over_H"]
    )
    neff_3gen_ok = (
        number(kinetic.get("Delta_N_eff_3gen_distributed"))
        and 0.0 < kinetic["Delta_N_eff_3gen_distributed"] <= GATE["Neff_max"]
        and number(kinetic.get("Delta_N_eff_3gen_full_FD"))
        and 0.0 < kinetic["Delta_N_eff_3gen_full_FD"] <= GATE["Neff_max"]
    )
    r3 = (
        eq_ok and empty_ok and gstar_s_ok and gauge_therm_ok and neff_3gen_ok
        and kinetic.get("symmetry") == "Z3_lep"
        and number(kinetic.get("majorana_operator_charge_mod3"))
        and kinetic["majorana_operator_charge_mod3"] != 0
        and eq(kinetic.get("m_beta_beta"), 0)
    )

    # Pillar R4: Exact quark flavor consistency, 10 exact Q[i] Ward checks, crossing-average doc,
    # and live AMD-01 gate including sub_S rung below M_S
    rge_flavor = rge.get("phi_quark_yukawa_flavor")
    eft_phi_flavor = eft.get("phi_quark_yukawa_flavor")
    eft_probe_flavor = eft.get("probe_fermion_flavor")
    if (
        rge_flavor != GATE["phi_quark_yukawa_flavor"]
        or eft_phi_flavor != rge_flavor
        or eft_probe_flavor != GATE["probe_fermion_flavor"]
    ):
        raise ValueError("mismatched quark flavor labels between RGE and EFT")

    ward = eft.get("exact_ward_and_amplitude_checks")
    if (
        not isinstance(ward, dict)
        or set(ward.keys()) != set(GATE["required_ward_checks"])
        or not all(val is True for val in ward.values())
    ):
        raise ValueError("missing, invented, or false exact Ward/amplitude check")

    conv = eft.get("crossing_average_convention")
    if (
        not isinstance(conv, dict)
        or not eq(conv.get("summed_forward_moment_over_crossing_avg"), 2)
        or not eq(conv.get("c_R2F2_summed_over_avg"), 2)
        or not eq(conv.get("c_hpsi_summed_over_avg"), 2)
        or conv.get("unaveraged_2x_live_gate_all_admissible") is not True
    ):
        raise ValueError("missing or inconsistent crossing-average convention record")

    channels = eft["matching"]
    if set(channels) != set(GATE["wilson_channels"]):
        raise ValueError("wrong Wilson schema")
    expected_fields = set(GATE["heavy_fields"])
    derived_channels = {}
    for ch, row in channels.items():
        if not isinstance(row, dict):
            derived_channels[ch] = False
            continue
        terms = row.get("mass_terms")
        if (
            not number(row.get("shift"))
            or not isinstance(row.get("source"), str) or not row["source"].strip()
            or row.get("unit") != GATE["wilson_physical_units"][ch]
            or not isinstance(terms, list) or len(terms) != len(expected_fields)
        ):
            derived_channels[ch] = False
            continue
        seen_fields = set()
        term_sum = 0.0
        terms_ok = True
        for item in terms:
            if not (isinstance(item, dict) and item.get("field") in expected_fields
                    and number(item.get("mass_GeV")) and item["mass_GeV"] > 0
                    and number(item.get("shift"))):
                terms_ok = False
                break
            if (
                ch == "c_hpsi"
                and eft_probe_flavor != eft_phi_flavor
                and item["field"] in ("Phi1", "Phi2")
                and item["shift"] != 0.0
            ):
                raise ValueError("nonzero direct Phi_{1,2} vertex on mismatched top probe")
            seen_fields.add(item["field"])
            term_sum += item["shift"]
        derived_channels[ch] = (
            terms_ok
            and seen_fields == expected_fields
            and isclose(term_sum, row["shift"], rel_tol=1e-9, abs_tol=1e-100)
            and any(abs(item["shift"]) > 0 for item in terms)
        )
    all_7_derived = all(derived_channels.values())

    scores = eft["live_scores"]
    expected_scores = set(product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]))
    pairs = {(row["rung"], row["baseline"], row["unit"]): row for row in scores}
    if len(pairs) != len(scores) or not set(pairs) <= expected_scores:
        raise ValueError("duplicate or unexpected score")

    # Verify sub_S rung sits strictly below M_S and integrates out S
    for (rung, _base, _unit), row in pairs.items():
        if rung == "sub_S":
            sc = row.get("scale_GeV")
            integ = row.get("integrated_masses")
            if (
                not number(sc) or not (0.0 < sc < m_s)
                or not isinstance(integ, list)
                or "S" not in {item.get("field") for item in integ if isinstance(item, dict)}
            ):
                raise ValueError("sub_S rung must sit below M_S and integrate out S")

    controls = {(row["control"], row["unit"]): row["status"] for row in eft["controls"]}
    expected_controls = {(k, unit): v for k, v in GATE["controls"].items() for unit in GATE["units"]}
    live_ok = (
        eft["bounds_sha256"] == GATE["amd_bounds_sha256"]
        and set(pairs) == expected_scores
        and controls == expected_controls
        and all(row["status"] == "ADMISSIBLE" and number(row["coupled_margin"])
                and row["coupled_margin"] >= 0 for row in scores)
        and all(abs(pairs[rung, base, GATE["units"][0]]["coupled_margin"]
                    - pairs[rung, base, GATE["units"][1]]["coupled_margin"]) < 1e-7
                for rung, base in product(GATE["rungs"], GATE["wilson_bases"]))
    )
    r4 = all_7_derived and live_ok and eq(eft["c_hh"], 0) and eq(eft["c_R2"], 0)

    pillars = {"R1": bool(r1), "R2": bool(r2), "R3": bool(r3), "R4": bool(r4)}
    if all(pillars.values()):
        verdict = FULL
    elif full_running and all_7_derived and (
        counts != {2: 125, 3: 343}
        or not inflation_window
        or not wall_safe
        or not reheating_ok
        or not (eq_ok and empty_ok and gstar_s_ok and gauge_therm_ok and neff_3gen_ok)
        or not live_ok
    ):
        verdict = OBSTRUCTED
    else:
        verdict = PARTIAL

    return {
        "verdict": verdict,
        "pillars": pillars,
        "box_pass_counts": counts,
        "degenerate_rQD1_pass_count": deg_pass,
        "diagnostics": {
            "full_running": full_running,
            "portal_term": portal_ok,
            "finite_threshold_matching": thresh_ok,
            "spectrum": spectrum_ok,
            "mass_hierarchy": mass_hierarchy_ok,
            "thermal_phi1_window": thermal_phi1_window,
            "relic": relic_ok,
            "VL_decay": vl_decay_ok,
            "wall": wall_safe,
            "reheating_self_consistent": reheating_ok,
            "inflation": inflation_window,
            "pq_restoration_GH": pq_restoration_ok,
            "kinetics_equilibrium": eq_ok,
            "kinetics_empty": empty_ok,
            "massive_gstar_s": gstar_s_ok,
            "phi1_gauge_thermalization": gauge_therm_ok,
            "neff_3gen_bound": neff_3gen_ok,
            "all_7_wilson_derived": all_7_derived,
            "derived_channels": derived_channels,
            "live_EFT": live_ok,
        },
    }
