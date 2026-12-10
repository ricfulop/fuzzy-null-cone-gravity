"""Frozen Wave 51 Track 8 (R4) fail-closed reducer for unconditional C1a-N1 closure.

Directly defeats all 4 stronger tamper vectors from Wave 51 Track 7 plus all prior R3 tamper checks:
  1. Live EFT re-scoring inside verdict.py: directly imports and invokes the pinned immutable gate
     exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py (verifying BOUNDS_SHA256) on every
     stored Wilson coefficient payload (dimensionless and physical, 1x and 2x, including sub_S,
     plus all 8 negative controls) rather than trusting archived admissible flags.
  2. Reheating equality rate & positivity validation across EVERY coherence and fragmentation regime:
     asserts H_eq > 0, Gamma_total_eq > 0, G_22 > 0, rho_R_eq > 0, rho_S_eq > 0, exact Friedmann
     and radiation-density consistency, thermal Higgs mass blocking, and T_reh > M_Phi1 (z_reheat < 1)
     in ALL 9 regimes (including 100% immediate incoherent fragmentation and N=2/N=4 cutoffs).
  3. Field-by-field Phi_1 state cross-consistency: verifies exact numerical equality between the
     kinetic block's embedded Phi_1 state (m1, y_nu1, y_u1, g2, gY, m2, y_nu2, y_u2) and the
     canonical RGE Phi_1 state record AND verifies matching recomputed SHA-256 digests.
  4. Raw dense-oracle vector verification: recomputes maximum norm residuals directly from stored
     raw engine vs dense color-explicit oracle beta vectors across all 8 threshold phases,
     defeating forged zero residuals even with rehashed digests.
"""
from __future__ import annotations

from functools import lru_cache
import hashlib
import importlib.util
from itertools import product
import json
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

AMD_STATUS_MAP = {
    "REJECT_SINGLE_CHANNEL": "EXCLUDED",
    "REJECT_COUPLED_SDP": "EXCLUDED",
    "FAIL_CLOSED_INVALID": "INVALID",
    "ADMISSIBLE": "ADMISSIBLE",
}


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


def _find_pinned_amd01_dir() -> Path:
    here = Path(__file__).resolve()
    for anc in here.parents:
        cand = anc / "exploratory" / "wave43_w26_1r2_uv_gate_patch"
        if (cand / "uv_eft_gate.py").is_file() and (cand / "results" / "gate_bounds.json").is_file():
            return cand
    raise ValueError("pinned AMD-01 gate directory not found")


@lru_cache(maxsize=1)
def _load_pinned_amd01_gate():
    gate_dir = _find_pinned_amd01_dir()
    gate_py = gate_dir / "uv_eft_gate.py"
    bounds_json = gate_dir / "results" / "gate_bounds.json"
    raw_bounds_sha = hashlib.sha256(bounds_json.read_bytes()).hexdigest()
    if raw_bounds_sha != GATE["amd_bounds_sha256"]:
        raise ValueError("pinned gate_bounds.json SHA-256 mismatch on disk")
    spec = importlib.util.spec_from_file_location("pinned_amd01_uv_eft_gate_r4", gate_py)
    if spec is None or spec.loader is None:
        raise ValueError("failed to load pinned uv_eft_gate.py spec")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if getattr(mod, "BOUNDS_SHA256", None) != GATE["amd_bounds_sha256"]:
        raise ValueError("pinned uv_eft_gate.BOUNDS_SHA256 mismatch")
    bounds = mod.load_certified_bounds(gate_dir)
    if bounds.get("sha256") != GATE["amd_bounds_sha256"]:
        raise ValueError("loaded certified bounds SHA-256 mismatch")
    return mod, bounds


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
    """Certify strict 5-field copositivity on R_+^5 and global unit-sphere V_4 lower bound.

    Quartic lower bound in squared radii r = (|H|^2, S^2/2, |P|^2, |Phi1|^2, |Phi2|^2):
      V_4(phi) >= sum_i d_i r_i^2 + sum_{i<j} min(0, M_{ij}) r_i r_j = r^T A_neg r
    Certifies Sylvester's criterion (5 positive leading minors of A_neg), scaled Gershgorin
    orthant dominance, and the exact Cauchy-Schwarz global unit-sphere lower bound
    V_4(unit sphere) >= 1 / (4 sum_i 1 / b_i) where b_i = d_i - sum_{j!=i} |min(0, M_{ij})| / 2.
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
            "unit_sphere_V4_lower_bound": 0.25 * min(diag5),
            "unit_sphere_V4_upper_bound": 0.25 * min(diag5),
        }

    mat = [[0.0] * 5 for _ in range(5)]
    for i in range(5):
        mat[i][i] = float(diag5[i])
    row_sums_scaled = [0.0] * 5
    row_abs_off = [0.0] * 5
    for i, j, key in PAIR_INDEX:
        mij = float(portals10[key])
        if mij < 0.0:
            half = 0.5 * mij
            mat[i][j] = half
            mat[j][i] = half
            scaled = abs(mij) / (2.0 * sqrt(diag5[i] * diag5[j]))
            row_sums_scaled[i] += scaled
            row_sums_scaled[j] += scaled
            row_abs_off[i] += abs(half)
            row_abs_off[j] += abs(half)

    minors = [_det([row[:k] for row in mat[:k]]) for k in range(1, 6)]
    min_minor = min(minors)
    sylvester_ok = all(m > 0.0 for m in minors)
    gersh_ratio = 1.0 - max(row_sums_scaled)
    gersh_ok = gersh_ratio > 0.0
    margin = gersh_ratio * (min(diag5) if gersh_ratio >= 0.0 else max(diag5))

    gersh_rows = [float(diag5[i]) - row_abs_off[i] for i in range(5)]
    if min(gersh_rows) > 0.0:
        unit_lb = 0.25 / sum(1.0 / b for b in gersh_rows)
    else:
        unit_lb = 0.25 * min(gersh_rows)
    unit_ub = 0.25 * min(float(d) for d in diag5)

    return {
        "copositive": bool(sylvester_ok and gersh_ok and unit_lb > 0.0),
        "sylvester_ok": sylvester_ok,
        "gershgorin_ok": gersh_ok,
        "min_sylvester_minor": min_minor,
        "gershgorin_ratio": gersh_ratio,
        "copositivity_margin": margin,
        "unit_sphere_V4_lower_bound": unit_lb,
        "unit_sphere_V4_upper_bound": unit_ub,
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
            "min_unit_sphere_V4_lower_bound", "min_unit_sphere_V4_upper_bound",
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
            and row["min_unit_sphere_V4_lower_bound"] > 0.0
            and row["min_unit_sphere_V4_lower_bound"] <= row["min_unit_sphere_V4_upper_bound"] + 1e-15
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


def _verify_oracle_vectors(cov_manifest: dict) -> float:
    """Recompute maximum residual directly from stored raw engine vs dense oracle beta vectors."""
    phase_vecs = cov_manifest.get("oracle_phase_vectors")
    if not isinstance(phase_vecs, dict):
        raise ValueError("missing oracle_phase_vectors in two_loop_coverage_manifest")
    if set(phase_vecs.keys()) != set(GATE["required_oracle_phases"]):
        raise ValueError("incomplete or unexpected oracle_phase_vectors phases")

    global_max_err = 0.0
    for phase in GATE["required_oracle_phases"]:
        rec = phase_vecs[phase]
        if not isinstance(rec, dict):
            raise ValueError(f"invalid oracle vector record for phase {phase}")
        names = rec.get("active_coupling_names")
        eng1 = rec.get("engine_beta_1loop")
        orc1 = rec.get("oracle_beta_1loop")
        eng2 = rec.get("engine_beta_2loop")
        orc2 = rec.get("oracle_beta_2loop")
        clos1 = rec.get("closure_s1")
        clos2 = rec.get("closure_s2")
        rep_err = rec.get("reported_max_err")

        if not (isinstance(names, list) and len(names) >= 7 and all(isinstance(nm, str) and nm for nm in names)):
            raise ValueError(f"invalid active_coupling_names in phase {phase}")
        if phase == "FULL_UV" and len(names) != GATE["required_state_count"]:
            raise ValueError("FULL_UV oracle vector must cover all 67 states")
        for vec in (eng1, orc1, eng2, orc2):
            if not (isinstance(vec, list) and len(vec) == len(names) and all(number(x) for x in vec)):
                raise ValueError(f"malformed raw oracle/engine beta vector in phase {phase}")
        if not (number(clos1) and number(clos2) and number(rep_err) and clos1 >= 0.0 and clos2 >= 0.0 and rep_err >= 0.0):
            raise ValueError(f"invalid closure or reported_max_err in phase {phase}")

        # Reject trivial zero-vector forgery
        norm1 = max(abs(float(v)) for v in orc1)
        norm2 = max(abs(float(v)) for v in orc2)
        if norm1 < GATE["oracle_min_vector_norm"] or norm2 < GATE["oracle_min_vector_norm"]:
            raise ValueError(f"trivial zero-norm oracle vector in phase {phase}")

        err1 = max(abs(float(a) - float(b)) for a, b in zip(eng1, orc1, strict=True))
        err2 = max(abs(float(a) - float(b)) for a, b in zip(eng2, orc2, strict=True))
        phase_err = max(err1, err2, float(clos1), float(clos2))
        if phase_err > GATE["oracle_max_err_limit"]:
            raise ValueError(f"recomputed oracle residual exceeds tolerance in phase {phase}: {phase_err}")
        if not isclose(float(rep_err), phase_err, rel_tol=1e-6, abs_tol=1e-16):
            raise ValueError(f"reported_max_err disagrees with raw vectors in phase {phase}")
        global_max_err = max(global_max_err, phase_err)

    manifest_err = cov_manifest.get("oracle_max_err")
    if not (number(manifest_err) and 0.0 <= float(manifest_err) <= GATE["oracle_max_err_limit"]):
        raise ValueError("invalid cov_manifest.oracle_max_err")
    if not isclose(float(manifest_err), global_max_err, rel_tol=1e-6, abs_tol=1e-16):
        raise ValueError("cov_manifest.oracle_max_err disagrees with recomputed raw oracle vectors")
    return global_max_err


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


def _verify_single_reheating_regime(
    name: str,
    reg: dict,
    *,
    m_s: float,
    m_phi1: float,
    lhs: float,
    gamma_vac: float,
) -> tuple[bool, bool]:
    """Validate strict rate positivity, Friedmann/radiation equality, thermal blocking, and T_reh > M_Phi1.

    Returns (rates_and_blocking_ok, thermal_phi1_ok). Integrity/forgery violations raise ValueError.
    """
    if not isinstance(reg, dict):
        raise ValueError(f"missing reheating regime dict: {name}")
    req = (
        "T_reh_GeV", "T_max_GeV", "N_eq_efolds", "z_reheat",
        "rho_S_eq_GeV4", "rho_R_eq_GeV4", "H_eq_GeV",
        "gstar_rho_at_Treh", "gstar_s_at_Treh",
        "m_H_thermal_at_Treh_GeV", "two_mH_over_MS_at_Treh",
        "G_12_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV",
        "G_LD_broken_eq_GeV", "G_bulk_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV",
    )
    if not all(number(reg.get(k)) for k in req):
        raise ValueError(f"missing or non-finite field in reheating regime {name}")
    blocked_flag = reg.get("on_shell_1to2_blocked_at_Treh")
    if type(blocked_flag) is not bool:
        raise ValueError(f"on_shell_1to2_blocked_at_Treh must be bool in regime {name}")

    t_reh = float(reg["T_reh_GeV"])
    t_max = float(reg["T_max_GeV"])
    n_eq = float(reg["N_eq_efolds"])
    z_reh = float(reg["z_reheat"])
    rho_s = float(reg["rho_S_eq_GeV4"])
    rho_r = float(reg["rho_R_eq_GeV4"])
    h_eq = float(reg["H_eq_GeV"])
    g_rho = float(reg["gstar_rho_at_Treh"])
    g_s = float(reg["gstar_s_at_Treh"])
    m_h_th = float(reg["m_H_thermal_at_Treh_GeV"])
    g12 = float(reg["G_12_eq_GeV"])
    gpre = float(reg["G_pre_eq_GeV"])
    gld_coh = float(reg["G_LD_coherent_eq_GeV"])
    gld_brk = float(reg["G_LD_broken_eq_GeV"])
    gbulk = float(reg["G_bulk_eq_GeV"])
    g22 = float(reg["G_22_eq_GeV"])
    gtot = float(reg["Gamma_total_eq_GeV"])

    # Strict positivity guards (defeats zero_H_and_zero_dissipation_at_equality tamper)
    if not (t_reh > 0.0 and t_max >= t_reh * (1.0 - 1e-6) and n_eq > 0.0):
        raise ValueError(f"non-positive T_reh, T_max, or N_eq in regime {name}")
    if not (rho_r > 0.0 and rho_s > 0.0 and h_eq > 0.0 and gtot > 0.0 and g22 > 0.0):
        raise ValueError(f"zero or negative equality density, Hubble, or open rate in regime {name}")
    if not (g_rho > 100.0 and g_s > 100.0):
        raise ValueError(f"unphysical g* in regime {name}")
    if any(r < 0.0 for r in (g12, gpre, gld_coh, gld_brk, gbulk)):
        raise ValueError(f"negative dissipation channel in regime {name}")

    # Exact physical consistency at radiation-singlet equality
    if not isclose(rho_s, rho_r, rel_tol=1e-3, abs_tol=0.0):
        raise ValueError(f"rho_S_eq != rho_R_eq at equality in regime {name}")
    rho_r_exp = (pi * pi / 30.0) * g_rho * (t_reh ** 4)
    if not isclose(rho_r, rho_r_exp, rel_tol=1e-3, abs_tol=0.0):
        raise ValueError(f"rho_R_eq inconsistent with g*_rho T_reh^4 in regime {name}")
    h_exp = sqrt((rho_s + rho_r) / (3.0 * GATE["MP_GeV"] ** 2))
    if not isclose(h_eq, h_exp, rel_tol=1e-3, abs_tol=0.0):
        raise ValueError(f"H_eq inconsistent with Friedmann equation in regime {name}")
    g22_exp = (lhs * lhs / (64.0 * pi ** 3)) * t_reh
    if not isclose(g22, g22_exp, rel_tol=1e-3, abs_tol=0.0):
        raise ValueError(f"G_22_eq inconsistent with lambda_HS^2 T_reh / (64 pi^3) in regime {name}")
    g_sum = g12 + gpre + gld_coh + gld_brk + gbulk + g22
    if not isclose(gtot, g_sum, rel_tol=1e-4, abs_tol=0.0):
        raise ValueError(f"Gamma_total_eq mismatches sum of channels in regime {name}")
    if not isclose(z_reh, m_phi1 / t_reh, rel_tol=1e-6, abs_tol=1e-12):
        raise ValueError(f"z_reheat arithmetic mismatch in regime {name}")

    # Verify coherent channels are genuinely shut off in fragmented/cutoff regimes
    if name in GATE["fragmented_or_cutoff_regimes"]:
        if gpre != 0.0 or gld_coh != 0.0 or gbulk != 0.0:
            raise ValueError(f"coherent dissipation channel nonzero at equality in fragmented/cutoff regime {name}")

    # Thermal Higgs mass floor and on-shell 1->2 blocking
    if m_h_th < GATE["thermal_higgs_mass_gauge_floor_over_T"] * t_reh:
        raise ValueError(f"unphysically small thermal Higgs mass in regime {name}")
    ratio_2mh_ms = 2.0 * m_h_th / m_s
    if not isclose(float(reg["two_mH_over_MS_at_Treh"]), ratio_2mh_ms, rel_tol=1e-6, abs_tol=1e-12):
        raise ValueError(f"two_mH_over_MS_at_Treh arithmetic mismatch in regime {name}")

    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho / 90.0))
    if ratio_2mh_ms >= 1.0:
        if blocked_flag is not True:
            raise ValueError(f"thermal blocking flag false while 2 m_H(T_reh) >= M_S in regime {name}")
        if g12 != 0.0:
            raise ValueError(f"nonzero on-shell 1->2 rate while thermally blocked in regime {name}")
        if isclose(t_reh, t_reh_vac, rel_tol=2e-2, abs_tol=0.0):
            raise ValueError(f"unblocked vacuum-width T_reh substituted despite thermal blocking in regime {name}")
        open_rate = gpre + gld_coh + gld_brk + gbulk + g22
        rates_ok = open_rate > 0.0 and open_rate >= 0.5 * h_eq
    else:
        if blocked_flag is not False:
            raise ValueError(f"thermal blocking flag true while 2 m_H(T_reh) < M_S in regime {name}")
        rates_ok = gtot > 0.0 and gtot >= 0.5 * h_eq

    thermal_phi1_ok = (t_reh > m_phi1) and (0.0 < z_reh < 1.0)
    return rates_ok, thermal_phi1_ok


def _verify_reheating_consistency(reheating: dict, wall: dict, params: dict) -> tuple[bool, bool, dict[str, bool]]:
    """Validate all 9 coherence, cutoff, fragmentation, and sensitivity reheating regimes."""
    if not isinstance(reheating, dict):
        raise ValueError("missing cosmology.reheating block")
    method = reheating.get("method")
    if not isinstance(method, str) or not method.strip() or method == "vacuum_1to2_width":
        raise ValueError("invalid reheating method")
    req_top = (
        "T_reh_GeV", "T_max_GeV", "T_c_Z2_GeV", "T_unblock_1to2_GeV",
        "T_reh_naive_vacuum_1to2_GeV", "m_H_thermal_at_Treh_GeV",
        "two_mH_over_MS_at_Treh", "on_shell_1to2_rate_at_Treh_GeV",
        "landau_damping_rate_at_Treh_GeV", "preheating_rate_at_Treh_GeV",
        "scattering_2to2_rate_at_Treh_GeV", "Gamma_total_eq_GeV",
        "H_at_Treh_GeV", "rho_R_eq_GeV4", "rho_S_eq_GeV4",
        "gstar_rho_at_Treh", "gstar_s_at_Treh",
    )
    if not all(number(reheating.get(k)) for k in req_top):
        raise ValueError("missing or non-finite top-level reheating field")
    if type(reheating.get("on_shell_1to2_blocked_at_Treh")) is not bool:
        raise ValueError("on_shell_1to2_blocked_at_Treh must be bool")

    m_s = float(params["M_S"])
    m_phi1 = float(params["M_Phi1"])
    ls = float(params["lambda_S"])
    c_cub = float(params["mu_3"])
    d_odd = float(params["mu_HS"])
    dlh = float(params["delta_lambda_H_reference"])
    if not (m_s > 0.0 and m_phi1 > 0.0 and ls > 0.0 and dlh > 0.0):
        raise ValueError("non-positive reheating parameter")

    lhs = sqrt(4.0 * ls * dlh)
    v_true = (-c_cub / 2.0 - sqrt((c_cub / 2.0) ** 2 + 8.0 * ls * m_s * m_s)) / (4.0 * ls)
    kap_h = lhs * v_true + d_odd
    gamma_vac = kap_h * kap_h / (8.0 * pi * m_s)
    g_rho_top = float(reheating["gstar_rho_at_Treh"])
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho_top / 90.0))
    if not isclose(float(reheating["T_reh_naive_vacuum_1to2_GeV"]), t_reh_vac, rel_tol=2e-2, abs_tol=0.0):
        raise ValueError("T_reh_naive_vacuum_1to2_GeV inconsistent with parameters")

    regimes = reheating.get("regimes")
    if not isinstance(regimes, dict) or set(regimes.keys()) != set(GATE["required_reheating_regimes"]):
        raise ValueError("missing or unexpected reheating.regimes set")

    # Cross-check top-level fields against primary coupled_oscillating_condensate regime and wall
    prim = regimes["coupled_oscillating_condensate"]
    if not (
        isclose(float(reheating["T_reh_GeV"]), float(prim["T_reh_GeV"]), rel_tol=1e-12)
        and isclose(float(wall["T_reh"]), float(prim["T_reh_GeV"]), rel_tol=1e-12)
        and isclose(float(reheating["H_at_Treh_GeV"]), float(prim["H_eq_GeV"]), rel_tol=1e-12)
        and isclose(float(reheating["Gamma_total_eq_GeV"]), float(prim["Gamma_total_eq_GeV"]), rel_tol=1e-12)
        and isclose(float(reheating["scattering_2to2_rate_at_Treh_GeV"]), float(prim["G_22_eq_GeV"]), rel_tol=1e-12)
        and isclose(float(reheating["rho_R_eq_GeV4"]), float(prim["rho_R_eq_GeV4"]), rel_tol=1e-12)
        and isclose(float(reheating["rho_S_eq_GeV4"]), float(prim["rho_S_eq_GeV4"]), rel_tol=1e-12)
        and isclose(float(reheating["on_shell_1to2_rate_at_Treh_GeV"]), float(prim["G_12_eq_GeV"]), rel_tol=1e-12)
        and isclose(float(reheating["preheating_rate_at_Treh_GeV"]), float(prim["G_pre_eq_GeV"]), rel_tol=1e-12)
        and isclose(
            float(reheating["landau_damping_rate_at_Treh_GeV"]),
            float(prim["G_LD_coherent_eq_GeV"]) + float(prim["G_LD_broken_eq_GeV"]) + float(prim["G_bulk_eq_GeV"]),
            rel_tol=1e-9,
        )
    ):
        raise ValueError("top-level reheating or wall fields disagree with primary regime")

    regime_thermal_ok: dict[str, bool] = {}
    all_rates_ok = True
    for rname in GATE["required_reheating_regimes"]:
        r_ok, t_ok = _verify_single_reheating_regime(
            rname,
            regimes[rname],
            m_s=m_s,
            m_phi1=m_phi1,
            lhs=lhs,
            gamma_vac=gamma_vac,
        )
        all_rates_ok = all_rates_ok and r_ok
        regime_thermal_ok[rname] = t_ok

    ms_scan = reheating.get("M_S_scan")
    if not isinstance(ms_scan, list) or len(ms_scan) < 4:
        raise ValueError("missing M_S_scan in reheating")
    if max(float(row["M_S_GeV"]) for row in ms_scan) < 5.0e8:
        raise ValueError("M_S_scan must span up to >= 5e8 GeV")

    return all_rates_ok, all(regime_thermal_ok.values()), regime_thermal_ok


def check_kinetic_scenario(
    block,
    expected_fraction: float,
    expected_z: float,
    canonical_sin_delta: float,
) -> bool:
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
    if not isclose(sin_d, canonical_sin_delta, rel_tol=0.0, abs_tol=1e-15):
        raise ValueError("distinct CP phases fitted across reheating histories or initial states")

    eta_r = radau.get("eta_B")
    eta_l = lsoda.get("eta_B")
    eta_target = GATE["eta_B"]
    eta_band = GATE["eta_B_max_sigma_all_4"] * GATE["eta_B_1sigma"]
    eta_ok = (
        _solver_match(eta_r, eta_l, eta_target)
        and abs(eta_r - eta_target) <= eta_band
        and abs(eta_l - eta_target) <= eta_band
    )
    neff_r = radau.get("Delta_N_eff")
    neff_l = lsoda.get("Delta_N_eff")
    neff_ok = (
        between(neff_r, *GATE["Neff_1gen_range"])
        and neff_r <= GATE["Neff_max"]
        and _solver_match(neff_r, neff_l, neff_r)
    )
    return eta_ok and neff_ok


def _verify_live_eft_scores(eft: dict, m_s: float) -> bool:
    """Directly invoke pinned uv_eft_gate.py on all 1x, 2x, and negative-control payloads."""
    gate_mod, bounds = _load_pinned_amd01_gate()
    if eft.get("bounds_sha256") != GATE["amd_bounds_sha256"]:
        raise ValueError("eft.bounds_sha256 mismatches pinned AMD-01 bounds hash")

    expected_keys = set(product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]))

    def _check_score_table(rows, label: str) -> tuple[bool, dict]:
        if not isinstance(rows, list):
            raise ValueError(f"missing {label}")
        pairs = {}
        all_admissible = True
        for row in rows:
            if not isinstance(row, dict):
                raise ValueError(f"malformed row in {label}")
            key = (row["rung"], row["baseline"], row["unit"])
            if key in pairs or key not in expected_keys:
                raise ValueError(f"duplicate or unexpected key in {label}: {key}")
            payload = row.get("coefficient_payload")
            if not isinstance(payload, dict):
                raise ValueError(f"missing coefficient_payload in {label} {key}")
            if payload.get("units") != row["unit"]:
                raise ValueError(f"payload units mismatch in {label} {key}")
            sc = row.get("scale_GeV")
            if not (number(sc) and sc > 0.0 and isclose(float(payload["M_s"]), float(sc), rel_tol=1e-9)):
                raise ValueError(f"scale_GeV mismatches payload M_s in {label} {key}")
            if float(payload.get("c_hh", 1.0)) != 0.0 or float(payload.get("c_R2", 1.0)) != 0.0:
                raise ValueError(f"nonzero c_hh or c_R2 in {label} {key}")

            if row["rung"] == "sub_S":
                integ = row.get("integrated_masses")
                if not (
                    0.0 < float(sc) < m_s
                    and isinstance(integ, list)
                    and "S" in {item.get("field") for item in integ if isinstance(item, dict)}
                ):
                    raise ValueError(f"sub_S rung must sit below M_S and integrate out S in {label}")

            # LIVE re-scoring via pinned immutable uv_eft_gate.py
            live_res = gate_mod.evaluate_uv_vacuum(payload, bounds=bounds)
            live_native = live_res["status"]
            live_mapped = AMD_STATUS_MAP[live_native]
            if row.get("status") != live_mapped:
                raise ValueError(f"archived status disagrees with live AMD-01 gate in {label} {key}")
            if row.get("native_status") != live_native:
                raise ValueError(f"archived native_status disagrees with live AMD-01 gate in {label} {key}")

            if live_res["admissible"] is True:
                live_margin = live_res["min_coupled_margin"]
                if not (
                    number(row.get("coupled_margin"))
                    and number(live_margin)
                    and live_margin >= 0.0
                    and isclose(float(row["coupled_margin"]), float(live_margin), rel_tol=1e-9, abs_tol=1e-9)
                ):
                    raise ValueError(f"archived coupled_margin disagrees with live AMD-01 gate in {label} {key}")
            else:
                all_admissible = False
            pairs[key] = (row, live_res)

        if set(pairs.keys()) != expected_keys:
            return False, pairs
        unit_inv = all(
            pairs[rg, bs, GATE["units"][0]][1]["admissible"]
            and pairs[rg, bs, GATE["units"][1]][1]["admissible"]
            and abs(
                float(pairs[rg, bs, GATE["units"][0]][1]["min_coupled_margin"])
                - float(pairs[rg, bs, GATE["units"][1]][1]["min_coupled_margin"])
            ) < 1e-7
            for rg, bs in product(GATE["rungs"], GATE["wilson_bases"])
        )
        return bool(all_admissible and unit_inv), pairs

    ok_1x, pairs_1x = _check_score_table(eft.get("live_scores"), "live_scores")
    ok_2x, pairs_2x = _check_score_table(eft.get("live_scores_2x"), "live_scores_2x")
    if ok_1x and ok_2x:
        for bs, unit in product(GATE["wilson_bases"], GATE["units"]):
            p1x = pairs_1x[("sub_S", bs, unit)][0]["coefficient_payload"]
            p2x = pairs_2x[("sub_S", bs, unit)][0]["coefficient_payload"]
            if p1x["c_hpsi"] == p2x["c_hpsi"]:
                raise ValueError("live_scores_2x sub_S c_hpsi duplicates 1x payload")

    # Live re-scoring of all 8 native negative controls
    ctrl_rows = eft.get("controls")
    if not isinstance(ctrl_rows, list):
        raise ValueError("missing eft.controls")
    expected_controls = {(k, u): v for k, v in GATE["controls"].items() for u in GATE["units"]}
    seen_controls = {}
    for row in ctrl_rows:
        if not isinstance(row, dict):
            raise ValueError("malformed control row")
        ckey = (row["control"], row["unit"])
        if ckey in seen_controls or ckey not in expected_controls:
            raise ValueError(f"duplicate or unexpected control: {ckey}")
        cpayload = row.get("coefficient_payload")
        if not isinstance(cpayload, dict):
            raise ValueError(f"missing coefficient_payload in control {ckey}")
        live_c = gate_mod.evaluate_uv_vacuum(cpayload, bounds=bounds)
        live_mapped = AMD_STATUS_MAP[live_c["status"]]
        if row.get("status") != live_mapped or row.get("native_status") != live_c["status"]:
            raise ValueError(f"control archived status disagrees with live AMD-01 gate: {ckey}")
        seen_controls[ckey] = live_mapped

    controls_ok = seen_controls == expected_controls
    return bool(ok_1x and ok_2x and controls_ok)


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
        and m_s < GATE["M_S_max_3sigma_GeV"]
        and m_s < min(m_d, m_phi1)
        and m_d < m_q < m_pq
        and m_phi1 < m_phi2 < m_pq
        and between(m_phi1, *GATE["M_Phi1_window_GeV"])
        and between(m_phi2 / m_phi1, *GATE["M_Phi2_over_M_Phi1_range"])
    )

    # Grids: verify nested consistency + full 5-field copositivity & unit-sphere lower bound
    rows_2 = rge["grids"]["2"]
    rows_3 = rge["grids"]["3"]
    counts = {
        2: evaluate_grid(rows_2, 2, tight_species, r_qd),
        3: evaluate_grid(rows_3, 3, tight_species, r_qd),
    }
    map_3 = {tuple(row["offsets"]): row for row in rows_3}
    if any(map_3[tuple(row["offsets"])] != row for row in rows_2):
        raise ValueError("nested box mismatch")

    # Backward SM extension from m_t to M_Z
    bw_sm = rge.get("backward_sm_mz_extension")
    backward_sm_ok = (
        isinstance(bw_sm, dict)
        and number(bw_sm.get("scale_min_GeV"))
        and bw_sm["scale_min_GeV"] <= 91.2
        and number(bw_sm.get("min_lambda_H_MZ_to_mt"))
        and bw_sm["min_lambda_H_MZ_to_mt"] > 0.0
        and number(bw_sm.get("knots"))
        and bw_sm["knots"] >= 16
    )

    # Degenerate r_QD = 1.0 control cube completeness (27 rows, honest count)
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

    # Complete 2-loop RGE coverage manifest + SHA-256 + raw dense-oracle vector recomputation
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
    ):
        raise ValueError("incomplete 2-loop coverage manifest")
    recomputed_oracle_err = _verify_oracle_vectors(cov_manifest)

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
        and backward_sm_ok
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
            "y_mix", "y_lo", "y_hi", "margin_lo", "margin_hi",
            "tau_max_s", "fcnc_ratio", "charm_phi1_fcnc_ratio",
        ))
        and 0 < decay["y_mix"] < decay["y_lo"] < decay["y_hi"] <= decay["y_lo"] + 1e-5
        and decay["margin_lo"] > 0 >= decay["margin_hi"]
        and 0 < decay["tau_max_s"] < 0.1
        and 0 <= decay["fcnc_ratio"] < 1
        and 0 <= decay["charm_phi1_fcnc_ratio"] < 1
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
    reheating_rates_ok, thermal_phi1_unconditional, regime_thermal_map = _verify_reheating_consistency(
        cosmo["reheating"], wall, params
    )

    r1 = (
        full_running and spectrum_ok and mass_hierarchy_ok and thermal_phi1_unconditional
        and counts == {2: 125, 3: 343} and relic_ok and vl_decay_ok
    )

    # Pillar R2: Unconditional reheating across ALL 9 regimes, inflation, walls, & GH PQ restoration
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
        full_running and counts[2] == 125 and wall_safe and reheating_rates_ok
        and thermal_phi1_unconditional and inflation_window and pq_restoration_ok
    )

    # Pillar R3: Field-by-field Phi_1 state cross-consistency + 4-way single-phase Dirac leptogenesis
    rge_phi1 = rge.get("phi1_state")
    kin_phi1 = kinetic.get("phi1_state")
    if not isinstance(rge_phi1, dict) or not isinstance(kin_phi1, dict):
        raise ValueError("missing rge.phi1_state or kinetics.phi1_state")
    for k in GATE["required_phi1_state_fields"]:
        if not (number(rge_phi1.get(k)) and number(kin_phi1.get(k)) and rge_phi1[k] == kin_phi1[k]):
            raise ValueError(f"field-by-field Phi1 state mismatch on {k}")
    if not (
        isclose(float(rge_phi1["m1"]), m_phi1, rel_tol=1e-12)
        and isclose(float(rge_phi1["m2"]), m_phi2, rel_tol=1e-12)
    ):
        raise ValueError("phi1_state m1 or m2 mismatches canonical parameters")
    rge_phi1_sha = canonical_digest(rge_phi1)
    kin_phi1_sha = canonical_digest(kin_phi1)
    if (
        rge.get("phi1_state_sha256") != rge_phi1_sha
        or kinetic.get("phi1_state_sha256") != kin_phi1_sha
        or rge_phi1_sha != kin_phi1_sha
    ):
        raise ValueError("phi1_state_sha256 mismatch between RGE and kinetics")

    canonical_sin_delta = kinetic["canonical_sin_delta"]
    if not (number(canonical_sin_delta) and 0.0 < canonical_sin_delta < 1.0):
        raise ValueError("invalid canonical_sin_delta")

    t_coh = float(cosmo["reheating"]["regimes"]["coupled_oscillating_condensate"]["T_reh_GeV"])
    t_frag = float(cosmo["reheating"]["regimes"]["incoherent_fragmented"]["T_reh_GeV"])
    z_coh = m_phi1 / t_coh
    z_frag = m_phi1 / t_frag

    kin_scenarios = {
        "coherent_equilibrium_Phi1": check_kinetic_scenario(
            kinetic.get("coherent_equilibrium_Phi1"), 1.0, z_coh, canonical_sin_delta
        ),
        "coherent_empty_Phi1": check_kinetic_scenario(
            kinetic.get("coherent_empty_Phi1"), 0.0, z_coh, canonical_sin_delta
        ),
        "fragmented_equilibrium_Phi1": check_kinetic_scenario(
            kinetic.get("fragmented_equilibrium_Phi1"), 1.0, z_frag, canonical_sin_delta
        ),
        "fragmented_empty_Phi1": check_kinetic_scenario(
            kinetic.get("fragmented_empty_Phi1"), 0.0, z_frag, canonical_sin_delta
        ),
    }

    gstar_s_ok = (
        number(kinetic.get("gstar_s_coh"))
        and kinetic["gstar_s_coh"] > GATE["gstar_s_coh_min"]
        and number(kinetic.get("gstar_rho_coh"))
        and kinetic["gstar_rho_coh"] > GATE["gstar_s_coh_min"]
        and number(kinetic.get("gstar_s_frag"))
        and kinetic["gstar_s_frag"] > GATE["gstar_s_frag_min"]
        and number(kinetic.get("gstar_rho_frag"))
        and kinetic["gstar_rho_frag"] > GATE["gstar_s_frag_min"]
    )

    # Verify BOTH Gamma_gauge / H_rad and Gamma_gauge / H_total at coherent AND fragmented equality
    gr_coh = kinetic.get("phi1_gauge_relaxation_over_H_rad_coh")
    gt_coh = kinetic.get("phi1_gauge_relaxation_over_H_total_coh")
    gr_frag = kinetic.get("phi1_gauge_relaxation_over_H_rad_frag")
    gt_frag = kinetic.get("phi1_gauge_relaxation_over_H_total_frag")
    if not all(number(v) and v > 0.0 for v in (gr_coh, gt_coh, gr_frag, gt_frag)):
        raise ValueError("missing or non-positive gauge thermalization rates")
    if not (
        isclose(float(gt_coh), float(gr_coh) / sqrt(2.0), rel_tol=1e-4)
        and isclose(float(gt_frag), float(gr_frag) / sqrt(2.0), rel_tol=1e-4)
    ):
        raise ValueError("H_total vs H_rad equality factor sqrt(2) mismatch")
    gauge_therm_ok = min(float(gr_coh), float(gt_coh), float(gr_frag), float(gt_frag)) >= GATE["phi1_gauge_relaxation_min_over_H"]

    neff_3gen_ok = (
        number(kinetic.get("Delta_N_eff_1gen_frag"))
        and 0.0 < kinetic["Delta_N_eff_1gen_frag"] <= GATE["Neff_max"]
        and number(kinetic.get("Delta_N_eff_3gen_distributed_frag"))
        and 0.0 < kinetic["Delta_N_eff_3gen_distributed_frag"] <= GATE["Neff_max"]
        and number(kinetic.get("Delta_N_eff_3gen_full_FD_frag"))
        and 0.0 < kinetic["Delta_N_eff_3gen_full_FD_frag"] <= GATE["Neff_max"]
        and number(kinetic.get("Delta_N_eff_3gen_full_FD_coh"))
        and 0.0 < kinetic["Delta_N_eff_3gen_full_FD_coh"] <= GATE["Neff_max"]
    )

    r3 = (
        all(kin_scenarios.values())
        and gstar_s_ok
        and gauge_therm_ok
        and neff_3gen_ok
        and kinetic.get("symmetry") == "Z3_lep"
        and number(kinetic.get("majorana_operator_charge_mod3"))
        and kinetic["majorana_operator_charge_mod3"] != 0
        and eq(kinetic.get("m_beta_beta"), 0)
    )

    # Pillar R4: Flavor-exact 7-channel matching, 10 exact Q[i] Ward checks, & LIVE AMD-01 re-scoring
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

    live_ok = _verify_live_eft_scores(eft, m_s)
    r4 = all_7_derived and live_ok and eq(eft["c_hh"], 0) and eq(eft["c_R2"], 0)

    pillars = {"R1": bool(r1), "R2": bool(r2), "R3": bool(r3), "R4": bool(r4)}
    if all(pillars.values()):
        verdict = FULL
    elif full_running and all_7_derived and (
        counts != {2: 125, 3: 343}
        or not inflation_window
        or not wall_safe
        or not reheating_rates_ok
        or not thermal_phi1_unconditional
        or not all(kin_scenarios.values())
        or not gstar_s_ok
        or not gauge_therm_ok
        or not neff_3gen_ok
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
        "recomputed_oracle_max_err": recomputed_oracle_err,
        "diagnostics": {
            "full_running": full_running,
            "backward_sm_mz": backward_sm_ok,
            "portal_term": portal_ok,
            "finite_threshold_matching": thresh_ok,
            "spectrum": spectrum_ok,
            "mass_hierarchy": mass_hierarchy_ok,
            "thermal_phi1_unconditional": thermal_phi1_unconditional,
            "reheating_regimes_above_MPhi1": regime_thermal_map,
            "reheating_rates_self_consistent": reheating_rates_ok,
            "relic": relic_ok,
            "VL_decay": vl_decay_ok,
            "wall": wall_safe,
            "inflation": inflation_window,
            "pq_restoration_GH": pq_restoration_ok,
            "kinetics_4way": kin_scenarios,
            "massive_gstar_s": gstar_s_ok,
            "phi1_gauge_thermalization": gauge_therm_ok,
            "neff_3gen_bound": neff_3gen_ok,
            "all_7_wilson_derived": all_7_derived,
            "derived_channels": derived_channels,
            "live_EFT_rescored": live_ok,
        },
    }
