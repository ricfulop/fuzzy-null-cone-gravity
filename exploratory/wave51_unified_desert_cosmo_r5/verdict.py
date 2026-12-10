"""Frozen Wave 51 Track 11 (R5) fail-closed reducer for unconditional C1a-N1 closure.

Resolutions enforced strictly inside this immutable Task-0 reducer:
  1. Rank-2 VL quark non-degeneracy (zero Q_perp, zero D_perp): explicitly verifies rank(Y_Q) = 2,
     rank(Y_D) = 2, strictly positive singular values and 2x2 decay-width eigenvalues for both Q and D
     doublets/singlets, n_stable_Q = n_stable_D = 0, and prompt decay tau_max_s < 0.1 s bound directly
     to hbar / lambda_min(Gamma).
  2. Full Phi_1 + Phi_2 washout and massive Q/D/Phi_2 thresholds in Boltzmann leptogenesis, plus
     physical nu_R decoupling T_dec recomputed directly from phi1_state via pure-stdlib K_1(z) and
     monotone Delta N_eff hierarchy (1gen < 3gen_dist <= 3gen_FD_Tdec <= 3gen_FD_SM_axion <= 0.17),
     defeating E10 and E11.
  3. Exact single-chirality c_hpsi matching kernels (S: 1/9600 + 1/4800; D -> t_L: 1/6400; Q -> t_R:
     7/38400; Phi1 = Phi2 = PQ_radial = 0 on top_gen3), exact 14 Q[i] Ward/chirality checks, live
     re-scoring through pinned uv_eft_gate.py (BOUNDS_SHA256 verified), exact 2x - 1x shift binding
     across all 9 rungs (defeating E04), and exact scale_GeV = M_s = M_KK canonical rung binding
     (defeating E14, E15, E16).
  4. LL QCD-run C_1 charm D0-D0bar mixing with full V_us^2 V_cs^2 and C_4 comparison recomputed
     directly from canonical parameters for Phi_1, Phi_2, and total (defeating E12 and E13).
  5. Accurate Bose and oscillation quadrature verification gates (rel_err limits logged and enforced).
  6. Physical G_22 kinematic closure (0 when omega_S <= m_H(T), sqrt(1-(m_H/omega_S)^2) when open),
     exact pure-stdlib recomputation of G_LD_broken, S0, and omega_S across all 9 regimes (defeating
     T2, E07, E08, E09), plus frozen gates on BOTH formerly ungated diagnostics:
       (a) domain-wall T_c consistency, T_form > T_ann in coherent & fragmented histories, and
           T_ann / T_dom > 100 under both convention and physical g*(T);
       (b) 2 <-> 2 T_frag sensitivity across all 24 variants + no-2to2 control (T_frag > M_Phi1 and
           baryon survival).
  7. Frozen first-principles recomputation of exact 1-loop and 2-loop gauge betas (Fraction group
     theory + Yukawa traces) and 1-loop Yukawa/quartic betas from stored test_state across all 8
     threshold phases, plus distinctness checks (defeating T4, E01, E02, E03).
  8. Triple-bound Spark control verification (in-memory summary + top-level central M_U + physical
     r_QD=1 splitting ratio + deg_pass == 0, plus on-disk spark_ledger.json & payload SHA-256 checks
     when run on a lane directory), defeating E17 and E18.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
from functools import lru_cache
import hashlib
import importlib.util
from itertools import product
import json
from math import acosh, asinh, cosh, exp, expm1, isclose, isfinite, log, pi, sinh, sqrt, tanh
from pathlib import Path
import re
import sys

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
FULL, PARTIAL, OBSTRUCTED, INVALID = GATE["verdicts"]
HEX64 = re.compile(r"[0-9a-f]{64}")

# Quartic oscillator frequency prefactor c_q = pi / (2 sqrt(2) K), K = int_0^1 dx / sqrt(1 - x^4)
C_QUARTIC_OMEGA = 0.8472130847939792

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

# Exact 2-loop gauge Yukawa trace weights y4k[k] for each active Yukawa coupling
Y4K_WEIGHTS: dict[str, tuple[Fr, Fr, Fr]] = {
    "yt": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yQ1": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yQ2": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "d11": (Fr(1, 2), Fr(3, 2), Fr(2, 1)),
    "d12": (Fr(1, 2), Fr(3, 2), Fr(2, 1)),
    "d21": (Fr(1, 2), Fr(3, 2), Fr(2, 1)),
    "d22": (Fr(1, 2), Fr(3, 2), Fr(2, 1)),
    "yD2": (Fr(1, 2), Fr(3, 2), Fr(2, 1)),
    "ytau": (Fr(3, 2), Fr(1, 2), Fr(0, 1)),
    "yPQ": (Fr(2, 5), Fr(0, 1), Fr(1, 1)),
    "yPQd": (Fr(2, 5), Fr(0, 1), Fr(1, 1)),
    "yu1_r": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yu1_i": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yu2_r": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yu2_i": (Fr(17, 10), Fr(3, 2), Fr(2, 1)),
    "yn1_r": (Fr(3, 10), Fr(1, 2), Fr(0, 1)),
    "yn1_i": (Fr(3, 10), Fr(1, 2), Fr(0, 1)),
    "yn2_r": (Fr(3, 10), Fr(1, 2), Fr(0, 1)),
    "yn2_i": (Fr(3, 10), Fr(1, 2), Fr(0, 1)),
}

_SM_WEYL = (
    (3, 2, Fr(1, 6), 3),
    (3, 1, Fr(-2, 3), 3),
    (3, 1, Fr(1, 3), 3),
    (1, 2, Fr(-1, 2), 3),
    (1, 1, Fr(1, 1), 3),
)
_SM_CSCAL = ((1, 2, Fr(1, 2), 1),)
_CG = (Fr(0), Fr(2), Fr(3))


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


def _ibose_pure(a: float) -> float:
    """Overflow-free pure-stdlib Simpson quadrature for I(a) = int_0^inf dx (x^2/E^2) f_B(1+f_B)."""
    if a <= 0.0:
        return pi * pi / 6.0
    if a > 120.0:
        return 0.0
    s_max = asinh(sqrt(80.0))
    n = 200
    h = s_max / n
    total = 0.0
    for i in range(n + 1):
        s = i * h
        u = sinh(s)
        t = u * u
        e = a + t
        if u == 0.0 or e > 700.0:
            val = 0.0
        else:
            me = exp(-e)
            om = -expm1(-e)
            val = (2.0 * t * sqrt(t + 2.0 * a) / e) * (me / (om * om)) * cosh(s)
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        total += w * val
    return total * h / 3.0


def _k1e_pure(z: float) -> float:
    """Pure-stdlib exponentially scaled modified Bessel function exp(z) * K_1(z)."""
    if z <= 0.0:
        raise ValueError("z must be positive for K_1(z)")
    t_max = acosh(1.0 + 80.0 / z)
    n = 200
    h = t_max / n
    total = 0.0
    for i in range(n + 1):
        t = i * h
        ct = cosh(t)
        arg = z * (ct - 1.0)
        val = exp(-arg) * ct if arg < 700.0 else 0.0
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        total += w * val
    return total * h / 3.0


def _casimirs(d3: int, d2: int, y: Fr) -> tuple[tuple[Fr, Fr, Fr], tuple[Fr, Fr, Fr]]:
    c = (Fr(3, 5) * y * y, Fr(3, 4) if d2 == 2 else Fr(0), Fr(4, 3) if d3 == 3 else Fr(0))
    s = (Fr(3, 5) * y * y * d3 * d2, (Fr(1, 2) if d2 == 2 else Fr(0)) * d3, (Fr(1, 2) if d3 == 3 else Fr(0)) * d2)
    return c, s


@lru_cache(maxsize=16)
def _phase_gauge_tables(flags: tuple[bool, int, int, bool, bool, bool]) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...]]:
    """Exact Machacek-Vaughn 1-loop and 2-loop gauge beta coefficients for any threshold phase."""
    _has_s, n_d, n_q, _has_pq, has_p1, has_p2 = flags
    weyl = list(_SM_WEYL)
    if n_d:
        weyl.append((3, 1, Fr(-1, 3), 2 * n_d))
    if n_q:
        weyl.append((3, 2, Fr(1, 6), 2 * n_q))
    cscal = list(_SM_CSCAL)
    n_phi = int(has_p1) + int(has_p2)
    if n_phi:
        cscal.append((1, 2, Fr(1, 2), n_phi))

    b1 = [Fr(-11, 3) * cg for cg in _CG]
    b2 = [[Fr(-34, 3) * _CG[i] * _CG[i] if i == j else Fr(0) for j in range(3)] for i in range(3)]
    for d3, d2, y, mult in weyl:
        c, s = _casimirs(d3, d2, y)
        for i in range(3):
            b1[i] += mult * Fr(2, 3) * s[i]
            b2[i][i] += mult * Fr(10, 3) * _CG[i] * s[i]
            for j in range(3):
                b2[i][j] += mult * 2 * s[i] * c[j]
    for d3, d2, y, mult in cscal:
        c, s = _casimirs(d3, d2, y)
        for i in range(3):
            b1[i] += mult * Fr(1, 3) * s[i]
            b2[i][i] += mult * Fr(2, 3) * _CG[i] * s[i]
            for j in range(3):
                b2[i][j] += mult * 4 * s[i] * c[j]
    return (
        tuple(float(v) for v in b1),
        tuple(tuple(float(v) for v in row) for row in b2),
    )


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
    spec = importlib.util.spec_from_file_location("pinned_amd01_uv_eft_gate_r5", gate_py)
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
    """Certify strict 5-field copositivity on R_+^5 and global unit-sphere V_4 lower bound."""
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
    """Recompute raw residuals AND independent 1-loop/2-loop beta values from frozen formulas (defeats T4, E01-E03)."""
    phase_vecs = cov_manifest.get("oracle_phase_vectors")
    if not isinstance(phase_vecs, dict):
        raise ValueError("missing oracle_phase_vectors in two_loop_coverage_manifest")
    if set(phase_vecs.keys()) != set(GATE["required_oracle_phases"]):
        raise ValueError("incomplete or unexpected oracle_phase_vectors phases")

    global_max_err = 0.0
    tol_recomp = float(GATE["oracle_frozen_recompute_tol"])
    min_distinct = int(GATE["oracle_min_distinct_entries"])

    for phase in GATE["required_oracle_phases"]:
        rec = phase_vecs[phase]
        if not isinstance(rec, dict):
            raise ValueError(f"invalid oracle vector record for phase {phase}")
        names = rec.get("active_coupling_names")
        test_state = rec.get("test_state")
        eng1 = rec.get("engine_beta_1loop")
        orc1 = rec.get("oracle_beta_1loop")
        eng2 = rec.get("engine_beta_2loop")
        orc2 = rec.get("oracle_beta_2loop")
        clos1 = rec.get("closure_s1")
        clos2 = rec.get("closure_s2")
        rep_err = rec.get("reported_max_err")

        if not (isinstance(names, list) and len(names) >= 8 and all(isinstance(nm, str) and nm for nm in names)):
            raise ValueError(f"invalid active_coupling_names in phase {phase}")
        if tuple(names[:3]) != ("g1", "g2", "g3"):
            raise ValueError(f"active_coupling_names must start with (g1, g2, g3) in phase {phase}")
        if phase == "FULL_UV" and len(names) != GATE["required_state_count"]:
            raise ValueError(f"FULL_UV oracle vector must cover all {GATE['required_state_count']} states")
        if not isinstance(test_state, dict) or set(test_state.keys()) != set(names):
            raise ValueError(f"missing or mismatched test_state in phase {phase}")
        if not all(number(v) for v in test_state.values()):
            raise ValueError(f"non-finite test_state value in phase {phase}")
        for vec in (eng1, orc1, eng2, orc2):
            if not (isinstance(vec, list) and len(vec) == len(names) and all(number(x) for x in vec)):
                raise ValueError(f"malformed raw oracle/engine beta vector in phase {phase}")
        if not (number(clos1) and number(clos2) and number(rep_err) and clos1 >= 0.0 and clos2 >= 0.0 and rep_err >= 0.0):
            raise ValueError(f"invalid closure or reported_max_err in phase {phase}")

        # Defeat E03 (zero-norm or constant-vector forgery)
        norm1 = max(abs(float(v)) for v in orc1)
        norm2 = max(abs(float(v)) for v in orc2)
        if norm1 < GATE["oracle_min_vector_norm"] or norm2 < GATE["oracle_min_vector_norm"]:
            raise ValueError(f"trivial zero-norm oracle vector in phase {phase}")
        if len({round(float(v), 10) for v in orc1}) < min_distinct:
            raise ValueError(f"degenerate or constant 1-loop oracle vector in phase {phase}")
        if len({round(float(v), 10) for v in orc2}) < min_distinct:
            raise ValueError(f"degenerate or constant 2-loop oracle vector in phase {phase}")

        # Frozen independent recomputation of exact 1-loop & 2-loop gauge betas + key 1-loop Yukawa/quartic betas
        # (Directly defeats E02 & E03 even when engine and oracle vectors are shifted together!)
        flags = tuple(GATE["phase_field_flags"][phase])
        has_s, n_d, n_q, has_pq, has_p1, has_p2 = flags
        b1_tbl, b2_tbl = _phase_gauge_tables(flags)
        g = [float(test_state[k]) for k in ("g1", "g2", "g3")]
        if not all(0.05 < gv < 3.0 for gv in g):
            raise ValueError(f"unphysical gauge coupling in test_state for phase {phase}")
        g2 = [gv * gv for gv in g]

        y4k = [0.0, 0.0, 0.0]
        for yname, wts in Y4K_WEIGHTS.items():
            if yname in test_state:
                y2 = float(test_state[yname]) ** 2
                for k in range(3):
                    y4k[k] += float(wts[k]) * y2

        for k in range(3):
            b1_exp = (g[k] ** 3) * b1_tbl[k]
            b2_exp = (g[k] ** 3) * (b2_tbl[k][0] * g2[0] + b2_tbl[k][1] * g2[1] + b2_tbl[k][2] * g2[2] - y4k[k])
            if not (
                isclose(float(eng1[k]), b1_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
                and isclose(float(orc1[k]), b1_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            ):
                raise ValueError(f"frozen 1-loop gauge beta mismatch at index {k} in phase {phase}")
            if not (
                isclose(float(eng2[k]), b2_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
                and isclose(float(orc2[k]), b2_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            ):
                raise ValueError(f"frozen 2-loop gauge beta mismatch at index {k} in phase {phase}")

        idx_of = {nm: i for i, nm in enumerate(names)}
        # Independent 1-loop ytau check (active in every phase)
        t_h = 3.0 * sum(
            float(test_state.get(yn, 0.0)) ** 2
            for yn in ("yt", "yQ1", "yQ2", "d11", "d12", "d21", "d22", "yD2")
        ) + float(test_state["ytau"]) ** 2
        if "ytau" not in idx_of or abs(float(test_state["ytau"])) < 1e-6:
            raise ValueError(f"missing or zero ytau in test_state for phase {phase}")
        ytau_val = float(test_state["ytau"])
        b1_ytau_exp = ytau_val * (1.5 * ytau_val * ytau_val + t_h - 2.25 * g2[0] - 2.25 * g2[1])
        iy = idx_of["ytau"]
        if not (
            isclose(float(eng1[iy]), b1_ytau_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            and isclose(float(orc1[iy]), b1_ytau_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
        ):
            raise ValueError(f"frozen 1-loop ytau beta mismatch in phase {phase}")

        # Independent 1-loop yD2 check whenever 2D is active (verifies rank-2 D2 sector)
        if n_d >= 2:
            if "yD2" not in idx_of:
                raise ValueError(f"missing rank-2 yD2 in active couplings for phase {phase}")
            yd2_val = float(test_state["yD2"])
            b1_yd2_exp = yd2_val * (1.5 * yd2_val * yd2_val + t_h - 0.25 * g2[0] - 2.25 * g2[1] - 8.0 * g2[2])
            id2 = idx_of["yD2"]
            if not (
                isclose(float(eng1[id2]), b1_yd2_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
                and isclose(float(orc1[id2]), b1_yd2_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            ):
                raise ValueError(f"frozen 1-loop yD2 beta mismatch in phase {phase}")

        # Independent 1-loop yQ2 presence check whenever 2Q is active
        if n_q >= 2 and ("yQ1" not in idx_of or "yQ2" not in idx_of):
            raise ValueError(f"missing rank-2 yQ1/yQ2 in active couplings for phase {phase}")

        # Independent 1-loop lS check whenever S is active
        if has_s:
            if "lS" not in idx_of or "lHS" not in idx_of:
                raise ValueError(f"missing lS/lHS in phase {phase}")
            b1_ls_exp = 18.0 * float(test_state["lS"]) ** 2 + 2.0 * float(test_state["lHS"]) ** 2
            if has_pq:
                b1_ls_exp += float(test_state["lSPQ"]) ** 2
            if has_p1:
                b1_ls_exp += 2.0 * float(test_state["lSP1"]) ** 2
            if has_p2:
                b1_ls_exp += 2.0 * float(test_state["lSP2"]) ** 2
            if has_p1 and has_p2:
                b1_ls_exp += 4.0 * (float(test_state["lSP12_r"]) ** 2 + float(test_state["lSP12_i"]) ** 2)
            ils = idx_of["lS"]
            if not (
                isclose(float(eng1[ils]), b1_ls_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
                and isclose(float(orc1[ils]), b1_ls_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            ):
                raise ValueError(f"frozen 1-loop lS beta mismatch in phase {phase}")

        # Independent 1-loop SM lH check in SM phase
        if phase == "SM":
            gps = 0.6 * g2[0]
            lh = float(test_state["lH"])
            yt_v = float(test_state["yt"])
            yb_v = float(test_state["d11"])
            b1_lh_exp = (
                24.0 * lh * lh + 4.0 * lh * t_h
                - 6.0 * (yt_v ** 4 + yb_v ** 4) - 2.0 * (ytau_val ** 4)
                - 3.0 * lh * (3.0 * g2[1] + gps)
                + 0.375 * (2.0 * g2[1] * g2[1] + (g2[1] + gps) ** 2)
            )
            ilh = idx_of["lH"]
            if not (
                isclose(float(eng1[ilh]), b1_lh_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
                and isclose(float(orc1[ilh]), b1_lh_exp, rel_tol=tol_recomp, abs_tol=tol_recomp)
            ):
                raise ValueError("frozen 1-loop SM lH beta mismatch")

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


def _verify_spark_manifest(manifest, model_hash: str, rge: dict, lane_dir: Path | None = None) -> None:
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

    # On-disk ledger & harvested payload verification when running on a lane directory (defeats E17 even if rehashed)
    if lane_dir is not None:
        ledger_path = lane_dir / "results" / "spark_ledger.json"
        if ledger_path.is_file():
            ledger = json.loads(ledger_path.read_text())
            lfiles = ledger.get("files", {})
            for fname in GATE["required_spark_files"]:
                lmeta = lfiles.get(fname)
                if not isinstance(lmeta, dict):
                    raise ValueError(f"missing {fname} in on-disk spark_ledger.json")
                if lmeta.get("sha256") != files[fname]["sha256"] or lmeta.get("bytes") != files[fname]["bytes"]:
                    raise ValueError(f"evidence spark_manifest disagrees with on-disk spark_ledger.json for {fname}")
                payload_path = lane_dir / "results" / fname
                if payload_path.is_file():
                    disk_obj = json.loads(payload_path.read_text())
                    disk_raw = canonical_payload_bytes(disk_obj)
                    if hashlib.sha256(disk_raw).hexdigest() != files[fname]["sha256"]:
                        raise ValueError(f"on-disk {fname} disagrees with spark_manifest")


def _alpha_s_lo(mu: float, m_top: float) -> float:
    c = GATE["charm_fcnc_constants"]
    mz, mb = float(c["m_Z"]), float(c["m_b"])

    def step(inv_a: float, nf: int, mu_from: float, mu_to: float) -> float:
        b0 = 11.0 - 2.0 * nf / 3.0
        return inv_a + b0 / (2.0 * pi) * log(mu_to / mu_from)

    inv = 1.0 / float(c["alpha_s_MZ"])
    if mu >= mz:
        if mu <= m_top:
            return 1.0 / step(inv, 5, mz, mu)
        return 1.0 / step(step(inv, 5, mz, m_top), 6, m_top, mu)
    if mu >= mb:
        return 1.0 / step(inv, 5, mz, mu)
    return 1.0 / step(step(inv, 5, mz, mb), 4, mb, mu)


def _vll_qcd_factor(m_high: float, mu_low: float, m_top: float) -> float:
    mb = float(GATE["charm_fcnc_constants"]["m_b"])
    knots = [m_high]
    for thr in (m_top, mb):
        if mu_low < thr < m_high:
            knots.append(thr)
    knots.append(mu_low)
    fac = 1.0
    for hi, lo in zip(knots[:-1], knots[1:]):
        mid = sqrt(hi * lo)
        nf = 6 if mid > m_top else (5 if mid > mb else 4)
        expo = 6.0 / (33.0 - 2.0 * nf)
        fac *= (_alpha_s_lo(hi, m_top) / _alpha_s_lo(lo, m_top)) ** expo
    return fac


def _recompute_charm_box_ll(y_u: float, m_phi: float) -> dict[str, float]:
    """Frozen first-principles LL QCD C_1 D0-D0bar mixing computation with full V_us^2 V_cs^2."""
    c = GATE["charm_fcnc_constants"]
    vus, vcs = float(c["V_us"]), float(c["V_cs"])
    m_top = float(c["m_t_2sigma"])
    c1_high = (y_u * y_u * vus * vcs) ** 2 / (128.0 * pi * pi * m_phi * m_phi)
    eta = _vll_qcd_factor(m_phi, float(c["mu_had_GeV"]), m_top)
    c1_low = c1_high * eta
    md, fd, b1 = float(c["m_D0"]), float(c["f_D_GeV"]), float(c["B1_D_3GeV"])
    o1 = (2.0 / 3.0) * md * md * fd * fd * b1
    m12 = c1_low * o1 / (2.0 * md)
    gamma_d = float(c["hbar_GeV_s"]) / float(c["tau_D0_s"])
    x_np = 2.0 * abs(m12) / gamma_d
    x_bound = float(c["x12_central"]) + 1.96 * float(c["x12_sigma"])
    return {
        "C1_at_M_GeV_m2": c1_high,
        "QCD_LO_running_factor": eta,
        "C1_at_3GeV_GeV_m2": c1_low,
        "x_NP": x_np,
        "ratio_vs_x12": x_np / x_bound,
        "ratio_vs_C4_bound": c1_low / float(c["C4_bound_GeV_m2"]),
    }


def _verify_vl_decay_and_fcnc(decay: dict, params: dict, m_d: float, m_q: float) -> tuple[bool, dict[str, bool]]:
    """Enforce rank-2 Q/D non-degeneracy (zero Q_perp, zero D_perp) and recomputed LL charm FCNC (defeats E12, E13)."""
    if not isinstance(decay, dict):
        raise ValueError("missing rge.decay block")
    req_nums = (
        "y_mix", "y_lo", "y_hi", "margin_lo", "margin_hi",
        "tau_D_s", "tau_Q_s", "tau_max_s",
        "fcnc_ratio", "charm_phi1_fcnc_ratio", "charm_phi2_fcnc_ratio",
        "charm_total_fcnc_ratio", "charm_C4_bound_ratio",
        "q_width_min_eigenvalue_GeV", "d_width_min_eigenvalue_GeV",
    )
    if not all(number(decay.get(k)) for k in req_nums):
        raise ValueError("missing or non-finite field in rge.decay")

    y_mix = float(params["y_mix"])
    if not isclose(float(decay["y_mix"]), y_mix, rel_tol=1e-12):
        raise ValueError("rge.decay.y_mix mismatches canonical parameters")

    # Rank-2 non-degeneracy checks (eliminating PR #99 core failure Q_perp)
    q_rank = decay.get("q_yukawa_rank")
    d_rank = decay.get("d_yukawa_rank")
    n_st_q = decay.get("n_stable_Q")
    n_st_d = decay.get("n_stable_D")
    q_sv = decay.get("q_singular_values")
    d_sv = decay.get("d_singular_values")
    q_eigs = decay.get("q_width_matrix_eigenvalues_GeV")
    d_eigs = decay.get("d_width_matrix_eigenvalues_GeV")
    if not (
        isinstance(q_sv, list) and len(q_sv) == 2 and all(number(x) for x in q_sv)
        and isinstance(d_sv, list) and len(d_sv) == 2 and all(number(x) for x in d_sv)
        and isinstance(q_eigs, list) and len(q_eigs) == 2 and all(number(x) for x in q_eigs)
        and isinstance(d_eigs, list) and len(d_eigs) == 2 and all(number(x) for x in d_eigs)
        and type(q_rank) is int and type(d_rank) is int
        and type(n_st_q) is int and type(n_st_d) is int
    ):
        raise ValueError("malformed rank-2 VL singular value or width eigenvalue records")

    hbar = float(GATE["charm_fcnc_constants"]["hbar_GeV_s"])
    q_min_eig = min(float(x) for x in q_eigs)
    d_min_eig = min(float(x) for x in d_eigs)
    if not (
        isclose(float(decay["q_width_min_eigenvalue_GeV"]), q_min_eig, rel_tol=1e-9, abs_tol=1e-40)
        and isclose(float(decay["d_width_min_eigenvalue_GeV"]), d_min_eig, rel_tol=1e-9, abs_tol=1e-40)
    ):
        raise ValueError("min width eigenvalue disagrees with eigenvalue list")

    # Independent heavy-limit physical width checks when eigenvalues are positive
    tau_d_lim = 16.0 * pi * hbar / (y_mix * y_mix * m_d)
    tau_q_lim = 32.0 * pi * hbar / (y_mix * y_mix * m_q)
    tau_d = float(decay["tau_D_s"])
    tau_q = float(decay["tau_Q_s"])
    tau_max = float(decay["tau_max_s"])

    if q_min_eig > 0.0:
        if not isclose(tau_q, hbar / q_min_eig, rel_tol=1e-6):
            raise ValueError("tau_Q_s disagrees with hbar / q_width_min_eigenvalue_GeV")
    if d_min_eig > 0.0:
        if not isclose(tau_d, hbar / d_min_eig, rel_tol=1e-6):
            raise ValueError("tau_D_s disagrees with hbar / d_width_min_eigenvalue_GeV")
    if not isclose(tau_max, max(tau_d, tau_q), rel_tol=1e-9):
        raise ValueError("tau_max_s disagrees with max(tau_D_s, tau_Q_s)")

    sv_floor = float(GATE["vl_singular_value_floor_ratio"]) * y_mix
    rank2_ok = (
        q_rank == GATE["vl_rank_required"]
        and d_rank == GATE["vl_rank_required"]
        and n_st_q == 0
        and n_st_d == 0
        and min(float(x) for x in q_sv) >= sv_floor
        and min(float(x) for x in d_sv) >= sv_floor
        and q_min_eig > 0.0
        and d_min_eig > 0.0
        and isclose(tau_d, tau_d_lim, rel_tol=5e-2)
        and isclose(tau_q, tau_q_lim, rel_tol=5e-2)
    )

    # Frozen first-principles recomputation of LL QCD charm FCNC (defeats E12 & E13!)
    yu1, yu2 = float(params["y_u_Phi"][0]), float(params["y_u_Phi"][1])
    m_p1, m_p2 = float(params["M_Phi1"]), float(params["M_Phi2"])
    ch1_exp = _recompute_charm_box_ll(yu1, m_p1)
    ch2_exp = _recompute_charm_box_ll(yu2, m_p2)
    c_mix_high = (
        2.0 * (yu1 * yu2 * float(GATE["charm_fcnc_constants"]["V_us"]) * float(GATE["charm_fcnc_constants"]["V_cs"])) ** 2
        / (128.0 * pi * pi * (m_p2 * m_p2 - m_p1 * m_p1))
        * log((m_p2 * m_p2) / (m_p1 * m_p1))
    )
    eta_mix = _vll_qcd_factor(sqrt(m_p1 * m_p2), float(GATE["charm_fcnc_constants"]["mu_had_GeV"]),
                              float(GATE["charm_fcnc_constants"]["m_t_2sigma"]))
    c_mix_ratio = (c_mix_high * eta_mix) / ch1_exp["C1_at_3GeV_GeV_m2"] * ch1_exp["ratio_vs_x12"] if ch1_exp["C1_at_3GeV_GeV_m2"] > 0 else 0.0
    tot_x12_exp = ch1_exp["ratio_vs_x12"] + ch2_exp["ratio_vs_x12"] + c_mix_ratio
    tot_c4_exp = ch1_exp["ratio_vs_C4_bound"] + ch2_exp["ratio_vs_C4_bound"] + (c_mix_high * eta_mix) / float(GATE["charm_fcnc_constants"]["C4_bound_GeV_m2"])

    if not isclose(float(decay["charm_phi1_fcnc_ratio"]), ch1_exp["ratio_vs_x12"], rel_tol=2e-2):
        raise ValueError("charm_phi1_fcnc_ratio inconsistent with LL QCD V_us^2 V_cs^2 box formula")
    if not isclose(float(decay["charm_phi2_fcnc_ratio"]), ch2_exp["ratio_vs_x12"], rel_tol=2e-2):
        raise ValueError("charm_phi2_fcnc_ratio inconsistent with LL QCD V_us^2 V_cs^2 box formula")
    if not isclose(float(decay["charm_total_fcnc_ratio"]), tot_x12_exp, rel_tol=2e-2):
        raise ValueError("charm_total_fcnc_ratio inconsistent with LL QCD Phi1+Phi2+mixed box sum")
    if not isclose(float(decay["charm_C4_bound_ratio"]), tot_c4_exp, rel_tol=2e-2):
        raise ValueError("charm_C4_bound_ratio inconsistent with recomputed C_1/C_4 ratio")

    details = decay.get("charm_phi12_fcnc_details")
    if not isinstance(details, dict):
        raise ValueError("missing charm_phi12_fcnc_details")
    if not (
        number(details.get("charm_phi1_fcnc_ratio"))
        and isclose(float(details["charm_phi1_fcnc_ratio"]), float(decay["charm_phi1_fcnc_ratio"]), rel_tol=1e-9)
        and number(details.get("charm_phi2_fcnc_ratio"))
        and isclose(float(details["charm_phi2_fcnc_ratio"]), float(decay["charm_phi2_fcnc_ratio"]), rel_tol=1e-9)
        and details.get("includes_V_cs_squared") is True
        and details.get("includes_LL_QCD_running") is True
    ):
        raise ValueError("charm_phi12_fcnc_details disagrees with top-level charm FCNC record")

    vl_ok = (
        rank2_ok
        and 0 < y_mix < float(decay["y_lo"]) < float(decay["y_hi"]) <= float(decay["y_lo"]) + 1e-5
        and float(decay["margin_lo"]) > 0 >= float(decay["margin_hi"])
        and 0 < tau_max < float(GATE["vl_tau_max_limit_s"])
        and 0 <= float(decay["fcnc_ratio"]) < 1.0
        and 0 <= float(decay["charm_phi1_fcnc_ratio"]) < 1.0
        and 0 <= float(decay["charm_phi2_fcnc_ratio"]) < 1.0
        and 0 <= float(decay["charm_total_fcnc_ratio"]) < 1.0
        and 0 <= float(decay["charm_C4_bound_ratio"]) < 1.0
    )
    return vl_ok, {"rank2_no_Qperp_no_Dperp": rank2_ok, "charm_LL_Vcs2_verified": True}


def _verify_single_reheating_regime(
    name: str,
    reg: dict,
    *,
    m_s: float,
    m_phi1: float,
    ls: float,
    lhs: float,
    m0_sq: float,
    gamma_vac: float,
) -> tuple[bool, bool]:
    """Validate physical G_22 kinematic closure, exact G_LD_broken recomputation, Friedmann equality, and T_reh > M_Phi1."""
    if not isinstance(reg, dict):
        raise ValueError(f"missing reheating regime dict: {name}")
    req = (
        "T_reh_GeV", "T_max_GeV", "N_eq_efolds", "z_reheat",
        "rho_S_eq_GeV4", "rho_R_eq_GeV4", "H_eq_GeV",
        "gstar_rho_at_Treh", "gstar_s_at_Treh",
        "S0_at_Treh_GeV", "omega_S_at_Treh_GeV", "w_S_at_Treh",
        "m_H_thermal_at_Treh_GeV", "gamma_H_thermal_at_Treh_GeV", "two_mH_over_MS_at_Treh",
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
    s0 = float(reg["S0_at_Treh_GeV"])
    omega_s = float(reg["omega_S_at_Treh_GeV"])
    m_h_th = float(reg["m_H_thermal_at_Treh_GeV"])
    gamma_h = float(reg["gamma_H_thermal_at_Treh_GeV"])
    g12 = float(reg["G_12_eq_GeV"])
    gpre = float(reg["G_pre_eq_GeV"])
    gld_coh = float(reg["G_LD_coherent_eq_GeV"])
    gld_brk = float(reg["G_LD_broken_eq_GeV"])
    gbulk = float(reg["G_bulk_eq_GeV"])
    g22 = float(reg["G_22_eq_GeV"])
    gtot = float(reg["Gamma_total_eq_GeV"])

    # Strict positivity guards (defeats T2, E07)
    if not (t_reh > 0.0 and t_max >= t_reh * (1.0 - 1e-6) and n_eq > 0.0):
        raise ValueError(f"non-positive T_reh, T_max, or N_eq in regime {name}")
    if not (rho_r > 0.0 and rho_s > 0.0 and h_eq > 0.0 and gtot > 0.0 and omega_s > 0.0 and s0 > 0.0):
        raise ValueError(f"zero or negative equality density, Hubble, frequency, or Gamma_total in regime {name}")
    if not (g_rho > 100.0 and g_s > 100.0):
        raise ValueError(f"unphysical g* in regime {name}")
    if not (1e-4 * t_reh < gamma_h < 1.0 * t_reh):
        raise ValueError(f"unphysical gamma_H_thermal_at_Treh_GeV in regime {name}")
    if any(r < 0.0 for r in (g12, gpre, gld_coh, gld_brk, gbulk, g22)):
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

    # Independent recomputation of S0, omega_S, and broken-phase G_LD_broken from (T_reh, rho_S, m_H, gamma_H)
    # Directly defeats E09 (rescaling G_LD_broken) and prevents spoofing omega_S!
    therm_s = ls / 4.0 + lhs / 6.0
    mt2 = therm_s * t_reh * t_reh
    if mt2 >= m0_sq:
        mu2 = mt2 - m0_sq
        a2 = 4.0 * rho_s / (sqrt(mu2 * mu2 + 4.0 * ls * rho_s) + mu2)
        s0_exp = sqrt(max(a2, 0.0))
        om_exp = sqrt(mu2 + C_QUARTIC_OMEGA * C_QUARTIC_OMEGA * ls * a2)
        gld_brk_exp = 0.0
    else:
        m_neg2 = m0_sq - mt2
        v_bar = m_neg2 * m_neg2 / (4.0 * ls)
        arg = (rho_s / v_bar - 1.0) / 0.05
        bw = 0.5 * (1.0 - tanh(max(-30.0, min(30.0, arg))))
        m_b = sqrt(2.0 * m_neg2)
        v_t = sqrt(m_neg2 / ls)
        aq = sqrt(max(0.0, (m_neg2 + sqrt(m_neg2 * m_neg2 + 4.0 * ls * max(0.0, rho_s - v_bar))) / ls))
        ab = sqrt(2.0 * rho_s) / m_b
        s0_exp = (1.0 - bw) * aq + bw * ab
        om_exp = (1.0 - bw) * C_QUARTIC_OMEGA * sqrt(ls) * aq + bw * m_b
        kap = bw * lhs * v_t
        if bw > 1e-6 and m_b > 0.0:
            xw = m_b / t_reh
            bf = -expm1(-xw) / m_b if xw > 1e-6 else 1.0 / t_reh
            gld_brk_exp = (
                bw * (kap * kap / (pi * pi)) * bf * t_reh * _ibose_pure(m_h_th / t_reh)
                * gamma_h / (m_b * m_b + 4.0 * gamma_h * gamma_h)
            )
        else:
            gld_brk_exp = 0.0

    if not isclose(s0, s0_exp, rel_tol=2e-2, abs_tol=1e-30):
        raise ValueError(f"S0_at_Treh_GeV inconsistent with singlet equation of state in regime {name}")
    if not isclose(omega_s, om_exp, rel_tol=2e-2, abs_tol=1e-30):
        raise ValueError(f"omega_S_at_Treh_GeV inconsistent with singlet equation of state in regime {name}")
    if gld_brk_exp == 0.0:
        if gld_brk != 0.0:
            raise ValueError(f"nonzero G_LD_broken_eq_GeV in symmetric/unbroken phase in regime {name}")
    elif not isclose(gld_brk, gld_brk_exp, rel_tol=2e-2, abs_tol=1e-30):
        raise ValueError(f"G_LD_broken_eq_GeV inconsistent with thermal Breit-Wigner formula in regime {name}")

    # Physical G_22 kinematic closure: 0 when omega_S <= m_H(T), sqrt(1 - (m_H/omega_S)^2) when open
    if omega_s > m_h_th:
        g22_exp = (lhs * lhs / (64.0 * pi ** 3)) * t_reh * sqrt(1.0 - (m_h_th / omega_s) ** 2)
        if not (g22 > 0.0 and isclose(g22, g22_exp, rel_tol=2e-3, abs_tol=0.0)):
            raise ValueError(f"open G_22_eq inconsistent with kinematic phase space in regime {name}")
    else:
        if g22 != 0.0:
            raise ValueError(f"unphysical nonzero G_22_eq while kinematically closed (omega_S <= m_H) in regime {name}")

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


def _verify_reheating_and_walls(reheating: dict, wall: dict, params: dict) -> tuple[bool, bool, bool, bool, bool, dict[str, bool]]:
    """Validate all 9 regimes, Bose quadrature accuracy, 2<->2 T_frag sensitivity, and domain-wall T_c consistency."""
    if not isinstance(reheating, dict) or not isinstance(wall, dict):
        raise ValueError("missing cosmology.reheating or cosmology.wall block")
    method = reheating.get("method")
    if not isinstance(method, str) or not method.strip() or method == "vacuum_1to2_width":
        raise ValueError("invalid reheating method")
    if reheating.get("g22_kinematic_closure_enforced") is not True:
        raise ValueError("g22_kinematic_closure_enforced must be True")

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
    m0_sq = ls * v_true * v_true + 0.5 * c_cub * v_true
    tc_exact = sqrt(m0_sq / (ls / 4.0 + lhs / 6.0))
    kap_h = lhs * v_true + d_odd
    gamma_vac = kap_h * kap_h / (8.0 * pi * m_s)
    g_rho_top = float(reheating["gstar_rho_at_Treh"])
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho_top / 90.0))
    if not isclose(float(reheating["T_reh_naive_vacuum_1to2_GeV"]), t_reh_vac, rel_tol=2e-2, abs_tol=0.0):
        raise ValueError("T_reh_naive_vacuum_1to2_GeV inconsistent with parameters")

    # Domain-wall T_c consistency gate (PR #99 ungated diagnostic #1)
    if not (
        isclose(float(reheating["T_c_Z2_GeV"]), tc_exact, rel_tol=1e-6)
        and number(wall.get("T_c_unbiased"))
        and isclose(float(wall["T_c_unbiased"]), tc_exact, rel_tol=1e-6)
    ):
        raise ValueError("T_c_Z2_GeV or wall.T_c_unbiased inconsistent with singlet potential parameters")

    regimes = reheating.get("regimes")
    if not isinstance(regimes, dict) or set(regimes.keys()) != set(GATE["required_reheating_regimes"]):
        raise ValueError("missing or unexpected reheating.regimes set")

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
            ls=ls,
            lhs=lhs,
            m0_sq=m0_sq,
            gamma_vac=gamma_vac,
        )
        all_rates_ok = all_rates_ok and r_ok
        regime_thermal_ok[rname] = t_ok

    # Accurate Bose & oscillation quadrature verification gate
    qver = reheating.get("quadrature_verification")
    if not isinstance(qver, dict):
        raise ValueError("missing reheating.quadrature_verification")
    quad_ok = (
        number(qver.get("bose_max_rel_err"))
        and 0.0 <= float(qver["bose_max_rel_err"]) <= float(GATE["bose_quadrature_max_rel_err"])
        and number(qver.get("osc_max_rel_err"))
        and 0.0 <= float(qver["osc_max_rel_err"]) <= float(GATE["osc_quadrature_max_rel_err"])
        and type(qver.get("bose_grid_points")) is int
        and qver["bose_grid_points"] >= int(GATE["bose_grid_points_min"])
        and type(qver.get("osc_jacobi_nodes")) is int
        and qver["osc_jacobi_nodes"] >= int(GATE["osc_jacobi_nodes_min"])
    )

    # 2 <-> 2 T_frag sensitivity gate (PR #99 ungated diagnostic #2)
    sg_cfg = GATE["tfrag_stress_grid"]
    tfrag_sens = reheating.get("tfrag_2to2_sensitivity")
    if not isinstance(tfrag_sens, dict):
        raise ValueError("missing reheating.tfrag_2to2_sensitivity")
    rows = tfrag_sens.get("rows")
    no22 = tfrag_sens.get("no_2to2_control")
    if not isinstance(rows, list) or not isinstance(no22, dict):
        raise ValueError("malformed tfrag_2to2_sensitivity rows or no_2to2_control")
    expected_grid = set(product(
        [float(x) for x in sg_cfg["rate_normalization_2to2"]],
        sg_cfg["phase_space_2to2"],
        sg_cfg["statistics_2to2"],
    ))
    seen_grid = set()
    tfrag_vals: list[float] = []
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("malformed row in tfrag_2to2_sensitivity")
        key = (float(row["rate_normalization"]), str(row["phase_space"]), str(row["statistics"]))
        if key in seen_grid or key not in expected_grid:
            raise ValueError(f"unexpected or duplicate stress-grid key: {key}")
        seen_grid.add(key)
        if row.get("solved") is True and number(row.get("T_frag_GeV")) and float(row["T_frag_GeV"]) > 0.0:
            tfrag_vals.append(float(row["T_frag_GeV"]))
    if seen_grid != expected_grid:
        raise ValueError("incomplete tfrag_2to2_sensitivity stress grid")
    all_24_solved = len(tfrag_vals) == len(expected_grid)
    no22_ok = (
        no22.get("solved") is True
        and number(no22.get("T_frag_GeV"))
        and float(no22["T_frag_GeV"]) / m_phi1 >= float(sg_cfg["min_T_frag_over_MPhi1"])
    )
    if all_24_solved and no22_ok:
        min_ratio = min(tfrag_vals + [float(no22["T_frag_GeV"])]) / m_phi1
        rel_spread = max(tfrag_vals) / min(tfrag_vals) - 1.0
        eta_shift = tfrag_sens.get("baryon_survival_max_eta_B_rel_shift")
        tfrag_sens_ok = (
            min_ratio >= float(sg_cfg["min_T_frag_over_MPhi1"])
            and rel_spread <= float(sg_cfg["max_rel_spread"])
            and number(eta_shift)
            and 0.0 <= float(eta_shift) <= float(sg_cfg["max_eta_B_rel_shift"])
        )
    else:
        tfrag_sens_ok = False

    # Domain-wall consistency gate across BOTH coherent & fragmented histories and BOTH convention & physical g*(T)
    wall_keys = ("Delta_V", "T_ann", "T_dom", "T_ann_over_T_dom", "T_reh", "tau_S", "pta_ratio_max", "cmb_ratio")
    if not all(number(wall.get(k)) for k in wall_keys):
        raise ValueError("missing or non-finite wall field")
    if not isclose(float(wall["T_ann_over_T_dom"]), float(wall["T_ann"]) / float(wall["T_dom"]), rel_tol=1e-6):
        raise ValueError("wall.T_ann_over_T_dom arithmetic mismatch")
    phys_wall = wall.get("physical_gstar")
    histories = wall.get("histories")
    if not isinstance(phys_wall, dict) or not isinstance(histories, dict):
        raise ValueError("missing wall.physical_gstar or wall.histories")
    if set(histories.keys()) != {"coherent", "fragmented"}:
        raise ValueError("wall.histories must cover exactly {coherent, fragmented}")
    if not all(number(phys_wall.get(k)) for k in ("T_ann_GeV", "T_dom_GeV", "T_ann_over_T_dom")):
        raise ValueError("missing field in wall.physical_gstar")
    if not isclose(
        float(phys_wall["T_ann_over_T_dom"]),
        float(phys_wall["T_ann_GeV"]) / float(phys_wall["T_dom_GeV"]),
        rel_tol=1e-6,
    ):
        raise ValueError("wall.physical_gstar.T_ann_over_T_dom arithmetic mismatch")
    t_ann_max = max(float(wall["T_ann"]), float(phys_wall["T_ann_GeV"]))
    hist_ok = True
    for hname in ("coherent", "fragmented"):
        hrec = histories[hname]
        if not (isinstance(hrec, dict) and number(hrec.get("T_form_GeV")) and type(hrec.get("forms_before_annihilation")) is bool):
            raise ValueError(f"malformed wall.histories.{hname}")
        tf = float(hrec["T_form_GeV"])
        if hname == "coherent" and float(prim["T_reh_GeV"]) > tc_exact:
            if not isclose(tf, tc_exact, rel_tol=1e-6):
                raise ValueError("coherent wall T_form_GeV must equal T_c when T_reh > T_c")
        if hrec["forms_before_annihilation"] != (tf > t_ann_max):
            raise ValueError(f"wall.histories.{hname}.forms_before_annihilation disagrees with T_form > T_ann")
        hist_ok = hist_ok and (tf > t_ann_max)

    min_wall_ratio = min(float(wall["T_ann_over_T_dom"]), float(phys_wall["T_ann_over_T_dom"]))
    wall_safe = (
        float(wall["Delta_V"]) > 0.0
        and float(wall["T_ann"]) > 0.1
        and min_wall_ratio >= float(GATE["wall_min_Tann_over_Tdom"])
        and hist_ok
        and 0.0 < float(wall["tau_S"]) < 0.1
        and 0.0 <= float(wall["pta_ratio_max"]) < 1.0
        and 0.0 <= float(wall["cmb_ratio"]) < 1.0
    )

    ms_scan = reheating.get("M_S_scan")
    if not isinstance(ms_scan, list) or len(ms_scan) < 4:
        raise ValueError("missing M_S_scan in reheating")
    if max(float(row["M_S_GeV"]) for row in ms_scan) < 5.0e8:
        raise ValueError("M_S_scan must span up to >= 5e8 GeV")

    return all_rates_ok, all(regime_thermal_ok.values()), quad_ok, tfrag_sens_ok, wall_safe, regime_thermal_ok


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


def _verify_kinetics_neff_and_tdec(kinetic: dict, phi1: dict) -> bool:
    """Enforce physical nu_R decoupling T_dec, exact FD ceilings, and strict Delta N_eff ordering (defeats E10, E11)."""
    req = (
        "Delta_N_eff_1gen_frag",
        "Delta_N_eff_3gen_distributed_frag",
        "Delta_N_eff_3gen_full_FD_coh",
        "Delta_N_eff_3gen_full_FD_frag",
        "Delta_N_eff_3gen_full_FD_Tdec",
        "Delta_N_eff_3gen_full_FD_SM_axion",
        "T_dec_nuR_GeV",
        "gstar_rho_at_T_dec",
        "gstar_s_at_T_dec",
    )
    if not all(number(kinetic.get(k)) for k in req):
        raise ValueError("missing or non-finite Delta N_eff or T_dec field in kinetics")

    d1 = float(kinetic["Delta_N_eff_1gen_frag"])
    d3_dist = float(kinetic["Delta_N_eff_3gen_distributed_frag"])
    d3_coh = float(kinetic["Delta_N_eff_3gen_full_FD_coh"])
    d3_frag = float(kinetic["Delta_N_eff_3gen_full_FD_frag"])
    d3_tdec = float(kinetic["Delta_N_eff_3gen_full_FD_Tdec"])
    d3_sm = float(kinetic["Delta_N_eff_3gen_full_FD_SM_axion"])
    t_dec = float(kinetic["T_dec_nuR_GeV"])
    gr_dec = float(kinetic["gstar_rho_at_T_dec"])
    gs_dec = float(kinetic["gstar_s_at_T_dec"])

    # Bind 1gen Delta N_eff to fragmented scenario
    frag_eq_d1 = float(kinetic["fragmented_equilibrium_Phi1"]["Radau"]["Delta_N_eff"])
    if not isclose(d1, frag_eq_d1, rel_tol=1e-4):
        raise ValueError("Delta_N_eff_1gen_frag disagrees with fragmented_equilibrium_Phi1.Radau.Delta_N_eff")

    # Exact recomputation of all four full-FD benchmarks directly from g*_s
    gs_nu = float(GATE["gstar_s_nu_dec"])
    gs_sm = float(GATE["gstar_s_sm_axion"])
    exp_coh = 3.0 * (gs_nu / float(kinetic["gstar_s_coh"])) ** (4.0 / 3.0)
    exp_frag = 3.0 * (gs_nu / float(kinetic["gstar_s_frag"])) ** (4.0 / 3.0)
    exp_tdec = 3.0 * (gs_nu / gs_dec) ** (4.0 / 3.0)
    exp_sm = 3.0 * (gs_nu / gs_sm) ** (4.0 / 3.0)
    if not (
        isclose(d3_coh, exp_coh, rel_tol=1e-4)
        and isclose(d3_frag, exp_frag, rel_tol=1e-4)
        and isclose(d3_tdec, exp_tdec, rel_tol=1e-4)
        and isclose(d3_sm, exp_sm, rel_tol=1e-4)
    ):
        raise ValueError("full-FD Delta_N_eff benchmark disagrees with 3*(10.75/g*_s)^(4/3)")

    # Recompute Gamma_nuR(T_dec) / H(T_dec) directly from phi1_state
    if not (t_dec > 1e3 and gr_dec >= gs_sm - 1e-6 and gs_dec >= gs_sm - 1e-6):
        raise ValueError("unphysical T_dec_nuR_GeV or g*(T_dec)")
    n_eq = (t_dec ** 3) / (pi * pi)
    rate_tot = 0.0
    for mass, ynu, yu in (
        (float(phi1["m1"]), float(phi1["y_nu1"]), float(phi1["y_u1"])),
        (float(phi1["m2"]), float(phi1["y_nu2"]), float(phi1["y_u2"])),
    ):
        g_nu = ynu * yu / (mass * mass)
        g_nn = ynu * ynu / (mass * mass)
        gam_c = (15.0 * g_nu * g_nu + 5.0 * g_nn * g_nn) * (t_dec ** 8) / (pi ** 5)
        z = mass / t_dec
        gamma_nu = ynu * ynu * mass / (16.0 * pi)
        id_term = (z * z * _k1e_pure(z) * exp(-z) * gamma_nu) if z < 600.0 else 0.0
        rate_tot += gam_c / n_eq + id_term
    hub_dec = sqrt(pi * pi * (gr_dec + 5.25) / 90.0) * (t_dec * t_dec) / float(GATE["MP_GeV"])
    if not isclose(rate_tot / hub_dec, 1.0, rel_tol=2e-2):
        raise ValueError(f"Gamma_nuR(T_dec)/H(T_dec) != 1: {rate_tot / hub_dec}")

    # Strict physical monotonicity (defeats E11!)
    if not (0.0 < d1 < d3_dist <= d3_tdec * (1.0 + 1e-4) and d1 < d3_frag):
        raise ValueError("unphysical Delta_N_eff ordering (3-gen must strictly exceed 1-gen and not exceed FD ceiling)")
    if not (d3_coh <= d3_frag * (1.0 + 1e-6) and d3_frag <= d3_tdec * (1.0 + 1e-6) and d3_tdec <= d3_sm * (1.0 + 1e-6)):
        raise ValueError("non-monotone full-FD Delta_N_eff cooling sequence")

    # Gated physical Delta N_eff cap (0.17 < Planck 95% 0.28)
    ratio_phys = d3_tdec / d3_sm
    return bool(
        d3_tdec <= float(GATE["Neff_max"])
        and d3_sm <= float(GATE["Neff_max"])
        and d3_tdec <= float(GATE["Neff_planck95"])
        and ratio_phys >= float(GATE["Neff_gated_over_physical_min"])
    )


def _dim_factor_decimal(scale: Decimal, ch: str) -> Decimal:
    mp = Decimal(str(int(GATE["MP_GeV"])))
    low = scale * scale * mp * mp
    high = (scale ** 4) * low
    if ch in ("g_2", "f_2", "c_4psi", "c_hh"):
        return low
    if ch == "beta":
        return scale * scale
    if ch == "g_3":
        return scale ** 4
    if ch in ("c_R2F2", "c_hpsi"):
        return high
    if ch == "c_R2":
        return Decimal(1)
    raise ValueError(f"unknown Wilson channel: {ch}")


def _verify_eft_matching_and_live_scores(
    eft: dict,
    *,
    heavy_masses: dict[str, float],
    rung_scales: dict[str, float],
) -> tuple[bool, bool, dict[str, bool]]:
    """Verify exact single-chirality c_hpsi, exact 2x-1x differences (E04), canonical scales (E14-E16), and live AMD-01."""
    gate_mod, bounds = _load_pinned_amd01_gate()
    if eft.get("bounds_sha256") != GATE["amd_bounds_sha256"]:
        raise ValueError("eft.bounds_sha256 mismatches pinned AMD-01 bounds hash")
    if eft.get("c_hpsi_chirality_exact") is not True:
        raise ValueError("eft.c_hpsi_chirality_exact must be True")

    channels = eft["matching"]
    if set(channels) != set(GATE["wilson_channels"]):
        raise ValueError("wrong Wilson schema")
    expected_fields = set(GATE["heavy_fields"])
    eft_probe_flavor = eft.get("probe_fermion_flavor")
    eft_phi_flavor = eft.get("phi_quark_yukawa_flavor")

    k_s_l = float(Fr(GATE["c_hpsi_exact_kernels_1x"]["heavy_scalar_PL"]))
    k_s_r = float(Fr(GATE["c_hpsi_exact_kernels_1x"]["heavy_scalar_PR"]))
    k_v_l = float(Fr(GATE["c_hpsi_exact_kernels_1x"]["heavy_vl_PL"]))
    k_v_r = float(Fr(GATE["c_hpsi_exact_kernels_1x"]["heavy_vl_PR"]))
    mp_val = float(GATE["MP_GeV"])

    derived_channels: dict[str, bool] = {}
    matching_terms_map: dict[str, list[dict]] = {}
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
        if ch in ("c_R2F2", "c_hpsi"):
            if not (number(row.get("unaveraged_2x_shift"))
                    and isclose(float(row["unaveraged_2x_shift"]), 2.0 * float(row["shift"]), rel_tol=1e-9, abs_tol=1e-120)):
                raise ValueError(f"matching.{ch}.unaveraged_2x_shift != 2 * shift")

        seen_fields = set()
        term_sum = 0.0
        terms_ok = True
        for item in terms:
            fld = item.get("field") if isinstance(item, dict) else None
            if not (
                isinstance(item, dict)
                and fld in expected_fields
                and number(item.get("mass_GeV"))
                and isclose(float(item["mass_GeV"]), heavy_masses[fld], rel_tol=1e-9)
                and number(item.get("shift"))
            ):
                terms_ok = False
                break
            if ch == "c_hpsi":
                # Enforce exact single-chirality projection on every heavy field!
                for ck in ("L_kernel", "R_kernel", "y2_L", "y2_R", "L_shift", "R_shift"):
                    if not number(item.get(ck)):
                        raise ValueError(f"missing chirality field {ck} in c_hpsi mass_terms[{fld}]")
                lk, rk = float(item["L_kernel"]), float(item["R_kernel"])
                y2l, y2r = float(item["y2_L"]), float(item["y2_R"])
                lsh, rsh = float(item["L_shift"]), float(item["R_shift"])
                m_f = float(item["mass_GeV"])
                denom = (pi * pi) * (m_f ** 6) * (mp_val * mp_val)
                if fld == "S":
                    if not (
                        isclose(lk, k_s_l, rel_tol=1e-12) and isclose(rk, k_s_r, rel_tol=1e-12)
                        and y2l > 0.0 and isclose(y2l, y2r, rel_tol=1e-9)
                    ):
                        raise ValueError("c_hpsi S chirality kernel or coupling mismatch")
                elif fld == "D":
                    if not (
                        isclose(lk, k_v_l, rel_tol=1e-12) and rk == 0.0
                        and y2l > 0.0 and y2r == 0.0 and rsh == 0.0
                    ):
                        raise ValueError("c_hpsi D must couple purely via P_L = 1/6400 (D_1 -> t_L)")
                elif fld == "Q":
                    if not (
                        lk == 0.0 and isclose(rk, k_v_r, rel_tol=1e-12)
                        and y2l == 0.0 and y2r > 0.0 and lsh == 0.0
                    ):
                        raise ValueError("c_hpsi Q must couple purely via P_R = 7/38400 (Q_1 -> t_R)")
                elif fld in ("Phi1", "Phi2", "PQ_radial"):
                    if eft_probe_flavor != eft_phi_flavor and (
                        float(item["shift"]) != 0.0 or y2l != 0.0 or y2r != 0.0 or lsh != 0.0 or rsh != 0.0
                    ):
                        raise ValueError(f"nonzero direct {fld} vertex on mismatched top probe")
                if not (
                    isclose(lsh, y2l * lk / denom, rel_tol=1e-9, abs_tol=1e-150)
                    and isclose(rsh, y2r * rk / denom, rel_tol=1e-9, abs_tol=1e-150)
                    and isclose(float(item["shift"]), lsh + rsh, rel_tol=1e-9, abs_tol=1e-150)
                ):
                    raise ValueError(f"c_hpsi chirality formula mismatch for field {fld}")

            seen_fields.add(fld)
            term_sum += float(item["shift"])
        derived_channels[ch] = (
            terms_ok
            and seen_fields == expected_fields
            and isclose(term_sum, float(row["shift"]), rel_tol=1e-9, abs_tol=1e-120)
            and any(abs(float(item["shift"])) > 0.0 for item in terms)
        )
        matching_terms_map[ch] = terms

    all_7_derived = all(derived_channels.values())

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

            # Bind scale_GeV to canonical rung mass AND bind BOTH M_s and M_KK to scale_GeV (defeats E14, E15!)
            sc = row.get("scale_GeV")
            expected_sc = rung_scales[row["rung"]]
            if not (
                number(sc) and sc > 0.0
                and isclose(float(sc), expected_sc, rel_tol=1e-9)
                and isclose(float(payload["M_s"]), float(sc), rel_tol=1e-9)
                and isclose(float(payload["M_KK"]), float(sc), rel_tol=1e-9)
            ):
                raise ValueError(f"scale_GeV, M_s, or M_KK mismatches canonical rung scale in {label} {key}")
            if float(payload.get("c_hh", 1.0)) != 0.0 or float(payload.get("c_R2", 1.0)) != 0.0:
                raise ValueError(f"nonzero c_hh or c_R2 in {label} {key}")

            # Verify exact integrated_masses set for every rung (defeats E16!)
            integ = row.get("integrated_masses")
            if not isinstance(integ, list):
                raise ValueError(f"missing integrated_masses in {label} {key}")
            exp_integ = {f for f, mv in heavy_masses.items() if mv > float(sc) * (1.0 + 1e-12)}
            seen_integ = {item.get("field") for item in integ if isinstance(item, dict)}
            if len(integ) != len(exp_integ) or seen_integ != exp_integ:
                raise ValueError(f"integrated_masses set mismatch in {label} {key}")

            # Live re-scoring via pinned immutable uv_eft_gate.py (defeats T1, E05, E06)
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

    # Exact 2x - 1x shift binding across EVERY rung, baseline, unit, and channel (defeats E04!)
    if set(pairs_1x.keys()) == expected_keys and set(pairs_2x.keys()) == expected_keys:
        with localcontext() as ctx:
            ctx.prec = 50
            for key in expected_keys:
                rg, _bs, unit = key
                r1, _ = pairs_1x[key]
                r2, _ = pairs_2x[key]
                p1x = r1["coefficient_payload"]
                p2x = r2["coefficient_payload"]
                sc_f = float(r1["scale_GeV"])
                sc_d = Decimal(p1x["M_s"])
                for ch in ("g_2", "f_2", "beta", "g_3", "c_4psi"):
                    if p1x[ch] != p2x[ch]:
                        raise ValueError(f"non-mixed channel {ch} differs between 1x and 2x at {key}")
                for ch in ("c_R2F2", "c_hpsi"):
                    d1 = Decimal(p1x[ch])
                    d2 = Decimal(p2x[ch])
                    if unit == "dimensionless_M":
                        fac = _dim_factor_decimal(sc_d, ch)
                        diff_phys = float((d2 - d1) / fac)
                    else:
                        diff_phys = float(d2 - d1)
                    exp_delta = sum(
                        float(t["shift"])
                        for t in matching_terms_map[ch]
                        if float(t["mass_GeV"]) > sc_f * (1.0 + 1e-12)
                    )
                    if exp_delta == 0.0:
                        if abs(diff_phys) > 1e-130:
                            raise ValueError(f"spurious 2x-1x shift for {ch} at {key} where no heavy shift applies")
                    else:
                        if not isclose(diff_phys, exp_delta, rel_tol=1e-5, abs_tol=1e-140):
                            raise ValueError(
                                f"2x-1x payload shift mismatch for {ch} at {key}: got {diff_phys}, expected {exp_delta}"
                            )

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
    return all_7_derived, bool(ok_1x and ok_2x and controls_ok), derived_channels


def reduce(evidence, *, lane_dir: Path | None = None) -> dict:
    try:
        return _reduce(evidence, lane_dir=lane_dir)
    except (TypeError, ValueError, KeyError, OverflowError, AttributeError, ZeroDivisionError) as exc:
        return {"verdict": INVALID, "reason": f"{type(exc).__name__}: {exc}"}


def _reduce(evidence: dict, *, lane_dir: Path | None = None) -> dict:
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

    # Spark manifest cryptographic binding (+ on-disk ledger binding when lane_dir provided)
    _verify_spark_manifest(evidence.get("spark_manifest"), computed_hash, rge, lane_dir=lane_dir)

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
    m_s = float(rge["M_S"])
    m_d = float(rge["M_D"])
    m_q = float(rge["M_Q"])
    m_pq = float(rge["M_PQ_radial"])
    m_phi1 = float(rge["M_Phi1"])
    m_phi2 = float(rge["M_Phi2"])
    m_u = float(rge["M_U"])
    if not all(number(x) and x > 0 for x in (m_s, m_d, m_q, m_pq, m_phi1, m_phi2, m_u)):
        raise ValueError("invalid physical masses")
    if not (
        isclose(m_s, float(params["M_S"]), rel_tol=1e-12)
        and isclose(m_phi1, float(params["M_Phi1"]), rel_tol=1e-12)
        and isclose(m_phi2, float(params["M_Phi2"]), rel_tol=1e-12)
        and isclose(float(rge["fa_GeV"]), float(params["f_a"]), rel_tol=1e-12)
        and isclose(m_pq, sqrt(2.0 * float(params["lambda_PQ"])) * float(params["f_a"]), rel_tol=1e-9)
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
    if not isclose(float(map_3[(0, 0, 0)]["M_U"]), m_u, rel_tol=1e-9):
        raise ValueError("central grid M_U disagrees with rge.M_U")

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

    # Degenerate r_QD = 1.0 control cube completeness + triple anti-tamper binding (defeats E17 & E18)
    deg_cube = rge["controls"].get("degenerate_rQD1_cube")
    if not isinstance(deg_cube, list) or len(deg_cube) != 27:
        raise ValueError("degenerate r_QD=1 control cube must have 27 rows")
    expected_deg = set(product((-3, 0, 3), repeat=3))
    deg_map = {tuple(r["offsets"]): r for r in deg_cube}
    if set(deg_map.keys()) != expected_deg:
        raise ValueError("degenerate r_QD=1 cube offsets incomplete")
    deg_mus = [float(r["M_U"]) for r in deg_cube if number(r.get("M_U")) and float(r["M_U"]) > 0.0]
    if len(deg_mus) != 27:
        raise ValueError("missing or non-positive M_U in degenerate r_QD=1 cube")
    deg_pass = sum(1 for v in deg_mus if GATE["MU_floor_GeV"] < v < tight_species)
    deg_central_mu = float(deg_map[(0, 0, 0)]["M_U"])

    # In-memory cross-binding outside rge.controls (defeats E17 immediately!)
    deg_top_mu = rge.get("degenerate_rQD1_central_M_U_GeV")
    if not (number(deg_top_mu) and isclose(float(deg_top_mu), deg_central_mu, rel_tol=1e-9)):
        raise ValueError("rge.degenerate_rQD1_central_M_U_GeV disagrees with degenerate_rQD1_cube")
    deg_sum = rge["controls"].get("degenerate_rQD1_summary")
    if not isinstance(deg_sum, dict) or not (
        number(deg_sum.get("central_M_U_GeV"))
        and isclose(float(deg_sum["central_M_U_GeV"]), deg_central_mu, rel_tol=1e-9)
        and number(deg_sum.get("min_M_U_GeV"))
        and isclose(float(deg_sum["min_M_U_GeV"]), min(deg_mus), rel_tol=1e-9)
        and number(deg_sum.get("max_M_U_GeV"))
        and isclose(float(deg_sum["max_M_U_GeV"]), max(deg_mus), rel_tol=1e-9)
        and eq(deg_sum.get("pass_count"), deg_pass)
    ):
        raise ValueError("degenerate_rQD1_summary inconsistent with degenerate_rQD1_cube")
    deg_ratio_lo, deg_ratio_hi = GATE["degenerate_rQD1_MU_ratio_range"]
    if not (deg_pass == 0 and deg_ratio_lo <= (deg_central_mu / m_u) <= deg_ratio_hi):
        raise ValueError("degenerate r_QD=1 control violates physical VL-splitting ratio or zero-pass requirement")

    # Complete 2-loop RGE coverage manifest + SHA-256 + frozen beta recomputation (defeats T4, E01-E03)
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

    vl_decay_ok, vl_diag = _verify_vl_decay_and_fcnc(rge.get("decay"), params, m_d, m_q)

    wall = cosmo["wall"]
    (
        reheating_rates_ok,
        thermal_phi1_unconditional,
        bose_quad_ok,
        tfrag_sens_ok,
        wall_safe,
        regime_thermal_map,
    ) = _verify_reheating_and_walls(cosmo["reheating"], wall, params)

    r1 = (
        full_running and spectrum_ok and mass_hierarchy_ok and thermal_phi1_unconditional
        and counts == {2: 125, 3: 343} and relic_ok and vl_decay_ok
    )

    # Pillar R2: Unconditional reheating (all 9 regimes + physical G_22 + Bose quad + T_frag sens), inflation, walls, GH PQ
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
        and vac_cut > max(sp_w48, sp_cinf, m_u)
        and number(inf.get("mu_3_at_pivot_GeV")) and number(inf.get("mu_HS_at_pivot_GeV"))
    )
    r2 = (
        full_running and counts[2] == 125 and wall_safe and reheating_rates_ok
        and bose_quad_ok and tfrag_sens_ok
        and thermal_phi1_unconditional and inflation_window and pq_restoration_ok
    )

    # Pillar R3: Field-by-field Phi_1 state cross-consistency + full Phi_1+Phi_2 washout & massive VL thresholds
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

    # Enforce full Phi_2 washout, massive Q/D/Phi_2 thresholds, g*_rho in H, and accurate annihilation table
    if kinetic.get("phi2_washout_included") is not True:
        raise ValueError("kinetics.phi2_washout_included must be True")
    if kinetic.get("vl_massive_thresholds_included") is not True:
        raise ValueError("kinetics.vl_massive_thresholds_included must be True")
    if kinetic.get("gstar_rho_used_in_H") is not True:
        raise ValueError("kinetics.gstar_rho_used_in_H must be True")
    ann_err = kinetic.get("annihilation_table_max_rel_err")
    if not (number(ann_err) and 0.0 <= float(ann_err) <= float(GATE["annihilation_table_max_rel_err"])):
        raise ValueError("kinetics.annihilation_table_max_rel_err exceeds tolerance")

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

    neff_3gen_ok = _verify_kinetics_neff_and_tdec(kinetic, kin_phi1)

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

    # Pillar R4: Exact chirality c_hpsi, 14 exact Q[i] Ward/chirality checks, 2x-1x binding, & LIVE AMD-01 re-scoring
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

    heavy_masses = {
        "S": m_s,
        "D": m_d,
        "Q": m_q,
        "PQ_radial": m_pq,
        "Phi1": m_phi1,
        "Phi2": m_phi2,
    }
    rung_scales = {
        "sub_S": 0.5 * m_s,
        "S": m_s,
        "Phi1": m_phi1,
        "2D": m_d,
        "Phi2": m_phi2,
        "2Q": m_q,
        "PQ_radial": m_pq,
        "SMG": float(params["SMG"]),
        "MU": m_u,
    }
    all_7_derived, live_ok, derived_channels = _verify_eft_matching_and_live_scores(
        eft, heavy_masses=heavy_masses, rung_scales=rung_scales
    )
    r4 = all_7_derived and live_ok and eq(eft["c_hh"], 0) and eq(eft["c_R2"], 0)

    pillars = {"R1": bool(r1), "R2": bool(r2), "R3": bool(r3), "R4": bool(r4)}
    if all(pillars.values()):
        verdict = FULL
    elif full_running and all_7_derived and (
        counts != {2: 125, 3: 343}
        or not vl_decay_ok
        or not inflation_window
        or not wall_safe
        or not reheating_rates_ok
        or not bose_quad_ok
        or not tfrag_sens_ok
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
            "bose_and_osc_quadrature": bose_quad_ok,
            "tfrag_2to2_sensitivity": tfrag_sens_ok,
            "relic": relic_ok,
            "VL_decay": vl_decay_ok,
            "VL_rank2_nondegenerate": vl_diag["rank2_no_Qperp_no_Dperp"],
            "charm_LL_Vcs2_verified": vl_diag["charm_LL_Vcs2_verified"],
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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Frozen Wave 51 Track 11 (R5) fail-closed verdict reducer")
    ap.add_argument(
        "evidence_path",
        nargs="?",
        default=str(Path(__file__).resolve().parent / "results" / "evidence.json"),
        help="Path to results/evidence.json",
    )
    args = ap.parse_args(argv)
    ev_path = Path(args.evidence_path).resolve()
    lane_dir = ev_path.parent.parent if ev_path.parent.name == "results" else None
    ev = json.loads(ev_path.read_text())
    out = reduce(ev, lane_dir=lane_dir)
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
