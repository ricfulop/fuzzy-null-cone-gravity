#!/usr/bin/env python3
"""Wave 14 Gate 1: Reverse-Physics Lattice v2 driver.

Compiles the pure-Init Lean file, records its axioms, and cross-checks every Lean
statement against an independent SymPy / NumPy / exact-Fraction computation. Writes
lattice_v2_results.json (strict RFC-8259 JSON) with the node/edge lattice.

Run from anywhere:
    python3 build_lattice_v2.py
"""

from __future__ import annotations

import itertools
import json
import math
import os
import re
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "wave14_reverse_physics_lattice_v2.lean"
OUT_JSON = HERE / "lattice_v2_results.json"
LEAN_BIN = os.environ.get(
    "LEAN_BIN", "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
TRACK4_COMMIT = "a0a5f68"
TRACK4_DIR = "exploratory/wave13_track4_live_observational_tests"
TRACK4_ARCHIVE = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave13-track4-live-observational-tests-2026-12-02"
)
AUDIT13_ARCHIVE = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-cross-family-audit-2026-12-02"
)


def lean_env() -> dict:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def compile_lean(path: Path) -> dict:
    t0 = time.perf_counter()
    proc = subprocess.run(
        [LEAN_BIN, str(path)], capture_output=True, text=True, env=lean_env(), cwd=str(path.parent)
    )
    out = proc.stdout + proc.stderr
    # Join wrapped #print axioms output onto one line per declaration.
    joined = re.sub(r",\n\s+", ", ", out)
    axioms = {}
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", joined):
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    for m in re.finditer(r"'([^']+)' does not depend on any axioms", joined):
        axioms[m.group(1)] = []
    return {
        "returncode": proc.returncode,
        "seconds": round(time.perf_counter() - t0, 3),
        "n_warnings": len(re.findall(r":\d+:\d+: warning", out)),
        "n_errors": len(re.findall(r":\d+:\d+: error", out)),
        "axioms": axioms,
    }


def static_lean_scan(path: Path) -> dict:
    src = path.read_text(encoding="utf-8")
    no_comments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    no_comments = re.sub(r"--[^\n]*", "", no_comments)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", no_comments, flags=re.M)
    printed = re.findall(r"^#print axioms\s+(\S+)", src, flags=re.M)
    return {
        "n_theorems": len(theorems),
        "theorem_names": theorems,
        "printed_axioms_for": printed,
        "has_sorry": bool(re.search(r"\bsorry\b", no_comments)),
        "has_admit": bool(re.search(r"\badmit\b", no_comments)),
        "has_native_decide": "native_decide" in no_comments,
        "has_axiom_decl": bool(re.search(r"^\s*axiom\s", no_comments, flags=re.M)),
        "has_import": bool(re.search(r"^\s*import\s", no_comments, flags=re.M)),
        "n_lines": src.count("\n") + 1,
    }


def read_track4_json(name: str) -> dict:
    """Read a pinned Track 4 result file from git (commit a0a5f68), else from the archive."""
    try:
        root = subprocess.run(
            ["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True, text=True, check=True
        ).stdout.strip()
        txt = subprocess.run(
            ["git", "-C", root, "show", f"{TRACK4_COMMIT}:{TRACK4_DIR}/{name}"],
            capture_output=True, text=True, check=True,
        ).stdout
        return {"source": f"git:{TRACK4_COMMIT}:{TRACK4_DIR}/{name}", "data": json.loads(txt)}
    except (subprocess.CalledProcessError, FileNotFoundError, json.JSONDecodeError):
        return {"source": str(TRACK4_ARCHIVE / name), "data": json.loads((TRACK4_ARCHIVE / name).read_text())}


# ---------------------------------------------------------------------------
# M1: Model C
# ---------------------------------------------------------------------------

def check_model_c() -> dict:
    N, w0, b, Om, Od = sp.symbols("N w0 beta Om Od", real=True)
    ws = w0 + b / 3
    W = 3 * w0 + b
    A = Om + b * Od / W
    B = -b * Od / W
    rho_de = Od * sp.exp(-3 * (1 + ws) * N)
    rho_m = A * sp.exp(-3 * N) + B * sp.exp(-3 * (1 + ws) * N)
    res_de = sp.simplify(sp.diff(rho_de, N) + 3 * (1 + w0) * rho_de + b * rho_de)
    res_m = sp.simplify(sp.diff(rho_m, N) + 3 * rho_m - b * rho_de)
    norm_m = sp.simplify(rho_m.subs(N, 0) - Om)
    om_tilde = sp.simplify(A - (Om + b * Od / W))
    od_tilde = sp.simplify((B + Od) - 3 * w0 * Od / W)
    flat = sp.simplify(A + (B + Od) - (Om + Od))

    # Numerical ODE integration vs the closed-form wCDM map at the Wave 11 benchmarks.
    def e2_ode(om0, w0v, bv, zmax=5.0):
        def rhs(n, y):
            rm, rd = y
            return [-3 * rm + bv * rd, -3 * (1 + w0v) * rd - bv * rd]
        nmin = -math.log(1 + zmax)
        sol = solve_ivp(rhs, (0.0, nmin), [om0, 1 - om0], rtol=1e-12, atol=1e-14, dense_output=True)
        zs = np.linspace(0, zmax, 201)
        ys = sol.sol(-np.log1p(zs))
        return zs, ys[0] + ys[1]

    bench = []
    for w0v, bv in [(-0.85, 0.10), (-0.85, 0.15), (-0.88, 0.15), (-0.95, 0.02), (-1.0, 0.10)]:
        om0 = 0.32
        zs, e2 = e2_ode(om0, w0v, bv)
        wsv = w0v + bv / 3
        Wv = 3 * w0v + bv
        omt = om0 + bv * (1 - om0) / Wv
        odt = 3 * w0v * (1 - om0) / Wv
        e2_w = omt * (1 + zs) ** 3 + odt * (1 + zs) ** (3 * (1 + wsv))
        bench.append({
            "w0_micro": w0v, "beta": bv, "w_shift": wsv,
            "max_rel_err_E2_ode_vs_wcdm_z0_5": float(np.max(np.abs(e2 / e2_w - 1))),
            "one_plus_w_shift": 1 + wsv,
            "never_phantom": bool(1 + wsv >= 0),
        })

    t4 = read_track4_json("front_b_results.json")
    suites = t4["data"]["mcmc_suites"]
    cpl = {}
    for key, label in [("desy5_w0wa", "DESY5"), ("pantheon_w0wa", "PantheonPlus"), ("all5_w0wa", "All5")]:
        p = suites[key]["posteriors"]
        w0m, wam = p["w0"]["median"], p["wa"]["median"]
        one_a1, one_a0 = 1 + w0m, 1 + w0m + wam
        a_cross = 1 + (1 + w0m) / wam
        cpl[label] = {
            "w0_median": w0m, "wa_median": wam,
            "one_plus_w_today": one_a1, "one_plus_w_a0": one_a0,
            "crosses": bool(one_a1 > 0 > one_a0),
            "a_cross": a_cross, "z_cross": 1 / a_cross - 1,
        }
    lean_literals = {"DESY5": (-0.761, -0.798), "PantheonPlus": (-0.851, -0.521), "All5": (-0.832, -0.546)}
    lit_match = {k: bool(abs(cpl[k]["w0_median"] - v[0]) < 6e-4 and abs(cpl[k]["wa_median"] - v[1]) < 6e-4)
                 for k, v in lean_literals.items()}
    return {
        "sympy_residual_rho_de": str(res_de),
        "sympy_residual_rho_m": str(res_m),
        "sympy_normalization_residual": str(norm_m),
        "sympy_om_tilde_residual": str(om_tilde),
        "sympy_od_tilde_residual": str(od_tilde),
        "sympy_flatness_residual": str(flat),
        "ode_vs_wcdm_benchmarks": bench,
        "cpl_recorded_fits": cpl,
        "cpl_source": t4["source"],
        "lean_cpl_literals_match_recorded_medians": lit_match,
    }


# ---------------------------------------------------------------------------
# M2: LIV
# ---------------------------------------------------------------------------

def check_liv() -> dict:
    m_pl = F(122089, 10**5) * 10**19
    xi = F(327, 10**14)
    e_biref = m_pl / (2 * xi)
    e_qg1 = F(10**20)
    m_s = F(1869, 10**3) * 10**17
    t4 = read_track4_json("front_c_results.json")
    verdict = t4["data"]["scale_compatibility_verdict"]
    src_lines = []
    try:
        root = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"],
                              capture_output=True, text=True, check=True).stdout.strip()
        code = subprocess.run(["git", "-C", root, "show",
                               f"{TRACK4_COMMIT}:{TRACK4_DIR}/front_c_heasarc_multimessenger_bounds.py"],
                              capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        code = (TRACK4_ARCHIVE / "front_c_heasarc_multimessenger_bounds.py").read_text()
    for i, line in enumerate(code.splitlines(), 1):
        if "lorentz_invariant_a3_eq_0_required_by_data" in line:
            src_lines.append({"line": i, "text": line.strip()})
    literal_true = any(re.search(r'"lorentz_invariant_a3_eq_0_required_by_data"\s*:\s*True\s*,?$', s["text"])
                       for s in src_lines)
    # Countermodel: xi = min(bounds)/2 passes every recorded bound and is nonzero.
    bounds = [float(xi), float(m_pl / e_qg1)]
    xi_cm = min(bounds) / 2
    return {
        "E_QG_biref_GeV_from_literals": float(e_biref),
        "ratio_EQG1_over_Ms": float(e_qg1 / m_s),
        "xi_bound_from_grb_tof": float(m_pl / e_qg1),
        "countermodel_xi": xi_cm,
        "countermodel_passes_all_bounds": bool(all(abs(xi_cm) <= e for e in bounds)),
        "countermodel_nonzero": bool(xi_cm != 0),
        "track4_verdict_flag_value": verdict.get("lorentz_invariant_a3_eq_0_required_by_data"),
        "track4_verdict_flag_source_lines": src_lines,
        "track4_verdict_flag_is_hardcoded_literal": bool(literal_true),
        "track4_source": t4["source"],
    }


# ---------------------------------------------------------------------------
# M3: corner pullback and Ward closure
# ---------------------------------------------------------------------------

def nu_num(l: int) -> int:
    return ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) ** 2


def nu_den(l: int) -> int:
    return 6 * (l - 1) * l ** 2 * (l + 1) ** 2 * (l + 2)


def check_corner() -> dict:
    u = sp.symbols("u")
    lhs = 4 * (2 * u - u ** 2 - sp.Rational(3, 4) * (u * (2 - u)) ** 2)
    rhs = u * (2 - u) * (3 * (u - 1) ** 2 + 1)
    fac_res = sp.expand(lhs - rhs)
    # From the physical form with Omega = 2 pi u, sin^2 = u(2-u):
    a = sp.symbols("alpha", positive=True)
    omega = 2 * sp.pi * (1 - sp.cos(a))
    phys = omega - omega ** 2 / (4 * sp.pi) - sp.Rational(3, 4) * sp.pi * sp.sin(a) ** 4
    phys_res = sp.simplify(phys - sp.pi / 4 * rhs.subs(u, 1 - sp.cos(a)))
    l = sp.symbols("l")
    Nl = ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) ** 2
    Dl = 6 * (l - 1) * l ** 2 * (l + 1) ** 2 * (l + 2)
    lower_poly = sp.expand(3 * Nl - 32 * Dl)
    n = sp.symbols("n")
    decr = sp.Poly(sp.expand((Nl * Dl.subs(l, l + 1) - Nl.subs(l, l + 1) * Dl).subs(l, n + 2)), n)
    mp.mp.dps = 40
    pi2 = mp.pi ** 2
    nu = {L: float(mp.sqrt(mp.mpf(nu_num(L)) / (pi2 * nu_den(L)))) for L in [2, 3, 4, 5, 10, 50, 100, 302, 400, 1000]}
    nu_inf = mp.sqrt(mp.mpf(32) / (3 * pi2))
    first_below = None
    for L in range(2, 5000):
        if mp.sqrt(mp.mpf(nu_num(L)) / (pi2 * nu_den(L))) < mp.mpf("1.0396"):
            first_below = L
            break
    lean400 = F(nu_num(400)) < F(10396, 10000) ** 2 * F(98696, 10000) * nu_den(400)
    return {
        "capvar_factorization_residual": str(fac_res),
        "capvar_physical_form_residual": str(phys_res),
        "capvar_values": {"u0": 0.0, "u1_hemisphere": 1.0, "u2_full_sphere": 0.0},
        "lower_bound_poly": str(lower_poly),
        "decreasing_poly_coeffs_in_n": [int(c) for c in decr.all_coeffs()],
        "decreasing_poly_all_positive": bool(all(int(c) > 0 for c in decr.all_coeffs())),
        "nu_values": {str(k): v for k, v in nu.items()},
        "nu_inf": float(nu_inf),
        "nu_2": nu[2],
        "first_l_with_nu_below_1p0396": first_below,
        "lean_l400_rational_certificate_holds": bool(lean400),
        "nu_num_den_400": [nu_num(400), nu_den(400)],
        "pi_22_7_sq_le_32_3": bool(F(22, 7) ** 2 <= F(32, 3)),
    }


def check_ward() -> dict:
    """Numerical Ward closure J + Q = 0 for random brackets and projectors."""
    rng = np.random.default_rng(20261202)

    def closure(br, P, dim, trials=50):
        worst_sum, worst_j = 0.0, 0.0
        for _ in range(trials):
            a, b, c = (rng.standard_normal(dim) for _ in range(3))
            brL = lambda x, y: P @ br(x, y)
            J = brL(brL(a, b), c) + brL(brL(b, c), a) + brL(brL(c, a), b)
            leak = lambda x: x - P @ x
            Q = (P @ br(leak(br(a, b)), c) + P @ br(leak(br(b, c)), a) + P @ br(leak(br(c, a)), b))
            worst_sum = max(worst_sum, float(np.max(np.abs(J + Q))))
            worst_j = max(worst_j, float(np.max(np.abs(J))))
        return worst_sum, worst_j

    # so(3) with an oblique projector.
    Po = np.array([[0, -1, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    so3 = closure(np.cross, Po, 3)
    # gl(3) commutator with a random rank-5 idempotent on the 9-dim space.
    X = rng.standard_normal((9, 5))
    Y = rng.standard_normal((5, 9))
    Pg = X @ np.linalg.inv(Y @ X) @ Y

    def comm(x, y):
        A, B = x.reshape(3, 3), y.reshape(3, 3)
        return (A @ B - B @ A).reshape(9)

    gl3 = closure(comm, Pg, 9)
    # Exact so(3) instance used in Lean.
    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    def proj(a):
        return (-a[1], a[1], a[2])

    def add(*vs):
        return tuple(sum(x) for x in zip(*vs))

    def sub(x, y):
        return tuple(p - q for p, q in zip(x, y))

    a, b, c = (-1, -1, -1), (-1, -1, 0), (-1, 0, -1)
    brL = lambda x, y: proj(cross(x, y))
    J = add(brL(brL(a, b), c), brL(brL(b, c), a), brL(brL(c, a), b))
    Q = add(proj(cross(sub(cross(a, b), proj(cross(a, b))), c)),
            proj(cross(sub(cross(b, c), proj(cross(b, c))), a)),
            proj(cross(sub(cross(c, a), proj(cross(c, a))), b)))
    # Orthogonal coordinate projectors never leak in so(3): Jacobiator identically zero.
    Pc = np.diag([1.0, 1.0, 0.0])
    so3_orth = closure(np.cross, Pc, 3)
    return {
        "so3_oblique_max_abs_J_plus_Q": so3[0],
        "so3_oblique_max_abs_J": so3[1],
        "gl3_random_idempotent_max_abs_J_plus_Q": gl3[0],
        "gl3_random_idempotent_max_abs_J": gl3[1],
        "so3_coordinate_projector_max_abs_J": so3_orth[1],
        "exact_instance_J": list(J),
        "exact_instance_Q": list(Q),
        "exact_instance_J_plus_Q": list(add(J, Q)),
    }


# ---------------------------------------------------------------------------
# M4: island versus box
# ---------------------------------------------------------------------------

def check_island() -> dict:
    tri = [((0, -1), 0), ((1, 0), 4), ((-1, 1), 0)]

    def in_tri(p):
        return all(a[0] * p[0] + a[1] * p[1] <= c for a, c in tri)

    grid = [(F(i, 4), F(j, 4)) for i in range(0, 17) for j in range(0, 17)]
    box_only = [p for p in grid if not in_tri(p)]
    g0s, g2s = F(36442, 10000), F(22388, 10000)
    smax_nj, smax_std, ceil_nj = F(1516, 1000), F(1655, 1000), F(37932, 10000)
    d = json.loads((AUDIT13_ARCHIVE / "audit_probe_results.json").read_text())
    bm = d["p2s_module2b_benchmark"]
    audit = {
        "source": str(AUDIT13_ARCHIVE / "audit_probe_results.json") + ":p2s_module2b_benchmark",
        "point_g0_g2": bm["point_g0_g2_a3"][:2],
        "slice_g2_max_std": bm["std"]["slice_g2_max"],
        "slice_g2_max_no_j0": bm["no_j0"]["slice_g2_max"],
        "certified_infeasible_std": bm["std"]["certified_infeasible"],
        "certified_infeasible_no_j0": bm["no_j0"]["certified_infeasible"],
        "claimed_1d_ceiling_R8_noj0_g2": bm["claimed_1d_ceiling_R8_noj0_g2"],
    }
    audit["lean_literals_match"] = bool(
        abs(audit["point_g0_g2"][0] - float(g0s)) < 5e-5 and abs(audit["point_g0_g2"][1] - float(g2s)) < 5e-5
        and abs(audit["slice_g2_max_no_j0"] - float(smax_nj)) < 5e-4
        and abs(audit["slice_g2_max_std"] - float(smax_std)) < 5e-4
        and abs(audit["claimed_1d_ceiling_R8_noj0_g2"] - float(ceil_nj)) < 1e-9)
    # Lean uses rounded slice maxima; rounding must not flip the exclusion.
    audit["exclusion_robust_to_rounding"] = bool(
        audit["point_g0_g2"][1] > audit["slice_g2_max_no_j0"] + 5e-4
        and audit["point_g0_g2"][1] > audit["slice_g2_max_std"] + 5e-4)
    return {
        "triangle_grid_points": len(grid),
        "box_but_not_island_points_on_quarter_grid": len(box_only),
        "box_but_not_island_fraction": len(box_only) / len(grid),
        "p_1_3_in_triangle": in_tri((1, 3)),
        "p2s_c1_g2_over_slice_max_no_j0": float(g2s / smax_nj),
        "p2s_c1_g2_over_slice_max_std": float(g2s / smax_std),
        "p2s_c1_g2_below_box_ceiling": bool(g2s <= ceil_nj),
        "g0_star": float(g0s),
        "audit13": audit,
    }


# ---------------------------------------------------------------------------
# Lattice
# ---------------------------------------------------------------------------

NODES = [
    # module, id, label, scope
    ("M1", "MC", "Model C coupled system (Q = beta H rho_DE)", "FLRW background, no regulator"),
    ("M1", "WCDM", "Constant-w wCDM, w_shift = w0 + beta/3", "FLRW background, no regulator"),
    ("M1", "NOCROSS", "No crossing of w = -1", "FLRW background, no regulator"),
    ("M1", "GHOSTFREE", "Ghost-free prior w0 >= -1, beta >= 0", "FLRW background, no regulator"),
    ("M1", "NEVERPH", "Never phantom: 1 + w_shift >= 0", "FLRW background, no regulator"),
    ("M1", "CPLCROSS", "CPL crossing (DESY5, Pantheon+, All-5 fits)", "CPL parametrization"),
    ("M1", "ENDPTS", "Endpoint signs of 1+w0 and 1+w0+wa differ", "CPL parametrization"),
    ("M2", "LIVB", "Finite bounds |xi| <= eps (GRB 221009A, IXPE)", "photon dim-5 dispersion EFT"),
    ("M2", "XI0", "Exact xi = 0", "photon dim-5 dispersion EFT"),
    ("M2", "ALLEPS", "|xi| <= eps for every eps > 0", "photon dim-5 dispersion EFT"),
    ("M2", "SYM", "Exact P/CPT symmetry xi -> -xi", "photon dim-5 dispersion EFT"),
    ("M2", "BIREF0", "Birefringence zero at all energies", "photon dim-5 dispersion EFT"),
    ("M2", "A3", "Graviton cubic coefficient a3", "Lorentz-invariant (g0, g2, a3) sector"),
    ("M3", "PULL", "Linearized TT corner pullback", "Track 1 continuum linearized TT"),
    ("M3", "FULLV0", "Full-sphere area variance = 0", "Track 1 continuum linearized TT"),
    ("M3", "MONO0", "Monopole empty: C_0 = 0", "Track 1 continuum linearized TT"),
    ("M3", "MIXED", "All l >= 2 modes mixed, nu_l in (1.03960, 1.13706]", "Track 1 continuum linearized TT"),
    ("M3", "WARD", "W3 + Q-flux = 0", "band-L truncation of any Lie bracket"),
    ("M3", "W30", "W3 = 0", "band-L truncation of any Lie bracket"),
    ("M3", "Q0", "Q-flux = 0", "band-L truncation of any Lie bracket"),
    ("M4", "ISL", "Convex island membership", "Wave 12 R = 8 partial-wave SDP"),
    ("M4", "BOX", "Per-coordinate bounding-box test", "Wave 12 R = 8 partial-wave SDP"),
    ("M4", "AXIS4", "Support test on 4 axis directions", "Wave 12 R = 8 partial-wave SDP"),
    ("M4", "SLICE", "Slice-maximum certificate excludes point", "Wave 12 R = 8 partial-wave SDP"),
    ("M4", "FARKAS", "Lifted Farkas certificate excludes point", "Wave 12 R = 8 partial-wave SDP"),
]

EDGES = [
    # src, dst, type, lean theorem
    ("MC", "WCDM", "iff", "ModelC.modelC_ansatz_iff_wcdm_map"),
    ("WCDM", "NOCROSS", "implies", "ModelC.modelC_no_phantom_crossing"),
    ("GHOSTFREE", "NEVERPH", "implies", "ModelC.modelC_ghost_free_never_phantom"),
    ("CPLCROSS", "ENDPTS", "iff", "ModelC.cpl_crossing_iff_endpoints"),
    ("CPLCROSS", "WCDM", "independent", "ModelC.cpl_with_running_not_modelC"),
    ("XI0", "ALLEPS", "iff", "LIV.xi_zero_iff_every_bound"),
    ("XI0", "SYM", "iff", "LIV.xi_zero_iff_symmetric"),
    ("XI0", "BIREF0", "iff", "LIV.biref_vanishes_iff_xi_zero"),
    ("LIVB", "XI0", "independent", "LIV.finitely_many_bounds_admit_nonzero_xi"),
    ("LIVB", "A3", "independent", "LIV.a3_independent_of_photon_bounds"),
    ("PULL", "FULLV0", "implies", "Corner.capVar_special_values"),
    ("FULLV0", "MONO0", "iff", "Corner.fullSphereVar_zero_iff_monopole_empty"),
    ("PULL", "MIXED", "implies", "Corner.nu_mixed_of_pi_bound"),
    ("W30", "Q0", "iff", "Corner.LieTrunc.w3_zero_iff_qflux_zero"),
    ("WARD", "MONO0", "independent", "Corner.ward_closure_independent_of_corner_data"),
    ("WARD", "MIXED", "independent", "Corner.ward_closure_independent_of_corner_data"),
    ("ISL", "BOX", "implies", "Island.box_necessary"),
    ("BOX", "AXIS4", "iff", "Island.box_iff_axis_support"),
    ("BOX", "ISL", "independent", "Island.box_not_sufficient"),
    ("SLICE", "ISL", "excludes", "Island.slice_certificate_excludes"),
    ("FARKAS", "ISL", "excludes", "Island.lifted_farkas_excludes"),
]

STATUS_NODES = [
    {"id": "T2ARC", "label": "Track 2: 119 of 132 exact-loop solves PrimalInfeasible (+12 InsufficientProgress, +1 NumericalError)",
     "machine_checked": False, "note": "Solver statuses, not Farkas certificates; recorded as an open node, not an obstruction."},
    {"id": "V1", "label": "Lattice v1 (d0e2d6f): 17 theorems over Base4DQG", "machine_checked": True,
     "note": "Not imported; audited separately in audit_revphys_paper2/."},
]


def main() -> None:
    t0 = time.perf_counter()
    lean = compile_lean(LEAN_FILE)
    scan = static_lean_scan(LEAN_FILE)
    ns = "W14LatticeV2."
    bad_axioms = {k: v for k, v in lean["axioms"].items() if not set(v) <= ALLOWED_AXIOMS}
    edges = []
    for s, d, typ, thm in EDGES:
        full = ns + thm
        edges.append({"src": s, "dst": d, "type": typ, "lean_theorem": full,
                      "axioms": lean["axioms"].get(full), "checked": full in lean["axioms"] and full not in bad_axioms})
    results = {
        "module": "wave14_gate1_lattice_v2",
        "lean_file": LEAN_FILE.name,
        "lean_compile": lean,
        "lean_static": scan,
        "lean_axioms_outside_standard": bad_axioms,
        "model_c": check_model_c(),
        "liv": check_liv(),
        "corner": check_corner(),
        "ward": check_ward(),
        "island": check_island(),
        "lattice": {
            "nodes": [{"module": m, "id": i, "label": lab, "scope": sc} for m, i, lab, sc in NODES],
            "edges": edges,
            "status_nodes": STATUS_NODES,
            "edge_type_counts": {t: sum(1 for e in edges if e["type"] == t)
                                 for t in ("iff", "implies", "independent", "excludes")},
        },
        "elapsed_sec": None,
    }
    results["elapsed_sec"] = round(time.perf_counter() - t0, 2)
    OUT_JSON.write_text(json.dumps(results, indent=2, allow_nan=False, sort_keys=False) + "\n", encoding="utf-8")
    ok = lean["returncode"] == 0 and lean["n_warnings"] == 0 and lean["n_errors"] == 0 and not bad_axioms
    print(f"Lean: rc={lean['returncode']} warnings={lean['n_warnings']} errors={lean['n_errors']} "
          f"theorems={scan['n_theorems']} printed={len(lean['axioms'])} ({lean['seconds']} s)")
    print(f"edges: {results['lattice']['edge_type_counts']}  all checked: {all(e['checked'] for e in edges)}")
    print(f"wrote {OUT_JSON.name} in {results['elapsed_sec']} s")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
