"""Full dual-engine reproduction, figures, Lean verification, and handoff builder for Lane E-Axiverse-fa."""

from __future__ import annotations

import decimal
import hashlib
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import lean_check  # noqa: E402
import verdict  # noqa: E402

PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_PDF_FONTS = frozenset({"ArialMT", "Arial-BoldMT"})
FREEZE_COMMIT = "67e39a20d3a81ce9aa9762fc38b91b1f6ddfb312"
VERDICT_FREEZE_SHA256 = "bab361e52ab8a2967e58198a8f6cc664e890fc766a59958acec5348ddbaad990"
VERDICT_AMENDMENT = "AMD-01"

plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _plain_sci_formatter(val: float, _pos: Any = None) -> str:
    if val <= 0.0:
        return "0"
    exp = int(round(math.log10(val)))
    if abs(math.log10(val) - exp) < 1e-6:
        if -2 <= exp <= 3:
            if exp >= 0:
                return f"{int(round(val))}"
            return f"{val:.{abs(exp)}f}"
        return f"1e{exp}"
    return f"{val:.2g}"


def verify_pdf_fonts_arial_only(pdf_path: Path) -> list[str]:
    """Run pdffonts, strip subset prefixes (XXXXXX+), and verify only ArialMT/Arial-BoldMT."""
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = proc.stdout.strip().splitlines()
    fonts: list[str] = []
    for line in lines[2:]:
        stripped = line.strip()
        if not stripped:
            continue
        raw_name = stripped.split()[0]
        base_name = raw_name.split("+", 1)[1] if "+" in raw_name else raw_name
        fonts.append(base_name)
    if not fonts:
        raise RuntimeError(f"No embedded fonts found in {pdf_path}")
    bad = [f for f in fonts if f not in ALLOWED_PDF_FONTS]
    if bad:
        raise RuntimeError(f"Disallowed PDF fonts in {pdf_path}: {bad} (all={fonts})")
    return sorted(set(fonts))


# ==============================================================================
# Engine B: Completely independent 50-digit Decimal reference implementation
# ==============================================================================

def _dec_pi(ctx: decimal.Context) -> decimal.Decimal:
    """Compute pi to 50 digits via Machin's formula in Decimal."""
    with decimal.localcontext(ctx):
        def arctan(x: decimal.Decimal) -> decimal.Decimal:
            x2 = x * x
            term = x
            total = x
            k = 1
            while True:
                term = -term * x2
                add = term / decimal.Decimal(2 * k + 1)
                if add == 0:
                    break
                total += add
                k += 1
            return total

        return decimal.Decimal(16) * arctan(decimal.Decimal(1) / decimal.Decimal(5)) - decimal.Decimal(4) * arctan(
            decimal.Decimal(1) / decimal.Decimal(239)
        )


def _dec_bh_bounds(bh: dict[str, Any], constants: dict[str, Any], rules: dict[str, Any]) -> dict[str, float]:
    """Independent 50-digit Decimal BH exclusion window & 2*f_CD curve computation."""
    ctx = decimal.Context(prec=55)
    with decimal.localcontext(ctx):
        D = decimal.Decimal
        m_c = D(str(bh["mass_Msun"]))
        m_lo_bh = m_c - D(str(bh["mass_err_minus"]))
        m_hi_bh = m_c + D(str(bh["mass_err_plus"]))
        a_lo = D(str(bh.get("spin_lower_2sigma", bh.get("spin_lower_3sigma"))))
        t_eff = min(D(str(bh["age_low_yr"])), D(str(constants["salpeter_timescale_yr"])))
        t_hi = min(D(str(bh["age_high_yr"])), D(str(constants["salpeter_timescale_yr"])))
        p_orb = D(str(bh["P_orb_days"]))
        m_comp_hi = D(str(bh["M_comp_Msun"])) + D(str(bh.get("M_comp_err_plus", 0.0)))

        e_sun = D(str(constants["solar_gravitational_energy_eV"]))
        hbar = D(str(constants["hbar_eV_s"]))
        sec_yr = D(str(constants["sec_per_julian_year"]))
        alpha_m1 = D(str(rules["m1_perturbative_alpha_max"]))
        efold_req = D(str(rules["efold_requirement"]))
        bin_pref = D(str(rules["binary_disruption_prefactor"]))
        safety = D(str(rules["f_CD_safety_margin_factor"]))
        quench = D(str(rules["quenched_safety_factor_below_f_CD"]))
        a_max_cap = D(str(rules["a_max_physical_cap"]))

        f_ref = D(str(rules["f_CD_reference_GeV"]))
        t_ref = D(str(rules["f_CD_t_ref_yr"]))
        mu_ref = D(str(rules["f_CD_mu_ref_eV"]))
        alpha_ref = D(str(rules["f_CD_alpha_ref"]))
        a_ref = D(str(rules["f_CD_a_ref"]))

        r_plus = D(1) + (D(1) - a_lo * a_lo).sqrt()
        alpha_sr_cap = a_lo / (D(2) * r_plus)

        exp2_9 = D(2) / D(9)
        exp1_9 = D(1) / D(9)
        alpha_bin = (
            bin_pref
            * (m_lo_bh ** exp2_9)
            * (p_orb ** (-exp2_9))
            * (a_lo ** (-exp1_9))
            * ((D(1) + m_comp_hi / m_lo_bh) ** exp1_9)
        )

        def efold(m_eV: decimal.Decimal, mass: decimal.Decimal) -> decimal.Decimal:
            alpha = mass * m_eV / e_sun
            gap = a_lo - D(2) * alpha * r_plus
            if gap <= 0:
                return D(0)
            rate = (D(1) / D(24)) * (alpha ** 8) * m_eV * gap
            return (rate / hbar) * sec_yr * t_eff

        def two_fcd(m_eV: decimal.Decimal) -> decimal.Decimal:
            alpha = m_lo_bh * m_eV / e_sun
            fcd = (
                f_ref
                * ((t_ref / t_eff) ** D("0.5"))
                * ((mu_ref / m_eV) ** D("0.5"))
                * ((alpha_ref / alpha) ** D("2.5"))
                * ((a_ref / a_lo) ** D("0.75"))
            )
            return safety * fcd

        def quench_fcd(m_eV: decimal.Decimal) -> decimal.Decimal:
            alpha = m_hi_bh * m_eV / e_sun
            fcd = (
                f_ref
                * ((t_ref / t_hi) ** D("0.5"))
                * ((mu_ref / m_eV) ** D("0.5"))
                * ((alpha_ref / alpha) ** D("2.5"))
                * ((a_ref / a_max_cap) ** D("0.75"))
            )
            return quench * fcd

        # Lower edge: max of binary-disruption mass at M_lo and e-fold=180 mass at M_lo
        m_bin_floor = alpha_bin * e_sun / m_lo_bh
        # Efold increases on (0, alpha_peak), so bisect [m_bin_floor * 0.1, min(alpha_m1, alpha_sr_cap) * 0.5 * e_sun / m_lo_bh]
        lo = m_bin_floor * D("0.05")
        hi = min(alpha_m1, alpha_sr_cap) * D("0.5") * e_sun / m_lo_bh
        if efold(lo, m_lo_bh) < efold_req:
            for _ in range(160):
                mid = (lo + hi) / D(2)
                if efold(mid, m_lo_bh) > efold_req:
                    hi = mid
                else:
                    lo = mid
            m_ef_lo = hi
        else:
            m_ef_lo = lo
        m_edge_lo = max(m_bin_floor, m_ef_lo)

        # Upper edge: alpha(m, M_hi) <= min(alpha_m1, alpha_sr_cap) and efold(m, M_hi) > 180
        m_alpha_cap = min(alpha_m1, alpha_sr_cap) * e_sun / m_hi_bh
        if efold(m_alpha_cap, m_hi_bh) > efold_req:
            m_edge_hi = m_alpha_cap
        else:
            lo = min(alpha_m1, alpha_sr_cap) * D("0.5") * e_sun / m_hi_bh
            hi = m_alpha_cap
            for _ in range(160):
                mid = (lo + hi) / D(2)
                if efold(mid, m_hi_bh) > efold_req:
                    lo = mid
                else:
                    hi = mid
            m_edge_hi = lo

        return {
            "m_lo_eV": float(m_edge_lo),
            "m_hi_eV": float(m_edge_hi),
            "two_f_cd_at_m_lo_GeV": float(two_fcd(m_edge_lo)),
            "two_f_cd_at_m_hi_GeV": float(two_fcd(m_edge_hi)),
            "quenched_005_f_cd_at_m_hi_GeV": float(quench_fcd(m_edge_hi)),
            "alpha_bin_lo": float(alpha_bin),
            "alpha_sr_cap": float(alpha_sr_cap),
        }


def _dec_solve_tau(
    target_m_eV: float, lam_uv_GeV: float, constants: dict[str, Any]
) -> tuple[float, float]:
    """Solve m_a(tau, Lambda_UV) = target_m_eV to 50 digits."""
    ctx = decimal.Context(prec=55)
    with decimal.localcontext(ctx):
        D = decimal.Decimal
        pi = _dec_pi(ctx)
        sqrt2 = D(2).sqrt()
        norm = D(2) * pi * sqrt2
        m_pl = D(str(constants["reduced_planck_mass_GeV"]))
        lam = D(str(lam_uv_GeV))
        target = D(str(target_m_eV))

        def m_of_tau(tau: decimal.Decimal) -> decimal.Decimal:
            return ((lam * lam * norm * tau / m_pl) * (-pi * tau).exp()) * D("1e9")

        lo = D("1.0")
        hi = D("120.0")
        for _ in range(180):
            mid = (lo + hi) / D(2)
            if m_of_tau(mid) > target:
                lo = mid
            else:
                hi = mid
        tau_sol = (lo + hi) / D(2)
        f_sol = m_pl / (norm * tau_sol)
        return (float(tau_sol), float(f_sol))


# ==============================================================================
# Engine A: Float64 + verdict.py implementation
# ==============================================================================

def _eng_a_bh_bounds(bh: dict[str, Any], constants: dict[str, Any], rules: dict[str, Any]) -> dict[str, float]:
    p = verdict._bh_conservative_params(bh, float(constants["salpeter_timescale_yr"]))
    m_bh_lo, m_bh_hi = p["m_lo"], p["m_hi"]
    a_lo = p["a_lo"]
    t_eff = p["t_eff"]
    t_hi = p["t_hi"]
    e_sun = float(constants["solar_gravitational_energy_eV"])
    alpha_m1 = float(rules["m1_perturbative_alpha_max"])
    efold_req = float(rules["efold_requirement"])
    bin_pref = float(rules["binary_disruption_prefactor"])
    safety = float(rules["f_CD_safety_margin_factor"])
    quench = float(rules["quenched_safety_factor_below_f_CD"])
    a_max_cap = float(rules["a_max_physical_cap"])

    alpha_sr_cap = verdict.kerr_omega_horizon(a_lo)
    alpha_bin = verdict.binary_tidal_alpha_min(m_bh_lo, a_lo, p["p_orb"], p["m_comp_hi"], bin_pref)
    m_bin_floor = alpha_bin * e_sun / m_bh_lo

    def efold(m_eV: float, mass: float) -> float:
        return verdict.gamma_211_sr_per_yr(m_eV, mass, a_lo, constants) * t_eff

    lo = m_bin_floor * 0.05
    hi = min(alpha_m1, alpha_sr_cap) * 0.5 * e_sun / m_bh_lo
    if efold(lo, m_bh_lo) < efold_req:
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if efold(mid, m_bh_lo) > efold_req:
                hi = mid
            else:
                lo = mid
        m_ef_lo = hi
    else:
        m_ef_lo = lo
    m_edge_lo = max(m_bin_floor, m_ef_lo)

    m_alpha_cap = min(alpha_m1, alpha_sr_cap) * e_sun / m_bh_hi
    if efold(m_alpha_cap, m_bh_hi) > efold_req:
        m_edge_hi = m_alpha_cap
    else:
        lo = min(alpha_m1, alpha_sr_cap) * 0.5 * e_sun / m_bh_hi
        hi = m_alpha_cap
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if efold(mid, m_bh_hi) > efold_req:
                lo = mid
            else:
                hi = mid
        m_edge_hi = lo

    two_fcd_lo = safety * verdict.f_cd_spindown_cutoff_GeV(m_edge_lo, m_bh_lo, a_lo, t_eff, constants, rules)
    two_fcd_hi = safety * verdict.f_cd_spindown_cutoff_GeV(m_edge_hi, m_bh_lo, a_lo, t_eff, constants, rules)
    quench_hi = quench * verdict.f_cd_spindown_cutoff_GeV(m_edge_hi, m_bh_hi, a_max_cap, t_hi, constants, rules)
    return {
        "m_lo_eV": m_edge_lo,
        "m_hi_eV": m_edge_hi,
        "two_f_cd_at_m_lo_GeV": two_fcd_lo,
        "two_f_cd_at_m_hi_GeV": two_fcd_hi,
        "quenched_005_f_cd_at_m_hi_GeV": quench_hi,
        "t_eff_yr": t_eff,
        "a_lo": a_lo,
        "m_bh_lo": m_bh_lo,
        "m_bh_hi": m_bh_hi,
    }


def _eng_a_solve_tau(target_m_eV: float, lam_uv_GeV: float, constants: dict[str, Any]) -> tuple[float, float]:
    lo, hi = 1.0, 120.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        m_iv, _ = verdict.map_tau_to_axion_box((mid, mid), (lam_uv_GeV, lam_uv_GeV), constants)
        if m_iv[0] > target_m_eV:
            lo = mid
        else:
            hi = mid
    tau_sol = 0.5 * (lo + hi)
    _, f_iv = verdict.map_tau_to_axion_box((tau_sol, tau_sol), (lam_uv_GeV, lam_uv_GeV), constants)
    return (tau_sol, f_iv[0])


def compute_all_corridors(gate: dict[str, Any]) -> dict[str, Any]:
    """Compute all BHSR, string tau_a, QCD axion, and ULA tables with dual-engine checks."""
    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
    t_sal = float(constants["salpeter_timescale_yr"])

    conservative_bhs = {k: v for k, v in catalog.items() if v.get("role") == "conservative_day0_screen"}
    per_bh: dict[str, Any] = {}
    max_rel_err = 0.0

    for name, bh in conservative_bhs.items():
        ea = _eng_a_bh_bounds(bh, constants, rules)
        eb = _dec_bh_bounds(bh, constants, rules)
        for key in ("m_lo_eV", "m_hi_eV", "two_f_cd_at_m_lo_GeV", "two_f_cd_at_m_hi_GeV", "quenched_005_f_cd_at_m_hi_GeV"):
            rel = abs(ea[key] - eb[key]) / abs(eb[key])
            if rel > max_rel_err:
                max_rel_err = rel
        per_bh[name] = {
            **ea,
            "engine_b_m_lo_eV": eb["m_lo_eV"],
            "engine_b_m_hi_eV": eb["m_hi_eV"],
        }

    # Conservative 5-BH union window
    union_m_min = min(v["m_lo_eV"] for v in per_bh.values())
    union_m_max = max(v["m_hi_eV"] for v in per_bh.values())

    grid_masses = np.geomspace(union_m_min * (1.0 + 1e-9), union_m_max * (1.0 - 1e-9), 450)
    union_curve_m: list[float] = []
    union_curve_2fcd: list[float] = []
    union_curve_quench: list[float] = []
    global_min_2fcd = float("inf")
    global_min_mass = 0.0
    global_min_bh = ""

    for m_val in grid_masses:
        m_f = float(m_val)
        active_2fcd: list[tuple[float, str]] = []
        active_quench: list[float] = []
        for bh_name, bh in conservative_bhs.items():
            b_info = per_bh[bh_name]
            p = verdict._bh_conservative_params(bh, t_sal)
            quench_val = float(rules["quenched_safety_factor_below_f_CD"]) * verdict.f_cd_spindown_cutoff_GeV(
                m_f, p["m_hi"], float(rules["a_max_physical_cap"]), p["t_hi"], constants, rules
            )
            active_quench.append(quench_val)
            if b_info["m_lo_eV"] < m_f < b_info["m_hi_eV"]:
                two_fcd = float(rules["f_CD_safety_margin_factor"]) * verdict.f_cd_spindown_cutoff_GeV(
                    m_f, p["m_lo"], p["a_lo"], p["t_eff"], constants, rules
                )
                active_2fcd.append((two_fcd, bh_name))
        if active_2fcd:
            min_f, min_bh = min(active_2fcd, key=lambda x: x[0])
            union_curve_m.append(m_f)
            union_curve_2fcd.append(min_f)
            union_curve_quench.append(min(active_quench))
            if min_f < global_min_2fcd:
                global_min_2fcd = min_f
                global_min_mass = m_f
                global_min_bh = min_bh

    # Verify exact global min of 2*f_CD at each BH's m_hi_eV too
    for bh_name, b_info in per_bh.items():
        if b_info["two_f_cd_at_m_hi_GeV"] < global_min_2fcd:
            global_min_2fcd = b_info["two_f_cd_at_m_hi_GeV"]
            global_min_mass = b_info["m_hi_eV"]
            global_min_bh = bh_name

    # Compute string instanton forbidden tau_a windows
    m_pl = float(constants["reduced_planck_mass_GeV"])
    lambda_grid_GeV = [1.0e14, 1.0e15, 1.0e16, 1.0e17, m_pl]
    tau_corridors: list[dict[str, Any]] = []

    def min_2fcd_at_mass(m_f: float) -> float | None:
        vals: list[float] = []
        for bh_name, bh in conservative_bhs.items():
            b_info = per_bh[bh_name]
            if b_info["m_lo_eV"] < m_f < b_info["m_hi_eV"]:
                p = verdict._bh_conservative_params(bh, t_sal)
                vals.append(
                    float(rules["f_CD_safety_margin_factor"])
                    * verdict.f_cd_spindown_cutoff_GeV(m_f, p["m_lo"], p["a_lo"], p["t_eff"], constants, rules)
                )
        return min(vals) if vals else None

    for lam_uv in lambda_grid_GeV:
        tau_lo_a, f_lo_a = _eng_a_solve_tau(union_m_max * (1.0 - 1e-6), lam_uv, constants)
        tau_hi_a, f_hi_a = _eng_a_solve_tau(union_m_min * (1.0 + 1e-6), lam_uv, constants)
        tau_lo_b, f_lo_b = _dec_solve_tau(union_m_max * (1.0 - 1e-6), lam_uv, constants)
        tau_hi_b, f_hi_b = _dec_solve_tau(union_m_min * (1.0 + 1e-6), lam_uv, constants)
        for va, vb in ((tau_lo_a, tau_lo_b), (tau_hi_a, tau_hi_b), (f_lo_a, f_lo_b), (f_hi_a, f_hi_b)):
            rel = abs(va - vb) / abs(vb)
            if rel > max_rel_err:
                max_rel_err = rel

        # Verify unquenched margin ratio across 60 points inside [tau_lo, tau_hi]
        min_margin = float("inf")
        for idx in range(60):
            tau_val = tau_lo_a + (tau_hi_a - tau_lo_a) * (idx + 0.5) / 60.0
            m_iv, f_iv = verdict.map_tau_to_axion_box((tau_val, tau_val), (lam_uv, lam_uv), constants)
            floor_2fcd = min_2fcd_at_mass(m_iv[0])
            if floor_2fcd is not None:
                ratio = f_iv[0] / floor_2fcd
                if ratio < min_margin:
                    min_margin = ratio

        tau_corridors.append(
            {
                "lambda_uv_GeV": lam_uv,
                "tau_lo": tau_lo_a,
                "tau_hi": tau_hi_a,
                "f_a_at_tau_lo_GeV": f_lo_a,
                "f_a_at_tau_hi_GeV": f_hi_a,
                "min_unquenched_margin_ratio": min_margin,
            }
        )

    # QCD Axion corridor summary (cross-checked in 50-digit Decimal)
    qcd = gate["primary_sources"]["qcd_axion_corridor"]
    ctx = decimal.Context(prec=55)
    with decimal.localcontext(ctx):
        D = decimal.Decimal
        m_12_c = D(str(qcd["m_a_at_1e12_GeV_uEV"])) * D("1e-6")
        m_12_sig = D(str(qcd["m_a_sigma_total_uEV"])) * D("1e-6")
        m_cool = D(str(qcd["ksvz_m_a_upper_95_meV"])) * D("1e-3")

        f_ksvz_central = float((m_12_c / m_cool) * D("1e12"))
        f_ksvz_excl_below = float(((m_12_c - m_12_sig) / m_cool) * D("1e12"))
        f_ksvz_surv_above = float(((m_12_c + m_12_sig) / m_cool) * D("1e12"))

        admx_lo_m = D(str(qcd["admx_dfsz_current_band_uEV"][0])) * D("1e-6")
        admx_hi_m = D(str(qcd["admx_dfsz_current_band_uEV"][1])) * D("1e-6")
        admx_fa_lo = float(((m_12_c - m_12_sig) / admx_hi_m) * D("1e12"))
        admx_fa_hi = float(((m_12_c + m_12_sig) / admx_lo_m) * D("1e12"))

        dm_lo_m = D(str(qcd["dmradio_gut_forecast_band_neV"][0])) * D("1e-9")
        dm_hi_m = D(str(qcd["dmradio_gut_forecast_band_neV"][1])) * D("1e-9")
        dm_fa_lo = float((m_12_c / dm_hi_m) * D("1e12"))
        dm_fa_hi = float((m_12_c / dm_lo_m) * D("1e12"))

        bhsr_qcd_fa_lo = float((m_12_c / D(str(union_m_max))) * D("1e12"))
        bhsr_qcd_fa_hi = float((m_12_c / D(str(union_m_min))) * D("1e12"))

    # ULA Table 2 summary
    ula = gate["primary_sources"]["ula_structure_corridor"]
    omega_dm_ref = 0.120
    pb_limits = [float(x) for x in ula["planck_plus_boss_omega_a_h2_upper_95"]]
    po_limits = [float(x) for x in ula["planck_only_omega_a_h2_upper_95"]]
    masses_ula = [float(x) for x in ula["masses_eV"]]
    f_ula_95 = [round(x / omega_dm_ref, 6) for x in pb_limits]

    # Replay all 9 frozen reachability controls
    frozen_controls: dict[str, Any] = {}
    for fx in gate["synthetic_reachability_fixtures"]:
        res = verdict.evaluate_candidate(fx["candidate"], gate)
        frozen_controls[fx["id"]] = {
            "overall_status": res["overall_status"],
            "bhsr": res["sub_verdicts"]["bhsr"],
            "qcd_cooling": res["sub_verdicts"]["qcd_cooling"],
            "ula_structure": res["sub_verdicts"]["ula_structure"],
            "dmradio_gut_target": res["dmradio_gut_target"],
        }

    # 4 Illustrative Link-3 synthetic benchmark scenarios (0 real stabilized vacua scored)
    link3_cases = {
        "link3_b1_geometry_only_open": {
            "synthetic": True,
            "non_science": True,
            "bhsr": {"tau_a": [27.0, 27.4], "instanton_prefactor_GeV": None},
            "qcd_axion": {"applicable": False},
            "ula": {"applicable": False},
        },
        "link3_synthetic_rigid_divisor_tau27_excluded": {
            "synthetic": True,
            "non_science": True,
            "bhsr": {"tau_a": [27.0, 27.4], "instanton_prefactor_GeV": [1.0e16, 1.0e16], "scope_verified": True},
            "qcd_axion": {"applicable": False},
            "ula": {"applicable": False},
        },
        "link3_synthetic_gut_cycle_tau25_survives": {
            "synthetic": True,
            "non_science": True,
            "bhsr": {"tau_a": [24.0, 25.0], "instanton_prefactor_GeV": [1.0e16, 1.0e16], "scope_verified": True},
            "qcd_axion": {"applicable": False},
            "ula": {"applicable": False},
        },
        "link3_synthetic_polytope249_fiber_ultralight_bhsr_clear": {
            "synthetic": True,
            "non_science": True,
            "bhsr": {
                "tau_a": [100.0, 120.0],
                "instanton_prefactor_GeV": [m_pl, m_pl],
                "scope_verified": True,
            },
            "qcd_axion": {"applicable": False},
            "ula": {"applicable": False},
        },
    }
    link3_benchmarks: dict[str, Any] = {}
    for cid, payload in link3_cases.items():
        res = verdict.evaluate_candidate(payload, gate)
        link3_benchmarks[cid] = {
            "synthetic": True,
            "non_science": True,
            "overall_status": res["overall_status"],
            "bhsr": res["sub_verdicts"]["bhsr"],
            "qcd_cooling": res["sub_verdicts"]["qcd_cooling"],
            "ula_structure": res["sub_verdicts"]["ula_structure"],
        }

    return {
        "engine_crosscheck_max_rel_err": max_rel_err,
        "bhsr_conservative_union": {
            "m_min_eV": union_m_min,
            "m_max_eV": union_m_max,
            "global_min_2f_cd_GeV": global_min_2fcd,
            "global_min_2f_cd_mass_eV": global_min_mass,
            "global_min_2f_cd_bh": global_min_bh,
            "per_bh": per_bh,
        },
        "curve_data": {
            "union_m_eV": union_curve_m,
            "union_2fcd_GeV": union_curve_2fcd,
            "union_quench_005_GeV": union_curve_quench,
        },
        "string_instanton_forbidden_tau": tau_corridors,
        "qcd_axion_summary": {
            "f_a_min_ksvz_central_GeV": f_ksvz_central,
            "f_a_ksvz_excl_below_GeV": f_ksvz_excl_below,
            "f_a_ksvz_surv_above_GeV": f_ksvz_surv_above,
            "admx_dfsz_f_a_range_GeV": [admx_fa_lo, admx_fa_hi],
            "dmradio_gut_f_a_range_GeV": [dm_fa_lo, dm_fa_hi],
            "bhsr_m1_qcd_f_a_range_GeV": [bhsr_qcd_fa_lo, bhsr_qcd_fa_hi],
        },
        "ula_table2_summary": {
            "masses_eV": masses_ula,
            "planck_plus_boss_omega_a_h2_upper_95": pb_limits,
            "planck_only_omega_a_h2_upper_95": po_limits,
            "min_dm_fraction_95": f_ula_95,
            "caveat_mass_eV": 1e-26,
        },
        "frozen_synthetic_controls": frozen_controls,
        "link3_synthetic_benchmarks": link3_benchmarks,
    }


def make_figures(corridors: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Generate two 300-dpi Arial-only PNG+PDF figures with zero mathtext."""
    fig_dir = LANE_DIR / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    qcd_sum = corridors["qcd_axion_summary"]
    m_pl = float(constants["reduced_planck_mass_GeV"])

    # --- Figure 1: (m_a, f_a) Cosmology-Independent Day-0 Corridor ---
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-21, 1e-1)
    ax.set_ylim(1e8, 5e19)

    # M_Pl line
    ax.axhline(m_pl, color="#444444", linestyle="--", linewidth=1.0)
    ax.text(2.5e-21, m_pl * 1.35, "Reduced M_Pl (2.44e18 GeV)", fontsize=8.5, color="#333333")

    # SMBH sensitivity band (flag only)
    smbh_lo, smbh_hi = rules["smbh_reference_band_eV"]
    smbh_f = rules["smbh_f_pert_sensitivity_floor_GeV"]
    ax.fill_between(
        [smbh_lo, smbh_hi],
        [smbh_f, smbh_f],
        [m_pl, m_pl],
        facecolor="#FDBA74",
        alpha=0.35,
        edgecolor="#C2410C",
        hatch="///",
        linewidth=0.8,
    )
    ax.text(1.5e-19, 1.5e16, "SMBH BHSR\n(Sensitivity\nflag only)", fontsize=8.2, fontweight="bold", color="#9A3412", ha="center")

    # Extended stellar m>=2 band (sensitivity flag only)
    st_max = rules["stellar_full_sensitivity_band_eV"][1]
    m_ext_lo = corridors["bhsr_conservative_union"]["m_max_eV"]
    ax.fill_between(
        [m_ext_lo, st_max],
        [1e14, 1e14],
        [m_pl, m_pl],
        facecolor="#E5E7EB",
        alpha=0.55,
        edgecolor="#6B7280",
        hatch="...",
        linewidth=0.7,
    )
    ax.annotate(
        "Extended stellar\nm>=2 (flag only)",
        xy=(1.8e-11, 2.5e17),
        xytext=(2.5e-10, 4.0e17),
        arrowprops={"arrowstyle": "->", "color": "#374151", "lw": 1.0},
        fontsize=8.0,
        color="#374151",
    )

    # Conservative 5-BH m=1 exclusion region (f > 2 * f_CD)
    um = np.array(corridors["curve_data"]["union_m_eV"])
    u2f = np.array(corridors["curve_data"]["union_2fcd_GeV"])
    uq05 = np.array(corridors["curve_data"]["union_quench_005_GeV"])
    ax.fill_between(um, u2f, m_pl, facecolor="#DC2626", alpha=0.82, edgecolor="#7F1D1D", linewidth=1.2)
    ax.plot(um, uq05, color="#0F766E", linestyle=":", linewidth=1.7)
    ax.annotate(
        "Conservative 5-BH\nm=1 EXCLUDED_95",
        xy=(7.0e-13, 2.44e18),
        xytext=(7.0e-13, 7.5e18),
        arrowprops={"arrowstyle": "->", "color": "#991B1B", "lw": 1.2},
        fontsize=8.2,
        fontweight="bold",
        color="#991B1B",
        ha="center",
    )
    ax.annotate(
        "Self-interaction quenched\n(< 0.05 f_CD)",
        xy=(7.5e-13, 2.0e11),
        xytext=(1.0e-16, 1.5e11),
        arrowprops={"arrowstyle": "->", "color": "#0F766E", "lw": 1.1},
        fontsize=8.0,
        color="#0F766E",
    )

    # KSVZ NS cooling exclusion (m_a > 16 meV)
    ax.fill_between([1.6e-2, 1e-1], [1e8, 1e8], [1e19, 1e19], facecolor="#991B1B", alpha=0.22, edgecolor="#991B1B", linewidth=0.9)
    ax.text(3.8e-2, 3.5e13, "NS cooling\n(KSVZ > 16 meV)", fontsize=7.8, color="#7F1D1D", ha="center", rotation=90)

    # QCD axion line + ADMX + DMRadio-GUT target
    qcd_m = np.geomspace(1e-12, 8e-2, 200)
    qcd_f = 5.70e-6 * 1e12 / qcd_m
    ax.plot(qcd_m, qcd_f, color="#1D4ED8", linewidth=2.0)
    ax.text(2.5e-7, 2.2e14, "QCD axion line", fontsize=8.5, color="#1E3A8A", rotation=-32)

    # DMRadio-GUT highlight along QCD line
    dm_m = np.geomspace(0.4e-9, 120.0e-9, 40)
    dm_f = 5.70e-6 * 1e12 / dm_m
    ax.plot(dm_m, dm_f, color="#16A34A", linewidth=4.5, alpha=0.85)
    ax.annotate(
        "DMRadio-GUT reach\n(0.4-120 neV)",
        xy=(1.5e-8, 3.8e14),
        xytext=(1.5e-7, 7.0e16),
        arrowprops={"arrowstyle": "->", "color": "#15803D", "lw": 1.0},
        fontsize=8.0,
        color="#15803D",
        ha="left",
    )

    # ADMX DFSZ narrow marker
    admx_m = [2.66e-6, 3.31e-6]
    admx_f = [5.70e-6 * 1e12 / x for x in admx_m]
    ax.plot(admx_m, admx_f, color="#9333EA", linewidth=5.0)
    ax.annotate(
        "ADMX (DFSZ)",
        xy=(3.0e-6, 1.9e12),
        xytext=(3.5e-5, 2.2e11),
        arrowprops={"arrowstyle": "->", "color": "#7E22CE", "lw": 1.0},
        fontsize=8.0,
        color="#6B21A8",
    )

    # String Type IIB trajectory at Lambda_UV = 1e16 GeV
    taus = np.linspace(21.0, 34.0, 200)
    str_m = []
    str_f = []
    for t in taus:
        m_iv, f_iv = verdict.map_tau_to_axion_box((float(t), float(t)), (1e16, 1e16), constants)
        str_m.append(m_iv[0])
        str_f.append(f_iv[0])
    ax.plot(str_m, str_f, color="#111827", linestyle="-.", linewidth=1.4)

    for t_mark, xy_txt, align in (
        (25.0, (2.5e-10, 1.3e14), "center"),
        (27.2, (5.0e-15, 2.2e14), "center"),
        (31.0, (1.2e-17, 1.8e14), "center"),
    ):
        m_iv, f_iv = verdict.map_tau_to_axion_box((t_mark, t_mark), (1e16, 1e16), constants)
        ax.scatter([m_iv[0]], [f_iv[0]], color="#111827", s=28, zorder=6)
        ax.annotate(
            f"tau={t_mark:.1f}",
            xy=(m_iv[0], f_iv[0]),
            xytext=xy_txt,
            arrowprops={"arrowstyle": "->", "color": "#111827", "lw": 0.9},
            fontsize=7.6,
            color="#111827",
            ha=align,
        )

    ax.set_title("Wave 25 Link 4: Axiverse f_a & Superradiance Day-0 Corridor", fontsize=11, fontweight="bold", pad=10)
    ax.set_xlabel("Axion mass m_a (eV)", fontsize=10)
    ax.set_ylabel("Decay constant f_a or f_pert (GeV)", fontsize=10)
    ax.xaxis.set_major_formatter(FuncFormatter(_plain_sci_formatter))
    ax.yaxis.set_major_formatter(FuncFormatter(_plain_sci_formatter))
    ax.grid(True, which="major", linestyle=":", alpha=0.45)

    legend_handles = [
        Patch(facecolor="#DC2626", edgecolor="#7F1D1D", alpha=0.82, label="Conservative 5-BH m=1 BHSR (EXCLUDED_95)"),
        Patch(facecolor="#FDBA74", edgecolor="#C2410C", hatch="///", alpha=0.35, label="SMBH / Extended stellar (Sensitivity flag only)"),
        Patch(facecolor="#991B1B", edgecolor="#991B1B", alpha=0.22, label="NS cooling KSVZ (m_a > 16 meV)"),
        plt.Line2D([0], [0], color="#1D4ED8", lw=2.0, label="QCD axion (5.70 ueV * 1e12/f_a)"),
        plt.Line2D([0], [0], color="#16A34A", lw=4.0, label="DMRadio-GUT forecast reach"),
        plt.Line2D([0], [0], color="#111827", ls="-.", lw=1.4, label="Type IIB instanton locus (Lambda_UV = 1e16 GeV)"),
    ]
    ax.legend(handles=legend_handles, loc="lower left", fontsize=7.6, framealpha=0.95)
    fig.tight_layout()
    fig1_png = fig_dir / "fig1_bhsr_fa_corridor.png"
    fig1_pdf = fig_dir / "fig1_bhsr_fa_corridor.pdf"
    fig.savefig(fig1_png, dpi=300)
    fig.savefig(fig1_pdf, dpi=300)
    plt.close(fig)

    # --- Figure 2: String Instanton tau_a Window + ULA Table 2 Bounds ---
    fig2, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(11.4, 4.7))

    # Left panel: Forbidden divisor volume tau_a vs Lambda_UV
    lams = [r["lambda_uv_GeV"] for r in corridors["string_instanton_forbidden_tau"]]
    tau_los = [r["tau_lo"] for r in corridors["string_instanton_forbidden_tau"]]
    tau_his = [r["tau_hi"] for r in corridors["string_instanton_forbidden_tau"]]
    ax_l.set_xscale("log")
    ax_l.fill_between(lams, tau_los, tau_his, facecolor="#DC2626", alpha=0.78, edgecolor="#7F1D1D", linewidth=1.2)
    ax_l.axhline(25.0, color="#1D4ED8", linestyle="--", linewidth=1.5)
    ax_l.text(2.5e17, 25.35, "GUT cycle tau = 25", fontsize=8.2, color="#1E3A8A", ha="center")
    ax_l.scatter([1e16, 1e16], [24.5, 27.2], c=["#0F766E", "#7F1D1D"], s=48, zorder=6)
    ax_l.annotate(
        "tau=24.5 (SURVIVES)",
        xy=(1e16, 24.5),
        xytext=(1.6e16, 22.9),
        arrowprops={"arrowstyle": "->", "color": "#0F766E", "lw": 1.0},
        fontsize=8.0,
        color="#0F766E",
        fontweight="bold",
    )
    ax_l.annotate(
        "tau=27.2 (EXCLUDED_95)",
        xy=(1e16, 27.2),
        xytext=(2.5e15, 31.8),
        arrowprops={"arrowstyle": "->", "color": "#7F1D1D", "lw": 1.0},
        fontsize=8.0,
        color="#7F1D1D",
        fontweight="bold",
    )
    ax_l.set_xlim(1e14, m_pl)
    ax_l.set_ylim(21.0, 41.0)
    ax_l.xaxis.set_major_formatter(FuncFormatter(_plain_sci_formatter))
    ax_l.set_title("Type IIB Instanton Forbidden Divisor Volume", fontsize=10.5, fontweight="bold")
    ax_l.set_xlabel("UV instanton scale Lambda_UV (GeV)", fontsize=9.5)
    ax_l.set_ylabel("Divisor volume tau_a = S_a / (2 pi)", fontsize=9.5)
    ax_l.grid(True, linestyle=":", alpha=0.45)

    # Right panel: ULA Table 2 (2301.08361v2)
    ula = corridors["ula_table2_summary"]
    umass = np.array(ula["masses_eV"])
    pb = np.array(ula["planck_plus_boss_omega_a_h2_upper_95"])
    po = np.array(ula["planck_only_omega_a_h2_upper_95"])
    ax_r.set_xscale("log")
    ax_r.set_yscale("log")
    ax_r.plot(umass, po, "o--", color="#64748B", linewidth=1.5, markersize=5, label="Planck 2018 95% upper")
    ax_r.plot(umass, pb, "s-", color="#B91C1C", linewidth=2.0, markersize=5, label="Planck + BOSS 95% upper")
    ax_r.fill_between(umass, pb, 0.25, facecolor="#DC2626", alpha=0.14)
    ax_r.axhline(0.012, color="#1D4ED8", linestyle=":", linewidth=1.2)
    ax_r.text(1.4e-32, 0.014, "10% DM (0.012)", fontsize=7.8, color="#1E3A8A")
    ax_r.axhline(0.0012, color="#0F766E", linestyle=":", linewidth=1.2)
    ax_r.text(1.4e-32, 0.00083, "1% DM (0.0012)", fontsize=7.8, color="#0F766E")
    ax_r.annotate(
        "1e-26 eV BOSS\n2.7 sigma caveat",
        xy=(1e-26, 0.00689),
        xytext=(1.5e-27, 0.032),
        arrowprops={"arrowstyle": "->", "color": "#9A3412", "lw": 1.0},
        fontsize=7.8,
        color="#9A3412",
    )
    ax_r.set_xlim(6e-33, 2e-24)
    ax_r.set_ylim(5e-4, 0.2)
    ax_r.xaxis.set_major_formatter(FuncFormatter(_plain_sci_formatter))
    ax_r.yaxis.set_major_formatter(FuncFormatter(_plain_sci_formatter))
    ax_r.set_title("ULA Structure 95% Upper Bound (Rogers et al.)", fontsize=10.5, fontweight="bold")
    ax_r.set_xlabel("Ultra-light axion mass m_a (eV)", fontsize=9.5)
    ax_r.set_ylabel("95% CL upper bound on Omega_a h^2", fontsize=9.5)
    ax_r.grid(True, linestyle=":", alpha=0.45)
    ax_r.legend(loc="lower right", fontsize=8.0, framealpha=0.95)

    fig2.tight_layout()
    fig2_png = fig_dir / "fig2_string_tau_and_ula_filter.png"
    fig2_pdf = fig_dir / "fig2_string_tau_and_ula_filter.pdf"
    fig2.savefig(fig2_png, dpi=300)
    fig2.savefig(fig2_pdf, dpi=300)
    plt.close(fig2)

    fonts1 = verify_pdf_fonts_arial_only(fig1_pdf)
    fonts2 = verify_pdf_fonts_arial_only(fig2_pdf)
    return {
        "fig1_png": "figures/fig1_bhsr_fa_corridor.png",
        "fig1_pdf": "figures/fig1_bhsr_fa_corridor.pdf",
        "fig1_fonts": fonts1,
        "fig2_png": "figures/fig2_string_tau_and_ula_filter.png",
        "fig2_pdf": "figures/fig2_string_tau_and_ula_filter.pdf",
        "fig2_fonts": fonts2,
        "arial_only_verified": set(fonts1).issubset(ALLOWED_PDF_FONTS) and set(fonts2).issubset(ALLOWED_PDF_FONTS),
        "dpi": 300,
    }


def build_handoff_payload(
    gate: dict[str, Any],
    corridors: dict[str, Any],
    lean_summary: dict[str, Any],
    fig_summary: dict[str, Any],
) -> dict[str, Any]:
    """Assemble strict RFC-8259 handoff.json payload."""
    gate_sha = sha256_file(LANE_DIR / "design_gate.json")
    verdict_sha = sha256_file(LANE_DIR / "verdict.py")
    return {
        "schema": gate["schema"],
        "slot_name": gate["slot_name"],
        "lane": gate["lane"],
        "baseline_commit": gate["baseline_commit"],
        "freeze_commit": FREEZE_COMMIT,
        "design_gate_sha256": gate_sha,
        "verdict_amendment": VERDICT_AMENDMENT,
        "verdict_freeze_sha256": VERDICT_FREEZE_SHA256,
        "verdict_py_sha256": verdict_sha,
        "gate_5_credit": "OPEN",
        "vacuum_level_gate5_credit": False,
        "new_prospective_conditional_tests": 0,
        "physical_vacua_scored": 0,
        "engine_crosscheck_max_rel_err": corridors["engine_crosscheck_max_rel_err"],
        "bhsr_conservative_union": corridors["bhsr_conservative_union"],
        "string_instanton_forbidden_tau": corridors["string_instanton_forbidden_tau"],
        "qcd_axion_summary": corridors["qcd_axion_summary"],
        "ula_table2_summary": corridors["ula_table2_summary"],
        "frozen_synthetic_controls": corridors["frozen_synthetic_controls"],
        "link3_synthetic_benchmarks": corridors["link3_synthetic_benchmarks"],
        "e_schema_status_map": {
            "EXCLUDED": "incompatible",
            "SURVIVES_DAY0": "compatible",
            "FLAGGED_FOR_FOLLOWUP": "unresolved",
            "OPEN": "unresolved",
            "NOT_APPLICABLE": "not_applicable",
        },
        "lean_summary": {
            "lean_version": lean_summary["lean_version"],
            "theorem_count": lean_summary["theorem_count"],
            "warnings": lean_summary["warnings"],
            "sorry_count": lean_summary["sorry_count"],
            "native_decide_count": lean_summary["native_decide_count"],
            "axioms_clean": lean_summary["axioms_clean"],
            "live_mutations_failed": lean_summary["live_mutations_failed"],
        },
        "figure_verification": fig_summary,
    }


def main() -> None:
    gate = verdict.load_strict_json(LANE_DIR / "design_gate.json")
    corridors = compute_all_corridors(gate)
    lean_summary = lean_check.run_lean_verification(write_json=True)
    fig_summary = make_figures(corridors, gate)

    results_dir = LANE_DIR / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    verdict.dump_strict_json(corridors, results_dir / "corridor_tables.json")

    handoff = build_handoff_payload(gate, corridors, lean_summary, fig_summary)
    verdict.dump_strict_json(handoff, LANE_DIR / "handoff.json")
    print(
        f"reproduce.py complete: max_rel_err={handoff['engine_crosscheck_max_rel_err']:.3e} "
        f"bhsr_union=[{handoff['bhsr_conservative_union']['m_min_eV']:.3e}, "
        f"{handoff['bhsr_conservative_union']['m_max_eV']:.3e}] eV "
        f"lean_theorems={lean_summary['theorem_count']} arial_only={fig_summary['arial_only_verified']}"
    )


if __name__ == "__main__":
    main()
