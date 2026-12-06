"""Tie diagnosis for the stellar BHSR exclusion at tau = 1/pi (owner 7887dd4, matrix e8927e35).

Context: nickel #1794 reports that the AMD-07 freeze returns EXCLUDED_95 for a stellar
point at the shared tau, where E-Schema's outward fallback returns OPEN. This script asks
whether that exclusion is decided by a rounding-sized margin.

For each lambda it reports:
  - owner and matrix statuses at the degenerate float box (tau = 1/pi, lambda);
  - for each conservative BH, the signed margin of each of the owner's five exclusion
    conditions, (big - small) / max(big, small) over the two sides of the inequality
    (a negative margin means the condition fails). This is the larger-side convention
    nickel #1963 reconciled against Arb; the threshold-only denominator used in #1920
    (margins 0.41-0.72) is superseded;
  - the status of the owner's direct-box evaluation when the mass box is widened outward
    by k binary64 ulps on each side. A verdict that flips to OPEN at a few ulps is
    rounding-decided.

Sources are read with git show; nothing is written beside them; 0 tracked runs.
Run from anywhere inside the repository:  python3 -I -B diagnose_bhsr_stellar_tie.py
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
OWNER_COMMIT = "7887dd4"
OWNER_VERDICT = "exploratory/wave25_E_axiverse_fa_superradiance/verdict.py"
OWNER_GATE = "exploratory/wave25_E_axiverse_fa_superradiance/design_gate.json"
MATRIX_COMMIT = "e8927e35"
MATRIX_CLASSIFIER = "exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py"
TAU = 1.0 / math.pi
LAMBDAS_GEV = (1e-8, 0.0015, 0.03)
ULPS = (0, 1, 2, 4, 8, 16)


def git_show(commit: str, rel: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{rel}"],
        check=True,
        capture_output=True,
    ).stdout


def load_source(name: str, commit: str, rel: str) -> types.ModuleType:
    data = git_show(commit, rel)
    module = types.ModuleType(name)
    module.__file__ = f"{commit}:{rel}"
    sys.modules[name] = module
    exec(compile(data.decode("utf-8"), module.__file__, "exec"), module.__dict__)
    return module


def matrix_status(cl: types.ModuleType, lam: float) -> dict[str, Any]:
    res = cl.classify_axiverse_bhsr(
        scope_verified=True,
        tau_a=[TAU, TAU],
        instanton_prefactor_GeV=[lam, lam],
    )
    return {
        "raw": res.get("raw_7887dd4_status"),
        "log_space_shortcut": bool(res.get("log_space_disjoint_certified", False)),
    }


def margin(big: float, small: float) -> float:
    """Signed slack of big > small, relative to the larger side: (big - small) / max(big, small)."""
    return (big - small) / max(big, small)


def owner_margins(owner: types.ModuleType, gate: dict[str, Any], lam: float) -> dict[str, Any]:
    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    catalog = gate["primary_sources"]["bhsr_stellar_catalog"]
    (m_lo, m_hi), (f_lo, f_hi) = owner.map_tau_to_axion_box((TAU, TAU), (lam, lam), constants)
    t_sal = float(constants["salpeter_timescale_yr"])
    e_sun = float(constants["solar_gravitational_energy_eV"])
    alpha_m1_cap = float(rules["m1_perturbative_alpha_max"])
    efold_req = float(rules["efold_requirement"])
    bin_pref = float(rules["binary_disruption_prefactor"])
    safety_hi = float(rules["f_CD_safety_margin_factor"])
    a_max_cap = float(rules["a_max_physical_cap"])
    per_bh = {}
    for name, bh in catalog.items():
        if bh.get("role") != "conservative_day0_screen":
            continue
        p = owner._bh_conservative_params(bh, t_sal)
        m_bh_lo, m_bh_hi = p["m_lo"], p["m_hi"]
        a_lo = p["a_lo"]
        t_eff = p["t_eff"]
        alpha_sr_cap = owner.kerr_omega_horizon(a_lo)
        alpha_box_lo = owner.gravitational_alpha(m_lo, m_bh_lo, e_sun)
        alpha_box_hi = owner.gravitational_alpha(m_hi, m_bh_hi, e_sun)
        alpha_bin_lo = owner.binary_tidal_alpha_min(m_bh_lo, a_lo, p["p_orb"], p["m_comp_hi"], bin_pref)
        corners = [
            owner.gamma_211_sr_per_yr(m_c, M_c, a_lo, constants) * t_eff
            for m_c in (m_lo, m_hi)
            for M_c in (m_bh_lo, m_bh_hi)
        ]
        f_cd_worst_hi = owner.f_cd_spindown_cutoff_GeV(m_lo, m_bh_lo, a_lo, t_eff, constants, rules)
        terms = {
            "alpha_box_hi <= alpha_m1_cap": margin(alpha_m1_cap, alpha_box_hi),
            "alpha_box_hi < alpha_sr_cap": margin(alpha_sr_cap, alpha_box_hi),
            "alpha_box_lo >= alpha_bin_lo": margin(alpha_box_lo, alpha_bin_lo),
            "min corner efolds > efold_req": margin(min(corners), efold_req),
            "f_lo > safety * f_cd_worst_hi": margin(f_lo, safety_hi * f_cd_worst_hi),
        }
        all_hold = all(v > 0 for v in terms.values())
        binding = min(terms, key=lambda k: terms[k])
        per_bh[name] = {
            "all_five_hold": all_hold,
            "binding_term": binding,
            "binding_margin": terms[binding],
            "terms": terms,
        }
    return {"m_iv_eV": [m_lo, m_hi], "f_iv_GeV": [f_lo, f_hi], "per_bh": per_bh}


def owner_direct_status(owner: types.ModuleType, gate: dict[str, Any], m_iv, f_iv) -> str:
    cfg = {
        "applicable": True,
        "scope_verified": True,
        "m_a_eV": [m_iv[0], m_iv[1]],
        "f_pert_GeV": [f_iv[0], f_iv[1]],
    }
    return owner.evaluate_bhsr(cfg, gate)["status"]


def widen_out(x: float, ulps: int, toward: float) -> float:
    for _ in range(ulps):
        x = math.nextafter(x, toward)
    return x


def main() -> int:
    owner = load_source("owner_verdict_7887dd4", OWNER_COMMIT, OWNER_VERDICT)
    cl = load_source("matrix_classifier_e8927e35", MATRIX_COMMIT, MATRIX_CLASSIFIER)
    gate = json.loads(git_show(OWNER_COMMIT, OWNER_GATE).decode("utf-8"))
    report: dict[str, Any] = {"tau": TAU, "points": []}
    for lam in LAMBDAS_GEV:
        m = owner_margins(owner, gate, lam)
        m_lo, m_hi = m["m_iv_eV"]
        f_iv = m["f_iv_GeV"]
        owner_map_status = owner.evaluate_bhsr(
            {
                "applicable": True,
                "scope_verified": True,
                "tau_a": [TAU, TAU],
                "instanton_prefactor_GeV": [lam, lam],
            },
            gate,
        )["status"]
        ulp_rows = []
        for k in ULPS:
            m_out = [widen_out(m_lo, k, 0.0), widen_out(m_hi, k, math.inf)]
            ulp_rows.append(
                {
                    "ulps_outward": k,
                    "m_box_eV": m_out,
                    "owner_direct_status": owner_direct_status(owner, gate, m_out, f_iv),
                }
            )
        report["points"].append(
            {
                "lambda_GeV": lam,
                "m_degenerate_eV": m_lo,
                "owner_map_status": owner_map_status,
                "matrix": matrix_status(cl, lam),
                "owner_margins": m["per_bh"],
                "ulp_outward_test": ulp_rows,
            }
        )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
