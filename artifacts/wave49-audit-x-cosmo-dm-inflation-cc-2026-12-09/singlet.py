"""W49-XCOSMO probe P2d: VEV-bearing singlet S width, lifetime, Z_2 structure and the A9 wall hazard.

Writes results/singlet.json.  Run: python -I -B singlet.py

Potential (W47 rge_core.py:183; W48 pillar_m2.py:120-124 and :237 at large field; matching at M_S in
W48 cosmo_rge.py:538-543 and W47 pillar_c1.py:153-158):
    V = lambda_H |H|^4 + (lambda_HS / 2) |H|^2 S^2 + (lambda_S / 4) S^4 - mu_S^2 S^2 / 2
with <S> = v_S = M_S / sqrt(2 lambda_S) (M_S^2 = 2 lambda_S v_S^2 = 2 mu_S^2) and the tree-level
threshold Delta lambda_H = lambda_HS^2 / (4 lambda_S).

Width (Goldstone equivalence, M_S >> v): the trilinear lambda_HS v_S s |H|^2 = (lambda_HS v_S / 2) s sum_i phi_i^2
over the 4 real Higgs components gives Gamma(s -> phi_i phi_i) = lambda_HS^2 v_S^2 / (32 pi M_S) each, so
    Gamma_S = lambda_HS^2 v_S^2 / (8 pi M_S) = 4 lambda_S Delta lambda_H (M_S^2 / (2 lambda_S)) / (8 pi M_S)
            = Delta lambda_H M_S / (4 pi)            (independent of lambda_S).
Thermal mass (high T, one loop): Pi_S = T^2 (lambda_S / 4 + lambda_HS / 6), from <3 lambda_S S^2> = lambda_S T^2 / 4
and (lambda_HS / 2) sum_i <phi_i^2> = (lambda_HS / 2) 4 (T^2 / 12) = lambda_HS T^2 / 6; symmetry restoration at
    T_c = mu_S / sqrt(lambda_S / 4 + lambda_HS / 6) = M_S / sqrt(2 (lambda_HS / 6 + lambda_S / 4)).
Perturbative reheating: T_reh = (90 / (pi^2 g_*))^(1/4) sqrt(Gamma_S M_P), g_* = 106.75, M_P = 2.43536e18 GeV.
"""
from __future__ import annotations

import json
import math
import os
import re
from fractions import Fraction as F
from typing import Any

LANE_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_EXPLORATORY = os.path.dirname(LANE_DIR)
W48_REL = "wave48_cosmo_dm_inflation_cc"
W47_REL = "wave47_desert_complete_stability_unification_neutrinos"

PI = math.pi
HBAR_GEV_S = 6.582119569e-25      # W48 pillar_m1.py:33
MP_GEV = 2.43536e18               # W48 cosmo_rge.py:23; W49 design_gate inputs.MP_GeV
M_S = 1.0e7                       # W49 design_gate inputs.M_S_GeV; W48 cosmo_rge.py:79
DELTA_LH = 0.05                   # W49 design_gate inputs.delta_lambda_H
G_STAR = 106.75                   # W49 design_gate inputs.g_star_reheat
LAMBDA_S_VALUES = (0.04, 5.0e-7)  # W47 value and W48 corridor benchmark
W48_TAU_S = 1.654e-29             # W48 report.md:62 / design_gate w48_printed_claims_pinned.tau_S_s
W48_GAMMA_S = 3.979e4             # W48 report.md:62
BBN_LIFETIME_MAX_S = 0.1          # W49 design_gate tolerances.bbn_lifetime_max_s
ARCHITECTURES = ("C1a_N1", "C1a_N2")


def singlet_point(lam_s: float, delta: float = DELTA_LH, m_s: float = M_S, g_star: float = G_STAR) -> dict[str, Any]:
    lam_hs = math.sqrt(4.0 * lam_s * delta)
    v_s = m_s / math.sqrt(2.0 * lam_s)
    gamma_goldstone = lam_hs * lam_hs * v_s * v_s / (8.0 * PI * m_s)
    gamma_closed = delta * m_s / (4.0 * PI)
    tau = HBAR_GEV_S / gamma_goldstone
    pi_coeff = lam_s / 4.0 + lam_hs / 6.0
    t_c = m_s / math.sqrt(2.0 * (lam_hs / 6.0 + lam_s / 4.0))
    t_reh = (90.0 / (PI * PI * g_star)) ** 0.25 * math.sqrt(gamma_goldstone * MP_GEV)
    h_reh = math.sqrt(PI * PI * g_star / 90.0) * t_reh * t_reh / MP_GEV
    return {
        "lambda_S": lam_s,
        "lambda_HS": lam_hs,
        "v_S_GeV": v_s,
        "Gamma_S_goldstone_GeV": gamma_goldstone,
        "Gamma_S_closed_form_GeV": gamma_closed,
        "Gamma_rel_diff": abs(gamma_goldstone / gamma_closed - 1.0),
        "tau_S_s": tau,
        "tau_below_bbn_0p1s": bool(tau < BBN_LIFETIME_MAX_S),
        "thermal_mass_coeff_Pi_over_T2": pi_coeff,
        "T_c_GeV": t_c,
        "T_reh_GeV": t_reh,
        "H_at_T_reh_over_Gamma_S": h_reh / gamma_goldstone,
        "T_c_below_T_reh": bool(t_c < t_reh),
        "T_reh_over_T_c": t_reh / t_c,
    }


def exact_gamma_identity() -> dict[str, Any]:
    """Exact rational check of lambda_HS^2 v_S^2 / (8 M_S) = Delta lambda_H M_S / 4 (pi stripped)."""
    out = {}
    for lam_s in (F(1, 25), F(1, 2000000)):
        delta = F(1, 20)
        m_s = F(10) ** 7
        lam_hs_sq = 4 * lam_s * delta
        v_sq = m_s * m_s / (2 * lam_s)
        lhs = lam_hs_sq * v_sq / (8 * m_s)
        rhs = delta * m_s / 4
        out[str(lam_s)] = {"lhs": str(lhs), "rhs": str(rhs), "equal": bool(lhs == rhs)}
    return out


def _read(rel: str) -> list[str]:
    with open(os.path.join(REPO_EXPLORATORY, rel), "r", encoding="utf-8") as fh:
        return fh.read().splitlines()


def potential_scan() -> dict[str, Any]:
    """A9 (1): locate the singlet potential lines and check for S-odd structures.

    Read-only text scan of W48 / W47 sources; the claim is cross-checked by the structural fact that
    both RGE systems evolve only (lambda_H, lambda_HS, lambda_S) for the singlet sector and the
    threshold matching sets only those three couplings (no mu_3 S^3, mu_1 S or S |H|^2 coupling)."""
    targets = {
        "W48 pillar_m2.py": (f"{W48_REL}/pillar_m2.py", [r"v_j = 0\.25 \* \(lH \* h \*\* 4 \+ lHS \* h \* h \* s \* s \+ lS \* s \*\* 4\)",
                                                        r"v_j = 0\.25 \* \(lH \* h2 \* h2 \+ lHS \* h2 \* s2 \+ lS \* s2 \* s2\)"]),
        "W48 cosmo_rge.py": (f"{W48_REL}/cosmo_rge.py", [r"y_cur\[6\] \+= dlam", r"y_cur\[7\] = math\.sqrt\(4\.0 \* lS0 \* dlam\)",
                                                        r"y_cur\[8\] = lS0"]),
        "W47 rge_core.py": (f"{W47_REL}/rge_core.py", [r"for V = lH \|H\|\^4 \+ \(1/2\) lHS \|H\|\^2 S\^2 \+ \(1/4\) lS S\^4"]),
        "W47 pillar_c1.py": (f"{W47_REL}/pillar_c1.py", [r"lHS0 = math\.sqrt\(4\.0 \* lS0 \* dlam\)", r"y_cur\[8\] = lS0"]),
    }
    odd_patterns = [r"\bs \*\* 3\b", r"\bS\^3\b", r"\bS\*\*3\b", r"\bmu3\b", r"\bmu_3\b", r"\bkappa_S\b",
                    r"\btadpole\b", r"lam_hs3", r"\bS \|H\|\^2\b", r"\bs \* h \* h\b(?! \* s)"]
    found: dict[str, Any] = {}
    any_odd = False
    for label, (rel, pats) in targets.items():
        lines = _read(rel)
        hits = {}
        for pat in pats:
            idx = [i + 1 for i, ln in enumerate(lines) if re.search(pat, ln)]
            hits[pat] = idx
        odd = []
        for pat in odd_patterns:
            odd.extend(i + 1 for i, ln in enumerate(lines) if re.search(pat, ln))
        any_odd = any_odd or bool(odd)
        found[label] = {"potential_lines": hits, "S_odd_candidate_lines": sorted(set(odd))}
    return {"files": found, "S_odd_term_found": bool(any_odd),
            "exactly_Z2_symmetric": bool(not any_odd),
            "note": "only even powers of S enter V and the RGE state (lambda_H, lambda_HS, lambda_S); W48 and W47 add no S-odd coupling"}


Z2_RE = r"(?<![A-Za-z0-9])Z_?2(?![A-Za-z0-9])|mathbb\{Z\}_2"
WALL_RE = r"domain[- ]walls?|(?<![A-Za-z0-9_])walls?(?![A-Za-z0-9_])"


def wall_examination_scan() -> dict[str, Any]:
    """A9 (2): does W48's M1 singlet pass examine Z_2 domain walls of the VEV-bearing S?

    A line counts as examining singlet Z_2 walls only if it mentions both Z_2 (word-bounded) and a
    wall; every Z_2 line is recorded with its text so the adjudication can be read directly."""
    files = {
        "pillar_m1.py": f"{W48_REL}/pillar_m1.py",
        "report.md": f"{W48_REL}/report.md",
        "pillar_m2.py": f"{W48_REL}/pillar_m2.py",
        "cosmo_rge.py": f"{W48_REL}/cosmo_rge.py",
    }
    out: dict[str, Any] = {}
    singlet_wall_hits: list[str] = []
    for label, rel in files.items():
        lines = _read(rel)
        z2 = [i + 1 for i, ln in enumerate(lines) if re.search(Z2_RE, ln)]
        walls = [i + 1 for i, ln in enumerate(lines) if re.search(WALL_RE, ln, re.I)]
        reheat = [i + 1 for i, ln in enumerate(lines) if re.search(r"reheat|T_reh", ln, re.I)]
        both = sorted(set(z2) & set(walls))
        singlet_wall_hits.extend(f"{label}:{i}" for i in both)
        out[label] = {
            "Z2_lines": {str(i): lines[i - 1].strip()[:160] for i in z2},
            "wall_lines": walls,
            "reheating_lines": {str(i): lines[i - 1].strip()[:160] for i in reheat},
            "lines_with_both_Z2_and_wall": both,
        }
    return {
        "files": out,
        "lines_combining_Z2_and_walls": singlet_wall_hits,
        "w48_examines_singlet_Z2_walls": bool(singlet_wall_hits),
        "note": ("W48's Z2 lines concern an unbroken-Z2 thermal singlet relic (<S> = 0): pillar_m1.py:729-741, "
                 "report.md:61-64; its wall analysis (pillar_m1.py:190-198, report.md:37-52) is the QCD-axion N_DW "
                 "catalog only; report.md:164 lists post-inflationary reheating of the singlet valley (parametric "
                 "resonance, PQ restoration) as open work without mentioning S -> -S walls."),
    }


def run() -> dict[str, Any]:
    pts = {f"{ls:g}": singlet_point(ls) for ls in LAMBDA_S_VALUES}
    bench = pts["5e-07"]
    pot = potential_scan()
    walls = wall_examination_scan()
    cond1 = pot["exactly_Z2_symmetric"]
    cond2 = not walls["w48_examines_singlet_Z2_walls"]
    cond3_by_arch = {a: bench["T_c_below_T_reh"] for a in ARCHITECTURES}
    a9 = {
        "cond1_potential_exactly_Z2": bool(cond1),
        "cond2_w48_M1_does_not_examine_Z2_walls": bool(cond2),
        "cond3_Tc_below_Treh_at_lambda_S_5e-7": cond3_by_arch,
        "T_c_GeV": bench["T_c_GeV"],
        "T_reh_GeV": bench["T_reh_GeV"],
        "Gamma_S_GeV": bench["Gamma_S_goldstone_GeV"],
        "tau_S_s": bench["tau_S_s"],
        "architectures_note": ("the S sector (M_S = 1e7 GeV, Delta lambda_H = 0.05, lambda_HS = sqrt(4 lambda_S Delta lambda_H)) "
                               "is identical in C1a_N1 and C1a_N2, so T_c, T_reh and Gamma_S coincide"),
        "fires": bool(cond1 and cond2 and any(cond3_by_arch.values())),
    }
    diag_gstar = {f"{g:g}": singlet_point(5.0e-7, g_star=g)["T_reh_GeV"] for g in (106.75, 170.75, 175.75)}
    return {
        "probe": "P2d_singlet_lifetime_and_z2",
        "inputs": {"M_S_GeV": M_S, "delta_lambda_H": DELTA_LH, "g_star": G_STAR, "M_P_GeV": MP_GEV,
                   "hbar_GeV_s": HBAR_GEV_S},
        "points": pts,
        "w48_comparison": {
            "Gamma_S_rel_diff": abs(bench["Gamma_S_goldstone_GeV"] / W48_GAMMA_S - 1.0),
            "tau_S_rel_diff": abs(bench["tau_S_s"] / W48_TAU_S - 1.0),
            "w48_printed_Gamma_S_GeV": W48_GAMMA_S,
            "w48_printed_tau_S_s": W48_TAU_S,
        },
        "exact_rational_gamma_identity": exact_gamma_identity(),
        "potential_scan": pot,
        "wall_examination_scan": walls,
        "A9": a9,
        "diagnostics": {
            "T_c_at_lambda_S_0p04_GeV": pts["0.04"]["T_c_GeV"],
            "T_reh_vs_g_star_at_5e-7_GeV": diag_gstar,
            "thermal_mass_derivation": ("Pi_S = T^2 (lambda_S / 4 + lambda_HS / 6): 3 lambda_S <S^2>_T = lambda_S T^2 / 4 "
                                        "and (lambda_HS / 2) sum_{i=1..4} <phi_i^2>_T = lambda_HS T^2 / 6 with <phi^2>_T = T^2 / 12"),
            "caveats": ["perturbative-reheating formula as frozen; preheating of the large-amplitude S condensate is not modelled",
                        "g_* = 106.75 frozen; W48's own table gives 170.75-175.75 at 1e10-1e13 GeV, lowering T_reh by about 11 percent",
                        "Gamma_S > H(T_reh) by construction (H = Gamma at T_reh)"],
        },
    }


def dump(obj: Any) -> str:
    return json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n"


def main() -> int:
    res = run()
    os.makedirs(os.path.join(LANE_DIR, "results"), exist_ok=True)
    with open(os.path.join(LANE_DIR, "results", "singlet.json"), "w", encoding="utf-8") as fh:
        fh.write(dump(res))
    print(dump({"A9": res["A9"], "points": res["points"], "w48_comparison": res["w48_comparison"],
                "potential": res["potential_scan"], "walls": {k: v for k, v in res["wall_examination_scan"].items() if k != "files"}}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
