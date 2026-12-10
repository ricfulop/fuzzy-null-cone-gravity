"""W50-XCINF-EIKONAL sub-task B: static tautology / hard-coded-input audit of the W49 lane.

All W49 sources are read as committed bytes (`git show <merged>:<path>`); no W49 module is
imported. Every record's line number is located by a unique anchor string and asserted, and the
numerical claims behind each finding are recomputed here from committed W49 JSON values.
Output: results/static.json.
"""
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.special import k0, k1
import sympy as sy

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "results" / "static.json"
DESIGN = json.loads((HERE / "design_gate.json").read_text())
MERGED = DESIGN["audited"]["merged_main"]
LANE = DESIGN["audited"]["lane"]
W47_MODEL = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/model.py"


def show(path):
    return subprocess.run(["git", "show", f"{MERGED}:{path}"], cwd=REPO, capture_output=True, check=True).stdout.decode()


SRC = {}


def lines_of(rel):
    if rel not in SRC:
        SRC[rel] = show(f"{LANE}/{rel}").splitlines()
    return SRC[rel]


def find(rel, anchor, after=None):
    """1-based line of the unique line containing `anchor` (optionally after the first line containing `after`)."""
    lines = lines_of(rel)
    start = 0
    if after is not None:
        start = next(i for i, ln in enumerate(lines) if after in ln) + 1
    hits = [i + 1 for i, ln in enumerate(lines) if i >= start and anchor in ln]
    if after is None and len(hits) != 1:
        raise ValueError(f"anchor not unique in {rel}: {anchor!r} -> {hits}")
    if not hits:
        raise ValueError(f"anchor missing in {rel}: {anchor!r}")
    return hits[0]


def text(rel, line):
    return lines_of(rel)[line - 1].strip()


def committed_json(rel):
    return json.loads(show(f"{LANE}/{rel}"))


E1 = committed_json("results/e1.json")
E2 = committed_json("results/e2.json")
EFT = committed_json("results/eft.json")
E1P = committed_json("results/e1_precision.json")
MU2 = float(re.search(r"^MU2\s*=\s*([0-9.eE+-]+)", show(W47_MODEL), re.M).group(1))
GN = 1.0 / (8.0 * math.pi)

RECORDS = []


def rec(file, line, field, kind, note, gated_by=None, evidence=None):
    r = {"file": file, "line": line, "field": field, "kind": kind, "note": note, "source_text": text(file, line)}
    if gated_by:
        r["gated_by"] = gated_by
    if evidence is not None:
        r["evidence"] = evidence
    RECORDS.append(r)
    return r


def vline(anchor):
    return "verdict.py:" + str(find("verdict.py", anchor))


# ---------------------------------------------------------------- candidate (1): c_hh_strict / c_R2
def cand1():
    s, a0, a1, a2, a3 = sy.symbols("s a0 a1 a2 a3")
    f_even = a0 + a1 * s**2 + a2 * s**4 + a3 * s**6
    coeff_s2 = sy.expand(s**4 * f_even).coeff(s, 2)
    rp = "e1_precision.py"
    out = []
    out.append(rec(rp, find(rp, '"c_hh_strict": 0.0,'), "e1.kernel.c_hh_strict", "literal_gated_field",
                   "verify_kernel_70d returns the literal 0.0 for c_hh_strict instead of the extracted value; the gate then tests == 0.",
                   vline('near(kern["c_hh_strict"], 0)')))
    out.append(rec(rp, find(rp, '"c_R2": 0.0,'), "e1.kernel.c_R2", "literal_gated_field",
                   "c_R2 is returned as the literal 0.0; the 75-digit block never extracts c_R2 at all (closed form only, absent from the 'extracted' dict).",
                   vline('near(kern["c_R2"], 0)'),
                   {"c_R2_in_extracted_dict": "c_R2" in "".join(lines_of(rp)[find(rp, "extracted = {") - 1:find(rp, '"g3_D6R4": 4 * c_cm[3]')])}))
    out.append(rec(rp, find(rp, "c_hh = _cauchy_mp(lambda s: s ** 4 * f_uv_fwd(s), [2, 4, 6], r)"), "e1.kernel.taylor_max_scaled_err (c_hh_strict term)",
                   "self_referential_check",
                   "c_hh is extracted as the s^2 Taylor coefficient of s^4 * f_uv_fwd(s); f_uv_fwd is an even power series starting at s^0, so the s^2 coefficient of s^4*f is identically zero and the 'extraction' measures only contour roundoff.",
                   vline('bounded([kern["taylor_max_scaled_err"]]'),
                   {"sympy_s2_coeff_of_s4_times_even_series": str(coeff_s2),
                    "committed_taylor_errors_c_hh": {k: v for k, v in E1P["precision"]["taylor_errors"].items() if k.startswith("c_hh")}}))
    return out


# ---------------------------------------------------------------- g_2 / c_4psi and g0/g2 Taylor checks
def cand_taylor_defs():
    rp = "e1_precision.py"
    w1 = sy.symbols("w1", positive=True)
    c_eh, c_4p = 2 / (3 * w1**2), 1 / (3 * w1**2)
    # s^2 coefficient of s^2 * c * ds_uv(s, 0, -s) at s = 0 with S(0) = w1: c * 3 * w1^2
    g2_identity = sy.simplify(c_eh * 3 * w1**2)
    c4_identity = sy.simplify(c_4p * 3 * w1**2)
    errs = E1P["precision"]["taylor_errors"]
    worst = max(errs, key=errs.get)
    line = find(rp, "c_gg = _cauchy_mp(lambda s: s ** 4 * f_uv_fwd(s) + s ** 2 * c_eh * ds_uv(s, 0, -s), [2], r)[2]")
    return [rec(rp, line, "e1.kernel.taylor_max_scaled_err (g_2, c_4psi, g0_R4, g2_D4R4 terms)", "self_referential_check",
                "c_eh = 2/(3 w1^2) and c_4psi = 1/(3 w1^2) are defined so that the s^2 coefficient equals 2 and 1; extracting them back and comparing with 2 and 1 is an identity. "
                "g0_R4 and g2_D4R4 are contour extractions of the coefficients of the zeta power series f_uv_fwd that is built from those same closed forms. "
                "The gated maximum (6.11e-67) is the c_4psi@r=0.05 term, i.e. a definitional identity; only c_hpsi and g3_D6R4 (log-V series) are independent representations.",
                vline('bounded([kern["taylor_max_scaled_err"]]'),
                {"g_2_identity": str(g2_identity), "c_4psi_identity": str(c4_identity),
                 "gated_max_term": worst, "gated_max_value": errs[worst]})]


# ---------------------------------------------------------------- candidate (2): eft_live hard-coded couplings
def cand2():
    rp = "eft_live.py"
    keys = ["g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi"]
    start = find(rp, "values = [")
    out = []
    for key, expect in (("c_R2", 'Decimal("0"),'), ("c_hh", 'Decimal("0"),'), ("g_2", 'Decimal("2"),'), ("c_4psi", 'Decimal("1"),')):
        ln = start + 1 + keys.index(key)
        assert text(rp, ln) == expect, (key, text(rp, ln))
        out.append(rec(rp, ln, f"eft.admissible_rungs[*].units[*].{'c_hh' if key == 'c_hh' else key}", "hardcoded_input",
                       f"The scored AMD-01 coupling vector hard-codes {key} = {expect[9:-3]}; it is not computed from the C-infinity kernel. "
                       + ("The gate then requires the AMD-01 conversion of this literal to be == 0." if key in ("c_hh", "c_R2") else
                          "This is the normalization fixed by construction of c_eh / c_4psi, not a measured coupling."),
                       vline('and v["c_hh"] == 0 and v["c_R2"] == 0') if key in ("c_hh", "c_R2") else None,
                       {"committed_eft_values": sorted({(u["c_hh"], u["c_R2"]) for r in EFT["admissible_rungs"] for u in r["units"].values()})}
                       if key in ("c_hh", "c_R2") else None))
    zeros = [k for k, ln in zip(keys, range(start + 1, start + 10)) if text(rp, ln) == 'Decimal("0"),']
    out[0]["evidence"]["all_literal_zero_keys"] = zeros
    return out


# ---------------------------------------------------------------- candidate (3): spin caps
def cand3():
    rp = "e1_spark.py"
    kern = "cinf_kernel.py"
    cap_line = find(kern, "top = min(limit, 79) if lam % 2 else limit")
    lim_line = find(rp, "c1 = waves_cinf(alpha, level=1, limit=120)")
    ev = {"implemented_caps": {"integer_two_j_max": 120, "integer_j_max": 60, "half_two_j_max": 79},
          "implementation_lines": [f"{kern}:{cap_line}", f"{rp}:{lim_line}"],
          "committed": {k: E1["linear_pw"][k] for k in ("max_integer_j", "max_half_two_j")}}
    return [
        rec(rp, find(rp, '"max_integer_j": 60,'), "e1.linear_pw.max_integer_j", "literal_gated_field",
            "Written as the literal 60, not measured from the evaluated blocks; it agrees with the implemented cap (limit=120 in two_j units), so the value is consistent but unverified by the record itself.",
            vline('lpw["max_integer_j"] >= c1["linear_pw_max_integer_j"]'), ev),
        rec(rp, find(rp, '"max_half_two_j": 79,'), "e1.linear_pw.max_half_two_j", "literal_gated_field",
            "Written as the literal 79, not measured; it agrees with the implemented half-integer cap min(limit, 79).",
            vline('lpw["max_half_two_j"] >= c1["linear_pw_max_half_two_j"]'), ev),
    ]


# ---------------------------------------------------------------- candidate (4): annihilation vector
def cand4():
    rp = "e1_precision.py"
    v = np.array([1.0, -math.sqrt(3.0), 2.0 * math.sqrt(3.0)])
    ann = -np.outer(v, v)
    exact = {"trace": "-(1 + 3 + 12) = -16", "signed_cycle": "-(v0 v1)(v1 v2)(v2 v0) = -(v0 v1 v2)^2 = -36"}
    vl = find(rp, "v = np.array([1.0, -math.sqrt(3.0), 2.0 * math.sqrt(3.0)])")
    ev = {"recomputed_trace": float(np.trace(ann)), "recomputed_signed_cycle": float(ann[0, 1] * ann[1, 2] * ann[2, 0]),
          "closed_forms": exact, "vector_source_line": f"{rp}:{vl}"}
    note = ("Computed only from the hard-coded vector v = (1, -sqrt3, 2 sqrt3); v is never derived from the W49 amplitudes, so rank 1, trace -16 and signed cycle -36 "
            "are properties of the literal vector (any -v v^T is rank 1).")
    return [
        rec(rp, vl, "e1.weyl_crossing_regge.annihilation_* (input vector)", "hardcoded_input", note, None, ev),
        rec(rp, find(rp, "rank = int(np.sum(svals > 1e-12))"), "e1.weyl_crossing_regge.annihilation_rank", "hardcoded_input", note,
            vline('wcr["annihilation_rank"] == 1'), ev),
        rec(rp, find(rp, "signed_cycle = float(ann[0, 1] * ann[1, 2] * ann[2, 0])"), "e1.weyl_crossing_regge.annihilation_signed_cycle", "hardcoded_input", note,
            vline('near(wcr["annihilation_signed_cycle"], -36.0, 1e-10)'), ev),
        rec(rp, find(rp, "trace = float(np.trace(ann))"), "e1.weyl_crossing_regge.annihilation_trace", "hardcoded_input", note,
            vline('near(wcr["annihilation_trace"], -16.0, 1e-10)'), ev),
    ]


# ---------------------------------------------------------------- candidate (5): residuals from booleans
def cand5():
    rp = "e1_precision.py"
    out = []
    for field in ("weyl_magnitude_max_residual", "fermi_pp_residual", "fermi_pm_residual", "crossing_gpsi_residual", "crossing_hpsi_residual"):
        ln = find(rp, f'"{field}": 0.0 if')
        out.append(rec(rp, ln, f"e1.weyl_crossing_regge.{field}", "literal_gated_field",
                       "The 'residual' is the literal 0.0 if a W47 sympy boolean is True else 1.0; no residual magnitude is measured, so the 1e-14 residual tolerance is vacuous.",
                       vline('wcr["weyl_magnitude_max_residual"],'), {"committed_value": E1["weyl_crossing_regge"][field]}))
    return out


# ---------------------------------------------------------------- candidate (6): PM checks
def cand6():
    rp = "e2_eikonal_3pm.py"
    pm = E2["pm"]
    alpha, bm = pm["alpha"], pm["b_times_m"]
    pred_x2 = GN * GN * alpha / (math.pi * (bm * bm + 1.0))
    mu_b = math.sqrt(MU2) * bm
    pred_x3 = 2.0 * GN**3 * alpha**2 / bm**2 * (mu_b * float(k1(mu_b)) - bm * float(k1(bm)))
    pred_x1_pole = GN * alpha * float(k0(mu_b))
    ev2 = {"fitted_x2": pm["fitted"][1], "inserted_delta1_2PM_q_x2_coefficient": pred_x2,
           "rel_diff": abs(pm["fitted"][1] - pred_x2) / pred_x2,
           "predicted_scaled_error": pred_x2 / pm["reference"][0], "committed_scaled_error": pm["scaled_errors"][1],
           "formula": "G_N^2 alpha / (pi (b_m^2 + 1)) from d_2pm_q = G_N^2 s / (pi (b^2 + M^-2)) with s = alpha x, b = b_m / sqrt(x)"}
    ev1 = {"reference_x1": pm["reference"][0], "inserted_pole_x1": pred_x1_pole, "fitted_x1": pm["fitted"][0],
           "note": "the 1PM reference is the same G_N s K_0(mu b) term inserted analytically in phases(); the residual is the C-infinity remainder at M b = 100"}
    ev3 = {"reference_x3": pm["reference"][2], "inserted_x3": pred_x3, "fitted_x3": pm["fitted"][2],
           "inserted_vs_reference_rel": abs(pred_x3 - pm["reference"][2]) / pm["reference"][2],
           "fitted_vs_inserted_rel": abs(pm["fitted"][2] - pred_x3) / pred_x3,
           "MU2_from_w47_model": MU2}
    return [
        rec(rp, find(rp, "expected = np.array([GN * alpha * k0(math.sqrt(W.MU2) * b_m), 0.0, 2.0 * (GN ** 3) * (alpha ** 2) / (b_m ** 2)])"),
            "e2.pm.scaled_errors[1] (massless classical 2PM zero)", "self_referential_check",
            "The '2PM = 0' check fits the x^2 coefficient of the hh_pp phase, which is exactly the inserted quantum term delta_1^{2PM,q}; the fitted 2.0155e-8 equals G^2 alpha/(pi(b_m^2+1)) and the "
            "scaled error 1.36e-7 is that inserted term divided by the 1PM reference, not a test of a classical 2PM zero.",
            vline('bounded(pm["scaled_errors"], c2["pm_scaled_tol"])'), ev2),
        rec(rp, find(rp, "d_1pm = GN * s * np.where(mu_b > 700.0, 0.0, k0(np.minimum(mu_b, 700.0)))"),
            "e2.pm.scaled_errors[0] (1PM Shapiro)", "self_referential_check",
            "The 1PM pole G_N s K_0(mu b) is inserted analytically and the reference is the same expression; the check only measures the size of the C-infinity remainder at M b = 100.",
            vline('bounded(pm["scaled_errors"], c2["pm_scaled_tol"])'), ev1),
        rec(rp, find(rp, "d_3pm = (2.0 * (GN ** 3) * (s * s) / (b_arr * b_arr)) * (mub_k1 - mb_k1)"),
            "e2.pm.scaled_errors[2] (3PM ACV/DHRV)", "self_referential_check",
            "The x^3 coefficient is exactly the inserted 3PM formula; the reference is its own mu b -> 0, M b -> inf limit, and the 6.19e-7 residual is least-squares roundoff plus the mu b K_1(mu b) - 1 offset.",
            vline('bounded(pm["scaled_errors"], c2["pm_scaled_tol"])'), ev3),
    ]


# ---------------------------------------------------------------- candidate (7): Theta_3PM = 4/3
def saddle_c3(k1r, k3r, x_r=1e-3, iters=15):
    th = 2.0 * x_r
    for _ in range(iters):
        c = math.cos(0.5 * th)
        rhs = 2.0 * k1r * x_r * c + 2.0 * k3r * x_r**3 * c**3
        th = 2.0 * math.asin(min(max(0.5 * rhs, -0.999999), 0.999999))
    return (th - 2.0 * k1r * x_r) / x_r**3


def cand7():
    rp = "e2_eikonal_3pm.py"
    c_alg = saddle_c3(1.0, 1.0)
    ev = {"algebra_only_c3_at_k1_k3_equal_1": c_alg, "algebra_only_rel_err_vs_4_3": abs(c_alg - 4 / 3) / (4 / 3),
          "committed_theta_3pm_coeff": E2["pm"]["theta_3pm_coeff"], "committed_rel_err": E2["pm"]["theta_3pm_rel_err"],
          "synthetic_x_r": 1e-3,
          "explanation": "with k1 = k3 = 1 the saddle equation alone gives c3 = -1 + 2 + 1/3 = 4/3 + O(x^2); k3 is the FD b-derivative of the inserted 3PM formula"}
    return [
        rec(rp, find(rp, "x_r = 1e-3"), "e2.pm.theta_3pm_coeff / theta_3pm_rel_err", "self_referential_check",
            "Theta_3PM/(R_s/b_J)^3 = 4/3 is obtained by iterating the saddle-point deflection equation at a synthetic x_r = 1e-3 with k1/k3 ratios that are FD derivatives of the inserted 1PM and 3PM terms; "
            "the 4/3 is saddle algebra, not a property extracted from the eikonal phase's deflection.",
            vline('number(pm["theta_3pm_coeff"])'), ev),
    ]


# ---------------------------------------------------------------- candidate (8): Lean literals
LEAN_LITERAL = {
    "supportGeometry": "decide on 2*7 = 4*1+10 and 2*3 = 10-4; no link to the Python support constants",
    "deflection3PMCubicCoeff": "hypothesis h : c3_num - 1 = -3 + 6 already fixes c3_num = 4; omega closes it; no link to the computed theta_3pm_coeff",
    "dhrvUltraRelativisticSum": "decide on (-2) + 6 = 4",
    "pmCouplingExponents": "decide on 1+0 = 1, 1+1 = 2, 2+1 = 3; no link to the fitted exponents",
    "schwarzschild3PMRatios": "decide on 2*2 = 4 and Nat 8/4 = 2",
    "annihilationSignedCycle": "decide on (-1)^3*1*3*12 = -36",
    "annihilationTrace": "decide on -(1+3+12) = -16",
    "sm48SpeciesTrace": "decide on 4+144+144 = 292 and 292*30 = 73*120",
    "nf48SpeciesTrace": "decide on 48*3 = 144 and 144*5 = 6*120",
    "highSpinLanger": "decide on 2*52+1 = 105",
    "sparkSweepFloor": "decide on 79*5*64 = 25280 > 25000; the actual sweep alpha count is not referenced",
}
LEAN_GENERAL = {
    "thresholdVanishingStep": "valid general Nat lemma (k+1)! * x^k < x^(k+1) for x > (k+1)!; not literal, but not linked to rho_inf",
    "contractionDenomBound": "valid general Nat lemma d <= d + 4a; not linked to computed contraction values",
    "contractionExcessNonpos": "valid general lemma s <= d -> s^2 - d^2 <= 0; not linked to computed singular values",
}


def cand8():
    rp = "lean/Wave49.lean"
    out = []
    for name, note in LEAN_LITERAL.items():
        out.append(rec(rp, find(rp, f"theorem {name} "), f"lean.{name}", "lean_literal", note))
    return out


# ---------------------------------------------------------------- additional findings (design-constant echoes)
def extra():
    out = []
    e2p, e1s = "e2_eikonal_3pm.py", "e1_spark.py"
    out.append(rec(e2p, find(e2p, '"channels": list(CHANNELS),'), "e2.grid.channels", "self_referential_check",
                   "CHANNELS is DESIGN['e2']['channels']; the gate compares the design list with a copy of itself.", vline('grid["channels"] == channels')))
    out.append(rec(e2p, find(e2p, '"block_size": 3,'), "e2.grid.block_size", "literal_gated_field",
                   "literal 3 compared with 3 by the gate.", vline('grid["block_size"] == 3')))
    out.append(rec(e2p, find(e2p, '"mass_rungs_over_mp": list(ALL_MASSES),'), "e2.grid.mass_rungs_over_mp", "self_referential_check",
                   "ALL_MASSES is built from DESIGN sub_ceiling + heavy masses; the gate compares it with the same design lists.", vline('all(near(a, b, 1e-9) for a, b in zip(got_masses, expected_masses))')))
    out.append(rec(e2p, find(e2p, '"two_j": int(two_j),', after="def spin_anchor"), "e2.spin_anchor.two_j", "self_referential_check",
                   "two_j is read from DESIGN breakdown_two_j and echoed; the gate compares it with the same design constant.", vline('anch["two_j"] == c2["breakdown_two_j"]')))
    out.append(rec(e2p, find(e2p, '"mass_over_mp": float(mass),', after="def run_transplanckian_sub_ceiling"), "e2.transplanckian_sub_ceiling.mass_over_mp", "self_referential_check",
                   "mass is the design constant SPECIES (0.0194327 M_P); the <= 0.02 gate tests a design input, not a measured ceiling.", vline('number(tp["mass_over_mp"]) and tp["mass_over_mp"] <= 0.02')))
    out.append(rec(e1s, find(e1s, '"support": [A_LO, B_HI],'), "e1.kernel.support", "literal_gated_field",
                   "support is the module constants (1.0, 2.5), compared with the design support.", vline('kern["support"] == c1["support"]')))
    return out


# ---------------------------------------------------------------- proof language
PROOF_RE = re.compile(r"\b(proof|proofs|prove[sdn]?|proving|certif\w*|guarantee\w*|rigorous\w*|establish\w*|refut\w*)\b", re.I)
# Manual classification of every regex hit (line -> (is_hit, note)); unknown lines fail loudly.
CLASSIFY = {
    ("report.md", 47): (True, "'step-halving proof' and 'refuting both O(1) kinks and O(h^-1/2) cusps' for two finite-difference step sizes at four sampled alphas"),
    ("report.md", 55): (False, "section heading naming the Lean file; see line 57"),
    ("report.md", 57): (None, "borderline: calls the literal-arithmetic Lean file a certificate covering contraction inequalities and the Spark sweep floor"),
    ("report.md", 59): (True, "'These results certify finite-grid regulated EFT, partial-wave, and 1PM+2PM+3PM eikonal checks'"),
}
BORDERLINE_EXTRA = {
    ("report.md", 3): "universal phrasing 'eliminates every negative time delay across all five UV mass rungs' for a finite sampled grid",
    ("report.md", 46): "universal phrasing 'cures every failure across all five UV mass rungs' for a finite sampled grid",
}


def proof_language():
    hits, borderline = [], []
    for fn in ("report.md", "README.md"):
        for i, ln in enumerate(lines_of(fn), 1):
            if PROOF_RE.search(ln):
                key = (fn, i)
                if key not in CLASSIFY:
                    raise ValueError(f"unclassified proof-language hit {fn}:{i}")
                flag, note = CLASSIFY[key]
                item = {"file": fn, "line": i, "text": ln.strip(), "matched": sorted(set(m.lower() for m in PROOF_RE.findall(ln))), "note": note}
                if flag is True:
                    hits.append(item)
                elif flag is None:
                    borderline.append(item)
    for (fn, i), note in BORDERLINE_EXTRA.items():
        borderline.append({"file": fn, "line": i, "text": lines_of(fn)[i - 1].strip(), "matched": [], "note": note})
    return hits, sorted(borderline, key=lambda r: (r["file"], r["line"]))


def main():
    groups = {
        "1_c_hh_c_R2_literals": cand1(),
        "1b_taylor_definitional": cand_taylor_defs(),
        "2_eft_hardcoded_couplings": cand2(),
        "3_spin_cap_literals": cand3(),
        "4_annihilation_vector": cand4(),
        "5_boolean_residuals": cand5(),
        "6_pm_checks": cand6(),
        "7_theta_3pm_saddle": cand7(),
        "8_lean_literals": cand8(),
        "extra_design_echoes": extra(),
    }
    lc = "lean_check.py"
    lean_check_src = "\n".join(lines_of(lc))
    other = [{
        "id": "9_no_print_axioms",
        "file": lc,
        "line": find(lc, r'if re.search(r"\b(import|sorry|admit|native_decide|axiom)\b", src):'),
        "verified": "#print axioms" not in lean_check_src,
        "note": "lean_check.py only rejects the keyword 'axiom' by regex and never runs #print axioms. Not a tautology kind; the audit's own #print axioms (custody.json independent_axioms) shows only propext/Quot.sound or none.",
    }]
    candidates = {
        "1": {"status": "CONFIRMED", "records": [f"e1_precision.py:{r['line']}" for r in groups["1_c_hh_c_R2_literals"]]},
        "2": {"status": "CONFIRMED", "records": [f"eft_live.py:{r['line']}" for r in groups["2_eft_hardcoded_couplings"]]},
        "3": {"status": "CONFIRMED", "records": [f"e1_spark.py:{r['line']}" for r in groups["3_spin_cap_literals"]],
              "note": "literals are consistent with the implemented caps (J <= 60, 2J <= 79), so the values are not misstated"},
        "4": {"status": "CONFIRMED", "records": [f"e1_precision.py:{r['line']}" for r in groups["4_annihilation_vector"]]},
        "5": {"status": "CONFIRMED", "records": [f"e1_precision.py:{r['line']}" for r in groups["5_boolean_residuals"]]},
        "6": {"status": "CONFIRMED", "records": [f"e2_eikonal_3pm.py:{r['line']}" for r in groups["6_pm_checks"]]},
        "7": {"status": "CONFIRMED", "records": [f"e2_eikonal_3pm.py:{r['line']}" for r in groups["7_theta_3pm_saddle"]]},
        "8": {"status": "CONFIRMED", "records": [f"lean/Wave49.lean:{r['line']}" for r in groups["8_lean_literals"]],
              "not_flagged_general_lemmas": LEAN_GENERAL},
        "9": {"status": "CONFIRMED" if other[0]["verified"] else "REJECTED", "records": [f"{lc}:{other[0]['line']}"],
              "note": "recorded under other_findings (an omission, not a tautology kind)"},
    }
    considered_not_flagged = [
        {"file": "e2_eikonal_3pm.py", "line": find("e2_eikonal_3pm.py", "modified = [row + (ep ** 2) * ((radius(e) / b) ** 2) * 100.0 * helicity_odd"),
         "field": "e2.control.injected_delay",
         "note": "designed negative control: an injected helicity-odd term must flip the margin sign; passing by construction is its purpose (pipeline sensitivity), so not counted"},
        {"file": "e2_eikonal_3pm.py", "line": find("e2_eikonal_3pm.py", "hankel_err = abs(lhs - rhs) / abs(rhs)"),
         "field": "e2.pm.hankel_3pm_identity_rel_err",
         "note": "genuine quadrature check of a closed-form Bessel identity at one (b, mu, M); it checks the identity, not the eikonal sweep"},
        {"file": "e1_precision.py", "line": find("e1_precision.py", "hilbert_errs.append(rel)"),
         "field": "e1.kernel.hilbert_max_rel_err",
         "note": "independent 75-digit principal-value quadrature against the float64 kernel; not tautological"},
        {"file": "eft_live.py", "line": find("eft_live.py", "round(0.01954553 * MP_GEV)"),
         "field": "eft Lambda_sp_Cinf fallback",
         "note": "hard-coded fallback 0.01954553 M_P is used only when no species root is passed; spark_runner passes the computed e1 root, so it is not live"},
    ]
    hits, borderline = proof_language()
    tautological = [r for g in groups.values() for r in g]
    checked = sorted(set(SRC))
    out = {
        "audited_commit": MERGED,
        "lane": LANE,
        "tautological_fields": tautological,
        "tautological_count_by_kind": {k: sum(r["kind"] == k for r in tautological) for k in DESIGN["static_kinds"]},
        "candidate_review": candidates,
        "other_findings": other,
        "considered_not_flagged": considered_not_flagged,
        "proof_language_hits": hits,
        "proof_language_borderline": borderline,
        "checked_files": sorted(set(checked) | {"results/e1.json", "results/e2.json", "results/eft.json", "results/e1_precision.json"}),
        "line_basis": "1-based line numbers in the committed W49 lane at the merged commit, located by unique anchor strings",
    }
    for r in tautological:
        assert r["kind"] in DESIGN["static_kinds"] and r["line"] >= 1
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"tautological": len(tautological), "by_kind": out["tautological_count_by_kind"],
                      "proof_hits": [(h["file"], h["line"]) for h in hits],
                      "borderline": [(h["file"], h["line"]) for h in borderline]}, indent=1))


if __name__ == "__main__":
    main()
