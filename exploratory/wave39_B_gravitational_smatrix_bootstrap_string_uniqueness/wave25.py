"""Replay the pinned Wave 25 exact arithmetic and cross-channel joins."""

import hashlib
import json
import subprocess
from decimal import Decimal
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from verdict import GATE

ROOT = Path(__file__).resolve().parents[2]


def require(condition, name):
    if not condition:
        raise ValueError(name)


def dyadic(value):
    return Q(value["man"]) * Q(2)**value["exp"]


def replay():
    sources = {}
    hashes = {}
    for label, (path, expected) in GATE["audited_files"].items():
        blob = subprocess.check_output(["git", "show", f'{GATE["baseline"]}:{path}'], cwd=ROOT)
        digest = hashlib.sha256(blob).hexdigest()
        require(digest == expected, f"{label} digest")
        sources[label] = json.loads(blob, parse_float=Decimal)
        hashes[label] = digest

    c3, c4, e3, s4, g2 = (sources[key] for key in ("A5 c3", "A5 c4", "A1c e3", "A2d S4", "A3g g2"))
    mass, hubble = Q(c3["common_M_primary_GeV"]), Q(c3["common_H0_GeV"])
    require(Q(c3["common_M_secondary_GeV"]) == 2 * mass, "A5 secondary mass")
    require(Q(c3["common_c1"]) == Q(2801, 100), "A5 c1")
    require(Q(s4["common_M_primary_GeV"]) == mass, "A2d mass")
    require(c4["mutations_total"] == c4["mutations_passed"] == len(c4["mutation_battery"]) == 30,
            "A5 C4 archived mutation ledger")
    require(c4["erratum60_status"]["link1_global_verdict"] == GATE["scope"]["link1_grade"]
            and c4["erratum60_status"]["link1_full_pass_granted"] is False, "A5 scope")
    require(any(row["id"] == "L1-OPEN-03" and row["status"] == "OPEN_R4_G0_SEPARATE"
                for row in c4["open_link1_blockers_ledger"]), "A5 R4 scope")

    negative = c4["pumice_1702_negative_control"]
    weights = [list(map(Q, negative[field])) for field in ("w_diag", "w_off")]
    w11 = weights[0][0] + weights[0][1] / 4
    w12 = weights[1][0]
    determinant = w11**2 - w12**2
    require(determinant == Q(c4["pumice_counterexample_det"]) < 0, "A5 integrated PSD witness")
    # The symmetric 3x3 matrix has unit diagonal, two +3/4 and one -3/4 off-diagonal.
    u = Q(3, 4)
    determinant3 = 1 - 3 * u**2 - 2 * u**3
    require(determinant3 == Q(c4["pumice_3x3_counterexample_det"]) < 0, "A5 3x3 determinant")
    bessel_upper = sum(Q((-4)**i, factorial(i)**2) for i in range(9))
    require(bessel_upper == Q(c4["pumice_3185_j0_4_upper_bound"])
            == Q(g2["j0_4_counterexample"]["exact_rational_upper_bound_s8"]) < 0,
            "shared Bessel witness")
    rows = {}
    for scheme, entry in c3["per_mir_scheme"].items():
        eps = Q(entry["m_IR_over_M"])
        require(eps == (hubble / mass if scheme == "H0_over_me" else Q(scheme)), "IR coordinates")
        caps = {k: Q(v) for k, v in entry["channel_bmax_raw_Mb_caps"].items()}
        cap = min(caps.values())
        require(len(caps) == 5 and cap == caps[entry["binding_channel"]]
                == Q(entry["common_bmax_Mb_linear_dimless"]), "five-channel minimum")
        require(cap / mass == Q(entry["common_bmax_physical_GeV_inv"]), "raw Mb conversion")
        g2_scheme = g2["schemes"][scheme]
        b_tilde = Q(g2_scheme["b_tilde_max_binding"])
        require(eps == Q(g2_scheme["m_IR_over_M"]), "g2 IR coordinates")
        require(Q(g2_scheme["delta_ir_exact"]) == eps**2 / (1 - eps**2)**5, "g2 excision")
        require(b_tilde - 1 == caps["hpsi_u1_ir_control"], "g2 raw cap")
        require(Q(entry["coord_factor_lumen_region2"]) * b_tilde <= b_tilde - 1,
                "g2 safe rescale")
        bounds = {}
        for key, functional in s4["functionals"].items():
            a = functional["per_mir_scheme"][scheme]
            require(eps == Q(a["m_IR_over_M"]), "S4 IR coordinates")
            delta = Q(a["delta_ir_b2_upper_exact"]) + Q(a["delta_ir_b3_amgm_upper_exact"])
            require(delta == Q(a["delta_ir_total_upper_exact"]) > 0, "S4 error additivity")
            require(Q(a["physical_b_lin_max_GeV_inv_exact"]) * mass == Q(a["b_lin_max_int"]),
                    "S4 impact parameter")
            bounds[key] = {"slope": a["eft_bound"]["log_slope_exact"],
                           "intercept": a["eft_bound"]["intercept_exact"],
                           "cap": a["b_lin_max_int"]}
        require(Q(bounds["F_g3_imp"]["slope"]) == Q(12492480, 330151)
                and Q(bounds["F_g4_imp"]["slope"]) == Q(99, 7), "S4 exact slopes")
        require(min(v["cap"] for v in bounds.values()) == caps["hh_a2b_dd_corridor"],
                "S4 binding hh cap")
        a1 = e3["ir_impact_parameter_ceilings"][scheme]
        a1_cap = dyadic(a1["b_tilde_max_lb"])
        a5_tilde = Q(entry["common_bmax_tilde_dimless"])
        require(a1_cap > a5_tilde == Q(a1["a5_binding_lumen_r2_cap_tilde"]), "A1c headroom")
        require(min(dyadic(a["b_tilde_max_lb"]) for a in a1["per_benchmark"].values()) == a1_cap,
                "A1c minimum dyadic")
        pure = a1["per_benchmark"]["pure_g2_sharp"]
        a1_slope = dyadic(pure["M_g_ub"])
        require(Q(3243, 125) <= a1_slope < Q(3243, 125) + Q(1, 10**9), "A1c outward slope")
        rows[scheme] = dict(epsilon=str(eps), raw_caps={k: str(v) for k, v in caps.items()},
                            common_raw_cap=str(cap), common_physical_GeV_inv=str(cap / mass),
                            a1c_over_lumen_tilde=float(a1_cap / a5_tilde), a2d=bounds,
                            hpsi_tilde_cap=str(b_tilde))
    return dict(hashes=hashes, rows=rows, integrated_det=str(determinant),
                determinant3=str(determinant3), bessel_upper=str(bessel_upper),
                mass_GeV=str(mass), hubble_GeV=str(hubble), c1=c3["common_c1"],
                archived_c4_mutations=30, l1_open_03="OPEN_R4_G0_SEPARATE")
