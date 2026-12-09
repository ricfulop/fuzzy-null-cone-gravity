"""C1a-N1 parameter sweeps and the secondary lifted-flavon diagnostic."""
from fractions import Fraction
import math

import numpy as np

import boltzmann
import group_theory as gt
import rge
from verdict import DESIGN

FA = DESIGN["axion_scales_GeV"]
H_BAR = 6.582119569e-25


def evaluate(fa, top=0, alpha=0, higgs=0, y=1e-5, extra=None, *, keep_flow=False):
    extra_content = {extra: 1} if extra else None
    point = rge.Point("N1", top, alpha, higgs, mode="full", decay_y=y, fa=fa,
                      extra_vl=extra_content, extra_vl_mass=fa)
    w = rge.BASE_W + 1 + 2 + 2 * 36 + 2 * 18 + 2 * 4 + (18 if extra else 0)
    row = {"fa": fa, "top": top, "alpha": alpha, "higgs": higgs, "y": y,
           "extra_quark": extra, "weight": w, "planck": rge.MP,
           "ceiling": DESIGN["species_anchor_GeV"] * math.sqrt(rge.BASE_W / w)}
    solution = point.solve(rge.MVL_SEED["N1"])
    if not solution["found"]:
        return row | {"failure": "unification_root_missing"}
    upper = solution["_flow"]
    mv = solution["M_VL_GeV"]
    lower = rge.Flow(point.x0, point.t0, math.log(mv), rge.events_for("N1", None, "full"), "full")
    components = {
        "Higgs": min(lower.diag.lH_min, upper.diag.lH_min),
        "singlet": min(lower.diag.lS_min, upper.diag.lS_min),
        "Higgs_singlet_portal": min(lower.diag.marg_S, upper.diag.marg_S),
        "Phi": upper.diag.phi_lam_min,
        "Phi_portal_pairwise": upper.diag.phi_marg_min,
        "PQ_radial": upper.diag.pq_lambda_min,
    }
    maxima = [max(diag.max_alpha * rge.FOURPI, diag.max_yuk2, diag.max_quart)
              for diag in (lower.diag, upper.diag)]
    phi_log_mass = math.log(rge.N1_BENCH["M_Phi"][0])
    xs = upper.state_at(phi_log_mass)[0] if upper.t_end >= phi_log_mass else None
    active_phase = upper.phase_end
    def finite_or_none(value):
        return value if math.isfinite(value) else None
    row |= {
        "lambda_min": finite_or_none(min(components.values())),
        "stability_components": {k: finite_or_none(v) for k, v in components.items()},
        "max_q": max(maxima), "end_scale": math.exp(upper.t_end),
        "mu": solution["M_U_GeV"], "mv": mv, "alpha_u": solution["alpha_U"],
        "proton_floor": solution["superk_floor_GeV"],
        "mismatch": solution["max_inv_alpha_residual"] * solution["alpha_U"],
        "lifetime_s": 16 * math.pi * H_BAR / (y ** 2 * mv),
        "g2_phi1": float(xs[1]) if xs is not None else None,
        "gY_phi1": float(xs[0] * math.sqrt(3 / 5)) if xs is not None else None,
        "active_new_colored_dirac_multiplets": active_phase.nQ + active_phase.nD + active_phase.nX + active_phase.nU,
    }
    return (row, (lower, upper)) if keep_flow else row


def bbn_yukawas():
    return [*map(float, np.geomspace(1e-16, 0.3, 39)[0:-1]), 0.3]


def pq_record(fa, central):
    # Only D_1L carries a nonzero charge. For a color fundamental 2T=1.
    charges = {"P": 1, "D1L": 1, "D1R": 0, "qL": 0, "H": 0}
    t3 = gt.dynkins(gt.REP["VLD"])[2]
    anomaly = 2 * t3 * (charges["D1L"] - charges["D1R"])
    return {"fa": fa, "charges": charges, "color_anomaly": int(anomaly),
            "extra_colored_fields": central["active_new_colored_dirac_multiplets"] - sum(rge.VL_COUNTS.values()),
            "pq_decay_charge": -charges["qL"] + charges["H"] + charges["D1R"],
            "pq_mass_charge": charges["P"] - charges["D1L"] + charges["D1R"],
            "pq_yukawa": math.sqrt(2) * central["mv"] / fa}


def lifted_flavon(vev, lam_sigma):
    events = rge.events_for("N2", rge.MVL_SEED["N2"], "full", vev=vev, lam_sigma=lam_sigma)
    mt, x = rge.initial_state(0, 0, 0)
    flow = rge.Flow(x, math.log(mt), math.log(rge.MP), events, "full")
    # Casas-Ibarra benchmark in its light Takagi basis (U=I). A unitary
    # external PMNS change of basis does not alter the reconstruction test.
    light_eV = np.sqrt([0.002 ** 2, 0.002 ** 2 + 7.42e-5, 0.002 ** 2 + 2.51e-3])
    light = np.diag(light_eV * 1e-9)
    heavy = np.array(rge.N2_BENCH["M_N"])
    z = 0.5 - 0.029j
    c, s = np.cos(z), np.sin(z)
    rotation = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    ew = 246.22 / math.sqrt(2)
    Y = 1j * np.sqrt(light) @ rotation @ np.diag(np.sqrt(heavy)) / ew
    reconstruction = -ew ** 2 * (Y / heavy) @ Y.T
    return {"vev": vev, "lambda_sigma": lam_sigma, "end_scale": math.exp(flow.t_end),
            "seesaw_relative_error": float(np.linalg.norm(reconstruction - light) / np.linalg.norm(light)),
            "seesaw_Tr_YdagY": float(np.linalg.norm(Y) ** 2),
            "m_n_over_vev": [mass / vev for mass in rge.N2_BENCH["M_N"]],
            **flow.diag.summary()}


def gauge_checks():
    sm_b, sm_matrix = gt.beta_coefficients(gt.sm_content())
    # Luo-Xiao, SM in GUT normalization. The comparison tests the executable
    # group-invariant routine with an independent analytic matrix.
    sm_reference = [
        Fraction(41, 10), Fraction(-19, 6), -7,
        Fraction(199, 50), Fraction(27, 10), Fraction(44, 5),
        Fraction(9, 10), Fraction(35, 6), 12,
        Fraction(11, 10), Fraction(9, 2), -26,
    ]
    full = gt.sm_content()
    full["weyl"] += [("VLQ", 4), ("VLD", 4)]
    full_b, full_matrix = gt.beta_coefficients(full)
    delta_b = [a - b for a, b in zip(full_b, sm_b)]
    delta_matrix = [a - b for fa, sa in zip(full_matrix, sm_matrix) for a, b in zip(fa, sa)]
    return {"sm_measured": list(map(str, sm_b + sum(sm_matrix, []))),
            "sm_reference": list(map(str, sm_reference)),
            "vl_delta_b": list(map(str, delta_b)), "vl_delta_matrix": list(map(str, delta_matrix))}


def anchors(g2, g_y):
    ref = boltzmann.solve(g2=g2, g_y=g_y, method="LSODA", rtol=1e-10)
    phase = DESIGN["eta_B_target"] / ref["eta_B"]
    rows = [boltzmann.solve(sin_delta=phase, g2=g2, g_y=g_y, method=method, rtol=1e-10)
            for method in ("LSODA", "Radau")]
    return rows


def corridor_row(i, j, g2, g_y):
    size = DESIGN["corridor_axis_points"]
    yn = float(np.geomspace(1e-3, 3e-2, size)[i])
    yu = float(np.geomspace(1e-2, 0.15, size)[j])
    run = boltzmann.solve(yn, yu, g2=g2, g_y=g_y)
    slope = run["eta_B"]
    phase_low, phase_high = DESIGN["cp_bounds"]
    return {"i": i, "j": j, "y_nu1": yn, "y_u1": yu, "eta_per_phase": slope,
            "phase_for_target": DESIGN["eta_B_target"] / slope if slope > 0 else None,
            "eta_at_phase_bounds": [slope * phase_low, slope * phase_high],
            "delta_neff": run["delta_neff"]}
