"""Published pure photon loop terms and a diagnostic live AMD-01 score."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
import math

from flow import active_state
from coefficients import literature_coefficients
from model import HERE, MP, P, rge
from verdict import GATE

REFERENCE = HERE / "reference"
RENAMES = {
    "g2_M2_MP2": "g_2", "f2_M2_MP2": "f_2", "g3_M4": "g_3", "beta_M2": "beta",
    "c_R2F2_M6_MP2": "c_R2F2", "c_4psi_M2_MP2": "c_4psi", "c_hpsi_M6_MP2": "c_hpsi",
    "c_hh_M2_MP2": "c_hh", "c_R2": "c_R2",
}
STATUS = {"REJECT_SINGLE_CHANNEL": "EXCLUDED", "REJECT_COUPLED_SDP": "EXCLUDED",
          "FAIL_CLOSED_INVALID": "INVALID", "ADMISSIBLE": "ADMISSIBLE"}


def live_reference():
    spec = importlib.util.spec_from_file_location("amd01_live", REFERENCE / "gate/uv_eft_gate.py")
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    bounds = gate.load_certified_bounds()
    if bounds["sha256"] != GATE["amd_bounds_sha256"]:
        raise ValueError("the gate bounds differ from the pinned bytes")
    cinf = json.loads((REFERENCE / "cinf_eft.json").read_text())
    w47 = json.loads((REFERENCE / "w47_mech_b_r2.json").read_text())
    if cinf["sha256"] != bounds["sha256"] or w47["bounds_sha256"] != bounds["sha256"]:
        raise ValueError("UV boundary normalization has different bounds")
    row = next(row for row in cinf["admissible_rungs"] if row["label"] == "M_SMG")
    raw = row["units"]["dimensionless_M"]["parameters"]
    b = {name: Q(str(w47["payload"][key])) for key, name in RENAMES.items()}
    return gate, bounds, {"W49-CINF": {name: Q(raw[name]) for name in b}, "W47-mech_b_r2": b}


def factors(m):
    low = m ** 2 * Q(MP) ** 2
    high = m ** 4 * low
    return {"g_2": low, "f_2": low, "beta": m ** 2, "g_3": m ** 4,
            "c_R2F2": high, "c_4psi": low, "c_hpsi": high, "c_hh": low, "c_R2": Q(1)}


def numeric(q):
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def payload(scale, physical, unit):
    m = Q(str(scale))
    factor = factors(m)
    keys = {name: numeric(value * factor[name] if unit == "dimensionless_M" else value)
            for name, value in physical.items()}
    mass = numeric(m)
    return keys | {"M_s": mass, "M_KK": mass, "M_P_GeV": str(int(MP)),
                   "m_IR_over_M": "1/1000000", "units": unit}


def fields(mass):
    return [
        ("S", P["M_S"], "real_scalar", 1, (Q(0),)),
        ("Q", mass, "dirac", 6, (Q(2, 3), Q(-1, 3))),
        ("D", mass, "dirac", 6, (Q(-1, 3),)),
        ("PQ_radial", math.sqrt(2 * P["lambda_PQ"]) * P["f_a"], "real_scalar", 1, (Q(0),)),
        ("Phi1", P["M_Phi1"], "complex_scalar", 1, (Q(1), Q(0))),
        ("Phi2", P["M_Phi2"], "complex_scalar", 1, (Q(1), Q(0))),
    ]


def helicity_moments():
    """Crossing-odd forward dispersion integral for a unit charge.

    With b=sqrt(1-4m^2/s), the helicity differences divided by pi*alpha^2/s
    are 4[b-2(1-b^2)atanh(b)] and 8[-3b+2atanh(b)] respectively.
    The atanh moment is integrated by parts. All values are rational.
    """
    def moment(power, k):
        return sum(Q((-1) ** j * math.comb(k, j), power + 2 * j + 1)
                   for j in range(k + 1))

    def log_moment(k):
        return moment(0, k) / (2 * (k + 1))

    return {
        "complex_scalar": -(moment(2, 2) - 2 * log_moment(3)) / 8,
        "dirac": -(-3 * moment(2, 2) + 2 * log_moment(2)) / 4,
    }


def matching_terms(flow, spectrum):
    eh = literature_coefficients()
    # Table 9 of arXiv:2211.05795 expands the one-loop + + -> + + amplitude
    # with g3 multiplying s^3. lambda^2 is alpha_EM^2 in unit charge.
    g3 = helicity_moments()
    terms = []
    for name, mass, spin, multiplicity, charges in spectrum:
        x = active_state(flow, mass)
        gy2 = 3 * x["g1"] ** 2 / 5
        g22 = x["g2"] ** 2
        alpha = Q(str(gy2 * g22 / ((gy2 + g22) * rge.FOURPI)))
        q2 = multiplicity * sum(charge ** 2 for charge in charges)
        q4 = multiplicity * sum(charge ** 4 for charge in charges)
        m = Q(str(mass))
        if q2:
            correction = {name: eh[spin][k] * q4 * alpha ** 2 / m ** 4
                          for name, k in (("g_2", "g2"), ("f_2", "f2"))}
            correction["beta"] = eh[spin]["beta"] * q2 * alpha / (Q(str(math.pi)) * m ** 2)
            correction["g_3_amplitude"] = g3[spin] * q4 * alpha ** 2 / m ** 6
        else:
            correction = dict.fromkeys(("g_2", "f_2", "beta", "g_3_amplitude"), Q(0))
        terms.append((name, mass, correction))
    return terms


def run(row, flow):
    gate, bounds, boundaries = live_reference()
    spectrum = fields(row["M_2QD"])
    thresholds = dict(S=P["M_S"], **{"2QD": row["M_2QD"]},
                      PQ_radial=spectrum[3][1], Phi1=P["M_Phi1"], Phi2=P["M_Phi2"],
                      SMG=P["SMG"], MU=row["M_U"])
    terms = matching_terms(flow, spectrum)
    sources = {
        "g_2": "Euler-Heisenberg proper-time expansion and arXiv:2203.08164",
        "f_2": "Euler-Heisenberg proper-time expansion and arXiv:2203.08164",
        "beta": "arXiv:0812.4849 linear-curvature terms in the reference gate convention",
        "g_3": "arXiv:1008.1088 equations 15–16; checked against arXiv:2211.05795 table 9",
    }

    def mass_terms(key):
        return [{"field": name, "mass_GeV": mass, "shift": float(values[key])}
                for name, mass, values in terms]

    table = {key: {"source": sources[key], "mass_terms": mass_terms(key),
                   "shift": sum(r["shift"] for r in mass_terms(key))}
             for key in ("g_2", "f_2", "beta")}
    table.update(g_3=None, c_R2F2=None, c_4psi=None, c_hpsi=None)
    scores = []
    for rung, scale in thresholds.items():
        anchor = scale if rung in ("SMG", "MU") else row["M_U"]
        normalization = factors(Q(str(anchor)))
        for boundary, dimless in boundaries.items():
            coefficients = {k: v / normalization[k] for k, v in dimless.items()}
            for name, mass, shifts in terms:
                if mass > scale:
                    for key in ("g_2", "f_2", "beta"):
                        coefficients[key] += shifts[key]
            for unit in GATE["units"]:
                params = payload(scale, coefficients, unit)
                result = gate.evaluate_uv_vacuum(params, bounds=bounds)
                scores.append({
                    "rung": rung, "scale_GeV": scale, "baseline": boundary, "unit": unit,
                    "status": STATUS[result["status"]], "native_status": result["status"],
                    "coupled_margin": result.get("min_coupled_margin"),
                    "coefficient_payload": params,
                    "integrated_masses": [{"field": name, "mass_GeV": mass}
                                          for name, mass, _ in terms if mass > scale],
                })
    controls = []
    for unit in GATE["units"]:
        mb = P["SMG"]
        good = boundaries["W47-mech_b_r2"]
        for name, variant in (
            ("g_3", good | {"g_3": Q(10 ** 7)}),
            ("coupled_wall", good | {"c_hpsi": Q(25_000_000)}),
            ("M_eff", good),
            ("missing_coefficient", {k: v for k, v in good.items() if k != "g_2"}),
        ):
            m = MP / 2 if name == "M_eff" else mb
            norm = factors(Q(str(m)))
            params = payload(m, {k: v / norm[k] for k, v in variant.items()}, unit)
            result = gate.evaluate_uv_vacuum(params, bounds=bounds)
            controls.append({"unit": unit, "control": name, "status": STATUS[result["status"]],
                             "native_status": result["status"], "validation_errors": result.get("validation_errors"),
                             "excluded_only_by_coupled_sdp": result.get("excluded_only_by_coupled_sdp")})
    strict = [float(r["coefficient_payload"][k]) for r in scores for k in ("c_hh", "c_R2")]
    return {
        "matching": table, "live_scores": scores, "controls": controls, "bounds_sha256": bounds["sha256"],
        "gate_source_sha256": hashlib.sha256((REFERENCE / "gate/uv_eft_gate.py").read_bytes()).hexdigest(),
        "c_hh": max(map(abs, strict[::2])), "c_R2": max(map(abs, strict[1::2])),
        "g_3_on_shell": {"source": sources["g_3"], "mass_terms": mass_terms("g_3_amplitude"),
                         "unit": "GeV^-6", "gate_input_unit": "GeV^-4"},
        "scope": "three-channel threshold shifts with fixed boundary values for the other four channels",
    }
