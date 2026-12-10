"""Threshold moments and direct execution of the pinned AMD-01 scorer."""
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import pi, sqrt

from scipy.integrate import quad

AMD_SHA = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"


def moments():
    def vacuum(kind):
        if kind == "fermion":
            return 8*quad(lambda x: (x*(1-x))**3, 0, 1, epsabs=1e-14)[0]
        return quad(lambda x: (1-2*x)**2*(x*(1-x))**2, 0, 1, epsabs=1e-14)[0]

    def graviton_fermion(kind, left):
        def moment(x, w):
            u = 1-x
            d = x+u*w
            if kind == "heavy_vl":
                kernel = w*w*u*u*(1-u*w)/d**2 if left else x*w*u*u/d**2
            else:
                kernel = w**3*u**3/d**2 if left else x*x*w*u/d**2
            return x*x*u*kernel/32
        return quad(lambda x: quad(lambda w: moment(x, w), 0, 1, epsabs=1e-14)[0],
                    0, 1, epsabs=1e-14)[0]

    def graviton_photon(kind):
        def integral(v, c):
            a, b = 1-v*v, 1-c*c
            den = a+v*v*b
            if kind == "fermion":
                num = (v**4*b*(2-v*v*b)+v*v*a*(1+v*v))*b
            else:
                num = 0.5*(v**6*b*b+v*v*a*a)*b
            return v*v*a*a*num/(512*den*den)
        return quad(lambda v: 2*quad(lambda c: integral(v, c), 0, 1, epsabs=1e-14)[0],
                    0, 1, epsabs=1e-14)[0]

    # Fourth-order terms of x*coth(x) and x/sinh(x), with magnetic/electric
    # partners obtained by x -> i*x. Convert (E.B)^2 and (B^2-E^2)^2.
    records = {}
    for kind, a2, a4, pref, beta in (
        ("fermion", F(1, 3), -F(1, 45), -2, F(1, 360)),
        ("scalar", -F(1, 6), F(7, 360), 1, -F(1, 720)),
    ):
        even = pref*a4/4
        odd = pref*(2*a4-a2*a2)/16
        records[kind] = {"g_2": float(8*(even+odd)), "f_2": float(8*(even-odd)),
                         "beta": float(beta), "c_4psi": vacuum(kind),
                         "c_R2F2": graviton_photon(kind)}
    records["hpsi"] = {
        kind: {label: graviton_fermion(kind, label == "L") for label in ("L", "R")}
        for kind in ("heavy_vl", "heavy_scalar")
    }
    return records


def gate_module(amd):
    digest = sha256((amd/"results/gate_bounds.json").read_bytes()).hexdigest()
    spec = spec_from_file_location("live_amd", amd/"uv_eft_gate.py")
    selected = module_from_spec(spec)
    spec.loader.exec_module(selected)
    if digest != AMD_SHA or selected.BOUNDS_SHA256 != digest:
        raise ValueError("AMD bounds pin differs")
    return selected, selected.load_certified_bounds(amd)


def evaluate(ev, gate, amd):
    measured = moments()
    eft = ev["eft"]
    src = eft["matching"]
    source = {key: {mr["field"]: mr for mr in row["mass_terms"]} for key, row in src.items()}
    spectrum = {
        "S": (None, 0, 0, 1), "Phi1": ("scalar", 1, 1, 4),
        "D": ("fermion", 6/9, 6/81, -24), "Phi2": ("scalar", 1, 1, 4),
        "Q": ("fermion", 6*5/9, 6*17/81, -48), "PQ_radial": (None, 0, 0, 1),
    }
    mp = gate["MP_GeV"]
    rebuilt = {}
    for field, (spin, q2, q4, dof) in spectrum.items():
        row_h = source["c_hpsi"][field]
        m = row_h["mass_GeV"]
        hkind = "heavy_vl" if spin == "fermion" else "heavy_scalar"
        chiral = sum(measured["hpsi"][hkind][k]*row_h[f"y2_{k}"] for k in ("L", "R"))
        shifts = dict.fromkeys(src, 0.0)
        shifts["g_3"] = dof/(40320*pi*pi*m*m*mp*mp)
        shifts["c_hpsi"] = chiral/(pi*pi*m**6*mp*mp)
        if q2:
            kernels = measured[spin]
            # Recover alpha_EM from the archived RF^2 threshold solely as an
            # input to the independent inter-channel comparison.
            alpha = source["beta"][field]["shift"]*pi*m*m/(kernels["beta"]*q2)
            shifts.update(g_2=kernels["g_2"]*q4*alpha**2/m**4,
                          f_2=kernels["f_2"]*q4*alpha**2/m**4,
                          beta=kernels["beta"]*q2*alpha/(pi*m*m),
                          c_4psi=kernels["c_4psi"]*q2*(2/3)**2*alpha**2/m**4,
                          c_R2F2=kernels["c_R2F2"]*q2*alpha/(pi*m**6*mp**2))
        rebuilt[field] = shifts

    scorer, bounds = gate_module(amd)
    scored = []
    for table in ("live_scores", "live_scores_2x", "controls"):
        for row in eft[table]:
            score = scorer.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
            scored.append({
                "table": table, "key": [row[k] for k in ("rung", "baseline", "control", "unit") if k in row],
                "admissible": score["admissible"], "native": score["status"],
                "matches": score["status"] == row["native_status"],
                "margin": score.get("min_coupled_margin"),
            })
    relative = {}
    for key in src:
        relative[key] = max((abs(rebuilt[f][key]/source[key][f]["shift"]-1)
                             for f in rebuilt if source[key][f]["shift"]), default=0)
    state = ev["rge"]["phi1_state"]
    phi2_charm = (sum(measured["hpsi"]["heavy_scalar"].values())*state["y_u2"]**2
                  /(pi*pi*state["m2"]**6*mp*mp))
    return {"moments": measured, "reconstructed_shifts": rebuilt, "relative_disagreements": relative,
            "charm_Phi2_contact_at_input_GeV_m8": phi2_charm,
            "bounds_sha256": AMD_SHA, "scores": scored,
            "input_binding": "charged alpha inferred from archived beta; chiral threshold Yukawas imported as inputs"}
