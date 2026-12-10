"""Wilson matching from the independent threshold run and native gate scoring."""
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import log, pi, sqrt

from coupled_flow import MP, record_state, singlet_match
from eft_audit import gate_module, moments
from probe_a import read

MULTIPLICITIES = {
    "S":("neutral",0,0,1), "Phi1":("scalar",1,1,4),
    "D":("fermion",6/9,6/81,-24), "Phi2":("scalar",1,1,4),
    "Q":("fermion",6*5/9,6*17/81,-48), "PQ_radial":("neutral",0,0,1),
}
CHANNELS = ("g_2","f_2","beta","g_3","c_R2F2","c_4psi","c_hpsi")
W47_KEYS = ("g2_M2_MP2","f2_M2_MP2","beta_M2","g3_M4","c_R2F2_M6_MP2",
            "c_4psi_M2_MP2","c_hpsi_M6_MP2","c_hh_M2_MP2","c_R2")
MAPPED = {"ADMISSIBLE":"ADMISSIBLE","REJECT_SINGLE_CHANNEL":"EXCLUDED",
          "REJECT_COUPLED_SDP":"EXCLUDED","FAIL_CLOSED_INVALID":"INVALID"}


def threshold_couplings(card, row, flow):
    pq = sqrt(2*card["lambda_PQ"])*card["f_a"]
    masses = dict(zip(MULTIPLICITIES,(card["M_S"],card["M_Phi1"],row["M_D"],
                                    card["M_Phi2"],row["M_Q"],pq),strict=True))
    return {k:record_state(flow,log(v)) for k,v in masses.items()}


def match(card,light_couplings,row,reference):
    pq = sqrt(2*card["lambda_PQ"])*card["f_a"]
    masses = dict(zip(MULTIPLICITIES,(card["M_S"],card["M_Phi1"],row["M_D"],
                                    card["M_Phi2"],row["M_Q"],pq),strict=True))
    kernels = moments()
    for branch in kernels["hpsi"].values():
        for k,v in branch.items():
            exact = float(Fraction(v).limit_denominator(1_000_000))
            if abs(v/exact-1)>2e-10:
                raise ValueError("Unstable rational reconstruction of the chirality moment")
            branch[k]=exact
    portal, _, v_s, _, _ = singlet_match(0,card)
    mixing = -(portal*v_s+card["mu_HS"])*246.22/card["M_S"]**2
    thresholds = []
    charm_terms = {}
    for key,(spin,q2,q4,signed_dof) in MULTIPLICITIES.items():
        state = light_couplings[key]
        mass = masses[key]
        weak_squares = [0.6*state["g1"]**2,state["g2"]**2]
        alpha_em = weak_squares[0]*weak_squares[1]/(4*pi*sum(weak_squares))
        top_l = {"S": (state["yt"]*mixing)**2/2,
                 "D": state.get("d12",0)**2}.get(key,0.0)
        top_r = {"S": top_l,"Q":2*state.get("yQ1",0)**2}.get(key,0.0)
        kind = "heavy_vl" if spin=="fermion" else "heavy_scalar"
        kernel_l = kernels["hpsi"][kind]["L"]
        kernel_r = kernels["hpsi"][kind]["R"]
        denom = pi**2*mass**6*MP**2
        vals = dict.fromkeys(CHANNELS,0.0)
        # CHLPS Table 1 uses pair threshold 2m and gives
        # g3*(2m)^2/G_N^2 = signed_dof*(2/315). Convert to the
        # AMD coefficient by multiplying the amplitude-basis g3 by M_P^2.
        newton = 1/(8*pi*MP**2)
        vals["g_3"] = (2/315)*signed_dof*newton**2*MP**2/(2*mass)**2
        vals["c_hpsi"] = (kernel_l*top_l+kernel_r*top_r)/denom
        if key in ("Phi1","Phi2"):
            tag = key[-1]
            yc = state[f"yu{tag}_r"]**2+state[f"yu{tag}_i"]**2
            charm_terms[key] = (kernel_l+kernel_r)*yc/denom
        if key=="Q":
            charm_terms[key] = 2*kernel_r*state["yQ2"]**2/denom
        if q2:
            f = kernels[spin]
            vals.update(g_2=f["g_2"]*q4*alpha_em**2/mass**4,
                        f_2=f["f_2"]*q4*alpha_em**2/mass**4,
                        beta=f["beta"]*q2*alpha_em/(pi*mass**2),
                        c_R2F2=f["c_R2F2"]*q2*alpha_em/(pi*mass**6*MP**2),
                        c_4psi=f["c_4psi"]*q2*(2/3)**2*alpha_em**2/mass**4)
        thresholds.append({"field":key,"mass":mass,"alpha_em":alpha_em,"y2_L":top_l,"y2_R":top_r,
                           "L_kernel":kernel_l if top_l else 0.0,"R_kernel":kernel_r if top_r else 0.0,
                           "L_shift":kernel_l*top_l/denom,"R_shift":kernel_r*top_r/denom,"shifts":vals})
    all_records = {}
    for name in CHANNELS:
        terms = []
        doubled = 2 if name in ("c_hpsi","c_R2F2") else 1
        for t in thresholds:
            per = {"field":t["field"],"mass_GeV":t["mass"],"shift":t["shifts"][name]}
            if name == "c_hpsi":
                per.update({k:t[k] for k in ("y2_L","y2_R","L_kernel","R_kernel","L_shift","R_shift")})
                per["unaveraged_2x_shift"] = 2*per["shift"]
            terms.append(per)
        total = sum(t["shift"] for t in terms)
        orig = reference["matching"][name]
        all_records[name] = {"source":orig["source"],"unit":orig["unit"],"mass_terms":terms,"shift":total,
                             "exact_shift_rational_decimal":str(total),
                             "unaveraged_2x_shift":doubled*total}
    return thresholds,all_records,charm_terms


def as_decimal(text):
    ratio = Fraction(str(text))
    return Decimal(ratio.numerator)/Decimal(ratio.denominator)


def dimensional_scaling(mass):
    mp = Decimal(str(int(MP)))
    return dict(zip((*CHANNELS,"c_hh","c_R2"),
                    (mass**2*mp**2,mass**2*mp**2,mass**2,mass**4,mass**6*mp**2,mass**2*mp**2,
                     mass**6*mp**2,mass**2*mp**2,Decimal(1)),strict=True))


def score(card,row,thresholds,reference_dir,amd):
    pin, bounds = gate_module(amd)
    low = read(reference_dir/"w47_mech_b_r2.json")
    hi = read(reference_dir/"cinf_eft.json")
    if (low["bounds_sha256"],hi["sha256"]) != (bounds["sha256"],)*2:
        raise ValueError("Boundary input changed conventions")
    upper = next(r for r in hi["admissible_rungs"] if r["label"]=="M_SMG")
    upper = upper["units"]["dimensionless_M"]["parameters"]
    masses = {t["field"]:t["mass"] for t in thresholds}
    scales = {"sub_S":0.5*masses["S"],"S":masses["S"],"Phi1":masses["Phi1"],"2D":masses["D"],
              "Phi2":masses["Phi2"],"2Q":masses["Q"],"PQ_radial":masses["PQ_radial"],
              "SMG":card["SMG"],"MU":row["M_U"]}

    def grade(payload):
        out = pin.evaluate_uv_vacuum(payload,bounds=bounds)
        return {"native_status":out["status"],"status":MAPPED[out["status"]],
                "coupled_margin":out.get("min_coupled_margin"),
                "single_channel_margin":out.get("min_single_channel_margin"),
                "validation_errors":out.get("validation_errors",[])}

    with localcontext() as ctx:
        ctx.prec = 70
        upper = {k:as_decimal(upper[k]) for k in (*CHANNELS,"c_hh","c_R2")}
        lower = {k:as_decimal(low["payload"][j]) for k,j in zip(upper,W47_KEYS,strict=True)}

        def make(physical,unit,mass):
            factor = dimensional_scaling(mass)
            def serialize(x):
                with localcontext() as formatting:
                    formatting.prec = 37
                    return str(+x)
            return {k:serialize(value*factor[k] if unit=="dimensionless_M" else value)
                    for k,value in physical.items()} | {
                "units":unit,"M_s":str(mass),"M_KK":str(mass),"M_P_GeV":str(int(MP)),
                "m_IR_over_M":"1/1000000",
            }

        scores = {"live_scores":[],"live_scores_2x":[]}
        for name, bound in (("W49-CINF",upper),("W47-mech_b_r2",lower)):
            for rung, scale in scales.items():
                mass = Decimal(str(scale))
                anchor = mass if rung in {"SMG","MU"} else Decimal(str(row["M_U"]))
                anchor_normalization = dimensional_scaling(anchor)
                boundary = {k:value/anchor_normalization[k] for k,value in bound.items()}
                active = [t for t in thresholds if t["mass"]>scale]
                for tag,variant in (("live_scores",1),("live_scores_2x",2)):
                    physical = boundary.copy()
                    for t in active:
                        for k,shift in t["shifts"].items():
                            physical[k] += as_decimal(shift)*(variant if k in ("c_R2F2","c_hpsi") else 1)
                    for unit in ("dimensionless_M","physical_GeV"):
                        payload = make(physical,unit,mass)
                        scores[tag].append({"rung":rung,"baseline":name,"unit":unit,"scale_GeV":scale,
                                            "coefficient_payload":payload,**grade(payload),
                                            "integrated_masses":[{"mass_GeV":t["mass"],"field":t["field"]} for t in active]})
        controls = []
        # Values of the four named negative controls are part of the gate contract.
        dimensionless_controls = {
            "g_3": lower | {"g_3":Decimal(10**7)},
            "coupled_wall": lower | {"c_hpsi":Decimal(25_000_000)},
            "M_eff": lower,
            "missing_coefficient": {k:v for k,v in lower.items() if k!="g_2"},
        }
        for key,unit in product(dimensionless_controls,("dimensionless_M","physical_GeV")):
            mass = Decimal(str(MP/2 if key=="M_eff" else card["SMG"]))
            fac = dimensional_scaling(mass)
            physical = {k:v/fac[k] for k,v in dimensionless_controls[key].items()}
            payload = make(physical,unit,mass)
            controls.append({"control":key,"unit":unit,"coefficient_payload":payload,**grade(payload)})
    return {**scores,"controls":controls}


def evaluate(card,row,couplings,ref,reference_dir,amd):
    thresholds,matching,charm = match(card,couplings,row,ref)
    scored = score(card,row,thresholds,reference_dir,amd)
    return {"thresholds":thresholds,"matching":matching,"charm_shifts":charm,**scored}
