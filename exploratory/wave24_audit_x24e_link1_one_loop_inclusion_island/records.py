"""Independent fractional C5 classifier and adversarial input bank."""
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor

from physics import EDGES, WINDOW, ball, endpoints, bare
from boxes import imul, iadd

LIGHT = dict(label="N8", gravitons=1, gravitinos=8, vectors=28, weyl=56, scalars=70)
NORM = dict(basis=["1","s^2+t^2+u^2","stu","(s^2+t^2+u^2)^2"], mass_powers=[6,10,12,14],
            units="M_gap = 1, 8 pi G and the MHV spinor factor stripped, lambda = G_N M_gap^2")


def number(x):
    if type(x) not in (int,str):
        raise ValueError("expected exact number")
    return Q(x)


def pair(bounds):
    if not isinstance(bounds,(list,tuple)) or len(bounds)!=2:
        raise ValueError("expected pair")
    left,right = map(number,bounds)
    if left>right:
        raise ValueError("negative width")
    return left,right


def classify(record, model, support, radii, *, strict=True):
    """Return class and minimum signed slack in target-row units when defined."""
    try:
        lam = pair(record["lambda"])
        if strict and "lnE" in record and "E" in record:
            raise ValueError("ambiguous cutoff")
        if "lnE" in record:
            e = pair(record["lnE"])
        else:
            lo,hi = pair(record["E"])
            if lo <= 0:
                raise ValueError("nonpositive cutoff")
            e = (Q(floor(endpoints(ball(lo).log())[0]*10**15),10**15),
                 Q(ceil(endpoints(ball(hi).log())[1]*10**15),10**15))
        if not EDGES[0]<=lam[0]<=lam[1]<=EDGES[-1]:
            raise ValueError("coupling outside certification")
        if e[1]>WINDOW[1] or lam[1]*(-e[0])>Q(1,10) or (strict and e[0]<WINDOW[0]):
            raise ValueError("cutoff outside certification")
        if record["light_content"] != LIGHT or record["normalization"] != NORM:
            raise ValueError("spectrum or normalization mismatch")
        if record["cap_normalization"]!="x^-3":
            raise ValueError("cap mismatch")
        sl = record["slice"]
        if sl["susy_slice"]!="maximal" or number(sl["a3"]) or number(sl["f0"]):
            raise ValueError("helicity slice mismatch")
        scheme = record["scheme"]
        if scheme["name"] not in ("finite_transfer_mu_E","keyhole_genus_one"):
            raise ValueError("scheme unknown")
        if len(scheme["tolerance"])!=4 or len(record["coefficients"])!=4:
            raise ValueError("dimension mismatch")
        tol = [number(x) for x in scheme["tolerance"]]
        if min(tol)<0:
            raise ValueError("negative tolerance")
        if strict and scheme["name"]=="keyhole_genus_one":
            return "UNDECIDED", None
        coeffs = [(l-t,h+t) for (l,h),t in zip(map(pair,record["coefficients"]),tol)]
    except (ValueError,KeyError,TypeError,ZeroDivisionError):
        return "INVALID",None

    low_high = []
    c0 = bare()
    for lam_value,e_value in product(lam,e):
        t = []
        for r,row in enumerate(model):
            loop_coeffs = [imul((lam_value,)*2, iadd(a,imul((2*e_value,)*2,b))) for a,b in row]
            low,high = loop_coeffs[0]
            for tree,dx,g in zip(c0[r],loop_coeffs[1:],coeffs):
                l,h = imul(iadd((tree,tree),dx),g)
                low,high = low+l,high+h
            t.append((low,high))
        low_high.append((lam_value,t))
    in_slack = min(radius/lam[1]-max(abs(l),abs(h))
                   for _,t in low_high for radius,(l,h) in zip(radii,t))
    if in_slack>=0:
        return "PASS",float(in_slack)
    out_slack = max(min((t[r][0] if sign==1 else -t[r][1])-n/v for v,t in low_high)
                    for r,n in enumerate(support) for sign in (1,-1))
    return ("REJECT",float(out_slack)) if out_slack>0 else ("UNDECIDED",float(in_slack))


def challenges(base, model, support, radii):
    out = {}
    def new(name, **changes):
        record = deepcopy(base)
        record.update(changes)
        out[name] = record
        return record

    new("window_both_closed", **{"lambda":["1/1600","1/100"]})
    new("W1_one_tick", lnE=["-10","-4.25869999999"])
    new("W2_one_tick", **{"lambda":["1/100","1/100"],"lnE":["-10.00000000001","-10"]})
    new("below_frozen_but_W2_safe", lnE=["-11","-11"])
    new("two_cutoffs_disagree", E=["1","1"])
    bad = deepcopy(NORM)
    bad["mass_powers"][2] = 10
    new("wrong_dimension", normalization=bad)
    new("strong_contact", coefficients=[["500000","500000"]]+[["0","0"]]*3)
    new("strong_coupling", **{"lambda":["1/20","1/20"]})
    new("keyhole_zero_unsubstantiated", scheme={"name":"keyhole_genus_one","tolerance":["0"]*4})
    new("negative_tolerance", scheme={"name":"finite_transfer_mu_E","tolerance":["0","0","-1","0"]})
    new("float_coefficient", coefficients=[[0.01,0.02]]+[["0","0"]]*3)
    invalid = new("nonpositive_E", E=["0","1/100"])
    del invalid["lnE"]
    new("missing_norm").pop("normalization")
    new("unknown_scheme", scheme={"name":"arbitrary","tolerance":["0"]*4})
    new("uncertain_sign_strong", coefficients=[["-500000","500000"]]+[["0","0"]]*3)
    # The first closed massive level uses dimensionless s = alpha' s_phys / 4.
    z3,z5,z7 = (ball(n).zeta() for n in (3,5,7))
    string_box = []
    for x in (2*z3,z5,2*z3*z3,z7/2):
        lo,hi = endpoints(x)
        string_box.append([str(Q(floor(lo*10**12),10**12)),str(Q(ceil(hi*10**12),10**12))])
    new("N8_Virasoro_Shapiro_tree", **{"lambda":["1/200","1/200"],"coefficients":string_box})
    # Hold both parameters fixed to land exactly on one rational row bound.
    lam, ell = Q(1,800), Q(-12)
    src, dressing = model[0][:2]
    term = imul((lam,lam), iadd(src[0],imul((ell,ell),src[1])))
    column = iadd((Q(1),Q(1)),imul((lam,lam),
                                  iadd(dressing[0],imul((ell,ell),dressing[1]))))
    on_inner = (radii[0]/lam-term[1])/column[1]
    on_outer = (support[0]/lam-term[0])/column[0]
    for name,value in (("inner_equality",on_inner),("inner_above",on_inner+Q(1,10**9)),
                       ("outer_equality",on_outer),("outer_above",on_outer+Q(1,10**9))):
        new(name, lnE=["-6","-6"], coefficients=[[str(value)]*2]+[["0","0"]]*3)
    return out
