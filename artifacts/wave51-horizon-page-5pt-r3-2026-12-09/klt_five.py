"""Massless five-point type-II KLT components on a 4D split-signature slice.

amplitude(sector, (angle_spinors, square_spinors), form, *, basis, tension,
          nodes, terms, states, rim)
returns a high-precision, coupling-stripped all-outgoing component. The
spinor phases define the wavefunctions. The argument can instead contain
five row-major bispinors, factored with the first nonzero square coordinate
equal to one. Momenta are p=angle outer square, s_ij=det(p_i+p_j). The default components are listed in SECTORS. The optional
states tuple selects the external component/order within the named sector.
Both MHV and parity-conjugate sectors are supported; the fermion convention
is external-leg Grassmann order. Form is 'fixed' (default tension 1) or
'smeared' (one shared tension per product, averaged over the normalized
Friedrichs bump). For real invariants on a cut, rim selects the boundary
value under common continuation of s/T ('upper' or 'lower'). The regulator
checks cover generic subthreshold points.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

from klt5_disk import IDENTITY, MP, contract, four_dressing, kernel, numeric
from klt5_kin import (collinear_point, from_momenta, invariants, points,
                      rational_spinors, soft_point, solve)
from klt5_sym import (EMPTY, FLAVORS, add, bracket, current_amplitudes, outer,
                      parketaylor, scale, sign)

H_MINUS, H_PLUS = "h-", "h+"
G_MINUS, G_PLUS = "gamma-", "gamma+"
A_MINUS, A_PLUS, B_PLUS = "psi_A-", "psi_A+", "psi_B+"
COMPONENTS = {
    H_MINUS: (FLAVORS, FLAVORS),
    H_PLUS: (EMPTY, EMPTY),
    G_MINUS: (FLAVORS, (0, 1)),
    G_PLUS: (EMPTY, (2, 3)),
    A_MINUS: ((1, 2, 3), (2, 3)),
    A_PLUS: ((0,), (0, 1)),
    B_PLUS: ((1, 2, 3), EMPTY),
    "psi_B-": ((0,), FLAVORS),
}
SECTORS = {
    "hhhhh": (H_MINUS, H_MINUS, H_PLUS, H_PLUS, H_PLUS),
    "hhh_gg": (H_MINUS, G_MINUS, G_PLUS, H_PLUS, H_PLUS),
    "hhh_psipsi": (H_MINUS, A_MINUS, A_PLUS, H_PLUS, H_PLUS),
    "hh_g_psipsi": (H_MINUS, G_PLUS, A_PLUS, B_PLUS, H_PLUS),
}
FORMS = ("fixed", "smeared")
SEED = 510309
SIZE = 32
TERMS = 156


def superstates(states, parity=False):
    sides = tuple(zip(*(COMPONENTS[state] for state in states)))
    if parity:
        return tuple(tuple(tuple(f for f in FLAVORS if f not in st) for st in side)
                     for side in sides)
    return sides


def parities(states):
    return tuple(sum(map(len, st)) % 2 for st in map(COMPONENTS.__getitem__, states))


def components(l, t, states):
    sides = superstates(states)
    complements = superstates(states,parity=True)
    # Use parity-related external phases for each conjugate SYM component.
    return tuple(parketaylor(t,dual) if sum(map(len,side)) == 12 else parketaylor(l,side)
                 for side,dual in zip(sides,complements))


def open_values(rows, builders):
    return tuple({r[i]: builder(r[i]) for r in rows}
                 for i, builder in enumerate(builders,1))


def evaluate(rows, l, t, states):
    return contract(rows, *open_values(rows, components(l,t,states)))


def species(states):
    return sorted(state.split("_")[0].rstrip("+-") for state in states)


def amplitude(sector, momenta_or_spinors, form="fixed", *, basis=IDENTITY,
              tension=1, nodes=32, terms=128, states=None, rim="upper"):
    data = tuple(momenta_or_spinors)
    l,t = from_momenta(data) if len(data) == 5 else rational_spinors(data)
    states = SECTORS[sector] if states is None else tuple(states)
    if len(l) != 5 or tuple(sorted(basis)) != IDENTITY:
        raise ValueError("expected five spinor pairs and a permutation of the five labels")
    if species(states) != species(SECTORS[sector]):
        raise ValueError("external states must match the sector particle content")
    rows = kernel(invariants(l,t), form, basis=tuple(basis), tension=tension,
                  nodes=nodes, terms=terms, rim=rim)
    return evaluate(rows, l,t,states)


def four(l, t, states, form, nodes):
    s = invariants(l,t)
    left,right = components(l,t,states)
    tree = s[0][1] * left((0,1,2,3)) * right((0,1,3,2))
    return numeric(tree) * four_dressing((s[0][1],s[0][2],s[0][3]), form, 1, nodes)


def relative(actual, expected, scale_value=None):
    denominator = abs(expected) if scale_value is None else abs(scale_value)
    if not denominator:
        raise ArithmeticError("relative test has no nonzero normalization")
    return float(abs(actual-expected)/denominator)


def datasets(l, t, nodes, terms, basis=IDENTITY):
    l,t = rational_spinors((l,t))
    s = invariants(l,t)
    return {form: kernel(s, form, basis=basis, nodes=nodes, terms=terms) for form in FORMS}


def ward_values(l, t, states, rows):
    """Explicit p insertions into the color-ordered diagrams before disk/KLT."""
    sides = superstates(states)
    baseline = open_values(rows["fixed"], components(l,t,states))
    intact = tuple(current_amplitudes(l,t,side) for side in sides)
    d = {"ward_diffeo": [], "ward_u1": []}
    for slot, (side, reference, raw) in enumerate(zip(sides,baseline,intact)):
        norms = {raw(order)/expected for order,expected in reference.items()}
        if len(norms) != 1 or not next(iter(norms)):
            raise ArithmeticError("explicit SYM currents disagree with component amplitudes")
        norm, = norms
        for leg,state in enumerate(states):
            if state.startswith("h"):
                check = "ward_diffeo"
            elif state.startswith("gamma") and slot == 0:
                check = "ward_u1"
            else:
                continue
            insertion = current_amplitudes(l,t,side,(leg,outer(l[leg],t[leg])))
            deformed = list(baseline)
            deformed[slot] = {order: insertion(order)/norm for order in reference}
            d[check].append(tuple(relative(contract(rows[form], *deformed), MP.zero,
                                           contract(rows[form], *baseline)) for form in FORMS))
    return {check: dict(zip(FORMS,map(max,zip(*values)))) for check,values in d.items() if values}


def relabel(block, permutation):
    return tuple(block[i] for i in permutation)


def parity_sign(states, permutation):
    parity = parities(states)
    return sign([i for i in permutation if parity[i]])


def grav_factors(l,t,q,r):
    """Weinberg and CS operators in the chart with hard legs 0 and 1 solved."""
    lead, derivatives = 0, []
    for k in (2,3):
        a,b = (bracket(l[j],l[k])/bracket(l[j],q) for j in (0,1))
        pole = -bracket(r,t[k])/bracket(q,l[k])
        lead += pole*a*b
        derivatives.append(pole*(a+b)/2)
    return lead, derivatives


def estimate(samples, h):
    """Intercept and slope from a quadratic through h, 2h, 3h."""
    a,b,c = samples
    return 3*a-3*b+c, (-5*a+8*b-3*c)/(2*h)


def derivative(l,t,r,k,states,form,nodes):
    eps = Q(1,10**12)
    values = []
    for sign_value in (1,-1):
        shifted = list(t)
        shifted[k] = add(shifted[k],scale(sign_value*eps,r))
        values.append(four(l,solve(l,shifted),states,form,nodes))
    return (values[0]-values[1]) / (2*numeric(eps))


def save_point(l,t):
    return [[[str(x) for x in spinor] for spinor in side] for side in (l,t)]


def store_check(checks, name, sector, values):
    for form,value in values.items():
        checks[name][sector][form].append(value)


def hard_checks(checks, l,t, nodes,terms):
    base = datasets(l,t,nodes,terms)
    alternate = datasets(l,t,nodes,terms,(4,1,0,2,3))
    # Exchange the two identical positive gravitons where available. In the
    # mixed sector explicitly exchange the ordered fermionic wavefunctions.
    for sector,states in SECTORS.items():
        for name, values in ward_values(l,t,states,base).items():
            store_check(checks,name,sector,values)
        identical = next(((i,j) for i in range(5) for j in range(i+1,5)
                          if states[i] == states[j]), None)
        if identical is None:
            p = (0,1,3,2,4)
            exchange_states = relabel(states,p)
        else:
            i,j = identical
            p_list = list(IDENTITY)
            p_list[i],p_list[j] = j,i
            p = tuple(p_list)
            exchange_states = states
        # Recompute in a KLT ordering that differs from the original, even
        # after pulling back the relabeling. Independent from the same-basis
        # numerator check below.
        for form in FORMS:
            reference = evaluate(base[form],l,t,states)
            basis_defect = relative(evaluate(alternate[form],l,t,states),reference)
            inverse = tuple(p.index(i) for i in IDENTITY)
            pulled = tuple((c,tuple(inverse[i] for i in a),tuple(inverse[i] for i in b)) for c,a,b in alternate[form])
            exchanged = evaluate(pulled,relabel(l,p),relabel(t,p),exchange_states)
            exchange_defect = relative(exchanged,parity_sign(states,p)*reference)
            checks["permutation"][sector][form].append(max(basis_defect,exchange_defect))
        # Also check the graded exchange in the conjugate-fermion sector.
        if sector == "hhh_psipsi":
            p = (0,2,1,3,4)
            for form in FORMS:
                pulled = tuple((c,tuple(p[i] for i in a),tuple(p[i] for i in b)) for c,a,b in alternate[form])
                reference = evaluate(base[form],l,t,states)
                exchanged = evaluate(pulled,relabel(l,p),relabel(t,p),relabel(states,p))
                current = checks["permutation"][sector][form]
                current[-1] = max(current[-1],relative(exchanged,-reference))


def single_soft_checks(checks, l,t,q,r, nodes,terms):
    h = Q(1,10**13)
    leading, derivatives = grav_factors(l,t,q,r)
    samples = []
    for k in (1,2,3):
        ll,tt = soft_point(l,t,q,r,k*h)
        samples.append((ll,tt,datasets(ll,tt,nodes,terms)))
    ll,tt = soft_point(l,t,q,r,Q(1,100))
    photon_reference = ll,tt,datasets(ll,tt,nodes,terms)
    for sector,states in SECTORS.items():
        photon = sector in checks["soft_low"]
        if photon:
            # Move the plus graviphoton to the soft leg, leaving hard order.
            i = states.index(G_PLUS)
            photon_states = states[:i] + states[i+1:] + (G_PLUS,)
        for form in FORMS:
            m4 = four(l,t,states[:-1],form,nodes)
            values = [numeric((k*h)**3)*evaluate(data[form],ll,tt,states)
                      for k,(ll,tt,data) in enumerate(samples,1)]
            found0,found1 = estimate(values,numeric(h))
            target1 = sum(numeric(w)*derivative(l,t,r,k,states[:-1],form,nodes)
                          for k,w in zip((2,3),derivatives))
            checks["soft_weinberg"][sector][form].append(relative(found0,numeric(leading)*m4))
            checks["soft_cachazo_strominger"][sector][form].append(relative(found1,target1))
            if photon:
                photon_values = [numeric((k*h)**2)*evaluate(data[form],ll,tt,photon_states)
                                 for k,(ll,tt,data) in enumerate(samples,1)]
                intercept,_ = estimate(photon_values,numeric(h))
                # Normalize the zero coefficient to a nonzero finite hard
                # photon reference, with the same wavefunctions and form.
                ll,tt,ref = photon_reference
                reference = evaluate(ref[form],ll,tt,photon_states)
                checks["soft_low"][sector][form].append(relative(intercept,MP.zero,reference))


def collinear_checks(checks, l,t,q,r, nodes,terms):
    a,b = Q(3,5),Q(4,5)
    ll,tt = collinear_point(l,t,q,r,Q(1,10**14),a,b)
    data = datasets(ll,tt,nodes,terms)
    split = -bracket(tt[0],tt[1])/bracket(ll[0],ll[1])*a**6/b**2
    for sector, states in SECTORS.items():
        moved = (states[0], states[-1]) + states[1:-1]
        for form in FORMS:
            m5 = evaluate(data[form],ll,tt,moved)
            m4 = four(l,t,states[:-1],form,nodes)
            checks["collinear"][sector][form].append(relative(m5,numeric(split)*m4))


def double_charts(seed, draws):
    import random

    from klt5_kin import sample_spinor

    rng = random.Random(seed)
    for index in range(draws):
        opposite = index % 2 == 1
        while True:
            e,f,eta,qm,rm,qp,rp = (sample_spinor(rng) for _ in range(7))
            hard = (e,f,scale(-1,add(e,f)))
            if not bracket(e,f)*bracket(qm,qp)*bracket(rm,rp):
                continue
            relevant = ((qm,qp), (rm,rp))
            if opposite:
                l,t = (eta,eta,eta),hard
            else:
                l,t = hard,(eta,eta,eta)
            if all(bracket(q,x) for q in relevant[0] for x in l) and all(
                    bracket(r,y) for r in relevant[1] for y in t):
                break
        yield opposite,l,t,qm,rm,qp,rp


BMS_HARD_STATES = {
    "hhhhh": ((H_MINUS,H_MINUS,H_PLUS), (H_MINUS,H_PLUS,H_PLUS)),
    "hhh_gg": ((H_MINUS,G_MINUS,G_PLUS), (H_PLUS,G_MINUS,G_PLUS)),
    "hhh_psipsi": ((H_MINUS,A_MINUS,A_PLUS), (H_PLUS,A_MINUS,A_PLUS)),
}


def double_point(opposite,l,t,qm,rm,qp,rp,x,y):
    """The soft momenta are x² q_minus and y² q_plus."""
    ll = l + (scale(x,qm), scale(y,qp))
    tt = t + (scale(x,rm), scale(y,rp))
    if opposite:
        return solve(tt,ll), tt
    return ll, solve(ll,tt)


def three(l,t,states,opposite):
    sides = superstates(states,parity=opposite)
    spinors = t if opposite else l
    left,right = (parketaylor(spinors,side) for side in sides)
    return left((0,1,2))*right((0,1,2))


def bms_commutator(opposite,l,t,qm,rm,qp,rp):
    """Ordered subleading antisymmetrization of arXiv:1504.05558 (30), (36).

    This is the difference of the two orderings, with x sent soft first in
    the first term. Use s_ij = <ij>[ij] in the mixed-helicity contact term.
    For equal helicities the two orderings agree at this order.
    """
    if not opposite:
        return Q(0)
    total = 0
    for a,b in zip(l,t):
        plus_angle, plus_square = bracket(qp,a),bracket(rp,b)
        minus_angle, minus_square = bracket(qm,a),bracket(rm,b)
        sandwich = plus_angle*plus_square - minus_angle*minus_square
        total += (plus_square*minus_angle/(plus_angle*minus_square))**2 * sandwich
    return total/(bracket(qp,qm)*bracket(rp,rm))


def linear_coefficients(a,b,delta):
    """Intercept and slope at delta and 4 delta."""
    return (4*a-b)/3, (b-a)/(3*delta)


def double_soft_checks(checks, chart, nodes, terms):
    opposite,l,t,qm,rm,qp,rp = chart
    h, k = Q(1,10**6), Q(1,10**12)
    data = {}
    for positive_first in (False,True):
        for outer_step in (1,2):
            for inner_step in (1,2):
                x,y = outer_step*h, inner_step*k
                if not positive_first:
                    x,y = y,x
                ll,tt = double_point(*chart,x,y)
                data[positive_first,outer_step,inner_step] = (
                    numeric((x*y)**2),ll,tt,datasets(ll,tt,nodes,terms))
    soft_states = (H_MINUS,H_PLUS) if opposite else (H_PLUS,H_PLUS)
    details = {}
    commutator = bms_commutator(*chart)
    for sector,(same,opp) in BMS_HARD_STATES.items():
        hard = opp if opposite else same
        states = hard + soft_states
        m3 = three(l,t,hard,opposite)
        target = numeric(m3*commutator)
        details[sector] = {}
        for form in FORMS:
            leading, subleading, coefficients = [], [], []
            for positive_first in (False,True):
                outer = []
                for outer_step in (1,2):
                    inner = []
                    for inner_step in (1,2):
                        prefactor,ll,tt,rows = data[positive_first,outer_step,inner_step]
                        inner.append(prefactor*evaluate(rows[form],ll,tt,states))
                    outer.append(linear_coefficients(*inner,numeric(k*k)))
                inner_constants, inner_linear = zip(*outer)
                constant, outer_linear = linear_coefficients(*inner_constants,numeric(h*h))
                inner_at_zero, _ = linear_coefficients(*inner_linear,numeric(h*h))
                leading.append(constant)
                subleading.append(outer_linear+inner_at_zero)
                coefficients.append([MP.nstr(x,24) for x in (outer_linear,inner_at_zero)])
            leading_defect = relative(leading[0]-leading[1], MP.zero, numeric(m3))
            difference = subleading[0]-subleading[1]
            subleading_defect = relative(difference,target, None if opposite else numeric(m3))
            details[sector][form] = {
                "leading_commutator_relative": leading_defect,
                "subleading_commutator_relative": subleading_defect,
                "ordered_subleading": [MP.nstr(x,24) for x in subleading],
                "outer_and_inner_linear_coefficients": coefficients,
                "predicted_difference": MP.nstr(target,24),
            }
            checks["bms_double_soft"][sector][form].append(max(leading_defect,subleading_defect))
    return details


def run(points_count=8, *, nodes=SIZE, terms=TERMS):
    """Return the frozen five-point reducer payload and reproducibility details."""
    if points_count < 8:
        raise ValueError("the five-point gate requires at least eight points")
    design_path = Path(__file__).with_name("design_gate.json")
    five = json.loads(design_path.read_text())["h2"]["five"]
    checks = {name: {sector: {form: [] for form in FORMS} for sector in sectors}
              for name,sectors in five["coverage"].items()}
    hard_points = points(SEED,5,points_count)
    soft_points = points(SEED+1,4,points_count)
    collinear_points = points(SEED+2,4,points_count)
    double_points = list(double_charts(SEED+7,points_count))
    for l,t,_,_ in hard_points:
        hard_checks(checks,l,t,nodes,terms)
    for sample in soft_points:
        single_soft_checks(checks,*sample,nodes,terms)
    for sample in collinear_points:
        collinear_checks(checks,*sample,nodes,terms)
    double_details = [double_soft_checks(checks,sample,nodes,terms)
                      for sample in double_points]

    maxima = {name: {sector: {form: max(residuals) for form,residuals in forms.items()}
                     for sector,forms in sectors.items()} for name,sectors in checks.items()}
    diagnostics = {
        "seed": SEED,
        "precision_digits": MP.dps,
        "quadrature_nodes": nodes,
        "endpoint_terms": terms,
        "fixed_tension": 1,
        "smearing_interval": [1,2.5],
        "conventions": {
            "amplitude": "all-outgoing split-signature coupling-stripped type-II massless KLT",
            "states": SECTORS,
            "open_flavor_indices": COMPONENTS,
            "gauge_charges": dict.fromkeys(COMPONENTS,0),
            "scope": "ungauged toroidal components, subthreshold real kinematics for the reported gate",
        },
        "methods": {
            "ward_diffeo": "maximum over all h legs and each copy with an exact component current polarization replaced by momentum, divided by physical amplitude",
            "ward_u1": "maximum over all graviphoton legs with the left-copy gluon polarization replaced by momentum, divided by physical amplitude",
            "permutation": "changed KLT fixed labels, identical-graviton Bose exchanges and ordered fermion exchanges with Grassmann sign",
            "soft_weinberg": "quadratic intercept of holomorphic delta cubed times M5 at steps (1,2,3)e-13, compared with S0 M4",
            "soft_cachazo_strominger": "quadratic slope at the same steps compared with the tangent S1 derivative of dressed M4",
            "soft_low": "quadratic intercept of holomorphic delta squared times M5, compared with zero, normalized to M5 at delta=1e-2 on the same photon chart",
            "collinear": "holomorphic h- and h+ split at step 1e-14, compared with the tree splitting times dressed M4",
            "bms_double_soft": "ordered bivariate expansion of delta_x delta_y M5 on (1,4)e-24 inner and (1,4)e-12 outer grids, adding both linear coefficients per ordering at subleading order; leading and equal-helicity subleading differences are zero in M3 units, opposite-helicity subleading difference uses the mixed-helicity contact term",
        },
        "double_soft_ordered_coefficients": double_details,
        "maxima_by_sector_form": maxima,
        "worst_by_check": {name: max(x for values in sectors.values() for x in values.values())
                           for name,sectors in maxima.items()},
        "points": {
            "ward_and_permutation": [save_point(l,t) for l,t,_,_ in hard_points],
            "single_soft": [save_point(l+(q,),t+(r,)) for l,t,q,r in soft_points],
            "collinear": [save_point(l+(q,),t+(r,)) for l,t,q,r in collinear_points],
            "double_soft": [{"opposite": opp, "spinors": save_point(l+(qm,qp),t+(rm,rp))}
                            for opp,l,t,qm,rm,qp,rp in double_points],
        },
    }
    return {"points": points_count,"checks": checks,"diagnostics": diagnostics}


if __name__ == "__main__":
    path = Path(__file__).resolve().parent / "results" / "dev" / "klt_five.json"
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n")
    print("Wrote results/dev/klt_five.json")
