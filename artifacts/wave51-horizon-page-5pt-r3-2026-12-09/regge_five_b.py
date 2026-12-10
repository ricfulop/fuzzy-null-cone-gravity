"""Double-Regge measurement from the daughter expansion of the KLT five-point amplitude."""
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from mpmath import mp

from klt5_disk import rule
from klt_five import components
from regge5_exact import STATES
from regge5_hp import amplitudes, invariants, spinors
from regge5b_disk import contract, kernel
from regge5b_reference import exact_contract, exact_kernel

SECTORS = tuple(STATES)
FORMS = ("fixed", "smeared")
TRANSFERS = ((-0.4, -0.3), (-0.1, -0.075), (-0.02, -0.015), (-0.002, -0.0015))
T_MAX = {"fixed": 1., "smeared": 2.5}
WIDTH = 2
DAUGHTERS = 6
VALIDATION_S = {"fixed": (100., 200., 400., 800., 1600., 3200.),
                "smeared": (100., 200., 400., 800.)}
REAL_VALIDATION_NODES = 16
PRODUCTION_NODES = (48, 64)
PRESCRIPTION_WIDTHS = (1, 2, 3)


def kappa(t1, t2):
    """Real limiting transverse mass with an angle of pi/3 between transfers."""
    return -t1 - t2 + math.sqrt(t1 * t2)


def kinematics(S, t1, t2, width=WIDTH):
    s_jet = math.sqrt(kappa(t1, t2)*S)
    return complex(S, 3*width), complex(s_jet, width), complex(s_jet, width)


def production_grid(t1, t2, form):
    # Fixed scale separation, independent of the measured exponents:
    # Re(s1)/Tmax starts at 1000 with four half-decade steps in S.
    start = (1000 * T_MAX[form])**2 / kappa(t1, t2)
    return [start * 10**(j/2) for j in range(5)]


def series(S, t1, t2, tensions, *, order=DAUGHTERS, precise=False, width=WIDTH):
    """Complex KLT amplitudes resolved in total daughter order."""
    ctx = mp.clone()
    ctx.dps = 50
    s, s1, s2, t1, t2 = map(ctx.mpmathify, (*kinematics(S, t1, t2, width), t1, t2))
    inv = invariants(ctx, s, s1, s2, t1, t2)
    lam, til = spinors(ctx, s, s1, s2, t1, t2)
    states = {sector: components(lam, til, STATES[sector]) for sector in SECTORS}
    out = {sector: [ctx.mpc(0)]*(order+1) for sector in SECTORS}
    for tension, weight in tensions:
        prepared = kernel(ctx, inv, ctx.mpmathify(tension), order, precise)
        for sector, (left, right) in states.items():
            values = contract(prepared, left, right)
            out[sector] = [a + weight*b for a, b in zip(out[sector], values)]
    return out


def validation_point(S, t1, t2, tensions, *, kind="central", extra_digits=0):
    kin = kinematics(S, t1, t2)
    if kind == "central":
        dps = 30 + math.ceil(3*kin[1].real)
    else:
        dps = 40 + math.ceil(0.55*S*max(float(abs(1/T)) for T, _ in tensions))
    dps += extra_digits
    exact, terms = amplitudes(SECTORS, *kin, t1, t2, dps=dps, tensions=tensions, kind=kind)
    expanded = series(S, t1, t2, tensions, order=DAUGHTERS+1)
    by_sector = {}
    for sector in SECTORS:
        v = exact[sector]
        cumulative = [sum(expanded[sector][:i+1]) for i in range(DAUGHTERS+2)]
        by_sector[sector] = {
            "s": S,
            "rel_dev": float(abs(cumulative[DAUGHTERS]-v) / abs(v)),
            "rel_dev_by_order": [float(abs(x-v)/abs(v)) for x in cumulative],
            "next_daughter_relative": float(abs(expanded[sector][-1])/abs(cumulative[DAUGHTERS])),
        }
    return by_sector, {"s": S, "gauge": kind, "precision_digits": dps, "exact_terms": terms}


def reference_point(S, t1, t2, tensions, width=WIDTH):
    """Independent check using exact convergent connection and monodromy."""
    ctx = mp.clone()
    ctx.dps = 96
    s, s1, s2, t1, t2 = map(ctx.mpmathify, (*kinematics(S, t1, t2, width), t1, t2))
    inv = invariants(ctx, s, s1, s2, t1, t2)
    lam, til = spinors(ctx, s, s1, s2, t1, t2)
    states = {sector: components(lam, til, STATES[sector]) for sector in SECTORS}
    out = dict.fromkeys(SECTORS, ctx.zero)
    for tension, weight in tensions:
        prepared = exact_kernel(ctx, inv, ctx.mpmathify(tension))
        for sector, (left, right) in states.items():
            out[sector] += weight*exact_contract(prepared, left, right)
    return out


def connection_checks():
    checks = []
    for t1, t2 in TRANSFERS:
        for S in production_grid(t1, t2, "fixed")[-2:]:
            width = 0.25/kinematics(S, t1, t2)[1].real
            for tension in (1, 2, complex(2, -width)):
                tensions = ((tension, 1),)
                exact = reference_point(S, t1, t2, tensions)
                expanded = series(S, t1, t2, tensions)
                checks.append({
                    "t": [t1, t2], "s": S, "tension": [tension.real, tension.imag],
                    "rel_dev": {k: float(abs(sum(expanded[k])/exact[k] - 1)) for k in SECTORS},
                })

    t1, t2 = TRANSFERS[0]
    S = VALIDATION_S["smeared"][-1]
    deformed = rule(PRODUCTION_NODES[-1], "upper")
    real = rule(REAL_VALIDATION_NODES)
    exact = reference_point(S, t1, t2, deformed)
    real_exact = reference_point(S, t1, t2, real)
    expanded = series(S, t1, t2, deformed)
    contour = {
        "s": S, "t": [t1, t2],
        "expansion_relative": {k: float(abs(sum(expanded[k])/exact[k] - 1)) for k in SECTORS},
        "real_quadrature_relative": {k: float(abs(real_exact[k]/exact[k] - 1)) for k in SECTORS},
    }
    real_refinement = []
    for number in (32, 64, 128):
        tensions = rule(number)
        fine = reference_point(S, t1, t2, tensions)
        direct = series(S, t1, t2, tensions)
        real_refinement.append({
            "nodes": number,
            "exact_vs_contour": {k: float(abs(fine[k]/exact[k] - 1)) for k in SECTORS},
            "direct_vs_exact": {k: float(abs(sum(direct[k])/fine[k] - 1)) for k in SECTORS},
        })
    contour["real_gauss_refinement"] = real_refinement
    return {"point_checks": checks, "moderate_smeared_contour": contour}


def production_point(S, t1, t2, form, width=WIDTH):
    if form == "fixed":
        primary = series(S, t1, t2, ((1, 1),), order=DAUGHTERS+1, width=width)
        cross = None
    else:
        coarse, fine = PRODUCTION_NODES
        cross = series(S, t1, t2, rule(coarse, "upper"), width=width)
        primary = series(S, t1, t2, rule(fine, "upper"), order=DAUGHTERS+1, width=width)
    out = {}
    for sector, orders in primary.items():
        value = sum(orders[:-1])
        out[sector] = {
            "log_abs": float(mp.log(abs(value))),
            "next_daughter_relative": float(abs(orders[-1] / value)),
            "quadrature_relative": None if cross is None else
            float(abs((sum(cross[sector]) - value) / value)),
        }
    return out


def slopes(grid, logs):
    return [(b-a)/math.log(y/x) for x, y, a, b in zip(grid, grid[1:], logs, logs[1:])]


def prescription_checks():
    """Final local slopes when the imaginary offsets change: s=S+3iw, s1=s2=sqrt(kappa*S)+iw.

    Production uses w=WIDTH. Rows at the widest and the most forward transfers are repeated for every w in
    PRESCRIPTION_WIDTHS on the last production interval. The widest fixed-tension row is also followed over
    seven decades at w=1 and w=WIDTH, with the expansion compared with the convergent connection reference.
    """
    finals = []
    for form in FORMS:
        for t1, t2 in (TRANSFERS[0], TRANSFERS[-1]):
            grid = production_grid(t1, t2, form)[-2:]
            for width in PRESCRIPTION_WIDTHS:
                points = [production_point(S, t1, t2, form, width) for S in grid]
                finals.append({"form": form, "t": [t1, t2], "width": width, "s_grid": grid,
                               "alpha": {k: slopes(grid, [p[k]["log_abs"] for p in points])[0] for k in SECTORS}})
    t1, t2 = TRANSFERS[0]
    start = production_grid(t1, t2, "fixed")[0]
    grid = [start * 10**(j/2) for j in range(-4, 11)]
    extended = []
    for width in (PRESCRIPTION_WIDTHS[0], WIDTH):
        logs = [production_point(S, t1, t2, "fixed", width)["hhhhh"]["log_abs"] for S in grid]
        residual = [{"s": S, "rel_dev": float(abs(sum(series(S, t1, t2, ((1, 1),), width=width)["hhhhh"])
                                                   / reference_point(S, t1, t2, ((1, 1),), width)["hhhhh"] - 1))}
                    for S in grid[4::4]]
        extended.append({"width": width, "sector": "hhhhh", "t": [t1, t2], "s_grid": grid,
                         "local_slopes": slopes(grid, logs), "connection_reference": residual})
    return {"widths": list(PRESCRIPTION_WIDTHS), "production_width": WIDTH, "final_slopes": finals,
            "extended_fixed": extended}


def run():
    validation = {sector: {form: [] for form in FORMS} for sector in SECTORS}
    validation_details = {form: [] for form in FORMS}
    orders = {sector: {form: [] for form in FORMS} for sector in SECTORS}
    t1, t2 = TRANSFERS[0]
    for form in FORMS:
        tensions = ((1, 1),) if form == "fixed" else rule(PRODUCTION_NODES[-1], "upper")
        kind = "central" if form == "fixed" else "beam"
        for S in VALIDATION_S[form]:
            checks, cost = validation_point(S, t1, t2, tensions, kind=kind)
            validation_details[form].append(cost)
            for sector in SECTORS:
                point = checks[sector]
                validation[sector][form].append({"s": point["s"], "rel_dev": point["rel_dev"]})
                orders[sector][form].append(point)

    # Preserve the original coarse real-axis comparison. The two integrals
    # target the same bump; insufficient real-axis quadrature aliases the
    # rapidly varying signature factors at the upper validation energies.
    real_axis_checks = {sector: [] for sector in SECTORS}
    real_axis_details = []
    for S in VALIDATION_S["smeared"]:
        checks, cost = validation_point(S, t1, t2, rule(REAL_VALIDATION_NODES), kind="beam")
        real_axis_details.append(cost)
        for sector in SECTORS:
            real_axis_checks[sector].append(checks[sector])

    rows, production_details = [], []
    for form in FORMS:
        for t1, t2 in TRANSFERS:
            grid = production_grid(t1, t2, form)
            points = [production_point(S, t1, t2, form) for S in grid]
            for sector in SECTORS:
                measurements = [point[sector] for point in points]
                local = slopes(grid, [x["log_abs"] for x in measurements])
                rows.append({
                    "sector": sector, "form": form, "T_max": T_MAX[form],
                    "t": [t1, t2], "kappa": kappa(t1, t2), "s_grid": grid,
                    "local_slopes": local, "alpha": local[-1],
                    "predicted": 2 + (t1+t2)/T_MAX[form], "graviton_exchange": True,
                })
                production_details.append({"sector": sector, "form": form, "t": [t1, t2],
                                           "points": measurements})

    # Check mixed precision where transfer-difference poles in individual
    # Gamma prefactors are closest to coalescing.
    precision = {}
    t1, t2 = TRANSFERS[-1]
    for form in FORMS:
        grid = production_grid(t1, t2, form)
        tensions = ((1, 1),) if form == "fixed" else rule(8, "upper")
        standard = series(grid[-1], t1, t2, tensions)
        high = series(grid[-1], t1, t2, tensions, precise=True)
        precision[form] = {k: float(abs(sum(standard[k])/sum(high[k]) - 1)) for k in SECTORS}

    diagnostics = {
        "method": "MSS Euler connection formula, equivalent to two Barnes pole families, with finite-parameter daughters",
        "derivation": [
            "In each of U=A(01234), V=A(10324), let (a,b,c,d,e) be the cyclic invariants divided by T. Set i=d-a-b, j=e-b-c, h=a-c. For MSS column k=0,1, the original hypergeometric parameters after permutation are (A,B,C;D,E)=(-a+k,1-d,j+k;1-c-d+k,1-a-b+k).",
            "Apply the Gauss connection at x=1-y to 2F1(A,B;D;y), resolving the analytic branch and the branch x^h. Integrate both branches against the remaining Euler beta weight, then Euler-transform the analytic branch. The two 3F2(1) tuples are (1-d,e,1+c-k;1-h,1+c+j) and (1+h-d,1-e,-c+k;1+h,1-b-c+k).",
            "With G=Gamma, the first prefactor is G(-a+k)G(1-b)G(1-d)G(h)G(c+j+d)/[G(1+h-d)G(1+c+j)G(i+k)]. The second is G(1-b)G(-c+k)G(-h)G(1-e)/[G(1-h-e)G(1-b-c+k)]. The MSS column multipliers are a*c and i*j.",
            "For crossed A(02134), A(20314), permute to (A,B,C;D,E)=(j+k,1-d,-a+k;1-a-b+k,1-c-d+k), set h=i-j and q=1+a-c-d. The same connection and Euler step give (1-d,1-h-q,1-i-k;1-h,1-a-i) and (1-a-b-j,q+h,i+k;1+h,1-c-d+k+h).",
            "The crossed prefactors are pi/sin(pi*b) times G(-a+k)G(1-d)G(h)/[G(1-a-b-j)G(i+k)G(1-a-i)] and G(-a+k)G(1-b)G(-c+k)G(-h)G(q+h)/[G(j+k)G(q)G(1-c-d+k+h)].",
            "Each 3F2 tuple has two parameters p,q of order sqrt(S), one large denominator L of order S and fixed remaining parameters f,g. Its leading series is 1F1(f;g;p*q/L). Daughters follow by multiplying each term n by the Taylor coefficients of exp(sum_m (-1)^(m+1) sum_{j=0}^{n-1} j^m (p^(-m)+q^(-m)-L^(-m)) z^m/m) at bookkeeping z=1.",
            "Keep Gamma prefactors unexpanded, and retain total daughter order zero through six in the two-copy product. The exact SYM amplitudes and sine kernel are evaluated at each finite energy. Gamma ratios and exact KLT sines carry the phases of the retained families.",
        ],
        "daughter_order": DAUGHTERS,
        "grid_rule": "Five equally log-spaced S points over two decades, starting at Re(s1)/T_max=1000 for both forms. The scale separation is specified independently of the slopes.",
        "prescription": {
            "legs": ["a", "p1", "b", "p2", "c"], "s": "S+6i",
            "s1_and_s2": "sqrt(kappa*S)+2i", "fixed_transfer_channels": ["s01", "s23"],
            "family": "s=S+3iw, s1=s2=sqrt(kappa*S)+iw with production w=2; w=1 and w=3 are diagnostics",
            "kappa": "-t1-t2+sqrt(t1*t2), the real limiting value",
            "slope_variable": "log(S)",
        },
        "smearing": {
            "validation": "Expansion and original 3F2 integrated on identical deformed Gauss nodes for the normalized Friedrichs bump. This is the production contour, used also at moderate S to control quadrature of rapid signature phases.",
            "validation_nodes": PRODUCTION_NODES[-1],
            "real_axis_control_nodes": REAL_VALIDATION_NODES,
            "production": "Upper amplitude boundary value, use the corresponding downward tension contour of the same normalized bump. Positive-channel poles in T lie above the real interval for this prescription.",
            "production_nodes": PRODUCTION_NODES,
        },
        "validation_transfer": list(TRANSFERS[0]),
        "validation_details": validation_details,
        "validation_by_order": orders,
        "real_axis_validation": real_axis_checks,
        "real_axis_validation_details": real_axis_details,
        "mixed_precision_check": precision,
        "connection_reference": connection_checks(),
        "prescription_checks": prescription_checks(),
        "limitations": [
            "For crossed orderings the transformed 3F2 denominators have large negative real parts. The locally expanded confluent pole families do not bound the entire continued 3F2(1) remainder. The next daughter estimates only the algebraic truncation. The finite-width residual is measured independently against the exact amplitudes at moderate energy and by exact convergent connection at representative large-energy points.",
            "Production uses a deformed tension contour to integrate the smooth bump without resolving increasingly rapid individual pole phases on the real interval. Quadrature convergence compares the full complex amplitude at both node counts.",
            "The effective smeared slope at finite energy need not equal the endpoint exponent. Both are reported.",
            "Local slopes carry oscillating corrections from the pole series nearest the complex ray, of relative size of order exp(-2*pi*Im(s1)/T). They are visible at w=1 for the widest fixed-tension transfer and suppressed at the production w=2; prescription_checks records both.",
        ],
        "production_checks": production_details,
        "scope": "Tree-level regulated amplitudes in the specified sectors and complex kinematics.",
    }
    return {"method": "klt_five_point", "rows": rows, "validation": validation,
            "diagnostics": diagnostics}


if __name__ == "__main__":
    result = run()
    output = HERE / "results" / "dev" / "regge_five_b.json"
    output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print("Wrote results/dev/regge_five_b.json")
