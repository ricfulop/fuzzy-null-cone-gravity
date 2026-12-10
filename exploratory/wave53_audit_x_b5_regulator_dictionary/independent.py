"""Independent rational spherical projections, Stieltjes quadrature and scale audit."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, sqrt
from pathlib import Path
import json
import subprocess

import mpmath as mp
import numpy as np
from scipy.special import roots_jacobi
from sympy import Matrix, Poly, QQ, eye, legendre, symbols, zeros

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
UPSTREAM = REPO / "exploratory/wave53_b5_regulator_dictionary"
LS = [2, 3, 4, 6, 8, 12, 16]
ORDERS = {2: "quartic", 3: "sextic", 4: "octic"}
x = symbols("x")
ONE = Poly(1, x, domain=QQ)
WEIGHT = Poly(1 - x*x, x, domain=QQ)


@cache
def mode(l, s=0):
    return WEIGHT**(s//2) * Poly(legendre(l, x), x, domain=QQ).diff((x, s))


def average(p):
    return sum((Q(c) / (j + 1) for (j,), c in p.terms() if j % 2 == 0), Q(0))


@cache
def norm(j, s):
    n = average(mode(j, s)**2)
    assert n == Q(factorial(j+s), (2*j+1)*factorial(j-s))
    return n


def coefficients(p, L, s):
    return [(j, average(p * mode(j, s)) / norm(j, s))
            for j in range(s, min(L, p.degree()) + 1)] if not p.is_zero else []


def project(p, L):
    return sum((c * mode(j) for j, c in coefficients(p, L, 0)), ONE * 0)


def residual(p, L, s=0, factor=Q(1)):
    full = factor * average(p*p)
    projected = factor * sum(c*c*norm(j, s) for j, c in coefficients(p, L, s))
    missing = full - projected
    rel = missing / full
    return dict(full=str(full), projected=str(projected), missing=str(missing),
                relative_missing_sq=str(rel), relative_missing_norm=sqrt(rel))


@cache
def cubic(i, j, k):
    return average(mode(i)*mode(j)*mode(k))


def wigner_squared(i, j, k):
    if (i+j+k) % 2 or k < j-i or k > i+j:
        return Q(0)
    h = (i+j+k)//2
    return (Q(factorial(h), factorial(h-i)*factorial(h-j)*factorial(h-k))**2
            * Q(factorial(2*(h-i))*factorial(2*(h-j))*factorial(2*(h-k)), factorial(2*h+1)))


def scalar_row(l, L):
    u = mode(l)
    row = dict(L=L, N=L+1, mode_degree=l)
    iterated = u
    for m, key in ORDERS.items():
        iterated = project(iterated*u, L)
        r = residual(u**m, L)
        v = average(iterated**2)
        f = Q(r["full"])
        row[key] = r | dict(iterated_binary_r2=str(v), iterated_binary_missing=str(f-v),
                            iterated_binary_rel_sq=str((f-v)/f))
    return row


def spin_row(l, L):
    h = mode(l, 2)
    row = dict(L=L, N=L+1, mode_degree=l)
    for m, spins in [(2, (0,4)), (3, (2,)), (4, (0,4,8))]:
        for s in spins:
            row[f"{ORDERS[m]}_s{s}_channel"] = residual(h**m, L, s, norm(l, 2)**-m)
    row["quartic_crossing_asymmetry_s4_minus_s0"] = str(
        Q(row["quartic_s4_channel"]["relative_missing_sq"])
        - Q(row["quartic_s0_channel"]["relative_missing_sq"]))
    return row


def angular_spectrum():
    windows = []
    for L in LS:
        cubic_count = 0
        for i, j in combinations_with_replacement(range(L+1), 2):
            retained = dict(coefficients(mode(i)*mode(j), L, 0))
            for k in range(L+1):
                actual = cubic(*sorted((i,j,k)))
                assert actual == wigner_squared(i,j,k) == retained.get(k, 0)*norm(k,0)
                cubic_count += 1
        row = dict(L=L, N=L+1, cubic_all_exact=True, cubic_pairs_checked=cubic_count,
                   cubic_mismatches=0)
        for m, key in ORDERS.items():
            d = L//m
            count = 0
            for degrees in combinations_with_replacement(range(d+1), m):
                assert sum(degrees) <= L
                count += 1
            witness = residual(mode(d+1)**m, L)
            assert Q(witness["missing"]) > 0 and m*(d+1) > L
            row[key] = dict(max_exact_degree=d, half_order=m, basis_monomials_verified=count,
                            window_exact_all=True, sharpness_first_failing_degree=d+1,
                            sharpness_missing_sq=witness["missing"],
                            sharpness_relative_missing_sq=witness["relative_missing_sq"])
        windows.append(row)
    canonical = {}
    for L, (m, order) in zip((2,4,6), ORDERS.items(), strict=True):
        u = mode(2)
        row = residual(u**m, L) | dict(L=L, mode="P_2")
        p = ONE
        for _ in range(2*m):
            p = project(p*u, L)
        assert average(p) == Q(row["projected"])
        if m > 2:
            row["iterated_binary_r2"] = str(average(p))
        for low in range(2,m):
            assert Q(residual(u**low, L)["missing"]) == 0
            row[f"{ORDERS[low]}_agrees"] = True
        canonical[f"L{L}_{order}_P2"] = row
    u, v = mode(2), mode(1)
    left = project(project(u*u, 2)*v, 2)
    right = project(u*project(u*v, 2), 2)
    spin = [spin_row(L,L) for L in LS]
    return dict(
        bandlimits=LS, bandlimit_window=windows, counterexamples=canonical,
        scalar_boundary_residuals=[scalar_row(L,L) for L in LS],
        scalar_fixed_P2_residuals=[scalar_row(2,L) for L in LS],
        spin2_tensor_residuals=spin, spin2_fixed_l2_residuals=[spin_row(2,L) for L in LS],
        associator_L2_P2_P2_P1=str((left-right).as_expr()),
    )


def mu(n):
    return Q(1, 1) / (Q(n)+Q(3,2)) / (Q(n)+Q(5,2))


def hankel(n, shift):
    return Matrix(n,n,lambda i,j: mu(i+j+shift))


def markov_bounds(z):
    # Gaussian n=6 for dmu. Radau at zero uses Gaussian n=6 for t*dmu.
    # At every quadrature node, the polynomial interpolant equals 1/(1+zt).
    # Integrate that interpolant with exact moments to obtain the quadrature sum.
    t = symbols("t")
    estimates = []
    for shift in (0,1):
        coeff = hankel(6, shift).inv() * Matrix([-mu(6+i+shift) for i in range(6)])
        p = Poly(t**6 + sum(c*t**i for i,c in enumerate(coeff)), t, domain=QQ)
        if shift:
            p *= Poly(t,t)
        interp, rem = (Poly(1,t,domain=QQ) - p/p.eval(-1/z)).as_poly(t).div(
            Poly(1+z*t,t,domain=QQ))
        assert rem.is_zero
        estimates.append(sum(Q(c)*mu(k) for (k,),c in interp.terms()))
    return estimates


def as_mp(q):
    q = Q(q)
    return mp.mpf(q.numerator) / q.denominator


def inverse_data(L):
    ds = range(0,L+1,2)
    return Matrix([[average(mode(i)*mode(2)*mode(j)) / norm(i,0) for j in ds] for i in ds])


def density(eps_points):
    mp.mp.dps = 80
    u = mode(2)
    grad = WEIGHT*u.diff()**2
    grad_row = lambda L: Matrix([[average(grad*mode(j)) for j in range(0,L+1,2)]])
    operators = {L: (inverse_data(L), grad_row(L)) for L in LS}
    M, g = operators[2]
    e0 = Matrix([1,0])
    series = []
    for n in range(2,13):
        a = Q(3,2)*(-1)**(n-2)*average(grad*u**(n-2))
        b = Q(Q(3,2)*(-1)**(n-2)*(g*M**(n-2)*e0)[0])
        series.append(dict(order=n, R1=str(a), R2=str(b), diff_R1_minus_R2=str(a-b)))
    determinants = [str(hankel(n,k).det()) for k in (0,1) for n in range(1,8)]
    assert all(Q(d) > 0 for d in determinants)
    nodes, weights = roots_jacobi(64, 1, 0.5)
    samples, scan = [], []
    for percent in range(1,51):
        q = Q(percent,100)
        e = as_mp(q)
        z = 3*q/(2-q)
        pref = Q(27,2)*q*q/(2-q)
        lo, hi = (pref*a for a in markov_bounds(z))
        value = mp.quadts(lambda v: mp.mpf("13.5")*e**2 * v*v*(1-v*v)
                          /(1 + e*(3*v*v-1)/2), [0,1])
        jacobi = float(pref) * float(np.dot(weights, 1/(1+float(z)*(nodes+1)/2))) / 2**2.5
        assert as_mp(lo) < value < as_mp(hi)
        assert abs(jacobi/float(value)-1) < 1e-13
        samples.append(dict(eps=float(q), r1=mp.nstr(value,60), scipy=jacobi,
                            bracket_width=float(as_mp(hi-lo)/value)))
        if float(q) not in eps_points:
            continue
        rats, errs = {}, {}
        for L,(op,gg) in operators.items():
            source = zeros(op.rows,1)
            source[0] = 1
            result = Q(Q(3,2)*q*q*(gg*(eye(op.rows)+q*op).inv()*source)[0])
            rats[str(L)] = str(result)
            errs[str(L)] = float(abs(as_mp(result)-value)/value)
        scan.append(dict(eps=float(q), R1_exact=float(value), pade_lower_rational=str(lo),
                         pade_upper_rational=str(hi), R2_exact_rationals_by_L=rats,
                         R2_rel_errors_by_L=errs, pade_rel_bracket_width=samples[-1]["bracket_width"]))
    return dict(L2_series_orders=series, eps_scan=scan, independent_grid=samples,
                hankel_leading_minors=determinants)


def pinned(spec):
    from hashlib import sha256
    raw = subprocess.check_output(["git","show",f"{spec['commit']}:{spec['path']}"], cwd=REPO)
    assert sha256(raw).hexdigest() == spec["sha256"]
    return json.loads(raw, parse_float=str)


def scales(gate):
    inputs = {key:pinned(gate["pinned_inputs"][key])
              for key in ("w52_parameter_card","r5_parameter_card","r5_evidence")}
    w = inputs["w52_parameter_card"]
    m = inputs["r5_parameter_card"]["mass_spectrum_GeV"]
    mz = inputs["r5_evidence"]["rge"]["backward_sm_mz_extension"]
    c, p, hp = w["calibration"], w["canonical_parameters"], w["pillars"]["2_Horizon_Page"]
    energies = dict(IR_gluon=w["pillars"]["1_INV1"]["IR_gluon_context"]["energy_GeV"],
                    M_Z=mz["scale_min_GeV"], M_S=p["M_S"], M_Phi1=p["M_Phi1"],
                    M_D=m["M_D"], M_Phi2=p["M_Phi2"], M_Q=m["M_Q"], f_a=p["f_a"],
                    M_U=w["pillars"]["5_Desert_Cosmo"]["M_U_GeV"],
                    Lambda_sp=c["W48_W411_GeV"], M_P=c["MP_GeV"])
    mp.mp.dps = 80
    energies = {k:mp.mpf(v) for k,v in energies.items()}
    mass, cut, z, u = (energies[k] for k in ("M_P","Lambda_sp","M_Z","M_U"))
    cinf = mp.mpf(c["Cinf_W411_GeV"])
    # Compton radius 1/E and ell_P^2 = 1/(8 pi M_P^2).
    area_const = 4*mp.pi * (8*mp.pi*mass**2)
    def area(E):
        return area_const / E**2
    a4, ac = area(cut), area(cinf)
    r3 = []
    for label,e in energies.items():
        a = area(e)
        r3.append(dict(name=label, energy_GeV=float(e),
                       kappa_compton_4pi_MP2_over_E2=float(a/(8*mp.pi)),
                       cell_area_8pi_MP2_over_E2=float(a/(4*mp.pi)),
                       horizon_area_32pi2_MP2_over_E2=float(a), horizon_level_kH=float(a/4),
                       area_separation_vs_Lambda_sp=float(a/a4), above_species_area_floor=a>=a4))
    r4 = []
    prior = None
    for exponent,source in zip(range(10,25),hp["rotation"],strict=True):
        a = 2**exponent
        k = a//4
        assert a == int(source["A"]) and k == source["level_k"]
        eh = mp.sqrt(area_const/a)
        comm = mp.mpf(source["comm_digits"])
        row = dict(A_ellP2=a, level_k=k, p=k+2, area_exponent=exponent,
                   E_compton_GeV=float(eh/mp.sqrt(2*mp.pi)), E_horizon_GeV=float(eh),
                   area_ratio_W48=float(a/a4), area_ratio_Cinf=float(a/ac),
                   admitted_W48=a>=a4, admitted_Cinf=a>=ac, comm_defect=float(comm))
        if prior is not None:
            row["comm_doubling_ratio_from_prev"] = float(prior/comm)
        prior = comm
        r4.append(row)
    unit = r4[-1]["level_k"]
    alphas = [4*mp.pi/mp.mpf(mz[f"g{i}_at_MZ"])**2 - beta*mp.log(unit/z)/(2*mp.pi)
              for i,beta in enumerate((mp.mpf(41)/10,-mp.mpf(19)/6,-7),1)]
    amp = prior*(unit+2)**2
    # Real-valued extensions of the discrete level model used for the endpoint comparison.
    phys = [amp/(area(e)/4+2)**2 for e in (z,u)]
    naive = [amp/(e+2)**2 for e in (z,u)]
    d0,d1 = naive[0]/phys[0],phys[1]/naive[1]
    c4 = dict(asymptotic_C_comm_p2=float(amp), phys_comm_defect_at_MZ=float(phys[0]),
              phys_comm_defect_at_MU=float(phys[1]), naive_comm_defect_at_MZ=float(naive[0]),
              naive_comm_defect_at_MU=float(naive[1]), discrepancy_factor_at_MZ=float(d0),
              discrepancy_factor_at_MU=float(d1),
              total_swing_orders_of_magnitude_MZ_to_MU=float(mp.log10(d0*d1)),
              physical_slope_dlog_comm_dlogE=4.0, naive_slope_dlog_comm_dlogE=-2.0,
              measured_physical_slope_MZ_to_MU=float(mp.log(phys[1]/phys[0])/mp.log(u/z)),
              measured_naive_slope_MZ_to_MU=float(mp.log(naive[1]/naive[0])/mp.log(u/z)))
    return dict(r3_thresholds=r3, r4_horizon_rungs=r4,
                area_floors=dict(inherited_A_min_ellP2=round(ac), cinf_exact_A_min_ellP2=float(ac),
                                 recalibrated_W48_A_min_ellP2=float(a4)),
                counterexamples=dict(
                    C1_dimensional=dict(R3_mass_dim=1,R4_mass_dim=0),
                    C2_opposite_flow_sign=dict(dlog_kRG_dlogE=1.,dlog_kH_dlogE=-2.,
                                              sign_product=-2.,witness_energy_growth_factor=float(u/z),
                                              witness_kH_shrinkage_factor=float(area(z)/area(u))),
                    C3_gauge_unification_failure=dict(MU_over_k_Amax_GeV_naive=float(u/unit),
                        naive_gauge_spread_at_k_Amax=float(max(alphas)-min(alphas)),
                        inv_alpha_1loop_SM_at_k_Amax_GeV=dict(zip(
                            ("alpha1_inv","alpha2_inv","alpha3_inv"),map(float,alphas),strict=True))
                            | {"scale_GeV":float(unit)},
                        central_C1aN1_inv_alpha_residual_at_MU=float(
                            inputs["r5_parameter_card"]["unification_and_stability"]["central_inv_alpha_residual"]),
                        planck_unit_min_over_Lambda_sp=float(r4[0]["level_k"]*mass/cut),
                        planck_unit_max_over_Lambda_sp=float(unit*mass/cut)),
                    C4_commutator_decay_inversion=c4))


def calculate():
    gate = json.loads((UPSTREAM/"design_gate.json").read_text())
    a = angular_spectrum()
    a["einstein_angular_density"] = density(gate["einstein_density_eps_grid"])
    return dict(A=a,B=scales(gate))


if __name__ == "__main__":
    print(json.dumps(calculate(),sort_keys=True,indent=2))
