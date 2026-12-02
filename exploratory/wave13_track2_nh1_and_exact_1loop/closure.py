"""Flux, gauge matching and cubic flavor gates for the separated D6 example."""

import sys
from fractions import Fraction
from itertools import product
from math import isfinite, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from common import EXPLORATORY, read_result, save_result
from orientifold import rref

WAVE11 = EXPLORATORY / "wave11_pillar1_orientifold_sm_moduli"
sys.path.insert(0, str(WAVE11))
import module1b_flux_moduli_fourway_closure as prior  # noqa: E402


def flux_constraints(f, h, dilaton_numerator):
    """Pf,Ph and d(Pf-S Ph) on z_i=(7,5,2)_i*w, S=c*w, w^2=-1/5."""
    x, y, z = (7,5,2)
    c = dilaton_numerator
    norm = Fraction(1,5)

    def polynomial(v):
        return (
            v[0]+norm*(v[5]*y*z+v[6]*z*x+v[7]*x*y),
            v[1]*x+v[2]*y+v[3]*z-norm*v[4]*x*y*z,
        )

    out = [*polynomial(f), *polynomial(h)]
    for j, k, ell in ((1,y,z), (2,z,x), (3,x,y)):
        # dP/dz_j, with linear and quadratic powers of w.
        j2, j3 = j%3+1, (j+1)%3+1
        f0, f1 = f[j]-norm*f[4]*k*ell, -(f[4+j3]*k+f[4+j2]*ell)
        h0, h1 = h[j]-norm*h[4]*k*ell, -(h[4+j3]*k+h[4+j2]*ell)
        out.extend((f0+c*norm*h1, f1-c*h0))
    return tuple(out)


def exact_hessian_rank(f, h, c):
    """Rank over Q(w), computed as half the rank of its Q-linear action."""
    norm = Fraction(1,5)
    chi = (7,5,2)
    rows = [[(0,0) for _ in range(4)] for _ in range(4)]
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        dph = (h[i+1]-norm*h[4]*chi[j]*chi[k], -h[k+5]*chi[j]-h[j+5]*chi[k])
        rows[0][i+1] = rows[i+1][0] = dph
        rows[j+1][k+1] = rows[k+1][j+1] = (
            f[i+5]-norm*c*h[4]*chi[i], -c*h[i+5]-f[4]*chi[i])
    rational = []
    for row in rows:
        rational.extend(([v for a,b in row for v in (a,-norm*b)],
                         [v for a,b in row for v in (b,a)]))
    _, pivots = rref(rational,8)
    assert len(pivots) % 2 == 0
    return len(pivots)//2


def flux_charge(f,h):
    return sum(f[i+4]*h[i]-f[i]*h[i+4] for i in range(4))


def search_flux_box(bound=12, tadpole_cap=32):
    """Exact bounded complement of the Wave 11 W=dW=0 flux ansatz."""
    even, odd = (0,5,6,7), (1,2,3,4)
    rows = []
    for c in range(3,13):
        sectors = []
        for lower, upper in ((even,odd), (odd,even)):
            slots = (*lower, *(8+i for i in upper))
            cols = []
            for k in slots:
                basis = [int(i == k) for i in range(16)]
                cols.append(flux_constraints(basis[:8],basis[8:],c))
            reduced, pivots = rref(zip(*cols),len(slots))
            free = [i for i in range(len(slots)) if i not in pivots]
            coefficients = [[-reduced[i][j] for j in free] for i in range(len(pivots))]
            hits = []
            min_positive = None
            for free_values in product(range(-bound,bound+1),repeat=len(free)):
                if not any(free_values):
                    continue
                vals = [sum(a*b for a,b in zip(line,free_values)) for line in coefficients]
                if any(a.denominator != 1 or abs(a)>bound for a in vals):
                    continue
                vec = [0]*16
                for i,v in zip(pivots,vals):
                    vec[slots[i]] = int(v)
                for i,v in zip(free,free_values):
                    vec[slots[i]] = v
                f, h = vec[:8], vec[8:]
                assert not any(flux_constraints(f,h,c))
                charge = flux_charge(f,h)
                # Positivity follows independently for a primitive (2,1) flux
                # at this W=dW=0 point. The repository sign is checked explicitly.
                assert charge > 0
                min_positive = charge if min_positive is None else min(min_positive, charge)
                if charge <= tadpole_cap:
                    hits.append((charge, f, h))
            sectors.append((hits, min_positive))
        minima = [item[1] for item in sectors]
        blocks = [[(0, [0]*8, [0]*8), *item[0]] for item in sectors]
        examples = []
        rank_histogram = {}
        for (qf,f,h),(qg,g,k) in product(*blocks):
            charge = qf+qg
            if not 0 < charge <= tadpole_cap:
                continue
            f = [a+b for a,b in zip(f,g)]
            h = [a+b for a,b in zip(h,k)]
            target = np.array([c,7,5,2],dtype=complex)/sqrt(5)
            value, grad, hess = prior.evaluate_gvw_superpotential_and_hess(target, np.array(f), np.array(h))
            assert max(abs(value), np.max(np.abs(grad))) < 1e-10
            assert charge == prior.symplectic_flux_tadpole(np.array(f),np.array(h))
            sigma_min = float(np.linalg.svd(hess, compute_uv=False)[-1])
            rank = exact_hessian_rank(f,h,c)
            assert (rank == 4) == (sigma_min > 1e-7)
            rank_histogram[rank] = rank_histogram.get(rank,0)+1
            if rank == 4:
                examples.append({"D3_charge": charge, "F3": f, "H3": h, "min_hessian_svd": sigma_min})
        rows.append({"dilaton_S_times_sqrt5": c, "sector_min_positive_D3_charge": minima,
                     "n_nonzero_under_cap_by_sector": [len(item[0]) for item in sectors],
                     "exact_Hessian_rank_counts_under_cap":rank_histogram,
                     "n_full_rank_under_cap": len(examples), "example": min(
                         examples, key=lambda row: row["D3_charge"], default=None)})
    return {"max_abs_entry": bound, "covering_D3_limit": tadpole_cap, "rows": rows}


def run_gauge_rg(b, matrix, initials, lower, upper):
    """Gauge-only two-loop running of normalized inverse couplings."""
    time = log(upper/lower)/(2*pi)
    sol = solve_ivp(lambda _, y: -b-(matrix @ (1/y))/(4*pi),
                    (0,time), initials, method="RK45", rtol=1e-11, atol=1e-13)
    if not sol.success or np.min(sol.y) <= 0:
        raise RuntimeError(f"Gauge RG outside its perturbative domain: {sol.message}")
    return sol.y[:,-1]


def gauge_and_closure(candidate):
    p = prior.p1c
    z = p.M_Z_GEV
    m_susy = 2000.
    start = np.array([.6*p.ALPHA_EM_INV_MZ*(1-p.SIN2_THETA_W_MZ),
                      p.ALPHA_EM_INV_MZ*p.SIN2_THETA_W_MZ, 1/p.ALPHA_S_MZ])
    sm_b = np.array([41/10, -19/6, -7])
    sm_matrix = np.array([[199/50,27/10,44/5], [9/10,35/6,12], [11/10,9/2,-26]])
    at_susy = run_gauge_rg(sm_b,sm_matrix,start,z,m_susy)
    b, matrix = prior.mssm_beta_coeffs(1)

    def at_ps(scale):
        return run_gauge_rg(b,matrix,at_susy,m_susy,scale)

    root = brentq(lambda log_scale: np.diff(at_ps(10**log_scale)[1:])[0],14,17)
    ps = 10**root
    a1,a2,a3 = at_ps(ps)
    ps_start = np.array([a3,a2,(5*a1-2*a3)/3])
    # 3(4,2,1)+3(4bar,1,2)+(1,2,2), gauge-only, no PS-breaking fields.
    ps_casimir = np.array([4,2,2])
    tm = np.array([[1,2,0],[1,0,2],[0,1,1]])
    cm = np.array([[15/8,3/4,0],[15/8,0,3/4],[0,3/4,3/4]])
    mult = np.array([3,3,1])
    indices = mult @ tm
    ps_b = -3*ps_casimir + indices
    ps_matrix = np.diag(-6*ps_casimir**2+2*ps_casimir*indices) + 4*tm.T @ (mult[:,None]*cm)

    alpha_ref = 1/a3
    gs = sqrt(2)/3
    k_dbi = np.array([float(Fraction(r)) for r in candidate["real_periods"][:3]])
    chis = [chi*2**flag for chi, flag in zip(candidate["chi_effective"],candidate["tilt"])]
    k_phys = k_dbi/sqrt(np.prod(chis))
    data = []
    for k, power in ((k_dbi,1.),(k_phys,.5)):
        v6 = (gs/(2*k[0]*alpha_ref))**(1/power)
        planck = gs**2/(32*pi**2*v6)
        scale = p.M_PL_STD_GEV*sqrt(planck)
        predicted = 2*v6**power*k/gs
        ps_at_string = run_gauge_rg(ps_b,ps_matrix,ps_start,ps,scale)
        lhs = 16*pi**2*planck
        rhs = gs*k[0]/predicted[0] * v6**(power-1)
        data.append({
            "gauge_volume_power": power, "g_s_assumed": gs, "v6_fit_to_color_at_M23": v6,
            "conditional_M_s_GeV": scale, "conditional_2M_s_GeV": 2*scale,
            "conditional_ratio_2M_s_to_Bridge_B": [2*scale/m for m in (7.68e17,1.80e18)],
            "geometric_alpha_inverse_CLR": predicted.tolist(),
            "PS_RK45_alpha_inverse_CLR_at_conditional_M_s": ps_at_string.tolist(),
            "relative_alpha_inverse_mismatch_at_M_s": ((predicted-ps_at_string)/ps_at_string).tolist(),
            "closure_16pi2GNMs2": lhs, "closure_RHS": rhs,
        })
    a_l, a_r = (1,-1)  # ab' and negative ac' in Model 2
    higgs = (-1,-1)    # negative bc' is the conjugate of (2_L,2_R)
    q_yukawa = (a_l+higgs[0], a_r+higgs[1])
    assert candidate["visible_ab"] == [0,3] and candidate["visible_ac"] == [0,-3]
    return {
        "M_23_GeV": ps, "alpha_inverse_123_at_M23": [a1,a2,a3],
        "alpha_23_at_M23": alpha_ref, "required_hypercharge_inverse_threshold_at_M23": a2-a1,
        "PS_alpha_inverse_CLR_at_M23": ps_start.tolist(),
        "relative_delta_alpha_vs_Wave11_tuned": alpha_ref/.039171-1,
        "minimal_PS_b": ps_b.tolist(), "minimal_PS_B": ps_matrix.tolist(),
        "conditional_closure": data,
        "Yukawa": {
            "all_three_families_left_sector": "ab_image",
            "all_three_families_right_sector": "ac_image",
            "required_Higgs_sector": "b_image_c_image",
            "surviving_Higgs_sector": "bc_image",
            "sum_of_diagonal_Chan_Paton_charges": q_yukawa,
            "up_and_down_disk_rank": [0,0], "physical_CKM": None,
        },
    }


def main():
    d6 = read_result("wave13_track2_nh1_and_exact_1loop", "orientifold_results.json")
    results = gauge_and_closure(d6["published_controls"]["He_Li_Sun_model_2"])
    results["flux_box"] = search_flux_box()
    assert isfinite(results["alpha_23_at_M23"])
    save_result("closure_results.json", results)


if __name__ == "__main__":
    main()
