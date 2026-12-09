"""Weyl numerators, exact exchange checks and level projectors."""
from itertools import combinations
import json

import flint
import sympy as sy
from sympy.physics.wigner import wigner_d_small

from model import CHANNELS, EVEN, phase, polynomial
from p1_exact_levels import level_poly, level_poly_het_pp, level_poly_het_pm, project, wigner_q
from p2_species_audit import stage_hw
from p1_prefactor_feynman import amp

# A term is (chirality, leg i, leg j, exponent). All momenta are incoming.
TERMS = {
    "hh_pp": (("[",1,2,4), ("<",3,4,4)),
    "hh_pm": (("[",1,4,4), ("<",2,3,4)),
    "gg_pp": (("[",1,2,2), ("<",3,4,2)),
    "gg_pm": (("[",1,4,2), ("<",2,3,2)),
    "hg_pp": (("<",3,2,2), ("[",2,1,2), ("<",3,4,2), ("[",1,2,2)),
    "hg_pm": (("<",3,4,2), ("[",4,1,2), ("<",3,2,2), ("[",1,4,2)),
    "hpsi_32": (("<",3,2,3), ("[",2,1,3), ("<",3,4,1), ("[",1,2,1)),
    "hpsi_52": (("<",3,4,3), ("[",4,1,3), ("<",3,2,1), ("[",1,4,1)),
    "gpsi_12": (("<",3,2,1), ("[",2,1,1), ("<",3,4,1), ("[",1,2,1)),
    "gpsi_32": (("<",3,4,1), ("[",4,1,1), ("<",3,2,1), ("[",1,4,1)),
    "hh_to_gg_pm": (("<",2,3,2), ("[",3,1,2), ("<",2,3,2), ("[",1,4,2)),
    "hh_to_psi_pm": (("<",2,3,3), ("[",3,1,3), ("<",2,3,1), ("[",1,4,1)),
    "gg_to_psi_pm": (("<",2,3,1), ("[",3,1,1), ("<",2,3,1), ("[",1,4,1)),
}
SIMPLE_POLE = {"gpsi_12": "t", "gpsi_32": "t", "gg_to_psi_pm": "s",
               "gg_pp": "tu", "gg_pm": "st"}


def analytic():
    s = sy.symbols("s", positive=True)
    y = sy.symbols("y", positive=True)
    q, c, I = sy.sqrt(y), sy.sqrt(1-y), sy.I
    zero = sy.S.Zero
    # Spinors with each leg scaled by s^(1/4). Planar kinematics use the same
    # two-component array for lambda and tilde lambda before bracket signs.
    sp = [(sy.S.One, zero), (zero, sy.S.One), (I*c, I*q), (-I*q, I*c)]

    def bracket(kind, i, j):
        a,b = sp[i-1]
        c,d = sp[j-1]
        return sy.sqrt(s)*(a*d-b*c)*(-1 if kind == "[" else 1)

    exact = {}
    weights = {}
    for name, factors in TERMS.items():
        n = sy.prod(bracket(kind,i,j)**p for kind,i,j,p in factors)
        multipliers = [0]*4
        for kind,i,j,p in factors:
            for leg in (i,j):
                multipliers[leg-1] += p*(1 if kind == "<" else -1)
        _, _, es, et, eu = CHANNELS[name]
        p = phase(name)*s**sy.Rational(es,2)*(s*y)**sy.Rational(et,2)*(s*(1-y))**sy.Rational(eu,2)
        # Minimal single-exchange numerator gets stu / allowed denominators.
        scale = 1
        if name in ("gpsi_12","gpsi_32"):
            scale = s*s*(1-y)
        elif name == "gg_to_psi_pm":
            scale = s*s*y*(1-y)
        elif name == "gg_pp":
            scale = s**2
        elif name == "gg_pm":
            scale = (s*(1-y))**2
        exact[name] = bool(sy.simplify((n*scale)**2-p**2) == 0 or
                           sy.simplify((n*scale)**2+p**2) == 0)
        weights[name] = multipliers

    ss, tt, uu = sy.symbols("s t u", positive=True)
    cross = {}
    for left,right in (("gpsi_12","gpsi_32"),("hpsi_32","hpsi_52")):
        swap = {1:1,2:4,3:3,4:2}
        crossed_terms = tuple((kind,swap[i],swap[j],p) for kind,i,j,p in TERMS[left])
        cross[left] = crossed_terms == TERMS[right] and bool(
            sy.simplify(polynomial(left,ss,tt,uu)**2-polynomial(right,uu,tt,ss)**2)==0)
    clean_poles = {
        "gpsi_32_s0": str(sy.limit(ss**sy.Rational(1,2)*uu**sy.Rational(3,2)/tt, ss, 0)),
        "gg_to_psi_pm_t0": str(sy.limit(tt**sy.Rational(1,2)*uu**sy.Rational(3,2)/ss, tt, 0)),
    }
    # Reduced distinct-spinor current contractions in the same phase convention.
    # A relative minus multiplies the exchange graph before combining denominators.
    sg,tg,ug = sy.symbols("s t u", real=True)
    pp_t = sg*(sg-3*ug)/(4*tg)
    pp_u_raw = -sg*(sg-3*tg)/(4*ug)
    pm_t = ug*(ug-3*sg)/(4*tg)
    pm_s_raw = -ug*(ug-3*tg)/(4*sg)
    fermi = {
        "psipsi_pp": sy.factor(((pp_t-pp_u_raw)*sg*tg*ug+sg**2*(sg**2-3*tg*ug/2)).subs(ug,-sg-tg)) == 0,
        "psipsi_pm": sy.factor(((pm_t-pm_s_raw)*sg*tg*ug+ug**2*(ug**2-3*sg*tg/2)).subs(tg,-sg-ug)) == 0,
    }
    residuals = {}
    checks = (
        ("gpsi_12","photon_fermion_t",(1,1)),
        ("gpsi_32","photon_fermion_t",(1,-1)),
        ("psipsi_pp","fermion_fermion_identical",(-1,)),
        ("psipsi_pm","fermion_antifermion",(-1,1)),
        ("gg_pp","photon_photon_identical",(1,1,1,1)),
        ("gg_pm","photon_photon_identical",(1,-1,1,-1)),
    )
    for name, process, hel in checks:
        ratios = []
        for E in (0.5, 1.7):
            for angle in (0.31, 0.74, 1.39, 1.8, 2.77):
                a, s0, t, u = amp(process, E, angle, 0., hel)
                ratios.append(abs(a*s0*t*u / polynomial(name,s0,-t,-u)))
        residuals[name] = max(abs(r/ratios[0]-1) for r in ratios)
    vector = sy.Matrix([1, -sy.sqrt(3), 2*sy.sqrt(3)])
    hann = -vector*vector.T
    theta = sy.symbols("theta", real=True)
    d0m1 = sy.simplify(wigner_d_small(2, -theta)[2,3])
    hw = stage_hw()
    return {"exact_weyl_magnitudes": exact, "little_group_weights": weights, "exact_crossing": cross,
            "no_exchange_limits": clean_poles, "fermi_signed_exact": fermi,
            "stress_tensor_shape_disagreement": residuals,
            "HW_exact": [[str(hann[i,j]) for j in range(3)] for i in range(3)],
            "HW_rank": hann.rank(), "HW_stress_tensor": hw, "d2_0_minus1_projector_convention": str(d0m1)}


X = flint.fmpq_poly([0,1])
ONE = 1-X


def projection_polynomial(j, name):
    l,m,_,t,u = CHANNELS[name]
    q = wigner_q(j,l,m,(u,t))*phase(name)
    if name == "psipsi_pp":
        q *= 1-flint.fmpq(3,2)*X*ONE
    if name == "psipsi_pm":
        q += flint.fmpq(3,2)*X*wigner_q(j,l,m,(4,0))
    return q


def minors(matrix):
    return [flint.fmpq_mat([[matrix[i][j] for j in cols] for i in cols]).det()
            for n in range(1,len(matrix)+1) for cols in combinations(range(len(matrix)),n)]


def levels():
    polynomials = {}
    for name,(l,m,*_) in CHANNELS.items():
        for j in range(max(l,m),80 if l % 2 else 121,2):
            if name in EVEN and j % 4:
                continue
            polynomials[name,j] = projection_polynomial(j,name)
    bad = {"b": [], "c": []}
    total = {"b": 0, "c": 0}
    leading = None
    for n in range(1,119):
        res = level_poly(n)
        het = {"hg_pp": level_poly_het_pp(n),"hg_pm": level_poly_het_pm(n)}
        vals = {(name,j): project(q,res) for (name,j),q in polynomials.items()}
        for kind, nmax in (("b",100),("c",118)):
            if n > nmax:
                continue
            for (name,j),v in vals.items():
                if name.startswith("hg") and kind == "c":
                    v = project(polynomials[name,j],het[name])
                bad[kind].extend([[n,name,j]] if v < 0 and "_to_" not in name else [])
                total[kind] += int("_to_" not in name)
            for j in range(4,121,2):
                g, f, gf = (vals[k,j] for k in ("gg_pm","psipsi_pm","gg_to_psi_pm"))
                mat = [[g,gf],[gf,f]]
                if j >= 8:
                    h,hg,hf = (vals[k,j] for k in ("hh_pm","hh_to_gg_pm","hh_to_psi_pm"))
                    mat = [[h,hg,hf],[hg,g,gf],[hf,gf,f]]
                tests = minors(mat)
                bad[kind].extend([[n,"coupled",j]] if min(tests) < 0 else [])
                total[kind] += 1
                if n == 1 and j == 8:
                    # The Fermi exchange term adds to the same-flavour rank-one
                    # KLT residue. Remove it to test the UV sign in isolation.
                    bare_f = project(wigner_q(j,2,2,(8,0)),res)
                    mat[-1][-1] = bare_f
                    wrong = [row.copy() for row in mat]
                    wrong[-1][-2] *= -1
                    wrong[-2][-1] *= -1
                    leading = {"corrected_phase_rank": flint.fmpq_mat(mat).rank(),
                               "bare_minor_signs": [int(v>0)-int(v<0) for v in minors(mat)],
                               "flipped_minor_signs": [int(v>0)-int(v<0) for v in minors(wrong)],
                               "matrix": [[str(v) for v in row] for row in mat]}
    return {"checked": total, "violations": bad, "level1_J4": leading}


if __name__ == "__main__":
    import sys
    fn = {"weyl": analytic, "levels": levels}[sys.argv[1]]
    print(json.dumps(fn(), indent=2, sort_keys=True, allow_nan=False))
