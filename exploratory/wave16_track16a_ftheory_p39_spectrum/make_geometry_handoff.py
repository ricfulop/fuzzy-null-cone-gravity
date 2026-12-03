"""Write p39_geometry_handoff.json (Task 7, geometry part).  Exact numbers as
integers or rational strings "p/q"."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
from pathlib import Path

import chow_ring as cr
import p39_base as pb
import p39_divisors as pdv
import p39_fourfold as f
import p39_integrality as pint
import toric_core as tc

HERE = Path(__file__).resolve().parent


def q(x):
    x = Fr(x)
    return int(x) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def cls_components(c):
    """Return a Chow class as {block: matrix} with rational strings."""
    return {f"{k[0]},{k[1]}": [[q(x) for x in row] for row in v] for k, v in sorted(c.b.items())}


def build():
    tc.check_rays()
    cr.check_fiber_classes()
    fan = pb.check_fan()
    I = pb.intersections()
    trip = {}
    for (i, j, k) in combinations_with_replacement(range(1, 12), 3):
        e = [0] * 11
        for t in (i, j, k):
            e[t - 1] += 1
        v = I[tuple(e)]
        if v != 0:
            trip[f"D{i}.D{j}.D{k}"] = q(v)
    K = pb.Kbar()
    mk = pb.mori_and_kahler()
    kp = pb.kahler_point()
    basis = cr.B_BASIS
    T = cr.TB()
    kappa = {f"{a},{b},{c}": q(T[a][b][c]) for a in range(8) for b in range(8) for c in range(8)
             if a <= b <= c and T[a][b][c] != 0}
    # volume quadratic forms: vol(D) = 1/2 D.J.J with J = sum_a t_a B_a (B_a = D_basis[a])
    def vol_form(divvec11):
        Dp = tc.p_add(*[pb.D(i, c) for i, c in enumerate(divvec11, start=1) if c])
        M = [[q(pb.integrate(tc.p_mul(Dp, tc.p_mul(pb.D(basis[a]), pb.D(basis[b])))) / 2)
              for b in range(8)] for a in range(8)]
        return M
    kbar_vec = [1] * 11
    vol_forms = {"Kbar": vol_form(kbar_vec)}
    for i in range(1, 12):
        e = [0] * 11
        e[i - 1] = 1
        vol_forms[f"D{i}"] = vol_form(e)
    hodge = f.hodge_numbers()
    chi = f.euler_Y()
    fc = f.flux_checks()
    integ, _ = pint.analyze()
    out = {
        "schema": "wave16_track16a_p39_geometry_handoff_v1",
        "source_data": {
            "base": "P39 = triangulation of Kreuzer-Skarke 3d reflexive polytope #39, Cox grading and SR ideal from arXiv:2102.10115 Eqs. (B.46)-(B.47)",
            "fibration": "F11 toric hypersurface with all s_i in H^0(B, Kbar) (S7 = S9 = Kbar), arXiv:1903.00009 Eq. (A1); ambient X5 = P39 x P_F11",
            "flux": "QSM flux G4 = (15/Kbar^3) G4^a + (3/Kbar^3) Kbar ^ sigma, arXiv:1903.00009 Eqs. (A2)-(A3), arXiv:2102.10115 Eq. (B.5)",
        },
        "base": {
            "rays": [list(r) for r in pb.RAYS],
            "SR_ideal": [[a, b] for a, b in tc.P39_SR],
            "cox_grading_rows": tc.P39_GRADING,
            "max_cones": [list(c) for c in pb.cones()],
            "fan_checks": fan,
            "h11_B": 8,
            "Kbar3": q(pb.integrate(tc.p_pow(K, 3, 11))),
            "c1.c2_B": q(pb.integrate(tc.p_mul(K, pb.c2()))),
            "Kbar2.D_i": {f"D{i}": q(pb.integrate(tc.p_mul(pb.D(i), tc.p_mul(K, K)))) for i in range(1, 12)},
            "c2.D_i": {f"D{i}": q(pb.integrate(tc.p_mul(pb.D(i), pb.c2()))) for i in range(1, 12)},
            "triple_intersections_nonzero": trip,
            "picard_basis": [f"D{i}" for i in basis],
            "divisor_classes_in_picard_basis": {f"D{i}": pb.class_vector(i) for i in range(1, 12)},
            "kappa_abc_picard_basis_nonzero_a<=b<=c": kappa,
            "mori_cone_generators_as_functionals_on_picard_basis": [list(r) for r in mk["mori_generators"]],
            "wall_curve_classes_on_picard_basis": [list(c) for c in mk["curves_on_basis"]],
            "kahler_cone_generators_picard_basis": [list(r) for r in mk["nef_generators"]],
            "kahler_cone_n_generators": len(mk["nef_generators"]),
            "kahler_point": {"J_picard_basis": kp["J_class_Z8"], "J3": q(kp["J3"]),
                             "volume_J3_over_6": q(kp["volume"]),
                             "min_wall_curve_volume": q(kp["min_curve_volume"]),
                             "divisor_volumes_half_D_J2": {k: q(v) for k, v in kp["divisor_volumes"].items()}},
            "volume_quadratic_forms_half_D_Ba_Bb": vol_forms,
            "reflexive_polytope": {k: v for k, v in pb.polytope_data().items() if k not in ("M_points",)},
        },
        "fourfold": {
            "chi_Y4": q(chi),
            "chi_over_24": q(chi / 24),
            "int_c2_squared": q(f.c2_sq()),
            "todd_chi_O_Y": q((3 * f.c2_sq() - chi) / 720),
            "hodge": hodge,
            "c1_vanishes": f.c1Y_is_zero(),
            "c2_Y4_class_components": cls_components(f.c2Y()),
            "D3_formula_QSM_check": q(12 + Fr(5, 8) * 18 - Fr(45, 2 * 18)),
        },
        "seven_brane_stacks": {
            "SU3": {"divisor": "V(s9)", "class": "Kbar", "surface_type": "smooth K3 (anticanonical, generic s9)"},
            "SU2": {"divisor": "V(s3)", "class": "Kbar", "surface_type": "smooth K3 (anticanonical, generic s3)"},
            "U1Y_height_pairing_b": "5/6 Kbar (computed: -pi_*(sigma.sigma).Kbar.D_i = (5/6) Kbar^2.D_i)",
            "volume": "vol(Kbar) = 1/2 Kbar.J.J ; quadratic form in volume_quadratic_forms_half_D_Ba_Bb['Kbar']",
        },
        "vertical_divisors_E3_data": pdv.all_data(),
        "flux": {
            "G4_definition": "G4 = (5/6) [e4.(e4+Kbar) + e1.Kbar/2 + Kbar.(e2+2u)/3] + (1/6) Kbar.sigma, sigma = e4 - v - Kbar + e1/2 + e2/3 + 2u/3",
            "Aprime_18G4": "-3 (5 e1.e4 - 3 e1.Kbar - 2 e2.Kbar - 6 e4.Kbar + Kbar^2 - 4 u.Kbar + v.Kbar)  [arXiv:2102.10115 Eq. (B.7)]",
            "G4_class_components": cls_components(f.G4()),
            "checks": {
                "G4.Da.Db_max_abs": q(fc["G.Da.Db"]),
                "G4.D.Da_all_divisors_max_abs": q(fc["G.D.Da_all"]),
                "G4.sigma.Da": [q(x) for x in fc["G.sigma.Da"]],
                "chirality": {k: q(v) for k, v in fc["chirality"].items()},
                "half_G4_squared": q(fc["half_G2"]),
                "N_D3": q(fc["N_D3"]),
            },
            "integrality": {k: (v if not isinstance(v, Fr) else q(v)) for k, v in integ.items()},
            "integrality_scope": "L_Z = span_Z of all products of the 18 toric divisors of X5 restricted to Y4 (image of H^4(X5,Z)); contains every matter surface of arXiv:2102.10115 Eq. (B.11). Necessary test: pairings with L_Z. Sufficient test: membership in L_Z modulo numerical equivalence.",
        },
    }
    inst = HERE / "data" / "instance_coefficients.json"
    cert = HERE / "data" / "smoothness_certificates.json"
    if inst.exists() and cert.exists():
        c = json.loads(cert.read_text())
        primes = (32003, 1000003)
        out["explicit_instance"] = {
            "seed": json.loads(inst.read_text())["seed"],
            "coefficients_file": "data/instance_coefficients.json",
            "sections": "s_i = sum_m c_{i,m} x^{<m,v>+1}, m over the 12 points of Delta_M (sorted), c in [-5,5] nonzero",
            "Y4_smooth": {f"GF{p}": c[f"Y4_GF{p}"] for p in primes},
            "gauge_surfaces_smooth": {f"GF{p}": c[f"surfaces_GF{p}"] for p in primes},
            "matter_curves_smooth_in_B": {f"GF{p}": c[f"curves_GF{p}"] for p in primes},
            "matter_curve_note": "the genus-10 curves are smooth; V(s3,P_H) and V(s9,P_R) have 18 ordinary nodes each at Y4 and Y5 (structural; data/curve_singularities.json)",
            "method": "Groebner basis {1} over GF(p) for (F, dF) on all affine charts; properness over Z_(p) lifts smoothness to QQ; one prime suffices, two are recorded",
            "software": c["software"],
        }
        out["seven_brane_stacks"]["SU3"]["h^q(O_S)"] = [1, 0, 1]
        out["seven_brane_stacks"]["SU2"]["h^q(O_S)"] = [1, 0, 1]
    return out


def write():
    data = build()
    txt = json.dumps(data, indent=1, sort_keys=False, allow_nan=False)
    p = HERE / "p39_geometry_handoff.json"
    p.write_text(txt + "\n")
    return p, hashlib.sha256((txt + "\n").encode()).hexdigest()


if __name__ == "__main__":
    p, h = write()
    print(p, h)
