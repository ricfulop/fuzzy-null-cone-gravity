"""X-A4b-M1 P4: Dirac (and scalar) rows against the primary source BDS08 (arXiv:0812.4849v1).

Transcribed from the PDF (read 2026-12-04):
  Eq. (1.6), p. 3:  L_spin^(DH) = 1/(180 (4 pi)^2 m^2) (5 R F^2 - 26 R_mn F^ma F^n_a + 2 R_mnab F^mn F^ab
                                                       + 24 (nabla_a F^am)^2), e absorbed into F.
  Eq. (5.5), p. 20: L_scal^(DH) = e^2/(16 pi^2 m^2) [ (1/12)(xibar + 1/12) R F^2 - (1/90) R_mn F^ma F^n_a
                                                    - (1/180) R_mnab F^mn F^ab + (1/60)(nabla_a F^am)^2 ],
                    xibar = xi - 1/4 (Eq. 2.20).
  Conventions (App. A, p. 23): signature (-,+,+,+); [nabla_m, nabla_n] V^l = R_mn^l_r V^r; R > 0 on spheres;
  tree level Gamma = -int (1/4) F^2 (footnote 2, p. 6), so their L carries the global sign of -S_E.
Basis map to the P5 engine (Vassilevich R^V): R^BDS_ijkl = -R^V_ijkl, so R_mnab F F (BDS) = RiemFF_std and the
Ricci and scalar curvatures agree. Prediction: BDS08 = -(P5 engine L) term by term, for both spinor and scalar.
"""
import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = ("RF2", "RicFF", "RiemFF", "divF2")


def bds08_alpha_over_pi_m2():
    xi = sp.Symbol("xi")
    # e^2/(180 (4 pi)^2 m^2) = alpha/(720 pi m^2)
    spin = [sp.Rational(c, 720) for c in (5, -26, 2, 24)]
    # e^2/(16 pi^2 m^2) = alpha/(4 pi m^2)
    scal = [sp.Rational(1, 4) * c for c in (sp.Rational(1, 12) * (xi - sp.Rational(1, 4) + sp.Rational(1, 12)),
                                          sp.Rational(-1, 90), sp.Rational(-1, 180), sp.Rational(1, 60))]
    return dict(zip(KEYS, spin)), dict(zip(KEYS, (sp.expand(x) for x in scal)))


def run(spin_override=None):
    def bad(x):
        raise ValueError(x)
    with open(os.path.join(HERE, "p5_a6_results.json")) as fh:
        p5 = json.loads(fh.read(), parse_constant=bad)["L_alpha_over_pi_m2"]
    spin, scal = bds08_alpha_over_pi_m2()
    if spin_override:
        spin.update(spin_override)
    eng_d = {k: sp.sympify(p5["dirac"][k]) for k in KEYS}
    eng_s = {k: sp.sympify(p5["complex_scalar_xi"][k]) for k in KEYS}
    eng_w = {k: sp.sympify(p5["w_boson_Rxi1"][k]) for k in KEYS}
    out = {
        "bds08_spinor_alpha_over_pi_m2": {k: str(v) for k, v in spin.items()},
        "bds08_scalar_alpha_over_pi_m2": {k: str(v) for k, v in scal.items()},
        "spinor_equals_minus_engine": {k: sp.expand(spin[k] + eng_d[k]) == 0 for k in KEYS},
        "scalar_equals_minus_engine": {k: sp.expand(scal[k] + eng_s[k]) == 0 for k in KEYS},
        "magnitudes_and_relative_signs_agree": None,
        "global_sign": "convention: BDS08 uses signature (-+++) with tree L = -F^2/4, i.e. the sign of -S_E; the "
                       "target and the P5 engine report the S_E density (equivalently (+---) Lorentzian, the DH80 "
                       "convention). Not a mismatch.",
        "w_in_bds08_sign": {k: str(sp.expand(-eng_w[k])) for k in KEYS},
    }
    out["magnitudes_and_relative_signs_agree"] = (all(out["spinor_equals_minus_engine"].values())
                                                  and all(out["scalar_equals_minus_engine"].values()))
    out["grade"] = "VERIFIED_PASS" if out["magnitudes_and_relative_signs_agree"] else "MAJOR_DEFECT"
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
