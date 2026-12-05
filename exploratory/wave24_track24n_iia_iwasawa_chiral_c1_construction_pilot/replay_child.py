"""Child process for the 24L replays: P5 (DGKT T6/Z3^2 control) and N3 (CFI section 6.2 spin-2 negative).

It imports the verbatim 24L modules from replay24l/ (with their own common.py), so it must run as
`python -I -B replay_child.py <p5|n3> <dps>`; it prints one strict-JSON object on stdout.
"""
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path = [os.path.join(HERE, "replay24l")] + [p for p in sys.path if os.path.abspath(p or ".") != HERE]

import mpmath as mp  # noqa: E402
import common as common24l  # noqa: E402,F401  (24L thread caps)
import controls  # noqa: E402
import geometry  # noqa: E402
import sugra  # noqa: E402
import vacuum  # noqa: E402

assert os.path.dirname(os.path.abspath(common24l.__file__)) == os.path.join(HERE, "replay24l")


def s(x, n=40):
    return mp.nstr(x, n)


def p5(dps):
    r = controls.p1_dgkt_rigid(dps=dps)
    return {"source": "replay24l/controls.py p1_dgkt_rigid (verbatim 24L)", "dps": dps,
            "fterm_max_abs": float(r["fterm_max_abs"]), "max_dev_from_expected": float(r["max_dev_from_expected"]),
            "route_agreement": float(r["route_agreement"]), "bf_ok": bool(r["bf_ok"]),
            "n_massless": int(r["n_massless"]), "expected": [int(x) for x in r["expected"]],
            "m2L2_direct": [s(x) for x in r["m2L2_direct"]], "m2L2_fermion": [s(x) for x in r["m2L2_fermion"]],
            "min_m2L2": s(min(r["m2L2_direct"]), 30),
            "vol_exponent": s(r["vol_exponent"], 25), "e_minus_phi_exponent": s(r["e_minus_phi_exponent"], 25)}


def n3(dps, h=8):
    mp.mp.dps = dps
    fl, lam0, adm, allr = vacuum.admissible_roots(h, dps=dps)
    lam = adm[0]
    fl, phi, P = vacuum.point_numeric(h, lam, dps=dps)
    model = sugra.Model(vacuum.FIELDS, [1] * 7, vacuum.W_cfi(fl))
    F = max(abs(x) for x in model.fterms(phi))
    V0 = model.V(phi)
    t = P["t"]
    VR = geometry.v_omega_real(fl, P["s"], [P["u"]] * 3, [t] * 3)
    tau = 2 * mp.sqrt(3)
    R6hat = mp.mpf(640) / (t * tau)
    mu1 = mp.mpf(192) / (t * tau)
    route_VR = 6 * (mu1 / R6hat) * abs(VR) / abs(V0)
    route_60lam = 60 * lam / (16 * lam + P["lam0"] - 1)
    kk = geometry.kk_geometry()
    return {"source": "replay24l vacuum.py, geometry.py, sugra.py (verbatim 24L) with the checks.py kk_and_control "
                      "formula m^2 L^2 = 6 (mu1^2/R6) |V_R|/|V0|", "dps": dps, "h": h,
            "n_admissible_roots": len(adm), "lam": s(lam), "lam0": s(P["lam0"]), "t": s(t),
            "fterm_max_abs": float(F), "V0": s(V0), "V_R": s(VR),
            "m2L2_spin2_route_VR": s(route_VR), "m2L2_spin2_route_60lam": s(route_60lam),
            "m2L2_spin2": float(route_VR), "route_agreement": float(abs(route_VR - route_60lam)),
            "mu1sq_over_R6": kk["mu1sq_over_R6"], "R6_hat_times_t_tau": kk["R6_hat_times_t_tau"],
            "mu1sq_hat_times_t_tau": kk["mu1sq_hat_times_t_tau"],
            "hard_coded_640_192_agree_with_kk_geometry": (kk["mu1sq_hat_times_t_tau"] == "192"
                                                         and kk["R6_hat_times_t_tau"] == "640"),
            "casimir_formula_matches_all_blocks": all(b["casimir_formula_matches"] for b in kk["laplacian_blocks"])}


if __name__ == "__main__":
    which, dps = sys.argv[1], int(sys.argv[2])
    out = {"p5": p5, "n3": n3}[which](dps)
    sys.stdout.write(json.dumps(out, allow_nan=False))
