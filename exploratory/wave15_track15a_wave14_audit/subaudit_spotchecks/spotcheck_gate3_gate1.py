"""Lead spot-checks of the imported Gate 3 and Gate 1 sub-audit headlines.

Independent of both the audited Gate 3 code and the sub-audit code.  The
sub-audit's rational dual vectors are read as data only; this script rebuilds
main's raw Attack 1 R = 8 system with main's builder (blob checked against
main 35f67a9) and re-derives the dual conditions from main's own primal
convention (solve_islands_and_spectra._solve_clarabel_pure_np):

  sum_i w_i M_sc_i + sum_b (u M_0p + v M_4p + r M_04)
      = s v_pole + a v_a3 + t v_a3sq + g0 v_g0 + f0 v_f0,
  w >= 0, u v >= r^2 (u, v >= 0), g0 >= 0, f0 free, t = a^2 (fixed a) or t >= a^2 (relaxed),

so y separates when y.M_sc >= 0, [[y.M_0p, y.M_04/2], [y.M_04/2, y.M_4p]] PSD,
y.v_g0 <= 0, y.v_f0 = 0 and the right side pairs negatively for every admitted (a, t).

Also re-derives nu_l, Gamma = 4C/S and the calibrated area RMS from their
defining formulas.  Usage:
    python3 spotcheck_gate3_gate1.py <gate3 sub-audit folder>
Writes spotcheck_results.json next to this file.
"""

import json
import math
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
REPO = Path(subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True,
                           text=True, check=True).stdout.strip())
BUILDER = REPO / "exploratory" / "nonstring_4d_graviton" / "attack1_extremal_spectrum"
MAIN = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def blob(ref_path):
    return subprocess.run(["git", "-C", str(REPO), "rev-parse", ref_path], capture_output=True, text=True,
                          check=True).stdout.strip()


# ----------------------------------------------------------------------------- corner spectrum
def nu(l, dps=50):
    mp.mp.dps = dps
    D = (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
    return mp.sqrt(mp.mpf(D * D) / (6 * (l - 1) * l * l * (l + 1) ** 2 * (l + 2))) / mp.pi


def spectrum_checks(lmax=20000):
    mp.mp.dps = 50
    nu_inf = 8 / (mp.sqrt(6) * mp.pi)
    vals = [nu(l) for l in range(2, lmax + 1)]
    decreasing = all(vals[i + 1] < vals[i] for i in range(len(vals) - 1))
    first_below = {}
    for floor in ("1.0396", "1.039596"):
        f = mp.mpf(floor)
        first_below[floor] = next((l for l, v in zip(range(2, lmax + 1), vals) if v < f), None)
    return {
        "nu_2": mp.nstr(vals[0], 20),
        "nu_2_closed_form_105_over_sqrt864_pi": mp.nstr(105 / (mp.sqrt(864) * mp.pi), 20),
        "nu_inf_8_over_sqrt6_pi": mp.nstr(nu_inf, 20),
        "strictly_decreasing_l2_to_lmax": decreasing,
        "all_above_nu_inf": all(v > nu_inf for v in vals),
        "lmax": lmax,
        "first_l_below_floor": first_below,
        "upper_bound_1.1370578_excludes_l2": bool(mp.mpf("1.1370578") < vals[0]),
    }


def gamma_and_area_rms():
    mp.mp.dps = 40
    v = 8 / (mp.sqrt(6) * mp.pi)
    nbar = (v - 1) / 2
    eps = mp.log(1 + 1 / nbar)
    S = mp.log(1 + nbar) + nbar * eps
    C = nbar * (1 + nbar) * eps ** 2
    gamma = 4 * C / S
    l_p = mp.mpf("1.616255e-35")      # m (CODATA 2018)
    c = mp.mpf(299792458)
    mpc = mp.mpf("3.0856775814913673e22")
    rms = {f"H0_{h}": mp.nstr(mp.sqrt(gamma / (4 * mp.pi)) * l_p * (h * 1000 / mpc) / c, 10) for h in (67, 70, 73)}
    return {"S": mp.nstr(S, 12), "C": mp.nstr(C, 12), "Gamma": mp.nstr(gamma, 18), "area_rms": rms,
            "note": "dimensionless RMS sqrt(Gamma/(4 pi)) l_P H0/c of the flat-FLRW apparent-horizon area"}


# ----------------------------------------------------------------------------- Attack 1 R = 8 separators
def build():
    sys.path.insert(0, str(BUILDER))
    import exact_sum_rules_4d as esr
    return esr.build_context(mode=esr.MODE_COUPLED, R=8, p_max_f=0.995, p_ir_f=0.01, dps=60)


def check_separator(ctx, y_str, sign, fixed):
    y = [F(s) for s in y_str]
    dot = lambda row: sum((F.from_float(float(a)) * b for a, b in zip(row, y) if a != 0 and b != 0), F(0))
    f0 = dot(ctx["v_f0_f"])
    g0 = dot(ctx["v_g0_f"])
    pole = dot(ctx["v_pole_f"])
    ya, yt = dot(ctx["v_a3_f"]), dot(ctx["v_a3sq_f"])
    scal = [dot(r) for r in ctx["M_sc_raw"]]
    bad_block, min_diag, min_det = 0, None, None
    for r0, r4, r04 in zip(ctx["M_0p_raw"], ctx["M_4p_raw"], ctx["M_04_raw"]):
        u, v, off = dot(r0), dot(r4), dot(r04)
        det4 = 4 * u * v - off * off
        bad_block += (u < 0) or (v < 0) or (det4 < 0)
        min_diag = min(u, v) if min_diag is None else min(min_diag, u, v)
        min_det = det4 if min_det is None else min(min_det, det4)
    cone_ok = f0 == 0 and g0 <= 0 and min(scal) >= 0 and bad_block == 0
    out = {"n_scalar": len(scal), "n_block": len(ctx["M_0p_raw"]), "y_dot_v_f0_is_zero": f0 == 0,
           "y_dot_v_g0": float(g0), "min_scalar_pairing": float(min(scal)), "bad_blocks": bad_block,
           "min_block_diag": float(min_diag), "min_block_4det": float(min_det),
           "y_dot_v_a3": float(ya), "y_dot_v_a3sq": float(yt), "cone_conditions_exact": cone_ok}
    if fixed is not None:
        res = {}
        for label, a in (("a_decimal_481_over_160", F(481, 160)), ("a_binary64", F.from_float(3.00625))):
            val = sign * pole + a * ya + a * a * yt
            res[label] = {"rhs_pairing": float(val), "negative": val < 0}
        out["fixed_a"] = res
        out["extends_to_all_a_ge_fixed_and_t_ge_a2"] = bool(yt <= 0 and ya + 2 * F(481, 160) * yt <= 0)
        out["separates"] = cone_ok and all(r["negative"] for r in res.values())
    else:
        # max over t >= a^2 of sign*pole + a ya + t yt is finite only if yt < 0: value sign*pole - ya^2/(4 yt)
        worst = sign * pole - ya * ya / (4 * yt) if yt < 0 else None
        out["max_rhs_pairing_over_relaxed_coupling"] = None if worst is None else float(worst)
        out["separates"] = cone_ok and worst is not None and worst < 0
    return out


def main():
    sub = Path(sys.argv[1])
    t0 = time.time()
    res = {"spectrum": spectrum_checks(), "gamma_area": gamma_and_area_rms()}
    res["builder_blob"] = blob(f"HEAD:exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py")
    res["builder_blob_on_main"] = blob(f"{MAIN}:exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py")
    ctx = build()
    res["build_seconds"] = round(time.time() - t0, 1)
    res["system_shape"] = {"nvar": int(ctx["nvar"]), "scalars": len(ctx["M_sc_raw"]), "blocks": len(ctx["M_0p_raw"])}
    far = json.loads((sub / "farkas_results.json").read_text())
    res["separators"] = {
        "fixed_3.00625": check_separator(ctx, far["fixed_3.00625"]["rational_separator"], 1, 3.00625),
        "full_inverted": check_separator(ctx, far["full_inverted"]["rational_separator"], -1, None),
    }
    res["total_seconds"] = round(time.time() - t0, 1)
    (HERE / "spotcheck_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1)[:3000])


if __name__ == "__main__":
    main()
