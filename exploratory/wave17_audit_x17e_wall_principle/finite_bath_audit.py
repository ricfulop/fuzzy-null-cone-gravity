"""Audit X17E probe 5: the closed finite Lehmann bath of Track 17E.

Independent of 17E's digamma closed form: the windowed impedance
    Z_D(z) = (i Delta / pi) sum_j g(nu_j) [1/(z - nu_j) + 1/(z + nu_j)],
    nu_j = (j + 1/2) Delta, j = 0 .. 4194303, z = k + i eta,
is summed directly over all 4,194,304 positive lines (paired form 2z/(z^2 - nu^2)),
at 24 detunings per band per event, for the Ohmic target gamma and the Drude target
gamma W/(W - i k) with W = 0.1 and W = 1 (g(nu) = W^2/(W^2 + nu^2)).

Also checked: passivity (Re Z_D > 0 on the real axis of k, hence |R| < 1), the
recurrence arithmetic, the earlier sign-reversed revival at 2 pi/Delta, the
exponential window weight exp(-eta t) at the end of the accepted echo train,
and the unwindowed time-domain lattice factor x/sin(x), x = Delta t/2.
All results are numerical except the arithmetic identities.
"""

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = 1 / 8192
ETA = 1 / 4096
CUTOFF = 512
N_LINES = int(CUTOFF / STEP)
NU = (np.arange(N_LINES) + 0.5) * STEP
FAMILIES = {"Ohmic": None, "Drude_W0.1": 0.1, "Drude_W1": 1.0}
N_FREQ = 24


def direct_impedance(z, width):
    weight = 1.0 if width is None else width ** 2 / (width ** 2 + NU ** 2)
    terms = weight * (2 * z) / (z * z - NU * NU)
    return 1j * STEP / math.pi * np.sum(terms)


def target(k, width):
    return 1.0 if width is None else width / (width - 1j * k)


def evaluate():
    t17e = json.loads((HERE / "input" / "t17e_finite_bath_results.json").read_text())
    pars = t17e["parameters"]
    assert pars["step_M"] == STEP and pars["eta_M"] == ETA and pars["positive_transition_count"] == N_LINES
    out = {"parameters": {"step_M": STEP, "eta_M": ETA, "cutoff_M": CUTOFF, "lines": N_LINES,
                          "frequencies_per_band": N_FREQ}, "events": {}}
    for event, data in t17e["events"].items():
        lo, hi = data["band_Mdetuning_22"]
        ks = np.unique(np.concatenate([np.linspace(lo, hi, N_FREQ - 1), [0.0]]))
        fam_out = {}
        for name, width in FAMILIES.items():
            errs, min_re = [], math.inf
            for k in ks:
                Zd = direct_impedance(complex(k, ETA), width)
                errs.append(abs(Zd - target(k, width)) / abs(target(k, width)))
                min_re = min(min_re, Zd.real)
            bound = data["families"][name]["bound_relative"]["total"]
            fam_out[name] = {
                "direct_max_relative_error": float(max(errs)),
                "argmax_detuning": float(ks[int(np.argmax(errs))]),
                "t17e_bound": bound, "t17e_sampled_max": data["families"][name]["sampled_max_relative"],
                "within_bound": bool(max(errs) <= bound), "below_0p26_percent": bool(max(errs) < 0.0026),
                "min_Re_Z_windowed": float(min_re), "n_frequencies": int(len(ks)),
            }
        sec_per_M = data["recurrence_s"] / pars["recurrence_M"]
        t_end_M = data["train_end_s"] / sec_per_M
        x_end = STEP * t_end_M / 2
        out["events"][event] = {
            "families": fam_out,
            "sec_per_M": sec_per_M,
            "recurrence_M_4pi_over_Delta": 4 * math.pi / STEP,
            "recurrence_s_recomputed": 4 * math.pi / STEP * sec_per_M,
            "sign_reversed_revival_s_2pi_over_Delta": 2 * math.pi / STEP * sec_per_M,
            "train_end_M": t_end_M,
            "first_revival_over_train_end": 2 * math.pi / STEP * sec_per_M / data["train_end_s"],
            "window_weight_at_train_end": math.exp(-ETA * t_end_M),
            "unwindowed_lattice_factor_at_train_end_minus_1": x_end / math.sin(x_end) - 1,
        }
    # passivity on the real axis of k for one family and many k (positive weight -> Re Z_D > 0)
    ks = np.linspace(-3, 3, 61)
    out["passivity_min_Re_Z_Drude_W0p1_over_real_k"] = float(min(direct_impedance(complex(k, ETA), 0.1).real for k in ks))
    return out


if __name__ == "__main__":
    res = evaluate()
    (HERE / "finite_bath_audit_results.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
