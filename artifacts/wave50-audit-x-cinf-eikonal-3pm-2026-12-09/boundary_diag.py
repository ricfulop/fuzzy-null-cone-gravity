"""W50-XCINF-EIKONAL follow-up diagnostic for the Probe 2(c) boundary records (local, post-verdict).

The Spark boundary payload shows that at alpha = 2.5 the gap between the two second-order one-sided slopes
stops shrinking below h ~ 1e-4. This script locates that gap (mass, impact point, channel) and repeats the
same measurement with finer W49 kernel quadratures (momentum order 128 -> 256, spectral order 16 -> 32),
so a quadrature artefact can be told apart from a property of the phase. It uses the Spark probe's own
replica of W49's phase pipeline. It does not feed the frozen verdict.

Usage: python boundary_diag.py          (writes results/boundary_diag.json)
       python boundary_diag.py --check  (recomputes and byte-compares)
"""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import spark_probe as P  # noqa: E402

OUT = HERE / "results" / "boundary_diag.json"
ALPHAS = (1.0, 2.5, 25.0, 32.0)
STEPS = (1e-4, 5e-5, 2.5e-5, 1.25e-5)
RULES = ((128, 16), (128, 32), (256, 32))


def measure(alpha, order, spectral_order):
    _, _, E2, _ = P._mods()
    eta = P.dense_eta(116)
    names = list(E2.CHANNELS) + list(E2.PAIRS)
    fac = sorted({1.0} | {1.0 + k * h for h in STEPS for k in (-2.0, -1.0, 1.0, 2.0)})
    parts = dict(zip(fac, P._kernels(alpha, fac, order=order, spectral_order=spectral_order)))
    out = []
    for h in STEPS:
        best = {"h": h, "gap2": 0.0}
        for mass in E2.ALL_MASSES:
            e = mass * math.sqrt(alpha)
            b = E2.radius(e) * eta
            ph = {f: E2.phases(alpha * f * f, mass, b, integrands=parts[f]).real
                  for f in (1.0 - 2 * h, 1.0 - h, 1.0, 1.0 + h, 1.0 + 2 * h)}
            c = ph[1.0]
            ls2 = (3.0 * c - 4.0 * ph[1.0 - h] + ph[1.0 - 2.0 * h]) / (2.0 * h * e)
            rs2 = (-3.0 * c + 4.0 * ph[1.0 + h] - ph[1.0 + 2.0 * h]) / (2.0 * h * e)
            sc2 = np.maximum(1.0, np.maximum(np.abs(ls2), np.abs(rs2)))
            gap = np.abs(ls2 - rs2) / sc2
            i, j = np.unravel_index(int(np.argmax(gap)), gap.shape)
            # rounding scale of the second-order one-sided slopes: 8 EPS |phase| / (2 h e), scaled the same way
            rnd = 8.0 * P.EPS * np.max(np.abs([ph[f] for f in ph]), axis=0) / (2.0 * h * e) / sc2
            if gap[i, j] > best["gap2"]:
                best = {"h": h, "gap2": float(gap[i, j]), "mass": float(mass), "b_over_rs": float(eta[i]),
                        "channel": names[j], "rounding_scale": float(rnd[i, j]),
                        "slope_left": float(ls2[i, j]), "slope_right": float(rs2[i, j])}
        out.append(best)
    return out


def main(check=False):
    P.init_worker()
    result = {
        "purpose": "Locate the alpha = 2.5 second-order slope-gap plateau and test it against finer W49 quadratures",
        "alphas": list(ALPHAS),
        "steps": list(STEPS),
        "rules": [{"order": o, "spectral_order": s} for o, s in RULES],
        "records": [{"alpha": a, "order": o, "spectral_order": s, "levels": measure(a, o, s)}
                    for a in ALPHAS for o, s in RULES],
    }
    text = json.dumps(result, indent=1, sort_keys=True, allow_nan=False) + "\n"
    if check:
        with open(OUT) as fh:
            ok = fh.read() == text
        print(json.dumps({"boundary_diag_reproduces": ok}))
        sys.exit(0 if ok else 1)
    OUT.write_text(text)
    for rec in result["records"]:
        print(rec["alpha"], rec["order"], rec["spectral_order"],
              [(lv["h"], f"{lv['gap2']:.3g}", lv.get("channel"), lv.get("mass"), lv.get("b_over_rs"),
                f"{lv.get('rounding_scale', 0.0):.2g}") for lv in rec["levels"]])


if __name__ == "__main__":
    main(check="--check" in sys.argv[1:])
