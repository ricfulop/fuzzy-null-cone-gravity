"""High-spin stress and channel-specific tree saturation witnesses."""

import itertools

import numpy as np
from flint import arb, ctx
from scipy.optimize import brentq

from algebra import RHO
from scattering import DELTA, bounds, projections


def partial_wave_metrics(w):
    scalars = {"hh": w["hh"], "gg_even": w["gg"]+w["gg_flip"],
               "gg_odd": w["gg"]-w["gg_flip"]}
    scalars.update({key: w[key] for key in ("hg1", "hg3", "gg_opp") if key in w})
    checks = {key: (f.imag, f.imag-abs(f)**2, 2*f.imag-abs(f)**2)
              for key, f in scalars.items()}
    matrices = {"equal": [[w["hh"], w["hh_gg"]], [w["hh_gg"], scalars["gg_even"]]]}
    if "hh_opp" in w:
        matrices["opposite"] = [[w["gg_opp"],w["hh_gg_opp"]], [w["hh_gg_opp"],w["hh_opp"]]]
    for key, entries in matrices.items():
        f = np.array(entries)
        gram = f.conj().T@f
        checks[key] = tuple(np.linalg.eigvalsh(matrix)[0]
                            for matrix in (f.imag, f.imag-gram, 2*f.imag-gram))
    return checks


def first_level():
    """Arb evaluation of the negative high-J residue using Legendre Q recurrence."""
    ctx.prec = 192
    out = []
    for kind in ("b", "c"):
        lo = arb(bounds(kind, str)[0])
        for step in ("1e-7", "0.01"):
            s = lo+arb(step)
            a = 1+2*arb("1e-12")/s
            q = ((a+1)/(a-1)).log()/2
            p = a*q-1
            # Positive omitted factor is rho * pi * density(s) * s/(s-delta) / (32 pi).
            for j in range(2, 41):
                q,p = p, ((2*j-1)*a*p-(j-1)*q)/j
                if j >= 22 and j%2 == 0:
                    result = -(a*a-1)*p/a
                    assert result < 0
                    out.append({"kind": kind, "s": float(s), "j": j, "residue_projection": str(result)})
    return out


def high_spin():
    out = []
    for kind in ("b", "c"):
        lo = bounds(kind)[0]
        energies = [DELTA*(1-1e-6), DELTA*(1+1e-6), 4*DELTA*(1-1e-6), 4*DELTA*(1+1e-6),
                    .25,.75, 1.15, 1.5, 1.85, 2.3, 3.5, 5.5, 10.5, 25.5, 50.5, 100.5]
        energies += [n*lo+step for n,step in itertools.product(range(1,5), (-1e-7,1e-7,.01))]
        for s in sorted(energies):
            w = projections(s, kind, range(0, 41, 2), count=128, points=96)
            for j, wave in w.items():
                checks = partial_wave_metrics(wave)
                extrema = [min((value[k], key) for key, value in checks.items()) for k in range(3)]
                out.append({"kind": kind, "s": s, "j": j, "hh_im": wave["hh"].imag,
                            "min_im": extrema[0], "min_w44": extrema[1], "min_user": extrema[2]})
    witnesses = []
    literal = []
    for kind in ("b", "c"):
        for s, j in [(1e-12*(1+1e-6), 22), (25.5, 40), (100.5, 40), (100.5,20), (150.5,4)]:
            for angles,scales in [(128,96),(256,192),(384,288)]:
                wave = projections(s, kind, [j], count=angles, points=scales)[j]
                witnesses.append({"kind": kind, "s": s, "j": j, "angular_nodes_per_half": angles,
                                  "scale_nodes_per_panel": scales, "metrics": partial_wave_metrics(wave)})
        for s in (25.5, 100.5):
            low = projections(s, kind, range(0, 41, 2), count=144, points=96, original_rule=True)
            high = projections(s, kind, range(0, 41, 2), count=288, points=192, original_rule=True)
            for j in low:
                literal.append({"kind": kind, "s": s, "j": j,
                                "source_rule_96": partial_wave_metrics(low[j]),
                                "source_rule_192": partial_wave_metrics(high[j])})
    return {"tree_first_level": first_level(), "grid": out, "witness_convergence": witnesses,
            "incomplete_subtraction": literal}


def ceiling():
    rows = []
    for kind in ("b", "c"):
        threshold = bounds(kind)[0]
        for factor in (.64, .25, .01):
            # Positive-energy examples below threshold give zero absorption and
            # strictly positive |f|^2. The upper root is merely J=0 onset.
            s = threshold * factor
            w = projections(s, kind, [0], tree_only=True)[0]["hh"]
            rows.append({"kind": kind, "sample_s_over_MUV2": s, "s_over_MP2": s*RHO,
                         "f0_re": w.real, "unitarity": 2*w.imag-abs(w)**2})
        for coefficient in (1,2):
            for count, points in ((128,96),(256,192)):
                def margin(s):
                    f = projections(s, kind, [0], count=count, points=points, tree_only=True)[0]["hh"]
                    return coefficient*f.imag-abs(f)**2
                lower, upper = threshold+1e-8, threshold+.01
                root = brentq(margin, lower, upper, xtol=1e-14)
                rows.append({"kind": kind, "J": 0, "angular_nodes_per_half": count,
                             "scale_nodes_per_panel": points, "imag_multiplier": coefficient,
                             "onset_root_s_over_MUV2": root, "onset_root_s_over_MP2": root*RHO,
                             "root_residual": margin(root),
                             "root_bracket": [root-1e-10, root+1e-10],
                             "bracket_margins": [margin(root-1e-10), margin(root+1e-10)]})
    return rows
