"""Evaluate minimally coupled 4D heterotic light-spectrum contributions."""

import json

import numpy as np

from campaign import HERE, LAM, RESOLUTION, lower
from dispersion import moments
from genus1 import heterotic_light_counts, heterotic_linear_threshold_line, heterotic_tree_gauge_line
from spectral import Spectrum, matter_weight, forward_matter_trace


def spectrum_scan(visible_chirals):
    counts = {}
    for hidden in ("below_gap","D8_above_confinement","E8_above_confinement"):
        count = heterotic_light_counts(hidden,extra_chirals=0,visible_chirals=visible_chirals)
        spectrum = Spectrum(**count)
        mult = count["scalars"],count["weyl"],count["vectors"],count["gravitinos"]
        spin4 = sum(n*matter_weight(4,k) for k,n in enumerate(mult))
        finite_trace = sum(n*forward_matter_trace(k) for k,n in enumerate(mult[:3]))
        samples = {}
        for ref in (.0001,.0004):
            sys = lower(8,ref)[0]
            arc = moments(sys,LAM,spectrum,RESOLUTION,64)
            samples[str(ref)] = {"matter_arc":arc["matter"].tolist(),
                                 "matter_arc_inf_norm":float(np.max(np.abs(arc["matter"]))),
                                 "one_minus_rational_inf_norm":float(np.max(np.abs(arc["one_minus_rational"])))}
        counts[hidden] = {
            "spin_counts":count, "helicities_including_graviton":spectrum.matter_dofs+2,
            "supertrace_bose_minus_fermi":spectrum.bose_minus_fermi,
            "matter_J4_rho4_divided_by_lambda_s_squared":str(spin4),
            "forward_matter_trace_excluding_spin_three_halves":str(finite_trace),
            "samples":samples,
        }
    return counts


def main():
    out = {"scope":"minimal 4D cuts only, all listed modes treated as light and no bundle singlets",
           "lambda_diagnostic":LAM,
           "heterotic_published_visible_control":spectrum_scan(49),
           "heterotic_track15c_disputed_visible_control":spectrum_scan(51),
           "heterotic_tree_gauge_line":[heterotic_tree_gauge_line(v) for v in (.25,1,2.25,4,6)],
           "heterotic_track15c_illustrative_linear_only_line":[heterotic_linear_threshold_line(t)
                                                              for t in (1.01,1.15,1.35,1.5,1.7)],
           "finite_4D_analytic_thresholds":None}
    (HERE/"massless_thresholds.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
