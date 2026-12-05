# Wave 25 Link 2 phase-density control

The phase-quenched surrogate is the equal mixture of normals with means
$\pm\mu$ and common variance $v$. Its exact signed average phase is
$e^{-v/2}\cos\mu$. The cases include a signal near the Wave 24 pilot's
reported average phase, a much smaller signal, a near-cancellation case at
approximately $6\times10^{-6}$, and a negative non-Gaussian control.

For each window, solve the restricted tilted density's zero-mean condition
in the coordinate $u=(x-x_{\rm center})/\Delta$. Estimate the tilt via
numerical quadrature and via repeated independent restricted rejection
sampling. Reflection symmetry permits positive windows only. Reconstruct
with continuous piecewise-linear log density and with a fixed even quartic
log-density fit. The latter stresses fit bias on the mixture. Integrate
the reconstructed density against cosine and normalize by the reconstructed
mass. The exact Gaussian formula enters the scoring only. The union tail
bound is $\operatorname{erfc}(8/\sqrt{2})$ and contributes at most twice
that bound to the normalized moment.

The direct baseline generates one independent draw per restricted sampler
proposal, including rejected proposals. This is a matched-count comparison
and does not equate wall time or effective sample sizes for an IKKT chain.
The separately scored quadrature-slope result diagnoses reconstruction bias.
A method passes on a case if the two numerical-oracle relative errors and
fine-window sample RMSE meet the frozen error thresholds, and the fine-window
RMSE improves on direct averaging by the specified factor. Eight independent
replicates provide a descriptive RMSE for each case. A synthetic pass serves
as an implementation control. Physical IKKT transfer would also require
restricted-chain mixing, a justified phase coordinate and Fourier
reconstruction with an uncertainty bound. The surrogate uses IID restricted
samples from a readily evaluable log density.

The restricted-mean equation and the reason to test smoothing are described in
[Lucini et al., §2 and §3](https://www.alphaxiv.org/abs/1901.07602).

## Reproduction

Run `python3 -B reproduce.py` to verify the archived measurements against
the frozen gate and print the checked handoff. Run
`python3 -B reproduce.py --simulate` to regenerate synthetic measurement rows.
Use `python3 -B -m pytest -p no:cacheprovider -W error -v` to verify the
reconstruction, negative controls, and handoff. The original run and the
archive are linked in [the report](report.md).

## D5 phase block export

Run `python3 -B export_phase_blocks.py phase_block_fixture.json` to produce
the example [block export](phase_block_export.json). Each input block has
an ordered start, chain and block ID. Supply direct phase-quenched draws
(including Markov-chain repeats at the frozen measurement cadence), the
principal phase angle of each full Pfaffian weight in its declared basis
and sign convention, and radial membership for every draw. Use the same
predeclared bins and convention across blocks. Bins are half-open and retain
empty slots. Radial exclusions and phases outside the retained bins share a
single catch-all, so draws excluded by both rules contribute only once.

The output contains counts and additive real and imaginary unit-phase sums.
A later uncertainty analysis must supply simultaneous strictly positive
adjacent-bin mass-ratio intervals and bounds on the conditional cosines,
with a documented coverage argument. If any support is excluded, report
an upper bound on the catch-all mass in the same scale as the retained
mass bounds for D5's mass-box certificate. A catch-all count alone supplies
no such bound. The phase-quenched data must include excluded draws to
estimate the excluded mass empirically. If the chain was itself
support-truncated, a separate tail argument is needed.

The supplied fixture has six synthetic angles. The earlier density-of-states
benchmark retained estimator outputs. Its tilted samples cannot be pooled by
this exporter or recovered as raw per-bin block records.
