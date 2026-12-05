# Common-envelope rejection-count benchmark

The frozen gate compares a calibrated one-window decision with an unknown-scale
alias and a two-window count rule. In the latter, comparing the counts
cancels the unknown scale in the sign of the expected difference, if the
same scale is shared across both windows. The scale still changes variance.
D5's conditional-draw result assumes the observation excludes rejection
counts. This benchmark uses a different observation.

Use Python 3.12 or later, whose standard library implements the binomial
count generator. The tracked entry point is `python3 -B reproduce.py`.
Run the preflight checks with
`python3 -B -m pytest -p no:cacheprovider -W error -v`.
The preflight exercises small fixtures. The frozen 40-row sweep is reserved
for a tracked run. Its printed rows and final payload use strict JSON.

The count generator simulates marginal accepted totals for independent
proposals. Budget labels describe each synthetic trial's nominal proposal
count. They do not measure CPU cost, Markov-chain effective sample size,
or physical Pfaffian evaluations.
