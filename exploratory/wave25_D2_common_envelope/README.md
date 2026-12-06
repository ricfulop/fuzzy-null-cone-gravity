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

## Local launch policy

Director steer #668 supersedes the Mac load-average setting recorded in
the frozen design. For the tracked launch, explicitly select `--backend local`
and retain the two-thread cap. Admit the run when the priority queue
permits it, fewer than two runs are active, and the Mac reports both at
least 15% CPU idle (`top -l 1 -n 0`) and at least 25% memory free
(`memory_pressure`). Do not submit to Spark while the pause is in effect.
These pre-launch checks do not change the scientific gate or run command.
