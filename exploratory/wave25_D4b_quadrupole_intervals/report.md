# D4 block uncertainty precision follow-up

**OPEN — committed analysis plan.** This child follows the 512-replicate pilot, whose sticky-chain minimum marginal coverage passed the 90% gate narrowly. It uses a fresh seed and 4096 replicates to estimate the finite-simulation uncertainty of that gate while testing contiguous block deletion and the weak-denominator phase HOLD diagnostic.

Each chain uses the four frozen states and redraws from stationarity at each reset. Any centered single-state observable has an autocorrelation of $(1-r)^k$ at lag $k$, for reset probability $r$. The sticky controls have integrated variance inflation $2/r-1=15$. The independent control has inflation 1. Compute interval coverage for the real and imaginary parts individually across all 4096 replicates per case. Count undefined intervals as misses. Evaluate the phase HOLD diagnostic separately, without removing those cases from the coverage denominator. The exact target is the stationary complex-weight ratio using all four weighted moments. A small phase estimate is screened using the Euclidean norm of the real and imaginary jackknife errors.

The analysis stage covers three cases. Each contains 4096 chains of length 8,192, evaluated at block sizes 1 and 128. Handoff JSON is printed to the run log with exact stationary targets and finite-sample counts. Run `python3 reproduce.py` to replay. The interval comparison and phase HOLD gate are fixed in [the design](design_gate.json), with synthetic PASS and HOLD reachable.

## Honest Open Limits

No sampled IKKT data, Pfaffian evaluations, or large-$N$ extrapolation are included. This bounded four-state control does not cover heavy-tailed observables, very slow mode switching or flow Jacobians. A synthetic pass would validate error reporting only for the tested regime, and the D4 graviton physics gate remains open.
