# D4 block uncertainty pilot

**OPEN — committed analysis plan.** The pilot checks whether phase reweighting of a connected quadrupole needs contiguous block deletion and whether a phase signal-to-noise diagnostic flags the weak-denominator case.

Each chain uses the four frozen states and redraws from stationarity at each reset. Any centered single-state observable has an autocorrelation of $(1-r)^k$ at lag $k$, for reset probability $r$. The sticky controls have integrated variance inflation $2/r-1=15$. The independent control has inflation 1. Compute interval coverage for the real and imaginary parts individually across all 512 replicates per case. Count undefined intervals as misses. Evaluate the phase HOLD diagnostic separately, without removing those cases from the coverage denominator. The exact target is the stationary complex-weight ratio using all four weighted moments. A small phase estimate is screened using the Euclidean norm of the real and imaginary jackknife errors.

The analysis stage covers three cases. Each contains 512 chains of length 8,192, evaluated at block sizes 1 and 128. Handoff JSON is printed to the run log with exact stationary targets and finite-sample counts. Run `python3 reproduce.py` to replay. The interval comparison and phase HOLD gate are fixed in [the design](design_gate.json), with synthetic PASS and HOLD reachable.

## Honest Open Limits

No sampled IKKT data, Pfaffian evaluations, or large-$N$ extrapolation are included. This bounded four-state control does not cover heavy-tailed observables, very slow mode switching or flow Jacobians. A synthetic pass would validate error reporting only for the tested regime, and the D4 graviton physics gate remains open.
