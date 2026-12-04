# Frozen Monte Carlo and audit grading

SU(3) exact phase-quenched HMC with fresh Gaussian momentum, randomized
velocity Verlet steps, and a Metropolis correction. Reweight with the Pfaffian
phase obtained by pivoted skew Schur elimination. Use the real weight for the
reflection-even trace and W1. For W2 use the real part of the full complex
product. Exclude the first 800 observations at Ω = 4.2. At Ω = 8 report the
whole transition history and use the same exclusion for start-conditioned means.

Ω = 4.2: blocks 3, 1, 3, 1, seeds 36201–36204, step 0.105,
14–28 integration steps. Ω = 8: blocks 3, 2, 1, seeds 36801–36803,
step 0.085, 10–22 integration steps. Start from irreducible fuzzy sphere,
2+1 embedded sphere, or near zero respectively. Run staged samples in chunks
of 3000 each. Report the 4.2 precision at ±1 standard error against 4% on
both traces and continue as needed, subject to the cap. Use up to 30000
trajectories per non-(3) start at 8 to look for crossings. Preserve checkpoint
rows and analyze non-(3) starts separately, with no post-hoc pooling into
the irreducible-start sample. Crossing proxy: all three normalized Casimir
eigenvalues exceed 1.2 for ≥20 consecutive measurements, the reverse crossing
requires ≥20 consecutive measurements outside. Report it as a radial marker.

Archive reanalysis: FFT Geyer initial monotone positive pairs on the linear
phase-ratio influence function per chain, equal-observation pooling within
sampler, 1/sigma² combination between samplers. Compare adjacent block
scales and delete-one-chain jackknife. Use D11's two-standard-error rule
for archived gate checks, and report combinations of independent errors for
replications. Independent gate incompatibility at 8 from a trapped start is
a mixing failure. A small conditional error is not a whole-ensemble test.

The route recommendation is KILL if all three protected checks are refuted
in equilibrated samples, PASS if none is refuted and all of the three
protected checks, the new 4.2 precision/compatibility and Ω = 8 start-
independence requirements are verified, and HOLD otherwise. This allows, for
example, PASS on a synthetic panel with all mandatory rows VERIFIED_PASS
and KILL on three equilibrium gate failures.
