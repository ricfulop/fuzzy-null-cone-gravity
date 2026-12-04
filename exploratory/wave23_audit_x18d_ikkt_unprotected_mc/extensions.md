# Extension allocation

The first Ω = 4.2 chunks show sizeable between-chain variation and require
more than 3,000 trajectories for the frozen 4% goal. Keep the same seeds,
kernel, and burn-in and extend those four chains in balanced 3,000-trajectory
chunks. At Ω = 8 extend the two non-(3) chains with the fixed kernel. Preserve
the irrep-start control at 3,000 unless it needs further precision. There is
no change to the frozen gate and no pooling of Ω = 8 starts.

An overflow in a small number of proposed Ω = 4.2 trajectories produced
nonfinite ΔH, which IEEE comparison already rejected. The sampler now rejects
these paths explicitly before the invalid arithmetic propagates. The uniform
draw still advances the RNG, and analysis verifies all flagged proposals were
rejected. A normalized numeric-row digest uses positive infinity for all
nonfinite ΔH diagnostics. The raw checkpoint hashes retain original bytes.
