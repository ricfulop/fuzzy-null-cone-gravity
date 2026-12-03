# Wave 17 Kerr echo handoff

**HOLD for a physically calibrated echo search.** The pinned 16E catalog can supply injection hypotheses and an exploratory bank for background trials. Its first-echo delays reproduce to about 3 ns at the two median remnant points. Its absolute phases and amplitudes use a specified flux-basis convention and a symmetric prompt source. Preserve those assumptions if reproducing the bank.

| Catalog rows | Epsilon values | Use |
|---|---|---|
| A Ohmic gamma = 0.1, 0.5, 2, 10 and B Drude gamma = 0.5 or 1, W = 0.1 or 1 | 1e-10, 1e-20, 1e-40, 1e-80 | 64 rows across both events with robust gain margins in the audited spin-2 channel. Eligible as conditional injection and exploratory search hypotheses. |
| C thermal-Ohmic gamma = 0.5 or 1 | Same four | 16 rows pass the sampled gain test at the two median spins. Keep separate as threshold-sensitive exploratory injections until the threshold, higher modes and canonical wall phase are checked. |
| A Ohmic gamma = 1 | Same four | 8 null-echo controls. |
| A Ohmic gamma = 0 and D sharp gap | Same four | 24 gain-flagged rows. Exclude from stationary echo hypotheses. Representative growing poles were found, and the gain flags alone do not count modes. |

The dimensionless wall radius offset epsilon is free. At epsilon = 1e-80 the near-horizon equatorial proper distances are about 3.5e-35 m and 5.5e-35 m using the source-frame mass medians. Epsilon = 1e-90 is an extrapolation in the sensitivity scan, outside the catalog and sub-Planckian for both remnant points. Treat the larger offsets as phenomenological wall locations too.

For a calibrated claim, specify the canonical spin-2 field and wall/source coupling, propagate the joint remnant posterior, and calibrate with near-merger injections, off-source backgrounds and trials over the bank. Include the phase and source freedom in that calibration. The published p-values do not reproduce for GW190519 (0.041 versus 0.151), so current evidence is inconclusive.

## Binding errata wording

**Non-uniqueness.** “KMS fixes detailed balance, and the Paper II occupation-budget projector and boost-sector preservation restrict kinematics. These inputs leave the normalized Kerr retarded wall response undetermined. For the specified diagonal, real wall model, exact dilatation covariance imposed on the impedance reduces it to one real nonnegative Ohmic coefficient per channel. Without that additional assumption, supply the normalized retarded response, including any allowed reactive terms, the coupled master field and the matching surface. The spectral weight alone suffices only when the counterterm and dispersion prescription are fixed. The causal-diamond projector is a Paper II regulator or bootstrap truncation.”

**M2, Boltzmann modulus.** “Exclude an exact full-real-axis amplitude reflectivity modulus exp(−|ω−mΩ_H|/(2T_H)) from the class of bounded, causal, passive walls, for every phase. Its weighted log modulus diverges. A finite-band Boltzmann fit is admissible only within a specified causal completion that changes the modulus outside the fitted band. The causal thermal-Ohmic wall is an alternative whose modulus differs by up to about 0.138 for gamma = 1.”

**M1, gapped wall.** “In the near-horizon single-channel cavity, any strictly positive dissipation gap reaching the superradiant side of corotation produces an open interval with round-trip gain greater than one. Gap-only walls therefore fail the uniform gain stability screen. Growing modes require the complex cavity condition 1−L(ω)=0 with Im ω>0 and depend on the round-trip phase and matching radius. Specific catalog examples have growing modes. Instability for every nonzero threshold at a fixed radius is unresolved. The Paper II budget projector does not derive such a Kerr-frequency gap.”
