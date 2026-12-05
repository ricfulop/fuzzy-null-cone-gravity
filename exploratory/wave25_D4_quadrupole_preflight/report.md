# Wave 25 D4: massless IKKT spin-2 quadrupole preflight

## Verdict

**HOLD for a physical propagation claim; VERIFIED_PASS for the exact synthetic isotropic-control identities.** This turn freezes a method preflight only. It launches no matrix-model run and makes no Link 2 PASS claim.

## Severity tally

- CRITICAL: 0
- MAJOR: 2 OPEN (the physical tensor insertion and the dynamical 3+1D coordinate map are undefined)
- MINOR: 0
- VERIFIED_PASS: 3 exact synthetic/algebraic control checks
- OPEN: audited full-phase observable data, momentum-space Ward validation, and real-time continuation

## Scope and provenance

The branch starts from the current `origin/main` baseline `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`. The target remains the real-Hermitian, Euclidean, D=10, unpolarized, massless full-phase IKKT model. Wave 24 Track 24I is an unaudited reference, and X24I is the owner of that audit; its sampling and sign estimates are not repeated here. <file path="artifacts/wave24-track24i-ikkt-unpolarized-reweighting-preflight-2026-12-04/design_gate.json" />

The lane applies the binding separation between finite-N polarized benchmarks and full-phase unpolarized IKKT, and the rule against treating limited checks as evidence of complete gravitational consistency. It also respects the distinct Euclidean massless model rather than interpreting polarized `Omega -> 0` behavior as that model. <file path="artifacts/wave24-briefs-2026-12-04/COMMON_ADDENDUM.md" />

## Exact global quadrupole and control

For three candidate matrix directions, define the global inertia tensor and its traceless part

$$T_{ij}=N^{-1}\operatorname{Tr}(X_i X_j),\qquad Q_{ij}=T_{ij}-\frac{1}{3}\delta_{ij}T_{kk}.$$

This is a five-component SO(3) symmetric-traceless observable. Under an isotropic ensemble its one-point mean vanishes, but its connected zero-momentum covariance can be strictly positive. That covariance is a susceptibility or shape diagnostic, not a propagator.

For the analytic control, set `d=N^2-1` and draw the `3d` real coefficients `x_ia` uniformly on the sphere of radius `R` in `R^(3d)`. With `T_ij=sum_a x_ia x_ja` and `q_ij=T_ij/R^2-delta_ij/3`, the sphere's fourth moment gives

$$\mathbb E[q_{ij}]=0,\qquad \mathbb E[q_{ij}q_{k\ell}]=\frac{2}{3(3d+2)}P^{(2)}_{ij,k\ell},$$

where

$$P^{(2)}_{ij,k\ell}=\tfrac12(\delta_{ik}\delta_{j\ell}+\delta_{i\ell}\delta_{jk})-\tfrac13\delta_{ij}\delta_{k\ell}.$$

Thus any orthonormal STF component basis has equal covariance `2/[3(3d+2)]`; for SU(2), SU(3), and SU(4), the coefficients are respectively `2/33`, `1/39`, and `2/141`. The Python control checks the exact projector trace (5), idempotence, and those rational coefficients. The pure-`Init` Lean file checks five explicit symmetric-traceless basis elements and the scaled projector action. These are finite algebraic controls only; they do not formalize the sphere integral or the IKKT measure. <file path="exploratory/wave25_D4_quadrupole_preflight/quadrupole_control.py" /> <file path="exploratory/wave25_D4_quadrupole_preflight/spin2_projector.lean" />

## Why the zero mode is a hard stop for propagation claims

The massless IKKT partition function is a zero-dimensional matrix integral. `Q_ij` contains no two-position separation, no nonzero momentum, and no transfer variable. A nonzero `E[Q Q]` therefore cannot determine a pole, residue, dispersion, or propagation speed. A nonzero one-point quadrupole would instead flag anisotropy and would require its own symmetry-breaking analysis.

Previous project work reported a finite spin-2 gap in a distinct 4D Mini-IKKT thermal matrix-quantum-mechanics setup. That result is useful as motivation for the gap/no-pole control, but its regulator, dimension, dynamics, and measure differ from the current target. <file path="exploratory/mini_ikkt_4d_bootstrap/report.md" lines="149-162" />

The literature also makes background dependence central: the one-loop emergent-gravity construction specifies an `M^{3,1} x K` brane background, while a fuzzy-`H^4` fluctuation analysis distinguishes propagating underlying modes from an auxiliary classical graviton in its setup. Neither is evidence that the full unpolarized ensemble produces such a background or propagator. [Steinacker et al., one-loop emergent gravity](https://arxiv.org/abs/2303.08012), [Steinacker, fuzzy-`H^4` fluctuations](https://arxiv.org/abs/1806.05907), [Steinacker, covariant quantum spacetime](https://arxiv.org/abs/1901.03522).

## Future gate, not run in this lane

The next observable campaign remains blocked until it freezes (1) an unregulated, dynamical 3+1D coordinate map; (2) a gauge-invariant tensor insertion including its ordering and normalization; and (3) a corresponding Ward-identity check. If those are established, the minimum candidate is a connected TT correlator on nonzero physical momentum shells with a held-out shell, scalar/vector leakage controls, independent full-phase uncertainty estimates, and N/window stability. A Euclidean pole candidate still needs a justified continuation before being called real-time propagation.

## Verification

- Exact-control tests are in `test_quadrupole_control.py`; the mutation checks change the serialized covariance normalization and the zero-mode propagation flag, and require validation to reject each drift. <file path="exploratory/wave25_D4_quadrupole_preflight/test_quadrupole_control.py" />
- Formal scope is limited to explicit STF basis symmetry, trace-freeness, and scaled-projector action; it does not prove completeness of an emergent spin-2 Hilbert space or a physical propagator. <file path="exploratory/wave25_D4_quadrupole_preflight/spin2_projector.lean" />
- The frozen machine-readable gate is at `design_gate.json`. <file path="exploratory/wave25_D4_quadrupole_preflight/design_gate.json" />
- Runs: `0`. Remote spend: `$0`. No paper folder is touched.

## Honest Open Limits

The control is synthetic, and no matrix-model samples were analyzed. The physical tensor operator and emergent coordinate map are unresolved. The 24I sign result remains unaudited, and its status cannot be upgraded by this lane. The previous Mini-IKKT finite-gap result is not transferable to massless full-phase IKKT. Even a later finite-N Euclidean pole candidate would not establish a continuum limit, real-time propagation, nonlinear gravitational degrees of freedom, or a complete quantum theory.
