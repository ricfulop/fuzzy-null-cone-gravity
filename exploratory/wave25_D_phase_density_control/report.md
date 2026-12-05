# Wave 25 D2 phase-density preflight

**HOLD.** Zero of eight case-method pairs pass the frozen sampled gate.
Seven of eight pass the numerical-oracle gate. The evidence is a local CPU
benchmark of Gaussian and translated-normal-mixture phase controls with an
analytic normalized Fourier moment.

The run used the gate committed at `8db5a2e` and the source at
`c7ae62cda55650d3e597e87eefd1b8aba2c3d595`. Run
`b1f3c364-da79-4501-ab71-309d1bd5a028` completed all eight combinations of
case and resolution. The first attempt
`0af48d27-dde9-41c3-841f-5ff5b58ce1a6` exhausted the rejection cap before
publishing any scientific measurement. Its replacement bounds the tilted
mixture directly, preserving its intended conditional distribution.
The handoff branch preserves the result-producing commit and replaces its
run-specific telemetry in the replay copy. The full dispatch instructions
arrived after launch. The archived package applies their deliverable checks.
No quarantined ancestor was detected. There was zero remote spend and no
push or pull request.

| Finding | Severity | Verdict and evidence |
|---|---|---|
| Fourier normalization and signs | VERIFIED_PASS | The analytic control is $e^{-v/2}\cos\mu$. The unit checks include a negative constant-density Fourier integral. |
| Deterministic slope reconstruction | VERIFIED_PASS | Seven of eight numerical-oracle gates pass at both widths. |
| Quartic smoothing on the translated mixture | MAJOR | HOLD. At fine resolution its numerical-oracle absolute relative error is 138.5%, compared with 0.154% for the piecewise reconstruction. Smooth reconstruction needs a misspecification check even with exact local roots. |
| Sampling at the smallest phase | MAJOR | HOLD. At phase $6.1442\times 10^{-6}$ and fine resolution, quartic smoothing reduces RMSE versus direct by 38.1-fold, yet its RMSE is 6.57 times the phase magnitude. Piecewise relative RMSE is $1.05\times 10^4$. |
| Transfer to IKKT | OPEN | Physical restricted-window mixing, phase convention, target sampling and certified phase or observable uncertainties remain open. |

The fine-window gate requires relative RMSE at most 25% and at least
a two-fold RMSE improvement over direct, with numerical-oracle error
within 5% at both resolutions. No result receives physical Link 2 credit.

For a later approved D2 attempt, require simultaneous same-scale bin-mass
intervals and a certified tail allowance for the D5 normalized phase gate.
A phase-only histogram cannot supply D4's quadrupole numerator. If joint
measurements are available, each window also needs conditional
observable-times-phase estimates with uncertainties and alignment to the
same mass normalization. Restricted chains would need independent starts
and evidence of within-window equilibration and between-window overlap.
These are conditions for a transfer test, and this package leaves the
audited SU(5) readiness decision to D1.

## Independent audit

The independent D2 audit at `91fb2df` reproduced the frozen HOLD
(7/8 numerical-oracle gates and 0/8 sampled gates). Closed-form restricted
Gaussian integrals and independent Fourier integration confirmed the
quartic sign reversal on the negative mixture. At window width 0.020,
the quartic estimate remained positive at 0.0046984, with exact target
−0.0122033. The independent negative-mixture estimates agreed with the
original signed quartic replay within 1.58 × 10⁻¹² at the frozen widths.
[Independent D2 audit](../wave25-X-D2-phase-density-audit-2026-12-04/report.md)

The audit also measured the fine strong-normal piecewise oracle's relative
error of 1.357 × 10⁻⁵, compared with 8.51 × 10⁻¹¹ when the exact Gaussian
slopes replace the finite bisection. Both clear the frozen oracle threshold.
The run remains pinned at `c7ae62c`. The follow-up audit confirmed closure
of D2A06 after `d94aa8e` added the configurable Spark load ceiling.
No Spark workload was used for this check.

## Honest Open Limits

Eight IID synthetic replications per setting give descriptive RMSEs.
Matching proposal counts does not establish a common wall-clock or
effective-sample budget. Gaussian controls favor the chosen polynomial
basis. The translated mixture
demonstrates a failure of that basis on one even non-Gaussian target.
The decision covers these frozen budgets and estimators. It does not
exclude density-of-states methods with other reconstructions or
variance-reduction strategies. No physical IKKT configurations, Pfaffians,
phase-unwrapping rules, or GPU scaling were measured. No Lean claim was made.
