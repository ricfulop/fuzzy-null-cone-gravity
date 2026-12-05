# E-BAO: BAO-only corridor for flat CPL dark energy, gate frozen before any grid

**Verdict at this commit: `OPEN_GATE_PENDING`.** The gate is frozen, with nine pre-grid amendments: A01–A04 from the cross-family audit #625, A05–A06 by the lane before the first calibration fit, A07 by the lane before the first G2b fit, and A08 and A09 by the lane before the first G2c fit. G0 (data pins), G1 (Planck sound-horizon anchor), G2a (BAO-only ΛCDM calibration) and G2b (BBN-calibrated ΛCDM) pass. G2c (w0waCDM calibration fit) and the map gates G3–G4 are pending. No (w0, wa) map has been computed, and no Σ bound is claimed.

## Question

Which points of flat CPL dark energy, (w0, wa), does DESI DR2 BAO alone allow at Δχ² ≤ 5.991 (2 dof, 95%) when a BBN prior is placed on ω_b? No supernova, CMB or Σ input enters. Is flat ΛCDM, (w0, wa) = (−1, 0), inside the region? The output is a corridor map. It is not a Σ bound.

## Frozen gate

| Gate | What it tests | Grade at freeze |
|---|---|---|
| G0 | sha256 of both DR2 files match the pins; 13 rows in the frozen layout; 13×13 covariance, symmetric, positive definite and finite | PASS |
| G1 | eq. (2) sound horizon at the Planck base within 1% of r_drag = 147.09 Mpc | PASS (147.209 Mpc, 0.081%) |
| G2a | flat ΛCDM, BAO-only: MAP reproduces Ω_m = 0.2975 ± 0.0086 and h r_d = 101.54 ± 0.73 Mpc within 0.5σ; Hessian σ ratios in [0.85, 1.15] | PASS |
| G2b | flat ΛCDM with the BBN prior: MAP reproduces Ω_m = 0.2977 ± 0.0086 and H0 = 68.51 ± 0.58 within 0.5σ | PASS |
| G2c | flat w0waCDM, BAO-only: Δχ²_MAP against ΛCDM inside [4.626, 5.049], the paper's 1.7σ band | PENDING |
| G3 | region recomputed at r_d × {0.99, 1.00, 1.01}; ΛCDM Δχ² invariant within 0.01 at 0.99 and 1.01; absorbing ΛCDM h inside [0.45, 0.95]; a membership change gives RD_SENSITIVE only if these checks pass | PENDING |
| G4 | continuous MLE agrees to 0.01 across 4 starts; all 72 boundary rays resolved to 0.005 | PENDING |

Pre-registered region rule: profile χ² over (Ω_m, h, ω_b), with the Gaussian BBN term on ω_b, and Δχ² measured from the minimum over the prior box. Threshold 5.991. Prior box w0 ∈ [−3, 1], wa ∈ [−3, 2], w0 + wa < 0. ΛCDM is inside iff its Δχ² ≤ 5.991.

## Pre-grid amendments

A01–A04 were made after the cross-family audit #625 (swarm board, on commit 44bb44b). A05 and A06 were made by the lane before the first calibration fit, A07 before the first G2b fit, and A08 and A09 before the first G2c fit. Each was made before the calibration fit it governs and before any grid run, and no result motivated any of them. Each amendment is recorded in `design_gate.json` (`amendments`) and `decisions.tsv`. The original freeze stays in history at 44bb44b.

- **A01, r_d bracket.** At Ω_r = 0, r_d depends on ω_bc = Ω_m h² − ω_ν, so h·r_d scales as h^0.54 at fixed Ω_m. The profile over h absorbs a constant bracket, and the inferred H0 moves by about +1.85% at 0.99 and −1.85% at 1.01. The earlier statement that h cannot absorb the bracket is withdrawn (D12 is superseded). The audit reports χ²_ΛCDM invariant to 12 digits at Ω_r = 0 and a Δχ²_ΛCDM shift of ±4.8×10⁻⁴ with Ω_r included. Those numbers come from the audit and are not reproduced in this repository; the G2 code will reproduce them. G3 now checks that invariance (tolerance 0.01) and that the absorbing h lies in [0.45, 0.95]. A broken invariance or h-box check is a G3 FAIL even when membership also changes. A membership change gives RD_SENSITIVE only when G3 passes.
- **A02, E(a)².** The formula uses dimensionless Ω_m, Ω_r and Ω_de, with Ω_de = 1 − Ω_m − Ω_r, so E(1)² = 1. With ω_m = Ω_m h² in the Ω_m slot, E(1)² is about 0.842 at Ω_m = 0.2975 and H0 = 68.51, not 1. The audit also flags a ~1.013 factor from the massive-neutrino term in the radiation density, with Δχ² ≈ 1.7×10⁻³. It is logged as a limit and not corrected.
- **A03, verdict guards.** Region flags must be booleans. Δχ² values must be finite, non-negative and agree with membership. A post-grid pass needs a region record, so GRID_PERMITTED no longer hides one. `rd_fit_mpc` rejects non-positive or non-finite inputs. `grade_g0` rejects a non-finite covariance. Each guard has a test in `test_gate.py`. The post-grid check is stricter than the audit's wording: a G3 or G4 pass without a region raises, not only when both pass.
- **A04, H0 text.** The 68.50 text value is in the Conclusions (Sec. IX, p. 33), not Sec. VI, per the audit. It is not re-read in this repository.
- **A05, BAO-only Ω_r.** G2a and G2c have no h in the parameter set (they sample h·r_d), but E(a) needs Ω_r ∝ 1/h². In those variants Ω_r is evaluated at h_fid = 0.6736 (Planck 2018 central value), so Ω_r ≈ 9.2×10⁻⁵. Made before the first calibration fit. Its effect is reported with the G2a result.
- **A06, G2a solver checks.** Made before the first G2a fit. The frozen G2a rules are unchanged. A G2a grade also needs every Nelder–Mead start converged within 0.001 fitted σ of the MAP, a finite-difference Newton step from the MAP below 0.001 fitted σ, and σ stable to 1e-4 relative at doubled Hessian steps. A failed check grades G2a FAIL. These guard the solver and add no physics threshold.
- **A07, G2b solver checks.** Made after the G2a fit and before any G2b fit, mirroring A06. It changes no G2a value or rule. The G2b rule is unchanged: the MAP of (Ω_m, H0 = 100 h) lies within 0.5σ of its targets. The frozen Nelder–Mead starts are in (Ω_m, h, ω_b), with the BBN term ((ω_b − 0.02218)/0.00055)². A G2b grade also needs every start to report success and lie within 0.001 fitted σ of the MAP; a Newton step below 0.001 fitted σ, with the stored gradient consistent with it to 1e-9 relative; σ stable to 1e-4 at doubled steps; each start's χ² within 1e-6 of the MAP χ²; and a symmetric, positive-definite Hessian. The gradient and starts χ² checks close what a non-gating note on #1478 found unchecked in G2a. Because `design_gate.json` is an input of the G2a record, G2a is regenerated from the same code after this amendment, and its fit numbers and grade are checked to be unchanged.
- **A08, G2c solver checks.** Made after the G2b fit and before any G2c fit, mirroring A07 for the four-parameter w0waCDM fit. The frozen G2c rule is unchanged: Δχ²_MAP against the BAO-only ΛCDM MAP lies in the sigma window, [4.626, 5.049] for 2 dof. The reference is the χ²_min of the G2a record, at the same Ω_r at h_fid. LCDM, (w0, wa) = (−1, 0), lies inside the prior box, so the reference is nested, and a negative Δχ² means the search did not reach the global minimum. The frozen starts are in (Ω_m, P, w0, wa), all inside the box with w0 + wa < 0. A G2c grade also needs the A07-style checks (i) to (v) for four parameters. Because `design_gate.json` is an input of both calibration records, G2a and G2b are regenerated from the same code after this amendment, and their fit numbers and grades are checked to be unchanged.
- **A09, scale-free covariance guard (G2a and G2b).** Made after the G2a and G2b fits and before any G2c fit, after board finding #1887. An absolute tolerance on Cov − 2 H⁻¹ accepted a variance-ratio error of 5 × 10⁸ (H = diag(1, 1, 10²¹), Cov = diag(2, 2, 10⁻¹²)). The rule is unchanged: Cov = 2 H⁻¹, with H positive definite. The check is now the full 2-norm of 0.5 Lᵀ Cov L − I, which must be at most 10⁻⁹, with H = L Lᵀ and no inverse of H. That residual is dimensionless and invariant under diagonal rescaling of the parameters. The archived residuals are 6.8 × 10⁻¹⁶ (G2a) and 4.4 × 10⁻¹⁶ (G2b), and the #1887 fixture gives 5.0 × 10⁸. Overflow and invalid operations are refused, not warned, and a non-finite Newton reference is refused. No G2a or G2b fit number, check value or grade changes; both records are re-bound from the same code.

## Verdict classes

| Class | Meaning |
|---|---|
| STOP_DATA_PIN | G0 fails. No physics output. |
| STOP_CALIBRATION | G1 or a G2 calibration fails. No region claim. |
| OPEN_GATE_PENDING | A pre-grid gate is not yet evaluated, or a post-grid gate is pending when a region exists. |
| GRID_UNRESOLVED | G3 or G4 fails. No region claim. |
| GRID_PERMITTED | Pre-grid gates pass, G3 and G4 are pending, and no region is supplied. A G3 or G4 pass without a region raises. |
| RD_SENSITIVE | ΛCDM membership differs across the r_d bracket. |
| REGION_TOUCHES_PRIOR_BOX | The region reaches a box edge or the w0 + wa = 0 line. Reported as truncated and prior-dependent. |
| LCDM_INSIDE_95 | Region closed inside the box, with ΛCDM inside. |
| LCDM_OUTSIDE_95 | Region closed inside the box, with ΛCDM outside. |

## Pre-grid evidence

- **G0.** DR2 mean: sha256 `9ac154ab…0585`, 13 rows. Covariance: sha256 `252a1432…e509`, 13×13, symmetric, Cholesky succeeds. Both hashes equal the pins and the hashes recorded in the wave17 (17F) and wave19 (19F) data manifests.
- **G1.** eq. (2) at ω_b = 0.02237, ω_bc = 0.02237 + 0.1200 = 0.14237, N_eff = 3.046 gives r_d = 147.209 Mpc. The difference from 147.09 ± 0.26 Mpc is 0.12 Mpc, or 0.081%, inside the 1% tolerance. This checks the sound-horizon fit on the BBN path only. It does not test the BAO likelihood.
- **G2c window.** Using the two-sided coverage convention of the paper (eq. 22), the 1.7σ preference with its ±0.05 rounding (N in [1.65, 1.75)) maps to Δχ² in [4.626, 5.049] for 2 dof.
- **G2a, BAO-only ΛCDM: PASS.** Free (Ω_m, P = h r_d) on the 13-point Gaussian, with Ω_r at h_fid = 0.6736 (A05). MAP Ω_m = 0.297136 ± 0.008616, against the target 0.2975 ± 0.0086 (0.04σ away). MAP P = 101.5491 ± 0.7359 Mpc, against 101.54 ± 0.73 (0.01σ away). σ ratios 1.0018 and 1.0081, inside [0.85, 1.15]. Correlation −0.9241, against the paper's −0.92. χ²_min = 10.284 for 11 dof. A06 solver checks, all passing: the four Nelder–Mead starts converge to the same point within 1e-8; the Newton step from the MAP is about 1e-7 σ; σ changes by under 2e-6 relative at doubled Hessian steps. Reproduce with `calibrate_g2.py`, which writes `calibration_status.json`. `verdict.py` regrades that record from its stored numbers and refuses it when the input hashes are stale or the grade disagrees with the numbers.
- **G2a sensitivity (reported, not gated).** With Ω_r = 0, Ω_m = 0.297462 and P = 101.5398 Mpc, which are 0.04σ and 0.01σ from the fiducial. These agree with the Ω_m = 0.29746 and P = 101.540 in the cross-family pre-check of audit #625 (swarm board). With h = 0.60 and h = 0.75, the MAP moves by under 0.01σ in both parameters, so the A05 choice of h_fid does not affect G2a.
- **G2b, BBN-calibrated ΛCDM: PASS.** Free (Ω_m, h, ω_b) on the 13-point Gaussian, with the BBN term on ω_b, h·r_d = h·rd_fit(ω_b, Ω_m h² − ω_ν, N_eff) at r_d bracket factor 1.00, and Ω_r at the sampled h (A07). MAP Ω_m = 0.297147 ± 0.008616, against 0.2977 ± 0.0086 (0.06σ away). MAP H0 = 68.4976 ± 0.5416, against 68.51 ± 0.58 (0.02σ away). The fitted σ(H0) is reported, not gated. χ²_min = 10.284 for 13 points and 3 parameters, and the BBN term is about 6×10⁻⁹ at the MAP. The A07 checks pass with margin. Every start converges within 10⁻⁶ fitted σ of the MAP (threshold 10⁻³). The Newton step is about 2×10⁻¹⁰ (threshold 10⁻³ σ). σ changes by under 3×10⁻⁸ relative at doubled Hessian steps (threshold 10⁻⁴). Each start's χ² lies within 10⁻¹³ of the MAP χ² (threshold 10⁻⁶). The Hessian is symmetric, with eigenvalues 2.7×10⁴, 6.8×10⁴ and 1.6×10⁷. ω_b sits at the BBN prior mean, and its fitted σ equals the prior σ to 1.5×10⁻⁶ relative, because BAO does not constrain it (Honest Open Limits, 15). Reproduce with `calibrate_g2b.py`, which writes `calibration_g2b_status.json`. `verdict.py` regrades that record from its stored numbers and refuses it when the input hashes are stale or the grade disagrees with the numbers.
- **Record guards after audit #1069.** The cross-family audit of `e0aaafa` found that the grader accepted a truncated start list, moved start coordinates, a changed Hessian step, an Ω_r that is not the A05 value, a negative χ²_min, and a covariance that disagrees with its own sigmas, correlation or Hessian. Six named guards now grade a record with any of these defects FAIL, and a bool or a malformed field raises. Each mutation has a test in `test_gate.py` that fails exactly its named guard. The fit numbers are unchanged, and G2a stays PASS. No frozen rule, threshold or A06 check changed. `design_gate.json` and `decisions.tsv` are unchanged, because the change only refuses records the solver could not have produced.
- **Positive definiteness after audits #1328 and #1491.** A fixture with correlation 1.1, the archived sigmas and H = 2 Cov⁻¹ passed the sigma and correlation guard and the 2 H⁻¹ equality, though Cov and H were indefinite (det(Cov) < 0, a negative Hessian eigenvalue). The grader now also requires every Hessian eigenvalue to be positive, as `calibrate_g2.py` does, and Cov to have a Cholesky factor. The check keeps its name, so the stored checks, the G2a grade and `calibration_status.json` are unchanged. Two tests in `test_gate.py` cover the refusal and a correlated positive-definite case. `design_gate.json` and `decisions.tsv` are unchanged, because the change only refuses records the solver could not have produced.
- Machine records: `calibration_status.json` (G2a, written by `calibrate_g2.py`), `calibration_g2b_status.json` (G2b, written by `calibrate_g2b.py`) and `gate_status.json` (written by `verdict.py`).

## Source notes

- arXiv:2503.14738 (DESI DR2 BAO). eq. (2): r_d fit. eq. (14): BBN prior. eq. (17): BAO-only ΛCDM, with r = −0.92. Table V: DESI+BBN ΛCDM row. eq. (19): H0. Sec. V: Σ = 0.06 eV when not varied; the profile and MAP conventions. Sec. IX (Conclusions, p. 33, per audit #625): the text value H0 = 68.50. Sec. VII: priors and constraint; BAO-only w0 = −0.48 (+0.35/−0.17) and w_a < −1.34 at 68%; the 1.7σ preference; the statement that BAO-only posteriors are cut off by the prior; the statement that w_a = 0 is not excluded at 95%.
- arXiv:1807.06209 (Planck 2018 VI). Base ΛCDM, TT,TE,EE+lowE+lensing: r_drag = 147.09 ± 0.26 Mpc.
- DR2 BAO data: CobayaSampler `bao_data` at commit `b7b8a36e`, `desi_bao_dr2/`, Gaussian ALL_GCcomb mean and covariance. Copies are in `data/`.

## Honest Open Limits

1. **The likelihood is not DESI's chain.** The 13-point Gaussian BAO file replaces DESI's MCMC. G2 tests whether our implementation reproduces DESI's published ΛCDM and w0waCDM numbers. It does not reproduce DESI's chains.
2. **The BAO-only w0wa posterior is prior-dependent.** The paper says its posteriors are cut off by the prior box. The Δχ² region is a likelihood statement, but its extent can be set by the box. The touch flags report contact with the edges, and a region touching an edge is not presented as closed.
3. **N_eff is fixed at 3.044.** The DESI BBN prior is quoted at fixed N_eff (eq. 14). The paper quotes 0.02196 ± 0.00063 with N_eff free. That variant is not in this gate.
4. **r_d comes from the eq. (2) fit, not from a Boltzmann code.** A constant fractional r_d bias is absorbed by h at fixed Ω_m (A01): h·r_d scales as h^0.54, so the H0 inferred from the profile moves by about +1.85% at 0.99 and −1.85% at 1.01. The (w0, wa) region is unchanged unless the absorbing h leaves the box. G3 checks that invariance and the h margin. The Planck anchor (G1) checks consistency only at the Planck point, to 1%.
5. **Σ is fixed at 0.06 eV.** That is DESI's default when Σ is not varied. The NuFIT floors are sensitivities only. They shift ω_ν by 1.3 × 10⁻⁵ (normal ordering) and 4.2 × 10⁻⁴ (inverted), so the effect on BAO is expected to be small. No Σ bound is produced, and the Σ table is not changed.
6. **Flat CPL only.** No supernovae, CMB, DR3 or Lyα full-shape information enters. The region says nothing about other dark-energy parametrizations or about the physics of dark energy.
7. **Wilks is an approximation.** Δχ² ≤ 5.991 for 2 dof assumes a regular likelihood near the boundary. Near the prior edges this may fail, which is why contact with the edges is flagged separately.
8. **H0 has two values in the DESI paper.** Eq. (19) and Table V give 68.51 ± 0.58. The text value 68.50 is in the Conclusions (Sec. IX, p. 33, per audit #625; A04), not Sec. VI. The 0.5σ tolerance in G2b covers both. The text location is not re-read in this repository.
9. **Scope of the claim.** Nothing here claims evidence for or against evolving dark energy. The paper's statement that w_a = 0 is not excluded at 95% for BAO-only data is a prediction that the map will be checked against (G2c and the map), not an input.
10. **Post-grid exports are fixed in advance.** A region record must report LCDM membership and Δχ² at each r_d factor, and the touch flag as a boolean. The verdict refuses records that break this (A03): non-bool flags, and Δχ² that is missing, non-finite, negative or inconsistent with membership. h and H0 at each factor are reported, not gated.
11. **Radiation term double count.** The radiation term (1 + 0.2271 N_eff) counts neutrino energy that ω_ν also enters through Ω_m. The audit reports a ~1.013 factor and Δχ² ≈ 1.7×10⁻³ from this. It is logged, not corrected in this gate.
12. **G2a checks the likelihood implementation, not DESI's chain.** The fit uses the Gaussian 13-point file. The MAP lies within 0.05σ of the paper's BAO-only ΛCDM values, and the σ ratios are within 1% of 1, but this is one calibration point. It does not test the shape of DESI's posterior.
13. **A G2a or G2b pass says nothing about the map.** G2c (w0waCDM against ΛCDM) and the grid are still pending, so the verdict remains `OPEN_GATE_PENDING`.
14. **The A06 solver checks are part of the grade.** A non-converged or unstable fit grades G2a FAIL, which stops the lane (STOP_CALIBRATION). It is not rescued by a second run with new settings. Any change to `bao_model.py`, `calibrate_g2.py` or `design_gate.json` makes the record stale, and the verdict then reports G2a PENDING until the fit is rerun.
15. **ω_b is set by the BBN prior in G2b.** Once Ω_m and h are marginalised, BAO carries no information on ω_b. The BAO-only Hessian at the MAP has a near-null direction in (h, ω_b) at fixed Ω_m, with eigenvalue 0.33 against 2.7×10⁴ and 9.1×10⁶ for the other two. The G2b pass therefore tests the BAO data, the eq. (2) r_d and the BBN prior together. It is not a BAO measurement of ω_b.

## Reproduce

From the worktree root:

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=2 ELAN_OFFLINE=1 python3 exploratory/wave25_E_bao_cpl/verdict.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=2 ELAN_OFFLINE=1 python3 -m pytest -p no:cacheprovider -W error -v exploratory/wave25_E_bao_cpl/test_gate.py
```
