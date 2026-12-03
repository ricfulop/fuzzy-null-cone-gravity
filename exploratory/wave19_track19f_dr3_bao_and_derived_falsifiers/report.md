# Wave 19F blind BAO registration and derived falsifier inventory

**FROZEN** for DESI DR3 or the first eligible later release. **NONE READY** for a theory-derived observable in the audited scope. Gate 5 remains **OPEN, phenomenological only**.

| Task | Verdict | Principal result |
|---|---|---|
| T1 Blind BAO | FROZEN | LRG3+ELG1, 0.8 < z < 1.1, transverse distance at z_eff = 0.934. Two registered routes, local cutoff 3.584693σ two-sided. |
| T2 Derived inventory | NONE READY | 17 candidate classes and zero externally testable predictions with a controlled physical error. |
| T3 Echo bookkeeping | FROZEN CONDITIONAL, UNRUN | GW250114_082203, catalog GstLAL SNR 76.6 and H1/L1 4,096 s products. |

The freeze is commit `32bc5ed9e914aef5ce9a6117e986ad224ed83d60` on `research/wave19-track19f-dr3-bao-and-derived-falsifiers-2026-12-03`. Base `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. The frozen brief matched SHA-256 `60cf48c18bde33c7f8c9abc7e607f4dc2f07f858ee86a1988e0c188ac557c294`. All code is local, with no research runs submitted, no remote spend, no push and no pull request. The independent audit is pending.

## T1. BAO registration

**VERIFIED_PASS V1.** The DESI release index and arXiv titles were checked on 2026-12-03 before conditioning or forecasting. No matching DR3-or-later result was listed in those sources. No DR3 or later BAO measurements or measurement-bearing documents were opened or downloaded. Blinding relies on the freeze commit preceding any access. The metadata checks are limited to the recorded queries. [Release status](release_status.json) · [DESI release index](https://data.desi.lbl.gov/doc/releases/)

**VERIFIED_PASS V2.** The registered observable is the marginalized mean of $D_M(0.934)/r_d = \alpha_\perp (D_M/r_d)_{\rm fid}(0.934)$ with a common DR2 response kernel. The sample combines LRG3 and ELG1, including cross pairs, on the open bin $0.8<z<1.1$. The fit uses the DR2 post-reconstruction configuration-space multipoles, fiducial template, cuts and nuisance conventions. The effective-redshift treatment assumes the DR2 single-$z$ compression. A window change that shifts the effective response requires blind retargeting and injected-signal equivalence to 0.02 in distance-ratio units, including mock uncertainty for all four reference backgrounds. $D_H/r_d$ enters the old likelihood but receives no future decision slot. [Frozen rules](dr3_preregistration.json) · [DESI DR2 methods, Eq. 11 and Tables 3–4](https://arxiv.org/html/2503.14738v2)

**MINOR m1.** Keep the likelihood data vector and covariance frozen by 17F at `7623682`. Its target diagonal gives 0.161782, while the DR2 paper's Table 4 shows 0.152 for the summarized per-bin fit. All conditioning and forecast variance scaling use the pinned likelihood version. The root cause of that published-product difference was outside this track. [Input provenance](input_manifest.json)

### Reference predictions and route errors

**VERIFIED_PASS V3, numerical.** Propagate the marginal covariance of the official Planck 2018 TT,TE,EE+lowE+lensing chain through the DR2 data-vector Jacobian. The surviving cosmological coordinates are $(\omega_b,\omega_c,100\theta_{\rm MC})$ for the assumed minimal-neutrino flat background. The fitted CMB-only means are the published Table 2 values used in 17F. Linear propagation gives $21.9983950\pm0.1152005$ at the target bin. The same marginal variances with correlations discarded give 0.1051120; the historical 0.10697 used rounded table errors. The known DR2 single-row residual relative to this reference is −2.12861σ with the updated error. The absolute Planck likelihood calibration is held fixed. Direct quadrature of the CAMB expansion rate and an independent Gaussian update in parameter space check the numerical implementation. Enlarging the symmetric Jacobian step from 0.1 to 0.5 Planck standard deviations changes the target SD by 0.00005135 (0.045%). This is a numerical sensitivity check. [Planck 2018 covariance archive](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/) · [Forecast and uncertainty](dr3_preregistration.json)

**VERIFIED_PASS V4, numerical.** All three CPL alternatives are the actual Track 17F best-fit points with $A_L$ free under C4. In C4 the factor affects the CMB smoothing likelihood. Its fitted value does not change the BAO geometry at fixed background parameters. The points retain their three separate SN choices and their training dependence on DR2. These are point hypotheses and are not a detection.

| Reference | $(w_0,w_a)$ | $A_L$ | Pre-update $D_M/r_d$ | A conditional forecast mean ± SD | B conditional forecast mean ± SD |
|---|---|---:|---:|---:|---:|
| Planck flat ΛCDM | (−1, 0) | fixed Planck anchor | 21.998395 | 21.767619 ± 0.207212 | 21.652431 ± 0.082885 |
| C4 DES-SN5YR | (−0.770348, −0.736233) | 1.122533 | 21.670974 | 21.670974 ± 0.198141 | 21.613773 ± 0.079256 |
| C4 Pantheon+ | (−0.852737, −0.506074) | 1.125083 | 21.685646 | 21.685646 ± 0.198141 | 21.619642 ± 0.079256 |
| C4 Union3 | (−0.695719, −0.930219) | 1.121018 | 21.663136 | 21.663136 ± 0.198141 | 21.610638 ± 0.079256 |

The separate A Planck-only forecast for a physically independent increment is $21.998395\pm0.229197$ using the marginal Planck error with forecast measurement noise. The primary A rule also requires it to clear the conditional veto. B uses the conditional forecast as its only reference. The benchmark ratios use the point at the task's target effective redshift. One-sigma conditional forecast numbers above use the central overlap and assume zero systematic bias and zero covariance-row residual. [Frozen forecasts and reference inputs](dr3_preregistration.json)

| Route | Forecast effective volume | Measurement variance $\sigma_Y^2$ | Measurement SD | Target DR2–new error covariance band | Central covariance |
|---|---:|---:|---:|---:|---:|
| A, disjoint increment | 9.8667 Gpc³ | 0.03925992 | 0.198141 | [−0.0006411, 0.0006411] | 0 |
| B, full overlap-conditioned | 24.6667 Gpc³ | 0.01570397 | 0.125315 | [0.0121642, 0.0172327] | 0.0157040 |

**OPEN O1.** Effective information scales as 3 to 5 years in the central forecast. B models $\rho=V_{\rm common}/\sqrt{V_2 V_{\rm full}}$, with central $\sqrt{3/5}$ and frozen band $[0.60,0.85]$. Its band follows the stated overlap and effective-volume scenarios and is not a measured confidence interval. A requires no shared objects, pair or reconstruction support and a bound $|\rho|\le0.02$ on residual error sharing. Later exposures of the same field do not prove independence. Use a blind mock total SD and paired-release covariance qualification. The 95% mock region must fit inside the registered covariance family, and extra covariance with other entries is bounded in the next paragraph. A has priority when both qualify. Both routes held ineligible implies `HOLD_INELIGIBLE` without a substitute bin or different estimator.

### Conditioning and registered decision

**VERIFIED_PASS V5, certified algebra with numerical implementation.** Let $i$ be the DR2 target row, $x$ the fixed published DR2 vector, $C_2$ its measurement covariance, and $\Theta$ the latent cosmology vector before measurement error. The Planck starting distribution has mean from CAMB and covariance $J C_{\rm Planck} J^\top$. Conditioning gives $\hat\Theta$ and covariance $P$. For each fixed CPL point $P=0$ and $\hat\Theta=\Theta$. The overlap term is $b=\rho\sigma_Y/\sigma_2$. When the cross-covariance row equals $bC_{2,i:}$, the new conditional mean and variance are

$$m=b x_i+(1-b)\hat\Theta_i,\qquad s^2=\sigma_Y^2(1-\rho^2)+(1-b)^2 P_{ii}.$$

For a deviation row $e$ with $e_i=0$ and $\|e\|_{C_2^{-1}}\le h=0.02\sigma_Y$, the conditional mean shifts by $e C_2^{-1}(x-\hat\Theta)$. Bound this shift by $h\|x-\hat\Theta\|_{C_2^{-1}}$. The conditional measurement innovation loses $\|e\|_{C_2^{-1}}^2$ in variance. The latent residual recovers at most that amount since $P\preceq C_2$. The remaining positive cross term is bounded by $2|1-b|\sqrt{P_{ii}}h$. These bounds give the acceptance envelope in the executable using the mean extremum and maximum variance over the frozen correlation band. Independent block-matrix calculations check the conditional center and spread and sample nonproportional-row envelopes.

**VERIFIED_PASS V6, certified bookkeeping and numerical cutoff.** Reject any fixed reference strictly outside its simultaneous acceptance interval. A additionally uses the hull with the Planck-only or fixed-CPL interval. In each case equality stays inside. The familywide target is $2\Phi(-3)=0.0026997961$. Bonferroni allocates $0.0003374745$ per route/reference slot, equivalent to a local two-sided 3.584693σ cutoff, with the same eight slots even when fewer are eligible. The guarantee is conditional on the specified Gaussian predictive model, true error covariance and bias inside the stated envelopes, and blind route qualification. There is no additional scan in redshift, route ordering, SN sample or radial observable. Report the two auxiliary C4 rejection flags separately. Forecast absolute acceptance edges are the following.

| Reference | A | B |
|---|---|---|
| ΛCDM | [20.980771, 22.839994] | [21.232074, 22.087539] |
| DES-SN5YR C4 | [20.926849, 22.415098] | [21.221549, 22.013323] |
| Pantheon+ C4 | [20.940575, 22.430717] | [21.226189, 22.021547] |
| Union3 C4 | [20.919688, 22.406585] | [21.219178, 22.008821] |

### Decision forecasts

**MAJOR M1, numerical.** Under the stated conditional model both reference points are almost always unrejected. The table uses the frozen acceptance rule and central generative covariances, conditional on a route qualifying and the observed DR2 vector. The four columns are probabilities and cover the four possible statistical outcomes. The prior availability/eligibility state `HOLD_INELIGIBLE` cannot be assigned a probability by this model. CPL rows are conditional on the Union3 C4 best-fit point with $A_L$ free. [Full numerical forecasts, including overlap endpoints and auxiliary decisions](dr3_preregistration.json)

| Route and generating point | NEITHER_REJECTED | LCDM_ONLY_REJECTED | UNION3_C4_ONLY_REJECTED | BOTH_REJECTED |
|---|---:|---:|---:|---:|
| A, ΛCDM | 0.998904431 | 5.17606e−5 | 1.02232e−3 | 2.14874e−5 |
| A, Union3 C4 | 0.999625562 | 1.99089e−4 | 8.76731e−5 | 8.76760e−5 |
| B, ΛCDM | 0.999991256 | 1.11194e−7 | 8.47018e−6 | 1.62283e−7 |
| B, Union3 C4 | 0.999998855 | 4.99820e−7 | 2.52166e−7 | 3.93186e−7 |

At the low and high overlap endpoints for respective routes, both survive for 99.8806–99.8998% in A (Λ), 99.9619–99.9634% in A (Union3), 99.9131–99.99999% in B (Λ) and 99.9893–99.999999% in B (Union3). These are evaluated scenarios. They do not certify extrema across true bias and covariance. For comparison, keeping the registered rule but generating distances from the Planck-only marginal truth in route A gives 96.2536% neither and 3.7339% Union3-only rejection. This separate forecast deliberately omits conditioning the generating mean on the actual DR2 vector and carries no decision authority.

## T2. Derived prediction inventory

**MAJOR M2.** The sourced ledger lists 17 candidate classes with the numeric results, uncertainty interpretation, derivation commits, scope and possible data confrontation. None gives a new normalized empirical prediction with a defensible total error and a prespecified discrimination rule. The exhaustiveness claim applies to papers I–IV at the clean base and Wave 15–18 outcomes admitted by O41. Exact zeroes and exact finite-domain bounds remain valid in their respective assumptions. Held and unaudited new results do not supply missing premises. [Full inventory table](inventory.tsv) · [Readiness criterion and handoff](inventory_verdict.json)

| Class | Strongest candidate | Gate to observation |
|---|---|---|
| Wilson coefficients, C5 | Exact tree $g_0=2\zeta(3)$ at string gap and 13 exact finite-grid witnesses | Stabilized spectrum, gap and finite matching in the physical scheme plus Gate 2 continuum isolation. X16C invalidated the finite outside endpoints. |
| IKKT and Paper III | Protected polarized SU(3) values at $\Omega=2,4.2,8$ reproduced within $10^{-12}$. Separately, finite matrix-QM energy intervals | Finite matrix observables lack a physical large-$N$ and spacetime map. |
| Papers I and II | Finite-clock bound, Euclidean roughness, cavity energies, 4,044 single-grid bridge checks, GR ringdown and Page benchmarks | No calibrated difference in a measurable astrophysical output. Paper I and II regulators are distinct. |
| Kerr | Retired probe–pair wall has zero dissipative slope and fails 6/6 stability tests. The pair–triple edge defeats the extension of the zero theorem | O38 interacting port on HOLD pending normalized response and source. |
| $w(z)$ or primordial | Conditional entropy sign identity and empirical C4 points | Dark entropy and its monotonic real-time law, a physical cosmological state and transfer are open. |
| Proton decay or UV spectrum | F₁₁ pion coupling-product limit $3.506\times10^{-25}$ at assumed 2 TeV, Y₃₁ exact selection bounds and scoped flux obstructions | No computed flavor, heavy spectrum and normalized lifetime. An experimental limit converted into coupling units is an input. |

**OPEN O2.** Recommend one Wave 20 falsifier action. Finish and independently audit the O38/19E constraint-reduced, renormalized Kerr retarded response all the way to an absolute strain band at GW250114. Freeze the mode, matching surface, normalizations and subtraction prescription before solving. Obtain both dissipative and reactive terms from the corotating Hamiltonian, require signed-band gain stability and regulator convergence, and propagate the matching, state and source uncertainty into the selected detector statistic. A controlled upper limit can be a prediction if it lies below a specified detectable amplitude. The first such test depends on Gate 1 supplying the physical Lorentzian force, Hamiltonian and normalization. O41's stronger stabilized-vacuum criterion also needs Gate 3 to identify that background, its scales and its state. A finite normalized port alone cannot close Gate 5. The BAO route can be executed if it qualifies, with little expected power for the two chosen references.

## T3. Echo bookkeeping

**VERIFIED_PASS V7.** GWOSC lists H1 and L1 4,096 s strain for GW250114_082203 and reports GstLAL network SNR 76.6. The new conditional entry uses the same 17F statistic, whitening, IMR peak convention, gate geometry and rank calibration. The 16E/17F GW150914 bank is the fixed geometric template family. Only event operands and their existing mass/time rendering change. Record the preflight hashes and confirm quality flags, eligibility and sensitivity before a future analysis. No strain, parameter-estimation sample or echo statistic was obtained here. [Echo registration](echo_preregistration.json) · [GWOSC event metadata](https://gwosc.org/eventapi/html/GWTC-5.0/GW250114_082203/v2/)

**MINOR m2.** X17F's audited primary ranks are 0.870623 for GW150914 and 0.987885 for GW190519_153544 in the registered bank. No row attained 50% recovery at $\alpha\le1$. GW190519_153544 stays on sensitivity HOLD. Its separate $|y|>25$ veto was background-adaptive, after inspecting the background and before computing the saved on-source echo statistic. It has no primary status for the new event. [X17F handoff through O41](../wave17-audit-x17f-calibrated-echo-cosmo-2026-12-03/wave18_19_handoff.json)

## Verification and severity tally

| CRITICAL | MAJOR | MINOR | VERIFIED_PASS | OPEN |
|---:|---:|---:|---:|---:|
| 0 | 2 | 2 | 8 | 3 |

**VERIFIED_PASS V8.** The pure-Init Lean file checks seven fixed arithmetic propositions for variance scaling, the central cross term and conditional variance, valid correlation bands and the eight tests. It has zero warnings, zero sorry and no axioms. It does not formalize the Gaussian model, Planck propagation, observational eligibility, erfc, or the inventory conclusions. Live changes to the old exposure, the overlap numerator and the cosmology count fail compilation. The local Python suite passed 13 tests with 0 failures, 0 skips and 0 warnings. It checks strict JSON and hygiene, independently reproduces the distance, update and threshold arithmetic, and rejects changes to all 74 serialized handoff leaves.

Reproduce from this directory with the declared local thread caps. The git history test uses the repository copy.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
uv run --isolated --no-project --with camb==2.0.5 --with numpy==2.3.4 --with scipy==1.16.2 --with pytest==8.4.2 python -I -W error reproduce.py
python3 -I handoff.py
uv run --isolated --no-project --with camb==2.0.5 --with numpy==2.3.4 --with scipy==1.16.2 --with pytest==8.4.2 python -m pytest -p no:cacheprovider -W error -v
```

Gate 5 gains a blind prospective observational rule and a sourced readiness inventory. Gate 5 stays open and the results do not move the underlying Gates 1–4. [Machine handoff](wave20_handoff.json)

## Honest Open Limits

**OPEN O3.** Independent-volume availability, release overlap, and mock covariance and tail validation have no measured DR3 inputs. Effective-volume scaling is a forecast. Conditional priorities and rejection rates hold under the frozen Gaussian projection and nuisance model, including independence of Planck measurement noise from BAO noise and the stated systematics bands. The 95% qualification interval alone does not certify the Gaussian false-rejection target under physical misspecification. Pointwise CPL forecasts hold their DR2-trained fit parameters fixed, and the BAO error covariance assumptions do not describe arbitrary model uncertainty. Release-list metadata cannot prove universal absence of unpublished or unindexed results. The optional echo registration still requires event input rendering and preflight. A validated finite kernel, favorable geometry or a matched classical limit each leaves the missing physical normalization open.
