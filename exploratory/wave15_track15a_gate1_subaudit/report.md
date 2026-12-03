# Wave 15 Track 15A · Gate 1 cross-family sub-audit

**Verdict: HOLD Gate 1 as an unconditional scientific release.** Preserve its photon-sector correction, the conditional Pantheon+ result, the exact corner-spectrum formula, the projected Jacobi identity, and the Paper II v0.5.3 HOLD. Repair the spectrum range, identify which Ward residual is being used, and narrow the Lattice v2 link and SDP claims before reuse.

The audited snapshot is `08845d8` with parent `bae4bee` and Gate 0 ancestor `2e64ac6`. Its artifact mirror matched the frozen folder byte for byte. Track 4 was read at `a0a5f68`, Lattice v1 and the manuscript at `d0e2d6f`, and the Track 1 corner definitions at `4cea7e9`. The sub-audit branch starts at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. All computation was local, with zero remote spend.

## Executive verdict table

The table grades the **claim being audited**. A `CRITICAL` row aimed at a Track 4 or Lattice v1 claim may confirm Gate 1's original criticism. `CRITICAL` denotes a false headline or evidence true by construction. `MAJOR` denotes material overstatement or a verification gap. `MINOR` denotes provenance, wording or a latent issue without a change to the conclusion. `VERIFIED_PASS` denotes independent reproduction or stress testing.

<!-- findings-table -->
| ID | Probe | Severity | Evidence | Evidence file |
|---|---:|---|---|---|
| G1-01 | 1 | VERIFIED_PASS | Two EFT choices with identical leading photon observables and different cubic graviton couplings. | `math_results.json` |
| G1-02 | 2 | VERIFIED_PASS | First mode below the dispatch floor 1.0396 is 302. | `math_results.json` |
| G1-03 | 2 | CRITICAL | The executive floor fails at 1213 and the alternate upper endpoint misses l = 2. | `math_results.json` |
| G1-04 | 3 | VERIFIED_PASS | Bilinearity plus Jacobi gives the identity, including a witness with both terms nonzero. | `math_results.json` |
| G1-05 | 3 | MAJOR | The action Ward residual needs its full-action invariance premise. | `math_results.json` |
| G1-06 | 4 | CRITICAL | Independent 95% profile bound 0.10833, with Δχ²(0.10) = 2.2720. | `pantheon_results.json` |
| G1-07 | 4 | MAJOR | Free amplitude moves the profile upper bound to 0.13403. | `pantheon_results.json` |
| G1-08 | 5 | CRITICAL | The critical flag at Front C line 607 is literal True. | `math_results.json` |
| G1-09 | 6 | CRITICAL | T1 assumes the spin cap and T7 has no entropy-bound premise or conclusion. | `math_results.json` |
| G1-10 | 6 | CRITICAL | Free labels and existential witnesses cannot demonstrate a physical factor or Pfaffian restriction. | `math_results.json` |
| G1-11 | 6 | CRITICAL | The ledger reduces literal counts. The named closure admits k_BY = 36 and 1 at fixed other locks. | `math_results.json` |
| G1-12 | 6 | CRITICAL | Two True literals, the inverse-scale ratio 100 and the radius ratio 4 are constructed to pass. | `math_results.json` |
| G1-13 | 6 | VERIFIED_PASS | Six headline defects reproduce. T16 adds a partial restatement if every conjunct counts. | `math_results.json` |
| G1-14 | 7 | VERIFIED_PASS | 57 clean declarations, 21 records targeting 20 declarations, and 11 false mutations rejected. | `lean_results.json` |
| G1-15 | 7 | MAJOR | Changing the purity witness still compiles. Named theorem checks give no physical purity link. | `lean_results.json` |
| G1-16 | 8 | CRITICAL | Theorems 7, 9 and 11 address orthogonal exclusivity, nonselective measurement and the classical limit. | `math_results.json` |
| G1-17 | 8 | CRITICAL | The finite matrix block has a rank-one idempotent. | `math_results.json` |
| G1-18 | 8 | MAJOR | Downgrade the contradiction component, while keeping the unsupported entropy bound CRITICAL. | `math_results.json` |
| G1-19 | 8 | VERIFIED_PASS | Pantheon+ 1,590 selected rows and Ωm = 0.33143. DES total covariance yields 0.35186. | `pantheon_results.json` |
| G1-20 | 8 | VERIFIED_PASS | Independent continuity equations and cap/monopole algebra reproduce. | `math_results.json` |
| G1-21 | 8 | VERIFIED_PASS | The v1 declarations compile cleanly. The base Planck means and correlations match CHW19 Table 1. | `lean_results.json` |
| G1-22 | 8 | MAJOR | Lean certifies a different toy triangle and conditional physical slice arithmetic. Regrade the physical proof. | `lean_results.json` |
| G1-23 | 1 | MAJOR | Neither primary source supports that detection-based bound. | `literature_evidence.json` |
| G1-24 | 9 | VERIFIED_PASS | Pinned ancestry confirmed. No Track 2 dependency located. | `math_results.json` |
| G1-25 | 9 | MAJOR | Detached replay exposes the baked path guard defect and captures a native crash. | `suite_results.json` |
<!-- end findings-table -->

## Detailed findings

### Photon propagation, cubic gravity, and the IXPE anchor

The LHAASO Collaboration fits an energy-dependent photon velocity to the TeV afterglow time series. Its linear LIV result gives a lower limit on a photon dispersion scale of order ten Planck energies at 95% confidence, with the result depending on the sign and likelihood prescription. Translating that limit into a particular EFT coefficient requires matching the dispersion and the observable. In a convention with photon branches ω± = k(1 ± ξk/M), the group velocities are 1 ± 2ξk/M and the rotation between band edges is ξ(k₂² − k₁²)D/M before cosmological redshift factors. A finite positive upper bound on |ξ| admits nonzero ξ.

The independent countermodel retains the same quadratic photon action with ξ = 0 and varies the Lorentz-scalar graviton curvature-cubed coupling. Around flat spacetime the latter begins at cubic order in the metric perturbation, so its quadratic variation vanishes. This realizes identical leading photon observables for different cubic graviton couplings. A specified UV matching or other graviton observable could constrain the cubic coupling. The time-of-flight and polarization comparisons at issue supply no such matching. Track 4 sets `lorentz_invariant_a3_eq_0_required_by_data` to a Boolean literal at line 607. The three adjacent dim-5/dim-6 verdicts are literals as well. The AST inspection never executes Track 4.

The IXPE provenance needs a correction beyond the coefficient-convention issue. Track 4 labels a “7.6%” BL Lac detection in 2–8 keV as Peirson et al. 2023. The paper reports a 21.7% detection in a selected 2–4 keV time bin. Gate 1's tentative alternative attribution to Agudo et al. 2025 also fails. That paper reports a 7.4% **upper limit** at 3σ, in 2–8 keV. Regrade the affected BL Lac numerical bound from provenance-only to `MAJOR` where it is used as a detection-based external result. The algebraic conversion under an assumed depolarization criterion can be treated as a sensitivity estimate. A new calibrated bound would require a justified emission, instrument and redshift treatment.

Primary sources inspected: LHAASO, Phys. Rev. Lett. 133, 071501, DOI `10.1103/PhysRevLett.133.071501`, arXiv `2402.06009`, Eq. 3 and 95% results. Myers and Pospelov, arXiv `hep-ph/0301124`, photon operator. Camanho, Edelstein, Maldacena and Zhiboedov, arXiv `1407.5597`, §§3.2 and 3.5. Peirson et al., arXiv `2305.13898`, abstract and §3. Agudo et al., arXiv `2505.01832`, abstract and §3.

### Exact ν spectrum and Ward scope

Track 1 defines $\nu_l^2=N(l)/(\pi^2 D(l))$, with $N(l)=[(2l-1)(2l+1)(2l+3)]^2$ and $D(l)=6(l-1)l^2(l+1)^2(l+2)$. Independently expanding $3N-32D$ and $N(l)D(l+1)-N(l+1)D(l)$ in powers of $l-2$ gives strictly positive coefficients. This proves the strict lower bound and monotone decrease for all integer $l\ge2$. The leading-coefficient ratio gives the limit $\sqrt{32/3}/\pi=1.03959573497823481054\ldots$. The maximum is $\sqrt{11025/864}/\pi=1.13705783513244432403\ldots$, attained at $l=2$. Use these exact expressions for the tight interval.

The 65-digit sweep through 100,000 gives ν₃₀₁ = 1.039600023742466… and ν₃₀₂ = 1.039599995433153…. Gate 1 correctly rejected the dispatch floor 1.0396. Its executive floor 1.039596 also fails, first at (l=1213). Its lead note's alternate upper decimal 1.1370578 excludes the maximum. The executive decimal 1.137058 is a safe outward upper bound. The rounded decimals can appear as approximations to the exact endpoints. The all-mode mixedness conclusion survives. Independently, full-sphere integration selects only the monopole. For positive normalization, nonzero monopole variance survives and the pulled-back zero monopole has zero full-sphere variance. The cap polynomial factors as reported on the linearized TT model.

For the **truncated Jacobiator**, define $J_P=\sum_\mathrm{cyc}P[P[x,y],z]$ and $Q_P=\sum_\mathrm{cyc}P[(1-P)[x,y],z]$. Bilinearity and $P+(1-P)=1$ give $J_P+Q_P=P\sum_\mathrm{cyc}[[x,y],z]=0$. Hence $J_P=0$ iff $Q_P=0$, independent of the corner data. The equality is by construction from Jacobi plus the operator split. An independent ambient $\mathfrak{so}(3)$ witness gives $J_P=(2,2,0)$ and $Q_P=(-2,-2,0)$. The individual terms can be nonzero.

For the **quartic action Ward residual**, Track 1 uses $W_{3,L}=F+\tfrac12\langle A,Pu\rangle+\operatorname{Re}\langle B,Pv\rangle$, with $A=|\sigma|^2$, $B=r\sigma$, $u=\delta_1 r$, $v=\delta_1\sigma$, and $F$ the terms with the leading variation. Orthogonality gives $Q_3=\tfrac12\langle QA,Qu\rangle+\operatorname{Re}\langle QB,Qv\rangle$, hence $W_{3,L}+Q_3=W_{3,\mathrm{full}}$. On the closed sphere, invariance of the unprojected action follows when the variation is an integrated Lie derivative of the area density. Its homogeneous Ward coefficient then vanishes and the iff follows. The projection equality is an identity. Establishing the unprojected invariance for a given action and regulator, or showing either term independently vanishes, is a separate obligation. Gate 1's Lean proof covers the Jacobiator claim. The spin-2 action Ward residual needs its own invariance proof.

### Pantheon+ likelihood and controls

<!-- pantheon-detail -->
The rebuilt primary fit uses 1,590 Pantheon+ rows with zHD > 0.01, including 10 rows marked as calibrators, their symmetrized full STAT+SYS covariance, DESI DR2 BAO, SDSS DR12 fσ8 and the compressed Planck terms. I used direct log-redshift Gaussian quadrature, DOP853 for growth, Cholesky whitening and exact analytic elimination of the magnitude offset and linear growth amplitude. Flat magnitude marginalization and magnitude profiling differ by a parameter-independent determinant at fixed covariance. The source covariance, several other choices and every raw file digest are in the evidence JSON.

| Configuration | Best β | Δχ² at 0.10 | One-sided 95% β upper |
|---|---:|---:|---:|
| Full covariance, flat M | 0.000000 | 2.27198 | 0.108330 |
| Legacy redshift distance grid | 0.000000 | 2.26144 | 0.108578 |
| Diagonal covariance only | 0.000000 | 2.21930 | 0.113249 |
| Illustrative fixed M = −19.25 | 0.000000 | 87.72048 | 0.003568 |
| Illustrative M prior, −19.25 ± 0.05 mag | 0.000000 | 3.56462 | 0.087405 |
| Free growth amplitude, flat M | 0.000000 | 1.55499 | 0.134033 |

The deterministic approximate marginal q95 for uniform β on [0, upper] is 0.08 → 0.07104, 0.15 → 0.09999, 0.30 → 0.10225, 0.45 → 0.10225. Halving the β grid spacing changes these quantiles by at most 0.00015. The nuisance integration uses a local Gaussian in the background parameters and exact truncated Gaussian integration over the linear growth amplitude at the local fit. Grid refinement does not bound the nuisance Gaussian approximation. The result at a 0.15 prior ceiling lies within that grid shift of 0.10. The broad-prior result is above 0.10 and below Gate 1's 0.104–0.106 Monte Carlo range.

Using Δχ² = 3.84 for the full case gives 0.12693. The nominal one-sided profile uses Δχ² = 2.70554. Its 95% interpretation is approximate near β = 0 and the ghost-free edge. The illustrative fixed magnitude increases optimized χ² by 328.7. It is a deliberately restrictive sensitivity check with poor fit and no external calibration. Altering the covariance or amplitude treatment changes the likelihood. Chen, Huang and Wang (arXiv 1808.05724, Table 1) give the Planck flat ΛCDM distance numbers used here, with an asymmetric acoustic-scale error rounded to 0.090.

Figure in `gate1_crossings.pdf` and `gate1_crossings.png`. Panel a shows the two rounded floors and their first violating angular modes on log axes. Panel b shows deterministic one-sided profile limits from the table for the requested sensitivity checks.
<!-- end pantheon-detail -->

### Reverse-Physics v1 and Paper II v0.5.3

I inspected all 17 public declarations and checked their axioms in a fresh Lean process. On Gate 1's headline-level criterion, the six outright cases are T1, T7, T12, T14, T15 and T17. T1 rewrites the assumed spin cap and puncture inequality, while the division lemma is valid general arithmetic. T7 uses monomial ordering under a crossing premise and has no state entropy or entropic-bound premise. T12 varies a positively constrained clock tag. T14 stores the input regulator tag in the output record, so distinct tags already force distinct records. T15 expands a four-conjunct definition. T17 compares six local integer literals. T8 and T10 are mixed cases, with an unconstrained entropy and Boolean existential in T8 and unconstrained Pfaffian labels in T10. T16 additionally restates its assumed rank lock in one conjunct while proving genuine conditional cancellation. The six headline-level count is stable under this distinction. Counting every restated conjunct would give at least three partial cases.

The four negative controls have no route to discriminate deficient physical models. Two are literal `True`. The passive FLRW ratio is 100 by its inverse-scale definition on `0.1, 1, 10`. The radius drift is $(20/10)^2=4$. The four-wall theorem never constrains the model's `alpha_CS` field. A `UnifiedClosure` integer witness can be static and four-dimensional with `alpha_CS = 1`, because the Pfaffian labels do not enter the predicate. This is an obstruction to the formal encoding's claimed implication, within its integer model. Three new Lean countermodels check the spin-cap premise, the free Pfaffian labels and the separate `k_BY` direction.

Paper II's line 758 reads Theorem 11 as Planck-scale quantization equivalent to entropy nonnegativity. The source is a high-entropy, small-ħ, classical-limit equivalence over QSTO:H plus one degree of freedom. Line 583 conflates mutual exclusivity of orthogonal preparations with removing rank-one projections. The cited Theorems 7 and 9 concern respectively Born-rule and entropy equivalence and equivalences for nonselective measurement. They supply neither of the claimed results. The finite-dimensional block analogue admits rank-one projections in its matrix blocks, as witnessed by `diag(1,0,0,0)`. Its tracial or entropy calculations cannot demonstrate the infinite-factor resolution. The Double Entropic Bound is unsupported as written. Gate 1's claimed contradiction requires an equation linking $S_{\mathrm{phys}}$ to the negative entropy change $\Delta S_{\mathrm{II}_1}$. The manuscript supplies no such equation. Downgrade the **contradiction subclaim** to `MAJOR` for the missing dictionary. Retain the `CRITICAL` grade for the asserted bound and maintain HOLD. Primary source inspected at arXiv `2608.27543v2`, Theorems 7, 9 and 11.

### Lattice v2 compile, graph and non-vacuity

Lean 4.36.0 compiles 57 public theorem declarations using the implicit `Init` prelude, with zero warnings, zero `sorry` and no `native_decide`. Fresh axiom printing over all 57 yields only `propext`, `Classical.choice` and `Quot.sound`. The 21 link records contain 20 distinct compiled theorem targets, divided into 8 iff, 5 implies, 6 independent and 2 excludes labels. All eight original mutations and all three new false mutations fail elaboration. New mutations alter a cap value, replace the lifted-island counterexample by the feasible point (0,0), and allow a zero-width bound while demanding nonzero ξ.

The model-specific algebra, exact ν inequalities and explicit convex witness have real mathematical content. Some graph claims overreach the proven statements. The PULL → FULLV0 link targets a cap-polynomial evaluation with no pullback argument. A stronger available theorem compares the pullback and Wave 10 spectra using an explicit definition of variance. The two WARD records share a theorem that attaches freely assignable spectrum and purity fields to a fixed truncated bracket. Removing the only true purity label and changing its witness still compiles. This demonstrates that the declared constructor and proof never tie purity to a computed state. The bracket identity holds throughout the model class, so its relationship to variable corner data is non-determination in one direction. An “independent” tag also represents non-implication in the finite-bounds example, where exact zero implies every positive bound. A graph label count is insufficient evidence of 21 proposition-typed physical links.

The Gate 1 lead describes its counterexample triangle as (x,y≥0, x+y≤4). That triangle contains (1,3). The Lean and Python triangle is (0≤y≤x≤4), which excludes (1,3) and is a valid abstract witness. Both triangles exclude 136 of 289 box grid points, so the aggregate count fails to distinguish the definitions. The conditional benchmark exclusion takes the physical slice bound as a premise and only checks the numerical comparison. The lifted proof certifies an explicitly toy three-inequality system. Regrade the physical part of L-V1 from `VERIFIED_PASS` to `MAJOR`. The underlying empirical SDP exclusion remains an external claim referenced to Wave 13's archived results.

### Ancestry and frozen-suite replays

`git merge-base --is-ancestor` returned 1 for `c3c4dca` against `08845d8`, `bae4bee` and `d0e2d6f`, and 0 against `a0a5f68` and `417c8be`. The checks read ancestry metadata only. Gate 1's clean ancestry and its runtime dependencies are distinct facts:

- `audit_track4_front_a/probes_front_a.py` archives Track 4 and the Wave 12 Pillar 1 folder from `a0a5f68`, then imports Front A, including its actual Wave 12 Kerr module. `audit_track4_front_a/test_front_a.py` invokes that path.
- `audit_track4_front_bc/probes_front_bc.py` imports Track 4 B and C from the same pin. It uses clean hardened loaders for the main probe, adds a Kerr stub for Front C and independently loads a legacy loader from `c47be51`. Its tests invoke these paths.
- `audit_lead/track4_split_probe.py` imports Track 4 in throwaway processes from `a0a5f68`. Fronts A and C fail when the Wave 12 dependency is omitted. `test_wave14_gate1.py` invokes the split probe. The Lattice v2 build driver reads Track 4 data but its Lean file imports no external code.
- `audit_revphys_paper2/probes_revphys_paper2.py` and its tests compile and execute Wave 12-named Reverse-Physics v1 from `d0e2d6f`, a separate pin with clean ancestry. The cherry-pick recipe refers to the v1 path to warn that it would be absent. I found no Track 2 code import. Its statuses in the Lattice v2 driver are literals.

<!-- suite-detail -->
| Python hash seed | Warning mode | Passed | Failed | Skipped | Warnings | Exit | Fatal message |
|---:|---|---:|---:|---:|---:|---:|---|
| 0 | error | 89 | 2 | 0 | 0 | 1 | No |
| 7 | default | 89 | 2 | 0 | 0 | 1 | No |
| 23 | default | 50 seen | 2 seen | — | — | 139 | Yes |

The two portable-replay failures arise from one literal absolute path. Both tests expect the shell recipe's author-worktree path to equal the current clone path. The probe's string replacement then leaves the recipe unchanged. The supposed guard-negative control succeeds in applying the recipe to its throwaway target and the saved JSON diverges. The project worktree and audited branch remained untouched. Seed 23 crashed with default warning handling. The recorded stack starts in SciPy's BLAS/LAPACK function lookup inside `cho_solve`, called by the supernova-only replay test. That test passed in 3/3 fresh isolated processes. The frame identifies the failure site. A root cause or hash-seed dependence remains undetermined. The crash investigation varies Python's hash seed with faulthandler enabled. Native library state and unrelated external runtime details remain uncontrolled. The suite invokes audited code as a historical replay. The independently graded scientific checks above do not use those imports.
<!-- end suite-detail -->

## Release blockers

- Replace the 1.039596 lower endpoint and the lead note's 1.1370578 upper endpoint with the exact formulas.
- Identify the projected Jacobi and action-Ward residuals separately. Attach the full-action invariance obligation to any claim that uses action (W_3).
- Retire Track 4's `a_3=0` verdict and repair the inherited Gate 0 dispatch wording. Treat IXPE's BL Lac number as unvalidated until the band, source and rotation assumptions match the evidence.
- Keep the Pantheon+ 0.0973 and exclusion flag out of threshold decisions. The independent bound is conditional on the joint likelihood, amplitude treatment and confidence convention. Use the full covariance for the same likelihood.
- Present the Lattice v2 graph as annotated records over named compiled theorems. Fix overclaimed edges, the triangle description and the physical scope of L-V1. Provide a verified link to the actual SDP coefficients and certificate before claiming physical Lean certification.
- Keep Paper II v0.5.3 on HOLD for the cited equivalences, the physical entropy bound and the factor claim. Keep the archived-coupled test results and fresh checkout results explicit until the replay contract is portable.

## Honest Open Limits

This is a sub-audit of selected consequential findings. The scalar and Lie identities do not determine the physical nonlinear constraint algebra or identify the papers' nonlinear regulators. The exact ν range concerns the specified linearized TT formula. The observational likelihood uses the audited smooth-DE perturbation model and compressed Planck distances with its recombination offset. It supplies no new CMB transfer function, selection model or coverage calibration. Its deterministic posterior uses local Gaussian nuisance integration. The raw photon time series and IXPE analyzer were not re-fitted. The physical SDP was not rebuilt. The quarantined snapshot was not used as a source pin. A finite number of replay runs cannot certify interpreter stability or attribute the historical crash.

## Reproduction

With the project repository as the working directory, archive the named paths into a temporary directory. Supply an extracted primary-source text of arXiv 2608.27543v2 to the source comparison. All other source reads use the pinned archives, the original raw likelihood files or Git ancestry metadata. Use `--cache` for a different copy of the dataset cache.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
audit_tmp=$(mktemp -d)
package=exploratory/wave15_track15a_gate1_subaudit
gate=exploratory/wave14_gate1_audit_and_lattice_v2
git archive 08845d8 "$gate" | tar -x -C "$audit_tmp"
git archive a0a5f68 exploratory/wave13_track4_live_observational_tests | tar -x -C "$audit_tmp"
git archive d0e2d6f exploratory/wave12_reverse_physics_postulate_lattice \
  paper2/paper2_einstein_gravity.tex | tar -x -C "$audit_tmp"
python3 -W error "$package/audit_math.py" --gate "$audit_tmp/$gate" \
  --subjects "$audit_tmp" --original-paper /path/to/2608.27543v2.txt
python3 -W error "$package/replay_lean.py" --gate "$audit_tmp/$gate" --subjects "$audit_tmp"
python3 -W error "$package/fit_pantheon.py"
python3 -W error "$package/make_figure.py"
python3 -W error "$package/build_ledger.py"
python3 -m pytest -q -p no:cacheprovider -W error "$package"
```

For a full recorded-suite replay, prepare a separate `git clone --shared --no-checkout`, then detach it at `08845d8`. Use `suite_replay.py --checkout <clone> --run-seed <seed> <log ending in -SEED.log>`. Add `--strict-seed <seed>` for warnings-as-errors. Specify the named logs and `--checkout` without `--run-seed` to rebuild the replay summary from completed logs.
