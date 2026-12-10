# Null-Cone Quantum Gravity I

**Primary Manuscript** · [Single-column journal review edition](paper1_ncqg.pdf), built from [paper1_ncqg.tex](paper1_ncqg.tex) and [references_ncqg.bib](references_ncqg.bib).

Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology

This edition focuses on the conditional finite state count and quadratic clock bound, the variational recovery of vacuum mass conservation, and the oblate constraint and nonlinear continuation tests. The two-loop, greybody, and Euclidean matrix diagnostics are documented in the preserved manuscripts below. The [Paper II manuscript](../paper2/README.md) has its own folder.

Build the review edition and run the offline archive tests from this folder (`paper1/`) with pdfLaTeX, BibTeX, Python, and pytest.

```sh
pdflatex paper1_ncqg && bibtex paper1_ncqg && pdflatex paper1_ncqg && pdflatex paper1_ncqg
PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider verification/closure_20261129/
```

Three archived fuzzy-sphere tests read [the simulation driver](verification/modal_fsg_hmc.py) at the original fixture location named by `DEFAULT_PAPER1_ARCHIVED_FSG` in [the archived test driver](verification/closure_20261129/nonpert_4pt_hmc_gpu.py). A temporary symlink at that location can point to the checked-in file for local replay.

The derivations, figures, and verification archive are pinned to [origin/main at `26d29d13d580c2a014bf83c50076253320c75c74`](https://github.com/ricfulop/fuzzy-null-cone-gravity/tree/26d29d13d580c2a014bf83c50076253320c75c74/paper1). Commands and local paths below are relative to this folder unless a historical revision is specified.

## Preserved v1 Archive & Verification

### Manuscript copies and reports

- [Single-column reading copy](paper_reading.pdf), built from [paper_reading.tex](paper_reading.tex).
- [Two-column technical copy](paper.pdf), built from [paper.tex](paper.tex).
- Both layouts use the same scientific source, including the files under `sections/`. The reading copy uses REVTeX in one-column mode; it is not an official Science submission template.
- [Targeted B200 follow-up report](reports/modal-b200-followup-report.md) and [archived follow-up analysis](verification/modal_hmc_followup_analysis.json).
- [2026-11-29 Certified Oblate Closure Report](reports/closure-and-hmc-bridge-2026-11-29/constraint-closure-report.md), [Archived `S_FSG` Audit & Reduced-TT HMC 1-Loop Bridge Report](reports/closure-and-hmc-bridge-2026-11-29/hmc-oneloop-bridge-report.md), [Nonperturbative 4-Point HMC, $w_0\to 0^+$ Phase Boundary, Multi-Channel OS & Fuzzy-$S^2_N$ FAHMC Report](reports/nonpert-4pt-hmc-2026-11-29/w4-4-nonpert-4pt-hmc-report.md), and its [Independent Local CPU Red-Team Audit](reports/nonpert-4pt-hmc-2026-11-29/w45-redteam-w44-report.md), backed by [verification/closure_20261129/](verification/closure_20261129/) (`pytest -v verification/closure_20261129/`, with `23/23` offline CPU tests passing; GPU runs are gated behind `--modal`).

The review incorporates the Open Research follow-up at `d288b95712c735c2ef1c3df293d1c87abef76849` and preserves its simulation driver, analysis, and raw result files. It retains the corrections to pair-state counting, benchmark precision, and numerical scope, and replaces the figure presentation with a self-contained narrative and regenerated vector artwork.

The [canonical manuscript integration](reports/canonical-manuscript-integration-2026-11-28/README.md) brings the certified oblate primary/secondary ranks and linearized lapse results into both archived layouts. The [direct stationary-germ certificate](reports/oblate-stationary-state-germ-pass-2026-11-28/README.md) now supplies a responding local linearized solution at $N=3$, $\epsilon=1/100$. Its separate Noether linkage gives a local nonlinear obstruction for a specified mixed tangent, included in both layouts. A global radial boundary domain and final Dirac classification remain open.

The [atlas and domain manuscript checkpoint](reports/oblate-atlas-domain-manuscript-integration-2026-11-28/README.md) adds the transverse examples, coefficient-atlas evidence, uniform spatial Gram bound and explicit shift endpoint traces to both layouts. The original primary/secondary rank hypothesis and local-obstruction proof are preserved. The common invariant domain remains open.

The [fixed-shell and boundary manuscript checkpoint](reports/oblate-shift-boundary-manuscript-integration-2026-11-28/README.md) incorporates the accepted $N=3$ shift-complement inverse and the reviewed curvature-Hessian boundary form in both archived PDFs. It preserves the earlier rank proposition, spatial Gram proof and local-obstruction argument; common-domain preservation and the final constraint classification remain open.

The [odd-lapse manuscript checkpoint](reports/oblate-odd-lapse-manuscript-integration-2026-11-28/README.md) adds the accepted fixed-shell positive reduced odd lapse form, its Dirichlet inverse and the original endpoint source-compatibility conditions to both layouts. Full metric and lapse Dirichlet values are explicit in the momentum-trace statement. A common invariant canonical domain and final Dirac classification remain open.

The [first-tangency manuscript checkpoint](reports/oblate-first-tangency-manuscript-integration-2026-11-28/README.md) includes the explicit smooth shell witness and its same-data compact-bulk consistency proof in both layouts. It shows that full metric Dirichlet values, free-shift momentum traces and Dirichlet lapse values do not suffice for first tangency. It leaves stronger boundary domains, subsequent evolution and the final constraint classification open.

The [compact-compatibility manuscript checkpoint](reports/oblate-compact-residual-manuscript-integration-2026-11-28/README.md) incorporates the full compact odd scalar-row parametrization and the accepted negative residual point certificate into both layouts. The remaining compact-source condition has codimension exactly one at zero initial momentum. The proof distinguishes compact instantaneous compatibility from preservation under later evolution; a common invariant domain and final Dirac/physical degree counting remain open.

The [finite-time-jet analysis](reports/oblate-compact-time-jet-preparation-2026-11-28/README.md) derives an infinite-dimensional family of compact odd configurations for every prescribed finite time order at zero initial momentum. At most one additional scalar condition is imposed at each even step. The first new test controls the second lapse derivative and third momentum derivative; the following certificate establishes its independence. Nonzero all-orders data, a well-posed evolution and a common invariant domain remain open.

The [second compact-condition certificate](reports/oblate-compact-second-condition-pass-2026-11-28/README.md) proves $266.855<\Omega(3/2)<266.856$ in the original static, linearized $N=3$, $m=0$ odd polar sector at $\epsilon=1/100$. The Wronskian separates the second compatibility functional from the first. Their simultaneous kernel has algebraic codimension exactly two in the full compact odd scalar-row kernel and remains infinite dimensional; the same count holds for support in any interior interval containing $3/2$. At zero initial momentum, some configurations satisfying the first condition fail the endpoint trace condition for the second time derivative of the lapse and third time derivative of momentum at both ends. This is a finite-order result; independence of later conditions, nonzero all-orders data, invariant evolution and a common strong generator domain remain open.

The [finite-time-jet manuscript checkpoint](reports/oblate-second-condition-manuscript-integration-2026-11-28/README.md) incorporates the compact-support induction and the second independent compatibility condition into both layouts. At zero initial momentum, finitely many scalar conditions leave infinitely many compact configurations through any prescribed finite time order, while the first two conditions have codimension exactly two. The proof includes a balanced compact witness and the resulting third momentum-derivative trace failure. Nonzero all-orders data, a common invariant domain and well-posed evolution remain open.

The [local tensor recursion and finite-closure criterion](reports/oblate-compact-all-orders-closure-preparation-2026-11-28/README.md) represent every ordered compact odd compatibility test at zero initial momentum. On a chosen connected support interval, one exact constant linear relation for both components of the next residual pair is equivalent to finite stabilization; if established, it would give an infinite-dimensional space of all-orders formal data invariant under the configuration acceleration. No such relation has been verified. Nonzero all-orders data, convergent time jets, a common Hamiltonian domain and well-posed evolution remain open.

The [compact stationary-Hessian analysis](reports/oblate-odd-stationary-radial-block-preparation-2026-11-28/README.md) proves that the original odd $N=3$, $m=0$ formal curvature Hessian at $\epsilon=1/100$ has no nonzero smooth compactly supported kernel on $(1,2)$, without imposing $Lq=0$. A negative-definite radial algebraic block reduces $Hq=0$ to a regular scalar second-order equation, and zero Cauchy data force the compact solution to vanish. This rules out the zero-lapse stationary shortcut only. Stationarity with a compensating lapse, general all-orders compatible data and well-posed Hamiltonian evolution remain open.

The [compact compensated-stationarity analysis](reports/oblate-odd-compensated-stationarity-2026-11-28/README.md) resolves the compensating-lapse case left open by the preceding stationary note. In the fixed odd $N=3$, $m=0$ sector at $\epsilon=1/100$, a smooth compact constrained configuration and a smooth Dirichlet lapse satisfying $Hq+L^*\alpha=0$ both vanish. The coupled radial system has a uniformly nonsingular principal matrix, and the endpoint collars supply zero Cauchy data. Equivalently, $\mathcal Q_c\cap\ker\mathcal A=\{0\}$ for the eliminated stationary equation. The general kernel of $K\mathcal A$, nonstationary all-orders data, a common invariant Hamiltonian domain and well-posed evolution remain open.

The [compact kinetic-injectivity analysis](reports/oblate-odd-compact-kinetic-injectivity-2026-11-28/README.md) proves that $K_{\rm eff}p=0$ forces $p=0$ for smooth compact momentum covectors in the fixed odd sector. Compact integration by parts turns the full shift Lie variation into a nonnegative curl integral, and the retained oblate descriptor has no nonzero compact closed profile. Combined with compensated stationarity, this gives $E_1\cap\ker\mathcal E=\{0\}$: any nonzero all-orders compact datum in this sector would have nonzero formal acceleration. The proof supplies no inverse bound or noncompact injectivity, and leaves existence of nonstationary all-orders data and well-posed evolution open.

The [local constraint projection and Dirichlet decomposition](reports/oblate-local-constraint-projection-2026-11-28/README.md) separate the eliminated configuration acceleration into a local support-preserving differential operator plus one scalar Dirichlet correction. On the first compatible compact space the correction vanishes, and both forces preserve support, including interior gaps. The ordered compact time-jet tests at zero initial momentum can therefore be written with powers of the local operator. The note also derives necessary conditions for already trace-preserving smooth trajectories and gives an untested differential graph identity that would construct an infinite-dimensional family of all-orders formal data. The graph identity, an invariant Hamiltonian domain and well-posed evolution remain open.

The [exact-field graph preparation](reports/oblate-compact-graph-identity-preparation-2026-11-28/README.md) gives a method for testing one sufficient all-orders construction over $\mathbb Q(r,\tau)$, with $\tau=10r\arctan(1/(10r))$. It requires variable-radius angular reconstruction, the full physical shift derivatives and all retained curvature rows. Exact vanishing of every differential-operator coefficient would construct a compact invariant graph; one regular nonzero algebraic witness would reject only that graph. The coefficients, identity and runtime remain unevaluated. This is a method preparation, with no new all-orders existence or Hamiltonian-flow result.

### Implemented action and clock repairs

The archived draft incorporates the citation corrections merged at `49de5fa7956dad447414c95726f53d5a2597136a` and replaces the failed Appendix A action with an explicit Einstein--Hilbert angular Galerkin **bulk** construction. The derivation varies all metric components before null gauge fixing and gives exact spherical and quadratic checks and a finite-amplitude nonspherical check. This reconstruction uses pointwise products of harmonic symbols. The archived fuzzy-product simulation uses a separate action. Finite-rank constraint closure, null-boundary quantization, and equivalence of the models remain open.

The clock now has a proved uniform oscillator lower bound and uses the actual total-occupation compression before exponentiation. With the stated area, rank, and classical-clock assumptions, a new proposition bounds the number of area sectors. Old unrestricted-occupation exponential estimates and the unsupported scalar-QEI attribution are retired. The recomputed vacuum second-moment bound at s=5000 is at least 0.9999989079 for a clock threshold twice its classical value.

- [Repair calculations and provenance](reports/repair-audit-2026-11-27/README.md)
- [Calculation supplement PDF](reports/repair-audit-2026-11-27/repair-calculations.pdf)
- Reproduce all seven checks: `python verification/repair_audit_20261127/run_all.py`

### Scope of the archived results

The next research objective is tracked in [GOAL.md](GOAL.md). The [first nonlinear-consistency checkpoint](reports/nonlinear-consistency-2026-11-27/README.md) supplies exact obstruction tests, an angular deformation candidate, and a reduced boundary-gluing example. The full completion tests remain open.

The [actual-action canonical analysis](reports/canonical-analysis-2026-11-27/README.md) now gives the derived ADM lapse/shift, a regular spatial Legendre map, and an exact nonzero primary-secondary bracket on explicit vacuum data. The scalar lapse Hessian has ranks 8 and 12 at $N=3,4$, with a general-rank proof. This is a result on the primary-secondary surface; tertiary stabilization and a physical degree-of-freedom count remain open. Reproduce its local checks with `python verification/canonical_analysis_20261127/actual_adm.py` using NumPy and SymPy.

The [first Dirac preservation test](reports/dirac-stabilization-2026-11-27/README.md) finds an instantaneous solution for all retained secondary constraints, including radial terms. It also proves that this fixed vacuum datum has no exact continuum Einstein development staying in the $N=3,4$ coefficient ansatz: a discarded trace appears in the spatial acceleration for every retained temporal rate. That calculation alone does not settle continued projected evolution or final constraint classification. Reproduce with `python verification/dirac_stabilization_20261127/stabilize_witness.py` (NumPy and SymPy).

The [second preservation test](reports/higher-order-consistency-2026-11-27/README.md) resolves the continuation question for that particular datum: no sufficiently smooth projected solution passes through it at $N=3,4$. A retained angular-shift constraint acquires a nonzero second time derivative independent of the remaining temporal rates. The earlier bracket ranks therefore remain primary-secondary-surface results and cannot be promoted using this witness to ranks on a final dynamically admissible surface. Other initial data and the final Dirac classification remain open. Reproduce with `python verification/higher_order_consistency_20261127/second_preservation.py` (NumPy and SymPy).

The [admissible-family calculation](reports/admissible-branches-2026-11-27/README.md) supplies an exact stationary oblate-Minkowski solution in the $N=3,4$ ansatz. Its angular-shift primary-secondary bracket is nonzero for sufficiently small nonzero oblateness, giving a Poisson rank lower bound of two on an actual retained trajectory. The full constraint rank and physical degree-of-freedom count remain open. This family approaches round zero-momentum data; it does not continue the excluded rank-one witness. Reproduce with `python verification/admissible_branches_20261127/oblate_branch.py` (NumPy and SymPy).

The [all-mode oblate calculation](reports/oblate-constraint-rank-2026-11-27/README.md) sharpens the result to exact temporal-Hessian ranks 18/26 and primary-plus-secondary Poisson ranks 36/52 for sufficiently small nonzero deformation. The rank proof includes all magnetic modes and the mixed secondary brackets. Its original failed lapse follow-up remains archived.

The [corrected lapse-preservation check](reports/oblate-lapse-consistency-2026-11-27/README.md) now passes. The defect was an unevaluated symbolic zero in a comparison; no harmonic coefficient or descriptor changed. Exact retained-gradient families and complementary radial forms give one/four redundant profile families and eight/twelve active linearized lapse channels at $N=3/4$, with a small-deformation proof on the stated continuous radial form extension. The common canonical boundary domain, surrounding nonlinear constraint stratum, final Dirac classification, and degree-of-freedom count remain open. Reproduce with `python verification/oblate_constraint_rank_20261127/lapse_prolongation.py` using NumPy and SymPy; the report gives the pinned-environment command.

The [second-order null preparation](reports/oblate-nonlinear-null-preparation-2026-11-27/README.md) derives a necessary nonlinear preservation test near the oblate solution, starting with one extra $N=3$ angular null direction. Its separately approved [single map/control check](reports/oblate-null-map-check-2026-11-27/README.md) now passes: nonlinear reconstruction, all eight discarded channels, and the full linearized Einstein evaluator agree with independent zero and nonzero controls. The test retains discarded temporal residuals. A finite coordinate-orbit leak alone is not a dynamical obstruction. The later responding-germ certificate supplies the admissible polar leg for a local mixed-parity test; it does not select a global canonical boundary domain.

The [complete all-magnetic coefficient atlas](reports/oblate-null-shift-atlas-pass-2026-11-28/README.md) now passes for all 78 retained inputs and 160 discarded labels for the three $N=3$ descriptors, with 459 nonzero rational-complex coefficients and seven independent control groups. Full angular and four-metric reconstruction, all 234 rotation zeros, and the transverse regression passed. This is coefficient-map evidence; Euler pairing on admissible histories remains a separate obligation. The [first failed invocation](reports/oblate-null-shift-atlas-reconstruction-failure-2026-11-28/README.md) remains preserved.

The [exact-comparison repair](reports/oblate-null-shift-atlas-normalization-preparation-2026-11-28/README.md) preserved the equations, catalog and resource limits. Its 31 mocked supervisor tests preceded the successful 77.870-second scientific invocation; no original residual was recorded in the failed attempt.

The [linearized-domain compatibility preparation](reports/oblate-linearized-domain-compatibility-preparation-2026-11-28/README.md) separates the lapse, shift and curvature-Hessian endpoint forms. It lists spatial Gram/complement regularity and constrained trace-preservation obligations; no common domain or new degree count is established.

The [spatial Gram proof](reports/oblate-spatial-gram-regularity-2026-11-28/README.md) now supplies the original spatial Legendre inverse at $\epsilon=1/100$ on $[1,2]$, with inverse norm at most $8/7$ in positive round-normalized units. It does not supply the shift-complement inverse or trace preservation. The separate [transverse mixed-tangent derivation](reports/oblate-transverse-mixed-tangent-preparation-2026-11-28/README.md) extends the accepted local obstruction to two transverse choices, each with $-1/2$ the longitudinal pairing. Those two choices are related by axial rotation; they provide no independent-constraint or physical-mode count.

The [fixed-shell shift-complement certificate](reports/oblate-shift-complement-pass-2026-11-28/README.md) now establishes $A_R(r)$ invertible throughout $[1,2]$ at $N=3$, $\epsilon=1/100$. All three magnetic blocks passed exact interval bounds on 251 cells, with all 16 controls passing in 330.204 seconds of supervisor time. Together with the spatial Gram proof and seven exact kernel directions, this fixes the 25-dimensional shift block at rank 18 and nullity 7 on this background. It does not establish a nonlinear function-space inverse, a common invariant boundary domain, or a final Dirac/physical degree count.

The [explicit shift-adjoint trace calculation](reports/oblate-shift-adjoint-traces-2026-11-28/README.md) now identifies the momentum traces that cancel the shift Green term for independently free retained endpoint descriptors: the mixed vector part of $c=W^{-1}p$ vanishes, and the retained angular trace moments of $Tc$ vanish. This is an individual boundary-form result; preservation under the full constrained flow remains open.

The [curvature-Hessian boundary derivation](reports/oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md) expands the remaining formal bulk-Hessian Green current, with its normalization and oriented endpoint flux. Zero endpoint values for both metric variations cancel this individual form with normal derivatives free. A retained axial example has zero lapse area trace but nonzero curvature-Hessian flux. This independently reviewed hand derivation does not supply bulk-compatible constrained endpoint data or preservation by Hamiltonian flow; its proposed coefficient checker remains unexecuted.

The [constrained trace-preservation analysis](reports/oblate-constrained-trace-preservation-preparation-2026-11-28/README.md) expresses the free-shift momentum traces as $p_\lambda=p_V=0$ and derives an exact necessary endpoint condition under full metric Dirichlet values and Dirichlet lapse values $\alpha=0$: in the $N=3$, $m=0$, odd polar sector at positive oblateness, the first momentum-trace equations require $X_1'=\alpha_1'=0$, where $\alpha$ is the lapse coefficient perturbation. The hand proof uses a strict weighted Cauchy-Schwarz inequality. That trace calculation alone supplied no bulk-compatible shell profile. The later first-tangency construction below tests the value-trace class; a stronger invariant common domain remains open.

The [fixed-shell odd-lapse certificate](reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md) now proves a positive reduced lapse form in the $N=3$, $\ell=1$, $m=0$ channel at $\epsilon=1/100$ throughout $[1,2]$. The five- and six-column Gram matrices pass a shared 30-cell cover with eight control groups and a negative Schur sign. The reduced scalar Dirichlet equation therefore has a unique solution for prescribed smooth sources. The original zero-slope conditions still require two source compatibility conditions. That certificate alone supplies no constrained shell witness; the later analytical construction below uses its inverse for the first-tangency test. An invariant common domain and final Dirac/physical degree count remain open.

The [first-tangency shell construction](reports/oblate-odd-dirichlet-first-tangency-preparation-2026-11-28/README.md) now shows that the stated value traces are insufficient. At original $N=3$, $m=0$, odd polar $\epsilon=1/100$ on $[1,2]$, a smooth nonzero datum has full metric Dirichlet values and free-shift momentum traces, and admits Dirichlet lapses satisfying the instantaneous compact-bulk equations through $\dot{\mathcal T}=0$. Every such choice fails first momentum-trace preservation because $X_1^\prime\ne0$ at the inner endpoint. This is an analytical result for that trace class; a stronger domain, subsequent evolution and final Dirac/physical degree counting remain open.

The [compact source-compatibility analysis](reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md) parametrizes all smooth compact odd configurations with $Lq=0$ by two free profiles. The affine lapse-source moment vanishes identically; the remaining condition is one linear functional. Its kernel is infinite dimensional and, at zero initial momentum, supplies compact lapses and compact instantaneous canonical velocities satisfying the compact-bulk equations through $\dot{\mathcal T}=0$. Two explicit local residuals decide whether that condition is automatic. The following point certificate resolves the nonautomatic branch; preservation under subsequent evolution remains open.

The [compact residual point certificate](reports/oblate-compact-residual-point-pass-2026-11-28/README.md) gives a strictly negative residual at $r=3/2$ in the original $N=3$, $m=0$, odd polar sector at $\epsilon=1/100$. Exact rational replay establishes $-5.292<\Delta_\lambda<-5.291$. The remaining compact-source compatibility functional is therefore nonzero: its kernel has codimension exactly one and remains infinite dimensional. At zero initial momentum, some compact constrained configurations admit a smooth bulk-compatible Dirichlet lapse but fail free-shift momentum-trace preservation. The compatible kernel supplies compact lapses and instantaneous velocities; its invariance under later evolution and a common strong domain remain open.

The [stationary seed preparation](reports/oblate-stationary-seed-preparation-2026-11-27/README.md) reduces one possible mixed-parity test to eight stationary radial profiles and the response $6\mathscr E_{X,4}-\mathscr E_{C_{\mathrm p},4}$. A known odd coordinate mode supplies the second parity; the even profile must still solve every retained linearized equation throughout an interval. The single approved [extraction attempt](reports/oblate-stationary-system-check-2026-11-27/README.md) stopped at its five-minute wall limit after five column-completion messages. It produced no operator export and did not reach the final controls; no assertion failure was reported. The separately approved [instrumented rerun](reports/oblate-stationary-system-recheck-2026-11-27/README.md) subsequently passed all eight columns and final controls in 463.842 seconds, exporting the exact three 23-by-8 radial coefficient matrices. All 22 retained rows and the separate discarded response are preserved; 772 independent quadrature comparisons pass. That operator export alone supplies no responding seed. The later independent direct-state certificate constructs a forward solution germ without completing the reduced-coordinate reconstruction.

The total occupation budget makes the specified radiative sector finite; the corner spectrum and budget remain model assumptions. Symbolic identities and known black-hole benchmarks test particular parts of the construction. They do not prove that the finite-state Hamiltonian, full constrained gravitational action, and sampled Euclidean model are equivalent.

The [fixed-deformation principal probe](reports/oblate-stationary-principal-2026-11-28/README.md) certifies rank four for the stationary second-radial-derivative block after the verified radial gauge removal. It does not solve the full differential-algebraic system. The [incomplete closure attempt](reports/oblate-stationary-closure-attempt-2026-11-28/README.md) and [reviewed retry preparation](reports/oblate-stationary-closure-retry-preparation-2026-11-28/README.md) preserve that distinction. A separately prepared terminal checker must verify all original equations and actual local regularity before any radial solution germ is claimed.

The [terminal-embedding timeout](reports/oblate-stationary-closure-terminal-timeout-2026-11-28/README.md) preserved three elimination checkpoints and clean shutdown at 900 seconds, without a closure export. A separate [kernel diagnostic](reports/oblate-terminal-embedding-probe-2026-11-28/README.md) passed in 117.565 seconds: the saved 6-by-14 constraint matrix has rank six and a verified eight-column algebraic kernel. This supports a terminal-algebra implementation repair; it does not establish constraint preservation, all original Euler equations, a solution germ, or a physical mode count.

The subsequent [full retry](reports/oblate-stationary-preservation-timeout-2026-11-28/README.md) completed the repaired kernel in 114.775 seconds but reached the 900-second limit during terminal constraint preservation. Its shutdown was clean and all partial evidence is preserved. The next repair changes only terminal preservation arithmetic; all original equations and the independent germ certificate remain required.


The next [terminal verification attempt](reports/oblate-stationary-dynamics-timeout-2026-11-28/README.md) passed exact constraint preservation and all 22 original retained-row checks, then stopped at 900 seconds while constructing reduced dynamics. Its authenticated intermediate state is preserved; full dynamics reconstruction, the discarded response, and interval/germ certification remain unfinished.


The [exact-field dynamics attempt](reports/oblate-stationary-field-dynamics-timeout-2026-11-28/README.md) reduced the original-row check to 50.614 seconds and completed KM in 240.467 seconds, but stopped at the 900-second limit during differentiation of the embedding. The next invocation extends the wall budget with scientific code and checks unchanged. Reduced dynamics, response and interval/germ certification remain open.

The [shared local weak-form validation](reports/shared-oblate-weak-validation-2026-11-28/README.md) now passes all eight batches for the original Paper I action: representative exact sampled potential/lapse/Green checks, three fixed symbolic gauge vectors, and nonzero sign/ablation controls. This is separate supporting evidence; it does not certify the stationary DAE, a physical radial domain, an admissible seed, or nonlinear consistency.

The [independent direct-state check](reports/oblate-stationary-state-germ-interval-timeout-2026-11-28/README.md) subsequently passed exact kernel, preservation, physical-lift and all-22 retained-row identities, and found a formally nonzero discarded response. It reached its 900-second limit during the physical-radius interval search, so that invocation certified no physical minor or responding germ. The [conditional linkage note](reports/oblate-stationary-nonlinear-linkage-preparation-2026-11-28/README.md) records the local nonintegrability implication subsequently applied to the completed germ certificate.

With matched measured zero-coupling controls at fixed scalar self-interaction, the strongest tested coupling reduces the matrix model's traceless-field variance Q2 by **47.68% to 48.02%** across four ranks. A larger lattice at rank 24 gives **47.621%**, a change of **−0.060 ± 0.047 percentage points**. This supports persistence over the tested volume change, not an exact universal percentage or a continuum extrapolation.

Extended local collective moves improve local-area diagnostics at ranks 32 and 48: rank-normalized split-R-hat is **1.0098** and **1.0021**, respectively. The larger-lattice rank-24 run has well-sampled roughness but poorly mixed local area (**R-hat 1.3268; bulk ESS 20**). The main four-rank comparison still uses archived summaries for the coupled ensembles. The matrix exponential is positive by construction; positivity alone does not demonstrate the absence of spacetime caustics.

The six Lean files certify their encoded algebraic identities and conditional implications. Their physical hypotheses and the identification of abstract variables with gravitational operators require separate arguments. In particular, the conditional Appendix E.2 lemma assumes the relevant implication rather than formalizing the Hilbert-algebra reconstruction.

### Build the archived manuscripts

Use a TeX distribution with `revtex4-2`, AMS packages, `graphicx`, `bm`, `mathrsfs`, `microtype`, and `hyperref`:

```bash
pdflatex paper.tex
pdflatex paper.tex
pdflatex paper_reading.tex
pdflatex paper_reading.tex
```

In Overleaf, select `paper_reading.tex` or `paper.tex` as the main document. A separate concise Science submission can be prepared once its scientific claims and main/supplement split are settled.

### Reproduce the archived manuscript figures

After reproducing the repair calculations above, the canonical builder produces all 11 figures as vector PDF, editable SVG, and PNG previews. It reads archived results and evaluates the displayed deterministic formulas in memory; it does not launch GPU jobs or overwrite numerical result files.

```bash
python verification/plot_manuscript_figures.py
python verification/closure_20261129/generate_paper1_bridge_figure.py
python verification/closure_20261129/generate_paper1_wave4_figure.py
pytest -v verification/closure_20261129/
```

Install `numpy scipy sympy matplotlib`. The pair-amplitude panel explicitly enforces the two-particle cost `2*omega <= B`; the old archived single-particle-cutoff JSON is preserved for provenance. The Schwarzschild spectrum is recomputed on the documented grid. Legacy benchmark plotting files supply some panel data to the canonical builder; run the canonical builder to reproduce the manuscript layout.

- [Figure captions and source mapping](figs/README.md).
- [Captioned figure review](figures_review.pdf), built from `figures_review.tex`.
- The main text now explains the original proposal, the continuum gaps, and the added model assumptions without requiring the source paper beside it. Detailed source-section and equation locations are in an appendix.
- Six main figures emphasize the construction and evidence; five additional benchmark figures appear in the appendix. Sampling diagnostics distinguish roughness from local area, and captions separate model tests from continuum claims.

### Simulation and formal sources

- `verification/modal_fsg_hmc.py`: Modal simulation driver, including the follow-up local collective moves.
- `verification/analyze_followup_hmc.py`: follow-up statistics and diagnostic calculation.
- `verification/modal_hmc_followup_batch1_results.json` and `verification/modal_hmc_followup_b2_both_results.json`: raw follow-up results.
- `lean4/`: six Lean modules, with 50 selected statements cataloged in the manuscript.
- `figs/`: vector PDFs and editable SVGs.
- `reports/`: historical reviews and the targeted follow-up report. The manuscript and this README reflect the newer numerical results.

To check the Lean files using the archived toolchain version (4.36.0):

```bash
for f in lean4/*.lean; do
  lean "$f"
done
```

GPU runs incur compute charges and are separate from figure generation. Consult the driver and follow-up report for the specific run configurations.

The [cached direct-state attempt](reports/oblate-stationary-state-germ-serialization-failure-2026-11-28/README.md) passed 19 controls and all exact identities, then selected a responding interval candidate at radius 1 with 25 arctangent terms. It failed while converting a determinant interval endpoint beyond Python's 4,300-digit limit and exported no physical certificate. The narrow serialization repair preserves the exact equations, interval arithmetic, search order and resource limits.

The [completed direct-state retry](reports/oblate-stationary-state-germ-pass-2026-11-28/README.md) exports an authenticated physical certificate at $r_0=1$. Exact kernel, preservation, profile-lift and all-22-row identities pass; rational interval arithmetic separates all 57 proof denominators, an original rank-six constraint minor and the selected response numerator using the same 25-term arctangent enclosure. The second free initial coordinate supplies the responding germ. The run passed 20 mathematical controls in 262.778 seconds of supervisor time, with 229.875 MiB peak sampled process-group RSS and clean shutdown. The [input-domain audit](reports/oblate-stationary-input-domain-audit-2026-11-28/README.md) supplies the analytic interpretation of the pinned inputs. The new manuscript proposition combines this certificate with the existing odd coordinate leg and Noether identity to exclude exact retained families with that specified mixed tangent, including arbitrary time-dependent second-order corrections. It makes no global-boundary, $N=4$, final Dirac or physical-mode-count claim.

The [stabilization](reports/oblate-constraint-stabilization-preparation-2026-11-28/README.md) and [common-domain](reports/oblate-common-domain-preparation-2026-11-28/README.md) reports record reviewed analytical preparation. They specify the remaining null-shift compatibility maps and distinguish the original lapse-adjoint boundary flux from the two-Hessian flux. The selected [endpoint validation](reports/oblate-lapse-endpoint-pass-2026-11-28/README.md) now passes all 11 cases and eight controls in 7.897 seconds of supervisor time, using the retained quadrupole on the fixed oblate shell $[1,2]$. It checks both Green identities, oriented Dirichlet fluxes, angular pole and clamped controls, and sign/factor defects; its exact sign samples are at $x=0$. The coefficient atlas is now verified; the full quadratic Noether pairing on admissible histories remains open. A reduced $H^1_0$ form extension and these endpoint checks do not establish an invariant domain for all canonical generators, and the local nonintegrability result does not determine the intrinsic geometry of the exact solution set or a final Dirac count.

### License

See the [MIT License](../LICENSE).
