# A common classical and quantum gravitational construction

## User's objective

Calculate finite-N one-loop four-graviton amplitudes with Gaunt interactions
and their controlled physical large-N limit; derive the gravitational corner
states and their dynamics; construct the Euclidean--Lorentzian relation from
the same dynamics. These are three parts of one theory, not independent toy
examples. **The objective is active and has not been achieved.**

The [common-regulator proposal](reports/common-regulator-bridge.md) removes an
operation-order mismatch by evaluating the complete angular contractions of
one metric-coefficient Galerkin action. This is a proposed revision of Paper
II's repeated binary-product prescription, not an equivalence already proved
between the historical models. It does not, by itself, define the quantum
measure, constraints, or gravitational boundary Hilbert space.

## What completion requires

1. **A defined common theory.** Fix the coefficient-to-metric map, complete
   Gaunt tensors, canonical constraints and their classification, boundary
   action, physical state space, quantum measure, and the meaning of any
   occupation restriction. If a regulator changes, describe the change and
   redo the affected calculations. Gauge fixing cannot silently substitute a
   different theory.
2. **The requested amplitudes.** Define the finite-volume/rank observable and
   its relation to asymptotic scattering; derive all required vertices,
   determinants and intermediate states from item 1; evaluate the one-loop
   four-graviton observable, including rational contributions where relevant;
   check unitarity cuts, factorization, the applicable symmetry identities and
   the matching Einstein benchmark. Separate infrared subtraction,
   ultraviolet regularization and renormalization. Demonstrate convergence at
   fixed physical kinematics, not merely fixed harmonic number on a sphere
   whose radius is changing. A bare trace-log formula or a scalar loop is not
   this result.
3. **Dynamical corner states.** Pull back the chosen gravitational boundary
   and joint action, derive its symplectic structure and charges, impose the
   actual reduction/gluing constraints, quantize with a specified positive
   inner product, and derive the spectrum, multiplicities and Hamiltonian.
   Explain the origin of any finite dimension and relation to area. Chosen
   spin labels, entropy-matching degeneracies or a two-state gluing example
   do not complete this task.
4. **Euclidean--Lorentzian reconstruction.** Derive the Euclidean measure or
   transfer operator from that physical Hamiltonian and prove the needed
   positivity, semigroup/sewing, analytic continuation and unitary real-time
   evolution. Establish the observable map to any claimed simulation.
   Hermiticity of a separately chosen finite matrix is not enough.
5. **Controlled limits.** State which cutoffs are fundamental and which are
   regulators; control angular, radial/time, occupation, volume and infrared
   limits separately. Recover the classical Einstein regime and the
   appropriate quantum effective-theory predictions without assuming the
   desired microscopic completion.

## Wave 5 Curated Unification Update (2026-11-29, Working Draft v0.5.2)

Four additional independently red-teamed and curated Wave 5 unification packages
(`reports/wave5-unification-2026-11-29/` and `verification/wave5_20261129/`,
`38/38` red-team findings verified `FIXED`, all `overall_pass = true`; `52/52`
local CPU tests passing with `0` skips under `uv`+Clarabel and `51 passed, 1
skipped` under bare system Python alongside `85/85` Wave 3, `26/26` Wave 4, and
`37/37` Wave 5 pillar tests = `200/200` total, zero GPU/Modal launches)
complement the three Wave 5 pillars below while maintaining strict `R0`--`R4`
regulator separation and explicit open unification frontiers:

1. **Single 4D cavity action, exact DtN boundary flux, non-quadratic 2D Weyl,
   and zero-$Q^7$ pure-GR HMC**
   ([Track 1 report](reports/wave5-unification-2026-11-29/track1-unified-action-hmc.md)):
   replaces Wave 4's phenomenological $W_{\mathrm{gr}}$ surrogate (`64.90%`
   mismatch) with exact Lichnerowicz--York surface flux $-\partial_r\psi|_{\partial B}$
   (3rd-order FD $\le 7.95\times 10^{-9}$, independent hi-res PDE $\le 1.80\times 10^{-7}$),
   fixes exact $U_q(\mathfrak{sl}_2)_k$ coproduct/star-unitarity ($\le 4.78\times 10^{-16}$,
   raw `expm` $G_q$-unitarity `1.36e-13`), and confirms $O(\ell_{\mathrm{P}}^2/A_*)$
   decoupling (`-1.003`, `-1.001`, `-1.001`) across both $B_2$-even and $B_2$-odd
   states (`n_lad = 48`). Solves true non-quadratic 2D $(E_2,B_2)$ PDE Weyl
   quantization (`9,604` 4D Gauss--Hermite solves, `E0 = 2.198137`, `gap1 = 1.807450`,
   `gap2 = 2.311335`; $D_{2\mathrm{d}}=22$ `2.199955` vs quadratic proxy `4.388x`
   overestimate at $p=(10,10)$), runs `80,000` zero-$Q^7$ pure-GR HMC trajectories
   (`max Rhat = 1.00053`, true-gradient SD `1.00031`/`1.00015`, exact 2D transfer
   operator OS positivity with `0` negative eigenvalues through $N_H=12$, $>20\sigma$
   rejection of both Lee--Wick `m_g=12` and Ostrogradsky `m_g=25` Stelle $R^2$
   controls), and proves curved non-minimal $\alpha_{\mathrm{gf}} \in \{0.5, 1.0,
   1.5, 2.0\}$ Ward invariance ($\le 1.55\times 10^{-13}$) plus exact anisotropic
   3D Poisson--Bessel $R_*\to\infty$ recovery (signed lattice match $\le 1.56\times 10^{-4}$).
2. **Unitary UV completion bakeoff (`U1`--`U3`) and 2-loop Goroff--Sagnotti
   $I_3 = C^3$ audit**
   ([Track 2 report](reports/wave5-unification-2026-11-29/track2-unitary-uv-2loop.md)):
   adjudicates three UV candidates across 8 gates and 8 non-circular tampers:
   **falsifies** Lorentzian entire-function `U1` above $\Lambda$ (`Re B = -9.45e9`,
   `4.70e5x` unitarity breach, adaptive `mp.quad` UHP complex ghost poles at
   `12.634 + 3.874i` and `12.699 + 8.266i`, `res <= 9.90e-23`; `U1b` `2.69e43`
   and `22.39x` Cerulus--Martin violation); validates perturbative on-shell
   linear-Regge/modular `U2` ($D=4,10$ positivity through $n=30$, `140` dps,
   KLT $\mathcal{M}_3^{\mathrm{het}}(+++)=0$ with tree $\alpha' R_{\mathrm{GB}}^2$
   only, clean cutting-plane Clarabel $Q$-SDPs `g0 <= 100.32`, `g2 <= 334.75`,
   `0` dense viols, genus-1 $\mathrm{Vol}(\mathcal{F})=\pi/3$ and genus-2 Siegel
   $\det\mathrm{Im}\,\Omega \ge 9/16$, honestly graded `DOMAIN_LIMITED` on pure-GR
   1-loop logs `G3` and 4D off-shell cavity embedding `G8`); validates `U3` dual
   QM unitarity (`8.90e-16`) while **falsifying** it as a direct 4D flat bulk
   (`0` Weyl components in 2D SYK/JT, $h_1 = 3.7735$); and audits 2-loop $I_3=C^3$
   ($\int_{\mathrm{EH}}\sqrt{g}\,I_3 = 1536\pi^2/(7a^2)$ to `2.10e-16`, $D=6$
   Lovelock counterexample, $G^{\mu\nu}X_{\mu\nu}$ trace reduction `4.03e-15`,
   live `100%` Ricci-flat obstruction, $\mathcal{M}_3^{+++}/[\cdot]^6 = +3/4$,
   with $\frac{209}{2880(4\pi)^4}$ tagged as a quoted literature benchmark).
3. **Spherical braid commutant, entangled corner dynamics, and 4D Cartan
   Palatini--Holst Chern--Simons derivation**
   ([Track 3 report](reports/wave5-unification-2026-11-29/track3-braid-corner-cs.md)):
   proves the homogeneous spin-$1/2$ Schur-Braid No-Go ($\dim\mathrm{End}=1$)
   via full $d^2$ superoperator spectra across all 16 $(k, N_p)$ pairs
   ($\sigma_{\min>0} \ge 0.6279$, plus live $N_p=12, k=3$ CPU check), constructs
   reducibility escapes and entangled non-commuting $B_6(S^2)$-invariant dynamics
   (`S_vN = 0.3512`, raw OS `-2.08e-15`), eliminates fusion dropout in the coupled
   toy cavity (`23.1%`/`73.9%`, isolated `X_q` slope `-2.000` vs `-1.000`,
   `778.9x` worse for fixed $O(1)$), and derives via 4D Cartan Palatini--Holst
   GR exact boundary orientation $\partial M = -S$ and slicing-boost positivity
   $c^2(1+\gamma^2) < 1$ (excluding Kerr--Schild $\gamma \ge 1$ and all
   Painlev\'e--Gullstrand $c=1$) while retracting real-$\gamma$ 4D Lorentzian
   de~Sitter bulk Kodama (`62.4%` $S^3$, `107.5%` FLRW), verifying 16/16
   continuous Goldman polytopes, 50-digit Immirzi roots ($\gamma_0^{\mathrm{ENP}}=0.274067$,
   $C_{\mathrm{Verlinde}}=1.934955$), and microcanonical DP log exponents (`0, -1.5, -0.5`).
4. **Dynamical 3+1 Bondi--Sachs collapse, $\ell=2$ QNMs, converged greybody
   emission, and dual PSSY Page curves**
   ([Track 4 report](reports/wave5-unification-2026-11-29/track4-dynamical-collapse-page.md)):
   evolves outgoing nonlinear Bondi--Sachs scalar plus $\ell=2$ GW collapse
   (`1.25e-5 -> 4.46e-8` at $N_r=512$, central-origin gauge disclosed), confirms
   exact scaled-$R_0=3w_1$ Choptuik invariance (`0.0 <= 1e-5` vs `0.104%` fixed-$R_0$),
   verifies ingoing AH area growth (`2.3425x`) and Penrose margin (`+0.1437` vs
   `-15.83` phantom `AT5`), real-time $\ell=2$ RW/Zerilli isospectrality
   (`2.19e-4`, Leaver `<= 0.092%`) and $t^{-7}$/$t^{-8}$ Price tails, converged
   greybody emission (Page 2013 $\gamma_{\gamma+g}$ to `0.0040%`, IR Wronskian
   `1.75e-10`), explicit Phase I-to-II splice disclosure (`25.69%` backscatter,
   `+0.571%` tail), monotonic GSL (`0 -> 103.73` nats), and dual unconstrained
   ($\ln D_{\mathrm{punct}}$, $t_{\mathrm{Page}}/t_{\mathrm{evap}}=0.4801$ theory)
   and exact $SU(2)_4$-singlet Verlinde ($\ln D_{\mathrm{Verlinde}} = S_{\mathrm{BH}}-\ln 6$)
   planar PSSY Page curves purifying cleanly to `0.0` nats (`<= 2.22e-16` excess)
   vs naive Hawking's `+103.73` nat breach.
5. **Tightened Minimal Irreducible Postulates and remaining open unification
   frontiers**
   ([Wave 5 synthesis](reports/wave5-unification-2026-11-29/wave5-redteam-provenance-and-synthesis.md)):
   explicitly separates classical Palatini--Holst derivations from imported
   $SU(2)_k$ CS/WZW quantization theorems and tightens `P3` to require
   $c^2(1+\gamma^2) < 1$ and static $c=0$ scoping for real-$\gamma$ de~Sitter.
   Four open frontiers remain: nonperturbative 4D off-shell UV embedding of `U2`
   into 3+1 cavity $\mathcal{Y}_+$, $D=10\to 4$ compactification moduli
   stabilization and explicit 4D non-SUSY genus-2 amplitudes, microscopic
   derivation of postulates `P1`--`P3` from smooth 4D quantum gravity, and
   interior $r=0$ singularity resolution plus microscopic Lorentzian bulk-to-corner
   Page evolution.

## Wave 5 Update (2026-11-29, Working Draft v0.5 / v0.5.1)

Three independently red-teamed Wave 5 pillars (`reports/wave5-unified-2026-11-29/` and
`verification/wave5_20261129/`, `37/37` local CPU unit tests passing alongside
Wave 3 `85/85` and Wave 4 `26/26` = `148/148` total local CPU tests, zero GPU/Modal
launches; all red-team `REAL_ISSUE`s resolved) extend Items 1--5 while preserving strict
regulator non-equivalence and explicit open frontiers:

1. **Covariant 4D ADM Pauli--Villars one-loop audit and Route C pole structure (`W4-1-FIX`)**
   ([report](reports/wave5-unified-2026-11-29/w4-1-fix-covariant-adm-oneloop-report.md),
   [audit](reports/wave5-unified-2026-11-29/w45-redteam-w41-report.md)):
   43-GPU H100 run (`ap-NkuE9qdDo33bVr5IR5W4H8`, `503.76 s`, `499` configs, `7/7` CPU
   tests) fixes `ADMJetND(4,3.0)` subspace projection (`3.59e-15`; `H5+H6` `3.19e-14`),
   executes genuine 24-slice `hv_5pol_4d` `H5+H6` (`-0.02843i`, `159.88x` BDDK at `M_pv=2.5`)
   alongside `fdh_2pol` (`-0.01841i`, `103.54x`, `92.85%` boost noninvariance), fixes the
   Test 1 tamper baseline (`M_pv=2.5`), eliminates the unsplit `(300,500)` self-energy
   positive artifact via $|\vec k_p|=1.057124$ cusp split + `(1000,2000)` (`98.94%` `hv4`,
   `99.86%` `fdh` within `3.87e-5` `fp64` floor), reconciles Darboux `+(d/12)`/`+(d/24)`
   across `d=3,4,5` (`0.13%--1.11%`), verifies `[80,160]` `21,226x` PV suppression,
   `196,828x` nonuniform IR blowup, `0.15`-ball `+0.006680/m_IR` CM pinch, `-1.181% -> -0.020%`
   tightened `s_cut_im`, `ortho_err = 6.74e-14`, `[40,80]` `316.8x` collapse, and
   `i_eps=0.10` `41x--149x` Route C `--++` pole suppression (`L2 0.7895 -> 0.0984`).
2. **Palatini--Holst corner dichotomy, resolved GL FGNP, and Type $\mathrm{II}_1$ GSL (`W4-2`)**
   ([report](reports/wave5-unified-2026-11-29/w4-2-corner-action-report.md),
   [audit](reports/wave5-unified-2026-11-29/w45-redteam-w42-report.md)):
   `13/13` local CPU tests pass: solves all $24\times 24$ 4D Palatini--Holst $+\Lambda$
   connection equations ($\le 2.79e-16$), proves the $\gamma=\infty$ $\mathrm{Diff}(S^2)$
   Type $\mathrm{II}_1$ dichotomy vs.\ finite-$\gamma$ $U_q(\mathfrak{sl}_2)_k$ CS
   symplectic structure (`<= 1.06e-12`, `2,486` Pentagons), replaces coarse trapezoid
   FGNP integration with piecewise $54\times 120$ log-clustered Gauss--Legendre (`1.00000880 S_BH`
   for $N=4$ at $A_*=10^6$ vs.\ $2.2390$ extensive pole blowup), and establishes $M=4\to 16$
   / A100 $M=12$ (`ap-YUbEVXQiDyx83jDvQVFZAJ`, `3.42e-5`) UV-finite Type $\mathrm{II}_1$
   entropy and Generalized Second Law ($\Delta S_{\mathrm{gen}}\ge 0$ across squeezed cooling).
3. **$3+1$ non-time-symmetric ($K_{ij}\neq 0$) constraints and dynamical Bondi--Sachs collapse (`W4-3-FIX`)**
   ([report](reports/wave5-unified-2026-11-29/w4-3-fix-dynamical-collapse-report.md),
   [audit](reports/wave5-unified-2026-11-29/w45-redteam-w43-report.md)):
   4-GPU H100 run (`ap-Xnqy4S4VtE9WFXRl1o5xJ1`, `246.75 s`, `62` configs, `17/17` CPU tests)
   fixes Levi--Civita transpose (`0.0` torsion), achieves $108\times\text{--}311\times$ 3D FD
   convergence with $E_{\mathrm{BY}}^{\mathrm{NL}}\le 0.8166$ obeying Penrose across 12 spinning
   models (vs.\ `4.40` linearized tamper), verifies AC Bondi--Sachs Christodoulou memory
   (`1.575e-3`) and rational Route C $O(N^{-10.03})$ vs.\ Fuzzy $6j$ $O(N^{-5.88})$, confirms
   uncapped dispersal across $2m/r=1.55$, and restores true $G_t$ in ingoing Bondi--Sachs
   for $O(dy^4)$ 4D FD Ricci convergence (`1.73e-6`), monotonic $\Delta A_{\mathrm{AH}}=+2.722e-3$,
   `0.42%` $\ell=2$ QNM, `0.93%` horizon flux balance, and self-contained $\Delta S_{\mathrm{gen}}=+7.50e-4>0$.

## Wave 4 Update (2026-11-29, Working Draft v0.4)

Both independently red-teamed and curated Wave 4 packages
(`reports/wave4-unification-2026-11-29/` and `verification/wave4_20261129/`,
`26/26` local CPU unit tests passing under both `pytest` and `unittest discover`
alongside `85/85` Wave 3 tests = `111/111` total, zero GPU/Modal launches;
all `14/14` red-team curation findings resolved, `0` falsified claims) advance
Items 1--5 while preserving strict regulator non-equivalence and explicit open
frontiers:

1. **Covariant background-field higher-order Pauli--Villars + finite-rank 4D
   spectral one-loop EFT regulator**
   ([report](reports/wave4-unification-2026-11-29/covariant-pv-finite-rank-1loop.md)):
   resolves every Wave 3 3D-cutoff one-loop obstruction perturbatively below
   $M_{\mathrm{PV}}$ ($E \ll M_{\mathrm{PV}} \ll \Lambda_{\mathrm{spec}}$)
   directly from $\Delta^{(2)}[\bar{g}] - 2\Delta^{(1)}[\bar{g}]$ with zero
   circularity (`0` analytic reference calls in AST across 11 core evaluators):
   exact SymPy operators and Seeley--DeWitt $a_0=2, a_1/\bar{R}=-23/3, \frac{1}{2}a_2$,
   5-helicity tree equivalence (`<= 4.75e-14`), continuum ($\Lambda_{\mathrm{spec}}=\infty$)
   zero mass shift (`3.16e-14`), 2-pt/4-pt Ward (`<= 6.90e-12`), and extreme-boost
   Lorentz invariance (`|\vec{\beta}|=0.6015`, `7.13e-12` / `1.51e-11`);
   finite-rank radial $P_R$ symmetry residuals suppressed as $\Lambda_{\mathrm{spec}}^{-8}$
   to `1.17e-9..3.73e-9` at ratio 16 for 6-ghost PV (vs. `9.24%..371.4%` for
   3-ghost, with 600-cell $N_{4\mathrm{D}}=10$ explicitly scoped to UV tails and
   shifted polynomials); non-circular 75-partition derivation of `++++`
   ($N_{\mathrm{eff}}=10-8=2$, `8.34e-5` at $M_{\mathrm{PV}}=80$, `2.15e7x`
   sharp-ball boundary-error drop, honest full-range $p=8$ `1.496%` plateau vs.
   $p=12$ `0.294%` at ratio 12); covariant 4D IR eliminating the CM pinch
   (`1.34e-11`), recovering Weinberg Re (`0.436%`) and Im (`0.0077%`) slopes,
   matching the true massive-graviton optical theorem (`<= 7.16e-11`), and
   reproducing the complete Dunbar--Norridge Eq. (5.8) real part including
   $R_{\mathrm{DN}}(1682,5303,7422)$ across 5 angles to `2.03e-7..3.22e-6` with
   zero free constants (scale invariance `1.30e-6`), plus `6/6` decisive negative
   controls. **Explicitly non-unitary above $s > 4M_{\mathrm{PV}}^2$** (EFT
   regulator below $M_{\mathrm{PV}}$, not a unitary UV completion; two-loop and
   nonperturbative finite-rank covariance remain open).
2. **Zero-$Q^7$ pure-GR Brown--York cavity quantization and $SO(3)$-equivariant
   Berezin--Toeplitz $\otimes\, U_q(\mathfrak{sl}_2)_k$ unification**
   ([report](reports/wave4-unification-2026-11-29/bulk-corner-relativity-unification.md)):
   eliminates the ad-hoc $O(\kappa^5 Q^7)$ bulk wall on $B_{R_*}$ via
   `cond = 1.0` orthogonal-sine/cosine Weyl + strictly PSD self-adjoint
   $\hat p_D^2$ spectral brackets (`E0 = 0.991418` `E2`, `1.252454` `B2`, RS PT
   `0.337%`/`0.368%`, total $\hat H_{\mathrm{Weyl}} > 0$ through
   $\hbar_{\mathrm{eff}} = 5.0$ vs. bare $H_2+H_3+H_4$ plunge `-432.16`, honest
   kinetic-only $\hat K_{\mathrm{Weyl}}$ small negativity and Weyl-vs.-LB spread
   disclosed), converged 2D $(E_2,B_2)$ quadratic-kinetic `Q24x28`/`D_2d=22`
   (`2.289029`) plus direct nonlinear $p\neq 0$ self-binding (`c04_EB = -0.1186`,
   calibrated `2.2117`), and live pure-GR unified models (`U1-GR`, raw `expm`
   `U2-GR` $G_q$-unitarity `1.09e-12`, unrounded continuous-spectrum Type
   $\mathrm{II}_1$ `U3-GR` OS RP `+5.396e-3`). Upgrades Cartan $SO(3)$ breaking
   and 1-sided Moyal $O(1/N)$ EP breaking to $O(1/N^2)$ Raychaudhuri (`-1.975`),
   Witt--Jacobi (`-1.977` through $N=64$, $N=4$ $\mathrm{Cl}_5$ proof), and
   operator-level Jordan monopole Berezin--Toeplitz EP (`-2.005`/`-2.000`, exact
   monopole theorem `5.51e-14`; saturated cap $N=200,j=20$ sign flip `-0.0885`
   and `17.1%`/`25.9%` split honestly reported); replaces trivial Casimir and
   synthetic gluing proxy with $\Delta_{\mathrm{FS}}$ on $\mathrm{End}(V_{3/2})$
   (`gap1 = 0.9255`, Jones spherical braid localization contrast), genuine
   $U_q(\mathfrak{sl}_2)_k$ ($G_q>0$) + pure-GR $\hat H_{\mathrm{BY}}$ 3-diamond
   $F$-move (`7.08e-16`), `1 -> 2 -> 4` subdivision (`A^-0.814`), 5-helicity KLT
   decoupling (`A^-0.9965`), and `8/8` non-circular deconfounded tampers
   (including Stelle ghost pole `AT7`).
3. **Minimal Irreducible UV Postulates and remaining open frontiers**
   ([synthesis](reports/wave4-unification-2026-11-29/wave4-redteam-provenance-and-synthesis.md)):
   three earlier postulates are eliminated ($Q^7$ bulk wall, Cartan $SO(3)$
   breaking, IR 1-sided Moyal $O(1/N)$ EP), leaving four explicitly declared
   irreducible UV postulates (Planck cutoff $N^2\sim A_*/4\pi G\hbar$ with
   $j\ll\sqrt{N}$; compact/$q$-deformed corner with $d_0\ge 2, G_q>0$; extensive
   $\gamma_\eta\propto A_*/\ell_{\mathrm{P}}^2$; covariant 4D bulk 1-loop UV
   regulator) and four honest open frontiers (unitary UV completion above
   $M_{\mathrm{PV}}$ & 2-loop finite-rank covariance; non-phenomenological
   $\partial_r\psi|_{\partial B}$ bulk--corner coupling & full multi-mode
   non-quadratic Weyl quantization; microscopic derivation of discrete pixels
   and Jones-braid $S^2$ localization from smooth ADM; full 3+1 dynamical
   strong-gravity evolution/evaporation).

## Unified Wave 3 Update (2026-11-29)

All seven curated Wave 3 research tracks (`reports/unified-sprint-2026-11-29/` and
`verification/unified_20261129/`, `85/85` local CPU tests passing with zero
remote GPU launches under default test execution; archived GPU fixtures kept as
read-only provenance records) establish verified calculations, falsifications,
and an explicit epistemic separation across Items 1--5:

1. **One-loop four-graviton ADM calculation and independent red-team audit**
   ([report](reports/unified-sprint-2026-11-29/oneloop-4pt-amplitude-and-audit.md)):
   confirmed independent 15-block Wick combinatorics (`1.82e-15`), pointwise
   $s,t,u$ 2-particle unitarity cuts (`2.84e-11..5.51e-11`) with 5/5 negative
   tamper failures (`5.0%--59.9%`), crossed $t$-channel Dunbar--Norridge
   non-box EFT matching (`0.32%--1.31%`), Yukawa-screened optical theorem
   (`0.081%--1.15%`), real-polarization Hermiticity (`0.0`), individual Bose
   swaps (`<= 1.05e-15`; simultaneous `(1,2)<->(3,4)` on `++++`: `4.864e-4`),
   Darboux $\det M(q)^{-1/2}$ absorption (`1.55e-15`), and true 3D-integrated
   $H_6$ It\^o-vs.-Weyl shift (`1.136%` at $\Lambda=4$ to `0.131%` at
   $\Lambda=8$); **falsified** naive 3D spatial/Yukawa cutoffs on the
   $H_3+H_4$-only `++++` rational term (`728x` wrong sign), boost invariance
   (`43.71%`), massless graviton self-energy ($\Pi^{(1)}(0) \propto \Lambda^4$
   plus `-0.00283 Lambda^2` from on-shell $E_p^2\Sigma_{PP}$), and Weinberg
   real-part IR slope (`86--90%` fitted shortfall under collinear-clustered
   $S^2$ quadrature and 3D Yukawa regularization, $O(m_{\mathrm{IR}}^2\Lambda^4)$
   UV--IR mixing, and CM-frame `+0.00668 / m_IR` double instantaneous
   Coulomb-gauge pinch); clarified that the 4D 3-ghost Pauli--Villars `++++`
   restoration (`6.75e-5` at $M_{\mathrm{PV}}=80$) is a covariant 4D BDDK
   massive-scalar-box control benchmark (`hep-th/9811140`), not an ADM
   reduced-TT PV loop.
2. **Matter coupling and universal Equivalence Principle**
   ([report](reports/unified-sprint-2026-11-29/matter-coupling-and-equivalence-principle.md)):
   coupled real scalar ($m \in \{0, 0.65\}$) and axial-null Maxwell $A_v = 0$
   fields to the affine Bondi--Sachs action (`det K_c = -16 k_v^{10}`),
   matching all 25 tree 4-point channels (`<= 6.52e-12`), 5-point KLT
   (`2.60e-12`), universal Weinberg soft EP across all 8 fitted ratios
   (`2.75e-12`, single global sign `+1`), Cachazo--Strominger subleading
   factor $S^{(1)}$ (`2.30e-9`), and dual diffeo/$U(1)$ Wards
   (`<= 2.45e-15`; 11-field `A_u` tamper `156.1%` complex $q_{\mathrm{ref}}$
   shift vs `5.46e-14`), preserving exact EP and Ward identities under Route~C
   $P_N(f\cdot g)$ for sub-threshold modes (`j_ext/N <= 0.49`, EP at `0.45N`
   with `0` truncated channels, `<= 5.09e-15`; sufficient bound $j_{\mathrm{ext}} < N/2$)
   with breakdown above $N/2$ (associativity at $j=N/2=12$, tangent-patch breakdown measured at $0.52 N$).
3. **24D Brown--York cavity compactness and IR-regular / Dirichlet--Bessel
   scaling** ([report](reports/unified-sprint-2026-11-29/a3-b1-cavity-scaling-and-compactness.md)):
   verified `0 / 2,612` Brown--York / Yamabe escapes across $j = 2 \oplus 3$
   modes on 15x H100 GPUs ($10\times 10$ $j=2$ curved York Gram SPD
   `cond <= 2.75`), IR-regular Laguerre $H_6$ dual-Gram leakage decay to
   `0.0609%` at `(N=7, K=28)`, linear radial DOF scaling
   $K_{\min}(R) = (1.37\text{--}1.50)(R/a) - c_0$ ($R^2 \ge 0.9993$), and
   $\sigma = 0.10$ wavepacket KLT convergence (`0.620%` $(N,K)$ exchange-sector
   truncation with exact $V_4$ at `(N=30, K=32)`).
4. **Dynamical corner sewing, finite-dim Type $\mathrm{II}_1$ null-diamond clock, and
   unified bulk+corner synthesis**
   ([B2 report](reports/unified-sprint-2026-11-29/b2-corner-sewing-and-null-diamond.md),
   [Track C report](reports/unified-sprint-2026-11-29/trackc-unified-bulk-corner-and-redteam.md)):
   **falsified** Wave-1 fixed-$O(1)$ corner boost stiffness (`72%--241%` KLT
   failure) and linearized $H_2^L$ junction coupling (`27.57%` leakage);
   established $(A_*/\ell_{\mathrm{P}}^2)^{-1.00060}$ unified 5-helicity KLT
   convergence (`4.57e-4 -> 4.38e-8`) using extensive $\gamma_\eta \propto
   A_*/\ell_{\mathrm{P}}^2$, full nonlinear $H_L^{\mathrm{ext}}$, Wenzl--Kirillov
   $G_q > 0$, 2D Cartan pixel lattice $\mathcal{C}_{N^2} \otimes U_q$, and
   joint OS/unitarity/Wick reconstruction (`U1..U3`, OS $\ge -1.31\times 10^{-15}$,
   `U3` finite-dim Type $\mathrm{II}_1$ analogue carrying lowest-8 excitations `+ 1`
   of $H_{\mathrm{U1}}(k=4)$ with RP `+9.07e-3`, unitarity $\le 5.50\times 10^{-13}$).
5. **Multi-diamond gluing and time-symmetric ($K_{ij}=0$) strong-gravity collapse**
   ([report](reports/unified-sprint-2026-11-29/multidiamond-gluing-and-strong-gravity.md)):
   verified `31,493` $U_q(\mathfrak{sl}_2)$ Pentagons ($\le 1.11\times 10^{-15}$,
   exhaustive for $k\le 4$, spins `0..4` at $k=5,6$), 3-diamond associativity
   ($\le 7.08\times 10^{-16}$, ground-state-normalized $Z$), `1 -> 2 -> 4`
   coarse-graining (`3.45e-11`, matched boundary-flux Y-junction slope `-1.0059`,
   OS RP $\ge -5.93\times 10^{-16}$), pole-free 2D Chebyshev--Legendre
   Schwarzschild (`r_AH` `1.94e-4`), time-symmetric ($K_{ij}=0$) quadrupole
   supercritical minimal/apparent-horizon nucleation ($A_{\mathrm{AH}}/A_* =
   0.9166 \to 0.9990$) obeying $E_{\mathrm{BY}}^{\mathrm{NL}} \le 0.9850$
   (vs.\ `9.603 R_*/G` linearized energy-bound tamper), and $U_q(k=4)$ corner
   entropy $A^{1.0038}$ (`0.99978 S_BH`) cleanly separated from $A^{0.7500}$ bulk
   thermal radiation.
6. **Epistemic boundary**
   ([synthesis](reports/unified-sprint-2026-11-29/unified-theory-synthesis-and-postulates.md)):
   explicitly separates derived continuum GR theorems from declared UV/corner
   postulates (discrete Planck pixels, $U_q$/$G_q$ edge Hilbert space,
   $O(\kappa^5 Q^7)$ confining completion, imposed loop regulators) and open
   frontiers (covariant 4D nonperturbative ADM UV regulator, deriving discrete
   corner pixels from smooth ADM, full 3+1 dynamical singularity resolution).

## Current evidence and next decision

The archived v0.2 results establish continuum weak-field/tree benchmarks and
several regulator diagnostics. They do not by themselves establish items 1--5; the Wave 3
suite above upgrades the codebase and manuscript with verified calculations, honest falsifications,
and explicit declared UV postulates across Items 1--5. Paper I's
[nonlinear-consistency report](../paper1/reports/nonlinear-consistency-2026-11-27/README.md)
also records unresolved canonical and Euclidean issues.

The first tracked calculation has established a nonzero lapse primary--
secondary bracket on continuum vacuum initial data in the common action.
Exact harmonic arithmetic and an independent finite-amplitude Legendre
calculation agree. The [result and analytic cutoff-shell limit](reports/quantum-bridge/constraint-result-and-next-calculation.md)
show why a full Dirac completion or a declared reduction-before-cutoff
revision is required before importing continuum lapse/ghost assumptions.
The [kinetic-completion result](reports/quantum-bridge/kinetic-completion-result.md)
verifies the leading Schur correction and its associated angular determinant.
The second lapse derivative cancels in the five tested cases; higher-order
Hamiltonian terms still survive at finite auxiliary cutoff. This is a
component of a repair, not a complete repair. The
[mixed spatial/lapse constraint bracket](reports/quantum-bridge/canonical-mixed-bracket.md)
of a separately declared Hamiltonian-first candidate is also nonzero on
the proposed constraint surface: 22 exact cases and ten independent full
Hamiltonian-flow checks confirm the prediction. Thus lapse linearity alone
does not restore the gravitational algebra. Equivalence to the original
Lagrangian regulator is not assumed. A valid loop calculation still needs
either its actual completed constraints and measure or a fully specified
revision that derives the corresponding physical observables.

The [corner and reconstruction derivations](reports/quantum-bridge/corners-and-reconstruction.md)
identify the continuum area--angle charge, the missing microscopic state
count, and the exact transfer/reflection-positivity construction conditional
on a physical Hamiltonian. They do not fill the missing finite-rank
gravitational Hilbert space or establish equivalence to the simulations.
The [explicit uniform-corner quantization](reports/quantum-bridge/corner-quantization-and-transfer.md)
constructs positive-area states, solves uniform boost matching, and gives
Euclidean and Lorentzian transfer kernels for the same boundary charge.
Its Hilbert space remains infinite inside an area interval and has no
finite Gibbs trace. The undeformed normal-frame algebra also cannot have
a nontrivial finite-dimensional unitary representation. These facts
identify requirements for a finite physical reduction; they are not a
derivation of the postulated microscopic multiplicities.

All three principal deliverables remain pending. No claimed percentage of
completion or guarantee of success is assigned to an unresolved theory.

The [continuum all-plus one-loop reference](reports/quantum-bridge/continuum-one-loop-reference.md)
provides an explicit quantum comparison target, including the rational term
lost by a strictly four-dimensional cut calculation. Its scalar tree and
state-count inputs belong to continuum Einstein gravity. The reference has
no finite angular rank and is not evidence that those inputs survive the
Gaunt constraint obstruction.

The [reduction-first canonical candidate](reports/quantum-bridge/reduced-canonical-gaunt.md)
now specifies a distinct repair route: restrict free TT data, reconstruct
the dependent geometry through the continuum constraints, and use a dual
Gram matrix to make the induced symplectic form canonical. Its local
hypotheses, change of regulator and unresolved interacting limit are
explicit. The same quadratic Hamiltonian induces a leading uniform
far-sphere area spectrum and positive Euclidean/Lorentzian evolution.
The first tracked nonlinear calculation passes its specified checks:
ten exact TT modes, independently verified momentum-direction interaction
coefficients, and separate convergence tests for dependent angular and
radial geometry. The free rank stays $N=3$; the full sampled constraint
residual is about $2.03\times10^{-6}$ even when the separate angular defect
is about $2.34\times10^{-14}$. Neither that limited boundary sector nor
this numerical result completes the microscopic corner or interacting
reconstruction goals. The subsequent calculation derives the full cubic and
quartic Hamiltonian, including the constraint-generated nonlocal terms.
The [interaction derivation](reports/quantum-bridge/reduced-vertices.md)
now gives those full classical functionals for the declared reduced chart.
Its seven exact coefficient directions, held-out rotational invariants and
32 independent finite-metric evaluations passed their specified checks.
The largest scaled geometric-coefficient error is about
$3.04\times10^{-14}$. These are verified classical ingredients. A
finite-basis four-point loop can also require fifth/sixth-order vertices and
quantization terms, so this step does not complete the requested amplitude.

The [sixth-order reduction and loop prescription](reports/quantum-bridge/reduced-sixth-order-and-loop-kernel.md)
now derives the full higher-order bookkeeping. Scalar responses through
fourth order and two York vector inverses suffice for the required
constraint contributions; pointwise sources and the finite-basis inverse
Gram corrections remain essential. An ordered-partition formula retains
all one-loop four-point vertex families. These are derived evaluation
identities, not evaluated higher gravitational couplings or an amplitude.
The next implementation must supply those couplings, evaluate the loop,
assemble the connected observable and check its physical limits.

The [independent algebraic audit](reports/quantum-bridge/sixth-order-independent-audit.md)
checks these identities under their stated analytic hypotheses. In particular,
the static trace-square-root check concerns only four configuration legs at
zero external frequency and zero background momentum; it does not test every
phase-space vertex. The [next tracked calculation](reports/quantum-bridge/complete-quartic-and-two-point.md)
reconstructs the complete quartic polynomial and evaluates a one-loop
two-point coefficient in the same ten-mode model. Separate control
Hamiltonians test all four-point loop topologies. These controls do not
supply the missing gravitational fifth/sixth-order coefficients.

The [local corner derivation](reports/quantum-bridge/local-corner-matching.md)
finds an explicit nonzero Poisson bracket between a local reconstructed area
and total area at finite sphere radius. Consequently, independent local
area matching is not automatically a first-class gauge system. Imposing
matching and zero boost as second-class conditions returns the original
bulk symplectic form; a local canonical conversion also gives first-class
constraints but changes the matching law away from that section. Neither
choice derives a genuine gravitational edge algebra, microscopic state
multiplicities, or the global interacting operator needed for reconstruction.
All three principal deliverables remain open.

The first complete-quartic run now supplies 27 rational invariant
coefficients, a 24-term cubic polynomial and a 515-term quartic polynomial,
with exact historical checks and rank-five held-out mixed-sector coverage.
It then failed the required 32-versus-64 quadrature convergence control;
its gravitational two-point stage was not reached. The [reviewed partial
result](reports/quantum-bridge/complete-quartic-and-two-point.md) records
both the completed classical work and that failure. The child increases
quadrature resolution, with no tolerance relaxation.

The [local existence proof](reports/quantum-bridge/local-existence-and-adm-smoothness.md)
establishes the smooth constrained Hamiltonian chart near Minkowski data
for every fixed finite Schwartz TT basis, invoking specified standard
weighted elliptic isomorphisms. It supplies neither a uniform-in-rank
neighborhood nor a global Hamiltonian; those distinctions matter for the
quantum extension and the physical cutoff limit.

The [constructive quantum completion](reports/quantum-bridge/positive-local-quantum-completion.md)
then extends that local Hamiltonian to a quadratic confining symbol outside
a chosen neighborhood. Its direct Weyl quantization is an oscillator plus
a bounded self-adjoint smoothing perturbation: its domain, lower bound,
compact resolvent, ground state, and reflection-positive Euclidean time
correlators follow explicitly. The same operator supplies unitary Lorentzian
evolution and preserves every local formal bare-Weyl vertex. This establishes
an interacting finite-mode existence completion, beyond a conditional
spectral-theorem statement. The extension is an additional physical choice,
exact finite-hbar correlators may depend on it, and no uniform-rank bound,
archived Monte Carlo identification, microscopic edge theory, or full
relativistic reconstruction has been derived.

The 64/128-point refinement subsequently passed all specified loop controls
and evaluated twenty diagonal plus two mixed one-loop two-point cases
from the complete finite-mode gravitational polynomial. Its maximum
scaled analytic-versus-quadrature error is $8.49\times10^{-17}$;
[the reviewed result and complete data](reports/quantum-bridge/complete-quartic-and-two-point.md)
preserve the failed parent as well. This removes the frequency-resolution
issue and supplies actual two-point quantum coefficients under the same
prescription. It does not evaluate the four-point observable, establish
small quantum corrections at unit parameters, or control physical cutoff
limits. Fifth/sixth-order spatial contractions were then the next required input.

The [higher geometry and first Green-response run](reports/quantum-bridge/higher-geometry-green-validation.md)
then passed two exact geometry directions, 68 independent finite-metric
evaluations and 27 inverse/evaluator checks. Its largest independent
coefficient error was $1.33\times10^{-15}$; the same Green implementation
reproduced the known pure-momentum sixth-order integral through a separate
radial comparison. Full fifth-order assembly and mixed sixth-order nested
inverse contractions remained pending at that checkpoint, as did the gravitational four-point
observable, microscopic corner dynamics and physical large-rank limits.

The [full fifth-order functional](reports/quantum-bridge/full-fifth-order-evaluation.md)
was then evaluated on two raw TT directions, retaining all momentum
sectors. The first spatial-refinement attempt failed and was preserved;
the 16/20/24-point child passed every declared family, integration-by-parts,
tail and cancellation gate with no tolerance relaxation. Its maximum scaled
spatial/refinement diagnostic is $7.58\times10^{-10}$. These two values do
not reconstruct the fifth-order vertex tensor or its loop contraction.
The complete mixed sixth-order energy, assembled four-point observable,
microscopic corners and physical cutoff limits remained open at that
checkpoint. An independently
audited [sixth-order bilinear/tail reduction](reports/quantum-bridge/sixth-order-bilinear-and-tail-reduction.md)
guided the next implementation without deleting the nested inverses
or their algebraic exterior contributions.

The [sixth-order source/backend suite](reports/quantum-bridge/sixth-order-backend-validation.md)
subsequently passed nine Fourier integral controls, 72 synthetic tail checks,
680 source-component comparisons, momentum parity and both gravitational-tail
directions. The nonzero-monopole coefficient agrees exactly with its independent
analytic target. An initial exterior-operation cap interruption is preserved;
per-call reuse of exact moment triples completed the suite under the same cap
and tolerances. This establishes tested ingredients, not the full mixed H6
energy or the four-point observable. Canonical finite-vector terms, production
nested pairings and complete energy integration were then the next calculation.

The [prospective H6 pilot](reports/quantum-bridge/full-sixth-order-pilot.md)
specified that calculation as twenty separately recorded energy entries,
with exact canonical checks, an independent archived pure-momentum radial
reference, Decimal triple-integral controls and a summed physical-unit error
gate. No numerical production result was claimed at that implementation
checkpoint. Independent full mixed-functional validation was required even
if the pilot passed and remains open; this is still a classical prerequisite
to the four-point loop.

The first H6 pilot subsequently completed its pure-momentum reference
(relative difference 7.81e-16), nine Decimal triple-integral controls,
both directions' pointwise and canonical checks, and seventeen mixed
energy entries. It stopped before nested integration because its redundant
Laurent representation exceeded the declared 50-million evaluation cap.
The [preserved partial result](reports/quantum-bridge/full-sixth-order-pilot.md)
records this failure. Exact algebraic kernel consolidation was the proposed
implementation repair; no full mixed value or four-point result existed at
that failed attempt.

The [exact consolidation implementation](reports/quantum-bridge/gaussian-kernel-consolidation.md)
introduced preregistered representation and independent small-integral controls,
with raw/compact kernel archival, before retrying the same provisional pilot.
All original numerical settings remained unchanged. Numerical execution was
pending at that preparation checkpoint. The
[independent unreduced reference design](reports/quantum-bridge/unreduced-sixth-order-reference.md)
addresses spatial W2/u3/u4 inverses and their exterior-source contributions;
it is an algebraically reviewed design, not a measured mixed-energy validation.

The [repaired H6 pilot](reports/quantum-bridge/full-sixth-order-results.md)
has now completed all twenty mixed contributions at unchanged numerical
settings. Its raw directional coefficient is 14796721.40459518 with summed
physical diagnostic 5.79e-5; the independent pure-momentum reference and all
new controls also passed. Exact consolidation brought both nested kernels
within the original work cap. This establishes numerical assembly of the
stated reduced formula, not independent full-functional validation. The
next spatial reference and directional loop contractions remain necessary;
no four-point loop, physical large-N limit or microscopic corner-state
derivation has been completed by this milestone.
