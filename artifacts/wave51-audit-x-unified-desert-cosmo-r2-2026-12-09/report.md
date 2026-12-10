# Wave 51 Track 5 independent audit of unified desert cosmology R2

**REFUTED for the claimed full closure.** The source EFT matching gives a direct heavy-doublet contribution to an external top quark using Yukawa vertices assigned to charm in the same model. Removing those contributions leaves the finite-IR gate scores unchanged. The archived degenerate controls also contradict the stronger claim that mass splitting is necessary for any allowed unification point. The canonical split-spectrum unification window survives the independent gauge calculation. [Reducer controls](results/repairs.json) · [Spark sweep](results/spark_sweep.json)

| Git custody | SHA |
|---|---|
| Pinned main, merge of PR #92 | `b0b22533a936ab2afa2b7b1fbb410335ffae1055` |
| Source lane commit | `d3fd18120999d7555a6b89a5ea43f7990437b0ec` |
| Source Task-0 freeze | `21ca46533f21cd7315282d99a128d4dddf8f57ca` |
| Audit Task-0 freeze | `f0fa7fb7328fe22289bdcbdb9c8956a807da659f` |
| Matched-control Spark snapshot | `6c7796248b815c68466ad12b23573dfa85a7a7df` |

## A1. Custody and independent replay

The pinned main checkout, lane commit, source mirror, and all three source Task-0 files agree byte for byte within their expected comparisons. Both original Spark byte counts and SHA-256 digests match the tracked payloads. The source `reproduce.py --check` returned its full-closure verdict in an isolated Python child. The source suite passed 31 tests with warnings treated as errors. Lean 4.36.0 checked all 20 pure-Init theorems with no warnings and killed all 20 mutations. The audit branch starts at the pinned main commit and the four forbidden ancestor checks each exit 1. [Source replay](results/source_replay.json) · [Audit evidence](results/audit_summary.json)

The numerical crosswalk checks 125 reported quantities and derived comparisons against the archived card, evidence, custody, Spark records and configuration. The printed numbers agree to their displayed rounding. The numerical agreement leaves interpretations open. The reported degenerate minimum is correct, but 18 of its 27 rows clear the quoted fixed proton floor. The central row also clears it at $1.11816\times10^{16}$ GeV. The reported exact baryon targets use two fitted phases. [Report crosswalk](results/report_crosswalk.json) · [Audit evidence](results/audit_summary.json)

The source reducer accepts a replacement fingerprint repeated across all four blocks, an invented two-loop coverage digest, and a false Ward entry in the same input. Its coverage labels and mirrored strings establish internal agreement of the submitted records. The original replay does run a live Ward check and one full-UV tensor-oracle comparison. It does not rebuild every recorded trajectory, regenerate every reported quantity, or require specific entries in its Spark checksum manifest. [Isolated tamper controls](results/repairs.json) · [Manifest tamper replay](results/source_ledger_tamper.json)

## A2. Gauge running, five-field boundedness, and split thresholds

The independent beta code builds one- and two-loop gauge coefficients from the Weyl and complex-scalar Dynkin indices and Casimirs. It uses the pinned weak-scale matching inputs, one-loop third-family Yukawa running, their two-loop gauge traces, and piecewise tree-level decoupling at the specified masses. The fixed Standard Model coefficient matrix is tested independently. The new engine does not import the source RGE code. It does not implement the full two-loop Yukawa, scalar, and odd-relevant tensor system. [Gauge solver](gauge_sweep.py) · [Luo, Wang and Xiao, equations 30–31](https://arxiv.org/abs/hep-ph/0211440v3)

| Gauge check | $M_U$ range in $10^{16}$ GeV | Above fixed proton floor |
|---|---:|---:|
| Split, 2σ box | 1.48411–2.17075 | 125/125 |
| Split, 3σ box | 1.34593–2.38107 | 343/343 |
| Degenerate, matched 27 controls | 0.83711–1.47781 | 18/27 |

The split boxes clear both the fixed $1.11\times10^{16}$ GeV floor and their row-dependent lifetime proxy floors. All split points lie beneath both canonical ceilings, $3.98903\times10^{16}$ and $4.01219\times10^{16}$ GeV. Zero split points lie below the extended $\alpha=1000.5$ eikonal ceiling of $1.049\times10^{16}$ GeV. The extended ceiling itself lies below the fixed proton floor. Any proposal that imposes both of those bounds on the same $M_U$ has an empty window. Applicability of the extended eikonal ceiling to the canonical species normalization remains a physical assumption. The degenerate case loses robustness across the cube, even though the central point and 17 other rows clear the fixed floor in both the source archive and the independent rerun. [Audit evidence](results/audit_summary.json) · [Spark sweep](results/spark_sweep.json)

![Unification ranges for matched input grids](figures/unification_intervals.png)

The shaded interval uses the fixed proton floor and tighter canonical ceiling. The orange dashed line is the extended eikonal ceiling. Each interval spans the grid extrema and carries no statistical confidence interpretation.

At the split masses the gauge-only one-loop log shift in $(\alpha_1^{-1},\alpha_2^{-1},\alpha_3^{-1})$ relative to common geometric-mean matching is approximately $(-0.0147,0.2206,0.0735)$. The heavy $Q$ and $D$ representations are separate electroweak multiplets. Their mass ratio is not an intradoublet mass splitting. The unmixed custodial control gives zero heavy contribution to $S$ and $T$. The electroweak mixing scales at $y_{\rm mix}=10^{-7}$ are $2.86\times10^{-14}$ and $7.15\times10^{-15}$. An aligned estimate puts the dimensionless tree-level $B_s$ and $K$ overlap factors near $6.7\times10^{-29}$ and $6.0\times10^{-31}$. These checks do not replace a loop-level oblique fit or a general flavor calculation. [Split diagnostics](results/physics.json)

The determinant of the color-triplet fermion sharing the Higgs and PQ vertices gives $-12|y_{\rm PQ}y_{D1}|^2/(16\pi^2)$ by differentiating its one-loop effective potential in $\log\mu$. Evaluation at the archived matching couplings gives $-1.206519855\times10^{-20}$. The singlet tree-level threshold independently gives $\kappa_H^2/(2M_S^2)=0.05000000025$. The full finite mixed heavy-light UOLEA threshold remains unverified. The pure PQ one-loop control reaches $\lambda_{\rm PQ}=0.12780$ with $y_{\rm PQ}<0.006251$ for the largest split-box starting Yukawa. Its zero-gauge, zero-portal evolution serves only as a control. [Quartic diagnostics](results/quartics.json) · [Vacuum checks](results/physics.json) · [Universal one-loop effective action](https://arxiv.org/abs/1512.03003)

The archive gives only three diagonal quartic minima per row. At the central Planck-scale portal values the $H$–PQ and $S$–PQ subspaces pass a conservative orthant bound. The five-field certificate uses Cauchy–Schwarz to bound complex doublet bilinears, then a sufficient matrix lower bound on the nonnegative squared radii. It needs the full running angular portal data. A quartic with the archived-size positive diagonal values $0.0143$ and $0.05$ and an unreported mixed term of $-0.07$ is negative for equal squared radii. This is an information counterexample to inferring all-scale boundedness from the archived columns. Full five-field boundedness, including both $\Phi$ diagonals and all angular directions at every scale, remains open in this audit. [Certificate and witness](quartics.py) · [Lean certificate](lean/Audit.lean)

## A3. Inflation, reheating, and Dirac kinetics

The independent Einstein-frame calculation evolves a zero-turn two-field valley with the recorded pivot couplings held fixed. For initial $k/(aH)=120$ and 240 it gives $n_s=0.9648962$, $r\simeq0.0035668$ and $A_s=(2.09456$–$2.09464)\times10^{-9}$. The entropy mass is $m_{\rm iso}^2/H^2\simeq1.2931\times10^5$. At nine e-folds after the pivot the decoupled entropy fraction is about $3.6\times10^{-15}$. This statistic is time-dependent and does not verify the source late-time $\beta_{\rm iso}$. The odd and relevant terms contribute $3.7\times10^{-15}$ of the Jordan potential at the reported singlet pivot. A fully independent trajectory with running couplings and a nonzero turn remains open. [Valley mode integration](results/inflation_control.json) · [Pivot and vacuum checks](results/physics.json)

The vacuum estimate $M_P/\xi_S=7.10017\times10^{16}$ GeV agrees with the card. The background formula in the source code evaluated at the stored pivot gives $1.27\times10^{20}$ GeV, while the archived background field repeats the vacuum number. The source computes its background expression in a local variable but fills both output fields from the vacuum result. The formal background expression does not establish an operational cutoff above $M_P$. [Vacuum and background check](results/physics.json)

The broken-singlet minimum is near $-1.0\times10^{10}$ GeV. Electroweak breaking shifts it by about $9.59\times10^{-4}$ GeV at tree level. The mixing magnitude $7.79\times10^{-6}$ implies a universal Higgs coupling suppression of about $3.0\times10^{-11}$, far below the precision of the ATLAS Higgs rate measurement. The leading thermal wall bias yields $T_{\rm ann}=1.0522\times10^8$ GeV and $T_{\rm dom}=6.5171\times10^3$ GeV. These are fixed-potential vacuum and wall checks. They leave the fully running electroweak vacuum and the thermal restoration history open. [Vacuum and wall diagnostic](results/physics.json) · [ATLAS Higgs coupling measurements](https://arxiv.org/abs/2207.00092)

Reheating is a separate obstruction to interpreting the archived $T_{\rm reh}$ as a self-consistent thermal solution. At the supplied $T_{\rm reh}=1.4836\times10^{11}$ GeV, the leading gauge contribution alone gives $2m_H(T)/M_S\simeq8.0\times10^3$. The on-shell $S\to HH$ process used to estimate that temperature from its vacuum width is kinematically closed in this bath. Reheating through the oscillating background, multi-body scatterings or off-shell processes would require a separate calculation. [Thermal mass diagnostic](results/physics.json) · [Thermal blocking of inflaton decay](https://arxiv.org/abs/hep-ph/0307241)

At the prescribed temperature, with $M_{\Phi_1}=4.0\times10^{10}$ GeV, the independent quadrature gives $\gamma_{\rm gauge}/(n_{\Phi_1}^{\rm eq}H)\simeq344$ and a linearized pair relaxation rate near $1.38\times10^3 H$. The reduced network includes inverse-decay and interpolated $2\leftrightarrow2$ washout with compensating left and sterile charges. At the single canonical phase $\sin\delta=0.23415$, the BDF and Radau runs yield $\eta_B\simeq6.119917\times10^{-10}$ from equilibrium and $6.117595\times10^{-10}$ from empty. The source's own linear phase rescaling independently shows that the empty initial condition misses the exact target by about $3.8\times10^{-4}$ in relative units. This exceeds the internal target tolerance while leaving the viability of thermal Dirac leptogenesis at observational precision open. [Thermal integration](results/physics.json) · [Fixed-phase check](results/repairs.json) · [Electroweak scalar annihilation](https://arxiv.org/abs/hep-ph/0512090)

The fitted one-active-state calculation produces $\Delta N_{\rm eff}\simeq0.02263$. A diagnostic that distributes the same production term over three available sterile states gives about 0.04461, and three fully equilibrated Fermi–Dirac species decoupled at the assigned bath entropy give 0.07176. The source texture provides only one active sterile flavor and supplies no three-generation collision matrix or momentum-resolved distribution. Even the heavy $\Phi_2$ has $M_{\Phi_2}/T_{\rm reh}\simeq1.08$. The gauge-only calculation indicates rapid equilibration of $\Phi_2$ in that bath. Ideal massive-gas weighting then gives $g_{*s}\simeq180.08$ instead of 176.75. These controlled alternatives do not determine the full entropy dilution. The discrete charge identity that forbids the Majorana operator holds for the stated charges. [Thermal scenarios](results/physics.json) · [Lean selection rule](lean/Audit.lean)

## A4. Wilson coefficients, EFT coverage, and reducer repair sets

The sign and magnitude of the Euler–Heisenberg $g_2,f_2$ combinations agree in the photon amplitude convention. The curvature-photon coefficient $\beta$ agrees in the stated Drummond–Hathrell operator convention. The scalar and Dirac $c_{4\psi}$ QED vacuum-polarization coefficients follow by integrating the second-order Feynman-parameter kernels and are $1/210$ and $2/35$. This establishes the electromagnetic current contribution for the declared charge and color multiplicities. A complete top-quark matching across QCD and electroweak operators requires a specified projection. [Numerical and exact moments](results/physics.json) · [Henriksson, McPeak, Russo and Vichi](https://arxiv.org/abs/2203.08164) · [Bastianelli, Dávila and Schubert](https://arxiv.org/abs/0812.4849)

For gravitational $g_3$, the scalar entry $2/315$ from gravitational amplitude matching converts with $M=2m$ and $8\pi G=M_P^{-2}$ to $g_3=1/(40320\pi^2m^2M_P^2)$ per signed degree of freedom. A real scalar counts $+1$, a complex scalar $+2$, and a Dirac fermion $-4$ before gauge multiplicities. This has mass dimension $-4$ and fits the gate's $g_3 M^4$ slot. The separate four-photon $s^3$ coefficient has mass dimension $-6$. [Cubic-curvature conversion and arithmetic](lean/Audit.lean) · [Caron-Huot et al., Table 1 and Eq. 2.11](https://arxiv.org/abs/2201.06602) · [Bern, Kosmopoulos and Zhiboedov](https://arxiv.org/abs/2103.12728)

| Channel | Scalar prefactor | Dirac or heavy-fermion prefactor | Scope |
|---|---:|---:|---|
| $g_2$ | $2/45$ | $11/45$ | Euler–Heisenberg |
| $f_2$ | $1/30$ | $-1/15$ | Euler–Heisenberg |
| $\beta$ | $-1/720$ | $1/360$ | On-shell curvature-photon coefficient |
| $g_3$ | $1/40320$ per real state | $-4/40320$ per Dirac state | Cubic-curvature amplitude |
| $c_{R^2F^2}$ | $1/25200$ | $11/50400$ | Summed forward cut moments |
| $c_{4\psi}$ | $1/210$ | $2/35$ | Electromagnetic vacuum polarization |
| $c_{h\psi}$ | $1/1600$ | $13/19200$ | Summed forward cut moments |

The mixed-channel integrals use the source's stated tree kernels with independent two-body phase space and a dispersion prefactor calibrated against the scalar-QED $g_2=2/45$ moment. The two summed forward moments are twice the reported $c_{R^2F^2}$ and $c_{h\psi}$ prefactors. A crossing average would reproduce the reported numbers. The live gate implements dimensions and numerical bounds without supplying the amplitude-projector normalization or light-field subtraction needed to identify those moments with its Wilson slots. Rational kinematic Ward checks alone cannot settle that identification. [Moment data](results/physics.json) · [Gate replay](results/repairs.json)

![Fixed-phase baryon residuals and the mixed forward-moment comparison](figures/closure_diagnostics.png)

Panel a compares two integrators in the one-active-sterile control. One basis point is $10^{-4}$ of the target. Panel b compares summed forward cuts with the archived prefactors under the independently calibrated phase-space convention.

The source RGE labels the $\Phi_{1,2}$ quark Yukawa blocks as $q_{L2}$–$u^c_{R2}$. Its matching labels them as direct $t_R$ vertices and contributes $1.04269\times10^{-108}$ and $6.36406\times10^{-111}$ GeV$^{-8}$ to the top-probe channel. The direct contributions vanish in the specified flavor texture. Removing them changes neither the 32 admissible verdicts nor the $277.97212986946363$ minimum margin. All eight archived controls also replay with the live bounds hash `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`. The source counts only strictly heavier fields at every scoring rung. No rung includes the $S$ term, which dominates the archived total $g_3$ and $c_{h\psi}$ shifts. [Isolated reducer and live gate results](results/repairs.json)

| Input to unchanged source reducer | Pillars that fail | Source response |
|---|---|---|
| F0 archived evidence | None | Full closure |
| F1 representative outer-grid extended ceiling | R1 | Obstructed |
| F2 one canonical CP phase for both initial states | R3 | Obstructed |
| F3 zero direct top vertices and withdrawal of exact matching certificate | R4 | Partial |
| F123 combined | R1, R3, R4 | Partial |

F1 projects the extended ratio onto the source reducer's canonical ceiling for one witnessed outer-grid row. Applying the projection throughout both grids yields 0/125 and 0/343 and also flips R2 because the reducer requires the inner box for R2. F3 separately exercises the numerical flavor correction, which leaves the source reducer at full closure, and withdrawal of the unsupported matching certificate, which it detects. The inputs and their SHA-256 hashes are reproduced in isolated children. [Repair records](results/repairs.json)

## Execution and verification

The matched Spark run used two workers, two OpenBLAS and OpenMP threads per process, 122,696,304 KiB of admission headroom, a peak sampled tree RSS of 148,660 KiB and 5.299 s driver wall time. The gzipped snapshot was 21,363 bytes. Four base64/zlib chunks recovered 98,563 bytes with SHA-256 `51391b73863effd4e4c3d3c581e768971a73afa421a01756da1538858428fd5d`. Metered spend was \$0. Experiment `02c13618-acc7-4bbf-95a1-6df7afcc79ea`, run `83b35788-3959-4c53-896a-d41275aa3015`. The first run used a ±1σ control cube. The repeat aligned it with the source offsets and returned identical split-box $M_U$ values. [Matched ledger](results/spark_ledger.json) · [Preliminary ledger](results/spark_preliminary_ledger.json)

Both figures embed only Arial fonts and the inspected PNGs are 300 dpi. [Figure checks](results/figure_checks.json)

The audit's Lean certificate checks 22 theorems under pure Init with 22/22 semantic mutations rejected, zero warnings and an empty axiom set. It covers arithmetic, units, the mixed-sign quartic witness, and the stated selection rule. The Python suite includes 37 frozen decision and tamper tests and three independent physics checks. The tagged custody, hash, reducer and Lean checks replay with `python -I -B reproduce.py --check` from either package directory in the repository. Scientific result files carry a checksum manifest. [Lean evidence](results/lean_audit.json) · [Result hashes](results/result_hashes.json)

The results concern a perturbative, finite-regulator setting. The tested 2-loop gauge flow, the partial scalar controls, the FLRW calculations and the finite-IR EFT gate do not establish nonperturbative four-dimensional gravitational consistency. The nonlinear regulators of Paper I and Paper II are distinct from each other and from the running RG scale $k$.
