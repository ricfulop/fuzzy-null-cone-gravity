# Wave 21F — Does dark entropy force a non-phantom cosmology?

**NOT-DERIVABLE under the frozen no-component criterion. Recommend scoped KILL for the present dark-entropy route to Gate 5.** None of the three candidate identifications supplies an independently normalized cosmological dark stress from the stated postulates. The ordinary cosmological constant already in Paper I has $w=-1$ as a free Einstein–Hilbert coupling. The manuscript does not identify it as a finite-regulator prediction or establish that it exhausts dark energy.

| Task | Verdict | Finding |
|---|---|---|
| 0. Freeze | COMPLETE | Three identifications and the decision logic frozen at `614a3afecb3e3740071c3f8f320e69e0b1695736` |
| 1. Cosmological application | NO NATIVE COMPONENT | 0/3 candidates close the chain. An exact FRW background with increasing horizon entropy admits separately conserved splits with $1+w_{\rm DE}=1/5$ and $-1/3$ today |
| 2. Falsifier and power | DORMANT | The eligibility rule is false. Neither a falsifier nor a power result was instantiated |
| 3. Gate decision | NOT-DERIVABLE | 0 of the 17 audited inventory classes were ready. This work grants no Gate 5 credit |

Scope is the manuscripts pinned at `35f67a9beda43ede9f3e26620517ffbb4a975e1b` and the three frozen identifications. The brief checksum is in [the preregistration](prereg_21f.json). Certified results below are exact deductions in their stated domain. Judgments about what the manuscripts specify are source inferences. This track contributes no fitted, sampled or forecast results.

## FRW sign and observational conventions

**VERIFIED_PASS V1.** Set $c=\hbar=k_{\rm B}=1$, use metric signature $(-,+,+,+)$ and constant renormalized $G>0$. Let $a_0=1$, $H=\dot a/a>0$, and $1+z=1/a$. Write energy densities and pressures in units of length$^{-4}$. In the Einstein–FRW comparison model,
$$
H^2+\frac{k}{a^2}=\frac{8\pi G}{3}\rho_{\rm tot},\qquad
\dot H-\frac{k}{a^2}=-4\pi G(\rho_{\rm tot}+p_{\rm tot}).
$$
These equations are used here as the standard large-scale stress and geometry dictionary. They are not established here as the limits of either regulated theory. Bianchi conservation applies to the total source. A separately identifiable sector requires its own stress tensor and separate Ward identity or a closed exchange law. For a positive $\rho_D$, write
$$
\dot\rho_D+3H\rho_D(1+w_D)=Q_D,\qquad
1+w_{\rm eff,D}=-\frac{\dot\rho_D}{3H\rho_D}
               =1+w_D-\frac{Q_D}{3H\rho_D}.
$$
$Q_D>0$ is transfer into the dark component. The same-density effective sign is nonnegative precisely when $Q_D\le 3H\rho_D(1+w_D)$. A BAO/SN background analysis that subtracts a separately conserved matter template instead reconstructs $\rho_{\rm fit}=3(H^2+k/a^2)/(8\pi G)-\rho_{m,0}^{\rm fit}a^{-3}-\rho_{r,0}^{\rm fit}a^{-4}$ in this dictionary. Its $1+w_{\rm fit}=-\dot\rho_{\rm fit}/(3H\rho_{\rm fit})$ can differ from the same-density sign. Distances and radial expansion constrain the background given calibration and geometry. Identifying a residual with a specific component also requires a matter model, plus a perturbation and calibration dictionary when CMB information is included. The corresponding conservation and apparent-horizon setup is given by Cai and Kim, Eqs. (2.11)–(2.17). [Primary source](https://arxiv.org/html/hep-th/0501055)

## Task 1 — Component existence and the failed links

| Identification | Existence | Separate conservation / exchange | Cosmic-time monotonicity | Density map | Dark sign |
|---|---|---|---|---|---|
| AH — FRW apparent-horizon area or occupation | OPEN | OPEN | OPEN | OPEN | OPEN |
| CD — Paper II comoving-observer diamond cost or Type-II clock | OPEN | OPEN | OPEN | OPEN | OPEN |
| RV — Paper I regulator-generated vacuum stress | OPEN | OPEN | OPEN | OPEN | OPEN |

Each cell concerns a **dark** component. DERIVED statements about total FRW geometry and fixed-sector operators are given below. POSTULATED constructions illustrate what would have to be added. The failed existence links suffice under the preregistered alternative criterion. The auxiliary FRW witnesses then identify specific inferences that would still fail if one supplemented the theory with horizon thermodynamics.

### AH — Apparent-horizon area and energy

**MAJOR M1.** Inference from Paper I §§Finite Angular Models and One-Loop Entropy Benchmarks, and Paper II Eqs. (area, cost) and §§Boundary-Area Obstructions, Wave 5 Corners. The normalized area $s=A/(4G)$ is available at a round cut. A horizon thermodynamic interpretation fixes a quantity of the geometry. It supplies neither a dark pressure nor a component split.

**DERIVED, in Einstein–FRW.** For $R_A=(H^2+k/a^2)^{-1/2}$ and the area entropy $S_A=\pi R_A^2/G$,
$$
\dot S_A=-\frac{2\pi}{G} H R_A^4\left(\dot H-\frac{k}{a^2}\right)
        =8\pi^2 H R_A^4(\rho_{\rm tot}+p_{\rm tot}).
$$
The sign is therefore the total-fluid enthalpy sign, or the sign of $1+w_{\rm tot}$ for positive total density. Geometry does not demand that this sign be nonnegative. Even imposing $\dot S_A\ge 0$ as a new inequality would yield only
$\rho_D(1+w_D)\ge-[\rho_m+p_m+\rho_r+p_r]$ for the usual three-way split. This permits a strictly negative dark enthalpy. A generalized entropy law for $S_A+S_{\rm bulk}$ supplies an inequality on the sum. Paper II's four finite pulse examples include an area decrease with a positive generalized entropy change. They do not supply a second law for a separately identified cosmological entropy.

**DERIVED, in Einstein–FRW.** On the sphere of radius $R_A$ the Misner–Sharp energy is $E_A=R_A/(2G)$. Dividing by the areal volume $V_A=4\pi R_A^3/3$ gives exactly $\rho_{\rm tot}$. In the Cai–Kim temperature convention $T_A=1/(2\pi R_A)$ the proposed product $T_A S_A/V_A$ happens to give the same value. That algebra does not identify $TS$ with the internal energy of a separate fluid. The dynamical unified first law has a work term and uses total stress. [Cai and Kim, §2](https://arxiv.org/html/hep-th/0501055), [Cai and Cao, §§II and IV](https://arxiv.org/pdf/gr-qc/0611071)

**POSTULATED.** Assigning $\rho_D=f\rho_{\rm tot}$ with a constant $f>0$ and separate conservation makes $p_D=f p_{\rm tot}$. This simply partitions the total. With separately conserved positive standard dust and radiation, substituting the assignment into Friedmann would force $(1-f)\rho_{\rm tot}=\rho_m+\rho_r$, so $0<f<1$ gives a rescaling of their expansion history without a late acceleration source. An isolated dark de Sitter radius $R_D^{-2}=8\pi G\rho_D/3$ instead gives $S_D=3/(8G^2\rho_D)$ if its assigned entropy obeys an area law. This is an inverse density map by definition, outside the mixed-fluid apparent horizon. The paper sections do not provide that map, its real-time monotonicity or separate conservation.

### CD — Comoving observer and the diamond budget

**MAJOR M2.** Paper II §§Microscopic Specification, Projected Dynamics, Dirichlet Cavity, Boundary-Area Obstructions, Corner Sewing and Wave 5 Corners constrain fixed-sector operators and give boundary constructions. A moving family of diamonds introduces new data. For example, for a comoving spectator in flat FRW and two fixed tip conformal times $\eta_-$ and $\eta_+$, null propagation gives the areal radius on a conformal slice
$$
R(\eta)=a(\eta)\min\{\eta-\eta_-,\,\eta_+-\eta\},\qquad d\eta=dt/a .
$$
The corners defined across different diamonds require choices of tips, state transport and time. A cross-section of one diamond shrinks near the future tip when $a$ is regular there. Using a comoving ball instead fixes its coordinate radius and picks a different family of surfaces. The kinematics selects neither a cosmic sequence of states nor a continuity equation for those states.

**DERIVED, at fixed sector.** The Paper II projector restricts the dimensionless cost $\widehat Q_N$ to $0\le \widehat Q_N\le B=sQ_*$ on its image and $H_P=PHP$ evolves unitarily there. This constrains capacity, not the evolving expectation or its derivative. The derivative in Hamiltonian time of a time-independent cost observable contains $i[H_P,\widehat Q_N]$. Positive operators and a finite budget alone cannot sign it. An exact abstract check uses $q=\mathrm{diag}(0,1)$, $H=I+\sigma_x$ and initial vector $(1,0)$. Then $q,H\ge 0$, $\langle q\rangle=\sin^2 t$ has derivatives of both signs, and full-state von Neumann entropy is constant under unitary evolution. This example checks the implication from positivity alone. It is not a choice of Paper II's Hamiltonian or a model of its clock. A fixed-time clock constraint or conservation in a chosen clock time would still require a relation to cosmic time and dilution of a local stress. Paper II's finite Type-II analogue and finite pulse GSL concern the stated observer state and subsystem. CLPW's observer positivity is formulated in a chosen de Sitter static patch. [CLPW, §§2.3–2.5](https://arxiv.org/html/2206.10780)

**POSTULATED.** Taking $E_D=\alpha\langle\widehat Q_N\rangle/R$ with dimensionless $\alpha>0$ and dividing by $V_R=4\pi R^3/3$ yields
$$
0\le\rho_D\le\frac{3\alpha Q_*}{4G R^2},\qquad
\dot\rho_D=\frac{3\alpha}{4\pi R^4}\left(\frac{d}{dt}\langle \widehat Q_N\rangle
                      -4\frac{\dot R}{R}\langle\widehat Q_N\rangle\right).
$$
A falling upper bound leaves both signs for a non-saturating expectation. Saturation, a scale $\alpha$, coarse graining to a bulk stress and cosmic pressure and exchange laws would all need justification. Paper I §Uniform Oscillator Bound distinguishes budget cost and oscillator frequency even in its quadratic model. Paper II's Brown–York Hamiltonian uses fixed cavity boundary data. Its radius-dependent cap is neither a local stress tensor nor a separate cosmic conservation law. The finite interface gluing conditions match adjoining regions and give no zero-flux law for a dark component. Paper II's matter Ward checks concern minimally coupled test fields. They provide no dark Ward identity until there is a definite dark stress to which it applies.

### RV — Paper I vacuum term

**MAJOR M3.** Paper I's reconstructed nonlinear bulk action is the Einstein–Hilbert functional evaluated on the reconstructed band-limited metric with compactly supported coefficient variations. A spherically symmetric FRW metric lies in the angular ansatz locally. On that ansatz angular truncation of the classical Einstein–Hilbert tensor generates no independent source. The vacuum-subtracted smeared quadratic focusing clock is a different operator, with a zero vacuum mean under its prescription. That result gives neither the variation of a renormalized vacuum effective action on an FRW state nor the cosmic continuity equation. Paper I's backreaction formula states a formal quadratic expectation with a state/propagator input. Neither its entropy benchmarks nor its auxiliary Euclidean matrix action fixes that expectation and its renormalization in real-time FRW. The nonlinear Galerkin prescription is distinct from Paper II's occupation-budget projector. See Paper I's pinned source paths `paper1/sections/nonlinear_action.tex` and `paper1/sections/quadratic_clock.tex`.

**DERIVED control.** The explicitly included constant $\Lambda$ enters $G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G T_{\mu\nu}$ if one couples a standard FRW matter source. Moving the term to the right gives $T^\Lambda_{\mu\nu}=-\Lambda g_{\mu\nu}/(8\pi G)$, $\rho_\Lambda=\Lambda/(8\pi G)$, $p_\Lambda=-\rho_\Lambda$, and $\nabla^\mu T^\Lambda_{\mu\nu}=0$ by metric compatibility and constant $\Lambda$. For a nonzero positive choice this saturates the sign at all redshifts. A pure $\Lambda$ cosmology is a legitimate control. Selecting $\Lambda>0$, predicting its value or imposing that it is the entire dark stress is extra cosmological input. The regulator does not derive a positive vacuum density or its equivalence to this chosen term. A generally covariant vacuum action, were it provided as a separately diffeomorphism-invariant sector, could yield conservation on shell. Conservation alone does not constrain the sign of the energy derivative.

## Exact controls and certificate scope

**VERIFIED_PASS V2.** Use flat FRW, density units $\rho_*>0$ (all displayed densities and pressures in this subsection divided by $\rho_*$), and $x=a^{-3}$ with $1\le x<4$. Define $H(a)>0$ by $H^2=(8\pi G\rho_*/3)(4x+4)$, so $\dot a=aH(a)$ gives an expanding solution on the interval. The total pressure is $-4$. The following two positive dust-plus-dark decompositions are exact:
$$
(\rho_m,\rho_D,p_D)_+=(3x,4+x,-4),\qquad
(\rho_m,\rho_D,p_D)_-=(5x,4-x,-4).
$$
Since $dx/d\ln a=-3x$, each dust and dark stress obeys its own continuity equation. In both cases $\rho_{\rm tot}+p_{\rm tot}=4x>0$, so $\dot S_A>0$, and the same background implies the same horizon area, budget at that area, and background distances with matched rulers. Their dark enthalpies are $+x$ and $-x$, giving $1+w_D=1/5$ and $-1/3$ at $a=1$. The matched geometry does not hold the two dust densities fixed. Even if they are held fixed, one can pick different monotone-horizon models. With $\rho_m=4a^{-3}$ and $\rho_D=4a^{\pm1}$, separate conservation gives $1+w_D=\mp1/3$, with $\rho_{\rm tot}+p_{\rm tot}>0$ on $0<a\le1$ for both choices. Thus the obstruction survives a fixed dust normalization if the only additional premise is horizon monotonicity.

**VERIFIED_PASS V3.** In the same units let $\rho_D=a^{-1}$, $p_D=-\rho_D$, $Q_D=-H\rho_*a^{-1}$ in physical units, and $\rho_m=(a^{-3}+a^{-1})/2$. The coupled dust and dark continuity laws and total conservation are satisfied with $\rho_m(1)=1$ and $\rho_{\rm tot}+p_{\rm tot}=\rho_m>0$. The intrinsic $1+w_D$ is zero and the same-density effective value is $1/3$. But a separately conserved dust template anchored at the actual present dust density subtracts $a^{-3}$, leaving
$$
\rho_{\rm fit}=\tfrac{3}{2}a^{-1}-\tfrac{1}{2}a^{-3},\qquad
\frac{d\rho_{\rm fit}}{d\ln a}=\tfrac{3}{2}(a^{-3}-a^{-1}) .
$$
It is positive with positive derivative on $1/\sqrt{3}<a<1$, giving $1+w_{\rm fit}=-7/11$ at $a=3/4$. Subtracting the early-time dust coefficient $a^{-3}/2$ instead gives $1+w_{\rm fit}=1/3$. This shows why an exchange conclusion must specify the observational matter anchor. The example is an exact background construction in the spirit of Wave 11 Model C, read as historical prose. It makes no claim about perturbations or X17F likelihoods.

**OPEN O1.** The FRW examples disprove auxiliary implications from area monotonicity, positivity and total conservation. They have no embedding into a complete finite-regulator state space. The decision uses the independently scoped no-native-component alternative, not a claim that a microscopic phantom state has been found.

**VERIFIED_PASS V4.** [Sign21F.lean](Sign21F.lean) proves four ordered-field statements. With $H,\rho>0$ and the pointwise balance premise $3H\rho u=-\dot\rho$, the sign of $u=1+w_{\rm eff}$ is exactly equivalent to the nonincrease of $\rho$. With the added bridge $\dot\rho=-C\dot S$ ($C>0$) and $\dot S\ge0$, the sign follows. With the stated exchange shift, the bound on $Q_D$ is necessary and sufficient for the same-density sign. The same-geometry witness certifies equal total density, positive dark densities and opposite dark enthalpies for $0<x<4$. It does not formalize derivatives or the Einstein equations. [Prereg21F.lean](Prereg21F.lean) adds three theorems for activation, certificate precedence and threshold arithmetic. Both files import only Init under Lean 4.36.0. Live changes to the density-positivity hypothesis, entropy-map sign and exchange bound each fail compilation. The exact fractions and continuity residuals can be reproduced with [reproduce.py](reproduce.py).

To replay from this directory, use the thread caps in the brief and run `python3 reproduce.py` and `pytest -p no:cacheprovider -W error -v`. The handoff and tests use standard-library exact fractions and the pinned local Lean executable. There are no figure or dataset dependencies.

## Task 2 — Dormant forecast

**MINOR m1.** Release-status metadata only was consulted. DESI's publications index lists the three-year BAO results under DR2. No public DR3 BAO release was confirmed in the official metadata checked on 2026-12-04 UTC. No DR3 measurements were opened. The frozen $A_L$-free 17F statistic, C1 reference, C2–C6 family, SN samples, nulls and conditional 0.0027 threshold remain in the historical preregistration. Task 2 did not activate. [DESI publications](https://data.desi.lbl.gov/doc/papers/), [DESI release plan](https://www.desi.lbl.gov/for-scientists/)

The Wave 14 relaxation law and X15E consequence (b) impose the sign by construction. Wave 15E and its audit give phenomenological background comparisons. X16F's nine errata supersede the old Wave 15 cosmology language. 17F's DR2 comparisons and X17F's joint-corner dependence tests are likewise phenomenological, with $A_L$ free for DES-SN5YR, Pantheon+ and Union3. Earlier DR2 values informed the study design and are not tests of a theory prediction. No older-wave code was imported or executed. Provenance for this lineage is 15E `312f661`, X15E `47eb843`, 16F `39e51fa`, X16F `847b6f4`, 17F `7623682`, and X17F `ef74368`.

## Task 3 — Recommendation and inventory

**OPEN O2.** The prospect of a sign-only consequence would require at minimum three explicit bridge statements. A renormalized local stress $T_D$ must be specified with $\rho_D>0$ and pressure defined by variation, including the choice of cosmic state and its normalization. Its Ward identity must give $\nabla_\mu T_D^{\mu\nu}=0$, or a fully specified exchange and matter anchor whose inferred residual satisfies the bound. Finally a component entropy must be defined across the chosen cosmological evolution with $\dot S_D\ge0$ and the constitutive law $\dot\rho_D=-C(t)\dot S_D$, $C(t)>0$, throughout the claimed redshift domain. These equations are testable in a specified background theory. A test of their added content would be conditional. No dark initial density, $\Omega_D$, or shape of $w(z)$ follows from the sign algebra. The explicit constant-$\Lambda$ control has fixed shape and free amplitude.

**OPEN O3.** The 19F inventory at `5673431` and X19F audit at `4f1a30f` have 0 of 17 ready. Inference from those inputs and X20E `3a2227d` is that none of the remaining 16 has an evidenced one-wave path to readiness. The nearest observable with existing data remains the Kerr-port strain candidate. It requires a theory-specified boundary action and retarded state, the physical port/clock normalization and reactive subtraction, and a calibrated sensitivity floor. A bounded source-and-normalization review is a desk task at \$0 and negligible compute. Readiness and its cost cannot be estimated defensibly until those inputs are specified. Graviton Wilson coefficients lack a controlled physical spectrum and external response map, proton lifetimes lack a stabilized model and normalized effective operators, and the finite-sector matrix and diamond controls lack an empirical bridge. A cheap BAO forecast or an internal benchmark would leave the same Gate 5 gap.

Recommend scoped KILL for the current dark-entropy sign route. The single next Gate 5 action is to take the no-ready inventory and this scoped certificate to the user for a decision on which physical observable map, if any, to add to the program. The orchestrator owns that decision.

Severity tally | CRITICAL 0 | MAJOR 3 | MINOR 1 | VERIFIED_PASS 4 | OPEN 3

## Honest Open Limits

- The certificate covers the stated candidate list on the pinned source. It does not classify all extensions, prove a microscopic phantom state exists, or exclude non-phantom cosmology.
- Positive local cost, positive observer energy, apparent-horizon area and generalized entropy each concern different objects. A theorem relating any of them to a renormalized cosmological dark stress, including its conservation law, would change the result.
- The FRW examples specify homogeneous backgrounds and a choice of dust anchor. Positivity of densities does not settle perturbative stability. No CPL or CMB exclusion follows from these examples.
- A CPL null defined by its past endpoints only covers $0<a\le1$. An observational test of an all-redshift sign for arbitrary dark histories would additionally need a justified model or a controlled projection onto CPL.
