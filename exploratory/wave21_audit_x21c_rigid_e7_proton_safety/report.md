# X21C audit of the rigid E₇ compact model

**Recommendation. Keep O56.** The P0 charge-coincidence STOP is reproduced. B45 and C45 both pass the frozen algebraic charge test. The literal compact base in the frozen phase is singular, and the seven Appendix B blowups leave singularities over a disjoint section. The resulting phase cannot certify either candidate as a strict C4 witness. Use **Tier A STOP for this compact phase**, **Tier B UNDECIDED in the frozen rate model**, and **observable map NOT-READY**. A specified smooth compact lift can reopen the test. The orchestrator decides the record.

## 1. Frozen design and reachability

**Gate verdict. COMPROMISED under erratum 33, with intact frozen inputs.** The three source inputs are unchanged, and the decision file only appends AMD001–AMD004 after the gate. The gate freezes the geometry, flux lattice and boxes, operators, rate inputs and decision thresholds. The stronger timing assertion that it preceded *every* Tier A number is false. D002 expressly discloses that P0’s Θ, index 6 and coincidence were known by hand before the freeze. The B45/C45 result came later in the recorded history. Git cannot timestamp unpublished calculations.

| Amendment | Finding and effect |
|---|---|
| AMD001 | **MAJOR.** Scope selected after the Tier A scan. It compares the control and both box-8 passes without a look at the rate outputs in the recorded history. The four additional passes found at box 10 have no Tier B result. The evaluated rows retain their frozen verdicts, but family-wide Tier B language is unsupported. |
| AMD002 | **MINOR.** Exploratory larger boxes give stability evidence without changing either box-8 verdict. |
| AMD003 | **VERIFIED_PASS.** Rank two leaves a continuous extra U(1). S001 already required three massive Cartan U(1)s. OFF-TARGET makes the exclusion explicit. |
| AMD004 | **MAJOR.** Adds treatment choices after looking at actions, including the VEV policy, monomial cutoff and sampling grid. These do not change the final UNDECIDED result. The coverage applies to the named spurion and moduli models. |

Tier A is reachable at the *implemented algebraic* screen. On frozen inputs it emits false for P0 and true for B45 and C45. The branch could return STOP if the selected box had no passing row. The code does not independently enforce the physical μ source, the actual unused-spurion vacuum, or the coupling gate. Tier B's classifier has synthetic PASS and FAIL examples in the archived tests. In the evaluated pipeline R011 keeps the lower lifetime at zero whenever dimension 5 is uncomputed. S005 **allows** a computed mass in principle. Neither the frozen inputs nor the implementation supplies a mass/overlap mechanism or a Tier B PASS input through the full pipeline. FAIL is expressible using the upper bound alone. No evaluated row reaches either endpoint.

The frozen boxes produce 339 and 428 surviving rows and two and six charge passes. The box-8 categories are 253 rank-two, 28 coincidence failures, 56 with some exactly allowed operator and two passes. Exploratory boxes 12 and 14 give 462 rows and the exact same six-element passing set as box 10. The box-14 check with the larger $n$ bound also gives 462/6. The finite character test is exact, so statistical correction for the number of cosets does not apply to the algebraic test. The scans do not establish completeness over unbounded flux or other geometries.

## 2. Independent charge and spectrum checks

**CONFIRMED for P0, B45 and C45 at the displayed charge lattice.** Projective-bundle integration yields the Gram matrix in the brief, $K_\Sigma D=(0,-1,-1,-1)$, $K_\Sigma^2=3$, and $C_{56} D=(5,3,0,1)$ with genus zero. The matrices below are the rows 4–6 in the ordered basis $(\sigma,E_1,E_2,F)$.

| Coset | Massive rows of Θ | Smith form |
|---|---|---|
| P0 | $(3,-4,-5,6)$, $(-6,3,5,-5)$, $(6,0,2,-2)$ | $(1,1,6)$ |
| B45 | $(1,3,6,-6)$, $(-4,1,-5,4)$, $(2,-9,-1,4)$ | $(1,1,4)$ |
| C45 | $(1,3,6,-6)$, $(-2,-8,-6,8)$, $(-2,9,1,-4)$ | $(1,1,4)$ |

The fifth ambient divisor gives $-4\Theta_\sigma-3\Theta_{E_1}$, so it adds no generator in this marking. The table uses cyclic characters with the same orientation as the source on the three witnesses.

| Operator or field | P0 | B45 | C45 |
|---|---:|---:|---:|
| $QLd^c$, $LLe^c$, $u^cd^cd^c$ | 2 | 2 | 2 |
| $LH_u$ | 4 | 2 | 2 |
| $H_uH_d$ | 2 | 0 | 0 |
| $Qu^cH_u$, $Qd^cH_d$, $Le^cH_d$ | 0 | 0 | 0 |
| $QQQL$, $u^cu^cd^ce^c$ | 4 | 0 | 0 |
| $S_1,S_2,\nu^c$ | $5,5,2$ | $1,2,3$ | $2,1,3$ |
| $S_1S_2$ | 4 | 3 | 3 |
| $LH_u\nu^c$ | 0 | 1 | 1 |
| $(LH_u)^2$ | 2 | 0 | 0 |
| $(\nu^c)^2$ | 4 | 2 | 2 |

For every higher singlet monomial the class is $m_1[S_1]+m_2[S_2]+m_3[\nu^c]$ in the displayed cyclic group. P0's μ-neutralizing spurion necessarily has class 4, which generates the same subgroup as every listed dimension-4 violation. For B45/C45 the empty spurion set generates the trivial subgroup, so all four class-2 operators pass the coincidence test.

F003 is reproduced. Each row gives three chiral $Q$ and places all three $d^c,L$ in its selected copy. The chosen bulk triplet index and *total* adjoint $Q$ index vanish. The bulk $Q$ indices in the three charge slots are $(3,-3,0)$, $(-4,0,4)$ and $(0,-4,4)$ respectively. Thus the SM indices cancel across slots while charged pairs remain. The archived HRR check reproduces all 36 tabulated P0 multiplicities. The six passing entries are marked flux choices. In the B45/C45 example the Weyl reflection $s_6$ sends $\phi_6$ to $\phi_5-\phi_6$, swaps the B/C weight labels and fixes the remainder vector. This is an exact Weyl identification of the marked flux and charge data. No automorphism of the fixed resolved chamber was used.

At $u=(2,6,2/3,1)$ the choice $t=(2,5,1/3,1,1/3)$ has all five ambient cone coordinates positive. The exact pairing with each flux row vanishes. For P0 use $t=(3,3/2,5/2,1,1/2)$. These are base-limit solutions, with the fibre and resolution volumes taken to zero for the F-theory limit.

## 3. Three compact checks

### Forced base singularity

**CRITICAL, certified.** Let $p\colon X\to A$ be the last $\mathbb P^1$-bundle, $a=\sigma_A$ and $T=4\sigma+3E_1$. Its homogeneous coordinates $z,w$ have divisor classes $a,a+T$. The published $B=a+D$ is specified by
$$
zP_D+wQ_{D-T}=0,\qquad
D=5\sigma+5E_1+2E_2+3F.
$$
The negative section of $A$ restricts $\sigma$ to $-h$. After dividing $P_D$ by $k$ copies of the coordinate of that section, the restriction of $D-k\sigma$ has coefficients $(k,k-3,k-2)$ in the effective generators $(e_1,e_2,f)$ of $dP_2$. For $k=0,1,2$ there are no sections. The exact restriction sequence then forces $P_D$ to vanish at least cubically on $\sigma$. In contrast, $Q|_\sigma$ has class $2h-e_1-e_2$, a nonempty conic. In the chart $z=1$, over $\{\sigma=Q=0\}$ at $w=0$ all derivatives of $P+wQ$ vanish. For generic transverse coefficients the local equation is $xy+s^3=0$ times the curve. The component lies in $w=0$ and is disjoint from the gauge section $z=0$.

The full coefficient expansion also forces a second fixed component $E_1$ with multiplicity two. In the $\sigma$-bundle expansion the allowed coefficient classes at $k=3,4,5$ each have $e_1-f$ coefficient difference two, hence fixed $2e_1$. The residue has class $R=2(\sigma+h)+(E_1+F)$ and is base-point-free. The generic $\{E_1=Q=w=0\}$ curve has transverse $A_1$ geometry away from its intersections. These obstructions concern the precise hypersurface in Section 5. The seven blowup centres of Appendix B lie over $z=0$. Even at the elliptic zero section the Weierstrass total space is locally a smooth one-dimensional fibre times the singular base germ over $w=0$. The disclosed compact phase remains singular there.

**MAJOR, corrected surface type.** The gauge surface $\Sigma$ is smooth for generic coefficients. It is the blowup at the four common zeros of the two inner-bundle coefficients. All four lie on the conic $Q|_\sigma$. With the two original blowup points, the marked six points lie on one conic. The effective strict transform $2h-\sum_{i=1}^6x_i$ has square $-2$ and zero anticanonical degree. For six distinct generic points on the conic, Bézout gives positive anticanonical intersection for every other irreducible plane proper transform, and the exceptional lines have anticanonical degree one. This is a weak degree-three del Pezzo. The Picard pairing used for the Cartan calculation survives. The effective-cone and neutral instanton argument must include the $(-2)$-curve. [Li–Taylor §5 and Appendix B](https://www.alphaxiv.org/abs/2401.00040)

### Local non-minimal fibres

**PASS locally for P0, B45 and C45.** The intersection of the $f_3$ and $g_5$ classes along $\Sigma$ gives 25 points. The restrictions are generated by the corresponding last-bundle coefficients. On $A$ those coefficients have classes $E_1+4E_2+4F$ and $2\sigma+3E_1+6E_2+6F$, respectively, which are base-point-free. The generic transverse locus gives $s,f_3,g_5$ as local coordinates. These $(4,6,12)$ points are the non-flat enhancements of §3.2, with an extra sector. The ordinary cubic Yukawa interpretation does not apply.

In local Appendix B coordinates the full proper transform is recorded in the certificate. At $f_3=g_5=0$ it factors as
$$
e_4(e_2e_6y^2-e_1e_3^2e_5e_7x^3)=0 .
$$
The reduced fibre has the sole two-dimensional component $S=e_4=0$, four toric curves $V(e_1,e_2)$, $V(e_2,e_5)$, $V(e_5,e_6)$, $V(e_6,e_7)$ and the closure of the strict transform of the cuspidal component over $s=0$ away from the exceptionals. Subsets lying inside $S$ are already included as parts of that surface. Here the $e_i$ are proper toric coordinates of the Appendix B blowups, distinct from the base exceptional curves $x_i$. The Jacobian ideal with $(s_{\rm base},f_3,g_5)$ reduces to the unit ideal on all 15 affine charts. The complementary zero-section chart is regular over this smooth base locus.

The five maximal cones through $e_4$ give $\chi(S)=5$. Its ambient normal $e_4$ has degrees $(-1,-1,0,-1,-2)$ along the five toric boundary curves, in the order in the certificate. The other two ambient normal factors come from $f_3,g_5$, trivial on the fibre. Adjunction gives $c_2(Y)|_S$ of degree $\chi(S)+ e_4\cdot c_1(S)=0$. Ambient pushforward independently gives zero. Each base divisor restricts trivially to $S$, so $G_{\rm vert}\cdot S=0$. The chosen remainder curves avoid $C_{56}$ generically because $C_{56}\cdot x_3=C_{56}\cdot x_4=0$ in this marking. Thus $G_{\rm rem}\cdot S=0$ and the shifted pairing is zero for each coset on every one of the 25 surfaces. The frozen Cartan terms are divisor products, the hypercharge term is a remainder class, and the point-supported flux coefficient is set to zero. The zero-section and two-base-divisor transversality pairings vanish for the frozen class in the Appendix B model.

### Quantization and D3 balance

| Check | P0 | B45 | C45 |
|---|---|---|---|
| Shifted quantization on a smooth compact lift | **OPEN** | **OPEN** | **OPEN** |
| Appendix B point-fibre check | **PASS** | **PASS** | **PASS** |
| D3 balance on a smooth compact lift | **OPEN** | **OPEN** | **OPEN** |
| Frozen phase's smoothness prerequisite | **FAIL** | **FAIL** | **FAIL** |

**MAJOR.** The 91 ambient divisor-product probes per coset are integral for the formal shifted class. The local non-flat surfaces also pass. This is a subset of integral cycle tests. The independent Picard calculation gives
$$
K_B|_\Sigma+(E_1+F)|_\Sigma=3\sigma+3E_1-E_2
\equiv x_3+x_4+x_5+x_6 \pmod 2 .
$$
This is nonzero in $\operatorname{Pic}(\Sigma)/2$. Consequently the comparison of ambient pairings used in Appendix B is insufficient to infer divisibility of the fibral lift of this class. The sum of the three relevant E₇ nodes is in the Cartan matrix's radical mod 2, so the standard Cartan surfaces over these curves do not settle the residual parity either. No half-integral period of a smooth compact lift was established. A proof would need the saturated middle lattice or a full integral lift certificate on a specified resolution, including the disjoint base singularities. The three fluxes differ by integral divisor products and have identical remainder flux, so their shifted integrality is the same on any common model where those divisor products lift integrally.

**MAJOR.** Ambient Chern pushforward gives the *virtual* top Chern degree $1176$ and $1176/24=49$. This follows by integrating the degree-four piece of the adjunction quotient, including the seven ambient blowups. The vertical half-squares are exactly $32,45,45$ and the orthogonal remainder half-square is exactly $4$. The formal balances are therefore $13,0,0$ and integral. Since the hypersurface is singular, the virtual top Chern degree is not a computation of the Euler number of a smooth compact lift. That lift, its Euler number, the shifted lattice and any added flux sectors remain required. On a smooth compact Kähler fourfold a harmonic primitive $(2,2)$ class is self-dual. Nonnegative flux norm and saturation of the D3 budget are compatible. The base-limit primitivity check does not certify that a smooth global resolved chamber admits the same flux and Kähler limit.

## 4. Axions, flux family and instantons

**G003 discharged for the topological $H^2$ of the literal generic singular $B$. OPEN for the required smooth lift.** The graph projection to $A$ has point fibres off $C=\{P=Q=0\}$ and full last-bundle $\mathbb P^1$ fibres over $C$. The support of $C$ on $\Sigma\simeq Q$ has the two forced components and the generic residual curve $R|_\Sigma$. The two forced curves intersect once. The residual has square $20$ and intersects them in $1,2$, respectively. The residual system is base-point-free and big on $\Sigma$, so its generic section is irreducible and $C$ is connected. Proper base change gives $R^2p_*\mathbb Z=i_*\mathbb Z_C$ and $R^1p_*\mathbb Z=0$. The section line bundle $\mathcal O(a)$ has degree one on each full fibre. Since $H^3(A,\mathbb Z)=0$, Leray gives the four inherited generators and $a$ as an integral generating set. The same proof works for $\mathbb Z/n$ coefficients. In particular the difference of the two curves used for hypercharge pairs trivially with all of $H^2(B,\mathbb Z/n)$ for every $n$, proving its pushforward trivial in finitely generated $H_2(B,\mathbb Z)$. On the gauge surface its square is $-2$. The added integral periods of a repaired compact phase must be checked.

**F002 OPEN as a complete quantization statement.** Appendix B explicitly leaves fractional generators of integral $H^4$ open. A different physical coset could appear on a specified resolution. Passing a necessary subset of period tests supplies neither completeness nor an alternative witness.

**Vertical-only charges OPEN on a repaired phase.** Non-toric divisors in the same base cohomology lattice contribute only period combinations for the unfluxed charge formula. Fluxed M5 instantons have a Bianchi identity coupling the bulk $G_4$, worldvolume flux and fibral M2 insertions. A true discrete gauge symmetry of the full compact background is obeyed by the combined amplitude. Additional screening charges would diagnose an incomplete proposed remnant. In the *same* cyclic character quotient, an added class 2 kills class 2 and leaves a $\mathbb Z_2$ acting trivially on the listed RPV operators. An added odd class kills the whole quotient. Both enlargements remove the claimed RPV protection. An isolated candidate M5 charge or its zero-mode measure has not been derived. [Martucci–Weigand on fluxed M5 selection rules](https://www.alphaxiv.org/abs/1507.06999)

## 5. Viability and the lifetime map

**μ: CORRECTED.** The toric candidate gives a conditional upper bound on the least action, with minimum sampled value 311.97 for B45/C45. A coupling generated by that candidate would be negligible over the sampled band. The continuum lower bound of the frozen outer-cone relaxation is only 5.15. A TeV-scale μ requires an action in the envelope 22.39–41.70 under the assumed prefactor and scale inputs. The paper supplies no computed μ source. A Giudice–Masiero term is neutral under the candidate discrete group and could work with a suitable SUSY-breaking sector and a generated Kähler operator; the full Cartan charge must still be accounted for. No elementary class-zero singlet appears in these three 56 slots. A neutral composite does not justify elementary charged VEVs. A non-toric instanton below the toric candidate action remains possible in the model of the bound. Future versions of T002(iii) should require an explicit remnant-preserving source with a calculated or bounded viable μ range and the necessary zero modes or SUSY-breaking data if the goal is to screen physical vacua. This would be a future decision rule.

**Neutrinos: CORRECTED.** The designated $\nu^c$ Dirac term is charged in B45/C45 and $2[\nu^c]=2$ forbids its bare Majorana mass. The Weinberg operator is neutral. Moreover, $LH_u S_2$ in B45 and $LH_u S_1$ in C45 are neutral even before reducing modulo the lattice. Each of those alternative singlet slots has chiral index three. Their squared singlet operators are also neutral under the discrete remnant, so these supply alternative Dirac or seesaw selection rules with couplings and masses still to compute. Couplings to class-2 singlets also mean that an MSSM-sector LSP need not be the lightest state of the complete symmetry-charged spectrum.

**Unification: CORRECTED.** Section 4.7 supports a common leading stack-volume term before flux effects and explicitly anticipates remainder-flux splitting. A nonzero hypercharge flux square matters to gauge-kinetic corrections even when its pushforward vanishes. The weakly coupled type-IIB estimate would give a splitting of $1/(5g_s)$ for zero exotic $Q'$ pairs. Li–Taylor do not transfer that numerical formula to strongly coupled E₇. Equality of the fluxed model's matched gauge couplings remains OPEN. The reproduced counts of 180 and 246 are same-slot vectorlike pairs. The beta-function differences $38/5$ and $-1$ apply to that counted population. If the full population has a common light threshold $M_V$, the first inverse-coupling difference shifts by $(38/5)\log(M_{\rm GUT}/M_V)/(2\pi)$ in downward running, about 2.79 for one decade. A common light threshold causes substantial running and can drive strong coupling quickly. For split, unknown masses there is no numerical unification prediction. [Li–Taylor §4.7](https://www.alphaxiv.org/abs/2401.00040)

**Tier B frozen numerical model: reproduced. Physical lifetime interpretation: corrected.** For P0, exact continuum minimization of the frozen LP gives $S_{\rm LB}=22.91$ against the required 35.76. Re-pairing the sampled toric witnesses gives 72.89 at the cheapest sampled point. Zero modes, stronger instanton sectors and upper-bound direction matter. The P0 μ monomial is exactly neutral once dressed by $S_1S_2$. Its VEV product remains unspecified. A μ-scale fit cannot justify omitting other spurion couplings.

| Dimension-six surrogate | $e^+\pi^0$ partial lifetime, yr | $\bar\nu K^+$ partial lifetime, yr |
|---|---:|---:|
| Bottom-up | $2.04\times10^{31}$–$3.03\times10^{38}$ | $1.38\times10^{33}$–$1.20\times10^{40}$ |
| Top-down P0 | $2.55\times10^{38}$–$4.23\times10^{44}$ | $1.75\times10^{40}$–$1.70\times10^{46}$ |
| Top-down B45/C45 | $2.65\times10^{38}$–$4.04\times10^{44}$ | $1.83\times10^{40}$–$1.63\times10^{46}$ |

These ranges reproduce the unflipped SU(5) surrogate with its frozen overlap and mass assumptions. The corresponding X/Y masses, heavy-generator couplings and flavour rotations are uncomputed in E₇. R009 also assumes added rates are incoherent. An unconditional upper lifetime needs a lower bound on the full channel width, including possible interference between amplitudes with the same external states and chirality. A channel with uncomputed contributions cannot automatically use the dimension-six-only rate as an irreducible floor. The frozen numerical verdict is still UNDECIDED and the map NOT-READY. [Ellis et al., Eqs. 45 and 50](https://www.alphaxiv.org/abs/2003.03285)

The verified Hyper-K one-tank projections at 1.9 Mt yr are $7.8\times10^{34}$ and $3.2\times10^{34}$ yr at 90% CL, and $6.3\times10^{34}$ and $2.0\times10^{34}$ yr for $3\sigma$ discovery. DUNE §1.1.3.2 gives $1.3\times10^{34}$ yr at 400 kt yr and 90% CL for no candidates and 30% efficiency. The multiplicity calculation is $0.0027/(10\cdot3)=9.0\times10^{-5}$. The registry uses the eight program slots and conservatively adds the two theory-side pilot freezes identified in D004. The Poisson no-candidate reaches are $1.93\times10^{34}$, $7.91\times10^{33}$ and $3.21\times10^{33}$ yr. These rescale published projections under the frozen background-free approximation. They are not detector likelihood results at that local confidence level. [Hyper-K Table I](https://www.alphaxiv.org/abs/1805.04163), [DUNE §1.1.3.2](https://www.alphaxiv.org/abs/2002.03005)

M002 CONTROL-FAIL can be established over the full frozen region, including between sample points. The last invariant bundle fibre meets $B$ in degree one, has ambient volume $t_5$, and gives upper bounds on the squared minimum counted curve volume of $13/27$ (P0) and $208/667$ (B45/C45). This concerns the expressly frozen test on curves of $X$ *meeting* $B$. A corresponding intrinsic $B$ control claim would need an effective curve in $B$. The grid gives $M_{\rm KK}/M_{\rm GUT}=15.0$–171.6 (P0) and 15.1–166.8 (B45/C45). The mismatch persists in the stated models and is not a scale prediction for the corrected geometry.

The cheapest calculation capable of changing Tier B on a repaired candidate is to construct the charged triplet zero-mode mass and mixing matrix at one specified stabilized vacuum, contract its inverse with the two triplet Yukawa tensors and run the dressing and interference check for both channels. Cost estimate after inputs exist is below one CPU core-hour for finite-matrix contraction and dressing. No core-hour estimate for deriving the missing mass-generating background and overlap integrals is supported. An isolated instanton action or a free triplet-mass scan would leave the Tier B decision unchanged.

## 6. Severity ledger and O56 handoff

| 21C claim | Audit severity | Disposition |
|---|---|---|
| F1 geometry and reconstruction | CRITICAL | Intersection numbers reproduced. The literal base is singular and the gauge surface is weak del Pezzo. |
| F2 P0 coincidence | CRITICAL | Reproduced and independently certified at the displayed lattice. |
| F3 B45/C45 remnant | VERIFIED_PASS | Algebra reproduced. B/C related by the node-6 Weyl action. |
| F4 Tier A promotion conditions | CRITICAL | The required smooth compact phase is absent in the specified construction. |
| F5 μ | MAJOR | 311.97 is the sampled toric upper-bound candidate. Continuum lower bound is 5.15. |
| F6 P0 dimension 4 | MAJOR | Frozen bounds reproduced. Spurion, prefactor and zero-mode assumptions remain. |
| F7 triplets and dimension 5 | MAJOR | S005/R011 leave an end-to-end Tier B PASS unreachable here. |
| F8 scale tension | MAJOR | Sampled ratios reproduced, conditional on both normalization models and their scales. |
| F9 dimension-six bands | MAJOR | Surrogate rates reproduced. A total-lifetime ceiling needs a full-amplitude argument. |
| F10 control | MAJOR | Certified on the entire frozen M002 region using one ambient curve. |
| F11 vectorlike pairs and unification | MAJOR | Count reproduced. Physical splitting and mass thresholds remain open. |
| F12 singlets and neutrinos | MAJOR | Marked Dirac term forbidden, but an alternative neutral Dirac operator exists in both witnesses. |
| F13 hypercharge | VERIFIED_PASS | Integral topological kernel on literal generic $B$, smooth-lift extension open. |
| F14 cross-checks | VERIFIED_PASS | Archived numerical checks reproduced. Test coverage gaps detailed below. |
| F15 LSP | OPEN | Full mass spectrum and couplings to singlets are missing. |
| F16 P0 μ monomial | MINOR | Exact charge cancellation reproduced. |
| F17 compact flags | MAJOR | Local pairing passes. Absolute quantization and actual tadpole open on a smooth lift. |
| F18 neutral E3 | MINOR | Weak del Pezzo $(-2)$-curve must enter the effective-curve argument. |
| F19 P20 | MINOR | Frozen F003 comparison reproduced in the archive. |

F1–F19 tally is **3 CRITICAL / 9 MAJOR / 3 MINOR / 3 VERIFIED_PASS / 1 OPEN**. Outside that ledger, the preregistration reachability failure and escaped serialized mutations each warrant MAJOR.

The recommended exact scoped wording for O56 is

> No screened F-theory construction has established strict C4. For the literal Li–Taylor rigid E₇ hypersurface and the published seven-blowup phase, the base has forced singular curves outside the resolved gauge stack. The P0 flux also fails the exact μ/RPV coincidence test. B45 and C45 are equivalent marked Cartan-lattice charge witnesses under the node-6 Weyl reflection. Their local non-flat fibre screen passes, while the frozen phase does not furnish a smooth compact Tier A witness. A specified compact resolution or a different geometry, with its shifted flux lattice, D3 balance and fluxed gauge-coupling relation checked, can reopen the test.

Definition-of-Done Gate 1 remains open and the frozen M002 control test fails. Gate 2 gains the local charge, gauge-surface and point-fibre checks and a scoped obstruction to strict C4 promotion. C3 has selection rules only, with Yukawa rank and overlaps open. The Tier B observable map earns no Gate 5 credit.

## 7. Reproduction and hygiene

The clean-archive target is the pinned f82aad1 commit. The audit branch starts at 35f67a9. That commit and 92fa997 are ancestors of the audited target. All three quarantine ancestry checks returned false for the branch base and the audited target. The original mirror and a fresh Git archive match byte for byte.

The archived pytest suite passed 24, with zero failed, skipped or warnings. It checked all 40 archived Lean theorems using Lean 4.36.0 and four live failing mutations. Lean emitted zero warnings and used no sorry or native_decide. Printed axioms are confined to propext, Quot.sound and Classical.choice. Those proofs cover finite lattice arithmetic and marked pairing identities. The compact and geometric audit uses exact Python arithmetic and local polynomial ideals.

Full archive regeneration leaves 34 of 36 tracked files byte-identical. The sole differences are timing fields in tier_a.json and tier_b.json. All text control-byte checks pass. Live serialization mutations catch B45's verdict and P0's redundant mu_class. The P0 operator-class entry, the Smith diagonal field, and the handoff witness list escape the original assertions. The audit handoff is verified by full structural equality with the certificate-derived payload. The reproducible comparison and mutation harness is included.

For a rerun, extract the audited folder from the pinned Git object to a scratch directory and run its `python3 -B reproduce.py --tier-a` there under the frozen thread caps. From this audit folder, call `python3 -B reproduce.py --archive <path-to-regenerated-folder>`, then `python3 -B -m pytest -p no:cacheprovider -W error -v`. The archive comparison resolves the pinned Git objects in the shared repository. The audit's 12 tests passed with zero failures, skips or warnings.

The compute ledger bounds the measured and exploratory CPU time by 0.204 core-hours, below the 16-core-hour cap. No remote spend, push or PR.

## Honest Open Limits

- The audit gives a geometric obstruction for the literal hypersurface and the specified published resolution phase. A different or extended crepant resolution, treatment of its additional sectors and its compact tadpole are unresolved.
- The virtual Euler degree agrees with the reported number. No actual Euler number or absolute shifted-flux lattice of a smooth compact lift has been derived. The explicit local zero pairings supply no global divisibility theorem.
- The six box-10 passes are a finite-box charge result. The computation has not classified all integral Hodge fluxes or all E₇ models.
- The weak-surface corrections do not produce a stabilized geometry, a viable μ, a neutrino mass matrix, triplet masses or threshold-corrected unification. The rates remain conditional model calculations.
- B45/C45 Weyl equivalence is certified for the marked Cartan flux and the tested operator data. A fixed-chamber geometric automorphism and the spectrum of the non-flat sector are open.
