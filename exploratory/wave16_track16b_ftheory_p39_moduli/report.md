# Wave 16B · F₁₁ over P₃₉

**C1 HOLD · C4 HOLD.** At the prescribed tree matching coupling the conventional unit-stretched weak-coupling KKLT/LVS regime is excluded on this triangulation. The geometric volume-correction proxy passes the numerical cut at interior points of the unstretched cone. The KILL recommendation applies to the unit-stretched regime. The full route remains on HOLD.

| Task | Verdict | Result |
|---|---|---|
| 1 Geometry | PASS within inventory | K³ = 18, h¹¹(B) = 8, χ(Y) = 558, fourfold Hodge numbers (13, 4, 76, 392) |
| 2 Control | Certified obstruction with scope | τ_K ≥ 84 at unit stretch. At α⁻¹ = 26, sup V_E = 14.7305 and inf r = 0.0054801 |
| 3 Stabilization | HOLD | Three toric index-one candidates, at least five flat axion combinations in the restricted ansatz |
| 4 Flux and D3 | HOLD | Chirality placeholder leaves 22 D3 units. The extrapolated one-third benchmark for 76 directions requires more than 25⅓ |
| 5 Couplings | HOLD | Central benchmark needs Δ₃ − Δ₂ = +0.03565 at 1.234 × 10¹⁶ GeV. Finite thresholds open |
| 6 Proton decay | HOLD | Gauge-allowed RPV. The pion benchmark needs a product below 3.51 × 10⁻²⁵ at 2 TeV |
| 7 Scales | PASS for obstruction handoff | Vacuum scales, Hessian and C5 matching gap unassigned |
| Lean | PASS for arithmetic | 19 theorems, four live mutations |

## 1 · Geometry

**VERIFIED_PASS** [Certified arithmetic] The fan is reconstructed from B.46–B.47 and the fiber from (2.13–2.16). The reconstruction gives 18 unimodular maximal cones and 27 orbit-curve walls. Each wall row is the primitive relation among the two generators of the wall and its two neighbors. Repeated triples follow from the principal divisor relations. The Chow ring is the Stanley–Reisner quotient modulo the principal relations from the serialized rays. The integral basis is $(D_1,D_5,D_6,D_7,D_8,D_9,D_{10},D_{11})$. The Kähler cone is defined by strict positivity on all wall rows. The JSON gives the tensor and $c_2(B)=\sum_{i<j}D_iD_j$ pairings. B.48 lists a degree for $D_3$ that also applies to $D_1$ because B.46 makes them linearly equivalent. [Appendix B.4 and resolved fiber](https://www.alphaxiv.org/abs/2102.10115)

**VERIFIED_PASS** [Certified arithmetic] All coefficients have class $K=c_1(B)$. The resolved fourfold is the anticanonical hypersurface in $B\times F_{11}$. Write $F=c_1(F_{11})$, $\int F^2=5$, $\int c_2(F_{11})=7$ and $Kc_2(B)=24$. Expanding the total Chern class by adjunction and pushing through the hypersurface gives
$$ \chi(Y)=12Kc_2(B)+15K^3=558,\qquad \pi_*c_3(Y)=-2\left(\int F^2\right)K^2=-10K^2. $$
The product anticanonical polytope has 72 lattice points and its polar free sum has 19, including the origins. The direct-polytope facet interiors contribute three points. The dual-face products of codimensions two and three contribute 13 and four. The polar contributions at codimensions one and two are zero. This gives $h^{3,1}=72-6-3+13=76$, $h^{1,1}=19-6=13$ and $h^{2,1}=4$. The Hodge Euler relation independently agrees with 558. [Toric Calabi–Yau hypersurfaces](https://arxiv.org/abs/alg-geom/9310003), [fourfold Hodge relation](https://arxiv.org/abs/hep-th/9701023)

**VERIFIED_PASS** [Structure sheaf cohomology] All toric base surfaces are rational. For the full pullback of $S$, the relative anticanonical sequence gives $\pi_*\mathcal O=\mathcal O_S$ and $R^1\pi_*\mathcal O=\mathcal O_S(-K)$. Leray has no available differential from $H^0(R^1)$ to $H^2(\mathcal O_S)$ for these toric surfaces. Serre duality gives $h^{0,3}=h^0(S,\mathcal O_S(S))$, and adjunction gives $\chi(\mathcal O_{\hat S})=-KS^2/2$. The $h^{0,3}$ counts are computed from lattice sections modulo the defining section. For class $mK$, toric vanishing and the restriction sequences give $h^\bullet(\mathcal O_S)=(1,0,h^0_B((m-1)K))$ and $H^0(R^1)=0$. The two stack surfaces $W_2,W_3$ are K3s. The residual discriminant class is $7K$ after removing multiplicities 2 and 3 from $12K$.

| Divisor or class | Base h of O | Vertical h of O | Vertical χ |
|---|---:|---:|---:|
| $D_1,D_3$ and their moving representatives | (1,0,0) | (1,0,0,1) | 0 |
| $D_2,D_6,D_{11}$ | (1,0,0) | (1,0,0,0) | 1 |
| $D_4,D_5,D_7,D_9$ | (1,0,0) | (1,1,0,0) | 0 |
| $D_8,D_{10}$ | (1,0,0) | (1,0,5,0) | 6 |
| Smooth $K$, including the full pullbacks of $W_2,W_3$ | (1,0,1) | (1,0,1,11) | −9 |
| Cartier $7K$ residual discriminant, full pullback | (1,0,832) | (1,0,832,1274) | −441 |
| Five resolved components over the two stack divisors | (1,0,1) | (1,0,1,0) | 2 |

Four stack components are products of the relevant ambient fiber curve with its K3 locus. For the affine SU(2) component $C=\pi^*W_2-e_1$, the Koszul sequence reduces $H^i(Y,\mathcal O_Y(-C))$ to $H^i(B\times F_{11},\mathcal O(-K+e_1))$. There is one class each in degrees 3 and 4 because $e_1$ is a $(-2)$-curve, $h^\bullet(\mathcal O(e_1))=(1,1,0)$, and $\mathcal O(e_1-F)$ is acyclic by duality. The degree-four class maps isomorphically to $H^4(\mathcal O_Y)$ since $C$ has dimension three. The $7K$ row uses the structure sheaf of the Cartier divisor and its Cartier pullback.

## 2 · Gauge-volume bound and higher-curvature control

**VERIFIED_PASS** [Conventions] Let $J=J_E/\ell_s^2$ use the ten-dimensional Einstein metric with $\ell_s=2\pi\sqrt{\alpha'}$. Write $\tau_S=SJ^2/2$ and $\mathcal V_E=J^3/6$. Use the kinetic term $-\operatorname{Re}f\,F^a_{\mu\nu}F^{a\mu\nu}/4$ and $\operatorname{tr}_{\bf fund}(T^aT^b)=\delta^{ab}/2$. Then the disk rule $1/g^2=\mu_7(2\pi\alpha')^2\operatorname{vol}_E(S)/2$ gives $\operatorname{Re}f=\tau_S/(4\pi)$. This matches $g_{2,3}^{-2}=\operatorname{vol}_{\rm QSM}(S)/2$ when $\operatorname{vol}_{\rm QSM}(S)=\tau_S/(2\pi)$. Both non-Abelian stacks wrap class $K$, and the Abelian rule uses $g_Y^{-2}=\operatorname{vol}_{\rm QSM}(b_Y)$ for Shioda height $b_Y=5K/6$. Thus $f_3=f_2=(3/5)f_Y=f_1$ at tree level. The common inverse fine structure constant equals $\tau_K$. The class $K$ is nef and big and lies on the boundary. [QSM section IV and footnote 4](https://www.alphaxiv.org/abs/1903.00009)

**CRITICAL** [Certified stretched-cone obstruction] Let $J_*$ have basis coefficients $(1,1,3,1,3,3,4,6)$ and $\lambda=\min_i J\cdot C_i$ over invariant curves. Ten distinct wall rows have $J_*\cdot C_i=1$. The seven others are explicit nonnegative integral combinations of the ten. Thus $H=J-\lambda J_*$ is nef. Nonnegativity of mixed nef intersections gives $\tau_K\ge \lambda^2 KJ_*^2/2=84\lambda^2$. Equality is attained along the ample ray $J_*$. At $\tau_K\le26$ the smallest Einstein-frame curve area is at most $\sqrt{13/42}=0.55635$. In a uniform weak-coupling regime $J_{\rm string}=\sqrt{g_s}J_E$ and $g_s\le1$ make the string-frame minimum at most as large. Unit stretch in $\ell_s^2$ requires inverse tree coupling at least 84, or $84/g_s$ at uniform $g_s<1$. Matching to 26 from that region would require corrections of at least −58 inverse-coupling units even at $g_s=1$. The bound rules out the stated unit-stretch criterion under tree matching. [QSM discussion of the stretched cone](https://www.alphaxiv.org/abs/1903.00009)

**VERIFIED_PASS** [Certified extrema for the specified term] Set $A=K^2J$, $B=KJ^2$, $C=J^3$, $D=K^3=18$. Khovanskii–Teissier gives $C^2D\le B^3$ and $A^2\ge BD$, hence $A/C\ge D/B$. Fix $B=2\tau_K$. The extrema are approached with $J\propto K+\epsilon J_*$ as $\epsilon\to0^+$, so they are a supremum and infimum on the open cone.

Grimm–Keitel–Savelli–Weißenbacher (GKS), (3.12–3.18), give $\mathcal V_b=\mathcal V_b^0+\int_B v_b\,\pi_*c_3(Y)/96$ in their unwarped reduction. The conversion is $v_b=2\pi J$. One check uses the tree M5/E3 action. In the GKS convention $2\kappa_{11}^2=(2\pi)^5\ell_M^9$, M5 tension is $1/((2\pi)^3\ell_M^6)$. Wrapping the fiber times the four-cycle gives $v^0\tau_M/(2\pi)^3=\tau(v_b)/(2\pi)$ by (3.13). The IIB E3 action is $2\pi\tau(J)$. Thus $\tau(v_b)=(2\pi)^2\tau(J)$. The relative correction in these units is
$$ r_{c_3}=\frac{10A}{96(2\pi)^2\mathcal V_E},\qquad
\inf r_{c_3}=\frac{45}{8(2\pi)^2\tau_K},\qquad
\sup\mathcal V_E=\frac{(2\tau_K)^{3/2}}{6\sqrt{18}}. $$
Equation (3.14) also gives a common gauge-coordinate shift of $-\tau_K r_{c_3}+180/[96(2\pi)^2]$. Even at $r_{c_3}=0.2$ this term leaves a unit-stretched point with inverse coupling greater than 67. The fourfold Euler characteristic enters the tadpole, while the pushed-forward $c_3$ pairing enters this volume correction. [GKS, equations (2.16) and (3.12–3.18)](https://arxiv.org/abs/1312.1376)

| τ_K | sup V_E | inf r |
|---:|---:|---:|
| 24 | 13.063945 | 0.0059368 |
| 25 | 13.888889 | 0.0056993 |
| 26 | 14.730501 | 0.0054801 |

The comparisons use $3.14<\pi<22/7$. All four thresholds 0.05, 0.10, 0.15 and 0.20 have interior points below them. At $\tau_K=26$, take $100K+J_*$ and normalize by $\sqrt{52/191568}$. This gives $r=0.005481$.

![Control bounds across the tree matching window](control_bounds.png)

**Figure.** Panel (a) gives the sharp upper bound at uniform $g_s=1$ and bounds weak couplings, for which string-frame area is smaller. Panel (b) gives the infimum of the GKS correction. Both curves evaluate exact formulas with no fit or sampling uncertainty.

**MAJOR** [Effective-action scope] The $c_3$ term is a correction to geometric coordinates in one perturbative scheme. GKS retain no-scale at this order. The ratio gives a termwise geometric diagnostic and no all-orders estimate for a generic $\mathcal N=1$ background. A separate weak-coupling exercise uses a smooth double cover branched in $2K$, with $\chi=-84$ and the shifted value $\chi_{\rm eff}=-84+2\int_XD_{O7}^3=-12$. With $\xi=-\zeta(3)\chi_{\rm eff}/[2(2\pi)^3g_s^{3/2}]$ and $\mathcal V_X=2\mathcal V_E$, even the maximum volume gives ratios near 0.0312 at $g_s=0.1$ and 0.0883 at 0.05. The specific direct-SM degeneration, with its bundles and singular loci, has no validated smooth weak-coupling reduction here. [Higher-curvature uncertainties](https://arxiv.org/abs/1901.04758), [weak-coupling expansion and Euler shift](https://arxiv.org/abs/2106.04592)

## 3 · Kähler and axion stabilization

**OPEN** [HOLD] The stated unit-stretched region is empty. On the unstretched cone, the necessary neutral zero-mode count isolates $D_2,D_6,D_{11}$. The restricted ansatz $W=W_0+\sum_{i=2,6,11} A_i e^{-2\pi T_{D_i}}$ has rank three in the eight axion charges even if all three terms are present. With constant prefactors and a shift-symmetric perturbative Kähler potential it leaves at least five flat axion combinations before gaugings. The visible stacks carry charged matter and cannot be used as pure Yang–Mills condensates. The generic residual discriminant has no established condensing gauge factor. Charged zero modes, flux selection, extra non-toric divisors and prefactors remain open. There is no reported stationary point, Hessian or AdS energy.

## 4 · Complex structure, axio-dilaton and D3 positions

**MAJOR** [Tadpole arithmetic and conditional inference] The bare charge is $558/24=93/4$. The published vertical placeholder gives $Q_{\rm chir}=45/(2K^3)=5/4$ and $N_{D3}=22$ by (A8). 22 is already the residual, before stabilization flux. For an orthogonal horizontal addition the cross term vanishes, so preserving the gauge sector requires a quantized supersymmetric candidate with $Q_{\rm horiz}\le22$. The vertical classes stay type $(2,2)$ along the polynomial family and supply no horizontal GVW fixing there. Extrapolating the large-moduli conjecture $Q_{\rm stab}>n/3$ to all 76 directions gives more than $25\frac13$, exceeding both bare and residual budgets. The 0.44 benchmark gives 33.44. If only 63 polynomial directions are needed in a gauge-preserving slice, the one-third extrapolation leaves an interval above 21 up to 22, while 0.44 gives 27.72. The deformation count on the gauge-preserving massive slice is unresolved. This is a conditional comparison, with no finite-geometry budget certificate. [QSM tadpole, Eq. A8](https://www.alphaxiv.org/abs/1903.00009), [Bena–Blåbäck–Graña–Lüst conjecture](https://arxiv.org/abs/2010.10519)

**OPEN** [HOLD] The varying axio-dilaton is encoded in the F-theory complex structure. Up to 22 mobile D3-branes after the placeholder give up to 66 complex position coordinates before identifications and further flux. BPS tree-level D3 positions need additional position-dependent stabilization. A full vacuum must also account for surviving modes associated with $h^{2,1}(Y)=4$. No period matrix or flux-lattice existence or nonexistence certificate has been computed. Final 16A flux and spectrum were unavailable.

## 5 · Two-loop running and threshold structure

**VERIFIED_PASS** [Numerical benchmark] The inputs are $\hat\alpha_{\rm EM}^{-1}(M_Z)=127.930$, $\hat s_W^2=0.23122$ and $\alpha_s(M_Z)=0.1180\pm0.0009$. The reference uses two-loop gauge and one-loop third-family Yukawa equations, approximate electroweak Yukawa inputs $(0.990,0.0165,0.0100)$, six-flavor treatment from $M_Z$, and a single superpartner step. It converts $\overline{\rm MS}$ to $\overline{\rm DR}$ via $-C_2(G_i)/(12\pi)$ in inverse couplings and uses tree Yukawa matching with $\tan\beta=10$. Individual superpartner, top-decoupling and finite Yukawa thresholds are outside this benchmark. At $M_{12}=1.2336\times10^{16}$ GeV for $M_{\rm SUSY}=2$ TeV, the inverse couplings are $(25.58882,25.58882,25.62447)$. For $\alpha_i^{-1}=\tau_K+\Delta_i$, this requires $\Delta_1-\Delta_2=0$ and $\Delta_3-\Delta_2=+0.03565$. Varying $\alpha_s$ at 2 TeV gives $[-0.02597,+0.09821]$. Scanning the step from 1 to 10 TeV gives sampled extrema $[-0.3847,+0.2531]$. Surviving adjoints or vectorlike matter can change the running. [PDG inputs](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-guts.pdf), [SM beta functions](https://arxiv.org/abs/hep-ph/0207271), [MSSM beta functions](https://arxiv.org/abs/hep-ph/9311340)

**OPEN** [HOLD on finite threshold] Geometric shifts depending only on the common divisor class are universal in GUT-normalized units. The direct fibration has no SU(5)-breaking hypercharge flux and no corresponding DBI splitting. Chirality flux can affect local bundles. The vanishing flux-induced hypercharge mass condition supplies no value for finite gauge-kinetic thresholds. The local twisted 8D bulk complexes live on two K3s and can carry inequivalent metrics or bundles. Their adjoint vector coefficients are $(0,-6,-9)$. If each trivial-bundle K3 contributes one adjoint chiral from $h^{0,2}=1$, they become $(0,-4,-6)$ before masses. The height-pairing vector has no charged Abelian adjoint tower.

Localized representations have respective Dynkin vectors $T_i$ in GUT normalization. These are $Q=(1/10,3/2,1)$, $U=(4/5,0,1/2)$, $D=(1/5,0,1/2)$, $L=(3/10,1/2,0)$ and $E=(3/5,0,0)$. The curve arithmetic genera are $10,10,82,82,10$ by adjunction in the K3 surfaces. Each massive vectorlike pair contributes $2T_i\log(\Lambda/m)/(2\pi)$ in inverse-coupling units. Summing over the tower gives primed Laplacian determinants plus local counterterms. For matter curves the two Dolbeault spectra pair away from zero and the nonzero determinants give holomorphic analytic torsion and a scale term in the local theory. Unknown nonzero spectra, Higgs bundles, warping and finite string terms preclude a reachability verdict on any genuinely controlled vacuum. [Threshold determinants](https://arxiv.org/abs/0808.2223), [matter curves](https://www.alphaxiv.org/abs/2102.10115)

## 6 · Proton decay

**MAJOR** [Gauge selection and suppression] The generic fibration realizes $(SU(3)\times SU(2)\times U(1)_Y)/\mathbb Z_6$. It supplies no verified additional matter parity. The quotient generator acts trivially when $2t+3w+6Y=0\bmod 6$, with color triality $t$ and doublet parity $w$. Contractions use color epsilon tensors or color pairings and weak epsilon tensors. The two down indices in $U^cD^cD^c$ are antisymmetric.

| Dimension and EFT | Gauge-allowed structures |
|---|---|
| 4, renormalizable SUSY interactions | $U^cD^cD^c$ violates $B$. $LQD^c$, $LLE^c$ and bilinear $LH_u$ violate $L$ and can participate with baryon violation |
| 5, superpotential and Kähler terms | $QQQL$, $U^cU^cD^cE^c$, $QQQH_d$, and the basis-dependent Kähler operator $QQ(D^c)^\dagger$ |
| 6, SM four-fermion basis | $qqq\ell$, $duq\ell$, $qque$, $duue$ and conjugates. Here $u,d,e$ are right-handed and all four classes have $|\Delta B|=|\Delta L|=1$ |

Even matter parity would permit $QQQL$ and $U^cU^cD^cE^c$. The QSM geometry supplies no bound on the relevant overlaps or flavor alignment in this analysis. Direct breaking supplies no obligatory four-dimensional SU(5) $X,Y$ multiplet. Heavy matter or string states could still generate effective coefficients. [QSM decay discussion](https://www.alphaxiv.org/abs/1903.00009), [SM dimension-six operators](https://arxiv.org/abs/1008.4884), [nonholomorphic RPV](https://arxiv.org/abs/1309.5957)

**OPEN** [Illustrative lifetimes] For a single infrared coefficient use $\Gamma=m_p(1-m_P^2/m_p^2)^2|C_6W_0|^2/(32\pi)$, with $|W_0|=0.159/\sqrt{2}$ for the pion and 0.0443 GeV² for one kaon chiral structure at 2 GeV. Neglect interference and set unknown flavor and running factors to one. Super-K's pion bound of $2.4\times10^{34}$ years requires $|C_6|<8.76\times10^{-32}\ {\rm GeV}^{-2}$. The kaon reference bound of $5.9\times10^{33}$ years gives $6.08\times10^{-31}\ {\rm GeV}^{-2}$ for the chosen projection. For 2 TeV squark exchange this means $|\lambda'\lambda''|<3.51\times10^{-25}$ or $2.43\times10^{-24}$, respectively, for the participating flavors. The pion limit corresponds to equal couplings below $5.92\times10^{-13}$. [Lattice form factors, Table VIII](https://arxiv.org/abs/2111.01608), [Super-K pion](https://arxiv.org/abs/2010.16098), [Super-K kaon](https://arxiv.org/abs/1408.1195)

| Single-coefficient benchmark | τ(e⁺π⁰), years | τ(K⁺ν̄), years |
|---|---:|---:|
| Unit RPV coupling product, 2 TeV squark | $2.95\times10^{-15}$ | $3.48\times10^{-14}$ |
| Unit dim-5 at $10^{16}$ GeV, wino dressing $\alpha_2 M_2/(4\pi m_{\tilde f}^2)$ with 1 TeV wino, 2 TeV sfermions and $\alpha_2=0.033$ | $4.28\times10^{16}$ | $5.05\times10^{17}$ |
| Heavy exchange with $C_6=0.5/(10^{16}\ {\rm GeV})^2$ | $7.37\times10^{36}$ | $8.71\times10^{37}$ |

These benchmarks illustrate the required suppression. The dressing uses a unit loop shape. Multiple flavor and chiral structures can contribute to the kaon channel.

## 7 · Gap and species scale for 16C

**VERIFIED_PASS** [Handoff] The committed JSON supplies topology, control bounds, a small-correction point and the provisional tadpole. Vacuum $g_s$, all $\tau_i$, $\mathcal V_E$, $M_s$, the lightest $M_{\rm KK}$ and its cycle, $m_{3/2}$, $\Lambda_{\rm sp}$, the Hessian and the C5 gap are null. The volume supremum occurs at a limiting shape with shrinking curves. It cannot determine a mass gap.

**OPEN** [Species count] For one $d$-dimensional isotropic tower in a Weyl regime, $N_{\rm sp}(\Lambda)\simeq g A_d(\Lambda/M_{\rm KK})^d$, giving $\Lambda_{\rm sp}=(M_{\rm Pl}^2 M_{\rm KK}^d/(g A_d))^{1/(d+2)}$. Here $g$ counts fields and $A_d$ counts states in the chosen unit-radius momentum lattice up to its Weyl prefactor. Anisotropy, brane KK modes and string excitations can change the counting. C5 receives no gap and no compactified Wilson point.

## Reproduction and Lean

**VERIFIED_PASS** Pure Init Lean checks the contractions, wall identities, rational volume and correction inequalities, tadpole arithmetic and the selected center, hypercharge and baryon-number rules. Geometry theorems, effective-action validity, flavor contractions and amplitudes are external. After setting the six dispatch environment variables, run python3 reproduce.py, python3 control_figure.py, python3 lean_audit.py, then pytest -p no:cacheprovider -W error -v from this folder. Downloads were read as source evidence and are recorded with digests in sources.tsv. The reconstruction starts from the pinned clean commit and Appendix B. No earlier-wave code was copied. Remote spend was zero and no push or PR was made.

## Honest Open Limits

- The exact obstruction assumes classical matching, the specified units and the unit-area criterion. Strong coupling, alternative control criteria and complete corrected matching remain unresolved.
- The divisor inventory covers the eleven toric base pullbacks, their moving representatives where applicable, the non-Abelian components, and the relevant anticanonical and residual discriminant classes. Arbitrary effective combinations and flux-lifted instanton zero modes remain open.
- The full flux lattice, gauge-preserving deformation rank, masses and D3 positions remain open. The finite-geometry tadpole comparison uses a conjectural extrapolation.
- C4 needs the actual spectrum, finite KK and string thresholds, and computed proton-decay coefficients.
- The work excludes one conventional C1 regime and passes along the absence of a matching gap for C5. It completes no positive criterion for C1, C4 or C5.
