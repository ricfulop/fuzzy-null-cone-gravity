# Wave 57 Track 2A | Independent audit of the master Holst action and FRG bridge

**REFUTED.** PR #144 assigns the conformal-coupling sign to the positive plateau couplings. Correcting the sign takes the C1a-N1 load from antiscreening to screening and eliminates the positive Newton-coupling fixed point in both of the target's one-loop cutoffs. The unchanged target reducer returns MASTER_HOLST_OBSTRUCTED. The result concerns the published bridge and its own equations. The existence of a fixed point in a more general gravity-matter theory remains open.

Audit anchor 41e52ed21e5e949ef7a2788eb10a266f40375327. The six frozen files were committed directly above it in db31b8b06ef7088bf3d412756110bb2bae80b1d8. The four forbidden commits are unreachable. All calculations ran on local CPU at zero paid spend. A disposable smoke test used one local git push into a temporary bare seed and removed that seed after replay. Network Git publication, PR opening, Spark, cloud GPU and VBM writes were all zero.

## M1 | First-principles reconstruction

The Lorentzian Hodge operator in electric/magnetic bivector blocks has off-diagonal blocks $I,-I$ and squares to $-I_6$. Each paired block contributes $1+\gamma^{-2}$ to $\det(\star-I/\gamma)$, giving $(1+\gamma^2)^3/\gamma^6$. The inverse degenerates at $\gamma=\pm i$. The residues of the torsion weight $\gamma^2/(1+\gamma^2)$ are $+i/2,-i/2$.

The time-gauge potential is $E\,\delta(\Gamma+\gamma K)/(8\pi G\gamma)$. The prescribed boundary symplectic normalization sets $k=A/(4\pi\gamma\ell_P^2)$. Substituting $A=4\pi R_*^2$, $R_*=GE_{\max}$ and $\ell_P^2=G\hbar$ gives $GE_{\max}^2/(\gamma\hbar)$ in $c=1$ units. The CS normalization uses the specified boundary connection. Other isolated-horizon choices carry a factor involving $1-\gamma^2$. [Engle, Noui, Perez and Pranzetti](https://www.alphaxiv.org/abs/1006.0634)

For $u=(k+2)^{-1}$, the quantum dimension product is $3/4-\pi^2u^2/16-\pi^4u^4/96+O(u^6)$. The area gap is $8\pi\gamma\ell_P^2\sqrt{[1/2]_q[3/2]_q}$. Relative to $4\sqrt3\pi\gamma\ell_P^2$, its series is $1-\pi^2u^2/24-\pi^4u^4/128+O(u^6)$. Independent partition sums give $\gamma_{U(1)}=0.237532957965921$, $\gamma_{SU(2)}=0.274066858232830$, gaps $5.17004554$ and $5.96522752\,\ell_P^2$, and thermal areas $7.85541998$ and $10.05837561\,\ell_P^2$. The computed SU(2) gamma differs from the nominal frozen constant 0.27406739773282 by $5.40\times10^{-7}$.

The torsion Hessian determinant is $-(\gamma^2+1)/(2304\pi^2G^2\gamma^2)$. The independent Hessian inversion gives
$$
T_\mu=-6\pi G\frac{\gamma(\alpha_H\gamma+1)}{\gamma^2+1}J_{5\mu},\qquad
S_\mu=24\pi G\frac{\gamma(\gamma-\alpha_H)}{\gamma^2+1}J_{5\mu}.
$$
The on-shell term is
$$
L_{4\psi}=-\tfrac32\pi G\,\frac{\gamma^2}{1+\gamma^2}(1-2\alpha_H/\gamma-\alpha_H^2)J_{5\mu}J_5^\mu.
$$
At $\alpha_H=0$, the weight tends to one for large $|\gamma|$, yielding Einstein-Cartan. At $\alpha_H=-1/\gamma$, the bracket is $1+\gamma^{-2}$, giving the same coefficient at every real nonzero $\gamma$. With $N_p=4\pi R_*^2/\bar a$, $\Omega_c^2=\pi\gamma_0^2\gamma_J\gamma_{\eta,1}/\bar a$ has no radius dependence. All nine symbolic checks pass under the stated model assumptions. [Symbolic and observational receipts](results/physics.json)

## M2 | Sign, cutoff and trajectories

Wave 51 specifies the Jordan potential $\lambda_H h^4/4+\lambda_{HS}h^2S^2/4+\lambda_SS^4/4$ and $\Omega=1+\xi_Hh^2/M_P^2+\xi_SS^2/M_P^2$, with Einstein-frame $U=V/\Omega^2$. In the full doublet notation the Lorentzian curvature coefficient is $+\tfrac12(M_P^2+\xi_SS^2+2\xi_HH^\dagger H)$. Substituting $H=(h_1+ih_2,h_3+ih_4)/\sqrt2$ makes $2H^\dagger H=\sum_a h_a^2$. Each canonically normalized component carries $\xi_H$, giving $4\xi_H+\xi_S=38.3$. [Wave 51 inflation implementation](../../exploratory/wave51_unified_desert_cosmo_r5/reference/inflation2f.py)

The Euclidean Einstein term is $-M_{\rm eff}^2R/2$. The fixed-metric scalar fluctuation operator is $D=-\nabla^2+\xi_E R$ with $\xi_E=-\xi_{\rm inf}$. The normal-coordinate heat kernel gives $R/6$ for the Laplacian, and the endomorphism contributes $-\xi_E R$ in the expansion of ${\rm Tr}\,e^{-sD}$. Hence $a_1=(1/6-\xi_E)R$, with $\xi_E=+1/6$ conformal. Positive plateau couplings give the relative weight $1+6\xi_{\rm inf}$ in this projection. Percacci-Vacca Eq. (I.1) uses $-F(\phi)R$. Wetterich-Yamada Eqs. (33)-(38) and (A27) show the negative-curvature shift in the scalar Hessian and the decrease of $F$ from the positive $F'$ term. Dona-Eichhorn-Percacci Eq. (35) fixes the minimal counting with gravitational offset $-46$ in the target normalization. Their Eq. (46) gives a separate $-22$ choice. Their full anomalous-dimension equation (48) is a matrix system. [Dona-Eichhorn-Percacci](https://www.alphaxiv.org/abs/1311.2898) [Percacci-Vacca](https://www.alphaxiv.org/abs/1501.00888) [Wetterich-Yamada](https://www.alphaxiv.org/abs/1906.01721)

The spectrum is $(N_S,N_W,N_D,N_V)=(15,84,42,12)$, with boson/fermion counts 39/168, species $W=411$, thermal $g_*=186$, and supertrace $-129$. The minimal load is $15+84-48=51$, and the curvature increment is $6(38.3)=229.8$.

| Assignment | $B_{\rm mat}$ | $B_{\rm tot}=B_{\rm mat}-46$ at $\lambda=0$ |
|---|---:|---:|
| Minimal | 51 | 5 |
| Target nonminimal sign | -178.8 | -224.8 |
| Canonical plateau sign | 280.8 | 234.8 |

The suggested numbers 257.8 and 211.8 each require subtracting an additional 23 absent from the target equations. With the Type Ia offset $-22$, the same canonical matter addendum gives 258.8 at zero cosmological constant. The corrected staircase jumps from $-18$ to $+188.8$ when the singlet activates at $10^8$ GeV and stays positive above it.

**Analytic obstruction in both one-loop cutoffs.** For $\lambda\le0$, monotonicity of $\Phi_1^1(w)$ implies $B_1(\lambda)>0$ for minimal and canonical plateau matter. Hence $\eta=-2$ is impossible at positive $g$. For Litim and $0<\lambda<1/2$ set $q=1-2\lambda$, $D=B_{\rm mat}-20$. Positivity of $g_*=12\pi q/(26-Dq)$ requires $0<q<26/D$. Multiplying the cosmological beta function by $26-Dq$ gives the zero condition
$$
-22+(2D-359)q-2Dq^2=0.
$$
For minimal matter $D=31$, all terms are negative. For plateau matter $D=260.8$, the polynomial increases on the allowed interval and its upper endpoint value $30-411(26/260.8)$ is negative. For the exponential cutoff $r=z/(e^z-1)$, $P=z+r$ satisfies $P-1\ge z/2$. Thus $\Phi_2^1(-1)\le2\int (r-zr')\,dz=4\zeta(2)$ while $\Phi_2^1(0)=2\zeta(3)$. The cosmological source $10\Phi_2^1(-2\lambda)-137\Phi_2^1(0)$ is strictly negative for positive $\lambda<1/2$, so $\beta_\lambda<0$ at positive $g_*$. The regulator pole is outside the flow domain.

**Denominator stress.** In a single-running-normalization closure $\eta_N=gB_1/(1-gB_2)$, and $g_*=-2/(B_1-2B_2)$. A positive fixed point on the regular branch connected to $g=0$ requires $B_1<0$. I integrated $\Phi_n^p$ with numerator $r-zr'$ and its tilded counterpart with numerator $r$, both weighted by $z^{n-1}/[\Gamma(n)(P+w)^p]$. The Litim moments are $1/[\Gamma(n+1)(1+w)^p]$ and $1/[\Gamma(n+2)(1+w)^p]$. The matched stress dresses the retained graviton trace by $-\eta_N\widetilde\Phi/2$, including its cosmological beta-function term. The second stress uses the standard single-metric Type I graviton kernel with the fixed matter addendum. At $\lambda=0$ the matched $B_2$ values are (0.34483571, 0.68967142) and the Type I values are (0.02652582, 0.21220659), given in Litim/exponential order. [Reuter Einstein-Hilbert flow](https://www.alphaxiv.org/abs/hep-th/9605030)

| Cutoff and projection | Target-sign $(g_*,\lambda_*)$ | $1-g_*B_2$ | Plateau root |
|---|---:|---:|---|
| Litim, one loop | (0.17760768, -0.46578186) | 1 | None |
| Exponential, one loop | (0.10960189, -1.38485051) | 1 | None |
| Litim, matched denominator | (0.17178499, -0.44407142) | 0.96863 | None |
| Exponential, matched denominator | (0.10650356, -1.32548216) | 0.97294 | None |
| Litim, Type I denominator | (0.19711952, -0.51140590) | 1.00526 | None |
| Exponential, Type I denominator | (0.11805001, -1.47317978) | 1.00184 | None |

The denominator rows are numerical scans over $-40\le\lambda\le0.4999$. The full matter-coupled flow, including its wavefunction renormalizations and curvature operators, remains unclosed. The control roots, critical exponents and residuals are in [the FRG receipt](results/frg.json).

**Running curvature couplings.** The one-loop logarithmic curvature term in a fixed-background matter projection is proportional to ${\rm tr}\{V''(X_E-I/6)\}R$. With $\delta_i=\xi_{i,\rm inf}+1/6$, the beta matrix in units of $16\pi^2$ has diagonal entries $12\lambda_H+6y_t^2-\tfrac32g_Y^2-\tfrac92g_2^2,6\lambda_S$ and off-diagonals $\lambda_{HS},4\lambda_{HS}$, in Higgs/singlet order. I used representative fixed inputs $\lambda_H=0.05,\lambda_S=5\times10^{-7}$, $(y_t,g_Y,g_2)=(0.5,0.46,0.53)$, portal $-0.005,0,+0.005$, and evolved over ten decades. Higgs endpoints range from 1.06553 to 1.11774 and singlet endpoints from 34.29652 to 34.30359. The plateau coefficients remain positive, with negative Euclidean coefficients. The displaced conformal point is fixed in the matter-only projection. All three matrices have a positive eigenvalue, hence generically growing trajectories if the fixed matrix is extrapolated. No sampled finite trajectory reaches zero or a pole. Running matter interactions and graviton feedback can change those flows.

**Holst sector.** Harst-Reuter Eq. (6.1c) is Euclidean and contains $12\ln[(\gamma^2-1)^2/\gamma^4]$. The preferred-gauge $B_1$ coefficients give $g_*=1.52507554,\lambda_*=0.57332644,\gamma_{*,E}=0.0044660200$ at $m=1$. Replacing only the logarithm by its $\gamma^2+1$ form yields 0.0044661091. The archived value is Euclidean, and the formal replacement supplies no Lorentzian Hessian or contour. In the fixed-$\lambda$ subsystem the $B_{2,3,4}$ candidates obey $\gamma_*^2=-P_8/(P_9+P_{10})$ wherever positive. The absence claimed in the paper is for the full three-dimensional flow. The $B_1$ coefficient $\beta_\gamma/(g\gamma)=-23/(8\pi)$ at $\lambda=0$ rederives exactly. [Harst-Reuter](https://www.alphaxiv.org/abs/1410.7003)

Daum-Reuter's $\theta_\gamma=-1.98$ near zero and $\theta_{1/\gamma}=+1.94$ near infinity imply positive flow in those positive-$\gamma$ endpoint charts, with no constant-sign inference for the whole matter flow. Benedetti-Speziale's Eq. (7.24), formally continued with $x_E=-x_L$, gives $\beta_\gamma=(g/(8\pi\gamma))(1+\gamma^2)(23\gamma^2-5)$ in the adopted normalization. The finite zero is 0.46625240. The exponent at the separate partially off-shell single-fermion $g_*=4\pi/11$ is $-28/11$. Multiplying the entire beta function by 42 at fixed $g$ would preserve the zero and give $-106.9091$, but a single-species calculation with external fermion legs, internal traces and gravity terms gives no basis to multiply all these terms together or hold $g_*$ fixed. [Daum-Reuter](https://www.alphaxiv.org/abs/1012.4280) [Benedetti-Speziale](https://www.alphaxiv.org/abs/1104.4028)

**Threshold trajectories.** A separate DOP853 integration evolves $\ln(G/G_N),\lambda,\ln\gamma$ with explicit mass breakpoints. The inherited $W=411$ ceiling is $3.9890272957\times10^{16}$ GeV and $A_{\min}=1{,}177{,}177.74987\,\ell_P^2$. $M_P/\sqrt{411}$ is a separate estimate, $1.2013\times10^{17}$ GeV. R1/R2 have zero mass dimension and canonical slope. R3 has mass dimension and slope $+1$. R4 has mass dimension zero and a running slope $-2-\eta_N-\partial_t\ln\gamma$. The five target trajectories match at the ceiling. The HR canonical trajectories stop above it, at $4.758\times10^{18}$ GeV (Litim) and $3.672\times10^{18}$ GeV (exponential) in the one-loop model. A finite integration boundary is a numerical stopping condition. [FRG receipt](results/frg.json)

| Cutoff and driver | Sign | R4 slope at ceiling |
|---|---|---:|
| Litim HR | Target | -1.9998629302 |
| Litim DR | Target | -1.9998789740 |
| Litim BS | Target | -1.9998528048 |
| Exponential HR | Target | -1.9997808407 |
| Litim HR | Minimal | -1.9999930633 |
| Litim HR | Plateau | -2.0001232132 |
| Exponential HR | Plateau | -2.0002089899 |

![FRG sign and denominator](figures/01_frg_sign.svg)

Figure 1. Left, sharp matter thresholds at $\lambda=0$. Right, the matched denominator along threshold trajectories for both nonminimal signs and cutoffs. The plateau trajectories reach the $\lambda=-60$ stopping boundary with $1-gB_2=0.93671$ (Litim) and $0.95709$ (exponential), while the target-sign trajectories reach $10M_P$. Both panels show deterministic calculations.

## M3 | Collider and ringdown

The mixed operator in $(J_5^q+J_5^\ell)^2$ has coefficient twice the self coefficient, giving $3\pi G|f|$. The code equates this mixed coefficient to $2\pi/\Lambda^2$, whereas the prose says $4\pi/\Lambda^2$. The same mixed operator therefore has $\Lambda_{4\pi}/\Lambda_{2\pi}=\sqrt2$. Expanding a convention with $2\pi$ on a self-current square also gives $4\pi$ on the cross term. Axial currents give equal LL/RR/LR/RL magnitudes, with LL/RR opposite in sign to LR/RL. LHC single-helicity limits depend on interference and flavor. The 40 TeV threshold is a benchmark comparison without a dedicated axial likelihood or EWPO recast. [CMS dilepton analysis](https://cms-results.web.cern.ch/cms-results/public-results/publications/EXO-19-019/)

| Minimal coupling | $\Lambda_{\rm torsion}$ [TeV] | $\Lambda_{2\pi}$ [TeV] | $\Lambda_{4\pi}$ [TeV] |
|---|---:|---:|---:|
| Einstein-Cartan infimum | $5.62422\times10^{15}$ | $9.96868\times10^{15}$ | $1.40978\times10^{16}$ |
| Canonical SU(2) | $2.12781\times10^{16}$ | $3.77145\times10^{16}$ | $5.33363\times10^{16}$ |
| Canonical U(1) | $2.43365\times10^{16}$ | $4.31352\times10^{16}$ | $6.10025\times10^{16}$ |

The positive $\alpha_H$ exclusion threshold at canonical SU(2) and 40 TeV is $9.42862\times10^{14}$ in the code convention, or $1.33341\times10^{15}$ with $4\pi$ on the mixed operator. The negative branch has a slightly larger magnitude because its root is $-1/\gamma-\sqrt{1+1/\gamma^2+q_{\rm crit}}$. For minimal SU(2), the benchmark $M_{\rm eff}$ exclusion ceiling shifts from 2.58295 to 1.82642 TeV, and in the Einstein-Cartan limit from 9.77205 to 6.90988 TeV. The canonical margin remains of order $10^{15}$.

I rebuilt $A=8\pi(GM/c^2)^2(1+\sqrt{1-\chi^2})$ and evaluated the BCW Table VIII fits for $M\omega$ and $Q=\omega\tau/2$. Frequencies below are in the source frame. Detector-frame results are in the quantitative receipt. [Berti-Cardoso-Will](https://www.alphaxiv.org/abs/gr-qc/0512160) [LVK GW250114 spectroscopy](https://dcc.ligo.org/LIGO-P2500461-v7/public)

| Event | $A/\ell_P^2$ | $f_{220}$ [Hz], $\tau_{220}$ [ms] | $f_{221}$ [Hz], $\tau_{221}$ [ms] | $\Omega_c/\omega_{220}$ | Non-extensive $f_c$ [Hz] |
|---|---:|---:|---:|---:|---:|
| GW150914 | $1.405\times10^{81}$ | 272.404, 3.701 | 266.178, 1.218 | $2.15544\times10^{39}$ | 38.258 |
| GW190521 | $7.165\times10^{81}$ | 123.728, 8.690 | 121.363, 2.866 | $4.74548\times10^{39}$ | 16.941 |
| GW250114 | $1.438\times10^{81}$ | 270.433, 3.767 | 264.429, 1.240 | $2.17115\times10^{39}$ | 37.817 |

The extensive $f_c$ is $5.87150\times10^{41}$ Hz, or $4.52167\times10^{41}$ Hz using the thermal area. The non-extensive frequency ratios are 0.1369 to 0.1405. The finite-level correction to $\Omega_c$ is positive and lies between $4.75\times10^{-164}$ and $1.24\times10^{-162}$. In the benchmark map $\Delta=\kappa_{\rm map}(\omega/\Omega_c)^2$, even $\kappa_{\rm map}=10^4$ gives $\Delta\le2.16\times10^{-75}$ at 220. The target's 5, 10 and 20 percent thresholds require $\kappa_{\rm map}$ from $2.36\times10^{77}$ to $4.50\times10^{78}$, or per-puncture stiffness near $10^{-79}$ to $10^{-78}$ for unit transfer. The extensive mode is far above LVK, ET, CE and LISA frequencies. The non-extensive control removes the puncture enhancement and provides a ground-band frequency, while the amplitude remains unspecified. LISA's design band is 100 microHz to 1 Hz. The target's analyzed tolerances are illustrative. In particular the 30 percent GW250114 area-law result concerns the overtone. [ESA LISA Definition Study](https://www.cosmos.esa.int/documents/15452792/15452811/LISA_DEFINITION_STUDY_REPORT_ESA-SCI-DIR-RP-002_Public%2B%281%29.pdf) [LVK GW250114 area-law analysis](https://arxiv.org/abs/2509.08054)

![Collider and ringdown scaling](figures/02_collider_ringdown.svg)

Figure 2. Left, the two conventions at fixed mixed Wilson coefficient. Right, source-frame benchmarks under extensive and non-extensive puncture scaling. Both panels show deterministic estimates.

## Replay and adversarial fixtures

The pinned target passed 39/39 tests directly and 39/39 again in its offline reproduction command in a disposable single-branch clone. The independent Lean driver replayed all 28 theorems and 28 mutations from the frozen source and mutation manifest. The 12 helper declarations and all public theorems report empty kernel axiom lists. [Target replay receipt](results/pr_replay.json)

The standalone reducer rejected 18 of 41 hostile fixtures. It caught type coercion, nonfinite tokens, duplicates, extra evidence fields, source-path traversal, contradictions in M1-M3 summary booleans and a rehashed nonzero paid receipt. It accepted isolated changes to $B_{\rm tot}$, Kerr area, LVK stiffness submetrics and inflated tamper counts. Result files outside its evidence document are outside its input boundary.

Assembly rejected 29 of 41. Its 12 acceptances were the three unpicked pillar subfields, three undeclared pillar-root fields, a forged Lean source hash, a planted Lean mutation, a GigaLean signature hash, and coherent reassemblies of $B_{\rm tot}$, Lean counts and declaration totals. It rejected execution receipt edits, including paid spend and GPU count. The reported tamper count of 35 is an AST fixture inventory. Assembly does not run those tests when computing the count. [All 41 fixture outcomes and diagnostics](results/tamper.json)

Custody rejected all 41 uncommitted substitutions. Five representative substitutions then passed custody and assembly after committing byte-identical copies in an isolated clone. Full replay caught each via pillar recomputation, Lean recomputation or pinned declaration verification. [Committed fixture outcomes](results/committed_tamper.json)

| Case | Evidence mapping | Target outcome |
|---|---|---|
| F0 | Frozen packet | MASTER_HOLST_PARTIALLY_BRIDGED |
| F1 | Determinant and M1 aggregate fail | MASTER_HOLST_OBSTRUCTED |
| F2 | Nonminimal rows become ineligible and M2 aggregates follow | MASTER_HOLST_OBSTRUCTED |
| F3 | Minimal axial scale drops below the reference bound | MASTER_HOLST_OBSTRUCTED |
| F123 | F1, F2 and F3 together | MASTER_HOLST_OBSTRUCTED |
| Physical sign | M2 $B_{\rm tot}=+234.8$, null roots and corresponding false flags | MASTER_HOLST_OBSTRUCTED |
| Bare flag | Change only the M2 aggregate | INVALID_FAIL_CLOSED |

The frozen target does not define the F labels. I used F1-F3 for coherent independent failures of M1-M3. F2 exercises the same fixed-point eligibility branch as the physical sign case.

## Lean, declaration pins and artifact checks

Lean 4.36.0 under -j1 -DwarningAsError=true checked 23 new universally quantified Pure-Init theorems and two helpers. All 25 report empty axiom lists, with zero imports, incomplete proofs, warnings and ground decisions. All 23 conclusion negations killed the original proofs in live kernel runs. The theorems cover signed coefficients, positive-branch screening constraints, ELP normalization, and Holst/LVK inequalities. [New Lean receipt](results/formal.json)

Four live read-only HTTPS GETs returned HTTP 200. Declaration counts 52, 21, 27 and 10 sum to 110, with zero sorries and axioms reported for the indexed slices. Every source SHA, declaration signature digest and aggregate digest matches the archived records. [Pin receipt](results/pins.json)

Both PDFs embed only Arial TrueType fonts and contain zero raster images. The SVGs use Arial text and contain zero image elements. The inspected PNGs are 2160 by 810 at 300 dpi. [Figure checks](results/figures.json)

Run pytest -q -W error -p no:cacheprovider with bytecode disabled, then python3 -B reproduce.py --check, from either checkout copy. The offline replay verifies the scientific numbers, new Lean proofs, both committed trees and archived external receipts. The CPU scripts pr_replay.py, target_audit.py and committed_tamper.py rerun the target checks. The pins.py script retries live GETs. The simulate_squash.py script produces and verifies an isolated sibling-before/audit-squash/sibling-after history.
