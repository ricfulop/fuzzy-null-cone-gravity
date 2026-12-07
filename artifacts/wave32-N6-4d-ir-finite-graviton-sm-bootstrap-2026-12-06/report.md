# Wave 32 N6 · Four-dimensional IR-finite graviton–SM bootstrap

**HOLD_EXACT_OPEN_GAP.** L1-OPEN-03 stays open and N6 remains unresolved. The required input is a common finite-resolution scattering operator with a certified map to the crossed complex amplitudes and to the **unweighted** inelastic Gram matrices. The soft scaling result, energy-flux positivity, and a unitary compression each address part of that input. The numerical work solves an explicit coupled operator-cone control with exact primal and dual witnesses. Its angular and energy checks supply no physical graviton–SM feasibility or exclusion claim. [Scorecard](scorecard.json) · [Lean record](lean_verification.json).

## 1. What the IR-finite observables can certify

Bellazzini et al. divide a regulated amplitude by an analytic continuation of the universal soft factor. Their stripped amplitude at finite soft scale $E$ has analytic crossing under the paper's hypotheses. The unitary hard construction and the stripped and Faddeev–Kulish amplitudes match at leading order in the detector scaling, with $G_N M^2\to0$, $E/M\to0$, and $G_N M^2\ln(M/E)$ fixed. Their hard Hamiltonian construction concerns perturbation theory, and their finite-apparatus remainder power counting gives no uniform operator-norm constant for the finite-resolution graviton–SM system. At the reduced Planck scale $G_NM_P^2=1/(8\pi)$ exactly. Making the detector scale small at this fixed coupling does not take the stated scaling limit. Their scalar arc construction also treats transfer smearing explicitly, and notes a noncommuting small-$q$ limit. [Stripped and hard unitarity, pp. 11–16](https://www.alphaxiv.org/pdf/2512.13780v2?page=11) · [Transfer smearing, p. 27](https://www.alphaxiv.org/pdf/2512.13780v2?page=27) · [Finite-apparatus terms, pp. 31–32](https://www.alphaxiv.org/pdf/2512.13780v2?page=31).

Häring and Zhiboedov's Regge analysis takes large-impact-parameter semiclassical dynamics along with unitarity, analyticity, crossing and growth assumptions. The paper flags four-dimensional asymptotic scattering as a separate extension. A later finite-profile dressed eikonal calculation exhibits a leading-order dispersive tension under its low-energy matching assumptions. It leaves analytic transplanckian crossing open and identifies additional soft-cloud dynamics when growing internal length scales resolve the dressing. This precludes treating the calculated finite-profile example as a global estimate for the stripped-to-dressed map. [Gravitational Regge bounds, pp. 15–17](https://www.alphaxiv.org/pdf/2202.08280v2?page=16) · [Finite-profile dressed scattering, pp. 4–5](https://www.alphaxiv.org/pdf/2611.14721v1?page=5).

Four-dimensional perturbative gravity supplies calculable EECs. The one-loop Einstein and supergravity examples include virtual and real contact terms needed for IR cancellation in a distributional observable, and the beam-averaged examples admit dispersion relations for specified correlators. Back-to-back singularities require distributional or resolution control. Hofman–Maldacena collider positivity applies to flux in conformal states prepared by operator insertions. Later energy-correlator positivity bounds restrict angular moments and energy-flow event distributions. These are constraints on the detector algebra. The energy-flow angular multipoles have no direct equality to the helicity-amplitude absorptive matrices. The EEC dispersion examples provide no crossing and inversion theorem for those matrices. [4D gravity EEC, pp. 6 and 40–42](https://www.alphaxiv.org/pdf/2512.23791v2?page=40) · [Perturbative detector calculation, pp. 3–4](https://www.alphaxiv.org/pdf/2412.05384v1?page=3) · [Conformal collider, pp. 9–11](https://www.alphaxiv.org/pdf/0803.1467v3?page=10) · [Energy-correlator multipoles](https://www.alphaxiv.org/pdf/2608.19322v2?page=6) · [Event distributions](https://www.alphaxiv.org/pdf/2608.26246v1?page=5) · [Higher-point detector positivity](https://www.alphaxiv.org/pdf/2611.31587v1?page=4).

### A detector bound and its sharp limitations

Fix an energy and compatible conserved quantum numbers. Suppose physical scattering is represented by a unitary $U$ on a common dressed Hilbert space and $P$ projects onto the kept, orthonormal two-body channels. Put $S=PUP$ on $P\mathcal H$ and $V=(I-P)UP$. For any commuting nonnegative detector observable $W$ bounded on the omitted space, the omitted contribution is $C_W=V^\dagger W V$. The optical defect is $D=V^\dagger V=I-S^\dagger S$. The following bound also holds for a positive detector compression to the omitted space if an independent tag separates that contribution:
$$
 aI\preceq W\preceq bI
 \quad\Longrightarrow\quad
 aD\preceq C_W\preceq bD.
$$
It follows by testing $W$ on $Vv$ for each incoming superposition $v$. If $a>0$, the upper bound on loss is $D\preceq C_W/a$. If the weight is the fraction of energy in resolved soft radiation, a positive floor over all omitted states would need independent justification. With weights approaching zero there is no uniform inverse implied by this inequality. A unit-norm transition to a state at weight $\varepsilon$ has $D=1$ and $C_W=\varepsilon$. Unitarity alone gives the sharp dimensionless bound $0\preceq D\preceq I$. An inclusive energy detector without the tag need not deliver $C_W$ on the omitted block in the first place. A channel-sensitive projector with an absolute probability normalization could supply more information.

There is a separate phase limitation. If $Q$ is any outgoing unitary commuting with the energy-flow algebra, $U^\dagger O U=(QU)^\dagger O(QU)$ for every detector product $O$, including on arbitrary incoming superpositions. In an abstract elastic compression, the alternatives $S=1$ and $S=-1$ have identical detector data and separation $2$ in elastic operator norm. With the free reference and convention $S=1+2iF$ held fixed, $\operatorname{Im}F$ is respectively $0$ and $1$. The triangle inequality gives a worst-case error of at least $1$ for an energy-only reconstruction of $S$ on this class. The pair tests information content and makes no claim that both phases extend to crossed gravitational amplitudes in a fixed asymptotic convention. Interference information or independent analytic input is essential.

If $H$ denotes the elastic matrix inferred from a hard or stripped amplitude in the same normalization and $\|S-H\|\le\delta$, testing on unit vectors gives
$$
\begin{aligned}
\|(I-S^\dagger S)-(I-H^\dagger H)\| &\le 2\delta+\delta^2
&&(\|S\|\le1),\\
\|(I-S^\dagger S)-(I-H^\dagger H)\| &\le 2\delta-\delta^2
&&(\|S\|,\|H\|\le1,\ 0\le\delta\le1).
\end{aligned}
$$
The second bound follows from maximizing $|x^2-y^2|$ for $x,y\in[0,1]$ with $|x-y|\le\delta$. The scalar pair $1,1-\delta$ saturates it. For larger $\delta$ the defect distance between two contractions is at most $1$. In $F$ normalization the defect bounds divide by four. For the affine Schur matrix in §2, its norm error is at most $2\|\Delta F\|\le\delta$, by bounding its diagonal and off-diagonal increments separately. These dimensionless inequalities hold at any energy with the stated hypotheses. No function $\delta(s,J,E)$ is certified through $s=M_P^2$ for the physical problem. No summable continuation of it above $M_P^2$ is certified either, and the dispersive integrals extend above that endpoint.

![Energy-weighted and unweighted loss](soft-loss.png)

The two curves are exact operator examples. The upper curve has unit loss and the lower curve is the same loss times the detector weight. There is no statistical uncertainty. [Vector figure](soft-loss.pdf).

## 2. Coupled amplitude program and exact cone control

Use orthonormal two-body states with the physical flux factors absorbed into the partial-wave normalization. The neutral blocks include $hh$, $\gamma\gamma$, a neutral scalar pair, and $\psi\bar\psi$ in shared charge and angular momentum sectors. The $h\gamma$, $h\phi$, and $h\psi$ direct Compton processes have their own conserved sectors, with the appropriate states added wherever quantum numbers allow. The $h\psi$ blocks have half-integer $J$ and cannot mix locally with even fermion parity. Crossing relates distinct blocks, so a single matrix that locally mixes every named channel would impose an unphysical unitarity constraint. The actual SM fit also needs species, mass thresholds, flavor, gauge charges, and the corresponding crossed states. At high energy the photon and scalar labels used in the angular controls are idealized helicity labels.

For helicity differences $m=\lambda_1-\lambda_2$ and $n=\lambda_3-\lambda_4$, the angular projection uses $d^J_{mn}(\theta)=\langle Jm|\exp(-i\theta J_y)|Jn\rangle$ with a consistent order of incoming and outgoing indices. The supplied exact implementation returns the factorial sum in $u=\tan(\theta/2)$ as a rational polynomial times a positive radical. It includes half-integer spins, conserving and flip entries and the selection rule $J\ge\max(|m|,|n|)$. With outgoing helicities flipped when translating to all-incoming labels, the equal-helicity graviton diagonal seeds $++--$, the opposite-helicity diagonal seeds $+-+-$, and the equal-helicity flip seeds $++++$. Bose symmetry is imposed on physical identical-state amplitudes. Tests check norms, diagonal forward limits and relative signs in the ordered basis. The angular checks identify representation-theory entries. They do not establish the SM crossing phases or vertices. [Four-graviton EFT helicity conventions](https://www.alphaxiv.org/pdf/2201.06602v1?page=6) · [Crossed four-graviton helicity matrix](https://www.alphaxiv.org/pdf/2103.12728v2?page=44).

For each direct block, the exact contraction conditions are
$$
 B(F)=
 \begin{pmatrix}\operatorname{Im}F&F^\dagger\\ F&I\end{pmatrix}\succeq0,\qquad
 I-S^\dagger S=4(\operatorname{Im}F-F^\dagger F)=V^\dagger V,\qquad S=I+2iF .
$$
Here $\operatorname{Im}F=(F-F^\dagger)/(2i)$. The last equality specifies the optical completion that a physical solution must realize. The Schur complement is nonlinear in $F$ and the displayed lift is affine. Introducing an independent inelastic density unrelated to the omitted transition amplitudes would only relax the physical completion.

The following is the conditional physical SDP formulation. In a joint all-outgoing covariant amplitude basis, impose the leg permutations before projecting into the helicity bases of the physical channels. This relates $hh\leftrightarrow X\bar X$ to crossed $hX$ Compton amplitudes. In each conserving sector use the projected analytic and dispersive real parts, so $\operatorname{Re}F$ and $\operatorname{Im}F$ cannot be fit independently. At a subtraction point $s_0$ between the residual cuts, a fixed-transfer fourth Taylor moment would have direct kernel $1/[\pi(s'-s_0)^5]$ and the even crossed kernel $1/[\pi(u'-u_0)^5]$, with $u_0$ crossed from $s_0$. The physical threshold functions, kinematic helicity factors, crossed matrix action and transfer functional must be included. Light-cut and arc terms must be subtracted or bounded on that same observable. This design has the linear template
$$
 A(F,y)=b_{\rm EFT}-b_{\rm light}-b_{\rm arc},\quad B_c(F)\succeq0,
 \quad C_{W,c}/b\preceq I-S_c^\dagger S_c
$$
where $A$ incorporates crossing, projected dispersive reconstruction and Wilson-coefficient sum rules, $y$ denotes the allowed subtraction data, and the last inequality is available only for a separately tagged detector Gram with a certified upper weight $b$. That inequality has a Schur lift equivalent to $S_c^\dagger S_c\preceq I-C_{W,c}/b$. An enforced lower weight would add an upper bound on optical loss. As a constraint on $S$ alone, that latter bound is generally nonconvex. A convex relaxation can use separate absorptive or Gram variables with an explicit continuation and completion check. None of the source results provides all entries in the common physical $A$ and its bounded remainder. The program therefore has no instantiated physical right-hand side and no physical solve.

A would-be dual needs positive matrix multipliers for the Schur inequalities, unrestricted multipliers for crossing and matching, and legality on the full class under test. For example, if $K_{cJ}$ pairs with an absorptive block, the direct contribution of a known error envelope to a dual error budget is bounded by $\sum_{c,J}\int \|K_{cJ}(s)\|_*\delta_{cJ}(s)/2\,ds$ by trace duality. The crossed errors and contour, light-cut, transfer-quadrature and omitted-spin errors also enter the separating sign. A large floating-point margin at one resolution does not bound any of those terms.

### Solved comparison problem

The finite control uses a shared neutral-sector contraction and an objective $\operatorname{Re}(a^\dagger S b)$ coupling graviton and matter pair channels. The vectors have disjoint channel supports. Their entries are $d^J_{m0}$ for $m=(0,0,4)$ in the graviton probe $a$ and $m=(2,0,1)$ in the $\gamma\gamma,\phi\phi,\psi\bar\psi$ probe $b$. Any zero vector gives support zero. Otherwise write $\alpha=\|a\|\|b\|$ and $\hat a,\hat b$ for the unit vectors. The optimum is $\alpha$. An explicit primal is $S_*=\hat a\hat b^\dagger$, giving $D_*=I-\hat b\hat b^\dagger\succeq0$. If a symmetry of the physical sectors reduces this idealized basis, the control remains an outer operator-cone comparison and its optimum is not imposed on the physical amplitude.

For the equivalent norm lift $\begin{pmatrix}I&S\\ S^\dagger&I\end{pmatrix}\succeq0$, a rank-one dual multiplier is $\tfrac{\alpha}{2}(\hat a,-\hat b)(\hat a,-\hat b)^\dagger$. Its trace pairing is $\alpha-\operatorname{Re}(a^\dagger S b)$. Primal and dual meet exactly, including nonzero off-diagonal entries. The algebraic formulas do not supply a spectrum. The physical relation of the inelastic states across $(s,J)$ and crossing is deliberately absent from this comparison.

For $t/M^2=-1/2$ and $x=M^2/s'$, $x=2u^2/(1+u^2)$. The control encloses the independent-block support integral in $dx$ over the entire $x\in[0,1]$ at each tested even $J=4,6,\ldots,32$. The dyadic $u$ grids have 8, 32 and 128 cells. All 2,520 midpoint controls check normalized primal and dual factors with exact rational squares and 384-bit Arb rounded outward to a 95-decimal grid. At 128 cells the outward-rounded integrated bounds for $J=4$ are $[0.29669321,0.32644300]$ and for $J=32$ are $[0.01947527,0.08190168]$. Cell error uses the generator norm $J$ and a Taylor bound from $\|d^2/du^2\|\le4J^2+2J$ for the rotation matrix, with the channel-projection norms included. Exact $x$ cell widths propagate that error and intersections preserve every coarser certified enclosure. Refinement for each fixed spin has vanishing error from the uniform derivative bounds. There is no uniform $J\to\infty$ convergence claim for a spin sum or a physical kernel.

![Refinement of the coupled operator-cone support enclosure](cone-refinement.png)

The plotted width represents deterministic continuum enclosure error. [Vector figure](cone-refinement.pdf) · [Cell and angular data](scorecard.json).

## 3. Link 1 floor and the particle-spin question

The floor comes from four audited baseline records at `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. A5 uses $c_1=2801/100$ and $M=m_e=10219979/20000000000$ GeV for its harmonized slice. A1c gives $3243/125$ for its pure-$g_2$ slope and $19191/250$ for its $g_2\pm f_2\pm4\beta/M_P^2$ combination. The slopes have distinct normalizations. At $m_{\rm IR}/M=10^{-6}$, A5 records binding $\tilde b=504$ and its conservative raw conversion $Mb=1211972769/2500000$. A2d's $hh$ and A3g's $h\psi$ raw ceilings are $6444$ and $16811$, respectively. The scorecard includes the other two audited regulator rows. A5's common slice keeps the separate $h\gamma$ blocker open. This intake validates the EFT conventions and scope of the floor, with no rescaling of those numbers to a Planck matching constraint. <file path="exploratory/wave25_A5_common_cross_channel_cert/report.md" /> <file path="exploratory/wave25_A1c_wgc_matrix_cert/report.md" /> <file path="exploratory/wave25_A2d_hh_flatspace_b4_corridor/report.md" /> <file path="exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/report.md" />

Within its own regulated, improved MHV corridor A2d certifies
$$
|\hat g_3|^2 M^8\le\frac{12492480}{330151}\ln(M/m_{\rm IR})-\frac{75018944}{1650755},
$$
$$
\frac{g_4M^6}{8\pi G_N}\le
\frac{99}{7}\ln(M/m_{\rm IR})-\frac{2171}{140}
-\frac{35249}{840840}|\hat g_3|^2M^8 .
$$
The nonlinear four-subtraction $B_4$ closure requires further physical data. Weak-coupling gravity and Einstein–Maxwell sum rules provide the perturbative context, and one-loop massive particles up to spin two can produce finite perturbative four-graviton amplitudes with $R^3$ and $R^4$ contributions. Such examples test EFT regions and cannot stand in for a simultaneous nonperturbative amplitude in all sectors. <file path="exploratory/wave25_A2d_hh_flatspace_b4_corridor/report.md" /> [Small-impact dispersion](https://www.alphaxiv.org/pdf/2102.08951v2?page=13) · [Four gravitons](https://www.alphaxiv.org/pdf/2201.06602v1?page=32) · [Einstein–Maxwell](https://www.alphaxiv.org/pdf/2203.08164v2?page=18) · [Massive-loop examples](https://www.alphaxiv.org/pdf/2103.12728v2).

The Wave 31 B1 report and scorecard gave a finite-resolution scalar support enclosure and a diagonal finite-spin sign audit. Its orbital-$J$ exclusion depended on the Born-only matching assumptions and the transfer cutoff. The new angular probe and detector inequalities address the cross-channel and soft-information limitations while leaving the scalar relaxation in its original scope. [Wave 31 B1 report](../wave31-B1-constructive-4d-mps-smatrix-bootstrap-2026-12-06/report.md) · [Wave 31 B1 scorecard](../wave31-B1-constructive-4d-mps-smatrix-bootstrap-2026-12-06/scorecard.json).

An uncanceled $1/t$ pole has no finite Wigner expansion at fixed energy because every term of a finite sum is bounded at the angular endpoint. This diagnoses a cap on *total partial-wave* $J$. Semiclassically $b\simeq(2J+1)/\sqrt{s}$, and arbitrarily large $J$ can encode large-$b$ spin-two exchange and multi-particle orbital motion. Eikonal phase shifts with $S_J=e^{2i\delta_J}$ contract at equality if $\delta_J$ is real, and absorption supplies a defect if $\operatorname{Im}\delta_J\ge0$. This is an optical statement per $J$. The tested large-$b$ mechanism for generating the graviton pole does not control the remaining small-$b$ nonperturbative, dressed SM channels. [Eikonal and string mechanisms, pp. 5–7](https://www.alphaxiv.org/pdf/2410.21499v1?page=5).

The strongest finite-particle-spin alternative in scope includes eikonalized GR and SM, finitely bounded spins in the heavy one-particle poles, and multiparticle and black-hole inelastic cuts with unrestricted orbital angular momentum. For any $0\preceq D\preceq I$ a local compression with that defect exists by choosing $S=U_0\sqrt{I-D}$ for unitary $U_0$. The stacked map $(S,\sqrt{D})^T$ is an isometry and extends to a unitary on a doubled channel space. This construction supplies neither a crossed dispersive representation nor a production law. In particular, it cannot certify the hypothesized black-hole channel or exclude the bounded-particle-spin alternative. Even at $s=M_P^2$, the small-$b$ hierarchy is not extracted by an orbital cap. CEMZ's weak-coupling time-delay criterion for a resolvable non-Einstein graviton three-point correction is a conditional higher-spin result. It requires a regime with controlled exchange and separation of the correction scale from strong gravity. It gives no unconditional conclusion at arbitrary $c_{R^3}$, including a vanishing or Planck-suppressed signal. To derive a tower from a dual, one would have to exclude every finite **particle** spin cap, including bounded caps above two, with multiparticle and inelastic effects retained. Excluding only spins at most two would not force a tower. [CEMZ, pp. 31–35 and 48–50](https://www.alphaxiv.org/pdf/1407.5597v1?page=34) · [Black-hole assumption in smeared dispersion](https://www.alphaxiv.org/pdf/2202.08280v2?page=13).

There is no new numerical bound on $c_{R^3}$, $g_2$, $g_4$, $c_{\rm Weyl^2}$ or $M_s/M_P$. $c_{\rm Weyl^2}$ needs an on-shell basis and a scheme in the matter-coupled problem. In four dimensions $C^2=E_4+2R_{\mu\nu}R^{\mu\nu}-2R^2/3$ for the usual Euler density $E_4$; reshuffling Ricci terms into matter terms changes the coefficient interpretation. The first missing datum for either branch of the verdict is an explicit nonperturbative IR-finite scattering prescription or comparison theorem with quantitative Gram/contour errors, calibrated on the same channel basis and regulator.

## 4. Verification and replay

The Task-0 commit is `029890ff5477b2e625b1610af6aa5ffcbd58e0ca`. Its three archived SHA-256 digests match with zero changed bytes. The pinned baseline and all three quarantine exit codes are in the scorecard. Pure-`Init` Lean 4.36.0 verifies the Boolean classifier, an exact denominator-cleared scalar slack bound, the detector phase example and bounded algebraic controls. Seven live counterfactual edits fail proof checking. The analytic derivation of the norm and detector results, Wigner implementation, Arb bounds and physical bootstrap are outside the Lean formalization. No fabricated spectrum was used. Link 3 full pass is false. Link 4 day-0 pass is false. Gate 5 remains OPEN. Remote spend is `$0` with zero tracked cloud runs.

Run the following commands from the repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
track=exploratory/wave32_N6_4d_ir_finite_graviton_sm_bootstrap
nice -n 19 uv run --offline --no-project --with python-flint python -B "$track/reproduce.py" --check
nice -n 19 uv run --offline --no-project --with python-flint --with pytest python -B -m pytest -p no:cacheprovider -W error "$track"
nice -n 19 python3 -B "$track/lean_check.py"
nice -n 19 python3 -B "$track/figures.py" --check
```
