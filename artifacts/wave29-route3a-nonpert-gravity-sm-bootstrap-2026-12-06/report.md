# Wave 29 Route III-A · Nonperturbative gravity–SM bootstrap

**L1-OPEN-03 remains OPEN. C4 is HOLD_TRUNCATION_GAP.** The physical boundary-value problem requires a common infrared-finite operator, its coupled helicity crossing relations and a dispersive map with controlled low-energy cuts and high-energy and high-spin tails. I could verify the operator identities and a Born-pole smearing calculation, but the available inputs did not establish that common map at $M=M_P$. Zero physical SDPs were run. The local controls below quantify two ways in which a finite solution can mislead even with an exact zero solver gap. [Machine-readable results](results.json). [Frozen gates](design_gate.json).

| Physical quantity | Primal and dual status |
| --- | --- |
| $M^8 g_0$ in the four-graviton MHV amplitude | Both endpoints unavailable. No physical gap estimate or tightening. |
| $M^4 g_2$, $M^4 f_2$, $M^6 g_3$, $M^2\beta$ in the photon conventions of HMRV | Both endpoints unavailable for each. |
| Sub-Planckian $J\ge4$ spectral weight and $M_4/M_P$ | No nonzero physical lower bound on the weight and no certified bound on the resonance mass. |
| The class with $3|\gamma|M^4\le1$ and no stable or narrow $J\ge4$ poles below $M_P$ | Neither a physical primal witness nor a separating dual is available. |

$M_P=(8\pi G_N)^{-1/2}$ and $M$ is the matching scale. $g_0$ is the coefficient of $s^4$ in the analytic MHV amplitude after matching the light cuts, or the constant in the corresponding stripped helicity amplitude. The four-graviton paper denotes this coefficient by $g_4$. The photon $g_3$ and $\beta$ are distinct from the pure-gravity cubic $\gamma$. A numerical tightening requires matching both the subtraction prescription and comparison scale. [Caron-Huot et al., Eqs. (2.7), (2.36)](https://www.alphaxiv.org/pdf/2201.06602v1). [HMRV, Secs. 2.2 and 3](https://www.alphaxiv.org/pdf/2203.08164v2).

## Physical primal and dual formulation

Normalize the retained two-particle partial-wave amplitude by $S_J=I+2iF_J$. Use all admissible Jacob–Wick helicity states of $hh,h\gamma,\gamma\gamma$ in each exact symmetry sector. The minimum spin of a helicity pair is $|\lambda_1-\lambda_2|$, up to the usual Bose restrictions. When these states are defined in a unitary asymptotic Hilbert space, write $L_J=(I-P)S_{\mathrm{full},J}P$ with $P$ the retained-channel projection. Then
$$
I-S_J^\dagger S_J=L_J^\dagger L_J=4(\operatorname{Im} F_J-F_J^\dagger F_J),\qquad
\operatorname{Im}F_J=\frac{F_J-F_J^\dagger}{2i}.
$$
The primal has the affine cone constraints
$$
\begin{pmatrix}I&S_J^\dagger\\ S_J&I\end{pmatrix}\succeq0
\quad\Longleftrightarrow\quad
\begin{pmatrix}\operatorname{Im}F_J&F_J^\dagger\\ F_J&I\end{pmatrix}\succeq0 .
$$
A dispersive primal can parametrize $\rho_J=\operatorname{Im}F_J$ and the subtraction constants, then build the real parts by projecting the direct and helicity-crossed dispersive integrals. The full amplitude must satisfy the species permutations and helicity crossing phases, including the continuation between $\gamma\gamma\to hh$ and $h\gamma\to h\gamma$. The light cuts and all inelastic channels enter the common dispersion and normalization. A low-energy tree amplitude supplies residues and contact tensors for matching but has no absorptive part to complete its own nonzero real partial waves. The general method of reconstructing real parts from discontinuities has been implemented for gapped examples. The gravitational primal with maximal supersymmetry in ten dimensions uses different crossing and infrared data. [de Rham et al., Secs. 2.1–2.5](https://www.alphaxiv.org/pdf/2506.22546v2). [Guerrieri–Penedones–Vieira, pp. 1–3](https://www.alphaxiv.org/pdf/2102.02847v2).

For finite real variables $x$, let $Ex=e$ encode the projected dispersive and crossing equalities and $K_q(x)=K_{q,0}+\sum_i x_i K_{q,i}$ be the Schur block at an energy and spin label $q$. With unrestricted $x_i$, the dual upper bound on $c^Tx$ uses $D_q\succeq0$ and $c_i=(E^T y)_i-\sum_q\operatorname{tr}(D_qK_{q,i})$. Its value is $e^Ty+\sum_q\operatorname{tr}(D_qK_{q,0})$, since the gap at any feasible $x$ is $\sum_q\operatorname{tr}(D_qK_q(x))$. Other cones can be included among the $K_q$. Reversing $c$ supplies the lower bound. This dual includes the off-diagonal $F_J$ entries of the Schur cone and therefore uses the optical inequality beyond linear positivity of $\rho_J$. An outer bound on the physical extrema needs certified remainders in those identities for discarded modes. An inner bound needs a completed amplitude and inequalities between collocation nodes and beyond the basis. A sequence in $J_{\max}$ alone gives neither.

There is an additional infrared consistency check. If an actual operator is compressed with a normalized energy packet, write $\bar F=\int w(s)F(s)\,ds$ with $w\ge0$ and $\int w=1$. A direct calculation gives
$$
\operatorname{Im}\bar F-\bar F^\dagger\bar F
= \int w(s)(\operatorname{Im}F-F^\dagger F)\,ds
+\int w(s)(F-\bar F)^\dagger(F-\bar F)\,ds.
$$
Compression thus preserves contraction if the original operator is defined and contractive. For different input and output packets use $V_{\rm out}^\dagger S V_{\rm in}$ with isometries $V$. There is no corresponding identity for arbitrary division of a connected amplitude by an angle-dependent soft factor. Even rescaling the scalar $F=i$ to $2i$ changes $\operatorname{Im}F-|F|^2$ from zero to $-2$. At finite resolution, a controlled relation between the analytic amplitude and the unitary operator is therefore essential.

## Infrared test and pinned inputs

Use the whole wavefunction on the transfer interval, with $x=q^2/Q^2\in[0,1]$, $t=-q^2$, and weight $x(1-x)^2\,dx$ for the normalized pole $Q^2/(-t)=1/x$. In $q$ this is proportional to $q^3(1-q^2/Q^2)^2,dq$. The full pole moment is $1/3$. Splitting the integral at $x=\epsilon$ gives the exact lower-segment contribution $[1-(1-\epsilon)^3]/3$. Its size, also with any single rotation matrix element $d^J_{mn}$ inserted, is bounded by $\epsilon$ because $|d^J_{mn}|\le1$. The lower segment remains in the functional. The three interval checks bound a Born residue times one kernel entry, with no accumulated all-spin error estimate and no sign claim for the coupled UV kernel. Finite pole moments and positive UV kernels are separate requirements. [Caron-Huot et al., Sec. 3.7](https://www.alphaxiv.org/pdf/2102.08951v2). [Graviton smearing, Sec. 3.1](https://www.alphaxiv.org/pdf/2201.06602v1?page=18).

Häring and Zhiboedov explicitly leave the four-dimensional asymptotic-state unitarity equation outside their Regge analysis. Bellazzini et al. supply an analytic infrared-finite amplitude with a finite-resolution interpretation in their scaling regime. Their gravity analysis uses the soft scaling limit and discusses the finite amount of negativity for compatible functionals. It does not supply a uniform all-energy error on a three-channel nonlinear Schur block at the Planck target. The boundary-reflection construction changes the asymptotic geometry. The sampling method imposes linearized spectral constraints and gives valuable finite-resolution results but does not furnish the desired flat-space coupled operator. The sharp lower cutoff on the entire Compton functional was excluded from this calculation because the independent X26-1 audit exhibits a negative diagonal at $J=201$ despite positive uncut moments. [Häring–Zhiboedov, p. 16](https://www.alphaxiv.org/pdf/2202.08280v2?page=16). [Bellazzini et al., Secs. 4, 7 and 8](https://www.alphaxiv.org/pdf/2512.13780v2). [Dong, boundary reflection](https://www.alphaxiv.org/pdf/2610.19149v2). [Peng et al., Sec. 3 and App. C](https://www.alphaxiv.org/pdf/2604.15235v1).

The pinned Wave 25 comparison is A5's common slice with logarithmic coefficient $28.01$ at $M=m_e$ and A1c's separately scoped pure-$g_2$ value $25.944$, with $76.764$ on the $g_2\pm f_2\pm4\beta/M_P^2$ functional. These are linear dispersive coefficients with documented IR domains. A2d supplies selected graviton impact-parameter certificates, including improved $B_4$ combinations, and A3g supplies the graviton–fermion corridor. Neither closes the nonlinear $R^4$ problem. A3b supplies tree-level Compton pole factorization and a local mixed contact basis. Its functional stage in the frozen $φ$ class did not pass. All input pointers and Git object IDs are pinned in [provenance.md](provenance.md).

## C4 and the two-point calibration

Knorr's Eqs. (8)–(9) give $A_h=0.1114084601643\ldots$ and $C_h=0.2947034760648\ldots$ in the selected gauge-$\beta=1$ and $g_*$ benchmark. The gauge parameter there is unrelated to the Wilson coefficient $\beta$. The spin-2 study resolves the two-point function with modeled higher vertices. Diffeomorphism and gauge invariance allow an independent local deformation such as $(C^+)^2(C^-)^2$ of the effective action, where $C^\pm$ are the self-dual and anti-self-dual Weyl tensors. About flat space it starts at fourth order, leaves the Hessian and cubic graviton vertex intact, and shifts the on-shell MHV $R^4$ contact. Likewise $C^2F^2$ and $(F^2)^2$ change independent mixed and photon contacts. These local vertices obey the requisite permutation symmetries and show why the two-point numbers do not fix a calibrated four-point completion. They supply neither its discontinuities nor a unitary and Regge-bounded UV amplitude. [Knorr, pp. 2–3, Eqs. (7)–(9)](https://www.alphaxiv.org/pdf/2606.18343v1?page=3).

The weak-cubic CEMZ comparison is independent of that calibration. For the no-flip target and the leading regulated eikonal, the lower eigenvalue in units of $2G_Ns$ is $\log(L/b)-3|\gamma|/b^4$. At $LM=10^6$ and $1\le bM\le 100$, $3|\gamma|M^4\le1$ makes it at least $\log(10^4)-1>0$. The controlled EFT subset also needs $bM\gg1$ and its energy hierarchy. This verifies the absence of the specified leading advance in that window. It leaves the all-loop C4 pole question open. The weak-coupling spin-4 exchange bounds likewise condition on an exchange ansatz and its higher-spin gap. [CEMZ, Secs. 3.3 and 4](https://www.alphaxiv.org/pdf/1407.5597v1). [Pasiecznik, Sec. 5.3](https://www.alphaxiv.org/pdf/2506.09884v1).

## Exact local primal–dual and spectral controls

Let $z=s/M^2$, let $P=vv^T/9$ with $v=(1,2,2)$ in a three-channel control basis, and put $F_J(z)=\lambda_J P f(z)$ with
$$
f(z)=-\frac{\sqrt{-z}/2}{(1+\sqrt{-z}/2)(1+\sqrt{z}/2)}.
$$
Use principal square roots on the physical sheet. There are left and right branch cuts starting at zero with Hermitian analyticity. The function has an ordinary unsubtracted cut representation on that sheet since it is $O(|z|^{-1/2})$ at infinity and $O(\sqrt{|z|})$ at the origin. It is polynomially bounded at infinity in this single-variable model. The two root signs on adjacent sheets can create poles only at $z=\pm4$. Hence the interval $0<\sqrt{s}<M$ has only smooth cut weight. These conditions concern the control partial wave. It has no Einstein pole or physical helicity crossing equations.

At $w=\sqrt{s}/(2M)>0$, $f=(-w^2+iw)/[(1+w)(1+w^2)]$, so the exact constraint is $0\le\lambda_J\le1+1/w$. Its all-energy intersection is $[0,1]$. On each finite grid the common cap is attained at $w_{\max}$. The primal picks that cap at every retained spin for a positive weighted objective. For scalar $K=\bigl(\begin{smallmatrix}\lambda y&\overline{\lambda f}\\ \lambda f&1\end{smallmatrix}\bigr)$ with $y=\operatorname{Im}f$, take a dual rank-one matrix from $u=(1,-\lambda_{\max}f)^T$. Then $u^\dagger K u=y(\lambda_{\max}-\lambda)$. Dividing by positive $y$ and weighting each spin produces a dual matching the primal exactly. Positivity uses exact zero determinants and Arb lower bounds on the strictly positive diagonals and normalization. The strict violation immediately above the cap was also checked with Arb. [Solver and interval implementation](control.py).

The spin sets are $\{4\}$, $\{4,6\}$ and $\{4,6,8,10\}$. The energy grids in $\sqrt{s}/M$ are $\{1,2,4\}$, $\{1,2,4,16\}$ and $\{1,2,4,16,64\}$. There are $27$ exact primal–dual brackets for three control moments $m_n=\sum_J\lambda_J/(J+1)^n$, $n=1,2,3$. Each gap is zero. The energy caps are $3/2,9/8,33/32$, above the all-energy value by $50\%$, $12.5\%$ and $3.125\%$. At $J_{\max}=10$ and the largest grid, the three upper endpoints are $59/105$, $243181/2910600$ and $16950701/1260653625$. Their lower endpoints are zero. For $m_1$ at $J_{\max}=4,6,10$ with all energies enforced, the upper endpoints are $1/5,12/35,1888/3465$. The sequence changes because the prescribed control basis gains directions. It supplies no extrapolation of a physical tail.

For one spin-4 eigenchannel with $\lambda_4=1$, the integrated weight below $M=M_P$ is $W_4(1)=0.2135570990578525745876177166322\ldots$ in $ds/M^2$ normalization, with the outward-rounded enclosure in the results. It follows from $W_4(E/M)=4\log(1+w)+2\log(1+w^2)-4\arctan(w)$ at the upper integration limit $w=E/(2M)$. This channel is pole-free throughout $|z|<4$ on the physical and adjacent root sheets. This is a counterexample to inferring a pole from positive total high-spin absorption using matrix unitarity and partial-wave cut analyticity alone. A scattering proof would need a pole-sensitive obstruction compatible with crossing and the light and multiparticle continuum. A $J\ge4$ statement also does not single out $J=4$ or establish an infinite tower. [Results](results.json). [Graviton-pole mechanisms in dispersion relations](https://www.alphaxiv.org/pdf/2410.21499v1).

![Three projections of the finite-control feasible moment region](control_moment_projections.png)

**Figure 1.** Exact control projections at $J_{\max}=10$ from $[0,1]^4$ and $[0,33/32]^4$. Deterministic results with no statistical error. The axes are control moments. A physical Wilson-coefficient island could not be established. [PDF](control_moment_projections.pdf).

![Spin-4 continuum weight through and above the Planck threshold](control_high_spin_continuum.png)

**Figure 2.** Cumulative spin-4 absorptive weight in the analytic control. The shaded band is below $M_P$ at $M=M_P$. The Arb numerical error is smaller than the linewidth. The vertical line is the test threshold. [PDF](control_high_spin_continuum.pdf).

## Verification

The source uses local CPU with one numerical thread. All 15 pytest tests pass under `-W error`. The replay reconstructs 27 exact control brackets, 101 Arb spectral values and 3 Born remainder checks, with all 7 generated files matching byte for byte. Lean 4.36.0 uses only `Init` and checks seven integer identities for the disk, Schur, variance, crossed denominator and exact moment algebra, with zero warnings and zero `sorry`. All seven independent mutations fail. The analytic continuation, continuum correction estimates and physics scope are derived above, outside the Lean claims. Both PDF figures embed only ArialMT, and both PNGs are 300 dpi. The two files frozen at Task 0 are checked by SHA-256 on replay.

Run in this directory with Python 3.12, CVXPY 1.9.4, Clarabel, python-flint 0.9.0, pytest, Matplotlib, Pillow, Poppler and Lean 4.36.0. Use `LEAN_BIN` or `ARIAL_TTF` if the binaries or font are installed in different locations.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
uv run --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with cvxpy==1.9.4 --with clarabel==0.11.1 --with pytest==9.2.0 --with matplotlib==3.11.2 --with pillow==13.0.0 --with numpy==2.5.5 --with scipy==1.18.1 python -B -m pytest -p no:cacheprovider -W error
uv run --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with cvxpy==1.9.4 --with clarabel==0.11.1 --with pytest==9.2.0 --with matplotlib==3.11.2 --with pillow==13.0.0 --with numpy==2.5.5 --with scipy==1.18.1 python -B -W error reproduce.py --check
~~~

Remote compute spend was **\$0**. The physical stopping point is the missing error-bounded map from a common 4D infrared-safe contraction to its crossed dispersive kernels. Without that map, there is no identified physical finite program whose truncation gaps can approach the frozen criteria.
