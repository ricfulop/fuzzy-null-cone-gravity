# Wave 31 B1 · 4D graviton–matter S-matrix bootstrap

**HOLD_EXACT_OPEN_GAP.** L1-OPEN-03 remains open and N6 remains unresolved. A scalar twice-subtracted dispersive relaxation excludes Born-only matching for the orbital cutoff $J_{\max}=0$ at $\mu_{\rm IR}/Q=10^{-2}$. The same target falls within the relaxed cone for $J_{\max}\ge2$ at that resolution. The result changes with the transfer cutoff. A separate exact audit certifies 897 finite-spin diagonal entries across the full continuous energy variable at a narrower regulator. The missing physical input is an error-bounded map from a common IR-finite graviton–SM scattering operator to its crossed dispersive kernels, including the inelastic cuts. [Exact scorecard](scorecard.json).

## 1. Linearized floor and moment audit

The scorecard binds the four Wave 25 source blobs at baseline `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` by SHA-256. A5 gives $c_1=2801/100$ at $M=m_e=10219979/20000000000$ GeV. A1c gives $3243/125$ for the pure-$g_2$ functional and $19191/250$ for $g_2\pm f_2\pm4\beta/M_P^2$. These slopes have distinct normalizations. The table uses A5's shifted binding coordinate, while its raw $Mb$ uses the recorded conservative conversion. The latter is retained in the scorecard.

| $m_{\rm IR}/M$ | A5 binding $\tilde b$ | A2d $hh$ raw $Mb$ | A3g $h\psi$ raw $Mb$ |
|---|---:|---:|---:|
| $H_0/m_e$ | 2539355299168082207482407 | 32352662580064876080291995 | 84390605673628285723165963 |
| $10^{-10}$ | 234817 | 2991706 | 7803746 |
| $10^{-6}$ | 504 | 6444 | 16811 |

Within the audited A2d corridor,
$$
|\widehat g_3|^2 M^8 \le \frac{12492480}{330151}\ln(M/m_{\rm IR})-\frac{75018944}{1650755},
$$
$$
\frac{g_4 M^6}{8\pi G_N} \le \frac{99}{7}\ln(M/m_{\rm IR})-\frac{2171}{140}
-\frac{35249}{840840}|\widehat g_3|^2 M^8 .
$$
These improved MHV bounds retain their Wave 25 EFT order and domain. The nonlinear $B_4$ problem and the Planck-scale match remain open. [Four-graviton amplitude definitions](https://www.alphaxiv.org/pdf/2201.06602v1?page=7).

### Independent rational audit of W26-1R_UNAUDITED_CANDIDATE

The W26-1R_UNAUDITED_CANDIDATE inputs are the candidate transfer polynomial, moment-preserving construction, Compton ansatz and all-spin positivity question. The new implementation derives the coefficients and tests the kernels without importing predecessor code, outputs or spectra. The Route III-A report and results supplied the truncation comparison and were read before the freeze.

For $r=s'$, $t=-p^2$, $x=1/r$, $y=xp^2$ and units $M=1$, the direct and crossed helicity-diagonal pole factors are $(1+t/s)P_{J-1}^{(0,2)}(1+2t/s)$ and $(1+t/u)^3P_{J-3}^{(0,6)}(1+2t/u)$. In the contour with multiplier $(s+a)/(s^3u)$, the residue at $s=r$ has prefactor $(r+a)/r^4$. At $s=-r-t$ the pole Jacobian changes sign and $(1+t/r)^3$ cancels the $(r+t)^3$ denominator, leaving $(r+t-a)/r^4$. Removing $r^{-3}$ leaves $1+xa$ and $1-y-xa$. Equating the latter to the blend $(1-\alpha)(1-y)+\alpha(1-x)$ fixes $a(p)=\alpha(1-p^2)$. The audited choice is $\alpha=3/4$.

The low-side scalarized Compton integrand is $(s+a)[4\beta^2/s-1/(stu)]$. Its residues at $s=0,-t$ sum to $4a\beta^2+1/t$. For $\phi(p)=(1-p)^6(23p+30p^2+395p^3)$ the moments at powers $0,2,4$ are $1,221/1980,16/693$. Thus $4\int a\phi=1759/660$. Constant $a=3/4$ gives $3$ and changes the heavy kernel. At $J=3,x=1$ its smeared $+3$ diagonal is $137/990$, versus $1759/7920$ for the transfer-dependent blend.

For MPS(3,2), remove $\phi$ on $[0,\epsilon]$ and add $\sum_{k=0}^2\eta_k z^k(1-z)^2$ on $[\epsilon,2\epsilon]$ with $z=p/\epsilon-1$. The exact system is
$$
\sum_k\eta_k\int_0^1 z^k(1-z)^2(1+z)^{2m}dz
=\int_0^1\phi(\epsilon z)z^{2m}dz,\qquad m=0,1,2 .
$$
It preserves all three moments and the $\beta^2$ multiplier. The pole integral is $23\ln(M/\mu_{\rm IR})+A(\epsilon)+B(\epsilon)\ln 2$ with both rational coefficients in the scorecard. An independent 105-decimal quadrature checks the integral at $\epsilon=1/100$.

At $\epsilon=1/1024$, exact Bernstein subdivision certifies strict positivity over $x\in[0,1]$ for 897 applicable scalar, equal-helicity $hh$, opposite-helicity $hh$ and two $h\gamma$ diagonal checks in $0\le J\le200$. The smallest certified lower bound is $2.6609690634\times10^{-8}$ in $h\gamma$ helicity difference $+3$ at $J=155$. At $\epsilon=1/100$, $J=128$, $x=1/2$, the same $h\gamma$ kernels give $-2.128375075\times10^{-5}$ and $-9.624986776\times10^{-6}$ for $-1$ and $+3$. Coupled PSD additionally requires the off-diagonal kernels and determinants.

![Bounds on the energy-continuum smeared diagonals](mps-continuum.png)

*Rational lower bounds at one fixed regulator. Subdivision changes can give jumps in the displayed floors. [Vector PDF](mps-continuum.pdf).*

### Fixed-transfer and all-spin sign obstructions

At $\cos\theta=0$, $P_2(0)=-1/2$. A positive scalar spectral weight can therefore yield a negative fixed-transfer contribution even with a positive midpoint propagator. For transfer smearing, let $f$ be a nonzero real weight supported on $[0,1]$ with $\int|f|/p^2<\infty$. Its planar radial lift is $f(r)/(2\pi r)$, with transform $F(b)=\int f(p)J_0(bp)dp$. If $F\ge0$, multiply by $e^{-\tau b^2}$ and integrate over the transverse plane. Fourier transformation of the Gaussian gives
$$
\int_{\mathbb R^2}F(|k|)e^{-\tau|k|^2}d^2k
=\pi\int_0^1\frac{f(p)}{p^2}\frac{p^2}{\tau}e^{-p^2/(4\tau)}dp .
$$
The right side tends to zero by dominated convergence since the factor multiplying $f/p^2$ is bounded by $4/e$. Monotone convergence on the left, continuity and Fourier injectivity would then give $f=0$. Thus $F(b)<0$ for some $b>0$. With $x=(b/(2J+1))^2$ and fixed helicity differences, the uniform Mehler–Heine limit sends the Jacobi factors of the audited diagonals to $J_0(bp)$. Their polynomial prefactors tend to one, so the negative limit transfers to sufficiently large finite spins. Bounds with controlled signed tails or a different IR observable remain possible. [Scalar impact-parameter limit](https://www.alphaxiv.org/pdf/2102.08951v2?page=14) · [4D graviton cutoff](https://www.alphaxiv.org/pdf/2201.06602v1?page=18) · [Einstein–Maxwell dispersion](https://www.alphaxiv.org/pdf/2203.08164v2).

## 2. Scalar primal and dual at finite resolution

For an identical massless scalar, let $B_2(q)$ be the coefficient of $v^2$ with $v=s-q^2/2$, $t=-q^2$, $u=q^2-s$. Assume the heavy discontinuity carries the optical normalization $\mathcal A=32\pi\sum_J(2J+1)a_J P_J$ and the crossing-even fixed-transfer relation has no $v^2$ arc term. Sufficiently subquadratic growth on the relevant contour is needed. An $O(s^2)$ statement by itself permits an arc. In the identical-particle convention, $S_J=1+i c_J=1+2i a_J$ with $c_J=2a_J$. The two cuts from $v\to-v$ give the heavy kernel $2/[\pi(s'-q^2/2)^3]$ multiplying $\operatorname{Im}\mathcal A(s',-q^2)ds'$. For $Q=M/2$, $p=q/Q$, $x=M^2/s'$, $w(p)=p(1-p^2)^2$ and $\epsilon=\mu_{\rm IR}/Q$, the dimensionless functional $M^4 B_2$ after smearing is
$$
64\sum_{J\,\mathrm{even}}(2J+1)\int_0^1 x\rho_J(x)\,dx
\int_\epsilon^1\frac{w(p)P_J(1-xp^2/2)}{(1-xp^2/8)^3}dp,\qquad 0\le\rho_J\le1 .
$$
The primal chooses a constant per energy cell in the diagonal positive cone with upper slack. Scaling such a choice reaches any nonnegative target below its actual objective. The dual supplies a pointwise nonnegative majorant of the objective across every cell. This relaxation omits full crossing and the dispersive reconstruction of $\operatorname{Re}a_J$ that must also satisfy nonlinear unitarity. Primal support is only a certificate for the relaxed moment constraint. No UV spectrum enters the calculation.

The propagator is expanded to degrees 4, 8 and 16 with an exact uniform tail at $xp^2/8=1/8$. Each of 8, 16 or 32 dyadic energy cells has a Bernstein enclosure. For $J_{\max}=64$ at degree 16, interval widths fall from $13.664$ to $5.118$ to $1.858$. At 32 cells the widths across degrees 4, 8, 16 are $21.504$, $1.879$, $1.858$. All certificate comparisons use exact rationals or 384-bit Arb.

| $J_{\max}$ | Support lower | Support upper | Born-only match at $M=M_P$, $\epsilon=10^{-2}$ |
|---:|---:|---:|---|
| 0 | 5.692355474839818 | 5.692355474841698 | Excluded |
| 2 | 27.23924097648258 | 27.23924097649386 | Bracketed |
| 4 | 46.88926768211964 | 46.88926768214785 | Bracketed |
| 8 | 60.42210640626064 | 60.45712671561290 | Bracketed |
| 16 | 66.89809453538777 | 67.02624874217522 | Bracketed |
| 32 | 69.42971619092533 | 70.06140198216733 | Bracketed |
| 64 | 70.01599213492372 | 71.87392230193709 | Bracketed |
| Unbounded | — | — | No summable spin tail from the box constraint |

![Scalar support and infrared sensitivity](scalar-support.png)

*Degree 16 and 32 energy cells. Horizontal lines vary the Born target. The scorecard also encloses the change to the UV support. [Vector PDF](scalar-support.pdf).*

The graviton-pole moment is $32\pi G_N M^2 L(\epsilon)$, with
$$
L(\epsilon)=\ln(M/\mu_{\rm IR})-\ln2-\tfrac34+\epsilon^2-\tfrac14\epsilon^4.
$$
At $M=M_P=(8\pi G_N)^{-1/2}$ it equals $15.4210807339524$ at $\epsilon=10^{-2}$, $24.6310251159275$ at $10^{-3}$, and $52.2620422318611$ at $10^{-6}$. The support shift is bounded by $32(8/7)^3\sum_{J\le J_{\max},\,J\,\mathrm{even}}(2J+1)|\int_{\epsilon'}^\epsilon w(p)dp|$. Including this error excludes only $J_{\max}=0$ at $10^{-3}$, the three caps through $J_{\max}=4$ at $10^{-6}$, and all seven finite caps at $10^{-10}$, under the same Born-only hypothesis. For a general matched scalar EFT in the convention $\mathcal A_{\rm local}=g_2(s^2+t^2+u^2)+g_3stu+\cdots$, the conditional bound is
$$
32\pi G_N M^2 L(\epsilon)+2M^4 g_2\int_\epsilon^1 w
+M^4Q^2 g_3\int_\epsilon^1 p^2w + R_\epsilon\le U(J_{\max},\epsilon).
$$
$R_\epsilon$ contains the remaining local terms and matched light cuts. Without its control the inequality supplies no physical $(D\phi)^4$ or $M$ interval. If the regular matching terms stay bounded as $\epsilon\to0$, the uniform-in-energy upper bound $32(8/7)^3\int w\sum_{J\le J_{\max}}(2J+1)$ excludes every fixed finite **orbital** cutoff under the scalar contour assumptions. This estimate grows with $J_{\max}$. [Identical-state normalization](https://www.alphaxiv.org/pdf/2102.08951v2?page=7) · [Scalar dispersive basis](https://www.alphaxiv.org/pdf/2102.08951v2?page=14) · [Cutoff sensitivity near the pole](https://www.alphaxiv.org/pdf/2604.15235v1?page=15).

## 3. Coupled helicity, nonlinear unitarity and IR dressing

The angular audit evaluates Jacob–Wick $d^J_{mn}$ for equal and opposite graviton helicity blocks underlying $++--$ and $+-+-$, a flip block relevant to $++++$, transitions from scalar pairs to two gravitons, and vector and fermion conserving and flip entries. The $m=4$ graviton block starts at $J=4$, subject to Bose restrictions. The magnitudes of helicity differences for massless vector pairs are 0 or 2, and for fermion–antifermion pairs 0 or 1. These are angular projections. A physical calculation also requires coupled species amplitudes and crossing phases, including $hX\to hX$ crossed from $XX\to hh$, using one subtraction and IR prescription. [Graviton helicity basis](https://www.alphaxiv.org/pdf/2201.06602v1?page=6) · [Bern–Kosmopoulos–Zhiboedov exchange analysis](https://www.alphaxiv.org/pdf/2103.12728v2).

With $S_J=I+2iF_J$, contraction is the Schur condition
$$
\begin{pmatrix}\operatorname{Im}F_J & F_J^\dagger\\ F_J&I\end{pmatrix}\succeq0.
$$
For a unitary full operator, $I-S_J^\dagger S_J$ is the Gram matrix of transitions to the omitted states, including $2\to N$ radiation. At fixed real part $r$ for one diagonal entry, the exact cone primal is $r+i/2$ when $|r|\le1/2$. The necessary inequality $4r^2\le1$ follows from $|S_J|^2=(1-2\operatorname{Im}F_J)^2+4r^2$. In the ordered-channel $16\pi$ normalization used for the separate Born projection, the regulated $J=0$ projection of the forward Born pole alone has $r=G_Ns\ln(\sqrt{s}/\mu_{\rm IR})$, so the fixed-real completion requires $G_Ns\le[2\ln(\sqrt{s}/\mu_{\rm IR})]^{-1}$. The scorecard checks five Born-only helicity projections at three cutoffs. Tree-level real $F_J$ fails exact unitarity for any $r\ne0$. Unitarization can change the real part and needs the crossed dispersion and inelastic data. [Dispersive primal for massive scattering](https://www.alphaxiv.org/pdf/2506.22546v2?page=10).

Häring and Zhiboedov use the transfer measure $q\,dq$ and a profile $\psi(q)$. With their Eq. (1.6), choosing $\psi(q)=O(q^a)$, $a>0$, makes the Born pole integrable. The scalar test in this report instead fixes $w(p)=p(1-p^2)^2$ and tracks its explicit lower cutoff. The finite pole moment and the sign of the UV kernel are separate constraints. [Transfer smearing](https://www.alphaxiv.org/pdf/2202.08280v2?page=2).

Momentum smearing controls a linear transfer observable. Weinberg's soft factors organize IR-singular virtual and real contributions. Faddeev–Kulish asymptotic dressing and finite detector resolution require their own definitions for crossing and partial-wave unitarity. Bellazzini et al. connect their IR-stripped amplitude to a unitary hard amplitude in its soft scaling regime. The available calculation gives no uniform nonlinear Schur-block error at $M=M_P$ for the graviton–SM system. Häring and Zhiboedov leave the four-dimensional asymptotic-state and nonperturbative unitarity extension open. [Smeared Regge assumptions](https://www.alphaxiv.org/pdf/2202.08280v2?page=16) · [Stripped amplitude and soft scaling](https://www.alphaxiv.org/pdf/2512.13780v2?page=13).

For a common dressed scattering operator the coupled primal would project the reconstructed direct and crossed amplitudes into the Schur blocks. A dual would pair positive matrices with the Schur inequalities and unrestricted multipliers with crossing and matching equalities. Its separating sign must survive certified light-cut and high-energy errors and a bound on omitted large-$J$ contributions. The scalar program supplies a continuous-energy enclosure for a subproblem of this form. It leaves the relevant full coupled cone undefined at the required resolution.

An exact finite $J$ expansion of the full fixed-energy amplitude is regular at the forward endpoint. It cannot represent an uncanceled $1/t$ pole. Eikonal exchange and multiparticle orbital states can carry arbitrarily large $J$ with bounded particle spin. CEMZ constrains a resolvable higher-derivative three-point vertex in a weak-coupling hierarchy where exchange dominates. The eikonal mechanism can generate the graviton pole dispersively at large impact parameter without introducing higher-spin particle poles in that regime. Deciding N6 requires the remaining small-impact-parameter, coupled inelastic problem. Constant four-dimensional Gauss–Bonnet is topological. Scalar-dependent Gauss–Bonnet is a different observable. A curvature-squared Wilson coefficient in a gravity–matter theory needs a basis since Ricci redefinitions shift matter operators. [CEMZ](https://www.alphaxiv.org/pdf/1407.5597v1?page=13) · [Eikonal and string mechanisms](https://www.alphaxiv.org/pdf/2410.21499v1?page=6).

## 4. Verification and disposition

The pinned baseline and all three exit-code-1 quarantine probes are in the scorecard, together with the Task-0 commit and frozen-file digests. The pure-Init Lean checks prove denominator-cleared identities and inequalities. The analytic transform proof and the full bootstrap are outside the formalization. [Lean record](lean_verification.json).

Physical coupled SDPs executed: zero. New physical bounds on $a_{\rm GB}$, $c_{R^3}$, $(D\phi)^4$, $M$, $g_2$, $g_3$, $g_4$, $\alpha_{R^3}$ and $c_{\rm Weyl^2}$ are unavailable. Link 3 full pass is false, Link 4 day-0 pass is false, and Gate 5 remains OPEN. Remote spend: `$0`. Tracked cloud runs: zero.

### Replay

From the repository root, set the thread limits and run the following local commands. The figure replay requires Matplotlib and Arial. The Lean replay uses the installed Lean 4.36.0 toolchain.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
track=exploratory/wave31_B1_constructive_4d_mps_smatrix_bootstrap
nice -n 19 uv run --offline --no-project --with python-flint python -B "$track/reproduce.py" --check
nice -n 19 uv run --offline --no-project --with python-flint python -B "$track/lean_check.py"
nice -n 19 uv run --offline --no-project --with python-flint --with pytest --with mpmath \
  python -B -m pytest -p no:cacheprovider -W error "$track"
nice -n 19 python3 -B "$track/figures.py"
```

### Read-only predecessor custody

| Predecessor | Worktree HEAD | File read | SHA-256 |
|---|---|---|---|
| Route III-A | 91c5b01e7d5e9de19b26b83ae3dbd87566db6a14 | report.md | 9bb021047d42a84805d8f128df458431b03ae434cc6ba086bacf63c93722ebad |
| Route III-A | 91c5b01e7d5e9de19b26b83ae3dbd87566db6a14 | results.json | 56aea7830fb0b2c3e6f9460cd0b98dff6440c54d26b03c01b56a27823fa4199b |
| W26-1R_UNAUDITED_CANDIDATE | 2d7ad976731483480fc7aa340900f0ed10494a7c | mps.py | f4eda30512c8100013ef4bdbca3a91c41c3ba702944361a2e541e096db89b5c2 |
| W26-1R_UNAUDITED_CANDIDATE | 2d7ad976731483480fc7aa340900f0ed10494a7c | c2_nogo_theorem.md | 14a2e8368f12513abc40a90a4efdbe5550aa55fe926ca6bfeb3f28dc78092353 |
| W26-1R_UNAUDITED_CANDIDATE | 2d7ad976731483480fc7aa340900f0ed10494a7c | results/verdict.json | 8804560ae097b6ba770fdb54d63f63169c9c1bb3b8e4e6b3f06a60a426ba61aa |
