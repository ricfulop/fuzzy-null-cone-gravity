# Wave 42 INV-3 · Positive inverse dispersion with SM48

**Frozen verdict · PARTIAL_BREAKTHROUGH.** An all-sheet obstruction holds for the stated signed TT inverse propagator with a persistent additive SM48 absorptive floor and a uniform polynomial bound on the propagator. An exact scalar four-point control realizes crossing and all-spin partial-wave unitarity with smooth sub-Planckian spin-4 absorption. The physical helicity amplitudes, full Wilson match and physical crossing dual remain open.

Baseline 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb. Task-0 freeze 63266a20040a78170c3b0b55fc0e58805ecde010. [Frozen rules](design_gate.json) · [Machine-readable results](results.json) · [Replay](reproduce.py).

## 3A · A pole is forced by the literal cut sign

Use $M_P=1$, $s=p^2$, the upper lip $s=t+i0$, and $\Omega=\mathbb C\setminus[0,\infty)$. Put
$$
D(s)=-s+s^2\Pi(s),\qquad G=-1/D,\qquad F=D/s^2=\Pi-1/s,\qquad H=s^2G=-1/F.
$$
The SM48 label includes 4 real scalars, 48 Weyls and 12 gauge vectors. Their $C^2$ anomaly is $(4+3\cdot48+12\cdot12)/120=73/30$. In the specified inverse normalization the one-loop input is $\kappa=73/(480\pi)$ for the absorptive part and $k=\kappa/\pi=73/(480\pi^2)$ for the coefficient of $-\log(-s/\mu^2)$. The coefficient of the renormalization equation for the $C^2$ coupling in W35-C2 is $d\alpha_C/d\log\mu=-73/(480\pi^2)$. The normalization of $D$ and the use of the upper lip matter when comparing equations.

**Theorem.** Assume $D$ is holomorphic on $\Omega$ and real analytic, the Einstein limit $G(s)\sim 1/s$ holds uniformly at the slit tip, and the boundary values extend continuously to the lips away from the tip, or have locally bounded limiting $H$ there with $\operatorname{Im} F(t+i0)\ge\kappa$ almost everywhere. Assume a uniform polynomial bound on $|G|$ on the slit sheet at large $|s|$ under the pole-free hypothesis. Then $D$ has a first-sheet zero. The result uses a persistent all-energy floor. It applies whenever the ultraviolet cut is the sum of this floor and a non-negative gravitational contribution. It does not require a Källén–Lehmann representation for $G$.

1. Suppose $D$ has no zero on $\Omega$. The prior definitions make $H$ holomorphic and finite on $\Omega$. It has no zero there because $D$ itself is finite. Its boundary values satisfy $|H(t\pm i0)|\le1/\kappa$ and $H(s)=s(1+o(1))$ at the tip. The Phragmén–Lindelöf principle in the slit plane gives $|H|\le 1/\kappa$ throughout: the opening is $2\pi$, and polynomial growth is below the allowed exponential order $1/2$. Equivalently apply the half-plane principle to $H(-z^2)$ on $\operatorname{Re}z>0$, where the growth is polynomial and the boundary bound holds. Local boundedness plus almost-everywhere rim limits suffices in the bounded-domain maximum principle.
2. In the upper half-plane, $\operatorname{Im}H$ is bounded harmonic. Its real-axis values are zero on $t<0$ by reflection and strictly positive on $t>0$, since $\operatorname{Im}(-1/F)=\operatorname{Im}F/|F|^2$. The bounded harmonic Poisson formula gives $\operatorname{Im}H>0$ above the axis. Thus $F=-1/H$ is a Pick function.
3. The Herglotz representation of $F$ has non-negative slope $b$, positive measure $\mu$ supported on $[0,\infty)$, and $d\mu_{\rm ac}/dt\ge\kappa/\pi$. Support follows from analyticity and reality on the negative axis. The cut-floor implication follows from Stieltjes inversion. For $x>1$, subtract its value at $-1$:
   $$
   F(-x)-F(-1)=-b(x-1)-\int_0^\infty\frac{x-1}{(t+x)(t+1)}\,d\mu(t)
   \le -(\kappa/\pi)\log x .
   $$
   The positive measure therefore forces $F(-x)<0$ for sufficiently large $x$. The Einstein limit gives $F(-x)\sim 1/x>0$ near zero. Continuity forces a zero of $F$ at a negative real $s$, contradicting the hypothesis.

The proof excludes a pole-free solution with arbitrary subtraction terms satisfying the stated analyticity, rim, and growth assumptions. In that general class it gives existence of a pole somewhere, because the deduction that $F$ is Pick used global pole freedom. For a once-subtracted positive $\Pi$ with admissible non-negative linear term, $F$ is Pick directly: $-1/s$ adds an atom of weight 1. Its derivative on $s<0$ is strictly positive, so there is exactly one simple Euclidean pole and no nonreal first-sheet poles in this subclass. The logarithm estimate works for a cut floor supported on an ultraviolet tail with a corresponding change to its constant. A finite interval of one-loop validity does not give the divergent tail. Knorr explicitly discusses the dependence of spectral representations on the definition of the propagator, and Assant, Litim and Reichert give gauge-fixed flow conditions for preserving a Källén–Lehmann representation. The theorem requires the stated inverse normalization and its all-energy cut. [Knorr, p. 2](https://www.alphaxiv.org/pdf/2606.18343v1?page=2) · [Assant, Litim and Reichert, §§ II–IV](https://www.alphaxiv.org/pdf/2606.19321v1).

**Källén–Lehmann and superconvergence.** With the prescribed residue $+1$, a positive KL measure enters $G=1/s+\int d\nu(t)/(s-t)$ and has $\operatorname{Im}G(t+i0)\le0$. The specified inverse gives $\operatorname{Im}G=\operatorname{Im}D/|D|^2>0$ at a regular cut point. This elementary contradiction persists in the presence of real polynomial contact terms. For the ordinary positive KL integral, $-xG(-x)\ge1$ at every $x>0$, excluding superconvergence $xG(-x)\to0$ independently of the SM48 floor. A signed spectral integral with vanishing total weight has no such KL lower bound, but the pole theorem still applies if the floor and uniform growth hold. A pole-free example after UV softening is $\Pi=b_0/(1+\sqrt{-s})$, $b_0=1/64$. Its cut is $b_0\sqrt t/(1+t)>0$ and tends to zero. Here $F$ is Pick and $F(-x)=1/x+b_0/(1+\sqrt x)>0$, so $G$ has neither poles nor zeros on $\Omega$, and $G(-x)=O(x^{-3/2})$. The soft example fails the imposed SM48 floor and the positive KL cut sign. The growth condition is also essential to the stated pole theorem. Let $F_0=4k\log(1+1/\sqrt{-s})-1/s$ and $F_E=e^sF_0$. $F_0$ is strictly Pick in the upper half-plane and positive on the negative axis. The exponential has no zeros, so $G_E=-1/(s^2F_E)$ has no first-sheet poles or zeros and keeps the Einstein residue. Its upper-lip absorption in $\Pi_E=F_E+1/s$ is $4k e^t\arctan(1/\sqrt t)$. For $t\le1$, $\arctan(1/\sqrt t)\ge\pi/4$. For $t\ge1$, $\arctan(1/\sqrt t)\ge1/(2\sqrt t)$ and $2e^t/\sqrt t\ge2e>\pi$. Thus the excess over $\kappa=\pi k$ defines a non-negative extra cut at every $t>0$. This essential form factor grows exponentially in $G_E$ along the Euclidean direction, and it has the same incompatible KL sign. It shows that the literal positive cut with spectral non-negativity alone cannot force a pole.

**Signed superconvergence with an ordinary dispersion integral.** Suppose a pole-free $G$ has an unsubtracted dispersion relation with its unit Einstein atom and an integrable cut measure. In the regular pure-cut class the specified upper-lip sign writes this as $G(s)=1/s+\int d\sigma(t)/(t-s)$ with $\sigma\ge0$. The vanishing total spectral weight requires $\int d\sigma=1$. This gives
$$
H(s)=s\int_0^\infty \frac{t}{t-s}\,d\sigma(t).
$$
In the upper half-plane the integrand has imaginary part $t^2\operatorname{Im}s/|t-s|^2>0$ for $t>0$. Thus $H$ and then $F$ are Pick without using the Phragmén–Lindelöf step. The same persistent-floor inequality forces the contradiction. The dispersion sum rule is stronger than faster Euclidean falloff alone. For example, replacing $e^s$ by $e^{s^2}$ in $F_E$ still preserves the cut floor and pole exclusion. Then $xG_E(-x)\to0$, while $G_E$ grows exponentially along the imaginary axis and fails the ordinary dispersion relation.

### Prior normalization and Arb contour counts

The W35-C2 and W37-B pure logarithmic equation is $w\log w=-1/(k'\Lambda^2)$ with $w=-s/\Lambda^2$ and $k'=73/(240\pi^2)$. In the present $D=-s+s^2\Pi$ convention that equation comes from $\Pi=+k'\log(-s/\Lambda^2)$, giving the **negative** upper-lip cut $-\pi k'$. The literal positive-cut model $\Pi=-k\log(-s/\Lambda^2)$ gives $w\log w=+1/(k\Lambda^2)$. Thus $9.3916 M_P$ is the prior-sign bifurcation at $\Lambda=\sqrt{e/k'}\,M_P$, with a double zero at equality. The calculation checks that earlier equation as a calibration. It also distinguishes W37-B's gauge-fixed continuum from a propagator meeting the signed additive floor imposed here. The provenance for this comparison is W35-C2 at ac7b3fe9, W37-B at 806eff2da174c9a29968c11c8a78dc8cf796091d, and W40-D2 at 54514274.

The positive-cut rows use $\Lambda=1$ and additions $b_0\mathrm{Li}_2(s)$, $b_0/(1+\sqrt{-s})$, and $-b_0(-s)^{1/4}$. Their extra upper-lip cuts are $b_0\pi\log t\,\mathbf 1_{t>1}$, $b_0\sqrt t/(1+t)$, and $b_0 t^{1/4}/\sqrt2$, respectively. These test a logarithmically enhanced sub-polynomial kernel, a smooth Regge-like tail, and a fractional power. The log-enhanced kernel is an inverse-dispersion ansatz and carries no RG fixed-point claim. Positive mixtures with the same floor fall under the analytic theorem.

| Model | Counterclockwise rectangle $(\Re s,\Im s)$ | Winding | Euclidean $x=-s$, if bracketed |
|---|---|---:|---:|
| Matter only | $[-128,-1]\times[-4,4]$ | 1 | 21.2372893605 |
| Log-enhanced continuum | same | 1 | 9.92979221083 |
| Regge-like tail | same | 1 | 22.2037948687 |
| Fractional power | same | 1 | 14.0802852164 |
| Soft cut alone | same | 0 | — |
| Soft cut alone, upper box | $[3,11]\times[3,11]$ | 0 | — |
| Essential factor, left box | $[-12,-1]\times[-2,2]$ | 0 | — |
| Essential factor, upper box | $[3,11]\times[3,11]$ | 0 | — |
| Prior sign, $\Lambda=1$, upper box | $[3,11]\times[3,11]$ | 1 | — |
| Prior sign, $\Lambda=1$, lower box | $[3,11]\times[-11,-3]$ | 1 | — |
| Prior sign, critical | $[-40,-25]\times[-6,6]$ | 2 | double |
| Prior sign, $\Lambda=10$, near | $[-26,-15]\times[-4,4]$ | 1 | — |
| Prior sign, $\Lambda=10$, far | $[-64,-49]\times[-4,4]$ | 1 | — |

The compact results use outward-rounded complex Arb at 112 bits for $(2\pi i)^{-1}\oint D'/D$. Independent edge covers exclude $D=0$ over each entire contour, with analytic-mode branch checks for logs, roots and the dilogarithm. Each real result contains a unique integer, and each imaginary result contains zero. None of the rectangles intersects the excluded cut or the Einstein pole. The all-sheet claims use the proofs above. [Contour implementation](dispersion.py) · [Bounds and edge counts](results.json).

## 3B · Crossing-symmetric scalar continuum and its matching obstruction

Route III-A gave weight $0.21355709905785$ in $ds/M_P^2$ for one pole-free spin-4 partial-wave control. That rank-one partial wave had no demonstrated physical helicity crossing. A crossing-symmetric extension can instead be built directly at the four-point level for two massless scalar flavors. Rescale $s,t,u$ by $M_P^2$, take $s+t+u=0$, set $\alpha=3/4$, $K(s)=[1+(-s)^\alpha]^{-1}$ and $v=(3/5,4/5)$. With partial-wave convention $F_J=(1/2)\int_{-1}^1P_J(z)\mathcal T\,dz$, $S_J=I+2iF_J$, define
$$
\mathcal T_{abcd}(s,t,u)=\lambda\,v_av_bv_cv_d\,(s^2+t^2+u^2)K(s)K(t)K(u),\qquad \lambda=1/32.
$$
Bose crossing acts by permutation of Mandelstam variables and the corresponding flavor labels. The prefactor is $O((|s|+|t|+|u|)^2)$. Each $K$ is bounded on its first sheet because its denominator stays away from zero for $|\arg(-s)^\alpha|\le3\pi/4$. At fixed spacelike transfer the two large-invariant factors give $O(|s|^{1/2})$ Regge growth. All-sheet denominator roots require $|s|=1$ or the corresponding crossed invariant at modulus 1. For $|s|<1$, $t,u=-s(1\mp z)/2$ have modulus $<1$ on the projection interval. On every algebraic branch of these factors the projected amplitude is regular on the corresponding punctured disk, with only the threshold branch at zero. There are zero narrow poles there for every $J$.

In the normalized symmetric flavor basis, the projection has unit rank-one projector from $(v_1^2,\sqrt2 v_1v_2,v_2^2)$. Its eigenamplitude is $\lambda K(s)q_J(s)$, with $q_J$ the Legendre projection of $(s^2+t^2+u^2)K(t)K(u)$. For $s>0$, the positive Stieltjes representation of $K(w)$ follows from its positive upper-lip density, regular tip and $O(|w|^{-\alpha})$ arc. At $a=s/2$, partial-fraction the product of two resolvents:
$$
[(p+a-az)(r+a+az)]^{-1}
=\frac{(p+a-az)^{-1}+(r+a+az)^{-1}}{p+r+2a}.
$$
Averaging $z$ and $-z$ gives a series in $z^2$ with non-negative coefficients. The angular polynomial is $s^2(3+z^2)/2$ and preserves that property. By Rodrigues' formula, each $z^{2n}$ has non-negative projections on the even Legendre moments, with zero odd moments. Interchanging the sums and projection is justified by domination by the angular function at $|z|=1$, which is finite. Therefore $0\le q_J\le q_0$ by $|P_J|\le1$.

For $s\le1$, $q_0\le2s^2$. For $s\ge1$, use $K(t)K(u)\le [s^2(1-z^2)/4]^{-\alpha}$ and $\int_0^1(1-z^2)^{-3/4}dz\le4$. Then $q_0\le16\sqrt2\,s^{1/2}$. In both ranges,
$$
0\le\lambda q_J\le s^{3/4}/\sqrt2=\operatorname{Im}K(s+i0)/|K(s+i0)|^2.
$$
It follows that $\operatorname{Im}F_J-F_J^\dagger F_J\succeq0$ for every real $s>0$ and $J$. This proves the nonlinear partial-wave contraction in the three scalar flavor channels. The exact leading terms of the eigenamplitude are $F_0/s^2\to5/96$, $F_2/s^2\to1/480$. The numerical scalar spin-4 integrated absorption is $3.46181793035\times10^{-5}$ below $M_P$, with a $6.085\times10^{-17}$ change between Gauss orders 64 and 128. The minimum sampled optical margin was $2.802697914\times10^{-12}$ across 61 energies and four even spins. These quadrature values are diagnostics. The pole exclusion, sign and optical inequalities are analytic. [Scalar projection](continuum.py).

**Exact restricted dual.** The amplitude family above has zero Einstein residue, independent of $\lambda$ and scalar flavor weights. Normalize the physical Einstein requirement to $1$. The residual for that row is $-1$. In equality form $A x=b$ the restricted row is $A=0,\ b=1$, and $y=-1$ gives $y^TA=0,\ y^Tb=-1$. This Farkas certificate rejects matching by changing that family's continuum normalization or flavor weights. A crossed helicity-dependent ansatz with factorized massless exchange is outside that certificate. Positive high-spin absorption and pole-sensitive constraints are logically distinct, as is generation of the graviton pole in an assumed dispersive amplitude. [Häring and Zhiboedov, §§ 2.5 and 3.2](https://www.alphaxiv.org/pdf/2410.21499v1?page=17).

![Arb-derived Euclidean inverse dispersion curves and scalar continuum spectra](figures/dispersion_and_continuum.png)

**Figure 1.** The four positive-floor examples each cross zero on the Euclidean axis (a). The crossed scalar control gives positive smooth absorption through the Planck threshold (b). Deterministic curves, with no sampling uncertainty. The vertical line in (b) marks $s=1$. The contour and optical claims use the certificates above. [Arial PDF](figures/dispersion_and_continuum.pdf) · [SVG](figures/dispersion_and_continuum.svg).

### Audited Link 1 comparison and Wilson coefficients

Nine SHA-256-pinned objects were read from the baseline, including the A5 handoff, C3 and C4, A1c handoff, its E3 corridor and two Wilson inputs, and the A2d and A3g handoffs. A5 is LINK1-CONDITIONAL and C4 reports 30/30 mutations. A5's $c_1=2801/100$ and A1c's $3243/125$ and $19191/250$ are comparator magnitudes for different linear policies. The A1c negative-floor coefficients multiply their own logarithms and helicity combinations. The quoted $M=m_e$ domain and $b$ coordinate matter. [Exact baseline extraction](link1.py).

| $m_{\rm IR}/M$ | A5 binding $\tilde b$ | A5 physical lower endpoint (${\rm GeV}^{-1}$) | A2d raw $Mb$ | A3g raw $Mb$ | A1c certified $\tilde b$ lower bound |
|---|---:|---:|---:|---:|---:|
| $10^{-6}$ | 504 | $9.48708618\times10^5$ | 6,444 | 16,811 | 3,983.58731 |
| $10^{-10}$ | 234,817 | $4.42009745\times10^8$ | 2,991,706 | 7,803,746 | 1,849,017.44 |
| $H_0/m_e$ | 2539355299168082207482407 | $4.7799767\times10^{27}$ | 32352662580064876080291995 | 84390605673628285723165963 | $1.99954835\times10^{25}$ |

The comparisons use exact raw-to-raw ratios for A2d and A3g, and exact tilde-to-tilde ratios for A1c. They establish the three pinned hierarchies. Physical model residuals are unavailable for all four lanes:

| Comparator | Physical map needed to evaluate the residual |
|---|---|
| A5 | Common graviton-pole residue, coupled helicity spectra and certified common smearing. The pinned intake excludes an $h\gamma$ certificate after the frozen functional class failed. |
| A1c | Photon $g_2,f_2,\beta$ in the audited helicity normalization and the corresponding mixed spectral block. |
| A2d | The $hh$ helicity projections for $F_{g3,\rm imp}$ and $F_{g4,\rm imp}$ in their weak-coupling scope. |
| A3g | A physical $h\psi$ sector. The requested $hh,h\gamma,\gamma\gamma$ system omits it. |

The pinned charged-particle low-energy $\beta$ values in units of $N_cQ^2\alpha_{\rm em}/(\pi m^2)$ are $-1/360$ for Dirac and $+1/720$ for complex scalar. The pinned input has the $W$-sector $RF^2$ coefficient open. The Weyl-squared anomaly fixes the specified two-point logarithm, while on-shell Wilson data require separate matching conditions, scales and tensor structures. For example, $(C^+)^2(C^-)^2$ changes a four-graviton contact without changing the flat Hessian, and $CFF$ changes the mixed three-point coupling independently of the pure gravitational Hessian. No full exact SM48 Wilson vector or physical coupled dual follows from the given anomaly. In four dimensions soft gravitational cuts and the map between a common infrared-finite contraction and dispersive helicity crossing remain necessary for a full partial-wave certificate. [Caron-Huot et al., § 3.7](https://www.alphaxiv.org/pdf/2102.08951v2).

## Verification

Local CPU only, deterministic replay with one numerical thread, zero remote jobs and USD 0 remote compute spend. Pure-Init Lean certifies the algebra for spectral signs, the Euclidean kernel lower bound and discrete accumulation, positive-weight superconvergence, the scalar optical numerator and flavor normalization, and the restricted dual. The replay checks 13 Arb windings, 9 baseline pins and 10 Lean theorems, with all 10 Lean mutations rejected. The warning-as-error suite passes 22 tests. Complex analysis, dispersion theory and the continuum bounds are proved in the report. Lean uses only its bundled Init axioms listed in the replay ledger. [Lean source](Spectral.lean) · [Mutation checks](lean_verify.py).

From this directory with Python 3.12, NumPy 2.5.5, python-flint 0.9.0, Matplotlib 3.11.2, Pillow 13.0.0, pytest 9.2.0, Poppler and Lean 4.36.0:

~~~sh
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with python-flint==0.9.0 --with matplotlib==3.11.2 --with pillow==13.0.0 --with pytest==9.2.0 python -B -m pytest -p no:cacheprovider -W error
uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with python-flint==0.9.0 --with matplotlib==3.11.2 --with pillow==13.0.0 --with pytest==9.2.0 python -B -W error reproduce.py --check
~~~

If required, set LEAN_BIN to the Lean 4.36.0 executable and ARIAL_TTF to a locally installed Arial Regular font. Byte-for-byte image replay assumes the same platform and compatible font files. The branch stores local copies in the research lane and its artifact mirror.
