# Wave 58 Track 3 | Causal diamond equilibrium and relational boosts

**EINSTEIN_DIAMOND_PARTIALLY_CLOSED.** At the benchmark, removing the hard shared radial energy cap leaves the boost-boost defect at $1.01338\times10^5$ on the low-spin seed and $2.05959\times10^5$ on the excited seed. A smooth cap replacement gives the same result at the precision quoted. A unitary change to a signed relational radial coordinate closes the tested relations below $10^{-5}$ when the observer action is co-dressed. That construction changes the observer generator. The diamond calculation yields the trace-free local equation under a matter first law and scalar reference subtraction, together with a conditional finite-level entropy-slope correction.

## D1 | Equilibrium at fixed spacetime volume

Take signature $(-+++)$ and $c=1$. Let $L$ be half the tip separation in proper time, $u$ the central timelike unit tangent, and $R_{uu}=R_{ab}u^au^b$. The sphere at the waist has flat area $A_0=4\pi L^2$ and the flat diamond has $V_{4,0}=2\pi L^4/3$. For a differentiable metric family, the exact constrained first differential is

$$
\left.\delta A\right|_{V_4}=\delta_g A-\frac{\partial_L A}{\partial_L V_4}\,\delta_g V_4
$$

when $\partial_L V_4\ne0$. The partial variations include the null boundary motion with the tips at fixed proper separation. At the flat reference the ratio of derivatives is $3/L^2$. The small, tip-defined Alexandrov interval gives at leading curvature order

$$
\frac{\delta_g A}{A_0}=-\frac{L^2}{18}\,\delta R,\qquad
\frac{\delta_g V_4}{V_{4,0}}=L^2\left(\frac{2}{15}\delta R_{uu}-\frac{1}{45}\delta R\right).
$$

Substitution gives $\delta A|_{V_4}=-(4\pi L^4/15)\,\delta(R_{uu}+2R/3)$ to this order. This combination is $G_{uu}+R/6$. Fixing the maximal slice spatial volume gives $G_{uu}$ at this order, so using the usual spatial-volume statement for spacetime volume would drop $R/6$. [Gibbons and Solodukhin](https://www.alphaxiv.org/abs/hep-th/0703098) [Wang](https://www.alphaxiv.org/abs/1904.01034) [Jacobson and Visser](https://www.alphaxiv.org/abs/1812.01596)

The local check integrates the exact null radius in two homogeneous examples. In Einstein static space with spatial curvature $\kappa$, the radial area function is $4\pi\sin^2(\sqrt{\kappa}r)/\kappa$ and $r=L-|t|$ on the boundary. In de Sitter in static coordinates it is $4\pi r^2$ and $r=\tanh(\sqrt{\kappa}(L-|t|))/\sqrt{\kappa}$. At each curvature the code solves for the tip time at fixed spacetime volume. The measured dimensionless coefficients of $\kappa L^2$ are $-0.2666666603$ and $-0.3333333056$ against $-4/15$ and $-1/3$. Both are within $2.78\times10^{-8}$ of their leading coefficients at $\kappa L^2=10^{-6}$. These geometries independently determine the two linear curvature coefficients by isotropy. See [the geometry data](results/diamond.json).

Assume the flat-vacuum conformal modular first law at leading small-diamond order, with slowly varying stress, and allow an orientation-independent scalar matter term or a locally maximally symmetric reference subtraction. The kernel $(L^2-r^2)/(2L)$ gives $\delta S_m=(8\pi^2 L^4/(15\hbar))(\delta T_{uu}+\delta X)$, with $\delta X=0$ for the flat CFT law. The area-law term gives the same $L^4$ prefactor after imposing $\ell_P^2=G\hbar$. More explicitly,

$$
\delta S_{\mathrm{tot}} =
-\frac{\pi L^4}{15G\hbar}
\left[(1-\alpha)\,\delta(R_{uu}+2R/3)
-8\pi G(\delta T_{uu}+\delta X)\right]
$$

up to higher orders in the curvature, gradient and entropy expansions and with the reference variation included in the scalar slot. In the leading macroscopic limit $\alpha\to0$. If stationarity holds for all timelike $u$, polarization forces the orientation-dependent tensor to be proportional to the metric. Its trace-free projection gives

$$
R_{ab}-\frac14 Rg_{ab}=8\pi G\left(T_{ab}-\frac14 Tg_{ab}\right).
$$

This promotes a local first variation around a maximally symmetric reference to a pointwise equation by imposing the hypothesis at every point and every tangent direction. A universal NCQG corner density matrix and the finite-diamond modular response for general matter remain assumptions. [Jacobson](https://www.alphaxiv.org/abs/1505.04753)

Covariant conservation and the contracted Bianchi identity give $\partial_b(R+8\pi GT)=0$ exactly for any solution of the trace-free equation. On a connected region, $\Lambda_{\rm eff}=(R+8\pi GT)/4$ and $G_{ab}+\Lambda_{\rm eff}g_{ab}=8\pi GT_{ab}$. A constant stress shift $T_{ab}\to T_{ab}+Cg_{ab}$ leaves the trace-free equation invariant and sends the integration constant to $\Lambda_{\rm eff}+8\pi GC$ for the same geometry. This gives the local unimodular shift symmetry. Selecting a small curvature constant, proving radiative stability at fixed physical boundary data, and deriving the global constraints of vacuum-energy sequestering require additional dynamics. A pointwise volume-element constraint on the Einstein action gives the trace-free variational equation as well. A single integrated diamond-volume constraint permits a broader class of variations, so action equivalence at finite diamond size does not follow from the projection. [Kaloper and Padilla](https://www.alphaxiv.org/abs/1309.6562)

### Log term and regulator provenance

For the proposed isolated-horizon interpolation with differentiable inverse-level remainder, at $A_0=4\pi L^2$,

$$
4G\hbar S'_{\rm corner}(A_0)=1-\alpha+O(k^{-2}),\qquad
\alpha=\frac{c_{\log}}{\pi}\frac{\ell_P^2}{L^2}
      =\frac{c_{\log}}{\pi\gamma k_{\rm IH}}.
$$

The correction to the *entropy-weighted* fixed-$V_4$ curvature area deficit is $-\alpha\,\delta A|_{V_4}$ in area units. If the same modular response and reference prescription are held fixed, the trace-free area or Ricci response to fixed matter increases by $\alpha/(1-\alpha)=\alpha+O(\alpha^2)$. At benchmark $\gamma=0.274$, $c_{\log}=3/2$, and $k_{\rm IH}=64$, the slope decreases by $2.72277\%$ and that conditional response increases by $2.79898\%$. Centered differences on the discrete ladder check the log term alone. A bare $O(1/k)$ entropy remainder need not have an $O(1/k^2)$ first difference. Other finite-size curvature and modular terms can compete. The geometric deficit at fixed metric is unchanged by entropy weighting. The trace-free Ricci equation and the spherically integrated entropy balance leave Weyl tidal data undetermined, so there is no microscopic prediction for arbitrary direction-resolved geodesic deviation. The isolated-horizon ensemble and the diamond corner state would need to be matched. [Engle, Noui, Perez and Pranzetti](https://www.alphaxiv.org/abs/1103.2723)

Paper V's R1 is the Paper I angular coefficient Galerkin band, and R2 the Paper II projected binary Gaunt product. Neither is used in the D1 derivative. R3 is a dimensionful running energy and is held outside this calculation. R4 is the discrete cavity representation level $k_{\rm cav}=A/(4\ell_P^2)$. The isolated-horizon level here is $k_{\rm IH}=A/(4\pi\gamma\ell_P^2)$, which differs by $\pi\gamma$ in the area relation and has its own integer ladder and interpretation. D2 uses the cavity area convention. Its orbital basis size $K$ and its tip or radial coordinates have independent definitions. The [input digests](inputs/provenance.json) pin Paper V and the other repository inputs.

![Entropy slope and conditional area gain](figures/diamond_log_response.svg)

*Figure 1. Deterministic log-only response. The two series are analytic functions of radius, with no sampling uncertainty.*

## D2 | Constraint dressing and both radial windows

The pinned Wave 56 construction supplies the 480-dimensional INV-1 slab, the deformed principal-series geometry shell with $s=2$, and the orbital observer through cutoff $l=3$. The stress extrema are $-5.621073514$ and $8.788626738$ with no Gauss violations. The observed basis states are $(j,m;l,m_l)=(2,2;1,1)$ and $(4,2;1,1)$ with the same shape-28 radial packet, plus an equal coherent superposition of the first state in the upper stress eigenspace and $(4,2;2,2)$ in the lower. Orthogonality makes the squared norm an exact mean for each relation. The source's shared action retains geometry links with $\Delta\omega=0,\pm2$. The compact numerical action retains the whole two-step reach of those links for the tested seeds, and an independent call to the full source action reproduces all 15 hard low-spin residuals within $1.46\times10^{-11}$.

For the faithful lift use the model's additive uncoupled charges $H_G=\omega$, $H_M=T$, and $H_{\rm obs}=q+H_{\rm ref}$, with integer radial label $q$ and a bilateral auxiliary reference. On the discrete group generated by the system energies, let $S_\Delta$ be the unitary shift by $\Delta$. For total system energies $e_x=\omega_x+q_x+T_x$, use

$$
U=\sum_x P_x\otimes S_{-e_x},\quad
U^* C U=1\otimes(H_{\rm ref}-E_{\rm tot}),\quad
\widetilde B=U(B\otimes1)U^*,\qquad C=H_G+H_{\rm obs}+H_M-E_{\rm tot}.
$$

Every transition $x\to y$ carries $S_{e_x-e_y}$. The map $|x\rangle\mapsto |x\rangle|E_{\rm tot}-e_x\rangle$ is unitary onto the physical fiber and transports products and commutators exactly. The calculation uses that fiber, with an explicit small dense lifted-matrix test of the shift, constraint and pullback. Geometry still shifts the orbital radial label in the faithful model, and the observer boost still acts on it. The bilateral reference removes the upper total-energy compression; it does not alter their mixed residual. These charges are basis labels of this constrained finite model, and their identification with NCQG dynamical Hamiltonians remains open. [Hoehn, Smith and Lock](https://www.alphaxiv.org/abs/2007.00580)

The smooth window multiplies both sides of each boost by
$W=\exp[-((\omega+q-0.55(K-1))_+/(0.30K))^4]$.
It is positive everywhere in the retained basis, has a plateau, preserves rotations and acts within the chosen principal-series Casimir sector. It does not commute with the coupled boosts. The norm of $[W,K_i]$ on an excited test state at $q=90$ reaches 1.835, with a vanishing rotation commutator. The individual orbital radial and angular truncations remain. The archived 15 relations give state norms normalized by $\lambda=4\pi\|T\|/A$ as in the hard control.

| Action at $K=128$, $A/\ell_P^2=2^{23}$ | Low spin | Excited | Entangled |
|---|---:|---:|---:|
| Hard shared cap | 101337.882 | 205959.074 | 165384.672 |
| Faithful lift with total cap removed | 101337.882 | 205959.074 | 165384.672 |
| Smooth shared window | 101337.882 | 205959.074 | 165384.672 |
| Co-dressed signed-coordinate control | $2.578\times10^{-7}$ | $1.368\times10^{-6}$ | $9.766\times10^{-7}$ |

The faithful low-spin and excited raw residuals are 1.33418 and 2.71158. They are saturated by the mixed boost term to the quoted precision. The hard cut removes only $6.49\times10^{-36}$ of the excited state's probability at this setting. Increasing $K$ beyond 128 through 256 changes the faithful low-spin and excited residuals by less than $2\times10^{-9}$ in normalized units. At fixed $K=128$, the faithful normalized area secants on the excited state run from 0.999966 to 0.9999995. The raw secants are about $-3.42\times10^{-5}$ to $-5.34\times10^{-7}$. The linear area growth of the normalized residual comes from dividing by $\lambda$. The four secants on the excited co-dressed control are about $-0.9993,-0.9922,-0.6281,+0.6499$. The last two do not support a single power law. See [all relations](results/lorentz.json) and [raw scaling and secants](results/diagnostics.json).

The positive control starts from separate geometry and orbital operators in the unshifted oscillator coordinate $r$. Apply the signed-coordinate isometry $q=r-\omega$ to both. The geometry step still shifts $q$ by $-\Delta\omega$. The observer action is conjugated into an $\omega$-dependent operator in $q$, and the image includes negative $q$ wherever $r<\omega$. It maintains the tensor-factor commutation under a unitary change of coordinates on its image. The signed map is checked independently with rank 92,160 on the short shell and zero round-trip residual. At the main benchmark its mixed terms are at most $1.64\times10^{-9}$ in normalized units. It fails the $10^{-5}$ gate on the excited and entangled states at $A/\ell_P^2=2^{19}$ and fails at $K=32,64$ at benchmark area. This is a finite-sector construction. An intrinsic identification of its modified observer observable with the original radial clock and a background-independent limit with physical Hamiltonians remain open.

Paper VI's raw fixed-axis scalar control yields **1.000000**. A finite-block trace projects out any linearized commutator term while retaining the nonzero scalar insertion. The operator norm is at least the absolute trace divided by dimension, and zero compensating matrices attain the bound. That obstruction has a different hypothesis from the covariant observer Hamiltonian used here. Globally exact nontrivial finite-dimensional Hermitian Lorentz closure would also contradict trace positivity. For example, $\operatorname{tr}([K_x,K_y]L_z)$ is both $-i\operatorname{tr}(L_z^2)$ and $+i\operatorname{tr}(K_x^2)$ by cyclicity and the rotation-boost relation. The three tested vectors do not establish a full operator-norm statement.

![Radial and area scaling of Lorentz residuals](figures/lorentz_scaling.svg)

*Figure 2. Maximum over the three deterministic states and all 15 relations. The repeated curves at large basis size reflect agreement of the three shared-observer actions. The grey line is the $10^{-5}$ target.*

## D3 | Verification

The frozen gate distinguishes conditional closure, full closure, obstruction, and invalid evidence using strict types. The archive includes SHA-256 pins for each archived artifact and each repository input, a scoped Git history check, and matching lane and mirror bytes. The replay classifies [disk evidence](results/evidence.json) before recalculating it. It reruns 30 universal Pure Init lemmas on Lean 4.36.0, checks empty axiom disclosures, and kills five semantic changes using the Lean kernel. The proofs address charge labels, algebra, finite trace control and coefficients. The curvature and numerical Hilbert-space statements have separate derivations and checks. The replay issues four read-only HTTPS declaration requests for 111 declarations and checks two embedded-Arial vector figures and their 300 dpi previews. There were zero remote compute launches, zero paid compute spend, and zero VBM writes.
