# Wave 34-B · Soft boost reconstruction, triple overlaps, and finite entropy response

**Verdict `SCOPED_OBSTRUCTION_SOFT_CODE_TRADEOFF`.** A Gaussian taper cannot send both descendant energy-intertwining error and boost defect to zero while preserving the encoded first boost actions and the rotation expectation on the stretched state. The same model gives zero energy error when the norm is restricted to admitted inputs. Three intersecting diamonds admit an exactly consistent common-state construction. Equal overlap spectra alone leave a quantum marginal obstruction. A running modular response cancels the finite entropy residual, with an independent obstruction to describing the response by a scalar stress expectation.

[Verdict](verdict.json) · [Full numerical and exact evidence](results.json) · [PDF source register](sources.json)

## 1. Soft spin-2 codes and the exact tradeoff

The calculation uses the pinned Paper II verification implementation of the spin-2 Gel'fand–Naimark generators on the ordered two-particle sector at radial label `k=1`. The angular parent cutoffs for fundamental dimensions $N=64,128,256,512,1024$ are respectively $5,5,6,7,8$. The resulting effective dimensions are $1024,1024,2025,3600,5929$. The cost is the same occupation diagnostic as in W33-B, $\omega_j=1+(j-1)(j+2)/2$, with two-particle ceiling $B=9$. This use of the diagnostic preserves the distinction between the two papers' nonlinear regulators. W29-R3B's finite thermal/trace obstructions use additional assumptions about exact clock shifts or tracial averaging. The current obstruction is a fixed matrix element with no clock or trace assumption.

Let $S_N$ select the two same-sign stretched probes $|2,\pm2;3,\pm3\rangle$, their first $K_x,K_y$ descendants, and two kets for the recovery reference. Fill the remaining rows by increasing exact cost. Write $V=W S_N$ with $W_{ee}=w_e=\exp(-[\max(e-B,0)]^2/(2\sigma^2))$, along with hard-edge and untapered endpoints. Set $Q_f=S_N\min(Q,B)S_N^\dagger$. For $P_{\rm low}=1_{Q\le B}$ the requested $\epsilon_E=\|(Q_f V-VQ)P_{\rm low}\|$ is **exactly zero** throughout the sweep. The equality also holds on admitted vectors in the kernel. At $N=64$ such vectors occupy 40 of the 95 admitted directions, so the equality alone gives no fidelity guarantee. Starting at $N=128$ all admitted directions are retained.

The energy error on the span of the stretched probes and their first descendants is
$$
\epsilon_{\rm desc}=\max(3w_{12},\,4w_{13}).
$$
Each descendant shell in this maximum occurs in the first actions. The full parent energy-error norm is also reported. The tested low-complexity states are the two probe kets, their coherent combinations, and a probe–descendant superposition. The overlap error of the latter with its unencoded counterpart, evaluated as the change in its squared norm under encoding, is $(1-w_{12}^2)/2$. Operator norms on the two-dimensional input span include every normalized superposition of the two probes. These diagnostics make no claim about the whole class of states of sub-exponential complexity. Akers et al. prove overlap statements within their own code family and discuss the limits of uniform reconstruction. [Akers et al., `3.2 and Appendix H](https://www.alphaxiv.org/pdf/2207.06536v2?page=24)

### Exact continuous frontier

For the sandwich $X=VK_xV^\dagger$, $Y=VK_yV^\dagger$, $L=VL_zV^\dagger$, set $u=w_{12}^2$, $v=w_{13}^2$. The stretched diagonal of $[X,Y]+iL$, divided by $i$ on the plus probe, is
$$d=\frac{50}{7}-2u-\frac{36}{7}v=2(1-u)+\frac{36}{7}(1-v).$$
The exact intermediate-cost contributions at 6, 12 and 13 are $15/7,-2,-36/7$. They follow from $K_+=[L_+,K_z]$, $K_-=-[L_-,K_z]$ and $2\operatorname{Im}\langle K_x\psi,K_y\psi\rangle$. SymPy evaluates the angular radicals and Arb independently encloses the three diagonals at 192 bits. The other final components are the swapped stretched ket, of coefficient $i(15/7)(1-u)$, and two orthogonal cost-16 kets with total squared coefficient $(172/147)w_{16}^2(u-v)^2$. These follow from composing the exact one-body ladder entries on each tensor factor or in opposite order across the factors. The minus probe has the reversed signs and disjoint output support.

At $N=512,1024$ all those targets are retained. The exact sandwich frontier for the descendant error and the commutator operator norm on the two probes is
$$
\left(\max(3r^{9/2},4r^8),
 \sqrt{d^2+\frac{225}{49}(1-r^9)^2+\frac{172}{147}r^{49}(r^9-r^{16})^2}\right),
\quad
r=e^{-1/\sigma^2}\in[0,1].
$$
Here $u=r^9$, $v=r^{16}$. The energy coordinate increases strictly with $r$. For $0<r<1$, the falling $d^2$ term alone contributes at most $-(41472/49)r^{15}(1-r^{16})$ to the derivative. The last term has derivative at most $(67\cdot172/147)r^{66}(1-r^7)^2$, which has smaller magnitude than that negative bound. The swapped term decreases. This proves strict nondominance along the entire one-parameter curve. Smaller $N$ can omit output components. The evidence JSON gives the exact ladder profile and records which ranks retain every output. The worst matched full-norm residual against the formula is below $2\times10^{-15}$.

The numerical rows separately give $\|[X,[X,Y]]+Y\|$, the encoded transport and return-overlap errors of $e^{i\eta X}$ at $\eta=0.1,0.3$, the first-action error, the admitted Gram error, and the probe–descendant Gram error. Each sampled nondominance flag uses all eight recorded objectives. The exact continuous statement applies to the sandwich's two-coordinate frontier. The nested words and exponentials use the specified finite generators and sampled widths.

![Sandwich and success-branch Petz boost tradeoff](figures/boost_frontier.png)

The panels show eight widths for each reconstruction at $N=1024$, with the exact sandwich curve in the commutator panel. The calculations are deterministic. [Figure PDF](figures/boost_frontier.pdf)

### Reconstruction-independent stability within the encoded-action class

Since $9u\le\epsilon_{\rm desc}^2$ and $16v\le\epsilon_{\rm desc}^2$, one has
$$
d+\frac{137}{252}\epsilon_{\rm desc}^2\ge\frac{50}{7}.
$$
In particular sandwich reconstruction at the hard edge has full stretched commutator norm $5\sqrt{109}/7$ when all targets are retained. A product inequality $\epsilon_E\,\mathrm{defect}\ge c>0$ is false, even with $\epsilon_{\rm desc}$ replacing $\epsilon_E$, because the hard-edge encoding gives zero energy error and finite defect.

Now take any Hermitian fundamental $X,Y,L$ on the same encoding. On an admitted normalized stretched probe write $a=VK_x\psi$, $b=VK_y\psi$ and $v_0=V\psi$. Let each first-action deviation $\|Xv_0-a\|,\|Yv_0-b\|$ be at most $\delta$ and the absolute rotation-expectation error be $\delta_L$. Expanding $2\operatorname{Im}\langle Xv_0,Yv_0\rangle$ changes its sandwich value by at most $2\delta(\|a\|+\|b\|)+2\delta^2$. The pinned one-body actions give $\|a\|,\|b\|\le\sqrt{209/42}<9/4$ by contraction. With $D=|\langle v_0,([X,Y]+iL)v_0\rangle|$ it follows that
$$
D+9\delta+2\delta^2+\delta_L+\frac{137}{252}\epsilon_{\rm desc}^2\ge\frac{50}{7}.
$$
This rules out joint vanishing of the four errors in this encoding class, including for a reconstruction picked for this state. It leaves open changes to the physical cost or budget, encodings that mix energy sectors, and reconstructions whose operational targets differ from the encoded first actions.

The Petz experiment uses the trace-preserving success/erasure channel with success Kraus operator $V$. The full-rank reference $\sigma_{\rm ref}$ has a coherent positive $2\times2$ square-root block mixing one admitted and one forbidden ket. On the success block the Petz recovery is conjugation by the adjoint of the partial isometry in the polar decomposition of $V\sqrt{\sigma_{\rm ref}}$. The erased block is excluded from these reconstructed generators. The rotated generator can be Hermitian and accurate on the unweighted success coordinates even when $V$ suppresses the physical descendant. At $N=1024$, $\sigma=0.75$ gives $\epsilon_{\rm desc}\simeq 0.001006$ and Lie and nested defects near roundoff. The first-action and largest finite-rapidity transport errors are about $1.976$ and $0.531$. The small Lie residual therefore fails the unconditioned encoded-action criterion. [Cotler et al., PDF p. 10](https://www.alphaxiv.org/pdf/1704.05839v4?page=10)

The literal low-column problem has a different limiting answer. Extend the flat encodings so that their finite retained sets exhaust the finite-cost angular basis and contain an increasing neighborhood of the probes. Each finite word on the probes has finite support and becomes exact once every path lies in that set. The norm of $K_x$ on a one-body shell cutoff $J$, including its output in $J+1$, is bounded by $J+2$ via the angular rotation of $K_z$, whose entries are bounded by $(J+1)/2$. The tensor sum then bounds the $r$-th power on the stretched probes by $2^r(r+4)!/4!$. Thus the exponential action agrees through growing Taylor order and the tail is uniformly bounded on $|\eta|\le 0.3$ by a convergent polynomially weighted geometric series. This gives $\epsilon_E=0$ and vanishing declared flat word and rapidity errors along an exhausting sequence, while $\epsilon_{\rm desc}=4$. At $N=1024$ the untapered rapidity transport error is $0.004004$ at the larger rapidity, with the Lie and nested residuals at roundoff. The statement concerns these fixed probes and bounded rapidities.

## 2. Three mutually intersecting diamonds and spectral consistency

Take equal-duration diamonds in $2+1$ Minkowski spacetime with centers $(0,0),(2,0),(1,2)$ at $t=0$, each of half-duration 2. A point belongs to diamond $i$ when $|t|+\|\boldsymbol x-c_i\|\le2$. The exact membership audit exhibits an interior witness for each of the seven nonempty Venn atoms. Assign a binary four-$\sigma$ singlet multiplicity to each atom. The ambient space has dimension 128, each diamond 16, each pair 4, and the triple 2. The metric fixes the membership pattern. The assignments of multiplicity and Hamiltonian to atoms are model inputs.

The real fusion gauge uses $F^{\sigma\sigma\sigma}_{\sigma}=-2^{-1/2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$ with the two scalar minus signs for $\sigma\psi\sigma\to\psi$ and $\psi\sigma\psi\to\sigma$. Exact path enumeration checks unitarity and pentagon equality on all 106 nonempty total-charge sectors of the 81 possible quadruples, including the two four-$\sigma$ sectors. Each local basis uses product dictionaries assembled from the local F map and phase choices. Tracing a diamond onto a pair and then onto the triple gives the direct triple reduction after the frame pullbacks. [Kitaev, pentagon diagram](https://www.alphaxiv.org/pdf/cond-mat/0506438v3?page=69)

One pure ambient state evolves under a finite all-to-all Pauli Hamiltonian with onsite terms and three cross terms per coupled atom pair. Partial traces induce open dynamics on individual diamonds. At all seven couplings $0\le g\le4$ the three pairs agree to spectral L1 error at most $1.52\times10^{-15}$ and the triple agrees to roundoff. The trace identities imply exact simultaneous feasibility in the common parent. Closing each diamond under the restriction of the same interaction to its own atoms gives an independent-dynamics control. At $g=4,t=1$ it has maximum pair and triple spectral errors $0.5470$ and $0.3774$. At that coupling the normalized endpoint squared commutator is $0.9472$ with all-to-all edges and $0.03877$ with a chain. This is a finite-size spreading diagnostic with the declared coupling normalization. A large-size scrambling-time law and geodesic Hamiltonians remain open. Banks's QPR motivates the comparison of entanglement spectra on shared systems. [Banks, PDF pp. 5 and 27](https://www.alphaxiv.org/pdf/2502.04924v1?page=5)

The Bell control shows why pairwise spectral matching cannot serve as a three-diamond consistency certificate. Require the $T,a$ and $T,b$ pair states, with common triple qubit $T$, to be pure Bell states. Their spectra match and both restrictions onto $T$ are $I/2$. Yet the corresponding projectors extended to $T,a,b$ have a sum with exact spectrum $(0,0,0,0,1/2,1/2,3/2,3/2)$. In any joint state at least one Bell acceptance is at most $3/4$. The symmetric normalized top eigenspace attains that bound. The accepted deficit $1/4$ is sharp, and yields a trace-norm distance of at least $1/2$ from at least one specified Bell marginal. This obstruction uses the chosen subsystem identifications.

![Triple overlap and spreading diagnostics](figures/triple_diamond.png)

The two panels show fixed-time comparisons at seven strengths. The common-parent trace identities and Bell test address different consistency conditions. [Figure PDF](figures/triple_diamond.pdf)

## 3. Finite entropy jumps and the cardinality interface

For $\rho(q)=\operatorname{diag}(q,1-q)\otimes I_m/m$ and $K_p=-\log\rho(p)$, the predecessor's fixed modular slope gives $\Delta S_{\rm gen}=-D(\rho(q)\|\rho(p))$. For $p=1/4\to q=3/4$ this is exactly $-\tfrac12\log3=-0.549306144334\ldots$ nats. If one requires finite-jump stationarity, the unique area difference at the specified states is
$$
\frac{\Delta A}{4G}=-\Delta S_{\rm matter}
                 =-\Delta\langle K_p\rangle+D(\rho(q)\|\rho(p)).
$$
The state-function version is $d(A/4G)=\operatorname{Tr}(d\rho\log\rho)$. It integrates to a telescoping area potential for full-rank density matrices, including noncommuting paths. The fixed-background relative entropy correction alone fails the cocycle because the two-way relative entropy at the $1/4\leftrightarrow3/4$ jump sums to $\log3$. For the diagonal family the running modular inverse slope is $\log(q/(1-q))$. Arb encloses both formulations over nine endpoints. A noncommuting line from $\operatorname{diag}(1/4,3/4)$ to $\begin{pmatrix}3/4&1/4\\1/4&1/4\end{pmatrix}$ gives an area response $0.145839613919$ nats by integration and the endpoint calculation. At the original diagonal $1/4\to3/4$ jump the area change is zero because endpoint entropies agree.

This completion is a finite state-dependent entropy potential. Any area law that only sees stress $P=|0\rangle\langle0|$ fails even at identical stress $q=3/4$. The diagonal and coherent final states have equal $\operatorname{Tr}(P\rho)$, yet the coherent state's entropy is lower by $0.145839613919$ nats. Consequently one scalar stress expectation cannot determine an area difference that cancels both jumps. Jacobson's local argument and the causal-diamond first law provide first variations, with their vacuum and matter hypotheses. The static-patch Type $II_1$ generalized entropy result supplies motivation for the entropy functional. [Jacobson, PDF p. 1](https://www.alphaxiv.org/pdf/1505.04753v4?page=1) · [Jacobson–Visser, PDF p. 1](https://www.alphaxiv.org/pdf/1812.01596v3?page=1) · [Chandrasekaran et al., PDF p. 1](https://www.alphaxiv.org/pdf/2206.10780v5?page=1)

**Interface test.** Denote the W33-A phase-space count by $N_{\rm cell}$, distinct from the finite Hilbert dimension of the boost code. W33-A's pinned interface supplies $N_{\rm cell}=\frac34(\tilde L_{\rm eq}/\sqrt{\Lambda_{\rm eff}})^4$. If the compensating area is the global de Sitter screen, $\Lambda$ must vary inversely with $A$. At fixed $\tilde L_{\rm eq}$, $N_{\rm cell}$ varies as $A^2$. Therefore an entropy-increasing jump at stationary $S_{\rm gen}$ drives the cell count down under this identification, conflicting with W34-A's frozen monotonic-cardinality premise on any such forward-time path. The numerical $p=1/4\to q=1/2$ example sets $A_p/(4G)=\log128$ only as a reference screen area. It gives $\Lambda_q/\Lambda_p=1.027707$, $N_{{\rm cell},q}/N_{{\rm cell},p}=0.946806$ at fixed global cutoff, or $\tilde L_{{\rm eq},q}/\tilde L_{{\rm eq},p}=1.013759$ at fixed cell count. A decoupled local cutoff can remain fixed algebraically in the last case. An independently varying local subregion area would also leave the global screen constraint inapplicable to that area. This calculation supplies no dynamical law choosing these responses or realizing local–global decoupling. W34-A's final interface was unavailable at verification. The test uses its committed Task-0 monotonicity and decoupling requirements and the available W33-A equation. Abel's reciprocal-network criterion concerns an independent UV/IR entanglement mechanism and adds no stress-to-area or cardinality evolution law to these matrices. [Abel, Eq. (10.1)](https://www.alphaxiv.org/pdf/2606.17147v1?page=56)

![Finite entropy jump and running modular response](figures/entropy_jump.png)

The fixed slope follows the relative entropy residual. The running response sets the generalized entropy change to zero on the declared finite-state model. [Figure PDF](figures/entropy_jump.pdf)

## 4. LIV and the audited Link-1 floor

A boost norm in units of the occupation model does not supply a photon momentum, interaction self-energy or dispersion map. A commuting soft filter on on-shell momentum modes can change the retained spectral weights with the retained poles still at $E=|p|$. The exact free secants are luminal. For the very same diagonal taper and abstract boost/cost matrices one may instead stipulate a different commuting momentum-space Hamiltonian. Its nonzero exact free secant shifts demonstrate non-identifiability from the algebraic diagnostics. This second illustrative completion is independent of the pinned spin-2 spectrum. Neither construction computes radiative LIV.

For $|\delta c/c|\simeq [(n+1)/2](E/E_{\rm QG,n})^n$, the Fermi-LAT 95% subluminal bounds give $3.24\times10^{-19}$ and $7.99\times10^{-20}$ at 30 GeV. The LHAASO calibrated maximum-likelihood Table I subluminal bounds give $6.36\times10^{-17}$ and $1.42\times10^{-16}$ at 7 TeV. These are observational comparison benchmarks in the stated dispersion models. [Fermi-LAT Table IV](https://www.alphaxiv.org/pdf/1305.3463v1?page=15) · [LHAASO Table I](https://www.alphaxiv.org/pdf/2402.06009v3?page=6)

The four audited handoffs are read directly from the pinned Git objects and matched to the A5 corridor in exact rational/dyadic arithmetic. A2d reserves its shift inside the cube and exports raw $Mb=B$. A3g exports raw $Mb=B-1$ from its shifted ceiling. A5, the common slice, remains limited by Lumen R2 across all three infrared schemes.

| $m_{\rm IR}/M$ | A5 common $b$ certified display floor ($\mathrm{GeV}^{-1}$) | A1c $b$ lower bound, rounded ($\mathrm{GeV}^{-1}$) | A2d $hh$ raw $Mb$ | A3g $h\psi$ raw $Mb$ |
|---|---:|---:|---:|---:|
| $H_0/m_e$ | $4.779976\times10^{27}$ | $3.913019\times10^{28}$ | 32352662580064876080291995 | 84390605673628285723165963 |
| $10^{-10}$ | $4.420097\times10^8$ | $3.618437\times10^9$ | 2991706 | 7803746 |
| $10^{-6}$ | $9.487086\times10^5$ | $7.795686\times10^6$ | 6444 | 16811 |

The global status remains `LINK1-CONDITIONAL`, with the $h\gamma$ functional withheld. The soft boost and triple-overlap models do not produce IR-subtracted spectral functionals suitable for checking this corridor. The audited floor is an external matching condition.

## Verification

- Task-0 commit `dfe99f379757c24d5d6d53c3d3fdbfcd8da3f4b3`. The frozen files have a zero-byte diff and identical per-file SHA-256 values. The baseline is `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` and every quarantine ancestry test returned 1. [Provenance and evidence](results.json)
- Lean 4.36.0, pure `Init`, nine theorems and eight rejected live statement mutations. The kernel checks the scaled scalar implications, Bell acceptance inequality and entropy-potential algebra. The exact angular and fusion evaluations, Arb enclosures and analytical stability arguments supply the mathematical premises. [Verification results](results.json)
- The warning-as-error suite passes. Deterministic replay and SHA-256 parity cover the complete artifact directory, including three Arial-only PDF figures and their 300 dpi PNGs. Local single-threaded CPU at `nice -n 19` throughout the numerical and verification work. Remote spend `$0` and zero tracked cloud runs. [Figure audit](figure_audit.json) · [File hashes](sha256.json)
- `fabricated_proxy_spectrum_used = false`. Link 1 full pass false, Link 3 full pass false, Link 4 day-0 pass false, and Gate 5 `OPEN`. The finite constructions leave the continuum interpretation, gravitational dynamics, physical LIV and a microscopic cardinality evolution law open. [Gate verdict](verdict.json)
