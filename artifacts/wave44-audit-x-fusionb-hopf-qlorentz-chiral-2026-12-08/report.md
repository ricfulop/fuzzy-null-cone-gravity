# Wave 44 independent audit of Fusion B

## Verdict

**AMENDED.** The finite-model Hopf closure, fixed-weight infrared scaling, original sewing results, thermal trace bound and spectral no-go reproduce independently. Three qualifications affect the audit.

- The stated reversal sign applies to the tested link modules with zero or one through-line. Extending it unchanged to the spin-one outgoing sector of `gff` gives a negative direction. The one-dimensional form has exact norm $-[5]_q/[3]_q$ in the inherited convention. An additional outgoing sign gives $+[5]_q/[3]_q$ in this example.
- The prior report has the direction of spectral interlacing reversed in its prose. The implemented sign and the pole count are correct. The gap function increases from $-\infty$ to $+\infty$.
- On the pinned merged tree, the prior byte-reproduction check differed in three JSON files and eight figure files. Live Lean matched its archived result byte for byte. The published pytest suite passed all 51 tests at the authored commit and passed 50 of 51 on the merged tree. The failure was the authored-branch scope assertion, which reads the full diff since the earlier baseline and encounters a sibling lane.

The pinned reducer classifies an independently reproducible qualification or replay mismatch as `AMENDED` when the central claims hold in their declared scope. [Frozen gate](design_gate.json) · [Reducer](verdict.py) · [Verdict](evidence/verdict.json)

## Custody and live replay

The audit started from `9a62ab4147278e8bb5a6a19fb6c58462354e852f`. Its Task-0 commit is `7e73c59fe9e6e1ab79514e9f1b9cd7f115972f38`. The target final commit `cc7ae4d936ea8b744a51c3aca55743b2ed8f1317` is a direct child of `4de67bcbf5b4270e329fe3649d4c89f56d94ad34`. All four frozen files were compared byte for byte. The 39 target files matched both the authored tree and its 39 mirrored files. All three quarantine checks returned exit code 1 for the baseline and audit HEAD. [Custody](evidence/custody.json)

The followed-up Stage 2 replay found 22 differing floating-point fields, all chain minimum relative eigenvalues. The largest absolute change was $5.76\times10^{-17}$. The W43 summary and verdict JSON files also had byte differences. The eight figure files differed in the byte comparison, whose output alone does not identify the cause of those differences. Standalone Lean 4.36.0 reported 35 theorems, zero warnings and all 27 mutations rejected. The system Python had a SciPy loader failure, so the successful stage executions used isolated Python 3.12 and the recorded package versions. [Live byte comparison](evidence/target_reproduce.txt) · [Replay results and numerical diff](evidence/target_replay.json) · [Package versions](requirements.txt)

## B1. Hopf algebra and controls

Write $p=\lfloor A/4\rfloor+2$, $q=\exp(i\pi/p)$ and $[x]_q=\sin(\pi x/p)/\sin(\pi/p)$. For $D_\kappa^+$, put $J_0|n\rangle=(\kappa+n)|n\rangle$ and set the squared raising amplitude to $[n+1]_q[2\kappa+n]_q$. The first excluded raising edge has $2\kappa+n=p$ and vanishes. The $D^-_\kappa$ convention reverses weights and interchanges the raising and lowering ladders. We used $\kappa=2$ for $g$ and $\kappa=1/2$ for $f$. The latter has positive helicity in the chiral product. The ordered coproduct adds the weights and uses $\Delta J_\pm=J_\pm\otimes q^{J_0}+q^{-J_0}\otimes J_\pm$. Mixed raising and lowering terms in the commutator cancel by the weight relations. The remaining diagonal sum telescopes to $-[2\sum_iJ_{0,i}]_q$. Coassociativity uses the group-like law for $q^{J_0}$, so the phase multiplying the action on factor $i$ is $q^{\sum_{j>i}m_j-\sum_{j<i}m_j}$ in each parenthesization. [Independent implementation](hopf.py)

The triangular $R$ action is the ordered $q$-exponential in $q^{J_0}J_+$ and $-J_-q^{-J_0}$ times $q^{2J_0\otimes J_0}$. The coefficient ratio is $q^{n-1}(q-q^{-1})/[n]_q$. Nilpotence stops the product before a root-of-unity denominator. On `gg`, `gf` and `ff` at $p=7,8,9,10,12,16$, the maximum absolute entrywise closure and intertwining residuals were $2.14\times10^{-14}$ and $2.30\times10^{-11}$. The first is an absolute matrix-entry metric. The prior replay quotes differently normalized errors. The lowest `ff` braid acts by $q^{1/2}$ in this ordering. Its inverse acts by $q^{-1/2}$. Both tend to $+1$, while fermionic exchange has sign $-1$. Fermionic grading supplies that sign independently of the ribbon phase. [Pair and braid evidence](evidence/hopf.json)

We also rebuilt the primitive action of the same helicity factors and the primitive W42 2B $q$-Gel'fand–Naimark action. The latter uses classical rotation ladders and nearest-shell boost coefficients from $[j-k_0]_q[j+k_0]_q$. Both controls have order-one residuals against the Hopf commutator on full small-$p$ products. At $A=65536$, the $M=5$ probe defect is $8.27059\times10^{-7}$ for the primitive helicity product and $1.17626\times10^{-6}$ for the 2B control. [Control construction and results](hopf.py) · [Numerical control evidence](evidence/hopf.json)

For $D=[K_x,K_y]+iJ_0$, the absolute defect on total weight $M$ is $|M-[2M]_q/2|$. At fixed $M$ its leading term is $|M(4M^2-1)|\pi^2/(6p^2)$. A separate 50-digit sparse action calculates the defect without using that closed form. At $A=65536$, the $M=5$ two-graviton probe gives $3.0325482\times10^{-6}$, the $M=4$ IR pair gives $1.5438428\times10^{-6}$ and $M=5/2$ for `gf` gives $3.6758165\times10^{-7}$. The negative-helicity graviton pair gives the same probe norm. The fixed-weight expansion is nonuniform. At the admissible tensor weight $M=p/2$ on the same ladder, the defect is $M$, reaching $8193$. [Independent defect ladder](evidence/hopf.json)

The full product obstruction follows by counting pairs of occupations at $M^*=\lfloor p/2\rfloor+1$. At the largest rung the adjacent multiplicities are 8191 and 8190. Since $J_-$ lowers $M$, rank-nullity gives a nonzero lowest vector $v$ and invariance of a Hermitian form would require $\|J_+v\|^2=[2M^*]_q\|v\|^2$. The factor is negative. This excludes a positive-definite invariant form on the full pair under $J_-=J_+^\dagger$. The standalone unitary $D_M$ blocks used in the thermal calculation stay in the window $2M<p$, with positive ladder factors before the first zero. [Obstruction counts](evidence/hopf.json)

### Adversarial triples, chains and compression

All operator residuals below are absolute maximum entries over $p=7,8,9$. The reported slopes fit the final four of ten deterministic area points. There is no sampling uncertainty.

| Word | Largest associator residual | Largest closure residual | Top fixed-weight defect | Area slope |
| --- | ---: | ---: | ---: | ---: |
| `ggg` | $1.15\times10^{-15}$ | $6.19\times10^{-15}$ | $5.2564\times10^{-6}$ | −1.999183 |
| `ggf` | $1.94\times10^{-15}$ | $7.00\times10^{-15}$ | $2.2055\times10^{-6}$ | −1.999186 |
| `gff` | $2.05\times10^{-15}$ | $8.00\times10^{-15}$ | $6.4327\times10^{-7}$ | −1.999189 |
| `fgfgf` | $4.45\times10^{-15}$ | $1.97\times10^{-14}$ | $4.0434\times10^{-6}$ | −1.999184 |
| `gfgfg` | $3.88\times10^{-15}$ | $1.59\times10^{-14}$ | $8.3625\times10^{-6}$ | −1.999180 |

The three-particle Yang–Baxter residual reached $6.01\times10^{-12}$ on `gff`. Adjacent Koszul swaps agreed with direct inversion counting for all triplet and five-particle permutations tested. The two parenthesizations for each triplet and 14 for each length-five word agree when the block crossing sign is $(-1)^{ab}$ for blocks with $a,b$ fermionic factors. Its associativity is the integer identity $ab+(a+b)c=a(b+c)+bc$. A cut that drops the cross-block sign gives the wrong reversal on two odd blocks. A hard compression to the lowest three states of $D_2^+$ at $p=34$ leaves a closure residual of $16.9220$ at its upper edge. The genuine root-of-unity endpoint leaves $3.91\times10^{-14}$. [Tensor data](evidence/hopf.json) · [Sewing and sign data](evidence/sewing.json)

### Sewing, charged boundary and entropy

Link states were enumerated as partial Dyck matchings. Gluing connects the two matchings, and each cycle contributes $\delta=[2]_q$. In the negative-loop convention, replace $\delta$ by $-\delta$. On the original zero- or one-through-line standard modules, the reversal sign converts the negative-loop Gram to a diagonal sign congruence of the positive-loop Gram. The independent calculation gives 625 ungraded ghosts and 101 ungraded mixed ghosts on each area rung, zero graded ghosts, and a worst graded chain relative eigenvalue of $-2.67\times10^{-16}$. Odd mixed words in these same through-line sectors gave zero ghosts at the frozen $-10^{-12}$ relative threshold, including small-$p$ near-null directions. The `gff` singlet after the spin-two projector is zero-dimensional. Its charged channel supplies the non-vacuous test below. [Gram construction](sewing.py) · [Sewing evidence](evidence/sewing.json)

With two outgoing through-lines, the standard module sets any same-side connection of two through-lines to zero. In the `gff` word, projecting the four $g$ strands by $P_4$ leaves rank one in this channel. The projected basis diagram has squared norm $(\delta^4-3\delta^2+1)/(\delta^2-1)=[5]_q/[3]_q$. This is even in $\delta$ and positive for $p>5$. Reversing just the two incoming odd strands multiplies it by $-1$, yielding a ghost. The additional outgoing sign $-1$ restores the positive form for this charged channel. This is a boundary-convention amendment and an exact counterexample to an unqualified extension of the incoming reversal formula. The computation does not determine the outgoing pivotal or grading convention for arbitrary charges. [Symbolic projection](sewing.py) · [Rank-one example at four levels](evidence/sewing.json)

The area calculation diagonalizes the adjacency matrix of the finite $SU(2)_k$ path graph in the sine basis. The independent entropy adds $48N_{\rm cell}\log 2-\log 2$ for even total fermion parity and the log dimension of the declared physical two-graviton blocks. The local exponent is $0.9956376919$. Exact integer reflection counts verify the declared bipartition and three-part endpoint gluings through $A=4096$. In the fermion count, $r$ parts with $N_i>0$ modes have $2^{r-1}$ even-total parity assignments, multiplied by $\prod_i2^{N_i-1}$ states per assignment. [Area evidence](evidence/area.json)

### Theorem A

For stationarity $[\rho,X]=0$ and $[L,X]=iY$, cyclicity gives $\operatorname{Tr}(\rho LD)=i\operatorname{Tr}(\rho(Y^2+L^2))$. For Hermitian $X,Y,L$ in the evaluated blocks, Cauchy–Schwarz gives $\|D\|_\rho\ge\|L\|_\rho$. In ground-shifted energy bases the computation factorizes the primitive product Gibbs states and independently tests matrix-unit detailed balance at inverse temperature $2\pi$. Across the 43 rungs the largest identity, stationarity and KMS residuals were $7.79\times10^{-16}$, $1.00\times10^{-15}$ and $7.77\times10^{-16}$. The minimum $\|D\|_\rho-\|L\|_\rho$ was $0.208499$. The Hopf lowest-weight blocks satisfy the helicity floor. The empty `gg` sector at $p=8$ contributes no rung. [Thermal implementation](thermal.py) · [All thermal rungs](evidence/thermal.json)

## B2. Rational spectral amplitude

Define $t_n=4\mu^2[n]_q^2$, $1\le n\le\lfloor(p-1)/2\rfloor$, and $w_n=c(t_n-t_{n-1})$, $c=73/(480\pi^2)$. For the task map, set $t_{n_{\max}}=1/k$. For the horizon diagnostic, set $4\mu^2=16\pi/A$. The lattice weights are positive and telescope. The literal $F(s)=\sum_n w_n/(t_n-s)-1/s$ includes a mass-one atom at $t_0=0$. On each gap its derivative is $\sum_{j=0}^{n_{\max}}w_j/(t_j-s)^2>0$ and the limits are $-\infty$ at the left edge and $+\infty$ at the right edge. Outside the support it has fixed real sign. For $s=x+iy$ its imaginary part is $y\sum_jw_j/|t_j-s|^2$, excluding every nonreal zero. The thresholds are poles of $F$ and zeros of $G=-1/(s^2F)$.

The shifted numerical solve found one simple zero per gap, from 16 to 8192. Each massive residue equals $-1/(z^2F'(z))<0$. As $|s|\to\infty$, $G(s)\sim1/(Ws)$ with $W=1+ct_{n_{\max}}$. The massless residue is one, so the exact massive sum is $1/W-1$. The computed sums agreed to $1.09\times10^{-19}$ absolute or better. The $A=65536$ massive sum is $-9.4050591\times10^{-7}$ and its IR log-slope ratio is $0.983454$. The Pick identity provides a global argument. The separate 160-bit outward-rounded Arb calculations enclose all sides of four rectangles per area and certify fixed half-plane signs, hence zero winding on the two displaced nonreal contours and both legacy boxes. The legacy boxes also miss the real ghost interval. [Spectral calculation](spectral.py) · [All gap and contour results](evidence/spectral.json)

In the sign-reversed Källén–Lehmann diagnostic the Euclidean inverse factor is $E(-x)=1-\sum_nw_nx/(t_n+x)$. It strictly decreases from one to $1-W'$, $W'=ct_{n_{\max}}$. The numerical masses are $0.7047304$ at $A=128$ and $1.3333481$ at $A=256$. Arb certifies their positions below and above unity. The first positive $x$ in the tested ladder is $123.2442$, with negative residue $-4.30539$. The bound extends to any real $A\ge256$ in the stated map. Since $A<4(p-1)$ and $[n_{\max}]_q^2\ge\cot^2(\pi/p)\ge p^2/\pi^2-1$, the inequalities $\pi<4$, $\pi^2<10$ and $p\ge66$ give $W'>73p/4800>1$. [Horizon-map evidence](evidence/spectral.json)

## Verification and reproduction

The independent Pure-Init Lean 4.36.0 file proves the discrete algebraic identities and sign implications. It has 12 theorems, zero warnings, zero placeholder proofs and 10 of 10 targeted mutations rejected. Its claims about the trigonometric spectrum and numerical matrices are checked by the separate Python calculations. The independent pytest suite passed all 27 tests with warnings treated as errors. The verification uses single-thread local CPU and Lean `-j1`. [Lean source](lean/Audit.lean) · [Mutation outcomes](evidence/lean.json)

From the audit directory in the repository, with the pinned Lean toolchain installed and Arial available:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 ELAN_OFFLINE=1
uv run --no-project --isolated --python 3.12 --with-requirements requirements.txt \
  python -B -W error reproduce.py --check
uv run --no-project --isolated --python 3.12 --with-requirements requirements.txt \
  python -B -m pytest -p no:cacheprovider -W error -q
```

`reproduce.py --check` recomputes the independent evidence and both figure files and compares bytes against the committed outputs. It consumes the pinned W43 live replay record. The separate W43 commands were its own `python -B -W error reproduce.py --check`, `python -B -m pytest -p no:cacheprovider -W error -q`, and `python -B -W error lean_verify.py` with its output directories redirected to the audit tree. The authored pytest replay used the clean W43-final checkout, and the merged replay used the W44 checkout. [Reproducer](reproduce.py) · [Prior replay record](evidence/target_replay.json)

![Triple scaling and spectral residue diagnostics](figures/scaling.png)

**Figure.** (a) Fixed lowest weights approach the inverse-square law. The dashed sequence tracks $M=p/2$ in `ggg`. (b) The literal massive residue magnitude decreases with area. The horizon-map spectral mass in the sign-reversed diagnostic crosses unity. Points are deterministic evaluations. [Arial vector PDF](figures/scaling.pdf)

The audit concerns a specified $\mathfrak{so}(2,1)$ Hopf subalgebra, finite link-state models and a rational spectral ansatz. The spectral sign and boundary amendment are specific to these constructions. No inference identifies either paper's regulator with the other regulator or with $k$, or establishes a consistent four-dimensional chiral-gravity theory.
