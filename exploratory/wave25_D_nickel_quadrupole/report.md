# Link 2 matrix quadrupole preflight

**SYNTHETIC-PASS / PHYSICS HOLD.** An isotropic rank-one ensemble gives an exact zero-momentum covariance of $1/12$. Two commuting SU(4) configurations have identical inertia tensors and distinct finite-momentum quadrupoles. These controls establish that the observable can detect geometry beyond the inertia tensor. They also identify a normalization that excludes a massless-pole interpretation when the phase denominator is uniformly bounded away from zero.

| Task | Verdict | Key number |
|---|---|---|
| Test a fixed-plane Euclidean tensor projection | VERIFIED_PASS, exact geometry control and numerical implementation check | 5 projected components |
| Test whether covariance can arise from orientation alone | VERIFIED_PASS, exact fourth moments | $C(0)=1/12$ |
| Separate finite-momentum geometry from identical inertia | VERIFIED_PASS, exact commuting control | $C(p_*)=3456/390625$ |
| Diagnose a scale-limit failure of the normalized correlator | MAJOR, analytic bound | $\lvert C\rvert\leq \epsilon^{-1}+\epsilon^{-2}$ |
| Establish propagating four-dimensional spin-2 physics | OPEN | 0 IKKT samples |

Severity tally is 0 CRITICAL, 1 MAJOR, 0 MINOR, 3 VERIFIED_PASS and 1 OPEN. The design was frozen at commit `c048d1d16fe354972499f5d9f83071572c57564a` before evaluation. The first evaluation returned HOLD because two predicted fractions omitted a factor of 3. The correction at `52739e0b0ebfd7dc8516fadc80cd1acd50153dda` followed the first result and preceded the replay. An independent rational calculation verifies the corrected values. The fixtures, estimands, implementation and tolerance were held fixed and the original HOLD reproduces. [First evaluation](first_evaluation.json) · [Design gate](design_gate.json) · [Handoff](handoff.json) · [Reproduction script](reproduce.py)

## Fixed-plane observable

Use ten traceless Hermitian matrices $A_0,\ldots,A_9$, $R^2=N^{-1}\sum_\mu\operatorname{Tr}(A_\mu^2)>0$, and $X_\mu=A_\mu/R$. Use a fixed Euclidean four-plane with axes 0–3, real dimensionless momentum $p$ on axis 3, and transverse labels $a,b\in\{0,1,2\}$. Set

$$W_{ab}(p)=\frac{1}{2N}\operatorname{Tr}\left(e^{ipX_3}\{X_a,X_b\}\right),\qquad
Q_{ab}(p)=W_{ab}(p)-\frac{\delta_{ab}}{3}\sum_c W_{cc}(p).$$

The matrix trace makes the insertion invariant under common SU(N) conjugation. Hermiticity and cyclicity give $Q(-p)=Q(p)^\dagger$. The trace subtraction gives the five-component symmetric traceless representation of the Euclidean little group within the chosen plane. Its five components are representation data. The emergence test would have to explain the Lorentzian helicity content independently.

For phase $w$ of unit modulus and $z=\mathbb E_{|\mathrm{Pf}|}w$, use $\langle f\rangle_w=\mathbb E_{|\mathrm{Pf}|}(wf)/z$. Use the same weights for the two means and the paired term:

$$C(p)=\langle \operatorname{tr}[Q(-p)Q(p)]\rangle_w-
\operatorname{tr}[\langle Q(-p)\rangle_w\langle Q(p)\rangle_w].$$

Here lowercase $\operatorname{tr}$ acts on transverse indices. With complex weights, conjugating the mean at $p$ changes the weight in the $-p$ mean. The synthetic suite checks this using two phases, $1$ and $i$. The geometry insertion uses one chosen ordering. In Kitazawa's low-energy IIB vertex construction the graviton couples via a Wilson-line operator involving commutators and fermions. A spectrum or Ward identity calculated with that source requires separate derivation. [Kitazawa, equation (3.21)](https://www.alphaxiv.org/pdf/hep-th/0201218v2?page=12)

## Exact controls

For $X_\mu=n_\mu D$ with $n$ a unit vector in ten dimensions and $\operatorname{Tr}(D^2)/N=1$, $Q(0)=vv^T-|v|^2 I_3/3$ where $v=(n_0,n_1,n_2)$. Uniform orientation gives zero mean and

$$\mathbb E\,\|Q(0)\|_F^2=\frac23\mathbb E\,|v|^4
=\frac23\frac{3(3+2)}{10(10+2)}=\frac1{12}.$$

The synthetic quadrature uses an axis mixture of weight $1/6$ and a sign-vector mixture of weight $5/6$. These weights reproduce $\mathbb E n_a^4=3/120$, $\mathbb E n_a^2n_b^2=1/120$ for $a\ne b$, and the needed odd moments vanish. The code uses 10 axes and 8 sign assignments for the three coordinates that enter the projection. The control ensemble has rank-one geometries throughout.

For the paired control, both configurations have direction $(3/5,0,0,4/5,0,\ldots,0)$ and $R^2=25/2$. The spectra are $(-5,0,0,5)$ and $(-4,-3,3,4)$. Their identical normalized inertia tensors give $\|Q(0)\|_F^2=54/625$. At $p_*=5\pi\sqrt{25/2}/8$, the phase for an eigenvalue $\lambda$ of the unnormalized diagonal matrix is $e^{i\pi\lambda/2}$. The weighted spectral coefficient is 0 for the first spectrum and $16/25$ for the second, giving squared norms 0 and $(16/25)^2(54/625)=13824/390625$. With equal synthetic probability, the covariance is one quarter of the squared difference, $3456/390625$. These matrices commute and carry no fluctuations from an IKKT ensemble.

## Limit guard and handoff to the phase study

For real $p$, $e^{ipX_3}$ is unitary. Matrix Cauchy–Schwarz gives $|W_{ab}|\leq\sqrt{t_at_b}$ for $t_a=N^{-1}\operatorname{Tr}(X_a^2)$. The symmetric traceless projection is orthogonal in Frobenius norm, so $\|Q\|_F\leq\sum_{a=0}^2 t_a\leq 1$. The triangle and Cauchy–Schwarz inequalities now give $|C|\leq |z|^{-1}+|z|^{-2}$. If $|z|\geq\epsilon>0$ uniformly in $N$, then any sequence $p_N\to0$ obeys $p_N^2 C_N(p_N)\to0$ at fixed operator normalization. This implication neither supplies such an $\epsilon$ nor excludes a different, physically matched operator with $N$-dependent renormalization or physical momentum.

The inertia tensor $N^{-1}\operatorname{Tr}(A_\mu A_\nu)$ is a Gram matrix in a real vector space of dimension $N^2-1$. SU(2) has rank at most 3 and can only serve as an implementation check for four extended directions. For SU(3) and up, report source, plane and extent diagnostics alongside this covariance. A plane picked after inspecting the same sample requires a separately calibrated selection procedure.

After the independent massless reweighting audit, a downstream pilot can evaluate the fixed-plane $p,-p$ numerator and common denominator on synchronized Markov-chain blocks, propagate both products of means under the same block resampling, and retain the real and imaginary estimates. Report phase signal-to-noise, between-start variation and radial-tail sensitivity. For a physical continuation, first derive a source including its fermionic insertions under the full-phase measure, fix an $N$-matched physical length and source normalization, and test the longitudinal Ward relation on the unprojected correlator with its derived contact terms. A held-out momentum and size comparison must distinguish the candidate pole from regular and finite-size alternatives. A kinematically transverse projection alone cannot perform that test. Background-based propagation is a different inference, since it studies fluctuations around a selected matrix background. [Steinacker, pp. 3–4](https://www.alphaxiv.org/pdf/2609.08955v2?page=3)

## Reproduction

Run `python3 reproduce.py` from this folder and compare the JSON output with the frozen handoff. Run `PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v` for independent exact predictions, matrix checks, a changed-insertion test and every-field handoff tamper tests. The synthetic verdict is reachable with the two fixture families. The physics HOLD does not have a promotion rule in this unit. No figures or formal proof files are required for these controls.

## Honest Open Limits

Link 2 gains a controlled measurement protocol and two analytic fixture families. No massless IKKT configurations were loaded or sampled. The phase-denominator bound has an explicit uniformity hypothesis. A physically matched graviton source, an unprojected Ward test, continuum and Lorentzian limits, and dynamical spacetime emergence remain open. There were zero tracked jobs and zero remote spend.
