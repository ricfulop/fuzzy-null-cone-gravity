# Wave 45 cross-family audit of W44-SCATTER

**Frozen verdict — REFUTED.** W44's executable replays byte for byte. Its S2 evaluator undercounts the discontinuity of the stated smeared Gamma-function amplitude and leaves a simple pole in the purportedly subtracted principal-value integrand. At level 2 and $z=1/2$, the exact coefficient is $3/32$ and the code uses $3/64$. The S1 gap-ghost obstruction and the optical bounds reproduce independently.

## Custody and verification

The audit branch is **research/wave45-audit-x-scatter-gap-ghost-and-spin2-2026-12-08**. It starts at **3241bf0a5cd758179e5495d98673a57e67ecb6e3** and freezes the verdict rules at **0d1b6f6d3e56fbc060a03d29aa56ad892b142e7d**, before any live replay or probe. All three quarantined ancestry checks returned exit code 1. The W44 freeze and delivery have a zero-byte diff across all three frozen files. All 27 W44 files match both the original Git blobs and their mirror. W43's gate source matches its pinned delivery, and AMD-01 was accepted as PATCH_VERIFIED. See [custody](results/custody.json) and the [frozen rules](design_gate.json).

W44's unchanged replay ran at 37538aae in an isolated checkout on its original branch and reproduced all four reference outputs byte for byte. Standalone pytest passed 19 tests with warnings treated as errors. Standalone Lean 4.36.0 proved 43 theorems and rejected all 26 mutations, with zero warnings and zero sorry. The independent pytest suite passed 15 tests. The new certificate covers 16 algebraic theorems and rejects all 15 tested mutations. The independent numerical checks use only local single-threaded CPU and import no W44 Python. See the [W44 replay](results/w44_live.json) and [independent verification](results/verification.json).

## S1 and the optical bounds

Write $\Pi(s)=\sum_n w_n/(t_n-s)$ and $G(s)=1/[s(1-s\Pi(s))]$. Then $(1-s\Pi)(G-1/s)=\Pi$. The function $s\Pi(s)$ crosses 1 once in each positive gap because its derivative is $\sum_n w_nt_n/(t_n-s)^2>0$, and it runs from 0 to infinity in the first gap and from minus to plus infinity in subsequent gaps. Each resulting $G$ residue is negative. The rational partial-fraction decomposition has no polynomial term because $G(s)\to0$ at infinity. Expanding it in $|s|<z_1$ gives
$$G(s)-\frac1s=\sum_{m\ge1}M_m s^{m-1},\qquad M_m=\sum_j |r_j|/z_j^m.$$
For $m\ge2$, the first inverse lattice term bounds $M_m$ below by $c_k t_1^{1-m}$. Uniformly on the half-lattice, $t_n\asymp\Lambda_q^2 n^2/A^2$ and $\Delta t_n=O(\Lambda_q^2 n/A^2)$. The sum of $n^{1-2m}$ converges for $m\ge2$, while the lower-order terms from series division leave the leading power unchanged. The first moment instead grows logarithmically.

| Scale map | Fitted powers of $M_2,M_3,M_4$ | MPS shift at $A=65536$ |
| --- | ---: | ---: |
| Task cutoff | 2.999191, 5.998382, 8.997573 | −101874795.624503 |
| Fixed $M_P$ | 1.999189, 3.998381, 5.997573 | −1669116690846.9143 |
| Fixed $\Lambda_{\rm SMG}$ | 1.999191, 3.998382, 5.997573 | −3046156.054464 |

The independently solved MPS(3,2) moment equations preserve the exact moments $1,221/1980,16/693$ of $1,p^2,p^4$. The $J=2$ polynomial $P_2(1-2\Lambda_q^2p^2/z_j)$ therefore gives an $\epsilon$-independent shift throughout the smearing's domain. The fixed-$\Lambda_{\rm SMG}$ shift, injected into the same two fields as W44's control, yielded REJECT_SINGLE_CHANNEL live with minimum single-channel margin −3045837.690383 and eight failed bounds. See [lattice and gate data](results/algebra.json).

For even $J$, parity gives $d_J=2\int_{-1}^1 (1-P_J(z))/(1-z)\,dz$. The derivative identity $(P_j-P_{j-1})/(z-1)=(P'_j+P'_{j-1})/j$ gives $d_J=4H_J$ by telescoping. Minimizing $\sum_J(a_0-d_J)^2$ gives the exact eleven-spin floor $854293214546389643/4657157311756950=183.4366239658$. Centering the two extreme $d_J$ gives the minimax floor $3117562300468225/60213751101504=51.7749225623$. The two-spin values are $625/18$ and $625/36$. Beyond any finite cutoff, two zero-absorption even spins would both require $a_0=d_J$ despite strictly increasing $d_J$. These optical bounds use W44's convention $S=I+2iF$. See [exact optical results](results/algebra.json).

## Probe 1 — High spin and the shifted IR pole

In this section $s,t,u$ are in units of $M_{\rm UV}^2$. Let $\delta=\mu^2/M_{\rm UV}^2=10^{-12}$ and $a=1+2\delta/s$. The angular factor satisfies
$$\frac{tu}{(t-\delta)(u-\delta)}=1-\frac{a^2-1}{a^2-z^2}.$$
With only level 1 active, its even $J\ge2$ angular average is $-(a^2-1)Q_J(a)/a<0$, since $Q_J(a)>0$ for $a>1$. We evaluated this sign with 192-bit Arb for $J=22,24,\ldots,40$ just above each profile's first threshold. At general finite $s$ each level has a squared polynomial $R_n(z)$ with $R_n(a)>0$. Dividing by $a^2-z^2$ leaves this positive remainder. For $J$ above every active polynomial's degree, orthogonality removes all polynomial terms and every level contributes a strictly negative tree partial wave. [NIST DLMF, Neumann and Heine integrals](https://dlmf.nist.gov/14.12#ii).

The corrected full amplitude retains positive high-spin absorptive eigenvalues in the sampled windows around $n u_{\min}$ for $n=1,\ldots,4$. At $s=25.5$ and $J=40$, the equal-helicity block has respective minima $-1.60379222\times10^{-10}$ and $-1.56084492\times10^{-10}$ for b and c in W44's nonlinear convention $\operatorname{Im}F-F^\dagger F$. On the same numerical $F$, the requested expression $2\operatorname{Im}F-F^\dagger F$ yields $+1.05967018\times10^{-10}$ and $+1.14557042\times10^{-10}$. The latter expression on $2F$ is equivalent in sign to W44's expression on $F$.

Below the light-box threshold $4\delta$, including on both sides of $s=\delta$, absorption vanishes. A nonzero exchange wave violates each nonlinear criterion. At $s=(1+10^{-6})\delta$, each mechanism has a $J=0$ margin near $-7.04\times10^{-29}$. This probe lies below W44's smallest sampled energy of $10^{-8}$. The $J=40$ witness lies beyond W44's claimed spin range. At $s=100.5$ and $J=40$ the reconstructed W44 incomplete-subtraction rule gives negative equal-helicity margins in both conventions. In the question's convention, they are $-2.11451480\times10^{-9}$ and $-1.71382704\times10^{-9}$ for b and c. They agree at the 96 and 192 rule settings despite the wrong discontinuity. Correcting the residue gives positive margins of $2.01280883\times10^{-7}$ and $2.65374710\times10^{-7}$ on these same blocks. See [spin grids and convergence](results/stress.json).

## Probe 2 — Boundary values, Regge growth and sheets

Let $\theta=(1-z)/2$ and $x=s/v$, where $v$ is the integration scale. Gamma recurrence and reflection give
$$\lim_{x\to n}(n-x)V(x,-x\theta,-x(1-\theta))
=\frac{n^2\theta(1-\theta)}{(n-1)!n!}\prod_{k=1}^{n-1}(k-n\theta)^2.$$
The denominator comes from the residue of $\Gamma(1-x)$ and the value of $\Gamma(1+x)$. W44 uses $(n!)^2$. For $n=2,\theta=1/4$, the crossed ratios are $1/2,-3/8$ and the direct-channel pole coefficient is $-1/2$, yielding $3/32$. The shift factors and scale Jacobian are common to both calculations. W44 therefore understates the discontinuity whenever a level $n\ge2$ with nonzero residue is active, and its subtracted principal-value integrand retains a pole. The exact evaluator claim fails independently of quadrature settings. See the [residue control](results/exact_residue.json) and [Gamma recurrence and reflection](https://dlmf.nist.gov/5.5).

The reference PV directly integrates the smooth scale remainder and restores the analytic logarithm, at 55 and 75 decimal digits. At $s=2\pm10^{-7}$ and $z=0.37$, c gives $0.04406413246,0.04406402749$ for $M_{\rm UV}^6\operatorname{Re}f_{hh,{\rm UV}}$. The reconstructed 96-node rule gives $0.02454107419,0.02454096725$. That is 44.3060% and 44.3061% relative error. The largest b discrepancy over four reference points is $3.354\times10^{-6}$. The two reference precisions agree to $5.6\times10^{-31}$ relative or better across all eight points. See [PV checks](results/pv.json).

The stripped common kernel is exactly permutation symmetric. The six-permutation check below the first UV cut gave zero residual at working precision. The $hh$ slopes from $s=40.5$ to $80.5$ at $t=-0.2,-0.5,-0.8$ are $1.73067,1.35412,1.00637$ for b and $1.71955,1.38421,1.11223$ for c. Gamma ratios give an asymptotic power bound $2+2t/v_{\max}<2$, up to logarithms along rays separated from the cuts. The implemented $\beta^2$ term in c has a nonzero $s^2$ Compton coefficient. Its dimensionless spectral kernel satisfies $s S_{\rm UV}(s)\to -2/3$, and its kinematic factor is $s^2(-u)$. The coefficient is $-8\rho S_{\rm UV}(t)/(3(4/15)^2)$ for $\rho=M_{\rm UV}^2/M_P^2$, giving $-1.43159359\times10^{-5}$ at $t=-0.5$. W44's Regge diagnostic samples $hh$ alone. See [crossing and Regge data](results/crossing_and_regge.json) and [Gamma ratio asymptotics](https://dlmf.nist.gov/5.11#iii).

On the $t=u=-s/2$ slice, outward-rounded Arb encloses the full 32-edge contour images. The form factor has zero winding on each contour. The shifted kernel has winding zero around $1\pm0.2i$ and $-1$ around $s=\delta$. The latter is a simple first-sheet regulator pole, with a light-box contribution analytic inside the contour. The scale integral is holomorphic off the real UV cuts because the real integration support is compact and every Gamma integrand is analytic there. In c the Lorentzian density can produce a second-sheet pole via continuation of the discontinuity across the first cut. Its complex pole positions are regular points of the first-sheet integral. At fixed $z=0$ the regulator pole's equal-helicity residue is $4\rho\delta^2\overline V(\delta)/9$. The limit $\delta\to0$ recovers the ordinary tree denominator at fixed nonzero invariants and is nonuniform in the shifted IR region. The massless limit of the light box is outside this check. See [winding certificates](results/winding.json).

![High-spin unitarity margins and near-threshold principal-value errors](figures/stress.png)

**Figure.** The corrected full-amplitude margin crosses zero at higher spins at $s=25.5M_{\rm UV}^{2}$ in W44's convention (a). The spin panel uses a symmetric logarithmic scale around zero. The real-part error in c exceeds the frozen tolerance near the second reference energy (b). These calculations are deterministic. Angular and scale convergence are tabulated separately.

## Probe 3 — Wilson extraction and tree saturation

Taylor matching subtracts the shifted exchange and the light-box piece before taking the massless limit in the analytic contact. The extraction differentiates the Gamma ratio at zero and expands the photon spectral integral. The Compton amplitude determines $\lvert\hat\beta\rvert$ because it contains $\beta^2$. The pure 4D curvature-squared contact is absent from the flat-space amplitude and represented by zero in the gate projection. The $hh$ entry uses the dimensionless $R^4$ contact as W44's proxy. The gate's physical $c_{hh}$ has dimension $M^{-2}M_P^{-2}$, while the $R^4$ coefficient has dimension $M^{-6}M_P^{-2}$. A separate physical matching relation would be required.

| Profile | $\hat g_2$ | $hh$ proxy | $\hat f_2$ | $\hat g_3$ | $\lvert\hat\beta\rvert$ | $\hat c_{R^2}$ | $\hat c_{R^2F^2}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| b | 2 | 0.820083888864 | 0 | 0 | 0 | 0 | 0 |
| c | 2 | 1.210046881194 | 0.4 | 0 | 1 | 0 | 0 |

The symmetric photon spectral term's first correction is proportional to $s+t+u$, making the cubic coefficient zero. The source implements no independent $g_3$ interaction. In the hybrid mixed channel $v_{\rm smear}=D f_{hh,{\rm UV}}$ by definition, so $f_{hh,{\rm UV}}-v_{\rm smear}/D=0$ identically. The configured $g_3=0.5$ and mixed coefficient $0.25$ are therefore gate inputs without matching terms in the actual amplitude. The independently projected inputs score ADMISSIBLE live at both specified masses. The minimum single/coupled margins are $108.1333037/279.9721299$ and $107.1333037/279.9720575$. These scores apply to the stated numerical projection. See [Taylor coefficients and live gate scores](results/wilson.json).

The regulated tree amplitude already violates nonlinear unitarity below its first UV threshold, where $F_0$ is real and nonzero. For the requested $2\operatorname{Im}F_0-|F_0|^2$, there are local onset roots at $s/M_P^2=1.82501378108\times10^{-6}$ for b and $1.55126215620\times10^{-6}$ for c, with sign brackets and quadrature checks. The model has no all-spin unitary band whose endpoint could define a common trans-Planckian ceiling. Whenever a UV level is active at finite energy, the high-spin sign proof in Probe 1 produces a negative tree absorption wave. At $s/M_P^2=1$, $s/M_{\rm UV}^2=59309783296/108241$. Even $J=1095882$ for b and $J=1289274$ for c already exceed their largest active polynomial degrees. This certifies a sign without assigning floating-point values to the exponentially small waves. The result concerns the finite-shift tree and does not extend to the full tree-plus-box model or a resummed amplitude. See [tree saturation brackets](results/ceiling.json).

## Source coordinates and reproduction

- W44's **s2_spin2_photon_scattering.py** lines 317–328 and 405–448 implement the residue and PV subtraction. Lines 449–453 define the smeared form factor identity. Lines 666–674 implement the Compton deformation, line 700 implements the mixed contact, and lines 912–920 sample the $hh$ Regge slope.
- The independent code includes the [S1 and harmonic calculations](algebra.py), [amplitude and partial waves](scattering.py), [residue, PV and contours](analyticity.py), [probe grids and saturation search](probes.py), [Taylor extraction](wilson.py) and [Pure-Init Lean certificate](lean/Audit.lean). The Lean certificate checks the stated algebra and sign implications. The quadrature and the first-sheet argument have separate evidence.
- Run **python -B -W error reproduce.py --check** from the audit lane in the pinned repository with numpy, scipy, mpmath, sympy, python-flint, pytest, matplotlib, Pillow, Lean 4.36.0, Arial and pdffonts. The check rebuilds numerical JSON and figure bytes and compares the mirror. To rerun the original W44 replay, add cvxpy and replace **--check** by **--wave44-live**.

Reference environment for byte comparison was Python 3.12.11 with NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0, SymPy 1.14.0, python-flint 0.9.0, pytest 9.2.0, Matplotlib 3.11.2 and Pillow 13.0.0. The W44 replay additionally used CVXPY 1.9.4.
