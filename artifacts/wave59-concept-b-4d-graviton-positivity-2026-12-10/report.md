# Wave 59 Track 3 | 4D graviton positivity and the two-graviton cut

**Verdict: `CONCEPT_B_PARTIALLY_CONSTRAINED`.** A continuous Schwarzschild black disc by itself cannot reproduce the tree graviton pole. The calculation leaves open a purely 4D completion with additional large-impact-parameter scattering, including an eikonal sector. It establishes a regulated pure Einstein cut and shows why the cut leaves the Wave 58 subtraction undetermined. [Frozen criteria](design_gate.json) · [Evidence and verdict](results/evidence.json)

## B1 | Smeared pole and crossing diagnostic

Set $M=1$ and normalize the tree pole coefficient to $8\pi G_N M^2=1$. With (r=p/(0.6M)), use three normalized smearings $r^{3+2k}(1-r)^4\,dr$ for $k=0,1,2$, extended by zero beyond the support. They integrate (p^{-2}), $\log p^2$, and $p^{-2}\log p^2$ at the external endpoint. The $1/p^2$ moments are (25.925926,12.5,8.730159). This estimate does not regulate the internal soft loop momentum. The implementation uses the two diagonal MHV absorptive kernels $d^J_{00}=P_J(x)$ and $d^J_{44}=(1-p^2/m^2)^4P^{(0,8)}_{J-4}(x)$, with $x=1-2p^2/m^2$. The first runs over even $J$, the second over all $J\ge4$. It includes the first forward MHV crossing null from (2.43b). The off-diagonal helicity matrix and the full null hierarchy remain open. [Primary graviton sum rules](https://www.alphaxiv.org/abs/2201.06602) · [Crossing-symmetric helicity construction](https://www.alphaxiv.org/abs/2506.09884)

The dual uses (7,216) finite columns over 82 masses through (160M) and $J\le60$. The finite-grid $g_4$ interval is $[0.575876,65.242869]$. Moving the cap from (16M) to (64M) to (160M) changes its lower endpoint $0.576401\to0.575889\to0.575876$. Off-grid checks with spin through 121, mass through $10^4 M$ and additional impact parameters give signed minimum slacks of (-0.04310) and (-0.53797). Against the 321 explicit fixed-$b=2J/m$ Bessel columns the upper problem is infeasible. The tiny positive sampled lower result is below its slack accuracy. Finite and Bessel kernel evaluations cross-check with 55-digit arithmetic to $2.25\times10^{-14}$ and $1.83\times10^{-14}$ absolute, respectively. [Numerics](results/b1.json)

The all-$b$ issue has an analytic explanation in this basis. At fixed $J$, the scaled B2 column tends to 2 as $m\to\infty$, while the forward crossing null and $g_4$ columns vanish. For $m,J\to\infty$ at fixed $2J/m=b$, the Jacobi Mehler-Heine limit gives $2J_0(bp)$ in both channels. The null multiplier again drops out $(J^4/m^8\to0)$, as does the objective. The remaining smearing defines a compact radial function $F(p)=f(p)/p=O(p^2)$ in two dimensions. Its radial Fourier transform is integrable in $b\,db$ because two radial Laplacians have integrable coefficients, and (F(0)=0). A globally one-signed transform must therefore vanish by inversion. The pole-smearing combination is zero. The null-only lower certificate can return zero, with multiplier $-1/4$ and a minimum negative null numerator of (-4) in the crossed channel. No finite upper certificate exists in this dual basis since the $J=0$ null vanishes and its $g_4$ column is positive. This explains why mass-cutoff stability alone would give the wrong answer. [Impact-parameter tail and graviton pole](https://www.alphaxiv.org/abs/2410.21499)

| Benchmark | Controlled result |
| --- | --- |
| Virasoro-Shapiro | $g_4=2\zeta(3)=2.404113806319$ and $M^2g_5/g_4=0$ for first pole at (M). The ratio lies strictly inside the exact tree-level forward band $[-1,1]$ with slack 1 on each side. The global smeared two-sided island is uncertified. |
| Negative tree $R^4$ coefficient | The normalized $g_4=-1$ probe violates the named forward MHV positivity sum rule by 1. Here $g_4$ is the coefficient called $g_2$ in the task's $R^4$ shorthand. The check uses the tree-level positive spectral moment, so it does not assert the same exclusion for arbitrarily small negative coefficients at finite loop order. |
| $J\le2$ | The required ratio of the first two smeared pole moments is $56/27=2.074074074074$. The maximum with any positive measure on $J=0,2, m\ge M$ is $2496054/1761577=1.416942886970$, a deficit of (0.657131187104). Positivity of exact Bernstein coefficients certifies the $J=2$ ratio is increasing in $M^2/m^2$ and its denominator is positive. The $J=0$ maximum is smaller. The first null alone vanishes for these spins. Pole matching therefore fails even before additional null constraints. |

The exact tree-level ratio bound follows directly from the signed (m^{-10}) spectral moment and the unsigned (m^{-8}) moment. This explains why it is independent of the approximate B2 LP. [Tree graviton forward sum rules and loop caveat](https://www.alphaxiv.org/abs/2201.06602)

## B2 | Broad absorption and Wave 58 continuation

The black-disc control has $\operatorname{Im}a_J=1/2$ inside $b\le 2G_N\sqrt{s}$, with a smooth convex average of thresholds $(h+\Gamma x)^2$. The measure in $x\in(0,1)$ is proportional to the Wave 58 Friedrichs bump $\exp[-1/(4x(1-x))]$. No isolated poles occur in this model. At large $b$ its dimensionless dispersive energy moment is $H(b)=4G_N^2/b^2$, since the lowest energy contributing at that impact parameter is $s=b^2/(4G_N^2)$. The Hankel transform of this large-$b$ profile has a logarithm at $p=0$. The tree $1/p^2$ has a different leading singularity. The result extends to the contribution bounded by such a saturated disc, with any onset, through the large-$b$ energy-moment bound. A compact low-spin supplement with finite pole moments cannot replace the missing large-$b$ contribution. Classical eikonal scattering at larger $b$ lies outside this support hypothesis. The forward tree null moment of the literal black-disc partial-wave model is also UV divergent: angular multiplicity times the $J^4$ null numerator grows as $J_{\max}^6\propto s^6$, so the normalized forward null contains a logarithmic $ds/s$ tail. [Black-disc and eikonal mechanisms](https://www.alphaxiv.org/abs/2410.21499)

On the grid $\Gamma/M=0.1,0.2,\ldots,1.0$ and $h/M=1,1.25,1.5,2,3,4$, all 60 controls fail to generate the pole by themselves. The first smeared moment recovers 0.5940% to 0.8781% in the Bessel disc model, whose forward recovery fraction tends to zero. Here $h$ is the imposed absorptive onset, and the geometry supplies an additional angular threshold; this grid does not give an independent spin-4 mass bound. The $W=411$ calibration rescales the species mass by $\sqrt{292/411}$ and the minimum cell area and entropy by $411/292$, relative to $W=292$. A species count alone does not specify a graviton absorption matrix element or unsaturate a black disc. (W) enters this calibration, while the reported dimensionless shape scan holds $G_N M^2$ fixed. The allowed region for the disc-only pole requirement is empty throughout the scanned rectangle and analytically for every finite positive onset and width in this support class. A full Concept B allowed island has no determined width or spin-4 threshold. [Model outputs](results/b2.json) · [Disc plot](figures/01_black_disc_pole_fraction.pdf)

The original Wave 58 continuum is a separate control: a smooth mass average of Virasoro-Shapiro residues. With `v=s/n` and `e=q^2/v`, its MHV absorptive residue includes the square of `prod$1-e/k, k=1..n-1$`. This polynomial continues beyond the physical angular range. For $q^2/M^2=1.5$ at $s/M^2=1.1,1.25,1.4$, the first-pole contributions are (0.205383,2.436698,5.149461), respectively. The implementation includes them. Those points are outside the positive angular support of B1. The physical (d_{00}) projection uses only physical angles. Raw $a_0^{00}=0.791168$ and (1.396156) at $s/M^2=128,256$, respectively, before any physical matching factor or unitarization. The resulting continuum demonstrates the distinction between a pole-free physical-axis density descended from tree string residues and a normalized black-hole completion.

The heavy curvature arc matches the $\nu^2$ derivative of Wave 58's dispersive term. The following uses its raw normalization and fixed transfer, with $q^2/M^2=10^{-4},0.01,0.09,0.36$ plus the B1 smearing. For large $s$ the gamma ratio gives (n^{-e}), and the Riemann sum gives a leading tail
`integral dv rho(v) rgamma(1-e)^2 $S/v$^(-2e) / q^2`.
This is a large-$S$ estimate with its power displayed explicitly. It is nonuniform as $q\to0$: the fixed-transfer scale of the tail is $1/q^2$ and its power tends to zero. For the first chosen smearing the leading endpoint tail decays as $1/\log S$. The cutoff plus tail totals shown closely agree, but the finite cutoff alone misses most of the smeared positive arc.

| $S/M^2$ | finite smeared arc | leading remainder | sum |
| ---: | ---: | ---: | ---: |
| 2,500 | 6.899571 | 19.206031 | 26.105601 |
| 6,000 | 7.420266 | 18.685356 | 26.105622 |
| 12,000 | 7.811171 | 18.294458 | 26.105629 |
| 24,000 | 8.184609 | 17.921023 | 26.105632 |

At $q^2/M^2=10^{-4}$, the leading remainder is still (9,988.05) at $S/M^2=24,000$. At $q^2/M^2=0.36$ it is (0.04720). The arc is from the heavy spectrum. It is different from the $\alpha=1000$ eikonal sensitivity. Wave 58's original reported sensitivity was 8.916 at cutoff 2,500. The Track 2A handoff reports 4.086 at 6,000. This track verifies the cutoff mechanism through the raw arc and does not independently reproduce the eikonal sensitivity. [UV scan](results/b2.json)

## B3 | Regulated (s+u) massless Einstein cut

Use the on-shell four-graviton Einstein amplitude of Dunbar and Norridge and the soft logarithm prescription of Delgado, Dobado and Espriu. At positive channel energy $s$, set $t=-p^2, u=-s-t$, where $p/\sqrt{s}\le0.6$, and put $L_x=\log(-x/\mu^2)$ with $L_s=\log(s/\mu^2)-i\pi$. The plus sum uses the physical discontinuity of (A(s,t,u)) and that of (A(u,t,s)) evaluated at the same positive channel energy. It is an angularly smeared pair of cut densities, with no expansion about a real heavy-only strip across the light cuts.

```text
Im_s A(s,t,u) = -8 pi G_N^2 s^3 [L_t/t + L_u/u]
Im_s A(u,t,s) = $u/s$^4 Im_s A(s,t,u)
                + 4 pi G_N^2 u^2 [2 a(u,t,s) log$-t/s$ + b(u,t,s)]
```

The functions (a,b) are the logarithmic coefficients of the nonuniversal pure-graviton remainder. The rational terms have no $s/u$ cut here. A 55-digit evaluation of the complex amplitude verifies the channel extraction; an independent optical $J=0$ projection of the direct channel agrees with the squared Born wave in the symmetric cap. The full amplitude and Born check fix the direct prefactor to $s^3$ when the brackets are written using (t,u), as required by homogeneity. Maximum relative quadrature and continuation discrepancy is $3.46\times10^{-14}$, and the direct $J=0$ identity check is consistent to $4.91\times10^{-52}$. These are pure-Einstein results in the stated IR scheme. No matching to the complete Wave 58 mixed-species observable, including its factorized phase convention, has been established. [One-loop pure graviton amplitude](https://www.alphaxiv.org/abs/hep-th/9408014) · [Soft scale and optical normalization](https://www.alphaxiv.org/abs/2207.06070)

| `mIR/M` | direct $s$ | crossed (u), incl. finite | (s+u) | `c2_min` | `c2_max` |
| ---: | ---: | ---: | ---: | --- | --- |
| (10^{-2}) | 5.851470 | 4.595127 | 10.446597 | no finite bound | no finite bound |
| (10^{-4}) | 15.752206 | 13.081334 | 28.833540 | no finite bound | no finite bound |
| (10^{-6}) | 25.652942 | 21.567542 | 47.220484 | no finite bound | no finite bound |
| (10^{-8}) | 35.553678 | 30.053750 | 65.607427 | no finite bound | no finite bound |

This uses $s=M^2$. The crossed nonuniversal piece is (-0.246160475). The residual logarithmic coefficient is (3.992674044) at $G_N M^2=1/(8\pi)$, equivalently $2521.991253(G_NM^2)^2$. The physical cut at fixed $s$ has no heavy energy cutoff. The measured convergence pertains to angular quadrature and branch extraction; integrating an Einstein one-loop expression beyond its EFT regime would not supply the missing UV matching. [Cut data](results/b3.json) · [Cut plot](figures/02_massless_two_graviton_cut.pdf)

For every cutoff in the table one can shift the real crossing-even subtraction by $\Delta c_2(t)\nu^2$ without changing either cut. Thus the cut-only admissible set in this polynomial direction is $\mathbb R$. Wave 58's $[-1,+1]$ is a sensitivity scan. A subquadratic high-energy condition for the full amplitude and compatible massless subtraction could supply an independent arc/matching equation. The sampled heavy slope bound (1.9391) alone does not impose it on the full amplitude. Neither `c2_uniquely_fixed` nor Wave 58's `massless_2grav_nonfactorized_closed` is promoted.

## Reproduction and custody

Run `python3 -B audit.py --pins` only to refresh the live GET records; offline replay validates those saved pins. The local proof audit compiles 27 parameterized pure-Init theorems and rejects 27 independent statement mutations. The theorems cover exact arithmetic fragments, interval reasoning and a Boolean gate; they do not certify the physical integral or numerical HiGHS output. Counterfactuals F0 to F6 cover removal and restoration of the spin tail samples, finite-spin truncation, the disc-only pole, the nonuniversal crossed term, the polynomial ambiguity, and changing the IR scale. The Task-0 gate carries 40 dynamic schema and verdict tamper checks plus the AST hygiene and verdict tests. [Lean audit](results/lean_audit.json) · [GET records](results/gigalean_pins.json) · [Counterfactuals](results/counterfactuals.json)

Run the following from the lane or its tracked mirror in an intact Git clone. The first command checks artifact hashes, the original Task-0 or squash-merge custody, both owned paths, numerical replay and proofs. The figures are deterministic, with no random sampling. Their vector PDFs embed only Arial, and their PNGs are direct 300 dpi renders.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 reproduce.py --check
pytest -q -W error -p no:cacheprovider tests
```

R1 is the Paper I Galerkin cutoff, R2 the Paper II binary Gaunt projection, R3 the RG momentum, and R4 the cavity representation level. The cut resolution `mIR`, LP column truncations and heavy dispersion cutoff are distinct from all four.
