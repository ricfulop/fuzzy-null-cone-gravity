# Wave 58 Track 2A independent audit of PR #153

**Audit verdict: AMENDED.** The benchmark kernel, 12 Born amplitudes, infrared lensing values, fixed-transfer heavy spectral slope, and 93 published EWS cases reproduce within their stated numerical scope. The heavy phase needs an explicit UV endpoint and forward prescription. EWS positivity requires a condition on the base generator as well as the dressing. The target's offline replay accepts selected internally consistent receipt changes that erase supporting evidence.

The audit starts at PR #153 squash commit `dcb589b52578da2f167aea38dc118fdf794c2d74`. The freeze is `3912df5822f5c91bd4fbf9b09987c7adcd9df1d7`. All numerical work ran on one local CPU host, with a single thread per numerical library, zero paid spend, and zero remote compute. The only live service calls were read-only HTTPS GETs for theorem index receipts.

## Tree amplitudes and scope of the cuts

The independent gamma-reflection evaluator sorts the pair of arguments and integrates pole-subtracted panels split at their poles. The exchange symmetry residual is exactly zero on the paired input grid. Using the unsorted sine argument raises the residual to $9.695\times10^{-4}$. At $\alpha=\sqrt{10^5}$ the forward transverse-pole relative residual is $3.482\times10^{-10}$. The two $\alpha=1000$ partial-wave deficits are $-238671.85392503583$ and $-238667.08141862045$, for `hh_pp, 2J=0` and `hg_pp, 2J=2`, respectively. The negative values refer to the regulated factorized model's partial-wave optical difference.

For the Born check we used Grassmann-component numerators and color-order denominators, independently contracted covariant gauge currents, fifth-direction scalar polarizations, chiral fermion strings, and direct stress-tensor exchange for the photon-fermion family. The $2\leftrightarrow4$ covariant sheet uses the relabelled invariant and the spinor sheet uses the original KLT denominator order. Channel phases are fixed at the first kinematic point and held for the remaining points. The 12 claims include six ordered crossed reactions and their six annihilation partners. Over 12 CM points per channel the maximum amplitude, Ward, polarization-reference and crossing discrepancies are $2.624\times10^{-14}$, $2.693\times10^{-14}$, $6.865\times10^{-14}$, and $5.960\times10^{-16}$, respectively. Independent 64-point complex contours checked the four soft graviton cases and the two photon-fermion graviton residues with maximum discrepancy $3.415\times10^{-14}$. These errors use different grids from PR #153.

The physical cuts enter different calculations. The tree projections and an earlier factorized box model are used in partial waves and the coupled EWS control. The crossing-even dispersion density itself is a heavy tower. The crossed mixed Born amplitudes are exercised by the separate tree test and do not enter that density. The heavy evaluator still runs with the factorized box input disabled. At $-t/M^2=0.25,\nu=0.5$, its imaginary part is zero despite $s>0$ on the massless two-body support. At $\nu=2$ its heavy imaginary part is positive. The unit scalar two-body phase space is a support control only. The target's two false closure flags accurately record the absence of a fixed subtraction coefficient and of the non-factorized massless two-graviton cut. A full gravitational loop would require nonforward helicity sewing, crossed discontinuities and separate control of the box-triangle split.

## Infrared lensing and the regulator dependence of the heavy phase

With the target's solar input and Cassini geometry, the independent Schwarzschild expansion gives 1PM $1.75119032556$ arcsec, 2PM $15\pi/4=11.780972450961725$ and $10.9471916995$ microarcsec, and round-trip Shapiro $+262.736176083$ microseconds. The damped Bessel integral agrees with its analytic transform to $2.54\times10^{-14}$. The solar squared length ratios are $7.43254\times10^{-81}$ and $3.55063\times10^{-83}$ at the two assumed UV masses. The time is a modeled delay for the stated geometry.

Let $Q=-t/M^2$. The heavy-only gap $Q-1<s<1$ is open at its midpoint iff $0<Q<2$, restricting to spacelike nonzero transfer. At fixed $Q>0$, the $n$-th pole has $e=Q/u$, with $u=s'/n$ in the density support $(1,2.5)$. The gamma ratio scales as (n^{-e}), and the resulting absorptive amplitude is bounded by a constant times (s'^{2-2Q/2.5}) for large $s'$. This gives absolute convergence in the UV at fixed $Q>0$. The seven published finite slopes have max $1.93907834$, with $1.70865729$ at $Q=0.25$. The finite slope reaches $1.99981938$ at (Q=10^{-6}), so the reported maximum is specific to the sampled grid.

Two additional checks qualify the dispersive phase.

1. **Nonuniform forward endpoint.** The high-energy density divided by $s'^2$ approaches a positive integral with integrand proportional to $\rho(u)u^{-1}\exp[-2(Q/u)\log s']$ in the scaling region $Q=O(1/\log s')$. Restricting the smooth, positive density to an interior $u$ interval gives a positive uniform lower bound in that region. The forward Hankel measure is proportional to $dQ$, and its Bessel factor tends to one at finite impact parameter. The angular region therefore supplies an ultraviolet tail of order $ds'/(s'\log s')$ for the uncut model at fixed positive external energy. At any fixed $Q$ bounded away from zero the tail is integrable. The finite cutoff and angular floor used by the target regularize this nonuniformity. At $Q=0.25,\nu=0.5$, the subgap value grows from $0.952608$ at cutoff 128 to $1.107843$ at cutoff 6000. At $\alpha=1000$, $b/R_s=10$ and the species benchmark, the $c_2=\pm1$ relative half-width is $8.916108$, $5.988853$, then $4.085817$ at cutoffs 2500, 3500, and 6000. This ratio uses the real part of the finite-cutoff phase.
2. **Fixed-transfer continuation in the interval $1<s'<Q<2$.** The target's physical-angle selector sets the spectral density to zero. In the analytic continuation of the same tower numerator only the $n=1$ pole contributes there. Its residue is $-e(1-e)$. The factor $1-e$ cancels the helicity prefactor's $s'-Q$ denominator, yielding $\pi s'^2\rho(s')$. At $Q=1.8,s'=1.4$, the continued value is $5.14946067$, while the target gives zero. Including the wedge changes the subgap integral at $Q=1.8,\nu=0.06$, cutoff 128, from $0.0100414$ to $0.0711776$. This check continues the specified model residue. An independent completion could prescribe a different spectral density.

The even polynomial $c_2\nu^2$ is available as a matching term under the finite-cutoff prescription. A stronger asymptotic condition on the full complex amplitude, such as $o(\nu^2)$ on the arcs, would constrain that polynomial even though the absorptive slope alone leaves it free.

![Finite heavy spectral slopes and cutoff sensitivity](figures/heavy_dispersion.svg)

**Figure 1.** (a) Deterministic seven-point scan with the fixed $Q$ UV exponent bound. (b) Change in the relative $c_2$ sensitivity at $\alpha=1000$ as the finite integration endpoint moves. Points are calculations with no sampling uncertainty.

## Noncommuting EWS stress

Write $A=-iW^\dagger W'$, $Q_S=-iS^\dagger S'$ and take $W=I\oplus U_X$. The exact left shift is $Q_{WS}=Q_S+S^\dagger A S$. Two-sided dressing gives $Q_{WSW^\dagger}=W(Q_S+S^\dagger A S-A)W^\dagger$. Its elastic compression equals that of the left-dressed generator, since $A$ has only a dark block. When $A_X\succeq0$, both elastic shifts are positive semidefinite. Full one-sided positivity follows when $Q_S\succeq0$ too. The two-sided full matrix can still have a negative mode.

The 108 cases use three mixing strengths, three widths, and three energies for each of four families. Three overlapping poles act on nonorthogonal rank-one projectors in every $U_X$. The moving-basis family adds noncommuting energy-dependent conjugations. The base varies elastic attenuation by coupling to the two dark channels, with an explicitly energy-dependent mixing angle in the signed and weak-dressing families. All matrices remain unitary on the real axis. Maximum unitarity residual is $2.07\times10^{-15}$, max elastic norm is $0.9997120$, product-rule error is $1.04\times10^{-13}$, and a separate five-point derivative gives discrepancy below $2.17\times10^{-10}$.

| Family | Bare elastic min | Dressed elastic min | Full $WS$ min | Full two-sided min |
| --- | ---: | ---: | ---: | ---: |
| PSD base and causal dressing | +0.0800 | +0.1691 | +0.01718 | -110.8212 |
| Signed base and causal dressing | -0.3100 | -0.2559 | -2.7062 | -98.8577 |
| Positive bare compression, weak causal dressing | +0.0500 | +0.08196 | -5.9267 | -15.8455 |
| Energy-dependent moving basis | +0.0800 | -22.0884 | -25.6880 | -113.8670 |

Each entry is the minimum in its family in inverse model energy units. The positive-generator projected shift remains $>0.00491$ in the sampled cases with a causal dressing, including the two signed-base families. The moving-basis and signed-base families test what real-axis unitarity alone guarantees. The moving-basis conjugations may violate analytic contractivity, and their signed shifts therefore do not refute positivity under the analytic hypothesis. PR #153's replay retains its 93 checks, $+2.0960\times10^{-4}$ for the minimum physical projection and $-11.532$ for the two-sided minimum at the narrowest target width. The independent model uses its own energy scales.

![Projected and one-sided EWS stress minima](figures/ews_multichannel.svg)

**Figure 2.** Minima over the nine energy and mixing combinations at each width, on a symmetric log scale with a linear interval around zero. The zero line marks nonnegative delay. The deterministic stress families have no sampling uncertainty.

## Hostile verification results

The target was replayed in a disposable single-branch clone, applying the PR squash between two unrelated sentinel commits. The clean result was 47/47 pytest, full offline replay, and 30 files per copy with byte-identical mirrors. The target's original freeze object is absent from the replay ancestry after squash, as allowed by the target verifier. Both this clone and its adversarial fixtures were removed.

Across 57 live hostile fixtures, 33 were rejected and 24 accepted at the tested stage. The full case list and the actual responses are archived in [target.json](results/target.json).

- The standalone verdict accepted seven changes. These include unsupported toggles of both open-boundary flags, which returned the target's fully verified verdict, along with an inflated 2PM angle, a zero subtraction sensitivity, two altered EWS counts, a one-declaration pin total, and an extremely small positive Ward Decimal outside the usual floating-point range. The latter remained within the numerical inequality. Malformed JSON, duplicate keys, bool-for-count, infinities, negative residuals and missing or swapped source digests were rejected.
- The offline pin checker accepted an empty pin list and missing records while preserving a claimed count of five. It also accepted a swapped declaration digest, a valid-looking wrong commit, wrong repository, missing response digest, bool-for-zero in the per-row sorry count, extra row fields, and a negative per-row declaration count. Missing declaration digests and wrong digest types were rejected.
- The pillar checks accepted a changed mixed-helicity deficit, missing forward rows, a forged covariant residual, missing EWS and Regge rows, and negative intermediate Shapiro delay when the guarded summaries remained intact. The tested guarded deficit and EWS minimum mutations were rejected.
- The target Lean checker still reported 26 mutation kills when the symmetry theorem took its own conclusion as a premise through an identity predicate. Its mutation changed the conclusion and kept that premise, so the altered test still failed compilation. A placeholder proof was rejected.
- The actual top-level replay rejected raw mirror drift. It accepted the combined empty-pin-list, empty-EWS-grid and weakened-Lean fixture after both mirrors and receipts were regenerated consistently in the disposable clone.

## Verification and custody

The four regulators retain separate roles throughout the audit. R1 is the Paper I Galerkin matrix cutoff, R2 is the Paper II binary Gaunt projection, R3 is the dimension-one RG scale, and R4 is the dimension-zero cavity representation level. The two dimensionless projections have the same tabulated mass dimension and slope with distinct definitions. R3 and R4 have slopes $+1$ and $-2$.

The Pure Init Lean 4.36.0 certificate contains 24 new parametric theorems and kills 24 conclusion mutations. The proof statements concern discrete affine crossing, gap relations, weighted positivity, projection shifts and finite verifier bounds. They certify these finite-algebraic lemmas. The target's 26 theorems and 26 original mutations also compile and fail as expected. The five target theorem-index pins match commit SHA and ordered declaration digest on 295 declarations. The supplementary Hermitian-matrix pin verifies 61 declarations, giving 6 pins and 356 declarations overall.

The isolated target harness records which exact verification stage accepted or rejected each changed fixture. Direct classifier acceptance and a full target replay after a consistent receipt rewrite are distinct findings. The independent gate retains 37 live invalid-evidence mutation cases, a verdict branch test and an AST import boundary test. Counterfactual cases F0 through F5 cover all three outcomes. The audit's offline verifier re-derives its own numerical results and Lean mutations, checks disk receipts and figure format, and verifies both owned copies and all frozen blobs.
