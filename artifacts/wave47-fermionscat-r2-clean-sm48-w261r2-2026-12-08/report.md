# Wave 47 SM48 gravity, photon and Weyl-fermion scattering

**Frozen verdict: `PARTIAL_POLE_FREE_ONLY`.** The smooth UV spectrum and strict EFT inputs pass. The earlier high-spin nonlinear breakdown and the hybrid photon-parity dip leave two full-certification conditions false. See [the derived evidence vector](results/verdict.json).

## Scope and custody

Wave 47 starts from `56500fcfed15b9e5d6fe6d9d8d44ec16c45d62fc`. The freeze `644dafb5bd1bd1cf03898c953e2ea38122c5a192` fixes the three verdict labels, the prerequisite checks, and the numerical domain before the sweeps. Each quarantined parent probe returned exit 1. The work uses this regulated flat-space four-point model under $S=I+2iT$, with $\mu^2/M^2=10^{-12}$ and reference mass $M=3.29\times10^{15}\,\mathrm{GeV}$. The calculations ran on single-threaded local CPU processes.

The rebuild assembles its own amplitudes, Weyl and exchange checks, eigenvalue sweeps, Wilson-coefficient scoring, and verdict. It reuses read-only numerical primitives from the independent Wave 46 audit for the smeared gamma ratio, Wigner recurrences, high-precision PV and Taylor integration, and exact angular projectors. The box and UV Stieltjes kernels are local to this lane. W45 and W46 outputs supply comparisons. Production does not use their verdict flags.

## Signed tree numerators and absorptive model

The six elastic families are $hh$, $h\gamma$, $\gamma\gamma$, $h\psi$, $\gamma\psi$ and $\psi\psi$. The code evaluates two-component brackets with all legs incoming. The $2\leftrightarrow4$ spinor permutation maps both Compton pairs exactly, and the reduced $gamma\psi_{3/2}$ at $s=0$ and $\gamma\gamma\to\psi\bar\psi$ at $t=0$ vanish after the allowed exchange denominators are applied. The identical-fermion graph enters with relative sign $-1$. Multiplying the two signed exchange graphs by $stu$ gives $s^2(s^2-3tu/2)$ and $u^2(u^2-3st/2)$ up to the common phase used in the projector. Independent Weyl stress-tensor controls check the angular dependence. See [the exact calculations](algebra.py) and [the measured controls](results/weyl.json).

At the leading $J=4$ UV level the three-state sign choice gives a rank-one residue. Flipping the phase of only $\gamma\gamma\to\psi\bar\psi$ makes the determinant negative. The exact rational checks, with the Fermi polynomials restored, cover 60,200 single-channel and coupled projections or blocks for B and 71,036 for C, with zero negative results. This isolates the cut from the smeared gamma tower from the other absorptive terms. See [the exact residue-block record](results/levels.json).

For scalar, Weyl and vector annihilation the projector convention gives $d^2_{0,-1}=-\sqrt{3/2}\sin\theta\cos\theta$ and the signed matrix is $-vv^\mathsf{T}$ with $v=(1,-\sqrt{3},2\sqrt{3})$, in units of $G_Ns/120$. Its rank is one and the signed three-cycle is $-36$ in those units. The species traces are $73/30$ and $6/5$. See the [stress-tensor record](results/weyl.json), [arithmetic certificate](lean/SM48.lean), and the [linearized-gravity species calculation](https://doi.org/10.1016/j.physletb.2010.10.049).

The loop part here is the model's crossing-symmetric threshold box times the smeared gamma factor, with the benchmark optical insertion in the species study. The six-channel checks establish the reduced numerators and signs for this model. Physical loop completeness would require the full set of intermediate-state cuts, including mixed scalar channels beyond the tested singlet ansatz. The calculation gives no implication for full 4D quantum-gravitational consistency.

## Precision and live scoring

At 85 decimal digits, 24 contour tests of both gamma normalizations have maximum relative error $4.42\times10^{-84}$, using absolute error at exact zeros. The tested levels reach $n=118$. The PV checks cover 10 original and 144 extended points, with the largest scaled float-to-52-digit discrepancy $8.65\times10^{-13}$ and an independent precision/subtraction-panel change below $7.57\times10^{-28}$. The scale is $|\Delta|/\max(1,|\mathrm{reference}|)$. At six timelike anchors the 260-bit Arb and mpmath midpoints agree after float conversion, and the float kernel differs from mpmath by at most $1.71\times10^{-16}$ relative. In the box kernel $1-v=(a/w)/(1+v)$ avoids cancellation. The spacelike removable point uses a local series for the divided difference. See [residues](results/residues.json), [PV comparisons](results/pv.json), and [box comparisons](results/box.json).

At 70 working decimal digits, 64-node contours at radii 0.02 and 0.05 cross-check their Taylor coefficients against high-precision moments. The maximum scaled difference is $1.10\times10^{-61}$ for B and $7.42\times10^{-63}$ for C at the specified model inputs. This measures contour and integration agreement. The 48-point float64 moment comparator differs by up to $4.40\times10^{-15}$ for B and $4.14\times10^{-15}$ for C. The smooth-weight analytic expression is exact for the defined profile, and the C moment comparisons to the float implementation retain only double precision. See [the Taylor record](results/eft.json).

Live scoring uses accepted AMD-01, with bounds digest `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`. The $s^2$ slot $c_{hh}$ is zero. The $s^4$ coefficient $g_0$ enters A2d, whose coefficients have distinct mass dimensions. $c_{R^2}=0$ is set by absence of an $R^2$ flat-space contact in the model. Coefficients are transferred at 36 decimal significant digits. Both gate units give `ADMISSIBLE` at all seven rungs below $M_P/2$, including the two corrected SM48 ceiling masses, and both reject the weak-coupling boundary at and above $M_P/2$. The live slopes derive from exact coefficients $(1/25,-1/19500)$, so the $|c_{h\psi}|$ wall moves by 780 per unit $c_{4\psi}$. The live gate changes from `ADMISSIBLE` to `REJECT_COUPLED_SDP` across the neighboring integer probes for each mechanism. See [the scoring code](eft.py) and [live records](results/eft.json).

A2d's $R^4$ coefficient inequalities and the A3g $h\psi$ corridor are evaluated separately from the live margins. The A3g comparison uses the inherited $2J\leq59$ band and checks the wider window separately through $2J=79$. Exact gauge and $B-L$ anomaly traces vanish for the assigned multiplets. The proton check adds signed charges for each of the 4,608 current-current tensors. They all have $(6Y,3B,L)=(0,0,0)$, giving zero projection onto either $(0,3,1)$ or $(0,-3,-1)$ and their conjugates. This is the overlap of the benchmark interaction tensors with the specified operators. Its scope is narrower than the instanton-safe finite-model construction in the [Wave 42 report](../wave42_inv1_instanton_safe_chiral_smg/report.md).


## Partial waves and boundaries

Both mechanisms were evaluated at 431 values of $\alpha$ and 209,466 helicity-block/spin entries per mechanism. The grid contains uniform steps of 0.002 in $[0.85,1.25]$, 0.5 in $[35,100.5]$, and an additional 0.01 mesh around 36.69. Integer spins run up to $J=60$, and half-integer spins run up to $2J=79$, with parity and helicity selection. A negative eigenvalue is resolved when its magnitude exceeds ten times the error estimate from quadrature doubling plus a roundoff term. Resolved counts describe the specified grids, quadratures and finite regulator.

| Mechanism | Resolved linear negatives | Resolved nonlinear negatives | First resolved high-spin failure |
| --- | ---: | ---: | --- |
| B | 0 | 11,188 | $\alpha=32$, $2J=104$ |
| C | 44 | 7,739 | $\alpha=32$, $2J=120$ |

All 44 C linear negatives are in $J=2$ photon parity at sampled $\alpha\in[1.004,1.090]$. The value at $1.03$ is $-1.578535793\times10^{-11}$ and the lowest sampled value is $-1.620506676\times10^{-11}$ at $1.038$. At $1.03$ the absorptive off-diagonal photon term contributes $3.06185\times10^{-10}$, exceeding the diagonal photon contact $2.76289\times10^{-10}$ plus the box $1.41105\times10^{-11}$. The smeared tree UV projection is numerically zero there. Removing the photon contacts in a control leaves a positive eigenvalue $1.41105\times10^{-11}$. The benchmark C couplings are retained, so this is a diagnosis of the dip.

The original independent evaluator also finds no resolved high-spin negative at $31.5$ and finds 55 B and 52 C negatives at $32$ with the repaired prefactors. At that point its smallest detected $2J$ is 102 for B and 104 for C. At $36.69$ the original B convention reaches $2J=78$ and the revised evaluation reaches $2J=79$. C reaches $2J=86$ there. The first sampled nonlinear failure is sensitive to the energy mesh and the smallest resolved spin depends on angular resolution. The earlier $[31.5,32]$ bracket already lies inside the preregistered B test through $\alpha=36.5$. In B that test has 1,077 resolved negative entries. The [eikonal study](../wave46_eikonal_transplanckian_horizon_bridge/report.md) is a separate resummed regime. Here the $\alpha=32$ point has $\sqrt{s}\simeq1.86\times10^{16}\,\mathrm{GeV}$ at the reference mass, and no matching eikonal overlap was verified.

At $s=\mu^2$ the shifted $hh$ propagator has a positive $J=0$ residue $4.596575003\times10^{-27}$ in reduced units, which is the wrong sign for a healthy $s$-channel pole in this convention. Below $4\mu^2$ the box has zero absorptive part. The inequality reduces to $-T^\dagger T\succeq0$ for a real symmetric block and fails for nonzero $T$. At $4.01\mu^2$ the sample retains 11 nonlinear violations in each mechanism. The smallest eigenvalue of the B probe set crosses zero near $4.02286933\mu^2$. There are no resolved violations at the tested $4.2\mu^2$ point or at any sampled point with $s\geq5\mu^2$. The $5\mu^2$ lower boundary is a conservative checked floor for these IR probes. The pole-free verdict refers to B's UV smearing, whose integer levels broaden to the interval $[n,2n]$ with quadratic weight zeros at the endpoints.

See [B's sweep](results/dense_b.json), [C's sweep](results/dense_c.json), and [the dip decomposition and boundary comparisons](results/diagnostics.json).

![Photon parity and high spin](figures/partial_wave_boundaries.png)

**Figure 1.** The near-threshold $J=2$ photon-parity eigenvalue uses a symmetric-log ordinate and shows the tenfold quadrature error band. The high-spin panel shows the smallest resolved violating $2J$ at each sampled energy with a negative mode at $2J\geq70$. Dotted guides mark $1.03$ and $36.69$. The curves are deterministic.

## Horizon-conditional species ceilings

The benchmark singlet calculation uses $J=2$, the retained finite box, and the optical imaginary insertion at every sampled $\alpha$. The SM48 matrix explicitly includes the graviton, vector, Weyl, and Higgs singlets. At $J=2$ the retained graviton state is the equal-helicity pair with a diagonal entry, and the matter singlets mix. At $J=4,6$ the opposite-helicity graviton mixes with the vector and Weyl states. The diagnostic includes negative eigenvalues there, reaching $-5.532\times10^{-9}$ in the tested four-state higher-spin ansatz. The $N_f=48$ model uses its two active states. The optical correction is a model-level insertion in the matter annihilation piece. Mixed Higgs UV amplitudes beyond this ansatz and complete on-shell cuts are open.

| $\alpha_{\max}$ | SM48, all $\alpha$, GeV | $N_f=48$, all $\alpha$, GeV | SM48 historical switch control, GeV |
| ---: | ---: | ---: | ---: |
| 10.5 | 5.26843e17 | 6.10124e17 | 5.50159e17 |
| 20.5 | 3.70555e17 | 4.60442e17 | 4.00959e17 |
| 30.5 | 2.99933e17 | 3.85692e17 | 3.29210e17 |
| 40.5 | 2.57595e17 | 3.37673e17 | 2.84147e17 |
| 50.5 | 2.28666e17 | 3.03341e17 | 2.52259e17 |
| 60.5 | 8.19079e16 | 8.21312e16 | 8.21374e16 |
| 100.5 | 4.72641e16 | 4.73255e16 | 4.73267e16 |

The historical $\sim4.0\times10^{17}$ GeV result at $20.5$ comes from switching off the optical insertion above $\alpha=1$ in the matter-only control. The all-$\alpha$ root at the same horizon is $3.70555\times10^{17}$ GeV. At $100.5$ it tightens to $4.72641\times10^{16}$ GeV. The finite sums use 250 exact angular residue levels. Reducing the cutoff to 125 levels shifts the main roots by up to 1.00% and 0.85%, respectively. These are bracketed numerical roots for sampled horizons and a specific truncation. The four-state roots do not bound the higher-spin violations. See [matrix assembly](species.py) and [root brackets and controls](results/species.json).

![Species horizons](figures/species_horizon.png)

**Figure 2.** Each point is the first sampled $J=2$ ceiling before the indicated $\alpha$ horizon. Connecting lines guide the eye between the seven horizons. The deterministic truncation comparisons are recorded with each root.

## Replay

Run these commands from the Wave 47 lane or its in-repository mirror. For the external copy, set `W47_REPOSITORY_ROOT` to the source checkout so read-only dependencies resolve.

```sh
./local.sh -W error -m pytest -q -p no:cacheprovider tests
./local.sh -W error reproduce.py --check
```

The check verifies lane-local content hashes, the pinned read-only input hashes, live gate scoring, Lean and all Lean mutations, the proton enumeration, the stable box, and dense-grid anchor classifications. It has no dependency on branch diffs. `reproduce.py --full` regenerates numerical evidence from source, including both dense sweeps. `make_figures.py` regenerates the figures. The Pure-Init Lean certificate covers exact arithmetic and selection identities. It does not certify numerical angular integrals or perturbative unitarity.

Local verification used 35 passing pytest cases and Lean 4.36.0 with 14 theorems, zero warnings, zero sorry, and 14 of 14 rejected mutations. Both exported PDFs embed Arial, and each 300 dpi PNG was inspected visually.
