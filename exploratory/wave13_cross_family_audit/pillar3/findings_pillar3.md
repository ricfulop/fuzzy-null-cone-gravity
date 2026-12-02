# Wave 13 cross-family audit: Wave 12 Pillar 3 (matrix chaos, Lyapunov spectra, scars, KMS SDP)

**Executive summary.**
- **What holds:**
  - The classical integrator numerics: energy and Gauss drift reproduce exactly, and $\lambda_{\max}$ is stable in $dt$ and QR cadence.
  - The Myers-cliff collapse: $x_c$ and $\beta_\varepsilon$ survive 3 seeds x 2 integration times on all 6 curves.
  - The parity-mixing control, the scar ED reproduction, and Lean compilation.
- **Three headline claims are not established:**
  1. The OTOC "strictly below $2\pi T$" maximum depends on the fit grid: the same rule on a 4x finer grid gives $1.39\times2\pi T$. The $g=0$ harmonic control is printed as $\lambda_L^{QM}=0$, but the committed JSON holds 0.7186. That is as large as two "chaotic" entries.
  2. The KMS-SDP "verification" cannot fail. Every ED value doubled still lies inside the bands, the informative edges are imposed or trivial, and the ED Gibbs states violate the SDP's own virial equality.
  3. The GAHS $\nu=1/4$ fit is an exact scaling identity of the $\mu=\alpha=0$ Hamiltonian.
- **Major issues:**
  - The "full exact" KS label at N=4, and partial sums that capture 64% / 14% / 4% of the physical count at N = 6 / 8 / 12.
  - Level statistics are computed on Fock levels that are unconverged in the whole bulk window, and the SE is 2.5x too small.
  - The SFF threshold is fragile and uncalibrated.
  - The thermal ED values labelled "exact" are not converged at $T\ge4$.
  - The "certified" Clarabel edges move 2.5x under tighter tolerances.
  - The Lean theorems are `Int` proxies whose hypotheses assume the physics.
  - The committed tests mostly re-read the committed JSON.
  - The scar count ranges from 3 to 8 depending on analysis choices, and the control is not energy-matched.
- **Totals:** 3 CRITICAL, 8 MAJOR, 8 MINOR, 10 VERIFIED_PASS. All numbers come from `probe_results_pillar3.json` (full run, 601 s wall on 2 workers).

**How to reproduce.**
- Run all commands from `exploratory/wave13_cross_family_audit/pillar3/` with the prefix `env OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`. The prefix is omitted below.
- `python3 probes_pillar3.py --only <probe>` writes `probe_results_pillar3_partial.json` (add `--quick` for the reduced variant). JSON paths are quoted as `probes.<probe>.result.<path>`.
- `W12/` means `exploratory/wave12_pillar3_matrix_chaos_and_eth/`, and `SYN` means `exploratory/wave12_synthesis/report.md`.

---

## CRITICAL

### P3-C1: the OTOC "below $2\pi T$" maximum depends on the fit grid, and the harmonic null is misreported (CRITICAL)

**Claims.**
- W12/report.md:10: "`lambda_L^QM <= 5.6769` (`<= 0.9035 * 2 pi T` at `T=1..12`) | `g=0` harmonic control periodic to `0.00e+00` (`lambda_L^QM = 0`)".
- W12/report.md:30: the control row has "Max `lambda_L^QM / (2 pi T)`" = `0.0000`.
- W12/report.md:45: "thermally regulated OTOC growth rates `lambda_L^QM(T)` strictly below `2 * pi * T`".
- SYN:19: "singlet thermal OTOC exponents strictly below `2 pi T` (`<= 0.9035 * 2 pi T`)".

**Code.**
- W12/module3a_gauged_singlet_chaos_sff_otoc.py:417-438: the reported value is the maximum slope of $\tfrac12\ln C$ over all monotone windows of at least 5 grid points with $R^2>0.96$.
- W12/module3a_gauged_singlet_chaos_sff_otoc.py:454: `satisfies_MSS = lam_fit <= mss_bound`.
- W12/module3a_gauged_singlet_chaos_sff_otoc.py:484-490: the harmonic control is run on another grid ($t_{\max}=2\pi$, 65 points), and only its periodicity is printed.

**Reproduction.**
```
python3 probes_pillar3.py --only otoc
python3 -c "import json;d=json.load(open('../../wave12_pillar3_matrix_chaos_and_eth/module3a_results.json'));print([(o['T'],o['lambda_L_QM']) for o in d['controls']['free_harmonic_3mat_g0']['otoc']])"
```

**Observed.**
- **The committed JSON contradicts the report's harmonic-control row.**
  - It holds `[(1.0, 0.718598999073588), (4.0, 0.4546996005122979)]`. At $T=1$ that is $\lambda/2\pi T=0.1144$, not `0.0000`.
  - The "0.00e+00" is `otoc_period_pi_rel_err` $=|C(0)-C(\pi)|/C(0)$, not an exponent.
  - On the production grid ($t_{\max}=2.4$, 41 points) the oscillator gives $\lambda=0.773$ (ratio 0.123) at $T=1$ and 0.493 at $T=4$, with window $[0.18,0.42]$ and $R^2=1.000$.
  - An integrable oscillator therefore "scrambles" faster than the committed 2-mat pure YM entry (ratio 0.1219) and BMN $\mu=\alpha=2$ (0.1138).
- **The headline case, 3-mat YM at $\mu=1.5$, $T=1$, does not survive a finer grid.**
  - It reproduces $\lambda=5.6769$ (ratio 0.9035) with window $[0.72,0.96]$ and $R^2=0.970$.
  - The same rule on a 4x finer grid (161 points) gives $\lambda=8.711$, ratio **1.386**.
  - The maximum local $d(\tfrac12\ln C)/dt$ is 9.02 (ratio 1.436).
  - Inside the chosen window the local log-derivative runs from -6.29 to +9.02. It changes sign, so there is no exponential plateau.
  - Moving the window edges by $\pm50\%$ of its length gives $\lambda\in[1.87,5.95]$. With $R^2\ge0.99$ the value is 2.83.
- **Other cases.**
  - $\mu=1.5$, $T=2$: $3.44\to4.11$ on the fine grid (ratio 0.33). The window shifts give 2.37–3.82.
  - $\mu=0$, $T=1$ is grid-stable: $2.40\to2.66$ (ratio 0.42), log-derivative 1.38–2.67, which is 3.1x the harmonic null.
- **The committed $T\ge2$ fits (56 of the 70 fits) do not scale with $T$.** They lie in 0.66–3.44, with a maximum ratio of 0.274. Three fits are exactly 0.

**Why it matters.**
- Above $T=1$, "below $2\pi T$" is automatic: $\lambda_{fit}=O(1)$ while $2\pi T$ grows.
- At $T=1$ the headline maximum crosses $2\pi T$ when only the sampling grid changes.
- A fit that returns 0.5–0.8 for a harmonic oscillator does not separate scrambling from oscillation, and the report hides that null. The limitation at W12/report.md:178 mentions short windows but not the null.

**Remediation.**
- Print the harmonic-control exponents.
- Fix the grid independently of the data, require a log-derivative plateau, and quote $\lambda$ with a window-variation band and the null subtracted.
- Gate `satisfies_MSS` on a grid-converged fit.
- Drop "strictly below $2\pi T$" for $\mu=1.5$.

### P3-C2: the KMS-SDP "verification" cannot fail, and the ED reference violates the SDP's own equality (CRITICAL)

**Claims.**
- W12/report.md:5: "verifies finite-`N` thermal expectation values against certified `Clarabel` ... (KMS) semidefinite programs".
- W12/report.md:13: "`24/24` ED values inside KMS bounds".
- W12/report.md:102: "contains all 24 exact ED expectation values".
- SYN:19 and SYN:31: "all `27` interacting ED thermal averages sit inside certified degree-8 Clarabel KMS SDP bands".

**Code.**
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:1069-1078: `enforce_gibbs_sign` imposes $\langle M_3\rangle\le0$.
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:427-497: the $\langle[H,W]\rangle=0$ equalities, including $W=S_0$, which is the virial identity.
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:1155-1191: the comparison with ED.

**Reproduction.** `python3 probes_pillar3.py --only kms`, then read `probes.kms.result.summary` and `.entries`.

**Observed.** There are 30 ED values over 11 thermal states, and all 30 are inside their bands. Every power test fails:

| Power test | Result |
| :--- | :--- |
| Band width / $\lvert\mathrm{ED}\rvert$ | median 12.56, min 2.57 |
| Every ED value x2 still inside | **1.000** |
| Every ED value x1.5 still inside | 1.000 |
| Every ED value x0.5 still inside | 0.733 |
| A state's ED values inside *another* state's bands | mean 87%, min 30% |

- **The edges carry no measured information.**
  - All 11 $\langle M_3\rangle$ upper edges lie in $[-1.4\times10^{-7},-2\times10^{-10}]$, i.e. they are the imposed 0. That sign is physically valid, since $F(\alpha)=-T\ln Z$ is concave and even in $\alpha$, but it is an input.
  - At $\mu=\alpha=4.5$ the $\langle H\rangle$ lower edge is 20.2500 at every $T\in\{1,2,4,6\}$. That is the zero-point bound $9\mu/2$, independent of $T$.
- **The ED Gibbs states are not feasible points of the SDP.** They violate $\langle[H,S_0]\rangle=0$, which the SDP imposes, with `max_virial_err` = 2.616 (7.2% of $2\langle K\rangle$) at $\mu=4.5$, $T=6$, and 1.72 at $T=4$.
- The edges themselves are solver-setting dependent; see P3-M5.

**Why it matters.**
- The comparison is presented as cross-validation, but it has no power: a 2x error in every ED number passes.
- The reference violates a constraint of the relaxation, so containment says nothing about either side.
- W12/report.md:182 concedes the bounds are "not tight", but the headline and the synthesis still call this verification.

**Remediation.**
- Report widths next to containment, and add a must-fail test: rescaled ED values should leave the band.
- Separate imposed edges from computed ones.
- Converge the ED until the virial residual is below the SDP tolerance (P3-M4).
- Tighten the relaxation (higher degree or more moment constraints) before claiming agreement.

### P3-C3: the GAHS $\nu=1/4$ "verification" is an exact scaling identity (CRITICAL, circular)

**Claims.**
- W12/report.md:12: "Fitted `nu = 0.2328` (`N=4`), `0.2781` (`N=6`) | Exact GAHS exponent `0.25`".
- W12/report.md:68: "bracketing the Gur-Ari-Hanada-Shenker analytical exponent `1/4 = 0.2500`".
- SYN:19: "verify the `(g^2 N eps)^{1/4}` GAHS scaling".

**Code.** W12/module3b_sun_benettin_lyapunov_mps.py:405-428 fits $\log\lambda$ against $\log\varepsilon$, with one trajectory per $\varepsilon$ (seed $50+\lfloor10\varepsilon\rfloor$).

**Reproduction.**
- `python3 probes_pillar3.py --only benettin_convergence`, then read `probes.benettin_convergence.result.gahs`.
- Live check: `python3 -m pytest -p no:cacheprovider -q test_pillar3_probes.py -k gahs`.

**Observed.**
- **The 1/4 law follows from symmetry alone.**
  - At $\mu=\alpha=0$, $H$ is homogeneous quartic. The map $X\to sX$, $P\to s^2P$, $t\to t/s$ sends solutions to solutions, multiplies $E$ by $s^4$ and multiplies every Lyapunov exponent by $s$.
  - So $\lambda\propto E^{1/4}$ holds for *any* such Hamiltonian, chaotic or not.
  - Feeding the $s=2$ image of one initial condition into `run_benettin_trajectory` gives an energy ratio of 16.000 and a $\lambda$ ratio of 2.0206, i.e. $\nu=0.2537$. The 1% residual is finite-time and QR error.
- **The committed fit errors are never quoted.**
  - N=4: $0.2328\pm0.0364$ ($z=-0.47$). N=6: $0.2781\pm0.0147$ ($z=+1.91$).
- **The fitted values move with the seed.**
  - Reseeding the full $\varepsilon$ grid (4 seeds) gives N=4: 0.212, 0.288, 0.222, 0.250 (mean 0.243, SD 0.034).
  - N=6: 0.332, 0.240, 0.209, 0.229 (mean 0.253, SD 0.054).
  - The departures from 0.25 are finite-time sampling noise.

**Why it matters.** "Verify the GAHS scaling" presents a symmetry identity as a dynamical measurement. The only non-trivial content is the prefactor $c$ and how it depends on $N$, and that is not tested with error bars.

**Remediation.** Relabel the fit as an integrator check, preferably the exact rescaled-trajectory test above, and report $c$ with seed-ensemble errors.

---

## MAJOR

### P3-M1: the N=4 "full exact" $h_{KS}$ is not exact, and the $N\ge6$ partial sums capture little (MAJOR)

**Claims.**
- W12/report.md:144-146: the table labels N=4 as "32 (full exact)".
- W12/report.md:180: "complete through `N = 4` ... (`K_tan = 32` >= 30 positive pairs)".
- SYN:19: "`N=4` full exact, `N=6` partial top-32".

**Code.**
- W12/module3b_sun_benettin_lyapunov_mps.py:290: `max_phys_pos = (d-1)(N^2-1) - 3`, i.e. 27 / 67 / 123 / 283 for N = 4 / 6 / 8 / 12.
- W12/module3b_sun_benettin_lyapunov_mps.py:301: `h_KS_full_exact = K_eff >= max_phys_pos`.
- The tangent vectors live in the unconstrained $6(N^2-1)$-dimensional space.

**Reproduction.** `python3 probes_pillar3.py --only ktan_bias`, then read `probes.ktan_bias.result.spectra` and `.N4_rerun_partial_sum_cliffs`.

**Observed.**
- **N=4 ($\mu=0.7$, $K=90$, full tangent space).**
  - 45 finite-time exponents are positive, against the code's physical bound of 27. The tail falls smoothly from 0.085 to 0.023 with no gap at 27.
  - $h/N^2$ is 0.2887 for the top 27, 0.3075 for the top 32 (the committed "exact" value) and 0.3242 for all positive exponents. The top-32 value exceeds the physical top-27 value by 6.5%.
- **N=6 ($K=105$).**
  - 102 of 105 exponents are positive, and those near index 67 are about 0.08–0.10, again with no gap.
  - Fractions of the top-67 sum: top-32 captures 63.7%, top-10 24.2%, top-6 15.2%. The top-67 sum is 0.3512 and the all-positive sum is 0.3935.
- **N=8 ($K=128$).** Top-10 captures **13.8%** of the top-123 sum and top-32 captures 39.1%.
- **N=12, extrapolated from the N=8 shape.** Top-6 captures about **3.8%**.
- **The physical-count sums are roughly N-independent:** 0.289, 0.351 and 0.344 for N = 4, 6, 8. The committed partial columns fall from 0.27 to 0.044 to 0.014, which is an artifact of truncation.
- **The cliff location does not depend on $K_{tan}$ at N=4.**
  - Using top-6/10/32 sums gives $x_c$ = 2.643/2.650/2.676 ($\varepsilon=0.25$), 2.705/2.699/2.687 (0.5) and 2.673/2.671/2.677 (1.0).
  - $\beta_\varepsilon(N{=}4)$ = 0.258, 0.256, 0.250, against 0.260 from $\lambda$.

**Why it matters.**
- The "exact" label is wrong.
- The $h_{KS}/N^2$ columns compare sums that capture anywhere from about 100% to about 4%, so they say nothing about how KS entropy density depends on $N$.
- The headline $x_c$ is unaffected, because `_pinpoint_cliff` uses $\lambda_{\max}$ (P3-V4).

**Remediation.**
- Relabel N=4 as "top-32 (exceeds physical count)", or project onto the Gauss-constrained gauge slice and integrate until a gap appears.
- Print capture fractions, and stop comparing $h/N^2$ across $N$ when $K$ differs.

### P3-M2: level statistics come from unconverged Fock levels, and the SE is 2.5x too small (MAJOR)

**Claims.**
- W12/report.md:22: "builds exact gauge-invariant singlet Fock Hamiltonians".
- W12/report.md:35: "`0.5421 +/- 0.0058`".
- SYN:19: "recovers GOE level repulsion (`<r> = 0.5270..0.5435`)".

**Code.**
- W12/module3a_gauged_singlet_chaos_sff_otoc.py:471-475: $N_{cut}=60$, $\omega=1.8$, bulk window covers 5–55% of the levels.
- W12/module3a_gauged_singlet_chaos_sff_otoc.py:234: the SE is the SD of 4 window means divided by 2.

**Reproduction.** `python3 probes_pillar3.py --only level_stats`, then read `probes.level_stats.result.parity_even_sectors` and `.mu0_Ncut_ladder_60_72_84`.

**Observed.** The bases are nested at fixed $\omega$, so $E_k(84)\le E_k(72)\le E_k(60)$ by Cauchy interlacing, and comparing levels index by index is valid.

Energies at $\mu=0$, $P=+1$ (dimension 1041 at $N_{cut}=60$, bulk indices 52–572):

| Level index | $N_{cut}=60$ | $N_{cut}=72$ | $N_{cut}=84$ |
| ---: | ---: | ---: | ---: |
| 52 (bottom of window) | 41.10 | 39.89 | 39.70 |
| 300 | 99.48 | 95.88 | 94.14 |
| 571 (top of window) | 179.1 | 137.4 | 130.4 |

- **No bulk level is converged.**
  - Only the lowest **14** levels are converged.
  - No bulk level is within 0.1 local spacing of its $N_{cut}=84$ value. The median shift is 37 spacings and the maximum is 404.
  - At $\mu=1$, 3.3% of bulk levels are converged between $N_{cut}=60$ and 72.
- **The quoted SE is 2.5x too small.**
  - $\langle r\rangle$ over all 518 ratios is 0.5402.
  - The naive SE is 0.0114, and the block-bootstrap SE is **0.0146**, against the committed 0.0058.
- The statistic is cutoff-stable: 0.5422 at $N_{cut}=72$ and 0.5251 at 84 over the same energy window (P3-V6).

**Why it matters.**
- The reported spectrum is set by the basis, and truncating a Hamiltonian mixes levels by itself.
- Without a truncated-integrable control processed the same way, GOE statistics of this matrix are weak evidence of chaos in the physical $H$.
- The quoted precision is overstated.

**Remediation.**
- Restrict the window to levels that are converged on a cutoff ladder.
- Add a truncated-integrable control in the same basis.
- Report bootstrap SEs.

### P3-M3: the SFF dip/plateau threshold is fragile and uncalibrated (MAJOR)

**Claims.**
- W12/report.md:45: "dip-to-plateau ratios below `0.045`, clear Thouless ramps".
- SYN:19: "SFF ramps (`g_dip / g_plat <= 0.045`)".

**Code.** W12/module3a_gauged_singlet_chaos_sff_otoc.py:271-348 applies Gaussian smoothing with $\sigma=4.5$ log-time points, at fixed $\beta$.

**Reproduction.** `python3 probes_pillar3.py --only level_stats`, then read `probes.level_stats.result.sff_mu0`.

**Observed** at $\mu=0$ (committed value 0.0221):

| Change | $g_{dip}/g_{plat}$ |
| :--- | ---: |
| $\sigma=1$ | 0.0041 |
| $\sigma=2$ | 0.0088 |
| $\sigma=9$ | 0.0357 |
| $\beta=0.02$ | 0.0103 |
| $\beta=0.08$ | **0.0588** (fails the 0.045 threshold) |

- Surrogates with the same smooth density: Poisson gives 0.451 (range 0.27–0.77, 6 draws) and GOE gives 0.170 (range 0.12–0.23).
- The committed $g=0$ Berry–Tabor control gives 0.158. That is inside the GOE-surrogate range and 7x above the actual value.

**Why it matters.**
- The ratio moves by about 10x under analysis settings.
- Its RMT value is not about 0.02, and an integrable control scores like GOE.
- So "below 0.045" neither identifies GOE nor excludes integrability.

**Remediation.** Use a connected, unfolded SFF with ensemble or running-time averaging. Calibrate it on GOE and Poisson surrogates processed identically, and fix $\sigma$ and $\beta$ in advance.

### P3-M4: thermal ED labelled "exact" is not converged at $T\ge4$ (MAJOR)

**Claims.**
- W12/report.md:102: "contains all 24 exact ED expectation values".
- W12/report.md:104-113: the ED table.

**Code.** W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:1155-1191 runs full-$J$ ED at $N_{cut}=32$, $J_{\max}=16$.

**Reproduction.**
- `python3 probes_pillar3.py --only kms`, then read `probes.kms.result.ed_truncation`.
- Live check: `python3 -m pytest -p no:cacheprovider -q test_pillar3_probes.py -k virial`.

**Observed.** Values at $N_{cut}$ = 24 / 28 / 32:

| Case | Observable | $N_{cut}=24$ | $N_{cut}=28$ | $N_{cut}=32$ |
| :--- | :--- | ---: | ---: | ---: |
| $\mu=4.5$, $T=6$ | $\langle H\rangle$ | 38.04 | 38.62 | 38.95 |
| $\mu=4.5$, $T=4$ | $\langle H\rangle$ | 27.89 | 28.11 | 28.35 |
| $\mu=1$, $T=4$ | $\langle H\rangle$ | 11.94 | 12.42 | 12.70 |
| $\mu=4.5$, $T=6$ | $\langle R^2\rangle$ | 2.90 | 3.53 | 4.52 |
| $\mu=4.5$, $T=6$ | $\langle M_3\rangle$ | -3.15 | -5.40 | -9.27 |

- $J_{\max}$ 12 vs 16 changes $\langle H\rangle$ at $T=6$ by only 0.02, so the cutoff that matters is $N_{cut}$.
- The virial residual does not converge either:
  - At $\mu=4.5$, $T=6$ it **grows** with $N_{cut}$: 0.27, 1.18, 2.62 for $N_{cut}$ = 24, 28, 32.
  - At $\mu=1$, $T=4$ it shrinks: 1.34, 0.79, 0.41.
  - The BPS high-$T$ point is therefore not on a convergent ladder (`probes.kms.result.ed_truncation.*.*.virial_err`).

**Why it matters.** At $T\ge4$ the "exact" values change by more than 1%, and by more than 50% for $R^2$ and $M_3$. They are the reference used in P3-C2.

**Remediation.** Extend the $N_{cut}$ ladder until changes are below the quoted digits, or restrict to $T\le2$. Report the virial residual as the convergence gauge.

### P3-M5: the "certified" Clarabel band edges depend on solver settings (MAJOR)

**Claims.**
- W12/report.md:5: "certified `Clarabel` ... semidefinite programs".
- W12/report.md:102: "every solver call finishes with `CLARABEL:Solved`".
- SYN:19: "certified degree-8 Clarabel KMS SDP bands (`eq_res <= 9.85e-15`)".

**Code.**
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:1098-1119 tries tol $10^{-7}$ / reg $10^{-8}$, then tol $10^{-6}$ / reg $10^{-7}$.
  - It reports the first `Solved` primal value $c_0+c_z\cdot x$.
  - Failing that, it reports the first `AlmostSolved` primal value.
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:774-775: `eq_res` is the residual of an SVD particular solution of the linear equalities. It is not a solver certificate.

**Reproduction.** `python3 probes_pillar3.py --only kms` (full mode), then read `probes.kms.result.clarabel_diagnostics_mu1_a2_T1`.

**Observed** at $\mu=1$, $\alpha=2$, $T=1$ (W12/report.md:107 prints $H\in[-9.3824, 105.5727]$):
- The first attempt at the upper edge ends `AlmostSolved` with the edge at **261.36**.
- The fallback (tol $10^{-6}$) ends `Solved` at **105.57**, and that is the published value.
- Re-running both attempts at tol $10^{-10}$ gives an upper edge of **261.44** (`AlmostSolved`), with the fallback at 119.54.
- Every record has $r_{prim}\le2\times10^{-10}$ and agreeing primal and dual objectives, i.e. the reported "optimum" changes by 2.5x with regularization and tolerance. That is a sign of ill-conditioning.
- The lower edge is stable: -9.3824 vs -9.3826.

**Why it matters.**
- Published edges are not certified bounds; at least one is not even reproducible to 1 significant figure.
- It does not change containment, which only gets looser (P3-C2). It does invalidate "certified" and the 4–7 digit edges in the table.

**Remediation.**
- Rescale or equilibrate the moment variables, and report the dual objective with a rounding-safe certificate.
- Reject `AlmostSolved`.
- Show that edges are stable under a tolerance and regularization sweep.

### P3-M6: the Lean theorems are `Int` proxies whose hypotheses assume the physics (MAJOR)

**Claims.**
- W12/report.md:163-168, column "Mathematical statement proved". For example, row 165 reads "Exact invariance of `G = sum_i [X_i, P_i]` under symplectic drift and gauge-covariant kick updates", and row 163 reads "strict dominance over `lam^4 <= c*T` in the GAHS regime".
- W12/report.md:16: "6 theorems compiled".

**Code.**
- W12/wave12_pillar3_matrix_chaos_theorems.lean:39-56: `mss_chaos_bound_scaling_monotone` is stated over `Int` and assumes `h_regime : c ≤ 16 * T2 * T2 * T2`. Together with `h_gahs`, that gives $\lambda\le2T$ immediately.
- W12/wave12_pillar3_matrix_chaos_theorems.lean:262-297: `gauss_law_commutator_conservation_step` *assumes* `h_cov : [X1,F1]+[X2,F2]+[X3,F3] = 0`. That is exactly the force-covariance property that carries the content for the BMN force. The step `h` is an `Int`.
- W12/wave12_pillar3_matrix_chaos_theorems.lean:395: the SU(3) Cayley–Hamilton theorem is used by no Pillar 3 code.
- W12/wave12_pillar3_matrix_chaos_theorems.lean:318 and :457: integer algebraic identities and interval arithmetic.

**Reproduction.** `python3 probes_pillar3.py --only lean`, then read `probes.lean.result`.

**Observed.**
- Return code 0, 0 warnings, 0 errors, and 0 `sorry` outside comments.
- 85 `Int` mentions and no `Real` or `Float`.
- `gauss_theorem_assumes_force_covariance_hypothesis = true`.
- `mss_theorem_assumes_c_le_16T3 = true`.
- `su3_theorem_used_by_any_pillar3_code = false`.

**Why it matters.** The W12/report.md:170 note calls two theorems proxies but not the Gauss theorem, whose prose claims what `h_cov` assumes. No theorem constrains OTOCs, KMS states or Lyapunov exponents.

**Remediation.** Label all six as `Int` algebraic identities and state `h_cov` in the table. Then either prove `h_cov` for the BMN force (quartic, mass and Myers terms) or drop the claim, and remove the unused SU(3) theorem.

### P3-M7: the committed tests mostly re-read the committed JSON inside tuned windows (MAJOR)

**Claim.** W12/report.md:172: "passes all `7/7` tests, checking ... `mu_c(N, eps)` collapse ... `Clarabel` KMS SDP containment".

**Code.**
- W12/test_wave12_pillar3.py:94, 103, 110: `assert o["satisfies_MSS"] is True` reads a stored boolean.
- W12/test_wave12_pillar3.py:272: `2.50 <= x_c <= 2.98` brackets the observed 2.592–2.955.
- W12/test_wave12_pillar3.py:278-286: strict ordering of single first-grid points (see P3-m8).

**Reproduction.** `python3 probes_pillar3.py --only tests`, then read `probes.tests.result`.

**Observed.** 7 tests pass in 28 s and git status is unchanged. **77 of 97** asserts compare committed JSON values against windows. None of the tests can detect P3-C1–C3 or P3-M1–M5.

**Why it matters.** The suite checks that the JSON agrees with itself, not that the claims hold.

**Remediation.** Add live, must-fail tests:
- a grid-refined OTOC with the harmonic null;
- rescaled-ED KMS containment, which must fail;
- an ED cutoff ladder;
- seed-ensemble cliff fits.

### P3-M8: the scar count depends on analysis choices, and the control is not energy-matched (MAJOR)

**Claims.**
- W12/report.md:98: "6 eigenstates with overlap `> 0.005` exceed `3 sigma` (bulk MAD)".
- W12/report.md:86 and 98: "the matched-energy trivial-well `p_3 = 0` control".
- SYN:19: "sustains `6..7` bulk-MAD outliers (`> 3 sigma`, peak `8.11 sigma`)".

**Code.**
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:181-329 computes bulk-MAD $z$ scores.
- W12/module3c_eth_fuzzy_scars_vs_kms_sdp.py:211: `target_E_ctrl = max(E_fuzzy, float(ev[min(25, len(ev) - 1)]))`.

**Reproduction.** `python3 probes_pillar3.py --only scars`, then read `probes.scars.result.sensitivity`, `.std_z` and `.live_Ncut64`.

**Observed.**
- **The headline number reproduces:** 6 states, max $z=8.112$.
- **The count is not robust:**
  - Varying the window half-width $\{0.5,1,2\}$, the overlap threshold $\{0.002,0.005,0.01,0.02\}$ and self-exclusion gives **3 to 8** high-overlap states above $3\sigma$.
  - Among low-overlap, non-scar states, **3.4–5.6%** exceed $3\sigma$ (15–25 states). A Gaussian would give 0.27%.
  - With the standard SD-based $z$, only **1** high-overlap state exceeds $3\sigma$.
- **The control is not energy-matched:**
  - $E_{fuzzy}=34.80$ with $\sigma_E=15.5$.
  - The code targets $\max(E_{fuzzy},E_{25})=52.21$ and picks a control with $E=47.36$ ($\sigma_E=17.5$), a mismatch of **+12.56**.
  - A candidate with $E=35.94$ was available.

**Why it matters.**
- "6..7 scars above $3\sigma$" is one point in a 3–8 range, against about 20 equally anomalous non-scar states.
- The "matched-energy" control sits 0.8 $\sigma_E$ higher in energy, which biases the contrast in $F_{\max}$ (0.875 vs 0.286).

**Remediation.**
- Pre-register the window and threshold, and report the null rate.
- Use a permutation baseline.
- Match the control's energy and variance to the fuzzy state.

---

## MINOR

- **P3-m1 (counting).**
  - W12/report.md:13 and :102 say "24"; SYN:19 and :31 say "27".
  - There are actually 30 values over 11 thermal states (`probes.kms.result.n_values`, `n_thermal_states`).
  - Fix: write "30 values / 11 states".
- **P3-m2 ($h$-drop range).**
  - W12/report.md:140 says both quantities "plunge by `3.3x..5.6x`".
  - The $h$ drop ratios are 2.88–5.39, and three curves are below 3.3: N6/0.25 2.88, N6/0.50 3.01, N4/0.50 3.07 (`fits_from_committed_json.hKS_drop_range`).
  - Fix: quote separate ranges.
- **P3-m3 ($\gamma_N$ target and finite-time bias).**
  - W12/report.md:140 says "`gamma_N = -0.549` ... vs `-0.500`".
  - For $N\in\{4,6,8,12\}$ the exact $(N^2-1)^{-1/4}$ slope is **-0.513**.
  - Reseeded K=1 cliffs give $\gamma$ of -0.541, -0.551, -0.543 at the committed $T$ (mean -0.545, SD 0.005), but -0.521, -0.519, -0.525 at $2T$ (mean -0.521, SD 0.003).
  - $\gamma$ therefore moves toward -0.513 by about 5 seed-SDs when the integration time doubles (`probes.cliff_seed_and_time.result.fits_by_seed`).
  - Fix: compare against -0.513 and state the finite-time bias.
- **P3-m4 (cutoff cherry-pick).**
  - W12/report.md:13 and SYN:19 quote $F_{\max}=0.8751$ and a peak of $8.11\sigma$, taken at $N_{cut}=64$, which is the maximum of the ladder.
  - The ladder at $N_{cut}$ = 52 / 64 / 72 / 80 gives $F_{\max}$ = 0.768 / 0.875 / 0.839 / 0.817 and $z$ = 6.94 / 8.11 / 7.84 / 7.47.
  - Fix: quote 0.817 and 7.47 at $N_{cut}=80$, and note the remaining drift.
- **P3-m5 ("radial breather").**
  - W12/report.md:98 says "Myers fuzzy-sphere breather frequency `4 * mu`"; SYN:19 says "radial fuzzy-sphere breather".
  - The harmonic expansion of the BPS potential about $X_i=cJ_i$ gives:
    - a radial mode at $\omega=\mu$;
    - five $\ell=2$ modes at $2\mu$;
    - $\ell=1$ modes that are pure gauge.
  - Predictions vs observation:
    - $E_{v0}=5.5\mu=24.75$; observed 24.537.
    - The $J=0$ two-quadrupole spacing is $4\mu=18$; observed 17.613.
  - The tower (states at $E-E_{v0}$ = 0, 3.92$\mu$, 7.83$\mu$, 11.79$\mu$) is therefore a quadrupole-pair ladder. The radial one-quantum state at $+0.90\mu$ has overlap only 0.063.
  - The fuzzy state is level index 1, at the bottom of the spectrum, not "inside the chaotic bulk".
- **P3-m6 (revival mean equals IPR).**
  - W12/report.md:98 lists "mean `0.3624` for `t >= 5`" and "inverse participation ratio `0.3624`" as separate evidence.
  - For a non-degenerate spectrum the long-time mean fidelity *is* the IPR: 0.36240 vs 0.36236, and for the control 0.0610 vs 0.0607. They are one fact.
- **P3-m7 (non-BPS wording).**
  - SYN:57 says non-BPS "hits Fock truncation at `mu >= 3.5`".
  - $\mu=2.5$ is also unconverged ($dE_0=0.193$, which W12/report.md:181 reports).
  - Fix: write $\mu\ge2.5$.
- **P3-m8 (single-trajectory numbers without error bars; weak N=4 monotonicity).**
  - Claims: W12/report.md:140 and SYN:19 state "increase monotonically with `eps` (`0.245 -> 0.304 -> 0.323` at `N=4`)" and "restoring clean monotonic" (SYN:43). W12/module3d_scar_convergence_and_myers_transition.py:226 uses `hks[0]`, i.e. first-grid points at different $\mu$ (0.6, 0.7, 0.8).
  - Pooled escaped committed points at N=4 give Welch $t=$ **0.08** for $\varepsilon$ 0.25 to 0.5 (means 0.2672 and 0.2688). At the common $\mu=0.9$ the order reverses: 0.2675 vs 0.2537.
  - Reseeding the first-grid points (4 seeds each) supports the trend at about 2–3$\sigma$:
    - $h/N^2$ = $0.260\pm0.018$, $0.294\pm0.026$, $0.336\pm0.009$; Welch $t$ = 2.16 and 2.99.
    - N=6: $t$ = 3.08 and 8.23.
  - Single-trajectory scatter at N4 $\mu=0.7$:
    - seed SD 7.4% for $\lambda_{\max}$ and 11% for $h$;
    - $T\times2$ changes $h$ by 11%;
    - warm-up $\times2$ changes $\lambda$ by 8.9%.
  - At N6 $\mu=0.5$, $T\times2$ changes $\lambda$ by 13.6%.
  - Four-digit $\lambda_{\max}$ and $h$ values, such as the Stage 1 N-convergence table at W12/report.md:59-66, carry about 7–14% sampling error that is not stated.
  - Fix: use seed ensembles and quote error bars.

---

## VERIFIED_PASS

- **P3-V1 (energy and Gauss drift).** Rescanning every committed row reproduces the claims exactly:
  - Stage 1 (36 runs): `max_rel_dE` = 8.711e-9 and $\|G\|$ = 1.5417e-12.
  - Stage 2 (63 runs): 3.5348e-9 and 1.9853e-12.
  - Live runs stay at $\le1.3\times10^{-9}$ and $\le1.2\times10^{-13}$ under every variant.
- **P3-V2 (bit reproducibility).** Re-running the committed K=32 N=4 sweeps gives max $|\Delta\lambda|$ = max $|\Delta h|$ = **0.0** over all 24 grid points ($\varepsilon$ = 0.25, 0.5, 1.0).
- **P3-V3 (integrator numerics of $\lambda_{\max}$).**
  - At N4 $\mu=0.7$: $dt/2$ changes it by 0.000%, `qr_every` 10 by 0.18% and `qr_every` 50 by 0.89%.
  - At N6 $\mu=0.5$: $dt/2$ changes it by 0.000%.
  - Finite-time sampling scatter is a separate issue, covered in P3-m8.
- **P3-V4 (Myers cliff collapse).** All 6 fine curves (N4 at three $\varepsilon$, plus N6, N8, N12) were re-run with 3 seeds, at $T$ and $2T$, with K=1.
  - $x_c$ spans **2.589–2.889** at $T$ and **2.643–2.870** at $2T$ (18 curve-seed values each), against the claimed 2.592–2.955. Only two values (2.589, 2.590) fall marginally outside.
  - The seed-0 escape flags match the committed ones on every curve.
  - $\beta_\varepsilon(N{=}4)$ per seed is 0.242/0.250/0.281 at $T$ ($0.258\pm0.021$) and 0.244/0.258/0.253 at $2T$ ($0.251\pm0.007$), consistent with 1/4.
  - The collapse at $x_c\approx0.8\times128^{1/4}$ is robust.
- **P3-V5 (parity mixing).** The parity-mixed $\langle r\rangle=0.4156\pm0.0161$ agrees with a Monte Carlo superposition of independent GOE blocks of sizes 1041 and 865: $0.4198\pm0.0068$ over 12 draws. The literature value for equal blocks is 0.4234. The symmetry-resolution argument holds.
- **P3-V6 ($\langle r\rangle$ is GOE-consistent with honest errors).**
  - $\mu=0$: $0.5402\pm0.0146$ ($z=+0.65$ against 0.5307).
  - $\mu=1$: $0.5267\pm0.0129$ ($z=-0.31$).
  - The same energy window gives 0.5422 at $N_{cut}=72$ and 0.5251 at 84.
  - The evidential caveat in P3-M2 still applies.
- **P3-V7 (scar ED and analytic anchors).**
  - The live $N_{cut}=64$ ED reproduces $F_{\max}=0.87509$, control 0.28562, 6 states above $3\sigma$, and max $z=8.1123$.
  - $E_0=20.2500=9\mu/2$.
  - $E_{v0}=24.537$ against the harmonic 24.75, and the spacing is 17.613 against $4\mu$, consistent with P3-m5.
- **P3-V8 (Lean compiles).**
  - A scratch copy compiles with Lean 4.36.0 in 19.8 s, with 0 warnings, 0 errors and 0 `sorry` outside comments. The single textual "sorry" is in the header comment at line 6.
  - The axiom footprints match W12/report.md:163-168: `[propext, Classical.choice, Quot.sound]` for five theorems, and none for the Gauss theorem.
- **P3-V9 (non-BPS headline numbers).**
  - No $F_{\max}$ or $E_0$ figure in the report or the synthesis comes from the three rows with $dE_0>10^{-3}$.
  - The only cited value from those rows is $dE_0=0.193$ itself (`probes.nonbps.result.numbers_from_unconverged_rows_cited`).
- **P3-V10 (committed suite is read-only).** Running `pytest test_wave12_pillar3.py` from a temporary working directory gives 7 passed in 28 s. `git status` is identical before and after, and no files are left behind.
