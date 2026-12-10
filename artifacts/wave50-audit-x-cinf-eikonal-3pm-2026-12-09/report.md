# W50-XCINF-EIKONAL: cross-family audit of W49-CINF-EIKONAL-3PM

**Frozen audit verdict: `AMENDED`.** The reducer frozen at Task-0 (`ccbb33ec`, [verdict.py](verdict.py), [design_gate.json](design_gate.json)) returns `AMENDED` with nine amendment triggers (A1, A2, A3, A4, A5, A7, A9, A11, A13), no refutation trigger and no invalidity trigger ([verdict.json](results/verdict.json)). Every W49 headline number we rebuilt or re-measured falls inside W49's own tolerances. When the audit's measurements are fed back into W49's unchanged `verdict.py` (repair sets F1, F2, F3, F123), it still returns `UNIFIED_EIKONAL_CINF_3PM_VERIFIED`. The amendments are about what W49's numbers mean. Four are substantive:

1. **The box root-cause claim fails (A3).** W49 says Wave 48's negative delay came from double-counting $i\delta_0^2$ and from an unresolved quadrature. Correcting both leaves the delay negative ($-510.9/M_P$ in the Wave 48 model, $-516.9/M_P$ in W49's own $C^\infty$ model at $\alpha=1000$, $b=R_s$, $M=0.632\,M_P$). The positive W49 delay comes from dropping the model's one-loop box altogether.
2. **The dropped one-loop remainder is neither the inserted 2PM term nor unitarity-neutral (A4, A5).** Its real part differs from $\delta_1^{\rm 2PM}$ by a factor between $1.21$ and $6.3\times10^{6}$ (relative). Its imaginary part is $+0.68$ (scaled) at $\alpha=1$, an absorptive piece W49 drops, and $-0.97$ at $\alpha=1000$, a sign that $|S|\le1$ cannot accommodate.
3. **Positivity is carried by the IR-sensitive universal Shapiro term (A7).** Removing $G_N s K_0(\mu b)$ leaves $\min(\text{delay}+\text{error}) = -2.31/M_P$, negative in 1,565 of 1,600 $(\alpha, M)$ cells. Raising the IR regulator to $\mu^2 = 10^{-4}M^2$ turns the full W49 delay negative at $\alpha = 1.90$ to $2.21$ for $M \ge 0.45\,M_P$, where $s/\mu^2 \approx 2\times10^{4}$ and $\mu b \le 4.7\times10^{-3}$.
4. **The "all-$\alpha$" species ceiling is a horizon value (A13).** W49 states $\Lambda_{\rm sp,\infty}(100.5) = 4.76005\times10^{16}$ GeV. Its binding $\alpha$ equals the horizon at every W49 horizon, and on W49's own eikonal domain ($\alpha \le 1000$) the root falls to $0.00431\,M_P$, 4.5 times below the $0.01943\,M_P$ rung used for W49's trans-Planckian claim.

Two further amendment triggers are scope findings. The 3PM slope reaches 19% of the 1PM slope at $M = 0.632\,M_P$ (A11). The remaining triggers concern the report itself: 2 unsourced numbers (A1), 40 tautological or hard-coded fields (A2), and proof language at report.md lines 47 and 59 (A9).

All Spark evidence comes from run `cf36e786-bd50-49c3-b6ba-92034a3899d9` on spark-0808: 4,502 tasks, 0 errors, 322 s, peak summed RSS 684.6 MB, \$0 ([spark_ledger.json](results/spark_ledger.json)).

## Audited object and custody

| Item | Value |
|---|---|
| Audited lane | `exploratory/wave49_cinf_eikonal_3pm_bridge/` (author gemini-4-neon-xhigh) |
| Merge on main | `731667c77a853149b5156509b66de45c74ccb138` (PR #86) = `origin/main` at audit start |
| Lane commit / W49 Task-0 | `81de0468…` / `8e8ddab6…` |
| Merged lane tree = lane-commit tree | yes |
| W49 Task-0 bytes (design gate, verdict, gate tests) at merge | identical |
| W49 `reproduce.py --check` (isolated `python -I -B` child, fresh no-hardlinks clone at the merge) | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` |
| W49 pytest | 22 passed |
| W49 Lean (lean -j1, pure Init) | 14 theorems, 14/14 live mutations killed. W49's checker never runs `#print axioms`; the audit's own run finds `propext` and `Quot.sound` in two theorems and no axioms in the other twelve |
| W49 integrity manifest and mirror | match |
| Forbidden ancestors (`c3c4dca4`, `a0a5f688`, `417c8bef`, `1f63a926`) | absent from the W49 merge and from this audit branch (`merge-base --is-ancestor` exit 1 for each) |
| Audit Task-0 freeze | `ccbb33ec`; the three Task-0 files are byte-unchanged at the final commit |

Records: [custody.json](results/custody.json) and [static.json](results/static.json). No W49 module is imported into an audit process when W49 itself is checked. The W49 replays, the W49 reducer runs (repair sets) and the AMD-01 scoring all run in isolated children inside fresh clones.

**Static audit (A2, A9).** [static.json](results/static.json) lists 40 fields whose W49 value is fixed by construction rather than measured: 11 literal-gated fields, 11 Lean literals, 10 self-referential checks and 8 hard-coded inputs. One example is the `eft_live.py` lines 87 to 95 coupling vector scored as "live". W49's report uses proof language for finite-grid checks at line 47 ("step-halving proof … refuting both $O(1)$ kinks and $O(h^{-1/2})$ cusps", from two step sizes at four $\alpha$) and at line 59 ("These results certify …").

**Printed numbers (A1).** 251 numbers printed in W49's report.md were matched to committed records: 0 mismatches and 2 unsourced. The unsourced pair is the snapshot archive gzip sizes 1,788,410 and 1,788,427 bytes on line 9, which appear in neither the ledger nor the run log ([report_numbers.json](results/report_numbers.json)). Three printed comparisons match their sources but need care. W49's table on line 39 sets Wave 48's $+0.01785$, the sub-ceiling minimum over $E \in [0.01, 20]\,M_P$, against W49's $+3.41\times10^{-5}$, the minimum over all $\alpha$ including $E < 0.01\,M_P$; over that domain Wave 48 also gives $3.409\times10^{-5}$. "Through $n = 40$" on line 17 samples $n \in \{1, 2, 3, 5, 10, 20, 40\}$, and the "91 uniform steps" on line 19 are 91 points, or 90 steps.

## Probe 1: kernel rebuild, partial waves, AMD-01 and the species ceiling

High-precision rebuild ([p1_rebuild.json](results/p1_rebuild.json)). Each entry is a relative error and sits below its frozen amendment tolerance in [design_gate.json](design_gate.json):

| Quantity | Audit vs W49 | Frozen amend / refute |
|---|---|---|
| $Z_\infty$ of the $[1.0, 2.5]$ Friedrichs bump (audit 0.33299536212605957836…) | $1.8\times10^{-15}$ | $10^{-14}$ / $10^{-9}$ |
| Bump endpoint values at $1.001$, $2.499$ ($3.2247\times10^{-163}$) | $4.0\times10^{-11}$ | $10^{-10}$ / $10^{-3}$ |
| $S_{\rm UV}^\infty$ Hilbert transform | $2.2\times10^{-14}$ | $10^{-12}$ / $10^{-8}$ |
| Residues $1/((n-1)!\,n!)$ | $2.5\times10^{-61}$ | $10^{-50}$ / $10^{-12}$ |
| Cauchy Taylor extraction | $5.7\times10^{-17}$; extracted $|c_{hh}| = 4.9\times10^{-78}$ | $10^{-12}$ / $10^{-6}$ |
| $c_2[1..250]$ | $6.4\times10^{-13}$ (worst at $n = 230$) | $10^{-12}$ / $10^{-6}$ |
| Species root at the 100.5 horizon (250 levels) | $1.9\times10^{-6}$ (audit $4.760039\times10^{16}$ GeV, W49 $4.760048\times10^{16}$ GeV); worst over the five horizons $2.9\times10^{-6}$ (60.5) | $10^{-5}$ / $10^{-2}$ |

$c_{R^2} = 0$ is structural in both W49 and the audit: Gauss–Bonnet is topological in four dimensions, and $R^2$ and $\mathrm{Ric}^2$ are removable by field redefinition. The pure $s^2$ and $t^2$ coefficients of the extracted forward function are below $2.3\times10^{-76}$.

The exact values $c_2[1..4] = 1/7,\ 2/63,\ 199/18480,\ 1907/405405$ come from the weight $(1-4\theta) = P_1^{(0,2)}(1-2\theta)$ (Lean `jacobi_factor`, `c2_one` to `c2_four`). The identity quoted in the audit brief, $(1-\theta)^5 P_2^{(1,0)}(1-2\theta)$, gives $23/42,\ 17/168,\ \dots$ instead and does not describe W49's coefficients. W49's values are right and the brief's identity is not.

The $1.9\times10^{-6}$ species-root shift traces to W49's partial-wave coefficients, not to its $\tau_2$ sums. The audit $\tau$ with W49's partial waves gives $4.760048418\times10^{16}$ GeV, and W49's $\tau$ with the audit partial waves gives the audit root.

**Dense linear partial waves** ([dense_pw.json](results/spark/dense_pw.json)): 1,183 values of $\alpha$ in $[10^{-4}, 100.5]$ with at least 123 near each of $\alpha = 1, 2.5, 32, 100.5$. All integer $J \le 60$ and half-integer $2J \le 79$ were checked, 503,958 entries in total. There are 0 resolved negative eigenvalues. The minimum of (eigenvalue + 10 × error) is $1.0\times10^{-13}$, and the most negative raw eigenvalue, $-1.2\times10^{-15}$, sits inside its error.

**Live AMD-01 scoring** ([p1_amd01.json](results/p1_amd01.json)). W49's couplings were scored by the live `uv_eft_gate.py`; the bounds SHA-256 `eef277c3…` and gate source `613321b8…` were both verified. This was done in an isolated child, in both `dimensionless_M` and `physical_GeV`. The statuses match W49's records, the largest relative margin difference is 0.0, and the $M_P/2$ and $0.632\,M_P$ rungs are again `FAIL_CLOSED_INVALID`.

**Species ceiling versus the horizon (A13).** At every W49 horizon $\alpha_{\max} \in \{10.5, 20.5, 40.5, 60.5, 100.5\}$ the binding $\alpha$ equals the horizon: the root is still falling when the scan stops. Extending the same unchanged W49 criterion past 100.5 ([species.json](results/spark/species.json)) gives the following roots, with truncation shift $1.0\times10^{-14}$ between 1,000 and 2,000 levels at 1000.5:

| Horizon $\alpha$ | 150.5 | 200.5 | 300.5 | 500.5 | 700.5 | 1000.5 |
|---|---|---|---|---|---|---|
| Root (GeV) | $3.47\times10^{16}$ | $2.83\times10^{16}$ | $2.17\times10^{16}$ | $1.58\times10^{16}$ | $1.29\times10^{16}$ | $1.049\times10^{16}$ |

The value at 1000.5 is $0.00431\,M_P$. W49's eikonal grid runs to $\alpha = 1000$ and its trans-Planckian sweep uses $M = 0.01943\,M_P$, so on W49's own domain the "sub-ceiling" rung sits above the ceiling. The report's phrase "our $C^\infty$ all-$\alpha$ SM48 ceiling $\Lambda_{\rm sp,\infty}(100.5)$" (line 20) describes a horizon-100.5 value.

![Species root versus horizon and dense linear partial waves](figures/fig6_species_and_partial_waves.png)

*Figure 6. (a) Species root $\Lambda_{\rm sp}/M_P$ at W49's horizons (W49 and audit rebuild) and beyond them (audit), against the $0.01943\,M_P$ trans-Planckian rung. (b) Minimum (eigenvalue + 10 × error) of the dense linear partial waves over all checked spins.*

## Probe 2: the unified phase $\delta_0^{C^\infty} + \delta_1^{\rm 2PM} + \delta_2^{\rm 3PM,ACV}$

### (a) The dropped one-loop box and $S = e^{2i\delta}$ unitarity

The audit harness reproduces W49's kernel exactly (replica relative difference 0.0) and verifies the iteration identity $\mathrm{Im}(i z^2) = \mathrm{Re}^2 z - \mathrm{Im}^2 z$, $\mathrm{Re}(i z^2) = -2\,\mathrm{Re}\,z\,\mathrm{Im}\,z$ numerically (0.0) and in Lean (`iter_re`, `iter_im`). It then evaluates the model's one-loop box with log-mapped composite quadratures of 1,344 and 5,088 nodes. Following eq. (2.40) of arXiv 2104.03256, the iteration is $i\delta_0^2$ in the $\delta$ normalization and the remainder is $R = \delta_{\rm box} - i\delta_0^2$ ([p2_lit.json](results/p2_lit.json)).

**Wave 48 model** ([w48_control.json](results/w48_control.json); the harness reproduces the archived Wave 48 numbers to $\le 2\times10^{-12}$). The minimum delay at $\alpha = 1000$, $b = R_s$, $M = 0.632\,M_P$ is:

| Rule | Gauss–Legendre 128 | 256 | 384 | composite 1,344 | composite 5,088 |
|---|---|---|---|---|---|
| Box unsubtracted ($1/M_P$) | $-485.9$ | $-552.8$ | $-583.0$ | $-634.8$ | $-634.8$ |
| Box minus $i\delta_0^2$ ($1/M_P$) | $-362.0$ | $-428.9$ | $-459.1$ | $-510.9$ | $-510.9$ |

Resolving the quadrature makes the delay more negative, and subtracting the iteration leaves it negative. At $\alpha = 1$, $b = 10R_s$, $\mathrm{Im}\,\delta_0 = 0$, so the subtraction changes nothing ($-2.68$ at GL128, $-2.74$ resolved). W49's report line 46 says "Removing both defects cures every failure". The defects it names are the double-counted $i\delta_0^2$ and the unresolved $q^{-2}\ln(q/\mu)$ peak, and removing them does not cure the failure. What removes the negative delay is dropping the box (A3).

**W49's own $C^\infty$ model** ([box.json](results/spark/box.json)). 220 anchors were evaluated: 11 values of $\alpha$ from $10^{-3}$ to 1000, 5 masses and $b/R_s \in \{1, 2, 5, 10\}$. Of these, 212 are resolved, meaning the two quadratures agree to $10^{-6}$. On the 212 resolved anchors:

- With the box kept and the iteration subtracted, 52 anchors have (delay + error) $< 0$. The minimum at the Wave 48 anchor is $-516.9/M_P$, or $-643.3/M_P$ unsubtracted. W49's phase is positive at all 212 (for example $+20.36/M_P$ at that anchor).
- The real remainder $\mathrm{Re}\,R$ differs from W49's inserted $\delta_1^{\rm 2PM} = G^2 s/[\pi(b^2+M^{-2})]$ by a relative factor of at least $1.21$ and at most $6.3\times10^{6}$. The inserted term is not the model's 2PM remainder (A4). The literature has no classical massless 2PM phase, and arXiv 2104.03256 eq. (2.23) places the quantum one-loop piece in the prefactor $1 + 2i\Delta_1$ rather than in the phase.
- The scaled $\mathrm{Im}\,R$ ranges from $-0.975$ to $+0.677$. At the $\alpha = 1$ Wave 48 anchor it is $+0.63$ to $+0.68$: a positive absorptive part that W49 discards. At $\alpha = 1000$ it is $-0.969$: kept in the exponent, it would give $|S| > 1$ (A5). Dropping the box therefore discards absorptive terms where they are allowed. At $\alpha = 1000$ the model's own box is not unitarity-consistent in the first place.

![Box root cause](figures/fig1_box_root_cause.png)

*Figure 1. (a) Wave 48 model at the failing anchor: resolving the quadrature lowers the delay and subtracting $i\delta_0^2$ leaves it negative. (b) W49's $C^\infty$ model at $b = R_s$, $M = 0.632\,M_P$: W49's phase (box dropped) against the model box with and without the iteration. Open markers are anchors whose two quadratures differ by more than $10^{-6}$.*

### (b) Regulator, IR and crossing dependence

Fourteen variants each change one analytic term on W49's grid: 320 values of $\alpha$ in $[10^{-4}, 1000]$, 5 masses and 64 impact ratios, 102,400 points per variant ([variants.json](results/spark/variants.json)). The unmodified phase (v0) reproduces W49's committed minima on W49's own 132-$\alpha$ ladder exactly (relative difference 0.0, [v0_control.json](results/spark/v0_control.json)). W49's $\min(\text{delay} - \text{error})$ is $3.41\times10^{-5}/M_P$.

| Variant group | $\min(\text{delay} + \text{error})$ over the grid ($1/M_P$) |
|---|---|
| Drop $\delta_1^{\rm 2PM}$, drop $\delta_2^{\rm 3PM}$, drop both, flip the sign of $\delta_1^{\rm 2PM}$ | $3.41\times10^{-5}$ each |
| 2PM regulator $b^2 + cM^{-2}$, $c = 0.25$ or 4; 3PM cut-off $M \to 2M$ or $M/2$; 3PM IR $\mu \to 10\mu$ | $3.41\times10^{-5}$ each |
| IR $\mu^2 = 10^{-10}, 10^{-8}, 10^{-6}\,M^2$ (W49: $10^{-12}$) | $3.16$, $2.91$, $2.67\times10^{-5}$ |
| IR $\mu^2 = 10^{-4}\,M^2$ | $-0.139$ |
| Remove the universal 1PM Shapiro term $G_N s K_0(\mu b)$ | $-2.31$ |

The inserted 2PM and 3PM terms and their UV regulators do not move the binding minimum. Positivity sits on the universal 1PM term. With it removed, 1,565 of the 1,600 $(\alpha, M)$ cells are negative, and the worst is at $\alpha = 1000$, $M = 0.45\,M_P$.

The $\mu^2 = 10^{-4}M^2$ negatives fall into two groups. Four cells at $\alpha = 1.05\times10^{-4}$ ($s/\mu^2 = 1.05$) sit next to the s-channel pole $s = \mu^2$ of W49's kernel. The ladder point $\alpha = 10^{-4} = \mu^2$, where the kernel divides by zero, is excluded (decision D21). Seven cells at $\alpha = 1.90$ to $2.21$ with $M = 0.45$ and $0.632\,M_P$ have $s/\mu^2 \approx 2\times10^4$ and $\mu b \le 4.7\times10^{-3}$, inside the IR regime. Both the nonuniversal variant alone and these seven cells fire A7.

Our reading, an inference rather than a measurement, is that in four dimensions the universal Shapiro delay grows like $\ln(1/\mu b)$. A positivity margin that rests on it moves with the IR regulator.

![Regulator dependence](figures/fig2_regulator_dependence.png)

*Figure 2. Minimum over W49's grid of (delay + finite-difference error) with one analytic term changed at a time. The dashed line is W49's own $\min(\text{delay} - \text{error})$.*

### (c) Ultra-fine step halving at the switchover points

The probe uses 128 impact points (116 log-spaced in $[1, 10]R_s$ plus 12 within $10^{-2}$ of the horizon), 5 masses and 14 first-order levels from $h = 10^{-3}$ to $1.2\times10^{-7}$ ([boundary.json](results/spark/boundary.json)):

| $\alpha$ | worst resolved halving ratio | finest resolved first-order gap | max second-order gap | phase gap (scaled) |
|---|---|---|---|---|
| 1.0 | 0.5004 | $5.7\times10^{-7}$ | $1.0\times10^{-8}$ | $1.2\times10^{-4}$ |
| 2.5 | 0.5007 | $9.6\times10^{-7}$ | $7.6\times10^{-7}$ | $3.4\times10^{-4}$ |
| 25.0 | 0.5017 | $3.7\times10^{-7}$ | $2.2\times10^{-8}$ | $4.0\times10^{-4}$ |
| 32.0 | 0.5003 | $2.9\times10^{-7}$ | $2.2\times10^{-7}$ | $4.0\times10^{-4}$ |

All four are inside the frozen tolerances (ratio $\le 0.65$, gaps $\le 10^{-4}$, phase gap $\le 5\times10^{-3}$). The one-sided slope gap falls linearly in $h$ to within a factor of 10 of its rounding estimate, as a $C^1$ phase should.

At $\alpha = 2.5$ the gap between the two second-order one-sided slopes stops shrinking near $2.1\times10^{-7}$ for $h \le 10^{-4}$. A local follow-up ([boundary_diag.json](results/boundary_diag.json), [boundary_diag.py](boundary_diag.py)) locates it in the $hh_{++}$ channel at $M = 0.632\,M_P$, $b = 10R_s$. Raising W49's spectral order from 16 to 32 removes the plateau: the gap falls by a factor of 8 per halving, to $2.2\times10^{-10}$ at $h = 1.25\times10^{-5}$. It is a quadrature artefact of W49's production setting at the bump's upper edge, about 500 times below the gate, and not a property of the $C^\infty$ phase.

![Boundary step halving](figures/fig3_boundary_step_halving.png)

*Figure 3. Scaled one-sided slope gaps against the relative energy step at the four switchover points. Open circles are levels within 10× of the rounding estimate. Triangles are the spectral-order-32 follow-up.*

### (d) Dense and trans-Planckian sweeps

**Dense grid** ([dense_e2.json](results/spark/dense_e2.json)): 1,019 values of $\alpha$ in $[10^{-4}, 1000]$, 5 masses and 96 impact ratios in $[1, 10]R_s$, 489,120 points. All 5,095 $(\alpha, M)$ rows reach $b = R_s$. Results:

- Sub-ceiling $\min(\text{delay} - \text{error})$: $3.41\times10^{-5}/M_P$.
- Heavy-rung minimum: $1.84\times10^{-3}/M_P$.
- Largest $S^\dagger S$ singular excess: $1.8\times10^{-15}$.
- Minimum scaled absorption: 0.
- Quadrature checks: 655, worst $8.3\times10^{-7}$.

**Trans-Planckian sweep** ([tp.json](results/spark/tp.json), [tp_junction.json](results/spark/tp_junction.json)): 210 values of $\alpha$ from 1000 to $1.059\times10^{6}$ ($E$ from $0.61$ to $20\,M_P$ at $M = 0.01943\,M_P$), 26,880 points. Results:

- $\min(\text{delay} - \text{error})$: $0.6924/M_P$, as W49 reports.
- Largest singular excess: $-6.7\times10^{-3}$ (a strict contraction).
- Minimum absorption: $1.7\times10^{-3}$.
- Quadrature: worst $7.1\times10^{-4}$.
- Smear overlap at $\alpha = 1000$: $4.6\times10^{-14}$.
- Switchover junction: phase gap $1.4\times10^{-15}$; slope gap $7.5\times10^{-5}$, equal to its own finite-difference error and therefore unresolved.

![Dense and trans-Planckian sweeps](figures/fig4_dense_grid_and_transplanckian.png)

*Figure 4. (a) Minimum over impact parameters of (delay − error) on the dense grid for the five masses. (b) The trans-Planckian sweep at $M = 0.01943\,M_P$ with W49's rows.*

## Probe 3: 3PM saddle, coupled helicity block and W49's reducer

**Saddle** ([saddle.json](results/spark/saddle.json)). Six configurations are used. Each is asymptotic ($|k_1 - 1| \le 10^{-5}$) with a step-size and subset jackknife $\sigma(c_3) \le 3.3\times10^{-5}$; three further configurations fail one of those two tests and are not used. In these six, $\Theta_{\rm 3PM}/(R_s/b_J)^3$ has its worst case at $1.3333637$, a relative error of $2.3\times10^{-5}$ against $4/3$ (tolerance $10^{-4}$; W49 reported $1.333344$). The $b_e$ and $\sin$ conventions give $2.33335$ and $2.00002$ against $7/3$ and 2. Lean gives $2k_3 - \tfrac{2}{3}k_1^3 = 4/3$ for both $b_J$ forms, and $7/3$ and $2$ for the others. The literature check matches the 3PM normalization $\mathrm{Re}\,2\delta_2 = 4G^3s^2/b^2$ (arXiv 2008.12743 eq. 3.8) and the $b_J$ coefficient (arXiv 2104.03256 eqs. 2.36–2.37) ([p2_lit.json](results/p2_lit.json)).

**Coupled $3\times3$ helicity block** ([ws.json](results/spark/ws.json)): 330 values of $\alpha$ interleaved with the dense grid, 5 masses and 64 impact ratios, 105,600 points. The Wigner–Smith matrix $Q = -iS^{-1}\partial_E S$ and W49's eigenvalue-of-$\partial_E\mathrm{Re}\,\delta$ definition agree:

- Minimum eigenvalue: $3.45\times10^{-5}/M_P$ under both definitions.
- Points where Wigner–Smith is negative and W49's definition positive: 0.
- Largest relative gap between the two: $1.05\times10^{-3}$.

A10 does not fire.

**PM ordering (A11).** The ratio of the 3PM slope to the 1PM slope in $b$ reaches $0.190$ at $\alpha = 1000$, $M = 0.632\,M_P$. In 46 of the 5,095 $(\alpha, M)$ cells it exceeds the frozen 0.1, all at $M = 0.632\,M_P$ and $\alpha \ge 469$. There the truncation at 3PM is not small, and W49's grid reaches $b = R_s$.

![Saddle and coupled block](figures/fig5_saddle_and_coupled_block.png)

*Figure 5. (a) Relative deviation of the cubic deflection coefficient from its target in three conventions for the six configurations used. (b) Lowest coupled-block delay eigenvalue, minimum over the five masses: W49's definition and the Wigner–Smith matrix.*

**W49's unchanged reducer under repair sets** ([repair_sets.json](results/repair_sets.json)). W49's `verdict.py` was run in a `python -I -B` child inside a fresh clone at the merge. Its bytes were checked against git, and no W49 module was loaded in the parent.

| Set | Inputs replaced with audit measurements | W49 label |
|---|---|---|
| F0 | none (committed W49 records) | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` (= committed) |
| F1 | P1 kernel values, dense partial waves, species roots, AMD-01 scores | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` |
| F2 | dense-grid minima, boundary records, trans-Planckian sweep, quadrature errors | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` |
| F3 | saddle coefficient, coupled-block minima | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` |
| F123 | all of the above | `UNIFIED_EIKONAL_CINF_3PM_VERIFIED` |

W49's reducer does not test the box, IR, PM-ordering or horizon questions, which is why the amendments do not reach its label.

## Trigger table

| Trigger | Fired | Measured | Frozen rule |
|---|---|---|---|
| R1 custody | no | all custody checks pass | any custody failure |
| R2 repair flip | no | F1, F2, F3, F123 keep W49's label | any repair set changes it |
| R3 dense partial waves | no | 0 resolved negatives; min $1.0\times10^{-13}$ | resolved negative |
| R4 dense eikonal | no | minima $3.41\times10^{-5}$ and $1.84\times10^{-3}$; excess $1.8\times10^{-15}$ | delay $\le 0$, excess $> 10^{-9}$, … |
| R5 boundary | no | table above | ratio $> 0.65$ or gaps $> 10^{-4}$ |
| R6 trans-Planckian | no | $0.6924$; excess $-6.7\times10^{-3}$ | delay $\le 0$, … |
| R7 rebuild | no | Probe 1 table | above the refute tolerances |
| R8 saddle | no | rel. error $2.3\times10^{-5}$ | $> 10^{-4}$ |
| A1 report numbers | **yes** | 2 unsourced | any mismatch or unsourced |
| A2 tautology | **yes** | 40 records | any |
| A3 box root cause | **yes** | $-516.9/M_P$ after subtraction | $< 0$ |
| A4 2PM underived | **yes** | $6.3\times10^{6}$ | $> 0.5$ |
| A5 absorptive dropped | **yes** | $+0.677$ | $> 10^{-9}$ |
| A6 inserted terms | no | $3.41\times10^{-5}$ | any inserted-term variant $< 0$ |
| A7 IR dependence | **yes** | $-0.139$ ($\mu^2 = 10^{-4}$), $-2.31$ (no 1PM term) | any IR-group variant $< 0$ |
| A8 UV regulators | no | $3.41\times10^{-5}$ | any regulator variant $< 0$ |
| A9 proof language | **yes** | report.md lines 47, 59 | any hit |
| A10 Wigner–Smith | no | both $3.45\times10^{-5}$ | WS $< 0$ while W49 $> 0$ |
| A11 PM scope | **yes** | 0.190 | $\ge 0.1$ |
| A12 rebuild precision | no | all below amend tolerances | between amend and refute |
| A13 species scope | **yes** | binding = horizon at every horizon; $0.00431\,M_P$ at 1000.5 | either condition |
| A14 literature | no | 3PM and $b_J$ normalizations match | mismatch |
| A15 AMD-01 acceptance | no | acceptance holds | fails |

## Spark compute ledger

| Run | Snapshot | Outcome |
|---|---|---|
| `e8a5756c-e854-4260-bc8a-b1beb9b4411c` | `248dd55d` | Cancelled after 42 min with no completed task. A local replay of the first 30 queued tasks finished 25 in 76 s. The stall's cause on the host was not established. |
| `65c36161-f91b-4915-805d-76321f1f136b` | `c89b71d6` | 4,502 tasks in 332 s. One task error: the $\mu^2 = 10^{-4}$ variant at $\alpha = 10^{-4}$ divides by zero. Not used for evidence. |
| `cf36e786-bd50-49c3-b6ba-92034a3899d9` | `d2815b50` | **Used.** 4,502 tasks, 0 errors, 322 s, peak summed RSS 684.6 MB, 3 workers, OMP/OpenBLAS 2 threads, MemAvailable 18,824,828 KiB at admission, aarch64, \$0. All 12 payloads pass SHA-256 transport checks. |

Snapshots `c89b71d6` and `d2815b50` carry only this lane plus read-only pinned W49 dependencies on the compute-only base `1f63a926`. The final archive is 387,181 bytes gzipped. The compute-only base is not an ancestor of this research branch.

Between runs `65c36161` and `cf36e786`, 11 of the 12 payloads are byte-identical. `variants.json` differs only by the added `excluded_pole` record (D21, D22). The experiment is `62456a09-35a0-4410-aa85-c6afd6f25887`, and the run ledger records it by its name `w50-xcinf-eikonal-spark-audit-sweep` (D23).

## Lean

[Wave50Audit.lean](lean/Wave50Audit.lean) runs under Lean 4.36.0 with `lean -j1`, no imports and pure Init ([lean_check.json](results/lean_check.json)):

- 20 theorems, 0 `sorry`, 0 warnings.
- `#print axioms` lists only `propext`, `Classical.choice` and `Quot.sound`.
- 30 of 30 semantic mutations are killed.

The theorems cover:

- the iteration identities (`iter_re`, `iter_im`, `iter_real_input`);
- the cubic deflection coefficients in the $b_J$ cos/tan, $b_e$ and $\sin$ forms (`bJ_cos_cubic`, `bJ_tan_cubic`, `bJ_forms_agree`, `be_cubic`, `sinForm_cubic` and the coefficient lemmas);
- the $c_2$ Jacobi weight and $c_2[1..4]$;
- the centered energy-step map $\alpha \to \alpha(1 \pm h)^2$ (`energy_step`, `energy_step_unique`);
- the unit instances and a monomial integration lemma.

## Decisions

[decisions.tsv](decisions.tsv) records D01 to D25. The decisions taken after the Task-0 freeze are:

- D20: the cancelled first run.
- D21: the $\mu^2 = \alpha$ pole exclusion, the only departure from a frozen variant definition, at one ladder point.
- D22: run selection.
- D23: the ledger experiment name.
- D24: the boundary follow-up.
- D25: the two-group reading of the $\mu^2 = 10^{-4}$ negatives.

## Honest Open Limits

- **The box tested is W49's model box, not general relativity's.** A3 to A5 concern the one-loop box of W49's $C^\infty$ model and of the Wave 48 model, as built by the audit harness from W49's kernel. They are statements about W49's claims and its model. They say nothing about the full one-loop gravitational amplitude.
- **One variant point was excluded after the run.** At $\alpha = \mu^2 = 10^{-4}$ the frozen definition "W.MU2 = 1e-4 everywhere" divides by zero, and the point was excluded after the first sweep failed on it (D21). A7 fires without that variant, from the nonuniversal variant alone and from the seven deep-IR cells.
- **The IR reading is an inference.** That positivity rests on the $\ln(1/\mu b)$ Shapiro term is our interpretation of the variant table. The measured facts are the table entries.
- **No physical horizon is chosen.** The species roots past $\alpha = 100.5$ use W49's unchanged criterion with two level counts per horizon. The audit claims only that the root depends on the horizon, and that at W49's eikonal domain edge it lies below the trans-Planckian rung.
- **The first-run stall is unexplained.** The relaunch changed memory blocking, progress reporting and a per-task timeout together, so it does not isolate the cause of the stall in run `e8a5756c`.
- **Rounding estimates are heuristic.** The finite-difference rounding estimate $64\,\epsilon\,|\delta|/(h E)$ decides which step levels count as resolved. The second-order records carry no rounding estimate. The $\alpha = 2.5$ follow-up was run locally, after the verdict, and does not enter the frozen reducer.
- **The static and printed-number audits involve judgment.** Their records list file and line for each item, so each can be re-examined.
- **The scope is finite and regulated.** These are finite-grid checks of a regulated EFT and eikonal model. Nothing here bears on full nonperturbative four-dimensional quantum-gravity consistency. The audit does not compare, or treat as equivalent, the Paper I and Paper II nonlinear regulators, and it does not relate either to a running scale $k$.

## Reproduce

```
python reproduce.py --check          # Task-0 bytes, payload hashes, evidence/verdict rebuild, repair sets,
                                     # Lean, hygiene, integrity manifest, mirror identity, pytest
python reproduce.py --check --full   # adds the P1 rebuild, AMD-01, W48 control, the alpha = 2.5
                                     # follow-up and the figures
```

[reproduce.py](reproduce.py) resolves every path from its own location. It passes from this folder, from the mirror `artifacts/wave50-audit-x-cinf-eikonal-3pm-2026-12-09/`, and from a simulated merge of this branch into `731667c7`. File hashes are in [integrity.json](integrity.json).
