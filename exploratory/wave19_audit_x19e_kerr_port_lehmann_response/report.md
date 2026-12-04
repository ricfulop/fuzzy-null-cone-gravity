# Audit X19E: Kerr port Lehmann response (Wave 19 Track 19E)

**One-line verdict.** The preregistration is CLEAN. Calibration and response are CONFIRMED. The gain screen fails on 8,064 of 8,064 rows with a robust margin. The decision is OPEN. The Wave 20 matching is PARTLY DECISIVE. The recommendation for the derived-echo line is HOLD.

The audit is cross-family: claude-opus-5.5 auditing gpt-6.2-sol's Track 19E. It covers the freeze `2baf373`, the results `42eb74a` and the hygiene follow-up `84b24ac`. Every number below was recomputed with the auditor's own code: Wigner symbols, the retained Gibbs/Lehmann model, the MST Kerr solver, the Sylvester-inertia edge and the posterior reader. Nothing from 19E's `racah.py`, `bath.py`, `window.py`, `kerr_exterior.py` or `reproduce.py` was imported. 19E's archived outputs are used only for comparison.

## Verdicts

| Item | Verdict | Evidence |
|---|---|---|
| (a) Pre-registration | **CLEAN** | `2baf373` (parent: clean main `35f67a9`) holds the full protocol: decision rules, gain rule, maps, regulators, couplings, widths, events and the posterior summary. No file from the freeze is modified in `42eb74a` or `84b24ac`; every later change is an addition. The literal outcome of the frozen rules is OPEN (Lean `x19e_literal_open`). |
| (b) Calibration and response | **CONFIRMED** | The own 6j code gives $\|\Sigma_P(3)\|=0.1604771169401506$ at dimension 2,497. All ten budgets match to $2.8\times10^{-17}$. 19E's MINOR m1 is confirmed: the natural caps give 0.17872644791821882. All 8,064 rows are recomputed. Statuses agree on every row. The in-band $\operatorname{Re}Z$ peaks agree to $2.3\times10^{-12}$ relative, and $\beta_c=1/(\lambda T_H)$ equals exactly $2\pi$ on the $1/\kappa_H$ slot. |
| (c) Gain screen | **8064/8064 fail, CONFIRMED, robust** | The damping bound is $4.729281709554571\times10^{-73}$ against 19E's $\ldots569\times10^{-73}$. The minimum guarded margin is $1.99771\times10^{-6}$; it is the intrinsic $(2,1)$ superradiant gain at the 5% spin. That margin is 4,000 times the guard and $10^4$ times the cross-solver gain difference. The damping needed to pass is $10^{66.3}$ times the largest certified damping. |
| (d) Decision | **OPEN** | REOPEN needs a derived matching, a physical generator, a physical limit and a certified $\sup\lvert L\rvert\le1-10^{-8}$; none of these holds. RETIRE needs the physical normalization and its limit fixed; neither is. 19E's "RETIRE-SUPPORTED" for the fixed-coupling bare lift applies to that surrogate only (MINOR A2). |
| (e) Wave 20 matching | **PARTLY DECISIVE** | It can fix $\Lambda$, $Z_0$, $c_g$ and possibly $\lambda$. $\operatorname{Re}Z_0$ alone settles the mirror-or-absorber question. $Q_*$, the physical generator, the $B=sQ_*$ limit and a well-posed near-horizon boundary condition stay open. CPU cost is at most about 1 CPU-hour; the derivation is the bottleneck. On its own the matching gives neither REOPEN nor RETIRE (Lean `wave20_matching_alone_open`). |
| (f) Recommendation | **HOLD** | No CRITICAL or MAJOR audit findings. The derived-echo line is not injection-eligible (no REOPEN) and not killable (no RETIRE-SUPPORTED). |

## Severity tally

Audit findings (this audit's own labels):

| Severity | Count | IDs |
|---|---:|---|
| CRITICAL | 0 | |
| MAJOR | 0 | |
| MINOR | 4 | A1 control bytes missed by 19E's original suite (fixed in `84b24ac`); A2 RETIRE-SUPPORTED label used for a surrogate; A3 19E suite does not regenerate `response.csv`; A4 atom counts are basis-dependent at the stress coupling |
| VERIFIED_PASS | 10 | P1–P10 below |
| OPEN | 3 | B1 constrained scalar treated as a thermal oscillator; B2 well-posed boundary data at a near-horizon surface; B3 finite part of the static counterterm |

Per-claim check of 19E's own labels:

| 19E claim | 19E label | Audit result |
|---|---|---|
| V1 freeze and posterior | VERIFIED_PASS | Confirmed (P1, P8). Posterior quantiles and sample digest reproduced bit for bit from the public release. |
| V2 calibration 0.1605 | VERIFIED_PASS | Confirmed with own Racah code (P2). |
| V3 Kubo/Lehmann agreement and resolved catalogue | VERIFIED_PASS | Confirmed through the row recomputation (P3). The atom count is not basis-invariant at $g=0.08$ (A4), but the measure is. |
| V4 conditional passivity and the all-line bound | VERIFIED_PASS | Confirmed (P5, P6). The bound $\operatorname{Re}Z\le\pi\beta_c g^2\|F/g\|_F^2/h$ is re-derived. |
| V5 kill-criterion floor (370 windows, 0.0027) | VERIFIED_PASS | Arithmetic confirmed: $1/(n+1)\le0.0027\iff n\ge370$. Not otherwise exercised (no strain). |
| m1 unstated benchmark caps | MINOR | Confirmed: natural caps give dimension 3,277 and 0.17873. |
| M1 bare-lift instability at fixed $g$ | MAJOR (surrogate) | Confirmed numerically (P7). The star shift is linear in $K$, with ratio $\to0.1396\,g^2K$ at $K=320$. |
| M2 diagnostic gain failure | MAJOR (surrogate) | Confirmed by an independent MST solver (P4, P5). |
| O1–O4 | OPEN | Agreed. O4 (sign of the physical correction) is the decisive Wave 20 input. |
| "Fixed-coupling bare lift meets RETIRE-SUPPORTED" | (in the verdict line) | MINOR A2: retires the surrogate under `decision.open`, not under `retire_supported`. |

## Probe 1. Pre-registration integrity

**VERIFIED_PASS P1.** A fresh clone gives the following chain:

- `2baf373^` is clean main `35f67a9`.
- `42eb74a^` is `2baf373`.
- `84b24ac^` is `42eb74a`.
- None of the quarantined commits `c3c4dca`, `a0a5f68` or `417c8be` is an ancestor.

The freeze commit adds `prereg_19e.json`, `posterior_summary.json`, `posterior.py` and `Freeze.lean`. Between the freeze and `84b24ac` every change is an addition (`A`), with no `M` or `D` on a frozen file. The frozen JSON contains:

- the three decision clauses, the gain rule with guard $\max(5\times10^{-10},\ 10\times\text{cross-resolution and flux differences})$ and the witness fractions $0.25,\dots,0.875$;
- the four map slots, the eight regulators, $c_g\in\{1/2,1,2\}$, the stress coupling $0.08$ and the widths $\{0.2,0.1,0.05\}$;
- the event set and the response-resolution rule.

Applying the frozen clauses literally:

- **REOPEN** fails at its first conjunct, since no derived matching or physical generator exists.
- **RETIRE** fails at "physical normalization and its limit fixed": the frozen port text sets $\Lambda=1$, $Z_0=0$ and calls them diagnostic. The clause also states that "A finite, freely normalized surrogate or fixed-g instability alone is insufficient to retire the full line."
- **OPEN** remains.

The Lean theorems `x19e_literal_open` and `no_retire_without_normalization` (all $2^8$ flag patterns) encode this. Commit timestamps are self-reported; integrity rests on ancestry, not on clock times (freeze 15:48, results 16:28).

## Probe 2. Calibration and response

**VERIFIED_PASS P2. Numerical with exact rational energies.** The own Wigner code `wigner_own.py` uses exact Racah sums with `Fraction` squares. It is validated against SymPy and the Edmonds values $\{2\,2\,2;2\,2\,2\}=-3/70$, $\{1\,1\,1;1\,1\,1\}=1/6$ and $(2\,2\,2;0\,0\,0)=-\sqrt{2/35}$. It reproduces the Paper II benchmark. With the script caps $j\le6$, $k\le19$, the dimension is 2,497 and the norms are $\|\Sigma_P(3)\|=0.1604771169401506$ ($B=6$), $0.13210156751001148$ ($B=14$) and $0.025258858438230246$ ($B=24$). All ten of 19E's budgets agree to $2.8\times10^{-17}$. With the natural caps $j\le31$ and $k$ up to the cutoff, the dimension is 3,277 and the $B=6$ norm is 0.17872644791821882. That is 11% higher, so 19E's MINOR m1 (the manuscript omits the caps) is confirmed.

**VERIFIED_PASS P3. Numerical.** `retained_own.py` rebuilds the retained model from the frozen text:

- the source force $F/g=\sqrt{e_p/2}\,[\sum v_{ab}(a^\dagger_{F,a}a^\dagger_{Z,b}+\delta_{bp}a^\dagger_{F,a}a_{Z,p})+\text{h.c.}]$;
- the sectors $n_Z=0$ with $n_F\le3$, and $n_Z=1$ with $n_F\le2$;
- the paired Lehmann weights $w=p_n(1-e^{-\beta_c\Delta})|F_{nm}|^2$;
- triangular windows, with my own derivation of their Hilbert transform.

`response_audit.py` then recomputes all 8,064 rows. Maximum relative differences from 19E's `response.csv` (sha256 `60895e58…`) are as follows:

| Quantity | Relative difference |
|---|---|
| $\beta_c$, band edge, witness, coupling, dimension | $\le1.2\times10^{-15}$ |
| all-line bound | $1.5\times10^{-13}$ |
| in-band $\operatorname{Re}Z$ peak | $2.3\times10^{-12}$ |
| sampled $\lvert\operatorname{Im}Z\rvert$ (7,437 rows recomputed) | $6.7\times10^{-11}$ |
| stress-witness $Z$ | $5.5\times10^{-10}$ |
| loop gain | $2.1\times10^{-10}$ (the Kerr-solver difference) |

The status matches on every row.

*Self-correction.* My first peak routine used one prefix sum over masses spanning $10^{-120}$ to $1$. It cancelled the certified $\Delta=0.5$ line, whose weight is $5.85\times10^{-24}$, to zero on 3,553 rows. A Fraction-exact reference exposed this, and decade-stratified prefix sums fixed it. The final routine matches that reference to $3\times10^{-16}$ (decision D07).

**MINOR A4.** At the stress coupling, the number of resolved atoms depends on the eigenvector basis inside degenerate eigenspaces. At $N=32$, $B=10$ I count 827 atoms where 19E counts 853. The spectral measures nevertheless agree: the cumulative distributions differ by at most $4.7\times10^{-13}$ against a total of 8.38. `atoms_total_count` is therefore not an invariant diagnostic; every invariant one agrees.

**VERIFIED_PASS P4. Time normalization.** A cost $c$ maps to the corotating frequency $c/\lambda$, so the Hartle–Hawking factor $e^{-\tilde\omega/T_H}$ becomes $e^{-\beta_c c}$ with $\beta_c=1/(\lambda T_H)$. On the $1/\kappa_H$ slot this is exactly $2\pi$ for every event; on the GW250114 $r_+$ slot it is $17.111552$. The band $\nu\in(-\lambda m\Omega_H,0)$ and the witness $\nu_w=\lambda(\omega_w-m\Omega_H)$ are the corotating $k=\omega-m\Omega_H<0$ superradiant interval in cost units. Both agree with 19E to $10^{-15}$.

**OPEN B1. Constrained scalar as an oscillator.** The certified in-band line is $Z_p$ (cost 3) $\to F(2,2)$ (cost 3.5), with weight $\tfrac32g^2v^2(e^{-3\beta_c}-e^{-3.5\beta_c})/\mathcal Z$. It exists only because the scalar $F$ modes are given independent Gibbs occupations. In the constraint-reduced theory the scalar sector is fixed by the Hamiltonian constraint, so thermal occupation of $F$ quanta is an assumption, not a consequence. 19E flags this itself. It does not move any verdict here: the line is $10^{93}$ below $D_{\rm need}$ on the $r_+$ slot.

## Probe 3. Gain screen

**VERIFIED_PASS P5. Numerical exterior, exact screen logic.**

*Solver.* The Kerr barrier gain $|R_{bh}|=\sqrt{1+Z_{\rm amp}}$ comes from the MST series (Sasaki–Tagoshi 2003, §4). It uses the renormalized $\nu$ (real, or complex with half-integer real part at large $\epsilon$), the joining factor $K_\nu$ and the Teukolsky–Starobinsky constant. This is a different algorithm from 19E's real-frequency ODE solver.

*Agreement with 19E.* The horizon-flux and infinity routes agree to $<5\times10^{-30}$ at dps 30. Raising to dps 45 and $|n|\le70$ changes no gain in double precision. Across all 105 sampled witnesses (21 event/draw/mode sets, five fractions each) the maximum difference from 19E is $1.95\times10^{-10}$. At the refined best witnesses it is $2.10\times10^{-10}$, at GW190519 $(2,2)$, inside 19E's guard of $1.22\times10^{-9}$ there. The best fraction is 0.875 in every set, as in 19E. $Z_{\rm amp}>0$ at fraction 0.05 and at 0.999999 for all 15 spin-mode pairs, consistent with strict superradiance across the open band.

*Screen.* With the guard rule above and the exact wall floor $|R_w|\ge(1-D)/(1+D)$, all 6,048 geometry-scaled rows are FAIL_EXACT_FINITE_G_BOUND and all 2,016 stress rows are FAIL_WITNESS.

**VERIFIED_PASS P6. The two headline numbers.**

1. *Damping bound.* The maximum all-line bound is $4.729281709554571\times10^{-73}$. It occurs at GW250114 (5% spin, 95% mass), $(2,2)$, slot $r_+$, $N=32$, $B=12$, $c_g=2$, $h=0.05$, $\beta_c=17.354$ and $g=1.912\times10^{-39}$. The re-derivation: $(p_n-p_m)/\Delta\le\beta_c p_n$, and the even window has peak $1/h$, so $\operatorname{Re}Z\le(2\pi/h)\beta_c\sum_{n<m}p_n|F_{nm}|^2\le\pi\beta_c g^2\|F/g\|_F^2/h$. This covers coalescing lines.
2. *Margin.* The minimum guarded lower loop gain is $1+1.99771\times10^{-6}$. It occurs at GW250114 5% spin, $(2,1)$, fraction 0.875, with gain $1.0000019982130$ and guard $5\times10^{-10}$.

The margin is robust for five reasons:

1. It is the intrinsic $(2,1)$ amplification. The band maximum at that spin is $1.0000020018$ at fraction 0.8675, so the frozen five-point grid already captures 99.8% of it.
2. It exceeds the guard by 4,000 and the largest cross-solver difference by $10^4$.
3. The damping changes it by $10^{-72}$.
4. Superradiance with $m>0$ holds for every $a>0$ by flux balance. Lower spins only shrink the margin smoothly; the XPNR 5% spin is 0.652.
5. Lean `guarded_margin` checks $(1.000001998-5\times10^{-10})(1-D)/(1+D)>1+10^{-8}$ exactly with $D=5\times10^{-73}$.

**Distance from passing, per slot.** Passing at a witness needs $\operatorname{Re}Z\ge D_{\rm need}=(G-1)/(G+1)$. That is $9.991\times10^{-7}$ at the weakest witness and $2.65\times10^{-3}$ at the GW190519 $(2,2)$ band peak. Any reactance only raises the requirement.

| Map slot | Certified all-line bound (orders short) | Exact in-band peak, geometric $g$, closest row | Exact in-band peak, stress $g=0.08$, closest row |
|---|---:|---:|---:|
| $r_+$ | 66.3 | 93.6 | 18.4 |
| $R_A=\sqrt{2r_+}$ | 66.4 | 91.9 | 16.7 |
| $1/\kappa_H$ | 66.8 | 78.5 | 3.2 |
| $(R_A/\ell_P)/\kappa_H$ (Planck) | 106.8 | 110.7 | 35.4 |

![Orders of magnitude short of passing per map slot](orders_short.png)

The Planck slot is farthest from passing. There $\beta_c\approx6\times10^{-40}$, so the paired weights are suppressed by $\beta_c\Delta$, and its maximum bound is $1.63\times10^{-113}$. No slot comes close at the geometric coupling: passing on the $r_+$ slot would need an overlap $\Lambda\gtrsim2\times10^{66}$ (Lean `orders_short_r_plus`, `d_need_lower`). Even the $O(1)$ stress coupling on the $1/\kappa_H$ slot is 3.2 orders short.

## Probe 4. Cutoff limit

**VERIFIED_PASS P7. Numerical.** The own algorithm (`edge_own.py`) finds the largest $z$ below all triple energies at which the lifted-pair Schur complement $S(z)$ loses positive definiteness (Sylvester inertia by Cholesky bisection). The pair table comes from the own Wigner code. It reproduces the 19E/X18E edge trajectory:

| $B_{\rm ext}$ | 26 | 40 | 60 | 80 | 104 | 112 |
|---|---:|---:|---:|---:|---:|---:|
| Own edge | 6.376810381829 | 6.083434327007 | 5.378382346304 | 4.359615921954 | 2.739726349628 | 2.140925668591 |
| Lifted pairs | 44 | 72 | 112 | 152 | 200 | 216 |

Maximum difference from 19E: $4.4\times10^{-13}$. Probe residues are $5.17$–$5.27\times10^{-4}$. At $B_{\rm ext}=14$ the direct diagonalization (dimension 150) and the Schur edge agree to $2.4\times10^{-14}$, against 19E's $6.489316115559485$. Including the dark lifted pairs, which 19E omits, lowers the edge by at most $1.5\times10^{-6}$ (at 80); this is immaterial.

*M1.* For a single $(2,2)$ star with $k_a,k_b\in[K,2K]$, the Schur shift divided by $g^2K$ is $0.180$, $0.160$, $0.149$, $0.144$, $0.141$ and $0.140$ for $K=10$ to $320$. It converges to a positive constant, so the shift grows linearly in $K$ and $\inf\operatorname{spec}\to-\infty$ at fixed $g$. The angular factor is $0.638\neq0$.

*Vacuum-pair UV.* For $B_{\rm ext}=26\to112$ at $\nu=-1$, $\chi(0)$ runs from $-0.4468$ to $-14.200$, and the subtracted reactive term from $0.0014595$ to $0.0047086$. Both match 19E to $10^{-14}$. Growing the rank at $B_{\rm ext}=160$:

| Rank $N$ | 32 | 64 | 128 |
|---|---:|---:|---:|
| $\chi(0)$ | $-27.26$ | $-31.46$ | $-32.28$ |
| Subtracted term | 0.005432 | 0.005733 | 0.005810 |

The subtracted term saturates in rank as well as in $B_{\rm ext}$; this is new evidence beyond 19E's fixed-rank argument.

**VERIFIED_PASS P10. Static subtraction as a counterterm.** Subtracting $\chi(0)$ is a frequency-independent real term in $\chi$, that is, a local stiffness term in the boundary action, so it is a legitimate once-subtracted dispersion counterterm. It shifts $Z=i\Lambda(\chi(z)-\chi(0))/z$ by $-i\Lambda\chi(0)/\nu$, which is purely imaginary for real $\nu$ (Lean `static_counterterm_reactive`). The counterterm therefore cannot change $\operatorname{Re}Z$ on the band, and the gain screen is counterterm-independent. As 19E notes, it also cannot touch the zero-source M1 instability.

**OPEN B3.** The finite part of the counterterm is a free real constant at this level. It is fixed only by the boundary matching, together with $Z_0$.

**MINOR A2. Scope of "retirement supported".** 19E's verdict line says the fixed-coupling bare lift "meets RETIRE-SUPPORTED on its own cutoff trajectory". The frozen `retire_supported` clause requires "physical normalization and its limit fixed" and a no-limit proof "for the physically specified trajectory with the declared counterterm". The $g=0.08$ bare trajectory is neither physical (the geometric $g\sim10^{-39}$) nor counterterm-renormalized. The frozen `decision.open` clause covers exactly this case: "diagnostic finite-response and limit failures may retire that particular surrogate only". The substance is correctly scoped: 19E's verdict is OPEN and its Honest Open Limits say the same. Only the borrowed label is wrong. Suggested wording: "retired as a diagnostic surrogate under the OPEN clause".

## Probe 5. Wave 20 matching

19E's handoff action reads: "Derive the quadratic Kerr flux boundary overlap and contact term using the constraint-reduced boundary action at the frozen surface, and match the first nonzero on-shell cubic matrix element to the same corotating modes."

**What it fixes.**

- The overlap $\Lambda$, which converts cost-unit force into unit Kerr flux.
- The bare contact impedance $Z_0$.
- $c_g$, through the cubic matrix element.
- The map slot $\lambda$, if the boundary clock is named.

**Decisiveness.** At the geometric coupling the bath contributes $\operatorname{Re}Z\le4.7\times10^{-73}\Lambda$. The screen therefore turns almost entirely on $\operatorname{Re}Z_0$.

- If the derived $Z_0$ is reactive ($\operatorname{Re}Z_0=0$, a mirror), every slot keeps failing unless $\Lambda\gtrsim10^{66}$.
- If $\operatorname{Re}Z_0\ge D_{\rm need}$ over the band, the screen can pass. The thresholds are small: $\ge10^{-6}$ for the $(2,1)$ channel and $\ge2.65\times10^{-3}$ for GW190519 $(2,2)$. Echoes would remain nearly perfectly reflected.
- $Z_0=1$ gives zero reflection, so no echo and no falsifier.

In this sense the matching is decisive for mirror versus absorber.

**Why only partly decisive.**

- REOPEN also needs the physical rotating generator. The bare lift is unbounded below by M1, so a renormalized generator must be constructed.
- REOPEN also needs the physical limit with refinement control along $B=sQ_*$, where $B\sim10^{81}$ for $Q_*\sim1$.
- RETIRE also needs that limit fixed.
- $Q_*$ is free in Paper II's occupation-budget projector. This statement concerns Paper II only and is not compared with Paper I's nonlinear regulator.

Lean `wave20_matching_alone_open` and `wave20_matching_and_limit_retire` encode the conditional logic.

**OPEN B2. Well-posedness.** A boundary action at a surface one Planck length (proper distance) from a Kerr horizon needs well-posed boundary data. An and Anderson ([arXiv:2505.07128](https://www.alphaxiv.org/abs/2505.07128)) prove local well-posedness of the vacuum Dirichlet IBVP only under the convexity assumption that the Brown–York tensor $\Pi=Hg_C-A$ is Lorentzian. They state that it "cannot be dropped in general". Their §8 notes that for the Rindler surface $z=z_c$, "the Brown-York stress tensor Π is degenerate", and that "Similar remarks hold for the near-horizon (Schwarzschild-type) solutions".

*Inference, not from the paper.* For a static surface at lapse $N$, my own estimate puts the ratio of $\Pi$'s time eigenvalue to its angular eigenvalues at about $N^2/(r\kappa)\sim(\ell_P/M)^2\sim10^{-80}$. Wave 20 should therefore state its boundary condition and a well-posedness argument that survives this limit, or use dissipative data, which is an absorber by construction.

**Cost.** An analytic matching plus MST tables (3 modes × 5 spins × ~50 frequencies at about 2 s each) is under 1 CPU-hour. Derivation is the bottleneck.

**Inputs Paper II cannot supply.**

- The boundary embedding of the Kerr field, including magnetic labels.
- $\Lambda$ and $Z_0$.
- The physical corotating generator (19E O2).
- $Q_*$.
- The physical clock $\lambda$.
- The status of the constrained scalar sector (B1).

## Probe 6. GW250114 remnant spin

**VERIFIED_PASS P8. Certified bit-for-bit from public data.**

*Download.* The full Zenodo release has 1,735,932,504 bytes, md5 `c19521744221e3117e799739b672f9b0` (equal to the listing) and sha256 `006b2a36…3453`. It sits in a scratch directory outside the deliverable and was read with `python3 -I`. All ten byte-range digests that 19E froze match the full file. Only `final_mass_source`, `final_mass` and `final_spin` were read; no strain was accessed.

*Primary table.* In `C00:IMRPhenomXPHM-SpinTaylor` (13,969 samples) the 5/50/95% quantiles of all three fields equal 19E's frozen values exactly. So does the interleaved little-endian sample digest `fd774500…2e79`. The final spin quantiles are $0.66640$, $0.67874$ and $0.68966$.

*X19F gate.* The gate is $0.64\le$ median $\le0.74$. It passes for the median, for the 90% interval and for 100% of the samples, which span $[0.64667,0.70936]$ (Lean `spin_gate`).

*Other approximants.* The other released tables agree: median 0.66652 for IMRPhenomXPNR (99.96% of samples in the gate) and 0.67929 for NRSur7dq4 (100%). The SEOBNRv5PHM table has no `final_spin` field.

## Probe 7. Hygiene

**MINOR A1, fixed.** At `42eb74a`, `report.md` contained two 0x08 (backspace) bytes at offsets 12733 and 12748, where `\b` in `\beta_c` had been read as an escape. 19E's original suite passes on that commit: 20 passed in a fresh clone. The original suite therefore missed the defect.

The follow-up `84b24ac` changes exactly two paths:

- `report.md`: one line, removing two 0x08 bytes and adding none;
- `test_track19e.py`: +13 lines, a control-byte test.

`git diff 42eb74a 84b24ac` shows nothing else. The tree's `report.md` equals the 42eb74a version with `\x08` replaced by `\b`. At `84b24ac` the suite gives 21 passed. Back-tested against the 42eb74a `report.md`, the new test fails with "byte 0x08 at offset 12733", so it catches the defect. A residual nit: its regex omits DEL (0x7f). My scan includes DEL and finds no control bytes at `84b24ac`.

**VERIFIED_PASS P9.** All of the following were checked in a fresh clone:

- 19E's pytest gives 21 passed, with 0 skipped and 0 warnings under `-W error`.
- `Freeze.lean` gives 7 "does not depend on any axioms" lines, 0 warnings and exit 0. Its 4 live mutations are exercised by 19E's suite. Its scope is bookkeeping arithmetic only.
- The banned token appears 0 times in 25 files and 0 times in commit messages.
- 19E's mirror is byte-identical to the clean `84b24ac` tree (25 files, `diff -r` empty).
- Ancestry is as in P1.
- 19E's `reproduce.py` regenerates every tracked output byte for byte (see A3).

**Handoff mutations against 19E's suite** (each run gives 21 tests):

| Mutation | Result |
|---|---|
| `all_exact_finite_g_absorption_upper_max` ×10 | caught |
| `min_exact_finite_g_witness_gain_lower` $-10^{-7}$ | caught |
| `edge_cutoff_cost[-1].edge` $+10^{-9}$ | caught |
| verdict OPEN→RETIRE | caught |
| Null rewrites (controls) | pass |

**MINOR A3.** A ×1.5 change to a non-extremal `response.csv` row (row 5000, `dissipative_peak`) passes all 21 tests. The suite checks the CSV only through inequalities and extremal summaries. Regenerating the outputs byte for byte with 19E's `reproduce.py` is the real guard. This audit ran it in the clean `84b24ac` clone under the load guard: 8,064 rows and 769 CPU-seconds, with `git status` empty afterwards. Every tracked output, including `response.csv`, `atoms.json.gz` and `wave20_handoff.json`, is therefore byte-identical (`reproduce19e_check` in `hygiene_19e.json`).

## Certified versus numerical

**Certified.** These are exact arithmetic or Lean 4.36 (pure `Init`, 10 theorems, axioms $\subseteq$ {propext, Classical.choice, Quot.sound}, 5 live mutations), conditional on the stated numerical inputs:

- the literal frozen decision (OPEN);
- that no evidence pattern without fixed normalization reaches RETIRE;
- the Wave 20 conditional logic;
- the guarded-margin inequality;
- the wall-floor lemma $(1-2D)(1+D)\le1-D$;
- $D_{\rm need}\ge9.98\times10^{-7}$;
- the orders-short bound, that the static counterterm is purely reactive, and the spin-gate rationals.

While building these, Lean rejected my first $D_{\rm need}\ge9.99\times10^{-7}$; the true value is $9.98999\times10^{-7}$. Also certified: the posterior quantiles and digests (bitwise), the calibration's exact rational energies and Racah squares, and 19E's hygiene facts read from git objects.

**Numerical.**

- The MST gains: double-precision converged, two-route identity to $10^{-29}$, no rigorous error enclosure.
- The 8,064-row recomputation (floating point; the all-line bound is analytic given $\|F\|_F^2$).
- The edges (bisection to $10^{-13}$).
- The M1 star scaling, which numerically supports 19E's analytic argument.
- The rank-growth UV saturation.
- The basis-dependence check of the stress atoms.

## Honest Open Limits

- The gain screen uses sampled real frequencies with an empirical guard, as frozen. It gives no rigorous enclosure of the MST series or of the complex cavity spectrum. A certified uniform bound would need interval arithmetic on the full band.
- All response numbers are for the frozen diagnostic ($\Lambda=1$, $Z_0=0$, finite $N\le64$, $B\le12$). Nothing here bounds the physical response along $B=sQ_*$, and the passage from finite truncation to a continuum is not addressed.
- The well-posedness remark (B2) applies the An–Anderson theorem by analogy to a rotating near-horizon surface. The $(\ell_P/M)^2$ degeneracy estimate is my own static-case inference, not a result for Kerr.
- The audit did not re-derive Paper II's cubic vertex from the action; it checked its evaluation. It did not audit 19E's T1 flat-patch residue (O1) beyond the calibration number.
- The Planck-slot $B=12$ rows recompute sampled $\operatorname{Im}Z$ on a 1-in-7 subset (D08). $\operatorname{Re}Z$ and the status are recomputed on every row.
- The kill-criterion arithmetic (V5) was checked, but no strain or off-source statistic was touched. Its power claims remain untested by this audit.
- This audit gives no evidence of full gravitational consistency of either paper. Paper II's occupation-budget projector and Paper I's nonlinear regulator are distinct and are not compared.
