# Wave 22 Audit X21G | Discriminating island and observable map

**Verdict.** 21G's arithmetic reproduces exactly, but its Einstein-pole cancellation is
TREE-ONLY, and no island in its method class can physically exclude a nearby control
(NOT ACHIEVABLE). Recommendation for Link 1: re-scope C5 to an inclusion-only consistency
test and stop drilling the capped island for sign discrimination. Link 4: no Link 1
coefficient can supply an experimental falsifier for any gap above about 1e-18 GeV.

- Auditor: claude-opus-5.5 (cross-family).
- Track: 21G by gpt-6.2-sol at `f7c90c887a34bfe9329a38c5f0b914ca70c1e331`.
- Design gate: `cca9bd430b0a8841b3c947cfb70ff25e59261efb`.
- Base: clean main `35f67a9beda43ede9f3e26620517ffbb4a975e1b`.
- 21G was read with `git show` and replayed in a throwaway clone. Nothing was merged.
- Audited inputs are byte-identical copies listed in `audited_inputs/MANIFEST.tsv`.
- Spend: local CPU only, about 1 core-hour against the 16 core-hour cap. No remote GPU or cloud spend.

Labels used below:
- **CERTIFIED**: exact rational arithmetic, an exact symbolic identity, or a Lean-checked statement.
- **ANALYTIC**: a proof written here, not formalized.
- **NUMERICAL**: floating-point quadrature or LP, with a stated stability check.

## Task verdicts

| Probe | Verdict | Basis |
|---|---|---|
| 1 Gate integrity | VERIFIED_PASS | D18 changes one prose leaf only. S3-Beta22 was frozen at the gate. `design_gate.json` and `reachability.py` are unchanged. The reachability letter is met, but see A3. |
| 2 Einstein pole | **TREE-ONLY** | Exact residues cancel for any smearing measure, provided the u-pole is included. The one-loop IR-log coefficient does not cancel. |
| 3 Certificates | VERIFIED_PASS | 0 mismatches over 3 brackets × 18 points. Margins, witnesses and the tail constants all recheck. The outside ray endpoint is one integer conservative. |
| 4 Physical reach | **NOT ACHIEVABLE** | A reflection lemma plus a Parseval floor. Minimum excludable $\lvert g_0\rvert\lambda \ge 0.313$ (CERTIFIED, single row), about 1.09 for the joint system (NUMERICAL). |
| 5 Observable map | VERIFIED_PASS | Powers and log sizes reproduce to 1e-13. LVK limits verified. "No high-gap probe" CONFIRMED, with one amendment on the ET proxy. |
| 6 C5 interface | COMPLETE AND TESTABLE, NOT SATISFIABLE | Its validation clause (physical nearby-control discrimination) cannot be met in this method class. |
| 7 Hygiene | PASS | 21G replay: byte-identical, 59 passed, Lean 8 theorems. Audit: the tests, Lean (14 theorems) and 6 live mutations below. |

## Probe 1 | Gate integrity

- The gate commit is an ancestor of the audited commit.
- `design_gate.json` and `reachability.py` have identical SHA-256 at both commits.
- `controls.json` differs in exactly one leaf, `tree_reference/assumptions`. The difference is "is 1/[q s(q-s)]" → "is -1/[q s(q-s)]".
- Every control point, violation and comparator is unchanged, so D18 is prose-only (CERTIFIED, `results/gate.json`).
- D18 is also correct:
  - with $t=-q$, $u=q-s$, the tree is $f=1/(stu)=-1/[q\,s(q-s)]$;
  - the b2 row then receives $+1/q$;
  - under the frozen prose sign it would receive $-1/q$ (`results/residues.json`).
- S3-Beta22 is in the frozen `families` list at `cca9bd4` (D02, D03).
- The frozen rule in `reachability.py` returns PASS for `synthetic(8)` and STOP for `synthetic(0)`, so erratum 33 is met to the letter.
- The toy has a one-sided feasible set: `inside = 0 <= target <= support` on J = 0 constant rows.
- No IR-safe complete-spin system has that shape (Probe 4). The PASS class is therefore not reachable for a sign control in the frozen family, and the freeze did not declare it unreachable (A3).

## Probe 2 | Einstein pole: TREE-ONLY

**Tree level (CERTIFIED).** The residues of $f/s^n$ are $-q^{-(n+2)}$ at $s=0$ and
$+q^{-(n+2)}$ at the u-channel pole $s=q$:
- cf3: $-q^{-3}$ and $+q^{-3}$;
- cf5: $-q^{-5}$ and $+q^{-5}$;
- likewise for b3, cf4, cf7 and f2.

Their sum is zero, pointwise in $q$. The cancellation therefore survives every smearing
measure, but only because the 16C circle $\lvert s-q/2\rvert=1-q/2$ encloses the u-pole
for every $0<q<1$. The s-channel residue alone is nonzero.

The general partial fraction $q^{n+1}=(q-s)\,g_n+s^{n+1}$ and the residue sum are Lean
theorems `geom`, `cf3_partial`, `cf5_partial` and `residue_sum`. An mpmath arc integral at
$q=1/10$ gives $-3.8\times10^{-36}$ (cf3) and $-9.9\times10^{-34}$ (cf5).

**One loop (NUMERICAL).** I recomputed the N=8 one-loop MHV amplitude from the
Green–Schwarz–Brink box sum, in the finite form of arXiv:2103.12728 eq. F35 with
$\mu\to E$. Writing $L_x=\ln(-x)-2\ln E$ splits it exactly as
$f_1/\lambda=f_A+2\ln E\,f_B$, where $f_B=(s\ln(-s)+t\ln(-t)+u\ln(-u))/(\pi stu)$ is the
IR-pole coefficient. In the S3-Beta22 moments:

| Moment | $S_A/\lambda$ | $S_B/\lambda$ | Source at $E=1/100$ | $dS/d\ln E$ |
|---|---|---|---|---|
| cf3 | −15.825954 | −6.875502 | 0.0593746951 | −13.751 λ |
| cf5 | −5.806919 | −2.623630 | 0.0229470120 | −5.247 λ |

- **IR coefficient.** $S_B\neq0$, so the IR-log coefficient survives the smearing and both channels.
- **Quadrature.** Two quadratures agree to 3e-15, and an mpmath tanh-sinh check gives 47.49975606440096 per λ.
- **21G's interval.** It is [0.059374694773, 0.059374695388] and contains this value.
- **g0 column.** My $g_0$ dressing is $-4.7345166/\lambda$, giving the column 0.99408185425, inside 21G's interval to 1e-12.
- **D09 treatment.** The independent unreduced box sum lands inside 21G's source interval, which verifies D09 at the frozen $E$ (A9).
- **Frozen IR scale.** 21G hard-codes $E=1/100$ (`shift = 2 log(1/100)`) and scans only $a/E^2$. Scanning $E$ with $a=4E^2$ tied, cf3 per λ is:

| $E$ | 0.1 | 0.03 | 0.01 | 0.003 | 0.001 | 1e-4 |
|---|---|---|---|---|---|---|
| $S/\lambda$ | 14.48 | 31.81 | 47.50 | 64.25 | 79.44 | 111.24 |

The frozen design text "The Einstein pole contribution vanishes exactly in cf3" is
therefore a tree statement. 21G's controls file says so ("a tree contact statement"), and
its certificates do include the one-loop source at the frozen $E$ (A1, MINOR).

## Probe 3 | Certificates (VERIFIED_PASS, CERTIFIED)

`certs_x.py` rechecks the audited `certs/nominal.json` with Fractions only.
- **Classifications.** Every classification, target interval and margin matches in all 3 brackets × 18 points.
- **Farkas margins.** The ±10⁶ T6 margins are 76426578523892705557/3584000000000000 and 76426152926078368533/3584000000000000 (continuum, about 21324). The + margin is a Lean theorem, `stress_margin`.
- **Ray brackets.** Tight brackets are [19675, 433575] (binned 4×), [19490, 432391] (binned 8×) and [18704, 431797] (continuum). 21G reports the outside end one integer higher because it uses `ceil(.)+1`. This is conservative and harmless (A7).
- **T6 witnesses.** All three are positive and below the cap. In the continuum, the density $33\,b(T6)$ on $x\in[1,33/32]$ sits a factor 145 below $1600/(\pi(33/32)^3)$ (Lean `t6_witness`).
- **Pairings.** The tree $g_0$ pairing is 1 (bare cf3 column $(1,2\langle q^2\rangle,0,4\langle q^4\rangle)$, exact), and 0.99408 dressed.
- **Class V.** The row identity $b_2(P)-q^2b_3(P)=0$ holds exactly for all four MHV contacts (`results/residues.json`), confirming F1.
- **Inner interval and tail.** I recomputed the inner continuum interval independently as [−652.2248, 702.0178] in moment units. The tail constants $\sqrt{x}\,\kappa_f$ and $x^2\lVert h_f\rVert_1$ sampled on [1, 9/8] lie within 21G's first-cell enclosures.
- **Replay without cache.** The replay clone regenerates every certificate and the tree stays byte-identical. Its pytest gives 59 passed, and its Lean file compiles 8 theorems with standard axioms (`results/replay.json`).
- **Numerical support.** NUMERICAL ±6.352/λ at β = 64 (21G: ±6.37) and ±6.463/λ at β = 128. The estimate is still rising, so 21G's guide is low-biased by at least 1.7% (F5).
- **g4 column (A5).** The implied dressings per λ are −2.981 (g2), −0.203 (g3) and −3.089 (g4). The g4 column flips sign under dressing: bare +0.001866, dressed −0.001995, so the loop term is 2.07 times the tree term.

## Probe 4 | Physical reach: NOT ACHIEVABLE

**Reflection lemma (ANALYTIC; numerically illustrated).**
- **Setup.** For any row whose $q$-weight vanishes near $q=0$ (every IR-safe D = 4 row), the transfer function $h_f(z)$ vanishes at $z=\pm1$.
- **Zero weighted sum.** Wigner completeness then gives $\sum_J(2J+1)a_J^f(x)=0$ for every mass and channel. This sum is absolutely convergent by 21G's own tail bound. Numerically it is $3.6\times10^{-6}$ against $\sum(2J+1)\lvert a_J\rvert=22.9$ at $x=1.0625$.
- **Symmetric image.** The half-cap density $\rho=\mathrm{cap}/2$ therefore contributes zero to every such row. For any finite system of such rows, the heavy image $H$ of the box $[0,\mathrm{cap}]$ is centrally symmetric: $H=-H$.
- **Consequences:**
  1. At tree level ($S=0$) every IR-safe island is invariant under $c\to-c$. reverse_T6 is inside whenever T6 is, for any number of rows.
  2. At one loop, a sign control can only be separated through the source $S=O(\lambda\ln(1/E))$, or through rows that touch $q=0$. In D = 4 those rows diverge at one loop, since $\int w/q$ diverges. This is the D = 4 dilemma of arXiv:2102.08951 §3.7 and 2201.06602 §3.1.
  3. For the frozen S3-Beta22 row, every control is closer to the symmetry centre than T6:

| Point | $\lvert S+C\cdot c\rvert$ |
|---|---|
| T6 | 0.09690 |
| reverse_T6 | 0.02185 |
| negative_g0_eighth | 0.06489 |
| negative_g2_only | 0.05934 |

  No support size $N$ can keep T6 and exclude any of them.
  - reverse_T6 cannot be separated for any $\lambda$, since $S>0$ for $E\le 1/10$.
  - g0/8 would need $S<0.0433$, i.e. $\lambda<9.1\times10^{-4}$, together with $N<0.124$. That contradicts the floor below.

**Parseval floor (CERTIFIED arithmetic on an ANALYTIC bound).** Here $\sum(2J+1)\lvert a_J\rvert \ge \sum(2J+1)a_J^2/\lVert h\rVert_1$, and $\int w^2/\int\lvert w\rvert\ge 1/(b-a)$. This gives:

| Row family | $N\lambda\ \ge$ | $N$ at λ = 1/800 |
|---|---|---|
| S3-Beta22, cf3 | 0.4477 | 358.2 |
| any IR-safe cf3 weight, $b\le1/4$ | 0.3129 | 250.3 |
| any IR-safe cf3 weight, $b<1/2$ | 0.1127 | 90.2 |
| S3-Beta22, cf5 | 0.2308 | 184.7 |
| any IR-safe cf5 weight | 0.1613 | 129.1 |

The floors use $\pi<3.141592653589794$. Lean checks the arithmetic (`floor_coefficients`,
`beta_l2`, `floors`, `floor_beats_violation`).

**Joint system (NUMERICAL).** `joint_lp.py` minimises $N$ per unit pairing over smooth
weights. The basis is bump × Chebyshev, degree ≤ 15, in cf3, cf5 and f2 jointly. Truncation
is $x\le128$, $J\le64\sqrt x$, HiGHS. Results:

| Target | $N\lambda$ | $N$ at λ = 1/800 | Change under refinement |
|---|---|---|---|
| $g_0$, cf3 only | 3.42 | 2737 | 0.7% |
| $g_0$, cf3 + cf5 + f2 | 1.094 | 875 | 1.2% |
| $g_2$, cf3 + cf5 + f2 | 0.453 | 362 | 1.5% |

The S3-Beta22 weight itself gives 5078 in the same truncation (5171 at β = 128).

**Allowance against violation.** At $E=1/100$, λ = 1/800:

| Control | Violation, row projection | One-loop source | Ratio | Valid one-loop control? |
|---|---|---|---|---|
| reverse_T6 | 0.0378 (cf3) | 0.0594 | 1.57 | No. It would need $E>0.034$. |
| negative_g0_eighth | 0.125 (cf3) | 0.0594 | 0.475 | Only for $E>2.3\times10^{-4}$ |
| negative_g2_only | 0.00208 (cf5, $s^2$ coefficient) | 0.0229 | 11.1 | No |

By 21G's own criterion in `controls.json` (a control qualifies only if the allowance is
smaller than the violation), two of the three controls are not physical one-loop controls
at the frozen $E$ (A2).
- **Scheme shift.** The finite keyhole-to-finite-transfer shift was not computed. Its natural size, $\lvert dS/d\ln E\rvert=0.0172$ per unit change of log scale, is comparable to the violations.
- **Higher local terms.** A $\sigma_2^3$ contact mimics the g2-only violation in cf5 at coefficient 0.093, and $\sigma_2\sigma_3$ does so at 0.185. Continuing T6's own decay gives $\lvert g_6\rvert\sim4\times10^{-6}$, so they matter only if higher coefficients are of unit size.

**Minimum excludable scale.**
- The certified single-row floor is $\lvert g_0\rvert\lambda\ge0.313$. That is $\lvert g_0\rvert\ge250$ at λ = 1/800, against 0.125 for the largest control: a shortfall of 2003.
- The joint numerical estimate is $\lvert g_0\rvert\lambda\approx1.09$, a shortfall of 7000.
- For $g_2$ the joint estimate is $\lvert g_2\rvert\lambda\approx0.45$, a shortfall of $3.5\times10^5$.
- Excluding g0/8 by size alone needs λ ≥ 2.5 (certified floor). Including the source, the threshold falls to λ ≈ 0.08, but there the cf3 source is 3.8, so the source excludes the origin as well and $\lambda\ln(1/E)\approx0.37$.
- Only coefficients of strong-coupling size, $\lvert g\rvert\,G M^2=O(1)$, are excludable. That is three to four orders above T6-scale violations.

**Literature.** This is an order-of-magnitude comparison only; the mapping between
normalizations was not derived here.
- Forward-limit positivity in D = 4 (2102.08951) allows negativity of order $25\ln(0.3\,M b_{\max})$ in $8\pi G/M^2$ units for the $s^2$ coefficient. That is also far above the controls.
- 2201.06602 neglects loops.
- 2103.12728 does not analyse massless loops.
- X17C's vendored `reach.json` already shows exact feasibility of `sign_flip` and of $g_0=-10$ for the full 16C row system. It was cited, not rerun.

## Probe 5 | Observable map (VERIFIED_PASS)

- **Reproduction.** `observable_x.py` reproduces every power (6, 10, 12, 14, 4, 6) and every log size to 1.1e-13. Examples: $g_0$ at 10 TeV is −72.0 (string) and −90.5 (Planck); in a 10 km binary it is −214.2 and −232.7.
- **Choices.** The 10 TeV and 10 km choices are reasonable single-scale proxies.
- **LVK limits.** arXiv:2610.36728 (GW230627_015337, Table III) gives 90% limits $\ell<17.1$, 11.1 and 18.3 km for cubic $I_1$ (6PN), cubic $G_3$ (5PN + 6PN) and the parity-even quartic $C^2$ (8PN). These are verified on alphaXiv.
- **Gap thresholds.** $M\le(\hbar c/\ell)\lvert c\rvert^{1/p}$:
  - LVK quartic: $1.08\times10^{-20}$ GeV;
  - LVK cubic: $1.78\times10^{-20}$ GeV;
  - ET quartic: about $2.3\times10^{-20}$ GeV, by auditor scaling of a $10^2$ tighter coupling;
  - CE: same order as ET, with no source verified;
  - LISA: about $2\times10^{-24}$ GeV ($\ell\sim10^5$ km), lower still.
- **Required coefficients.** A string or Planck gap would need $\log_{10}\lvert c\rvert=216$ or 234.
- **UV completion.** No known consistent UV completion puts the gravitational gap near $10^{-20}$ GeV (a km-scale Compton length) with Einstein gravity intact below it. 21G's string and Planck gaps are labelled illustrative, correctly.
- **Amendment.** arXiv:2511.07520 v2 forecasts PN deformations only from −1PN to 3.5PN. Any 5PN–8PN or coefficient-level ET reach, including 21G's illustrative $10^{-4}$ precision, is an extrapolation. 21G's `verified_scope` partly says this already.

**Link 4 statement.** No Link 1 coefficient can ever supply an experimental falsifier for a
gap above about $10^{-18}$ GeV. F9's "remains to be identified" should read "none exists
for high gaps".

## Probe 6 | C5 interface

**Complete as an input list.** It covers the gap, the light spectrum, matching, scheme
conversion and a ten-item error set. It is missing three things:
- the IR scale $E$, or $\mu$, as an explicit required record;
- a perturbativity condition $\lambda\ln(1/E)\ll1$;
- the cap normalization $2(2J+1)/(\pi\lambda x^3)$ that defines "positive capped witness".

**Testable.** Membership is an LP feasibility question with positive capped witnesses,
which can be checked.

**Not satisfiable as written.** The validation clause "Require physical nearby-control
discrimination with margins in the same scheme" cannot be met in the capped complete-spin
IR-safe class:
- at tree level for reverse_T6 by the reflection lemma (any system);
- for every control by the floors (single row CERTIFIED, joint NUMERICAL).

A Link 3 vacuum can therefore never reach PASS through this interface. REJECT is
reachable only for coefficients with $\lvert g\rvert\lambda\gtrsim0.3$ (A6).

## Recommendation for Link 1 (the orchestrator decides)

1. **Stop drilling the capped island for sign discrimination.** 21G's proposed next step is a joint continuum smeared reference plus null rows.
   - It is cheap: about 1–2 CPU-hours for a certified LP of this size.
   - It cannot cross the barrier. Tree-level reflection symmetry holds for any number of IR-safe rows, and the numerical joint optimum is 7000 times short for g0/8.
2. **Re-scope C5 to an inclusion-only consistency test.**
   - A vacuum PASSes if its matched $(g_0,\dots,g_4)$ at stated λ and $E$ has a positive capped witness.
   - REJECT is reserved for strong-coupling sizes, $\lvert g\rvert\lambda\gtrsim0.3$.
   - The test is explicitly not a sign discriminator.
3. **If sign discrimination stays a goal**, it needs a different method class. It is not a refinement of this one. Candidates:
   - nonlinear unitarity (real parts of partial waves), which breaks the box symmetry;
   - IR-finite forward-limit (impact-parameter) positivity with its explicit log allowance;
   - settings with $D>4$.

   Each is at least a multi-wave project, and none is shown to reach T6-scale violations.

## Findings (severity)

| ID | Severity | Finding |
|---|---|---|
| F1 | VERIFIED_PASS | The class V row identity $b_2-q^2b_3=0$ is recomputed for all four contacts. The $g_0$ pairing is 1 at tree level and 0.99408 dressed. |
| F2 | VERIFIED_PASS | The k = 1 tail and contact retention hold, with sampled constants within the enclosures. The pole part is qualified by A1. |
| F3 | VERIFIED_PASS | Every exact certificate, margin and witness rechecks. The tight rays are in Probe 3. |
| F4 | MAJOR | Confirmed and strengthened: separation is structurally impossible in this class, not just unestablished (A3). |
| F5 | MINOR | Confirmed. The numerical support is under-resolved by at least 1.7% (6.352 → 6.463 per λ). |
| F6 | OPEN | Confirmed. The joint LP predicts a negative outcome (875 against 0.125). |
| F7 | MAJOR | Confirmed. Add the unscanned IR scale $E$ (A2). |
| F8 | VERIFIED_PASS | Reproduced, and the sources verified. The ET extrapolation is amended. |
| F9 | MINOR | Should be closed negative for high gaps; it is not open. |
| A1 | MINOR | The pole cancellation is TREE-ONLY. The one-loop IR coefficient survives, and $E$ is hard-coded and never scanned. |
| A2 | MAJOR | reverse_T6 (1.57×) and g2-only (11.1×) are not valid one-loop controls at the frozen $E$, by 21G's own criterion. g0/8 is valid only for $E>2.3\times10^{-4}$. |
| A3 | MAJOR | Reflection lemma: tree-level islands of IR-safe rows are symmetric under $c\to-c$. "Moves Link 1 on method" is overstated, and the PASS class is unreachable for the frozen family. |
| A4 | MINOR | The PARTIAL label comes from the gate's `outside` flag, which is set by the ±10⁶ stress rejections. D17 discloses that they do not qualify. |
| A5 | MINOR | The g4 column's sign is set by the one-loop dressing (2.07× tree). The g2–g4 dressings were not independently recomputed. |
| A6 | MINOR | The C5 validation clause is unsatisfiable in this class. It is missing $E$, perturbativity and cap-normalization records. |
| A7 | MINOR | The ray outside end is one integer conservative. The Lean theorem `controlFarkas` names the +10⁶ stress point, not a nearby control. |
| A8 | VERIFIED_PASS | 21G replays byte-identically, with 59 passed and Lean 8 theorems at exit 0. Gate integrity holds. |
| A9 | VERIFIED_PASS | The independent one-loop source and $g_0$ dressing land inside 21G's intervals (D09). |

Tally: CRITICAL 0, MAJOR 4, MINOR 7, VERIFIED_PASS 6, OPEN 1.

**Definition-of-Done gates.** No gate moves to PASS.
- **Core Link 1 / Gate 3** moves from HOLD on method to a recommended stop for sign discrimination in this class.
- **Link 3 C5** stays NOT-READY, now with a proven-unsatisfiable validation clause.
- **Link 4**: "no high-gap probe" is confirmed and F9 is closed negative.

## Reproduction

Source `config.sh`, then run `python reproduce.py --full` (about 8 CPU-minutes) or
`python reproduce.py` (quick).
A full rerun from scratch regenerated all eleven result files byte-identically.
- Tests: `pytest -p no:cacheprovider -W error -v test_x21g.py`.
- Lean: `lean/X21G.lean`, compiled by `lean_x.py`. It has 14 theorems and 6 live mutations, all rejected.

## Honest Open Limits

- **Assumptions of the reflection lemma.** It assumes 21G's box relaxation, $0\le\rho\le2(2J+1)/(\pi\lambda x^3)$, and IR-safe weights. Rows touching $q=0$, nonlinear unitarity on real parts, or a different cap are outside its scope. The lemma is analytic and not formalized. Lean covers only its arithmetic consequences.
- **Joint optimum is not certified.** The joint LP is a finite-basis numerical estimate. Richer bases could lower $N$, but closing the gap would need a factor of about 7000.
- **Dressings and light content.** The g2–g4 one-loop dressings were not independently recomputed. The one-loop source used the N=8 light content only.
- **Scheme shift.** The finite keyhole-to-finite-transfer shift is estimated from the $E$ slope, not computed.
- **Spin truncation.** The β = 256 support run and the high-spin Parseval convergence (0.45% at $J\le1500$) were not pushed further.
- **Literature comparison.** The comparison with 2102.08951, 2201.06602 and 2103.12728 is order-of-magnitude. Their normalizations were not mapped onto 21G's MHV coefficients.
- **Detector reach.** The ET, CE and LISA thresholds are illustrative scalings. ET's cited forecast stops at 3.5PN, and no CE source was verified.
- **X17C.** X17C's exact feasibility of $g_0=-10$ is cited from 21G's vendored copy, not rerun.
- **Scope.** This audit checks one projected MHV system. It is not a statement about full gravitational consistency.
