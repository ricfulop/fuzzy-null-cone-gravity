# Wave 17 Audit X17D: polarized D = 10 IKKT localization benchmarks (Track 17D)

**Verdict: 17D's PASS is CONFIRMED.** An independent implementation of the localized integrand reproduces every 17D sector value. It uses a different integration method, coordinates and error control, and was written before any 17D code was read. The two agree to $1.0\times10^{-12}$ per sector with 17D's tensor rule and to $2.5\times10^{-7}$ with its adaptive rule. Independent exact residue arithmetic reproduces $10/9$ and $21/16$ for every coordinate choice, and extends the conjecture's check to $N=5$ ($26/25$).

The two new findings are MINOR. The first is the corrupted bytes in 17D's `report.md`. The second is a disclosed common-mode blind spot in 17D's own validation, which this audit now closes. There are no CRITICAL or MAJOR findings.

Auditor: claude-opus-5.5, effort xhigh. Audited commit: `7b7c4ac1a5a345471edb6777768ae80fc818e019`, branch `research/wave17-track17d-ikkt-polarized-localization-2026-12-03`. This audit is on branch `research/wave17-audit-x17d-ikkt-polarized-localization-2026-12-03`, from `35f67a9`.

Source: Komatsu, Martina, Penedones, Vuignier and Zhao, [arXiv:2411.18678](https://arxiv.org/pdf/2411.18678v2). Equation numbers are those of v2, the version served on 2026-12-03; PDF sha256 `b26c0228…5f846`, identical to the PDF 17D used.

| Probe | Verdict | Labels |
|---|---|---|
| 1. Independent re-implementation, sector table | 17D values reproduced; agreement below 17D's own error estimates | VERIFIED_PASS (C2, C3) |
| 2. Common-mode mutations | 17D's independent checks catch 3 of 8 injected mutations; this audit's table catches 8 of 8 | MINOR (F2) |
| 3. Internal identity | Holds for both implementations; it is a consistency check, not a normalization check | VERIFIED_PASS (C2, C3) |
| 4. Exact residues | $5/4$, $10/9$, $21/16$ and $26/25$ exact; coordinate-independent; deformation limit agrees | VERIFIED_PASS (C2b, C3b), OPEN (O1) |
| 5. Normalization chain and N = 2 anchors | Chain closes to $6\times10^{-14}$; five anchors reproduced; Eq. (4.53) typos confirmed | VERIFIED_PASS (C1), MINOR (C7, C8) |
| 6. Hygiene, reruns, ancestry, mirror | Corruption confirmed in report.md only; pytest 18/18 and Lean replay pass from a clean clone; 5/5 JSON mutations caught; mirror identical | MINOR (F1), VERIFIED_PASS (C4, C5) |
| 7. Bridge note and scope | No overclaim; no regulator equation; no full-phase claim | VERIFIED_PASS (C6) |

## Severity tally per claim

Tally: **CRITICAL 0 / MAJOR 0 / MINOR 4 / VERIFIED_PASS 8 / OPEN 2**.

| ID | Item | Severity | Audit statement |
|---|---|---|---|
| C1 | 17D task 1: localized measure, normalization, N = 2 anchors | VERIFIED_PASS | Independent re-derivation. $C_R$ chain closes to $2.8\times10^{-14}$ and the prefactor chain to $5.7\times10^{-14}$. The first-principles eigenvalue product agrees to $3\times10^{-14}$. The five 16D anchors are reproduced. |
| C2 | 17D task 2: SU(3) sectors, two quadratures | VERIFIED_PASS | All 9 sector–mass rows agree with the independent trapezoid table (Probe 1). |
| C2b | 17D task 2: SU(3) residues $10/9$ and the published sectors | VERIFIED_PASS | Independent exact engine gives identical sector rationals for every coordinate choice. |
| C3 | 17D task 3: SU(4) sectors, two quadratures | VERIFIED_PASS | All 15 rows agree. Totals agree to $2.0\times10^{-13}$ (tensor rule) and $3.2\times10^{-8}$ (adaptive rule). |
| C3b | 17D task 3: SU(4) residue sum $21/16$ | VERIFIED_PASS | Identical five rationals. All 768 coordinate choices for $(1,1,1,1)$ give one value. The deformation limit agrees to $6.7\times10^{-14}$. |
| C4 | 17D task 4: 6.63 CPU-s | VERIFIED_PASS | Consistent in magnitude with this audit's replays of 17D's code, about 6.8 CPU-s per full real-sector pass under a load of 20–45. |
| C5 | 17D Lean: 10 theorems, empty axiom list, 3 live mutations | VERIFIED_PASS | Replayed from a clean clone; `lean_results.json` reproduced byte-identical. 17D's scope statement is accurate. |
| C6 | 17D Gate-4 bridge note (labelled OPEN by 17D) | VERIFIED_PASS | Correctly scoped (Probe 7). 17D's own OPEN label stands. |
| C7 | 17D MINOR: printed minimum 4.2046(5) | MINOR | Confirmed. The root is $\Omega_\ast=4.204650425067$; the printed central value 4.2046 is $5.0\times10^{-5}$ below it ($1.2\times10^{-5}$ relative), within the quoted last digit. |
| C8 | 17D MINOR: Eq. (4.53) transcription | MINOR | Confirmed, and sharpened. $49/3$ should be $49/4$; the pole $9i/4$ should be $9i/2$; $C_{(1,2)}$ is redundant, because the explicit constant alone reproduces Eq. (4.54) exactly. |
| F1 | New: `report.md` byte corruption | MINOR | 8 FF, 4 CR and 1 BS bytes; 0 of 69 inline-math spans keep a backslash. All other 17D files are clean. 17D's hygiene test has no control-byte check and should have had one. |
| F2 | New: common-mode blind spot in 17D's real-Ω validation | MINOR | 5 of 8 injected normalization mutations that act only at $N\ge3$ pass every 17D check, with total-Z errors from 0.4% to 3600%. 17D disclosed the shared components, and its numbers are correct. |
| O1 | Residue prescription beyond the tested ranks | OPEN | Exact through $N=5$. At $N=6$, 10 of 11 sectors finished within the CPU cap (see Probe 4). No general proof. |
| O2 | Rigorous error enclosure of the real-Ω values | OPEN | Two independent implementations agree; there is still no interval enclosure. |

## Probe 1: independent re-implementation and sector table

**Method.** `ikkt_core.py` was written from the paper before any 17D file was opened. It implements the following.

The SU(N) sector weight, in units of the Eq. (2.4) prefactor $P_N=(2\pi)^{(10N+11)(N-1)/2}/(\sqrt N\prod_{k=1}^{N-1}k!)$:

$$z_R(\Omega)=\Big(\frac{4}{3\pi}\Big)^{k-1}\frac{\prod_a h(N_a)}{\prod_s n_s!}\,e^{9\Omega^4 S/2^{15}}\int_{\mathbb R^{k-1}}d^{k-1}y\;\prod_{a<b}f_{ab}(y_a-y_b)\,e^{-\frac{3\Omega^4}{2^{13}}Q_w(y)}$$

The ingredients are:

- $S=\sum_a(N_a^3-N_a)$.
- $Q_w=\sum_a N_a(y_a-\bar y_w)^2$, with $\bar y_w=\sum_a N_a y_a/N$.
- $y=8m$.
- $h(a)=\frac1a\prod_{J=1}^{a-1}\big(\frac{3J+2}{3J+1}\big)^3$.
- The Eq. (1.7) pair factor:

$$f_{ab}(y)=\prod_{J=|N_a-N_b|/2}^{(N_a+N_b)/2-1}\frac{[(2+3J)^2+y^2]^3\,[(3J)^2+y^2]}{[(1+3J)^2+y^2]^3\,[(3+3J)^2+y^2]}.$$

The protected insertion is $\operatorname{Tr}\phi^2=(3\Omega/8)^2 S/12-\Omega^2 Q_w/64$.

The integral runs over the full unsorted $\mathbb R^{k-1}$ in the eigen-coordinates of the Gaussian, with the trapezoid rule. The step is $\min(2\pi d/L,\pi/\sqrt L)$ with $L=34$; $d$ is the distance from the real axis to the nearest pole in those coordinates. A spherical cut is applied at $r\le6.4$.

By construction this shares no nodes, chamber decomposition, multiplicity or reflection logic, gap map or error estimator with 17D's sorted-chamber Gauss–Legendre and adaptive rules. The pair factor was additionally checked against a first-principles product of the $R_0$ eigenvalues of App. C.5, every ordered pair, spin and magnetic number, to $3\times10^{-14}$ in 15 configurations.

**Error control.** The primary step ×1.25 changes every sector by at most $8.3\times10^{-8}$; this bounds the coarse grid, not the primary one. A different anchor (coordinates) changes it by at most $2.6\times10^{-9}$.

At Ω = 8, 17D's tensor error estimates (about $10^{-12}$) were tighter than the primary deviation (up to $1.8\times10^{-10}$). Refining the Ω = 8 sectors to step ×0.65, and using a 40-digit mpmath quadrature for the two-block sectors, shows that the $1.8\times10^{-10}$ was this audit's primary-grid error. The refined values agree with 17D's tensor rule to $\le2\times10^{-14}$ ([refinement ledger](results/refine_omega8.json)). The table uses the refined Ω = 8 values.

**Sector table.** Units are $Z_{SU}/P_N$; the trace is the sector expectation $\langle\operatorname{Tr}\phi^2\rangle_R$. Deviations are $|z_{17D}-z|/z$, with 17D's absolute $Z_{SU}$ from 17D's `sectors.tsv` (read with `git show 7b7c4ac:…/sectors.tsv`) divided by $P_N$. [Full TSV](sector_table.tsv), [ledger](results/comparison.json).

| N | Ω | sector | z (audit) | trace (audit) | dev. 17D tensor | dev. 17D adaptive |
|---:|---:|---|---:|---:|---:|---:|
| 3 | 2 | (3) | 1.07991387561 | 1.125 | 2.1e-16 | 2.1e-16 |
| 3 | 2 | (1,2) | 12.0639206398 | −5.06389270587 | 4.3e-14 | 3.5e-11 |
| 3 | 2 | (1,1,1) | 31.2076310334 | −10.1063386376 | 1.7e-13 | 4.6e-08 |
| 3 | 4.2 | (3) | 7.55779393466 | 4.96125 | 2.4e-16 | 2.4e-16 |
| 3 | 4.2 | (1,2) | 4.3267011347 | −0.0311023623909 | 2.9e-13 | 2.9e-13 |
| 3 | 4.2 | (1,1,1) | 2.00694230055 | −2.27818450705 | 7.3e-13 | 4.4e-08 |
| 3 | 8 | (3) | 517053683772 | 18 | 2.4e-16 | 2.4e-16 |
| 3 | 8 | (1,2) | 553.203156786 | 4.14305137951 | 2.1e-16 | 2.1e-16 |
| 3 | 8 | (1,1,1) | 0.0925971576759 | −1.08899262901 | 6.0e-16 | 7.6e-09 |
| 4 | 2 | (4) | 1.26280177728 | 2.8125 | 1.8e-16 | 1.8e-16 |
| 4 | 2 | (1,3) | 12.2423202579 | −4.22192155076 | 2.0e-14 | 6.8e-12 |
| 4 | 2 | (2,2) | 5.19326079068 | −4.544539705 | 2.2e-13 | 2.2e-13 |
| 4 | 2 | (1,1,2) | 71.0465595284 | −10.222300624 | 1.7e-13 | 3.7e-09 |
| 4 | 2 | (1,1,1,1) | 99.0704562744 | −14.8850817113 | 4.0e-14 | 3.9e-08 |
| 4 | 4.2 | (4) | 163.625127311 | 12.403125 | 0 | 0 |
| 4 | 4.2 | (1,3) | 19.110330983 | 3.72576979134 | 2.9e-13 | 2.9e-13 |
| 4 | 4.2 | (2,2) | 3.29343141417 | 1.24451382044 | 1.0e-12 | 1.0e-12 |
| 4 | 4.2 | (1,1,2) | 6.06978771966 | −1.24499267487 | 7.0e-13 | 1.2e-08 |
| 4 | 4.2 | (1,1,1,1) | 1.76895164746 | −3.39883103449 | 8.8e-14 | 2.5e-07 |
| 4 | 8 | (4) | 2.0030946572e29 | 45 | 0 | 0 |
| 4 | 8 | (1,3) | 351811098686 | 17.6632875984 | 1.7e-16 | 1.7e-16 |
| 4 | 8 | (2,2) | 161107.431497 | 8.4235414109 | 3.6e-16 | 3.6e-16 |
| 4 | 8 | (1,1,2) | 167.446049874 | 3.64277697407 | 5.1e-16 | 7.9e-10 |
| 4 | 8 | (1,1,1,1) | 0.0133305721609 | −1.81328460291 | 2.0e-14 | 4.0e-08 |

**Totals.** $Z_{SU}/P_N$ and $\langle\operatorname{Tr}\phi^2\rangle_{SU}$, with the relative deviations of the totals in 17D's `handoff.json` ([ledger](results/comparison.json)):

| N | Ω | $Z_{SU}/P_N$ | $\langle\operatorname{Tr}\phi^2\rangle_{SU}$ | Z: tensor | Z: adaptive | trace: tensor | trace: adaptive |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 44.35146554878 | −8.46128485904 | 1.3e-13 | 3.2e-08 | 6.3e-14 | 1.1e-08 |
| 3 | 4.2 | 13.89143736991 | 2.36040006537 | 2.0e-13 | 6.3e-09 | 1.6e-13 | 1.5e-08 |
| 3 | 8 | 517053684325.7 | 17.9999999852 | 2.4e-16 | 2.4e-16 | 0 | 0 |
| 4 | 2 | 188.8153986287 | −12.0364472851 | 4.9e-14 | 1.9e-08 | 4.4e-14 | 2.0e-08 |
| 4 | 4.2 | 193.8676290755 | 10.7867059753 | 6.9e-14 | 1.9e-09 | 4.3e-14 | 3.1e-10 |
| 4 | 8 | 2.003094657203e29 | 45 | 0 | 0 | 0 | 0 |

**Agreement level.** 17D's tensor rule agrees with the audit to $\le1.0\times10^{-12}$ in every sector Z and $\le2.1\times10^{-11}$ in every sector trace. Its adaptive rule agrees to $\le2.5\times10^{-7}$ and $\le6.0\times10^{-7}$. Every deviation is below 17D's own reported absolute error estimate: the largest ratios are 0.58 for the tensor rule and 0.025 for the adaptive rule. 17D's "≤ 3.3e-8" two-rule statement refers to totals. At sector level its two rules differ by up to $2.5\times10^{-7}$, still inside its budgets.

The Ω = 8 totals are not an informative test, because the irreducible sector, which is exact, dominates them. The informative Ω = 8 rows are the sector rows above, all of which agree.

**Verdict: VERIFIED_PASS (C2, C3).**

## Probe 2: common-mode mutations

Nine textual edits were applied to copies of 17D's `localization.py` extracted with `git archive`. For each copy, 17D's own real quadratures, N = 2 anchors and exact residues were run in a child process, with a 300 s limit and stages saved incrementally ([probe](mutation_probe.py), [ledger](results/mutations.json)). The detectors are:

- **D1**: 17D's two-rule agreement at its 1% PASS threshold.
- **D2**: 17D's N = 2 anchors.
- **D3**: 17D's exact residues ($10/9$, $21/16$ and the published N = 3 sectors).
- **D4**: this audit's independent table, at $10^{-6}$.

| Mutation | max total-Z error | D1 | D2 | D3 | D4 |
|---|---:|---|---|---|---|
| M0 baseline | 2e-13 | quiet | pass | pass | quiet |
| M1 spin range upper limit +1 (shared with 17D's residue code) | 0.84% | missed | **caught** (T1 6.5e-3) | **caught** (N = 3 total ≠ 10/9; N = 4 stopped at 300 s) | caught |
| M2 exponents 3 ↔ 1 in the pair factor | 99% | missed | **caught** | missed | caught |
| M3 $h(a)$ without $1/a$ | 300% | missed | **caught** | missed | caught |
| M4 $k!$ in place of $\prod n_a!$ | 28% | missed | missed | missed | caught |
| M5 extra Jacobian $8^{k-2}$ | 3570% | missed | missed | missed | caught |
| M6 chamber reflection factor dropped | 19% | missed | missed | missed | caught |
| M7 pair factor uses $2J$ for $J$ | 0.38% | missed | missed | missed | caught |
| M8 Q weight $(N_a+N_b)/2N$ for $N_aN_b/N$ | 11% | missed | missed | missed | caught |

D1 never fires: both rules share the integrand, coefficient and chambers, so they agree on any wrong answer (two-rule gaps of 2.8e-8 to 2.9e-6).

The N = 2 anchors (D2) cannot see M4–M8. At N = 2 the only multi-modulus sector is $(1,1)$, where:

- $k!=\prod n_a!=2$;
- $8^{k-2}=1$;
- the ordering is palindromic;
- the only spin is $J=0$;
- $N_aN_b/N=(N_a+N_b)/2N$.

17D's residue pipeline (D3) has its own factor construction and prefactor. It is independent of the quadrature, apart from the shared `spins` and `symmetry`, but it tests the $\Omega\to0$ residue sums, not the real-Ω integrals.

**Finding F2 (MINOR).** Before this audit, no 17D check could distinguish the correct real-Ω $N\ge3$ table from tables that were wrong by 0.4% to 3600% through M4–M8.

- *Why not MAJOR:* 17D stated that its rules "share the determinant evaluator and the real chambers", and its numbers are correct (Probe 1).
- *Remedy:* future tracks should carry an implementation that is independent at $N\ge3$. This audit's table now serves as one.

A side result: the M1-mutated 17D residue for $(1,1,1)$ equals this audit's independent $(2,2,2)$ value at N = 6 times $(128/125)^3$, exactly. M1 turns every $(1,1)$ pair factor into the $(2,2)$ one, so the two engines agree exactly on a third integrand (Lean theorem `cross_engine_M1`).

**Verdict: MINOR (F2).**

## Probe 3: the internal identity

**Derivation.** After the centre of mass and $Z_{U(1)}$ are divided out (both $\propto\Omega^{-2}$, which cancel), Ω enters $Z_{SU}$ only through the two exponents. Hence

$$\partial_\Omega\log Z_{SU}=\Big\langle\frac{36\,\Omega^3 S}{2^{15}}-\frac{12\,\Omega^3 Q_w}{2^{13}}\Big\rangle=\frac{3\Omega}{32}\Big\langle\Big(\frac{3\Omega}{8}\Big)^2\frac{S}{12}-\frac{\Omega^2Q_w}{64}\Big\rangle=\frac{3\Omega}{32}\langle\operatorname{Tr}\phi^2\rangle_{SU}.$$

The same identity holds for U(N), with $\langle\operatorname{Tr}\phi^2\rangle_U=\langle\operatorname{Tr}\phi^2\rangle_{SU}-64/(3\Omega^2)$.

**Circularity.** The identity is exact for any choice of $C_R$, $f_{ab}$, $h$, $\prod n_s!$ or Jacobian. It therefore tests only that the insertion matches the exponents, and that the quadrature is smooth in Ω. It cannot detect a normalization error; M4–M8 all preserve it.

**Numbers.** Four-point central differences use $\delta=10^{-3}$ ([audit](results/trapezoid.json), [17D replay](results/identity_17d.json)).

| N | Ω | audit $\partial_\Omega\log Z$ | audit $\frac{3\Omega}{32}\langle\operatorname{Tr}\phi^2\rangle$ | audit rel. | 17D tensor rel. | 17D adaptive rel. |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | −1.58649090924 | −1.58649091107 | 1.2e-9 | 2.7e-12 | 4.4e-8 |
| 3 | 4.2 | 0.929407527129 | 0.92940752574 | 1.5e-9 | 1.2e-12 | 1.1e-8 |
| 3 | 8 | 13.4999999889 | 13.4999999889 | 2.0e-13 | 3.5e-13 | 3.5e-13 |
| 4 | 2 | −2.256833865 | −2.25683386596 | 4.2e-10 | 8.5e-12 | 1.6e-6 |
| 4 | 4.2 | 4.24726547837 | 4.24726547777 | 1.4e-10 | 4.6e-13 | 5.7e-10 |
| 4 | 8 | 33.75 | 33.75 | 4.2e-13 | 4.2e-13 | 4.2e-13 |

The adaptive residuals (up to $1.6\times10^{-6}$) come from the adaptive rule's Ω-dependent subdivision, which is not differentiable. They are not an error in Z.

**Sign of the classical exponent.** The on-shell action of a fuzzy-sphere saddle is $S_0=-\frac{9\Omega^4}{2^{13}}\operatorname{Tr}L_iL_i$. This form is in Martina, [arXiv:2507.17813](https://arxiv.org/abs/2507.17813) Eq. (4.4); with $g_{YM}=1$ it is equivalent to the paper's form. With $\operatorname{Tr}L_iL_i=\sum_s n_sN_s(N_s^2-1)/4=S/4$, this gives $e^{-S_0}=e^{+9\Omega^4S/2^{15}}$. The positive exponent is correct, because the Myers term makes the fuzzy spheres lower the action. At large Ω the irreducible sector therefore dominates, and $\langle\operatorname{Tr}\phi^2\rangle\to(3\Omega/8)^2(N^3-N)/12$, which is 18 and 45 at Ω = 8.

**Negative traces at Ω = 2.** $\phi=X_3-iX_{10}$ is not Hermitian. On the localization locus $\phi=\frac{3\Omega}{8}L_3-i\Omega(M-\operatorname{Tr}M/N)$, so $\operatorname{Tr}\phi^2=\frac{9\Omega^2}{64}\operatorname{Tr}L_3^2-\Omega^2\operatorname{Tr}M^2$. The cross term vanishes because $M$ is constant on each block and $\operatorname{Tr}L_3=0$ there.

The moduli term is negative definite. At small Ω the Gaussian width grows as $\Omega^{-2}$, so $\langle Q_w\rangle\approx(k-1)/(2\alpha)$ with $\alpha=3\Omega^4/2^{13}$. The trivial sector then gives

$$\langle\operatorname{Tr}\phi^2\rangle_{SU}\to-\frac{2^6(N-1)}{3\Omega^2},$$

which is the small-Ω law (T5 at N = 2). At Ω = 2 the multi-modulus sectors carry most of the weight (70% at N = 3, 52% at N = 4 in $(1,1,1)$ and $(1,1,1,1)$), so the totals are negative. This is physics, not a sign error.

**Verdict: VERIFIED_PASS (supports C2, C3).**

## Probe 4: exact residues

**Prescription.** This follows Komatsu et al. §4.4 and Eqs. (4.42)–(4.56). Set Ω → 0 in the relative integrand, after dividing out the centre-of-mass Gaussian. Then close each relative modulus in the upper half-plane in turn, keeping finite poles only.

In normalized units the conjecture reads

$$\sum_R z_R^{\rm IKKT}=\sum_{d\mid N}\frac{1}{d^2}.$$

**Independent engine.** `residues.py` is independent of 17D's engine:

- Gaussian-rational arithmetic.
- Each factor is stored as a product of linear roots, so Laurent and Taylor coefficients come from exact binomial expansions.
- All factors singular at a location are expanded together, which is the common enclosing contour for colliding poles.
- Real-axis locations are excluded consistently, which is the $\mathbb R+i0$ contour.
- Optionally, every pole is split, $c\to c(1+\varepsilon\rho)$ with $\rho\in\{1,\dots,97\}$, so that the limit can be taken generically.

Ledgers: [N ≤ 4](results/residues.json), [N = 5, 6](results/residues_high.json).

| N | sector values $z_R^{\rm IKKT}$ | total | $\sum_{d\mid N}d^{-2}$ |
|---:|---|---:|---:|
| 2 | (2) 125/128; (1,1) 35/128 | 5/4 | 5/4 |
| 3 | (3) 1000/1029; (1,2) 499/51450; (1,1,1) 20003/154350 | 10/9 | 10/9 |
| 4 | (4) 1331/1372; (1,3) 403/351232; (2,2) 23375021/89915392; (1,1,2) 638072111/140492800000; (1,1,1,1) 21559315153/280985600000 | 21/16 | 21/16 |
| 5 | (5) 10648/10985; (1,4) 119456/455910455; (2,3) 114385341913/9709069049680; (1,1,3) 3884993544863/4971043353436160; (1,2,2) 45539607144601/11184847545231360; (1,1,1,2) 3597695060597593/1426638717504000000; (1,1,1,1,1) 7166694567605131511/139810594315392000000 | **26/25** | 26/25 |

For N = 3 and 4 these are identical to 17D's rationals.

**N = 6.** This rank is the first with two nontrivial divisors; the target is $25/18$. Ten of the eleven sectors finished within the 1200 CPU-s cap:

- $(6)$: 6539203/6749184
- $(1,5)$: 4782283/56716767744
- $(2,4)$: 4012481164375/2353916011679232
- $(3,3)$: 11249307755781567401/43862870961630809088
- $(1,1,4)$: 1327985300567027/6266124423090115584
- $(1,2,3)$: −183589962125459875/255202158322215616512 (a negative sector weight)
- $(2,2,2)$: 3576709417135729758959/29619118030350748483584
- $(1,1,1,3)$: 1540289187308228047/2807223741544371781632
- $(1,1,2,2)$: 56853948297050988150924619337/23284236601865637305568460800000
- $(1,1,1,1,2)$: 36384227437339529215598252471/23284236601865637305568460800000

The trivial sector $(1^6)$, with five nested residues, did not finish. The conjecture would require

$$z_{(1^6)}=\tfrac{860219654637682179275650000067}{23284236601865637305568460800000}\approx0.036944.$$

This value is positive and continues the trivial-sector sequence 0.1296, 0.0767, 0.0513 for N = 3, 4, 5. That is a prediction, not a check. It is recorded as OPEN in O1.

**Prescription sensitivity.** Every spanning tree × elimination order × orientation of the relative coordinates was tested. All choices give exactly one value in every sector:

| sector | choices | distinct values |
|---|---:|---:|
| (1,1,1,1) | 768 | 1 |
| (1,1,2), (1,1,1) | 24 each | 1 |
| (1,2), (1,3), (2,2) | 2 each | 1 |

At N = 5, two further coordinate choices per sector with $k\ge3$ also agree. 17D tested two choices.

The generic deformation converges linearly: the ratio of deviations at $\varepsilon=10^{-8}$ and $10^{-10}$ is 99.997–99.99996. Richardson extrapolation from $\varepsilon=10^{-10},10^{-12}$ agrees with the common-contour value to $\le6.7\times10^{-14}$, over three seeds and two coordinate choices. Colliding poles are therefore handled consistently by both treatments.

**Observation, no claim.** The sector made of $d$ copies of the $N/d$-dimensional irrep carries weight close to $1/d^2$:

- N = 4: $(2,2)=0.260$
- N = 6: $(3,3)=0.256$ and $(2,2,2)=0.121$

The other sectors are small. This is reminiscent of the divisor structure in Moore–Nekrasov–Shatashvili.

**Novelty against the literature.** That $Z_{\rm IKKT}\propto\sum_{d\mid N}d^{-2}$ for all N is established: Green–Gutperle conjectured it, and Moore–Nekrasov–Shatashvili and Krauth–Nicolai–Staudacher fixed it by localization and the group-theory prefactor ([Martina 2025, Eq. 2.7](https://arxiv.org/abs/2507.17813)). The number $21/16$ is therefore not itself new.

What 17D's $21/16$ adds is the first test at $N=4$ of Komatsu et al.'s conjecture that the polarized saddle-by-saddle residue sums reproduce that number; the paper itself shows N = 2 and 3. This audit adds $N=5$, coordinate independence through N = 4, and agreement with a generic deformation.

alphaXiv and web searches found no later work that checks the prescription at $N\ge4$. The later papers either reformulate the same integral or simulate the full model: [2611.03807](https://arxiv.org/abs/2611.03807) (Coulomb-gas form; Monte Carlo at N = 2–4), [2507.18472](https://arxiv.org/abs/2507.18472), [2409.18706](https://arxiv.org/abs/2409.18706), [2504.06481](https://arxiv.org/abs/2504.06481). This is an absence in a search, not a proof of novelty.

**Verdict: VERIFIED_PASS (C2b, C3b); OPEN (O1) for general N.**

## Probe 5: normalization chain and N = 2 anchors

**Chain.** The derivation runs as follows:

1. $C_R$ of Eq. (3.62) equals the App. C.6 factor chain, $(2\pi)^{9N^2/2+(N^2+N)/2-k}(64/3)^k\prod h/\prod k!\prod n_s!$, to $2.8\times10^{-14}$ in all 17 sectors with $N\le5$.
2. Multiply by the centre-of-mass Gaussian $\int dc\,e^{-3\Omega^4Nc^2/2^7}$.
3. Divide by $Z_{U(1)}=2^{14}\pi^5/(3\sqrt3\,\Omega^2)$, from Eq. (3.66).
4. Rescale $dm=dy/8$ for each relative modulus.
5. Divide by $P_N$, from Eq. (2.4).

The result is $(4/(3\pi))^{k-1}\prod h/\prod n_s!$ to $5.7\times10^{-14}$, and the Ω dependence cancels.

$P_N$ itself agrees with the independent normalization $(2\pi)^{5(N^2-1)}F_N$ of [Martina, Eq. (2.7)](https://arxiv.org/abs/2507.17813), with $F_N=(2\pi)^{(N-1)/2}/(\sqrt N\prod k!)$. The single-trace correlator relation, Eq. (3.67), is used only through the U/SU conversion in Probe 3.

**Anchors** ([ledger](results/anchors_n2.json)). The definitions come from 16D's snapshot `1ae4a9d`, read with git show only. All values are from this audit's code.

| Anchor | Audit result |
|---|---|
| T1: Eq. (4.2) = (4.43) equals the erfc form Eq. (4.3), at Ω = 0.3, 1, 2, 4.2, 8 | max rel. err. $3.7\times10^{-13}$ |
| T2: minimum of $\log Z_{SU(2)}$, printed 4.2046(5) | zero of $\langle\operatorname{Tr}\phi^2\rangle$: 4.204650425067371; 17D: 4.204650425067124; difference $2.5\times10^{-13}$ |
| T3: residues | $35/128+125/128=5/4$ exactly |
| T4: $\langle\operatorname{Tr}\phi^2\rangle\to2(3\Omega/16)^2$ | $5.5\times10^{-4}$ at Ω = 8 (finite-mass correction, as 17D states); $5.0\times10^{-12}$ at Ω = 11 |
| T5: $\langle\operatorname{Tr}\phi^2\rangle\to-2^6/(3\Omega^2)$ | $1.1\times10^{-4}$ at Ω = 0.05; $1.8\times10^{-5}$ at Ω = 0.02 |

T2 has a second route: the identity of Probe 3 makes the minimum of $\log Z$ the zero of the trace.

**Eq. (4.53) (C8, MINOR, confirmed).** For $(1,2)$ the only spin is $J=1/2$, so the factor is

$$\frac{(x^2+\frac{49}{4})^3(x^2+\frac94)}{(x^2+\frac{25}{4})^3(x^2+\frac{81}{4})}.$$

The printed equation has three problems:

- It shows $49/3$.
- The next line lists the pole $9i/4$, but $x^2+81/4$ vanishes at $9i/2$.
- It multiplies by $C_{(1,2)}$ although the explicit constant already contains it. In the audit's units the contour integral is $\frac{3\pi}{4}\cdot\frac{128}{125}\,z_{(1,2)}$, with $h(2)=125/128$ and $z_{(1,2)}=499/51450$. The explicit constant times that integral gives
$$\frac{2^{35}5^3\pi^{40}}{3\sqrt3}\cdot\frac{499}{51450}\cdot\frac{128}{125}\cdot\frac{3\pi}{4}=\frac{2^{39}\,499\,\pi^{41}}{3\cdot5^2\cdot7^3\sqrt3},$$
which is Eq. (4.54) exactly, with no $C_{(1,2)}$. This identity is checked exactly in `build_handoff.check_exact`.

The typos are in the paper, and the published results (4.54) and (4.56) are correct.

**C7 (MINOR, confirmed).** The printed central value 4.2046 sits $5.0\times10^{-5}$ below the root ($1.2\times10^{-5}$ relative), within its quoted uncertainty.

**Verdict: VERIFIED_PASS (C1); MINOR (C7, C8).**

## Probe 6: hygiene, reruns, ancestry and mirror

**Bytes** ([scan](results/hygiene_17d.json)). 17D's `report.md` contains 13 C0 control bytes: 8 FF, 4 CR and 1 BS, exactly as the brief states. They sit where TeX commands began:

- `\frac` became FF + `rac` (8 times);
- `\right` became CR + `ight` (2);
- `\rangle` became CR + `angle` (2);
- `\bigoplus` became BS + `igoplus` (1).

None of the 69 inline-math spans keeps a backslash; `\Omega`, `\sum`, `\sqrt`, `\pi` and others appear as bare words. This is the signature of a JSON-escape decode that turned `\f`, `\r`, `\b` into control bytes and dropped other backslashes.

The other 21 files in 17D's folder have no control bytes and no stripped TeX: code, JSON, TSV, Lean, README and the bridge note.

**F1 (MINOR).** The defect is confined to the human-readable record; every number, ledger and proof is unaffected, and the text stays decodable. 17D's hygiene test checks the banned token, strict JSON, decisions, the closing heading and severity words. It has no control-byte check. A one-line byte assertion would have caught this; this audit's test file has one, plus a LaTeX-survival check.

**Clean-clone reruns** ([ledger](results/track17d_rerun.json)). The clone is a shared sparse clone at `7b7c4ac` on 17D's branch name, which 17D's provenance test needs.

- 17D's pytest: **18 passed, 0 skipped, 0 warnings** under `-W error`.
- `lean_checks.py`: Lean 4.36.0, 10 theorems, empty axiom list, 3/3 live mutations rejected. The rerun reproduced `lean_results.json` **byte-identically**.

**JSON mutations** ([ledger](results/json_mutations_17d.json)). Five single-entry edits were made inside the clone and each file was restored afterwards: a handoff total ×(1+1e-12), an N = 4 residue numerator +1, the T2 root +1e-9, an adaptive sector Z ×(1+1e-7), and the Lean axiom list. All five were caught by 17D's tests: the handoff, residue, anchor, ledger-TSV and Lean-certificate tests respectively.

**Ancestry.** `35f67a9` is an ancestor of `7b7c4ac` (exit 0). `c3c4dca`, `a0a5f68` and `417c8be` are not (exit 1). The same holds for this audit's branch.

**Mirror.** 17D's mirror `scratch-db17dab4/wave17-track17d-ikkt-polarized-localization-2026-12-03/` is byte-identical to `git archive 7b7c4ac` and to the clean clone (`diff -r` exit 0; filecmp deep comparison).

**Verdict: MINOR (F1); VERIFIED_PASS (C4, C5).**

## Probe 7: bridge note and scope

17D's `bridge_note.md` labels the numerical benchmark and the exact residue test VERIFIED_PASS within their stated scope, and Gate 4's larger objective OPEN. It states the following:

- the ordinary real-moduli $\Omega\to0$ limit diverges;
- the residue equality concerns Z under one specific prescription;
- the calculations neither construct a causal-diamond bridge nor determine unprotected observables;
- they establish neither prescription independence nor large-N convergence;
- they do not address full-phase unpolarized IKKT;
- GPU eligibility is unchanged.

The note nowhere equates polarized localization with full-phase IKKT, the Paper II causal-diamond projector with Paper I's regulator, or a finite-N protected check with gravitational consistency (erratum 8). It does not revive the retired positivity-SDP route (erratum 14). This audit's report keeps the same scope.

**Verdict: VERIFIED_PASS (C6).**

## Wave 18 recommendation

**Single most decisive next computation:** an unprotected observable.

- **What:** $\langle\operatorname{Tr}X_3^2\rangle$ and $\langle\operatorname{Tr}X_{10}^2\rangle$ separately, for the SU(3) polarized model at Ω = 4.2 and 8.
- **How:** CPU rational hybrid Monte Carlo of the full Euclidean polarized integral, with Pfaffian-phase reweighting.
- **Acceptance gate:** the run must reproduce, within its statistical error, the localized $\langle\operatorname{Tr}\phi^2\rangle=\langle\operatorname{Tr}X_3^2\rangle-\langle\operatorname{Tr}X_{10}^2\rangle$ of this audit (−8.461284859, 2.360400065 and 18.0 at Ω = 2, 4.2, 8). That value is sector-resolved and confirmed by two independent implementations.

**Why this one.** The protected sector is now saturated:

- two independent implementations agree to $10^{-12}$;
- the residue conjecture holds exactly through N = 5, independent of coordinates;
- 10 of 11 N = 6 sectors are in hand.

A further exact-residue rank would only add one more data point to a conjecture already tested at four ranks. The unprotected observable is the first quantity that localization cannot supply, and every later Gate-4 step needs it. A non-polarized deformation or the causal-diamond bridge would need it too.

**Feasibility.** Najafian, Van Raamsdonk and Vilar López ([2611.03807](https://arxiv.org/abs/2611.03807), §10) report phase averages of 0.95 at N = 3 and 0.86 at N = 4. This method is neither Complex Langevin nor linear-contour IKKT.

**Fallback.** If the orchestrator wants the cheapest step first, finishing the N = 6 trivial sector in a dedicated run is next. It would confirm or refute the predicted $z_{(1^6)}\approx0.036944$.

## GPU eligibility

**No.**

- This audit found 0 CRITICAL, so 17D's CPU pre-flight is audited. However, that pre-flight covers localization, which needs no GPU: all of 17D's computations take seconds.
- The recommended Wave 18 computation is CPU-feasible at N = 3, and has no audited CPU pre-flight of its own yet.
- Complex Langevin and linear-contour IKKT stay excluded.

No GPU job spec is written, and nothing was launched.

## Certified versus numerical

**Certified**, meaning exact arithmetic or a proof checker:

- all residue sector rationals and the sums $5/4$, $10/9$, $21/16$, $26/25$ (exact Python rationals);
- coordinate independence for the tested choices;
- the Eq. (4.53)/(4.54) identity;
- the Lean bookkeeping: $h(a)$ for $a\le6$, $p(N)$ for $N\le6$, the divisor targets, the sums for $N=2..5$, the Eq. (4.53) constants and the cross-engine identity.

**Numerical**, meaning floating point with estimated errors:

- every real-Ω sector value and trace;
- the derivative identity;
- the N = 2 anchors T1, T2, T4, T5;
- the normalization-chain agreement;
- the Richardson limit of the deformation (the deformed values themselves are exact rationals).

**Process facts**, meaning measured runs:

- the mutation tables, the pytest and Lean reruns, the byte scans and the mirror comparison.

## Lean scope

`X17DAudit.lean` is pure `Init` under Lean 4.36.0. It has 9 theorems, 0 warnings, no `sorry` and no `native_decide`. Its axioms are $\subseteq$ {propext, Classical.choice, Quot.sound}, and `partition_counts` uses none. Five live mutations, run via `lean --stdin`, each fail inside the mutated theorem ([results](results/lean_results.json)). The file is generated from the residue ledgers by `make_lean.py`, so no rational is hand-copied.

It proves only exact bookkeeping:

- `h_values`: $h(2..6)$;
- `partition_counts`;
- `divisor_targets`;
- `sum2`–`sum5`: the sector rationals sum to $\sum_{d\mid N}d^{-2}$;
- `eq_4_53_constants`;
- `cross_engine_M1`.

The sector rationals are inputs. The contour and residue operator, the real-Ω integrals and every physical statement are outside Lean's scope.

## Budget

All work ran on local CPU with thread caps of 2. One heavy process ran at a time: the 1-minute load was checked before each launch, except the 34 s replay of 17D's identity, which started at load 46.

| Run | CPU |
|---|---:|
| Trapezoid table, first run (superseded) | 450 s |
| Trapezoid table, rerun | 676 s |
| Residues, N ≤ 4 with sensitivity and deformation | 248 s |
| Mutation probes, two passes | 669 s + 386 s |
| 17D identity replay | 35 s |
| N = 5/6 residues (N = 6 stopped at its 1200 CPU-s cap) | 1237 s |
| Anchors, refinement, reruns, JSON mutations, Lean, figure | about 60 s |

Metered total: about 63 CPU-min, including the clean-clone rerun of 17D's tests (20 s). Unmetered development and debugging runs before the first production run add an estimated ≤ 30 CPU-min. The total is below the 2 CPU-hour limit.

Remote and GPU spend: \$0. Nothing was pushed and no pull request was opened.

## Honest Open Limits

- The residue prescription is verified exactly only through N = 5. At N = 6 the trivial sector did not finish within the cap; its value is a prediction. Coordinate independence is shown for the tested tree, order and orientation families, not proved. A proof of Komatsu et al.'s prescription for general N is open.
- The real-Ω values carry estimated errors from step refinement, anchor changes, a 40-digit two-block check and agreement between two independent implementations. None of these is a rigorous floating-point enclosure.
- Only Ω ∈ {2, 4.2, 8}, N ∈ {3, 4}, and the protected observables $Z$ and $\langle\operatorname{Tr}\phi^2\rangle$ were audited. Higher moments $\langle\operatorname{Tr}\phi^{2k}\rangle$ were not checked.
- The mutation probe covers nine hand-chosen edits. It shows what 17D's checks can and cannot see; it does not prove that 17D's code is free of other defects. That assurance comes from the independent table, which agrees to $10^{-12}$.
- The literature novelty statement rests on alphaXiv and web searches, and is not exhaustive.
- Nothing here addresses unprotected observables, the causal-diamond bridge, non-polarized deformations or full-phase unpolarized IKKT. Polarized localization is not full-phase IKKT, and this finite-N protected check is not evidence of full gravitational consistency.
- The pre-production CPU estimate is not metered.
