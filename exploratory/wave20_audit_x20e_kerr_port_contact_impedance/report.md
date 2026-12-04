# Audit X20E · Kerr port contact impedance (Track 20E)

**Verdict: UNDERDETERMINED is the correct class, and the frozen rules give it literally. Paper II does not select a boundary ensemble (NOT-SELECTED). Its strongest reflective reading, a Dirichlet wall with Re Z₀ = 0, fails the gain screen for every Λ in the finite 19E surrogate, so the MIRROR clause's Λ condition is moot. Recommend RETIRE-scoped (20E recommended HOLD); the orchestrator and the user decide.**

Audited commits: pre-registration `12bc495ddcbf54223183d2e0580ad19370ed8afb` and results `167a62c9d6ea12c9fb7b8e86b5d0aee7dacc3aaf`, both on base `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. Track 20E was written by gpt-6.2-sol; this audit by claude-opus-5.5. All audit code is new. Track 20E's code was executed only in a detached checkout for the hygiene rerun.

| Task | Verdict | Key numbers |
|---|---|---|
| (a) Pre-registration | **CLEAN** | Freeze 18:12:08, results 18:22:29 (commit 18:23:23). The frozen files are unchanged, the brief hash matches, and the MIRROR clause and three regimes are verbatim from the dispatch brief. |
| (b) Boundary ensemble | **NOT-SELECTED** | Paper II's Dirichlet data belong to an outer round IR cavity with $N=1$, $N^i=0$ (line 441). Finite interfaces are glued, not walled (line 472). Granting Dirichlet anyway, the screen fails for every $\Lambda\in[10^{-320},10^{300}]$. |
| (c) Well-posedness (V2) | **SCOPE-CHANGED** | Lorentzian at all 101 latitudes for all 7 draws, ratio $2.77\times10^{-81}$ to $1.06\times10^{-80}$, matching 20E to 2.2e-16. The theorem is qualitative and its constants depend on this nondegeneracy. |
| (d) Gain arithmetic and scan | **CONFIRMED** | 84 D_need rows within 2e-11 relative. Counts 64,479 / 147,456 / 5,793 of 217,728, with 0 status mismatches. The Λ needed per slot is moot (table in (d)). |
| Cubic and c_g (V3) | VERIFIED_PASS + MINOR | 0.16047711694015057 vs 20E 0.16047711694015063 (2,497 states). The pair floor 13/2 > 3 is proved for all j, k in Lean. |
| (e) Outcome class | **UNDERDETERMINED** | Lean `literal_outcome` and `steelman_dirichlet`. |
| (f) Recommendation | **RETIRE-scoped** | Scope statement, postulate cost and the cheapest Gate 5 step are in (f). |

Severity tally: CRITICAL 0, MAJOR 0, MINOR 5, VERIFIED_PASS 9, OPEN 3. The findings are listed under "Findings", with audit IDs AP (pass), AM (minor) and AO (open) kept distinct from 20E's own V/M/m/O labels.

**Certified vs numerical.**
- **Certified** (exact or rigorous):
  - the nine SymPy gain-disk identities;
  - the Lean theorems in [AuditX20E.lean](AuditX20E.lean) (18 theorems, pure Init): the cost floor for all integers, the disk identity, the reactive-wall and ray lemmas, the rational brackets on the frozen headline numbers, and the literal decision rule;
  - git provenance facts;
  - the line-measure argument in (b).
- **Numerical:** the port-table recount, the Λ analysis at sampled band frequencies, the Brown–York tensor (120 digits), the cubic resolvent (50 digits), the Boltzmann comparison, and the rerun of Track 20E's suite.

## Findings

- **VERIFIED_PASS AP1 (pre-registration).** CLEAN, and UNDERDETERMINED follows literally. See (a) and (e).
- **VERIFIED_PASS AP2 (gain disk, D_need).**
  - The disk $(x-C)^2+y^2\le C^2-1$ with $C=(G^2+1)/(G^2-1)$ and real interval $[D,1/D]$, $D=(G-1)/(G+1)$, is re-derived.
  - All 84 frozen rows match to 2e-11 relative. The residual comes from 20E's `Decimal(str(gain))` rounding versus exact binary floats.
  - Weakest witness 9.991054975e-7 (GW250114, (2,1), low spin). Largest band 2.652368271342e-3 (GW190519_153544, (2,2)).
  - The 19E ODE witness gains agree to 2.1e-10.
- **VERIFIED_PASS AP3 (port scan).**
  - All 9,072 groups and 217,728 comparisons were recomputed with 0 status mismatches and 0 relative difference in the four bound columns. The 8,064 baseline failures are reproduced, including the minimum guarded margin 1.997712991474998e-6.
  - 19E's all-line bound dominates the exact band peak, and 20E's reactive bound $2/h$ is valid. The exact triangle Hilbert supremum is 1.762747174039086 at $u=1/\sqrt2$.
- **VERIFIED_PASS AP4 (Brown–York numbers).** Recomputed independently (see (c)).
- **VERIFIED_PASS AP5 (Friedrich–Nagy).**
  - Eq. (7.14) gives $q=-\Psi_4+\alpha\Psi_0+\beta\bar\Psi_0$. Eq. (7.15) gives $v^TBv\le\frac12(1-|\alpha|^2-|\beta|^2)v^Tv$, which requires $|\alpha|^2+|\beta|^2\le1$.
  - With $\alpha=0$, every $|\beta_{FN}|\le1$ is admissible, as 20E states.
  - Theorem 8.1 is local existence. Uniqueness is shown only for constant mean curvature.
- **VERIFIED_PASS AP6 (cubic numbers).** See "Cubic and c_g".
- **VERIFIED_PASS AP7 (Dirichlet POSTULATED).** The MIRROR steelman fails on Paper II's own text (see (b)).
- **VERIFIED_PASS AP8 (no Ohmic term from a closed sector).** 20E's argument holds (see (b)).
- **VERIFIED_PASS AP9 (Track 20E hygiene).**
  - The rerun at `167a62c` gives pytest 13 passed and Lean 4 theorems, all axiom-free, with no warnings or sorry.
  - `reproduce.py` exits 0 and leaves no tracked change.
  - Ancestry is correct. The mirror has 11 files and is byte-identical.
- **MINOR AM1 (V2 wording).** "Certified local well-posedness" (20E report, Task 2 table) and the handoff's "Dirichlet: PASS" overstate what holds. Details in (c).
- **MINOR AM2 (Λ clause moot, unstated).** 20E's scan tests $\Lambda\in\{0,1,10^{60},10^{66}\}$. It does not state that a contact-free wall fails for every Λ, which follows from the ray lemma and the sampled holes (see (d)).
- **MINOR AM3 (V3 scope).** "No on-shell transition" holds for the direct pair channel of the cubic truncation only. There are two cost-3 shear states, and the $c_g$ ratio formula is not well-posed from a boundary domain alone. See "Cubic and c_g".
- **MINOR AM4 (report hygiene).** 20E `report.md` line 177 (the brief said 178) holds a code span around commit 7ad0669 that opens with a backtick and closes with a dollar sign, which also leaves an unbalanced backtick. There are no other corruptions and no control bytes.
- **MINOR AM5 (thin tests).**
  - Field mutations in the pre-registration (D_need value; mirror bound $10^{60}\to10^{70}$) are caught by `test_freeze_ancestry` and `test_frozen_inputs_from_pins`.
  - Handoff mutations (outcome → MIRROR; band D_need 2.65e-3 → 3.65e-3) are caught by `test_handoff_regeneration_and_headlines`.
  - Two report mutations pass all 13 tests: the headline changed to "MIRROR · Recommend RETIRE", and 2.65237 → 3.65237.
- **OPEN AO1 (missing postulate).** A constraint-compatible timelike boundary action, a retarded state and a canonical source-to-flux map are all absent from Paper II. Whether a continuum limit along $B=sQ_*$ supplies an Ohmic term is undecidable from Paper II as written, because $Q_*$ is free.
- **OPEN AO2 (continuum bath).** The Λ-independence rests on two mechanisms, one of which is specific to the finite surrogate (see (d)).
- **OPEN AO3 (quantitative An–Anderson constants).** The existence time and neighbourhood at nondegeneracy $10^{-80}$ were not computed.

## (a) Pre-registration — CLEAN

**Timeline.**
- Dispatch: 17:50 −0500 (orchestrator ledger).
- Freeze `12bc495`: authored and committed 18:12:08.
- Results `167a62c`: authored 18:22:29, committed 18:23:23.

**Integrity checks.**
- The freeze's parent is the base, and the results commit's parent is the freeze.
- The three frozen files (`prereg_20e.json`, `Freeze20E.lean`, `freeze_inputs.py`) are byte-identical in both commits.
- The results commit touches 8 files, all inside 20E's folder.
- The pre-registration fixes:
  - the selection principle and BC classes (Dirichlet, conformal, mixed and dissipative, all POSTULATED);
  - the floor (GW250114 matched floor `null`; proxy 0.9704954694189286);
  - the scan: Re Z₀ ∈ {0, 1e-6, 1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.1, 1}, $\Lambda\in\{0,1,10^{60},10^{66}\}$ and $c_g\in\{0.5,1,2\}$;
  - the decision rules (MIRROR tolerance 1e-10, $\Lambda<10^{60}$, margin 1e-8);
  - 84 D_need rows.

**The ten-minute question.**
- Was the MIRROR clause tuned? No. The $\Lambda<10^{60}$ clause and the three regimes appear verbatim in the dispatch brief, whose sha256 `1fc73527…` matches the frozen `dispatch_sha256`.
- Was the 0.003 contact tuned? No. It sits above the inherited largest band D_need 2.652e-3 (X19E), so it was chosen from inherited inputs, not from new results.
- Could the outcome be anticipated? Yes, but only from X19E. A blind pre-registration would reach the same class, because MIRROR needs a derived Λ and Paper II has no source map, and both absorber classes need a matched floor that is null.
- So the frozen rules did not steer a result that was not already implied by inherited, audited facts.

**Literal application.** Of the frozen classes:
- MIRROR needs a derived Re Z₀ and a derived Λ below $10^{60}$;
- WEAK-ABSORBER-PASS needs a derived Re Z₀ and a matched floor;
- TOTAL-ABSORBER needs a derived |R| and a matched floor.

None holds. UNDERDETERMINED holds because Re Z₀ = 0 fails a guarded witness and Re Z₀ = 0.003 clears every D_need. This is certified in Lean by `literal_outcome`.

## (b) Boundary ensemble — NOT-SELECTED

**What Paper II uses** (`paper2/paper2_einstein_gravity.tex`, read-only).
- **Dirichlet cavity (line 441).** A finite spatial 3-ball $B_{R_*}$ carries the data $q_{AB}=R_*^2\mathring\gamma_{AB}$, $N=1$, $N^i=0$, $e_\alpha=W_\alpha=0$ on $S_{R_*}$. This is an infrared state-counting cavity with a round metric, unit lapse and zero shift.
- **Two-region gluing (line 472).** EH + GHY + Hayward corner terms across an unpinned shared sphere give Israel and Brown–York junctions $k_L+k_R=0$. This is transparent matching, not a reflecting wall.
- **Corner sewing and the Type-II clock (lines 476–482), and the single 4D cavity action with exact DtN flux (lines 601–606).** These are corner and cavity constructions; none places a timelike boundary at a near-horizon Kerr surface.

**Steelman MIRROR.** The argument runs:
1. Paper II's variational principle uses EH + GHY, which makes fixed induced metric the natural data.
2. It already uses a Dirichlet cavity.
3. The port is a fixed-offset timelike cylinder.
4. Fixing $h_{ab}$ there gives zero symplectic flux, a conservative wall and Re Z₀ = 0 exactly.

It fails on three counts:
- **GHY makes Dirichlet admissible, not selected.** Conformal, mixed and dissipative data have their own consistent boundary terms (20E's `selection` section). Paper II states no principle choosing among them at a finite timelike surface.
- **Paper II's actual Dirichlet data cannot be transplanted.** Its unit lapse, zero shift and round metric are incompatible with the Kerr wall. There the lapse is of order $\ell_P/M$, and the ZAMO frame-dragging component of the extrinsic curvature is $v\approx0.31$ (GW250114 median, equator). Moving the cavity condition to the Kerr wall is a new postulate.
- **At finite interfaces Paper II glues.** It does not wall them.

20E's label "POSTULATED ensemble; conditional GHY variation DERIVED" is correct.

**Following the consequence anyway.** Grant a derived Dirichlet Re Z₀ = 0.
- Literal class: still UNDERDETERMINED, because MIRROR also needs a derived Λ (Lean `steelman_dirichlet`; `mirror_needs_lambda`).
- Substance: the line would be dead. A contact-free wall fails the screen at every Λ (see (d)), so no source normalization could rescue it. This matches erratum 23's retired lossless wall.

**Can Λ be bounded from Paper II?**
- Paper II defines no source map $J$, so Λ has no derivation.
- The occupation-budget projector is a Paper II regulator and bootstrap truncation (erratum 8). It is not a flux normalization, and it is not Paper I's nonlinear regulator.
- If one guessed $J^\dagger J\sim s$ (one unit per boundary cell, $\log_{10}s\in[80.54,80.94]$), the band-peak need would be met only in the $1/\kappa_H$ slot (2.06 orders to spare). The other slots fall short by 11.40 ($R_A$), 13.07 ($r_+$) and 30.15 (Planck) orders.
- The point is moot, because no Λ passes.

**Steelman an absorber.**
- A closed finite Hermitian sector has a retarded response $\chi(\nu)=\sum_n|v_n|^2/(\nu-E_n+i0)$. Its absorptive part is a finite sum of delta lines.
- Re Z therefore vanishes on every open interval free of lines. After the surrogate's triangle broadening it vanishes outside finitely many windows, so it cannot be a constant positive Ohmic term on an open interval. 20E's argument holds.
- The Type-II clock does not change this, because it relabels time without adding continuum spectrum.
- A continuum limit along $B=sQ_*$ could produce absolutely continuous spectrum. But $Q_*$ is free in Paper II, and erratum 23 shows the probe-visible edge has no uniform lower bound as $B_{\rm ext}$ grows (2.74 at 104, 2.14 at 112). Whether such a limit gives a positive Ohmic term on the superradiant band is OPEN AO1, not derivable from Paper II as written.

## (c) Well-posedness (V2) — SCOPE-CHANGED

**Independent recomputation** ([brown_york_own.py](brown_york_own.py)).
- Setup:
  - Kerr in Boyer–Lindquist coordinates with $M=1$.
  - Wall $r_w=r_++(r_+-r_-)e^2/(4r_+^2)$ with $e=\ell_P/M_{\rm source}$.
  - $\Pi=H\gamma-A$ with $A_{ab}=\frac12n^r\partial_rg_{ab}$, in a ZAMO frame, at 120 digits, for all 7 frozen draws and 101 latitudes.
- Results:
  - Every point is Lorentzian (one negative and two positive eigenvalues of the form), with a common timelike direction and real mixed eigenvalues.
  - The ratio $\lambda_{\min}/\lambda_{\max}$ of $\Pi^a{}_b$ spans $2.77\times10^{-81}$ (GW190519) to $1.06\times10^{-80}$ (GW250114 high spin, low mass). It matches 20E's `geometry.json` to at most 2.2e-16 relative.
  - The ratio divided by $e^2$ lies in 0.236–0.384 and is unchanged at 1000 times the mass (the $(\ell_P/M)^2$ scaling). The GW250114 median equatorial value is 0.33244.
  - Equatorial proper offset: $e(1+O(10^{-41}))$.
  - Frame dragging is $O(1)$: $v=0.3085$ (GW250114 median, equator), and $v^2/b^2$ contributes at most 27–41% of the ratio, depending on the draw.
  - The mixed eigenvalues of $\Pi^a{}_b$ at the GW250114 median equator are $5.79\times10^{-41}$ and $5.74\times10^{39}$ (twice), in $1/M$ units.

**Hypotheses of An–Anderson** (arXiv:2505.07128v2).
- Assumption (*) needs $\Pi$ nondegenerate of signature $(1,n-1)$ up to sign, with $\Pi(\partial_t,\partial_t)<0$ and a common timelike cone. All of these hold, so Theorem 1.1 applies qualitatively. The exterior problem is covered with $\Pi\to-\Pi$.
- But:
  - Theorem 1.1 is an open-embedding statement (Nash–Moser) with an unquantified neighbourhood.
  - Theorem 4.1's estimate carries $C\lambda^{-1/2}$, and "the constant C depends on a bound for the non-degeneracy of the Lorentz metric Π". Here that bound is the $10^{-80}$ ratio.
  - Remark 6.3 gives $t_*=O(\lambda)$ with λ small.
  - §8 notes that $\Pi$ degenerates on Rindler surfaces and that "similar remarks hold for the near-horizon (Schwarzschild-type) solutions".
- So the cylinder is Lorentzian at fixed offset but $10^{-80}$ from the degenerate regime. Nothing in the theorem controls the constants or the neighbourhood there.

**Inference, not computed.** If the theorem's small parameter must lie below the proper offset $\rho\approx\ell_P$, the guaranteed time in Kerr time is about $\rho/\alpha\sim1/\kappa_H\approx4.7M$ (GW250114 median, $\kappa_H=0.2117$). The first echo needs $\Delta t\approx(2/\kappa_H)\ln(M/\ell_P)\approx865M$.

**Verdict and scope.**
- "Certified local well-posedness for compatible smooth near-Kerr data" should read: qualitative local existence for data in an unquantified neighbourhood and for an unquantified time, with constants depending on a $10^{-80}$ nondegeneracy bound.
- That is MINOR AM1. It does not move the outcome, because the ensemble is POSTULATED either way.
- The reduced Robin and Sommerfeld energy estimates are standard for the reduced wave model, as 20E scopes them. The Friedrich–Nagy family is VERIFIED_PASS AP5.

## (d) Gain arithmetic and scan — CONFIRMED

**Gain disk** ([gain_disk_own.py](gain_disk_own.py), SymPy; Lean `disk_identity`, `endpoint`).
- $G|R_w|\le1$ with $R_w=(1-Z)/(1+Z)$ is exactly the disk above.
- Its minimal real part at reactance $y$ is $x_{\min}\approx D+Dy^2/(1-D^2)$.
- For $Z=\Lambda Z_b$ (Re Z₀ = 0), the Λ window solves $(\Lambda a-C)^2+\Lambda^2b^2\le C^2-1$.
- **Ray lemma** (Lean `ray_outside`): the ray meets the disk only if $\cos\arg Z_b\ge1/C\approx2D$, independent of Λ. A purely reactive $Z$ never passes (`reactive_fails`).

**Nine medians** ($D_{\rm witness}$ / $D_{\rm band}$, X19E MST gains):

| Event | (2,2) | (2,1) | (3,3) |
|---|---|---|---|
| GW150914 | 5.7117e-4 / 5.8693e-4 | 1.26786e-6 / 1.26923e-6 | 8.7965e-6 / 1.04421e-5 |
| GW190519_153544 | 2.48936e-3 / 2.65237e-3 | 3.16329e-6 / 3.16381e-6 | 6.25435e-5 / 8.09430e-5 |
| GW250114 median | 4.83526e-4 / 4.95456e-4 | 1.13284e-6 / 1.13443e-6 | 7.05094e-6 / 8.30530e-6 |

**Port scan** ([port_scan_own.py](port_scan_own.py)).
- The counts are reproduced exactly: 64,479 FAIL_GUARDED_WITNESS, 147,456 CLEARS_EMPIRICAL_BAND_PEAK and 5,793 UNRESOLVED, over 217,728 comparisons.
- Every contact × Λ × slot cell is covered by at least 1,512 comparisons.
- The witness Re Z and Im Z agree with 19E to 3.4e-14 and 5.5e-10, and the band peak to 3.4e-15.

**New: the Λ clause is moot.** For a contact-free wall (Re Z₀ = 0), all 6,048 geometric rows and all 2,016 stress rows fail at some sampled band frequency for every Λ. The guarded gain is used throughout. There are two mechanisms:
1. **Coverage hole.** In 5,985 of 6,048 geometric rows, Re Z_b = 0 exactly at a sampled frequency, at least 0.0715 h from the nearest triangle edge. No Λ helps. In the Planck slot the covered fraction of the band is below float resolution (the band edge is about $10^{40}h$).
2. **Phase.** The other 63 rows (all in the $1/\kappa_H$ slot) fail the ray test. Their largest $C\cos\arg Z_b$ is 2.53e-11, so the bath is almost purely reactive there.

A brute-force grid of 1,241 values over $\Lambda\in[10^{-320},10^{300}]$ confirms that every row fails. The smallest worst-sample loop excess is 2.0013e-6.

**Λ needed per slot.** These are the minimum over rows of $\log_{10}(D_{\rm witness}/\max_{\rm band}{\rm Re}Z_b)$, matching X19E's `closest_orders_short` to 2.1e-14. They are formal: by the result above, no Λ passes.

| Slot | Band-peak need (geometric) | minus $\log_{10}s$ | All-line lower bound | Band-peak need (stress) |
|---|---|---|---|---|
| $(R_A/\ell_P)/\kappa_H$ | 110.69 | +30.15 | 106.79 | 35.45 |
| $1/\kappa_H$ | 78.48 | −2.06 | 66.77 | 3.20 |
| $R_A$ | 91.94 | +11.40 | 66.37 | 16.69 |
| $r_+$ | 93.62 | +13.07 | 66.34 | 18.37 |

Here $\log_{10}s\in[80.54,80.94]$ with $s=32\pi^2c_g^2/g^2$.

The two mechanisms differ in scope (OPEN AO2):
- **Holes** are a property of the finite broadened line measure and would close in a continuum bath.
- **Phase failures** persist under any rescaling. A frequency-dependent reactive counterterm, which is not derived, could open windows in the 63 phase-only rows.

## Cubic and c_g (Probe 5, V3)

**Benchmark** ([cubic_own.py](cubic_own.py)).
- Own Racah-formula 3j and 6j symbols (exact rationals times one root), with exact $g=2/25$ and caps $j\le6$, $k\le19$, $f+z\le26$:
  - $g^2\sum|v|^2/(E-3)=0.16047711694015057$ with 2,497 states. 20E has 0.16047711694015063; the difference is 5.6e-17.
- Natural caps ($j\le31$, $k\le26$): 0.1787264479182188 with 3,277 states.
- The edge is 13/2 in both. Five textbook Racah spot checks pass.

**On-shell kinematics** (Lean `scalar_floor`, `shear_floor`, `pair_floor`, `pair_floor_sharp`, `no_onshell`).
- For all integers $j\ge2$, $k\ge1$:
  - $2kf=2k^2+j(j+1)\ge7k$;
  - $2kz=2k^2+(j-1)(j+2)\ge6k$;
  - every scalar–shear pair costs at least 13/2, attained at scalar $(2,2)$ with shear $(2,1)$.
- So no pair is on shell with a cost-3 probe, and a single scalar (at least 7/2) already exceeds 3. VERIFIED_PASS AP6.

**Scope** (MINOR AM3).
- There are two cost-3 shear states, $(j,k)=(2,1)$ and $(2,2)$, so "the cost-3 probe" names a choice.
- The statement holds for the direct pair channel of the cubic truncation only. Erratum 23 shows that pair–triple couplings lower the probe-visible edge below 3 (2.74 at $B_{\rm ext}=104$, 2.14 at 112). 20E's V3 does not mention this.

**Is the c_g formula well-posed once a boundary domain is given?** No, not from the domain alone.
- $c_g=(R_A/\kappa)\langle12|H_3|p\rangle/\langle12|V_3|p\rangle$ needs nonzero matrix elements in one identified Hilbert space. In the benchmark every pair is off shell by at least 7/2, so the elements are off-shell numbers whose ratio depends on the matching convention.
- The formula also needs a cost clock λ to identify cost with Kerr frequency, and a ratio that is the same in every channel, or else a matching functional declared in advance.
- 20E lists these conditions, and its conclusion "c_g stays POSTULATED" is correct.

## (e) Outcome class — UNDERDETERMINED

The frozen rules give UNDERDETERMINED literally (see (a); Lean `literal_outcome`). The steelmanned Dirichlet reading also gives UNDERDETERMINED (`steelman_dirichlet`), and MIRROR is unreachable without a derived Λ (`mirror_needs_lambda`). No other class fits: there is no derived Re Z₀, |R| or matched floor.

The class is right in substance too:
- Paper II's postulates leave Re Z₀ free across the threshold.
- Re Z₀ = 0 fails for every Λ.
- Re Z₀ = 0.003 clears every D_need with $|R|=0.9940179$ (Lean `contact_reflection_bracket`).
- The historical proxy window reaches Re Z = 0.014973 (Lean `proxy_window`).

## (f) Decision support

**Scoped retirement statement (draft).**
- **What it claims.** Within Paper II's stated action, constraints and boundary constructions, no timelike boundary ensemble, retarded state or source-to-flux normalization is selected at a near-horizon Kerr port. Those constructions are:
  - the Dirichlet IR cavity;
  - two-region gluing;
  - null-corner sewing;
  - the Type-II clock.

  Paper II as written therefore gives no derived wall reflectivity and no derived echo prediction for GW150914, GW190519_153544 or GW250114. The one reflective finite-surface condition it uses elsewhere, Dirichlet, would give a lossless wall that fails the superradiant gain screen for every source normalization Λ in the finite 19E surrogate.
- **What it does not claim.**
  - Nothing about observed signals: no on-source search was run and no strain was accessed.
  - No general no-go for quantum gravity or for echoes in other frameworks.
  - Nothing about extensions that add new boundary data. A postulated contact law can pass the screen.

**Cost and character of the missing postulate.**
- The postulate is "a constraint-compatible timelike boundary action, a retarded state and a canonical source-to-flux map, fixing Re Z₀ on the band". This is new boundary physics, not a modest completion.
- Paper II's only finite-surface prescriptions are an IR Dirichlet cavity incompatible with the Kerr wall, and transparent gluing.
- A falsifier built on the postulate would test the postulate, not Paper II, so it would not count as "derived" for Gate 5.
- Any such postulate must also:
  - survive the $10^{-80}$ nondegeneracy at the wall;
  - give Re Z₀ ≥ D_need (9.991054975e-7 to 2.652368271342e-3) across the band;
  - come with a matched GW250114 detectability floor, which is null today.

**Literature candidates** (full-text reads).

| Candidate | Parameter-free? | Against the screen | Status for this program |
|---|---|---|---|
| Membrane viscosity $\eta=1/16\pi G$ | Yes | $Z=1$, $R=0$: total absorber, no echo | Assumes a classical horizon; this is GR, not an echo source |
| Boltzmann reflectivity (Oshita–Wang–Afshordi arXiv:1905.00464; Wang–Oshita–Afshordi arXiv:1905.00446) | Modulus yes. The phase and delay need a free dissipation parameter γ | $\lvert R\rvert=e^{-\pi\lvert\tilde\omega\rvert/\kappa_H}$ passes at all 120 X19E samples. Equivalent Re Z is at least 46.6 × D_need; in-band $\lvert R\rvert$ is 1.1e-4 to 0.70 | Not derived from Paper II. Frequency-dependent, not Ohmic. Erratum 15 excludes the exact full-axis modulus for bounded, causal, passive walls |
| Area quantization (Cardoso–Foit–Kleban arXiv:1902.10164; Agullo et al. arXiv:2007.13761) | No: α is free (about 1–30) and the line width is free or bounded only | Agullo et al. state a minimum absorption frequency $2\Omega_H$ for the (2,2) mode (their Eq. 4). Inference: with no line inside the superradiant band, the wall is a mirror there and fails | Phenomenological; Bekenstein–Mukhanov heuristics |
| Absorption threshold (Maggio–Pani–Ferrari arXiv:1703.03696) | Not a law | $\lvert R\rvert^2\lesssim0.996$ quenches the scalar $l=m=1$ instability. The flux form of this screen needs 1.055% absorption at the largest band gain | Consistent in size with the gain screen |

None is both free of parameters and derivable within Paper II. The derivations of 1905.00464 run through detailed balance, CP symmetry and a fluctuation–dissipation argument with a modified dispersion relation. They fix the modulus as $e^{-|\tilde\omega|/(2T_H)}$ but leave γ free.

**Cheapest next Gate 5 computation.** The cosmo row of X19F's inventory, which X19F also judged closest to ready. The echo row is now further away: it lacks $c_g$, Λ, Z₀, the clock and a floor. The step has two parts:
1. A derivation (pen and paper, with a Lean sign certificate) that the Paper I/II dark-entropy component is non-interacting in FRW with non-increasing energy density, so $1+w\ge0$ at every redshift. CPU cost is negligible.
2. A power run of 17F's frozen $A_L$-free CPL statistic, with a threshold declared in advance, on DESI DR2 plus each SN sample. This is about 1 local CPU core-hour and needs no remote compute.

The derivation is the blocker, not the compute.

**Recommendation: RETIRE-scoped.** 20E recommended HOLD.
- UNDERDETERMINED is confirmed, and the missing piece is new physics rather than a completion.
- The one boundary condition Paper II actually uses fails for every Λ.
- No parameter-free candidate exists within Paper II.
- Four consecutive tracks (17E–20E) have produced no derived port normalization (Λ, Z₀, $c_g$ or the clock). The one derived port property, 18E's lossless published sector, fails the gain screen (erratum 23).
- **Reopen trigger:** a timelike boundary action, retarded state and source-to-flux map adopted into the theory, with Λ and Re Z₀ derived and a matched GW250114 floor.
- HOLD remains defensible if the user wants to keep the postulate track. In that case the Wave 21 pilot (16–32 CPU core-hours) should be labelled POSTULATED-extension, not derived.

**Severity per 20E claim.**

| 20E claim | Audit label |
|---|---|
| Overall UNDERDETERMINED | VERIFIED_PASS (literal and in substance) |
| Recommend HOLD | Not a defect; the audit recommends RETIRE-scoped |
| V1 frozen thresholds | VERIFIED_PASS |
| V2 well-posedness | VERIFIED_PASS for the numbers; MINOR AM1 for the scope |
| V3 cubic | VERIFIED_PASS for the numbers; MINOR AM3 for the scope |
| V4 port scan | VERIFIED_PASS; MINOR AM2 (Λ independence unstated) |
| M1 source map and retarded domain missing | VERIFIED_PASS |
| M2 no derived contact law or matched floor | VERIFIED_PASS |
| m1 historical proxies | VERIFIED_PASS (0.946372 and 0.970495 come from replayed $\alpha_{50}$ values; GW250114 floor null) |
| Missing postulate | VERIFIED_PASS; its cost is OPEN AO1 |
| Wave 21 pilot | OPEN, conditional on the postulate and $Q_*$ |
| Report and tests | MINOR AM4, MINOR AM5 |

## Hygiene and reproduction

- **Reproduce.** `python3 -B reproduce.py` (about 32 s) regenerates [audit_results.json](audit_results.json) and [wave21_audit_handoff.json](wave21_audit_handoff.json) byte for byte. `hygiene_20e.py <checkout of 167a62c>` produced [hygiene_20e.json](hygiene_20e.json).
- **Inputs.** All inherited inputs are git blobs at pinned commits with sha256 checks ([common.py](common.py)). Methodological choices are in [decisions.tsv](decisions.tsv).
- **Lean.**
  - [AuditX20E.lean](AuditX20E.lean): 18 theorems, pure Init, 0 warnings, no sorry and no native_decide.
  - Axioms are within {propext, Classical.choice, Quot.sound}.
  - Six live mutations break compilation, and the tests check each one.
  - **What the Lean covers:** the cost floor for all integers; the gain-disk identity, endpoint, reactive-wall and ray lemmas over ℚ; rational brackets for the largest band D_need, the weakest witness D_need, the 0.003 contact $|R|$ and the proxy window; the frozen decision rules as a Boolean function.
  - **What it does not cover:** Brown–York, the bath impedance, the port scan, the Wigner symbols and the floating-point gains.

## Honest Open Limits

- **The Λ-moot result is for the finite 19E surrogate at the X19E sampled frequencies.** Its hole mechanism would vanish in a continuum bath. The phase mechanism assumes no frequency-dependent reactive counterterm (OPEN AO2).
- **The An–Anderson constants at nondegeneracy $10^{-80}$ were not computed.** The $1/\kappa_H$ existence-time estimate is an inference (OPEN AO3).
- **The literature table rests on full-text reads**, not reimplementations, with two exceptions computed here: the Boltzmann check uses X19E's MST gains with the modulus only, and the area-quantization "mirror in band" statement is an inference from Agullo et al. Eq. (4) that ignores the width of the $\Delta N=0$ line.
- **The Paper II reading covers the text at base `35f67a9`.** An unpublished construction could still select a boundary ensemble.
- **The 6.5 pair floor is exact; its physics is not.** It concerns the 19E finite model. It says nothing about the physical curved Kerr cubic, which no one has computed.
- **The cheapest Gate 5 step is judged from X19F's inventory.** Its derivation might fail.
- **Track 20E's suite was rerun as committed.** Only six field mutations were tried.
