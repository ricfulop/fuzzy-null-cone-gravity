# Audit X21F — Does Track 21F's NOT-DERIVABLE verdict hold?

**21F's NOT-DERIVABLE verdict stands.**

- The pre-registration is CLEAN.
- For the postulates of the pinned Paper I and Paper II, the candidate list is COMPLETE.
- Every FRW witness and Lean certificate is CONFIRMED by independent exact code.
- DESI DR3 BAO is not public in the official release metadata.
- **Recommendation:** a scoped KILL of the dark-entropy sign route. For Gate 5, choose option (d): record the gate as obstructed for the present postulates.

These are recommendations. The orchestrator and the user decide.

| Task | Verdict | Key numbers |
|---|---|---|
| (a) Pre-registration | CLEAN | Freeze `614a3af` came 456 s before results `6fe0030`. The frozen files are unchanged. Parent chain `35f67a9` → `614a3af` → `6fe0030`, with no quarantined ancestor |
| (b) Candidate completeness | COMPLETE | 9 further identifications tested; none closes the native chain. The strongest reduce to CONDITIONAL chains with named postulates |
| (c) Witnesses and certificates | CONFIRMED | All continuity residuals are 0. $1+w_D=1/5$ and $-1/3$; fixed dust $\mp1/3$; $1+w_{\rm fit}=-7/11$ at $a=3/4$. Lean: 7 + 7 theorems; 6 + 6 live mutations fail |
| (d) DR3 status | NOT PUBLIC | The latest public DESI data release is DR1. DR3 appears on no release page (checked 2026-12-04 00:53 UTC) |
| (e) Outcome class | NOT-DERIVABLE | Follows literally from the frozen rule and substantively from (b) |
| (f) Gate 5 and route | KILL (scoped); option (d) | 0 of 17 inventory classes ready. Option (a) has a frozen conditional test but earns no derived credit |

**Scope.**

- **Audited work.** Track 21F by gpt-6.2-sol on `research/wave21-track21f-dark-entropy-nonphantom-2026-12-03`, at pre-registration `614a3afecb3e3740071c3f8f320e69e0b1695736` and results `6fe0030efe723f712a532fefb483b6cde9c76b69`.
- **Audit branch.** `research/wave21-audit-x21f-dark-entropy-nonphantom-2026-12-03`, from clean `main` `35f67a9beda43ede9f3e26620517ffbb4a975e1b`.
- **Replay.** 21F's suite was rerun from a `git archive` extract of `6fe0030` in a temporary directory.
- **Independence.** The witness checks were written from the equations in 21F's report, not from its code.
- **Certified** means exact symbolic or rational arithmetic (sympy) or a Lean proof. **Numerical** means floating point.
- Judgments about what the manuscripts contain cite file and line. Inferences are labelled.
- Every number below is produced by [reproduce.py](reproduce.py) and stored in [audit_x21f_handoff.json](audit_x21f_handoff.json).

## Severity tally and per-claim results

Severity tally | CRITICAL 0 | MAJOR 0 | MINOR 3 | VERIFIED_PASS 10 | OPEN 3

| 21F claim | 21F label | Audit result |
|---|---|---|
| Verdict NOT-DERIVABLE | headline | VERIFIED_PASS |
| Task 0 freeze | COMPLETE | VERIFIED_PASS; MINOR X-m1 (rule precedence) |
| M1 AH | MAJOR | VERIFIED_PASS |
| M2 CD | MAJOR | VERIFIED_PASS; MINOR X-m2 (omitted Paper II evidence) |
| M3 RV | MAJOR | VERIFIED_PASS; MINOR X-m2 (omitted Paper II evidence) |
| V1 conventions | VERIFIED_PASS | VERIFIED_PASS |
| V2 same geometry | VERIFIED_PASS | VERIFIED_PASS; domain is $z<0.5874$, global version supplied |
| V3 exchange | VERIFIED_PASS | VERIFIED_PASS |
| V4 Lean | VERIFIED_PASS | VERIFIED_PASS |
| m1 DR3 | MINOR | VERIFIED_PASS (still not public) |
| O1 no embedding | OPEN | OPEN, agreed |
| O2 minimal bridge | OPEN | OPEN, agreed; it is Gate 5 option (a) |
| O3 inventory | OPEN | VERIFIED_PASS: 0 of 17 ready, no evidenced one-wave path to a derived falsifier |
| Recommendation scoped KILL | — | VERIFIED_PASS |
| Hygiene and replay | — | VERIFIED_PASS; MINOR X-m3 (replay environment) |

## (a) Pre-registration — CLEAN

**VERIFIED_PASS X-V1.** Custody holds, and the verdict follows literally from the frozen rules.

- **The freeze commit.** `614a3af` contains exactly `prereg_21f.json` and `Prereg21F.lean`, and its parent is `35f67a9`.
- **The results commit.** `6fe0030` adds the six other files. A `git diff` of the two frozen files between the commits is empty, and the parent of `6fe0030` is `614a3af`.
- **Timing.** Committer times are 19:25:05 and 19:32:41 EST, 456 s apart.
- **Quarantine.** `c3c4dca`, `a0a5f68` and `417c8be` are ancestors neither of `6fe0030` nor of this audit's HEAD.
- **Frozen content.** The freeze fixes:
  - the three candidates, AH, CD and RV, with their paper sections;
  - four required links;
  - the definitions of DERIVED, CONDITIONAL, NOT-DERIVABLE and UNRESOLVED;
  - the dormant falsifier. This is 17F's $Q$ with $A_L$ free on $[0.6,1.8]$, with DR3 replacing only DR2 BAO, C1 as reference and C2–C6 as the decision family. It uses X17F's correlated min-p, a familywise threshold of 27/10000 with Bonferroni over the three SN samples, a kill rule and a power plan.
- **The literal verdict.** `adjudicate false true _` returns `notDerivable`, which is ineligible, so Task 2 stays dormant.

**Was the candidate list chosen to make NOT-DERIVABLE easy? No.**

- The three candidates are the three examples given in the 21F brief (`task_21f.md`, Task 0).
- The alternative NOT-DERIVABLE criterion, "no candidate identification yields a cosmological component", is also the brief's.
- The freeze content depends on no result, and the brief only requires the freeze to precede the recording of results.
- The short gap means the analysis was probably drafted quickly or before the freeze commit. That is permitted.
- Section (b) shows that no omitted identification would change the verdict.

**MINOR X-m1.** The frozen precedence hides an existing conditional chain.

- The frozen rule returns NOT-DERIVABLE whenever the scoped certificate exists, even when a chain with named postulates also exists.
- `AuditX21F.frozenRuleMasksConditional` proves both `adjudicate false true true = notDerivable` and `adjudicate false false true = conditional`. It uses a verbatim copy of the frozen definitions, and the test suite checks that text against `614a3af`.
- Such a chain does exist. Take AH, plus an isolated-horizon area-law entropy $S_D=3/(8G^2\rho_D)$, separate conservation and $\dot S_D\ge0$. Together they give $1+w_D\ge0$ (`AuditX21F.monotoneTraceSign`).
- So under the frozen rules Task 2 can never activate once the existence links fail.
- This is not a compromise:
  - the precedence was declared before the look (the frozen CONDITIONAL text requires that "neither native derivation nor scoped failure certificate succeeds");
  - 21F reports the bridge as O2;
  - the route reappears as Gate 5 option (a).
- **Reading the verdict.** NOT-DERIVABLE here means "no native chain", not "no conditional chain".

## (b) Candidate completeness — COMPLETE

I read Paper I (`paper1/paper.tex` and `paper1/sections/`) and Paper II (`paper2/paper2_einstein_gravity.tex`) in full, read-only. The table tests each identification that 21F did not freeze. A dash means no link is defined.

| Candidate | Existence | Conservation | Monotonicity | Sign | Closes native chain |
|---|---|---|---|---|---|
| Paper I backreaction with a stated state | POSTULATED: state and renormalization unspecified | Only if renormalized covariantly | None | dS-invariant state: $w=-1$; other states unsigned | No |
| Paper I one-loop entropy benchmarks | OPEN: log coefficients on fixed saddles | — | — | A log term keeps the monotone map | No |
| Paper II Type-II clock in a dS static patch | OPEN: fixed Λ; P3 restricts the slicing | — | No eternal monotonicity (recurrence) | None | No |
| Wave 14 Gate 3 mean diamond first law | Λ as integration constant, free amplitude | Exact | Trivial | $w=-1$ only if Λ is exhaustive | No |
| Wave 14 Gate 3 dark-area monotone trace | POSTULATED | POSTULATED | POSTULATED | Follows (Lean) | No; it is the O2 bridge |
| Wave 14 Gate 3 diamond-endpoint fluctuation | Fluctuation only, no mean stress | — | — | None | No |
| Generalized second law restricted to a sector | POSTULATED | POSTULATED | POSTULATED | Same as the monotone trace | No |
| Canonical modulus (outside both papers) | POSTULATED ansatz | Only if uncoupled | — | Fixed by the Lagrangian; coupling allows apparent phantom | No |
| IKKT cosmology | None among promoted inputs | — | — | — | Not a candidate |

**VERIFIED_PASS X-V2.** No omitted identification closes existence, conservation, monotonicity and sign from the papers' postulates. The strongest ones reduce to CONDITIONAL chains, each needing a named postulate.

1. **Paper I backreaction with a stated state.**
   - What Paper I gives: the formal equation $E_{ab}[\bar g]+\langle E^{(2)}_{ab}[h,h]\rangle_G=O(\hbar^2)$. Paper I adds that coincident products "require a renormalization prescription in the continuum" (`paper1/paper.tex` line 405), and that four-dimensional backreaction on curved saddles "remains open" (line 407).
   - With a de Sitter-invariant state (inference, standard QFT in curved space): a renormalized stress is proportional to $g_{ab}$, so $p=-\rho$ exactly. That is a renormalization of the free $\Lambda$ (`paper1/sections/nonlinear_action.tex` line 31; Paper II $\Lambda_{\rm R}$, line 54).
   - Its size relative to the critical density is of order $(\ell_P H_0)^2\approx1.4\times10^{-122}$ times an O(1–10) coefficient. This is a numerical order of magnitude.
   - Away from de Sitter, the sign of $\rho+p$ for a renormalized quantum stress is not fixed. Onemli and Woodard show that quantum effects can render $w<-1$ on cosmological scales ([arXiv:gr-qc/0406098](https://arxiv.org/abs/gr-qc/0406098), Phys. Rev. D 70, 107301).
   - Either the stress saturates the bound and is degenerate with $\Lambda$, or it carries no sign.
2. **Paper I one-loop entropy benchmarks.**
   - These are logarithmic coefficients on fixed saddles: the de Sitter $S^4$ value $-571/45$ (`paper1/paper.tex` line 324), and rank sums for flat and AdS space only (lines 361–365).
   - Certified, symbolic: for an area law with a log term, $S(A)=A/(4G)+c\ln A$, $dS/dA>0$ exactly when $A>-4Gc$.
   - For the illustrative $c=-571/45$, this needs $A>2284/45\,G\approx50.8\,\ell_P^2$.
   - So the log term preserves the monotone density map at every cosmological area. It adds neither existence nor monotonicity.
3. **Paper II's Type-II clock in a de Sitter static patch (CLPW).**
   - CLPW build the observer-dressed static-patch algebra at fixed $\Lambda$. They find a Type II$_1$ algebra whose maximum-entropy state is empty de Sitter ([arXiv:2206.10780](https://arxiv.org/abs/2206.10780)).
   - Paper II's version is a finite-dimensional block-diagonal analogue with $H_{\rm obs}=\hat q\ge0$ (line 481).
   - Three Paper II facts close this candidate:
     - Postulate P3 is "isolated or static-$c=0$ dS horizon selection" (line 679).
     - The real-$\gamma$ Kodama derivation is retracted on flat FLRW de Sitter, with a 107.51% sign-flip error, and Painlevé–Gullstrand slicing gives $k_{\rm PG}<0$ (line 675).
     - The budgeted sector is a finite Hilbert space (line 78) on which $H_P=PHP$ acts unitarily (line 168).
   - Certified (standard argument): on a finite space, $f(t)=\langle\psi(t)|O|\psi(t)\rangle=\sum_{jk}\bar c_jc_kO_{jk}e^{i(E_j-E_k)t}$ is a trigonometric polynomial.
     - Suppose $f$ is nondecreasing on $[0,\infty)$ and $f(t_1)-f(0)=\varepsilon>0$. Then $f(t)\ge f(0)+\varepsilon$ for all $t\ge t_1$.
     - But almost periodicity gives arbitrarily large $\tau$ with $|f(\tau)-f(0)|<\varepsilon/2$, a contradiction.
     - So no fixed cost, clock or subsystem-entropy observable is monotone for all time unless it is constant.
   - A monotone epoch needs a chosen initial state, which is an added postulate.
4. **Wave 14 Gate 3 mean diamond first law** (historical prose, labelled conditional in its own Honest Open Limits).
   - It yields Friedmann with $\Lambda$ as an integration constant: conserved, $w=-1$, free amplitude.
   - The chain closes only if $\Lambda$ is the entire dark stress. 21F's M3 already identifies that exhaustiveness as extra input.
   - As a postulate it would give the sharpest statement, $w=-1$ at every $z$.
   - For context only (numerical, phenomenological, $A_L$ free, not a detection): at 17F's C4 points the ΛCDM-minus-CPL $\Delta\chi^2$ values are 14.0709 (Union3), 18.5739 (DES-SN5YR) and 8.0878 (Pantheon+). Their naive local two-degree-of-freedom equivalents are $3.33\sigma$, $3.91\sigma$ and $2.38\sigma$. No familywise or look-elsewhere correction was applied, and removing all CMB information weakens such preferences (erratum 16).
5. **Wave 14 Gate 3 dark-area monotone trace.**
   - It uses $S_{\rm DE}=3/(8G^2\rho_{\rm DE})$, with $dS_{\rm DE}/dt=9H(1+w)/(8G^2\rho_{\rm DE})$ under separate conservation (certified, residual 0).
   - This is 21F's POSTULATED AH construction, and the O2 bridge with $C=\rho^2/k$ (`AuditX21F.monotoneTraceSign`).
   - With exchange, only $w_{\rm DE}\ge-1-\Omega_m/\Omega_{\rm DE}$ survives, as Gate 3 itself states.
6. **Wave 14 Gate 3 diamond-endpoint fluctuation.**
   - The RMS dark-area fluctuation is $\delta A/A\approx1.2\times10^{-61}$. It is a fluctuation, with no mean stress and no density map.
   - X19F's inventory row `diamond_endpoint` records that the projector "does not identify a cosmological dark entropy".
7. **Generalized second law restricted to a sector.**
   - Restricting $S_A+S_{\rm bulk}$ to one sector requires giving that sector its own horizon entropy, which is item 5.
   - The total-fluid version is near-powerless (numerical table in (c)). Violating it today needs $w_0<-1-\Omega_m/(1-\Omega_m)$, which is $-1.4809$, $-1.4647$ and $-1.4487$ at the three C4 points.
8. **Canonical modulus** (Wave 14 Gate 6, historical prose, outside both papers).
   - For a minimally coupled canonical scalar, $\rho+p=\dot\phi^2\ge0$ holds for that chosen Lagrangian.
   - Per erratum 24, this sign holds by construction of the ansatz; it is not an identity of the present postulates.
   - The potential is not matched to any compactification.
   - A coupling to dark matter makes anchored-matter fits appear phantom ([Das, Corasaniti and Khoury, arXiv:astro-ph/0510628](https://arxiv.org/abs/astro-ph/0510628)). This is the V3 mechanism.
9. **IKKT cosmology.**
   - The promoted IKKT inputs are the polarized localization benchmarks (erratum 20) and the retired positivity pre-flights.
   - X19F's inventory row `ikkt_polarized` records "No physical large-N/damping map, state or cosmology", and 15E's cosmology is phenomenological CPL fitting.
   - There is no candidate.

V2 and the audit's global witness are instances of the dark degeneracy: gravity probes only the total stress ([Kunz, arXiv:astro-ph/0702615](https://arxiv.org/abs/astro-ph/0702615)). A component sign needs a component definition, which the papers do not supply.

**MINOR X-m2.** 21F omits Paper II evidence that strengthens M2 and M3.

- **For M2:** the three Paper II facts in item 3 (P3 at line 679, the Kodama retraction at line 675, the finite unitary sector at lines 78 and 168).
- **For M3:** Paper II's own vacuum renormalization. The continuum Pauli–Villars regulator fixes $\delta\Lambda_{\rm cc}$ by tadpole cancellation (lines 511 and 518) and leaves $\Lambda_{\rm R}$ free in $\Gamma_{\rm low}$ (line 54).
- That counterterm belongs to Paper II's one-loop EFT regulator. It is neither Paper I's nonlinear Galerkin regulator nor Paper II's occupation-budget projector (erratum 8).
- The omission changes no verdict.

**OPEN X-O1.** Three CONDITIONAL chains exist outside the native derivation. Each needs named postulates, and none is derived from Paper I or Paper II. Together they are the content of Gate 5 option (a).

- **The O2 bridge,** equivalent to the Gate 3 monotone trace: a dark stress, separate conservation, and a component entropy with $\dot S_D\ge0$.
- **Λ exhaustion:** the free $\Lambda$ is the whole dark stress.
- **A canonical modulus** decoupled from dark matter.

## (c) Witnesses and certificates — CONFIRMED

### Certified (exact symbolic arithmetic and Lean)

**VERIFIED_PASS X-V3.** The V2 same-geometry witnesses hold exactly. Set $x=a^{-3}$ and take the splits $(\rho_m,\rho_D,p_D)_+=(3x,\,4+x,\,-4)$ and $(5x,\,4-x,\,-4)$.

- Every dust and dark continuity residual is 0, and the total densities are equal.
- The total enthalpy is $4a^{-3}>0$, so $\dot S_A>0$.
- The dark enthalpies are $+a^{-3}$ and $-a^{-3}$, giving $1+w_D(1)=1/5$ and $-1/3$.
- **Domain.** The phantom dark density $4-a^{-3}$ is positive exactly on $4^{-1/3}<a\le1$, that is $z<0.5874$. This matches 21F's stated $1\le x<4$.
- **Fixed-dust variants.** With $\rho_m=4a^{-3}$ and $\rho_D=4a^{\pm1}$, each separately conserved, $1+w_D=\mp1/3$. The total enthalpy is positive on all of $0<a\le1$.
- **Audit's global witness.** It removes the domain restriction:
  - the splits are $(\rho_m,\rho_D)=(2a^{-3},\,4a+2a^{-3})$ and $(4a^{-3},\,4a)$, with the same total $4a^{-3}+4a$;
  - on all of $0<a\le1$, both dark densities are positive, the dark enthalpies have fixed opposite signs, and the total enthalpy is positive;
  - $1+w_D(1)=1/9$ and $-1/3$.

  The algebra is also in Lean (`AuditX21F.globalSameGeometry`).

**VERIFIED_PASS X-V4.** The V3 exchange witness holds exactly. Take $\rho_D=a^{-1}$, $p_D=-a^{-1}$ and $Q_D/H=-a^{-1}$, with dust $\rho_m=(a^{-3}+a^{-1})/2$ and $Q_m/H=+a^{-1}$.

- The dark, dust and total continuity residuals are all 0, and $\rho_m(1)=1$.
- $\rho_{\rm tot}+p_{\rm tot}=\rho_m>0$.
- The intrinsic $1+w_D$ is 0, and the same-density effective value is $1/3$.
- **Today-anchored fit.** Subtracting $a^{-3}$ gives $\rho_{\rm fit}=\tfrac32a^{-1}-\tfrac12a^{-3}$. It is positive exactly on $1/\sqrt3<a\le1$, and its slope $d\rho_{\rm fit}/d\ln a$ is positive on all of $0<a<1$. At $a=3/4$, $\rho_{\rm fit}=22/27$ and $1+w_{\rm fit}=-7/11$.
- **Early-anchored fit.** Subtracting $a^{-3}/2$ gives $1+w_{\rm fit}=1/3$.

**VERIFIED_PASS X-V5.** The apparent-horizon identities hold, including curvature. All residuals below are 0.

- With $\rho$ from Friedmann and $p$ from continuity, sympy confirms $\dot H-k/a^2=-4\pi G(\rho+p)$ and $\dot S_A=8\pi^2HR_A^4(\rho_{\rm tot}+p_{\rm tot})$.
- $E_A/V_A$ and $T_AS_A/V_A$ both equal $\rho_{\rm tot}$.
- **CD POSTULATED density.** The rate $\dot\rho_D=\frac{3\alpha}{4\pi R^4}\left(\frac{d}{dt}\langle\widehat Q_N\rangle-4\frac{\dot R}{R}\langle\widehat Q_N\rangle\right)$ holds, as does the cap $3\alpha Q_*/(4GR^2)$.
- The monotone-trace rate holds.

**VERIFIED_PASS X-V6.** The CD counterexample is correct and fair.

- **The check.** $H=I+\sigma_x$ has spectrum $\{0,2\}$ and $q=\mathrm{diag}(0,1)$ has spectrum $\{0,1\}$. Exactly, $\langle q\rangle=\sin^2t$, with derivative $\sin2t$: $+1$ at $\pi/4$ and $-1$ at $3\pi/4$. The state stays pure (purity 1), so its von Neumann entropy is constant.
- **Fairness.** It tests the stated implication "positive cost plus positive Hamiltonian plus budget implies a sign", and 21F states explicitly that it is not Paper II's Hamiltonian.
- **Not a strawman.** The recurrence argument in (b) item 3 extends the same conclusion to every Hamiltonian on Paper II's finite budgeted sector.
- **Exact integer version.** An integer Cayley rotation gives $\langle q\rangle_n=0,\ 16/25,\ 576/625,\ 1936/15625$ for $n=0,\dots,3$: it rises, then falls (`AuditX21F.cayleyNotMonotone`, with the norm identity `cayleyNormIdentity`).

**VERIFIED_PASS X-V7.** Each RV claim in M3 is confirmed at the cited section and line.

- **The action.** Paper I's replacement bulk action is $\frac{1}{16\pi G_N}\int\sqrt{-g_N}(R-2\Lambda)$ on the reconstructed band-limited metric. Its coefficient equations hold for compactly supported variations (`paper1/sections/nonlinear_action.tex`, Sec. "A definite nonlinear bulk replacement", lines 27–42).
- **No extra source.** A solution of the full Einstein equations inside the ansatz is stationary for every retained variation (line 42). The spherical reduction integrates the angles exactly (lines 50–57). So an FRW metric, which is spherically symmetric about each point, gains no regulator source. That last step is an inference.
- **The clock.** The quadratic clock is normal-ordered with $-\tfrac14\mathrm{Tr}(M_q+M_p)$ subtracted (`paper1/sections/quadratic_clock.tex` lines 5–7), and "The normal-ordered vacuum has zero mean" (line 29).
- **Backreaction.** It is formal and state-dependent (`paper1/paper.tex` lines 405–407).
- **Λ.** It is an explicit free coupling (`nonlinear_action.tex` line 31).
- **Erratum 8.** 21F keeps the Galerkin prescription distinct from Paper II's occupation-budget projector, as erratum 8 requires.

**VERIFIED_PASS X-V8.** The Lean certificates prove what the report says.

- **21F's files.** `Sign21F.lean` and `Prereg21F.lean` compile under Lean 4.36.0 with no warnings.
  - The axioms are as recorded: `Prereg21F` uses propext or none, and `Sign21F` uses propext, Classical.choice and Quot.sound.
  - The three recorded mutations fail, and so do three further audit mutations: the entropy slope flipped, a negative coefficient, and the witness domain widened to $x<5$.
- **What they prove.** This matches 21F's V4: ordered-field implications in which derivatives enter only as hypotheses. Neither file formalizes derivatives or the Einstein equations.
- **The audit's [AuditX21F.lean](AuditX21F.lean).** It proves seven theorems: `monotoneTraceSign`, `totalNecThreshold`, `totalNecAllowsPhantom`, `frozenRuleMasksConditional`, `cayleyNormIdentity`, `cayleyNotMonotone` and `globalSameGeometry`.
  - It has 0 warnings and 0 placeholders, and its axioms are within {propext, Classical.choice, Quot.sound}.
  - Six of six live mutations break compilation: entropy sign, chain-rule sign, threshold, frozen precedence, a non-unitary step, and witness domain.
  - It covers algebra only. Derivative identities are checked in sympy, not in Lean.

### Numerical

**Total-fluid margins at 17F's C4 CPL points.** These are phenomenological fits with $A_L$ free and are not detections. Every phantom statement carries the $A_L$ caveat, and removing all CMB information weakens the phantom preference (erratum 16). Flat geometry; radiation neglected, which can only lower the margin.

| SN sample | $w_0$ | $w_a$ | $\Omega_m$ | Phantom from $z$ | Min $1+w_{\rm DE}$, $z\le3$ | Min $1+w_{\rm tot}$ | Today's threshold $w_0$ | Q |
|---|---|---|---|---|---|---|---|---|
| Union3 | -0.695719 | -0.930219 | 0.324731 | 0.4861 | -0.3934 | 0.508 | -1.4809 | 12.1491 |
| DES-SN5YR | -0.770348 | -0.736233 | 0.317267 | 0.4533 | -0.3225 | 0.4705 | -1.4647 | 11.8145 |
| Pantheon+ | -0.852737 | -0.506074 | 0.309726 | 0.4104 | -0.2323 | 0.4114 | -1.4487 | 6.4167 |

- **How to read the table.** The dark component of each fit crosses into the phantom regime near $z\approx0.41$–$0.49$. Even so, $1+w_{\rm tot}\ge0.41$ on all of $0<a\le1$. Violating the total-fluid inequality needs $w_0$ about 0.6–0.8 below each fit; at the fitted $w_a$ the first violation would occur today.
- **Lean.** `AuditX21F.totalNecThreshold` and `totalNecAllowsPhantom` certify the matching algebra at $a=1$: $\Omega_m\ge3/10$ and $1+w_0\ge-3/7$ imply a positive total enthalpy, while $1+w_0=-2/5$ still allows it.
- **Inputs.** They come from `7623682:exploratory/wave17_track17f_calibrated_echo_cosmo/cosmo_fit_results.json` (sha256 `7456a7af…`).

![Dark-component and total-fluid 1+w for the C4 CPL fits with A_L free](fig_total_nec_margin.png)

**Finite-sector illustration.** A dimension-8 random positive Hamiltonian (minimum eigenvalue 0.563427) acts on a rank-3 projector observable. The time derivative of the expectation is positive in 52.62% of samples and ranges from $-7.29688$ to $5.65634$. This only illustrates the recurrence argument; it proves nothing beyond it.

## (d) DR3 status — not public

**VERIFIED_PASS X-V9.** DESI DR3 BAO is not public as of 2026-12-04 00:53 UTC (2026-12-03 19:53 EST). I consulted official release metadata only and opened no measurement file.

| Page | What it shows |
|---|---|
| [Data releases](https://data.desi.lbl.gov/doc/releases/) | EDR (2023-06-13) and DR1 (2025-03-19, "DR1 (latest)"). No DR2 or DR3 data release |
| [Publications](https://data.desi.lbl.gov/doc/papers/) | DR2 publications and DR2 cosmology chains. DR3 is not mentioned |
| [Public directory](https://data.desi.lbl.gov/public/) | `dr1/`, `edr/`, `ets/` and others. No `dr2/` or `dr3/` directory |
| [For scientists](https://www.desi.lbl.gov/for-scientists/) | Releases are planned for data through years 1, 3 and 6 |

This agrees with 21F's m1.

## (e) Outcome class — NOT-DERIVABLE

The outcome follows literally: the scoped certificate is present and no native chain exists, so the frozen rule gives NOT-DERIVABLE. It also holds in substance: (b) finds no omitted identification that derives a separately conserved, monotone, positive dark stress from the papers. The conditional chains in X-O1 exist, but each adds a postulate. NOT-DERIVABLE is therefore the correct outcome for the present postulates. It is not a claim that non-phantom cosmology is excluded.

## (f) Gate 5 decision support

**Is "0 of 17 ready, with no evidenced one-wave path" the honest state? Yes, for derived falsifiers.**

- X19F certified 17 rows and 0 ready (`4f1a30f`). Its closest-to-ready row, `cosmo`, lists no cheap computation that would make it ready.
- This audit confirms that the native `cosmo` route is closed.
- X20E records the echo line as UNDERDETERMINED (erratum 29).
- One nuance: option (a) has a one-wave path to a *frozen conditional* test, because the conditional protocol is already frozen in `614a3af`. That test would carry no derived credit.

| Option | What it adds | Evidence | CPU core-hours (estimate) | Waves | Chance of a derived falsifier by Wave 22 | Chance of a frozen conditional test by Wave 22 |
|---|---|---|---|---|---|---|
| (a) O2 bridge as an axiom | Dark stress, separate conservation and component entropy, postulated | Lean `monotoneTraceSign`; 17F statistic frozen in `614a3af` | 1–5 for power; 10–40 for a DR3 evaluation | 1, then wait for DR3 | 0 (an axiom is not derived) | High, about 0.8 |
| (b) Kerr boundary postulate | Timelike boundary action, retarded state and source-to-flux map | Erratum 29: literature candidates give no echo, are excluded, or leave α free | 50–500 | 3 or more | 0 | Low, about 0.1 at most |
| (c) Inventory class closest to data | A physical map for proton decay or for graviton Wilson coefficients | X19F inventory rows `proton_plain` and `c5` | 100–1000 | 3–6 or more | About 0.05 at most | About 0.05 at most |
| (d) Record Gate 5 obstructed (scoped) | Nothing; a scoped certificate | 21F, this audit, X19F, X20E | 0 | 0 | Not applicable | Not applicable |

**Option (a).**

- **What it tests.** It tests the added axiom, which amounts to an uncoupled non-phantom component, not Paper I or Paper II.
- **DR2 context only.** 17F's statistic was frozen after DR2 was seen. Every number below is phenomenological, with $A_L$ free, and not a detection.
  - The C4 values are $Q=12.1491$ (Union3), 11.8145 (DES-SN5YR) and 6.4167 (Pantheon+).
  - X17F's familywise p across its sharing scenarios is 0.0022–0.0031 (Union3), 0.0028–0.0038 (DES-SN5YR) and 0.036–0.048 (Pantheon+).
  - Under 21F's frozen Bonferroni over three samples, Union3 becomes 0.0067–0.0093, above the 0.0027 line.
- **Unknown.** The statistic's power with DR3 has not been computed (X-O2).
- **A sharper variant.** Λ exhaustion would test $w=-1$ at every $z$.

**Option (b).**

- Paper II fixes no wall ensemble. The membrane paradigm gives $Z=1$ and no echo, Boltzmann reflectivity is excluded by erratum 15, and area quantization leaves α free.
- With $\mathrm{Re}\,Z_0=0$, all 6,048 surrogate rows fail for every Λ.
- A calibrated search at $p\le0.0027$ needs at least 370 independent windows (erratum 16).

**Option (c).**

- **Proton decay.** Super-K data exist. Missing are the coupling magnitudes, flavor texture, running, spectrum, flux and a stabilized vacuum, and every tested matter-parity construction is obstructed (errata 18, 22, 25, 26, 28).
- **Graviton Wilson coefficients.** There are no data at an unspecified gap. Missing are the physical gap, the Gate 2 continuum spin and mass linkage, the Gate 3 stabilized spectrum, the KK couplings, the genus-one terms and a validated EFT-to-waveform map. Whether the island is bounded is unknown (erratum 17).

**Recommendation: (d).** Record Gate 5 as obstructed for the present postulates, as a scoped and reopenable certificate.

- **Why not (a), (b) or (c).** None can produce a *derived* pre-registered falsifier within Waves 21–22: (a) adds an axiom, (b) needs an undetermined postulate, and (c) is several waves away.
- **If the user wants a live data-facing statement anyway,** (a) is the only option with a frozen test and a modest cost. It must be labelled CONDITIONAL, with no derived Gate 5 credit.
- **Dark-entropy route: KILL (scoped)**, concurring with 21F.
- **Reopen conditions:** a derived renormalized dark stress, a dark Ward identity or closed exchange law, and a derived component monotonicity.

## Hygiene and replay

**VERIFIED_PASS X-V10.** 21F's suite reproduces from a clean extract of `6fe0030`, and its tests catch every mutation tried.

- **Baseline.** pytest gives 9 passed, 0 failed, 0 skipped, and `reproduce.py` exits 0.
- **Control.** Re-serializing the handoff without changes passes.
- **Handoff mutations.** Each was caught by `test_complete_handoff_and_all_headline_mutations`:
  - the verdict set to CONDITIONAL;
  - `dark_nonphantom` $1+w$ set to 1/4;
  - the inventory ready count set to 1.
- **Report mutations.** Changing `7/11` and `1/5` in the report is caught by `test_exact_headlines_and_exchange`. So 9 tests are enough for these fields.
- **Mirror and scans.**
  - The 21F mirror is byte-identical to the commit; all 8 sha256 values match.
  - There are no control bytes, and the banned token appears in neither the files nor the two commit messages.
  - Markdown tables have consistent widths and the math delimiters balance.

**MINOR X-m3.** The replay needs an environment that 21F's instructions do not spell out.

- `test_hygiene` asserts all six contract variables with a bare assertion.
- 21F's report says only "use the thread caps in the brief", and does not list `TORCH_NUM_THREADS=4`, `ELAN_OFFLINE=1` or `PYTHONDONTWRITEBYTECODE=1`.
- A first replay without `TORCH_NUM_THREADS` failed that one test. This audit's `reproduce.py` re-executes itself with the contract environment instead.

**OPEN X-O2.** The power of 17F's frozen $Q$ statistic with DR3 is unknown. 21F's Task 2 stayed dormant, and X19F's power result concerns its own BAO-only rule. The value of option (a) depends on it.

**OPEN X-O3.** The Kerr boundary postulate is unspecified (erratum 29), so option (b) cannot be costed more tightly.

**Handoff files.**

- [audit_x21f_handoff.json](audit_x21f_handoff.json): verdicts, the completeness table, Gate 5 options, witnesses, margins, Lean status and the replay record.
- [AuditX21F.lean](AuditX21F.lean): the bridge, threshold, precedence, recurrence and witness algebra.
- [decisions.tsv](decisions.tsv): methodological choices.

## Honest Open Limits

- **Scope of completeness.** It is relative to the pinned Paper I and Paper II and to the promoted inputs listed here. A new postulate, such as a dark Ward identity, a boundary action or a chosen initial state, could change the verdict.
- **Recurrence.** The argument excludes only *eternal* monotonicity on a finite sector. A finite monotone epoch with a special initial state is not excluded; it would be a named postulate.
- **Backreaction.** The statements about a de Sitter-invariant state ($w=-1$) and about unsigned non-de Sitter states rest on standard QFT in curved spacetime and cited literature, not on a computation here. Graviton infrared subtleties in de Sitter were not examined.
- **Margins.** They use CPL point estimates with $A_L$ free, not posteriors, and neglect radiation. They are phenomenological and not detections.
- **ΛCDM equivalents.** The naive values are local two-degree-of-freedom Wilks numbers with no familywise correction.
- **Gate 5 numbers.** The CPU core-hours, waves and chances are judgments from prior-wave costs, not measurements. The power of 17F's statistic with DR3 is unknown.
- **DR3 status.** It rests on page summaries of official metadata at one time, and can change.
- **Lean scope.** The Lean files cover ordered-field and integer algebra only. Derivative identities rely on sympy simplification and `solveset`.
- **Quoted inputs.** 17F and X17F fits and p-values are quoted with provenance, not refitted.
