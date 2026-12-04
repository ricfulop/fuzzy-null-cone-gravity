# Wave 21 Audit X21B — rank-two gauge-charge parity (audit of Track 21B)

**Tier A (strict C4): STOP, scoped to the generic minimal $F_5$ rank-two tops at tree equality. Recommend KILL (scoped) for the route as frozen.**

- Kill criterion 5 of the frozen brief, "Both Higgs curves exist and are effective at tree equality", binds over 21B's gate rule D08. That rule allowed "a vectorlike pair from one locus".
- Under the binding reading, the exhaustive charge screen has **0 survivors**. All four charge survivors take $H_u$ and $H_d$ from one curve.
- Under the D08 reading the route is still not GO. The massless $B-L$ branch is excluded by MICROSCOPE, and Higgsing (mechanism ii) leaves no remnant. On 21B's $\mathbb P^3$ row and on 24 of its 27 product rows, no Stückelberg gauging is compatible with Green–Schwarz.
- In the auditor's own Probe 6 computation, **no vertical integral flux** carries the three-family indices on any tested $I\times A$ row:
  - the $\mathbb P^3$ row and all 27 product rows fail the necessary lattice conditions;
  - on the $\tau_*$ hit base Sage 410 T2 (34 equality rows), all 34 massless systems and 22 of the 34 massive (Stückelberg) systems fail them;
  - the other 12 massive systems pass the lattice conditions, but none has an integral point inside the D3 tadpole window $0\le G_4^2\le\chi/12$ (exact enumeration). That window is an extra necessary condition (self-dual flux, no anti-D3 branes), beyond the brief's lattice test.

  The remaining loophole is $G_4$ with non-vertical glue. The tadpole does not close it: the glue window holds between 602 and 7,856 vertical projections on each of the 12 rows.
- The two $III\times B$ survivors, the only ones that also forbid dimension 5, carry Lin–Weigand's non-flat $(4,6,12)$ points unless $\bar K\cdot W_2\cdot W_3=0$. That condition fails on every Fano base, including all of 21B's marked bases.

| Verdict wanted | Verdict | Key numbers |
|---|---|---|
| (a) Design gate | **COMPROMISED (D08 only)**. Timing CLEAN; A01, A03, A04, A05 CLEAN; A02 an unjustified base choice | D01–D13 committed 20:12:56, results 20:51:16, only A01–A05 appended (0 rows removed). Binding reading: brief criterion 5. Outcome: 0 survivors, STOP (scoped) |
| (b) Candidate class | **COMPLETE for the brief's second alternative (F5/F6 parents); INCOMPLETE for its first (every rank-two top)** | Missing: $F_9$ + SU(3) top (with its $F_{12}$ parent), non-minimal $F_5$ tops, $F_7$ with SU(3) × SU(2) tops. $F_{13}$ has no toric route to a remnant. Costs in Finding 5 |
| (c) Charges and C04 | **CONFIRMED** | 17 embeddings, 7 equality faces, $v(b_{YY})=5/6$, C05 bound $8/5$, C04 unique vertex $(1,1,0)$ with six classes forced trivial, $S_4$ constant, 900 C04 assignments with 0 survivors for every order |
| (d) Survivors and anomalies | **CONFIRMED with corrections** | Charges, orders and anomalies agree up to the orientation of $q'$. Same-curve Higgs: $N_H=1$ not certifiable at class level. Massless $B-L$ excluded. $k=0$ is base-specific. $III\times B$ needs $\bar K\cdot W_2\cdot W_3=0$ |
| (e) Probe 6 (auditor's computation) | **EXCLUDED for vertical flux on every tested row.** EXCLUDED-ON-LATTICE on $\mathbb P^3$, the 27 product rows and 56 of the 68 Sage 410 T2 branch systems; the other 12 (massive) systems are excluded by the lattice conditions plus the D3 tadpole window. **OPEN** for non-vertical glue | $\mathbb P^3$: $\lambda^2=389/2$. 410 T2 row 0: $\lambda^2=1179407/6608$ (massless); 0 of 32,768 residues at $p=2$ (massive). 410 T2, 34 rows: massless 0 lattice candidates, massive 12; tadpole-compatible integral points 0 on all 12 |
| (f) Overall | **Tier A: STOP (scoped). Tier B: NOT ASSESSED (no coefficients or lifetimes computed). Recommend KILL (scoped)** | Severity tally below. The landscape statement is unchanged: no screened construction meets strict C4 |

**Severity tally of this audit.** 0 CRITICAL, 6 MAJOR, 3 MINOR, 5 VERIFIED_PASS, 2 OPEN, across the 16 numbered findings.

**Certified versus numerical.** The following use exact rational or integer arithmetic (Python `Fraction`, sympy integer Smith and Hermite forms) and are **certified**: every charge, height, LP vertex, operator charge, anomaly value, lattice rank, Smith solution, $\lambda^2$ and local residue count. Pure-`Init` Lean re-checks the survivor operator charges and orders, the C04 no-escape implication, and the $\mathbb P^3$ pairing gcd and $S_Q/9$ non-integrality. The ampleness of $J$ on Sage 410 T2 is checked exactly on the wall curves of the fan. The tadpole-window enumeration on the 12 massive rows is exact in its arithmetic (exact LLL, exact decomposition, every point re-checked in rationals); only its interval widths are **numerical**, with a slack, as are the eigenvalues, ellipsoid volumes and CPU timings. The physics assessments are **cited judgements**, not computations: same-curve Higgs pairs, MICROSCOPE, the chances in Finding 5, and the glue cost.

## Per-claim tally of 21B

| 21B claim (21B label) | Audit result | Severity of correction |
|---|---|---|
| Task 0 design (VERIFIED_PASS) | COMPROMISED: D08 weakens frozen criterion 5. A02's bases are not justified against D11 | MAJOR (Findings 1, 3) |
| 1 Finite top class and equality (VERIFIED_PASS) | Numbers CONFIRMED. Class complete only for the F5/F6 alternative | MINOR (Finding 5) |
| 2 C04 singlet correction (MINOR) | CONFIRMED ($S_4$ constant, $D_3$ and $T_5$ split) | none |
| 3 Exact family and remnant search (VERIFIED_PASS) | CONFIRMED: 2,180 / 13,080 / 4 assignments; ten rows = 4 massless + 6 Stückelberg | none |
| 4 Four charge assignments (MAJOR) | Charges CONFIRMED up to the sign of $q'$. Admissibility CORRECTED: the frozen brief excludes all four. 21B calls D08 "the frozen class-level rule"; it is a gate rule | MAJOR (Finding 1) |
| 5 Anomalies and gauging (MAJOR) | Values and $n\mid3$ CONFIRMED. $k=0$ CORRECTED to base-specific. The massless-$B-L$ exclusion is missing | MAJOR (Finding 8), MINOR (Finding 11) |
| 6 Marked ambient flux exclusions (MAJOR) | CONFIRMED by independent code ($\lambda\notin M$ on all 28 rows) and strengthened to $\lambda\notin\mathrm{Sat}(M)$ | none (strengthened, Finding 13) |
| 7 Decisive flux gap (OPEN) | CORRECTED: the named gap closes negatively for vertical flux on every tested row (on 12 massive 410 T2 rows only with the D3 tadpole window); the true remaining gap is non-vertical glue | MAJOR (Finding 14), OPEN (Finding 15) |
| 8 Definition-of-Done impact (VERIFIED_PASS) | Wording CORRECTED: "charge-level proton protection" in four embeddings holds only under D08 | covered by Finding 1 |
| Hygiene (implicit) | 14/14 tests pass; 5/5 handoff and 2/3 sweep mutations caught | MINOR (Finding 16) |

## Findings

### Probe 1 — design gate and the Higgs-curve criterion

#### 1. MAJOR — D08 weakens frozen kill criterion 5; the brief binds; STOP (scoped) under it

The frozen brief (`task_21b.md`, sha256 `1cb0c040…`) lists seven kill criteria that "a candidate passes only if all of" hold. Criterion 5 is "Both Higgs curves exist and are effective at tree equality". The brief's title asks for an assignment that "keeps both Higgs curves at tree equality", and criterion 2 requires "exactly one light Higgs pair intended".

21B's design gate D08 (commit `1679075`) reads: "at the charge stage choose one locus for each Higgs, plus conjugation as dictated by Y, allowing a vectorlike pair from one locus." D08 is not a reading of criterion 5:
- "both Higgs curves" presupposes two curves;
- D08 admits one curve carrying both states, whose existence as a light pair is not a class-level property (Finding 4).

A gate may sharpen a criterion but may not relax a frozen kill criterion. So the brief binds, and D08 is a weakening. 21B disclosed it: its handoff has `surviving_rows_with_distinct_Higgs_curves: 0`, and its report says "Requiring geometrically distinct Higgs curves leaves zero surviving rows". The weakening is therefore transparent rather than hidden, but it changes the verdict.

The audit's own scan (`scan.py`) reproduces this. Of 2,180 assignments over the 7 equality faces, 4 pass the charge screen, and every one has $H_u$ and $H_d$ on the same locus ($D_2^*/D_2$ for $I\times A$, $D_3^{(*)}$ for the others). No assignment with distinct Higgs loci passes, under the continuous rule or any $\mathbb Z_N$ (Lean `ok_large` reduces every $N$ above the charge bound to $N=0$). Mechanism (ii) adds nothing: every equality face's VEV'd singlet charges have gcd 1 (the $III\times A$ $(-1/2,0)$ face, with gcd set $\{1,2\}$, has no admissible assignment).

**Under the binding reading the outcome is STOP for the frozen class**: generic minimal $F_5$ tops at tree equality, with the $F_6$ rank control and the cited minimal $F_2$ control. This is a certified exhaustion of that class at the charge stage. Finding 5 gives its scope.

#### 2. VERIFIED_PASS — gate timing and A01, A03, A04, A05

The checks in `ancestry.json` show:
- `35f67a9` is an ancestor of `1679075`, and `1679075` is an ancestor of `254adb9`;
- none of `c3c4dca`, `a0a5f68` or `417c8be` is an ancestor of either commit or of this audit;
- the gate commit adds only `decisions.tsv` (D01–D13);
- the results commit touches only the 21B folder and appends exactly A01–A05 to `decisions.tsv`, removing 0 rows.

The brief was frozen at 20:09:45 EST, the gate committed at 20:12:56 and the results at 20:51:16. So D01–D13 precede every enumeration.

- **A01** (Bezout complement, flavour orbits) is an implementation choice.
- **A03** (ambient-lattice screen) states that "ambient failure leaves the full algebraic lattice open", which is correct.
- **A04** (off-stack saturation) is a correctness step (Finding 6).
- **A05** ("the signed axion row chosen to absorb the coupling convention") is CLEAN. Equations (14)–(15) of Cvetič–Grimm–Klevers (1210.6034) give, with $U(\mathrm{fund})=1$:

$$A_{G^2q'}=\tfrac12\,W_G\cdot\Theta,\qquad \sum q_Y^2q'=\tfrac12\,b_{YY}\cdot\Theta,\qquad \sum q_Yq'^2=b_{Yq'}\cdot\Theta .$$

  21B's rows $(k\cdot W_2,\;k\cdot W_3,\;k\cdot b_{YY},\;2k\cdot b_{Yq'})$ are these with $\Theta=2k$, all with the same sign. The only "signed" freedom is the overall sign of $k$, which changes no outcome. Nothing was tuned after the look.

#### 3. MAJOR — A02: bases chosen without the D11 justification; the physical branch was untested

D11 says "check first on tau-star hit bases or justify another base". A02 chose $\mathbb P^3$, $(\mathbb P^1)^3$ and $\mathbb P^2\times\mathbb P^1$ "as bounded algebraic controls", which is a convenience, not a justification against D11. It also has two physics consequences 21B did not state.

1. **The massive branch does not exist on most of these rows.** A Stückelberg gauging with vanishing mixed anomalies needs a nonzero $\Theta\in H^{1,1}(B)^*$ annihilating $W_2$, $W_3$, $6b_{YY}$ and $3b_{12}$. Its dimension is $h^{1,1}-\mathrm{rank}\{\cdot\}$ (`sweep_check.py`). It is 0 on $\mathbb P^3$ and on 24 of the 27 product rows, and 1 only on rows 2, 5 and 21.
2. **The massless branch tested there is excluded phenomenologically** (Finding 8).

So on 21B's marked $\mathbb P^3$ row and 24 product rows, the $I\times A$ survivor has no viable mechanism at all, before any flux test. The audit adds the $\tau_*$ hit base Sage 410 T2 (errata 19 and 22), where the massive branch exists ($\Theta$ dimension 3).

#### 4. MAJOR — physics of a same-curve Higgs pair

- **No index protects it.** On the doublet curve $C$ (for $I\times A$, $D_2=W_2\cap\{c_1^2d_1-b_1b_2c_1+b_2^2c_2w_3=0\}$, class $W_2\cdot(3\bar K-2\alpha+\beta)$, irreducible at every vertex of the face by `splitting.py`), the flux makes the net chirality $\chi(C)=0$. The light pair then needs $h^0=h^1=1$ of the spin bundle $L_C\otimes\sqrt{K_C}$, which is a non-generic (theta-divisor) condition. Bies, Cvetič, Donagi, Liu and Ong (2102.10115, §4.1) call the case with one vectorlike Higgs pair on a curve "non-generic" and state that current technology cannot treat it. Bies–Mayrhofer–Weigand (1706.04616) show that vectorlike counts jump with complex structure.
- **No charge rule protects μ.** $H_uH_d$ is neutral under every U(1) and every $\mathbb Z_N$ because the two states are conjugate on one curve. μ is a mass on that curve, and making it small is a moduli tuning.
- **$N_H=1$ (C2) cannot be certified at class level.** It is at best a tuned, codimension-positive choice inside the root-bundle moduli. Whether it can occur for a given $G_4$ is open, and no class-level check decides it.
- **Doublet–triplet splitting is automatic.** The Higgs curve lies on $W_2$ only, so it carries no colour triplets.
- **Precedent.** The program's QSM baseline (1903.00009) puts $H_u$, $H_d$ and $L$ on one curve and leaves the number of Higgs pairs open, so a same-curve pair is not new to the program. It is exactly why the brief froze "both Higgs curves".

### Probe 2 — completeness of the candidate class

#### 5. MINOR — the class is complete only for the brief's second alternative

The brief asked for "every other rank-two (U(1)² or U(1) × ℤ₂) top, **or** every F5/F6-type parent in 1408.4808". D02 took the second alternative explicitly: minimal $F_5$ tops, $F_6$ as rank control, minimal $F_2$ as the cited X19A control. That choice is admissible as worded, so the omissions below are MINOR for 21B. They matter for any STOP the orchestrator records, because they bound its scope.

The gauge groups below were read from the 1408.4808 LaTeX (19A download, sha256 in `provenance.tsv`):

| Class (1408.4808 fibre group) | Can it give $SU(3)\times SU(2)\times U(1)_Y\times U(1)'$ or $\times\mathbb Z_n$? | In 21B? | Cost to screen | Chance of a tier-A survivor (judgement) |
|---|---|---|---|---|
| $F_9$ ($SU(2)\times U(1)^2$) with an SU(3) top | Yes in principle: fibre SU(2) and Mordell–Weil $U(1)^2$; $Y$ from the Shioda map | No | 1–2 agent-days for tops, charges and the equality LP with this folder's machinery; under 2 CPU core-hours | about 10% at the charge stage with distinct Higgs curves; under 5% after flux |
| $F_{12}$ ($SU(2)^2\times U(1)^2$) with an SU(3) top | Only by Higgsing the extra SU(2) with doublets. Its toric descendant is $F_9$ + SU(3), so it adds nothing beyond that row unless the extra SU(2) is kept as a hidden sector | No | covered by the $F_9$ row | as $F_9$ |
| $F_7$ ($U(1)^3$) with SU(3) × SU(2) tops | Yes, with a third U(1) that must be Higgsed or Stückelberg-massive; a richer charge lattice | No | 2–3 agent-days (rank-three charge lattice, more embeddings); under 4 CPU core-hours | 5–10% |
| Non-minimal $F_5$ tops | Yes: more matter loci and hence more doublet curves, the only route to distinct Higgs curves within $F_5$. Non-minimal tops tend to bring $(4,6)$ points (cf. Finding 9) | No (D02 excludes) | 1–2 agent-days, including a $(4,6,12)$ screen; under 4 CPU core-hours | 10–15% at the charge stage; under 5% after flux |
| $F_{13}$ ($(SU(4)\times SU(2)^2)/\mathbb Z_2$) | Pati–Salam. Its toric Higgsing to the SM uses a $(\bar 4,1,2)$ of $B-L$ charge 1, which leaves no $\mathbb Z_2$; a remnant needs non-toric adjoint breaking | No | an argument, not a scan | near 0 within toric scope |
| U(1) × ℤ₂ ($F_2$ tops) | Covered by X19A (minimal $F_2$ tree bound $11/5$; classes ii and iii have no SM) | cited control | done | 0 (audited) |

The cheapest informative extension is $F_9$ + SU(3) together with non-minimal $F_5$ tops, at about 2–4 agent-days and under 8 CPU core-hours combined. Both give new doublet loci, which is what criterion 5 needs.

### Probe 3 — charges and the C04 exclusion

#### 6. VERIFIED_PASS — equality LP, charge tables and C04

These were recomputed with this folder's own code (`charges.py`, `splitting.py`) from the Lin–Weigand LaTeX transcribed in `lw_data.py`.

**Embeddings and equality.** There are 17 finite embeddings (IA 3, IB 3, IC 3, IIIA 4, IIIB 4) and 7 equality faces. With $v(W_2)=v(W_3)=1$, the condition $\alpha_1^{-1}=(3/5)v(b_{YY})$, $\alpha_2^{-1}=1/2$ gives equality at $v(b_{YY})=5/6$. The exact minima of $v(b_{YY})$ over the effectivity polyhedron are:

| Embedding $(a,b)$ | min $v(b_{YY})$ | Note |
|---|---|---|
| IA $(0,-1/2)$ | 1/3 | |
| IA $(1,0)$ | 5/6 | canonical C04 |
| IB $(0,-1/2)$ | 7/12 | |
| IC $(-1,0)$ | 4/3 | C05; no equality |
| IIIA $(-1/2,0)$ and $(0,-1/2)$ | 1/2 | |
| IIIB $(-1/2,1/2)$ and $(0,-1/2)$ | 1/3 | |

All other embeddings have minima between 11/6 and 29/6.

At C05, $\alpha_1^{-1}/\alpha_2^{-1}=(6/5)\,v(b_{YY})\ge(6/5)(4/3)=8/5$ ✓.

**Canonical C04.** C04 is IA $(1,0)$, whose equality face is the single vertex $(v_{\bar K},v_\alpha,v_\beta)=(1,1,0)$. It forces $b_0,b_2,c_1,c_2,d_0,d_2$ constant, giving $(W_2,W_3,S_7,S_9)=(\bar K,\bar K,2\bar K,0)$.

**Off-stack saturation (21B finding 2).**
- At C04 the residual $S_4$ equation $b_0b_2^2-b_2c_1d_0+c_1^2d_2$ has all six coefficients constant, so it is a generic nonzero constant and the X19A $(1,1)$ singlet is absent.
- $D_3$ strips to a rank-2 ternary form (determinant 0) and splits into two branches.
- $T_5$ strips to $B_0d_1^2-D_0b_1d_1+D_2b_1^2$, with discriminant $D_0^2-4B_0D_2$, and splits into two distinct branches.

This CONFIRMS 21B's correction. The identification of the polynomial with LW's $S_4$ residual equation follows LW §2.1 and was not re-derived from the blow-up. The X19A table comparison rests on X19A's published table, not an independent recomputation.

**C04 exclusion.**
- The scan has 900 C04 assignments and 0 survivors for every order.
- The analytic argument holds for every remnant order and every VEV subset. The up Yukawa forces $q'(H_u)$, and μ forces $q'(H_d)=-q'(H_u)$. At least two $d^c$ must avoid the charge that makes UDD bare-neutral, and the remaining down Yukawa and UDD then carry the same charge, so allowing one allows the other.
- Lean (`C04.c04_no_escape`) checks the implication for every $N\le30$ and every choice from the C04 pools. The absolute charges are at most 18, so `ok_large` covers all $N>30$.
- Mechanism (ii) cannot escape: the C04 singlet charges have gcd 1.

### Probe 4 — the four survivors

#### 7. VERIFIED_PASS — survivor charges, orders, coincidence and matching

The operator charges below are in the primitive operator unit and in this audit's orientation of $q'$. 21B's orientation differs by an overall sign for $I\times A$ and for $III\times B$ $(0,-1/2)$, which changes no neutrality test.

| Embedding | $u^c,d^c,L,e^c,H_u,H_d$ | $LQD,LLE,UDD,LH_u$ | $QQQL,\;u^cu^cd^ce^c$ | Passing orders |
|---|---|---|---|---|
| IA $(0,-1/2)$ | $T_2^*,T_4^*,D_1^*,S_5^*,D_2^*,D_2$ | $(1,1,1,1)$ | $(0,0)$ | $0$ and every $N\ge2$ |
| IIIA $(0,-1/2)$ | $T_2^*,T_3^*,D_2,S_3^*,D_3^*,D_3$ | $(-1,-1,-1,-1)$ | $(0,0)$ | $0$ and every $N\ge2$ |
| IIIB $(-1/2,1/2)$ | $T_2^*,T_1^*,D_1,S_1^*,D_3,D_3^*$ | $(1,1,2,1)$ | $(-1,1)$ | $0$ and every $N\ge3$ |
| IIIB $(0,-1/2)$ | $T_1^*,T_2^*,D_2,S_3^*,D_3^*,D_3$ | $(-1,-1,-2,-1)$ | $(1,-1)$ | $0$ and every $N\ge3$ |

- All Yukawas and μ are neutral.
- With dimension 5 also required to vanish, only the two $III\times B$ assignments survive, at $0$ and every $N\ge3$.
- Each family sits on one locus, so the perfect-matching (rank-three support) condition is trivially met. It is necessary, not sufficient, and no Yukawa determinant is computed.
- No singlet takes a VEV in any survivor, so X21A's coincidence check is vacuous.
- 21B's "ten rows" are these four assignments under the massless rule plus six Stückelberg equivalence cases.

#### 8. MAJOR — a massless $q'\propto B-L$ is excluded; mechanism (ii) is unavailable

For $I\times A$, $q'=-(B-L)+Y$. After electroweak breaking the unbroken massless combination is $q'-Y=-(B-L)$, because both Higgs states have $q'-Y=0$. For $III\times A$, $q'=B-L$.

A long-range $B-L$ force with a geometric (order $g_{\rm GUT}$) coupling is excluded. MICROSCOPE bounds a massless $B-L$ coupling at $|\epsilon_{B-L}|<0.8\times10^{-24}$ and $|g''|<0.18\times10^{-24}$ at $2\sigma$ (Fayet 1712.00856, eqs. 39–42). So mechanism (i) is not viable for either A-top survivor.

Mechanism (ii) leaves no remnant, because the singlet charges on every populated face have gcd 1. **Only the Stückelberg branch (iii) with a $\mathbb Z_N$, $N\ge2$, remains.** It needs $\Theta\neq0$, which is impossible on $\mathbb P^3$ and on 24 of 27 product rows (Finding 3). 21B did not state this exclusion. Its flux test used exactly the massless branch.

#### 9. MAJOR — the $III\times B$ survivors require $\bar K\cdot W_2\cdot W_3=0$ (non-flat $(4,6,12)$ points)

Lin–Weigand (1406.6071, p. 24) state that $III\times B$ has $(f,g,\Delta)$ vanishing to orders $(4,6,12)$ on $W_2\cap W_3\cap\{b_1=0\}$, with $b_1$ a section of $\bar K$. There the fibre is non-flat and no flat crepant resolution exists. `nonminimal.py` reproduces the orders:
- $III\times B$: $W_2\cdot W_3\cdot b_1$ has $(4,6,12)$;
- the other four tops: $(2,3,7)$ there;
- no other codimension-three locus on $W_2\cap W_3$ is non-minimal.

The model is defined only if the set is empty. On a smooth toric base with $\bar K$ nef this happens exactly when $\bar K\cdot W_2\cdot W_3=0$. Quark doublets need $W_2\cdot W_3\neq0$, so **every Fano base is excluded**. That covers $\mathbb P^3$, $(\mathbb P^1)^3$ and $\mathbb P^2\times\mathbb P^1$, hence 21B's marked $III\times B$ tuples, which are non-flat geometries.

On Sage 410 T2, which is weak Fano with five $\bar K$-trivial wall curves, `iiib_points.py` finds that 285 of 2,704 effective pairs of weight at most 2 have $\bar K\cdot W_2\cdot W_3=0$ and positive $Q$ degree. None of them has both $W_2$ and $W_3$ nef. Whether any of them lies on a $III\times B$ equality face with effective coefficient classes is untested (Finding 15).

#### 10. VERIFIED_PASS — anomalies, $n\mid3$, and the $III\times B$ $\mathbb Z_3$

`anomalies.py` computes the anomalies with $T(\mathrm{fund})=1/2$; 21B doubles these. The light MSSM content gives:

| Survivor | $SU(3)^2q'$ | $SU(2)^2q'$ | $Y^2q'$ | $Y q'^2$ | grav $q'$ | $q'^3$ | $q'$ |
|---|---|---|---|---|---|---|---|
| IA | 0 | 0 | 0 | 0 | 3 | 3 | $-(B-L)+Y$ |
| IIIA | 0 | 0 | 0 | 0 | $-3$ | $-3$ | $B-L$ |
| IIIB $(-1/2,1/2)$ | 0 | $-3/2$ | $3/2$ | 6 | 3 | 21 | — |
| IIIB $(0,-1/2)$ | 0 | $3/2$ | $-3/2$ | 0 | $-3$ | $-3$ | — |

These agree with 21B up to the sign of $q'$ and the factor 2. $Yq'^2$ is basis-dependent: $q'\to q'+cY$ shifts it by $2c\,A_{Y^2q'}$. The mixed linear conditions allow every $n\ge2$ for the A tops and only $n\mid3$ for $III\times B$. CONFIRMED.

`discrete.py` shifts the charges by hypercharge to $Q=0$ and reduces mod 3, in the order $(Q,u^c,d^c,L,e^c,H_u,H_d)$:
- $III\times B$ $(0,-1/2)$ gives $(0,2,1,1,0,1,2)$;
- $III\times B$ $(-1/2,1/2)$ gives $(0,1,2,2,0,2,1)$.

In the Dreiner–Luhn–Thormeier basis $R_N^mL_N^p$ (hep-ph/0512163) these are $(m,p)=(1,2)$ and $(2,1)$. Both generate the same group, $R_3L_3^2$:
- It forbids every dimension-4 term, $QQQL$, $u^cu^cd^ce^c$, and also $LH_uLH_u$, so neutrinos must be Dirac.
- It is **not** baryon triality $B_3=R_3L_3$, which allows $LQD$, $LLE$ and $LH_u$.
- It is **not** proton hexality $P_6=R_6^5L_6^2=M_p\times B_3$, a $\mathbb Z_6$.
- DLT find it linearly anomaly-free. With integer heavy-fermion charges only $B_3$ also passes their cubic condition, which is not robust under a Green–Schwarz shift.
- $(LQD)^3$ is neutral, so LSP stability is not implied (tier B item 7).

#### 11. MINOR — $k=0$ holds only on 21B's three-divisor examples

$\Theta$ is the gauging row of the massive branch in Finding 3. It is forced to vanish on 21B's marked examples, but not in general:
- dimension 1 on product rows 2, 5 and 21;
- dimension 3 or 4 on the 34 Sage 410 T2 equality rows (Finding 14).

So "k = 0 for both A tops" is a property of those marked rows, which 21B's scope sentence already limits. The rank-one Smith argument (the hypercharge kernel and the gcd of the primitive periods) is CONFIRMED as stated.

#### 12. OPEN — are the anomaly-cancelling singlets flux-realizable?

- **Massless branch.** For vertical flux, anomaly matching on the remaining loci ($D_3,T_1,T_3,T_5,S_1,S_2,S_4,S_6$) has rank 8, which forces every exotic index to vanish and $\nu^c=S_2$ to have index 3. That is rationally realizable but integrally excluded together with the rest (Finding 14). The existence of the $S_2$ curve on the 410 T2 row was not separately checked.
- **Massive branch.** The rank is 7 and the $\nu^c$ count is free (Green–Schwarz).

No flux-realizable configuration is known on any tested row.

### Probe 6 — the decisive flux computation (auditor's computation; needs its own cross-family check)

#### 13. VERIFIED_PASS — 21B's $\mathbb P^3$ and 27-row results reproduced by independent code

The test runs on the resolved $I\times A$ fourfold, with relative Chow relations from LW Table 5.2. $M$ is the $\mathbb Z$-span of all products $D_iD_j$:
- 7 generators on $\mathbb P^3$, $\mathrm{rank}\,M=10$, $\chi=792$, $c_2^2=744=480+\chi/3$;
- 12 generators on 410 T2, $\mathrm{rank}\,M=44$, $\chi=552$, $c_2^2=664=480+\chi/3$.

Every matter surface used has integral coordinates in $M$. The rows are:
- transversality;
- unbroken $SU(3)\times SU(2)$;
- massless $Y$;
- either a massless $U(1)'$ or the four GS rows;
- the chiral indices $Q=3$, $L=D_1=3$, $u^c=T_2=-3$, $e^c=S_5=3$, $d^c=T_4=3$, $S_3=0$ and the Higgs pair $D_2=0$, each shifted by $c_2/2$.

On $\mathbb P^3$ the massless system has rank 10/10, is rationally consistent, has a unique $\phi\in M^\vee$, and has no $\lambda\in M$. This CONFIRMS 21B's $\chi_Q\in9\mathbb Z$ statement on $M$. Lean checks the pairing gcd 9 and that $S_Q/9$ is not integral ($S_Q^2=-18$). On all 27 sweep rows every system is rationally consistent with $\phi\in M^\vee$ and no $\lambda\in M$, which also agrees with 21B.

#### 14. MAJOR (new result) — no vertical integral flux on any tested row: EXCLUDED-ON-LATTICE except 12 massive 410 T2 rows, which the D3 tadpole window excludes

Write $\lambda=G_4-c_2/2$. Any integral $\lambda$ in the vertical span ($\lambda\in\mathrm{Sat}(M)=(M\otimes\mathbb Q)\cap H^4(Y,\mathbb Z)$) must satisfy:
- $\lambda\cdot S\in\mathbb Z$ for all $S\in M$;
- $\lambda\cdot\lambda\in\mathbb Z$;
- the Wu condition $\lambda\cdot\lambda\equiv\lambda\cdot c_2\pmod 2$.

`vertical_screen` tests all three on the full integral solution family by local conditions at each prime of the period, assembled by CRT. Results:

| Row | Branch | Solution family rank | Outcome |
|---|---|---|---|
| $\mathbb P^3$ ($W=3H$, $\alpha=2H$, $\beta=0$) | massless | 0 | $\lambda^2=389/2$, fails at $p=2$ |
| $\mathbb P^3$ | massive | — | impossible: $\Theta$ dimension 0 |
| 27 product rows | massless | 0 | each fails at $\ge1$ prime (24 at $p=2$; rows 4, 13, 17 only at odd primes) |
| product rows 2, 5, 21 | massive | 1 | each fails at $p=2$ (all residues) |
| Sage 410 T2 row 0 ($W_2=W_3=(1,0,1,1,1,1)$, $\alpha=(1,0,1,1,2,2)$, $\beta=0$) | massless | 0 | $\lambda^2=1179407/6608$, fails at $p=2,7,59$ |
| Sage 410 T2 row 0 | massive | 3 | 0 of 32,768 residues mod 32 pass at $p=2$ |
| Sage 410 T2, all 34 equality rows (`ks410_all.py`) | massless | 0 | all 34 fail (at $p=2$ or at odd primes up to 743,089) |
| Sage 410 T2, all 34 equality rows | massive | 3 or 4 | 22 fail; 12 (rows 3, 6, 10–15, 23, 25, 30, 31) pass all three conditions |

Two positive controls check the screen itself (`controls.py`):
- **Wu parity.** It holds on every $M$ basis vector: 0 of 10 violations on $\mathbb P^3$ and 0 of 44 on 410 T2. Since $x^2\bmod2$ is additive, this covers all of $M$ and the parity of the computed $c_2$.
- **Planted flux.** A planted integral $\lambda\in M$ is recovered on $\mathbb P^3$ (massless) and on 410 T2 (both branches).

The failures are therefore properties of the three-family targets, not of the method.

**The 12 massive lattice candidates (`candidates.py`, decisions X21–X22).** On rows 3, 6, 10–15, 23, 25, 30 and 31 the three necessary conditions have common solutions, so the lattice test alone does not exclude them. They are necessary, not sufficient, for $\lambda\in\mathrm{Sat}(M)$, so these are candidates, not witnesses. Three further facts settle them:
- **They are genuinely massive.** $\Theta\neq0$ at the screen's sample on every row.
- **The flux norm is bounded.** On each row $G_4\cdot G_4$ restricted to the integral solution family is a positive-definite quadratic form (checked exactly). A self-dual $G_4$ has $G_4^2\ge0$, and with no anti-D3 branes $N_{D3}=\chi/24-G_4^2/2\ge0$. So $0\le G_4^2\le\chi/12$, which is a bounded ellipsoid in the family parameters.
- **No admissible point lies in the window.** Exact enumeration lists every family point in the window: between 602 and 7,856 per row, against tadpole bounds $\chi/12$ of 31 to $77/2$ and real minima of $G_4^2$ between about 3.9 and 6.3. **None** has $\lambda^2\in\mathbb Z$ with Wu parity. The Stückelberg remnant filter is therefore moot.

The enumeration first LLL-reduces the parameter lattice exactly, because the raw kernel basis on rows 30 and 31 has Gram entries of about 70 digits. It shifts the centre by an exact integer vector to within 1/2 of the origin, runs Fincke–Pohst on the exact rational decomposition, and re-checks every listed point in rationals (X22). Two numerical cross-checks support completeness:
- the point counts track the ellipsoid volumes on every row (ratio 0.991 to 1.007; 3,530 points against a volume of 3,560.6 on rows 30 and 31);
- the enumerator matches brute force on random forms skewed by unimodular maps with entries up to $10^9$ and centres up to $10^{25}$ from the origin (`test_audit.py`).

A first run without the centre shift found 0 window points on row 30 against a volume of 3,561. That run was discarded. The volume check is now a test.

On these 12 rows the verdict is therefore **excluded by the lattice conditions plus the D3 tadpole window**, not excluded on the lattice alone. The window assumes self-dual flux and no anti-D3 branes, which any supersymmetric Minkowski vacuum satisfies.

About the 410 T2 row 0 geometry:
- It is the equality row with no fixed components and the fewest non-nef coefficient classes ($b_2$, $c_1$).
- Its equality is certified by an exact sign change of $f=(1,0,1,-1,0,0)$ between two ample classes ($-5$ and $233$).
- The survivor's curves have positive degree at $J_{\rm pos}$: $T_2$ 22, $D_1$ 43, $S_5$ 21, $Q$ 43, Higgs $D_2$ 130.

So both Higgs states, if realized, sit on one irreducible curve of degree 130. That satisfies D08, not criterion 5.

This closes negatively the gap 21B named ("membership of the full three-family vector in the saturated integral matter-surface and divisor-product lattice") for every tested $I\times A$ row, with the tadpole window needed on 12 massive 410 T2 rows. The 34-row screen took 4,902 CPU seconds and the 12-row tadpole filter 638 seconds, against 21B's estimate of 2–6 core-hours. It is the auditor's computation and needs its own cross-family check before promotion.

#### 15. OPEN — the remaining gaps after Probe 6

1. **Non-vertical glue.** $H^4(Y,\mathbb Z)$ need not split as $\mathrm{Sat}(M)\oplus\mathrm{Sat}(M)^\perp$. An integral $G_4-c_2/2$ with components in $H^{2,2}_{\rm hor}$ or $H^{2,2}_{\rm rem}$ can have a non-integral vertical projection in $M^\vee$, and $\phi\in M^\vee$ exists on every row. Such components pair to zero with every matter surface, which all lie in $M$, so they leave the indices unchanged and add a positive $\mu^2$ to the D3 tadpole. Deciding this needs $H^4(Y,\mathbb Z)$, or explicit non-product algebraic cycles at special complex structure (Braun–Collinucci–Valandro 1107.5337). That is an unbounded research computation: weeks of expert work and no CPU estimate. GPU is irrelevant.
   - **The tadpole does not close this gap.** A glued flux's vertical projection only needs $\phi\in M^\vee$ and $0\le G_{\rm vert}^2\le\chi/12$. That window is non-empty everywhere it was checked: $G_0^2=5/2\le66$ on $\mathbb P^3$ (massless), $42831/6608\le46$ on 410 T2 row 0 (massless), and 602 to 7,856 integral parameter points on each of the 12 massive rows.
   - **Saturation.** If $M$ were saturated in $H^4(Y,\mathbb Z)$ and the lattice split, every tested row would be excluded on the lattice alone. Integral Lefschetz-type statements hold for ample hypersurfaces; $Y$ here is only nef in its ambient space, so this is not assumed.
2. **$III\times A$** flux was not run, because this folder resolves only $I\times A$. Cost: a new relative Chow ring from LW Table 5.3, 1–2 agent-days plus minutes of CPU per row. The same MICROSCOPE and $\Theta$ constraints apply.
3. **$III\times B$** needs an equality row with $\bar K\cdot W_2\cdot W_3=0$ on a non-Fano base (Finding 9). The 285 candidate pairs on 410 T2 are not yet matched to the equality face. Cost: under 1 CPU hour plus the same lattice test.
4. **Only weight-2 $\beta$ boxes** were searched on 410 T2. The point-fibre screen (erratum 26), compact resolution and the full D3 tadpole (beyond the window filter of Finding 14) stay downstream, as the brief requires.

### Probe 7 — hygiene of 21B

#### 16. MINOR — one sweep field is not covered by 21B's tests

21B's 14 tests pass in a clean clone at `254adb9` with the full environment block, before and after mutations (`replay_21b.json`). `reproduce.py` reproduced byte-identically in an earlier session. In a git-less archive 12 of 14 pass, and 13 of 14 without the environment block, because two tests need git or the environment.

All five handoff mutations are caught by `test_every_serialized_handoff_field_is_covered`:
- `C04_survivors` 0→1;
- `P3_Q_gcd` 9→3;
- `surviving_rows_with_distinct_Higgs_curves` 0→1;
- `selection_survivors` massless 4→5;
- `verdict` OPEN→GO.

Two of the three `product_sweep.json` row mutations are caught (row 0 input $W_2$; row 5 `integer_image_contains_partial_target`). Row 7 `integral_separator.modulus` 35407560→3 is **not** caught, because the test checks only that the separator is present. Restored sha256 values match the originals. The seven distinct separator moduli are 2, 4, 12, 24, 2890440, 6529500 and 35407560.

## Updated strict-C4 landscape and recommendation

**Tier A (strict C4).** STOP, scoped: no generic minimal $F_5$ rank-two top at tree equality has an assignment that keeps every Yukawa and μ, forbids every dimension-4 operator by an exact rule, and keeps both Higgs curves, under any remnant mechanism.

Under the D08 reading, which is a broadening of a frozen criterion and so the user's decision, the route is still not GO:
- $I\times A$ and $III\times A$ are confined to the Stückelberg branch;
- vertical flux is excluded on every tested $I\times A$ row, including all 34 equality rows of the $\tau_*$ hit base (12 of them only with the D3 tadpole window);
- $III\times B$ is confined to non-Fano bases with $\bar K\cdot W_2\cdot W_3=0$;
- $N_H=1$ on a same-curve pair is a tuning that cannot be certified.

**Tier B (calculable proton safety).** This was not assessed: 21B and this audit compute no coupling coefficient, triplet mass or lifetime. The $I\times A$ and $III\times A$ survivors leave $QQQL$ and $u^cu^cd^ce^c$ charge-neutral, so tier B items 3–4 would need computed coefficients. $III\times B$ forbids them by $\mathbb Z_3$ but does not imply LSP stability (item 7).

**Landscape statement (unchanged in substance).** No construction in the program's screens meets strict C4. This audit adds the generic minimal $F_5$ rank-two tops to the scoped exclusions under the frozen brief. It also records, for the D08 broadening, a vertical-flux exclusion on the hit base. Strict C4 stays frozen; changing criterion 5 or C4 is the user's decision.

**Recommendation: KILL (scoped) for the rank-two minimal-$F_5$ route as frozen.**

If the user wants the rank-two idea kept alive, the cheapest honest next steps are new candidate classes with new doublet loci, not more flux on these four survivors:
- $F_9$ + SU(3) top and non-minimal $F_5$ tops, at about 2–4 agent-days and under 8 CPU core-hours combined (Finding 5);
- if D08 is admitted, the glue computation, which is unbounded.

## Definition-of-Done movement

- **Gate 1 (strict-C4 candidate set).** Narrowed. The generic minimal $F_5$ rank-two tops close under the frozen criterion 5, with a certified exhaustion at the charge stage. 21B's "charge-level proton protection in four embeddings" holds only under D08.
- **Gate 2 (integral three-family flux).** A new scoped exclusion (auditor's computation): no vertical integral flux on $\mathbb P^3$, on the 27 product rows, or on any of the 34 Sage 410 T2 equality rows. On 12 massive 410 T2 rows this needs the D3 tadpole window. The non-vertical glue gap is stated with its cost.
- **No gate moves positively.**

## Reproduction

`python3 reproduce.py` rebuilds `evidence.json` from this folder's light modules in about 30 s and folds in the recorded heavy outputs. `python3 reproduce.py --full` also reruns these heavy modules:
- `sweep_check.py` (needs a clone of `254adb9`);
- `probe6_run.py`;
- `controls.py --ks410`;
- `ks410_all.py`;
- `candidates.py`;
- `iiib_points.py`;
- `lean_mutations.py`.

After the heavy runs, every module's file reads were switched to `pathlib` so that no file handle stays open under `-W error`; the computations are unchanged.

`test_audit.py` checks the hygiene contract, the headline numbers, the Lean data against Python, and every handoff field. The Probe 6 CPU recorded in the run logs, including aborted and repeated runs, totals about 3.1 core-hours. Adding unlogged exploratory runs, the auditor's estimate is under 5 core-hours, far below the 12 core-hour cap. `ks410_all.json` and `candidates.json` record per-row seconds. No remote compute was used.

## Honest Open Limits

- **Non-vertical flux.** The Probe 6 exclusion covers vertical $G_4$ only. Fluxes glued to $H^{2,2}_{\rm hor}$ or $H^{2,2}_{\rm rem}$ are untested, and $H^4(Y,\mathbb Z)$ was not computed. The Probe 6 result is the auditor's own computation and needs an independent cross-family check.
- **Tadpole filter.** On 12 massive Sage 410 T2 rows the exclusion uses the window $0\le G_4^2\le\chi/12$. It assumes self-dual $G_4$, no anti-D3 branes, and the $\chi$ of this folder's relative Chow ring (cross-checked by $c_2^2=480+\chi/3$). A vacuum with anti-D3 branes is not excluded there. The enumeration is exact in its arithmetic, but its interval widths use floating point with a $10^{-7}$ relative slack. That is numerically safe and tested against brute force, not formally proved.
- **Flux coverage.** Only $I\times A$ was tested. $III\times A$ has no resolution code here, and $III\times B$ has no row with $\bar K\cdot W_2\cdot W_3=0$ on an equality face yet. The 410 T2 rows come from a bounded search (β box 2).
- **The lattice $M$ is the span of products of the 7 (or 12) toric divisor classes.** That it spans $H^{1,1}(Y)$ assumes a generic Mordell–Weil rank of exactly 2 and no non-toric divisors (Shioda–Tate–Wazir count $1+1+2+3+h^{1,1}(B)$).
- **Literature not re-derived.** Lin–Weigand data are hand-transcribed from the LaTeX. The identification of the $S_4$ residual equation and the $(4,6,12)$ statement on p. 24 follow LW. My orders reproduce the latter; the absence of a flat resolution is cited. The X19A singlet table was compared, not recomputed. Chances in Finding 5 are judgements.
- **Same-curve Higgs physics** is cited (2102.10115, 1706.04616), not computed. No root-bundle or cohomology count was done on any curve.
- **The $III\times B$ point screen** is exact only for effective pairs of weight at most 2 on 410 T2 and uses $\bar K$ nef (true there). It does not test equality-face compatibility.
- **The C04 Lean check** is finite ($N\le30$ plus a charge bound). The Lean file certifies only arithmetic on Python-computed inputs, which the tests compare.
- **Replay of 21B** used a clean git clone. The git-less archive run passed 12 of 14 tests, because two of 21B's tests need git. The label of one sweep mutation was corrected after its run (the run itself was unchanged; recorded in `replay_21b.json`).
- **Not done.** The point-fibre screen (erratum 26), compact resolution, the full D3 tadpole (only its window bound was used, as a filter), two-loop running, kinetic-mixing phenomenology beyond MICROSCOPE, and any tier-B coefficient or lifetime. All are outside this audit or downstream by the brief.
