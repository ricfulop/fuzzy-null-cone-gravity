# Wave 21 Audit X21A: Track 21A, compact Klein 2+2+1 stop/go

- **Auditor:** claude-opus-5.5, effort xhigh. 21A was authored by gpt-6.2-sol (a different model family).
- **Audited commits:** design gate `e5b9434` and results `18958160920e221f2de68a97f4c4afd126867b79` on `research/wave21-track21a-klein-221-compact-stopgo-2026-12-03`.
- **Audit branch:** `research/wave21-audit-x21a-klein-221-compact-stopgo-2026-12-03`, from clean `main` `35f67a9`.
- **Reproduce:** `python3 reproduce.py` (about 50 s on one core, exact arithmetic) writes `audit_handoff.json` and `results/*.json`. `python3 upstream_check.py <scratch_dir>` reruns 21A in a fresh clone and writes `upstream_integrity.json`.
- **Tests:** `pytest -p no:cacheprovider -W error -v test_audit.py`.

## Summary of verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| (a) Design gate | **CLEAN** | Gate rows D01 to D11 are byte-identical in the results commit; D12 to D15 were appended and only narrow the scope. Gate 18:31:18, results 18:43:17 EST. |
| (b) CR1 | **CONFIRMED** (re-graded MAJOR) | $p(c) = -ijk$ is forced in all 8 sign triples; the printed $+ijk$ fails all 8. Matter labels survive; singlets $\theta_3, \theta_6$ become odd; 24 of 51 Appendix A terms become forbidden. |
| (c) V1 to V4 | **CONFIRMED** | Smith row $(1\ 0)$, $F_Y^2=-2$, unique effective row $(8,7),(4,4)$ out of 9; Klein $V_4$ on 6 members; totals 3/3/3/3/3, Higgs 2/2, triplet indices 0. |
| (d) CR2 | **CONFIRMED, scope widened** | A global holomorphic-Lefschetz bound gives $\sum(\lvert\mathrm{Tr}_Q\rvert+\lvert\mathrm{Tr}_u\rvert) \le 4$ (type A) and $\le 2$ (types C, D). The requirement is 6. This holds for every admissible lift, flux, linearization and field assignment. |
| (e) Klein route | **STOP**, scoped | The quadric in $\mathbb{P}^3$, every inner Tate lift, ordinary rank-one curve-supported matter. |
| (f) Recommendation | **KILL** for the quadric embedding; **HOLD** (at most 2%) for the wider Klein route | Re-ranked strict-C4 routes: rank-two gauge-charge parity first (3 to 7%). Program: record the scoped obstruction and put a broadened, non-vacuous C4 to the user. Allow at most one bounded strict-C4 stop/go in Wave 22. |

**Severity tally (audit labels):** 1 CRITICAL / 2 MAJOR / 6 MINOR / 6 VERIFIED_PASS / 5 OPEN. This covers 15 21A claims and 5 new findings, listed in the severity table below.

## Method and independence

- Every computation is the auditor's own code: `x21a_core.py`, `x21a_members.py` and `probe2` to `probe5`.
- 21A's `reproduce.py` runs only as a subprocess inside a fresh clone at `1895816` (`upstream_check.py`). It is never imported.
- 21A's witness polynomials are copied as data with a provenance line (`x21a_members.py`), so the audit tests the member 21A certified.
- Five more random eigen-members of lift types A, C and D (seeds 101 to 606) test genericity.
- 1512.09148 was read in full. Equations (3.9) to (3.16) and (5.2) to (5.24), Tables 4, 5, 7, 9 and 10, and Appendix A were transcribed as data.
- Choices are logged in `decisions.tsv` (X01 to X17).

### Certified versus numerical

- **Certified (exact):**
  - Every sign, index, class, intersection, discriminant, Groebner, Smith, smoothness and fixed-point statement. All are exact arithmetic over $\mathbb{Q}$ or $\mathbb{Z}$, in SymPy.
  - The holomorphic-Lefschetz bounds. Each is a theorem applied to exactly enumerated fixed-point data, then checked two ways: by brute force over all $2^F$ fibre-sign assignments, and by exact equivariant Euler characteristics of $\mathcal{O}_C(m,n)$ for $-3 \le m,n \le 5$.
  - The finite arithmetic in `lean/X21A.lean`.
- **Numerical:** none. No floating-point quantity enters any verdict.
- **Judgment, not certified:** the route chances in section (f) and the program recommendation. These are expert ranges with no probability model (decision X16).
- **Not certified, open:** the physics of point-supported modes at non-minimal $(4,6,12)$ points (escape table, row "genuinely open").

## (a) Design gate: CLEAN

**VERIFIED_PASS.**

- **Gate rows frozen.** `e5b9434` froze 12 lines of `decisions.tsv` (header plus D01 to D11). These rows are byte-identical in `1895816`. The results commit appended D12 to D15 only.
- **Ancestry.** The parent of `1895816` is `e5b9434`. `35f67a9` is an ancestor of both. None of `c3c4dca`, `a0a5f68`, `417c8be` is an ancestor of the results or of the audit HEAD.
- **Timing.** The two commits are 12 minutes apart (18:31:18 and 18:43:17 EST).
- **The STOP follows from frozen criteria.**
  - D08 requires three each of $Q, u^c, e^c, d^c, L$ "with Table 10 placement and odd parity".
  - D09 allows a STOP "throughout the frozen candidate or [for] a clearly defined literal versus repaired scope".
  - D03 pre-registered the literal-versus-repaired split for (5.22).
- **The appended rows add no pass threshold.**
  - D12 restricts the test to the non-R diagonal lift.
  - D13 limits the STOP to the ordinary rank-one realization and explicitly leaves gluing and point modes open.
  - D14 and D15 are certification and environment rows.
  - All four narrow the claim; none loosens it.
- **Reproducibility.** A fresh clone at `1895816` gives 8 passed / 0 failed / 0 skipped / 0 warnings under `-p no:cacheprovider -W error`. `reproduce.py` regenerates `handoff.json` byte-for-byte (sha256 `0b3bc7a8...`). 21A's mirror is byte-identical, and 21A's five text files contain no control bytes.
- **Mutation test.** Five handoff fields were mutated: $q$ in $\chi_1$, $r$ in $\chi_2$, the $u^c$ even/odd multiplicities, $F_Y^2$ and the $10_5$ index. 21A's `test_handoff_recomputes_all_fields` caught every one, and the restored handoff passes again.

## (b) CR1: CONFIRMED (re-graded CRITICAL to MAJOR)

**Finding CR1: MAJOR.**

- **The forced sign.** Under the cover action $s \mapsto -s$ with Table 10's signs $(i,j,k)$ on the factors $(a_1+a_2s+a_3s^2)(a_4+a_5s+a_6s^2)(a_7+a_8s)$, tracelessness ($a_2=-c(a_6a_7+a_5a_8)$, $a_3=c\,a_6a_8$) forces
$$p(c) = -ijk .$$
  The paper's own phase formula (5.17) gives the same result.
- **The printed sign fails.** The printed (5.22) says $+ijk$. It makes $a_3 = c\,a_6a_8$ non-equivariant for every one of the 8 triples. The forced sign passes all 8.
- **Who agrees with which.** Table 5 matches the forced sign. With the printed sign the Higgs curves $5_{13}$ and $5_{15}$ are not eigen-sections. The printed Table 9 follows the printed formulas.
- **What survives the repair.** Table 10's matter-curve parities are unchanged:
  - $10_{1,3,5} = (-,+,-)$;
  - $5_{1,13,15,35,3} = (-,+,-,+,-)$.
- **What changes.**
  - The singlets $\theta_3$ and $\theta_6$ become odd. The odd set is $\{3,6,7\}$ against the printed $\{7\}$; Table 7 rows $\theta_{3c}$ and $\theta_6$ change.
  - 24 of the 51 Appendix A operator terms become parity-forbidden (none as printed). The paper's list of allowed couplings is therefore wrong as printed.
- **No alternative reading rescues the printed sign.**
  - A zero phase for $s$ ($\phi = 0$) keeps the cover equivariant with $+ijk$. But it breaks the $5_3$ and $a_8$ rows of Table 7, and Table 10 can then no longer separate the Higgs from $5_3$.
  - Every relabelling of the factor coefficients that makes (5.22) consistent breaks Table 5.
  - An overall character on the cover leaves $p(c)$ unchanged.
  - The paper's $P_0$ in (5.23) equals (5.24), and the $s$-discriminant ratio is 1. The rest of the section is internally consistent; the error is the single sign.
- **Why MAJOR, not CRITICAL.** The one-sign repair keeps every matter label, so CR1 alone does not stop the route. It does change which singlets D05 may give a vacuum expectation value. That bears on O1.

## (c) V1 to V4: CONFIRMED

- **V1: VERIFIED_PASS.**
  - $i_* = (1\ 1)$, Smith row $(1\ 0)$, unimodular transform with determinant $-1$, $\ker i_* = \mathbb{Z}(1,-1) = \mathbb{Z}F_Y$.
  - $F_Y^2=-2$, and $F_Y\cdot c_1 = F_Y\cdot\eta = F_Y\cdot H|_S = 0$ with $\eta=(14,14)$.
  - $h^\bullet(\mathcal{O}(\pm F_Y)) = (0,0,0)$.
- **V2: VERIFIED_PASS.**
  - A complete search of the box $p,q,r,r' \in [0,14]$ finds 9 effective rows: $a_3$ and $a_6$ force non-negative entries, and $a_8$ caps them at 14.
  - Exactly one row has $N=(1,0)$: $\chi_1=(8,7)$, $\chi_2=(4,4)$. The ruling-flipped orientation is $(7,8),(4,4)$.
  - Type-A eigenspace dimensions are $a_1{:}12$, $a_5{:}3$, $a_6{:}15$, $a_7{:}2$, $a_8{:}4$, $c{:}1$.
- **V3: VERIFIED_PASS.** Checked on the 21A witness and on random members A101, A202, A303, C404 and D505.
  - Exact non-transitive Klein $V_4$: the two quadratic-factor discriminants have odd-multiplicity squarefree parts of degrees 18 and 8 (A), or 22 and 8 (C, D). The product has degree 26 or 30. All are coprime and non-square over $\mathbb{Q}(x,y)$, hence over $\mathbb{C}(x,y)$ (decision X09).
  - An equivariant Tate lift with $A_n$ of degrees 4, 8, 12, 16, 24.
  - Generic split $I_5$.
  - Orders $(4,6,12)$ wherever all $b_k$ vanish.
- **V4: VERIFIED_PASS.**
  - $F_Y$ restrictions $(10_1,10_3,10_5;5_1,5_{13},5_{15},5_{35},5_3) = (1,0,-1;-1,2,1,-2,0)$ match Table 6 at $(N_1,N_2)=(1,0)$.
  - With the repaired (6.1) inputs ($M_{5_{15}}=-2$, $M_{5_{13}}=0$): net $Q, u^c, e^c, d^c, L = 3$ each, two $H_u$ and two $H_d$ index units, triplet indices $(0,0)$, $\sum M = 0$.
- **m1 (MINOR) and m2 (MINOR), confirmed.** $\tau_S = \tfrac12[S]\cdot J^2 = j^2$ on the volume ray. The (6.1) repair reproduces Table 10.

## (d) CR2: CONFIRMED, scope widened

**21A's CR2: CRITICAL. New finding N2: VERIFIED_PASS.**

### Lift classification (finding N1, MINOR)

- **Coordinates.** Diagonal involutions $U=\mathrm{diag}(1,\epsilon_u)$, $V=\mathrm{diag}(1,\epsilon_v)$ on $\mathbb{P}^1\times\mathbb{P}^1$, with $p(w)=\epsilon_u\epsilon_v$. The diagonal Tate lift is $(x,y)\mapsto(\lambda^2x,\lambda^3y)$, with $\rho=\lambda p(w)$ the character of $s$.
- **Twelve sign rows.** With $a_4$ a nonzero constant ($\mu_2=+1$) and both eigen-choices of $a_7$, the twelve rows give:
  - **Type A:** flip first, $\lambda=+1$, $\rho=-1$. Admissible; this is 21A's lift.
  - **Type B:** flip first, $\lambda=-1$. Degenerate: every $b_k$ vanishes on $u_0u_1=0$.
  - **Flip second:** every row degenerate, because $\mathcal{O}(2,0)$ has no odd section under it, so $c\equiv0$.
  - **Type C:** flip both, $\lambda=-1$, $\rho=-1$. Admissible R-lift with $s\mapsto-s$.
  - **Type D:** flip both, $\lambda=+1$, $\rho=+1$. Admissible non-R lift with trivial $s$.
- **Every row.** $p(c)=p(w)$.
- **N1.** 21A's statement "exactly one ruling flips, the first" is true only for non-R lifts with $s\mapsto -s$. Types C and D are admissible (Klein $V_4$, equivariant Tate, split $I_5$; certified on C404 and D505) and were not classified by 21A.
- **Ruling exchange.** It sends $F_Y\mapsto -F_Y$ and $(8,7)\mapsto(7,8)$, so it cannot preserve the row.

### Inner versus outer (finding N4, VERIFIED_PASS)

- **The fibre automorphism group.** $f|_S$ and $g|_S$ are nonzero, so $j \not\equiv 0, 1728$. The generic Tate SU(5) model has no Mordell-Weil section. The zero-section-preserving fibre automorphisms are therefore $\pm1$.
- **Diagonal lifts are inner.** Both diagonal lifts ($\lambda=\pm1$) preserve the node branches $y=0$ and $y+A_1x=0$.
- **The composite with the elliptic inversion is outer.** $y\mapsto -y-A_1x-A_3$ swaps the branches, reverses the $I_5$ chain and acts on $\mathfrak{su}(5)$ by the diagram flip. It does not commute with SU(5).

### The global Lefschetz obstruction (finding N2, VERIFIED_PASS)

- **The trace formula.** Let $C$ be a smooth invariant ten-curve with isolated fixed points $p$. The tangent eigenvalue at each is $-1$. For any equivariant line bundle with fibre sign $\epsilon_p$, the Atiyah-Bott holomorphic Lefschetz formula gives
$$\mathrm{Tr}(g\,|\,H^0)-\mathrm{Tr}(g\,|\,H^1)=\sum_p \frac{\epsilon_p}{1-(-1)}=\tfrac12\sum_p\epsilon_p .$$
- **The $u^c$ trace.** $L_{u^c}=L_Q\otimes\mathcal{O}(F_Y)|_C$, so $\mathrm{Tr}_u=\tfrac12\sum_p\epsilon_p\chi_Y(p)$, with $\chi_Y(p)=\pm1$ the fibre character of $\mathcal{O}(-1,1)$.
- **The per-curve bound.** Splitting the sum by $\chi_Y$ gives
$$\lvert\mathrm{Tr}_Q\rvert+\lvert\mathrm{Tr}_u\rvert\le\max(F_+,F_-)\quad\text{per curve.}$$
- **The requirement.** Three uniform-parity chiral families need $\lvert\sum\mathrm{Tr}_Q\rvert=\lvert\sum\mathrm{Tr}_u\rvert=3$. A vectorlike pair can only be lifted by an even mass term, so its two modes have equal parity and cancel in the trace (decision X05). The total needed is 6.
- **The bound is independent of:**
  - the degree, flux and spin or ramification twists, because the Lefschetz number does not see the degree;
  - the linearization and any gauge-centre composition, because arbitrary signs $\epsilon_p$ are allowed;
  - the assignment of Table 10 fields to curves, because the sum runs over all ten-curves.

**Per-member fixed-point data** (all members: $10_1$ smooth, Euler check passes):

| Member | Fixed points on $10_1$, $10_5$ | $\max(F_+,F_-)$ per curve | Bound | Fixed-point type on the ten-curves |
|---|---|---|---|---|
| A, 21A witness | 6, 2 (3+3 on lines $L_0$/$L_1$; 1+1) | 3, 1 | **4** | all $b_k=0$: $(4,6,12)$ |
| A, seed 101 | 6, 2 | 3, 1 | **4** | all $b_k=0$: $(4,6,12)$ |
| C, seeds 404 and 606 | 2, 2 | 1, 1 | **2** | $b_5=b_3=0$: SO(12) or worse |
| D, seeds 505 and 606 | 2, 2 (the same two points) | 1, 1 | **2** | all $b_k=0$: $(4,6,12)$ |

- **The brute force agrees.** Over all $2^8$ (A) and $2^4$ (C, D) sign assignments, the maximum of $\lvert\mathrm{Tr}_Q\rvert+\lvert\mathrm{Tr}_u\rvert$ equals the bound, and no assignment reaches $(3,3)$.
- **The $\mathbb{P}^1$ check.** On $10_5\cong\mathbb{P}^1$, the index-2 bundle is $\mathcal{O}(1)$ by Riemann-Roch. $H^0$ splits $(1,1)$ for every linearization, and $\lvert\mathrm{Tr}\rvert\le1$ in every degree. This confirms 21A's local claim and includes spin and ramification shifts.
- **The UDD argument.** UDD has charge $t_5-t_1$, so $UDD\,\theta_2$ is neutral. $\theta_2$ (from $a_8$) is the only even singlet with charge $t_1-t_5$, and it is the same singlet that gives the Higgs mass. With one even $u^c$ the dressed operator is even and allowed. The selection rules are recomputed from the repaired parities.

### Escape table

The outcome of every escape the brief names, plus those the audit added:

| Escape | Outcome | Evidence |
|---|---|---|
| Ruling exchange | excluded by certificate | $F_Y\mapsto-F_Y$, $(8,7)\mapsto(7,8)$ |
| Second-ruling flip | excluded by certificate | $\mathcal{O}(2,0)$ has no odd section, so $c=0$, $a_2=a_3=0$, $b_0=0$ |
| R-lift, first ruling (type B) | excluded by certificate | every $b_k$ vanishes on $u_0u_1=0$: codimension-two $(4,6,12)$ |
| R-lift, both rulings (type C) | excluded by certificate | admissible; bound 2 < 6; its fixed points are SO(12) points; its non-minimal points are free orbits |
| $\mathbb{Z}_4^R$ | excluded by argument | its order-two element is a non-R involution of type A or D (bound 4 or 2) or the outer fibre inversion |
| Non-R, both rulings (type D) | excluded by certificate | admissible; bound 2 < 6; its ten-curve fixed points are the two $(4,6,12)$ points of $V(a_1,a_7,a_8)$, which fall under the open row below |
| Non-diagonal Tate lift or fibre automorphism | excluded by certificate and argument | $j\not\equiv0,1728$ and no Mordell-Weil section, so the only lifts are diagonal (inner) or the outer composite |
| Composition with $U(1)_\perp$, hypercharge or SU(2)-centre element | excluded by certificate | a sign per curve, or Q against $u^c$; $\lvert\mathrm{Tr}_Q\rvert+\lvert\mathrm{Tr}_u\rvert$ is invariant |
| Spin, ramification or flux twist | excluded by certificate | the Lefschetz number does not depend on the degree |
| Different field-to-curve assignment | excluded by certificate | the bound sums over all ten-curves |
| Gluing or point modes at the ordinary points of $10_5\cap10_1$ | excluded by certificate | types A and C: two free orbits (trace 0); type D: one free orbit, and its two fixed points are the non-minimal points of the next row |
| Point-supported modes at the non-minimal fixed points | **genuinely open** | 8 in A, 2 in D, 0 in C. In A and D every ten-curve fixed point is one of them. A needs at least 2 more trace units, D at least 4. |
| Base blow-up of the non-minimal points | **open, outside the quadric** | changes $S$ to a blow-up of $\mathbb{P}^1\times\mathbb{P}^1$ and changes $\eta$, $c_1$ and the kernel |
| Other GUT divisors with $\ker i_*\neq0$ | **genuinely open** | the (1,1) split is specific to a rational ten-curve with two fixed points; in general one needs $\sum\max(F_+,F_-)\ge6$ ($F\le 2g+2$ per curve), or a pointwise-fixed ten-curve component, together with the non-minimal count |

- **On the point-mode loophole.** The ordinary matter-curve description fails at $(4,6,12)$ points. The one analysed codimension-three non-flat SU(5) example, arXiv:1806.05612 (Achmed-Zade, Garcia-Etxebarria, Mayrhofer), finds higher-order couplings ($10\,\bar5\,\bar5\,\bar5$), not extra chiral matter, and calls such points harmless. That supports, but does not certify, closing this row (decision X17).
- **The point-fibre screen applies.** Binding erratum 26 says any flux on a resolution must pass the point-fibre screen at these points. Erratum 28 adds that point-supported cycles need their own vanishing condition.
- **Strongest certificate is type C.** For types A and D, every fixed point the count uses is non-minimal. Only type C (an R-lift with $s\mapsto-s$) has an obstruction whose fixed points are all ordinary.

### General screen (finding N5, OPEN)

- **Forced non-minimal points.** Every 2+2+1 traceless model has forced $(4,6,12)$ points:
$$N_{nm}=[a_1]\cdot[c]+[a_7]\cdot[a_8].$$
  This counts the codimension-two components of $\{b_k=0\ \forall k\}$; two further loci, $V(a_1,a_5,a_6)$ and $V(a_1,a_6,a_8)$, are empty on the witness. On the quadric, $N_{nm}$ is positive on every effective row with $N\neq0$: $N_{nm}=8$ on 21A's row, with 6 from $a_1\cdot c$ and 2 from $a_7\cdot a_8$.
- **The fixed-point rule.** At an isolated fixed point (tangent action $-1$, normal eigenvalue $\nu$), $b_k$ has fibre character $\nu$ but must carry $\lambda\rho^{5-k}$. It therefore vanishes there whenever $\nu\neq\lambda\rho^{5-k}$.
- **On the quadric.** All four corners have $\nu=+1$. Type C forces $b_5=b_3=0$ there; type D forces nothing generic, and its ten-curve fixed points come from the factorization $a_7\propto v_0$.
- **Not screened.** Other divisors.

### M1, M2, M3

- **M1: MAJOR, confirmed.**
  - $V(a_1,c)$ is 6 points (three on each fixed line, from the cubics $5y^3+3y^2+2y+1$ and $2y^3+y+4$) and $V(a_7,a_8)$ is 2 points ($a_8|_{10_5}=u_0u_1$). The eight are distinct, every $b_k$ vanishes at each, and they are the only common zeros.
  - The Higgs curve $5_{13}$ is exactly the quadratic form in $(a_1,c)$ and has six ordinary nodes.
  - The audit adds that these eight points are exactly the fixed points of 21A's involution on the ten-curves.
- **M2: MINOR (21A: MAJOR), confirmed.**
  - $a_5=u_0u_1q_2$ with $q_2=v_0^2+v_0v_1+v_1^2$ (discriminant $-3$, distinct roots) in every type-A member.
  - Restrictions $(-1,-1,+1,+1)$, total 0. Two components are the fixed lines.
  - It does not change the verdict.
- **M3: MINOR (21A: MAJOR), confirmed.**
  - Mixed $Y\cdot U(1)\cdot U(1)$ matrix
$$3\sum_{10}N\,qq^T+\sum_{5}N\,qq^T=\begin{pmatrix}-18&-12\\-12&-8\end{pmatrix}=-2\begin{pmatrix}9&6\\6&4\end{pmatrix},$$
  of rank 1 with null vector $(2,-3)$.
  - It bears on continuous $U(1)$s only, not on the parity verdict.

## (e) Klein route: STOP, scoped

**The STOP holds for:**
- the smooth quadric $S=\mathbb{P}^1\times\mathbb{P}^1\subset\mathbb{P}^3$ with 21A's unique row;
- every admissible inner Tate lift (types A, C, D);
- every flux, linearization, twist and field assignment;
- ordinary curve-supported rank-one matter.

**It does not cover:**
- point-supported modes at the non-minimal fixed points (types A and D);
- base blow-ups;
- other divisors and bases.

The STOP is broader than 21A's (21A covered only type A and $10_5$ alone), and it is certified on the C-type lift with ordinary fixed points.

## (f) Re-ranking and program-level recommendation

### Klein route: KILL for the quadric embedding, HOLD (at most 2%) for the wider route

- **Recommendation:** KILL for the quadric embedding. A generalized Klein candidate needs a new divisor or base that passes a three-line screen before any Wave 22 compute:
  1. a nonzero kernel class with $N=(1,0)$;
  2. $\sum\max(F_+,F_-)\ge6$ over ten-curve fixed points away from the $N_{nm}$ points;
  3. then the Klein and Tate checks.
- **The decision is not the auditor's.** It belongs to the orchestrator and the user.

### Re-ranked strict-C4 routes

Chances are judgment ranges for C2 plus strict C4 within one wave.

| Rank | Route | Mechanism | Chance | Decisive computation | CPU |
|---|---|---|---|---|---|
| 1 | Rank-two $U(1)^2$ or $U(1)\times\mathbb{Z}_2$ | discrete gauge charge, uniform per curve | 3-7% | effective compact charge/height assignment at tree equality with both Higgs curves, all three dimension-4 exclusions and an integral three-index flux witness | 4-16 core-h |
| 2 | Rigid $E_7$ with exact remnant (2401.00040) | Stueckelberg/centre remnant | 3-6% | primitive Stueckelberg and instanton charge lattice with the marked 56 and 133 charges; Smith form across shifted fluxes | 2-8 core-h |
| 3 | G01 SU(5)$\times\mathbb{Z}_2$, non-nef divisor | genus-one $\mathbb{Z}_2$ charge | 2-5% | nonzero integral GUT-kernel class with family and Higgs pairings on a flat-compatible candidate, plus the point-fibre screen | 4-12 core-h |
| 4 | Non-minimal F2 tops | genus-one $\mathbb{Z}_2$ charge | 2-4% | saturated top and height pairing with normalized equality, charge and point-fibre conditions | 4-12 core-h |
| 5 | Split inner Enriques Wilson line | free quotient plus Wilson line | 1-3% | equivariant mass matrix lifting the bulk exotic pair on an actual split $I_5$ | 2-6 core-h |
| 6 | Semi-local $D_4$ geometric parity | involution with fixed points | 0.5-2% | Lefschetz screen $\sum\max(F_+,F_-)\ge6$ on a compact lift | about 1 core-h |
| 7 | Generalized Klein 2+2+1 | involution with fixed points | 0.5-2% | the three-line screen above | under 1 core-h each |

- **What changes from 21A's ranking.** 21A had 5-10% / 3-8% / 3-7%. The audit lowers all three for two reasons:
  - every geometric-involution route now faces the Lefschetz count;
  - the rank-two route must avoid the coincidence found here: UDD carries exactly the conjugate charge of the Higgs-mass singlet $\theta_2$, so any parity that allows the Higgs mass also allows the dressed UDD.
- **The key cross-route lesson.** A parity realized by a geometric involution with fixed points is bounded by $\sum\max(F_+,F_-)$ over ten-curves, which rational curves with two fixed points cannot meet. A parity carried by a gauge charge (rank-two $U(1)$, genus-one $\mathbb{Z}_2$, Stueckelberg remnant) is not subject to this count. That is why routes 1 to 4 rank above 6 and 7.

### Program-level question

- **Evidence for continuing strict C4:**
  - Routes 1 and 2 have concrete, cheap, decisive computations (at most 16 core-hours each) that end in a certificate either way.
  - The Lefschetz screen gives a fast filter for every remaining involution route.
  - No route is excluded by a general theorem; the obstructions so far are scoped.
- **Evidence for recording a scoped obstruction:**
  - G05 is OBSTRUCTED (erratum 28) and Klein is now STOP on the quadric for every lift.
  - X20A's literature search found no construction meeting all four of exact matter parity, three families, massless hypercharge with tree unification and an explicit global geometry.
  - The combined one-wave chance of routes 1 to 5 is roughly 10-20% (judgment, not independent).
  - Waves 21 and 22 are the remaining budget.
- **Recommendation:**
  - Record the scoped obstruction now: "no screened F-theory construction meets strict C4".
  - Put the broadening of C4 to calculable proton safety to the user.
  - Allow at most one bounded strict-C4 stop/go in Wave 22: the rank-two gauge-charge route, at 16 core-hours or less, with frozen kill criteria.
  - If the user broadens C4, rigid $E_7$ goes first.
  - This is a recommendation; the orchestrator decides what to put to the user.

**What a broadened C4 must require to be non-vacuous:**

1. A pre-registered spectrum and geometry, frozen before any coupling is computed.
2. For every dimension-4 operator ($QLd^c$, $LLe^c$, $u^cd^cd^c$, $LH_u$): either an exact symmetry that forbids it, or a computed coefficient (instanton action on the stabilized geometry, or a computed Yukawa overlap) with its uncertainty.
3. Computed dimension-5 operators ($QQQL$, $u^cu^cd^ce^c$) and the colour-triplet mass, not assumed.
4. An explicit lifetime bound with margin against Super-K: $\tau(p\to e^+\pi^0)>2.4\times10^{34}$ yr and $\tau(p\to\bar\nu K^+)>5.9\times10^{33}$ yr.
5. No credit for qualitative suppression ("instanton suppressed", "small overlap") without a number.
6. Tree-level unification and massless hypercharge kept as in C2.
7. LSP stability stated separately, since a broadened C4 no longer implies it.

## Severity tally per 21A claim

| 21A claim | 21A label | Audit outcome | Audit label | Note |
|---|---|---|---|---|
| V1 kernel, pairings, acyclicity | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS | Smith row $(1\ 0)$, kernel $\pm F_Y$ |
| V2 unique effective row | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS | 9 effective rows, unique for $N=(1,0)$ |
| CR1 printed $p(c)$ | CRITICAL | CONFIRMED | MAJOR | one-sign repair keeps matter labels |
| V3 Klein $V_4$, Tate, split $I_5$ | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS | witness plus 5 random members of A, C, D |
| M1 eight $(4,6,12)$ points, six nodes | MAJOR | CONFIRMED | MAJOR | they are exactly the ten-curve fixed points |
| V4 index arithmetic | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS | 3 families, 2 Higgs pairs |
| M2 $5_3$ split | MAJOR | CONFIRMED | MINOR | forced in every type-A member |
| CR2 $10_5$ obstruction | CRITICAL | CONFIRMED (scope widened) | CRITICAL | global bound 4 (A), 2 (C, D) < 6 |
| M3 mixed anomaly | MAJOR | CONFIRMED | MINOR | continuous $U(1)$s only |
| m1 volume ray | MINOR | CONFIRMED | MINOR | $\tau_S=j^2$ |
| m2 Eq. (6.1) repair | MINOR | CONFIRMED | MINOR | reproduces Table 10 |
| O1 parity-preserving singlet vacuum | OPEN | AGREED | OPEN | not attempted by either |
| O2 next computation | OPEN | RE-SCOPED | OPEN | $10_1\cap10_5$ is two free orbits in type A |
| O3 compact resolution, shifted flux | OPEN | AGREED | OPEN | not attempted |
| O4 flux-sensitive unification | OPEN | AGREED | OPEN | not attempted |

**New audit findings:**

| ID | Label | Finding |
|---|---|---|
| N1 | MINOR | 21A's lift classification omits the admissible flip-both lifts C and D |
| N2 | VERIFIED_PASS | global Lefschetz obstruction, bound 4 / 2 / 2 against 6 |
| N3 | MINOR | 21A's proposed gluing computation at $10_5\cap10_1$ cannot move a trace in type A; the only loophole is at the non-minimal fixed points |
| N4 | VERIFIED_PASS | outer lifts swap node branches and fold SU(5); R-lifts exist inner only as type C |
| N5 | OPEN | general screen: forced $N_{nm}$ points and the isolated-fixed-point rule; other divisors unscreened |

**Totals:** CRITICAL 1, MAJOR 2, MINOR 6, VERIFIED_PASS 6, OPEN 5.

## Lean coverage

`lean/X21A.lean` is pure `Init` (no imports) under Lean 4.36.0. It has 33 theorems, 0 warnings, 0 `sorry` and no `native_decide`. `#print axioms` over 11 key theorems gives $\subseteq$ {propext, Classical.choice, Quot.sound}.

**What it covers (finite arithmetic only):**

- **CR1 sign algebra over $\{\pm1\}^3$:**
  - the forced character is $-ijk$;
  - the $a_2$ and $a_3$ identities hold with it;
  - the printed sign fails for all $(i,j,k)$;
  - the $\theta_6$ terms agree;
  - the Table 10 parity column.
- **Lift characters:**
  - $p(c)=p(w)$;
  - $s\mapsto-s$ for a non-R lift needs exactly one ruling flipped;
  - $\mathcal{O}(2,0)$ has no odd section under the second flip but has one under the first;
  - the type-B divisibility.
- **Effectivity:** uniqueness of $(p,q,r,r')=(8,7,4,4)$ from the linear system (omega), effectivity of the target row, and the $F_Y$ restrictions and kernel pairings.
- **The index table and the $10_5$ index 2.**
- **Lefschetz arithmetic:**
  - $\mathbb{P}^1$ traces for degrees below 40, and the trace is never $\pm2$;
  - the (1,1) split;
  - the type-A bound 4 and its sharpness, and no sign vector reaching (3,3) (over $2^8$ vectors, `decide +kernel`);
  - the type C/D bound 2;
  - the integer lemma: with sign sums $\lvert S_\pm\rvert\le F_\pm$, reaching $\lvert\mathrm{Tr}_Q\rvert=\lvert\mathrm{Tr}_u\rvert=3$ needs $\max(F_+,F_-)\ge6$ (omega).
- **Anomaly and charges:** the anomaly matrix entries and null vector $(2,-3)$, tracelessness of the charges $t_1,t_3,t_5$, and neutrality and parities of $UDD\,\theta_2$ and the Higgs mass term.

**Not covered:** the geometry (fixed-point enumeration, Groebner, discriminants, Smith form), which is certified in SymPy, and the holomorphic Lefschetz theorem itself, which is cited.

**Live mutations.** Six, each breaking compilation:
- the printed sign in `cr1_forced`;
- the printed (6.1) reading of $M$;
- one anomaly entry;
- uniform $\chi_Y$ on type A;
- $q=8$ in effectivity;
- an odd section of $\mathcal{O}(2,0)$ under the second flip.

## Definition-of-Done gates moved

- **Gate 1 (UV candidate set): moved, not closed.**
  - The Klein 2+2+1 quadric candidate leaves the live set for strict C4 under every lift.
  - Six screens join the toolkit: the Lefschetz screen, the $N_{nm}$ formula, the isolated-fixed-point rule, the two-ruling lift classification, the inner/outer test and the CR1 repair.
  - The live set is routes 1 to 5 plus a screened generalized Klein.
- **Gate 2 (C2/C4 criteria): moved, not closed.**
  - The audit supplies the evidence and a concrete non-vacuous specification for a broadened C4, as a decision for the user.
  - Strict C4 stays frozen.

## Files

**Handoff files:**
- `audit_handoff.json` (strict JSON): verdicts, tally, per-claim severities, escapes, routes, Lean status and upstream integrity.
- `results/probe2_cr1.json`, `probe3_geometry.json`, `probe4_cr2.json`, `probe5_m.json`: full detail.
- `upstream_integrity.json` and `upstream-pytest.log`: the rerun of 21A.
- `decisions.tsv`.
- `lean/X21A.lean`.

**Code:**
- `x21a_core.py`, `x21a_members.py`;
- `probe2_cr1.py` through `probe5_m.py`;
- `reproduce.py`, `upstream_check.py`, `test_audit.py`.

## Honest Open Limits

- **Point-supported modes at non-minimal points are not excluded.** For 21A's own lift (type A), every fixed point the Lefschetz count uses is one of the eight $(4,6,12)$ points, where the ordinary matter-curve description fails and no smooth flat crepant resolution exists.
  - The bound is exact for curve-supported sheaves. Whether extra point-localized states could supply the missing two trace units is open.
  - arXiv:1806.05612 suggests such points give couplings, not chirality, but that is one example, not a certificate.
  - Only the type-C obstruction rests entirely on ordinary fixed points.
- **The counting rule is an assumption.** The requirement $\lvert\sum\mathrm{Tr}\rvert=3$ assumes that vectorlike pairs are lifted only by parity-even masses, so they cancel in the trace, and that all three chiral families carry one parity (decision X05). A model in which families carry different parities, or in which parity mixes with a flavour symmetry, is outside this audit.
- **Lifts.** Only zero-section-preserving lifts were classified. The no-Mordell-Weil argument covers the generic member of the family, not special members with extra sections.
- **Scope of the escapes.** Other divisors, other bases and base blow-ups are not screened. N5 gives the screen but no candidate.
- **Literature.** The CR1 repair is the audit's reading of 1512.09148. No author erratum was found or sought beyond the paper itself.
- **Not attempted:** 21A's opens O1 (singlet vacuum), O3 (compact resolution and shifted $G_4$) and O4 (flux-sensitive unification).
- **Judgment.** Route chances and the program recommendation are judgment. They inherit X20A's baseline and move only on the new evidence stated.
- **Genericity.** It was spot-checked on six members. The algebraic statements (characters, classes, $N_{nm}$, lift classification) are family-wide; the fixed-point counts and smoothness are certified per member.
