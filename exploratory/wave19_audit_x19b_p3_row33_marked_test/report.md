# Audit X19B · Track 19B, ℙ³ row (1,3,7,3): point-fibre obstruction and the row-43 a = 3 candidate

**Verdict: OBSTRUCTED CONFIRMED for row 33 and for the row-43 a = 3 candidate. Row 38 is now decided, also OBSTRUCTED.** All three verdicts rest on smooth members certified with this audit's own code at the prime 32003, while 19B used 32009. In each case an integral surface over a point where the two gauge stacks meet pairs non-integrally with $x=G_4+c_2/2$. The pairings were recomputed three independent ways and agree with 19B. A second witness on a new smooth member gives $x\cdot S'=1/4$. **Recommendation: KILL the ℙ³ $Y_{31}$ matter-parity backup within its audited scope, and add the point-fibre screen to Track 19A.** The orchestrator decides. A kill of the whole matter-parity line goes to the user.

Audited commit: `89ed22250c1cde7cbc779f22bea95f8b90be5031`, folder `exploratory/wave19_track19b_p3_row33_marked_test/`, authored by gpt-6.2-sol. Base `35f67a9`. This audit was written by claude-opus-5.5 at effort xhigh.

| Task | Verdict | Key numbers (exact) |
|---|---|---|
| (a) Row 33 | **OBSTRUCTED CONFIRMED** | Witness 44/44 smooth charts at 32003. $S=V(e_1,f_1)\cong\mathbb P^1\times\mathbb P^1$ in 8 linear prime charts. $G_4\cdot S=1/4$, $c_2\cdot S=-1$, $x\cdot S=-1/4$, $\langle 4x,S\rangle\equiv3\pmod 4$. Second witness $V(e_0,f_1)$: 44/44, $x\cdot S'=1/4$. Reference 44/44. Transport holds; hypotheses below. |
| (b) Row 43, $a=3$ | **OBSTRUCTED CONFIRMED** | $U^2=82/9$, $(G_4+3U)^2=84$, $N_{D3}'=2$. Tuned member 39/39 and X18B reference 39/39. $Z=V(a,b,e_1,f_1)$ in 4 linear prime charts. $x'\cdot Z=-1/4$, residue 3 mod 4. |
| (c) Row 38 | **OBSTRUCTED (decided)** | New tuned member (seed 38019) 44/44 at 32003. $V(e_1,f_1)$ in 8 linear prime charts. $G_4\cdot S=3/8$, $c_2\cdot S=-1$, $x\cdot S=-1/8$. |
| (d) Severity | 0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED_PASS / 1 OPEN | Per-claim table below. 19B's F2 and F5 are confirmed. F6's "row 38 CONDITIONAL" is superseded. |

## Certified results

Every number in this section is exact: rational arithmetic, Gröbner bases over $\mathbb Q$ or $\mathbb F_{32003}$, or integer evaluation. 19B code was neither imported nor copied. The ambient fan is rebuilt in `toricfan.py`. A test checks it against X18B's fan output (`x18b_fan_snapshot.json`, from `e83de7e`). The Chow ring is $\mathbb Q[D_\rho]/(I_{SR}+I_{\rm lin})$, computed with a Singular Gröbner basis and normalized so that every one of the 116 maximal cones has degree 1. This is the program's third independent intersection engine, after X18B's fixed-point method and 19B's cone reduction.

### A01 · VERIFIED_PASS

**19B F1: row-33 reference invariants.** These are recomputed from scratch.

- $c_1(Y)|_Y=0$, $\chi=864$, $G_4^2=6$, $N_{D3}=33$.
- $\operatorname{rank}L=10$. This equals the rank of the conditions and the upper bound from relations valid on $Y$: SR, linear, compensators restricting to 0, and $D_xD_s=0$ because $d_8\neq0$.
- Smith form $(1^5,3^3,48,144)$, discriminant 186624. $x$ has order 4 modulo $L$.
- $x^2=192$, $c_2^2=768$, $x\cdot c_2=378$.
- The six-family class $2G_4+c_2/2$ has order 1 (it lies in $L$), with $N_{D3}=24$.
- All nine chiral indices hit the targets. The solution does not depend on the reading of the $2_1$ class.

The printed flux (3.18)/(3.19) equals the solved flux in $L$ only with the X17A positive-singlet residual class (see A09). With the literal Table A.1 class it does not.

Because the restriction map onto $L_{\mathbb Q}$ has image of dimension exactly 10 with a nondegenerate Gram matrix, every ambient representative of $G_4$ that agrees in $L$ restricts to the same class in $H^4(Y,\mathbb Q)$. Consequently, pairings with surfaces contained in $Y$ do not depend on the representative.

The test is sharp. $V(e_0,f_0)$ needs $d_8=0$, so it lies in no member. On it, the solved and published representatives give $2$ and $-5/4$. On every surface that is realizable with $d_8\neq0$, they agree. [Intersections](row33_intersections.json)

### A02 · VERIFIED_PASS

**19B F2, geometry of the witness.** The witness member is seed 19033 (`inputs/witness33_19b.json`).

- It has the same $W_2$ and $W_3$ as the X18B seed-331 reference, and $d_8=15$, a nonzero constant.
- At $p=[0:0:1:-1]$, $W_2=W_3=d_6=d_7=0$ in exact integers. On the reference, $d_6(p)=29$.
- In the base chart $c=1$, $\det d(W_3,d_6,d_7)=6051$.

Smoothness is certified by this audit's `smooth.py` at the prime 32003:

- 44/44 charts are the unit ideal. These are all maximal cones avoiding the compensators $z,v$, and a cover test shows they contain $Y$.
- Unit linear pivots are eliminated first. The remaining equations together with all maximal Jacobian minors then generate $(1)$ by slimgb.
- No overlap guard is used, so each chart is checked on its whole affine space.
- The properness lift applies. The member is defined over $\mathbb Z$ and the ambient is smooth over $\mathbb Z$. The singular scheme of the family is closed, so its image in $\operatorname{Spec}\mathbb Z$ is closed. It therefore cannot contain the generic point without containing $(32003)$.

The surface $S=\{a=b=c+d=e_1=f_1=0\}$ is tested exactly over $\mathbb Q$ in every nonempty chart. There are 8 such charts. In each, the ideal has linear generators, is prime and has dimension 2, and it contains $Q_2$, $Q_3$ and $P$. So $S\subset Y$ is reduced and irreducible. The frozen reference does not contain $S$.

$S$ is the orbit closure of the cone $(e_1,f_1)$ in the fibre over $p$, whose star cycle is $(e_0,f_0,f_2,y)$. All self-intersections in the surface are 0, so $S\cong\mathbb P^1\times\mathbb P^1$. Its ambient class is $H^3E_1F_1$. [Witness certificate](certs/witness33_smooth_p32003.json) · [Surface charts](witness_geometry.json)

### A03 · VERIFIED_PASS

**19B F2, arithmetic.** Let $u=E_0|_S=F_2|_S$ and $w=F_0|_S=Y|_S$, so that $u^2=w^2=0$ and $\int_S uw=1$. Then $E_1|_S=-u$, $F_1|_S=-u-w$, $H|_S=X|_S=0$, $P|_S=w$ and $Q_2|_S=Q_3|_S=0$. The solved flux

$$
G_4=3H^2-6HE_1-HF_1+HF_2-\tfrac32HY+2E_1F_1+\tfrac32E_1Y+\tfrac14F_1Y+\tfrac14XY
$$

restricts to $\left(2-\tfrac32-\tfrac14+0\right)uw=\tfrac14uw$.

$G_4\cdot S=1/4$ is obtained three ways, all equal:

1. Gröbner integration of $G_4\cdot H^3E_1F_1$ in this audit's ring;
2. the toric orbit-surface restriction in `toricsurface.py`;
3. the published-vector representative.

$c_2\cdot S=-1$ is likewise obtained three ways: Gröbner, toric restriction, and the normal-bundle sequence $0\to N_{S/Y}\to N_{S/X}\to N_{Y/X}|_S\to0$. That sequence is exact because $Y$ is smooth along $S$. The excess structure of the two-dimensional fibre enters only through $N_{S/Y}$:

$$
c(TY)|_S=\frac{(1+2u)(1+2w)(1-u)(1-u-w)}{1+w}=1-uw,\qquad c(N_{S/Y})=1-2u-2w+3uw .
$$

Hence $S\cdot_Y S=3$ and $\chi(S)=4$. Wu's formula on the spin 8-manifold requires $S\cdot S\equiv c_2\cdot S\pmod 2$, and $3\equiv-1$ holds.

So $x\cdot S=-1/4$ and $\langle4x,S\rangle=-1\equiv3\pmod4$. $S$ is an algebraic surface, so $[S]$ is integral. Therefore $x\notin H^4(Y,\mathbb Z)/{\rm tors}$, and the flux fails quantization. Lean (`AuditPointFibre.lean`) checks the arithmetic of the truncated ring and the non-integrality. [Pairings](row33_intersections.json)

### A04 · VERIFIED_PASS

**19B F2, transport to the reference.** The argument holds under these hypotheses, each of which is checked here.

- **H1.** Both members are smooth complete intersections in the same smooth projective toric ambient $X$. The witness and the reference each pass 44/44 at 32003, with the properness lift.
- **H2.** They lie in one irreducible parameter space $B$. This is the affine space of $(d_1,\dots,d_{10})$ with $W_2,W_3$ fixed and the open condition $d_8\neq0$. The two members share $W_2$ and $W_3$ byte for byte.
- **H3.** The flux on every member of $B$ is the restriction of one fixed rational ambient polynomial. The solve uses only the ambient ring and relations valid for every $d_8\neq0$ member. Its solution is unique in $L$ (rank 10 = 10), and the printed vector equals it.

Smoothness is open in the proper family $\mathcal Y\subset X\times B\to B$. So the smooth locus $U$ is a nonempty Zariski-open subset of an irreducible variety, and it is connected in the classical topology.

Ehresmann's theorem makes $H^4(Y_b,\mathbb Z)$ a local system over $U$. $i_b^*\alpha$ is a flat section for every ambient class $\alpha$. In particular $G_4$ and $c_2(Y_b)=i_b^*[c(TX)/c(N)]_2$ are flat. Parallel transport $\gamma$ of $[S]$ along a path in $U$ is integral, and $\langle x_{\rm ref},\gamma\rangle=\langle x_{\rm wit},[S]\rangle=-1/4$.

The witness has a two-dimensional fibre over $p$ in its projection to $\mathbb P^3$, but this does not matter. Only the smooth proper family of fourfolds is used, never flatness of the elliptic fibration. On the reference, $\gamma$ need not be algebraic or of Hodge type. Quantization is a statement about integral cohomology, and Poincaré duality is unimodular on $H^4/{\rm tors}$.

The physical status of the non-flat witness vacuum is irrelevant to the conclusion about the reference. [Reference certificate](certs/reference33_smooth_p32003.json)

### A05 · VERIFIED_PASS

**Second route for row 33.** This audit built a new member (`second_witness33.json`).

- It starts from the X18B reference. Only $d_6,d_7,d_9,d_{10}$ are redrawn, with seed 1931, and each is forced to vanish at $p_2=[1:-1:0:0]\in W_2\cap W_3$.
- $W_2$, $W_3$ and $d_8$ are unchanged. A test confirms that no other coefficient differs.

It is smooth on 44/44 charts at 32003. $S'=V(e_0,f_1)$ over $p_2$ lies in 8 linear prime charts. Gröbner and the normal bundle give $G_4\cdot S'=-1/4$ and $c_2\cdot S'=1$, so $x\cdot S'=1/4$ and $\langle4x,S'\rangle=1$.

This is a different surface over a different point on a different smooth member, reached by the same transport. Row 33 is therefore obstructed with two independent integral witnesses. [Certificate](certs/second_witness33_smooth_p32003.json)

### A06 · VERIFIED_PASS

**19B F5: row 43, $a=3$.** The candidate matches X18B `e83de7e` (report, Cartan-compensated survivor), with $q=-1$:

$$
U=S_\perp+\tfrac q2T_{\ell-H/3},\qquad
x'=x+3U=x-3\pi_L(S)+3S-\tfrac32T_\ell+\tfrac12E_1H .
$$

Here $S=V(e_1,L_1,L_2,s)$ has ambient class $E_1H^2[s]$.

- Recomputed: $S^2=10$, $q=-1$, $\pi_L(S)^2=2/9$, $G_4\cdot S=2/3$, $c_2\cdot S=6$, $x\cdot S=11/3$ and $T_H^2=-6$.
- Hence $U^2=10-2/9-2/3=82/9$ and $(G_4+3U)^2=2+82=84$, using $G_4\cdot U=0$. With $\chi=1056$, $N_{D3}'=44-42=2$.
- Also $x'\cdot S=31$ and $G'\cdot S=28$, both matching X18B.

**The two members.**

- The tuned member passes 39/39 charts at 32003, as does the X18B reference.
- In the tuned member, $W_2,d_6,d_7$ vanish at $p'=[w:a:b:c]=[0:0:0:1]$.
- Both members contain the same line $\ell=V(L_1,L_2)$, on which $W_2$, $d_1$ and $d_5$ vanish. $p'$ is off $\ell$: $L(p')=(1,-2)$.
- $S_{43}$ lies in the tuned member, in 8 charts.

**The pairing with $Z$.** $Z=V(a,b,e_1,f_1)$ lies in 4 linear prime charts and gives $G_4\cdot Z=1/4$ and $c_2\cdot Z=-1$ (Gröbner and normal bundle). The other terms of $x'$ contribute nothing:

- $\pi_L(S)\cdot Z=0$, and $E_1H\cdot Z=0$ because $H|_Z=0$.
- $S$ and $T_\ell$ are supported over $\ell$ and $Z$ over $p'\notin\ell$, so their intersections with $Z$ are 0.

Hence $x'\cdot Z=-1/4$ and $\langle4x',Z\rangle\equiv3\pmod4$. The vertical part $x-3\pi_L(S)$ has order 4 modulo $L$.

**Transport** works as in A04, inside the linear family that keeps $W_2\supset\ell$ and $d_1|_\ell=d_5|_\ell=0$. In that family $S_{43}$ is a fixed cycle, so its class transports to itself. [Candidate data](row43_candidate.json)

### A07 · VERIFIED_PASS

**19B F3 and F4, integral controls, at class level in this audit's ring.** All marks are integral and equal 19B's:

| Cycle | $x$-mark |
|---|---|
| Graph $x$, first | 10 |
| Graph $x$, second | 1 |
| Graph $t$ (on the reference) | $-3$ |
| Split $x$-sheet: line + residual = total | $3+60=63$ |
| Split $y$-sheet: line + residual = total | $4+80=84$ |

**Base facts for the split locus on the reference**, at 32003:

- the line $V(c,d)$ lies in $W_3$ and in $g=d_6d_{10}-d_7d_9$;
- saturation removes it with exponent 1;
- the residual curve is smooth;
- $d_6=d_7=0$ has no zero on $W_2\cap W_3$.

The reducedness of each component and its containment in the fourfold were not re-derived; see Honest Open Limits. These controls cannot change any verdict. [Controls](controls33.json)

### A08 · MINOR

**19B F6: row 38 is decidable cheaply.** 19B left row 38 conditional on a smooth tuned member carrying the X17A graph mark. A point-fibre member is cheap to build (`row38.py`, seed 38019):

- $W_2=a+b+c+d$;
- a random quadric $W_3$ through $p=[0:0:1:-1]$;
- $d_6(p)=d_7(p)=0$.

It is smooth on 44/44 charts at 32003. $V(e_1,f_1)$ over $p$ lies in 8 linear prime charts, with $G_4\cdot S=3/8$ and $c_2\cdot S=-1$, so $x\cdot S=-1/8$.

Row 38 is then obstructed for its three-family divisor-product flux. That flux is the table vector, equal to the solved flux in $L$ (rank 11 = upper bound 11). The obstruction holds on every smooth member of the connected family with this $(W_2,W_3)$ deformation class, by the transport of A04 with $W_2,W_3$ allowed to vary: the full coefficient space is irreducible. This supersedes 19B's "CONDITIONAL" entry. [Row 38](row38_geometry.json) · [Certificate](certs/row38_tuned_smooth_p32003.json)

### A09 · MINOR

**Erratum-18 bookkeeping.** In $L$, the X17A positive-singlet residual $a\cdot c-y\cdot a-s\cdot c-t\cdot f_0$ differs from the literal Table A.1 class by exactly $kH^2$. The value of $k$ depends on the row:

| Row | (1,3,7,3) | (3,1,5,1) | (1,2,5,3) | (2,1,5,2) | (3,1,5,2) |
|---|---|---|---|---|---|
| $k$ | 3 | 3 | 3 | 4 | 6 |

On all five rows, the printed vector equals the solved flux with the residual class and differs from it with the literal class. Row 43 uses the corrected vector.

Erratum 18 states "4H²" without naming a row; the value 4 holds only on row (2,1,5,2). The difference does not affect any verdict, because the residual class is the one under which the printed vector equals the solved flux on every row. It should be recorded row by row. [Scope screen](scope_rows.json)

### A10 · VERIFIED_PASS

**Probe 4: hygiene of 19B, replayed from a clean clone detached at 89ed222.**

- Ancestry: `35f67a9` is an ancestor; `c3c4dca`, `a0a5f68` and `417c8be` are not.
- Folder: 31 files, byte-identical to 19B's mirror. No control characters and no banned token in any file or commit message.
- pytest: 10 passed, 0 failed, 0 skipped, 0 warnings, in 135 s.
- 19B's Lean checker: 4 theorems, 0 warnings, 0 sorry, axioms $\{\mathrm{propext},\mathrm{Quot.sound}\}$, 3 of 3 mutations rejected.
- `reproduce.py --light`: exit 0 with the clone unchanged.
- Full `reproduce.py`, which reruns every chart certificate under the load guard: exit 0 in 383 s. It regenerated the reference, witness, row-43 and graph-member chart certificates and the exact arithmetic, and left every file in the clone byte-identical. The six mutations were caught again after this run.
- Six serialized entries were mutated, each followed by a rerun of 19B's tests and a byte-for-byte restore: $G_4\cdot S$ and $c_2\cdot S$ in `science.json`, the row-43 pairing in `science.json`, $x$ and the row-43 pairing in `handoff.json`, and one witness coefficient. All six are caught.

  The rewrite reproduces 19B's formatting byte for byte, so each detection is by value. The `science.json` mutations fail in the recompute-and-compare fixture, the `handoff.json` mutations in the leaf-mutation test, and the coefficient mutation in `test_integral_surface`, which regenerates the seeded member and compares it. [Replay](replay19b.json) · [Full replay](replay19b_full.json)

## Numerical results (not certified)

The audit has no floating-point science. Three kinds of item are exact but are not certified obstructions:

- **Class-level marks on surfaces not exhibited in a smooth member.** In `scope_rows.json`, every Table 3.2 ℙ³ row has non-integral point-fibre marks. The $(e_1,f_1)$ mark is $-1/4$ on rows 33, 43 and 39 and $-1/8$ on rows 38 and 44, and other pairs add more. Rows 33, 43 and 38 are certified above. Rows 44 and 39 are already obstructed by X17A/19B graph marks, and their point-fibre marks stay at class level.
- **Class-level controls** (A07).
- **Run times and load**, recorded in `runlogs/` and the certificates. Each chart took 1.5–52 s, and a full fourfold certificate took 259–484 s at 1-minute load 17–58. The six certificates passed 44, 44, 44, 44, 39 and 39 charts.

## Severity tally per 19B claim

| 19B claim | 19B label | Audit verdict | Basis |
|---|---|---|---|
| F1 reference rebuild | VERIFIED_PASS | VERIFIED_PASS | A01, A04 (reference 44/44 at 32003) |
| F2 row-33 point-fibre witness | CRITICAL | VERIFIED_PASS (claim confirmed) | A02, A03, A04, A05 |
| F3 split components | VERIFIED_PASS | VERIFIED_PASS at class level | A07 |
| F4 fibral, section and graph controls | VERIFIED_PASS | VERIFIED_PASS at class level | A07 |
| F5 row 43, $a=3$ | CRITICAL | VERIFIED_PASS (claim confirmed) | A06 |
| F6 Table 3.2 status | MAJOR | MINOR correction: row 38 now decided | A08 |
| F7 open limits | OPEN | OPEN (agreed, extended) | A11 |

**Audit tally: 0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED_PASS / 1 OPEN.**

**Recommendation (d): KILL the ℙ³ $Y_{31}$ matter-parity backup within its audited scope.** Every tabulated ℙ³ row of 1807.01320 Table 3.2 is now obstructed for its three-family divisor-product flux in the tested resolved phase, including row 38. With erratum 22 for the hit bases, that retires the $Y_{31}$ sub-construction within scope. Killing the whole matter-parity line is outside this audit and goes to the user.

**Track 19A: add the point-fibre screen (S3′).** For each candidate fibration:

1. Wherever the gauge-divisor stacks meet at points of the base, list the toric orbit surfaces $V(e_i,f_j)$ in the fibre over such a point.
2. Record the coefficients that must vanish there (`needed_d`).
3. Compute the class-level marks $G_4\cdot S$ and $c_2\cdot S$ by restriction to the toric surface, which takes seconds.
4. For any non-integral mark, build one smooth tuned member in the same connected family. This is a codimension-$\le$ (number of needed coefficients − 1) tuning, and certifying it takes one chart run.

Here the mechanism is generic. On all five rows the stacks meet along curves, and two to five coefficient conditions per point suffice. It catches obstructions invisible to divisor-product pairings on the generic member: X18B found all 22 class pairings on row 33 integral.

## Definition-of-Done gates

- **No gate passes.**
- **Gate 1 (a UV vacuum candidate):** narrowed. The ℙ³ backup is excluded within scope, including row 38.
- **Gate 2 (derived Standard Model phenomenology):** narrowed. No tabulated ℙ³ three-family divisor-product flux survives quantization.
- **19A:** gains the S3′ screen above.

## Reproduction

Run from this folder, local CPU only.

~~~sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py                      # exact algebra, Lean, handoff (minutes)
python3 reproduce.py --charts             # plus the six chart certificates (about 30 min idle)
python3 reproduce.py --replay CLONE --full  # plus the 19B replay from a clean clone at 89ed222
uv run --isolated --no-project --with pytest python -m pytest -p no:cacheprovider -W error -v
~~~

Every step runs through `guard.sh` (load ≤ 24; passagemath-singular 10.8.15, sympy 1.14.0 through uv). The inputs are four byte-copied member files with sha256 in `inputs/PROVENANCE.tsv`. Methodological choices are in `decisions.tsv`. A run of `python3 reproduce.py` without flags regenerated every result file byte-identically, including `audit_handoff.json` and `lean_check.json`, in 45 s at load about 17.

Lean 4.36.0 with pure `Init` (`AuditPointFibre.lean`, 13 theorems) covers the following and nothing else:

- integer arithmetic in $\mathbb Z[u,w]/(u^2,w^2)$, namely $c(TY)|_S=1-uw$ and $c(N_{S/Y})=1-2u-2w+3uw$;
- the restriction $4G_4|_S=uw$, the Wu parity and the non-integrality statements $4k\neq-1$, $4k\neq1$ and $8k\neq-1$;
- the row-43 norms $9U^2=82$, $G'^2=84$ and $N_{D3}'=2$, and $4x'\cdot Z=-1$;
- the row-33 discriminant.

The geometric inputs come from the exact computations above. There are 0 warnings, 0 sorry and no `native_decide`. The axioms are $\subseteq\{\mathrm{propext},\mathrm{Quot.sound}\}$. Five live mutations are rejected (`lean_check.json`).

Remote spend was USD 0. Nothing was pushed and no PR was opened.

## Honest Open Limits

### A11 · OPEN

- **Scope of the obstruction.** It concerns the fixed three-family divisor-product flux, in the tested resolved phase of the first top, over ℙ³, and on the connected smooth family of each row.
  - Other resolution chambers (flops) are open. So are other tops and bases.
  - Fluxes outside the divisor-product span $L$ are open. In particular, Hodge classes that exist only on Noether–Lefschetz loci could in principle cancel the $1/4$, as X18B's $S_\perp$ escape and the row-43 $a=3$ compensation tried to do on row 43. Such fluxes would need the tuned locus, where the elliptic fibration is non-flat. No row-33 or row-38 analogue of the $a=3$ scan was run.
- **Not re-derived.** This audit did not re-derive:
  - 19B's claim that $S$ is a reduced component of the tuned split $g_{3_2,x}$ ideal (irrelevant to the obstruction);
  - the reducedness of 19B's split and graph components;
  - the certification of 19B's graph member.

  Its controls are class-level only.
- **Transport.** The transport argument (A04, A06, A08) is mathematical. It is not formalized in Lean, and the Lean covers only arithmetic.
- **Smoothness certificates.** Each uses one prime per member, 32003. The argument via properness over $\operatorname{Spec}\mathbb Z$ is rigorous. A second prime would only add redundancy.
- **Rows 44 and 39.** Their point-fibre marks are class-level here. Their obstructed status rests on X17A/19B graph marks, which were not re-audited.
- **The generic-mechanism claim for 19A** is an inference from five rows of one model family. It is a screen to run, not a theorem.
