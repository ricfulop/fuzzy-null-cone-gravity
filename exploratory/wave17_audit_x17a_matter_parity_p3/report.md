# Audit X17A: shifted flux quantization on the matter-parity row (2, 1, 5, 2)

**Verdict: C1 CONFIRMED.** In 17A's phase $Y_{31}$ and in every toric phase of its fan, the three-family vertical flux of row (2, 1, 5, 2) fails $G_4+c_2/2\in H^4(Y,\mathbb Z)$ for every family number: the integral surface $C$ has $G_4\cdot C=0$, $c_2\cdot C=1$ and $(G_4+c_2/2)\cdot C=1/2$. The mechanism is row-specific:

- It also obstructs row (3, 1, 5, 2), certified on an explicit smooth tuned member.
- It obstructs row (1, 2, 5, 3), conditional on a smooth tuned member existing.
- Rows (3, 1, 5, 1) and (1, 3, 7, 3) survive both graph-surface tests and stay OPEN.

Audited object: Track 17A, commit `25897e0b2ca6445727f8b26c80a321ac2c5ed3f4`, folder `exploratory/wave17_track17a_matter_parity_p3/`. Primary source: arXiv:1807.01320 (v2). This folder never imports 17A code. 17A's handoff is read as data (`inputs/p3_geometry_handoff_17A.json`, sha256 `182025b2…e02e1`). 17A's test suite runs only as a subprocess in a throwaway clone.

## Verdicts by task

| Task | Verdict | Key numbers |
|---|---|---|
| 1. C1 (decisive) | **CONFIRMED** (CRITICAL stands) | $G\cdot C=0$, $c_2\cdot C=1$, $x\cdot C=1/2$, $C^2=5$, $C_{\rm vert}^2=-1/2$, $C_\perp^2=11/2$, $C\cong\mathrm{Bl}_1\mathbb P^2$ |
| 2a. Remainder | rC⊥ and graph-span remainders **CERTIFIED closed**; general remainder **OPEN** with an exact test | $N_{D3}=44-(2k+1)^2/44\notin\mathbb Z$; $\operatorname{ord}(x)=24\nmid\operatorname{lcm}(4,8)$ |
| 2b. Phase scope | Toric phases **CERTIFIED** (C untouched); non-toric chambers **OPEN** | 50 circuits, 6 fibration-preserving two-sided, all avoid C |
| 2c. Literature | 1807.01320 never tested quantization (§3.5); its abstract and conclusion overclaim | — |
| 3. Other rows | **Row-specific.** Obstructed: 44 and 39 (certified instances), 38 (conditional). Surviving: 43, 33 | $c_2\cdot C\equiv s_7(s_9+n_3)\bmod 2$ on all five rows |
| 4. Other claims | M1 CONFIRMED, M2 CONFIRMED (regraded MINOR), V5 VERIFIED_PASS, m1 CONFIRMED, V6 arithmetic VERIFIED_PASS; its gap is a structural MAJOR for DoD gate C4 on every $\mathbb P^3$ row | see §4 |
| 5. Hygiene | 17A suite green from a clean checkout; 4/4 JSON mutations caught; mirror byte-identical; ancestry clean | 11 passed, 0 failed, 0 skipped; each mutation gives 1 failed |

## 1. C1, the decisive claim: CONFIRMED

**VERIFIED_PASS C1-a (certified, exact over ℚ).** $C=V(Q,p_0,x,\,yf_1f_2-s\ell)$ lies in $Y$ and is an irreducible smooth surface, and $Y$ is smooth along it. [`c_charts.py`](c_charts.py) reads 17A's integer coefficient table as data. It confirms the tuned identities $d_9=-d_8\ell-wm+p_0L_9$ and $d_{10}=\ell m+p_0L_{10}$. Then, on every one of the 39 maximal cones without $z$, with $J=(Q,p_0,x,g)$ over $\mathbb Q$, it checks:

- $P\in J$;
- $J$ is prime of dimension 2 (or $J=(1)$);
- $J$ plus the $4\times4$ Jacobian minors is $(1)$, so $C$ is smooth;
- $J$ plus the $2\times2$ minors of $\mathrm{Jac}(Q,P)$ is $(1)$, so $Y$ is smooth along $C$.

$C$ meets 11 charts and all checks pass. These charts cover $Y$: the SR generators $e_0z$ and $e_1z$ make $Q=e_0e_1\neq0$ on $z=0$.

Inside $C$, $\{f_1=0\}$ is one reduced irreducible curve over the single base point $p=(0:1:-2:1)$, and $\{f_0=0\}$ is one line. Adjunction from ambient Chern classes gives $\chi_{\rm top}(C)=4$, $K_C^2=8$ and $\chi(\mathcal O_C)=1$. So $C$ is the plane blown up at one point, as 17A states.

**VERIFIED_PASS C1-b (certified, exact).** The pairings were recomputed in an independent seven-dimensional ambient ([`engine.py`](engine.py)). It lifts both gauge divisors, $Q_2=e_0e_1-z_2W_2$ and $Q_3=f_0f_1f_2-z_3W_3$, and uses a Gröbner Chow ring in place of 17A's six-dimensional fixed-point localisation. The class $[C]=Q_2Q_3H[x]([y]+F_1+F_2)$ gives:

- $c_2\cdot C=1$ and $G\cdot C=0$;
- $C\cdot C=5$, from $c_2(N_{C/Y})=Hx+Hg+xg-P(H+x+g)+P^2$;
- $C_{\rm vert}^2=-1/2$ and $C_\perp^2=11/2$.

Every 17A geometry number also reproduces: χ = 1086, $c_2^2=842$, Todd $3c_2^2-\chi=1440$, rank $L=11$, Smith $(1,1,1,1,1,1,2,2,2,288,288)$, $|\mathrm{disc}|=663552$.

On the flux side, the 15 conditions (six $G\cdot H\cdot D=0$ plus nine target indices) have a unique solution equal to Table 3.2 once M1 is applied. It has $G^2=5/2$, $N_{D3}=44$, $x^2=207$, and $x$ has order 24 in $(L\otimes\mathbb Q)/L$.

**VERIFIED_PASS C1-c (certified identity).** As a second route to $c_2\cdot C$, the formula $c_2(Y)\cdot S=\chi_{\rm top}(S)-K_S^2+S\cdot S$ for a surface in a Calabi–Yau fourfold gives $4-8+5=1$. That matches the Chow pairing. Wu's formula ($c_2\equiv w_4$ is characteristic) requires $c_2\cdot C\equiv C^2\pmod 2$, and $1\equiv5$ holds. The pure-Python verifier ([`verify.py`](verify.py)) recomputes every pairing from exported integer data with its own Smith and Hermite code. The Lean certificate ([`Audit.lean`](Audit.lean)) checks $G\cdot C=0$, $c_2\cdot C=1$ and the oddness of $2x\cdot C$.

**VERIFIED_PASS C1-d (modular, lifts by properness).** 17A's smoothness certificate used the tuned $d_9$ and $d_{10}$, because `charts.py` imports `section_terms()`, which builds them from the tuning formula. Its method is a mod-$p$ unit-ideal test at 32003 and 1000003, with linear elimination of $Q$ and a forced-zero overlap trick. I reproduced it on all 39 charts at the new prime 65521 using the plain full ideal $(Q,P,\text{all }2\times2\text{ minors})$ ([`smooth_subset.py`](smooth_subset.py)): every chart gives the unit ideal. The ambient is proper over $\mathbb Z$ and the equations are integral, so the empty singular scheme mod $p$ implies $Y_{\mathbb Q}$ is smooth.

**VERIFIED_PASS C1-e (uniqueness).** No integral vertical $v$ changes the result while keeping all indices. The 15 linear conditions have rank 11 = rank $L$ and fix $G$ uniquely in $L\otimes\mathbb Q$, so any vertical $v$ keeping them is zero. The transversal fluxes with zero exotic indices form a one-dimensional family line $G_n=(n/3)G$. On it $G_n\cdot C=0$, so $x_n\cdot C=1/2$ for every $n$. There is therefore no family number on the vertical line.

$C_{\rm vert}\notin\operatorname{span}\{H\cdot D\}$ (rank 6 versus 7). So $G\cdot C=0$ is not a transversality identity: it is specific to the target spectrum.

**VERIFIED_PASS C1-f (transport).** 17A's transport argument is valid. The pair of stacks is fixed, and the coefficient space is an irreducible affine space. Its smooth locus is Zariski-open and nonempty (certified above), hence connected. The family is proper and smooth over that locus, so Ehresmann makes $H^4(Y_t,\mathbb Z)$ a local system. Divisor classes and $c_2$ are flat sections, and $G$ is a fixed polynomial in them. The integral class $[C]$ transports to an integral class $[C_t]$, which need not stay algebraic. $x\cdot[C_t]=1/2$ is a topological statement, so it holds on every smooth member.

**CRITICAL (confirmed).** Row (2, 1, 5, 2), with the 17A flux in phase $Y_{31}$, violates the shifted quantization condition. The three-family vertical flux of 1807.01320 Table 3.2 on this row is not a consistent background.

## 2. Remainder, phases, literature

**VERIFIED_PASS R-1 (certified).** A remainder along $C_\perp$ alone fails. Integrality on $C$ needs $1/2+r\cdot11/2\in\mathbb Z$, so $r=(2k+1)/11$. Then $N_{D3}=44-r^2C_\perp^2/2=44-(2k+1)^2/44$, which is never an integer because $(2k+1)^2$ is odd. The verifier scan finds no admissible $r$, and Lean proves $(2k+1)^2\not\equiv0\pmod{44}$.

**VERIFIED_PASS R-2 (certified).** Remainders from the graph-surface families also fail. On every obstructed row, $x\notin L+\mathbb Z C_{\rm vert}+\mathbb Z C_{y,\rm vert}$, by finite search over the cyclic orders. The orders of $(x, C_{\rm vert}, C_{y,\rm vert})$ modulo $L$ are $(24,4,8)$ on row 44, $(24,4,4)$ on row 39 and $(24,6,3)$ on row 38. 24 does not divide the lcm in any case, so the order-3 part of $x$ is unreachable. Graph surfaces over base surfaces of higher degree give $d\,C_{\rm vert}$ and add nothing.

**OPEN R-3 (exact test).** The general remainder is undecided. The vertical part of any admissible flux is fixed at $G$ by the indices and transversality, so a remainder $R\perp L$ can rescue the row only as follows. There must be an integral Hodge class $D\in H^4(Y,\mathbb Z)\cap H^{2,2}$ with $D_{\rm vert}=x$ and $R=D_\perp\neq0$ primitive, such that $R^2$ is even and $0<R^2\le88$; then $N_{D3}=44-R^2/2$.

Integrality on $C$ forces $R\cdot C_\perp\in\tfrac12+\mathbb Z$. This is the same test 17A states as O4, sharpened by the tadpole and parity bounds. Without an integral basis of $H^4(Y,\mathbb Z)$ it cannot be decided.

**VERIFIED_PASS P-1 (certified, toric phases).** [`flop_circuits.py`](flop_circuits.py) lists all 50 circuits of 17A's 13 rays. Six are two-sided and preserve the fibration over $\mathbb P^3$:

- $\{e_0,f_2\}|\{e_1,f_1\}$;
- $\{f_0,t\}|\{f_2,s\}$;
- $\{f_0,y\}|\{f_2,x\}$;
- $\{e_0,f_2,s\}|\{e_1,f_0\}$;
- $\{e_1,f_0,y\}|\{e_0,f_2\}$;
- $\{e_1,f_0,z\}|\{f_2,s\}$.

Each side of each circuit either contains a coordinate that is a unit on $C$ ($t,e_1,f_2$ through SR $xt, xe_1, xf_2$ with $x|_C=0$, and $z$) or contains the original SR pair $f_0y$. So no bistellar flip's exceptional locus $V(Z_\pm)$ meets $C$, and every toric phase keeps a neighbourhood of $C$ unchanged.

In such a phase $c_2'\cdot C=1$ and $C'^2=5$, because both are local. If the transported flux agrees with $G$ away from the flop locus, then $G'\cdot C=G\cdot C=0$. That is the standard physical transport, with any correction supported on the exceptional locus. The remaining 10 two-sided circuits would put $a,b,c$ and an $f$-ray in one cone, so they break the fibration and are not resolutions of this model.

**OPEN P-2 (non-toric chambers, with an identified risk).** On $f_1=0$:

$$P|_{f_1=0}=ts\big[x(d_6y+d_7sf_0)+te_1f_2(d_9y+d_{10}sf_0)\big],$$

which splits over the $3_2$ curve $d_6d_{10}-d_7d_9=0$ into $(d_6y+d_7sf_0)(x+\lambda te_1f_2)$. At $p$, $d_9=d_{10}=0$ while $(d_6,d_7)(p)=(243,-67)\neq0$. So $\lambda=0$, and the curve $E=\{f_1=x=0\}\subset C$ is exactly the split $3_2$ component over $p$.

A non-toric chamber that flops this family modifies $C$, contracting $E$ so that $C'\cong\mathbb P^2$. Blowing up and down ($\hat C\cong C$, $\pi^*C=\hat C+mF_E$, $F_E\cong\mathbb P^1\times\mathbb P^1$ with normal $\mathcal O\oplus\mathcal O(-1,-1)$, $F_E^2=0$) gives $C'^2=C^2-2m\,\hat C\cdot F_E\equiv C^2$. So **$c_2$ parity is preserved** (inference, assuming a standard $(-1,-1)$ family flop).

The transported flux may still shift by a class supported on the exceptional divisor, whose pairing with $\hat C$ is not computed. Phase independence of the obstruction is therefore expected but not proven. The exact test: construct that chamber, by the small resolution of $x+\lambda te_1f_2$ over the $3_2$ curve, and recompute $G'\cdot C'$ with the indices fixed.

**Literature (L-1).**

- **MAJOR (1807.01320, the paper).**
  - §3.5 says verifying (3.24) "is extremely challenging, and we will not attempt it here". The paper's only checks are $(G+c_2/2)\cdot D_1\cdot D_2\in\mathbb Z$ (3.26) on toric divisor products, integral tadpoles, and two discrete-anomaly pairings.
  - The abstract nevertheless says the backgrounds are "shown to be fully compatible with the quantization condition", and §5 says "the $G_4$-flux is properly quantized". C1 shows that this overclaims for row 44, and the audit extends that to rows 39 and 38.
  - §3.4 also says the fibrations were not built explicitly.
- **Context.**
  - Lin–Mayrhofer–Till–Weigand (1508.00162, §5.1) say a full check on bisection fibrations "requires finding an integral basis of $H_4(M_4)$, which we do not attempt". They test only matter surfaces.
  - Jefferson–Taylor–Turner (2108.07810, §2.5 and §2.8) restrict to vertical fluxes, note that the vertical lattice is not unimodular, and leave non-vertical quantization open.
  - Collinucci–Savelli (1011.6388) prove $c_2$ even only for smooth Weierstrass models, and locate odd pairings near resolved 7-brane loci. That is consistent with $C$ containing the exceptional curve $E$ over $W_3$.
  - Braun–Collinucci–Valandro (1107.5337) build algebraic cycles $\sigma_\rho$ (a section over a base divisor on a tuned locus). $C$ is the bisection analogue of that construction.
- **Not found.** No later work found here checks $G_4+c_2/2$ against non-vertical algebraic surfaces in $\mathbb Z_2$ matter-parity models. C1 appears to be the first such test.

## 3. Other Table 3.2 rows: row-specific

| Row $(n_2,n_3,s_7,s_9)$ | $N_{D3}$ | χ | Smith of $L$ | $x$ order | $C$: $c_2\cdot C$, $C^2$, $x\cdot C$ | $C_y$: $x\cdot C_y$ | Status |
|---|---|---|---|---|---|---|---|
| (2, 1, 5, 2) | 44 | 1086 | (1⁶, 2³, 288²) | 24 | 1, 5, 1/2 | 13/2 | **obstructed** |
| (3, 1, 5, 2) | 39 | 966 | (1⁶, 2², 6, 96, 288) | 24 | 1, 5, 1/2 | 11 | **obstructed** |
| (1, 2, 5, 3) | 38 | 942 | (1⁴, 2², 6³, 24, 72) | 24 | 7, 9, 7/2 | 7 | **obstructed** |
| (3, 1, 5, 1) | 43 | 1056 | (1⁶, 3², 144²) | 12 | −4, 0, −2 | 7 | survives (OPEN) |
| (1, 3, 7, 3) | 33 | 864 | (1⁵, 3³, 48, 144) | 4 | 20, 8, 10 | 15 | survives (OPEN) |

On every row:

- the flux is unique and transversal and hits (3.20);
- $G\cdot C=G\cdot C_y=0$;
- $L$ is even, $c_2$ is even on $L$, and $x$ pairs integrally on $L$;
- adjunction holds with $C\cong\mathrm{Bl}_{n_3(s_7-4)}\mathbb P^2$.

The obstruction is therefore $c_2\cdot C$ odd, and on all five rows $c_2\cdot C\equiv s_7(s_9+n_3)\pmod 2$. This is a fit on five rows, not a derivation (Lean `parity_formula_all`).

**What the row extension rests on.** The pairings in the table are Chow-ring numbers of the class $Q_2Q_3H[x]([y]+F_1+F_2)$ in each row's generic ambient. They bind a row only if the graph tuning $d_9=-d_8\ell-wm+p_0L_9$, $d_{10}=\ell m+p_0L_{10}$ admits a smooth member in which $C$ is an irreducible surface. Then transport carries $x\cdot C=1/2$ to every smooth member, as in C1-f.

- **Row 44** is certified (C1-a, C1-d).
- **Row 39** is certified on an explicit member ([`ambient_twist.py`](ambient_twist.py) and [`row_instance.py`](row_instance.py), seed 1; [`row_instance_3_1_5_2.json`](row_instance_3_1_5_2.json)). Only the twist ray changes, to $c=(-1,-1,-1,-n_2,4-s_9,4-s_7)=(-1,-1,-1,-3,2,-1)$. Checks:
  - The fan is unimodular, closed and complete: 200 generic vectors each lie in exactly one cone.
  - $Q$ and all 144 monomials of $P$ are homogeneous in $\mathrm{Cl}(X)$; 17A's original ray fails this test, as a negative control.
  - The graph tuning holds identically, checked in pure Python.
  - The ℚ chart certificate passes on all 11 charts meeting $C$: $P\in J$, prime, dimension 2, $C$ smooth, $Y$ smooth along $C$.
  - $\{f_1=0\}\subset C$ is one curve over $p=(0:1:-2:1)$.
  - The full-minor test at 65521 gives the unit ideal on all 39 $z$-free charts.
  - In this twisted six-dimensional fan itself ([`six_d_pairings.py`](six_d_pairings.py)), the Chow ring gives the following, matching the seven-dimensional values:
    - χ = 966 and $c_2^2=802$ (Todd: $3\cdot802-966=1440$);
    - $c_2\cdot C=1$ and $C^2=5$;
    - $\chi_{\rm top}(C)=4$ and $K_C^2=8$.

    The same run on row 44 returns 17A's χ = 1086, $c_2^2=842$, $c_2\cdot C=1$ and $C^2=5$. $G\cdot C=0$ on row 39 comes from the seven-dimensional flux.
- **Row 38** has a quadric $W_3$, outside 17A's toric-plane ambient. No tuned instance was built, so its obstruction is conditional on a smooth tuned member existing.

**Structural or row-specific?** It is row-specific: three of five rows are obstructed. The mechanism is generic, though. The graph of the bisection over a base surface, on the tuned locus where the bisection's quadratic factors, is the bisection analogue of BCV's $\sigma_\rho$. Any row where such a surface has odd $C^2$ and flux pairing in $\mathbb Z$ is obstructed.

**MINOR (new, paper erratum on row 43).** On row (3, 1, 5, 1) the printed Table 3.2 vector $(0,-5/12,-1/12,-2/3,1/12,-1/2)$ does not reproduce (3.20) in the (3.19) basis, even with M1 applied. The basis has rank 5 there because $d_8$ is constant. The unique target flux has (3.19) coordinates $(1/24,1/3,-1/24,-2/3,1/24,0)$, with $G^2=2$ and $N_{D3}=43$. Any Wave 18 use of this row must start from the corrected flux.

**Surviving rows and family numbers (numerical, exact).** Both surviving rows pass both graph tests, but $x\notin L$, so integrality depends on the unknown saturation $L_{\rm sat}/L$. Orders of $x_n=(n/3)G+c_2/2$ modulo $L$ for $n=1,\dots,6$ are $(36,9,12,18,36,3)$ on row 43 and $(12,3,4,6,12,1)$ on row 33. On row 33 the six-family point $n=6$ has $x_6\in L$ with $N_{D3}=24$, but three families ($n=3$) leave order 4.

## 4. Other 17A claims

- **M1, CONFIRMED (MAJOR erratum in the paper).**
  - The literal Table A.1 class of $S_{1(1,+)}$ gives $S\cdot H\cdot x=-8$ and $S\cdot H\cdot y=51$; 17A's residual gives 0 and 59.
  - The literal class equals 17A's class minus $4H^2$.
  - With the literal class the paper's flux fails transversality ($G\cdot H\cdot x=G\cdot H\cdot y=-1/6$) and has $G\cdot C=-1/12$.
  - The $2_1$ entry with a single $-W_2X$ equals 17A's residual exactly. The alternative reading with $-2W_2X$ is wrong.
- **M2, CONFIRMED, regraded MAJOR → MINOR.** $G\cdot t\cdot D=(0,3,0,0,0,-3)$ is $-3$ times the degree row $(0,-1,0,0,0,1)$ of the ruling $e_1=f_0=t=0$ over $W_2\cap W_3\cap\{d_1=0\}$, on $(H,t,y,E_1,F_1,F_2)$. So $J\wedge G=0$ forces zero area on an effective fibral curve, and primitivity fails in the interior of this phase's Kähler cone (Lean `primitivity_forces_zero_area`). This is expected for chiral fluxes in the 3D Coulomb branch. The F-theory limit, with fibral areas going to zero, is unaffected, as 17A itself notes. It is not a defect of the construction.
- **V5, VERIFIED_PASS.** Charges were recomputed from $S\cdot H\cdot D$ ([`verify.py`](verify.py) `matter_charges`, `root_data`). The root curves $(H\cdot F_i)\cdot H$ reproduce the $SU(3)\times SU(2)$ Cartan matrix exactly on all five rows, and $x\cdot C_{F_1}=1$ is odd. So the unique root-invariant integral $\mathbb Z_2$ divisor (mod 2) is $D_{\mathbb Z_2}=x+F_2$, up to $E_1$, which is the $SU(2)$ centre. On row 44 the U(1) charges match Table 3.1 for all nine surfaces ($2_2$ appears as its conjugate weight). The $\mathbb Z_2$-odd states are $2_1,3_1,3_3,(\mathbf3,\mathbf2),\mathbf1_{-}$ and the even ones $2_2,3_2,3_4,\mathbf1_{+}$, matching every printed sign; this holds on all five rows. Base degrees on row 44 are $(\mathbf3,\mathbf2):2$, $3_1:3$, $3_2:6$, $3_3:11$, $3_4:9$, $2_1:22$, $2_2:28$, $\mathbf1_-:49$, $\mathbf1_+:59$. The forbidden $LQd^c$, $LLe^c$ and $u^cd^cd^c$ are products of three odd fields. $h^{0,q}=(1,0,0)$ for a plane and a quadric in $\mathbb P^3$ is standard.
- **m1, CONFIRMED (MINOR erratum in the paper).** Table 3.1 prints $3_1$ as $\bar d$ with $Y=-2/3$ and $3_3$ as $\bar u$ with $Y=+1/3$; the hypercharges swap the names. Point counts check: up Yukawa $2\cdot1\cdot\deg d_1=2\cdot1\cdot3=6$ and down $2\cdot1\cdot\deg g_{33}=2\cdot1\cdot11=22$, with $\deg d_3=3$ and $\deg d_6=4$.
- **V6, VERIFIED_PASS (arithmetic); new MAJOR for DoD gate C4 (structural on $\mathbb P^3$).** It does not bear on claim C1.
  - With $J=jH$, $\tau(W)=\tfrac12 j^2\deg W$, so $\alpha_2^{-1}/\alpha_3^{-1}=n_2/n_3$ at tree level for every Kähler class. It is topological because $h^{1,1}(\mathbb P^3)=1$.
  - The required relative threshold is $(1-n_2/n_3)\,\alpha_3^{-1}$. That is 100% of $\alpha_3^{-1}$ on row 44 (−24 to −26), 200% on rows 43 and 39, 50% on row 38 and 67% on row 33.
  - No Table 3.2 row has $n_2=n_3$, so tree-level unification fails on every $\mathbb P^3$ row.
  - **Not within known threshold ranges.** In F-theory GUTs the string-scale splitting that a Higgs-triplet threshold can absorb is below one unit around $\alpha_X^{-1}\simeq24$ (Blumenhagen, 0812.0248, Fig. 3 and eq. (14)). The $\mathbb P^3$ rows need about 24 units (ratio 2) or 48 (ratio 3), so the gap is at least 25 times larger.
  - Matching at a lower scale is no escape. With $h^{1,1}(\mathbb P^3)=1$ there is no volume hierarchy, so $M_s$ cannot drop far below $M_{\rm Pl}$ while $\tau(W_3)\sim20$ (inference).
  - The gap is therefore fatal for gate C4 on $\mathbb P^3$ unless non-perturbative corrections comparable to the tree couplings exist. It is separate from flux consistency (O3).
- **V3, VERIFIED_PASS (partial).** $h^{1,1}=6$ (six independent restricted divisors, rank 6 on $L$). χ = 1086 gives $h^{3,1}-h^{2,1}=167$, and then $h^{2,2}=44+4h^{1,1}-2h^{2,1}+4h^{3,1}=736$. $h^{2,1}=0$ was not recomputed independently.
- **MINOR (new, 17A hygiene).** No 17A test checks $C\subset Y$ independently. `section_terms()` builds the tuning by construction, and `charts.py` certifies smoothness of $Y$, not $P\in J$. The audit's chart certificate closes this gap.

## 5. Hygiene of 17A

- **Clean checkout.** 17A ran from a clean local clone detached at `25897e0`. It was a `--shared` clone in the scratchpad, never merged, and its code was never imported here. 17A's own `python3 -m pytest -p no:cacheprovider -W error` gave 11 passed, 0 failed, 0 skipped, in about 40 s. That includes its Lean replay (6 theorems, axioms `[propext]`, 4 live mutations rejected).
- **Mutations.** Four JSON mutations were made, each restored byte-for-byte:
  1. `obstruction.c2_pairing` 1 → 3;
  2. the tuned $d_9$ coefficient $-31\to-30$;
  3. the tuned $d_{10}$ coefficient $46\to47$;
  4. `flux.x_squared` 207 → 208.

  All four are caught ([`rerun_17a.json`](rerun_17a.json)).
- **Ancestry.** 35f67a9 is an ancestor of 25897e0, and c3c4dca, a0a5f68 and 417c8be are not. 17A changes only its own folder (19 files).
- **Mirror.** 17A's mirror is byte-identical to its commit folder (`diff -r` returns 0, 19 files), with no control characters and no banned token.

## 6. Severity tally per 17A claim

| 17A claim | 17A label | Audit result | Audit severity |
|---|---|---|---|
| V1–V3 geometry (charts, χ, Hodge, $c_2^2$, $L$, Smith, disc) | VERIFIED_PASS | reproduced independently; $h^{2,1}$ not rechecked | VERIFIED_PASS |
| V4 flux | VERIFIED_PASS | unique flux reproduced; $G^2=5/2$, $N_{D3}=44$ | VERIFIED_PASS |
| M1 $S_{1(1,+)}$ residual | MAJOR | confirmed: literal = 17A − $4H^2$ | MAJOR (paper erratum) |
| M2 interior primitivity | MAJOR | numbers confirmed | MINOR (expected Coulomb-branch effect) |
| **C1 obstruction** | **CRITICAL** | **CONFIRMED** (4 routes) | **CRITICAL** |
| V5 parity | VERIFIED_PASS | charges recomputed | VERIFIED_PASS |
| m1 triplet names, 6 / 22 points | MINOR | confirmed | MINOR |
| V6 τ* = 2, ratio 2, gap | VERIFIED_PASS | arithmetic confirmed; gap topological on $\mathbb P^3$ and at least 25 times the absorbable threshold | VERIFIED_PASS (arithmetic) + MAJOR for gate C4 |
| V7 handoffs, Lean | VERIFIED_PASS | suite green, mutations caught; containment untested | VERIFIED_PASS + MINOR |
| O1–O4 | OPEN | O4 sharpened (R-3); toric phases closed (P-1); non-toric open (P-2) | OPEN |

New audit findings:

- CRITICAL extension: the obstruction also covers row 39 (certified smooth tuned member) and row 38 (conditional on a smooth tuned member).
- MAJOR: the abstract of 1807.01320 overclaims.
- MAJOR (gate C4): tree-level non-unification $\alpha_2^{-1}/\alpha_3^{-1}=n_2/n_3\neq1$ is topological on every $\mathbb P^3$ row.
- MINOR: the printed row-43 flux vector does not reproduce (3.20); the tadpole of 43 is right.
- MINOR: 17A does not test the containment $C\subset Y$.

## 7. Wave 18 UV recommendation

**Recommendation.** Pivot the lead UV sub-construction off row (2, 1, 5, 2), and off rows 39 and 38, to **row (3, 1, 5, 1)** ($N_{D3}=43$) with the corrected unique flux. It is the surviving row closest to 17A's certified ambient: $W_3$ stays a toric plane, only $W_2$ changes from a quadric to a cubic, and $d_8$ is constant. It also has the larger tadpole budget of the two survivors. Row (1, 3, 7, 3) ($N_{D3}=33$, $x$ of order 4) is the fallback, but it needs a non-toric cubic $W_3$.

**Caveat for gate C4.** Row 43's tree coupling ratio is 3, so V6's gap doubles. The pivot can rescue flux consistency (gates C1 and C2), not unification. Gate C4 needs a base where $\tau(W_2)=\tau(W_3)$ is reachable inside the Kähler cone ($h^{1,1}(B)\ge2$, or $n_2=n_3$). That is the brief's option (c), a different $\mathbb Z_2$-parity base, to be queued after the row-43 test.

**The single most decisive next computation.** For an explicit smooth instance of row (3, 1, 5, 1), decide $x=G+c_2/2\in H^4(Y,\mathbb Z)$ against the full list of explicitly constructible integral surfaces. That list is:

- the split single-weight matter surfaces (for example the $x+\lambda te_1f_2$ family over $g_{3_2}$);
- every section and bisection graph surface on tuned loci;
- the toric products.

Compute $x\cdot S$ for each (an obstruction finder) and the glue they generate in $L_{\rm sat}/L$, checking whether it contains the order-12 class of $x$ (an integrality certificate). An odd pairing kills the row, and $x$ in the generated glue certifies integrality. Only if neither happens does the row stay OPEN.

The ambient is ready: with $c=(-1,-1,-1,-3,3,-1)$, 17A's fan passes the audit's unimodularity, completeness and $\mathrm{Cl}(X)$-homogeneity checks for row 43 ([`ambient_twist.py`](ambient_twist.py), tested in `test_twisted_ambients`). There $\deg m=0$ and $d_8$ is constant. $C$ is again $\mathrm{Bl}_1\mathbb P^2$ ($\chi_{\rm top}=4$, $K^2=8$), but with $C^2=0$ and $c_2\cdot C=-4$.

## 8. Certified versus numerical, and reproduction

**Certified, exact.**

- ℚ-Gröbner chart certificate of $C$ (39 charts), on 17A's row-44 instance and on the audit's row-39 instance.
- Fan, completeness and $\mathrm{Cl}(X)$-homogeneity checks of the twisted ambients for rows 44, 39 and 43, with a negative control.
- Chow-ring χ, $c_2^2$, $c_2\cdot C$, $C^2$, $\chi(C)$, $K_C^2$ in the twisted six-dimensional fans of rows 44, 39 and 43.
- Gröbner Chow-ring intersection numbers in two ambients (17A's and this audit's).
- Pure-Fraction recomputation with own Smith/Hermite code.
- Circuit enumeration.
- Lean integer certificates.

**Certified modulo $p$, lifted by properness.** Smoothness of $Y$ on row 44: 17A at 32003 and 1000003, this audit at 65521. Row-39 instance: this audit at 65521.

**Argument-level, not machine-checked.**

- Transport.
- The toric-phase isomorphism away from $V(Z_\pm)$.
- The physical assumption that transported fluxes differ only on the flop locus.
- The non-toric parity-preservation computation.

**Numerical.** None: all reported numbers are exact rationals or integers.

Commands, run from this folder with the thread caps:

```
uv run --isolated --no-project --with passagemath-singular==10.8.15 python c_charts.py
uv run --isolated --no-project --with passagemath-singular==10.8.15 python smooth_subset.py
uv run --isolated --no-project --with passagemath-singular==10.8.15 python rows.py
uv run --isolated --no-project --with passagemath-singular==10.8.15 python surface_invariants.py
uv run --isolated --no-project --with passagemath-singular==10.8.15 python export_lattice.py
uv run --isolated --no-project --with passagemath-singular==10.8.15 python row_instance.py 3 1 5 2 1
uv run --isolated --no-project --with passagemath-singular==10.8.15 python six_d_pairings.py
python3 flop_circuits.py && python3 verify.py && python3 gen_lean.py
python3 rerun_17a.py <clean clone at 25897e0>
python3 -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

- **General remainder (R-3).** The existence of an integral Hodge class $D$ with $D_{\rm vert}=x$ and $0<D_\perp^2\le88$ is undecided. No integral basis of $H^4(Y,\mathbb Z)$ is available, so C1 kills the vertical line, not every flux on the row.
- **Non-toric chambers (P-2).** C contains the split $3_2$ fibre $E$. A chamber flopping that family preserves $c_2$ parity (inference, under a standard flop structure), but the transported flux's pairing with $\hat C$ was not computed.
- **Surviving rows 43 and 33.** They are untested beyond two graph surfaces and the vertical lattice. $x$ has order 12 and 4 modulo $L$, and the saturation $L_{\rm sat}/L$ is unknown. No explicit smooth instance of either row was built or certified here.
- **Row 39 instance.** One random member (seed 1) is certified, with smoothness at one prime, which suffices by properness. $G\cdot C=0$ there comes from the seven-dimensional flux; the flux was not rebuilt in the six-dimensional fan, where $c_2\cdot C$ and $C^2$ were recomputed.
- **Row 38 instance.** The obstruction on row (1, 2, 5, 3) assumes a smooth member of its graph-tuned family, which was not constructed. $W_3$ there is a quadric, so 17A's toric-plane ambient does not apply.
- **Parity formula.** $c_2\cdot C\equiv s_7(s_9+n_3)$ is a fit on five rows, not a derivation.
- **Second top.** The second-top models of Table 4.3, equivalent by $d_1\leftrightarrow d_8$, $d_9\leftrightarrow d_2$, $d_{10}\leftrightarrow d_3$, were not tested; the obstruction plausibly transfers.
- **Hodge numbers.** $h^{2,1}=0$ and the Hodge locus were not recomputed independently.
- **Lean scope.** Lean certifies integer arithmetic only. The toric geometry, the chart certificates and the cycle-class construction are certified in Singular/Python.
- **Gauge couplings (V6/O3).** Tree-level coupling non-unification is topological on every $\mathbb P^3$ row. The comparison with threshold sizes rests on one F-theory GUT reference (0812.0248). No explicit threshold computation, Kaluza–Klein or non-perturbative, was done here.
