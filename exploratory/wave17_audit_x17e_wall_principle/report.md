# Audit X17E: Kerr wall principle, finite bath and threshold count

**Verdict: 17E's HOLD is CONFIRMED.** The mathematics replicates. Two scope claims change.

1. The scaling non-uniqueness theorem is true but normalization-blind, and it restates X16E's T5. Paper II's projected self-energy is the structure that would carry the force normalization. 17E's hypothesis class leaves it out.
2. The exact local count "0 for GW150914 versus 1 for GW190519" is a property of the median spin and of the sign convention of the port, not of the events. The critical spin is certified inside GW190519's 90% interval, and flipping the port sign swaps both counts.

"No derived nonzero Kerr echo within current principles" is **CONDITIONAL**. It is certified for 17E's class of hypotheses, and premature as a statement about Paper II.

Audited commit: Track 17E `582dc8e8c4a9710f978e8d54160fccd67a3a412c`, whose handoff is unchanged since `37eb226`. This audit branches from `35f67a9`. Every number below comes from a file in this folder. **Certified** means exact symbolic algebra, interval arithmetic or Lean. **Numerical** means floating-point evidence with a stated tolerance.

## Verdicts by task

| 17E task | 17E verdict | Audit grade | Key numbers |
|---|---|---|---|
| 1. Wall principle | HOLD; certified non-uniqueness in the normalization-blind class | **CHANGED** (scope) | The $F\mapsto uF$ rescaling is X16E T5. Paper II fixes the force through $H$ and $\Sigma_P$, leaving $Q_*$, $g$, $N$ and $B_{\rm ext}$ free. |
| 2. Finite bath | HOLD for physical embedding | **CONFIRMED** | Direct sums of 4,194,304 lines at 24 detunings per band: max relative error 0.2490%, 0.2442% and 0.02511%, all inside 17E's bounds. First revival at 17.44 s and 36.87 s. |
| 3. Threshold count | HOLD for a global Kerr verdict | **CHANGED** (interpretation) | 112/112 windings replicate. $a_c\in(0.748,0.7495)$ is certified. Surrogate $P(\text{count differs})$ is 0.30 for GW190519 and 0.027 for GW150914. $B\to-B$ swaps both counts. |
| 4. Echo bank | PASS, conditional handoff | **CONFIRMED** | 64/16/8/24. IDs, order and parameters match `7ae8031` exactly. No relabelling, HOLD, no new rows. |
| 5. Regulator scope | PASS | **CONFIRMED** | 17E keeps the cost-mask embedding distinct from the physical force and from Paper I's nonlinear dynamics. No regulators are equated. |

## Severity tally (this audit's findings)

| Severity | Finding |
|---|---|
| MAJOR | The scaling theorem's hypothesis class is normalization-blind and restates X16E T5. Paper II's Proposition 1 self-energy, which would fix the force normalization, is outside it. |
| MAJOR | The local count "0 versus 1" depends on spin and port. The certified critical spin lies inside GW190519's 90% spin interval, and the port flip $B\to-B$ swaps both counts. |
| MINOR | 17E's winding and principle JSONs are not locked against regeneration. Changing the $h=0.05$ count, or the entropy-example loop gain, passes all 23 of 17E's tests. |
| MINOR | 17E's $h=10^{-12}$ and $10^{-14}$ windings are inferences from the analytic local jet. Independent direct numerics resolve the counts only down to $h=10^{-10}$. |
| MINOR | The finite-bath headline "recurrence 34.87 / 73.75 s" is the full period. The first, sign-reversed revival is at half of it, and the $e^{-\eta t}$ window weights the last echoes by 0.52 and 0.48. |
| MINOR | The classical matched-port null is a classical-GR boundary condition imposed by hand. Calling it "theory-preferred" would overstate it, since Paper II neither supplies nor excludes it. |
| MINOR | The small-gap theorem has unstated or understated hypotheses: Ohmic $\gamma=1$ outside the gap, no explicit $h_0$, the port sign, and 17E's Lean sign check without monotonicity. |
| VERIFIED_PASS | Corotation resonance $D_m$ for general $m$, $\lvert C\rvert^2=\lvert D_m\rvert^2$, and $\arg B(0)=\arg(-iD)$. The radial solver agrees with the formula to $6\times10^{-13}$ rad at six spin/channel points. |
| VERIFIED_PASS | All 112 windings agree by two methods with this audit's own solver, as do the two representative poles, the small-gap roots, and the flux and Teukolsky–Press weights. |
| VERIFIED_PASS | The rational counterexample $B_\pm$, the in-gap phase algebra, $u_0$ and the $\operatorname{Im}k$ formula are exact in sympy. |
| VERIFIED_PASS | The finite-bath bounds, passivity, recurrence arithmetic, real-axis obstruction and Planck-distance formula all check out. The area-line peak $\lvert L\rvert$ replicates to $3\times10^{-7}$. |
| VERIFIED_PASS | Handoff integrity: 112 rows equal the `7ae8031` bank. The use label is a function of bank status and family, and the status counts match X16E (`439c56b`). |
| VERIFIED_PASS | Hygiene: 17E's own suite passes from a clean archive (23 passed, 0 skipped, 0 warnings), as does its Lean (10 theorems, 4 mutations). Ancestry, mirror, fonts, JSON, control characters and the banned token are all clean. |
| OPEN | The global Kerr count is open: no rigorous pole exclusion outside the local corotation neighborhood and no explicit $h_0$. |
| OPEN | The projected gravitational force at a Kerr port, Paper II's $\Sigma_P$, and its dependence on $Q_*$ and $B_{\rm ext}$ have not been computed. |

**Tally: 0 CRITICAL, 2 MAJOR, 5 MINOR, 6 VERIFIED_PASS, 2 OPEN.**

### Grades for each of 17E's own claims

| 17E claim (17E severity) | Audit grade | Audit severity |
|---|---|---|
| Scaling argument and scale-covariance reduction (VERIFIED_PASS) | CONFIRMED as mathematics, CHANGED in scope | MAJOR |
| Exact classical matched-port control and Planck-distance formula (VERIFIED_PASS) | CONFIRMED, with a wording note | MINOR |
| Strict closed finite-state real-axis failure (MAJOR) | CONFIRMED | none |
| Finite line model with rigorous windowed error and recurrence bounds (VERIFIED_PASS) | CONFIRMED numbers, revival wording CHANGED | MINOR |
| Projected force and generator undetermined (OPEN) | CONFIRMED and sharpened to $\Sigma_P$ | OPEN |
| Small-gap phase theorem, exact local Kerr signs, counterexample (VERIFIED_PASS) | CONFIRMED as mathematics, CHANGED in interpretation | MAJOR + MINOR |
| Area-line example fails the gain screen for GW190519 2,2 (MINOR) | CONFIRMED: peak $\lvert L\rvert$ = 1.0031542 against 17E's 1.003154 | none |
| Kerr windings lack interval exclusions and a canonical wall map (OPEN) | CONFIRMED | OPEN |
| 112 classifications preserve the bank (VERIFIED_PASS) | CONFIRMED | none |
| Lean finite arithmetic with 4 live mutations (VERIFIED_PASS) | CONFIRMED; its coverage is bookkeeping only | none |

No 17E claim is REFUTED.

## 1. Scaling non-uniqueness against Paper II's structure

17E's theorem (its report, Task 1B) fixes a finite projector $P$, a Gibbs generator preserving it and a force $F=PFP$. Under $F\mapsto uF$, the support, Gibbs state, detailed balance and homogeneous selection rules are unchanged, while the spectral density scales as $u^2$. So no principle invariant under that rescaling can fix a nonzero normalization. The proof is correct and **certified**. It is also the argument X16E graded VERIFIED_PASS as T5 at `439c56b`: "Replacing F by uF scales every Wightman spectral weight by u², keeps the projector and Gibbs state, and preserves the KMS ratio". The added dilatation step ($Z(\lambda z)=Z(z)\Rightarrow zZ'=0$) is X16E's second T5 line. Together with the classical-port control, the theorem is a **restatement of X16E T5**. Its new content is the classical-port null and the entropy and area examples.

The hypothesis class leaves out the Paper II structures that carry a normalization (read-only, `paper2/paper2_einstein_gravity.tex`):

- **Cost operator (lines 75–76).** $\widehat Q_N=\sum\omega_{k,j}a^\dagger a$ with $\omega_{k,j}=k+t_j^2/k$. It has an intrinsic scale, with its minimum at $k=t_j$, so exact dilatation is not a Paper II symmetry. 17E says its covariance is "added", and that is accurate.
- **Budget (line 78).** $P_{N,B}=\mathbf 1_{[0,B]}(\widehat Q_N)$ with $B(s)=sQ_*$, where $Q_*>0$ is free. The projector alone therefore carries a free scale. On this point 17E is right.
- **Dynamics (lines 65, 86, 189).** $H=H_0+g\widehat{\mathcal V}_3^{(N)}$, with the cubic vertex normalized by $1/(2\sqrt{N^2-4})$ and $\kappa^2=32\pi G_R$ as the natural scale of $g$. The verification sector sets $g=0.08$ by hand.
- **Proposition 1 (lines 170–176).** $\Sigma_P(z)=PHQ(z-QHQ)^{-1}QHP$ is the exact projected self-energy. Its anti-Hermitian part on the real axis is the dissipative density of the force that the P-sector feels.

In that structure the force is $PHQ$, not an independent operator. The rescaling $F\mapsto uF$ at fixed $H$ is then not a symmetry, so the force normalization is **fixed by $H$**. It is fixed only up to Paper II's own free inputs: $Q_*$ (and $s$), $N$, $g$, the extended cutoff ($B_{\rm ext}$; line 189 notes that large $B$ does not suppress $\Sigma_P$ without UV renormalization) and a Kerr-port field map.

**The theorem's scope therefore shrinks**. Within hypotheses invariant under $F\mapsto uF$, $\gamma$ is free; that is certified and trivial. Within Paper II's Proposition 1 structure, $\gamma$ is *undetermined rather than free*, because nobody has computed $\Sigma_P$ at a Kerr port. The HOLD stands, but "certified non-uniqueness" should not be read as a statement about Paper II. Graded **MAJOR** (scope), sub-verdict **CHANGED**.

## 2. Classical port match

- **$Z=1\Rightarrow R=(1-Z)/(1+Z)=0\Rightarrow L=0$.** This is exact.
- **Flux normalization (numerical, own solver, three detunings per event).** The Teukolsky–Press weight ratio is within $4.1\times10^{-7}$ of 1, and within $3\times10^{-9}$ in the band below $k=0.1$. Infinity conservation holds to $\le3.4\times10^{-9}$ and horizon conservation to $\le3\times10^{-12}$ (`winding_audit_results.json`).
- **Maggio et al. ([2006.14628](https://www.alphaxiv.org/abs/2006.14628), Eqs. 10–16).** For Schwarzschild, $\eta_{\rm BH}=1/(16\pi G)$, $Z_{\rm axial}=\eta_{\rm BH}/\eta$ and $Z_{\rm polar}=\eta/\eta_{\rm BH}$. So $R_{\rm axial}=-R_{\rm polar}$, and both vanish at $\eta=\eta_{\rm BH}$. The null is port-robust, unlike the nonzero counts in Section 3. The normalization is Schwarzschild-only, which 17E states.
- **Wording.** 17E calls the condition "independently motivated" and "added", which is fair. The null is the only listed option whose normalization is fixed, but it is fixed by imposing the classical-GR horizon condition, so zero loop gain is a tautology of that input. "Theory-preferred null" is fair only as "classical-GR default". Paper II neither derives nor excludes it. **MINOR** (wording only).

## 3. Local Kerr count (decisive probe)

**Resonance (certified, sympy, `frobenius.py`).** Expand the $s=-2$ radial equation about $x=r-r_+$. The outgoing Frobenius denominator at $n=2$ is $8ir_+bk+O(k^2)$, and the negated numerator at corotation is

$$D_m=\lambda(\lambda+2)-3m^2a^2+i\,(4ma\lambda+12\,\omega_c),\qquad \omega_c=\frac{ma}{2r_+},$$

for every $m$ (17E states only $m=2$). In addition, $\lvert C\rvert^2-\lvert D_m\rvert^2\equiv0$ identically in $(\lambda,a)$ at corotation. Hence $\lvert B(0)\rvert=1$ and $\arg B(0)=\arg(-iD_m)$. With $\operatorname{Im}D>0$ this gives $\operatorname{sign}\varphi=-\operatorname{sign}\operatorname{Re}D$.

**Radial check (numerical).**

- This audit's independent solver gives $\varphi=-0.19852064007$ for GW150914 ($a=0.69$) and $+0.16116102342$ for GW190519 ($a=0.79$), with $\lvert B(0)\rvert-1=-1.1\times10^{-13}$ and $-3.6\times10^{-13}$.
- On both sides of the critical spin ($a=0.74, 0.745, 0.7525, 0.76$) and for the 3,3 channel, the radial $\arg B(0)$ matches $\arg(-iD_m)$ to $6.0\times10^{-13}$ rad (`spin_scan_results.json`).
- Leaver's continued fraction and the spectral matrix agree to $<2\times10^{-29}$ for all seven channels scanned.

**Critical spin (certified).**

- An mpmath interval Temple enclosure gives $\lambda(0.748)\ge1.785723$ and $\lambda(0.7495)\le1.774697$, hence $\operatorname{Re}D(0.748)=+0.046205>0$ and $\operatorname{Re}D(0.7495)=-0.042062<0$.
- `X17EAudit.lean` proves the monotone statements $\forall\lambda\ge1.785723:\ \operatorname{Re}D>0$ and $\forall\,0\le\lambda\le1.774697:\ \operatorname{Re}D<0$.
- So $a_c\in(0.748,0.7495)$; the floating root is $0.7487853773$. In Lean the angular bounds are hypotheses, and the interval enclosure is not formalized.
- 17E's own brackets are verified, both in arithmetic (Lean `schur_bound_069`, `rayleigh_bound_079`) and against the enclosures: $\lambda(0.69)=2.17769$ lies in $(1.85,4)$ and $\lambda(0.79)=1.45699$ in $(0.89,1.51)$.

**Spin inputs.** GWTC-1 gives GW150914 $a_f=0.69^{+0.05}_{-0.04}$, and GWTC-2 gives GW190519_153544 $a_f=0.79^{+0.07}_{-0.13}$. The 90% intervals are [0.65, 0.74] and [0.66, 0.86]. Both events' radial taus match the `7ae8031` bank to $3\times10^{-14}$.

**Robustness to spin.** $a_c$ lies outside GW150914's interval (upper end 0.74, where $\operatorname{Re}D=+0.5155$) and **inside** GW190519's. A split-normal surrogate of each posterior, matched to the median and 90% interval, gives $P(a<a_c)=0.30$ for GW190519 and $P(a>a_c)=0.027$ for GW150914. These are **numerical surrogates**, not posterior-sample integrals.

**Robustness to port.**

- Replacing $B$ by $-B$ at $h=10^{-4}$ and $10^{-6}$ ($\epsilon=10^{-10},10^{-80}$) gives count 1 for GW150914 and 0 for GW190519 by both methods.
- Lean `port_flip_swaps_count` proves the bookkeeping: for every nonzero phase in $(-\pi,\pi)$, the local count and the flipped count sum to 1.
- Axial and polar membrane conventions differ exactly by this sign. X16E T3 already noted that no canonical Kerr field map fixes the wall's phase.

**Other channels (numerical).** On $a\in[0.60,0.90]$, $\varphi<0$ throughout for 2,1, 3,2, 3,1, 4,4 and 4,3, giving local count 0. For 3,3, $\varphi$ changes sign near $a\approx0.89$, outside both intervals.

So in the adopted port, the only local growing small-gap mode is GW190519's 2,2 mode, and only when $a>a_c$. "Zero versus one" is a statement about two median spins on either side of $a_c$ in one port convention. It is **MAJOR** if read as a distinction between the events. 17E's own text calls the count local and for sufficiently small gaps, which is correct.

**Winding replication (numerical).** Two counting methods were used with this audit's solver and box edges ($[-1.8h,1.8h]\times[0,\min(h/2,0.012)]$):

- **M1**, signed crossings of the ray beyond 1;
- **M2**, the full argument-principle phase of $1-L$ with adaptive bisection.

They cover 14 thresholds ($0.2$ down to $10^{-10}$, including $0.05$ and $10^{-6}$), 4 offsets ($\epsilon=10^{-10},10^{-20},10^{-40},10^{-80}$) and both events. All **112 of 112** agree with 17E. The largest non-integer residue of M2 is $2.7\times10^{-15}$, with zero unresolved steps. The largest sampled arc gain, 0.5442, is consistent with 17E's 0.545 bound. Interpolant errors are $\le1.2\times10^{-8}$ on the real axis and $\le2.9\times10^{-9}$ on the complex edges.

| Event | $\epsilon$ | $h=0.2$ | $0.05$ | $0.02$ | $0.002$ | $10^{-6}$ | $10^{-10}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| GW150914 | $10^{-10}$ | 4 | 1 | 0 | 0 | 0 | 0 |
| GW150914 | $10^{-80}$ | 28 | 7 | 3 | 0 | 0 | 0 |
| GW190519 | $10^{-10}$ | 5 | 2 | 1 | 1 | 1 | 1 |
| GW190519 | $10^{-80}$ | 32 | 9 | 4 | 1 | 1 | 1 |

**Representative poles** ($h=0.05$, $\epsilon=10^{-80}$, direct complex solves): $M\omega=0.3591069355+1.26133\times10^{-6}i$ and $0.4458183811+5.12571\times10^{-6}i$, with residuals $1.7\times10^{-13}$ and $2.8\times10^{-12}$. Both agree with 17E.

**Extrapolation below $h=10^{-7}$.** 17E uses a linear corotation jet on the upper contour there. This audit's direct numerics through $h=10^{-10}$ use no jet and give the same counts, so the jet has no influence in the resolved range. Below about $10^{-11}$, the gain $\lvert B\rvert-1\approx0.35h$ is smaller than the $\sim10^{-13}$ accuracy of $B$. 17E's $10^{-12}$ and $10^{-14}$ columns are therefore inferences from the local theorem, not independent numerics. 17E's text says this, but its table presents them alongside measured entries. **MINOR**.

## 4. Small-gap theorem and counterexample

**Certified (sympy).**

- In the gap, $Z=-2it/\pi$ with $k/h=\tanh t$. So $R=(1+2it/\pi)/(1-2it/\pi)$ and $\lvert R\rvert=1$ exactly.
- The root of $\arg R=-\varphi$ is $u_0=\tanh(-(\pi/2)\tan(\varphi/2))$.
- The counterexample $B_\pm=\pm(k-1+i)/(k+1+i)$ has $B_\pm(0)=\pm i$, $\operatorname{Re}(B'/B)(0)=-1$, its pole at $-1-i$ in the lower half-plane, and identical real-axis modulus $(k^2-2k+2)/(k^2+2k+2)$.

**Numerical.**

- The implicit-function-theorem root follows $\operatorname{Im}k=h^2\,\operatorname{Re}(B'/B)(0)\,u_0/A$.
- At $h=10^{-4}$ the refined roots give $\operatorname{Im}k/h^2=-0.009758$ and $0.034122$, against predicted values $-0.009923$ and $0.034797$. The deviation shrinks roughly linearly with $h$ (15–17% at $h=10^{-3}$, 1.7–1.9% at $10^{-4}$).
- $\operatorname{Re}k/h$ approaches $u_0$: 0.15382 against 0.15517, and $-0.12495$ against $-0.12617$.
- The signs, Im k negative for GW150914 and positive for GW190519, match the counts.

**Unstated or understated hypotheses (MINOR).**

- (i) The wall family is the matched Ohmic $\gamma=1$ outside the gap and lossless inside it. The theorem is a one-parameter perturbation of the null, not a general wall.
- (ii) No explicit $h_0$ is given. 17E says so.
- (iii) The global box count assumes $B$ analytic and bounded in the box. 17E says so.
- (iv) The count depends on the port sign (Section 3).
- (v) 17E's Lean `corotation_sign_bounds` evaluates only the endpoint values $\lambda=1.85$ and $1.51$. The monotonicity step is informal. This audit's Lean proves the $\forall\lambda$ forms (`reD_pos_069`, `reD_neg_079`).

## 5. Finite bath

**Real-axis obstruction.** A finite Lehmann sum has an atomic dissipative measure. Off the Bohr lines its static-subtracted impedance is purely reactive, so the Cayley transform is lossless there. The relative error against a dissipative target is at least 1 at those frequencies. This is correct and independent of dimension: **certified** (elementary).

**Windowed bound (numerical, `finite_bath_audit.py`).** This is an independent direct sum, without 17E's digamma closed form, over all 4,194,304 positive lines in the paired form $2z/(z^2-\nu^2)$. It uses 24 detunings per band per event, including $k=0$ and both band edges.

| Event | Ohmic max error (17E bound) | Drude $W=0.1$ | Drude $W=1$ |
|---|---:|---:|---:|
| GW150914 | 0.24900% (0.24930%) | 0.24424% (0.24425%) | 0.025106% (0.025108%) |
| GW190519 | 0.23816% (0.23817%) | 0.24424% (0.24425%) | 0.025106% (0.025108%) |

Every value is inside 17E's bound and below 0.26%. $\operatorname{Re}Z_D(k+i\eta)>0$ at every sampled frequency; this is exact, since each line contributes $\eta/((k-\nu)^2+\eta^2)>0$. So $\lvert R\rvert<1$, and the passivity excess is exactly zero.

**Recurrence arithmetic.**

- $4\pi/\Delta=32768\pi=102943.708\,M$; Lean `recurrence_bounds` gives $(102943,102944)$ from rational $\pi$ bounds.
- Times the sec/M factors (0.00033877034 and 0.00071636340), this is 34.874 s and 73.745 s, matching 17E.
- The midpoint lattice kernel already returns with reversed sign at $2\pi/\Delta$, that is at **17.44 s and 36.87 s**, which is 19.2 and 17.3 times the train end (0.910 s and 2.132 s). 17E's text mentions the sign reversal, but its headline cites the full period. **MINOR.**

**Window weight.** The train end is 2686 M and 2976 M, so $e^{-\eta t}$ is **0.519** and **0.484** there. The 0.26% bound applies to a response whose last echoes are weighted down by about a factor of 2. 17E says the bound "does not bound unwindowed strain". The window is avoidable: the unwindowed lattice factor $x/\sin x-1$, with $x=\Delta t/2$, is only 0.45% and 0.55% at train end. An unwindowed time-domain metric would serve the echo train better.

**Is it a meaningful finite embedding?** As mathematics, yes. A closed Gibbs line model reproduces the chosen continuum response to better than 1% over the whole echo train. As physics, no: the lines, couplings and generator are chosen freely, as 17E itself states, and the model is not Paper II's spectrum $\omega_{k,j}$. It shows compatibility, not derivation.

## 6. Handoff integrity

`handoff_audit.py` checks the 112 rows against `input/echo_template_7ae8031.json`, which is byte-identical to 17E's input (sha256 `d0c157a7…`):

- **Identity.** The rows have the same IDs in the same order, with unchanged event, family, parameters and $\epsilon$.
- **Gain margin.** It equals $1-\sup\lvert L\rvert$ exactly.
- **Use label.** The label is a fixed function of (bank status, family):

  | Bank status and family | Use label |
  |---|---|
  | unstable_ergoregion | exclude (24) |
  | no_echo | null (8, the A_ohmic $\gamma=1$ rows) |
  | valid C_thermal | separate (16) |
  | valid A or B | conditional (64) |

- **Tags.** "Dilatation compatible" holds exactly for A_ohmic, and the classical-port match holds exactly for the 8 null rows.
- **Status.** The handoff reads HOLD, `derived_echo` false, `offset_selected` false and `new_rows` empty, and no row carries a prediction-like key. The bank status counts (valid 80, unstable 24, no_echo 8) equal X16E's audited counts at `439c56b`.
- **Result.** **PASS**: no reclassification, and no row presented as a derived prediction.

## 7. Hygiene

The hygiene audit (`hygiene_audit.py`) worked on a `git archive` of `582dc8e` in a temporary directory:

- **Suite.** 17E's suite gives **23 passed, 0 failed, 0 skipped**, under `-W error` with the required environment, in 60 s. Within it, `test_lean_and_live_mutations` reruns 17E's Lean: version 4.36.0, 10 theorems, 4 rejected mutations, standard axioms.
- **Ancestry.** `35f67a9` and `37eb226` are ancestors of `582dc8e`; `c3c4dca`, `a0a5f68` and `417c8be` are not. The handoff is unchanged since `37eb226`.
- **Mirror.** `diff -r` against 17E's mirror gives an empty result.
- **Files.** `winding.pdf` uses ArialMT only. All 8 JSON files parse strictly. No file contains control characters or the banned token.
- **JSON mutations.** Each was applied to a separate copy:

  | Mutation | Caught by 17E's suite? |
  |---|---|
  | Handoff gain margin | caught |
  | Finite-bath recurrence | caught |
  | Lean theorem count | caught |
  | The $h=0.05$ count, both methods | **not caught** |
  | Entropy-example loop gain | **not caught** |

  17E's winding and principle tests assert properties rather than regenerated equality. **MINOR.**

This audit's Lean, `X17EAudit.lean`, has 13 theorems, 0 warnings and no sorry or native_decide. Its axioms are {propext, Classical.choice, Quot.sound}, and 6 live mutations are rejected (`lean_audit_results.json`). It covers only exact rational, integer and Boolean facts:

- the spherical moments, the $c$ brackets and the Schur/Rayleigh arithmetic at 0.69 and 0.79;
- monotone signs of $\operatorname{Re}D$ at 0.69, 0.79, 0.748 and 0.7495, given the eigenvalue intervals as hypotheses;
- the port-flip count swap;
- the rational barrier modulus;
- recurrence bounds given rational $\pi$ bounds;
- count bookkeeping.

The Teukolsky solutions, the interval enclosure and the analytic phase theorem are not formalized.

## Recommendation for the echo line and Gate 5

- **Verdict (b).** "No derived nonzero Kerr echo within current principles" is **CONDITIONAL**.
  - It is *certified* for 17E's class: dilatation, Gibbs/FDT, the cost mask, homogeneous rules and any principle invariant under $F\mapsto uF$.
  - It is *premature* for Paper II, whose Proposition 1 self-energy could fix the force normalization but has not been computed at a Kerr port.
  - Scope: the 2,2, 2,1 and 3,3 channels; GW150914 and GW190519; the four bank families; the local corotation count.
- **Verdict (d).** Keep echoes as a **low-priority phenomenological conditional search** using the 64 conditional injections, with the 8 nulls as controls and the 16 thermal and 24 gain-flagged rows separated as 17E specifies. They should not count as a Gate 5 falsifier.
  - Every nonzero response in the bank is free, and the only fixed response is the null.
  - The one exact local instability statement changes with spin inside GW190519's posterior and with port sign.
  - Gate 5 falsifier weight should move to w(z)/BAO, subject to the A_L caveat already attached to that track.
  - Whether to kill or pivot is the orchestrator's decision.
- **Single most decisive Wave 18 bridge.** Derive the projected force from Paper II: compute $\Sigma_P(z)=PHQ(z-QHQ)^{-1}QHP$ for the spin-2 probe sector with $H=H_0+g\widehat{\mathcal V}_3^{(N)}$, and read off the dissipative density at the Kerr-port frequency map. The candidates rank as follows.
  - A global rigorous Kerr count would certify the count for a model wall whose normalization is still free.
  - A canonical matching surface would fix $\epsilon$ but not $\gamma$.
  - Only $\Sigma_P$ can turn "free" into "derived" or "ruled out".
  - **Go:** the extracted $\gamma$ (or the Drude pair $C, W$) stays finite as $B_{\rm ext}$ grows and is independent of $Q_*$, up to a fixed power that some Paper II relation removes.
  - **No-go:** $\gamma$ depends on $Q_*$ or $B_{\rm ext}$ and no Paper II equation fixes them. Then retire the derived-echo line and keep only the conditional injections.

**Definition-of-Done gates.**

- **Gate 4** does not advance. The independent exterior solver strengthens the evidence (barrier agreement to $10^{-13}$ near corotation), but the physical projected wall is still missing.
- **Gate 5** stays open. The recommendation is to down-weight echoes as a falsifier.

No gate closes.

## Files

| Category | Files |
|---|---|
| Code | `teukolsky.py`, `angular.py`, `frobenius.py`, `winding_audit.py`, `run_winding.py`, `spin_scan.py`, `finite_bath_audit.py`, `handoff_audit.py`, `hygiene_audit.py`, `area_check.py`, `lean_audit.py`, `make_figure.py`, `reproduce.py`, `X17EAudit.lean`, `test_audit_x17e.py` |
| Results | `audit_results.json` (headline), `winding_audit_results.json`, `spin_scan_results.json`, `finite_bath_audit_results.json`, `handoff_audit_results.json`, `hygiene_results.json`, `lean_audit_results.json`, `area_check_results.json`, `frobenius_results.json`, `wave18_handoff.json`, `wave18_handoff.md`, `decisions.tsv` |
| Figure | `spin_phase.png` and `spin_phase.pdf`. **a**: corotation phase against spin for five channels, with $a_c$ and the GWTC 90% intervals. **b**: split-normal surrogate spin densities, with the count-0 side of $a_c$ shaded. |
| Inputs | `input/`: pinned copies from `7ae8031`, `582dc8e` and `439c56b` |

Sources:

- Maggio, Buoninsanno and Pani, [2006.14628](https://www.alphaxiv.org/abs/2006.14628).
- Maggio, Pani and Ferrari, [1703.03696](https://www.alphaxiv.org/abs/1703.03696).
- Teukolsky and Press, ApJ 193, 443 (1974), for the flux weights.
- Leaver, Proc. R. Soc. A 402, 285 (1985), for the angular continued fraction.
- GWTC-1 (LVC, PRX 9, 031040) Table III and GWTC-2 (LVC, PRX 11, 021053) Table VI, for remnant spins.

## Honest Open Limits

- The global Kerr count is not certified. There is no interval exclusion of poles outside the corotation neighborhood and no explicit $h_0$. M2 is a floating-point contour on interpolated edges, with errors $\le2.9\times10^{-9}$.
- The spin-posterior fractions come from split-normal surrogates matched to published medians and 90% intervals, not from posterior samples. They indicate magnitude only.
- The critical-spin bracket is certified only in combination with the mpmath interval Temple enclosure, which is not formalized in Lean. The $\lambda$ bounds enter the Lean as hypotheses.
- The port sign is a convention choice that no current principle fixes. This audit shows that the count depends on it but does not say which sign is physical.
- Other channels were scanned only with the Frobenius formula $\arg(-iD_m)$. The radial solver checked only 2,2 and 3,3, and for 3,3 only at $a=0.69$ and $0.79$.
- Paper II's $\Sigma_P$ was read, not computed. The claim that it would normalize the force is a structural reading of Proposition 1 and the vertex normalization, not a calculation.
- Windings below $h=10^{-10}$ were not independently resolved.
- The finite-bath audit sampled 24 frequencies per band. The uniform bound rests on 17E's analytic estimate, which this audit spot-checked but did not re-derive term by term.
- The Maggio et al. normalization was checked against the paper's Schwarzschild equations only. No Kerr membrane map was derived.
- The 2,1 and 3,3 area-line peaks were not re-computed.
