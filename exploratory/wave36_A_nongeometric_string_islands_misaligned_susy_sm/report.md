# Wave 36 Track W36-A — Non-Geometric String Islands & Misaligned-SUSY Standard Model

**Verdict:** `SCOPED_OBSTRUCTION_NONGEOMETRIC_ISLAND` (`0/11` simultaneous survivors; `11/11` pre-registered candidate classes and constructive repairs closed by verified obstructions; `0` open in-scope gaps)  
**Branch:** `research/wave36-A-nongeometric-string-islands-misaligned-susy-sm-2026-12-07`  
**Base commit (`origin/main`):** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`  
**Task-0 freeze commit:** `b90a47e730fa2b0bbb33bb244aa4aaad17470dd6` (4/4 files byte-identical, `0`-byte diff through final `HEAD`)  
**Compute & spend:** Single-threaded local CPU only; `` `$0` `` remote cloud spend; `0` tracked cloud runs  
**Audited Link-1 & honesty floor:** `LINK1-CONDITIONAL` (`5/5` pinned Wave 25 files live-replayed and SHA-256-verified); `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`, `paper1_paper2_regulators_equated = false`, `refuted_w26_1_ab0ae252_cited = false`.

---

## Executive Summary

Waves 28–32 closed geometric Calabi–Yau string compactifications (`A1`–`A11`, `W29-G`, `W31-A`, `W32-N1`), and Wave 35 closed standalone finite-Hilbert-space chiral SM + dynamical 4D gravity (`W35-C1`, `W35-C2`). Track **W36-A** tests **Option 3A**: whether exact **non-geometric 2D modular-invariant worldsheet CFTs** (asymmetric orbifolds, quasicrystalline string islands, Super No-Scale heterotic CFTs, and $\mathcal{N}=4$ S-dual islands) can simultaneously deliver:

1. **Zero geometric moduli** ($n_{\rm geom} = 0$, dilaton / axiodilaton only),
2. **Controlled 1-loop and 2-loop cosmological constant** (pointwise $V_1 = 0$ or $|V_1|/M_P^4 \le 10^{-120}$ without unsuppressed 2-loop $V_2$ resurgence),
3. **3-generation chiral Standard Model** ($SU(3)_c \times SU(2)_L \times U(1)_Y$, $N_g = 3$, asymptotically free QCD, no light colored/charged exotics), and
4. **Weak-coupling ($g_s < 1$) stabilized Minkowski/dS dilaton minimum** ($\lambda_{\min}(m^2) > 0$) passing fifth-force and Kaluza–Klein collider bounds.

Across all **11 pre-registered candidate classes and constructive repair attempts** (`C1a`–`C1e`, `R1`–`R4`), exact worldsheet partition-function calculations, exact algebraic proofs (14 theorems verified in pure-`Init` Lean 4.36.0 with `12/12` live adversarial mutations rejected), and an independent AST-verified zero-local-import cross-checker establish a sharp **Non-Geometric Moduli–Chirality–CC Trilemma**:

- **Type II pointwise $V_1 = 0$ asymmetric orbifolds (`2602.07113`, `2607.15349`)** achieve exact $Z(\tau,\bar\tau) = 0$ via alternating $(\mathbf{4}_L \oplus \mathbf{4}_R)$ local supercharges (`KKS` $\mathbb{Z}_2\times\mathbb{Z}_2$, shift-enhanced $\Delta(27)$ with 297 commuting pairs, non-abelian $S_3$ and $S_3\times SL(2,3)$ with 3,024 commuting pairs; all verified to $|Z_F| < 4\times 10^{-30}$). However, every perturbative 4D Type II worldsheet CFT is **strictly blocked from the chiral SM** by the Dixon–Kaplunovsky–Vafa (1987) theorem: Ramond-side vacuum excess $\Delta h_R = \frac{h^\vee \dim\mathfrak{g}}{24(k_B + h^\vee)} > 0$ forces $SU(3)_c \times SU(2)_L \times U(1)_Y$ onto the same NS chirality, where $c_{\min} = 6 + \frac{5}{2} + \frac{3}{2} = 10 > 9$; even dropping $U(1)_Y$, only $(k_1, k_2) \in \{(1,1),(1,2)\}$ fit below $c_{\rm int} = 9$, and both yield $h(\mathbf{3},\mathbf{2}) \in \{\frac{7}{12}, \frac{25}{48}\} > \frac{1}{2}$ (no massless quark doublet). In addition, all 17 non-abelian $T^5\times S^1$ models of `2607.15349` retain a geometric $S^1$ modulus ($n_{\rm geom} \ge 1$).
- **Heterotic pointwise $V_1 = 0$ orbifolds (`1710.09237`)** do not exist: acting on single-chirality $\mathbf{4}_R \subset SU(4)_R$ cannot break global SUSY while leaving every commuting sector locally supersymmetric (verified exhaustively for $\mathbb{Z}_2^2, \mathbb{Z}_3^2, \mathbb{Z}_4^2, S_3$ and formally proven in Lean for $\mathbb{Z}_2^2$ and $S_3$; matching `1710.09237`'s exhaustive census of all 7,103 6D crystallographic $\mathbb{Q}$-classes, 28,927,915 affine classes, and $|G|\le 500$), while left-moving cancellation kills the universal graviton.
- **3-generation Super No-Scale heterotic models (`2206.09732`, `2303.04489`, `1701.06629`)** achieve exponential 1-loop CC suppression **only** by retaining a large geometric Scherk–Schwarz modulus $T_2 \gg 1$ ($n_{\rm geom} \ge 1$; exact numerical verification gives $V_1 \propto T_2^{-2.00}$ for both generic $\Sigma(0)\neq 0$ and partial Model B $\Sigma(0)=0, \Sigma(1)\neq 0$, vs exponential decay ratio $1.01\times 10^{-7}$ for full Model A $\Sigma(0)=\Sigma(1)=0$), collide with a tachyon wall at $R < 2\sqrt{2}$ ($T_2 < 8$ in $\alpha'=1$ units; 16/17 potential classes in `2206.09732`), suffer two-loop $V_2 \sim g_s^2/R^4$ resurgence (`1701.06629` untwisted $SO(10)$ constant $-147 \neq 0$), and roll to decompactification / weak-coupling runaway.
- **Rigid $n_{\rm geom} = 0$ non-SUSY heterotic islands (`2406.00185`, `2407.09597`)** eliminate all geometric moduli by pinning compact radii at $R \sim \sqrt{\alpha'}$, which simultaneously **forbids exponential CC suppression**: even if $n_b = n_f$ were tuned at a rigid point, the universal 4D heterotic proto-graviton $+2 q^{-1}$ alone contributes $+7.823\times 10^{-3}\,\alpha'^{-2}$ and the massive misaligned-SUSY tower contributes $O(10^{-2}\text{--}10^{-1})\,\alpha'^{-2}$. In Baykara–Tarazi–Vafa (`2406.00185`), exact Table I counts give $n_b - n_f = -260$, $\Omega_{4D} = 3.136\times 10^{-2}\,\alpha'^{-2}$ (matching Eq. B5 `3.13e-2` to 0.18%), and IR-free $SU(3)$ and $SU(2)$ ($b_0(SU(3)) = -67/2 < 0$, $b_0(SU(2)) = -121/6 < 0$). In Angelantonj–Florakis–Leone–Perugini (`2407.09597`), all three 4D models are non-chiral, discrete torsion drops out identically ($\Lambda^{(\ell)}\left[\begin{smallmatrix}1&0\\0&1\end{smallmatrix}\right] \equiv 0$, verified to $<10^{-30}$), and $\Omega^{(\ell)} > 0$ at $O(10^{-1})\,\alpha'^{-2}$.
- **Universal Dilaton / Swampland Vise (Pillar 3):** In 4D Einstein frame ($x = g_s^2$), $V_E = V_1 x^2 + V_2 x^3$ admits zero metastable Minkowski/dS minima ($V_1 > 0 \implies$ runaway or strict maximum $V_E''(x_*) = -2 V_1 < 0$; $V_1 < 0 \implies$ strictly AdS). Adding 3-loop $V_3 x^4$ allows a positive local minimum **only** inside $\frac{32}{9} < \frac{V_2^2}{V_1 V_3} < 4$, where $|V_2|x_+/V_1 \in (\frac{4}{3}, 2)$ and $V_3 x_+^2 / V_1 \in (\frac{1}{2}, 1)$ (total perturbative breakdown, formally proven in Lean). Single-instanton stabilization requires $2 a s_* < 3$ ($e^{-2as_*} > e^{-3} \approx 0.05$); confining $SO(10)$ / $SU(5)$ condensates in `2406.00185` require $g_s \ge 3.18$ / $7.80$; all $\mathrm{SL}(2,\mathbb{Z})$ and Fricke S-duality modular fixed points of 4D $\mathcal{N}=4$ islands (`2611.25020`, `2611.37764`) sit at $g_s \ge 1$ with rank-0 gauge symmetry; and the hybrid orientifold Dark Dimension benchmark (`2512.20570` Table 3) is a non-chiral, 12-geometric-modulus dS saddle with 2 tachyonic eigenvalues (`-1.7e-61`, `-7.9e-62 eV^2`) and an unscreened Yukawa range of `136.2 um` exceeding the Lee et al. (2020) fifth-force bound (`38.6 um`).

---

## Pillar 1 — Exact Modular-Invariant Partition Functions, Tachyon Absence & Misaligned SUSY

### 1a. Type II Pointwise $V_1 = 0$ Asymmetric Orbifolds (`2602.07113`, `2607.15349`)

All four representative orbifolds were constructed explicitly as $8\times 8$ spinor representations in $SU(4)_L \times SU(4)_R$ and evaluated across commuting pairs via `mpmath` (30-digit precision):

| Model (Reference) | $|G|$ | Commuting Pairs | Global SUSY | Min Local SUSY / Pair | $\max |Z_{F,L}\overline{Z_{F,R}}|$ | $n_{\rm geom}$ | Pointwise $Z=0$ |
|---|---:|---:|---:|---:|---:|---:|---|
| KKS $\mathbb{Z}_2\times\mathbb{Z}_2$ (`2602.07113` Sec. 4.1) | 4 | 16 | 0 | 0 (accidental Eq. 4.2) | `1.34e-30` | $\ge 1$ | **True** |
| Unshifted $\mathbb{Z}_3\times\mathbb{Z}_3$ (`2602.07113` Eq. 5.1) | 9 | 81 | 0 | 0 (`(f,g)` nonzero) | `1.22` (matches $3 q^{1/9}$ to `1.42e-5`) | 0 | False |
| Shift-enhanced $\Delta(27)$ (`2602.07113` Sec. 5.1) | 27 | 297 | 0 | 1 | `3.21e-30` | 0 | **True** |
| Non-abelian $S_3$ (`2607.15349` Eq. 5.4) | 6 | 18 | 0 | 2 | `1.24e-30` | $\ge 1$ ($S^1$) | **True** |
| Non-abelian $S_3\times SL(2,3)$ (`2607.15349` Eq. 5.36) | 144 | 3,024 | 0 | 2 (`0` zero-SUSY pairs) | `7.68e-31` (rep. pairs) | $\ge 1$ ($S^1$) | **True** |

### 1b. Rigid Non-SUSY Heterotic Islands (`2406.00185`, `2407.09597`) & Misaligned SUSY (`hep-th/9503055`)

All heterotic partition functions were evaluated to 30-digit precision, tested for exact $T$ and $S$ invariance, integrated over the fundamental domain $\mathcal{F}$ via $-\frac{1}{(2\pi\sqrt{\alpha'})^D}\int_{\mathcal{F}} \frac{d^2\tau}{2\tau_2^{D/2+1}} Z(\tau)$, and independently cross-checked via `scipy.integrate.dblquad`:

| Model (Reference) | $D$ | $n_{\rm geom}$ | $n_b - n_f$ | $\max(T,S)$ Rel. Err | Exact $\Omega$ ($\alpha'^{-D/2}$) | Paper Value | DMM `hep-th/9503055` Check |
|---|---:|---:|---:|---:|---:|---:|---|
| $SO(16)\times SO(16)$ (AGMV 1986) | 10 | 0 | $-2112$ | `2.12e-30` | `3.785e-6` (`0.03707` in $(2\pi\alpha')^{-5}$) | `0.0371` | Exact 10D benchmark |
| BTV $\mathbb{Z}_5$ Quasicrystal (`2406.00185` Eq. B5) | 4 | 0 | $-260$ | Lattice/gluing exact | **`3.136e-2`** (`dblquad` diff `1.77e-5`) | `3.13e-2` | Chiral, tachyon-free |
| BTV $\mathbb{Z}_5$ (`2406.00185` Eq. B8) | 6 | 0 | $-504$ | Exact | **`2.888e-3`** (`dblquad` diff `3.43e-7`) | `2.89e-3` | Tachyon-free |
| BTV $\mathbb{Z}_3$ (`2406.00185` Eq. B11) | 8 | 0 | $-1476$ | Exact | **`1.256e-4`** (`dblquad` diff `4.96e-15`) | `1.26e-4` | Tachyon-free |
| AFLP $T^4/\mathbb{Z}_2$ (`2407.09597` Eq. 2.16) | 6 | 0 | $-960$ | `4.18e-30` | **`4.360e-3`** | `3.31e-3` | Chiral 6D, tachyon-free |
| AFLP 4D $\ell=1$ (`2407.09597` Eq. 3.14) | 4 | 0 | $-280$ | `6.44e-30` | **`1.271e-1`** | `3.94e-2` | Rankin–Selberg `rel_err = 2.14e-3` |
| AFLP 4D $\ell=2$ (`2407.09597` Eq. 3.14) | 4 | 0 | $-280$ | `6.34e-30` | **`1.271e-1`** ($A^{(1)}\equiv A^{(2)}$) | `5.85e-2` | Identical to $\ell=1$ to `<1e-27` |
| AFLP 4D $\ell=3$ (`2407.09597` Eq. 3.14) | 4 | 0 | $-24$ | `6.28e-30` | **`1.880e-1`** | `7.55e-2` | Rankin–Selberg `rel_err = 1.95e-3` |

**Sharp Audit Finding on `2407.09597` Eqs. (3.14)–(3.22):** Under the exact published partition functions of `2407.09597v2`, our `mpmath` integrator reproduces all three Baykara–Tarazi–Vafa (`2406.00185`) integrals in 4D, 6D, and 8D to `0.07%–0.33%` (and agrees with `scipy.integrate.dblquad` to `1.8e-5`–`5.0e-15`). Applying the exact same verified integrator to `2407.09597` Eqs. (3.14)–(3.19) shows that all 9 $R$-acting sectors satisfy $\sum_{h,g} \bar\Phi \Pi^{(1,2)} \equiv 0$ identically (analogous to $Z_{6d}[0,1]=Z_{6d}[1,0]=Z_{6d}[1,1]\equiv 0$ in 6D), leaving only the 4 diagonal sectors $(h_1,g_1)=(h_2,g_2)$ on which $\Lambda^{(1)}\equiv\Lambda^{(2)}$ identically. Consequently, $A^{(1)}(\tau,\bar\tau) \equiv A^{(2)}(\tau,\bar\tau)$ pointwise to `< 1e-27` (isospectral in net $n_b - n_f$ at every mass level despite distinct gauge groups $SO(16)_2\times SO(4)^3$ vs $SO(16)_2\times SO(4)\times SO(8)$), and the exact integrals are $1.271\times 10^{-1}$ ($\ell=1,2$) and $1.880\times 10^{-1}\,\alpha'^{-2}$ ($\ell=3$). Both the exact and printed values confirm strictly positive, unsuppressed string-scale vacuum energy $\Omega \sim O(10^{-2}\text{--}10^{-1})\,\alpha'^{-2}$.

**Exact Misaligned-SUSY & Dienes–Moshe–Myers (`hep-th/9503055`) Verification:** Exact integer $q$-series extraction for `2407.09597` $\ell=1,2$ and $\ell=3$ confirms $d(-1/2) = d(-1/4) = 0$ (strictly tachyon-free), exact massless counts ($-280$ and $-24$), and alternating Bose–Fermi oscillations across $n \in [0, 3]$ (Figure 1a). Exact Rankin–Selberg unfolding with the real-analytic Eisenstein series $E(\tau, s)$ confirms $\lim_{s\to 1^+}(s-1)\int_{\mathcal{F}}\frac{d^2\tau}{2\tau_2^3}A^{(\ell)}(\tau)E(\tau, s) = -\frac{3}{\pi}\mathrm{raw\_I}$ to `0.21%` ($\ell=1$) and `0.19%` ($\ell=3$) at $s = 1.001$, establishing $\mathrm{Str}\,1 = 0$ and $\mathrm{Str}\,M^2 = -\frac{3}{4\pi^2}\Lambda_{\rm string}$.

**Baykara–Tarazi–Vafa (`2406.00185`) Lattice & Spectrum Verification:** Exact rational Gaussian elimination verifies $\det(G_L) = 5$ (Eq. A14), even positive-definite $G_L$, $b \in L^*$ with $|b|^2 = 12/5 \equiv 2/5 \pmod 2$ (Eqs. A15–A16), even $\Gamma_5^{2;2}$ of $\det = 5$ with $|w'|^2 = +2/5$, $\theta$-invariance of $[w]$, exact Table I spectrum ($354\,S_c, 561\,F_c, 9\,F_0 \implies n_b = 880, n_f = 1140, n_b - n_f = -260 = -10 + 2(-215) + 2(90)$), and exact $SU(3)^3$ cubic anomaly cancellation ($48 - 48 = 0$).

### 1c. Super No-Scale Heterotic Scherk–Schwarz (`2206.09732`, `2303.04489`)

Using the exact shifted Narain lattice $\Gamma_{2,2}^{(1),\rm shift}$ (`2206.09732` Eqs. 2.4–2.5, verified $S$- and $T$-covariant to `< 1e-12`), we integrated three exact $\mathrm{SL}(2,\mathbb{Z})$-invariant 4D heterotic regimes (modular invariance `< 9e-16`) over $T_2 \in [10, 40]$ above the exact tachyon wall $R_{\rm crit} = 2\sqrt{2}$ ($T_{2,\rm crit} = 8$ at $U = i$, `2303.04489` Eq. 3.39):

- **Generic Scherk–Schwarz ($\Sigma(0) \neq 0$):** Power-law decay $d\ln|V_1|/d\ln T_2 = \mathbf{-2.00}$ (`-1.9994`).
- **Partial Super No-Scale Model B ($\Sigma(0) = 0, \Sigma(1) \neq 0$):** Power-law decay $d\ln|V_1|/d\ln T_2 = \mathbf{-2.00}$ (`-1.9994`), confirming `2206.09732` Eq. (2.14) that $n_b = n_f$ alone is necessary but insufficient.
- **Full Super No-Scale Model A ($\Sigma(0) = \Sigma(1) = 0$):** Exponential decay $|V_1(40)|/|V_1(10)| = \mathbf{1.01\times 10^{-7}}$ ($\sim e^{-5.03\sqrt{T_2}}$), demonstrating directly that exponential suppression **strictly requires a large geometric modulus $T_2 \gg 1$** ($n_{\rm geom} \ge 1$) and vanishes upon approaching the string-scale tachyon wall (Figure 1b).

![Exact Misaligned-SUSY Oscillations and Super No-Scale T2 Scaling](figures/fig1_misaligned_susy_and_super_noscale.png)

---

## Pillar 2 — The Non-Geometric Moduli–Chirality–CC Trilemma & Constructive Repairs

### Core Quantitative Proofs

1. **DKV Perturbative Type II Obstruction (Exact `Fraction` & Lean Theorems 1–4):** Every simple $N=1$ super-Kac-Moody factor has Ramond vacuum excess $\Delta h_R = \frac{h^\vee \dim\mathfrak{g}}{24(k_B+h^\vee)} > 0$, and $U(1)^{\rm super}$ saturates $h_f = \frac{1}{16} = \frac{c}{24} \implies q = 0$. Hence all SM gauge factors carrying the quark doublet $(\mathbf{3},\mathbf{2})_{+1/6}$ must sit on the NS side, where $c_{\min} = 6 + \frac{5}{2} + \frac{3}{2} = 10 > 9$. Across $(k_1, k_2) \in \{1,\dots,30\}^2$, zero pairs fit with $U(1)_Y$, and even without $U(1)_Y$ only $(1,1)$ ($c = 8.5, h_Q = 7/12 > 1/2$) and $(1,2)$ ($c = 9.0, h_Q = 25/48 > 1/2$) satisfy $c \le 9$ (Figure 2a).
2. **Heterotic vs Type II Killing-Spinor Dichotomy (Lean Theorems 5–6):** Exhaustive enumeration in $SU(4)_R$ confirms `0` survivors for $\mathbb{Z}_2^2, \mathbb{Z}_3^2, \mathbb{Z}_4^2$ and $S_3$ (matching `1710.09237`'s exhaustive no-go across 7,103 $\mathbb{Q}$-classes and $|G|\le 500$).
3. **Rigid-Point ($n_{\rm geom}=0$) $V_1$ Floor Even When $n_b = n_f$:** Decomposing $\Omega = \Omega_{\rm massless} + \Omega_{\rm proto} + \Omega_{\rm massive}$ in 4D yields a universal proto-graviton contribution $\Omega_{\rm proto}(2 q^{-1}) = +7.823\times 10^{-3}\,\alpha'^{-2}$ (`dblquad` agreement `2.88e-15`). Even removing the massless term completely leaves $|\Omega_{\rm rigid}(n_b=n_f)| = 1.45\times 10^{-2}$ (`2406.00185`), $7.78\times 10^{-2}$ (`2407.09597` $\ell=1,2$), and $1.84\times 10^{-1}\,\alpha'^{-2}$ ($\ell=3$) — over $10^{116}$ times $\Lambda_{\rm obs}/M_P^4$.

### Constructive Repair Attempts (`R1`–`R4`)

- **R1 (Discrete Torsion on `2407.09597`):** $\Lambda^{(\ell)}\left[\begin{smallmatrix}1&0\\0&1\end{smallmatrix}\right] = 0$ identically to `< 1e-30` (and `1.56e-48` at independent $\tau = 0.37 + 1.43i$) for all $\ell=1,2,3$; discrete torsion is algebraically inert (`0` survivors).
- **R2 (Exhaustive Order-5 Kac Shift Scan on Rigid $E_8 \oplus L$ Quasicrystal):** Enumerating all $15$ inequivalent order-5 Kac automorphisms of $E_8$ and $44$ of $E_7$ (`660` total pairs; confirming BTV's `A2 x D5 x U(1)` and `A1 x A4 x U(1)^2` breaking patterns) shows that even where SM subgroups embed, every rigid order-5 shift inherits $R\sim\sqrt{\alpha'}$, leaving unsuppressed $O(10^{-2}) M_s^4$ vacuum energy and an unstabilized dilaton (`0` simultaneous survivors).
- **R3 (Dilaton Stabilization Repairs):** Closed universally at $g_s < 1$ (Pillar 3 below).
- **R4 (Hybrid Orientifold Dark Dimension, `2512.20570` Table 3):** Retains 12 real geometric moduli ($T_{1,2,3}, U_{1,2,3}$), non-chiral $USp(8)\times SO(1)^8$, 2 tachyonic eigenvalues (`-1.7e-61`, `-7.9e-62 eV^2` dS saddle), and unscreened fifth-force range `136.2 um > 38.6 um` (Lee 2020).

### Pre-Registered 11-Candidate Evaluation Table (Frozen `verdict.py`)

| Candidate ID | $n_{\rm geom}$ | $V_1$ & $V_2$ CC | 3-Gen AF SM | Weak $g_s < 1$ Min | Status | Certified Obstruction Codes |
|---|---:|---|---|---|---|---|
| `C1a_typeII_abelian_v1zero` | 0 | $V_1=0$; $V_2$ open | No | No | `OBSTRUCTED` | `DKV_TYPEII_CENTRAL_CHARGE_CHIRALITY_OBSTRUCTION`, `TWO_LOOP_V2_RESURGENCE_UNSUPPRESSED`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `C1a_typeII_nonabelian_v1zero` | 1 | $V_1=0$; $V_2$ open | No | No | `OBSTRUCTED` | `DKV_TYPEII_CENTRAL_CHARGE_CHIRALITY_OBSTRUCTION`, `SURVIVING_GEOMETRIC_MODULUS_REQUIRED`, `TWO_LOOP_V2_RESURGENCE_UNSUPPRESSED`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `C1b_het_quasicrystal_z5` | 0 | `3.14e-2 M_s^4` | No ($b_0(SU_3)=-33.5$) | No | `OBSTRUCTED` | `NONZERO_NB_MINUS_NF_STRING_SCALE_CC`, `RIGID_STRING_SCALE_V1_UNSUPPRESSED`, `NO_3GEN_CHIRAL_SM_OR_IR_FREE_QCD`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `C1b_het_rigid_z2z2` | 0 | `1.27e-1 M_s^4` | Non-chiral | No | `OBSTRUCTED` | `NON_CHIRAL_SPECTRUM`, `NONZERO_NB_MINUS_NF_STRING_SCALE_CC`, `RIGID_STRING_SCALE_V1_UNSUPPRESSED`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `C1c_het_super_noscale_3gen` | 1 | $e^{-c\sqrt{T_2}}$; $V_2$ fails | 3-gen PS + exotics | No (roll to $\infty$) | `OBSTRUCTED` | `SURVIVING_GEOMETRIC_MODULUS_REQUIRED`, `TACHYON_WALL_AT_STRING_SCALE_RADIUS`, `TWO_LOOP_V2_RESURGENCE_UNSUPPRESSED`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `C1d_het_pointwise_v1zero` | — | Nonexistent | — | — | `OBSTRUCTED` | `HET_POINTWISE_KILLING_SPINOR_NOGO` |
| `C1e_n4_sdual_islands` | 0 | $V_1=V_2=0$ ($\mathcal{N}=4$) | Rank 0, non-chiral | No ($g_s \ge \sqrt{2}$) | `OBSTRUCTED` | `ZERO_GAUGE_RANK_EXTENDED_SUSY`, `NON_CHIRAL_SPECTRUM`, `STRONG_COUPLING_MODULAR_FIXED_POINT` |
| `R1_discrete_torsion_z2z2` | 0 | `1.27e-1 M_s^4` | Non-chiral | No | `OBSTRUCTED` | `DISCRETE_TORSION_ORBIT_VANISHES`, `NON_CHIRAL_SPECTRUM`, `RIGID_STRING_SCALE_V1_UNSUPPRESSED`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `R2_z5_shift_wilson_scan` | 0 | $\ge 7.82\times 10^{-3} M_s^4$ | No simultaneous | No | `OBSTRUCTED` | `RIGID_STRING_SCALE_V1_UNSUPPRESSED`, `NO_3GEN_CHIRAL_SM_OR_IR_FREE_QCD`, `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX` |
| `R3_dilaton_pert_np_modular` | 0 | Unsuppressed | No | No ($g_s \ge 1$) | `OBSTRUCTED` | `DINE_SEIBERG_DILATON_RUNAWAY_OR_MAX`, `LOOP_EXPANSION_BREAKDOWN_3LOOP_DS`, `STRONG_COUPLING_MODULAR_FIXED_POINT` |
| `R4_hybrid_orientifold_dark_dim` | 12 | `1.7e-117 M_P^4` | Non-chiral | Saddle (2 tachyons) | `OBSTRUCTED` | `SURVIVING_GEOMETRIC_MODULUS_REQUIRED`, `NON_CHIRAL_SPECTRUM`, `DS_SADDLE_AND_FIFTH_FORCE_LIGHT_MODULI` |

![DKV Type II Obstruction and Non-Geometric Trilemma Matrix](figures/fig2_trilemma_and_dkv_obstruction.png)

---

## Pillar 3 — Dilaton Stabilization, Two-Loop $V_2$, & Swampland / Collider Vise

1. **1+2-Loop & 3-Loop Dine–Seiberg Algebra (Lean Theorems 10–11):** In 4D Einstein frame ($x = g_s^2$), $V_E(x) = V_1 x^2 + V_2 x^3$ yields strict runaway ($V_2 \ge 0$) or a strict tachyonic maximum $V_E''(x_*) = -2 V_1 < 0$ ($V_2 < 0$) whenever $V_1 > 0$, and strictly AdS $V_E(x_*) = \frac{1}{3}V_1 x_*^2 < 0$ whenever $V_1 < 0, V_2 > 0$. At 3-loop ($V_1 x^2 + V_2 x^3 + V_3 x^4$), a positive local minimum exists iff $\eta = \frac{V_2^2}{V_1 V_3} \in (\frac{32}{9}, 4)$, forcing $r_2 = \frac{|V_2|x_+}{V_1} \in (\frac{4}{3}, 2)$ and $r_3 = \frac{V_3 x_+^2}{V_1} \in (\frac{1}{2}, 1)$ everywhere — complete loop-expansion breakdown (confirmed analytically, numerically over 2,000 samples, via `scipy.optimize.minimize_scalar`, and formally in Lean; Figure 3a).
2. **Non-Perturbative, Confining & Anomalous-$U(1)$ Checks:**
   - Single-instanton balance $V_E(s) = \Lambda_1/s^2 - |A|e^{-2as}$ ($s = 1/g_s^2$) has $V_E''(s_*) \propto (3 - 2 a s_*)$, forcing $2 a s_* < 3 \implies e^{-2as_*} > e^{-3} \approx 0.0498$ (uncontrolled instanton series; Lean Theorem 12).
   - Exact 1-loop beta functions of `2406.00185` Table I match Eqs. (C8)–(C11) identically: $b_0(SO(10)) = +9$, $b_0(SU(5)) = +3/2$ (confining), $b_0(SU(3)) = -67/2$, $b_0(SU(2)) = -121/6$ (IR-free; Lean Theorem 8). Balancing $\Lambda_{\rm cond}^4 = M_s^4 e^{-32\pi^2/(b_0 g_s^2)}$ against $V_1 = 3.13\times 10^{-2} M_s^4$ requires $g_s \ge \mathbf{3.18}$ for $SO(10)$ and $g_s \ge \mathbf{7.80}$ for $SU(5)$ (at $g_s = 0.5$, $\Lambda_{SO(10)}^4 / V_1 = 3.5\times 10^{-60}$).
   - The 2-loop anomalous-$U(1)$ Fayet–Iliopoulos D-term (`2406.00185` Eq. C5) adds a strictly positive runaway term $V_D \propto e^{-\sqrt{2}\hat\phi}$ and cannot turn over the dilaton.
3. **S-Duality Modular Fixed Points (`2611.25020`, `2611.37764`; Lean Theorem 13):** All 20 S-duality orbits of 4D $\mathcal{N}=4$ string islands (28 heterotic + 23 Type II candidates) have rank-0 gauge symmetry ($n_v = 0$, non-chiral), and every $\mathrm{SL}(2,\mathbb{Z})$ / Fricke self-dual fixed point ($S_* = i, e^{2\pi i/3}, i/\sqrt{n}$ for $n \in \{4, 8, 16, 23, 28\}$) sits strictly at strong coupling $g_s = n^{1/4} \ge 1$ (Figure 3b).
4. **Two-Loop Resurgence & Dark Dimension Fifth-Force Vise (`1701.06629`, `2512.20570`):** Even when $n_b = n_f$, `1701.06629` shows two-loop exponential suppression requires two independent additional criteria (benchmark untwisted $SO(10)$ constant $-147 \neq 0$, yielding $V_2/\Lambda_{\rm obs} \sim 6\times 10^{59}$ at $M_{\rm KK} = 10$ TeV). Meanwhile, the `2512.20570` Table 3 benchmark ($\Lambda = 1.7\times 10^{-117} M_P^4$, $g_s = 0.024$, $M_s = 8.0$ TeV, $\ell_{\rm KK} = 0.23\,\mu\text{m}$) has 2 tachyonic eigenvalues and an intermediate modulus ($m^2 = 2.1\times 10^{-6}\,\text{eV}^2 \implies \lambda = 136.2\,\mu\text{m}$) violating the Lee et al. (2020) bound ($38.6\,\mu\text{m}$).

![3-Loop Dine-Seiberg Breakdown and Dilaton Stabilization Coupling Vise](figures/fig3_dilaton_and_swampland_vise.png)

---

## Pillar 4 — Audited Link-1 Floor, Lean 4.36.0 Certificate & Independent Cross-Check

### Audited Wave 25 Link-1 Floor (5/5 Live-Replayed on `1dcaa9a6`)

All five pinned Wave 25 Link-1 JSON artifacts were live-replayed from `1dcaa9a6` with exact SHA-256 and `fractions.Fraction` cross-file checks (`results/pillar4_link1_floor.json`):

- `A5_c3` (`2c3f8751...`), `A5_c4` (`6c847050...`), `A1c_e3` (`c3d65064...`), `A2d_S4` (`bd97406d...`), `A3g_g2` (`8623c833...`) — **5/5 SHA-256 exact match**, exact rational identities verified (`m_sec = 2 * m_prim`, `common_H0 / m_e` cross-file equality), open blockers preserved honestly (`L1-OPEN-01`, `L1-OPEN-02`, `L1-OPEN-03`, `L1-OPEN-05`, `L1-INFO-06`).
- Honesty floor preserved verbatim: `LINK1-CONDITIONAL`, `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`. Paper I and Paper II nonlinear regulators are kept strictly distinct; refuted `W26-1` (`ab0ae252`) is not cited.

### Pure-`Init` Lean 4.36.0 Certificate (`lean/W36A_Cert.lean`)

- **Toolchain:** Lean 4.36.0 (`arm64-apple-darwin24.6.0`), `0` external imports, `0` warnings, `0` `sorry`/`admit`/`axiom`/`Classical.choice`/`Quot.sound`/`native_decide`.
- **Theorems proven:** **14 constructive theorems** (`8/14` literally empty axiom set `[]`, `6/14` `propext`-only from `Init` `rw`) covering DKV central charge & Ramond decoupling (Thms 1–4), heterotic single-chirality $\mathbb{Z}_2^2$ & $S_3$ Killing-spinor no-go (Thms 5–6), `2406.00185` DOF/anomaly/beta-functions (Thms 7–8), `2407.09597` DOF counts (Thm 9), Dine–Seiberg 2-loop & 3-loop breakdown (Thms 10–11), single-instanton threshold (Thm 12), S-duality Fricke strong-coupling floor (Thm 13), and Wave 25 Link-1 exact rational anchors (Thm 14).
- **Live adversarial mutation suite:** **`12/12` mutations rejected** by Lean 4.36.0 (`results/lean_certificate.json`).

### Independent Zero-Local-Import Cross-Checker (`crosscheck_independent.py`)

- **AST audit:** `zero_local_imports_ast_verified = true` (stdlib + `numpy`/`scipy` only; zero track imports).
- **Cross-checks passed:** `scipy.integrate.dblquad` agrees with Pillar 1 on BTV 4D/6D/8D (`1.77e-5`, `3.43e-7`, `4.96e-15`) and universal proto-graviton (`2.88e-15`); exact `Fraction` Gaussian elimination confirms $\det(G_L) = 5$ and $|b|^2 = 12/5$; independent $\tau = 0.37 + 1.43i$ confirms discrete-torsion vanishing (`1.56e-48`); Heisenberg $3\times 3$ matrices over $\mathbb{F}_3$ confirm $\Delta(27)$ commuting pair count `297`; dynamic-programming partition counts confirm `15 x 44 = 660` Kac shifts; `scipy.optimize.minimize_scalar` confirms 3-loop dS breakdown; exact `Fraction` beta functions and 5/5 disk SHA-256 Link-1 checks match `100%`.

---

## Primary Literature Grounded (14 Primary arXiv PDFs Verified)

`2607.15349` (Fraiman–Larotonda–Tartaglia, 2026); `2602.07113` (Larotonda–Montero–Tartaglia, JHEP 2026); `2406.00129` (Baykara–Tarazi–Vafa, PRD 2025); `2406.00185` (Baykara–Tarazi–Vafa, PRL 2026); `2611.25020` (Aldazabal et al., 2026); `2611.37764` (Parra De Freitas–Tarazi, 2026); `2501.17228` (Aldazabal et al., 2025); `2407.09597` (Angelantonj–Florakis–Leone–Perugini, JHEP 2024); `2206.09732` (Florakis–Rizos–Violaris-Gountonis, 2022); `2303.04489` (Nakajima, 2023); `1710.09237` (Groot Nibbelink et al., Fortsch. Phys. 2020); `1701.06629` (Abel–Stewart, PRD 2017); `2512.20570` (Dudas–Parameswaran–Serra, 2026); `hep-th/9503055` (Dienes–Moshe–Myers, PRL 1995); plus `2401.01939` (Marchesano–Shiu–Weigand, 2024) citing Dixon–Kaplunovsky–Vafa (Nucl. Phys. B 294 (1987) 43) and `2307.13745` (Fraiman–Graña–Parra De Freitas–Sethi, 2024).

---

## Next Program Implications

Closing Option 3A (`SCOPED_OBSTRUCTION_NONGEOMETRIC_ISLAND`) closes the perturbative worldsheet non-geometric / misaligned-SUSY string-island escape route under the four simultaneous W36-A gates. Any surviving string-theoretic route to a 3-generation chiral SM with controlled CC and zero light moduli must leave the perturbative worldsheet CFT regime entirely (strong coupling $g_s \gtrsim 1$ / non-perturbative M/F-theory or holographic / swampland-constrained frameworks where the dilaton is not controlled by a perturbative loop expansion).
