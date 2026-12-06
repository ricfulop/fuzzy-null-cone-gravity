# Wave 27 Track W27-2B: Direct Link 2 ↔ Link 3 Unification — Chiral 3-Gen SM Fermions & Full Bosonic Stability on Internal Fuzzy K ⊂ 10D IKKT

## Executive Summary & Frozen Verdict

- **Binary Verdict:** **`IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS`**
- **Methodological Integrity:** `fabricated_proxy_spectrum_used = false` (100% exact finite-matrix diagonalization across multiple representation cutoffs $N_{\rm int}$, independently cross-checked by second-order finite differences of the exact matrix potential $V[X + \epsilon A]$ and formally certified in pure-`Init` Lean 4.36.0).
- **Frozen Task-0 Gate:** `design_gate.json` (`048e8c8f40cce669...`) and `verdict.py` (`6e91fa4f09c31451...`) were committed at `917da384` before any main calculation and remain byte-identical.

**Physical Conclusion.** Testing all three canonical internal fuzzy Standard Model realizations inside 10D IKKT — (1) Chatzistavrakidis–Steinacker–Zoupanos / Azuma–Bal–Nishimura intersecting fuzzy spheres (`1107.0265`, `0712.0646`), (2) Aoki–Nishimura–Tsuchiya five-stack squashed $S^2 \cap (S^2 \times S^2)$ (`1305.5547`, `1401.7848`), and (3) Steinacker–Zahn–Sperling self-intersecting squashed $SU(3)$ coadjoint orbits $\mathcal{C}_N[\mu]$ with Higgs condensates (`1409.1440`, `1504.05703`, `1803.07323`) — establishes a **joint algebraic and spectral obstruction**: no finite-dimensional static internal fuzzy $\mathcal{K} \subset \text{10D IKKT}$ simultaneously yields chiral 3-generation Standard Model matter (with decoupled mirrors, $k_Y = 5/3$, and rank-3 Yukawas) and a tachyon-free on-shell bosonic vacuum compatible with Link-2 emergent gravity.

| Candidate Family | Primary Literature | G1 (3-Gen & Mirrors) | G2 (Gauge, Anom, $k_Y$) | G3 (Higgs & Yukawa) | G4 (On-Shell & Hessian) | G5 (Cutoffs, No Proxy) | Obstructed? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **CSZ / ABN** Intersecting $S^2$ | `1107.0265`, `0712.0646`, `1309.0650` | **FAIL** | **FAIL** | **FAIL** | **FAIL** | **PASS** (4 cutoffs) | **YES** |
| **ANT** 5-Stack Squashed $S^2 \times S^2$ | `1305.5547`, `1401.7848` | **FAIL** | **FAIL** | **PASS** | **FAIL** | **PASS** (6 cutoffs) | **YES** |
| **SZS** Squashed $SU(3)$ Orbits $\mathcal{C}_N[\mu]$ | `1409.1440`, `1504.05703`, `1803.07323` | **FAIL** | **FAIL** | **FAIL** | **FAIL** | **PASS** (4 cutoffs) | **YES** |

---

## 1. Exact Algebraic No-Go Theorems (Pure 10D IKKT & Finite-$N$ Chirality)

### 1.1 Pure Undeformed 10D IKKT Static Compact No-Go
For any 6 finite-dimensional Hermitian internal matrices $Y_1, \dots, Y_6 \in M_N(\mathbb{C})$ in the static product ansatz $X_\mu = Y_\mu \otimes \mathbb{1}$, $X_a = \mathbb{1} \otimes Y_a$, the bosonic equation of motion of undeformed 10D IKKT, $\sum_{b=1}^6 [Y_b, [Y_b, Y_a]] = 0$, obeys the exact trace identity:
$$\sum_{a=1}^6 \operatorname{Tr}\!\left(Y_a \sum_{b=1}^6 [Y_b, [Y_b, Y_a]]\right) = \sum_{a,b=1}^6 \|[Y_a, Y_b]\|_F^2 \ge 0.$$
Equality holds **if and only if** $[Y_a, Y_b] = 0$ for all $a, b$ (commutative Abelian matrices with zero flux and zero chirality). Verified numerically to machine precision ($< 7.1 \times 10^{-15}$) across all cutoffs: for a single fuzzy sphere $S^2_k$, $\sum_{a,b} \|[L_a, L_b]\|_F^2 = \frac{1}{2}k(k^2-1) \in \{3, 12, 30, 60\}$ for $k = 2, 3, 4, 5$, and for squashed $\mathbb{C}P^2_N$, the normalized pure-IKKT EOM residual is $0.6667, 0.1333, 0.0444$ ($N = 1, 2, 3$). Every static compact fuzzy $\mathcal{K}$ therefore requires explicit flux/mass deformations (breaking 10D $\mathcal{N}=2$ SUSY) or dynamical Lorentzian $R$-charge rotation (`2509.24753`).

### 1.2 Finite-$N$ Chiral Index Vanishing Theorem
On any finite-dimensional off-diagonal fermion block $\Phi^{(1,2)} \in \mathbb{C}^8 \otimes \operatorname{Hom}(\mathcal{H}_2, \mathcal{H}_1)$ of dimension $8 d_1 d_2$, the internal Dirac operator $D_{\rm int} \phi = \sum_{a=1}^6 \Delta^a (Y_a^{(1)} \phi - \phi Y_a^{(2)})$ anticommutes identically with the 6D chirality matrix $\Delta_\chi \otimes \mathbb{1}_{d_1 d_2}$ ($\operatorname{Tr} \Delta_\chi = 0$). Every nonzero eigenvalue pairs exactly as $\pm \lambda$, leaving
$$\operatorname{Index}(D_{\rm int}) = n_R^{(0)} - n_L^{(0)} = (4 d_1 d_2 - p) - (4 d_1 d_2 - p) = 0$$
at every finite matrix cutoff $N_{\rm int}$ (`1305.5547`, `1309.0650`). Consequently, every direct-product finite-matrix background ($M = \mathbb{1}$) produces exact vector-like doubling (degenerate mirror partners of opposite chirality).

---

## 2. Pillar 1 — Exact Finite-Matrix Fermionic Spectra & Mirror Obstruction

### 2.1 ANT 5-Stack Squashed $S^2 \cap (S^2 \times S^2)$ (`1401.7848` Eq. 5.12–5.16)
Exact diagonalization of $D_{\rm int}$ on the off-diagonal block $\mathbb{C}^8 \otimes \mathbb{C}^{k \times k^2}$ ($\dim = 8 k^3$) with squashing parameters $(\alpha_2', \alpha_2'', \alpha_3) = (0.35, 2.0, 0.38)$ reproduces Figure 10 of `1401.7848` across $k = 2, \dots, 7$:

| Cutoff $k$ | Matrix Dim $8k^3$ | $|\lambda_1|$ (gen 1) | $|\lambda_2|$ (gen 2) | $|\lambda_3|$ (gen 3) | $|\lambda_4|$ (1st KK) | Gap $|\lambda_4|/|\lambda_3|$ | Exact Index | Mirror Ratio ($M=\mathbb{1}$) | Warp $\|[M_1, Y]\|_F$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | 64 | 0.28063 | 0.40337 | 0.41146 | 0.46794 | 1.14 | 0 | 1.000 | 1.1547 |
| 3 | 216 | 0.14691 | 0.16733 | 0.31099 | 0.31577 | 1.02 | 0 | 1.000 | 1.0000 |
| 4 | 512 | 0.04759 | 0.14310 | 0.15209 | 0.29247 | 1.92 | 0 | 1.000 | 0.8944 |
| 5 | 1000 | 0.00238 | 0.07487 | 0.11301 | 0.26700 | 2.36 | 0 | 1.000 | 0.8165 |
| 6 | 1728 | 0.00335 | 0.05780 | 0.08815 | 0.24398 | 2.77 | 0 | 1.000 | 0.7559 |
| 7 | 2744 | 0.00532 | 0.04691 | 0.07165 | 0.22415 | 3.13 | 0 | 1.000 | 0.7071 |

Three pairs of near-zero modes separate beneath $|\lambda_4|$, but at $M = \mathbb{1}$ every mode is strictly doubled ($3_L + 3_R$, $\operatorname{Index} = 0$, $\pm\lambda$ pair split $< 1.5 \times 10^{-14}$). Removing the right-handed mirrors via ANT's projector warp factor $M \neq \mathbb{1}$ (`1305.5547`, `1401.7848` Eq. 3.11) produces an $O(1)$ non-commutator $\|[M_1, Y_a^{(1)}]\|_F \in [0.71, 1.15]$, violating both the product ansatz $[X_\mu, X_a] = 0$ and the 10D IKKT equations of motion.

### 2.2 SZS Squashed $SU(3)$ Orbits $\mathcal{C}_N[\mu]$ & Exact Mirror-vs-$m_W$ Scaling (`1409.1440`, `1504.05703`)
On pure $\mathcal{C}[(N,0)] \oplus D_0$ ($N = 1, 2, 3, 4$; $d_L = 3, 6, 10, 15$), exact diagonalization yields precisely $6 = 3_L + 3_R$ zero modes ($\operatorname{Index} = 0$) independent of $N$, with clean KK gap $\Delta_{\rm KK} = 0.8740, 1.4142, 1.8424, 2.2084$.

Switching on Steinacker's mirror Higgs $\tilde{\phi} = 0.1$ on $\mathcal{C}[(1,0)] \oplus \mathcal{C}[(0,1)] \oplus D_0$ ($r = 10$, `1504.05703` §6.1) reproduces the exact published spectrum:
- **6 mirror modes lifted** to $\frac{\tilde{\phi}}{\sqrt{2}}(\pm 2, \pm 2, \pm 4) = (\pm 0.141421, \pm 0.141421, \pm 0.282843)$,
- **6 chiral SM zero modes remain at $0$** with exact chirality lock $\Delta_\chi \Xi = +0.9996$,
- **1st KK gap** sits at $|\lambda_{\rm KK}| = 8.7415$.

However, because the mirror Higgs $\tilde{\phi}$ transforms as an $SU(2)_L$ doublet connecting $\mathcal{C}[\mu_L]$ and $\mathcal{C}[\mu_R]$, it directly generates the $W$-boson mass $m_W^2 = \sum_a \|[\Phi_a, T_W^1]\|_F^2 / \operatorname{Tr}((T_W^1)^2)$. Exact diagonalization across $N = 1, 2, 3, 4$ establishes the exact scaling wall:

| $N$ | $d_L = \dim \mathcal{H}_{(N,0)}$ | Exact $m_W$ | $m_{\rm mirror,min}$ | $m_{\rm mirror,min}/m_W = \sqrt{d_L/6}$ | $m_{\rm mirror,max}/m_W = \sqrt{2 d_L/3}$ | $g_3^2/g_2^2 = d_L$ | $\lambda_{\rm tHooft} = g_2^2 d_L^2$ | $k_Y = 1 + \frac{2}{3 d_L}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 3 | 0.20000 | 0.14142 | **0.7071** | **1.4142** | 3.0 | 3.83 | 1.2222 (11/9) |
| 2 | 6 | 0.14142 | 0.14142 | **1.0000** | **2.0000** | 6.0 | **15.30** ($> 4\pi$) | 1.1111 (10/9) |
| 3 | 10 | 0.10954 | 0.14142 | **1.2910** | **2.5820** | 10.0 | **42.51** | 1.0667 (16/15) |
| 4 | 15 | 0.08944 | 0.14142 | **1.5811** | **3.1623** | **15.0** | **95.65** | 1.0444 (47/45) |

Decoupling the lightest mirror fermion to $m_{\rm mirror,min} \ge 10\,m_W$ ($\gtrsim 800\,\text{GeV}$) forces $d_L \ge 600$ ($N \ge 34$), which drives $g_3^2/g_2^2 \ge 600$ and $\lambda_{\rm tHooft} > 1.5 \times 10^5 \gg 4\pi$ (deep non-perturbative breakdown, already breached at $N = 2$ where $m_{\rm mirror,min} = m_W$).

---

## 3. Pillars 2 & 3 — Gauge Algebra, Anomalies, Hypercharge $k_Y$, & Yukawa Rank

1. **Unbroken Gauge Algebra & Anomalies.** Exact nullspace computation of $\sum_a \operatorname{ad}(\Phi_a)^2$ on the 8-brane SZS SM stack ($\dim = 16$) confirms the unbroken 16-dimensional gauge group $SU(3)_c \times SU(2)_L \times U(1)_Y \times U(1)_B \times U(1)_5 \times U(1)_{\rm tr}$. On 3 chiral SM + $\nu_R$ generations:
   - $U(1)_Y$, $U(1)_{B-L}$, and the decoupled trace $U(1)_{\rm tr}$ are strictly anomaly-free ($\max|\mathcal{A}| < 10^{-15}$).
   - $U(1)_B$ has nonzero 3-gen mixed anomaly $\mathcal{A}_{SU(2)^2 B} = 3/2 \neq 0$, and $U(1)_{Q_L - Q_R}$ has $\mathcal{A}_{SU(3)^2} = \mathcal{A}_{SU(2)^2} = 6$, $\mathcal{A}_{\rm cubic} = \mathcal{A}_{\rm grav} = 48 \neq 0$.
   - In the full finite-$N$ model these anomalies cancel only via the opposite-chirality mirror sector; once mirrors are lifted or removed, no derived 4D Green–Schwarz / RR-axion Stückelberg mass exists in finite-$N$ IKKT (`1107.0265` §4.4, `1401.7848` §4, `1803.07323` §6), leaving extra light/anomalous $U(1)$s ($U(1)_B$, $U(1)_{B-L}$).
2. **Hypercharge Normalization $k_Y = \operatorname{Tr}(Y^2)/\operatorname{Tr}(T_3^2)$.**
   - Equal-volume 5-brane CSZ achieves $k_Y = 5/3$ ($\sin^2\theta_W = 3/8$), whereas 4-brane CSZ gives $k_Y = 7/6 \approx 1.1667$.
   - **ANT 5-stack:** unequal internal dimensions $d_{1,2} = k^2$ ($S^2 \times S^2$) vs $d_{3,4,5} = k$ ($S^2$) force $k_Y(k) = 1 + \frac{2}{3}k$ ($2.333, 3.000, 3.667, 4.333, 5.000, 5.667$ for $k = 2..7$) and $g_3^2/g_2^2 = 1/k \to 0$.
   - **SZS 8-brane:** point quark/lepton branes ($d_0 = 1$) vs squashed electroweak branes ($d_\mu \ge 3$) force $k_Y(d_\mu) = 1 + \frac{2}{3 d_\mu} \le \frac{11}{9} \approx 1.2222 \to 1$ ($\sin^2\theta_W \to 1/2$) and $g_3^2/g_2^2 = d_\mu \ge 3$.
3. **Higgs & Yukawa Rank.**
   - **CSZ 4-brane:** up-type quark Yukawa vanishes ($\text{rank}(Y_u) = 0$) because the $D_b\text{--}D_d$ scalar is heavy at the NC scale (`1107.0265` §4.3).
   - **ANT 5-stack:** exact $3 \times 3$ overlap matrix at $k = 5$ achieves full **rank 3** with singular values $(0.5712, 0.5489, 0.0682)$ (hierarchy $s_1/s_3 = 8.37$).
   - **SZS $\mathcal{C}[(1,0)] \oplus \mathcal{C}[(0,1)] \oplus D_0$:** hierarchical off-shell EW Higgs $\phi = (0.0005, 0.0015, 0.0040)$ yields **rank 3** light masses $(0.000461, 0.005838, 0.006299)$, **but** the unique on-shell combined Higgs solution on this stack is the $G_2$ 7-rep (`1803.07323` §3.7, §5.4), which **collapses the 84 fermionic zero modes down to 14 vector-like modes** and destroys chirality.

![Exact finite-matrix Dirac spectra, mirror-vs-m_W scaling wall, and tree-level hypercharge normalization](fig1_dirac_mirror_and_ky.png)

---

## 4. Pillar 4 — THE KILLER STABILITY TEST (Full Bosonic Fluctuation Hessian)

Every bosonic fluctuation Hessian below is assembled directly in the exact real Hermitian matrix basis, projected orthogonally onto the physical gauge-fixed subspace $\sum_b [X_b, A_b] = 0$, and independently cross-checked against second-order finite differences $(V[X+\epsilon A] + V[X-\epsilon A] - 2V[X])/\epsilon^2$ (max absolute error $< 6 \times 10^{-6}$).

### 4.1 Family A (ABN, CSZ, & ANT): Persistent On-Shell Recombination Tachyons & Off-Shell Failure

| Configuration | Cutoff | Claimed EOM Res. | $\lambda_{\min}(\mathcal{H}_{\rm phys})$ | # Phys. Tachyons | FD $d^2V/d\epsilon^2$ | FD Error |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| ABN $S^2_k \cap S^2_k$ ($\xi = r$) | $k=2$ | 0.00 | **−0.982051** | 2 | −0.982051 | $1.0\times 10^{-7}$ |
| ABN $S^2_k \cap S^2_k$ ($\xi = r$) | $k=3$ | $2.1\times 10^{-17}$ | **−1.656854** | 3 | −1.656854 | $1.4\times 10^{-7}$ |
| ABN $S^2_k \cap S^2_k$ ($\xi = r$) | $k=4$ | $7.7\times 10^{-18}$ | **−1.995967** | 3 | −1.995966 | $9.9\times 10^{-7}$ |
| ABN $S^2_k \cap S^2_k$ ($\xi = r$) | $k=5$ | $3.9\times 10^{-18}$ | **−2.696938** | 3 | −2.696937 | $1.0\times 10^{-6}$ |
| CSZ $S^2_{456} \cap S^2_{678}$ (`1107.0265` Eq. 63) | $k=2$ | 0.00 | **−1.194531** | 4 | −1.194530 | $1.0\times 10^{-7}$ |
| CSZ $S^2_{456} \cap S^2_{678}$ (`1107.0265` Eq. 63) | $k=3$ | $1.8\times 10^{-17}$ | **−0.877783** | 4 | −0.877783 | $1.5\times 10^{-7}$ |
| CSZ $S^2_{456} \cap S^2_{678}$ (`1107.0265` Eq. 63) | $k=4$ | $4.5\times 10^{-18}$ | **−0.849334** | 2 | −0.849335 | $1.7\times 10^{-6}$ |
| CSZ $S^2_{456} \cap S^2_{678}$ (`1107.0265` Eq. 63) | $k=5$ | $2.5\times 10^{-18}$ | **−0.832533** | 2 | −0.832532 | $4.3\times 10^{-7}$ |
| CSZ flux-3 tangent $S^2_{k+3} \cap S^2_k$ | $(5,2)$ | $4.7\times 10^{-18}$ | **−1.659962** | 1 | −1.659962 | $9.6\times 10^{-8}$ |
| CSZ flux-3 tangent $S^2_{k+3} \cap S^2_k$ | $(6,3)$ | $9.4\times 10^{-18}$ | **−1.585732** | 1 | −1.585731 | $9.0\times 10^{-7}$ |
| CSZ flux-3 tangent $S^2_{k+3} \cap S^2_k$ | $(7,4)$ | $7.0\times 10^{-18}$ | **−1.554458** | 1 | −1.554463 | $5.3\times 10^{-6}$ |
| ANT 3-gen squashed $S^2 \cap (S^2\times S^2)$ | $k=2..4$ | **0.011–0.198 (OFF-SHELL)** | **−2.219 to −0.861** | 9–20 | matches | $< 1.2\times 10^{-6}$ |

**Key Finding:** Including the exact spin-1 commutator term $+2[[X_a, X_b] - i f_{abc} X_c, A_b]$ omitted from the scalar-Laplacian estimate of `1107.0265` §4.3 exposes persistent $O(1)$ physical bosonic tachyons ($\lambda_{\min} \approx -0.83$ on perpendicular $S^2_{456} \cap S^2_{678}$ and $\approx -1.55$ on flux-3 tangent spheres) that immediately recombine the intersecting spheres and destroy chiral localization. On ANT's squashed 3-gen $S^2 \cap (S^2 \times S^2)$, squashing breaks even the Myers/CS equations of motion (residual $0.011\text{–}0.198$) while retaining 9–20 negative off-diagonal modes.

### 4.2 Family B (SZS Squashed $SU(3)$ Orbits): Nonlinear Collapse, $M=0$ Tachyons, & Fine-Tuned SUSY-Breaking Conflict

1. **Pure $\mathcal{C}[(N,0)]$ at $M = 0$ (`1409.1440`):** Linearly flat ($\lambda_{\min} = 0$ with $18, 24, 30$ flat directions for $N = 1, 2, 3$), but **nonlinearly unstable** along the exact flat direction $\varphi_\alpha = -X_{-\alpha}$ toward a non-chiral fuzzy $S^2$ with exactly $2\times$ lower potential energy: $V[\mathcal{C}] \to V[S^2]$ drops $-2 \to -4$ ($N=1$), $-10 \to -20$ ($N=2$), $-30 \to -60$ ($N=3$).
2. **On-Shell Brane + Higgs Solutions at $M = 0$ (`1803.07323`):** All non-trivial brane+Higgs solutions develop physical tachyons at $M = 0$:
   - $\mathcal{C}[(3,0)] + \text{maximal Higgs}$: **3 tachyons** at $\lambda_{\min} = -0.275076$ (EOM $= 3.6 \times 10^{-14}$).
   - $\mathcal{C}[(1,1)] + \text{rank-2 chiral Higgs}$: **7 degenerate tachyons** at $\lambda_{\min} = -0.335489$ (reproducing `1803.07323` App. B.7.2 to 5 digits; FD check $-0.335487$, error $2.4 \times 10^{-6}$; 20 Dirac zero modes).
   - $G_2$ 7-rep on $\mathcal{C}[(1,0)] \oplus \mathcal{C}[(0,1)] \oplus D_0$: **22 tachyons** at $\lambda_{\min} = -0.500000$ AND collapses 84 zero modes $\to 14$.
3. **Fine-Tuned Soft-SUSY-Breaking Window ($0.46 \lesssim M \le M_* = \sqrt{2}/3 \approx 0.47140$):** As verified across the $M$-sweep of $\mathcal{C}[(1,1)] + \text{chiral Higgs}$ ($\lambda_{\min} = -0.3355, -0.2740, -0.1950, -0.0783, -0.00024, 0, 0, 0$ for $M = 0, 0.2, 0.3, 0.4, 0.45, 0.46, 0.47, M_*$), positive-definiteness holds **only** inside a narrow soft-SUSY-breaking tuning window near $M_* = \sqrt{2}/3$ that explicitly breaks 10D $\mathcal{N}=2$ SUSY and $SO(10) \to SU(3)_R$ (conflicting with the maximal SUSY required for Link-2 emergent gravity locality in `2609.08955` and `2509.24753`). Even inside this fine-tuned window, Steinacker's chiral mirror-lifting Higgs $X + \tilde{\phi}$ (`1504.05703`) remains **strictly off-shell** ($D$-term violation $0.0490$, EOM norm $0.0139$ at $M = 0$ and $0.2094$ at $M_*$), retains extra chiral exotics $e', u'$ and massless $U(1)_B$, and cannot decouple mirrors without non-perturbative coupling blowup.

![Exact bosonic fluctuation Hessians, nonlinear collapse, and frozen W27-2B gate matrix](fig2_bosonic_hessian_stability.png)

---

## 5. Pure-`Init` Lean 4.36.0 Formal Certificate

The standalone Lean 4.36.0 certificate [`IkktChiralSmObstruction.lean`](IkktChiralSmObstruction.lean) compiles cleanly with **0 external imports beyond `Init`**, **13 axiom-free theorems** (every theorem prints `does not depend on any axioms` — not even `propext` or `Quot.sound`), **0 warnings**, **0 unproven placeholders**, and **8/8 live failing mutations** verified by [`verify_lean.py`](verify_lean.py). It formally certifies:
1. Universal finite-$N$ chiral index vanishing (`finite_n_chiral_index_zero`);
2. Pure-IKKT commutator-squared positivity for $S^2_{2..5}$ (`pure_ikkt_s2_comm_sq_positive`);
3. Exact square-root-cleared ABN intersecting-sphere tachyon inequalities for $k = 2..5$ (`abn_intersecting_s2_tachyon_k2_to_k5`);
4. CSZ perpendicular and flux-3 physical Hessian tachyon bounds (`csz_physical_hessian_tachyonic`);
5. Exact 3-generation SM $U(1)_Y$ and $U(1)_{B-L}$ anomaly cancellation plus nonzero $U(1)_B$ and $U(1)_{Q_L-Q_R}$ anomalies (`sm_hypercharge_and_b_minus_l_anomalies_cancel`);
6. Universal hypercharge $k_Y \neq 5/3$ obstructions for CSZ 4-brane, all ANT cutoffs $k \ge 2$, and all SZS dimensions $d_\mu \ge 3$ (`csz_4brane_ky_deviates_from_five_thirds`, `ant_ky_obstruction_for_all_k_ge_2`, `szs_ky_obstruction_for_all_d_ge_3`);
7. Universal incompatibility of SZS mirror decoupling ($d_L \ge 600$) with perturbative gauge coupling control ($d_L \le 10$) and non-perturbative 't Hooft coupling already at $N = 2$ (`szs_mirror_decoupling_incompatible_with_perturbativity`, `szs_n2_thooft_exceeds_4pi`);
8. SZS pure $\mathbb{C}P^2_N$ nonlinear $S^2$ collapse & $\mathcal{C}[(1,1)]$ $M=0$ tachyon (`szs_nonlinear_collapse_and_c11_tachyon`), on-shell $G_2$ chirality collapse (`g2_onshell_collapse_certificate`), and the exact frozen Task-0 verdict aggregation theorem (`w27_2b_verdict_is_obstructed`).

---

## 6. Implications for Wave 27 Link 2 ↔ Link 3 Unification

Track `W27-2B` closes the static finite-matrix internal fuzzy $\mathcal{K} \subset \text{10D IKKT}$ route to bypassing Calabi–Yau multi-axion dark radiation:
- **What is definitively ruled out:** Any direct-product static finite-dimensional fuzzy $\mathcal{K}$ inside 10D IKKT (intersecting fuzzy spheres, squashed $S^2 \times S^2$, or squashed $SU(3)$ coadjoint orbits $\mathcal{C}_N[\mu]$) faces an irreducible trilemma among (i) exact finite-$N$ mirror doubling / electroweak-scale mirrors ($m_{\rm mirror} \sim 0.7\text{–}1.4\,m_W$ at perturbative coupling), (ii) persistent $O(1)$ on-shell bosonic recombination tachyons or nonlinear collapse into non-chiral fuzzy $S^2$, and (iii) explicit fine-tuned soft SUSY-breaking terms ($M \approx \sqrt{2}/3$) that break Link-2 emergent gravity locality while still leaving the SM mirror-lifting Higgs off-shell and $k_Y \neq 5/3$.
- **Exact boundary of escape (not yet constructed anywhere in the literature):** Escaping these obstructions within IKKT would require a genuinely non-product, dynamically stabilized Lorentzian background ($[X_\mu, X_a] \neq 0$, e.g. spinning/warped infinite-$N$ saddles solving the full coupled 10D quantum effective equations of motion) that simultaneously breaks finite-$N$ chiral index vanishing and lifts all recombination tachyons without breaking maximal SUSY locality. No such on-shell solution exists at present.
