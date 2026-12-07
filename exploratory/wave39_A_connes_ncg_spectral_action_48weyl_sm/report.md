# Wave 39 Track W39-A: Connes–Chamseddine NCG Spectral Action & 48-Weyl Standard Model

**Frozen Verdict:** `SCOPED_OBSTRUCTION_NCG_SPECTRAL_ACTION` (`integrity_passed = true`)  
**Branch:** `research/wave39-A-connes-ncg-spectral-action-48weyl-sm-2026-12-07`  
**Baseline:** `origin/main` = `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`  
**Frozen Task-0 Commit:** `530115bf9b348259722bbfd8d42660cf4637e10c` (`0`-byte diff on `4/4` Task-0 gate files)  
**Governance Floor:** `LINK1-CONDITIONAL` (`link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`, remote cloud spend `` `$0` ``, `0` tracked cloud runs, single-threaded local CPU only, distinct Paper I and Paper II nonlinear regulators preserved, `3/3` quarantined commits verified non-ancestors).

---

## Executive Summary

Track W39-A audits the Connes–Chamseddine Noncommutative Geometry (NCG) spectral action coupled to the `48`-Weyl Standard Model (`+ 3 nu_R`) across four independent pillars:

1. **Pillar 1 (Exact Kinematic & Heat-Kernel Verification — Constructive Algebraic Success):** We explicitly construct the $96 \times 96$ matrix representation of $\mathcal{A}_F = \mathbb{C} \oplus \mathbb{H} \oplus M_3(\mathbb{C})$ on $\mathcal{H}_F = \mathbb{C}^{96}$ (`3` generations $\times$ `32` particle/antiparticle states, `48` Weyl fermions $+ 3\nu_R$, KO-dimension `6 mod 8`) and verify all axioms (Hermiticity, $J_F^2 = +I$, $J_F D_F = +D_F J_F$, $J_F \gamma_F = -\gamma_F J_F$, $\{D_F,\gamma_F\}=0$, order-zero and order-one over all `576` algebra basis pairs) to exact machine zero (`0.0`), while verifying that a left-handed Majorana term violates order-one (`1.0`). Unimodularity $\det_{\mathcal{H}_F}(u) = (\lambda \det m)^{12} = 1$ yields the exact SM hypercharges on all `96` states, exact cancellation of all four gauge–gravitational anomalies ($\operatorname{Tr}_L Y = \operatorname{Tr}_L Y^3 = \operatorname{Tr}_L(T_a^2 Y) = \operatorname{Tr}_L(T_c^2 Y) = 0$), and exact GUT normalization $\frac{5}{3}$. We verify nonvanishing internal spectral torsion ($|\mathcal{T}| = 2.9140$) and exact differential-calculus blindness to the Majorana block $D_R$ (`[D_R, pi(a)] = 0`, Dąbrowski–Mukhopadhyay–Požar `2511.08159`). Exact Gilkey Seeley–DeWitt coefficients $(a_0, a_2, a_4)$ match Chamseddine–Connes–Marcolli (`hep-th/0610241` Thm. 3.13) and are independently verified from bare Dirac eigenvalues on $S^2(r_1) \times S^2(r_2)$ to relative error `4.79e-17`.
2. **Pillar 2 (Phenomenology, Sub-Planckian Spin-2 Ghost/Tachyon & Cosmological Constant — Proved Obstructions):**
   - **Gauge Unification & Higgs Sector:** At 2-loop, minimal SM gauge couplings miss exact unification $g_3 = g_2 = \sqrt{5/3}\,g_1$ by a **`3.423`-decade** triangle ($\Lambda_{12} = 10^{13.037}\text{ GeV}$ vs $\Lambda_{23} = 10^{16.461}\text{ GeV}$, `10.89%` midpoint spread). Minimal CCM predicts $m_H \in [157.8, 190.2]\text{ GeV}$ (`> 32 GeV` above $125.11\text{ GeV}$), while pure SM 2-loop running from $125.11\text{ GeV}$ drives $\lambda_H(\mu) < 0$ at $\mu_{\rm inst} = 10^{10.084}\text{ GeV}$. While spectral Pati–Salam (`1507.08161`) repairs gauge unification at $m_R \sim 10^{11}\text{--}10^{13}\text{ GeV}$ (by dropping the order-one condition) and the $\sigma$-singlet threshold shift (`1208.1030`) can reconcile $m_H = 125.11\text{ GeV}$ and vacuum stability for $M_\sigma < \mu_{\rm inst}$, Besnard's $B-L$ spectral extension (`2012.11196`) is algebraically obstructed ($\lambda_1/\lambda_2 \le 1/2 < 1$ identically, violating $\lambda_2 < \lambda_1$).
   - **Gravitational Weyl-Squared Obstruction (Irreducible):** In standard Riemannian curvature ($R_{\rm std} > 0$ on $S^4$), the $a_4$ Weyl-squared coefficient is $\alpha_0^{\rm Eucl} = -\frac{3 f_0}{10\pi^2} = -\frac{3}{20 g_{\rm unif}^2} < 0$ in Euclidean signature and strictly positive $\alpha_0^{\rm Lor} = +\frac{3 f_0}{10\pi^2} = +\frac{3}{20 g_{\rm unif}^2} > 0$ in Lorentzian $(-,+,+,+)$ signature. In **both** the literal bare CCM sign (residue-$-1$ spacelike **tachyonic spin-2 ghost** with Euclidean action unbounded below, noted in `hep-th/9606001` p. 14 and yielding CCM Fig. 4's $\eta < 0$ UV Landau pole) and the flipped standard Stelle sign (residue-$-1$ timelike massive spin-2 ghost), the pole scale is strictly **sub-Planckian**: $M_2 = \sqrt{5/3}\,g_{\rm unif} M_P \in [0.66, 0.76]\,M_P$ across all SM and Pati–Salam benchmarks (dropping to `0.32 M_P` at $m_Z$ under 1-loop gravity + 48-Weyl SM RG running with $\beta_\eta^{\rm tot} = \frac{109}{6}$). In the Stelle sign, tree-level exchange $g_2 = -2/(M_2^2 M_P^2)$ breaches audited Wave 25 `A1c`'s pure-$g_2$ floor $-3243/125$ whenever $M/M_2 > \sqrt{3243/250} = \mathbf{3.601666}$ (matching `W35-C2` identically).
   - **Cosmological Constant Obstruction (Irreducible):** Combining CCM Lemma 5.4 ($\gamma_0 \ge \frac{45}{\pi^2} f_4 \Lambda^4$), Cauchy–Schwarz for any non-increasing positive cutoff ($f_2^2 \le f_0 f_4$), Newton's constant ($8 f_2 \Lambda^2 \ge \pi^2 M_P^2$), and gauge normalization ($2 g_{\rm unif}^2 f_0 = \pi^2$) proves a **scale-$\Lambda$-independent Planckian lower bound**: $\rho_{\Lambda,\rm bare}^{\rm CCM} \ge \frac{45}{32} g_{\rm unif}^2 M_P^4 \approx 1.38 \times 10^{73}\text{ GeV}^4$ (**`+119.73` dex** above $\rho_{\Lambda,\rm obs}$), alongside bare Gaussian-cutoff overshoots of `+104.2` to `+124.5` dex (`10^14 GeV` to $M_{\rm Pl}$), 1-loop $\operatorname{str}[a_0]^{(48)} = -68$ (`+101.9` to `+122.3` dex), and **`0.00` dex** dynamical screening of EW (`+54.67` dex) and QCD (`+43.80` dex) latent heat (including Chamseddine's Nov 2025 Euclidean volume-quantized variant `2511.05909`).
3. **Pillar 3 (Lorentzian Spectral Triples, Nonlocal Barvinsky–Vilkovisky Form Factors & Non-Perturbative Quantization — Proved Obstruction & Open Gap):** While Lorentzian product KO-dimension $(2 + 6) \equiv 0 \pmod 8$ solves fermionic doubling (`hep-th/0608221`), hyperbolic $D_M$ has non-compact resolvent and no Lorentzian bosonic spectral action exists across Barrett (`hep-th/0608221`), twisted (`2002.11700`), Krein Connes–Lott (`2010.04960`, omits gravity), or Chamseddine (`2511.05909`, Euclidean compact / flat-$\mathbb{R}^4$ matrix rules). Worse, retaining the unexpanded spectral action $\operatorname{Tr}\exp(-D^2/\Lambda^2)$ does **not** rescue gravity: the exact Barvinsky–Vilkovisky TT graviton kernel (`1312.2235` Eq. 14) collapses identically to $K_{\rm kin}(z) = (1 + z/4) h(z) - 1$ (verified to `1.05e-80`), which: (i) has a real positive Euclidean tachyonic ghost zero at $z_* = 6.7681241708\dots$ (relative residue `-2.5934`, guaranteed for *every* Laplace-positive cutoff by IVT from $+\frac{f_2}{12} z$ to $-\frac{f_4}{2}$); (ii) hits the non-propagating UV limit $K_{\rm kin}(z) \to -1/2$ (`1312.2235`); (iii) blows up exponentially along the Lorentzian timelike axis as $-\frac{1}{4}\sqrt{\pi s/\Lambda^2}\,e^{+s/(4\Lambda^2)}$ (`log10|K| = 11.49` at $s = 100\Lambda^2$); and (iv) possesses an infinite tower of physical-sheet complex-conjugate zeros ($5$ consecutive pairs certified to `< 2e-80`, spacing $\Delta\operatorname{Im} z \to 8\pi$), hitting `W37-B`'s nonlocal dispersion/complex-pole wall.
4. **Pillar 4 (Audited Wave 25 Floor, Independent Cross-Check & Pure-`Init` Lean 4.36.0 Certificate):** Live SHA-256 and exact `Fraction` replay passed `5/5` pinned audited Wave 25 files on `1dcaa9a6`; AST-verified zero-local-import `crosscheck_independent.py` passed `10/10` independent checks; and Pure-`Init` Lean 4.36.0 (`Wave39AConnesNCGSpectral.lean`) compiled with `0` imports, `0` warnings, `0` forbidden tokens, `0` `Classical.choice` kernel axioms (`#print axioms` verified), `14` proved theorems, and `10/10` live adversarial mutations rejected.

---

## Primary Literature Audit (Verified Against arXiv PDFs)

| Primary Reference | Verified Authors & Title | Key Role in W39-A |
|---|---|---|
| `arXiv:hep-th/9606001v1` | A. H. Chamseddine, A. Connes, *The Spectral Action Principle* | Original spectral action, exact $a_0, a_2, a_4$ (Eqs. 2.24, 3.16), explicit note of spin-2 ghost (tachyon) pole (pp. 13–14). |
| `arXiv:hep-th/0608226v2` | A. Connes, *Noncommutative Geometry and the Standard Model with Neutrino Mixing* | Sole-author KO-dim `6 mod 8` paper solving fermion doubling and generating $\nu_R$ seesaw + exact bosonic action (Eqs. 20–27). |
| `arXiv:hep-th/0610241v1` | A. H. Chamseddine, A. Connes, M. Marcolli, *Gravity and the Standard Model with Neutrino Mixing* | Full CCM paper (ATMP 11, 991): Prop. 2.16 unimodularity hypercharges, Thm. 3.13 & Eq. 4.11–4.12 spectral action, Sec. 5.2 Higgs `~170 GeV`, Sec. 5.5 $\eta < 0$ RG & Landau pole, Lemma 5.4 CC bound. |
| `arXiv:hep-th/0608221v2` | J. W. Barrett, *A Lorentzian version of the non-commutative geometry of the SM* | Lorentzian KO-dim $2 + 6 \equiv 0 \pmod 8$, solves fermionic doubling; explicitly states Lorentzian bosonic spectral action is unknown (p. 11). |
| `arXiv:hep-th/0306138v3` | D. V. Vassilevich, *Heat kernel expansion: user's manual* | Table 1 spin-1/2 Dirac $a_4$ coefficients ($a = -7/2, b = -11 \implies -\frac{1}{20} C^2 + \frac{11}{360} E_4$). |
| `arXiv:1208.1030v2` | A. H. Chamseddine, A. Connes, *Resilience of the Spectral Standard Model* | $\sigma$-singlet field coupled to Higgs (Eqs. 12–20); threshold shift $-\lambda_{h\sigma}^2/\lambda_\sigma$ reconciles $125.1\text{ GeV}$ Higgs & vacuum stability. |
| `arXiv:1301.4687v2` | M. Sakellariadou, *Noncommutative Spectral Geometry: A Short Review* | Early-universe cosmology, Weyl curvature vanishing on FLRW, Higgs mass tension. |
| `arXiv:1312.2235v1` | M. A. Kurkov, F. Lizzi, D. Vassilevich, *High energy bosons do not propagate* | Barvinsky–Vilkovisky resummed TT graviton kernel (Eq. 14, 22–24); UV non-propagation $K_{\rm kin} \to -1/2$. |
| `arXiv:1507.08161v1` | A. H. Chamseddine, A. Connes, W. D. van Suijlekom, *Grand Unification in the Spectral Pati–Salam Model* | Drops order-one to obtain $SU(2)_R \times SU(2)_L \times SU(4)$ (Eq. 24 matching, 4 Higgs scenarios unifying at $m_R \sim 10^{11}\text{--}10^{13}\text{ GeV}$, $\Lambda \sim 10^{15}\text{--}10^{16.8}\text{ GeV}$). |
| `arXiv:1805.00411v1` | F. Lizzi, *Noncommutative Geometry and Particle Physics* | Euclidean compact-manifold requirement, Wick rotation subtleties, Grand Symmetry overview. |
| `arXiv:1902.05306v1` | M. Eckstein, B. Iochum, *Spectral Action in Noncommutative Geometry* | Rigorous heat-kernel/Mellin/pseudodifferential theory of the Euclidean spectral action. |
| `arXiv:1906.09583v2` | A. Devastato, M. Kurkov, F. Lizzi, *Spectral Noncommutative Geometry, Standard Model and all that* | Full review of $a_0, a_2, a_4$ (Eqs. 5.19–5.26), BV resummation (Sec. 5.4), non-renormalizability of unexpanded BSA, and Euclidean–Lorentzian gap (Sec. 10). |
| `arXiv:2002.11700v2` | A. Devastato, M. Filaci, P. Martinetti, D. Singh, *Actions for twisted spectral triple and the transition from the Euclidean to the Lorentzian* | Twisted spectral triple yields $\sigma$ scalar and Lorentzian fermionic action, but no Lorentzian bosonic spectral action (pp. 7–8). |
| `arXiv:2010.04960v3` | F. Besnard, C. Brouder, *Noncommutative geometry, the Lorentzian Standard Model and its B-L extension* | Indefinite Krein triple in Lorentzian signature using Connes–Lott action (explicitly omits gravity, p. 1); Fig. 5 residual $\lambda_1 < 0$ dip when $M_\xi > \mu_{\rm inst}$. |
| `arXiv:2012.11196v1` | F. Besnard, *On symmetry breaking in the B-L extended spectral Standard Model* | Applies spectral action to $U(1)_{B-L}$ extension: proves $\lambda_3 < 2\min(\lambda_1,\lambda_2)$ and $\lambda_2 < \lambda_1$ (Eqs. 37–46) conflict algebraically with $(m_t, m_H)$ and mass splitting. |
| `arXiv:2511.05909v1` | A. H. Chamseddine, *Hearing the Shape of the Universe* | Nov 2025 survey: two-sided Heisenberg relation selecting $M_2(\mathbb{H})\oplus M_4(\mathbb{C})$, Euclidean quantized 4-volume $q(M)\supset\{m\ge 5\}$, and flat-$\mathbb{R}^4$ matrix spectral action (gravity off, p. 83). |
| `arXiv:2511.08159v3` | L. Dąbrowski, S. Mukhopadhyay, F. Požar, *Spectral torsion of the internal NCG of the Standard Model* | Nov 2025 proof of nonvanishing internal spectral torsion $\operatorname{Tr}(uvwD_F)$ (Eq. 39) and differential-calculus blindness to $\Upsilon_R$ (p. 22). |

---

## 1. Pillar 1: Exact Finite Spectral Triple & 48-Weyl Seeley–DeWitt Heat Kernel

Implemented in `exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/p1_spectral_triple_and_heat_kernel.py` (results in `results/p1_results.json`).

### 1.1 Explicit $96 \times 96$ Finite Spectral Triple Verification

On $\mathcal{H}_F = \mathcal{H}_f \oplus \mathcal{H}_{\bar f} = \mathbb{C}^{48} \oplus \mathbb{C}^{48} = \mathbb{C}^{96}$ (`3` generations $\times$ `16` Weyl particles $+ 16$ antiparticles) with algebra $\mathcal{A}_F = \mathbb{C} \oplus \mathbb{H} \oplus M_3(\mathbb{C})$ (real dimension `24`), generic complex $3\times 3$ Yukawa matrices $(Y_\nu, Y_e, Y_u, Y_d)$, and complex symmetric Majorana matrix $M_R = M_R^T$:

| Algebraic / Spectral Axiom | Verified Quantity | Measured Result | Status |
|---|---|---|---|
| Hilbert space & spinor rank | $\dim \mathcal{H}_F$, $N_{\rm Weyl}$, $\dim(\mathbb{C}^4\otimes\mathcal{H}_F)$ | `96`, `48`, `384` | Exact (Lean `thm01`) |
| KO-dimension `6 mod 8` signs | $(\epsilon, \epsilon', \epsilon'')$ | `(+1, +1, -1)` | Exact (`0.0` matrix err) |
| Grading & anticommutation | $\|D_F\gamma_F + \gamma_F D_F\|_\infty$, $\max\|[\gamma_F,\pi(a)]\|_\infty$ | `0.0`, `0.0` | Exact |
| Order-zero (all `576` basis pairs) | $\max_{a,b}\|[\pi(a), J_F\pi(b)^\dagger J_F^{-1}]\|_\infty$ | `0.0` | Exact |
| Order-one (all `576` basis pairs) | $\max_{a,b}\|[[D_F,\pi(a)], J_F\pi(b)^\dagger J_F^{-1}]\|_\infty$ | `0.0` | Exact |
| Negative control ($\nu_L$ Majorana) | $\max_{a,b}\|[[D_{\nu_L},\pi(a)], b^\circ]\|_\infty$ | `1.0` | Correctly rejected |
| Unimodularity determinant | $\max|\det\pi(u) - (\lambda\det m)^{12}|$ | `< 2e-14` | Exact (CCM Prop. 2.16) |
| Hypercharges on all `96` states | $\max|Y_{\rm num} - Y_{\rm SM}|$ | `2.65e-11` | Exact SM table |
| 1-gen anomaly cancellation | $(\operatorname{Tr}_L Y,\; \operatorname{Tr}_L Y^3,\; \operatorname{Tr}_L T_a^2 Y,\; \operatorname{Tr}_L T_c^2 Y)$ | `(0, 0, 0, 0)` | Exact (Lean `thm02`) |
| GUT $U(1)_Y$ normalization | $\sum Y_{\rm weak}^2 / \sum T_3^2$ | `5/3` (`(10/3) / 2`) | Exact (Lean `thm02`) |
| Internal spectral torsion (`2511.08159`) | $|\operatorname{Tr}(w_1 w_2 w_3 D_F)|$ & $\max\|[D_R, \pi(a)]\|_\infty$ | `2.91397`, `0.0` | Nonvanishing; $M_R$-blind |
| Trace check $\operatorname{Tr}(D_F^2)$, $\operatorname{Tr}(D_F^4)$ | Abs. error vs $4a+2c$ and $4b+8e+2d$ | `2.84e-14`, `2.27e-13` | Exact |

### 1.2 Exact Seeley–DeWitt Coefficients $(a_0, a_2, a_4)$ and Bare Eigenvalue Verification

Using Gilkey's Theorem 6.1 (`hep-th/0610241` Eqs. 6.8–6.10; Vassilevich `hep-th/0306138` Table 1) in standard Riemannian curvature convention ($R_{\rm std} = -R_{\rm Gilkey} > 0$ on $S^4$, where $D^2 = \nabla^*\nabla + \frac{1}{4} R_{\rm std} = -(\nabla^2 + E)$ with $E = -\frac{1}{4} R_{\rm std}\mathbf{1}_4$ and $\operatorname{Tr}(\Omega_{\mu\nu}\Omega^{\mu\nu}) = -\frac{1}{2} R_{\mu\nu\rho\sigma}^2$), each 4-component Dirac spinor yields:

$$a_0^{\rm (1\,Dirac)} = \frac{4}{16\pi^2}, \qquad a_2^{\rm (1\,Dirac)} = \frac{1}{16\pi^2}\left(-\frac{1}{3} R_{\rm std}\right), \qquad a_4^{\rm (1\,Dirac)} = \frac{1}{16\pi^2}\left(-\frac{1}{20} C_{\mu\nu\rho\sigma}^2 + \frac{11}{360} E_4 + 0\cdot R^2\right)$$

Independently summing the **exact bare Dirac eigenvalues** $\lambda_k^2 = k^2 \kappa$ (multiplicity $4k$) on the product manifold $S^2(r_1) \times S^2(r_2)$ ($\kappa_i = r_i^{-2}$, $C^2 = \frac{4}{3}(\kappa_1 + \kappa_2)^2$, $E_4 = 8\kappa_1\kappa_2$) at `80`-digit `mpmath` precision reproduces $a_4^{\rm (1\,Dirac)}$ to relative error **`4.79e-17`** (and Euler–Maclaurin recovers $-\frac{1}{20} C^2 + \frac{11}{360} E_4$ algebraically; Lean `thm03`, `thm04`).

Scaling by $N_{\rm internal} = 96$ with CCM cutoff moments $f_4, f_2, f_0$ ($S_{B,4} = 2 f_4 \Lambda^4 a_0 + 2 f_2 \Lambda^2 a_2 + f_0 a_4$) gives the exact Euclidean spectral action (`hep-th/0610241` Thm. 3.13 & Eqs. 4.11–4.12):

$$S_{B,4}^{\rm Eucl} = \int d^4x_E \sqrt{g_E}\left[\gamma_0 - \frac{1}{2\kappa_0^2} R_{\rm std} - \frac{3 f_0}{10\pi^2} C_{\mu\nu\rho\sigma}^2 + \frac{11 f_0}{60\pi^2} E_4 + \frac{1}{4}\left(G_{\mu\nu}^2 + W_{\mu\nu}^2 + B_{\mu\nu}^2\right) + \frac{1}{2}|D_\mu H|^2 - \mu_0^2 |H|^2 + \frac{1}{12} R_{\rm std}|H|^2 + \lambda_0 |H|^4\right]$$

with $\gamma_0 = \frac{1}{\pi^2}(48 f_4 \Lambda^4 - f_2 \Lambda^2 c + \frac{f_0}{4} d)$, $\frac{1}{2\kappa_0^2} = \frac{96 f_2 \Lambda^2 - f_0 c}{24\pi^2}$, $\xi_H = \frac{1}{6}$ (conformal coupling), and gauge normalization $\frac{g_{\rm unif}^2 f_0}{2\pi^2} = \frac{1}{4} \implies f_0 = \frac{\pi^2}{2 g_{\rm unif}^2}$.

---

## 2. Pillar 2: Phenomenology, Gravitational Ghost/Tachyon & Cosmological Constant Crucible

Implemented in `exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/p2_phenomenology_gravity_cc.py` (results in `results/p2_results.json`).

### 2.1 Gauge Unification Mismatch, Pati–Salam Repairs & $B-L$ Obstruction

Integrating the coupled 2-loop SM RGEs (`DOP853`, `rtol=1e-12`, cross-checked by independent pure-Python RK4 to `< 1e-4`) from PDG inputs at $m_Z = 91.1876\text{ GeV}$ ($\alpha_{\rm em}^{-1} = 127.951$, $\sin^2\theta_W = 0.23122$, $\alpha_s = 0.1180$):

| Model / Unification Test | Intermediate Scale $m_R$ [GeV] | Unification Scale $\Lambda$ [GeV] | $g_{\rm unif}$ | Status / Obstruction |
|---|---|---|---|---|
| Minimal CCM 1-loop SM | — | $\Lambda_{12} = 10^{13.06}$, $\Lambda_{23} = 10^{16.82}$ | — | **Misses by `3.76` dex** (`12.14%` spread) |
| Minimal CCM 2-loop SM | — | $\Lambda_{12} = 10^{13.04}$, $\Lambda_{23} = 10^{16.46}$ | `0.548` (mid) | **Misses by `3.42` dex** (`10.89%` spread) |
| Spectral Pati–Salam composite (`1507.08161`) | `4.23e13` (pub `4.25e13`) | `2.42e15` (pub `2.50e15`) | `0.5281` | **Repairs gauge unif.** (drops order-one) |
| Spectral Pati–Salam + $\Sigma_{15}$ (`1507.08161`) | `4.05e13` (pub `4.10e13`) | `5.85e15` (pub `6.30e15`) | `0.5257` | **Repairs gauge unif.** (drops order-one) |
| Spectral Pati–Salam fund. asym. (`1507.08161`) | `1.49e11` (pub `1.50e11`) | `5.56e16` (pub `6.30e16`) | `0.5892` | **Repairs gauge unif.** ($SU(2)_{L,R}$ non-AF) |
| Spectral Pati–Salam fund. L–R (`1507.08161`) | `5.08e13` (pub `5.10e13`) | `2.64e15` (pub `2.70e15`) | `0.5768` | **Repairs gauge unif.** (all non-AF) |
| Spectral $B-L$ extension (`2012.11196`) | $v' \sim 10^{14}$ required | $10^{15}\text{--}10^{18}$ | — | **Algebraically obstructed:** $\lambda_1/\lambda_2 \le 1/2 < 1$ (Lean `thm09`) |

### 2.2 Minimal CCM Higgs Mass (`158–190 GeV`), 2-Loop Vacuum Instability & $\sigma$-Singlet Repair

- **Pure SM 2-loop instability:** Evolving from $m_H = 125.11\text{ GeV}$, $m_t^{\rm pole} = 172.69\text{ GeV}$ ($\lambda(m_t) = 0.12604$, $y_t(m_t) = 0.9355$) drives $\lambda_H(\mu)$ negative at $\mu_{\rm inst} = 10^{10.084}\text{ GeV}$ ($\lambda(10^{17}\text{ GeV}) = -0.01298$), directly contradicting minimal CCM's strictly positive boundary value $\lambda_0(\Lambda) = 4 g^2 \frac{b}{a^2} \ge g^2 > 0$ (Lean `thm10`).
- **Minimal CCM Higgs mass:** Across $\Lambda \in [10^{14}, 10^{17}]\text{ GeV}$ and $n = k_\nu^2/k_t^2 \in \{0, 1\}$, minimal CCM yields $m_H \in [157.82, 166.46]\text{ GeV}$ (with physical $y_t$) and $m_H \in [175.54, 190.20]\text{ GeV}$ (self-consistent CCM Yukawa sum rule) at 2-loop — excluded by `> 32 GeV` (`> 290 sigma`) without an extra scalar.
- **$\sigma$-singlet stabilization (`1208.1030`):** Including the real Majorana singlet $\sigma$ with spectral quartics $(\lambda_h, \lambda_{h\sigma}, \lambda_\sigma)$ produces the tree-level threshold shift $\Delta\lambda = -\lambda_{h\sigma}^2/\lambda_\sigma$. Integrating the coupled 8-variable RGEs confirms that $\sigma$ **does** reconcile $m_H = 125.11\text{ GeV}$ ($n \approx 2.02\text{--}2.08$) and keeps $\lambda_h(\mu) > 0$ up to $10^{17}\text{ GeV}$ when $M_\sigma < \mu_{\rm inst}$ (whereas $M_\sigma = 10^{12}\text{ GeV} > \mu_{\rm inst}$ leaves a residual negative dip just below $M_\sigma$, matching `2010.04960` Fig. 5).

![Gauge coupling unification triangle vs Pati-Salam repair and minimal CCM vs sigma-stabilized Higgs running](figures/fig1_sm_unification_higgs_and_bl_crucible.png)

### 2.3 Exact Gravitational Sector: Weyl-Squared $a_4$, Sub-Planckian Spin-2 Ghost / Tachyon & Wave 25 `A1c` Breach (`W35-C2` Link)

Because the bosonic spectral action $S_B = +\operatorname{Tr} f(D^2/\Lambda^2)$ omits the Grassmann fermion-loop minus sign, its $a_4$ Weyl-squared coefficient has exact Euclidean value $\alpha_0^{\rm Eucl} = -\frac{3 f_0}{10\pi^2} < 0$. Under Wick rotation to Lorentzian $(-,+,+,+)$ signature ($S_L = -\int \sqrt{-g}\,\mathcal{L}_E$), the coefficient of $+C_{\mu\nu\rho\sigma}^2$ is **strictly positive**:

$$\alpha_0^{\rm Lor} = -\alpha_0^{\rm Eucl} = +\frac{3 f_0}{10\pi^2} = +\frac{3}{20 g_{\rm unif}^2} > 0, \qquad M_2 = \frac{M_P}{\sqrt{4|\alpha_0|}} = \sqrt{\frac{5}{3}}\,g_{\rm unif}\, M_P$$

Because $g_{\rm unif} < \sqrt{3/5} \approx 0.7746$ for every perturbative SM and Pati–Salam benchmark, $M_2 < M_P$ is **universally sub-Planckian** (Lean `thm05`, `thm06`):

| Benchmark | $\Lambda$ [GeV] | $g_{\rm unif}$ | $\alpha_0^{\rm Eucl}$ | $\alpha_0^{\rm Lor}$ | Bare $M_2 / M_P$ | 1-Loop RG $M_2(m_Z)/M_P$ (SM48) | $\eta$ Landau Pole $\log_{10}(\mu/\mathrm{GeV})$ |
|---|---|---|---|---|---|---|---|
| SM 2-loop midpoint | `8.59e14` | `0.5481` | `-0.4993` | `+0.4993` | **`0.7076`** | `0.3401` | `20.03` (pure grav) / `18.67` (+SM48) |
| CCM canonical $10^{16}$ | `1.00e16` | `0.5280` | `-0.5381` | `+0.5381` | **`0.6816`** | `0.3229` | `21.55` (pure grav) / `20.08` (+SM48) |
| CCM canonical $10^{17}$ | `1.00e17` | `0.5170` | `-0.5612` | `+0.5612` | **`0.6674`** | `0.3137` | `22.79` (pure grav) / `21.26` (+SM48) |
| Pati–Salam composite | `2.42e15` | `0.5281` | `-0.5378` | `+0.5378` | **`0.6818`** | `0.3266` | `20.93` (pure grav) / `19.46` (+SM48) |
| Pati–Salam fund. asym. | `5.56e16` | `0.5892` | `-0.4321` | `+0.4321` | **`0.7606`** | `0.3270` | `21.23` (pure grav) / `20.05` (+SM48) |

Both sign interpretations are obstructed:
1. **Literal bare CCM sign** ($\alpha_0^{\rm Eucl} < 0 \iff \alpha_0^{\rm Lor} > 0$): The Euclidean TT graviton action $S_E^{(2)} \propto p_E^2(1 - p_E^2/M_2^2)$ is **unbounded below**; the propagator $\frac{1}{s(1 + s/M_2^2)} = \frac{1}{s} - \frac{1}{s + M_2^2}$ carries a **spacelike tachyonic spin-2 ghost** at $s = -M_2^2 < 0$ with relative residue **$-1$** (matching `hep-th/9606001` p. 14), violating physical-sheet analyticity and microcausality below $M_P$, while $\eta = 1/(2\alpha_0^{\rm Eucl}) < 0$ hits a UV Landau pole at $10^{18.7}\text{--}10^{22.8}\text{ GeV}$ (matching CCM Fig. 4).
2. **Standard Stelle sign** ($\alpha_E^{\rm Stelle} = +|\alpha_0| > 0$, e.g. `W35-C2` Scenario 2B): The pole is a **timelike massive spin-2 Stelle ghost** at $s = +M_2^2 < M_P^2$ with relative residue **$-1$**, directly violating on-shell unitarity below $M_P$, and tree-level spin-2 exchange $g_2 = -\frac{2}{M_2^2 M_P^2}$ breaches audited Wave 25 `A1c`'s pure-$g_2$ dispersive positivity floor $g_2 M^2 M_P^2 \ge -\frac{3243}{125}$ whenever $M/M_2 > \sqrt{3243/250} = \mathbf{3.601666}$ (Lean `thm07`, exact match to `W35-C2`).

### 2.4 Cosmological Constant Overshoot & Scale-Independent Cauchy–Schwarz Floor

By CCM Lemma 5.4 (`hep-th/0610241` Eq. 5.38), $\gamma_0 = \frac{1}{\pi^2}\left(48 f_4 - R_k \frac{f_2^2}{f_0}\right)\Lambda^4$ with $1 \le R_k \le N_g = 3$. For **every** non-increasing positive cutoff $f \ge 0$, Cauchy–Schwarz forces $f_2^2 \le f_0 f_4$ (saturated by the step cutoff), yielding $\gamma_0 \ge \frac{45}{\pi^2} f_4 \Lambda^4 > 0$. Combining this with Newton's constant $M_P^2 = \frac{96 f_2 \Lambda^2 - f_0 c}{12\pi^2} \le \frac{8 f_2 \Lambda^2}{\pi^2}$ and gauge normalization $f_0 = \frac{\pi^2}{2 g_{\rm unif}^2}$ proves a **scale-$\Lambda$-independent Planckian lower bound** (formally certified in Lean `thm11`):

$$\rho_{\Lambda,\rm bare}^{\rm CCM} \ge \frac{45}{32}\, g_{\rm unif}^2\, M_P^4 \approx 1.38 \times 10^{73}\text{ GeV}^4 \qquad (\mathbf{+119.73\text{ dex}}\text{ above }\rho_{\Lambda,\rm obs} = 2.546 \times 10^{-47}\text{ GeV}^4)$$

For a Gaussian-moment cutoff ($f_4 = f_0/2$) across $\Lambda \in [10^{14}\text{ GeV}, M_{\rm Pl}]$, the bare quartic term overshoots by **`+104.20` to `+124.55` dex**, the 1-loop 48-Weyl zero-point term ($|\operatorname{str}[a_0]^{(48)}| = 68$) overshoots by **`+101.93` to `+122.27` dex**, and the spectral action supplies **`0.00` dex** dynamical screening of post-inflationary electroweak (`+54.67` dex, $\Delta V_{\rm EW} = \frac{1}{8} m_H^2 v^2$) and QCD (`+43.80` dex, $\Lambda_{\rm QCD}^4$) phase-transition latent heats. Chamseddine's Nov 2025 Euclidean volume-quantization (`2511.05909`) treats $\Lambda^4$ as a kinematic fixed-volume constant (analogous to classical unimodular gravity) and likewise leaves EW/QCD phase-transition screening at `0.00` dex.

---

## 3. Pillar 3: Lorentzian Spectral Triples, Nonlocal BV Graviton Kernel & Quantization Audit

Implemented in `exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/p3_lorentzian_nonlocal_quantization.py` (results in `results/p3_results.json`).

### 3.1 Exact Barvinsky–Vilkovisky Nonlocal Resummation Dilemma (`W37-B` Connection)

Does retaining the full unexpanded cutoff function $S_B = \operatorname{Tr} f(D^2/\Lambda^2)$ avoid the $a_4$ Stelle ghost/tachyon? **No.** Starting from the exact Barvinsky–Vilkovisky TT graviton kernel (`1312.2235` Eq. 14; `1906.09583` Eqs. 5.28–5.30) with $z = p_E^2/\Lambda^2$:

$$K_{\rm kin}(z) = \frac{z}{12} + z^2\left(f_1(z) - \frac{1}{2} f_5(z)\right) = \left(1 + \frac{z}{4}\right) h(z) - 1, \qquad h(z) = \int_0^1 e^{-\alpha(1-\alpha)z}\,d\alpha = \sqrt{\frac{\pi}{z}}\,e^{-z/4}\operatorname{erfi}\!\left(\frac{\sqrt{z}}{2}\right)$$

Verified at `80`-digit `mpmath` precision (`1.05e-80` agreement against direct numerical quadrature; algebraically certified in Lean `thm12`), this exact nonlocal kernel exhibits **four simultaneous obstructions**:

1. **Universal Real Positive Euclidean Tachyon Ghost Zero:** For $f(u) = e^{-u}$, $K_{\rm kin}(z)$ vanishes at $z_* = \mathbf{6.768124170805}$ ($p_E = 2.601562\,\Lambda$) with relative residue **`-2.593363 < 0`** (negative-residue tachyonic ghost). More generally, for *every* Laplace-positive cutoff $f(u) = \int_0^\infty \hat f(\tau) e^{-\tau u}\,d\tau$ ($\hat f \ge 0$), $K_{\rm kin}^{(f)}(z) \sim +\frac{f_2}{12} z > 0$ as $z \to 0^+$ and $K_{\rm kin}^{(f)}(z) \to -\frac{f_4}{2} < 0$ as $z \to +\infty$, so the Intermediate Value Theorem guarantees a real Euclidean tachyon zero for **every** such cutoff (verified explicitly for 2-exponential mixture $z_* = 5.6413$ and power-law $(1+u)^{-4}$ cutoff $z_* = 3.1033$).
2. **Non-Propagating UV Limit (`1312.2235`):** As $z \to +\infty$, $K_{\rm kin}(z) = -\frac{1}{2} + \frac{3}{z} + O(z^{-2})$, giving a constant wrong-sign Euclidean UV propagator $G_E(p_E) \to -2$ (bosons fail to propagate and perturbative QFT is non-renormalizable; `1906.09583` p. 41).
3. **Exponential Lorentzian Timelike Blowup (`W37-B` Dispersion Wall):** Along the physical timelike axis $z = -s/\Lambda^2$ ($s > 0$), $K_{\rm kin}(-s/\Lambda^2) \sim -\frac{1}{4}\sqrt{\pi s/\Lambda^2}\,\exp(+s/(4\Lambda^2))$ (`log10|K| = 11.49` at $s = 100\,\Lambda^2$, exact/Laplace ratio `0.9600`), violating polynomial boundedness required by Froissart–Martin and Wave 25 `A5` dispersion relations.
4. **Infinite Tower of Complex-Conjugate Physical-Sheet Zeros (`W37-B` Complex-Pole Wall):** Five consecutive complex-conjugate pairs certified to `< 2e-80` residual (asymptotic spacing $\Delta\operatorname{Im} z \to 8\pi = 25.1327$):
   - $z_1 = 6.677177 \pm 32.989753 i$ (`|K| = 6.73e-81`)
   - $z_2 = 7.734515 \pm 58.757623 i$ (`|K| = 4.64e-81`)
   - $z_3 = 8.422332 \pm 84.152038 i$ (`|K| = 1.31e-80`)
   - $z_4 = 8.933730 \pm 109.429238 i$ (`|K| = 1.62e-80`)
   - $z_5 = 9.340998 \pm 134.654036 i$ (`|K| = 1.91e-80`)

![Nonlocal BV graviton kernel vs truncated a4, sub-Planckian spin-2 ghost mass and Wave 25 A1c breach, and CC overshoot hierarchy](figures/fig2_gravitational_weyl_ghost_bv_poles_and_cc_vise.png)

### 3.2 Lorentzian Spectral Triples & Non-Perturbative Quantization Matrix

| Framework | Signature / KO-Dim Total | Fermionic Doubling | Lorentzian Bosonic Spectral Action | Non-Perturbative Lorentzian QG Path Integral |
|---|---|---|---|---|
| CCM Spectral Action (`hep-th/9606001`, `0608226`, `0610241`) | Euclidean `(4,0)`, `2 mod 8` | Pfaffian workaround | **No** (Euclidean heat kernel) | **No** |
| Barrett (`hep-th/0608221`) | Lorentzian `(3,1)`, `0 mod 8` | Solved natively | **No** (explicitly open, p. 11) | **No** |
| Twisted Triples (`2002.11700`) | Euclidean $\to$ Lorentzian twist | Solved via twist | **No** (`1906.09583` p. 66) | **No** |
| Indefinite Krein + Connes–Lott (`2010.04960`) | Globally hyperbolic, `0 mod 8` | Solved natively | **No** (Connes–Lott omits gravity, p. 1) | **No** |
| Heisenberg Volume Quantization & Matrix Action (`2511.05909`) | Compact Euclidean / flat $\mathbb{R}^4$ | Euclidean | **No** (Euclidean; matrix rules gravity-off, p. 83) | **No** |

---

## 4. Pillar 4: Audited Wave 25 Link-1 Floor, Independent Cross-Check & Pure-`Init` Lean 4.36.0 Certificate

Implemented in `exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/p4_wave25_and_lean.py`, `exploratory/wave39_A_connes_ncg_spectral_action_48weyl_sm/crosscheck_independent.py`, and `lean/Wave39AConnesNCGSpectral.lean`.

### 4.1 Live SHA-256 & Exact `Fraction` Replay of Pinned Audited Wave 25 Files (`1dcaa9a6`)

| Pinned File Key | Repository Path on `1dcaa9a6` | Verified SHA-256 Prefix | Exact `Fraction` / Floor Checks |
|---|---|---|---|
| `A5_c3` | `exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json` | `2c3f875112d2...` | `M_primary = 10219979/20000000000`, `M_sec = 2*M_prim`, `c1 = 2801/100`, `CERTIFIED` |
| `A5_c4` | `exploratory/wave25_A5_common_cross_channel_cert/results/c4_results.json` | `6c847050f31a...` | `LINK1-CONDITIONAL`, `link1_full_pass = false`, dets `-95/256`, `-49/32`, `30/30` mutations, `L1-OPEN-03` present |
| `A1c_e3` | `exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json` | `c3d650645476...` | `all_sm_inside_all_benchmarks = true`, `max_sm_recomp_rel_err = 3.89e-16` |
| `A2d_s4` | `exploratory/wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json` | `bd97406d7883...` | Exact scale match with `A5_c3`, `continuous_all_m_amgm_ir_cert_verified = true` |
| `A3g_g2` | `exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json` | `8623c833fa5a...` | Exact dyadic `a_eff_pure_lb > 4.75`, `a_eff_ortho_lb > 6.47`, `VERIFIED_PASS` |

*(No refuted commit is cited; if referencing `2d7ad976` elsewhere it remains tagged `W26-1R_UNAUDITED_CANDIDATE`. Paper I and Paper II distinct nonlinear regulators are never equated.)*

### 4.2 Pure-`Init` Lean 4.36.0 Formal Certificate & Independent Cross-Checker

- **Lean 4.36.0 (`Wave39AConnesNCGSpectral.lean`):** `0` external imports, `0` warnings, `0` forbidden tokens (`sorry`, `admit`, `axiom`, `Classical.choice`, `native_decide`), `#print axioms` kernel audit confirms **`0` `Classical.choice`** across all **`14` proved theorems**, and **`10/10` live adversarial mutations rejected** (`M01`–`M10`).
- **Independent Cross-Checker (`crosscheck_independent.py`):** AST-verified **`0` local imports**; passes **`10/10`** independent recomputations (exact anomaly/GUT `5/3`, independent $S^2\times S^2$ $a_4$ at $(\kappa_1,\kappa_2)=(2.3,0.7)$, pure-Python RK4 2-loop SM triangle `< 1e-4` vs `DOP853`, Stelle $M_2$ & `A1c` breach `< 1e-14`, CC Cauchy–Schwarz floor `< 1e-12`, and independent Gauss–Legendre BV zeros $z_0$ `< 1e-25`, $z_1$ `< 1e-12`).
- **Figure Font Audit (`pdffonts`):** Both PDFs contain **only** embedded TrueType Arial fonts (`ArialMT`, `Arial-BoldMT`; `emb = yes`).

---

## 5. Frozen Verdict & Open Construction Gaps

Evaluating the live evidence payload through the immutable Task-0 `verdict.py` engine returns **`SCOPED_OBSTRUCTION_NCG_SPECTRAL_ACTION`** (`integrity_passed = true`) on three independently verified obstructions:

1. `P2_weyl_squared_subplanckian_stelle_ghost_tachyon_and_a1c_breach`
2. `P2_quartic_cc_overshoot_and_zero_ew_qcd_latent_heat_screening`
3. `P3_nonlocal_entire_cutoff_bv_tachyon_exponential_dispersion_wall`

Alongside three structural open gaps (`P2_minimal_sm_unification_higgs_or_spectral_bl_repair_required`, `P3_no_lorentzian_bosonic_spectral_action`, `P3_no_nonperturbative_lorentzian_qg_path_integral`). In conclusion, Connes–Chamseddine NCG provides an extraordinarily rigid finite algebraic encoding of the 48-Weyl SM kinematics, hypercharges, and Higgs coupling structure, but its bosonic spectral action cannot serve as a standalone UV-complete Lorentzian theory of quantum gravity + SM.
