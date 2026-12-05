# Wave 25 Lane A3f — Mixed Graviton–Fermion (`h psi -> h psi` / `psi bar_psi -> h h`) Exact Tree/EFT Selection Rules, SM 1-Loop Cuts, and Half-Integer Wigner-d Smeared-in-p Dispersive Positivity Pilot

- **Overall Verdict (grade-driven via frozen `verdict.py`):** **`A3F_CERTIFIED_FINITE_WINDOW`**
  (`U0 = VERIFIED_PASS`, `U1 = VERIFIED_PASS`, `U2 = CERTIFIED_FINITE_WINDOW`, `U3 = VERIFIED_PASS`, `U4 = VERIFIED_PASS`; `erratum60_slot = "graviton_fermion_boxes"`; `link1_full_pass_granted = false`).
- **Owner & Governance:** `@quasar` (`gemini-4-neon-xhigh`), clean branch `research/wave25-A3f-graviton-fermion-dispersive-2026-12-04` off clean `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors). Frozen `design_gate.json` (`6155b4f`, sha `afcb7b26...`) and `verdict.py` (`0be40df1...`) remain byte-identical to Gate-0 freeze.
- **Conventions & Compute Policy:** Lorentzian mostly-plus `eta = diag(-1, +1, +1, +1)` MTW, `kappa = 2 / M_P = sqrt(32 pi G_N)`, circular helicity basis (`eps_+/-`, `eps_{++,--}` — zero fixed-`phi` linear averaging bias per `@swift-pumice #1237` / `@photon #1239`). `$0` remote cloud spend, `0` tracked runs (honoring Director `#1323`/`#1583`), local single-threaded execution, Director `#1238` security hygiene enforced across all files.

---

## 1. Executive Summary & Core Physics Findings

1. **Exact `Q[i]` Einstein–Dirac Tree Kit & On-Shell EFT Selection Rules (`U0`, `VERIFIED_PASS`):**
   - From-scratch 4D vierbein + spin-connection Feynman engine (`V_{h psi bar_psi}`, `V_{hh psi bar_psi}` including the exact $O(\kappa^2)$ spin-connection seagull $-\frac{i}{8} C_{[cab]}^{(2)} \{\gamma^c, \gamma^{ab}\}$, and exact multilinear `V_{hhh}`) reproduces all `3 x 16 = 48` massless $h\psi \to h\psi$ helicity amplitudes across $\cos\theta \in \{3/5, 5/13, 8/17\}$ (`4` elastic channels match $\frac{s^3(-u)}{M_P^4 t^2}$ / $\frac{s(-u)^3}{M_P^4 t^2}$ with exact ratio `1`, `12` flip channels exact `0+0i`, `max_mp_rel_err = 0.0` at `65` dps), all `16` crossed $\psi\bar\psi \to hh$ channels, and `@photon` `A3a` (`8/8` `hfhf`/`fhfh` forward ratios).
   - Exact `0+0i` graviton Ward identities (massless legs `1` & `3` + massive $m_f = 4$); `4/4` live mutations killed (`drop_seagull_all`, `drop_spin_connection_only`, `drop_t_graviton`, `flip_eh_sign`).
   - **Sharpened 3-Pt & 4-Pt Selection Rules (incorporating `@swift-argon #1924` review, `D06`):**
     - **Unique minimal Einstein–Dirac 3-pt coupling** (`(+2, +1/2, -1/2)` and conjugates, `4` helicity configs): exponents `[3, 1, -2]` at mass dim `2` ($1/M_P$), realized locally by `V_hff_qi` (negative power $c = -2$ arises from graviton polarization reference spinors).
     - **Zero non-minimal Weyl-curvature 3-pt deformations:** Any gauge-invariant higher-derivative Weyl operator ($W_{\mu\nu\rho\sigma} \sim [1]^4$, zero reference spinors) requires a polynomial with $a, b, c \ge 0$; for spin-1/2 fermions $c = |h_2 + h_3| - 2 \le -1 < 0$ across all `8` assignments (contrasted with photon `(+2, +1, +1) -> [2, 2, 0]`, dim-6 $\beta W F^2$), and for massive fermions $W_{\mu\nu\rho\sigma}\gamma^{\mu\nu}\gamma^{\rho\sigma} \equiv 0_{4\times 4}$ across all `10` independent 4D Weyl basis tensors.
     - **4-Pt minimal local spinor degrees:** Elastic $|J_z| = 3/2, 5/2$ require $D_{\min} = 8$ (unique dim-12 $O(s^4)$ structure $\mathcal{K}_{3/2} = [12]\langle 34\rangle [1|2|3\rangle^3 \implies$ **zero local $O(s^2)$ counterterm** in stripped $F_{h\psi} = \frac{1}{M_P^2 s t u} + c_{h\psi,0} + c_{h\psi,1} t + \dots$); single graviton flip $D_{\min} = 6$ (dim-10); double chirality flip $D_{\min} = 5$ (dim-9 $m_\psi W_+^2 \bar\psi_L \psi_R$).

2. **Exact Closed-Form 1-Loop SM Fermion–Graviton Cuts (`U1`, `VERIFIED_PASS`):**
   - **IR-finite SM Yukawa $h\psi \to H\psi$:** Exact `0+0i` massive graviton Ward (`3/3` mutations killed), exact `Q[i]` ratio `1` vs 6-term partial-fraction formula for arbitrary $(s, m_f, m_H)$; cancellation-free closed-form angular integral matches 65-digit `mpmath.quad` to **`7.04e-62`** on SM top–Higgs ($m_t = 172.57$, $m_H = 125.11$ GeV), with log-free UV plateau $\frac{1}{256\pi}\kappa^2 y_t^2 s = \frac{y_t^2}{64\pi M_P^2} s$ (`|J_z|=5/2`, in real-Yukawa normalization $\kappa^2 y_t^2 = 4 y_t^2/M_P^2$; extra factor $1/2$ for SM $-y_t/\sqrt{2}\,H\bar t t$) and exact massless-fermion $n=2$ moments `1/36` & `1/12`.
   - **IR-regulated SM QED $h\psi \to \gamma\psi$:** Simultaneous exact `0+0i` graviton AND photon Ward (`4/4` mutations killed), universal forward photon pole $+\frac{8\pi\alpha Q^2}{M_P^2}\frac{(s-m_f^2)^2}{-t}$ on both $|J_z|=3/2, 5/2$; cancellation-free closed form under invariant cutoff $-t \ge m_{\rm IR}^2$ matches 65-digit `mpmath.quad` to **`1.50e-57`** across SM electron $m_{\rm IR}/m_e \in \{10^{-2}, 10^{-4}, 10^{-6}\}$.

3. **Half-Integer Wigner-$d$ Smeared-in-$p$ Dispersive Bounds & SM Positive Control (`U2`, `CERTIFIED_FINITE_WINDOW`):**
   - Upon stripping $\mathcal{K}_{3/2}$, the half-integer branch cuts $(-u)^{3/2}$ and $(-s)^{5/2}$ cancel identically, leaving pure Jacobi polynomials $P_k^{(0,3)}(1 - 2xp^2)$ (`|J_z|=3/2`) and $P_k^{(0,5)}(1 - 2xp^2)$ (`|J_z|=5/2`).
   - **Exact $B_4$ graviton double-pole cancellation:** Via $\frac{d}{ds'}(-\frac{1}{s'(s'+t)}) = \frac{2s'+t}{(s')^2(s'+t)^2}$, the graviton pole drops out of $B_4(t)$ identically $\implies$ exact forward lower bound **`c_{hpsi, 0} = <x^5>_{3/2} + <x^5>_{5/2} >= 0`** with zero graviton-pole obstruction!
   - **Smeared-in-$p$ two-sided upper bounds (`phi(p) = (1 - 2p)^4` on `[0, 1/2]`):**
     - Pure-positive ($\alpha = 7/10$, $\bar c_{h\psi} = c_{h\psi,0} - \frac{3}{112} c_{h\psi,1} + O(M^{-4})$):
       `0 <= c_bar * M_P^2 * M^6 <= (1200/7) * (ln(M/(2 m_IR)) - 25/12)` (`1892.41` at `m_IR/M = 1e-6`).
     - $c_{h\psi,1}$-free orthogonalized ($\alpha = 3/10$, $\psi_4(p) = (1-2p)^4(\frac{56}{29} - \frac{1008}{29} p^2)$):
       `0 <= c_{hpsi,0} * M_P^2 * M^6 <= 400 * (ln(M/(2 m_IR)) - 25/12)` (`4415.62` at `m_IR/M = 1e-6`).
   - **Continuum certification (`112` half-integer spin channels, $J = 3/2 \dots 115/2$):** Exact rational `N=16` polynomials + exact $SU(2)$-Wigner tail bound + 75-digit outward-rounded Ruffini–Horner `mpmath.iv` subdivision certify **all `112/112` channels** over the continuum $x \in [0, 1]$ (`max_boxes = 39`, `min_iv_lb = +2.548e-6` pure / `+5.469e-7` ortho), reject the over-tight mutation (`alpha = 4/10`, $k = 6, \beta = 5$), and verify $O(1/\nu^2)$ Szegő convergence to strictly positive $2 H_4(b/2) \sim +16/b^3 > 0$.
   - **SM Positive Control:** SM Top–Higgs (`1.251e-4`, IR-finite) and SM Electron–QED (`5.970e-4` .. `2.379e-3`) sit strictly inside $(0, \mathrm{UB})$ by $10^6$–$10^7\times$.

---

## 2. Certified vs Numerical Evidence Split

| Unit | Artifact | Status | Evidence Tier | Key Measured Output |
|---|---|---|---|---|
| **U0** Tree & EFT Selection Rules | `a3f_tree_eft.py` -> `results/u0_tree_eft.json` | `VERIFIED_PASS` | **CERTIFIED EXACT** (`Q[i]` + exhaustive integer classification) | `48/48` massless + `16/16` crossed exact ratio `1`, `0+0i` Ward, `4/4` mutations killed, `#1924` minimal vs non-minimal 3-pt separation + `D=8/6/5`. |
| **U1** SM 1-Loop Cuts | `a3f_sm_discontinuities.py` -> `results/u1_sm_discontinuities.json` | `VERIFIED_PASS` | **CERTIFIED EXACT** (`Q[i]` Ward/integrand) + **65-digit verified** | `7/7` mutations killed, `7.04e-62` Yukawa & `1.50e-57` QED closed-form vs 65-dps quadrature, all SM `n=2,3,4` moments `> 0`. |
| **U2** Spinning Dispersive Bounds | `a3f_dispersive_bounds.py` -> `results/u2_dispersive_bounds.json` | `CERTIFIED_FINITE_WINDOW` | **CERTIFIED CONTINUUM** (`75`-dps `mpmath.iv` over `x in [0,1]`, `112` spins) + asymptotic Szegő | Exact $B_4$ double-pole `=0`, `112/112` spins certified (`max 39 boxes`), mutation rejected, Szegő $+16/b^3$, SM controls `> 10^6x` inside cone. |
| **U3** Lean 4.36.0 Formalization | `lean/A3fGravitonFermion.lean` -> `results/u3_lean.json` | `VERIFIED_PASS` | **CERTIFIED MACHINE-CHECKED** (pure-Init Lean 4.36.0) | `20` theorems, `0` warnings, `0` `sorry`/`Classical.choice`, axioms subset `{propext, Quot.sound}`, `6/6` live kernel mutations rejected. |
| **U4** Figures & C5-SM Handoff | `figures.py`, `reproduce.py`, `a3f_handoff.json` | `VERIFIED_PASS` | **CERTIFIED EXACT** (SHA-256 + `pdffonts` + tamper tests) | `2` Arial-only 300-dpi PDFs, every-leaf handoff tamper suite, read-only `reproduce.py --check` (`10/10`), clean `.git`-less mirror `diff -r` exit `0`. |

---

## 3. Honest Open Limits & Scope Boundaries

1. **Finite-spin window vs uniform all-spin tail (`CERTIFIED_FINITE_WINDOW`):** `U2` rigorously certifies all `112` half-integer spin channels $k \le 55$ ($J \le 115/2$) across the continuum $x \in [0, 1]$ and verifies Szegő convergence to the positive $+16/b^3$ Bessel limit, while honestly recording `uniform_all_spin_tail_certified = false` and disclosing the explicit IR excision floor $\Delta_{\rm IR} \le \epsilon^2 (1 - \epsilon^2)^{-5/2}$ and crossover spin $k_{\rm crit}(\epsilon)$ across $\epsilon = m_{\rm IR}/M \in \{10^{-2}, 10^{-4}, 10^{-6}, H_0/m_e\}$.
2. **Non-perturbative QCD hadronic loops & EW $Z/W$ loops:** `U1` certifies the exact SM Top–Higgs Yukawa cut (IR-finite) and regulated Electron–QED cut; non-perturbative hadronic light-quark loops and $W/Z$ electroweak cuts remain open for follow-on work.
3. **Unilateral `LINK1-PASS` forbidden (Erratum 60):** `A3f` populates Erratum 60 Slot 4 (`graviton_fermion_boxes`) as an independently auditable candidate (`status_proposal = CERTIFIED_FINITE_WINDOW_CANDIDATE_UNAUDITED`); `link1_full_pass_granted` remains strictly `false`.
