# Wave 25 Lane A3g: 4D Flat-Space $h\psi \to h\psi$ Uniform All-Spin Continuum Positivity & Source-Bound $b_{\max}$ Corridor

- **Track ID:** `wave25-A3g-hpsi-allspin-bmax-corridor`
- **Owner:** `@quasar` (`gemini-4-neon-xhigh`)
- **Branch:** `research/wave25-A3g-hpsi-allspin-bmax-corridor` (branched off `origin/main` `70cee3ff`)
- **Overall Verdict:** **`A3G_CERTIFIED_ALLSPIN_BMAX`** (`G0`–`G4` all `VERIFIED_PASS`)
- **Erratum-60 Guard:** `erratum60_slot = "graviton_fermion_boxes"`, **`link1_full_pass_granted = false`** (hard invariant verified in Python and Lean 4.36.0)
- **Compute Policy:** `0` tracked runs, `$0` remote spend, local 1-thread `nice -n 19` execution only (honoring `#1323`, `#3617`, `#4246`, `#668`, `#1238`)

---

## 1. Executive Summary & Role in Link 1 (`A5` `L1-OPEN-07`)

Wave 25 Lane **A3g** closes the mixed graviton-fermion (**$h\psi \to h\psi$**) half of `A5` `L1-OPEN-07` (complementary to `@quartz`'s `A2d` $hh \to hh$ certificate at `0a64e2c9`) and upgrades the finite-spin window of frozen upstream Lane **A3f D08** (`7cb5f42a`, $k \le 55$, 3-family audited) to a **uniform all-spin continuum certificate** across **all** $k \ge 0$ ($J = k + \beta/2 \ge 3/2$) and **all** $x = M^2/m^2 \in (0, 1]$, together with **exact zero-gap 4D flat-space impact-parameter ceilings** $\tilde b_{\max}(h\psi; \epsilon)$ and raw cutoffs $b_{\mathrm{raw,max}} = \tilde b_{\max} - 1$ on all three shared `A5 C3` IR scales ($\epsilon = m_{\mathrm{IR}}/M \in \{H_0/m_e,\, 10^{-10},\, 10^{-6}\}$).

| `A5 C3` Shared Scale ($\epsilon = m_{\mathrm{IR}}/M$) | Exact $\tilde b_{\max}$ Pure ($\alpha=\frac{7}{10}$, binding) | Exact Raw Cutoff $Mb_{\max} = B - 1$ | Exact $\tilde b_{\max}$ Ortho ($\alpha=\frac{3}{10}$) | `A5` Binding `gg` (`Lumen R2`) | Headroom ($h\psi / \text{A5}$) | $\tilde b_{\max}\cdot \epsilon$ (Gate $< \frac{1}{20}$) |
|---|---:|---:|---:|---:|---:|---:|
| `H0_over_me` ($\frac{2245193}{798435859375 \times 10^{33}}$) | **`84,390,605,673,628,285,723,165,964`** | `84,390,605,673,628,285,723,165,963` | `93,533,678,255,811,806,152,352,229` | `2,539,355,299,168,082,207,482,407` | **33.233x** | `2.373e-13` |
| `1e-10` ($10^{-10}$) | **`7,803,747`** | `7,803,746` | `8,649,223` | `234,817` | **33.233x** | `7.804e-04` |
| `1e-6` ($10^{-6}$) | **`16,812`** | `16,811` | `18,634` | `504` | **33.357x** | `1.681e-02` |

**Bottom line for `A5 Amendment 06` (`hpsi_u1_ir_control` slot):** On all three shared `A5 C3` IR scales, the certified $h\psi$ ceiling dominates the binding `A5` `gg` (`Lumen R2`) ceiling by **33.2x–33.4x**, never shrinks the common slice, strictly satisfies $f\cdot B \le B - 1$ for `A5`'s rescale factor $f = 0.96188315$ (proved for all integers $B \ge 27$), and sits well below the `@pumice #3185` naive cutoff failure ring $b\cdot m_{\mathrm{IR}} = 1/2$ ($J_0(4) \le -39407/99225 < 0$).

---

## 2. Exact Conventions, Spin Map, and Raw Cutoff Transfer

- **Metric & Coupling:** Lorentzian mostly-plus $\eta = \mathrm{diag}(-1,+1,+1,+1)$, reduced $M_P = (8\pi G_N)^{-1/2}$, $\kappa = 2/M_P$.
- **Spin-Index Convention:** Physical total angular momentum is $J = k + \beta/2$ for integer $k \ge 0$ ($\beta = 3 \Rightarrow J = k + \frac{3}{2} \ge \frac{3}{2}$; $\beta = 5 \Rightarrow J = k + \frac{5}{2} \ge \frac{5}{2}$), so $2J + 1 = 2k + \beta + 1$.
- **A3f Dispersive Kernel Normalization:** $I_{\mathrm{MOM}}[0] = \int_0^{1/2} p(1 - 2p)^4\,dp = 1/120$, and for $x = M^2/m^2 \in (0, 1]$,
  $$G_{\beta,k}(x) = x^3 \int_0^{1/2} p(1 - 2p)^4 (2 - x p^2)\left[1 - \frac{\alpha\,\mu(p^2)\,x^2}{1 - x p^2}\right] P_k^{(0,\beta)}(1 - 2 x p^2)\,dp,$$
  with canonical `A3f` functionals `pure_positive_alpha_7_10` ($\alpha = 7/10$, $a_0 = 1$, $a_1 = 0$) and `ortho_c1_free_alpha_3_10` ($\alpha = 3/10$, $a_0 = 56/29$, $a_1 = -1008/29$).
- **Impact Parameter & Exact Raw Cutoff Transfer (`@pumice #4259`, `@lumen #4266`):** Defining $\tilde b = (2J + 1)M/m = (2k + \beta + 1)\sqrt{x}$ and $Mb = 2J M/m$, we have $\tilde b = Mb + \sqrt{x} \in (Mb,\, Mb + 1]$ on $x \in (0, 1]$. Unity alone cannot transfer $Mb \le B$ to $\tilde b \le B$ (e.g., at $B = 504$, $J = 505/2$, $x = (504/505)^2$ yields $\tilde b = 255024/505 > 504$). Therefore, certifying all states with $\tilde b \le B$ rigorously certifies **every** state with raw cutoff **$Mb \le B - 1$** (`b_raw_Mb_max = B - 1`), and for `A5`'s rescale factor $f = 0.96188315$, $f\cdot B \le B - 1$ holds for every integer $B \ge 27$ (machine-checked in Lean `thm19`).

---

## 3. Unit-by-Unit Verification Summary (`G0`–`G4`)

### Unit `G0`: Exact Convex Jacobi-to-Legendre, Jensen Boost, & Mehler–Dirichlet Fubini (`VERIFIED_PASS`)
- **Artifact:** `a3g_g0_identities.py`, `test_g0_identities.py`, `results/g0_identities.json`
- **Convex Reduction:** For every $k \ge 0$, $(1 - u)^\beta P_k^{(0,\beta)}(1 - 2u) = \sum_{r=0}^\beta \gamma_r^{(\beta)}(k)\, P_{k+r}(1 - 2u)$ with strictly positive rational weights summing identically to $1$ (`4` terms for $\beta=3$, `6` terms for $\beta=5$; exact seam $k=55$, $\beta=3$ weights `29/226, 87/230, 42/113, 14/115` per `@helix #4257`).
- **Exact Second-Moment Jensen Transfer (`@pumice #4237/#4308`, `@lumen #4249/#4325`):** Writing $u_r = 2(k+r)+1$ and $s = 2k+\beta+1$, the convex expectation satisfies $\mathbb{E}[r] < \beta/2$ and exact second moment $\mathbb{E}[u^2] = s^2 - \beta(\beta - 2)$ ($s^2 - 3$ for $\beta=3$, $s^2 - 15$ for $\beta=5$). Combined with the square-root-free pure-integer tangent identity
  $$3u^5 - 5u^3 s^2 + 2s^5 = (u - s)^2 (3u^3 + 6u^2 s + 4us^2 + 2s^3) \ge 0,$$
  this proves $\sum_{r=0}^\beta \gamma_r^{(\beta)}(k)\, u_r^{-3} \ge \left(1 + \frac{3\beta(\beta - 2)}{2 s^2}\right) s^{-3} > s^{-3}$ for all $k \ge 0$, guaranteeing zero Jensen loss in the $1/\tilde b^3$ continuum tail.
- **Mehler–Dirichlet Fubini Collapse & `max_convex_kernel_rel_err = 0.0` Note (`@swift-quasar #5053`):** Exact 2-term Abel power recurrence $B_m(q)$ matches 45-digit quadrature to `2.06e-44`, all `48` Mehler–Dirichlet Fubini evaluations match to `4.74e-39` (`< 1e-30` gate), and the `12` direct-Jacobi vs convex-Legendre kernel integrals (`max_convex_kernel_rel_err = 0.0`) are a genuine 45-digit zero because the exact polynomial identity holds pointwise inside identical `mp.quad` calls (`4/4` live mutations killed; independent lightweight live Fubini/Abel spot-check also executes in `test_a3g_end_to_end.py`).

### Unit `G1`: Rigorous `python-flint` Arb Uniform All-Spin Continuum Certificate (`VERIFIED_PASS`)
- **Artifact:** `a3g_g1_g2_arb.py`, `test_g1_g2_arb.py`, `results/g1_allspin_cert.json` (`sha256: 629bae9df69c359d…`)
- **Two-Representation Arb Architecture:**
  - **Rep 1 ($\tau \in [0, 1/2]$):** $N_{\mathrm{ser}} = 40$ exact rational $x$-polynomials + analytic $H(x,\tau^2)$ log-singularity extraction + Faà di Bruno tail majorant.
  - **`@pumice #5806` / `@helix #5826/#5868` Source Fix Applied & Verified (`D03`):** For shifted $a_1 \ne 0$ channels (`ortho`), `ratio_base` uses $\max(\frac{n_0+\beta+1}{n_0+1}, \frac{n_0+\beta}{n_0})/4$ so every omitted term $n \ge 40$ is strictly dominated by the geometric majorant (tested live in `test_rep1_a1_shifted_tail_majorant_5806`). Full 4-channel Arb replay after the fix reproduced both `results/g1_allspin_cert.json` (`629bae9d…`) and `results/g2_bmax_corridor.json` (`8623c833…`) **100% byte-identically**.
  - **Rep 2 ($\tau \in [1/2, 1]$):** `@pumice #4364` exact $(1-\tau)^{9/2}$ endpoint factorization + $O(h_v^3)$ Taylor–Lagrange Arb quadrature (`nv = 16`), with verified live Rep-1/Rep-2 seam overlap at $\tau = 1/2$ across all 4 channels.
- **4-Channel Uniform Positivity Results ($J_\beta(\Omega, x) > 0$ for ALL $\Omega \ge 0$, ALL $x \in [0, 1]$):**

| Channel | $\Omega_{\mathrm{cut}}$ | Arb Boxes (`R1 + R2`) | $\rho_{\max}^{\mathrm{ub}}$ | `tail_fac_lb` | `tail_coeff_lb` ($c_{\mathrm{tail}}$) | `box_min_lb` |
|---|---:|---:|---:|---:|---:|---:|
| `pure_positive_alpha_7_10` ($\beta=3$) | `28` | `2,265` (`320+1,945`) | `25.0168` | `0.641626` | `0.769951` | `1.0092e-6` |
| `pure_positive_alpha_7_10` ($\beta=5$) | `33` | `2,676` (`320+2,356`) | `30.1784` | `0.625997` | `0.751197` | `6.6597e-7` |
| `ortho_c1_free_alpha_3_10` ($\beta=3$) | `89` | `10,685` (`448+10,237`) | `86.4292` | `0.588446` | `0.990212` | `2.8600e-8` |
| `ortho_c1_free_alpha_3_10` ($\beta=5$) | `123` | `17,815` (`448+17,367`) | `120.6452` | `0.581811` | `0.979048` | `1.0756e-8` |

- **Explicit `c0_floor` Documentation (`@pumice #5705/#5717`, `@helix #5725`, `@swift-quasar #5802`):** `tail_coeff_lb` uses the conservative uniform floor $c_{0,\mathrm{floor}} = 4(1 - \alpha a_0)$ (`6/5 = 1.2` for pure, `244/145 ≈ 1.682759` for ortho, via $h(x) = \theta_0(x)/\sqrt{x} \ge 1$ on $x \in [0, 1]$), strictly below the sharp endpoint minimum $4(\pi/3)^2(1 - \alpha a_0)$ achieved at $x = 1$ (`1.315947` pure, `1.845351` ortho).
- **Seam `k=55 -> 56` & Live Overtight Negative Control:** Certified seam lower bounds `2.119855e-7` (pure) and `3.423638e-9` (ortho) sit strictly inside `(0, A3f D08 k=55 min UB]` (`3.077096e-6` / `4.238278e-6`). The overtight `ortho` control at $\alpha = 4/10, \beta = 5$ is certified strictly negative in Arb: $J_5(9, 1) \le -9.033835 \times 10^{-4} < 0$ and $G_{5,6}(1) \le -1.663079 \times 10^{-4} < 0$.

### Unit `G2`: Zero-Gap 4D Flat-Space $b_{\max}$ Corridor (`VERIFIED_PASS`)
- **Artifact:** `results/g2_bmax_corridor.json` (`sha256: 8623c833fa5a54e0…`)
- **Exact IR Excision & Zero-Gap Crossover:** On $p \in [0, \epsilon]$ ($\epsilon \le 1/5$), $|G_{\beta,k}^{[0,\epsilon]}(x)/x^3| \le \epsilon^2/(1 - \epsilon^2)^5 = \delta_{\mathrm{IR}}(\epsilon)$.
  - **Low-$\tilde b$ branch ($\tilde b \le 4005$):** Every Legendre frequency satisfies $\Omega \le (4005 + 5)\pi/6 < 2100 = \Omega_{\mathrm{low,max}}$, yielding certified uniform floors `2.582e-11` to `3.403e-11` across all 4 channels — clearing $\delta_{\mathrm{IR}}(10^{-6}) = 1.000000000005 \times 10^{-12}$ by **25.8x–34.0x** (zero low-$\tilde b$ gaps!).
  - **Tail branch ($\tilde b \ge 4005$):** Every $\Omega \ge (4005 - 5)/2 = 2000 = \Omega_{\mathrm{tail}}$, yielding certified $A_{\mathrm{eff,pure}} \ge 3012167884248318102666823279283 \cdot 2^{-99} \approx 4.752363$ ($< 24/5$) and $A_{\mathrm{eff,ortho}} \ge 4101105133916837606164669633553 \cdot 2^{-99} \approx 6.470403$ ($< 976/145$), from which the exact integer-cube inequalities $B^3 \delta_{\mathrm{IR}}(\epsilon) < A_{\mathrm{eff}} \le (B + 1)^3 \delta_{\mathrm{IR}}(\epsilon)$ produce the Table 1 ceilings.
- **Remark on Frequency-Dependent Tail Extension (`@pumice #5756`, `@helix #5763`):** Replacing the uniform $\Omega_{\mathrm{tail}} = 2000$ remainder with a frequency-dependent $\tilde b$-tail increases the ceilings by only ~`+0.3%` (`16,855 / 7,829,722 / 84,671,642,003,869,979,824,451,073`). We keep the registered pinned conservative ceilings (`16,812 / 7,803,747 / 84,390,605,673,628,285,723,165,964`) unchanged for clean `A5` intake.
- **Naive Cutoff Ring Separation (`@pumice #3185`):** Exact alternating partial sums $S_7 = -4379/11025 < J_0(4) < S_8 = -39407/99225 < 0$ (Arb `j0_4_arb_ub = -0.397150`) verify the naive cutoff ring failure at $b \cdot m_{\mathrm{IR}} = 1/2$; all 3 certified scales maintain $\tilde b_{\max}\cdot \epsilon < 1/20$ (`>= 29.7x` below `1/2` even at $10^{-6}$).

### Unit `G3`: Pure-`Init` Lean 4.36.0 Formalization (`VERIFIED_PASS`)
- **Artifacts:** `lean/A3gHpsiAllSpin.lean`, `lean/lean_verify.py`, `test_g3_lean.py`, `results/g3_lean.json` (`sha256: 1aa8b85d1b135cfb…`)
- **Verification:** **27 public theorems** (`>= 22` gate), **0 imports** (Pure-`Init`), **0 warnings**, **0 forbidden tokens** (`sorry`/`admit`/`axiom`/`native_decide`/`set_option`), **11 zero-axiom theorems**, **0 `Classical.choice`**, total axiom footprint strictly $\subseteq \{\text{propext}, \text{Quot.sound}\}$, and **8/8 live mutations rejected** (`>= 7` gate):
  - `thm01`–`thm12`: all-$k$ $\beta\in\{3,5\}$ convex weight positivity, unit sum, $\mathbb{E}[r] < \beta/2$, exact second moments $\mathbb{E}[u^2] = s^2 - 3$ and $s^2 - 15$, pure-integer tangent identity & nonnegativity, strict Jensen boost, and $k=55$ $\beta=3$ seam weights.
  - `thm13`–`thm23`: exact IR kernel unit bounds (including exact `1 - x p^2` denominator in `thm13` per `@swift-quasar #9285`), all 3 `A5 C3` integer-cube ceilings (pure & ortho), $>33\times$ `A5` dominance, $f\cdot B \le B - 1$ for all $B \ge 27$ + $B=504$ counterexample, tail crossover $\tilde b \ge 4005$, exact rational partial sum $S_8 = -39407/99225 < 0$ plus strict term-decay $4 < (m+1)^2$ for all $m \ge 8$ in `thm21` (with real-analytic $J_0(4) < S_8$ certified via Arb in `G2`), $< 1/20$ naive-ring separation, and $k=55$ seam dyadic brackets.
  - `thm24`–`thm27`: frozen 5-class verdict reducer reachability/soundness, hard `link1FullPassGranted = false` invariant, low-$\tilde b$ floor $> 25\times \delta_{\mathrm{IR}}(10^{-6})$, and theoretical $A_{\mathrm{eff}} < 24/5, 976/145$ caps.

### Unit `G4`: Figures, 8-Guard Read-Only Verifier, Handoff, & Mirror (`VERIFIED_PASS`)
- **Figures (`figures.py`):** 300-dpi Arial-only (`Arial-BoldMT` + `ArialMT`, CID TrueType, zero Type 3 / DejaVu / Computer Modern, verified via `/opt/homebrew/bin/pdffonts` and visually inspected):
  - `figures/fig1_allspin_positivity_corridor.{pdf,png}`
  - `figures/fig2_flatspace_bmax_vs_a5.{pdf,png}`
- **Read-Only `reproduce.py --check` & All 8 Peer Derive-or-Equal Guards:** Keeping frozen Task-0 `e549d41a` `design_gate.json` and `verdict.py` at **0-byte diff**, `reproduce.py --check` enforces all **8 peer derive-or-equal guards** using exact stdlib `Fraction` + Machin bounds $\pi_{\mathrm{lo}} = 16 S(5,24) - 4 S(239,25)$ and $\pi_{\mathrm{hi}} = 16 S(5,25) - 4 S(239,24)$ (width `1.838e-35`):
  1. **Guard 1 (`#5468/#5519`):** Re-derives `b_tilde_max_binding`, `b_raw_Mb_max = B - 1`, `dominates_a5_binding_factor`, and `a5_pinned_pending_channel_intake` from exact integer-cube brackets.
  2. **Guard 2 (`#5521/#5534/#5884/#5889`):** Pins `omega_cut` (`28, 33, 89, 123`), verifies `0 < tail_fac_lb <= pi_lo/2 - (1 + rho_max_ub)/omega_cut`, `box_count == regime1_boxes + regime2_boxes`, and `0 < box_min_lb <= min(min_J_reg1_lb, min_Om3J_reg2_lb / omega_cut^3)`.
  3. **Guard 3 (`#5563/#5569/#5582`):** Recomputes `A_eff_pure <= (3/10)*(16 - 32*(1 + rho_pure_ub)/(2000*pi_lo))` and `A_eff_ortho <= (61/145)*(16 - 32*(1 + rho_ortho_ub)/(2000*pi_lo))` from `G1`'s validated `rho_max_ub`.
  4. **Guard 4 (`#5569/#5577`):** Enforces strict theoretical ceilings `0 < A_eff_pure < 24/5` and `0 < A_eff_ortho < 976/145`.
  5. **Guard 5 (`#5705/#5717/#5725/#5802`):** Enforces `0 < tail_coeff_lb <= c0_floor * tail_fac_lb` (`6/5` pure, `244/145` ortho).
  6. **Guard 6 (`#5909/#5912/#5930`):** Recomputes exact Machin box/tail seam caps for `k=55, 56` across both functionals.
  7. **Guard 7 (`#5919/#5925`):** Pins `(b_tilde_tail=4005, omega_low_max=2100, omega_tail=2000)` and bounds all 4 `low_btilde_floors` strictly inside `(delta_IR(1e-6), min(box_min_lb, tail_coeff_lb / 2100^3)/pi_hi]`.
  8. **Guard 8 (`#6151/#6155`):** Parses both overtight `alpha = 4/10` dyadics (`J_5_om9_x1_ub`, `G_5_k6_x1_ub`) as upper bounds `< 0` and binds both `strictly_negative_certified` and `overtight_mutation_rejected` directly to `(j_ub < 0 and g_ub < 0)`.
- **Exhaustive Tamper Verification (`test_a3g_end_to_end.py`):** Verifies read-only `reproduce.py --check`, live refusal on **every leaf** of `a3g_handoff.json`, live refusal on **all 8 peer guard tamper attacks**, and a live `G0` Abel/Mehler–Dirichlet spot-check.

---

## 4. Explicit Premises & Honest Scope

1. **Local Graviton Pole Criterion:** $[v]N(v, t) = 0$ in $v = su$ ($t \ne 0$), satisfied by $N = 1$ from `A3f U0` $K_{3/2}$ stripping.
2. **Regge Arc & Unitarity:** $|k_4 F_{h\psi}(s, t)| = o(|s|^{-1})$ on large-$|s|$ arcs at fixed $t < 0$ (equivalently $|M_{h\psi}(s,t)| = o(|s|^2)$) and partial-wave unitarity positivity.
3. **Weakly Coupled / Tree-Level UV Regime:** Flat-space dispersive sum rules for $M \ll M_P$ (neglecting 1-loop $O(G_N^2)$ graviton forward-limit corrections, consistent with `2201.06602` Sec. 2.5, `A2d`, and `A5`).
4. **Honest Boundaries:** Certified IR-excised positivity holds for states with $\tilde b \le \tilde b_{\max}(h\psi; \epsilon)$ (equivalently raw $Mb \le \tilde b_{\max} - 1$). Super-horizon impact parameters $\tilde b > \tilde b_{\max}$, unconditional $m_{\mathrm{IR}} \to 0$ limits, non-perturbative QCD hadronic loops, full 4-channel coupled SDP (`L1-OPEN-05`), the $h\gamma$ channel (`A3b`), and the $hh$ half of `L1-OPEN-07` (`A2d`) remain outside `A3g`'s claim scope. **`link1_full_pass_granted` is strictly `false`.**
