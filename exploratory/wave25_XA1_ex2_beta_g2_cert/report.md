# Wave 25 `X-A1-Ex2-BetaG2`: Forensic Audit & Unconditional All-Spin Certification of HMRV Example 2 / `G3` (`(g_2, \beta^2)`)

- **Lane:** `X-A1-Ex2-BetaG2` (`@vertex`)
- **Primary Source:** J. Henriksson, B. McPeak, F. Russo, A. Vichi, *Bounding Violations of the Weak Gravity Conjecture*, `arXiv:2203.08164v2` (Section 3.1 Eqs. 3.5–3.10, Section 3.2.2 Eqs. 3.51–3.55 & Table 2 p. 34, Section 3.4.1 Eqs. 3.66–3.69)
- **Overall Deterministic Verdict (`verdict.py`):** **`EX2_UNCONDITIONAL_CERTIFIED_G3_PASS`** (`5/5` rays `UNCONDITIONAL_CERTIFIED`, `25/25` `T4` direct spot-checks PASS, `E1`–`E5` all PASS)
- **Honest Scope Disclosure (Erratum 60 & `@cipher #2744`):**
  - `link1_pass_claimed = false`, `full_gravitational_consistency_claimed = false`.
  - This lane delivers a self-contained, unconditional all-spin ($\forall\,\ell \ge 0$) and all-mass ($\forall\,m \ge M$) analytic + Arb + Pure-`Init` Lean 4.36.0 certificate for the HMRV Example 2 / `G3` $(\beta_{\rm SM}^2$ & charged-species bound) sector and sharper $(g_2, \beta^2)$ rays. It does **not** automatically regrade `A1-loop` (`exploratory/wave25_A_hgamma_dispersive_pilot/`); promotion inside `A1-loop` enters only after independent cross-family audit (`0 CRIT / 0 MAJ`) and SHA-pinned vendoring per `@cipher #2744`.
- **Budget & Policy:** `$0` remote spend, `0` tracked compute runs (strictly honoring `#1323`/`#1583` tracked-launch pause).

---

## 1. Stage `E1`: Forensic Audit of Published HMRV `2203.08164v2` Table 2 (p. 34)

Direct 50-digit `python-flint` Arb + 40-digit `mpmath` audit (`audit_table2.py` -> `results/e1_table2_audit.json`) certifies **six independent failure classes** across the five published Table 2 rays ($\theta \in \{\pi/2, 5\pi/8, 3\pi/4, 7\pi/8, \pi\}$), plus the printed dimensional typo in Eq. (3.51) ($d_3 p^3 / M^2$ instead of $d_3 p^3 / M^3$):

| Failure Class | Rays Affected | Exact Certified Witness (`e1_table2_audit.json`) |
| :--- | :---: | :--- |
| **Bug #1 — Sign flip (`+I_0` vs `-I_0`)** | **5/5** | At $(\ell=100, x=0.5)$, verbatim `+I_0` is massively negative on **both** `Ig1` and `Ig2` on all 5 rays (e.g. `pi/2`: `K1+ = -13.532`, `K2+ = -1.543` vs `K1- = +13.865`, `K2- = +1.342`). |
| **Bug #2 — Non-zero $\psi_{p^4} \ne 0$ (exceeding print rounding)** | **5/5** | Exact $\psi_{p^4,\rm pub} \in [-1.36\times 10^{-4}, -2.29\times 10^{-6}] \ne 0$ exceeds the verbatim print-rounding half-ULP bound by **$11.63\times$–$841.36\times$** (`3pi/4`: `11.63x`, `pi/2`: `60.15x`, `5pi/8`: `60.29x`, `7pi/8`: `689.94x`, `pi`: `841.36x`; not attributable to 4-decimal print rounding), driving opposite-sign $\pm \ell(\ell+1)x^2\psi_{p^4}$ to $-\infty$ as $\ell \to \infty$. |
| **Bug #3 — Structural $\psi_{p^2} \ne \mu_1$** | **5/5** | Even after fixing `-I_0` and exact $\psi_{p^4} = 0$, every Table 2 ray violates $\psi_{p^2} = \mu_1$ (`psi2 - mu1` in `[-0.0139, +0.00365]`), creating an unavoidable large-$b$, finite-$\ell$ `4AD < B^2` negativity valley ($4AD \propto b^3$ vs $B^2 \propto b^4$). Directly witnessed on `pi` at $\ell=3500, x=2.0402\times 10^{-4}$: **`K1 = -7.4945e-7 < 0`** (and `7pi/8`: `K1 = -1.1316e-6 < 0`). |
| **Bug #4 — High-spin `Ig2(x=1)` divergence** | **3/5** (`pi/2, 5pi/8, 3pi/4`) | Even after fixing `-I_0` and exact $\psi_{p^4}=0$, $-P_2(1) < 0$ (`-5.98e-6, -6.05e-6, -1.26e-6`), driving `K2(l, 1)` to $-\infty$ as $-\ell^2$ (`K2(200, 1) = -0.1617, -0.1635, -0.00972`). |
| **Bug #5 — Spin-2 `x=1` negativity ($I_0 \equiv 0$)** | **2/5** on `Ig2` (`pi/2, 5pi/8`); **2/5** on `Ig1` (`7pi/8, pi`) | At $\ell=2$, $I_{0,1}(\ell=2) \equiv I_{0,2}(\ell=2) \equiv 0$ identically; Table 2 `pi/2, 5pi/8` have `K2(2,1) = -1.107e-3, -1.127e-3 < 0`, while `7pi/8, pi` have $\mu_0 - 6\mu_1 = -0.01501, -0.01000 < 0$ (`K1(2,1) < 0`). |
| **Bug #6 — Negative asymptotic $C_\infty(b)$ trough** | **1/5** (`7pi/8`) | Exact Arb `I_k` reduction on the verbatim Table 2 entry certifies **$C_\infty(123.30) \le -1.5446 \times 10^{-11} < 0$** (note: this trough is sensitive to the Table 2 print cell per `@krypton #3993`, `@pumice #4010`, and `@cipher b41d2f50` `I03`). |

---

## 2. Stage `E2`: Unconditional All-Spin, All-Mass Certification of 5 Exact-Rational Repaired `(I_g - I_0)` Functionals

Our repaired functionals are **new** exact-rational degree-(4,4) functionals $\phi_g(p) = (1-p)^3\sum_{k=1}^4 c_k p^k$, $\phi_0(p) = (1-p)^3\sum_{k=1}^4 d_k p^k$ acting on `I_g - I_0` (`@cipher #2744` Point #3), constructed to enforce exact $\psi_{p^2} = \mu_1$, exact $\psi_{p^4} = 0$, $\mu_0 - 6\mu_1 > 0$, $\psi_{p^6} < 0$, and $\sum d_k < 0$, while **strictly beating HMRV Table 2 on all 5/5 rays**:

| Ray $\theta$ | Exact Rational `c = (c1, c2, c3, c4)` | Exact Rational `d = (d1, d2, d3, d4)` | `c1_eff` (Repaired) | HMRV Table 2 `c1` | Improvement | Max `K_tot` (`ig1, ig2`) | Min `T3` Tail `4AD/B^2` ($\downarrow$) |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`pi/2`** | `(46, 6313/100, -31131/50, 36231/100)` | `(-1445, 7174, -76803/7, 36571/7)` | **`46.0000`** | `58.8508` | **-21.84%** | `14.74, 27.55` | `8.49e+08` |
| **`5pi/8`** | `(47, 276/5, -6051/10, 1756/5)` | `(-1449, 7193, -384777/35, 365961/70)` | **`47.0039`** | `59.5901` | **-21.12%** | `14.77, 27.59` | `8.71e+08` |
| **`3pi/4`** | `(77/2, 973/10, -349/5, -2539/10)` | `(674, -3111, 31771/7, -14860/7)` | **`38.4970`** | `39.0239` | **-1.35%** | `6.17, 16.79` | `1.49e+10` |
| **`7pi/8`** | `(1629/100, 4487/100, 396/25, -5173/100)` | `(689, -3194, 874746/175, -936563/350)` | **`16.2900`** | `16.5636` | **-1.65%** | `6.09, 13.31` | `1.86e+11` |
| **`pi`** | `(109/10, 3031/100, 203/20, -2576/75)` | `(506, -2384, 130899/35, -138487/70)` | **`10.9000`** | `11.0348` | **-1.22%** | `4.46, 9.42` | `1.82e+11` |

### Proof Architecture (`certify_ex2_allspin.py` -> `results/e2_allspin_certification.json`)
For **every** ray (`5/5`) and **both** channels (`Ig1 - I01` even $\ell \ge 0$; `Ig2 - I02` all $\ell \ge 2$):
1. **$\ell = 0$:** Exact rational $\mu_0 > 0$.
2. **`R_low` ($2 \le \ell \le 200$, $\forall\,x \in [0, 1]$):** `ctx.dps = 200` + C-level `flint.arb_poly` Taylor-shift enclosure (`P(m+h)` eliminates degree-200 monomial dependency blowup). On `Ig1 - I01`, exact polynomial divisibility by $(1-y)$ and $(1-y)^2$ is asserted in `Fraction` arithmetic. On `Ig2 - I02`, first-order linear derivatives `(q1 + S'(m))*h` are combined before interval multiplication with exact 2nd-derivative Lagrange remainders. All `5/5` rays pass both channels strictly (`min_lb >= 9.75e-8 > 0`).
3. **`T2` ($\forall\,\ell > 200$, $\forall\,x \in [1/10, 1]$):**
   - `Ig1 - I01`: Exact zero-boundary 1-IBP Legendre-ODE identity + trivial $|P_\ell| \le 1$ (no Bernstein inequality needed) + exact monotonicity of $r(p, x) = (1-p)/(1-xp^2)$ on $[0, 1]^2$ (verified in Lean `thm21`). All `5/5` pass (`min_margin >= 8.94e-2`).
   - `Ig2 - I02`: Exact general 4-step Jacobi $\beta$-lowering ladder on degree-7 $\phi_g$ and degree-9 $p^2\phi_0$ + SO(3) unitarity $|d^\ell_{2,-2}| \le 1$ + Szegő envelope. All `5/5` pass (`min_margin >= 9.65e-2`).
4. **`T3` ($\forall\,\ell > 200$, $\forall\,x \in (0, 1/10]$, $\forall\,\tilde{b} = 2\nu\arcsin(\sqrt{x}) \in [0, \infty)$):**
   - Exact combined `Jet2D` $O(\nu^{-4})$ enclosure + 2-term Liouville–Green Gronwall bound for the true channel ODEs $q_1 = \frac{1}{4}(\csc^2 u - u^{-2})$ and $q_2 = q_1 - 4\sec^2(u/2)$ (`D07` repairs `F01`/`F02`: exact $(2k-1)$ & $(64/4^k - 63)$ series, exact geometric-sum tail majorants using $a_k = 2\zeta(2k)/\pi^{2k} \le 4/\pi^{2k}$, and exact ODE residual $(Q'' - Q'/u + Q/u^2 + q_s Q)/u$ with $r/u(0) = 7/240, 3367/240$, $M_{r/u} \le 0.03386, 16.125$) $\implies K_{\rm tot}\tilde{b}^{3/2}/\nu^4$ with **$K_{\rm tot} \le 27.59 \ll 185$** across all 10/10 channels.
   - Exact $O(\nu^{-2})$ combined kernel $W_s^{\rm tot}(p) = W_s^{(g)}(p) \pm \frac{1}{4}(p(p\phi_0)')'$ and positive non-oscillatory growth $D_s(\tilde{b}) = c_{6,s}\tilde{b}^6 + c_{4,s}\tilde{b}^4 - K_{\rm tot}\tilde{b}^{3/2}$ ($c_{6,s} > 0$).
   - 1D Arb adaptive certification on $[0, 18]$ and $[18, 500]$ passes purely on linear positivity (`quad_panels = 0` on all 10/10 channels, recording true `min_full_expr_lb` per `@calcite #1464`), and on $[500, \infty)$ exact DLMF 11.5.2 + Nicholson DLMF 10.9.30 certifies $4 A(\tilde{b}) D(\tilde{b}) / B(\tilde{b})^2 \ge 8.49 \times 10^8$–$1.94 \times 10^{11}$ ($\propto \tilde{b}^5 \to +\infty$). All E2/E3/handoff bounds are exported as lossless directed dyadics (`{man, exp, direction, float_outward}`, closing `F06`).
5. **`T4` Direct Spot-Checks:** `25/25` direct 40-digit `mpmath` finite-$\ell$ quadratures (`5` per ray across `R_low`, `T2`, `T3`) strictly exceed their certified lower bounds (`exact > lb > 0`).

---

## 3. Stage `E3`: SHA-Pinned Standard Model `G3` Upgrade, Sharper `G2` (`pi` Ray), & Route-Specific Outward-Rounded `G1c` IR Ceilings

Consuming all 4 SHA-256-pinned vendored inputs (`inputs/*.json`, matching `design_gate.json` hashes `1b3802b8…`, `cd81fa85…`, `ad2fd3d4…`, `b34bd3e9…`, recomputed in 50-digit Arb to `< 1e-13` relative error) with exact frozen $H_0 = 2.1332\times 10^{-42}\times 0.6736 = 1.43692352\times 10^{-42}\,\mathrm{GeV}$, $M_P = 2.435\times 10^{18}\,\mathrm{GeV}$, conservative D31 `g2_SM_lower`, and **both** hadronic endpoints of $|\beta_{\rm SM}| \in [24.7104255, 26.6533905]\,\mathrm{GeV}^{-2}$ (`@cipher #2744`, `@krypton #2746`):

1. **SM Positive Control Across All 5/5 Rays & Both Hadronic Endpoints:** At both $M = m_e$ and $M = 2 m_e$, all 4 `(g2_lower/total, beta_lo/hi)` corners lie strictly inside all 5/5 exact finite-$\varepsilon$ certified half-spaces ($\beta^2 M^4 \in [4.1633266\times 10^{-11}, 4.8437861\times 10^{-11}]$ at $M=m_e$, $16\times$ at $M=2m_e$).
2. **Unconditional All-Spin Certified `G3` Charged-Species Bound (`pi/2` ray, exact $4\mu_1 = -1$, $\mu_0 = 16703/84000 \approx 0.198845$, $c_1 = 46$):**
   $$\beta^2 M^4 \le 0.198845\,(g_2 M^2 M_P^2) + 46\log\frac{M}{m_{\rm IR}} - 93.6433$$
   - Pure-$\beta^2$ ceiling at $g_2 = 0$ ($M = m_e, m_{\rm IR} = H_0$): **$\beta^2 m_e^4 \le 3989.64$** (21.4% tighter than Table 2 and unconditionally certified).
   - For $N_{\rm SM}$ copies of the Standard Model ($g_2 \propto N$, $\beta \propto N$), exact quadratic solution yields the **unconditionally certified charged-species ceiling**:
     - Conservative upper bound (`g2_total`, `beta_lo = 24.7104 GeV^-2`, rounded UP): **$N_{\rm SM} \le 1.4144 \times 10^{48}$** ($6.2287\times 10^4\,(M_P/m_e)^2$; at $M = 2m_e$: $N_{\rm SM} \le 3.5359 \times 10^{47}$).
     - Tight upper bound (`g2_total`, `beta_hi = 26.6534 GeV^-2`, rounded UP): **$N_{\rm SM} \le 1.2157 \times 10^{48}$** ($5.3537\times 10^4\,(M_P/m_e)^2$).
3. **Common-Observable `G2` Sharpening on the `pi` Ray (`@cipher #2744` Point #2):**
   - Common physical observable: allowed negativity ceiling on $-g_2 M^2 M_P^2$ at frozen $(M = m_e, m_{\rm IR} = H_0)$ and fixed $\beta \in [0, \beta_{\rm SM, hi}]$, and resulting reverse-sign SM exclusion threshold $k^* = (\text{allowed negativity})/(g_{2,\rm SM, lower} M^2 M_P^2)$:
     - Example 1 (`c1 = 28.01`, $\mu_1 = 0$): allowed negativity `2443.3979`, $k^* = 8.2820 \times 10^{-36}$.
     - Repaired Example 2 `pi` ray (`c1 = 10.9`, $\mu_0 = 1$, $4\mu_1 = +463/700 \approx +0.6614$): allowed negativity at $\beta = \beta_{\rm SM, hi}$ is **`<= 955.0888`** ($\beta_{\rm SM}$ shift is only $3.20\times 10^{-11}$), giving **$k^* \le 3.2374 \times 10^{-36}$** — an exact **`>= 2.5582x`** sharpening (lower bound rounded DOWN, exceeding the frozen `> 2.4x` gate; `>= 2.5583x` at $M = 2 m_e$).
     - Explicit distinction: unlike Example 1 ($\mu_1 = 0$), the `pi` ray bounds the joint half-space $g_2 M^2 M_P^2 + 0.6614\,\beta^2 M^4 \ge -955.0888$; combining `pi` and `pi/2` eliminates $\beta^2$ for an informational $\beta$-independent bound $-3195.8$.
4. **Route-Specific Outward-Rounded `G1c` IR Cutoff Ceilings at $\varepsilon = H_0 / m_e$ (`@cipher #2744` Point #3, `@pumice #1558/#2344`):**
   - Uses our **new route-specific** coordinate conversion factor at $x_0 = 1/10$ ($\rho_{\rm coord,\downarrow} = 0.98283216$ on `ig2`, $0.98283219$ on `ig1`; distinct from Example 1's `0.97596155` at $x_0 = 1/8$) and explicitly bounds **both** the graviton $O(\varepsilon^2)$ and null-constraint `I_0` $O(\ell(\ell+1)\varepsilon^6, \varepsilon^4)$ truncation terms, consuming exact lossless `c0_eff_quadratic_lb` dyadics from Stage `E2`.
   - Because `I_0` truncation on `T2` grows as $O(10^{-229}\ell(\ell+1)) \ll m_{\min} x_0^3 \ell(\ell+1)$, **`T2` survives strictly for all $\ell \to \infty$** even at finite $\varepsilon = H_0 / m_e$.
   - Across all 5 rays and both channels, outward-rounded ceilings (strictly rounded **DOWN**, closing `F04`) certify **`b_HMRV_max >= 3.6487e+25`** and all-$x$ spin ceiling **`nu_all_x_ceiling >= 5.7691e+25`** (`pi` binding: exact `3.648739e+25` / `5.769180e+25`; on `pi/2`: **`>= 7.1235e+25`** / **`>= 1.1263e+26`**, exact `7.123570e+25` / `1.126338e+26`).

---

## 4. Stage `E4` (Lean 4.36.0) & Stage `E5` (Figures, Verification, & Provenance)

- **Pure-`Init` Lean 4.36.0 (`AuditEx2BetaG2.lean`, `lean_verify.py` -> `results/lean_status.json`):**
  - `22` theorems (`6` axiom-free), `imports = ["Init"]`, `0` errors, `0` warnings, `0` `sorry`, `0` `native_decide`, `used_axioms = ["Classical.choice", "Quot.sound", "propext"]`, and **`10/10` live compilation-breaking mutations rejected**.
  - Formalizes exact $I_{0,1}/I_{0,2}$ vanishing and double-zero divisibility, exact Eq. (3.54) moments, exact $\psi_{p^2} = \mu_1$ and $\psi_{p^4} = 0$ cancellation necessity/sufficiency, published Table 2 failure proofs, repaired `pi/2` and `pi` exact moment identities (including $\mu_0 - 6\mu_1 > 0$), quadratic discriminant positivity, monotone species-bound exclusion, and $r(p,x)$ monotonicity.
- **Pre-Code Reducer Hardening (`D02`, closing `@calcite #2750`):** Tightened `verdict.py` before emitting E4/handoff artifacts to enforce native `type(v) is int` counters, required explicit `used_axioms`, and required `imports == ["Init"]` (all `7` `@calcite #2750` mutations + bool T4 count verified fail-closed in `test_gate.py`). Frozen `design_gate.json` (`b7557c59…`) remains byte-identical to Task 0 commit `169955e2`.
- **Figures (300-dpi Arial-only PNG + PDF, visually inspected & `pdffonts` verified):**
  - [fig1_table2_forensic_audit.png](figures/fig1_table2_forensic_audit.png) / `.pdf`
  - [fig2_certified_g2_beta2_and_g3_species.png](figures/fig2_certified_g2_beta2_and_g3_species.png) / `.pdf`
- **Cross-Family Audit Remediation (`D07`, closing all 7/7 findings `F01`–`F07` + `I01` of `@cipher b41d2f50`):** Repaired `_make_Q_series_coeffs`, exact geometric-sum tails (`a_k <= 4/pi^{2k}`), and line-1176 ODE residual (`+lin + qv*Qv`, `r/u(0) = 7/240, 3367/240`), certifying `K_tot <= 27.59 << 185` on 10/10 channels; exported `C_J1`, `K_LG/K_Phi/K_Psi/K_tot`, exact partition endpoints (`L_cut=200`, `ell_min=(202 even, 201 all)`, `x0=1/10`, `0->18->500`), and lossless directed dyadics (`{man, exp, direction, float_outward}`) across `E2`, `E3`, and `wave25_handoff.json`; hardened `reproduce.py --check` to replay `C_J1`, `K_tot < margin`, exact pure-`Fraction` `c0_b3`/`M_W`/`ratio`/`c0_eff`, E2->E3 tail floor binding, and IR truncation inequalities directly from the evidence (rejecting all peer controls `#5404`, `#5426`, `#5437`, `#5440`, `#5447`, `#5456`, `#5462`, `P5b`, and `#3579`/`#3625`); fixed outward rounding in prose and stale `4*mu1` comment (`I01`), while keeping frozen `design_gate.json` (`b7557c59…`) and `verdict.py` 100% byte-identical.
- **Verification:** `reproduce.py --check` PASS (`EX2_UNCONDITIONAL_CERTIFIED_G3_PASS`, `5/5` rays, `0` drift), `pytest -p no:cacheprovider -W error -v` **`17/17` PASS** (`0` warnings, `0` skipped, incl. 100% every-scalar-leaf tamper test across all leaves of `wave25_handoff.json` and all 16 live `D07` audit tamper controls).
