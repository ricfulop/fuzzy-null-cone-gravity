# Wave 29 Track W29-G: Global Non-Componentwise F-Theory and Large-$h^{1,1}$ Conifold-PFV KKLT Closure Audit

**Frozen Verdict:** `SCOPED_OBSTRUCTION_GLOBAL_KKLT_VISE`
**Link 3 Full Pass Claimed:** `false` | **Link 4 Day-0 Pass Claimed:** `false` | **Gate 5 Credit:** `OPEN`
**Refuted `W26-1` (`ab0ae252`) Dependency:** `false` | **Fabricated Proxy Spectrum Used:** `false`
**Baseline Commit:** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` | **Task-0 Frozen Gate Commit:** `092f8f41600a4dd7e0ecbf9fbb260a5d7445f66c`

---

## Executive Summary

Track `W29-G` audits whether global non-componentwise orientifolds, Whitney D7-branes, odd-cycle divisor exchanges, exceptional flux breaking, large-$h^{1,1}$ F-theory fourfolds, or non-$\overline{D3}$ uplifts can close the microscopic Type IIB/F-theory KKLT de Sitter gap identified in `W28-B1` and `W28-B2`. Every numerical computation runs at 120-digit `mpmath` precision locally on a single CPU thread (`$0` remote spend, `0` tracked cloud runs), cross-checked by a zero-local-import SymPy/mpmath verifier (`16/16` checks, `max_rel_err = 3.04e-14 <= 1e-9`) and certified by an 18-theorem Pure-`Init` Lean `4.36.0` proof (`0` external imports, `0` `Classical.choice`, `0` `native_decide`, `0` `sorry`, `12/12` live kernel mutations rejected).

1. **Pillar 1 (`OBSTRUCTED_TADPOLE_WHITNEY_BACKFIRE_AND_SM_GAP`, `0` unified survivors).** Across all 473.8M Kreuzer-Skarke CY3 polytopes (`h^{1,1} + h^{2,1} <= 502`, `hep-th/0002240`), local $SO(8)$ orientifolds satisfy $Q_O^{\rm cov} \le 504$ ($Q_O^{\rm quot} \le 252$), and adding $h^{1,1}_- \ge 1$ odd cycles to escape the Blumenhagen-Moster-Plauschinn (`0711.3389`) FI D-term wall strictly lowers the local Lefschetz bound by $-2 h^{1,1}_-$ to $Q_O^{\rm cov} \le 502$. Global Whitney branes raise $Q_O^{\rm cov}$ to $6664$ on `CQSV22 (11,491)` (`2204.13115`), but create $12,796$ D7-brane moduli ($h^{3,1}(Y_4) = 13,288$). Because every added complex-structure or D7 modulus yields only $\Delta Q_O^{\rm quot} = \tfrac{1}{4}\Delta h^{3,1}(Y_4)$, the Tadpole Conjecture (`2010.10519`) costs $4\alpha_{\rm TC} > 1$ times the gained charge, leaving a deficit of $-1097.33$ quotient units at $\alpha_{\rm TC} = 1/3$ ($-2514.72$ at $0.44$). For chiral SM escape, rigid $E_8$ flux breaking fails unconditionally (`2207.14319` Sec. 5.2). Rigid $E_6$ flux breaking on $dP_4$ (`2207.14319` Sec. 6) escapes `W28-B1`'s anticanonical $F_{11}$ $(4,6,12)$ wall with 3 chiral generations and exotic $(3,2)$ removal, but has $Q_O^{\rm cov} = 174 < 504$ ($Q_{\rm rem}^{\rm quot} = 68$), no Yukawa couplings in Sec. 6, no moduli stabilization, and no dS uplift.
2. **Pillar 2 (`OBSTRUCTED_GLOBAL_KKLT_VISE_WITH_SCOPED_FRONTIER`).** Solving $2 m_{3/2}\ln(M_P/m_{3/2}) \ge 30\,\text{TeV}$ exactly fixes the universal KKLT Cosmological Moduli Problem (CMP) floor $m_{3/2,\min} = 413.075\,\text{GeV}$, $|V_{\rm AdS}|_{\min} = 8.631 \times 10^{-32} M_P^4$, and $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} \ge 88.936$ (rising to $94.8\text{--}105.4$ at moderate $|W_0|$). Every small-$h^{2,1} \le 11$ CY3 orientifold (`MMNS24`, `CMMNS26`, and extremal KS `(491,11)` even at full $Q_O^{\rm quot}=252$) yields $\log_{10}\mathcal{N}_{\rm DD} \le 52.997$ and exact discrete self-dual Mazo-Odlyzko $\log_{10}\mathcal{N}_{\rm MO} \le 31.961$, falling short of $\Lambda_{\rm obs}$ by $\ge 35.94$ dex (DD) and $\ge 56.98$ dex (MO). Across all four KS CY3 BDGL ($g_s M^2 \ge 46.1$) throat scenarios, Plauschinn's large-complex-structure (LCS) stretched-cone bound (`2109.00029` Eq. 4.20, $c=1, \gamma=1$) caps $h^{2,1} \le \{39, 42, 35, 0\}$, strictly closing every scenario against both Mazo-Odlyzko ($h^{2,1}_{\min} = \{64, 58, 59, \infty\}$) and canonical Bousso-Polchinski ($h^{2,1}_{\min} = \{51, 51, 42, \infty\}$). Requiring ED3 string-frame volume control $\tau_{s,\min}^{\rm ED3} \ge 1$ at $g_s = 0.30$ with an orientifold pair of throats ($n_{\rm cf}=2$) overflows the local KS tadpole by itself ($Q_{\rm throat}^{\rm quot} = 264.51 > 252$, $L_{\rm bulk} = -15.51$).
3. **Pillar 3 (`OBSTRUCTED_TBRANE_AND_KKLT_FTERM_CONTROL_WALLS`).** Non-$\overline{D3}$ uplifts do not escape the vise. Pure D-terms vanish identically at SUSY AdS ($W \ne 0$). T-brane LVS (`Junghans 2609.35985`) requires $1 < \alpha < 9/8$ with optimal $\alpha = 20/19$ (exact Eq. 4.4 warping coefficient $190/9$), suppresses the volume modulus mass squared by $11/171$ so CMP forces $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} \ge 92.242$, and limits $|Q_3^{\rm cov}| \le \{0.010, 2.17, 10.06, 17.38\}$ for $N_c \in \{1, 6, 10, 12\}$ at $N_{D7} = 2$ for warping control $\lambda_W < 1$. Non-ISD F-term KKLT (`HLSS 2512.17995` Eq. 5.67) requires $|W_0|\mathcal{V}_E^{2/3} \gg 1$, forcing $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} \in [98.38, 110.38]$ across $\mathcal{V}_E \in [10^3, 10^6]$.
4. **Pillar 4 (`DIAGNOSTIC_WEAK_IIB_WAVE25_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS`).** Anchored strictly on audited Wave 25 `A5`/`A1c`/`A2d`/`A3g` (`8/8` pinned SHA-256 verified, zero reliance on refuted `W26-1`), all 4 weakly-coupled Type IIB PFV diagnostic benchmarks satisfy weak-coupling scale separation ($H_{\rm dS} \ll m_{\rm wKK} \ll M_{\rm KK}^{\rm bulk} \ll M_P$) and audited `A1c` SM IR positivity, while all 5 F-theory CY4s remain `OPEN` (strong coupling, absent Wilson coefficients). Because `0` unified microscopic models clear Pillars 1-3, Link 3 and Link 4 remain `false` and `gate_5_credit = "OPEN"`.

---

## Tadpole Normalization Dictionary and Erratum Audit

Following `CQSV22` (`2204.13115` fn. 2), Type IIB covering-space (upstairs) charges and F-theory quotient-space (downstairs) charges differ by an exact factor of $2$:

$$Q_O^{\rm cov} = \frac{\chi(Y_4)}{12} = 2\,Q_O^{\rm quot}, \qquad Q_O^{\rm quot} = \frac{\chi(Y_4)}{24} = \frac{1}{4}\bigl(8 + h^{1,1}(Y_4) + h^{3,1}(Y_4) - h^{2,1}(Y_4)\bigr).$$

In local $SO(8)$ orientifolds of a CY3 $X_6$, the Lefschetz formula gives $Q_{O,\rm loc}^{\rm cov} = 2 + (h^{1,1}_+ - h^{1,1}_-) + (h^{2,1}_- - h^{2,1}_+) = 2 + h^{1,1} + h^{2,1} - 2(h^{1,1}_- + h^{2,1}_+) \le 504$ ($Q_{O,\rm loc}^{\rm quot} \le 252$).

**Primary-source erratum caught (`BBGL20 2010.10519v3` Eq. 5.2).** For the smooth elliptic CY4 over $\mathbb{CP}^3$, `BBGL20` Eq. (5.2) prints $h^{2,1}(Z) = 2$ alongside $h^{1,1} = 2$, $h^{3,1} = 3878$, $h^{2,2} = 15564$, and $\chi = 23328$. The exact CY4 Euler relation $\chi = 6(8 + h^{1,1} + h^{3,1} - h^{2,1})$ gives $23316 \ne 23328$ for $h^{2,1} = 2$ and uniquely forces $h^{2,1} = 0$ (matching Klemm-Lian-Roan-Yau `hep-th/9701023` and $h^{2,2} = 2(22 + 2 h^{1,1} + 2 h^{3,1} - h^{2,1}) = 15564$). This correction is formalized in Lean Theorem 5 (`cy4_euler_extremal_and_bbgl_erratum`).

---

## Pillar 1: Global Tadpole Ceiling, Whitney Moduli Backfire, and Chiral SM Escape

| Model / Geometry | Class | Moduli ($h^{2,1}_-$ or $h^{3,1}$) | $Q_O^{\rm cov}$ | $Q_O^{\rm quot}$ | $Q_O^{\rm quot}/n_{\rm mod}$ | TC Margin ($\alpha=1/3$, quot) | Chiral SM / Escape Status |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `CMMNS26_Ex1` (`347,11`) | Published PFV | 11 | 360 | 180.0 | 16.364 | $+176.33$ | Fails $Q_O>504$, BDGL ($44.84$), $Q_{\rm rem}=0$, $\tau_s=0.234$, Jain |
| `KS_local_SO8 (491,11)` | KS extremal | 11 | 504 | 252.0 | 22.909 | $+248.33$ | Fails $Q_O>504$, Jain ($I_Q=0$), BMP07 ($h^{1,1}_-=0$), $\Lambda_{\rm obs}$ |
| `KS_exchange (491,11), h11-=1` | Odd-cycle bound | 11 | 502 | 251.0 | 22.818 | $+247.33$ | Escapes BMP07, lowers local $Q_O^{\rm cov}$ by $-2$, fails Jain |
| `KS_local_SO8 (11,491)` | KS extremal | 491 | 504 | 252.0 | 0.513 | $+88.33$ | Fails BDGL $n_{\rm cf}=2$ after TC ($g_s M^2 \le 38.85$), Jain |
| `CQV20_Whitney (2,132)` | Global Whitney | 617 | 292 | 146.0 | 0.237 | $-59.67$ | Backfires under TC ($\alpha \ge 1/3$); no chiral SM |
| `CGLP24_FI_Whitney (4,100)` | Chiral Whitney | 100 | 56 | 28.0 | 0.280 | $-5.33$ | Escapes Jain ($SO(10)\times Sp(2)$ toy), fails $Q_O>504$ & TC |
| `CQSV22_Whitney (11,491)` | Global Whitney | 13,288 | 6,664 | 3,332.0 | 0.251 | $-1,097.33$ | Escapes $Q_O>504$ & Jain, backfires by $12,796$ D7 moduli |
| `BBGL20_CP3_CY4` | Elliptic CY4 | 3,878 | 1,944 | 972.0 | 0.251 | $-320.67$ | Smooth Weierstrass; backfires under TC; no SM |
| `TW15_M_max` `(252,0,303148)` | Extremal CY4 | 303,148 | 151,704 | 75,852.0 | 0.250 | $-25,197.33$ | Backfires under TC; rigid $E_8$ flux breaking obstructed (`LT22`) |
| `WANG20_max_h11` `(303148,0,252)` | Extremal CY4 | 252 | 151,704 | 75,852.0 | 301.000 | $+75,768.00$ | **Open Corner R1:** clears TC, $g_s \sim O(1)$, 0 Kahler stab, 0 SM |
| `LT22_E6_dP4` Sec. 6 | Exc. flux breaking | N/A | 174 | 87.0 | N/A | $Q_{\rm rem}=68$ | Escapes `W28-B1` $(4,6,12)$ (3 gens), $Q_O^{\rm cov}<504$, no Yukawas/stab/dS |

**Exact CY4 Master Inequality (Lean Theorem 6).** Combining $Q_O^{\rm quot} = \tfrac{1}{4}(8 + h^{1,1}(Y_4) + h^{3,1}(Y_4) - h^{2,1}(Y_4))$ with $Q_{\rm flux}^{\rm quot} \ge \alpha_{\rm TC}\, h^{3,1}(Y_4)$ and $Q_{\rm flux}^{\rm quot} + Q_{\rm throat}^{\rm quot} + Q_{\rm SM}^{\rm quot} \le Q_O^{\rm quot}$ yields the exact linear inequality:

$$h^{1,1}(Y_4) - h^{2,1}(Y_4) + 8 \ge (4\alpha_{\rm TC} - 1)\,h^{3,1}(Y_4) + 4\bigl(Q_{\rm throat}^{\rm quot} + Q_{\rm SM}^{\rm quot}\bigr).$$

Whenever $\alpha_{\rm TC} > 1/4$, the coefficient $(4\alpha_{\rm TC} - 1)$ is strictly positive, proving that increasing $h^{3,1}(Y_4)$ via Whitney recombination or large-$h^{3,1}$ CY4s worsens the tadpole budget. At moderate $|W_0|$ BDGL ($Q_{\rm th}=102, Q_{\rm SM}=3$), requiring $h^{3,1}=100$ at $\alpha_{\rm TC} = 1/2$ forces $h^{1,1}(Y_4) \ge 512 > 502$. At the CMP-edge throat ($Q_{\rm th}=187, Q_{\rm SM}=3$), even $h^{3,1}=50$ at $\alpha_{\rm TC}=1/3$ forces $h^{1,1}(Y_4) \ge 768.67 > 502$, strictly outside the Kreuzer-Skarke CY3 envelope.

![Global Tadpole Ceiling, Whitney Moduli Backfire, and CY4 Master Inequality](figures/fig1_global_tadpole_whitney_backfire_and_cy4_master.png)

*Figure 1.* (a) Quotient tadpole $Q_O^{\rm quot} = \chi(Y_4)/24$ versus flux-stabilized moduli across published PFV vacua, KS local $SO(8)$ orientifolds, global Whitney CY3s (red arrow shows the $+12,796$ D7-moduli backfire on `CQSV22 (11,491)`), and extremal CY4 fourfolds (`WANG20` Open Corner R1 stands alone above the TC wedge). (b) Exact CY4 Master Inequality minimum $h^{1,1}(Y_4)$ vs $h^{3,1}(Y_4)$ relative to the KS CY3 envelope $h^{1,1} + h^{2,1} \le 502$.

---

## Pillar 2: Universal KKLT $\Lambda_{\rm obs}$ vs CMP vs Tadpole Conjecture Vise

Setting $m_{\rm mod} \simeq 2 m_{3/2}\ln(M_P/m_{3/2}) \ge 30\,\text{TeV}$ (using $M_P = 2.43536 \times 10^{18}\,\text{GeV}$) uniquely gives $m_{3/2,\min} = 413.07524714698\,\text{GeV}$, $|V_{\rm AdS}|_{\min} = 3 m_{3/2,\min}^2 M_P^2 = 8.6308438670546 \times 10^{-32} M_P^4$, and a universal fine-tuning floor $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} = \log_{10}(|V_{\rm AdS}|_{\min}/\Lambda_{\rm obs}) = 88.936053260245$.

We calibrate our discrete lattice saddle-point counter (Mazo-Odlyzko / Taylor-Wang `1511.03209`) against `TW15` Eqs. (3.4) and (3.6): at $b/Q = 24$ we obtain $\log_{10}\mathcal{N}/Q = 3.5839$ (published `3.59`), and at self-dual $b/Q = 12$ we obtain $2.9444$ (published `2.95`). Evaluating all four BDGL ($g_s M^2 = 46.1$) KS CY3 scenarios with $Q_{\rm SM}^{\rm quot} = 3$ and $Q_O^{\rm quot} = 252$:

| KS CY3 BDGL Scenario | $Q_{\rm throat}^{\rm quot}$ | $L_{\rm bulk}^{\rm quot}$ | $\log_{10}\mathcal{N}_{\rm vac}^{\rm req}$ | $h^{2,1}_{\min}$ (DD $\mathcal{C}=1$) | $h^{2,1}_{\min}$ (BP $q^{1/2}=1/6$) | $h^{2,1}_{\min}$ (MO self-dual) | $h^{2,1}_{\max}$ (Plauschinn $c=1$) | $h^{2,1}_{\max}$ (Linear TC $0.44$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `modW0_1e-2_ncf2` | 89.35 | 159.65 | 104.68 | 32 | 51 | 64 | **39** | 362 |
| `modW0_1e-2_ncf1` | 44.68 | 204.32 | 104.68 | 30 | 51 | 58 | **42** | 464 |
| `tauS1_W0_1e-9_ncf1` | 132.26 | 116.74 | 90.86 | 30 | 42 | 59 | **35** | 265 |
| `tauS1_W0_1e-9_ncf2` | **264.51** | **-15.51** | 90.86 | none | none | none | **0** | 0 |

Three quantitative obstructions follow directly from this table:

- **Small-$h^{2,1} \le 11$ exclusion.** Every published PFV vacuum and extremal KS `(491,11)` misses $\Lambda_{\rm obs}$ by $35.94\text{--}84.08$ dex under Denef-Douglas (`hep-th/0404116`) and $56.98\text{--}91.56$ dex under self-dual Mazo-Odlyzko (`KS (491,11)` full $Q_O^{\rm quot}=252$: $\log_{10}\mathcal{N}_{\rm DD} = 52.997$, $\log_{10}\mathcal{N}_{\rm MO} = 31.961$ vs floor $88.936$).
- **Plauschinn LCS closure.** Under Plauschinn's stretched-cone bound (`2109.00029` Eq. 4.20, $Q_{\rm flux} \ge \frac{1}{2} c (h^{2,1})^{1/3} (h^{2,1}/2.6)^{2.5}$ at $c=1, \gamma=1$), all four BDGL scenarios close strictly against both exact self-dual Mazo-Odlyzko ($h^{2,1}_{\max} \le 42 < 58 \le h^{2,1}_{\min}$) and canonical Bousso-Polchinski ($h^{2,1}_{\max} \le 42$ vs $h^{2,1}_{\min} \in \{42, 51\}$, strictly closed at $n_{\rm cf}=2$ and $\tau_s=1$).
- **ED3 string-frame control vs throat overflow.** Enforcing $\tau_{s,\min}^{\rm ED3} = g_s S_{\min}/(2\pi) \ge 1$ requires $|W_0| \lesssim e^{-2\pi/g_s}$ ($10^{-9.10}$ at $g_s = 0.30$). With $n_{\rm cf} = 2$ orientifold-image throats, the BDGL throat charge alone reaches $264.51 > 252$ ($L_{\rm bulk} = -15.51 < 0$).

---

## Pillar 3: Non-$\overline{D3}$ Uplifts and Global F-Theory Check

1. **Pure D-term uplift.** For gauge-invariant $W \ne 0$, the exact 4D $\mathcal{N}=1$ supergravity identity $D_a = -i (X_a^i D_i W)/W$ forces $D_a = 0$ at any supersymmetric AdS minimum ($D_i W = 0$), yielding zero positive uplift without F-term SUSY breaking.
2. **T-brane LVS uplift (`Junghans 2609.35985`).** Balancing the $V_{\rm up} \propto \mathcal{V}^{-8/3}$ T-brane term requires $1 < \alpha < 9/8$ for metastability, with optimal $\alpha = 20/19$ setting both Eq. (4.4) warping coefficients to exact $190/9$. At the LVS AdS minimum, $|V_{\rm AdS}|/(m_{2,\rm AdS}^2 M_P^2) = 2/27$ imposes a CMP floor $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} = 91.051$. At the T-brane dS minimum ($\alpha = 20/19$), the volume modulus mass squared drops by exact $11/171$, raising $|V_{\rm AdS}|/(m_{2,\rm dS}^2 M_P^2) = 38/33$ and tightening the CMP floor to $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} = 92.242$. Simultaneously, the warping control parameter $\lambda_W \propto |Q_3^{\rm cov}| N_{D7}^4 / N_c^3 < 1$ restricts $|Q_3^{\rm cov}| \le \{0.010, 2.17, 10.06, 17.38, 271.61\}$ for $N_c \in \{1, 6, 10, 12, 30\}$ at $N_{D7} = 2$ (and drops by $16/81$ for $N_{D7} = 3$), matching Junghans's finding of `0` models with $\lambda_W \ll 1$ and $|Q_3^{\rm cov}| \le 30$ across $\sim 600$ orientifold scans.
3. **Non-ISD F-term KKLT/LVS uplift (`HLSS 2512.17995`).** In KKLT, Eq. (5.67) demands $|W_0|\mathcal{V}_E^{2/3} \gg 1$ to suppress warping backreaction. This forbids exponentially small $|W_0|$ and forces $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} \in [98.38, 110.38]$ across $\mathcal{V}_E \in [10^3, 10^6]$ for $C_{\rm ctrl} \in [1, 10]$. In LVS, warping scales as $\mathcal{V}_E^{-1/2}$ or $\mathcal{V}_E^{-1/6}$, leaving an explicit open corner (**R4**) subject to CMP $\log_{10}\mathcal{N}_{\rm vac}^{\rm req} \ge 91.05$ and zero explicit global flux models.

![KKLT Lambda_obs vs CMP vs Plauschinn LCS Vise and Non-Anti-D3 Control Wall](figures/fig2_kklt_lambda_cmp_vise_and_non_antid3_control.png)

*Figure 2.* (a) Required bulk flux tadpole vs $h^{2,1}(X_6)$ comparing linear TC ($\alpha \in \{1/3, 0.44, 2/3\}$) and Plauschinn LCS cone narrowing against the maximal KS BDGL bulk budget $L_{\rm bulk} = 159.6$ and the DD, BP, and Mazo-Odlyzko $\Lambda_{\rm obs}$ tuning floors. (b) Junghans T-brane warping parameter $\lambda_W$ vs covering-space D3 tadpole $|Q_3^{\rm cov}|$ across $N_c \in \{1, 6, 10, 12, 30\}$, with the CMP-forced $\log_{10}\mathcal{N}_{\rm vac}^{\rm req}$ summary inset.

---

## Pillar 4: Audited Wave 25 Link-1 Positivity Audit and `X26-1` Containment

Link 1 is anchored exclusively on audited Wave 25 tracks merged on `1dcaa9a6` (`A5`, `A1c`, `A2d`, `A3g`; `8/8` pinned SHA-256 digests verified). Refuted `W26-1` (`ab0ae252`) is never imported, referenced as a baseline, or granted credit (`w26_1_dependency_used = false`, `fabricated_proxy_spectrum_used = false`).

- **Live `A1c` calibration:** Standard Model 1-loop photon/graviton IR EFT at $(M=m_e, m_{\rm IR}=H_0)$ passes all 6 `A1c` WGC benchmarks (pure $g_2$ margin $+2.957 \times 10^{38}$, full RN-WGC matrix margin $+2.150 \times 10^{38}$). Flipping the SM sign rejects all 6 benchmarks ($-2.957 \times 10^{38}$), and mutating the off-diagonal $2\times 2$ matrix entry is rejected with certified determinant upper bound $-0.15294 < 0$.
- **Weakly-coupled IIB diagnostic benchmarks (`MMNS24_Ex1/Ex4`, `CMMNS26_Ex1/Ex3`):** All 4 satisfy weak-coupling dispersive scale separation ($\log_{10}(H_{\rm dS}/m_{\rm wKK}) \in [-5.64, -2.68]$) and audited `A1c` SM IR positivity. Each is explicitly tagged `diagnostic_eft_benchmark_not_unified_survivor = true` because all 4 fail Pillars 1-2.
- **Strongly-coupled F-theory CY4s (`TW15`, `WANG20`, `BBGL20`, `LT22`, `CHLLT19`):** All 5 remain `OPEN` on Link 1 and Link 4 because no stabilized vacuum or same-model Wilson coefficients exist.

---

## Honest Residual Open Frontier (Why Verdict Is Scoped, Not Unconditional)

Four explicit corners remain mathematically open outside our proved obstructions, justifying the frozen verdict `SCOPED_OBSTRUCTION_GLOBAL_KKLT_VISE` and `gate_5_credit = "OPEN"`:

- **R1 (Large-$h^{1,1}(Y_4) \gg h^{3,1}(Y_4) \ge 100$ F-theory CY4s):** Geometries such as `WANG20 X_4^{max h11}` `(303148, 0, 252)` satisfy the CY4 Master Inequality with $Q_O^{\rm quot} = 75,852 \gg 84$, but lack weak-coupling control ($g_s \sim O(1)$), explicit Kahler stabilization, chiral SM spectra, and controlled dS uplifts.
- **R2 (Measure-zero Tadpole Conjecture counterexamples):** Non-generic LCS flux families with $\alpha_{\rm TC} < 1/4$ (e.g. `MPW21 2105.09326` linear scenario) invert $(4\alpha_{\rm TC} - 1) > 0$, but have `0` complete stabilized dS + chiral SM realizations.
- **R3 (Intermediate-$h^{2,1}$ non-componentwise CY3s without Plauschinn LCS cone narrowing):** Under linear TC ($\alpha=0.44$) plus $\mathcal{C}_{\rm mod}=1$ Denef-Douglas alone, an arithmetic window $h^{2,1} \in [32, 362]$ remains open if Plauschinn LCS narrowing is omitted. All local-$SO(8)$ orientifolds in this window are blocked by `Jain 2610.28730` ($I_Q=0$), and `0` explicit non-componentwise PFV/KKLT realizations exist.
- **R4 (Non-ISD F-term uplifted LVS):** `HLSS 2512.17995` shows parametric $\mathcal{V}_E^{-1/2}$ or $\mathcal{V}_E^{-1/6}$ warping suppression in LVS, avoiding the KKLT warping wall, but still requiring CMP-forced $\mathcal{N}_{\rm vac} \ge 10^{91.05}$ with `0` explicit global flux + SM models.

---

## Verification Summary and Reproduction Commands

| Gate / Check | Result | Key Metric |
| :--- | :--- | :--- |
| Task-0 Frozen Gate Immutability | `PASS` | `0`-byte git diff vs `092f8f41`; 4/4 exact SHA-256 |
| `V1A` Independent Cross-Check | `PASS` | `0` local imports (AST); `16/16` checks; `max_rel_err = 3.04e-14` |
| `V1B` Pure-`Init` Lean `4.36.0` | `PASS` | `18` theorems (`15` zero-axiom), `0` warnings/`sorry`/`Classical.choice`/`native_decide`, `12/12` mutations rejected |
| `V2` Figures, JSON, Hygiene | `PASS` | 300-dpi PNGs, Arial-only PDFs (`pdffonts`), strict RFC-8259 JSON, `0` banned tokens/home paths |
| Full `pytest` Suite | `PASS` | `pytest -p no:cacheprovider -W error` (all gate + end-to-end + tamper tests) |

Reproduce and audit locally on single-threaded CPU:

```bash
cd exploratory/wave29_G_global_ftheory_large_h11_pfv_closure
export PATH="$HOME/.elan/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 python3 reproduce.py --all
nice -n 19 python3 reproduce.py --check
nice -n 19 pytest -p no:cacheprovider -W error
```
