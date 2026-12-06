# Wave 28 Track W28-A: Non-Perturbative M-Theory on $G_2$-Holonomy Manifolds ($X_7$) — Moduli Stabilization, $G_2$ Axiverse Hydra, Chiral SM/$SU(5)$, Dark Matter/Proton Decay, & Link 1/4 Audit

**Frozen 3-Way Verdict:** **`SCOPED_OBSTRUCTION_G2_MTHEORY`**  
**Unified Compact $G_2$ Survivors (Pillars 1–3 + Link 1):** `0`  
**Link 1 (`W26-1` EFT Gate):** Weak-coupling EFT benchmarks `ADMISSIBLE`; **Link 3 / Link 4 (`gate_5_credit`):** Fail-closed **`OPEN`** (`fabricated_proxy_spectrum_used = false`, zero Link-4 credit claimed)  
**Verification:** `16/16` zero-import independent cross-checks (`high_precision_max_rel_err = 1.96e-16 <= 1e-9`), `19` pure-`Init` Lean 4.36.0 theorems (`0` external imports, `0` warnings, `0` `sorry`/`Classical.choice`/`native_decide`, `10/10` live failing kernel mutations rejected), `reproduce.py --check` byte-identical, Arial-only 300-dpi PNG/PDF (`pdffonts` verified), `$0` remote cloud spend (`0` tracked cloud runs).

---

## Executive Summary

Compact 11D M-theory on singular $G_2$-holonomy 7-manifolds ($X_7$) offers an attractive non-perturbative alternative to Type IIB flux vacua: $b_3(X_7)$ geometric moduli stabilize via two hidden-sector gaugino condensates with F-term meson de Sitter uplift (no $\overline{D3}$ throat, no $W_0$ flux landscape), while non-Abelian gauge groups and chiral matter live on codimension-4 ADE and codimension-7 conical singularities.

Auditing the full pipeline from compact $G_2$ geometry through 120-digit $\mathcal{N}=1$ supergravity stabilization, $G_2$ Axiverse cosmology, Day-0 experimental bounds, and the pinned `W26-1` multi-channel positivity gate yields **zero compact $G_2$ survivors** (`SCOPED_OBSTRUCTION_G2_MTHEORY`) due to five compounding, mathematically verified obstructions:

1. **Zero Compact Chiral + Racetrack Geometries (Pillar 1):** Across all three proved compact $G_2$ constructions — Joyce orbifold resolutions ($b_3 \in [43, 215]$), $\sim 5\times 10^7$ Twisted Connected Sums (`TCS`, $b_2 + b_3 \equiv 1 \pmod 2$, $b_3 \ge 23$), and Extra-Twisted Connected Sums (`ETCS`, Table 4 even $b_3 \in [60, 156]$) — every known compact singular metric stops at codimension $\le 6$ (strictly non-chiral, $\chi_{\rm net} = 0$) and provides zero matched rigid $b_1 = 0$ $S^3/\Gamma$ racetrack pairs with proportional gauge kinetic functions ($f_1 = f_2$, $Q - P = 3$).
2. **No Exact Singular Compact $G_2$ Metric, Pigeonhole 3-Cycle SUGRA Breakdown, & Uncontrolled Meson VEV (Pillar 2):** Zero exact compact singular $G_2$ metrics or Kähler potentials exist (`0`). Full 120-digit $(2b_3 + 2)\times(2b_3 + 2)$ real Hessians on the Acharya–Bobkov–Kane–Kumar–Shao (`ABKKS`) degree-$7/3$ monomial/polynomial ansätze confirm zero tachyons, 1 heavy axion ($m_a \approx 265\, m_{3/2}$), and **exact $b_3$ flat axions** ($0$ to $< 10^{-40}$). However: (i) the exact Pigeonhole bound $\min_i(N_i s_i) \le V_Q / b_3$ breaks 11D SUGRA control ($s_{\min} < 1$) at $b_3 \ge 50$ for $Q=15$ ($V_Q = 48.82$) and at $b_3 = 100$ even for $Q=30$ ($A_{57}$ singularity, $V_Q = 97.65$, $s_{\min} = 0.976$, $V_X = 0.946 < 1$), while hierarchical Acharya–Pongkitivanichkul (`AP15`, `1512.07907`) exponents fail $s_{\min} > 1$ already at $b_3 \ge 12$; (ii) F-term dS uplift fixes a near-Planckian canonical meson VEV $\phi_c^2 = 0.7462$ ($\phi_c = 0.8638\, M_P \gg 0.5\, M_P$), where an unknown quartic Kähler term $c_4 = +0.01$ in $\Delta K = c_4(\phi\bar\phi/V_X)^2$ plunges $V_0 / (m_{3/2}^2 M_P^2)$ from $+10^{-24}$ into $-0.0420$ AdS; and (iii) any gauge-kinetic mismatch $f_1 \neq f_2$ (even 2%) destroys the controlled dS stationary point.
3. **The $G_2$ Multi-Axion Dark Radiation Hydra (Pillar 3A):** Low-temperature moduli reheating ($T_{\rm rh} \sim 5\text{--}50\,\text{MeV} < T_{\rm QCD}$, $g_*(T_{\rm rh}) = 10.75$) removes entropy dilution ($\Delta N_{\rm eff} = \frac{43}{7}\Gamma_{\rm ax}/\Gamma_{\rm vis}$), tightening the ACT DR6 95% CL limit $\Delta N_{\rm eff} < 0.17$ (`2503.14454`) into a branching ceiling $\Gamma_{\rm ax}/\Gamma_{\rm vis} < 2.77\%$. All $(b_3 - 1)$ light moduli satisfy $\delta V_X = 0$ (zero universal Higgs coupling) while canonical axion couplings scale as $1/\sqrt{a_k} \propto \sqrt{b_3}$, yielding the exact closed-form Hydra law $\Delta N_{\rm eff}(\text{last mode}, Z_H = 1) = \frac{43}{49}(b_3 - 2) / [1 + \frac{9/7}{b_3 - 1}]$: **`17.74`** at min TCS ($b_3 = 23$), **`35.26`** at min Joyce ($b_3 = 43$), and **`85.26`** at $b_3 = 100$ (even the best single light modulus gives `1.70`–`1.96`, $>10\times$ above `0.17`; `AP15` hierarchical exponents fail both $\Delta N_{\rm eff} < 0.17$ and $s_{\min} > 1$). Realistic $b_3 \ge 23$ survivors: **`0`**.
4. **Triple Day-0 Phenomenological Guillotine — Wino DM, Stellar BHSR, & Proton Decay (Pillar 3B–D):**
   - *Wino DM:* First-principles 2-channel Schrödinger Sommerfeld integration (`1307.4082`) graded against the August 2026 H.E.S.S. 546h Inner Galaxy Survey line search (`2608.07234`), Fermi-LAT dSph $W^+W^-$, and LHC disappearing tracks ($m_{\tilde W} \ge 500\,\text{GeV}$) excludes 100% Wino dark matter across the entire `200 GeV`–`10 TeV` range on Einasto/NFW. At the thermal $2.9\,\text{TeV}$ point, $\langle\sigma v\rangle_{\rm line}^{\rm NLO} = 5.06\times 10^{-26}\,\text{cm}^3\text{s}^{-1}$ exceeds H.E.S.S. 2026 by $77.8\times$ on Einasto ($6.5\times 10^{-28}$) and $13.4\times$ even on cored cNFW ($3.77\times 10^{-27}$). The canonical non-thermal $G_2$-MSSM grid ($\gamma_W = 0.004, D_X = 4$) has **`0` survivors** on both Einasto and cNFW.
   - *Black-Hole Superradiance:* Democratic $G_2$ axion decay constants $f_a \in [3.5, 7.4]\times 10^{16}\,\text{GeV}$ exceed the stellar-mass BHSR floor $10^{14}\,\text{GeV}$ (`2412.03655`, immune to the October 2026 SMBH nuclear-star quenching caveat `2610.40895`). The probability that zero axions land in the excluded stellar-mass band $[10^{-14}, 10^{-10}]\,\text{eV}$ drops to $2.45\times 10^{-3}$ at $b_3 = 43$ and $7.04\times 10^{-7}$ at $b_3 = 100$.
   - *Proton Decay:* Friedmann–Witten (`hep-th/0211269`) KK threshold enhancement suppresses minimal $S^3/\mathbb{Z}_2$ ($L(Q) = 8, C = 1$) to $\tau(p\to e^+\pi^0) = 1.81\times 10^{34}\,\text{yr}$, below the Super-K 90% CL limit $2.4\times 10^{34}\,\text{yr}$ (`2010.16098`); even the optimal $S^3/\mathbb{Z}_6$ lens space ($L(Q) = 6, \tau = 2.65\times 10^{34}\,\text{yr}$ at $C=1$) lies squarely inside Hyper-K 10-year reach ($7.8\times 10^{34}\,\text{yr}$, `1805.04163`).
5. **Link 1 (`W26-1`) Pass vs Link 3/4 Fail-Closed Status (Pillar 4):** Weakly coupled $G_2$ EFT scale benchmarks (`BM1` Friedmann–Witten $S^3/\mathbb{Z}_2$, `BM2` AB08 $M_{11} = 3.29\times 10^{16}\,\text{GeV}, M_{\rm KK} = 8.16\times 10^{15}\,\text{GeV}$) pass the pinned `W26-1` single-channel and coupled multi-channel SDP bounds (`ADMISSIBLE`, margins $+223.7$ and $+90.9$). Because zero compact $G_2$ models clear Pillars 1–3, Link 3 and Link 4 remain fail-closed **`OPEN`**.

---

## Pillar 1: Compact $G_2$ Geometry, Chiral SM/$SU(5)$, & Racetrack Cycles

Primary literature verification via alphaXiv PDFs also resolved three prompt citation mismatches before Task-0 freeze: the $G_2$ Axiverse paper is Acharya–Bobkov–Kumar `1004.5138` (`1006.3272` is Acharya–Kane–Kuflik on scalar mass bounds), and the Braun–Del Zotto–Halverson–Larfors–Morrison–Schäfer-Nameki compact singular TCS and M2-instanton papers are `1708.07215`, `1803.02343`, and `1812.06072` (`1703.01285` and `1803.02373` are unrelated non-HEP papers).

| $G_2$ Construction Family | Compact Proved | Known Count | $b_2(X_7)$ | $b_3(X_7)$ | Max Singularity Codim. | Compact Chiral SM ($3\text{ gen}$) | Matched Rigid $S^3/\Gamma$ Racetrack | Exact Singular Global $K$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Joyce Orbifolds** ($T^7/\Gamma$; `hep-th/0411071`, `2309.12869`) | Yes | $\sim 10^2$ | $0$–$36$ | $43$–$215$ | $6$ | `0` | `0` | No (small-blowup ansatz) |
| **TCS** (`1207.4470`, `1412.4123`, `1708.07215`, `1803.02343`) | Yes | $\sim 5\times 10^7$ | $0$–$20$ | $23$–$250$ | $6$ (strict no-go) | `0` ($\chi_{\rm net} \equiv 0$) | `0` ($S^1\times S^2$ or $\infty$ M2) | No (Kovalev neck `1702.05435`) |
| **ETCS** (`1809.09083` Table 4, `2010.16367`) | Yes | $\sim 10^3$ | $0$–$10$ | $60$–$156$ | $6$ (smooth) | `0` | `0` | No (cylindrical gluing) |
| **Local Cones / Higgs Bundles** (`hep-th/0109152`, `1812.06072`) | **No** | N/A | N/A | N/A | $7$ (local only) | Local only (`0` compact) | `0` | No (non-compact) |

- **TCS Parity & Chirality No-Go:** Every TCS manifold obeys $b_2 + b_3 \equiv 1 \pmod 2$ (14 CHNP quartic benchmarks all have odd $b_3 \in [91, 155]$), whereas Nordström's 25 Table 4 ETCS $\pi/4$-matchings have $b_2 = 0$ and even $b_3 \in [60, 156]$. Gluing $S^1 \times \text{ACyl-CY}_3$ caps singularity codimension at $6$ (`1708.07215` p. 39, `1812.06072` p. 4), proving $\chi_{\rm net} = 0$ across all $\sim 5\times 10^7$ TCS pairs. Moreover, canonical CHNP rigid associatives have topology $S^1\times S^2$ ($b_1 = 1$, introducing adjoints that spoil pure SYM gaugino condensation), while rational homology $S^3$ cycles in elliptically fibered TCS receive infinitely many wall-crossing M2-instantons (`1803.02343`).
- **Local Wilson Lines & Racetrack Rank Tension:** On a local lens space $Q_{\rm vis} = S^3/\mathbb{Z}_q$ (`hep-th/0211269`), discrete Wilson lines break $SU(5) \to G_{\rm SM}$ with exact $k_Y = 5/3$ and doublet-triplet splitting for $q \in \{2,3,4,6,7,8,9,12\}$ ($q=5$ is trivial because $5w \equiv 0 \pmod 5$). For minimal $S^3/\mathbb{Z}_2$ ($L(Q) = 8$, $\alpha_{\rm GUT}^{-1} = 25$), $V_7 = 500.70$, $M_{11} = 1.929\times 10^{17}\,\text{GeV}$, and $M_{\rm KK} = 7.938\times 10^{16}\,\text{GeV}$. Meanwhile, ABKKS zero-CC tuning (`0810.3285` Eq. (141)) requires $\Delta Q = Q - P \ge 3$ ($P_{\rm eff} = 63.47$ analytically; $61.65$ exact numerical); obtaining $f_1 = f_2$ from one rigid cycle via $SU(P+1+Q) \to SU(P+1)\times SU(Q)\times U(1)$ demands an unconstructed $A_{57}$ singularity at $(P,Q) = (27,30)$.

---

## Pillar 2: 120-Digit Full $(2b_3 + 2)\times(2b_3 + 2)$ Real dS Moduli Stabilization & SUGRA Control

At 120-digit `mpmath` working precision, we construct the exact real kinetic metric $\mathcal{G}_{AB} = 2\operatorname{Re}(J^\dagger K_{I\bar J} J)$ and full $(2b_3+2)\times(2b_3+2)$ real Hessian $H_V$ directly from the $\mathcal{N}=1$ SUGRA potential $V = e^K(K^{I\bar J}D_I W D_{\bar J}\bar W - 3|W|^2)$ with $K = -3\ln(4\pi^{1/3} V_X) + \phi\bar\phi/V_X + c_4(\phi\bar\phi/V_X)^2$ and $W = A_1\phi^{-2/P} e^{i(2\pi/P) f_1} - A_2 e^{i(2\pi/Q) f_2}$. Full-vs-reduced Hessian cross-checks agree to $8.91\times 10^{-60}$, and the TCS Kovalev-limit Kähler potential (`1702.05435` Eq. (4.13)) satisfies $K^{I\bar J} K_I K_{\bar J} = 7$ to $< 10^{-110}$ (tree-level runaway $V_{\rm tree} = +4 e^K |W_0|^2 > 0$).

| Benchmark / Stress Test (120-dps) | $b_3$ | $(P,Q)$ | $V_0 / (m_{3/2}^2 M_P^2)$ | $s_{\min}$ ($l_{11}^3$) | $V_X$ | $\phi_c^2$ | Tachyons | Flat Axions | Status |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| AB08 Eq. (147) non-diag (`0810.3285`) | $2$ | $(27,30)$ | $+1.00\times 10^{-24}$ | $34.52$ | $17226.45$ | $0.7462$ | `0` | `2` ($= b_3$) | Ansatz only; $\phi_c = 0.864\, M_P$ |
| AB08 + subleading M2 instantons | $2$ | $(27,30)$ | $+1.00\times 10^{-24}$ | $34.52$ | $17226.45$ | $0.7462$ | `0` | `0` (all lifted) | $m_a^2/m_{3/2}^2 = 1.8\times 10^{-20}, 6.9\times 10^{-11}$ |
| Non-diag $b_3=3$ full $8\times 8$ Hessian | $3$ | $(27,30)$ | $+1.00\times 10^{-24}$ | $28.73$ | $6246.62$ | $0.7462$ | `0` | `3` ($= b_3$) | Exact $b_3$ flat axions verified |
| Democratic min TCS ($Q=15$ / $30$) | $23$ | $(12,15)$ / $(27,30)$ | $+1.00\times 10^{-24}$ | $2.12$ / $4.25$ | $5.79$ / $29.19$ | $0.7462$ | `0` | $23$ | $V_X < 10$ at $Q=15$; Hydra fails |
| Democratic min Joyce ($Q=15$ / $30$) | $43$ | $(12,15)$ / $(27,30)$ | $+1.00\times 10^{-24}$ | $1.14$ / $2.27$ | $1.34$ / $6.78$ | $0.7462$ | `0` | $43$ | $V_X < 10$ for BOTH $Q=15, 30$ |
| Democratic $b_3=50$ ($Q=15$) | $50$ | $(12,15)$ | $+1.00\times 10^{-24}$ | **`0.976`** | **`0.946`** | $0.7462$ | `0` | $50$ | **11D SUGRA breakdown** ($s_{\min} < 1$) |
| Democratic $b_3=100$ ($Q=30, A_{57}$) | $100$ | $(27,30)$ | $+1.00\times 10^{-24}$ | **`0.976`** | **`0.946`** | $0.7462$ | `0` | $100$ | **11D SUGRA breakdown** ($s_{\min} < 1$) |
| AP15 double-moduli ($\epsilon N = 0.1$) | $23$ / $43$ | $(27,30)$ | $+1.00\times 10^{-24}$ | **`0.465`** / **`0.238`** | — | $0.7462$ | `0` | $b_3$ | **11D SUGRA breakdown** ($e^{-2\pi s_{\min}} = 0.054\text{--}0.224$) |
| AP15 geometric ($r = 1.5$) | $23$ / $43$ | $(27,30)$ | $+1.00\times 10^{-24}$ | **`0.0065`** / **`2.0e-6`** | — | $0.7462$ | `0` | $b_3$ | **Severe SUGRA collapse** |
| Quartic meson $\Delta K$, $c_4 = +0.01$ | $2$ | $(27,30)$ | **`-0.0420`** | $34.47$ | — | $0.7908$ | `0` | `2` | **AdS collapse** destroys dS uplift |
| Quartic meson $\Delta K$, $c_4 = +0.05$ | $2$ | $(27,30)$ | **`-0.1638`** | — | — | $0.9475$ | `0` | `2` | Deep AdS ($c_4 \phi_c^4 = 0.0449$) |
| Non-proportional $f_1 \neq f_2$ ($\ge 2\%$) | $2$ | $(27,30)$ | No dS min | — | — | — | — | — | Stationary point destroyed ($\|\nabla V\| > 400$) |

![Pillar 2 120-digit G2 SUGRA Pigeonhole 3-Cycle Volume Wall and Quartic Meson Kahler Collapse](figures/fig1_g2_moduli_stab_control_and_meson_vev.png)
*Figure 1. (a) Exact Pigeonhole 3-cycle volume wall $s_{\min} \le V_Q/b_3$ across realistic compact $G_2$ third Betti numbers ($b_3 \ge 23$ TCS, $\ge 43$ Joyce, $\ge 60$ ETCS) for democratic and hierarchical `AP15` volume exponents. (b) 120-digit re-minimized vacuum energy $V_0 / (m_{3/2}^2 M_P^2)$ versus unknown quartic meson Kähler coefficient $c_4$: because $\phi_c^2 = 0.7462$ ($\phi_c = 0.864\, M_P$), $c_4 = +0.01$ already collapses the tuned dS vacuum into AdS ($-0.0420$).*

---

## Pillar 3: $G_2$ Multi-Axion Hydra & Day-0 Experimental Guillotines

### 3.1 The $G_2$ Multi-Axion Dark Radiation Hydra (`1512.07907`, `2503.14454`)
For a generic compact $G_2$ manifold with $b_3 \ge 23$, the 2-term racetrack produces one heavy modulus/axion pair ($m \approx 265\, m_{3/2}$) and $(b_3 - 1)$ light moduli ($m_X \approx 1.14\, m_{3/2}$) paired with $b_3$ light axions. Because $m_X \sim 30\text{--}100\,\text{TeV}$ gives $T_{\rm rh} \sim 5\text{--}50\,\text{MeV} < T_{\rm QCD}$ ($g_*(T_{\rm rh}) = 10.75 = g_*(T_\nu)$), there is zero entropy dilution:
$$\Delta N_{\rm eff} = \frac{43}{7}\frac{\Gamma(X \to a a)}{\Gamma(X \to \text{SM})} < 0.17 \quad \text{(ACT DR6 95\% CL)} \quad \Longrightarrow \quad \frac{\Gamma_{\rm ax}}{\Gamma_{\rm vis}} < 2.767\%.$$
Because all $(b_3 - 1)$ light moduli are orthogonal to $\delta V_X$, the universal volume-Higgs coupling vanishes; even with maximal angular Higgs coupling $Z_H = 1$ plus localized SM gauge bosons ($f_{\rm vis} = z_1$), projecting the canonical cubic couplings $U_{kj}/\sqrt{a_k}$ onto the $(b_3 - 1)$ light axions yields the exact closed-form Hydra scaling:
$$\Delta N_{\rm eff}(\text{last mode}, Z_H = 1) = \frac{43}{49}\,\frac{b_3 - 2}{1 + \frac{9/7}{b_3 - 1}} \;\xrightarrow{b_3 \gg 1}\; \frac{43}{49}\, b_3.$$

| Regime ($T_{\rm rh} = 20\,\text{MeV}, Z_H = 1$) | $b_3$ | $\Delta N_{\rm eff}$ (last mode) | $\Delta N_{\rm eff}$ (ensemble avg) | $\Delta N_{\rm eff}$ (best mode) | $s_{\min}$ ($Q=30$) | ACT DR6 $< 0.17$ + SUGRA |
|---|---:|---:|---:|---:|---:|---|
| Toy minimal ($b_3 = 2$, 1 light axion) | $2$ | `0.000` (diag) / `0.101` (AB08) | `0.000` | `0.000` | $49.06$ | Toy only (no compact $G_2$) |
| Toy $b_3 = 3$ democratic | $3$ | **`0.614`** | **`0.497`** | **`0.384`** | $32.71$ | **FAIL** ($\Delta N_{\rm eff}$) |
| Min TCS ($b_3 = 23$) democratic | $23$ | **`17.74`** | **`12.44`** | **`1.70`** | $4.27$ | **FAIL** ($\Delta N_{\rm eff}$) |
| Min Joyce ($b_3 = 43$) democratic | $43$ | **`35.26`** | **`24.76`** | **`1.85`** | $2.28$ | **FAIL** ($\Delta N_{\rm eff}$) |
| ETCS ($b_3 = 60$) democratic | $60$ | **`50.17`** | **`35.25`** | **`1.91`** | $1.64$ | **FAIL** ($\Delta N_{\rm eff}$) |
| Typical $b_3 = 100$ democratic | $100$ | **`85.26`** | **`59.98`** | **`1.96`** | **`0.981`** | **FAIL BOTH** |
| `AP15` double-moduli ($\epsilon N = 0.1$) | $43$ | **`14.39`** | **`253.32`** | **`14.39`** | **`0.239`** | **FAIL BOTH** |
| `AP15` geometric ($r = 1.5$) | $43$ | **`27.86`** | **`233.40`** | **`6.79`** | **`1.97e-6`** | **FAIL BOTH** |

### 3.2 Wino Dark Matter (H.E.S.S. 2026), BHSR, & Friedmann–Witten Proton Decay
- **First-Principles Sommerfeld Wino vs H.E.S.S. 2026 (`2608.07234`):** Solving the 2-channel $(\chi^0\chi^0, \chi^+\chi^-)$ radial Schrödinger equation (`DOP853`, $\delta m = 164.4\,\text{MeV}$) with NLL electroweak Sudakov resummation reproduces the Sommerfeld resonance at $m_{\tilde W} = 2.35\,\text{TeV}$ ($\langle\sigma v\rangle_{\rm line}^{\rm NLO} = 1.63\times 10^{-23}\,\text{cm}^3\text{s}^{-1}$) and gives $\langle\sigma v\rangle_{\rm line}^{\rm NLO} = 5.058\times 10^{-26}\,\text{cm}^3\text{s}^{-1}$ at thermal $2.9\,\text{TeV}$, exceeding H.E.S.S. 2026 Einasto ($6.5\times 10^{-28}$) by $77.8\times$ and cored cNFW ($3.77\times 10^{-27}$) by $13.4\times$. Combined with Fermi-LAT dSph ($W^+W^-$) and LHC disappearing tracks ($m_{\tilde W} \ge 500\,\text{GeV}$), 100% Wino DM is excluded across `200 GeV`–`10 TeV` on Einasto/NFW (and everywhere except a marginal $6\,\text{TeV}$ dip on cNFW where thermal freeze-out already overcloses). Across the canonical non-thermal $G_2$-MSSM scan ($m_{3/2} \in [20, 1000]\,\text{TeV}, \gamma_W = 0.004, D_X = 4$), `0` points survive on either Einasto or cNFW: $m_{3/2} = 20\,\text{TeV}$ fails BBN ($T_{\rm rh} = 2.78\,\text{MeV} < 4\,\text{MeV}$) and LHC ($m_{\tilde W} = 80\,\text{GeV}$), while $m_{3/2} \ge 30\,\text{TeV}$ simultaneously overcloses ($\Omega_{\tilde W}^{\rm NT} h^2 = 0.193\text{--}60.6$) and fails indirect detection.
- **BHSR (`2412.03655`, `2610.40895`):** Because $f_a \in [3.54, 7.39]\times 10^{16}\,\text{GeV}$ for $b_3 \in [23, 100]$ lies two orders of magnitude above the stellar-mass BHSR self-interaction floor ($10^{14}\,\text{GeV}$), the probability of zero axions in the stellar-mass band $[10^{-14}, 10^{-10}]\,\text{eV}$ (which spins down in minutes and is immune to the Oct 2026 SMBH nuclear-star quenching mechanism `2610.40895`) is $4.29\times 10^{-2}$ at $b_3=23$, $2.45\times 10^{-3}$ at $b_3=43$, and $7.04\times 10^{-7}$ at $b_3=100$.
- **Proton Decay (`hep-th/0211269`, `2010.16098`, `1805.04163`):** Dimension-5 $p \to K^+\bar\nu$ is suppressed by Witten's discrete symmetry and heavy squarks ($m_{\tilde q} \ge 30\,\text{TeV}$, clearing Super-K $5.9\times 10^{33}\,\text{yr}$, `1408.1195`). Dimension-6 $p \to e^+\pi^0$ receives the Friedmann–Witten KK enhancement $\mathcal{E}_{\rm FW} = \frac{C}{2} L(Q)^{2/3} \alpha_{\rm GUT}^{-1/3}$: at $C = 1$, minimal $S^3/\mathbb{Z}_2$ ($L=8$) yields $\tau = 1.814\times 10^{34}\,\text{yr}$ (excluded by Super-K $2.4\times 10^{34}\,\text{yr}$), $S^3/\mathbb{Z}_3$ ($L=9$) yields $1.552\times 10^{34}\,\text{yr}$ (excluded), and optimal $S^3/\mathbb{Z}_6$ ($L=6$) yields $2.653\times 10^{34}\,\text{yr}$ (tested by Hyper-K 10-year reach $7.8\times 10^{34}\,\text{yr}$).

![Pillar 3 Day-0 Experimental Guillotines: G2 Hydra, HESS 2026 Wino, and Friedmann-Witten Proton Decay](figures/fig2_g2_axiverse_hydra_wino_proton_guillotines.png)
*Figure 2. (a) $G_2$ Multi-Axion Dark Radiation Hydra vs ACT DR6 $\Delta N_{\rm eff} < 0.17$: every compact $G_2$ Betti number ($b_3 \ge 23$) violates ACT DR6 by $10\times$–$500\times$. (b) First-principles 2-channel Sommerfeld NLO Wino gamma-ray line cross section vs H.E.S.S. 2026 IGS 546h limits (Einasto & cored cNFW) and LHC disappearing-track bound. (c) Friedmann–Witten enhanced dimension-6 proton lifetime $\tau(p\to e^+\pi^0)$ across $Q_{\rm vis} = S^3/\mathbb{Z}_q$ ($C \in [0.5, 2.0]$) vs Super-K 90% CL and Hyper-K 10/20-year reach.*

---

## Pillar 4: Link 1 (`W26-1` Coupled Multi-Channel SDP) & Link 4 Governance

All 7 files in `inputs/pinned_w26_1/` matched their frozen SHA-256 digests in `design_gate.json`. Evaluating weakly coupled $G_2$ EFT scale benchmarks and calibration probes directly on `uv_eft_gate.py`:

| Benchmark / Calibration Probe | Category | $M_s$ (GeV) | $M_{\rm KK}$ (GeV) | `W26-1` Status | Min Single Margin | Min Coupled Margin |
|---|---|---:|---:|---|---:|---:|
| `EFT_BM1_FW_S3Z2_G2_MINIMAL` | EFT-only (not unified survivor) | $1.93\times 10^{17}$ | $7.94\times 10^{16}$ | **`ADMISSIBLE`** | $+223.89$ | $+90.91$ |
| `EFT_BM2_AB08_RACETRACK_MODULI_EFT` | EFT-only (not unified survivor) | $3.29\times 10^{16}$ | $8.16\times 10^{15}$ | **`ADMISSIBLE`** | $+223.74$ | $+90.85$ |
| `EFT_BM3_SMALL_V7_STRONG_COUPLING` | Weak-coupling boundary probe | $1.50\times 10^{18}$ | $1.30\times 10^{18}$ | **`FAIL_CLOSED_INVALID`** | N/A | N/A |
| `EFT_BM4_COUPLED_SDP_NONMINIMAL` | Coupled-SDP calibration ($\beta = 15$) | $1.93\times 10^{17}$ | $7.94\times 10^{16}$ | **`REJECT_COUPLED_SDP`** | $+11.93$ | **`-134.08`** |
| `EFT_BM5_NEGATIVE_G2_PROBE` | Single-channel probe ($g_2 = -1000$) | $1.93\times 10^{17}$ | $7.94\times 10^{16}$ | **`REJECT_SINGLE_CHANNEL`** | `-681.64` | `-743.44` |

**Honest Link 1–4 Disposition:** Link 1 does *not* kill weakly coupled 4D $G_2$ M-theory EFTs ($M_{\rm eff} \sim 10^{16}\text{--}8\times 10^{16}\,\text{GeV} \ll 0.5\, M_P$). The obstruction sits squarely in Links 2–4: zero explicit compact $G_2$ manifolds simultaneously clear Pillars 1–3 (`unified_compact_g2_survivors = 0`), so `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `fabricated_proxy_spectrum_used = false`, and `gate_5_credit = "OPEN"`.

---

## Independent Cross-Check (V1A) & Pure-`Init` Lean 4.36.0 Certificate (V1B)

- **V1A (`crosscheck_independent.py`):** Zero pillar imports; independently recomputed `16/16` cross-checks at 100-digit precision (`high_precision_max_rel_err = 1.96e-16 <= 1e-9`; overall max rel err `2.69e-5` purely from 5-sig-fig JSON rounding on $\tau_p$), including exact symbolic verification of $\Delta N_{\rm eff} = \frac{43}{49}(b_3 - 2) / [1 + \frac{9/7}{b_3 - 1}]$.
- **V1B (`lean/Wave28TrackA.lean`):** Compiled cleanly under Lean `4.36.0` (`arm64-apple-darwin24.6.0`) with `19` theorems, `0` imports beyond `Init`, `0` warnings, `0` `sorry`, `0` `Classical.choice`, `0` `native_decide`, and `10/10` live failing kernel mutations rejected (exit code `1`).

---

## Scope Boundaries & Open Reopening Conditions

This result is a **scoped obstruction** (`SCOPED_OBSTRUCTION_G2_MTHEORY`), not an unconditional no-go theorem against all 11D M-theory compactifications. Reopening $G_2$ M-theory as a unified candidate requires simultaneously resolving four exact mathematical and phenomenological gaps:
1. Constructing a genuinely compact **non-TCS** singular $G_2$ manifold with proved codimension-7 chiral 3-generation $SU(5)$/SM singularities, discrete Wilson-line doublet-triplet splitting, and an exact (non-ansatz) singular $G_2$ metric/Kähler potential.
2. Stabilizing all $b_3$ moduli and axions with $s_{\min} \gg 1$, controlled matter Kähler potential ($\phi_c^2 \ll 1$), and without requiring an unconstructed $A_{57}$ hidden singularity or exact $f_1 = f_2$ tuning.
3. Defeating the $G_2$ Multi-Axion Hydra (either via $b_3 \le 2$ compact $G_2$ manifolds if any exist, heavy $m_{\rm mod} \gtrsim 10^4\,\text{TeV}$ reheating well above $T_{\rm QCD}$ with strong entropy dilution, or non-perturbative decoupling of axion decay widths) AND clearing stellar-mass BHSR (`2412.03655`).
4. Replacing the 100% Wino LSP with an alternative DM sector (e.g., QCD axion, Higgsino, or decoupled hidden sector) and verifying $C \lesssim 0.8$ or $Q_{\rm vis} = S^3/\mathbb{Z}_6$ against Hyper-K proton-decay limits.

---

## Exact Reproduction Commands

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
cd exploratory/wave28_A_mtheory_g2_moduli_axiverse_sm

nice -n 19 python3 reproduce.py
nice -n 19 python3 reproduce.py --check
nice -n 19 python3 -m pytest -p no:cacheprovider -W error
```
