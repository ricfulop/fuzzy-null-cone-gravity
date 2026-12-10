# Wave 51 Track 11 · Unified Desert Cosmology & EFT Unconditional Closure (R5)

**Verdict — `UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE`.** On ONE self-consistent canonical pure-Dirac `C1a-N1` parameter card (`parameter_sha256 = 9cc1002eeb1cba1821a1888bc44b13965fd44ec14160875e09aa0db94d8d81e6`), all four pillars (`R1`–`R4`) close simultaneously under an immutable, tamper-hardened Task-0 gate (`design_gate.json`, `verdict.py`, `tests/test_gate.py`, frozen at commit `e4e403000f8878b0ef53674be83e5eabec42e2ce`). Every core failure, noncore failure, ungated diagnostic, and surviving escalated tamper vector identified by the cross-family adversarial audit of R4 (PR #99, `W51-XUNIFIED-DESERT-COSMO-R4`, verdict `REFUTED`, commit `42762950a5a15de91b38b36a0148089573f47e09`) is structurally resolved and verified on DGX Spark (`spark-0808`, `$0` spend, `253,197` certified knots across `343` input boxes + `31` controls, `0` task errors), in pure-`Init` Lean `4.36.0` (`46/46` theorems, `46/46` live semantic mutations killed), and across `50/50` strict `-W error` tests (`22/22` tamper vectors rejected, closing `9/9` former PR #99 survivors).

---

## 1. Complete Resolution of PR #99 (`W51-XUNIFIED-DESERT-COSMO-R4`) Findings

PR #99 registered 2 core failures (`B_vl_tau_max_s`, `D_repair_F123_closure`), 7 noncore failures (`A_tamper_escalated_survivors`, `B_charm_fcnc_abs_log10_vs_R4`, `B_vl_tau_abs_log10_vs_R4`, `C_neff_gated_over_physical`, `C_reheat_max_rel_err_T`, `D_repair_F1_closure`, `D_wilson_max_rel_err`), 2 ungated diagnostics (domain-wall $T_c$ consistency and $2\leftrightarrow 2$ $T_{\mathrm{frag}}$ sensitivity), and 9 surviving escalated tamper vectors (`E02, E03, E04, E09, E11, E12, E14, E15, E17`). Every item is closed in R5 and enforced inside immutable Task-0 `design_gate.json` + `verdict.py` + `tests/test_gate.py`:

| PR #99 Finding | Category | R5 Structural Fix & Verified Outcome |
|---|---|---|
| **Degenerate rank-1 VL quark `Q_perp` zero mode** (`Mu[3,:] == Mu[4,:]` $\implies \tau \to \infty$) | Core failure (`B_vl_tau_max_s`, `D_repair_F123_closure`, `B_vl_tau_abs_log10_vs_R4`, `D_repair_F1_closure`) | Explicit `U(1)_flav`-protected rank-2 texture (`Q_1 -> t_R`, `Q_2 -> c_R`, `D_1 -> q_{L3}`, `D_2 -> q_{L1}`) with `69` coupled 2-loop RGE states (`+yQ1, +yQ2, +yD2`; `closure <= 3.55e-14`). Both `Q` and `D` $2\times 2$ width matrices have strictly positive eigenvalues (`n_stable_Q = 0`, `n_stable_D = 0`, $\tau_Q = 2.395\times 10^{-18}\text{ s}$, $\tau_D = 1.437\times 10^{-17}\text{ s}$, $3\sigma$-box $\tau_{\max} = 1.961\times 10^{-17}\text{ s} \ll 0.1\text{ s}$). |
| **Omitted $\Phi_2$ washout & massless VL thresholds in leptogenesis** (`sin delta = 2.57 > 1` on R4 point) | Kinetic / noncore (`C_neff_gated_over_physical`) | Full $\Phi_1 + \Phi_2$ washout (`0.470x` suppression) + massive $Q/D/\Phi_2$ annihilation thresholds (`7.46%` shift) + exact $g_{*\rho}(T)$ in $H$ + high-order spline (`max_rel_err = 8.66e-9`) on ONE canonical point (`y_nu_Phi = [1.5e-4, 0.020]`, `y_u_Phi = [4.5e-4, 0.50]`, `lambda_Phi_init = [0.05, 0.08]`) yield physical **$\sin\delta = 0.635518 \le 1$**, 4-way spread `2.62e-14`, physical $\nu_R$ decoupling **$T_{\mathrm{dec}} = 2.030\times 10^7\text{ GeV}$**, and $\Delta N_{\mathrm{eff}}^{\text{3-gen FD}}(T_{\mathrm{dec}}) = 0.13853 < 0.17 < 0.28$. |
| **`c_hpsi` chirality mismatch** (R4 applied both $P_L + P_R$ to each VL field; `7/13 = 0.538` error) | Noncore (`D_wilson_max_rel_err`) | Exact single-chirality `Q[i]` kernels enforced in `eft.py` and frozen `verdict.py`: $S \to t_{L,R}$ (`1/9600 + 1/4800 = 1/3200`), $D_1 \to t_L$ (`1/6400`), $Q_1 \to t_R$ (`7/38400`), $\Phi_{1,2} \to t = 0$. All `14/14` exact `Q[i]` Ward/chirality checks pass; `72/72` (`1x` + `2x`) payloads + `8/8` controls live-verified inside frozen `verdict.py`. |
| **Charm $D^0$–$\bar D^0$ FCNC omitted LL QCD `C_1` running & $V_{cs}^2$** (`2.467 dex` vs R4) | Noncore (`B_charm_fcnc_abs_log10_vs_R4`) | Full leading-log QCD running (`eta(Phi_2 -> 3 GeV) = 0.6074`) + full $V_{us}^2 V_{cs}^2$ + $\Phi_1/\Phi_2$/mixed boxes + $Q_2$ tree-$Z$ + $C_4$ comparison enforced in `decay.py` and frozen `verdict.py`: total $C_1$ ratio $= 1.181\times 10^{-11}$, $C_1/C_4^{\mathrm{bound}} = 2.028\times 10^{-9}$, $Q_2$ tree-$Z$ $= 2.02\times 10^{-51} \ll 1$. |
| **Coarse 220-point linear Bose-Einstein quadrature** (`1.285e-3 > 1e-3` error in $T_{\mathrm{reh}}$) | Noncore (`C_reheat_max_rel_err_T`) | Replaced with 900-point log-log `CubicSpline` Bose integral (`bose_max_rel_err = 4.42e-10`) and 40-node Gauss–Jacobi oscillation average (`osc_max_rel_err = 1.60e-11`), verified against high-order adaptive reference and gated inside frozen `verdict.py` ($\le 10^{-6}$). |
| **Physical $G_{22}$ kinematic closure** (`m_H(T) > omega_S` unclosed in R4) | Reheating physics | Exact kinematic phase-space closure $\theta(\omega_S - m_H)\sqrt{1-(m_H/\omega_S)^2}$ enforced in `reheating.py` and frozen `verdict.py`. Across all 9/9 regimes, $m_H/\omega_S \in [2.63, 4.64] > 1$ at equality, so $G_{22,\mathrm{eq}} = 0$ and $G_{1\to 2,\mathrm{eq}} = 0$ in all 9/9 regimes while $T_{\mathrm{reh}} \ge 6.128\times 10^8\text{ GeV} = 3.064\,M_{\Phi_1}$ unconditionally. |
| **Ungated diagnostic (a): Domain-wall $T_c$ & history consistency** | Ungated diagnostic | Explicitly gated in Task-0 `design_gate.json` & `verdict.py`: $T_c^{Z_2} = 9.729\times 10^9\text{ GeV}$, $T_{\mathrm{ann}}/T_{\mathrm{dom}} = 510.5$ (conv.) and $491.9$ (physical $g_*$), both coherent ($T_{\mathrm{form}}/T_{\mathrm{ann}} = 92.46$) and fragmented ($T_{\mathrm{form}}/T_{\mathrm{ann}} = 3.67$) walls form strictly before annihilation, PTA ratio $= 2.27\times 10^{-30}$. |
| **Ungated diagnostic (b): $2\leftrightarrow 2$ $T_{\mathrm{frag}}$ sensitivity** | Ungated diagnostic | Full 24-variant (`4` rate norms $\times$ `3` phase spaces $\times$ `2` statistics) + no-$2\leftrightarrow 2$ control grid gated in Task-0: $\min(T_{\mathrm{frag}}/M_{\Phi_1}) = 3.0611$, relative spread `0.657%`, baryon survival max relative shift `1.11e-14`. |
| **9 surviving escalated tampers (`E02, E03, E04, E09, E11, E12, E14, E15, E17`)** | Noncore (`A_tamper_escalated_survivors`) | Frozen pure-stdlib verification in `verdict.py` (exact `Fraction` gauge/Yukawa/quartic betas, 50-digit `Decimal` `2x-1x` shift check, Simpson `_ibose_pure`, `_k1e_pure` $T_{\mathrm{dec}}$ + monotone $\Delta N_{\mathrm{eff}}$, LL charm recomputation, canonical `M_s`/`M_KK` rung binding, triple in-memory + on-disk `spark_ledger` binding) catches **`22/22`** (`T1..T4` + `E01..E18`) deterministically in `pytest`. |

---

## 2. Canonical Parameter Card & Cross-Pillar Continuity

The machine-readable Schema v3 benchmark (zero null fields anywhere) is archived in [results/toe_parameter_card.json](results/toe_parameter_card.json) for direct ingestion by Wave 52 (`W52-TOE-UNIFIED-VERIFIER`):

- **Shared UV Species Invariants:** $W = 411$, $g_{*,\mathrm{UV}} = 186.0$ ($39$ bosonic, $168$ fermionic), $\mathrm{Str}(M^0) = -129$, $\mathrm{PQ}_A$ ($q_{D_1L}=1$, $q_{D_1R}=0$, $q_P=1$), $N_{\mathrm{DW}} = 1$, $E/N = 2/3$, $C_{a\gamma} = -1.2533$, $\Lambda_{\mathrm{sp}}^{\mathrm{W48}} = 3.989027\times 10^{16}\text{ GeV}$, $\Lambda_{\mathrm{sp}}^{\mathrm{C}\infty} = 4.012194\times 10^{16}\text{ GeV}$, zero added colored multiplets beyond $(2D, 2Q)$.
- **Canonical Mass Spectrum & Couplings:**
  - $M_{\mathrm{sub},S} = 5.0\times 10^7\text{ GeV}$, $M_S = 1.0\times 10^8\text{ GeV}$ ($< \mu_{\mathrm{instab}}^{(-3\sigma)} = 3.31005\times 10^8\text{ GeV}$)
  - $M_{\Phi_1} = 2.0\times 10^8\text{ GeV}$, $M_D = 2.302375\times 10^8\text{ GeV}$, $M_{\Phi_2} = 8.0\times 10^8\text{ GeV}$, $M_Q = 2.762850\times 10^9\text{ GeV}$ ($r_{QD} = 12.0$)
  - $M_{\mathrm{PQ,radial}} = 8.504214\times 10^{10}\text{ GeV}$, $f_a = 1.9016\times 10^{11}\text{ GeV}$, $M_{\mathrm{SMG}} = 3.29\times 10^{15}\text{ GeV}$, $M_U = 1.678874\times 10^{16}\text{ GeV}$ ($\alpha_U = 0.028925$)
  - $\lambda_S = 5.0\times 10^{-7}$, $\xi_S = 34.3$, $\xi_H = 1.0$, $\delta\lambda_H^{\mathrm{tree}} = 0.05$, $\lambda_{\mathrm{PQ}} = 0.1$, $\lambda_{\Phi_1} = 0.05$, $\lambda_{\Phi_2} = 0.08$, $\mu_3 = \mu_{HS} = 1.0\times 10^{-4}\text{ GeV}$, $y_{u\Phi} = [4.5\times 10^{-4},\, 0.50]$ (gen-2 charm), $y_{\nu\Phi} = [1.5\times 10^{-4},\, 0.020]$, $y_{\mathrm{mix}} = 10^{-7}$ (rank-2 texture `rank2_Q1tR_Q2cR_D1qL3_D2qL1`), single canonical CP phase $\sin\delta = 0.635518$.
- **Cross-Pillar Continuity Metadata (Horizon / Page / 5-Point Pillar):** Archived inside `cross_pillar_continuity.horizon_page_5pt_pillar` linking primary PR #96 (`4b25cbf2`, `HORIZON_5PT_R3_VERIFIED`, `28/28` flags, Spark run `11c8bba4-f329-48b6-84c9-f05c934b90c7`) and cross-family adversarial audit PR #98 (`9861f1d2`, `AMENDED`, `0` registered failures, repair sets `F0, F1, F2, F3, F123`, Spark run `0ae8bdcb-077d-484d-8f2e-85754dafc49b`).

---

## 3. Pillar R1 · 69-State 2-Loop RGEs, 343-Box Positivity, Rank-2 VL Decay & LL Charm FCNC

The complete 69-state 2-loop coupled tensor RGE engine (`8` sectors, `54` dim-4 couplings, `32` quartics across `8` threshold phases) uses exact `U(1)_flav` symmetry protection (`q(Phi1)=q(Phi2)=+10`, `q(qL2)=q(lL2)=+3`, `q(uc2)=q(nuc2)=-13`, `q(Q2L)=+13`, `q(qL1)=+7`, `q(D2Rc)=-7`, all 3rd-gen/$Q_1$/$D_1$/$H$/$S$/$P$ neutral) to enforce the rank-2 VL quark texture (`Q_1 -> t_R`, `Q_2 -> c_R`, `D_1 -> q_{L3}`, `D_2 -> q_{L1}`) and exact 32-quartic RG closure.

- **8-Phase Dense Machacek–Vaughn Oracle Agreement:** Raw tensor-RGE and color-explicit dense-oracle 1-loop and 2-loop beta vectors are archived for all 8 phases (`SM` through `FULL_UV`) and independently spot-checked inside frozen `verdict.py` (including exact `Fraction` 1-loop/2-loop gauge betas with complex-scalar $b_{ii} = 2/3$ and 1-loop `ytau`, `yD2`, `lS`, SM `lH`). Live recomputation yields a worst-case residual of **`3.552714e-14`** ($\le 10^{-12}$).
- **Exact Unification & Input-Box Closure on DGX Spark (`253,197` Certified Knots):**
  - **Central point $(0,0,0)$:** $M_U = 1.678874\times 10^{16}\text{ GeV}$, $\alpha_U = 0.028925$, inverse-$\alpha$ residual $1.492\times 10^{-13}$ (local dim-4 vs Spark relative diff $1.35\times 10^{-13}$ in $M_U$, $1.67\times 10^{-13}$ in $M_D$; 69-state vs Spark $1.81\times 10^{-9}$), $\min_\mu \lambda_H = 0.014436$, $\min_\mu \lambda_{\Phi_2} = 0.078911$, $\min g_{\mathrm{Gersh}} = 0.9999999961$, $\min$ Sylvester minor $= 1.106\times 10^{-11}$, unit-sphere $V_4(S^{14}) \in [1.24999031,\, 1.25000000]\times 10^{-7}$.
  - **$\pm 2\sigma$ box (`125/125` pass, `85,500` knots):** $M_U \in [1.38501,\, 2.02656]\times 10^{16}\text{ GeV}$, $\min \lambda_H = 0.007745$, $\max y^2 = 0.8783 \ll 4\pi$, $\max |\lambda| = 0.1275 \ll 4\pi$, $\min V_4(S^{14})\text{ LB} = 1.24998918\times 10^{-7}$, max residual $9.948\times 10^{-14}$.
  - **$\pm 3\sigma$ box (`343/343` pass, `234,612` knots):** $M_U \in [1.25595,\, 2.22313]\times 10^{16}\text{ GeV}$ (strictly inside $(1.11,\, 3.9890)\times 10^{16}\text{ GeV}$), $\min \lambda_H = 0.004311$, $\min \lambda_{\Phi_2} = 0.078893$, $\max y^2 = 0.8823 \ll 4\pi$ (strictly perturbative even with $y_{u\Phi_2} = 0.50$), $\max |\lambda| = 0.1275 \ll 4\pi$, $\min g_{\mathrm{Gersh}} = 0.9999999919$, $\min$ Sylvester minor $= 8.008\times 10^{-12}$, $\min V_4(S^{14})\text{ LB} = 1.24998850\times 10^{-7} > 0$, max residual $1.350\times 10^{-13}$.
  - **Backward SM $m_t \to M_Z$ extension:** `32` knots down to $M_Z = 91.1876\text{ GeV}$ give $\min_{M_Z \le \mu \le m_t} \lambda_H(\mu) = 0.126174 > 0$.
  - **Degenerate $r_{QD} = 1.0$ Control (`0/27` pass):** Without mass splitting, $M_U$ drops to $7.15535\times 10^{15}\text{ GeV}$ centrally ($0.4262\,M_U$, range $[5.3624,\, 9.4575]\times 10^{15}\text{ GeV}$), clearing `0/27` points above the $1.11\times 10^{16}\text{ GeV}$ Super-K proton floor.
- **Rank-2 VL Quark Decay (Zero `Q_perp`, Zero `D_perp`) & LL QCD Charm FCNC:**
  - Exact singular values of the $2\times 3$ VL Yukawa matrices are $[1.0\times 10^{-7},\, 1.0\times 10^{-7}]$ for both $Q$ and $D$ (`rank = 2`, condition number `1.000`, `n_stable_Q = 0`, `n_stable_D = 0`).
  - Both eigenvalues of the $2\times 2$ width matrices are strictly positive: $\Gamma_Q = [2.7483,\, 2.7483]\times 10^{-7}\text{ GeV}$ ($\tau_Q = 2.3950\times 10^{-18}\text{ s}$) and $\Gamma_D = [4.5804,\, 4.5804]\times 10^{-8}\text{ GeV}$ ($\tau_D = 1.4370\times 10^{-17}\text{ s}$); across the full $\pm 3\sigma$ Spark box, $\tau_{\max} = 1.9612\times 10^{-17}\text{ s} \ll 0.1\text{ s}$. At $+2\sigma\,m_t$, 2-loop decay stability clears up to $y_{\max}^{\mathrm{2-loop}} = 0.32463$; $5\times 5$ complex SVD VL FCNC max ratio $= 8.386\times 10^{-24} \ll 1$.
  - Charm $D^0$–$\bar D^0$ mixing with leading-log QCD running ($\eta(\Phi_2 \to 3\text{ GeV}) = 0.6074$) and full $V_{us}^2 V_{cs}^2$ yields $\Phi_1$ box ratio $= 1.261\times 10^{-22}$, $\Phi_2$ box ratio $= 1.181\times 10^{-11}$, total $C_1$ ratio $= 1.181\times 10^{-11}$, $C_1/C_4^{\mathrm{bound}} = 2.028\times 10^{-9}$, tree-level $\Delta C = 2 = 0$, and $Q_2$ tree-$Z$ ratio $= 2.019\times 10^{-51} \ll 1$.
  - Shared-$D_1$ 2-loop fermion-determinant portal $\beta_{\lambda_{H,\mathrm{PQ}}} = -1.633\times 10^{-21}$; 1-loop UOLEA matching at $M_S = 10^8\text{ GeV}$ gives $\delta\lambda_H^{\mathrm{tree}} = 0.050000$, $\delta\lambda_H^{\mathrm{1-loop}} = +6.399\times 10^{-5}$, $\delta m_H^2 = +6.313\times 10^{12}\text{ GeV}^2$, $\delta m_S^2 = -2.533\times 10^{13}\text{ GeV}^2$, $\delta t_S = -9.499\times 10^{18}\text{ GeV}^3$.

![Pillar R1 unification boxes, 5-field copositivity, and Higgs quartic stability](figures/fig1_desert_rge_copositivity_r5.png)

*Figure 1 · Pillar R1 closure across `253,197` certified knots on DGX Spark. **(a)** Exact 69-state 2-loop unification scale $M_U$ vs $\alpha_s(M_Z)$ offset for `343/343` $\pm 3\sigma$ and `125/125` $\pm 2\sigma$ boxes ($r_{QD}=12$) vs the `0/27` degenerate $r_{QD}=1$ control, Super-K floor, and $\Lambda_{\mathrm{sp}}(411)$ ceiling. **(b)** All five active scalar diagonal quartics and the complex-Gram + Young unit-sphere lower bound $\min V_4(S^{14}) \ge 1.25\times 10^{-7} > 0$ from $M_Z$ to $M_P$. **(c)** Global $\min_\mu \lambda_H(\mu) \ge 0.004311 > 0$ across all 343 boxes vs top mass offset $k_t$.*

![Rank-2 vectorlike quark lifetimes and LL QCD charm FCNC bounds](figures/fig2_rank2_vl_decay_charm_fcnc_r5.png)

*Figure 2 · Resolution of the PR #99 core failure and charm FCNC noncore finding. **(a)** Rank-2 VL quark lifetimes for all four heavy mass eigenstates ($Q_1 \to t_R$, $Q_2 \to c_R$, $D_1 \to q_{L3}$, $D_2 \to q_{L1}$; $\tau_{\max} = 1.44\times 10^{-17}\text{ s} \ll 0.1\text{ s}$ BBN ceiling, $n_{\mathrm{stable}}=0$) contrasted with R4's degenerate rank-1 $Q_\perp$ zero mode ($\Gamma = 0$, $\tau \to \infty$). **(b)** Leading-log QCD $C_1$ + $V_{us}^2 V_{cs}^2$ charm $D^0$–$\bar D^0$ mixing ratios ($\Phi_1$, $\Phi_2$, total, $C_1/C_4^{\mathrm{bound}}$) and $5\times 5$ SVD VL FCNC max ratio, every channel $\ge 8$ orders of magnitude below experimental unity.*

---

## 4. Pillar R2 · Physical $G_{22}$-Closed Reheating, $T_{\mathrm{frag}}$ Sensitivity, Domain Walls & Inflation

Enforcing physical kinematic closure $\theta(\omega_S - m_H)\sqrt{1-(m_H/\omega_S)^2}$ on the $2\leftrightarrow 2$ Higgs scattering channel and converged 900-point log-log `CubicSpline` Bose-Einstein quadrature (`bose_max_rel_err = 4.42e-10`, 40-node Gauss–Jacobi oscillation error `1.60e-11`), all 9 coherent, cutoff, sensitivity, and immediate-fragmentation ($N=0$) regimes reach radiation–singlet equality strictly above $M_{\Phi_1} = 2.0\times 10^8\text{ GeV}$ with BOTH $G_{1\to 2,\mathrm{eq}} = 0$ and $G_{22,\mathrm{eq}} = 0$:

| Reheating Regime | $T_{\mathrm{reh}}$ (GeV) | $z_{\mathrm{reheat}}$ | $N_{\mathrm{eq}}$ | $g_{*s}(T_{\mathrm{reh}})$ | $H_{\mathrm{eq}}$ (GeV) | $\Gamma_{\mathrm{tot,eq}}$ (GeV) | $m_H/\omega_S$ | $G_{22,\mathrm{eq}}$ | $2m_H/M_S$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `double_gamma_H` | $2.5409\times 10^{12}$ | $7.871\times 10^{-5}$ | $5.071$ | $180.75$ | $1.669\times 10^7$ | $6.430\times 10^7$ | $4.47$ | $0$ | $20125.6$ |
| `coupled_oscillating_condensate` | $1.6226\times 10^{12}$ | $1.233\times 10^{-4}$ | $5.520$ | $180.75$ | $6.807\times 10^6$ | $2.396\times 10^7$ | $4.49$ | $0$ | $12891.0$ |
| `detailed_balance_omega_eff` | $1.4775\times 10^{12}$ | $1.354\times 10^{-4}$ | $5.614$ | $180.75$ | $5.644\times 10^6$ | $2.105\times 10^7$ | $4.49$ | $0$ | $11746.2$ |
| `half_gamma_H` | $1.0230\times 10^{12}$ | $1.955\times 10^{-4}$ | $5.981$ | $180.75$ | $2.706\times 10^6$ | $7.925\times 10^6$ | $4.50$ | $0$ | $8153.9$ |
| `half_coherent_prefactor` | $1.0139\times 10^{12}$ | $1.973\times 10^{-4}$ | $5.990$ | $180.75$ | $2.658\times 10^6$ | $7.531\times 10^6$ | $4.50$ | $0$ | $8081.8$ |
| `perturbative_coherent_only` | $2.7595\times 10^{10}$ | $7.248\times 10^{-3}$ | $9.593$ | $180.07$ | $1.965\times 10^3$ | $4.256\times 10^5$ | $4.64$ | $0$ | $226.4$ |
| `coherent_cutoff_N4` | $6.1747\times 10^{8}$ | $0.3239$ | $13.449$ | $144.49$ | $8.858\times 10^{-1}$ | $1.654\times 10^5$ | $2.65$ | $0$ | $5.28$ |
| `coherent_cutoff_N2` | $6.1301\times 10^{8}$ | $0.3263$ | $13.454$ | $144.32$ | $8.725\times 10^{-1}$ | $1.643\times 10^5$ | $2.63$ | $0$ | $5.25$ |
| `incoherent_fragmented` ($N=0$) | **$6.1283\times 10^{8}$** | **$0.3264$** | $13.453$ | $144.32$ | $8.719\times 10^{-1}$ | $1.643\times 10^5$ | $2.63$ | $0$ | $5.24$ |

- **Integrators, Seed Independence & 24-Variant $T_{\mathrm{frag}}$ Sensitivity:** BDF vs LSODA agreement is $1.07\times 10^{-10}$ (coherent) and $1.36\times 10^{-10}$ (fragmented); radiation seed independence ($10^{-12}$ vs $10^{-18}$) is $7.46\times 10^{-12}$. Across all 24 variations of the $2\leftrightarrow 2$ channel (`rate_norm` $\in \{0.25, 0.5, 1, 2\} \times$ `3` phase spaces $\times$ `2` statistics) plus the `no_2to2` control, $\min(T_{\mathrm{frag}}/M_{\Phi_1}) = 3.0611$, total relative spread is `0.657%`, and the maximum baryon-asymmetry shift across the entire stress band is `1.11e-14`.
- **Domain-Wall $T_c$ Consistency & Histories:** $T_c^{Z_2} = 9.7285\times 10^9\text{ GeV}$; wall annihilation occurs at $T_{\mathrm{ann}} = 1.0521\times 10^8\text{ GeV} \gg T_{\mathrm{dom}} = 2.0609\times 10^5\text{ GeV}$ ($T_{\mathrm{ann}}/T_{\mathrm{dom}} = 510.53$ under fixed $g_* = 107.75$, and $T_{\mathrm{ann}} = 1.0137\times 10^8\text{ GeV}$, $T_{\mathrm{ann}}/T_{\mathrm{dom}} = 491.90$ under physical temperature-dependent $g_*(T)$). Both the coherent history (thermal $Z_2$ restoration at $T_c$, $T_{\mathrm{form}}/T_{\mathrm{ann}} = 92.46$) and the fragmented history (non-thermal broken-phase switch at $T_{\mathrm{form}} = 3.861\times 10^8\text{ GeV}$, $T_{\mathrm{form}}/T_{\mathrm{ann}} = 3.67$) form walls strictly before collapse; $\tau_S = 1.654\times 10^{-30}\text{ s}$, PTA ratio $= 2.274\times 10^{-30}$, CMB GW ratio $= 6.919\times 10^{-12}$.
- **Radiatively Stable Two-Field Inflation & Axion Relic ($N_* = 55$):** On the complete 69-state 2-loop trajectory ($s_* = 1.4861\,M_P$), exact covariant two-field Mukhanov–Sasaki integration yields $n_s = 0.964895$, $r = 3.567\times 10^{-3}$, $A_s = 2.0777\times 10^{-9}$, $\beta_{\mathrm{iso}} = 2.553\times 10^{-29}$, $H_* = 1.4729\times 10^{13}\text{ GeV}$, vacuum cutoff $\Lambda_{\mathrm{uni}}^{\mathrm{vac}} = 7.1002\times 10^{16}\text{ GeV}$, and formal background expression $\Lambda_{\mathrm{uni}}^{\mathrm{bg}} = 1.2697\times 10^{20}\text{ GeV}$ (explicitly flagged as formal, not an operational cutoff above $M_P$). Gibbons–Hawking PQ restoration satisfies $H_*/(2\pi) = 2.3441\times 10^{12}\text{ GeV} = 12.33\,f_a$; $N_{\mathrm{DW}} = 1$ misalignment reproduces $\Omega_a h^2 = 0.119994$ ($m_a = 30.06\ \mu\text{eV}$, $g_{a\gamma\gamma} = 7.655\times 10^{-15}\text{ GeV}^{-1}$).

![Physical G_22-closed reheating, T_frag sensitivity, trajectories, and wall/inflation hierarchy](figures/fig3_reheating_g22_walls_r5.png)

*Figure 3 · Pillar R2 unconditional closure. **(a)** Radiation–singlet equality temperature $T_{\mathrm{reh}} > M_{\Phi_1}$ across all 9/9 regimes with $G_{22,\mathrm{eq}} = 0$ and $G_{1\to 2,\mathrm{eq}} = 0$ ($m_H/\omega_S \ge 2.63$). **(b)** 24-variant + no-$2\leftrightarrow 2$ $T_{\mathrm{frag}}/M_{\Phi_1}$ stress sweep showing unconditional survival ($\ge 3.061$, `0.66%` spread). **(c)** Coupled ODE trajectories for coherent and immediate-fragmented histories with converged Bose/Jacobi quadrature errors. **(d)** Post-inflationary thermal and domain-wall epoch ordering ($T_{\mathrm{coh}} > T_c^{Z_2} > T_{\mathrm{form}}^{\mathrm{frag}} > T_{\mathrm{frag}} > M_{\Phi_1} > T_{\mathrm{ann}} \gg T_{\mathrm{dom}}$) with inflationary and GH PQ invariants.*

---

## 5. Pillar R3 · Full $\Phi_1 + \Phi_2$ Washout Kinetics, Massive VL Thresholds & Physical $T_{\mathrm{dec}}$

Including FULL $\Phi_1 + \Phi_2$ lepton-asymmetry washout (which suppresses $\eta_B$ by `0.4704x` relative to $\Phi_1$-only washout), physical massive $Q/D/\Phi_2$ thresholds in the gauge annihilation cross-section (`7.463%` shift vs massless VL), exact $g_{*\rho}(T)$ in the Hubble expansion rate, and a high-order annihilation spline (`max_rel_err = 8.664e-9` over $z \in [10^{-5}, 60]$), **ONE single canonical CP phase $\sin\delta = 0.635518 \le 1$** ($\varepsilon_{\mathrm{CP}} = 5.419\times 10^{-6}$, $\Gamma_{\Phi_1} = 2.507\text{ GeV}$, $\mathrm{BR}(\Phi_1 \to L\nu_R) = 3.571\%$) reproduces Planck's baryon asymmetry $\eta_B = (6.12 \pm 0.04)\times 10^{-10}$ across all four cosmological histories and both integrators:

| History & Initial $\Phi_1$ State | $z_{\mathrm{init}}$ | $\eta_B$ (`Radau`) | $\eta_B$ (`LSODA`) | Solver Rel. Diff | Offset vs Planck |
|---|---:|---:|---:|---:|---:|
| Coherent ($T_{\mathrm{coh}}$) + Equilibrium $\Phi_1$ | $1.233\times 10^{-4}$ | $6.1200000\times 10^{-10}$ | $6.1200000\times 10^{-10}$ | $1.65\times 10^{-10}$ | $3.46\times 10^{-12}\sigma$ |
| Coherent ($T_{\mathrm{coh}}$) + Empty $\Phi_1$ | $1.233\times 10^{-4}$ | $6.1200000\times 10^{-10}$ | $6.1200000\times 10^{-10}$ | $1.39\times 10^{-10}$ | $2.84\times 10^{-13}\sigma$ |
| Fragmented ($T_{\mathrm{frag}}$) + Equilibrium $\Phi_1$ | $0.3264$ | $6.1200000\times 10^{-10}$ | $6.1200000\times 10^{-10}$ | $2.36\times 10^{-10}$ | $7.50\times 10^{-13}\sigma$ |
| Fragmented ($T_{\mathrm{frag}}$) + Empty $\Phi_1$ | $0.3264$ | $6.1200000\times 10^{-10}$ | $6.1200000\times 10^{-10}$ | $7.79\times 10^{-12}$ | $1.45\times 10^{-12}\sigma$ |

- **Gauge Thermalization & Physical $\nu_R$ Decoupling ($T_{\mathrm{dec}}$):** Electroweak gauge relaxation exceeds both radiation-only and total equality Hubble rates: $\Gamma_{\mathrm{gauge}}/H_{\mathrm{rad}} = 85.66$ ($\Gamma_{\mathrm{gauge}}/H_{\mathrm{total}} = 60.57$) at $T_{\mathrm{coh}}$ and $1.103\times 10^5$ ($7.796\times 10^4$) at $T_{\mathrm{frag}}$. Solving $\Gamma_{\nu_R}(T_{\mathrm{dec}}) = H(T_{\mathrm{dec}})$ directly gives physical decoupling at **$T_{\mathrm{dec}} = 2.0295\times 10^7\text{ GeV}$** ($g_{*\rho}(T_{\mathrm{dec}}) = 107.95$, $g_{*s}(T_{\mathrm{dec}}) = 107.92$), independently verified inside frozen `verdict.py` via pure-stdlib `_k1e_pure`.
- **Monotone $\Delta N_{\mathrm{eff}}$ Ladder & Exact $Z_3^{\mathrm{lep}}$:** $\Delta N_{\mathrm{eff}}^{\text{1-gen frag}} = 0.04597 < \Delta N_{\mathrm{eff}}^{\text{3-gen FD}}(T_{\mathrm{coh}}) = 0.06965 < \Delta N_{\mathrm{eff}}^{\text{3-gen dist}} = 0.13608 < \Delta N_{\mathrm{eff}}^{\text{3-gen FD}}(T_{\mathrm{dec}}) = 0.13853 < \Delta N_{\mathrm{eff}}^{\text{3-gen FD}}(\text{SM}+a) = 0.13882 < 0.17$ (frozen gate cap) $< 0.28$ (Planck 2018 + BAO 95% CL upper bound relative to $N_{\mathrm{eff}}^{\mathrm{SM}} = 3.044$). Exact $Z_3^{\mathrm{lep}}$ forbids Majorana masses ($2 q_L \bmod 3 = 2 \neq 0 \implies m_{\beta\beta} = 0$).

![Full Phi1+Phi2 washout Dirac leptogenesis and physical T_dec Delta N_eff ladder](figures/fig4_leptogenesis_neff_tdec_r5.png)

*Figure 4 · Pillar R3 closure. **(a)** 4-way `(coherent, fragmented) x (equilibrium, empty initial Phi_1)` baryon asymmetry under full $\Phi_1 + \Phi_2$ washout and massive $Q/D/\Phi_2$ thresholds (Radau + LSODA) on ONE physical phase $\sin\delta = 0.63552 \le 1$, resolving R4's $\sin\delta = 2.57 > 1$ failure. **(b)** Strictly monotone dark-radiation $\Delta N_{\mathrm{eff}}$ ladder including physical $\nu_R$ decoupling at $T_{\mathrm{dec}} = 2.03\times 10^7\text{ GeV}$ ($g_{*s} = 107.92$), clearing both the `0.17` gate cap and Planck+BAO `0.28` 95% CL limit.*

---

## 6. Pillar R4 · Exact Single-Chirality EFT Matching, Live AMD-01 Scoring & 22/22 Tamper Closure

All seven heavy-threshold 1-loop Wilson matching shifts (`g_2`, `f_2`, `beta`, gravitational `g_3`, `c_R2F2`, `c_4psi`, `c_hpsi`) are derived from exact Schwinger / `Q[i]` dispersion integrals with exact single-chirality projection in `c_hpsi` ($S \to t_{L,R}$: `1/9600 + 1/4800 = 1/3200`; $D_1 \to t_L$: `1/6400`; $Q_1 \to t_R$: `7/38400`; $\Phi_{1,2} \to t = 0$), `14/14` exact `Q[i]` Ward and chirality identities, `c_hh = c_R2 = 0`, and separate companion diagnostics (`g_3` 4-photon $s^3$ sum rule $5.696\times 10^{-57}\text{ GeV}^{-6}$, 4-electron $1.169\times 10^{-39}\text{ GeV}^{-4}$, gen-2 charm probe $c_{h\psi} = 5.108\times 10^{-96}\text{ GeV}^{-8}$):

| Channel | Total 1-Loop Shift (`1x` Crossing-Avg) | Unaveraged `2x` Shift | Unit | Source Convention |
|---|---:|---:|---|---|
| `g_2` | $+2.42309\times 10^{-39}$ | $+2.42309\times 10^{-39}$ | $\text{GeV}^{-4}$ | Schwinger Euler–Heisenberg (`+2/45` c-scalar, `+11/45` Dirac) |
| `f_2` | $+1.35128\times 10^{-39}$ | $+1.35128\times 10^{-39}$ | $\text{GeV}^{-4}$ | Schwinger Euler–Heisenberg (`+1/30` c-scalar, `-1/15` Dirac) |
| `beta` | $-1.91305\times 10^{-24}$ | $-1.91305\times 10^{-24}$ | $\text{GeV}^{-2}$ | BDS08 / HMRV (`-1/720` c-scalar, `+1/360` Dirac) |
| `g_3` | $-1.07105\times 10^{-58}$ | $-1.07105\times 10^{-58}$ | $\text{GeV}^{-4}$ | Gravitational cubic Weyl $R^3$ ($n_{\mathrm{dof}}^{\mathrm{signed}}/(40320\pi^2 m^2 M_P^2)$) |
| `c_R2F2` | $+3.60118\times 10^{-94}$ | $+7.20237\times 10^{-94}$ | $\text{GeV}^{-8}$ | Exact `Q[i]` $h^{++}\gamma^\pm \to X\bar X$ (`+1/50400` c-scalar, `+11/100800` Dirac) |
| `c_4psi` | $+5.19519\times 10^{-40}$ | $+5.19519\times 10^{-40}$ | $\text{GeV}^{-4}$ | Exact 1-loop QED vacuum polarization on $t_L\bar t_R$ ($Q_t = +2/3$) |
| `c_hpsi` | $+5.62726\times 10^{-103}$ | $+1.12545\times 10^{-102}$ | $\text{GeV}^{-8}$ | Exact single-chirality `Q[i]` ($S: 1/3200$, $D_1\to t_L: 1/6400$, $Q_1\to t_R: 7/38400$, $\Phi_{1,2}\to t = 0$) |

- **Live AMD-01 Re-Scoring Inside Frozen `verdict.py`:** Directly invokes pinned `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (`BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`) across all `9` rungs (`sub_S = 5.0e7 GeV` integrating out $S$, through $M_U$), both UV baselines (`W49-CINF`, `W47-mech_b_r2`), both unit conventions (`dimensionless_M`, `physical_GeV`), and both crossing conventions (`1x`, `2x`): **`72/72 ADMISSIBLE`**, minimum coupled margin **`277.972 > 0`** (identical under `1x` and `2x`), `sub_S` minimum margin **`1.5892\times 10^{13}`**, and **`8/8` native negative controls** live-verified.
- **Proton Lifetime Proxy:** $\tau_p(p\to e^+\pi^0) = 2.402\times 10^{35}\text{ yr}$ centrally and $\ge 7.523\times 10^{34}\text{ yr}$ across all 343 $\pm 3\sigma$ Spark points.
- **Deterministic 22/22 Tamper Closure (Closing All 9 PR #99 Survivors):** Verified live in frozen `tests/test_gate.py`:
  - `T1..T4`: All 4 Track-7 tampers rejected (`INVALID_FAIL_CLOSED`).
  - `E01, E05, E06, E07, E08, E10, E13, E16, E18`: All 9 previously caught PR #99 escalated tampers remain caught.
  - **`E02, E03`** (shifted/constant oracle & engine betas): Caught via frozen `Fraction` gauge/Yukawa/quartic beta recomputation + distinct-entry guard (`INVALID_FAIL_CLOSED`).
  - **`E04`** (2x payloads undoubled with ulp nudge): Caught via 50-digit `Decimal` `2x - 1x` shift equality against `matching[ch]["mass_terms"]` (`INVALID_FAIL_CLOSED`).
  - **`E09`** (fragmented dominant rate rescaled): Caught via pure-stdlib 200-step Simpson `_ibose_pure` recomputation of `G_LD_broken`, `S0`, `omega_S` (`INVALID_FAIL_CLOSED`).
  - **`E11`** (3-gen $\Delta N_{\mathrm{eff}}$ below 1-gen): Caught via `_k1e_pure` $T_{\mathrm{dec}}$ check + exact FD ceiling + strict monotonicity `1gen < 3gen_dist <= 3gen_FD_Tdec <= 3gen_FD_SM_axion <= 0.17` (`INVALID_FAIL_CLOSED`).
  - **`E12`** (charm FCNC inflated below unity): Caught via frozen LL QCD `C_1` + $V_{us}^2 V_{cs}^2$ + $C_4$ recomputation (`INVALID_FAIL_CLOSED`).
  - **`E14, E15`** (`sub_S` scale shifted with stale or rescored scores): Caught via canonical rung scale binding + simultaneous `M_s` and `M_KK` binding to `scale_GeV` (`INVALID_FAIL_CLOSED`).
  - **`E17`** ($r_{QD}=1$ control $M_U$ doubled and rehashed): Caught via triple defense — in-memory `rge.degenerate_rQD1_central_M_U_GeV`, `deg_pass == 0` & physical splitting ratio `[0.25, 0.65]`, plus on-disk `spark_ledger.json` & `spark_controls.json` verification (`INVALID_FAIL_CLOSED`).

![Exact-chirality 7-channel EFT matching, live AMD-01 margins, and 22/22 tamper rejection matrix](figures/fig5_eft_chirality_tampers_r5.png)

*Figure 5 · Pillar R4 EFT closure and tamper-hardening audit. **(a)** Total 1-loop dimensionless shifts $|\Delta \hat c_i|$ at $0.5\,M_S = 5\times 10^7\text{ GeV}$ (`1x` bars + `2x` diamonds) with exact single-chirality $c_{h\psi}$ decomposition. **(b)** Live AMD-01 minimum coupled margins across all 9 EFT rungs (`sub_S` through $M_U$), both baselines, and both unit conventions (`72/72 ADMISSIBLE`, `8/8` controls). **(c)** Complete 22/22 tamper rejection matrix (`T1..T4`, `E01..E18`) contrasting R4 (`13/22`, 9 survivors) with frozen R5 (`22/22`, all 9 former PR #99 survivors closed).*

---

## 7. Compute Provenance, Lean `4.36.0` Certificate & Custody

- **Authorized DGX Spark Sweep (`$0` Spend, Software Parity Verified):**
  - Host: `spark-0808` (`aarch64`), `Python 3.12.3`, `NumPy 1.26.4`, `SciPy 1.11.4` (`3` workers, thread caps `= 2`).
  - Slim snapshot branch: `compute/wave51-unified-desert-cosmo-r5-2026-12-10` cut off `1f63a926e7cb3d70c21635b74ee96f8847aefbf9` (never merged into `research/*`), commit `65c94e405a46059e5550f30a4d7e5e04800ca47f`, archive size `82,827` bytes gzipped (`< 2.5 MB`).
  - Tracked run: Experiment `3076dbb4-9526-412f-b9ae-93a45206e573`, Run `b41e7e33-14da-4be7-89a9-fa59dea68276`, elapsed `1,142.1 s`, `343` box rows + `31` control rows (`253,197` certified knots, `0` task errors), peak sampled tree RSS `446,372 KiB` (`< 2,500,000 KiB` limit), `paid_usd = 0`.
  - Harvested SHA-256 digests (`results/spark_ledger.json`): `spark_boxes.json` (`3ad68c532db823a5b73b0e644980aa5634dafb8fc859eb47ba933a58384f129b`, `674,602` bytes, `53` chunks), `spark_controls.json` (`d21a4d71788e4b4d457bd63cca235a57d12399ebbb2c5a474cd0b2765a87c732`, `47,321` bytes, `5` chunks).
- **Pure-`Init` Lean `4.36.0` Certificate (`lean/UnifiedR5.lean`, `results/lean_audit.json`):**
  - **`46/46` theorems** compiled with `lean -j1`, **`0` external imports**, **`0` `sorry`**, **`0` warnings**, `#print axioms` strictly in `{Classical.choice, Quot.sound, propext}`, and **`46/46` (`100%`) live semantic mutations rejected**.
- **Immutable Task-0 Freeze (`e4e403000f8878b0ef53674be83e5eabec42e2ce`):**
  - `design_gate.json`: `b87cdaa27c8934743408c3a11e9e069e6a5657f5d90d2f11b8ca644632192d87`
  - `verdict.py`: `d1461851a960232d5fc61a582c7dfadbd360597f530308074d5c433c6f353df6`
  - `tests/test_gate.py`: `49cc0c8747b463b2e57b3b69503083b67010124fea83f814ff2b8800760447da`
- **Automated Verification:** `pytest -W error -p no:cacheprovider` (`50/50` passing), `reproduce.py --check` exiting `0` in lane, in byte-identical mirror `artifacts/wave51-unified-desert-cosmo-r5-2026-12-10/` (`diff -rq` empty), and in an isolated temporary merged-into-`main` (`42762950a5a15de91b38b36a0148089573f47e09`) checkout; zero hygiene violations (`0` hits).

---

## 8. Honest Scope & Open Limits

1. **Quantum-Gravity Scope:** Perturbative 2-loop RGE unification, finite-IR dispersive AMD-01 bounds, two-fluid FLRW reheating ODEs, and Boltzmann leptogenesis do **not** constitute a proof of full nonperturbative 4D quantum-gravity consistency.
2. **Distinct Nonlinear Regulators:** Paper I and Paper II employ distinct nonlinear regulators that remain strictly distinct from each other and from any perturbative RG scale $\mu$ or matching scale $k$.
3. **Discrete-Knot Positivity Enclosure:** Five-field copositivity and complex-Gram + Young unit-sphere lower bounds are certified on `253,197` discrete RG knots across all `343` boxes and `31` controls (on the 32-quartic represented potential with $(H^\dagger \Phi_i)^2 = 0$), rather than continuous-in-scale interval enclosures.
4. **Finite-IR Corridor:** Live AMD-01 dispersive bounds apply strictly within the certified finite-IR corridor $B \le B_\star$ ($\mathrm{MPS}(3,2)$) and weak-coupling regime $M_{\mathrm{eff}} < 0.5\,M_P$; the formal background-field inflation expression $\Lambda_{\mathrm{uni}}^{\mathrm{bg}}$ exceeding $M_P$ does not imply an operational quantum-gravity cutoff above $M_P$.
